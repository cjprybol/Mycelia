# Score-free topology-frontier probe and pair-HMM runtime telemetry.
#
# Run directly:
#   julia --project=. -e 'include("test/4_assembly/indel_frontier_probe_test.jl")'

import BioSequences
import FASTX
import Graphs
import Kmers
import MetaGraphsNext
import Mycelia
import StableRNGs
import Test
import JSON

# `Base.summarysize` with collection disabled: a collection during the walk can
# make it undercount (see `_indel_graph_memory_lower_bound`).
function indel_summarysize_without_gc(object)::Int
    was_enabled = Base.GC.enable(false)
    try
        return Int(Base.summarysize(object))
    finally
        Base.GC.enable(was_enabled)
    end
end

const INDEL_FRONTIER_TASK_WAIT_SECONDS = 5.0

# Assert the classifier's `:admitted` verdict against the REAL predicate's
# verdict, which `_evaluate_indel_frontier_schedule_impl` already stamps into
# every sampled metric as `metric[:admitted]` (`_indel_frontier_admitted`'s
# return value). Checking live scheduler output rather than a re-implementation
# of the conjunction is the point: a private copy of the predicate drifts in
# lockstep with the original and can never fail.
function indel_assert_cause_matches_admission(decision, work_limit::Int)::Int
    checked = 0
    for metrics in (decision.raw_metrics, decision.cleaned_metrics)
        for metric in metrics
            Test.@test (Mycelia._indel_frontier_rejection_cause(
                metric, work_limit) == :admitted) == metric[:admitted]
            # `:complete` already implies both remaining conjuncts, so a real
            # probe can never produce these two buckets. Their appearance would
            # signal a broken probe-kernel invariant, not an ordinary rejection.
            Test.@test Mycelia._indel_frontier_rejection_cause(
                metric, work_limit) != :partial_columns
            Test.@test Mycelia._indel_frontier_rejection_cause(
                metric, work_limit) != :work_limit_exceeded
            checked += 1
        end
    end
    return checked
end

# The OOM recovery path must leave NOTHING behind in the cleaned diagnostics:
# the tuple it returns reports `cleaned_evaluated = 0`, so a surviving cause or
# work value would publish a histogram that cannot sum to its own counter.
function indel_assert_cleaned_diagnostics_reset(decision)::Nothing
    Test.@test decision.cleaned_evaluated == 0
    Test.@test Base.isempty(decision.cleaned_metrics)
    Test.@test Base.isempty(decision.cleaned_causes)
    Test.@test Base.sum(Base.values(decision.cleaned_causes)) ==
               decision.cleaned_evaluated
    Test.@test decision.cleaned_work_summary ==
               Mycelia._indel_frontier_work_summary(Int[])
    Test.@test decision.cleaned_work_summary[:count] ==
               decision.cleaned_evaluated
    return nothing
end

function indel_frontier_test_throws_message(
        callable::F,
        exception_type::Type{E},
        message_fragment::AbstractString,
)::Nothing where {F, E <: Exception}
    thrown::Union{Exception, Nothing} = nothing
    try
        callable()
    catch exception
        thrown = exception
    end
    Test.@test thrown isa E
    rendered = thrown isa Exception ?
               Base.sprint(Base.showerror, thrown) : ""
    Test.@test Base.occursin(message_fragment, rendered)
    return nothing
end

function indel_frontier_probe_graph()::MetaGraphsNext.MetaGraph
    records = [
        FASTX.FASTA.Record("read_1", BioSequences.dna"ATGCG"),
        FASTX.FASTA.Record("read_2", BioSequences.dna"GCGTA"),
        FASTX.FASTA.Record("read_3", BioSequences.dna"GTACC"),
        FASTX.FASTA.Record("read_4", BioSequences.dna"ACCGT"),
        FASTX.FASTA.Record("read_5", BioSequences.dna"CGTAA")
    ]
    return Mycelia.Rhizomorph.build_fasta_graph_olc(
        records; min_overlap = 3)
end

function indel_frontier_high_degree_graph(
        degree::Int,
)::MetaGraphsNext.MetaGraph
    degree > 0 || throw(ArgumentError("degree must be positive"))
    graph = MetaGraphsNext.MetaGraph(
        Graphs.DiGraph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.StrandWeightedEdgeData,
        weight_function = Mycelia.Rhizomorph.edge_data_weight,
        default_weight = 0.0,
    )
    graph["root"] = nothing
    for index in 1:degree
        target = "target_$index"
        graph[target] = nothing
        graph["root", target] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
            1.0,
            Mycelia.Rhizomorph.Forward,
            Mycelia.Rhizomorph.Forward,
        )
    end
    return graph
end


Test.@testset "Checkpoint restores complete per-pass indel telemetry" begin
    serialized = Dict{String, Any}(
        "indel_rung_telemetry" => Any[
            Dict{String, Any}(
                "profile_requested" => true,
                "requested" => 5,
                "attempted" => 3,
                "completed" => 2,
                "truncated" => 1,
                "engaged" => 1,
                "graph_source" => "mixed",
                "decision_reason" => "sparse_frontier_affordable",
                "raw_frontier_metrics" => Any[
                    Dict{String, Any}(
                        "anchored" => true,
                        "reason" => "complete",
                    ),
                ],
            ),
            Dict{String, Any}(
                "profile_requested" => true,
                "requested" => 2,
                "attempted" => 0,
                "completed" => 0,
                "truncated" => 0,
                "engaged" => 0,
                "decision_reason" => "frontier_budget_exceeded",
            ),
        ],
    )
    restored = Mycelia._restore_indel_rung_telemetry(serialized)

    Test.@test length(restored) == 2
    Test.@test restored[1][:requested] == 5
    Test.@test restored[1][:attempted] == 3
    Test.@test restored[1][:completed] == 2
    Test.@test restored[1][:truncated] == 1
    Test.@test restored[1][:engaged] == 1
    Test.@test restored[1][:graph_source] == :mixed
    Test.@test restored[1][:decision_reason] == :sparse_frontier_affordable
    Test.@test only(restored[1][:raw_frontier_metrics])[:reason] == :complete
    Test.@test restored[2][:decision_reason] == :frontier_budget_exceeded
    Test.@test !restored[2][:bounded_windowing_forced]

    missing_outcome = Base.deepcopy(serialized)
    first(missing_outcome["indel_rung_telemetry"])["truncated"] = 0
    indel_frontier_test_throws_message(
        () -> Mycelia._restore_indel_rung_telemetry(missing_outcome),
        ArgumentError,
        "checkpoint indel telemetry completed + truncated must equal attempted",
    )
end

function indel_frontier_probe_config(;
        band_width::Union{Nothing, Int} = 4,
        target_vertex::Any = nothing,
)::Mycelia.ViterbiCorrectionConfig
    return Mycelia.ViterbiCorrectionConfig(
        error_rate = 0.10,
        strand_mode = :singlestrand,
        indel_moves = true,
        insertion_fraction = 0.30,
        deletion_fraction = 0.30,
        insertion_extend_probability = 0.10,
        deletion_extend_probability = 0.10,
        deletion_max_run = 3,
        max_insertion_run = 3,
        band_width = band_width,
        beam_width = typemax(Int),
        target_vertex = target_vertex,
    )
end

Test.@testset "Initial deletion relaxation honors the adaptive band" begin
    graph = indel_frontier_probe_graph()
    observation = [BioSequences.dna"ATGCG"]
    zero_band_config = indel_frontier_probe_config(; band_width = 0)
    unbounded_config = indel_frontier_probe_config(; band_width = nothing)

    zero_band_metrics = Mycelia._probe_indel_frontier(
        graph,
        observation,
        :DNA;
        config = zero_band_config,
        strand_mode = :singlestrand,
    )
    unbounded_metrics = Mycelia._probe_indel_frontier(
        graph,
        observation,
        :DNA;
        config = unbounded_config,
        strand_mode = :singlestrand,
    )

    Test.@test zero_band_metrics.reason == :complete
    Test.@test zero_band_metrics.completed_columns == 1
    Test.@test zero_band_metrics.frontier_area == 1
    Test.@test zero_band_metrics.peak_frontier == 1
    Test.@test unbounded_metrics.reason == :complete
    Test.@test unbounded_metrics.completed_columns == 1
    Test.@test unbounded_metrics.frontier_area > zero_band_metrics.frontier_area
    Test.@test unbounded_metrics.peak_frontier > zero_band_metrics.peak_frontier

    zero_band_result = only(Mycelia.correct_observations(
        graph,
        [observation];
        config = zero_band_config,
    ).paths)
    unbounded_result = only(Mycelia.correct_observations(
        graph,
        [observation];
        config = unbounded_config,
    ).paths)

    Test.@test zero_band_result.diagnostics[:completed_columns] == 1
    Test.@test zero_band_result.diagnostics[:frontier_area] == 1
    Test.@test zero_band_result.diagnostics[:peak_frontier] == 1
    Test.@test unbounded_result.diagnostics[:completed_columns] == 1
    Test.@test unbounded_result.diagnostics[:frontier_area] >
               zero_band_result.diagnostics[:frontier_area]
    Test.@test unbounded_result.diagnostics[:peak_frontier] >
               zero_band_result.diagnostics[:peak_frontier]

    target_vertex = BioSequences.dna"GCGTA"
    zero_band_target = Mycelia.correct_observations(
        graph,
        [observation];
        config = indel_frontier_probe_config(
            band_width = 0,
            target_vertex = target_vertex,
        ),
    )
    one_band_target = Mycelia.correct_observations(
        graph,
        [observation];
        config = indel_frontier_probe_config(
            band_width = 1,
            target_vertex = target_vertex,
        ),
    )
    unbounded_target = Mycelia.correct_observations(
        graph,
        [observation];
        config = indel_frontier_probe_config(
            band_width = nothing,
            target_vertex = target_vertex,
        ),
    )

    Test.@test only(zero_band_target.corrected_observations) === nothing
    for result in (one_band_target, unbounded_target)
        path_result = only(result.paths)
        Test.@test [string(step.vertex_label) for step in path_result.path.steps] ==
                   ["ATGCG", "GCGTA"]
        Test.@test path_result.diagnostics[:move_counts][:D] == 1
    end
end

Test.@testset "Indel topology-frontier probe" begin
    graph = indel_frontier_probe_graph()
    config = indel_frontier_probe_config()
    observation = [
        BioSequences.dna"ATGCG",
        BioSequences.dna"GCGTA",
        BioSequences.dna"GTACC"
    ]

    metrics = Mycelia._probe_indel_frontier(
        graph,
        observation,
        :DNA;
        config = config,
        strand_mode = :singlestrand
    )
    Test.@test metrics isa Mycelia.IndelFrontierMetrics
    Test.@test metrics.anchored
    Test.@test metrics.reason == :complete
    Test.@test metrics.window_length == length(observation)
    Test.@test metrics.vertex_count == 5
    Test.@test metrics.edge_count == 4
    Test.@test metrics.branch_vertices == 0
    Test.@test metrics.join_vertices == 0
    Test.@test metrics.branch_fraction == 0.0
    Test.@test metrics.join_fraction == 0.0
    Test.@test metrics.max_out_degree == 1
    Test.@test metrics.frontier_area >= metrics.peak_frontier >= 1
    Test.@test metrics.edge_expansions > 0
    Test.@test metrics.completed_columns == length(observation)
    Test.@test metrics.frontier_work ==
               metrics.frontier_area + metrics.edge_expansions

    graph_summary = Mycelia._indel_frontier_graph_summary(graph)
    Test.@test graph_summary.successor_index isa
               Mycelia._IndelFrontierSuccessorIndex
    cached_metrics = Mycelia._probe_indel_frontier(
        graph,
        observation,
        :DNA;
        config = config,
        strand_mode = :singlestrand,
        graph_summary = graph_summary,
    )
    for field in fieldnames(Mycelia.IndelFrontierMetrics)
        Test.@test getfield(cached_metrics, field) == getfield(metrics, field)
    end

    unanchored = Mycelia._probe_indel_frontier(
        graph,
        [BioSequences.dna"AAAAA", BioSequences.dna"AAAAC"],
        :DNA;
        config = config,
        strand_mode = :singlestrand
    )
    Test.@test !unanchored.anchored
    Test.@test unanchored.reason == :unanchored_start
    Test.@test unanchored.completed_columns == 0
    Test.@test unanchored.frontier_work == 0

    limited = Mycelia._probe_indel_frontier(
        graph,
        observation,
        :DNA;
        config = config,
        strand_mode = :singlestrand,
        work_limit = 0
    )
    Test.@test limited.anchored
    Test.@test limited.reason == :work_limit
    Test.@test limited.frontier_work > 0
    Test.@test limited.completed_columns < length(observation)

    caught = nothing
    try
        Mycelia._probe_indel_frontier(
            graph,
            observation,
            :DNA;
            config = config,
            strand_mode = :singlestrand,
            work_limit = -1
        )
    catch error
        caught = error
    end
    Test.@test caught isa ArgumentError
    Test.@test occursin("work_limit must be non-negative", sprint(showerror, caught))
end

Test.@testset "Frontier successor topology is indexed once" begin
    graph = indel_frontier_probe_graph()
    resolved_edges = Ref(0)
    strand_resolver = function (edge_data::Any)
        resolved_edges[] += 1
        return Mycelia._indel_frontier_edge_strands(edge_data)
    end
    successor_index = Mycelia._indel_frontier_successor_index(
        graph; strand_resolver = strand_resolver)
    Test.@test resolved_edges[] == Graphs.ne(graph.graph)

    source_vertex = first(first(MetaGraphsNext.edge_labels(graph)))
    cell = Mycelia._IndelFrontierCell(
        source_vertex,
        Mycelia.Rhizomorph.Forward,
        :M,
        0,
        0,
    )
    expected = Mycelia._indel_frontier_successors(
        successor_index, cell, typemax(Int))
    for _ in 1:10
        observed = Mycelia._indel_frontier_successors(
            successor_index, cell, typemax(Int))
        Test.@test observed.successors == expected.successors
        Test.@test observed.overflowed == expected.overflowed
    end
    Mycelia._indel_frontier_start_strands(
        successor_index,
        source_vertex,
        :singlestrand,
        Mycelia.Rhizomorph.Forward,
    )
    Test.@test resolved_edges[] == Graphs.ne(graph.graph)
end

Test.@testset "Both-strand frontier topology matches weighted decode (td-tg05)" begin
    # Every edge of this reverse-complement-symmetric doublestrand graph carries
    # evidence on both strands. The probe must offer exactly the successors the
    # weighted decode graph offers, on both strands, so it never admits a cell
    # the decoder cannot reach.
    symmetric_record = FASTX.FASTQ.Record("symmetric", "ACGTACGTA", repeat("I", 9))
    raw = Mycelia.Rhizomorph.build_qualmer_graph(
        [symmetric_record], 5; mode = :doublestrand)
    raw_index = Mycelia._indel_frontier_successor_index(raw)
    weighted_index = Mycelia._indel_frontier_successor_index(
        Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw))
    for vertex in MetaGraphsNext.labels(raw)
        for strand in (Mycelia.Rhizomorph.Forward, Mycelia.Rhizomorph.Reverse)
            cell = Mycelia._IndelFrontierCell(vertex, strand, :M, 0, 0)
            raw_successors = Mycelia._indel_frontier_successors(
                raw_index, cell, typemax(Int))
            weighted_successors = Mycelia._indel_frontier_successors(
                weighted_index, cell, typemax(Int))
            Test.@test Set(raw_successors.successors) ==
                       Set(weighted_successors.successors)
        end
        Test.@test Mycelia._indel_frontier_start_strands(
            raw_index, vertex, :doublestrand, Mycelia.Rhizomorph.Forward) ==
                   [Mycelia.Rhizomorph.Forward]
    end
end

Test.@testset "Undirected frontier topology matches weighted decode" begin
    graph = MetaGraphsNext.MetaGraph(
        Graphs.Graph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.KmerEdgeData,
    )
    graph["left"] = nothing
    graph["right"] = nothing
    graph["left", "right"] = Mycelia.Rhizomorph.KmerEdgeData()

    stored_source, stored_target = only(MetaGraphsNext.edge_labels(graph))
    resolved_edges = Ref(0)
    strand_resolver = function (edge_data::Any)
        resolved_edges[] += 1
        return Mycelia._indel_frontier_edge_strands(edge_data)
    end
    raw_index = Mycelia._indel_frontier_successor_index(
        graph; strand_resolver = strand_resolver)
    weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
    weighted_index = Mycelia._indel_frontier_successor_index(weighted)

    for (source, target) in (
            (stored_source, stored_target),
            (stored_target, stored_source),
    )
        cell = Mycelia._IndelFrontierCell(
            source,
            Mycelia.Rhizomorph.Forward,
            :M,
            0,
            0,
        )
        raw_successors = Mycelia._indel_frontier_successors(
            raw_index, cell, typemax(Int))
        weighted_successors = Mycelia._indel_frontier_successors(
            weighted_index, cell, typemax(Int))
        Test.@test raw_successors.successors ==
                   [(target, Mycelia.Rhizomorph.Forward)]
        Test.@test raw_successors.successors == weighted_successors.successors
        Test.@test !raw_successors.overflowed
        Test.@test !weighted_successors.overflowed
    end
    Test.@test resolved_edges[] == Graphs.ne(graph.graph)

    self_loop_graph = MetaGraphsNext.MetaGraph(
        Graphs.Graph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.KmerEdgeData,
    )
    self_loop_graph["loop"] = nothing
    self_loop_graph["loop", "loop"] = Mycelia.Rhizomorph.KmerEdgeData()
    self_loop_resolutions = Ref(0)
    self_loop_resolver = function (edge_data::Any)
        self_loop_resolutions[] += 1
        return Mycelia._indel_frontier_edge_strands(edge_data)
    end
    self_loop_index = Mycelia._indel_frontier_successor_index(
        self_loop_graph; strand_resolver = self_loop_resolver)
    self_loop_cell = Mycelia._IndelFrontierCell(
        "loop",
        Mycelia.Rhizomorph.Forward,
        :M,
        0,
        0,
    )
    self_loop_successors = Mycelia._indel_frontier_successors(
        self_loop_index, self_loop_cell, typemax(Int))
    self_loop_weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(
        self_loop_graph)
    self_loop_weighted_index = Mycelia._indel_frontier_successor_index(
        self_loop_weighted)
    self_loop_weighted_successors = Mycelia._indel_frontier_successors(
        self_loop_weighted_index, self_loop_cell, typemax(Int))
    Test.@test self_loop_successors.successors ==
               [("loop", Mycelia.Rhizomorph.Forward)]
    Test.@test self_loop_successors.successors ==
               self_loop_weighted_successors.successors
    Test.@test self_loop_resolutions[] == Graphs.ne(self_loop_graph.graph)
end

Test.@testset "Weighted undirected frontier preserves stored direction" begin
    graph = MetaGraphsNext.MetaGraph(
        Graphs.Graph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.StrandWeightedEdgeData,
        weight_function = Mycelia.Rhizomorph.edge_data_weight,
        default_weight = 0.0,
    )
    graph["left"] = nothing
    graph["right"] = nothing
    graph["left", "right"] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
        1.0,
        Mycelia.Rhizomorph.Forward,
        Mycelia.Rhizomorph.Reverse,
    )
    stored_source, stored_target = only(MetaGraphsNext.edge_labels(graph))
    Test.@test Mycelia.build_correction_weighted_graph(graph) === graph
    successor_index = Mycelia._indel_frontier_successor_index(graph)
    decode_cache = Dict{
        Tuple{String, Mycelia.Rhizomorph.StrandOrientation},
        Mycelia._IndelDecodeSuccessorBatch{String},
    }()

    for (vertex, strand) in (
            (stored_source, Mycelia.Rhizomorph.Forward),
            (stored_source, Mycelia.Rhizomorph.Reverse),
            (stored_target, Mycelia.Rhizomorph.Forward),
            (stored_target, Mycelia.Rhizomorph.Reverse),
    )
        cell = Mycelia._IndelFrontierCell(vertex, strand, :M, 0, 0)
        frontier_successors = Mycelia._indel_frontier_successors(
            successor_index, cell, typemax(Int))
        decoder_batch = Mycelia._indel_decode_successors!(
            decode_cache, graph, vertex, strand)
        decoder_successors = [
            successor for (successor, _) in decoder_batch.successors
        ]
        Test.@test frontier_successors.successors == decoder_successors
        Test.@test !frontier_successors.overflowed
    end

    source_cell = Mycelia._IndelFrontierCell(
        stored_source,
        Mycelia.Rhizomorph.Forward,
        :M,
        0,
        0,
    )
    source_successors = Mycelia._indel_frontier_successors(
        successor_index, source_cell, typemax(Int))
    Test.@test source_successors.successors ==
               [(stored_target, Mycelia.Rhizomorph.Reverse)]
    Test.@test !haskey(successor_index.outgoing, stored_target)
end

Test.@testset "High-degree frontier expansion is work-bounded" begin
    degree = 10_000
    graph = indel_frontier_high_degree_graph(degree)
    successor_index = Mycelia._indel_frontier_successor_index(graph)
    cell = Mycelia._IndelFrontierCell(
        "root",
        Mycelia.Rhizomorph.Forward,
        :M,
        0,
        0,
    )

    bounded = Mycelia._indel_frontier_successors(successor_index, cell, 3)
    Test.@test bounded.overflowed
    Test.@test length(bounded.successors) == 3

    unrestricted = Mycelia._indel_frontier_successors(
        successor_index, cell, typemax(Int))
    Test.@test !unrestricted.overflowed
    Test.@test length(unrestricted.successors) == degree

    metrics = Mycelia._probe_indel_frontier(
        graph,
        ["root", "target_1"],
        :TOKEN;
        config = indel_frontier_probe_config(),
        strand_mode = :singlestrand,
        work_limit = 3,
    )
    Test.@test metrics.reason == :work_limit
    Test.@test metrics.completed_columns == 0
    Test.@test metrics.edge_expansions == 4
    Test.@test metrics.frontier_work == 4
end

Test.@testset "Pair-HMM frontier telemetry is observational" begin
    graph = indel_frontier_probe_graph()
    config = indel_frontier_probe_config()
    observation = [BioSequences.dna"ATGCG", BioSequences.dna"GTACC"]

    result = Mycelia.correct_observations(
        graph, [observation]; config = config)
    path_result = only(result.paths)
    diagnostics = path_result.diagnostics

    Test.@test diagnostics[:algorithm] == :viterbi_indel_pair_hmm
    Test.@test diagnostics[:frontier_area] >= diagnostics[:peak_frontier] >= 1
    Test.@test diagnostics[:edge_expansions] > 0
    Test.@test diagnostics[:completed_columns] == length(observation)
    Test.@test [string(step.vertex_label) for step in path_result.path.steps] ==
               ["ATGCG", "GCGTA", "GTACC"]
end


function indel_classifier_de_bruijn_sequence(order::Int)::String
    order > 0 || throw(ArgumentError("de Bruijn order must be positive"))
    alphabet = collect("ACGT")
    alphabet_size = length(alphabet)
    work = zeros(Int, alphabet_size * order + 1)
    indices = Int[]

    function visit(t::Int, period::Int)::Nothing
        if t > order
            order % period == 0 && append!(indices, @view work[2:(period + 1)])
            return nothing
        end
        work[t + 1] = work[t - period + 1]
        visit(t + 1, period)
        for index in (work[t - period + 1] + 1):(alphabet_size - 1)
            work[t + 1] = index
            visit(t + 1, t)
        end
        return nothing
    end

    visit(1, 1)
    return String([alphabet[index + 1] for index in indices])
end

function indel_classifier_fastq(
        identifier::String,
        sequence::String,
)::FASTX.FASTQ.Record
    return FASTX.FASTQ.Record(identifier, sequence, repeat("I", length(sequence)))
end

function indel_classifier_observations(
        read::FASTX.FASTQ.Record,
        k::Int,
)::Vector{Mycelia.QualityObservation}
    sequence = Mycelia.extract_typed_sequence(
        read, BioSequences.LongDNA{4})
    kmers = collect(Mycelia._record_kmer_iterator(BioSequences.LongDNA{4}, k, sequence))
    quality_scores = collect(FASTX.quality_scores(read))
    observations = Vector{Mycelia.QualityObservation}(undef, length(kmers))
    for (index, kmer) in enumerate(kmers)
        observations[index] = Mycelia.QualityObservation(
            kmer, UInt8.(@view quality_scores[index:(index + k - 1)]))
    end
    return observations
end

function indel_classifier_params()::Mycelia.IndelDecodeParams
    profile = Mycelia.indel_error_profile(:nanopore)
    return Mycelia.IndelDecodeParams(
        profile.base_error_rate,
        profile.insertion_fraction,
        profile.deletion_fraction,
        profile.insertion_extend_probability,
        profile.deletion_extend_probability,
        3,
        3,
        16,
    )
end

mutable struct IndelOOMWeightedGraphBuilder
    calls::Int
end

IndelOOMWeightedGraphBuilder()::IndelOOMWeightedGraphBuilder =
    IndelOOMWeightedGraphBuilder(0)

function (builder::IndelOOMWeightedGraphBuilder)(
        ::MetaGraphsNext.MetaGraph,
)::Any
    builder.calls += 1
    throw(OutOfMemoryError())
end

mutable struct IndelOOMGraphCleaner
    calls::Int
end

IndelOOMGraphCleaner()::IndelOOMGraphCleaner = IndelOOMGraphCleaner(0)

function (cleaner::IndelOOMGraphCleaner)(
        ::MetaGraphsNext.MetaGraph,
        ::Int,
)::Dict{String, Any}
    cleaner.calls += 1
    throw(OutOfMemoryError())
end

Test.@testset "Frontier classifier separates branching from graph size" begin
    alphabet = collect("ACGT")
    branch_records = FASTX.FASTQ.Record[]
    for a in alphabet, b in alphabet, c in alphabet, d in alphabet
        sequence = string(a, b, c, d)
        identifier = "branch_$(length(branch_records) + 1)"
        push!(branch_records, indel_classifier_fastq(identifier, sequence))
    end
    branch_graph = Mycelia.Rhizomorph.build_qualmer_graph(
        branch_records, 3; mode = :singlestrand)
    branch_cycle = indel_classifier_de_bruijn_sequence(3)
    branch_sequence = first(repeat(branch_cycle, cld(500, length(branch_cycle))), 500)
    branch_read = indel_classifier_fastq("branch_probe", branch_sequence)

    linear_cycle = indel_classifier_de_bruijn_sequence(7)
    linear_sequence = first(linear_cycle, 10_007)
    linear_record = indel_classifier_fastq("linear_10001", linear_sequence)
    linear_graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[linear_record], 7; mode = :singlestrand)
    linear_read = indel_classifier_fastq("linear_probe", first(linear_sequence, 500))

    config = Mycelia._indel_probe_config(
        indel_classifier_params(), :singlestrand)
    branch_metrics = Mycelia._probe_indel_frontier(
        branch_graph,
        indel_classifier_observations(branch_read, 3),
        :DNA;
        config = config,
        strand_mode = :singlestrand,
        work_limit = Mycelia._DEFAULT_INDEL_FRONTIER_WORK_LIMIT,
    )
    linear_metrics = Mycelia._probe_indel_frontier(
        linear_graph,
        indel_classifier_observations(linear_read, 7),
        :DNA;
        config = config,
        strand_mode = :singlestrand,
        work_limit = Mycelia._DEFAULT_INDEL_FRONTIER_WORK_LIMIT,
    )

    Test.@test Graphs.nv(branch_graph.graph) == 64
    Test.@test branch_metrics.max_out_degree == 4
    Test.@test branch_metrics.reason == :work_limit
    Test.@test !Mycelia._indel_frontier_admitted(
        branch_metrics, Mycelia._DEFAULT_INDEL_FRONTIER_WORK_LIMIT)
    Test.@test Graphs.nv(linear_graph.graph) == 10_001
    Test.@test linear_metrics.max_out_degree == 1
    Test.@test linear_metrics.reason == :complete
    Test.@test Mycelia._indel_frontier_admitted(
        linear_metrics, Mycelia._DEFAULT_INDEL_FRONTIER_WORK_LIMIT)

    # Exercise the production scheduler, including private-copy cleaning. The
    # branch graph must be rejected without mutating its reusable raw graph; the
    # much larger linear graph must be assigned to the raw pair-HMM source.
    branch_labels_before = sort!(string.(collect(MetaGraphsNext.labels(branch_graph))))
    branch_edges_before = sort!(string.(collect(MetaGraphsNext.edge_labels(branch_graph))))
    branch_hard = Set(MetaGraphsNext.labels(branch_graph))
    prior_soft_weights = Mycelia.Rhizomorph.SoftEdgeWeightAccumulator()
    branch_edge_labels = collect(MetaGraphsNext.edge_labels(branch_graph))
    Mycelia.Rhizomorph.accumulate_path_probability!(
        prior_soft_weights, branch_edge_labels, 0.25)
    Mycelia.Rhizomorph.clear_soft_edge_weights!()
    branch_decision = nothing
    try
        Mycelia.Rhizomorph.register_soft_edge_weights!(
            branch_graph, prior_soft_weights)
        registered_weights = Base.IdDict{Any, Float64}()
        for edge_label in branch_edge_labels
            edge = branch_graph[edge_label...]
            registered_weights[edge] =
                Mycelia.Rhizomorph.compute_edge_weight(edge)
        end
        Test.@test all(isapprox(weight, 0.25) for weight in values(registered_weights))
        branch_decision = Mycelia._evaluate_indel_frontier_schedule(
            FASTX.FASTQ.Record[branch_read],
            branch_graph,
            3,
            branch_hard,
            Bool[false],
            indel_classifier_params(),
            :singlestrand;
            prior_soft_weights = prior_soft_weights,
        )
        Test.@test all(
            Mycelia.Rhizomorph.compute_edge_weight(edge) == weight
            for (edge, weight) in registered_weights
        )
    finally
        Mycelia.Rhizomorph.clear_soft_edge_weights!()
    end
    Test.@test branch_decision.requested == 1
    Test.@test !branch_decision.admitted
    Test.@test branch_decision.admitted_windows == 0
    Test.@test branch_decision.rejected_windows == 1
    Test.@test !isempty(branch_decision.cleanup)
    Test.@test only(values(branch_decision.window_sources[1])) == :substitution
    Test.@test sort!(string.(collect(MetaGraphsNext.labels(branch_graph)))) ==
               branch_labels_before
    Test.@test sort!(string.(collect(MetaGraphsNext.edge_labels(branch_graph)))) ==
               branch_edges_before

    linear_hard = Set(MetaGraphsNext.labels(linear_graph))
    linear_decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[linear_record],
        linear_graph,
        7,
        linear_hard,
        Bool[false],
        indel_classifier_params(),
        :singlestrand,
    )
    max_window = Mycelia._INDEL_FRONTIER_MAX_WINDOW
    expected_linear_windows = 1 + cld(
        length(linear_sequence) - max_window, max_window - 7)
    Test.@test linear_decision.requested == expected_linear_windows
    Test.@test linear_decision.admitted
    Test.@test linear_decision.admitted_windows == expected_linear_windows
    Test.@test linear_decision.rejected_windows == 0
    Test.@test length(linear_decision.window_sources[1]) ==
               expected_linear_windows
    Test.@test all(
        source == :raw
        for source in values(linear_decision.window_sources[1])
    )

    # A 1 kb read remains below the normal whole-read windowing threshold, but
    # the frontier-budgeted schedule must still retain its rejected substitution
    # windows, and the pass reports `bounded_windowing_forced`. The read itself
    # would NOT be forced into windows (`_frontier_decode_route`, td-4mbg; pinned
    # in indel_frontier_route_entry_test.jl, not here). Anchored overlaps
    # require three windows; the fully branching graph makes every one
    # unaffordable without relying on correction accuracy.
    short_sequence = first(
        repeat(branch_cycle, cld(1_000, length(branch_cycle))), 1_000)
    short_read = indel_classifier_fastq("all_rejected_short", short_sequence)
    Test.@test !Mycelia._windowed_decode_read_is_long(short_read, 3)
    short_decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[short_read],
        branch_graph,
        3,
        branch_hard,
        Bool[false],
        indel_classifier_params(),
        :singlestrand,
    )
    expected_short_windows = 1 + cld(
        length(short_sequence) - max_window, max_window - 3)
    Test.@test short_decision.requested == expected_short_windows
    Test.@test short_decision.admitted_windows == 0
    Test.@test short_decision.rejected_windows == expected_short_windows
    Test.@test !short_decision.admitted
    Test.@test Set(keys(short_decision.window_sources)) == Set([1])
    Test.@test length(short_decision.window_sources[1]) == expected_short_windows
    Test.@test all(
        source == :substitution
        for source in values(short_decision.window_sources[1])
    )
    Test.@test all(
        length(window) <= Mycelia._INDEL_FRONTIER_MAX_WINDOW
        for window in keys(short_decision.window_sources[1])
    )

    # The all-rejected schedule builds no weighted graph itself. Force the later
    # substitution pass build to fail and verify that the production recovery
    # branch gates the pass without confusing this allocator failure with a low-k
    # density/floor gate.
    pass_oom_builder = IndelOOMWeightedGraphBuilder()
    pass_oom_telemetry = Dict{Symbol, Any}()
    pass_oom_result = Mycelia.improve_read_set_likelihood(
        FASTX.FASTQ.Record[short_read],
        branch_graph,
        3;
        graph_mode = :singlestrand,
        beam_width = 16,
        hard_vertices = branch_hard,
        windowed_decode = true,
        indel_params = indel_classifier_params(),
        indel_schedule = :frontier_budgeted,
        rung_telemetry = pass_oom_telemetry,
        weighted_graph_builder = pass_oom_builder,
    )
    pass_oom_read = only(pass_oom_result[1])
    Test.@test pass_oom_builder.calls == 1
    Test.@test !pass_oom_result[5]
    Test.@test FASTX.sequence(String, pass_oom_read) == short_sequence
    Test.@test String(FASTX.quality(pass_oom_read)) ==
               String(FASTX.quality(short_read))
    Test.@test pass_oom_telemetry[:decision_reason] ==
               :frontier_budget_exceeded
    Test.@test pass_oom_telemetry[:bounded_windowing_forced]
    Test.@test pass_oom_telemetry[:substitution_decode_memory_gated]
    Test.@test pass_oom_telemetry[:requested] == expected_short_windows
    Test.@test pass_oom_telemetry[:attempted] == 0
    Test.@test pass_oom_telemetry[:completed] == 0
    Test.@test pass_oom_telemetry[:truncated] == 0
    Test.@test pass_oom_telemetry[:engaged] == 0

    # A direct caller owns the complete soft-snapshot lifetime, including the
    # cleaned-graph scheduler and post-schedule errors. Preserve an existing,
    # nonempty task-local snapshot exactly rather than merely clearing it on exit.
    baseline_soft_weights = Mycelia.Rhizomorph.SoftEdgeWeightAccumulator()
    Mycelia.Rhizomorph.accumulate_path_probability!(
        baseline_soft_weights, branch_edge_labels, 0.125)
    Mycelia.Rhizomorph.clear_soft_edge_weights!()
    Mycelia.Rhizomorph.register_soft_edge_weights!(
        branch_graph,
        baseline_soft_weights;
        min_support = typemax(Int),
    )
    baseline_weights = Base.IdDict{Any, Float64}()
    for edge_label in branch_edge_labels
        edge = branch_graph[edge_label...]
        baseline_weights[edge] =
            Mycelia.Rhizomorph.compute_edge_weight(edge)
    end
    telemetry = Dict{Symbol, Any}()
    try
        result = Mycelia.improve_read_set_likelihood(
            FASTX.FASTQ.Record[short_read],
            branch_graph,
            3;
            graph_mode = :singlestrand,
            beam_width = 16,
            prior_soft_weights = prior_soft_weights,
            hard_vertices = branch_hard,
            windowed_decode = true,
            indel_params = indel_classifier_params(),
            indel_schedule = :frontier_budgeted,
            rung_telemetry = telemetry,
        )
        Test.@test !result[5]
        Test.@test telemetry[:requested] == expected_short_windows
        Test.@test telemetry[:admitted_windows] == 0
        Test.@test telemetry[:rejected_windows] == expected_short_windows
        Test.@test telemetry[:bounded_windowing_forced]
        Test.@test telemetry[:attempted] == 0
        Test.@test all(
            Mycelia.Rhizomorph.compute_edge_weight(edge) == weight
            for (edge, weight) in baseline_weights
        )

        error_weights_before = copy(baseline_weights)
        caught = nothing
        try
            Mycelia.improve_read_set_likelihood(
                FASTX.FASTQ.Record[branch_read],
                branch_graph,
                3;
                batch_size = 0,
                graph_mode = :singlestrand,
                prior_soft_weights = prior_soft_weights,
                hard_vertices = branch_hard,
                windowed_decode = true,
                decode_gate_density = 0.0,
                indel_params = indel_classifier_params(),
                indel_schedule = :frontier_budgeted,
            )
        catch error
            caught = error
        end
        Test.@test caught isa ArgumentError
        Test.@test all(
            Mycelia.Rhizomorph.compute_edge_weight(edge) == weight
            for (edge, weight) in error_weights_before
        )
    finally
        Mycelia.Rhizomorph.clear_soft_edge_weights!()
    end

    # A soft scope is local to its owning task. Hold one open while an unrelated
    # unrestricted task enters concurrently: the owner must retain 0.25 while the
    # unrestricted task and this test task both see raw coverage immediately.
    # This catches both process-global leakage and parent/child lock deadlock.
    concurrent_edge_label = first(branch_edge_labels)
    concurrent_edge = branch_graph[concurrent_edge_label...]
    raw_edge_weight = Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
    concurrent_soft_weights = Mycelia.Rhizomorph.SoftEdgeWeightAccumulator()
    Mycelia.Rhizomorph.accumulate_path_probability!(
        concurrent_soft_weights, [concurrent_edge_label], 0.25)
    soft_scope_entered = Base.Channel{Nothing}(1)
    soft_scope_weight = Base.Channel{Float64}(1)
    release_soft_scope = Base.Channel{Nothing}(1)
    unrestricted_started = Base.Channel{Nothing}(1)
    unrestricted_entered = Base.Channel{Nothing}(1)

    Mycelia.Rhizomorph.clear_soft_edge_weights!()
    soft_task = Base.Threads.@spawn begin
        Mycelia.Rhizomorph._with_soft_edge_weight_scope(
            branch_graph, concurrent_soft_weights) do
            Base.put!(
                soft_scope_weight,
                Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge),
            )
            Base.put!(soft_scope_entered, nothing)
            Base.take!(release_soft_scope)
            return Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
        end
    end
    Base.take!(soft_scope_entered)
    Test.@test Base.take!(soft_scope_weight) == 0.25
    Test.@test Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge) ==
               raw_edge_weight

    unrestricted_task = Base.Threads.@spawn begin
        Base.put!(unrestricted_started, nothing)
        return Mycelia.Rhizomorph._with_soft_edge_weight_scope(
            branch_graph, nothing) do
            Base.put!(unrestricted_entered, nothing)
            return Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
        end
    end
    Base.take!(unrestricted_started)
    unrestricted_entry_status = try
        Base.timedwait(
            () -> Base.isready(unrestricted_entered),
            INDEL_FRONTIER_TASK_WAIT_SECONDS,
        )
    finally
        Base.put!(release_soft_scope, nothing)
    end
    soft_edge_weight = Base.fetch(soft_task)
    unrestricted_edge_weight = Base.fetch(unrestricted_task)

    Test.@test unrestricted_entry_status == :ok
    Test.@test soft_edge_weight == 0.25
    Test.@test unrestricted_edge_weight == raw_edge_weight
    Test.@test Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge) ==
               raw_edge_weight

    # Two soft owners may overlap without clobbering one another: each task sees
    # its own immutable snapshot while the unrelated test task remains raw.
    alternate_soft_weights = Mycelia.Rhizomorph.SoftEdgeWeightAccumulator()
    Mycelia.Rhizomorph.accumulate_path_probability!(
        alternate_soft_weights, [concurrent_edge_label], 0.5)
    first_owner_entered = Base.Channel{Nothing}(1)
    second_owner_entered = Base.Channel{Nothing}(1)
    release_first_owner = Base.Channel{Nothing}(1)
    release_second_owner = Base.Channel{Nothing}(1)
    first_owner = Base.Threads.@spawn begin
        Mycelia.Rhizomorph._with_soft_edge_weight_scope(
            branch_graph, concurrent_soft_weights) do
            Base.put!(first_owner_entered, nothing)
            Base.take!(release_first_owner)
            return Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
        end
    end
    second_owner = Base.Threads.@spawn begin
        Mycelia.Rhizomorph._with_soft_edge_weight_scope(
            branch_graph, alternate_soft_weights) do
            Base.put!(second_owner_entered, nothing)
            Base.take!(release_second_owner)
            return Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
        end
    end
    first_owner_status = nothing
    second_owner_status = nothing
    unrelated_owner_weight = NaN
    try
        first_owner_status =
            Base.timedwait(
                () -> Base.isready(first_owner_entered),
                INDEL_FRONTIER_TASK_WAIT_SECONDS,
            )
        second_owner_status =
            Base.timedwait(
                () -> Base.isready(second_owner_entered),
                INDEL_FRONTIER_TASK_WAIT_SECONDS,
            )
        unrelated_owner_weight =
            Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
    finally
        Base.put!(release_first_owner, nothing)
        Base.put!(release_second_owner, nothing)
    end
    Test.@test first_owner_status == :ok
    Test.@test second_owner_status == :ok
    Test.@test Base.fetch(first_owner) == 0.25
    Test.@test Base.fetch(second_owner) == 0.5
    Test.@test unrelated_owner_weight == raw_edge_weight

    # Julia 1.10 does not inherit task-local storage in Threads.@threads tasks.
    # Exercise the production propagation contract explicitly, including the
    # one-thread case where @threads still creates a distinct task.
    propagated_weights = fill(NaN, max(4, Base.Threads.nthreads()))
    unpropagated_weight = Mycelia.Rhizomorph._with_soft_edge_weight_scope(
        branch_graph, concurrent_soft_weights) do
        snapshot = Mycelia.Rhizomorph._current_soft_edge_weight_snapshot()
        unpropagated_task = Base.Threads.@spawn begin
            Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
        end
        Base.Threads.@threads for i in eachindex(propagated_weights)
            propagated_weights[i] =
                Mycelia.Rhizomorph._with_soft_edge_weight_snapshot(snapshot) do
                    Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge)
                end
        end
        return Base.fetch(unpropagated_task)
    end
    Test.@test unpropagated_weight == raw_edge_weight
    Test.@test all(==(0.25), propagated_weights)
    Test.@test Mycelia.Rhizomorph.compute_edge_weight(concurrent_edge) ==
               raw_edge_weight
end

Test.@testset "Production parallel decode inherits prior soft weights" begin
    major_sequence = "AAACCCAAA"
    minor_sequence = "AAAGGGAAA"
    query_sequence = "AAATTTAAA"
    graph_reads = FASTX.FASTQ.Record[
        FASTX.FASTQ.Record("major_1", major_sequence, repeat("I", 9)),
        FASTX.FASTQ.Record("major_2", major_sequence, repeat("I", 9)),
        FASTX.FASTQ.Record("minor", minor_sequence, repeat("I", 9)),
    ]
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        graph_reads, 3; mode = :singlestrand)
    queries = FASTX.FASTQ.Record[
        FASTX.FASTQ.Record("query_$(index)", query_sequence, repeat("!", 9))
        for index in 1:4
    ]

    prior_soft_weights = Mycelia.Rhizomorph.SoftEdgeWeightAccumulator()
    for edge_label in MetaGraphsNext.edge_labels(graph)
        edge_text = string(edge_label[1], edge_label[2])
        weight = occursin('C', edge_text) ?
                 0.001 : occursin('G', edge_text) ? 100.0 : 1.0
        Mycelia.Rhizomorph.accumulate_path_probability!(
            prior_soft_weights, [edge_label], weight)
    end
    no_hoist_builder = _ -> nothing

    raw_result = Mycelia.improve_read_set_likelihood(
        queries,
        graph,
        3;
        graph_mode = :singlestrand,
        beam_width = typemax(Int),
        weighted_graph_builder = no_hoist_builder,
    )
    soft_result = Mycelia.improve_read_set_likelihood(
        queries,
        graph,
        3;
        graph_mode = :singlestrand,
        beam_width = typemax(Int),
        prior_soft_weights = prior_soft_weights,
        weighted_graph_builder = no_hoist_builder,
    )
    parallel_telemetry = Dict{Symbol, Any}()
    parallel_result = Mycelia.improve_read_set_likelihood(
        queries,
        graph,
        3;
        enable_parallel = true,
        graph_mode = :singlestrand,
        beam_width = typemax(Int),
        prior_soft_weights = prior_soft_weights,
        rung_telemetry = parallel_telemetry,
        weighted_graph_builder = no_hoist_builder,
    )

    raw_sequences = [
        FASTX.sequence(String, read) for read in raw_result[1]
    ]
    soft_sequences = [
        FASTX.sequence(String, read) for read in soft_result[1]
    ]
    parallel_sequences = [
        FASTX.sequence(String, read) for read in parallel_result[1]
    ]
    Test.@test raw_sequences == fill(major_sequence, length(queries))
    Test.@test soft_sequences == fill(minor_sequence, length(queries))
    Test.@test parallel_sequences == soft_sequences
    Test.@test parallel_sequences != raw_sequences
    Test.@test parallel_result[2] == length(queries)
    Test.@test parallel_result[3] == 0.0
    Test.@test !parallel_result[5]
    Test.@test parallel_telemetry[:requested] == 0
    Test.@test parallel_telemetry[:attempted] == 0
    Test.@test parallel_telemetry[:completed] == 0
    Test.@test parallel_telemetry[:truncated] == 0
    Test.@test parallel_telemetry[:engaged] == 0

    edge_label = first(MetaGraphsNext.edge_labels(graph))
    edge = graph[edge_label...]
    raw_weight = Mycelia.Rhizomorph.count_total_observations(edge)
    Test.@test Mycelia.Rhizomorph.compute_edge_weight(edge) == raw_weight
    Test.@test Base.fetch(Base.Threads.@spawn(
        Mycelia.Rhizomorph.compute_edge_weight(edge))) == raw_weight
end


Test.@testset "Unrestricted indel schedule preserves exhaustive semantics" begin
    sequence = first(indel_classifier_de_bruijn_sequence(7), 80)
    read = indel_classifier_fastq("unrestricted", sequence)
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], 7; mode = :singlestrand)
    diagnostics = Mycelia.CorrectorDiagnostics()
    telemetry = Dict{Symbol, Any}()
    indel_frontier_test_throws_message(
        () -> Mycelia.improve_read_set_likelihood(
            FASTX.FASTQ.Record[read],
            graph,
            7;
            indel_schedule = :bogus,
        ),
        ArgumentError,
        "indel_schedule must be :unrestricted or :frontier_budgeted",
    )

    Mycelia.improve_read_set_likelihood(
        FASTX.FASTQ.Record[read],
        graph,
        7;
        graph_mode = :singlestrand,
        diagnostics = diagnostics,
        indel_params = indel_classifier_params(),
        indel_schedule = :unrestricted,
        rung_telemetry = telemetry,
    )

    Test.@test telemetry[:profile_requested]
    Test.@test telemetry[:requested] == 1
    Test.@test telemetry[:attempted] == 1
    Test.@test telemetry[:completed] == 1
    Test.@test telemetry[:truncated] == 0
    Test.@test telemetry[:admitted]
    Test.@test telemetry[:decision_reason] == :unrestricted_semantics
    Test.@test isempty(telemetry[:raw_frontier_metrics])
    Test.@test isempty(telemetry[:cleaned_frontier_metrics])
    Test.@test isnothing(Mycelia._validate_indel_telemetry_counters(telemetry))

    # A legal unrestricted decode still windows genuinely long reads when the
    # caller opts into hard-window decoding. Count the actual pair-HMM dispatch
    # units rather than treating the whole read as one telemetry request.
    long_length = Mycelia._AUTO_BEAM_EXACT_THRESHOLD + 107
    long_sequence = first(indel_classifier_de_bruijn_sequence(7), long_length)
    long_read = indel_classifier_fastq("unrestricted_windowed", long_sequence)
    long_graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[long_read], 7; mode = :singlestrand)
    long_typed_sequence = Mycelia.extract_typed_sequence(
        long_read, BioSequences.LongDNA{4})
    long_kmers = collect(
        Mycelia._record_kmer_iterator(
            BioSequences.LongDNA{4}, 7, long_typed_sequence))
    hard_positions = [100, div(length(long_kmers), 2), length(long_kmers) - 100]
    long_hard = Set(long_kmers[hard_positions])
    long_windows = Mycelia._hard_window_ranges(
        long_read,
        7,
        long_hard;
        pad = 7,
        max_window = Mycelia._INDEL_FRONTIER_MAX_WINDOW,
        graph_mode = :singlestrand,
        complete_span = true,
    )
    Test.@test Mycelia._windowed_decode_read_is_long(long_read, 7)
    Test.@test length(long_windows) == length(hard_positions) > 1

    long_telemetry = Dict{Symbol, Any}()
    Mycelia.improve_read_set_likelihood(
        FASTX.FASTQ.Record[long_read],
        long_graph,
        7;
        graph_mode = :singlestrand,
        hard_vertices = long_hard,
        windowed_decode = true,
        indel_params = indel_classifier_params(),
        indel_schedule = :unrestricted,
        rung_telemetry = long_telemetry,
    )

    expected_units = count(window -> length(window) >= 7, long_windows)
    Test.@test long_telemetry[:requested] == expected_units
    Test.@test long_telemetry[:attempted] == expected_units
    Test.@test long_telemetry[:completed] <= long_telemetry[:attempted]
    Test.@test long_telemetry[:truncated] ==
               long_telemetry[:attempted] - long_telemetry[:completed]
    Test.@test long_telemetry[:engaged] <= long_telemetry[:completed]
    Test.@test all(
        typeof(long_telemetry[key]) === Int && long_telemetry[key] >= 0
        for key in (:requested, :attempted, :completed, :truncated, :engaged)
    )
    Test.@test isnothing(
        Mycelia._validate_indel_telemetry_counters(long_telemetry))

    inexact_telemetry = copy(long_telemetry)
    inexact_telemetry[:requested] = Float64(inexact_telemetry[:requested])
    indel_frontier_test_throws_message(
        () -> Mycelia._validate_indel_telemetry_counters(inexact_telemetry),
        ArgumentError,
        "indel telemetry requested must be an exact Int",
    )
end


Test.@testset "Mixed sparse-window sources preserve substitution bytes" begin
    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 120)
    read = indel_classifier_fastq("mixed_sources", sequence)
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    typed_sequence = Mycelia.extract_typed_sequence(
        read, BioSequences.LongDNA{4})
    kmers = collect(
        Mycelia._record_kmer_iterator(BioSequences.LongDNA{4}, k, typed_sequence))
    hard = Set(kmers[[10, 50, 90]])
    windows = Mycelia._hard_window_ranges(
        read, k, hard;
        pad = 0,
        max_window = 500,
        graph_mode = :singlestrand,
    )
    Test.@test length(windows) == 3
    sources = Dict{UnitRange{Int}, Symbol}(
        windows[1] => :raw,
        windows[2] => :cleaned,
        windows[3] => :substitution,
    )
    cleaned_graph = deepcopy(graph)
    diagnostics = Mycelia.CorrectorDiagnostics()
    corrected,
    _improved,
    decoded_windows,
    divergent_windows = Mycelia.improve_read_likelihood_windowed_detail(
        read,
        graph,
        k,
        hard;
        graph_mode = :singlestrand,
        weighted_graph = Mycelia.build_correction_weighted_graph(graph),
        cleaned_graph = cleaned_graph,
        cleaned_weighted_graph =
            Mycelia.build_correction_weighted_graph(cleaned_graph),
        indel_window_sources = sources,
        diagnostics = diagnostics,
        pad = 0,
        indel_params = indel_classifier_params(),
    )

    Test.@test decoded_windows == 3
    Test.@test divergent_windows == 0
    Test.@test diagnostics.indel_attempts[] == 2
    Test.@test diagnostics.indel_decodes[] == 2
    Test.@test FASTX.identifier(corrected) == FASTX.identifier(read)
    Test.@test FASTX.sequence(String, corrected) == FASTX.sequence(String, read)
    Test.@test String(FASTX.quality(corrected)) == String(FASTX.quality(read))

    invalid_sources = copy(sources)
    invalid_sources[windows[1]] = :bogus
    invalid_error = nothing
    try
        Mycelia.improve_read_likelihood_windowed_detail(
            read,
            graph,
            k,
            hard;
            graph_mode = :singlestrand,
            weighted_graph = Mycelia.build_correction_weighted_graph(graph),
            cleaned_graph = cleaned_graph,
            cleaned_weighted_graph =
                Mycelia.build_correction_weighted_graph(cleaned_graph),
            indel_window_sources = invalid_sources,
            pad = 0,
            indel_params = indel_classifier_params(),
        )
    catch error
        invalid_error = error
    end
    Test.@test invalid_error isa ArgumentError
    invalid_message = sprint(showerror, invalid_error)
    Test.@test occursin("bogus", invalid_message)
    Test.@test occursin("substitution", invalid_message)

    missing_cleaned_sources = Dict{UnitRange{Int}, Symbol}(
        windows[1] => :cleaned,
        windows[2] => :substitution,
        windows[3] => :substitution,
    )
    missing_cleaned_error = nothing
    try
        Mycelia.improve_read_likelihood_windowed_detail(
            read,
            graph,
            k,
            hard;
            graph_mode = :singlestrand,
            weighted_graph = Mycelia.build_correction_weighted_graph(graph),
            cleaned_graph = nothing,
            cleaned_weighted_graph = nothing,
            indel_window_sources = missing_cleaned_sources,
            pad = 0,
            indel_params = indel_classifier_params(),
        )
    catch error
        missing_cleaned_error = error
    end
    Test.@test missing_cleaned_error isa ArgumentError
    missing_cleaned_message = lowercase(sprint(showerror, missing_cleaned_error))
    Test.@test occursin("cleaned", missing_cleaned_message)
    Test.@test occursin("graph", missing_cleaned_message)
end


Test.@testset "Frontier cleaning respects projected memory" begin
    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 80)
    read = indel_classifier_fastq("memory_limited", sequence)
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    hard = Set(MetaGraphsNext.labels(graph))
    # Twice the lower bound fits, so the preflight does not fire; four times
    # does not, so the cleaning fit refuses after the probes run.
    lower = Mycelia._indel_graph_memory_lower_bound(graph)
    cleaning_refused_limit = 2 * lower
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(
        2, lower, cleaning_refused_limit)
    Test.@test Mycelia._indel_graph_bytes_prove_overflow(
        4, lower, cleaning_refused_limit)
    decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        graph,
        k,
        hard,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        work_limit = 0,
        memory_limit = cleaning_refused_limit,
    )

    Test.@test !decision.admitted
    Test.@test decision.raw_evaluated == decision.requested
    Test.@test decision.decision_reason == :cleaning_memory_limit
    Test.@test decision.cleaned_evaluated == 0
    Test.@test decision.graph_source == :substitution
    Test.@test decision.cleanup["graph_cleanup_status"] ==
               "skipped_memory_limit"
    Test.@test decision.cleanup["projected_graph_variants"] == 4
end


Test.@testset "Raw weighted frontier copy respects measured graph memory" begin
    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 80)
    read = indel_classifier_fastq("raw_weight_memory_limited", sequence)
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    hard = Set(MetaGraphsNext.labels(graph))
    graph_bytes = indel_summarysize_without_gc(graph)
    decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        graph,
        k,
        hard,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        memory_limit = 2 * graph_bytes - 1,
    )

    Test.@test decision.requested == 1
    Test.@test !decision.admitted
    Test.@test decision.admitted_windows == 0
    Test.@test decision.rejected_windows == 1
    Test.@test decision.decision_reason == :weighted_graph_memory_limit
    Test.@test decision.graph_source == :substitution
    Test.@test decision.raw_weighted_graph === nothing
    Test.@test decision.cleanup["graph_cleanup_status"] ==
               "skipped_weighted_memory_limit"
    # The telemetry walk runs with collection enabled, so it may undercount.
    Test.@test 0 < decision.cleanup["measured_graph_bytes"] <= graph_bytes
    Test.@test decision.cleanup["projected_graph_variants"] == 2

    raw_oom_builder = IndelOOMWeightedGraphBuilder()
    raw_oom_decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        graph,
        k,
        hard,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        weighted_graph_builder = raw_oom_builder,
    )
    Test.@test raw_oom_builder.calls == 1
    Test.@test !raw_oom_decision.admitted
    Test.@test raw_oom_decision.decision_reason ==
               :weighted_graph_out_of_memory
    Test.@test raw_oom_decision.raw_weighted_graph === nothing
    Test.@test raw_oom_decision.admitted_windows == 0
    Test.@test raw_oom_decision.rejected_windows == raw_oom_decision.requested
    Test.@test all(
        source == :substitution
        for source in values(raw_oom_decision.window_sources[1])
    )
    Test.@test raw_oom_decision.cleanup["graph_cleanup_status"] ==
               "weighted_out_of_memory"

    telemetry = Dict{Symbol, Any}()
    result = Mycelia.improve_read_set_likelihood(
        FASTX.FASTQ.Record[read],
        graph,
        k;
        graph_mode = :singlestrand,
        hard_vertices = hard,
        windowed_decode = true,
        indel_params = indel_classifier_params(),
        indel_schedule = :frontier_budgeted,
        rung_telemetry = telemetry,
        memory_limit = 1,
    )
    # Memory fallback disables this pass operationally but is not a low-k
    # density/floor gate, so it must not populate decode_gated_rungs upstream.
    Test.@test !result[5]
    Test.@test telemetry[:requested] == 1
    Test.@test telemetry[:attempted] == 0
    Test.@test telemetry[:completed] == 0
    Test.@test telemetry[:substitution_decode_memory_gated]
end

Test.@testset "Measured graph variants admit an affordable finite budget" begin
    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 80)
    read = indel_classifier_fastq("finite_memory_admitted", sequence)
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    graph_bytes = Mycelia._indel_graph_memory_bytes(graph)

    Base.GC.gc()
    live_bytes = Int(Base.gc_live_bytes())
    Test.@test !Mycelia._indel_graph_variants_fit_memory(
        graph, 2, live_bytes + graph_bytes - 1)

    Base.GC.gc()
    live_bytes = Int(Base.gc_live_bytes())
    finite_budget = live_bytes + graph_bytes + 64_000_000
    Test.@test Mycelia._indel_graph_variants_fit_memory(
        graph, 2, finite_budget)

    hard = Set(MetaGraphsNext.labels(graph))
    decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        graph,
        k,
        hard,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        memory_limit = finite_budget,
    )
    Test.@test decision.admitted
    Test.@test decision.raw_weighted_graph !== nothing
end

Test.@testset "Private cleaning rescues a rejected frontier" begin
    k = 7
    backbone =
        "GCAGAAACTCAGTTTCCCTGGGGGTACACACGTAGGCGATTAGGAGTAATGGAGTAACGAAGCGAGCCCATGAGCATGTCGCTAAATTAC"
    error_tips = [
        "GCAGAAACTCAGTTTCCCTGGGACGCAGAGGTGGAGTG",
        "GCAGAAACTCAGTTTCCCTGGGGGTACACACGTAGGCGATAACGACTGCTACTTTC",
        "GCAGAAACTCAGTTTCCCTGGGGGTACACACGTAGGCGATTAGGAGTAATGGAGTAACACGGTTACTTAAGTGA",
    ]

    records = FASTX.FASTQ.Record[
        indel_classifier_fastq("backbone_$index", backbone)
        for index in 1:8
    ]
    for (tip_index, tip) in enumerate(error_tips)
        for replicate in 1:2
            push!(
                records,
                indel_classifier_fastq(
                    "tip_$(tip_index)_$(replicate)",
                    tip,
                ),
            )
        end
    end

    raw_graph = Mycelia.Rhizomorph.build_qualmer_graph(
        records,
        k;
        mode = :singlestrand,
    )
    read = indel_classifier_fastq("cleaning_rescue", backbone)
    observations = indel_classifier_observations(read, k)
    config = Mycelia._indel_probe_config(
        indel_classifier_params(),
        :singlestrand,
    )

    raw_labels_before = Set(MetaGraphsNext.labels(raw_graph))
    raw_edges_before = Set(MetaGraphsNext.edge_labels(raw_graph))
    raw_summary = Mycelia._indel_frontier_graph_summary(raw_graph)
    raw_full = Mycelia._probe_indel_frontier(
        raw_graph,
        observations,
        :DNA;
        config = config,
        strand_mode = :singlestrand,
        work_limit = typemax(Int),
        graph_summary = raw_summary,
    )

    cleaned_preview = deepcopy(raw_graph)
    cleanup_preview = Mycelia.Rhizomorph.clean_corrector_graph!(
        cleaned_preview;
        k = k,
    )
    cleaned_summary = Mycelia._indel_frontier_graph_summary(cleaned_preview)
    cleaned_full = Mycelia._probe_indel_frontier(
        cleaned_preview,
        observations,
        :DNA;
        config = config,
        strand_mode = :singlestrand,
        work_limit = typemax(Int),
        graph_summary = cleaned_summary,
    )

    Test.@test cleanup_preview["graph_cleanup_tips_removed"] > 0
    Test.@test cleaned_summary.vertex_count < raw_summary.vertex_count
    Test.@test cleaned_summary.branch_vertices < raw_summary.branch_vertices
    Test.@test cleaned_full.reason == :complete
    Test.@test cleaned_full.completed_columns == length(observations)
    Test.@test cleaned_full.frontier_work < raw_full.frontier_work

    # The admission boundary depends only on measured topology/frontier work.
    work_limit = cleaned_full.frontier_work
    hard_vertices = Set(MetaGraphsNext.labels(raw_graph))
    decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        raw_graph,
        k,
        hard_vertices,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        work_limit = work_limit,
    )

    raw_metric = only(decision.raw_metrics)
    cleaned_metric = only(decision.cleaned_metrics)
    Test.@test raw_metric[:reason] == :work_limit
    Test.@test !raw_metric[:admitted]
    Test.@test raw_metric[:completed_columns] < raw_metric[:window_length]
    Test.@test cleaned_metric[:reason] == :complete
    Test.@test cleaned_metric[:admitted]
    Test.@test cleaned_metric[:completed_columns] ==
               cleaned_metric[:window_length]
    Test.@test cleaned_metric[:frontier_work] <= work_limit

    Test.@test decision.requested == 1
    Test.@test decision.admitted_windows == 1
    Test.@test decision.rejected_windows == 0
    Test.@test decision.admitted
    Test.@test decision.graph_source == :cleaned
    Test.@test decision.decision_reason == :cleaned_frontier_affordable
    Test.@test only(values(decision.window_sources[1])) == :cleaned
    Test.@test decision.raw_weighted_graph === nothing
    Test.@test decision.cleaned_graph !== nothing
    Test.@test decision.cleaned_weighted_graph !== nothing

    # This fixture is the ONLY one with a populated cleaned histogram beside a
    # non-zero `cleaned_evaluated`. Everywhere else `cleaned_causes` is empty and
    # `sum(values(causes)) == cleaned_evaluated` reduces to `0 == 0`, which an
    # entirely missing recording call would also satisfy. Pinning both sides here
    # is what actually covers `_record_indel_frontier_cause!` on the cleaned pass.
    Test.@test decision.raw_evaluated == 1
    Test.@test decision.raw_causes == Dict(:probe_work_limit => 1)
    Test.@test decision.cleaned_evaluated == 1
    Test.@test !Base.isempty(decision.cleaned_causes)
    Test.@test decision.cleaned_causes == Dict(:admitted => 1)
    Test.@test Base.sum(Base.values(decision.cleaned_causes)) ==
               decision.cleaned_evaluated
    Test.@test decision.raw_work_summary[:count] == decision.raw_evaluated
    Test.@test decision.cleaned_work_summary[:count] ==
               decision.cleaned_evaluated
    Test.@test decision.cleaned_work_summary[:max] <= work_limit
    indel_assert_cause_matches_admission(decision, work_limit)

    decoded = Mycelia.correct_observations(
        decision.cleaned_graph,
        [observations];
        config = config,
        weighted_graph = decision.cleaned_weighted_graph,
    )
    decoded_path = only(decoded.paths)
    diagnostics = decoded_path.diagnostics
    Test.@test decoded_path.path !== nothing
    Test.@test diagnostics[:algorithm] == :viterbi_indel_pair_hmm
    Test.@test diagnostics[:completed_columns] == length(observations)
    Test.@test !diagnostics[:truncated]
    Test.@test length(only(decoded.corrected_observations)) ==
               length(observations)

    cleaning_oom = IndelOOMGraphCleaner()
    cleaning_builder = IndelOOMWeightedGraphBuilder()
    cleaning_oom_decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        raw_graph,
        k,
        hard_vertices,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        work_limit = work_limit,
        clean_graph! = cleaning_oom,
        weighted_graph_builder = cleaning_builder,
    )
    Test.@test cleaning_oom.calls == 1
    Test.@test cleaning_builder.calls == 0
    Test.@test !cleaning_oom_decision.admitted
    Test.@test cleaning_oom_decision.decision_reason ==
               :cleaning_out_of_memory
    Test.@test cleaning_oom_decision.cleaned_graph === nothing
    Test.@test cleaning_oom_decision.cleaned_weighted_graph === nothing
    Test.@test only(values(cleaning_oom_decision.window_sources[1])) ==
               :substitution
    Test.@test cleaning_oom_decision.cleanup["graph_cleanup_status"] ==
               "out_of_memory"
    Test.@test cleaning_oom_decision.cleanup["graph_cleanup_error_type"] ==
               "OutOfMemoryError"
    indel_assert_cleaned_diagnostics_reset(cleaning_oom_decision)

    # The same fixture is raw-rejected but cleaning-admitted. A throwing builder
    # therefore reaches the cleaned-weighted allocation, not the raw or pass-level
    # allocation branch.
    cleaned_oom_builder = IndelOOMWeightedGraphBuilder()
    cleaned_oom_decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[read],
        raw_graph,
        k,
        hard_vertices,
        Bool[false],
        indel_classifier_params(),
        :singlestrand;
        work_limit = work_limit,
        weighted_graph_builder = cleaned_oom_builder,
    )
    Test.@test cleaned_oom_builder.calls == 1
    Test.@test !cleaned_oom_decision.admitted
    Test.@test cleaned_oom_decision.decision_reason ==
               :cleaning_out_of_memory
    Test.@test cleaned_oom_decision.cleaned_graph === nothing
    Test.@test cleaned_oom_decision.cleaned_weighted_graph === nothing
    Test.@test only(values(cleaned_oom_decision.window_sources[1])) ==
               :substitution
    Test.@test cleaned_oom_decision.cleanup["graph_cleanup_status"] ==
               "out_of_memory"
    Test.@test cleaned_oom_decision.cleanup["graph_cleanup_error_type"] ==
               "OutOfMemoryError"
    # The throw happens in `weighted_graph_builder(cleaned_graph)`, i.e. AFTER
    # the per-window cleaning loop has already recorded a cause and a work value
    # for this fixture's single window. Without the reset in the OOM handler the
    # returned tuple would publish a populated `cleaned_causes` beside
    # `cleaned_evaluated = 0` -- a histogram that cannot sum to its own counter.
    # These assertions are what make that reset load-bearing rather than
    # decorative: the pre-existing checks below only look at the graphs, the
    # window sources and two cleanup strings.
    indel_assert_cleaned_diagnostics_reset(cleaned_oom_decision)

    # Scheduler cleanup operated only on its private graph.
    Test.@test Set(MetaGraphsNext.labels(raw_graph)) == raw_labels_before
    Test.@test Set(MetaGraphsNext.edge_labels(raw_graph)) == raw_edges_before
end

Test.@testset "clean_corrector_graph! includes support-two tips" begin
    k = 7
    backbone =
        "GCAGAAACTCAGTTTCCCTGGGGGTACACACGTAGGCGATTAGGAGTAATGGAGTAACGAAGCGAGCCCATGAGCATGTCGCTAAATTAC"
    support_two_tip =
        "GCAGAAACTCAGTTTCCCTGGGACGCAGAGGTGGAGTG"
    support_three_tip =
        "GCAGAAACTCAGTTTCCCTGGGGGTACACACGTAGGCGATTAGGAGTAATGGAGTAACACGGTTACTTAAGTGA"

    records = FASTX.FASTQ.Record[
        indel_classifier_fastq("backbone_$index", backbone)
        for index in 1:8
    ]
    append!(
        records,
        [
            indel_classifier_fastq("support_two_$index", support_two_tip)
            for index in 1:2
        ],
    )
    append!(
        records,
        [
            indel_classifier_fastq(
                "support_three_$index",
                support_three_tip,
            )
            for index in 1:3
        ],
    )

    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        records,
        k;
        mode = :singlestrand,
    )
    support_two_label = Kmers.DNAKmer{k}("AGAGGTG")
    support_three_label = Kmers.DNAKmer{k}("TTAAGTG")
    Test.@test Mycelia.Rhizomorph.count_evidence(
        graph[support_two_label],
    ) == 2
    Test.@test Mycelia.Rhizomorph.count_evidence(
        graph[support_three_label],
    ) == 3

    below_boundary = deepcopy(graph)
    below_stats = Mycelia.Rhizomorph.clean_corrector_graph!(
        below_boundary;
        k = k,
        max_tip_support = 1,
        collapse_bubbles = false,
        prune_components = false,
    )
    Test.@test below_stats["graph_cleanup_tips_removed"] == 0
    Test.@test haskey(below_boundary, support_two_label)
    Test.@test haskey(below_boundary, support_three_label)

    at_boundary = deepcopy(graph)
    boundary_stats = Mycelia.Rhizomorph.clean_corrector_graph!(
        at_boundary;
        k = k,
        max_tip_support = 2,
        collapse_bubbles = false,
        prune_components = false,
    )
    Test.@test boundary_stats["graph_cleanup_tips_removed"] > 0
    Test.@test !haskey(at_boundary, support_two_label)
    Test.@test haskey(at_boundary, support_three_label)
end

# ---------------------------------------------------------------------------
# Rejection-cause diagnostics (td-jt7r). The scheduler only samples the first 64
# per-window metrics per rung, so a rejection breakdown read off those samples is
# a biased prefix. These tests pin the exact histograms and order statistics that
# replace it, plus the pure classifier they are built from.
# ---------------------------------------------------------------------------

function indel_cause_metric(;
        anchored::Bool = true,
        reason::Symbol = :complete,
        completed_columns::Int = 16,
        window_length::Int = 16,
        frontier_work::Int = 32,
)::Dict{Symbol, Any}
    return Dict{Symbol, Any}(
        :anchored => anchored,
        :reason => reason,
        :completed_columns => completed_columns,
        :window_length => window_length,
        :frontier_work => frontier_work,
    )
end

Test.@testset "Frontier rejection classifier mirrors the admission chain" begin
    work_limit = Mycelia._DEFAULT_INDEL_FRONTIER_WORK_LIMIT

    # One case per outcome, in the order of `_indel_frontier_admitted`'s `&&`
    # chain: anchored -> reason == :complete -> completed_columns ==
    # window_length -> frontier_work <= work_limit.
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(), work_limit) == :admitted
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(
            anchored = false,
            reason = :unanchored_start,
            completed_columns = 0,
            frontier_work = 0,
        ),
        work_limit,
    ) == :unanchored
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(
            reason = :work_limit,
            completed_columns = 3,
            frontier_work = work_limit + 1,
        ),
        work_limit,
    ) == :probe_work_limit
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(reason = :frontier_exhausted, completed_columns = 3),
        work_limit,
    ) == :probe_frontier_exhausted
    Test.@test Mycelia._indel_frontier_rejection_cause(
        Dict{Symbol, Any}(:anchored => false, :reason => :encode_error),
        work_limit,
    ) == :probe_encode_error
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(completed_columns = 3), work_limit) ==
               :partial_columns
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(frontier_work = work_limit + 1), work_limit) ==
               :work_limit_exceeded

    # Short-circuit priority: an earlier failing conjunct wins outright, so a
    # window that is simultaneously unanchored, incomplete and over budget is
    # attributed to the anchor, which is what actually rejected it.
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(
            anchored = false,
            reason = :work_limit,
            completed_columns = 0,
            frontier_work = work_limit + 1,
        ),
        work_limit,
    ) == :unanchored
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(
            reason = :frontier_exhausted,
            completed_columns = 3,
            frontier_work = work_limit + 1,
        ),
        work_limit,
    ) == :probe_frontier_exhausted
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(
            completed_columns = 3, frontier_work = work_limit + 1),
        work_limit,
    ) == :partial_columns

    # `:encode_error` is a harness sentinel whose `anchored = false` is synthetic
    # (the probe never ran), so it must NOT be absorbed into `:unanchored`.
    Test.@test Mycelia._indel_frontier_rejection_cause(
        Dict{Symbol, Any}(:anchored => false, :reason => :encode_error),
        work_limit,
    ) != :unanchored

    # The classifier agrees with the predicate it mirrors, so the histogram
    # reconciles with the admission counters rather than merely resembling them.
    # `_indel_frontier_admitted` is called directly here -- NOT re-implemented --
    # so adding, removing or reordering a conjunct in it breaks this loop. The
    # two functions differ only in access style (`metrics.anchored` vs the
    # metric dictionary the classifier consumes), so the NamedTuple below is a
    # representation shim, not a second copy of the rule.
    for metric in (
            indel_cause_metric(),
            indel_cause_metric(completed_columns = 3),
            indel_cause_metric(frontier_work = work_limit + 1),
            indel_cause_metric(anchored = false, reason = :unanchored_start),
            indel_cause_metric(reason = :frontier_exhausted),
            indel_cause_metric(reason = :no_start_state),
    )
        Test.@test (Mycelia._indel_frontier_rejection_cause(
            metric, work_limit) == :admitted) ==
                   Mycelia._indel_frontier_admitted((; metric...), work_limit)
    end

    # Extending the pre-anchor set must not disturb the equivalence either: all
    # three pre-anchor reasons carry `anchored = false`, so the real predicate
    # rejects them and the classifier must never answer `:admitted`.
    for reason in (:empty_graph, :empty_observation, :unanchored_start)
        metric = indel_cause_metric(
            anchored = false,
            reason = reason,
            completed_columns = 0,
            frontier_work = 0,
        )
        Test.@test !Mycelia._indel_frontier_admitted((; metric...), work_limit)
        Test.@test Mycelia._indel_frontier_rejection_cause(
            metric, work_limit) != :admitted
    end

    # `:unanchored` is a LITERAL anchor finding, not a union bucket. Three probe
    # reasons besides `:unanchored_start` carry `anchored = false`
    # (`viterbi-next.jl` returns `:empty_graph` and `:empty_observation` from
    # structural pre-checks before the start-vertex lookup, and
    # `_probe_indel_window_metric` synthesizes `:encode_error`), so each is
    # classified ahead of the anchor conjunct and keeps its own bucket.
    for (reason, cause) in (
            (:encode_error, :probe_encode_error),
            (:empty_graph, :probe_empty_graph),
            (:empty_observation, :probe_empty_observation),
    )
        Test.@test Mycelia._indel_frontier_rejection_cause(
            indel_cause_metric(
                anchored = false,
                reason = reason,
                completed_columns = 0,
                frontier_work = 0,
            ),
            work_limit,
        ) == cause
        Test.@test reason in Mycelia._INDEL_FRONTIER_PRE_ANCHOR_REASONS
    end
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(
            anchored = false,
            reason = :unanchored_start,
            completed_columns = 0,
            frontier_work = 0,
        ),
        work_limit,
    ) == :unanchored
    Test.@test !(:unanchored_start in
                 Mycelia._INDEL_FRONTIER_PRE_ANCHOR_REASONS)
    # `:no_start_state` is the one probe reason that carries `anchored = true`,
    # so it must survive as its own bucket rather than collapsing either way.
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(reason = :no_start_state, completed_columns = 0),
        work_limit,
    ) == :probe_no_start_state

    # Every emitted cause is in the persisted taxonomy, and an unknown probe
    # reason degrades to `:probe_unknown` instead of silently mapping onto a
    # real bucket.
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(reason = :not_a_real_reason), work_limit) ==
               :probe_unknown
    # Every member of the persisted taxonomy, not a subset: the previous list
    # covered 8 of 12 and happened to omit exactly the four the anchor bucket
    # was hiding.
    expected_causes = Base.Set{Symbol}((
        :admitted,
        :unanchored,
        :partial_columns,
        :work_limit_exceeded,
        :probe_unknown,
        :probe_encode_error,
        :probe_empty_graph,
        :probe_empty_observation,
        :probe_unanchored_start,
        :probe_no_start_state,
        :probe_work_limit,
        :probe_frontier_exhausted,
    ))
    Test.@test Mycelia._INDEL_FRONTIER_REJECTION_CAUSES == expected_causes
    Test.@test Base.length(Mycelia._INDEL_FRONTIER_REJECTION_CAUSES) == 12
    for cause in expected_causes
        Test.@test cause in Mycelia._INDEL_FRONTIER_REJECTION_CAUSES
        Test.@test Base.haskey(
            Mycelia._INDEL_FRONTIER_REJECTION_CAUSE_NAMES, Base.string(cause))
    end
    # `:probe_unanchored_start` is structurally unreachable: that reason is
    # absorbed by `:unanchored`, which is the more informative name for it. It
    # stays in the persisted taxonomy so a checkpoint written by a build that
    # classified it differently still round-trips.
    Test.@test Mycelia._indel_frontier_rejection_cause(
        indel_cause_metric(reason = :unanchored_start, completed_columns = 3),
        work_limit,
    ) == :probe_unanchored_start
end

Test.@testset "Frontier work summary reports exact order statistics" begin
    empty_summary = Mycelia._indel_frontier_work_summary(Int[])
    Test.@test Base.Set(Base.keys(empty_summary)) ==
               Base.Set(Mycelia._INDEL_FRONTIER_WORK_SUMMARY_KEYS)
    Test.@test Base.all(value == 0 for value in Base.values(empty_summary))

    summary = Mycelia._indel_frontier_work_summary(Base.collect(1:100))
    Test.@test summary[:count] == 100
    Test.@test summary[:min] == 1
    Test.@test summary[:p50] == 50
    Test.@test summary[:p90] == 90
    Test.@test summary[:p99] == 99
    Test.@test summary[:max] == 100

    # Nearest-rank returns observed samples, so monotonicity is structural and
    # the statistics survive an unsorted input unchanged.
    shuffled = Mycelia._indel_frontier_work_summary([7, 1, 9, 3, 5])
    Test.@test shuffled == Mycelia._indel_frontier_work_summary([1, 3, 5, 7, 9])
    Test.@test shuffled[:min] <= shuffled[:p50] <= shuffled[:p90] <=
               shuffled[:p99] <= shuffled[:max]
    singleton = Mycelia._indel_frontier_work_summary([42])
    Test.@test Base.all(
        singleton[key] == 42
        for key in (:min, :p50, :p90, :p99, :max)
    )
    Test.@test singleton[:count] == 1

    # Profile-disabled rungs (Illumina) carry the containers but never populate
    # them, so nothing downstream has to special-case a missing field.
    for profile_requested in (false, true)
        telemetry = Mycelia._empty_indel_rung_telemetry(profile_requested)
        for key in (
                :raw_frontier_rejection_causes,
                :cleaned_frontier_rejection_causes,
        )
            Test.@test Base.haskey(telemetry, key)
            Test.@test Base.isempty(telemetry[key])
        end
        # ONE "no work data" encoding. A profile-disabled rung and the
        # `:no_candidate_windows` scheduler path must agree byte for byte, so
        # `summary[:count]` is TOTAL over every producer rather than a
        # `KeyError` on one shape and a `0` on the other.
        for key in (:raw_frontier_work_summary, :cleaned_frontier_work_summary)
            Test.@test Base.haskey(telemetry, key)
            Test.@test telemetry[key] ==
                       Mycelia._indel_frontier_work_summary(Int[])
            Test.@test Base.Set(Base.keys(telemetry[key])) ==
                       Base.Set(Mycelia._INDEL_FRONTIER_WORK_SUMMARY_KEYS)
            Test.@test telemetry[key][:count] == 0
        end
    end
end

Test.@testset "Frontier rejection histograms are exact, not sampled" begin
    work_limit = Mycelia._DEFAULT_INDEL_FRONTIER_WORK_LIMIT

    # Maximally-branching 64-vertex DNA k=3 graph: the probe aborts on the work
    # budget, so the modal cause must be the probe-side `:work_limit` abort.
    alphabet = Base.collect("ACGT")
    branch_records = FASTX.FASTQ.Record[]
    for a in alphabet, b in alphabet, c in alphabet, d in alphabet
        sequence = Base.string(a, b, c, d)
        Base.push!(
            branch_records,
            indel_classifier_fastq(
                "cause_branch_$(Base.length(branch_records) + 1)", sequence),
        )
    end
    branch_graph = Mycelia.Rhizomorph.build_qualmer_graph(
        branch_records, 3; mode = :singlestrand)
    branch_cycle = indel_classifier_de_bruijn_sequence(3)
    branch_sequence = Base.first(
        Base.repeat(branch_cycle, Base.cld(500, Base.length(branch_cycle))), 500)
    branch_read = indel_classifier_fastq("cause_branch_probe", branch_sequence)
    Test.@test Graphs.nv(branch_graph.graph) == 64

    branch_decision = Mycelia._evaluate_indel_frontier_schedule(
        FASTX.FASTQ.Record[branch_read],
        branch_graph,
        3,
        Base.Set(MetaGraphsNext.labels(branch_graph)),
        Bool[false],
        indel_classifier_params(),
        :singlestrand,
    )
    Test.@test branch_decision.admitted_windows == 0
    Test.@test branch_decision.rejected_windows > 0
    Test.@test branch_decision.raw_causes[:probe_work_limit] > 0
    Test.@test Base.sum(Base.values(branch_decision.raw_causes)) ==
               branch_decision.raw_evaluated
    Test.@test Base.get(branch_decision.raw_causes, :admitted, 0) == 0
    # A NON-EMPTY cleaned histogram beside a NON-ZERO counter. Without these two
    # the identity above is satisfied by `0 == 0`, i.e. by a collector that
    # never ran at all.
    Test.@test branch_decision.cleaned_evaluated > 0
    Test.@test !Base.isempty(branch_decision.cleaned_causes)
    Test.@test Base.sum(Base.values(branch_decision.cleaned_causes)) ==
               branch_decision.cleaned_evaluated
    Test.@test Base.all(
        cause in Mycelia._INDEL_FRONTIER_REJECTION_CAUSES
        for cause in Base.keys(branch_decision.raw_causes)
    )
    # The scheduler's own budget is the binding constraint here, which is only
    # visible because the statistics are exact rather than prefix-sampled.
    Test.@test branch_decision.raw_work_summary[:count] ==
               branch_decision.raw_evaluated
    Test.@test branch_decision.raw_work_summary[:max] > work_limit
    Test.@test branch_decision.raw_evaluated > 0
    Test.@test !Base.isempty(branch_decision.raw_causes)
    # The two defensive buckets are unreachable from a real probe (`:complete`
    # already implies both conjuncts), so their presence would signal a broken
    # probe-kernel invariant rather than an ordinary rejection.
    Test.@test !Base.haskey(branch_decision.raw_causes, :partial_columns)
    Test.@test !Base.haskey(branch_decision.raw_causes, :work_limit_exceeded)
    indel_assert_cause_matches_admission(branch_decision, work_limit)

    # Long linear graph: every window is affordable, so `:admitted` dominates and
    # no observed `frontier_work` may exceed the budget. The read set is sized to
    # produce MORE windows than `_INDEL_FRONTIER_TELEMETRY_SAMPLE_LIMIT`, which is
    # the regime a prefix-sampled breakdown could not describe.
    linear_cycle = indel_classifier_de_bruijn_sequence(7)
    linear_sequence = Base.first(linear_cycle, 10_007)
    linear_reference = indel_classifier_fastq("cause_linear", linear_sequence)
    linear_graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[linear_reference], 7; mode = :singlestrand)
    linear_reads = FASTX.FASTQ.Record[
        indel_classifier_fastq(
            "cause_linear_$(offset)",
            linear_sequence[offset:(offset + 299)],
        )
        for offset in 1:100:7_001
    ]
    linear_decision = Mycelia._evaluate_indel_frontier_schedule(
        linear_reads,
        linear_graph,
        7,
        Base.Set(MetaGraphsNext.labels(linear_graph)),
        Base.fill(false, Base.length(linear_reads)),
        indel_classifier_params(),
        :singlestrand,
    )
    Test.@test linear_decision.admitted
    Test.@test linear_decision.rejected_windows == 0
    Test.@test linear_decision.cleaned_evaluated == 0
    Test.@test linear_decision.raw_causes[:admitted] ==
               linear_decision.admitted_windows
    Test.@test Base.length(linear_decision.raw_causes) == 1
    Test.@test Base.sum(Base.values(linear_decision.raw_causes)) ==
               linear_decision.raw_evaluated
    # With no cleaning pass, every requested window is classified exactly once.
    Test.@test Base.sum(Base.values(linear_decision.raw_causes)) ==
               linear_decision.admitted_windows +
               linear_decision.rejected_windows
    Test.@test Base.isempty(linear_decision.cleaned_causes)

    linear_summary = linear_decision.raw_work_summary
    Test.@test linear_summary[:count] == linear_decision.raw_evaluated
    Test.@test linear_summary[:max] <= work_limit
    Test.@test linear_summary[:min] <= linear_summary[:p50] <=
               linear_summary[:p90] <= linear_summary[:p99] <=
               linear_summary[:max]

    # The histogram is exact even when the rung produces more windows than the
    # 64-sample metric cap, which is precisely the regime the sampled breakdown
    # could not describe.
    Test.@test linear_decision.raw_evaluated >
               Mycelia._INDEL_FRONTIER_TELEMETRY_SAMPLE_LIMIT
    Test.@test Base.length(linear_decision.raw_metrics) ==
               Mycelia._INDEL_FRONTIER_TELEMETRY_SAMPLE_LIMIT
    Test.@test !Base.haskey(linear_decision.raw_causes, :partial_columns)
    Test.@test !Base.haskey(linear_decision.raw_causes, :work_limit_exceeded)
    indel_assert_cause_matches_admission(linear_decision, work_limit)
end

Test.@testset "Weighted memory limit after a partial raw frontier" begin
    # The SECOND `:weighted_graph_memory_limit` return site -- the one reached
    # after the cleaning stage rather than the all-raw-admitted early return.
    # Both tuples carry the four diagnostics fields; only the first site had a
    # test. Reaching this one needs SOME (not all) raw windows admitted, which
    # also makes it the only fixture whose raw histogram mixes `:admitted` with
    # a rejection bucket.
    k = 7
    sequence = Base.first(indel_classifier_de_bruijn_sequence(k), 400)
    reads = FASTX.FASTQ.Record[
        indel_classifier_fastq("partial_long", Base.first(sequence, 200)),
        indel_classifier_fastq("partial_short", Base.first(sequence, 40)),
    ]
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        reads, k; mode = :singlestrand)
    hard = Base.Set(MetaGraphsNext.labels(graph))
    skip_flags = Base.fill(false, Base.length(reads))

    # Calibrate against measured frontier work so the budget rejects exactly the
    # costliest window and admits the rest.
    calibration = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip_flags,
        indel_classifier_params(), :singlestrand)
    works = Base.sort(
        Int[metric[:frontier_work] for metric in calibration.raw_metrics])
    Test.@test Base.length(works) >= 2
    Test.@test works[Base.length(works) - 1] < works[Base.length(works)]
    work_limit = works[Base.length(works) - 1]

    graph_bytes = indel_summarysize_without_gc(graph)
    decision = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip_flags,
        indel_classifier_params(), :singlestrand;
        work_limit = work_limit,
        memory_limit = 2 * graph_bytes - 1,
    )

    Test.@test !decision.admitted
    Test.@test decision.decision_reason == :weighted_graph_memory_limit
    Test.@test decision.graph_source == :substitution
    Test.@test decision.raw_weighted_graph === nothing
    Test.@test decision.cleaned_graph === nothing
    Test.@test decision.admitted_windows == 0
    Test.@test decision.rejected_windows == decision.requested
    Test.@test decision.cleanup["graph_cleanup_status"] ==
               "skipped_weighted_memory_limit"
    Test.@test decision.cleanup["projected_graph_variants"] == 2

    # The four diagnostics fields on THIS tuple. The raw histogram reports what
    # the frontier actually found (a mix), even though the tuple forces
    # `admitted_windows = 0` because the weighted copy could not be allocated.
    Test.@test decision.raw_evaluated == Base.length(works)
    Test.@test Base.sum(Base.values(decision.raw_causes)) ==
               decision.raw_evaluated
    Test.@test decision.raw_causes[:admitted] == Base.length(works) - 1
    Test.@test decision.raw_causes[:probe_work_limit] == 1
    Test.@test !Base.haskey(decision.raw_causes, :partial_columns)
    Test.@test !Base.haskey(decision.raw_causes, :work_limit_exceeded)
    Test.@test decision.raw_work_summary[:count] == decision.raw_evaluated
    Test.@test decision.raw_work_summary[:min] <=
               decision.raw_work_summary[:p50] <=
               decision.raw_work_summary[:p90] <=
               decision.raw_work_summary[:p99] <=
               decision.raw_work_summary[:max]
    # The same limit skipped the cleaning stage, so the cleaned pair is at its
    # zero-filled default rather than absent.
    Test.@test decision.cleaned_evaluated == 0
    Test.@test Base.isempty(decision.cleaned_causes)
    Test.@test decision.cleaned_work_summary ==
               Mycelia._indel_frontier_work_summary(Int[])
    indel_assert_cause_matches_admission(decision, work_limit)
end

Test.@testset "Live heap alone proves an indel memory fit" begin
    # Pure rule: variants * live <= limit, without overflow.
    Test.@test Mycelia._indel_live_heap_proves_fit(2, 10, 20)
    Test.@test !Mycelia._indel_live_heap_proves_fit(2, 10, 19)
    Test.@test Mycelia._indel_live_heap_proves_fit(4, 5, 20)
    Test.@test !Mycelia._indel_live_heap_proves_fit(4, 6, 20)
    Test.@test Mycelia._indel_live_heap_proves_fit(1, 20, 20)
    Test.@test !Mycelia._indel_live_heap_proves_fit(2, typemax(Int), typemax(Int))
    Test.@test Mycelia._indel_live_heap_proves_fit(4, fld(typemax(Int), 4), typemax(Int))
    Test.@test !Mycelia._indel_live_heap_proves_fit(2, 10, 0)
    Test.@test !Mycelia._indel_live_heap_proves_fit(0, 10, 20)
    Test.@test !Mycelia._indel_live_heap_proves_fit(1, 0, 0)
    Test.@test !Mycelia._indel_live_heap_proves_fit(2, -1, 20)

    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 80)
    read = indel_classifier_fastq("live_heap_fit", sequence)
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    graph_bytes = Mycelia._indel_graph_memory_bytes(graph)
    Base.GC.gc()
    live_bytes = Int(Base.gc_live_bytes())

    # Sanity check of the assumption on a small qualmer graph; it does not
    # stress the assumption on large graphs.
    Test.@test graph_bytes <= live_bytes

    # Under a roomy limit the shortcut decides and the graph is never measured:
    # a measurement that throws must not be reached. Compile the call first and
    # leave 1 GiB of slack, so allocation between the reading and the call
    # cannot push the live heap past the shortcut.
    measure_must_not_run = _ -> error("graph measured despite the live-heap shortcut")
    Mycelia._indel_graph_variants_fit_memory(
        graph, 2, typemax(Int); measure_graph_bytes = measure_must_not_run)
    Base.GC.gc()
    live_bytes = Int(Base.gc_live_bytes())
    for variants in (2, 4)
        roomy_limit = variants * live_bytes + (1 << 30)
        Test.@test Mycelia._indel_live_heap_proves_fit(
            variants, live_bytes, roomy_limit)
        Test.@test Mycelia._indel_graph_variants_fit_memory(
            graph, variants, roomy_limit; measure_graph_bytes = measure_must_not_run)
        # The measured rule would also admit here.
        Test.@test Mycelia._indel_additional_graph_bytes(graph_bytes, variants) <=
                   roomy_limit - live_bytes
    end

    # Below the shortcut the graph is measured exactly once, and the measured
    # rule refuses a limit one byte under the requirement at the test's own
    # live-heap reading.
    Base.GC.gc()
    live_bytes = Int(Base.gc_live_bytes())
    tight_limit = live_bytes + graph_bytes - 1
    measurements = Ref(0)
    counting_measure = function (g)
        measurements[] += 1
        return Mycelia._indel_graph_memory_bytes(g)
    end
    Test.@test !Mycelia._indel_live_heap_proves_fit(2, live_bytes, tight_limit)
    Test.@test !Mycelia._indel_graph_variants_fit_memory(
        graph, 2, tight_limit; measure_graph_bytes = counting_measure)
    Test.@test measurements[] == 1

    # With the shortcut off, the measured rule admits when the measured graph
    # fits beside the live heap: a one-byte graph under a limit of 1.5x the live
    # heap. The margin on both sides absorbs a collection or allocation between
    # the reading and the call; the warm-up call compiles the stub's method
    # before the reading.
    one_byte_measure = function (g)
        measurements[] += 1
        return 1
    end
    Mycelia._indel_graph_variants_fit_memory(
        graph, 2, tight_limit; measure_graph_bytes = one_byte_measure)
    Base.GC.gc()
    live_bytes = Int(Base.gc_live_bytes())
    admit_limit = live_bytes + fld(live_bytes, 2)
    measurements[] = 0
    Test.@test !Mycelia._indel_live_heap_proves_fit(2, live_bytes, admit_limit)
    Test.@test Mycelia._indel_graph_variants_fit_memory(
        graph, 2, admit_limit; measure_graph_bytes = one_byte_measure)
    Test.@test measurements[] == 1
end

Test.@testset "Buffered frontier successors match the allocating form" begin
    degree = 50
    graph = indel_frontier_high_degree_graph(degree)
    successor_index = Mycelia._indel_frontier_successor_index(graph)
    cell = Mycelia._IndelFrontierCell(
        "root", Mycelia.Rhizomorph.Forward, :M, 0, 0)
    reference = Mycelia._indel_frontier_successors(
        successor_index, cell, typemax(Int))
    # Order pinned independently of the code under test: the fixture adds
    # target_1 ... target_degree in that order, and the index keeps it.
    Test.@test reference.successors ==
               [("target_$index", Mycelia.Rhizomorph.Forward) for index in 1:degree]

    # A buffer still holding an earlier expansion is emptied and refilled with
    # the same successors, in the same order, as a fresh allocation.
    buffer = copy(reference.successors)
    push!(buffer, first(reference.successors))
    for limit in (0, 1, 3, degree - 1, degree, degree + 1, typemax(Int))
        overflowed = Mycelia._indel_frontier_successors!(
            buffer, successor_index, cell, limit)
        Test.@test overflowed == (limit < degree)
        Test.@test buffer == reference.successors[1:min(limit, degree)]
    end

    # A directed graph indexes every vertex, so a target has an empty entry.
    leaf = Mycelia._IndelFrontierCell(
        "target_1", Mycelia.Rhizomorph.Forward, :M, 0, 0)
    Test.@test haskey(successor_index.outgoing, "target_1")
    buffer = copy(reference.successors)
    Test.@test !Mycelia._indel_frontier_successors!(
        buffer, successor_index, leaf, typemax(Int))
    Test.@test isempty(buffer)

    # No strand-compatible pair: the filter skips every edge, at any limit.
    reverse_cell = Mycelia._IndelFrontierCell(
        "root", Mycelia.Rhizomorph.Reverse, :M, 0, 0)
    for limit in (0, 1, typemax(Int))
        buffer = copy(reference.successors)
        Test.@test !Mycelia._indel_frontier_successors!(
            buffer, successor_index, reverse_cell, limit)
        Test.@test isempty(buffer)
    end

    buffer = copy(reference.successors)
    indel_frontier_test_throws_message(
        () -> Mycelia._indel_frontier_successors!(
            buffer, successor_index, cell, -1),
        ArgumentError,
        "maximum_successors must be non-negative",
    )
    Test.@test buffer == reference.successors
end

Test.@testset "Buffered frontier successors on a mixed-strand vertex" begin
    graph = MetaGraphsNext.MetaGraph(
        Graphs.DiGraph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.StrandWeightedEdgeData,
        weight_function = Mycelia.Rhizomorph.edge_data_weight,
        default_weight = 0.0,
    )
    for label in ("root", "forward_target", "reverse_target")
        graph[label] = nothing
    end
    graph["root", "forward_target"] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
        1.0, Mycelia.Rhizomorph.Forward, Mycelia.Rhizomorph.Forward)
    graph["root", "reverse_target"] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
        1.0, Mycelia.Rhizomorph.Reverse, Mycelia.Rhizomorph.Reverse)
    successor_index = Mycelia._indel_frontier_successor_index(graph)
    cell = Mycelia._IndelFrontierCell(
        "root", Mycelia.Rhizomorph.Forward, :M, 0, 0)
    # One compatible successor at a limit of one: the incompatible edge after it
    # is skipped by the strand filter and does not count as overflow.
    buffer = Tuple{String, Mycelia.Rhizomorph.StrandOrientation}[]
    Test.@test !Mycelia._indel_frontier_successors!(
        buffer, successor_index, cell, 1)
    Test.@test buffer == [("forward_target", Mycelia.Rhizomorph.Forward)]
    Test.@test Mycelia._indel_frontier_successors!(
        buffer, successor_index, cell, 0)
    Test.@test isempty(buffer)
end

Test.@testset "Buffered frontier successors on an unindexed vertex" begin
    graph = MetaGraphsNext.MetaGraph(
        Graphs.Graph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.StrandWeightedEdgeData,
        weight_function = Mycelia.Rhizomorph.edge_data_weight,
        default_weight = 0.0,
    )
    graph["left"] = nothing
    graph["right"] = nothing
    graph["left", "right"] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
        1.0,
        Mycelia.Rhizomorph.Forward,
        Mycelia.Rhizomorph.Reverse,
    )
    stored_source, stored_target = only(MetaGraphsNext.edge_labels(graph))
    successor_index = Mycelia._indel_frontier_successor_index(graph)
    # An undirected graph indexes only stored sources, so the target is a miss.
    Test.@test !haskey(successor_index.outgoing, stored_target)

    stale = [(stored_source, Mycelia.Rhizomorph.Forward)]
    for strand in (Mycelia.Rhizomorph.Forward, Mycelia.Rhizomorph.Reverse)
        cell = Mycelia._IndelFrontierCell(stored_target, strand, :M, 0, 0)
        buffer = copy(stale)
        Test.@test !Mycelia._indel_frontier_successors!(
            buffer, successor_index, cell, typemax(Int))
        Test.@test isempty(buffer)
    end

    # Start strands on a miss fall back to the configured strand.
    Test.@test Mycelia._indel_frontier_start_strands(
        successor_index, stored_target, :canonical,
        Mycelia.Rhizomorph.Forward) == [Mycelia.Rhizomorph.Forward]
    Test.@test Mycelia._indel_frontier_start_strands(
        successor_index, stored_target, :doublestrand,
        Mycelia.Rhizomorph.Forward) ==
               [Mycelia.Rhizomorph.Forward, Mycelia.Rhizomorph.Reverse]
end

Test.@testset "Indel frontier probe metrics on a branching graph match master" begin
    # Values printed by this same probe at master f90d06fe, before the successor
    # buffer was introduced, and reproduced unchanged after it. A layered graph
    # with converging paths and a 10% error model with insertions and deletions
    # exercises the M step and both deletion relaxations.
    graph = MetaGraphsNext.MetaGraph(
        Graphs.DiGraph();
        label_type = String,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.StrandWeightedEdgeData,
        weight_function = Mycelia.Rhizomorph.edge_data_weight,
        default_weight = 0.0,
    )
    edges = [
        ("root", "a1"), ("root", "a2"),
        ("a1", "b1"), ("a1", "b2"), ("a2", "b2"), ("a2", "b3"),
        ("b1", "c1"), ("b2", "c1"), ("b2", "c2"), ("b3", "c2"),
        ("c1", "d1"), ("c2", "d1"),
    ]
    for (source, target) in edges
        haskey(graph, source) || (graph[source] = nothing)
        haskey(graph, target) || (graph[target] = nothing)
        graph[source, target] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
            1.0, Mycelia.Rhizomorph.Forward, Mycelia.Rhizomorph.Forward)
    end
    config = Mycelia.ViterbiCorrectionConfig(
        error_rate = 0.10,
        strand_mode = :singlestrand,
        indel_moves = true,
        insertion_fraction = 0.30,
        deletion_fraction = 0.30,
        insertion_extend_probability = 0.10,
        deletion_extend_probability = 0.10,
        deletion_max_run = 3,
        max_insertion_run = 3,
        band_width = 4,
        beam_width = typemax(Int),
        target_vertex = nothing,
    )
    observation = ["root", "a1", "b2", "c1", "d1"]
    # (work_limit, reason, frontier_area, edge_expansions, peak_frontier,
    #  completed_columns, frontier_work)
    expected = [
        (typemax(Int), :complete, 131, 184, 42, 5, 315),
        (10, :work_limit, 8, 10, 8, 1, 18),
        (25, :work_limit, 8, 18, 8, 1, 26),
        (40, :work_limit, 8, 33, 8, 1, 41),
        (60, :work_limit, 27, 40, 19, 2, 67),
    ]
    for (work_limit, reason, area, expansions, peak, columns, work) in expected
        metrics = Mycelia._probe_indel_frontier(
            graph, observation, :TOKEN;
            config = config, strand_mode = :singlestrand, work_limit = work_limit)
        Test.@test metrics.reason == reason
        Test.@test metrics.frontier_area == area
        Test.@test metrics.edge_expansions == expansions
        Test.@test metrics.peak_frontier == peak
        Test.@test metrics.completed_columns == columns
        Test.@test metrics.frontier_work == work
    end
end

# A key type whose hashes collide heavily, so long probe chains reach the
# maximum-probe rehash path in `Base.Dict`.
struct IndelFrontierCollidingKey
    value::Int
end
Base.hash(key::IndelFrontierCollidingKey, seed::UInt) = hash(key.value % 7, seed)

# Apply the same pushes and filters to a `Base.Set` and to a reset
# `_IndelFrontierCellSet`, and record whether they iterate in the same order
# after every step.
function indel_frontier_set_trace_matches(
        set::Mycelia._IndelFrontierCellSet{K},
        batches::Vector{Vector{K}},
        keep,
)::Bool where {K}
    reference = Set{K}()
    Mycelia._reset_indel_frontier_set!(set)
    matches = true
    for (batch_index, batch) in enumerate(batches)
        for key in batch
            push!(reference, key)
            push!(set, key)
        end
        matches &= collect(reference) == collect(set)
        matches &= length(reference) == length(set)
        matches &= isempty(reference) == isempty(set)
        if isodd(batch_index)
            filter!(keep, reference)
            filter!(keep, set)
            matches &= collect(reference) == collect(set)
            matches &= length(reference) == length(set)
        end
    end
    return matches
end

Test.@testset "Frontier cell set iterates in Base.Set order" begin
    rng = StableRNGs.StableRNG(20261202)

    Test.@testset "integer keys with duplicates, filters and reuse" begin
        set = Mycelia._IndelFrontierCellSet{Int}()
        for trial in 1:40
            batches = [rand(rng, 1:5_000, rand(rng, 0:400)) for _ in 1:6]
            threshold = rand(rng, 1:5_000)
            Test.@test indel_frontier_set_trace_matches(
                set, batches, key -> key < threshold || iseven(key))
        end
    end

    Test.@testset "growth past 64000 entries" begin
        set = Mycelia._IndelFrontierCellSet{Int}()
        batches = [collect(1:70_000), rand(rng, 1:200_000, 30_000)]
        Test.@test indel_frontier_set_trace_matches(
            set, batches, key -> key % 3 != 0)
    end

    Test.@testset "colliding hashes reach the probe-limit rehash" begin
        set = Mycelia._IndelFrontierCellSet{IndelFrontierCollidingKey}()
        for _ in 1:10
            batches = [
                IndelFrontierCollidingKey.(rand(rng, 1:600, rand(rng, 1:300)))
                for _ in 1:4
            ]
            Test.@test indel_frontier_set_trace_matches(
                set, batches, key -> key.value % 5 != 0)
        end
    end

    Test.@testset "frontier cells" begin
        Cell = Mycelia._IndelFrontierCell{Kmers.DNAKmer{5}}
        kmers = [Kmers.DNAKmer{5}(BioSequences.randdnaseq(rng, 5)) for _ in 1:300]
        phases = (:M, :I, :D)
        strands = (Mycelia.Rhizomorph.Forward, Mycelia.Rhizomorph.Reverse)
        random_cell() = Cell(rand(rng, kmers), rand(rng, strands),
            rand(rng, phases), rand(rng, -3:3), rand(rng, 0:2))
        set = Mycelia._IndelFrontierCellSet{Cell}()
        for _ in 1:20
            batches = [[random_cell() for _ in 1:rand(rng, 0:800)] for _ in 1:5]
            Test.@test indel_frontier_set_trace_matches(
                set, batches, cell -> abs(cell.net_gap) <= 2)
        end
    end

    Test.@testset "pool hands out reset sets" begin
        pool = Mycelia._IndelFrontierSetPool{Int}()
        first_set = Mycelia._acquire_indel_frontier_set!(pool)
        for key in 1:1_000
            push!(first_set, key)
        end
        Mycelia._release_indel_frontier_set!(pool, first_set)
        reused = Mycelia._acquire_indel_frontier_set!(pool)
        Test.@test reused === first_set
        Test.@test isempty(reused)
        Test.@test collect(reused) == Int[]
        for key in (17, 3, 99, 3)
            push!(reused, key)
        end
        reference = Set{Int}([17, 3, 99, 3])
        Test.@test collect(reused) == collect(reference)

        # A probe that returned early still holds sets; reclaiming frees them.
        held = Mycelia._acquire_indel_frontier_set!(pool)
        Test.@test length(pool.in_use) == 2
        Mycelia._reclaim_indel_frontier_sets!(pool)
        Test.@test isempty(pool.in_use)
        Test.@test length(pool.free) == 2
        Test.@test any(set -> set === held, pool.free)
        double_release = try
            Mycelia._release_indel_frontier_set!(pool, held)
            nothing
        catch exception
            exception
        end
        Test.@test double_release isa ArgumentError
        Test.@test occursin("released twice", sprint(showerror, double_release))
    end
end

# Reads with substitution errors over a random genome, so the corrector graph
# carries tips and bubbles for cleaning to remove.
function indel_topology_copy_fixture(rng)
    genome = BioSequences.randdnaseq(rng, 400)
    records = FASTX.FASTQ.Record[]
    for read_index in 1:40
        start = rand(rng, 1:250)
        read = collect(String(genome[start:(start + 149)]))
        for position in eachindex(read)
            if rand(rng) < 0.02
                read[position] = rand(rng, setdiff(collect("ACGT"), [read[position]]))
            end
        end
        sequence = String(read)
        push!(records, FASTX.FASTQ.Record(
            "read_$(read_index)", sequence, repeat("I", length(sequence))))
    end
    return Mycelia.Rhizomorph.build_qualmer_graph(records, 11; mode = :doublestrand)
end

function indel_graph_layout(graph)
    return (
        labels = collect(MetaGraphsNext.labels(graph)),
        edge_labels = collect(MetaGraphsNext.edge_labels(graph)),
        vertex_keys = collect(keys(graph.vertex_properties)),
        vertex_codes = [first(value) for value in values(graph.vertex_properties)],
        edge_keys = collect(keys(graph.edge_data)),
        code_labels = collect(graph.vertex_labels),
        fadj = deepcopy(graph.graph.fadjlist),
        badj = deepcopy(graph.graph.badjlist),
    )
end

"""
Order-independent fingerprint of every vertex's and edge's evidence: observation
counts plus a hash of each entry's field values, with vectors hashed by content.
"""
function indel_graph_data_fingerprints(graph)
    entry_hash(entry) = hash(Tuple(
        (value = getfield(entry, name); value isa AbstractVector ? Tuple(value) : value)
        for name in fieldnames(typeof(entry))))
    function fingerprint(data)
        h = UInt(0)
        for (dataset, observations) in data.evidence,
            (observation, entries) in observations, entry in entries

            h ⊻= hash((dataset, observation, entry_hash(entry)))
        end
        return (Mycelia.Rhizomorph.count_total_observations(data), h)
    end
    vertices = Dict(label => fingerprint(graph[label])
                    for label in MetaGraphsNext.labels(graph))
    edges = Dict(edge => fingerprint(graph[edge...])
                 for edge in MetaGraphsNext.edge_labels(graph))
    return (vertices, edges)
end

Test.@testset "Corrector graph topology copy matches deepcopy" begin
    rng = StableRNGs.StableRNG(4012)
    raw = indel_topology_copy_fixture(rng)
    raw_layout = indel_graph_layout(raw)
    raw_data = indel_graph_data_fingerprints(raw)
    Test.@test Graphs.ne(raw) > Graphs.nv(raw)  # branching fixture

    copied = Mycelia.Rhizomorph._copy_graph_topology(raw)
    reference = deepcopy(raw)
    Test.@test typeof(copied) == typeof(raw)
    Test.@test indel_graph_layout(copied) == indel_graph_layout(reference)
    Test.@test all(label -> copied[label] === raw[label], MetaGraphsNext.labels(raw))
    Test.@test all(
        edge -> copied[edge...] === raw[edge...], MetaGraphsNext.edge_labels(raw))
    Test.@test copied.graph !== raw.graph
    Test.@test copied.graph.fadjlist !== raw.graph.fadjlist
    Test.@test copied.vertex_labels !== raw.vertex_labels

    copied_cleanup = Mycelia._clean_indel_frontier_graph!(copied, 11)
    reference_cleanup = Mycelia._clean_indel_frontier_graph!(reference, 11)
    Test.@test copied_cleanup == reference_cleanup
    Test.@test copied_cleanup["graph_cleanup_vertices_after"] <
               copied_cleanup["graph_cleanup_vertices_before"]
    Test.@test indel_graph_layout(copied) == indel_graph_layout(reference)
    # Cleaning the copy leaves the raw graph's topology and tables untouched.
    Test.@test indel_graph_layout(raw) == raw_layout
    # ...and its vertex and edge data, which the copy shares: cleaning only
    # deletes, so the evidence the raw graph reads is what it was before.
    Test.@test indel_graph_data_fingerprints(raw) == raw_data

    # Soft-EM weights resolve identically on shared and deep-copied edges.
    accumulator = Mycelia.Rhizomorph.SoftEdgeWeightAccumulator()
    for (index, edge) in enumerate(MetaGraphsNext.edge_labels(raw))
        isodd(index) || continue
        Mycelia.Rhizomorph.accumulate_path_probability!(
            accumulator, [edge], 0.25 * (index % 7))
    end
    weighted(cleaned) = Mycelia.Rhizomorph._with_soft_edge_weight_scope(
        raw, accumulator) do
        Mycelia.Rhizomorph._with_soft_edge_weight_scope(cleaned, accumulator) do
            Mycelia.build_correction_weighted_graph(cleaned)
        end
    end
    copied_weighted = weighted(copied)
    reference_weighted = weighted(reference)
    Test.@test collect(MetaGraphsNext.labels(copied_weighted)) ==
               collect(MetaGraphsNext.labels(reference_weighted))
    Test.@test collect(MetaGraphsNext.edge_labels(copied_weighted)) ==
               collect(MetaGraphsNext.edge_labels(reference_weighted))
    Test.@test all(MetaGraphsNext.edge_labels(reference_weighted)) do edge
        a = copied_weighted[edge...]
        b = reference_weighted[edge...]
        a.weight === b.weight && a.src_strand == b.src_strand &&
            a.dst_strand == b.dst_strand
    end

    # Positive control for the data check above: evidence added through the copy
    # changes the raw graph's fingerprint, because the data objects are shared.
    # (Last in this testset because it modifies the fixture.)
    label = first(MetaGraphsNext.labels(copied))
    dataset, observations = first(copied[label].evidence)
    entry = first(first(values(observations)))
    Mycelia.Rhizomorph.add_evidence!(
        copied[label], dataset, "topology_copy_control", entry)
    Test.@test indel_graph_data_fingerprints(raw) != raw_data
end

Test.@testset "A shared frontier set pool does not change probe metrics" begin
    # The branching fixture from the classifier testset: windows that complete,
    # windows that stop at the work limit, and an unanchored start.
    alphabet = collect("ACGT")
    records = FASTX.FASTQ.Record[]
    for a in alphabet, b in alphabet, c in alphabet, d in alphabet
        sequence = string(a, b, c, d)
        push!(records, indel_classifier_fastq("pool_$(length(records) + 1)", sequence))
    end
    graph = Mycelia.Rhizomorph.build_qualmer_graph(records, 3; mode = :singlestrand)
    cycle = indel_classifier_de_bruijn_sequence(3)
    long_sequence = first(repeat(cycle, cld(200, length(cycle))), 200)
    config = Mycelia._indel_probe_config(indel_classifier_params(), :singlestrand)
    pool = Mycelia._indel_frontier_set_pool(graph)
    summary = Mycelia._indel_frontier_graph_summary(graph)
    for (length_cut, work_limit) in [(200, 40), (12, typemax(Int)), (200, 2_000),
            (30, 300), (5, typemax(Int)), (200, 40)]
        observation = indel_classifier_observations(
            indel_classifier_fastq("pool_probe", first(long_sequence, length_cut)), 3)
        fresh = Mycelia._probe_indel_frontier(
            graph, observation, :DNA; config = config,
            strand_mode = :singlestrand, work_limit = work_limit)
        pooled = Mycelia._probe_indel_frontier(
            graph, observation, :DNA; config = config,
            strand_mode = :singlestrand, work_limit = work_limit,
            graph_summary = summary, frontier_pool = pool)
        Test.@test pooled == fresh
    end
    Test.@test !isempty(pool.free) || !isempty(pool.in_use)

    wrong_pool = Mycelia._IndelFrontierSetPool{Int}()
    observation = indel_classifier_observations(
        indel_classifier_fastq("pool_probe", first(long_sequence, 12)), 3)
    mismatch = try
        Mycelia._probe_indel_frontier(
            graph, observation, :DNA; config = config,
            strand_mode = :singlestrand, frontier_pool = wrong_pool)
        nothing
    catch exception
        exception
    end
    Test.@test mismatch isa ArgumentError
    Test.@test occursin("frontier_pool holds", sprint(showerror, mismatch))
end

# Read sequences whose lookup throws a chosen exception at chosen indices, so a
# probe fails with an exception that cannot be produced naturally in a test.
struct IndelProbeFailingReads
    sequence::BioSequences.LongDNA{4}
    failures::Dict{Int, Any}
end
Base.getindex(reads::IndelProbeFailingReads, index::Int) =
    haskey(reads.failures, index) ? throw(reads.failures[index]) : reads.sequence

Test.@testset "Threaded window probes match serial probes in order" begin
    alphabet = collect("ACGT")
    records = FASTX.FASTQ.Record[]
    for a in alphabet, b in alphabet, c in alphabet, d in alphabet
        push!(records, indel_classifier_fastq(
            "threaded_$(length(records) + 1)", string(a, b, c, d)))
    end
    graph = Mycelia.Rhizomorph.build_qualmer_graph(records, 3; mode = :singlestrand)
    cycle = indel_classifier_de_bruijn_sequence(3)
    sequence = BioSequences.LongDNA{4}(first(repeat(cycle, 20), 600))
    read_sequences = [sequence]
    # Windows that complete, stop at the work limit, or are too short to anchor.
    candidates = Tuple{Int, UnitRange{Int}}[]
    for start in 1:23:500, width in (4, 12, 40, 90)
        push!(candidates, (1, start:(start + width - 1)))
    end
    config = Mycelia._indel_probe_config(indel_classifier_params(), :singlestrand)
    summary = Mycelia._indel_frontier_graph_summary(graph)
    pools(n) = [Mycelia._indel_frontier_set_pool(graph) for _ in 1:n]
    selected = collect(1:2:length(candidates))
    admitted_flags = Bool[]
    work_limit = 2_000
    for limit in (40, 2_000, 1_000_000)
        serial = Mycelia._probe_indel_windows(graph, read_sequences, candidates,
            selected, 3, config, :singlestrand, limit, summary, pools(1))
        threaded = Mycelia._probe_indel_windows(graph, read_sequences, candidates,
            selected, 3, config, :singlestrand, limit, summary, pools(4))
        Test.@test length(serial) == length(selected)
        Test.@test threaded == serial
        append!(admitted_flags, last.(serial))
        for (position, index) in enumerate(selected)
            read_index, window = candidates[index]
            Test.@test serial[position] == Mycelia._probe_indel_window_metric(graph,
                read_sequences[read_index], window, 3, config, :singlestrand,
                limit, summary)
        end
    end
    # Both outcomes occur, so the comparison covers admitted and rejected windows.
    Test.@test any(admitted_flags)
    Test.@test !all(admitted_flags)

    # A failing probe surfaces its own exception, not a TaskFailedException.
    broken = copy(candidates)
    broken[5] = (2, 1:10)  # no read 2
    failure = try
        Mycelia._probe_indel_windows(graph, read_sequences, broken,
            collect(eachindex(broken)), 3, config, :singlestrand, work_limit,
            summary, pools(4))
        nothing
    catch exception
        exception
    end
    Test.@test failure isa BoundsError
    Test.@test occursin("BoundsError", sprint(showerror, failure))

    # Two failing windows in different tasks (positions 3 and 6 fall to tasks 3
    # and 2 of 4): the earliest window's exception is the one rethrown, and it is
    # logged with its own backtrace first.
    two_broken = copy(candidates)
    two_broken[3] = (2, 1:10)  # no read 2
    two_broken[6] = (3, 1:10)  # no read 3
    earliest = Test.@test_logs (:error, "Indel frontier probe failed") match_mode=:any begin
        try
            Mycelia._probe_indel_windows(graph, read_sequences, two_broken,
                collect(eachindex(two_broken)), 3, config, :singlestrand,
                work_limit, summary, pools(4))
            nothing
        catch exception
            exception
        end
    end
    Test.@test earliest isa BoundsError
    Test.@test occursin("[2]", sprint(showerror, earliest))

    # One pool shared by several tasks would let each probe reclaim the others'
    # live sets; it is refused.
    shared = Mycelia._indel_frontier_set_pool(graph)
    shared_failure = try
        Mycelia._probe_indel_windows(graph, read_sequences, candidates, selected,
            3, config, :singlestrand, work_limit, summary, fill(shared, 4))
        nothing
    catch exception
        exception
    end
    Test.@test shared_failure isa ArgumentError
    Test.@test occursin("distinct frontier set pool per task",
        sprint(showerror, shared_failure))
    Test.@test occursin("4 tasks were given 1 distinct pools",
        sprint(showerror, shared_failure))

    # An OutOfMemoryError in a threaded probe reaches the caller bare (not as a
    # TaskFailedException) and unlogged, so the cleaned pass's OOM recovery,
    # which dispatches on the type, still catches it.
    failing = IndelProbeFailingReads(sequence,
        Dict{Int, Any}(2 => OutOfMemoryError(), 3 => InterruptException()))
    oom_broken = copy(candidates)
    oom_broken[5] = (2, 1:10)
    oom = Test.@test_logs begin
        try
            Mycelia._probe_indel_windows(graph, failing, oom_broken,
                collect(eachindex(oom_broken)), 3, config, :singlestrand,
                work_limit, summary, pools(4))
            nothing
        catch exception
            exception
        end
    end
    Test.@test oom isa OutOfMemoryError

    # An interrupt in one task reaches the caller bare and unlogged.
    interrupt_broken = copy(candidates)
    interrupt_broken[6] = (3, 1:10)
    interrupted = Test.@test_logs begin
        try
            Mycelia._probe_indel_windows(graph, failing, interrupt_broken,
                collect(eachindex(interrupt_broken)), 3, config, :singlestrand,
                work_limit, summary, pools(4))
            nothing
        catch exception
            exception
        end
    end
    Test.@test interrupted isa InterruptException

    # Which recorded failure is rethrown. Whether tasks reach a later window
    # after an earlier one fails depends on timing, so the choice is tested on
    # constructed records rather than through the threads.
    trace = backtrace()
    Test.@test Mycelia._indel_probe_failure_to_throw(Any[nothing, nothing]) === nothing
    chosen = Mycelia._indel_probe_failure_to_throw(Any[nothing,
        (BoundsError([1], 2), trace), nothing, ArgumentError("later")])
    Test.@test chosen[1] == 2 && chosen[2] isa BoundsError && chosen[3] === trace
    # An interrupt wins over an earlier failure; a bare record has no backtrace.
    chosen = Mycelia._indel_probe_failure_to_throw(Any[nothing,
        (OutOfMemoryError(), trace), nothing, InterruptException()])
    Test.@test chosen[1] == 4 && chosen[2] isa InterruptException
    Test.@test chosen[3] === nothing
end

Test.@testset "Schedule probes: threaded equals serial, cleaned results map to their windows" begin
    k = 7
    sequence = Base.first(indel_classifier_de_bruijn_sequence(k), 400)
    # Short read first: its cheap window precedes the two long reads' costly
    # ones, so a budget admits the early window and rejects both later ones,
    # and the cleaned pass probes two windows on separate tasks.
    reads = FASTX.FASTQ.Record[
        indel_classifier_fastq("mixed_short", Base.first(sequence, 40)),
        indel_classifier_fastq("mixed_long_2", sequence[201:400]),
        indel_classifier_fastq("mixed_long", Base.first(sequence, 200)),
    ]
    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k; mode = :singlestrand)
    hard = Base.Set(MetaGraphsNext.labels(graph))
    skip_flags = Base.fill(false, Base.length(reads))
    params = indel_classifier_params()
    calibration = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip_flags, params, :singlestrand)
    works = Int[metric[:frontier_work] for metric in calibration.raw_metrics]
    # Budget at the first window that costs less than some later window, so that
    # window is admitted and a later, costlier one is rejected and cleaned.
    pivot = findfirst(i -> works[i] < maximum(works[(i + 1):end]),
        1:(length(works) - 1))
    Test.@test pivot !== nothing
    work_limit = works[pivot]
    run_schedule(tasks) = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip_flags, params, :singlestrand;
        work_limit = work_limit, probe_tasks = tasks)
    serial = run_schedule(1)
    threaded = run_schedule(4)
    for field in (:window_sources, :raw_metrics, :cleaned_metrics, :raw_causes,
        :cleaned_causes, :decision_reason, :graph_source, :admitted_windows,
        :rejected_windows, :raw_evaluated, :cleaned_evaluated)
        Test.@test getproperty(threaded, field) == getproperty(serial, field)
    end

    # Fixture check: a window is rejected after an admitted one, so a cleaned
    # result's position in the cleaned pass differs from its candidate index.
    admitted = Bool[metric[:admitted] for metric in serial.raw_metrics]
    Test.@test any(admitted)
    first_admitted = findfirst(admitted)
    Test.@test any(!, admitted[(first_admitted + 1):end])
    Test.@test serial.cleaned_evaluated == count(!, admitted)
    # At least two cleaned windows, so the cleaned pass runs on several tasks,
    # and their metrics differ, so a mix-up between them would be caught below.
    Test.@test serial.cleaned_evaluated >= 2
    Test.@test allunique([metric[:frontier_work] for metric in serial.cleaned_metrics])
    Test.@test length(serial.cleaned_metrics) == serial.cleaned_evaluated

    # Each cleaned metric is the probe of the window it is stamped with.
    candidates, read_sequences = Mycelia._indel_candidate_windows(
        reads, k, hard, skip_flags, :singlestrand)
    cleaned = Mycelia.Rhizomorph._copy_graph_topology(graph)
    Mycelia._clean_indel_frontier_graph!(cleaned, k)
    config = Mycelia._indel_probe_config(params, :singlestrand)
    summary = Mycelia._indel_frontier_graph_summary(cleaned)
    stamped = (:read_index, :window_start, :window_stop, :admitted)
    for metric in serial.cleaned_metrics
        window = metric[:window_start]:metric[:window_stop]
        direct, direct_admitted = Mycelia._probe_indel_window_metric(cleaned,
            read_sequences[metric[:read_index]], window, k, config, :singlestrand,
            work_limit, summary)
        Test.@test filter(entry -> !(first(entry) in stamped), metric) == direct
        Test.@test metric[:admitted] == direct_admitted
    end
end

Test.@testset "Exact indel memory-fit rule on given readings" begin
    # (variants - 1) * graph_bytes <= memory_limit - live_bytes, and never when
    # the live heap alone exceeds the limit.
    Test.@test Mycelia._indel_graph_bytes_fit(10, 2, 0, 10)
    Test.@test !Mycelia._indel_graph_bytes_fit(10, 2, 1, 10)
    Test.@test Mycelia._indel_graph_bytes_fit(10, 4, 70, 100)
    Test.@test !Mycelia._indel_graph_bytes_fit(10, 4, 71, 100)
    Test.@test Mycelia._indel_graph_bytes_fit(10, 1, 100, 100)
    Test.@test !Mycelia._indel_graph_bytes_fit(0, 1, 101, 100)
    Test.@test !Mycelia._indel_graph_bytes_fit(typemax(Int), 3, 0, typemax(Int) - 1)
    # Only the live-heap guard refuses here: without it the subtraction wraps.
    Test.@test !Mycelia._indel_graph_bytes_fit(0, 2, typemax(Int), -2)

    # Through the wrapper: with a limit below the live heap the shortcut cannot
    # admit, and even a zero graph size does not rescue the fit.
    k = 7
    read = indel_classifier_fastq("exact_fit",
        first(indel_classifier_de_bruijn_sequence(k), 80))
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    # The live heap (2) exceeds the limit (1) and the lower bound proves no
    # overflow, so the exact rule is reached; it refuses although the graph
    # measures 0 bytes.
    measured = Ref(0)
    measure_zero(_) = (measured[] += 1; 0)
    Test.@test !Mycelia._indel_graph_variants_fit_memory(graph, 2, 1;
        measure_graph_bytes = measure_zero,
        measure_graph_lower_bound = _ -> 0, read_live_bytes = () -> 2)
    Test.@test measured[] == 1
    # Positive control: the same path with an empty heap and a larger limit fits.
    Test.@test Mycelia._indel_graph_variants_fit_memory(graph, 2, 10;
        measure_graph_bytes = measure_zero,
        measure_graph_lower_bound = _ -> 0, read_live_bytes = () -> 6)
    Test.@test measured[] == 2
end

Test.@testset "Graph-size lower bound refuses an indel memory fit without measuring" begin
    # Pure rule: variants * lower_bound > limit, without overflow.
    Test.@test Mycelia._indel_graph_bytes_prove_overflow(2, 11, 21)
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(2, 10, 21)
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(2, 10, 20)
    Test.@test Mycelia._indel_graph_bytes_prove_overflow(4, 6, 23)
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(4, 6, 24)
    Test.@test Mycelia._indel_graph_bytes_prove_overflow(
        2, typemax(Int), typemax(Int))
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(0, 10, 5)
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(2, 10, 0)
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(2, -1, 5)

    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 80)
    reads = FASTX.FASTQ.Record[
        indel_classifier_fastq("lower_bound_a", sequence),
        indel_classifier_fastq("lower_bound_b", sequence),
        indel_classifier_fastq("lower_bound_c", sequence[11:70]),
    ]
    # The bound must not exceed the summarysize walk on every graph shape the
    # corrector builds, on a deep copy, and on a cleaned copy.
    for mode in (:singlestrand, :canonical, :doublestrand)
        graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k; mode = mode)
        lower = Mycelia._indel_graph_memory_lower_bound(graph)
        # Base.summarysize can undercount when a collection reuses the address of
        # a box it already saw, so compare against a walk with collection off.
        measured = indel_summarysize_without_gc(graph)
        Test.@test 0 < lower < measured
        # The bound tracks the walk closely; a loose bound would rarely fire.
        # How tight the bound is depends on the array layout; this ratio is
        # checked for Julia 1.10, where the bound charges the array header.
        if VERSION < v"1.11"
            Test.@test lower >= measured ÷ 2
        else
            Test.@test lower >= measured ÷ 4
        end
        copied = deepcopy(graph)
        Test.@test Mycelia._indel_graph_memory_lower_bound(copied) == lower
        Mycelia.Rhizomorph.clean_corrector_graph!(copied; k = k)
        Test.@test Mycelia._indel_graph_memory_lower_bound(copied) <=
                   indel_summarysize_without_gc(copied)
    end

    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k; mode = :doublestrand)
    lower = Mycelia._indel_graph_memory_lower_bound(graph)
    measured = indel_summarysize_without_gc(graph)

    # One evidence dictionary reached from two vertices is counted once.
    labels = collect(MetaGraphsNext.labels(graph))
    new_vertex_graph = () -> MetaGraphsNext.MetaGraph(
        Graphs.DiGraph();
        label_type = eltype(labels),
        vertex_data_type = typeof(graph[first(labels)]),
        edge_data_type = Mycelia.Rhizomorph.QualmerEdgeData,
    )
    single = new_vertex_graph()
    single[labels[1]] = graph[labels[1]]
    aliased = new_vertex_graph()
    aliased[labels[1]] = graph[labels[1]]
    aliased[labels[2]] = graph[labels[1]]
    Test.@test Mycelia._indel_graph_memory_lower_bound(single) > 0
    Test.@test Mycelia._indel_graph_memory_lower_bound(aliased) ==
               Mycelia._indel_graph_memory_lower_bound(single)
    Test.@test Mycelia._indel_graph_memory_lower_bound(aliased) <=
               indel_summarysize_without_gc(aliased)

    # Under a limit the bound already exceeds, the rule refuses without the walk,
    # and the walk-based rule agrees.
    measure_must_not_run = _ -> error("graph measured despite the lower-bound refusal")
    for variants in (2, 4)
        limit = variants * lower - 1
        Test.@test Mycelia._indel_graph_bytes_prove_overflow(variants, lower, limit)
        Test.@test !Mycelia._indel_graph_variants_fit_memory(
            graph, variants, limit; measure_graph_bytes = measure_must_not_run)
        Test.@test !Mycelia._indel_graph_variants_fit_memory(
            graph, variants, limit;
            measure_graph_lower_bound = _ -> 0)
        telemetry = Mycelia._indel_graph_memory_telemetry(
            graph, variants, limit, "skipped_memory_limit")
        Test.@test telemetry["graph_bytes_lower_bound"] == lower
        Test.@test !haskey(telemetry, "measured_graph_bytes")
        Test.@test telemetry["projected_graph_variants"] == variants
        Test.@test telemetry["memory_limit"] == limit
    end

    # At a limit the bound does not exceed, the walk runs exactly once, and the
    # telemetry reports the measured size as before.
    limit = 2 * lower
    Test.@test !Mycelia._indel_graph_bytes_prove_overflow(2, lower, limit)
    measurements = Ref(0)
    counting_measure = function (g)
        measurements[] += 1
        return Mycelia._indel_graph_memory_bytes(g)
    end
    Mycelia._indel_graph_variants_fit_memory(
        graph, 2, limit; measure_graph_bytes = counting_measure)
    Test.@test measurements[] == 1
    telemetry = Mycelia._indel_graph_memory_telemetry(
        graph, 2, limit, "skipped_weighted_memory_limit")
    # The telemetry walk runs with collection enabled, so it may undercount.
    Test.@test 0 < telemetry["measured_graph_bytes"] <= measured
    Test.@test !haskey(telemetry, "graph_bytes_lower_bound")

    # A reduced graph without evidence containers has a zero bound, so it never
    # takes the shortcut.
    Test.@test Mycelia._indel_graph_memory_lower_bound(
        indel_frontier_high_degree_graph(4)) == 0
end

Test.@testset "Memory preflight skips probes only when every fit must refuse" begin
    k = 7
    sequence = first(indel_classifier_de_bruijn_sequence(k), 80)
    reads = FASTX.FASTQ.Record[
        indel_classifier_fastq("preflight_a", sequence),
        indel_classifier_fastq("preflight_b", sequence[5:75]),
    ]
    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k; mode = :doublestrand)
    hard = Set(MetaGraphsNext.labels(graph))
    skip = Bool[false, false]
    lower = Mycelia._indel_graph_memory_lower_bound(graph)

    Test.@test !Mycelia._indel_graph_memory_preflight_refuses(graph, nothing)
    Test.@test Mycelia._indel_graph_memory_preflight_refuses(graph, 0)
    Test.@test Mycelia._indel_graph_memory_preflight_refuses(graph, 2 * lower - 1)
    Test.@test !Mycelia._indel_graph_memory_preflight_refuses(graph, 2 * lower)
    Test.@test !Mycelia._indel_graph_memory_preflight_refuses(graph, typemax(Int))

    preflight_limit = 2 * lower - 1
    decision = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip, indel_classifier_params(), :doublestrand;
        memory_limit = preflight_limit)
    Test.@test decision.requested > 0
    Test.@test decision.decision_reason == :graph_memory_preflight
    Test.@test !decision.admitted
    Test.@test decision.admitted_windows == 0
    Test.@test decision.rejected_windows == decision.requested
    Test.@test decision.raw_evaluated == 0
    Test.@test decision.cleaned_evaluated == 0
    Test.@test isempty(decision.raw_metrics)
    Test.@test decision.graph_source == :substitution
    Test.@test all(source == :substitution
                   for sources in values(decision.window_sources)
                   for source in values(sources))
    Test.@test decision.cleanup["graph_cleanup_status"] ==
               "skipped_preflight_memory_limit"
    Test.@test decision.cleanup["graph_bytes_lower_bound"] == lower

    # Just above the preflight threshold the probes run, and every fit check the
    # probed path reaches still refuses: all windows end on substitution.
    probed = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip, indel_classifier_params(), :doublestrand;
        memory_limit = 2 * lower)
    Test.@test probed.requested == decision.requested
    Test.@test probed.raw_evaluated == probed.requested
    Test.@test !probed.admitted
    Test.@test probed.decision_reason in
               (:weighted_graph_memory_limit, :cleaning_memory_limit)
    Test.@test all(source == :substitution
                   for sources in values(probed.window_sources)
                   for source in values(sources))

    # End to end, the pass decodes nothing and returns the reads unchanged, as
    # the substitution-decode gate does on the probed path.
    for (limit, reason) in ((preflight_limit, :graph_memory_preflight),
            (1, :graph_memory_preflight), (2 * lower, probed.decision_reason))
        telemetry = Dict{Symbol, Any}()
        result = Mycelia.improve_read_set_likelihood(
            reads, graph, k;
            graph_mode = :doublestrand,
            hard_vertices = hard,
            windowed_decode = true,
            indel_params = indel_classifier_params(),
            indel_schedule = :frontier_budgeted,
            rung_telemetry = telemetry,
            memory_limit = limit,
        )
        Test.@test [FASTX.sequence(String, r) for r in result[1]] ==
                   [FASTX.sequence(String, r) for r in reads]
        Test.@test result[2] == 0
        Test.@test telemetry[:decision_reason] == reason
        Test.@test telemetry[:substitution_decode_memory_gated]
        Test.@test telemetry[:attempted] == 0
    end
end

Test.@testset "Memory fit with an injected live heap: bound, walk and preflight" begin
    k = 7
    read = indel_classifier_fastq("injected_live_heap",
        first(indel_classifier_de_bruijn_sequence(k), 80))
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        FASTX.FASTQ.Record[read], k; mode = :singlestrand)
    must_not_measure = _ -> error("graph measured although the bound decided")
    fit(; live, lower, measured) = Mycelia._indel_graph_variants_fit_memory(
        graph, 2, 100; read_live_bytes = () -> live,
        measure_graph_lower_bound = _ -> lower, measure_graph_bytes = measured)

    # Live heap 60 of 100: the two-variant shortcut declines (2 * 60 > 100).
    # A small bound proves nothing, so the measured rule decides, both ways.
    Test.@test fit(live = 60, lower = 10, measured = _ -> 40)
    Test.@test !fit(live = 60, lower = 10, measured = _ -> 41)
    # A bound exactly at half the limit does not prove an overflow.
    Test.@test fit(live = 60, lower = 50, measured = _ -> 40)
    # Above half the limit it does, and the graph is never measured.
    Test.@test !fit(live = 60, lower = 51, measured = must_not_measure)
    # A live heap that proves the fit wins before the bound is read.
    Test.@test fit(live = 50, lower = 99, measured = must_not_measure)

    preflight(; live, lower) = Mycelia._indel_graph_memory_preflight_refuses(
        graph, 100; read_live_bytes = () -> live,
        measure_graph_lower_bound = _ -> lower)
    Test.@test preflight(live = 60, lower = 51)
    Test.@test !preflight(live = 60, lower = 50)
    Test.@test !preflight(live = 50, lower = 99)
end

Test.@testset "Memory preflight returns the probed path's routing at the same limit" begin
    k = 7
    sequence = Base.first(indel_classifier_de_bruijn_sequence(k), 400)
    reads = FASTX.FASTQ.Record[
        indel_classifier_fastq("preflight_long", Base.first(sequence, 200)),
        indel_classifier_fastq("preflight_short", Base.first(sequence, 40)),
    ]
    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k; mode = :singlestrand)
    hard = Base.Set(MetaGraphsNext.labels(graph))
    skip_flags = Base.fill(false, Base.length(reads))
    schedule(preflight) = Mycelia._evaluate_indel_frontier_schedule(
        reads, graph, k, hard, skip_flags, indel_classifier_params(),
        :singlestrand; memory_limit = 1, memory_preflight = preflight)
    skipped = schedule(true)
    probed = schedule(false)
    Test.@test skipped.decision_reason == :graph_memory_preflight
    Test.@test skipped.raw_evaluated == 0
    Test.@test probed.decision_reason != :graph_memory_preflight
    Test.@test probed.raw_evaluated == probed.requested > 0
    # At least one window was admitted and then routed back to substitution, so
    # the `window_sources` comparison below is not trivially true.
    Test.@test get(probed.raw_causes, :admitted, 0) > 0
    for field in (:window_sources, :admitted, :requested, :admitted_windows,
        :rejected_windows, :graph_source, :raw_weighted_graph, :cleaned_graph,
        :cleaned_weighted_graph)
        Test.@test getproperty(skipped, field) == getproperty(probed, field)
    end
end

Test.@testset "Preflight rung telemetry survives a checkpoint round trip" begin
    k = 7
    sequence = Base.first(indel_classifier_de_bruijn_sequence(k), 200)
    reads = FASTX.FASTQ.Record[indel_classifier_fastq("checkpoint_preflight", sequence)]
    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k; mode = :doublestrand)
    telemetry = Dict{Symbol, Any}()
    # The memory-gated decode-off state is logged, not only recorded.
    Test.@test_logs (:warn, r"turned decode off for this pass") match_mode=:any begin
        Mycelia.improve_read_set_likelihood(
            reads, graph, k;
            graph_mode = :doublestrand,
            hard_vertices = Base.Set(MetaGraphsNext.labels(graph)),
            windowed_decode = true,
            indel_params = indel_classifier_params(),
            indel_schedule = :frontier_budgeted,
            rung_telemetry = telemetry,
            memory_limit = 1,
        )
    end
    Test.@test telemetry[:decision_reason] == :graph_memory_preflight
    Test.@test haskey(telemetry[:graph_cleanup], "graph_bytes_lower_bound")
    telemetry[:ladder_index] = 1
    telemetry[:k] = k
    telemetry[:iteration] = 1
    # The checkpoint wire format: JSON turns symbols into strings.
    parsed = JSON.parse(Base.sprint(io -> JSON.print(io, telemetry)))
    normalized = Mycelia._normalize_indel_rung_telemetry(parsed, true)
    Test.@test normalized[:decision_reason] == :graph_memory_preflight
    Test.@test normalized[:graph_cleanup]["graph_bytes_lower_bound"] ==
               telemetry[:graph_cleanup]["graph_bytes_lower_bound"]
    Test.@test normalized[:substitution_decode_memory_gated]
end

"""
`(references, distinct)` over every per-dataset dictionary, per-observation set
and evidence vector in the graph. The lower bound counts each reference, so it
is a bound only while every one is distinct.
"""
function indel_evidence_container_counts(graph)
    references = 0
    vectors = 0
    distinct = Base.IdSet{Any}()
    data_items = Iterators.flatten((
        (graph[label] for label in MetaGraphsNext.labels(graph)),
        (graph[edge...] for edge in MetaGraphsNext.edge_labels(graph))))
    for data in data_items
        hasproperty(data, :evidence) || continue
        for observations in values(data.evidence)
            references += 1
            push!(distinct, observations)
            for entries in values(observations)
                references += 1
                push!(distinct, entries)
                for entry in entries, name in fieldnames(typeof(entry))
                    value = getfield(entry, name)
                    value isa AbstractVector || continue
                    references += 1
                    vectors += 1
                    push!(distinct, value)
                end
            end
        end
    end
    return references, length(distinct), vectors
end

Test.@testset "Corrector graphs share no evidence containers (lower-bound premise)" begin
    sequence = Base.first(indel_classifier_de_bruijn_sequence(5), 160)
    forward = indel_classifier_fastq("premise_forward", sequence)
    reverse_read = indel_classifier_fastq("premise_reverse",
        string(BioSequences.reverse_complement(BioSequences.LongDNA{4}(sequence))))
    for mode in (:singlestrand, :doublestrand, :canonical), k in (5, 11)
        graph = Mycelia.Rhizomorph.build_qualmer_graph(
            FASTX.FASTQ.Record[forward, reverse_read], k; mode = mode)
        references, distinct, vectors = indel_evidence_container_counts(graph)
        Test.@test vectors > 0  # quality vectors are reached
        Test.@test references == distinct
    end
end

Test.@testset "_indel_frontier_edge_strands returns one pair per edge (td-twmi)" begin
    # The resolver used to collect a Set that could only ever hold one pair.
    # Pin each branch (weighted, evidence-bearing, fallback) so dropping the
    # Set changes nothing. The Reverse-only evidence edge is the case that
    # distinguishes the evidence branch from the Forward fallback (td-tg05).
    forward = Mycelia.Rhizomorph.Forward
    reverse = Mycelia.Rhizomorph.Reverse
    weighted = Mycelia.Rhizomorph.StrandWeightedEdgeData(1.0, forward, reverse)
    Test.@test Mycelia._indel_frontier_edge_strands(weighted) == [(forward, reverse)]

    reverse_only = Mycelia.Rhizomorph.KmerEdgeData()
    Mycelia.Rhizomorph.add_evidence!(reverse_only, "d", "o",
        Mycelia.Rhizomorph.EdgeEvidenceEntry(1, 2, reverse))
    Test.@test Mycelia._indel_frontier_edge_strands(reverse_only) == [(reverse, reverse)]

    both_strands = Mycelia.Rhizomorph.KmerEdgeData()
    Mycelia.Rhizomorph.add_evidence!(both_strands, "d", "o1",
        Mycelia.Rhizomorph.EdgeEvidenceEntry(1, 2, reverse))
    Mycelia.Rhizomorph.add_evidence!(both_strands, "d", "o2",
        Mycelia.Rhizomorph.EdgeEvidenceEntry(1, 2, forward))
    Test.@test Mycelia._indel_frontier_edge_strands(both_strands) == [(forward, forward)]

    Test.@test Mycelia._indel_frontier_edge_strands(
        Mycelia.Rhizomorph.KmerEdgeData()) == [(forward, forward)]
    Test.@test Mycelia._indel_frontier_edge_strands(nothing) == [(forward, forward)]
end
