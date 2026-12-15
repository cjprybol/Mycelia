# `qualmer_memory_profile = :compact` holds the same per-observation evidence as
# `:full` in flat arrays. These tests require every public accessor (and the
# corrector's private vertex helpers) to return `isequal` results under both
# profiles, including iteration order, on randomized graphs with duplicated read
# IDs, two datasets, both strands and k in {5, 11, 21}; and the double-strand,
# canonical and single-strand conversions to give identical graphs.
#
# Run directly:
#   julia --project=. test/4_assembly/compact_qualmer_accessor_parity_test.jl

import Test
import Mycelia
import FASTX
import Kmers
import MetaGraphsNext
import StableRNGs

if !isdefined(Main, :test_throws_message)
    include(joinpath(dirname(@__DIR__), "test_helpers.jl"))
end

"""
Reads from a random genome (fixed by `genome_seed`) with substitutions,
insertions and deletions, half reverse-complemented, with random per-base Phred
qualities (Q2-Q41); read sampling and errors follow `seed`. Every
`duplicate_every`-th read re-reads the previous read's region under the previous
read's identifier, so k-mers shared by two records with one ID exercise the
`:full` `Set` deduplication on observation IDs.
"""
function compact_parity_reads(; seed::Int, genome_seed::Int = 9,
        genome_length::Int = 240, read_length::Int = 60, coverage::Int = 8,
        error_rate::Float64 = 0.05, duplicate_every::Int = 5, id_prefix::String = "read")
    bases = ('A', 'C', 'G', 'T')
    genome_rng = StableRNGs.StableRNG(genome_seed)
    genome = String([rand(genome_rng, bases) for _ in 1:genome_length])
    rng = StableRNGs.StableRNG(seed)
    complement = Dict('A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A')
    n_reads = ceil(Int, coverage * genome_length / read_length)
    records = FASTX.FASTQ.Record[]
    start = 1
    for read_index in 1:n_reads
        is_duplicate = read_index % duplicate_every == 0
        if !is_duplicate
            start = rand(rng, 1:(genome_length - read_length + 1))
        end
        fragment = genome[start:(start + read_length - 1)]
        if rand(rng, Bool)
            fragment = String([complement[base] for base in reverse(fragment)])
        end
        observed = Char[]
        for base in fragment
            draw = rand(rng)
            if draw < error_rate / 3
                push!(observed, rand(rng, filter(!=(base), bases)))
            elseif draw < 2 * error_rate / 3
                continue
            elseif draw < error_rate
                push!(observed, rand(rng, bases))
                push!(observed, base)
            else
                push!(observed, base)
            end
        end
        sequence = String(observed)
        quality = String([Char(33 + rand(rng, 2:41)) for _ in sequence])
        name_index = is_duplicate ? read_index - 1 : read_index
        push!(records,
            FASTX.FASTQ.Record("$(id_prefix)_$(name_index)", sequence, quality))
    end
    return records
end

# Nested evidence in iteration order, as plain vectors, so `isequal` also checks
# the order the `:full` containers iterate in.
function evidence_layout(data)
    return [(dataset_id,
                [(observation_id, collect(entries))
                 for (observation_id, entries) in
                     observations])
            for (dataset_id, observations) in data.evidence]
end

function optional_layout(observations)
    observations === nothing && return nothing
    return [(observation_id, collect(entries))
            for (observation_id, entries) in observations]
end

function optional_collect(entries)
    entries === nothing && return nothing
    return collect(entries)
end

const COMPACT_PARITY_DATASETS = ("dataset_01", "dataset_02", "absent_dataset")

function vertex_accessors()
    accessors = Pair{String, Function}[
    "count_total_observations" => Mycelia.Rhizomorph.count_total_observations,
    "count_evidence_entries" => Mycelia.Rhizomorph.count_evidence_entries,
    "count_evidence" => Mycelia.Rhizomorph.count_evidence,
    "get_all_dataset_ids" => Mycelia.Rhizomorph.get_all_dataset_ids,
    "evidence layout" => evidence_layout,
    "evidence length" => data -> length(data.evidence),
    "evidence isempty" => data -> isempty(data.evidence),
    "evidence keys" => data -> collect(keys(data.evidence)),
    "collect_evidence_entries" => data -> Mycelia.Rhizomorph.collect_evidence_entries(data.evidence),
    "collect_evidence_strands" => data -> Mycelia.Rhizomorph.collect_evidence_strands(data.evidence),
    "first_evidence_strand" => data -> Mycelia.Rhizomorph.first_evidence_strand(data.evidence),
    "preferred_evidence_strand" => data -> Mycelia.Rhizomorph.preferred_evidence_strand(data.evidence),
    "hasproperty evidence" => data -> hasproperty(
        data, :evidence),
    "corrector joint probability" => Mycelia._rhizomorph_joint_probability,
    "corrector mean quality" => Mycelia._vertex_mean_quality,
    "corrector coverage" => Mycelia._vertex_coverage,
    "viterbi vertex quality" => Mycelia._viterbi_vertex_quality_scores,
    "qualmer vertex score" => Mycelia.Rhizomorph._qualmer_vertex_score,
    "qualmer joint confidence" => Mycelia.Rhizomorph._qualmer_joint_confidence
]
    for dataset_id in COMPACT_PARITY_DATASETS
        append!(accessors,
            [
                "count_dataset_observations $(dataset_id)" => data -> Mycelia.Rhizomorph.count_dataset_observations(
                    data, dataset_id),
                "get_all_observation_ids $(dataset_id)" => data -> Mycelia.Rhizomorph.get_all_observation_ids(
                    data, dataset_id),
                "get_vertex_joint_quality $(dataset_id)" => data -> Mycelia.Rhizomorph.get_vertex_joint_quality(
                    data, dataset_id),
                "get_vertex_mean_quality $(dataset_id)" => data -> Mycelia.Rhizomorph.get_vertex_mean_quality(
                    data, dataset_id),
                "get_vertex_min_quality $(dataset_id)" => data -> Mycelia.Rhizomorph.get_vertex_min_quality(
                    data, dataset_id),
                "get_dataset_evidence $(dataset_id)" => data -> optional_layout(
                    Mycelia.Rhizomorph.get_dataset_evidence(data, dataset_id)),
                "haskey evidence $(dataset_id)" => data -> haskey(data.evidence, dataset_id),
                "get_observation_evidence $(dataset_id)" => data -> [optional_collect(
                                                                         Mycelia.Rhizomorph.get_observation_evidence(
                                                                         data, dataset_id,
                                                                         observation_id))
                                                                     for observation_id in
                                                                         Mycelia.Rhizomorph.get_all_observation_ids(
                    data, dataset_id)]
            ])
    end
    return accessors
end

function edge_accessors()
    accessors = Pair{String, Function}[
    "count_total_observations" => Mycelia.Rhizomorph.count_total_observations,
    "count_evidence_entries" => Mycelia.Rhizomorph.count_evidence_entries,
    "compute_edge_weight" => Mycelia.Rhizomorph.compute_edge_weight,
    "compute_edge_coverage" => Mycelia.Rhizomorph.compute_edge_coverage,
    "get_all_dataset_ids" => Mycelia.Rhizomorph.get_all_dataset_ids,
    "evidence layout" => evidence_layout,
    "collect_evidence_entries" => data -> Mycelia.Rhizomorph.collect_evidence_entries(data.evidence),
    "first_evidence_strand" => data -> Mycelia.Rhizomorph.first_evidence_strand(data.evidence),
    "preferred_evidence_strand" => data -> Mycelia.Rhizomorph.preferred_evidence_strand(data.evidence),
    "edge_quality_weight" => Mycelia.Rhizomorph.edge_quality_weight,
    "qualmer edge score" => Mycelia.Rhizomorph._qualmer_edge_score,
    "qualmer edge confidence" => Mycelia.Rhizomorph._qualmer_edge_joint_quality_confidence,
    "indel frontier strands" => Mycelia._indel_frontier_edge_strands
]
    for dataset_id in COMPACT_PARITY_DATASETS
        append!(accessors,
            [
                "count_dataset_observations $(dataset_id)" => data -> Mycelia.Rhizomorph.count_dataset_observations(
                    data, dataset_id),
                "get_all_observation_ids $(dataset_id)" => data -> Mycelia.Rhizomorph.get_all_observation_ids(
                    data, dataset_id),
                "get_vertex_joint_quality $(dataset_id)" => data -> Mycelia.Rhizomorph.get_vertex_joint_quality(
                    data, dataset_id)
            ])
    end
    return accessors
end

"""
Compare two graphs built from the same input under `:full` and `:compact`:
identical label and edge-label order, and `isequal` results from every accessor
on every vertex and edge. Returns the number of comparisons made.
"""
function check_profile_parity(full_graph, compact_graph)
    full_labels = collect(MetaGraphsNext.labels(full_graph))
    Test.@test full_labels == collect(MetaGraphsNext.labels(compact_graph))
    full_edges = collect(MetaGraphsNext.edge_labels(full_graph))
    Test.@test full_edges == collect(MetaGraphsNext.edge_labels(compact_graph))
    Test.@test !isempty(full_labels)
    comparisons = 0
    for (name, accessor) in vertex_accessors()
        mismatches = count(
            label -> !isequal(accessor(full_graph[label]),
                accessor(compact_graph[label])), full_labels)
        mismatches == 0 || @info "vertex accessor mismatch" name mismatches
        Test.@test mismatches == 0
        comparisons += length(full_labels)
    end
    for (name, accessor) in edge_accessors()
        mismatches = count(
            edge -> !isequal(accessor(full_graph[edge...]),
                accessor(compact_graph[edge...])), full_edges)
        mismatches == 0 || @info "edge accessor mismatch" name mismatches
        Test.@test mismatches == 0
        comparisons += length(full_edges)
    end
    # Graph-level consumers on the corrector path.
    full_weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(full_graph)
    compact_weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(compact_graph)
    Test.@test collect(MetaGraphsNext.edge_labels(full_weighted)) ==
               collect(MetaGraphsNext.edge_labels(compact_weighted))
    Test.@test all(edge -> full_weighted[edge...] == compact_weighted[edge...],
        MetaGraphsNext.edge_labels(full_weighted))
    Test.@test Mycelia._viterbi_graph_has_reverse_strand_evidence(full_graph) ==
               Mycelia._viterbi_graph_has_reverse_strand_evidence(compact_graph)
    return comparisons
end

Test.@testset "compact qualmer profile: accessor parity with :full" begin
    Test.@testset "layout invariants" begin
        Test.@test isbitstype(Mycelia.Rhizomorph.CompactQualityEntry)
        Test.@test isbitstype(Mycelia.Rhizomorph.CompactEdgeQualityEntry)
        Test.@test ismutabletype(Mycelia.Rhizomorph.CompactQualmerEdgeData)
        Test.@test ismutabletype(Mycelia.Rhizomorph.CompactQualmerVertexData)
        records = compact_parity_reads(seed = 11)
        graph = Mycelia.Rhizomorph.build_qualmer_graph(records, 11;
            mode = :doublestrand, memory_profile = :compact)
        edges = [graph[edge...] for edge in MetaGraphsNext.edge_labels(graph)]
        Test.@test length(Set(objectid.(edges))) == length(edges)
        tables = Set(objectid(graph[label].table) for label in MetaGraphsNext.labels(graph))
        Test.@test length(tables) == 1
        first_vertex = graph[first(MetaGraphsNext.labels(graph))]
        Test.@test propertynames(first_vertex) == (:Kmer, :evidence)
        Test.@test hasproperty(first_vertex, :evidence)
        Test.@test !hasproperty(first_vertex, :quality_scores)
        Test.@test !hasproperty(first_vertex, :joint_quality)
    end

    Test.@testset "built graphs, mode $(mode), k=$(k)" for mode in (
            :singlestrand, :doublestrand, :canonical),
        k in (5, 11, 21)

        records = compact_parity_reads(seed = 100 + k)
        full_graph = Mycelia.Rhizomorph.build_qualmer_graph(records, k; mode = mode,
            memory_profile = :full)
        compact_graph = Mycelia.Rhizomorph.build_qualmer_graph(records, k; mode = mode,
            memory_profile = :compact)
        Test.@test eltype(collect(MetaGraphsNext.labels(compact_graph))) ==
                   eltype(collect(MetaGraphsNext.labels(full_graph)))
        Test.@test check_profile_parity(full_graph, compact_graph) > 0
        # Duplicated read IDs collapse onto one observation per vertex, as the
        # :full Set does; the fixture must actually exercise that.
        Test.@test any(
            label -> Mycelia.Rhizomorph.count_total_observations(compact_graph[label]) <
                     length(compact_graph[label].entries),
            MetaGraphsNext.labels(compact_graph))
    end

    Test.@testset "two datasets and conversions, k=$(k)" for k in (5, 11, 21)
        first_reads = compact_parity_reads(seed = 300 + k)
        second_reads = compact_parity_reads(seed = 400 + k, id_prefix = "other")
        # The second dataset reuses some read IDs of the first.
        shared_reads = compact_parity_reads(seed = 500 + k, coverage = 2)
        graphs = Dict{Symbol, Any}()
        for profile in (:full, :compact)
            graph = Mycelia.Rhizomorph.build_qualmer_graph(first_reads, k;
                mode = :singlestrand, memory_profile = profile)
            Mycelia.Rhizomorph.add_observations_to_graph!(graph, second_reads, k;
                dataset_id = "dataset_02")
            Mycelia.Rhizomorph.add_observations_to_graph!(graph, shared_reads, k;
                dataset_id = "dataset_02")
            graphs[profile] = graph
        end
        Test.@test check_profile_parity(graphs[:full], graphs[:compact]) > 0
        Test.@test any(
            label -> length(Mycelia.Rhizomorph.get_all_dataset_ids(graphs[:compact][label])) ==
                     2,
            MetaGraphsNext.labels(graphs[:compact]))

        # convert_to_doublestrand copies (does not consume) its input; the
        # input must be unchanged and both results identical.
        doublestrand = Dict(profile => Mycelia.Rhizomorph.convert_to_doublestrand(graphs[profile])
        for profile in (:full, :compact))
        Test.@test check_profile_parity(doublestrand[:full], doublestrand[:compact]) > 0
        Test.@test check_profile_parity(graphs[:full], graphs[:compact]) > 0

        # A second double-strand conversion rebuilds the containers again
        # (the second recorded rebuild mark).
        twice = Dict(profile => Mycelia.Rhizomorph.convert_to_doublestrand(doublestrand[profile])
        for profile in (:full, :compact))
        Test.@test check_profile_parity(twice[:full], twice[:compact]) > 0

        canonical = Dict(profile => Mycelia.Rhizomorph.convert_to_canonical(graphs[profile])
        for profile in (:full, :compact))
        Test.@test check_profile_parity(canonical[:full], canonical[:compact]) > 0

        unfolded = Dict(profile => Mycelia.Rhizomorph.convert_to_singlestrand(canonical[profile])
        for profile in (:full, :compact))
        Test.@test check_profile_parity(unfolded[:full], unfolded[:compact]) > 0

        dropped = Dict(profile => Mycelia.Rhizomorph.drop_quality_scores(doublestrand[profile])
        for profile in (:full, :compact))
        Test.@test collect(MetaGraphsNext.labels(dropped[:full])) ==
                   collect(MetaGraphsNext.labels(dropped[:compact]))
        Test.@test all(
            label -> isequal(evidence_layout(dropped[:full][label]),
                evidence_layout(dropped[:compact][label])),
            MetaGraphsNext.labels(dropped[:full]))
    end

    Test.@testset "corrector graph cleaning" begin
        records = compact_parity_reads(seed = 77, coverage = 12)
        results = Dict{Symbol, Any}()
        for profile in (:full, :compact)
            graph = Mycelia.Rhizomorph.build_qualmer_graph(records, 11;
                mode = :doublestrand, memory_profile = profile)
            cleaned = Mycelia.Rhizomorph._copy_graph_topology(graph)
            telemetry = Mycelia.Rhizomorph.clean_corrector_graph!(cleaned; k = 11)
            results[profile] = (cleaned, telemetry)
        end
        Test.@test results[:full][2] == results[:compact][2]
        Test.@test check_profile_parity(results[:full][1], results[:compact][1]) > 0
    end

    Test.@testset "hand-built evidence: deduplication matches the :full Set" begin
        kmer = Kmers.DNAKmer{3}("ACG")
        table = Mycelia.Rhizomorph.ObservationTable()
        full_vertex = Mycelia.Rhizomorph.QualmerVertexData(kmer)
        compact_vertex = Mycelia.Rhizomorph.CompactQualmerVertexData(kmer, table)
        calls = [
            ("dataset_01", "read_1", 4, Mycelia.Rhizomorph.Forward, UInt8[60, 61, 62]),
            ("dataset_01", "read_1", 4, Mycelia.Rhizomorph.Forward, UInt8[60, 61, 62]),
            ("dataset_01", "read_1", 4, Mycelia.Rhizomorph.Forward, UInt8[60, 61, 63]),
            ("dataset_01", "read_1", 4, Mycelia.Rhizomorph.Reverse, UInt8[60, 61, 62]),
            ("dataset_01", "read_1", 9, Mycelia.Rhizomorph.Forward, UInt8[60, 61, 62]),
            ("dataset_01", "read_2", 4, Mycelia.Rhizomorph.Forward, UInt8[60, 61, 62]),
            ("dataset_02", "read_1", 4, Mycelia.Rhizomorph.Forward, UInt8[60, 61, 62]),
            # Same content, different String object: still one observation.
            ("dataset_01", String(['r', 'e', 'a', 'd', '_', '2']), 4,
                Mycelia.Rhizomorph.Forward, UInt8[60, 61, 62])
        ]
        for (dataset_id, observation_id, position, strand, quality) in calls
            for vertex in (full_vertex, compact_vertex)
                Mycelia.Rhizomorph.add_evidence!(vertex, dataset_id, observation_id,
                    Mycelia.Rhizomorph.QualityEvidenceEntry(position, strand, copy(quality)))
            end
        end
        Test.@test length(compact_vertex.entries) == 6
        Test.@test Mycelia.Rhizomorph.count_evidence_entries(full_vertex) == 6
        Test.@test Mycelia.Rhizomorph.count_total_observations(compact_vertex) ==
                   Mycelia.Rhizomorph.count_total_observations(full_vertex) == 3
        Test.@test isequal(evidence_layout(compact_vertex), evidence_layout(full_vertex))
        for (name, accessor) in vertex_accessors()
            name in ("corrector joint probability", "corrector mean quality",
                "corrector coverage", "viterbi vertex quality", "qualmer vertex score",
                "qualmer joint confidence") && continue
            Test.@test isequal(accessor(full_vertex), accessor(compact_vertex))
        end

        full_edge = Mycelia.Rhizomorph.QualmerEdgeData()
        compact_edge = Mycelia.Rhizomorph.CompactQualmerEdgeData(table)
        edge_calls = [
            ("read_1", 1, 2, Mycelia.Rhizomorph.Forward, UInt8[40, 41], UInt8[42, 43]),
            ("read_1", 1, 2, Mycelia.Rhizomorph.Forward, UInt8[40, 41], UInt8[42, 43]),
            ("read_1", 1, 2, Mycelia.Rhizomorph.Forward, UInt8[40, 41], UInt8[42, 44]),
            ("read_3", 1, 2, Mycelia.Rhizomorph.Reverse, UInt8[40, 41], UInt8[42, 43])
        ]
        for (observation_id, from, to, strand, from_quality, to_quality) in edge_calls
            for edge in (full_edge, compact_edge)
                Mycelia.Rhizomorph.add_evidence!(edge, "dataset_01", observation_id,
                    Mycelia.Rhizomorph.EdgeQualityEvidenceEntry(from, to, strand,
                        copy(from_quality), copy(to_quality)))
            end
        end
        Test.@test length(compact_edge.entries) == 3
        Test.@test isequal(evidence_layout(compact_edge), evidence_layout(full_edge))
        Test.@test Mycelia.Rhizomorph.compute_edge_weight(compact_edge) ==
                   Mycelia.Rhizomorph.compute_edge_weight(full_edge) == 2.0
        Test.@test Mycelia.Rhizomorph.preferred_evidence_strand(compact_edge.evidence) ==
                   Mycelia.Rhizomorph.Forward
    end

    Test.@testset "a sub-33 quality byte raises the :full error" begin
        kmer = Kmers.DNAKmer{3}("ACG")
        full_vertex = Mycelia.Rhizomorph.QualmerVertexData(kmer)
        compact_vertex = Mycelia.Rhizomorph.CompactQualmerVertexData(kmer,
            Mycelia.Rhizomorph.ObservationTable())
        for vertex in (full_vertex, compact_vertex)
            Mycelia.Rhizomorph.add_evidence!(vertex, "dataset_01", "read_1",
                Mycelia.Rhizomorph.QualityEvidenceEntry(1, Mycelia.Rhizomorph.Forward,
                    UInt8[60, 30, 61]))
        end
        for accessor in (Mycelia.Rhizomorph.get_vertex_joint_quality,
            Mycelia.Rhizomorph.get_vertex_mean_quality,
            Mycelia.Rhizomorph.get_vertex_min_quality)
            messages = String[]
            for vertex in (full_vertex, compact_vertex)
                try
                    accessor(vertex, "dataset_01")
                    push!(messages, "no error")
                catch error
                    Test.@test error isa ArgumentError
                    push!(messages, sprint(showerror, error))
                end
            end
            Test.@test messages[1] == messages[2]
            Test.@test occursin("below the Phred+33 offset", messages[2])
        end
    end

    Test.@testset "unsupported operations fail loudly" begin
        kmer = Kmers.DNAKmer{3}("ACG")
        table = Mycelia.Rhizomorph.ObservationTable()
        vertex = Mycelia.Rhizomorph.CompactQualmerVertexData(kmer, table)
        Mycelia.Rhizomorph.add_evidence!(vertex, "dataset_01", "read_1",
            Mycelia.Rhizomorph.QualityEvidenceEntry(1, Mycelia.Rhizomorph.Forward,
                UInt8[60, 61, 62]))
        test_throws_message(ArgumentError, "same length") do
            Mycelia.Rhizomorph.add_evidence!(vertex, "dataset_01", "read_2",
                Mycelia.Rhizomorph.QualityEvidenceEntry(1, Mycelia.Rhizomorph.Forward,
                    UInt8[60, 61]))
        end
        test_throws_message(ArgumentError, "Int32") do
            Mycelia.Rhizomorph.add_evidence!(vertex, "dataset_01", "read_2",
                Mycelia.Rhizomorph.QualityEvidenceEntry(
                    typemax(Int), Mycelia.Rhizomorph.Forward,
                    UInt8[60, 61, 62]))
        end
        test_throws_message(ArgumentError, "read-only") do
            vertex.evidence["dataset_01"] = Dict{
                String, Set{Mycelia.Rhizomorph.QualityEvidenceEntry}}()
        end
        test_throws_message(ArgumentError, "read-only") do
            empty!(vertex.evidence["dataset_01"])
        end
        test_throws_message(ArgumentError, "read-only") do
            push!(vertex.evidence["dataset_01"]["read_1"],
                Mycelia.Rhizomorph.QualityEvidenceEntry(2, Mycelia.Rhizomorph.Forward,
                    UInt8[60, 61, 62]))
        end
        test_throws_message(ArgumentError, "not supported") do
            Mycelia.Rhizomorph.merge_strand_evidence!(vertex)
        end
        moved = Mycelia.Rhizomorph._copy_evidence_data(
            Mycelia.Rhizomorph._copy_evidence_data(vertex))
        test_throws_message(ArgumentError, "at most two") do
            Mycelia.Rhizomorph._copy_evidence_data(moved)
        end
        test_throws_message(ErrorException, ":compact") do
            Mycelia.Rhizomorph.build_qualmer_graph(compact_parity_reads(seed = 1), 5;
                memory_profile = :compressed)
        end
    end
end
