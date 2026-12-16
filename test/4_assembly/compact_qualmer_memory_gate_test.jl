# Gate inputs for `qualmer_memory_profile = :compact` (opt-in), verified under
# the `Base.summarysize` model with collection off and with injected live-heap
# readings. A `:compact` graph is charged the bytes the same evidence occupies
# under `:full`, computed from counts, never its own smaller size, and its
# live-heap readings are raised by the difference. These tests require:
#   - `_indel_graph_memory_lower_bound` to be EQUAL under both profiles;
#   - `_indel_graph_memory_bytes(compact)` to EQUAL `Base.summarysize` of the
#     `:full` graph when no collection runs during the walks (Julia 1.10),
#     including duplicated read IDs, and never to fall below it;
#   - the live-heap adjustment to be exactly the difference between that charge
#     and the `:compact` graph's own size, computed only when a reading could
#     admit, never negative (also on a pruned copy that shares the table), and
#     added to the fresh live-heap reading telemetry reports for a `:compact`
#     graph;
#   - every gate decision to match `:full` when each profile is given the
#     injected reading it would see under this model;
#   - the same on stress graphs whose containers grow far past their initial
#     16 slots, after every conversion, and on a two-dataset graph.
#
# These are model-level equalities. In a real run the two profiles' gate inputs
# still differ (`Base.summarysize` of the `:full` graph varies while collection
# runs, the previous pass's graph is not adjusted, and `Base.gc_live_bytes`
# includes allocator overhead and garbage that differ by profile), so decisions
# near a threshold can differ; `:compact` is not a drop-in for pre-registered
# or benchmark runs.
#
# Run directly:
#   julia --project=. test/4_assembly/compact_qualmer_memory_gate_test.jl

import Test
import Mycelia
import FASTX
import MetaGraphsNext
import StableRNGs

"""
Reads with substitution and indel errors, half reverse-complemented, random
qualities. `duplicate_every` reuses the previous read's identifier every that
many reads (0 = unique identifiers).
"""
function memory_gate_reads(; seed::Int, genome_length::Int = 300, read_length::Int = 70,
        coverage::Int = 10, error_rate::Float64 = 0.05, duplicate_every::Int = 0)
    rng = StableRNGs.StableRNG(seed)
    bases = ('A', 'C', 'G', 'T')
    genome = String([rand(rng, bases) for _ in 1:genome_length])
    complement = Dict('A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A')
    n_reads = ceil(Int, coverage * genome_length / read_length)
    records = FASTX.FASTQ.Record[]
    for read_index in 1:n_reads
        start = rand(rng, 1:(genome_length - read_length + 1))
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
        name_index = duplicate_every > 0 && read_index % duplicate_every == 0 ?
                     read_index - 1 : read_index
        push!(records, FASTX.FASTQ.Record("read_$(name_index)", sequence, quality))
    end
    return records
end

"""
Reads of one region that opens with a 30-base homopolymer, so one k-mer occurs
many times per read (large evidence `Set`s) and is seen by every read (a large
observation `Dict`). Substitutions only; unique identifiers.
"""
function hub_reads(; seed::Int, n_reads::Int = 150, error_rate::Float64 = 0.03)
    rng = StableRNGs.StableRNG(seed)
    bases = ('A', 'C', 'G', 'T')
    region = repeat('A', 30) * String([rand(rng, bases) for _ in 1:90])
    records = FASTX.FASTQ.Record[]
    for read_index in 1:n_reads
        sequence = String([rand(rng) < error_rate ? rand(rng, bases) : base
                           for base in region])
        quality = String([Char(33 + rand(rng, 2:41)) for _ in sequence])
        push!(records, FASTX.FASTQ.Record("hub_read_$(read_index)", sequence, quality))
    end
    return records
end

"""
Run `f` with garbage collection disabled. `Base.summarysize` identifies objects
by address, and a collection during its walk can let a boxed temporary reuse a
seen address and skip a subtree, so exact byte comparisons need collection off.
"""
function without_collection(f)
    previous = GC.enable(false)
    try
        return f()
    finally
        GC.enable(previous)
    end
end

"""
`true` on the Julia versions where the `:full`-equivalent byte model is verified
(1.10); elsewhere the charge is measured on materialized `:full` objects and is
only required never to fall below the `:full` value.
"""
const EXACT_LAYOUT = Mycelia.Rhizomorph._COMPACT_VERIFIED_LAYOUT

const COMPACT_DATA_EXCLUDE = Union{DataType, Core.TypeName, Core.MethodInstance,
    Mycelia.Rhizomorph.CompactQualmerVertexData, Mycelia.Rhizomorph.CompactQualmerEdgeData}

"""
Check the gate inputs for one `:full` / `:compact` pair built from the same
input: equal lower bounds, a charge equal to (`exact`) or at least (otherwise)
`Base.summarysize` of the `:full` graph, and, on Julia 1.10, the compact data
model matching `Base.summarysize` of the `:compact` graph. Returns
`(full_bytes, compact_charge, compact_bytes)` measured with collection off.
"""
function check_gate_inputs(full_graph, compact_graph; exact::Bool = true)
    Test.@test Mycelia.Rhizomorph._is_compact_qualmer_graph(compact_graph)
    Test.@test !Mycelia.Rhizomorph._is_compact_qualmer_graph(full_graph)
    Test.@test Mycelia._indel_graph_live_adjustment(full_graph) == 0
    Test.@test Mycelia._indel_graph_memory_lower_bound(compact_graph) ==
               Mycelia._indel_graph_memory_lower_bound(full_graph)
    full_bytes, compact_charge,
    compact_bytes,
    compact_model = without_collection() do
        (Int(Base.summarysize(full_graph)),
            Mycelia._indel_graph_memory_bytes(compact_graph),
            Int(Base.summarysize(compact_graph)),
            Int(Base.summarysize(compact_graph; exclude = COMPACT_DATA_EXCLUDE)) +
            Mycelia.Rhizomorph._compact_actual_data_bytes(compact_graph))
    end
    if exact && EXACT_LAYOUT
        Test.@test compact_charge == full_bytes
    else
        Test.@test compact_charge >= full_bytes
    end
    if EXACT_LAYOUT
        Test.@test compact_model == compact_bytes
    end
    # With collection on, `Base.summarysize` of the :full graph can only report
    # less.
    Test.@test Mycelia._indel_graph_memory_bytes(compact_graph) >=
               Int(Base.summarysize(full_graph))
    # The compact layout is smaller than what it is charged, and the live-heap
    # adjustment is exactly the difference.
    Test.@test compact_bytes < compact_charge
    if EXACT_LAYOUT
        Test.@test Mycelia._indel_graph_live_adjustment(compact_graph) ==
                   compact_charge - compact_bytes
    end
    return (full_bytes, compact_charge, compact_bytes)
end

"""
Gate decisions for both profiles at and around every threshold, with each
profile given the live-heap reading it would actually see: the same other heap
plus its own graph. Decisions must be identical.
"""
function check_gate_decisions(full_graph, compact_graph, full_bytes, compact_bytes)
    other_bytes = 2 * full_bytes
    full_live = other_bytes + full_bytes
    compact_live = other_bytes + compact_bytes
    full_lower_bound = Mycelia._indel_graph_memory_lower_bound(full_graph)
    checked = 0
    for variants in (2, 4)
        fit_threshold = (variants - 1) * full_bytes + full_live
        overflow_threshold = variants * full_lower_bound
        shortcut_threshold = variants * full_live
        limits = Int[]
        for threshold in (fit_threshold, overflow_threshold, shortcut_threshold),
            offset in -2:2

            push!(limits, threshold + offset)
        end
        for limit in limits
            decide(graph, live) =
                without_collection() do
                    Mycelia._indel_graph_variants_fit_memory(graph, variants, limit;
                        read_live_bytes = () -> live)
                end
            Test.@test decide(full_graph, full_live) == decide(compact_graph, compact_live)
            preflight(graph, live) =
                without_collection() do
                    Mycelia._indel_graph_memory_preflight_refuses(graph, limit;
                        read_live_bytes = () -> live)
                end
            Test.@test preflight(full_graph, full_live) ==
                       preflight(compact_graph, compact_live)
            checked += 1
        end
        # The thresholds separate admit from refuse.
        Test.@test without_collection() do
            Mycelia._indel_graph_variants_fit_memory(compact_graph, variants,
                fit_threshold; read_live_bytes = () -> compact_live)
        end
        Test.@test !without_collection() do
            Mycelia._indel_graph_variants_fit_memory(compact_graph, variants,
                fit_threshold - 1; read_live_bytes = () -> compact_live)
        end
    end
    return checked
end

"""
`:full` / `:compact` graphs of `records` at `k`: single-strand, double-strand
(once and twice), canonical and back to single-strand.
"""
function conversion_pairs(records, k)
    pairs = Dict{String, Tuple{Any, Any}}()
    graphs = Dict{Symbol, Dict{String, Any}}()
    for profile in (:full, :compact)
        singlestrand = Mycelia.Rhizomorph.build_qualmer_graph(records, k;
            mode = :singlestrand, memory_profile = profile)
        doublestrand = Mycelia.Rhizomorph.convert_to_doublestrand(singlestrand)
        canonical = Mycelia.Rhizomorph.convert_to_canonical(singlestrand)
        graphs[profile] = Dict{String, Any}(
            "singlestrand" => singlestrand,
            "doublestrand" => doublestrand,
            "doublestrand twice" => Mycelia.Rhizomorph.convert_to_doublestrand(doublestrand),
            "canonical" => canonical,
            "unfolded canonical" => Mycelia.Rhizomorph.convert_to_singlestrand(canonical))
    end
    for name in keys(graphs[:full])
        pairs[name] = (graphs[:full][name], graphs[:compact][name])
    end
    return pairs
end

Test.@testset "compact qualmer profile: :full-equivalent memory gate" begin
    Test.@testset "stress graphs with large containers" begin
        for (name, (full_graph, compact_graph)) in conversion_pairs(hub_reads(seed = 5), 5)
            # (Unfolding a canonical graph leaves some vertices without evidence.)
            observations_slots = maximum(
                label -> maximum((length(observations.slots)
                                  for observations in values(full_graph[label].evidence));
                    init = 0),
                MetaGraphsNext.labels(full_graph))
            set_slots = maximum(
                label -> maximum((length(entries.dict.slots)
                                  for observations in values(full_graph[label].evidence)
                                  for entries in values(observations)); init = 0),
                MetaGraphsNext.labels(full_graph))
            # Containers must grow past 16 slots, or this tests nothing new.
            Test.@test observations_slots >= 256
            Test.@test set_slots >= 64
            full_bytes, _, compact_bytes = check_gate_inputs(full_graph, compact_graph)
            Test.@test check_gate_decisions(
                full_graph, compact_graph, full_bytes, compact_bytes) > 0
        end
    end

    Test.@testset "two datasets" begin
        graphs = Dict{Symbol, Any}()
        for profile in (:full, :compact)
            graph = Mycelia.Rhizomorph.build_qualmer_graph(hub_reads(seed = 6), 5;
                mode = :singlestrand, memory_profile = profile)
            Mycelia.Rhizomorph.add_observations_to_graph!(graph,
                memory_gate_reads(seed = 7, coverage = 4), 5; dataset_id = "dataset_02")
            Mycelia.Rhizomorph.add_observations_to_graph!(graph, hub_reads(seed = 8), 5;
                dataset_id = "dataset_02")
            graphs[profile] = graph
        end
        Test.@test any(
            label -> length(Mycelia.Rhizomorph.get_all_dataset_ids(graphs[:compact][label])) ==
                     2, MetaGraphsNext.labels(graphs[:compact]))
        check_gate_inputs(graphs[:full], graphs[:compact])
        doublestrand = Dict(profile => Mycelia.Rhizomorph.convert_to_doublestrand(graphs[profile])
        for profile in (:full, :compact))
        full_bytes, _,
        compact_bytes = check_gate_inputs(
            doublestrand[:full], doublestrand[:compact])
        Test.@test check_gate_decisions(doublestrand[:full], doublestrand[:compact],
            full_bytes, compact_bytes) > 0
    end

    Test.@testset "graph charge, $(mode), k=$(k), duplicate_every=$(duplicate_every)" for mode in
                                                                                          (
            :singlestrand, :doublestrand, :canonical), k in (5, 11, 21),
        duplicate_every in (0, 4)

        records = memory_gate_reads(seed = 40 + k, duplicate_every = duplicate_every)
        full_graph = Mycelia.Rhizomorph.build_qualmer_graph(records, k; mode = mode,
            memory_profile = :full)
        compact_graph = Mycelia.Rhizomorph.build_qualmer_graph(records, k; mode = mode,
            memory_profile = :compact)
        full_bytes, compact_charge,
        compact_bytes = check_gate_inputs(
            full_graph, compact_graph)
        if duplicate_every == 0
            Test.@test check_gate_decisions(
                full_graph, compact_graph, full_bytes, compact_bytes) > 0
        else
            # A duplicated read ID is a second String object, which :full holds
            # wherever it created a container key; the charge includes exactly
            # those objects (equality is checked above), and in any case
            # exceeds :full by at most their bytes.
            table = compact_graph[first(MetaGraphsNext.labels(compact_graph))].table
            Test.@test table.alias_string_bytes > 0
            if EXACT_LAYOUT
                Test.@test 0 <= compact_charge - full_bytes <= table.alias_string_bytes
            end
        end
    end

    Test.@testset "the live-heap reading is adjusted for a :compact graph" begin
        # Reviewer scenario: :compact graph 1 GB, :full-equivalent 3 GB, other
        # live heap 0.5 GB, 4 variants, a 6.5 GB limit. :full refuses
        # ((4 - 1) * 3 > 6.5 - 3.5); an unadjusted :compact reading (1.5 GB)
        # would pass the live-heap shortcut (1.5 <= 6.5 / 4) and admit.
        graph = Mycelia.Rhizomorph.build_qualmer_graph(memory_gate_reads(seed = 3), 11;
            mode = :doublestrand, memory_profile = :compact)
        gigabyte = 1_000_000_000
        decide(limit;
            live,
            adjustment) = Mycelia._indel_graph_variants_fit_memory(
            graph, 4, limit;
            measure_graph_bytes = _ -> 3 * gigabyte,
            measure_graph_lower_bound = _ -> 2 * gigabyte,
            read_live_bytes = () -> live,
            measure_live_adjustment = _ -> adjustment)
        full_like(limit) = decide(limit; live = 3_500_000_000, adjustment = 0)
        compact_like(limit) = decide(limit; live = 1_500_000_000, adjustment = 2 * gigabyte)
        Test.@test !full_like(6_500_000_000)
        Test.@test !compact_like(6_500_000_000)
        Test.@test decide(6_500_000_000; live = 1_500_000_000, adjustment = 0)
        # Both admit at a 20 GB limit (3.5 <= 20 / 4).
        Test.@test full_like(20 * gigabyte)
        Test.@test compact_like(20 * gigabyte)
        # Both admit through the measured rule: (4 - 1) * 3 <= 13 - 3.5.
        Test.@test full_like(13 * gigabyte)
        Test.@test compact_like(13 * gigabyte)
        preflight(limit;
            live,
            adjustment) = Mycelia._indel_graph_memory_preflight_refuses(
            graph, limit;
            measure_graph_lower_bound = _ -> 2 * gigabyte,
            read_live_bytes = () -> live,
            measure_live_adjustment = _ -> adjustment)
        for limit in (3 * gigabyte, 6_500_000_000, 20 * gigabyte)
            Test.@test preflight(limit; live = 3_500_000_000, adjustment = 0) ==
                       preflight(limit; live = 1_500_000_000, adjustment = 2 * gigabyte)
        end
        # The default adjustment of a real :compact graph is positive and makes
        # the shortcut's premise hold: compact bytes + adjustment == charge.
        adjustment = Mycelia._indel_graph_live_adjustment(graph)
        Test.@test adjustment > 0
        if EXACT_LAYOUT
            charge,
            compact_bytes = without_collection() do
                (Mycelia._indel_graph_memory_bytes(graph), Int(Base.summarysize(graph)))
            end
            Test.@test compact_bytes + adjustment == charge
        end
    end

    Test.@testset "the adjustment is computed only when a reading could admit" begin
        graph = Mycelia.Rhizomorph.build_qualmer_graph(memory_gate_reads(seed = 13), 11;
            mode = :doublestrand, memory_profile = :compact)
        calls = Ref(0)
        measure = function (g)
            calls[] += 1
            return Mycelia._indel_graph_live_adjustment(g)
        end
        lower_bound = Mycelia._indel_graph_memory_lower_bound(graph)
        # An unadjusted reading that cannot prove a fit, then a lower bound that
        # proves the overflow: refused without computing the adjustment.
        limit = 2 * lower_bound - 1
        Test.@test !Mycelia._indel_graph_variants_fit_memory(graph, 2, limit;
            read_live_bytes = () -> limit, measure_live_adjustment = measure)
        Test.@test Mycelia._indel_graph_memory_preflight_refuses(graph, limit;
            read_live_bytes = () -> limit, measure_live_adjustment = measure)
        Test.@test calls[] == 0
        # The measured rule refuses on the unadjusted reading: refused without
        # computing the adjustment (60 > 100 / 2; (2 - 1) * 1000 > 100 - 60).
        Test.@test !Mycelia._indel_graph_variants_fit_memory(graph, 2, 100;
            measure_graph_bytes = _ -> 1000, measure_graph_lower_bound = _ -> 1,
            read_live_bytes = () -> 60, measure_live_adjustment = measure)
        Test.@test calls[] == 0
        # An unadjusted reading that would prove a fit: the adjustment is computed
        # once.
        adjustment = Mycelia._indel_graph_live_adjustment(graph)
        Test.@test adjustment > 0
        huge_limit = 10^15
        Test.@test Mycelia._indel_graph_variants_fit_memory(graph, 2, huge_limit;
            read_live_bytes = () -> 1, measure_live_adjustment = measure)
        Test.@test calls[] == 1
        # Telemetry takes a fresh live-heap reading and, for a :compact graph,
        # adds a freshly computed adjustment.
        telemetry = Mycelia._indel_graph_memory_telemetry(graph, 2, huge_limit, "probe")
        Test.@test telemetry["current_live_bytes"] > adjustment
        Test.@test telemetry["projected_peak_bytes"] ==
                   telemetry["current_live_bytes"] + telemetry["measured_graph_bytes"]
    end

    Test.@testset "a pruned copy sharing the table gets a 0 adjustment, not an error" begin
        # Many reads (a large shared ID table); keep only the three vertices with
        # the fewest observations, then copy again so the label tables shrink to
        # the remaining vertices, as a cleaned copy's would.
        graph = Mycelia.Rhizomorph.build_qualmer_graph(
            memory_gate_reads(seed = 17, coverage = 100), 11;
            mode = :doublestrand, memory_profile = :compact)
        labels = sort(collect(MetaGraphsNext.labels(graph));
            by = label -> Mycelia.Rhizomorph.count_total_observations(graph[label]))
        pruned = Mycelia.Rhizomorph._copy_graph_topology(graph)
        for label in labels[4:end]
            MetaGraphsNext.rem_vertex!(pruned, MetaGraphsNext.code_for(pruned, label))
        end
        pruned = Mycelia.Rhizomorph._copy_graph_topology(pruned)
        Test.@test length(collect(MetaGraphsNext.labels(pruned))) == 3
        Test.@test pruned[first(MetaGraphsNext.labels(pruned))].table ===
                   graph[first(MetaGraphsNext.labels(graph))].table
        # The shared table outweighs what the three remaining vertices would hold
        # under :full, so the raw difference is negative ...
        Test.@test Mycelia.Rhizomorph._compact_full_data_bytes(pruned) <
                   Mycelia.Rhizomorph._compact_actual_data_bytes(pruned)
        # ... and the adjustment is 0 rather than an error.
        Test.@test Mycelia.Rhizomorph._compact_live_heap_adjustment(pruned) == 0
        Test.@test Mycelia._indel_graph_live_adjustment(pruned) == 0
        Test.@test Mycelia._indel_graph_variants_fit_memory(pruned, 2, 10^15;
            read_live_bytes = () -> 1)
    end
end
