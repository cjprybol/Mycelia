# The indel-decode memory gate must decide the same way under
# `qualmer_memory_profile = :compact` as under `:full`, so a `:compact` graph is
# charged the bytes the same evidence occupies under `:full`, computed from
# counts, never its own smaller size. These tests require:
#   - the `Dict` slot model behind that charge to match Julia's `Dict`;
#   - `_indel_graph_memory_lower_bound` to be EQUAL under both profiles;
#   - `_indel_graph_memory_bytes(compact)` to EQUAL `Base.summarysize` of the
#     `:full` graph when no collection runs during the walks (unique read IDs),
#     and never to fall below it (duplicated read IDs);
#   - every gate decision on the same live-heap reading to be identical.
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

Test.@testset "compact qualmer profile: :full-equivalent memory gate" begin
    Test.@testset "Dict slot model matches Julia's Dict" begin
        for n in 0:1500
            dict = Dict{String, Nothing}()
            for i in 1:n
                dict["key_$(i)"] = nothing
            end
            Test.@test length(dict.slots) ==
                       Mycelia.Rhizomorph._compact_dict_slots_after(16, 0, n)
        end
        for presized in (0, 1, 5, 10, 11, 43, 200), extra in (0, 1, 7, 60, 900)

            dict = sizehint!(Dict{String, Nothing}(), presized)
            Test.@test length(dict.slots) ==
                       Mycelia.Rhizomorph._compact_presized_slots(presized)
            for i in 1:(presized + extra)
                dict["key_$(i)"] = nothing
            end
            Test.@test length(dict.slots) == Mycelia.Rhizomorph._compact_dict_slots_after(
                Mycelia.Rhizomorph._compact_presized_slots(presized), presized,
                presized + extra)
        end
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
        Test.@test Mycelia.Rhizomorph._is_compact_qualmer_graph(compact_graph)
        Test.@test !Mycelia.Rhizomorph._is_compact_qualmer_graph(full_graph)

        full_lower_bound = Mycelia._indel_graph_memory_lower_bound(full_graph)
        Test.@test full_lower_bound > 0
        Test.@test Mycelia._indel_graph_memory_lower_bound(compact_graph) ==
                   full_lower_bound

        full_bytes,
        compact_charge = without_collection() do
            (Int(Base.summarysize(full_graph)),
                Mycelia._indel_graph_memory_bytes(compact_graph))
        end
        if duplicate_every == 0
            Test.@test compact_charge == full_bytes
        else
            # A duplicated read ID may or may not leave a second String object
            # in the :full graph; the charge counts every one it saw.
            Test.@test compact_charge >= full_bytes
        end
        # With collection on, `Base.summarysize` of the :full graph can only
        # report less.
        Test.@test Mycelia._indel_graph_memory_bytes(compact_graph) >=
                   Int(Base.summarysize(full_graph))
        # The compact layout itself is far smaller than what it is charged.
        Test.@test Base.summarysize(compact_graph) < compact_charge

        if duplicate_every == 0
            # Identical decisions on identical live-heap readings, at and around
            # every threshold the rules use.
            # Larger than the graph, so the live-heap shortcut cannot admit at
            # the fit threshold and the measured rule decides.
            live_bytes = 2 * full_bytes
            for variants in (2, 4)
                fit_threshold = (variants - 1) * full_bytes + live_bytes
                overflow_threshold = variants * full_lower_bound
                limits = Int[]
                for threshold in (fit_threshold, overflow_threshold), offset in -2:2

                    push!(limits, threshold + offset)
                end
                push!(limits, variants * live_bytes - 1, variants * live_bytes)
                for limit in limits
                    decide(graph) =
                        without_collection() do
                            Mycelia._indel_graph_variants_fit_memory(
                                graph, variants, limit;
                                read_live_bytes = () -> live_bytes)
                        end
                    Test.@test decide(full_graph) == decide(compact_graph)
                    preflight(graph) = Mycelia._indel_graph_memory_preflight_refuses(graph,
                        limit; read_live_bytes = () -> live_bytes)
                    Test.@test preflight(full_graph) == preflight(compact_graph)
                end
                # The thresholds do separate admit from refuse.
                decide_at(limit) =
                    without_collection() do
                        Mycelia._indel_graph_variants_fit_memory(
                            compact_graph, variants, limit;
                            read_live_bytes = () -> live_bytes)
                    end
                Test.@test decide_at(fit_threshold)
                Test.@test !decide_at(fit_threshold - 1)
            end
        end
    end
end
