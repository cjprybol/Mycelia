# From the Mycelia base directory, run the tests with:
#
# ```bash
# julia --project=. -e 'include("test/4_assembly/traversal_min_quality_guard_test.jl")'
# ```
#
# td-zhua: in-range traversal_min_quality must not silently empty a graph;
# prune counts actual deletions; get_vertex_joint_quality validates
# observation lengths; the withdrawn 60.0 band rationale is not stated
# as fact.

import Test
import Mycelia
import FASTX
import BioSequences
import Kmers
import MetaGraphsNext
import Logging
import StableRNGs

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))

const HIGH_REF = "ATCGGCTAATGCCGATTGCACGTACGTTAGCTAGGCATG"  # 39 bp, no k=7 repeats
const LOW_REF  = "GGTTAACCGGAATTCCGGTTAACCATGCGTTAGCCTAAGGTTAACCGGAATTCCGGTTAACC"

# One observation per k-mer so joint quality equals the raw per-base Phred
# (overlapping tiles would compound and clamp, hiding the floor).
function singleton_fastq(ref::AbstractString, qual_char::Char; k::Int = 7, prefix::String = "r")
    reads = FASTX.FASTQ.Record[]
    for i in 1:(length(ref) - k + 1)
        sub = ref[i:(i + k - 1)]
        push!(reads, FASTX.FASTQ.Record("$(prefix)$(i)", sub, repeat(qual_char, k)))
    end
    return reads
end

struct WarnCollector <: Logging.AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::WarnCollector) = Logging.Warn
Logging.shouldlog(::WarnCollector, args...) = true
Logging.catch_exceptions(::WarnCollector) = false
function Logging.handle_message(logger::WarnCollector, level, message, _module, group, id,
        file, line; kwargs...)
    push!(logger.msgs, string(message))
    return nothing
end

function run_capturing_warnings(f)
    collector = WarnCollector(String[])
    result = nothing
    err = nothing
    try
        Logging.with_logger(collector) do
            result = f()
        end
    catch e
        err = e
    end
    return result, collector.msgs, err
end

Test.@testset "traversal_min_quality guards (td-zhua)" begin
    Test.@testset "prune counts actual deletions and evidence mass" begin
        reads = singleton_fastq(HIGH_REF, 'I')  # Q40
        graph = Mycelia.Rhizomorph.build_qualmer_graph(
            Mycelia.Rhizomorph._prepare_fastq_observations(reads),
            7;
            mode = :singlestrand,
        )
        before = length(collect(MetaGraphsNext.labels(graph)))
        Test.@test before > 0
        pruned, n, mass_before, mass_pruned =
            Mycelia.Rhizomorph._prune_qualmer_graph_by_quality(graph, 50.0)  # all joint Q40 < 50
        after = length(collect(MetaGraphsNext.labels(pruned)))
        Test.@test n == before - after
        Test.@test after == 0
        Test.@test n == before
        # One read per k-mer window, so mass is one evidence entry per window.
        Test.@test mass_before == length(reads)
        Test.@test mass_pruned == mass_before
    end

    Test.@testset "in-range floor that empties a non-empty graph errors" begin
        reads = singleton_fastq(HIGH_REF, 'I')
        cfg = Mycelia.Rhizomorph.AssemblyConfig(;
            k = 7,
            use_quality_scores = true,
            graph_mode = Mycelia.Rhizomorph.SingleStrand,
            traversal_weighting = :quality,
            traversal_min_quality = 200.0,
        )
        result, warnings, err = run_capturing_warnings() do
            Mycelia.Rhizomorph.assemble_genome(reads, cfg)
        end
        Test.@test err isa ArgumentError
        Test.@test result === nothing
        msg = sprint(showerror, err)
        Test.@test occursin("traversal_min_quality=", msg)
        Test.@test occursin("non-empty", msg)
        # The message names the remedy.
        Test.@test occursin("traversal_weighting=:evidence", msg)
    end

    Test.@testset "a partial prune records the pruned evidence mass without warning" begin
        # Q40 k-mers (joint 40) plus a longer stretch of Q2 k-mers (joint 2 per
        # observation) so a floor of 20 prunes a majority of the observation mass
        # but not all of it. Python model of this fixture (not the Julia path):
        # 55 of 89 evidence entries pruned (0.62), 35 of 68 vertices. There is
        # deliberately no partial-prune warning (see the comment at the prune
        # call in assembly.jl); the shares are reported in assembly_stats.
        reads = vcat(
            singleton_fastq(HIGH_REF, 'I'; prefix = "h"),
            singleton_fastq(LOW_REF, '#'; prefix = "l"),
        )  # '#' is Phred+33 Q2
        cfg = Mycelia.Rhizomorph.AssemblyConfig(;
            k = 7,
            use_quality_scores = true,
            graph_mode = Mycelia.Rhizomorph.SingleStrand,
            traversal_weighting = :quality,
            traversal_min_quality = 20.0,
        )
        result, warnings, err = run_capturing_warnings() do
            Mycelia.Rhizomorph.assemble_genome(reads, cfg)
        end
        Test.@test err === nothing
        # Singleton k-mer reads have no transitions, so contigs may be empty;
        # the guard is that a partial prune does not error or warn.
        Test.@test result !== nothing
        Test.@test !any(occursin("traversal_min_quality", w) for w in warnings)
        stats = result === nothing ? Dict{String,Any}() : result.assembly_stats
        Test.@test haskey(stats, "traversal_quality_vertices_before")
        Test.@test haskey(stats, "traversal_quality_mass_before")
        Test.@test haskey(stats, "traversal_quality_mass_pruned")
        if haskey(stats, "traversal_quality_vertices_before") &&
           haskey(stats, "traversal_quality_pruned_vertices")
            Test.@test stats["traversal_quality_vertices_before"] >
                       stats["traversal_quality_pruned_vertices"]
            Test.@test stats["traversal_quality_pruned_vertices"] > 0
        end
        if haskey(stats, "traversal_quality_mass_before") &&
           haskey(stats, "traversal_quality_mass_pruned")
            Test.@test stats["traversal_quality_mass_before"] >
                       stats["traversal_quality_mass_pruned"]
            Test.@test stats["traversal_quality_mass_pruned"] /
                       stats["traversal_quality_mass_before"] >= 0.5
        end
    end

    Test.@testset "ordinary :quality run on the oracle fixture records both shares" begin
        # Same construction as test/4_assembly/qualmer_quality_channel_test.jl:
        # 600 bp genome, k=11, 120 bp reads at 12x, 2% substitutions; errors Q2,
        # clean bases Q40; default floor 60. The floor prunes most VERTICES here
        # (error k-mers are many, each seen about once; ~70% in a Python model)
        # but less than half the evidence MASS (~20%; at least 1 - 0.98^11 = 0.20).
        # Neither share triggers a warning; both are reported in assembly_stats.
        rng = StableRNGs.StableRNG(4219)
        bases_pool =
            [BioSequences.DNA_A, BioSequences.DNA_C, BioSequences.DNA_G, BioSequences.DNA_T]
        genome = BioSequences.LongDNA{4}(rand(rng, bases_pool, 600))
        k = 11
        read_length = 120
        coverage = 12
        oracle_records = FASTX.FASTQ.Record[]
        for i in 1:((length(genome) * coverage) ÷ read_length)
            start = rand(rng, 1:(length(genome) - read_length + 1))
            bases = collect(genome[start:(start + read_length - 1)])
            quals = fill(UInt8(0x28), read_length)
            for position in 1:read_length
                if rand(rng) < 0.02
                    bases[position] = rand(rng, filter(!=(bases[position]), bases_pool))
                    quals[position] = 0x02
                end
            end
            push!(
                oracle_records,
                FASTX.FASTQ.Record("read_$(i)", BioSequences.LongDNA{4}(bases), quals),
            )
        end
        result, warnings, err = run_capturing_warnings() do
            Mycelia.Rhizomorph.assemble_genome(
                oracle_records;
                k = k,
                verbose = false,
                traversal_weighting = :quality,
            )
        end
        Test.@test err === nothing
        Test.@test result !== nothing
        Test.@test !any(occursin("traversal_min_quality", w) for w in warnings)
        stats = result === nothing ? Dict{String,Any}() : result.assembly_stats
        if haskey(stats, "traversal_quality_mass_before") &&
           haskey(stats, "traversal_quality_mass_pruned")
            Test.@test stats["traversal_quality_mass_pruned"] > 0
            Test.@test stats["traversal_quality_mass_pruned"] /
                       stats["traversal_quality_mass_before"] < 0.5
        else
            Test.@test false
        end
        # Pin that the two recorded shares really differ on ordinary data, which is
        # why neither is used as a warning trigger.
        if haskey(stats, "traversal_quality_vertices_before") &&
           haskey(stats, "traversal_quality_pruned_vertices")
            Test.@test stats["traversal_quality_pruned_vertices"] /
                       stats["traversal_quality_vertices_before"] >= 0.5
        else
            Test.@test false
        end
    end

    Test.@testset "get_vertex_joint_quality rejects unequal observation lengths" begin
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex = Mycelia.Rhizomorph.QualmerVertexData(kmer)
        long = Mycelia.Rhizomorph.QualityEvidenceEntry(1, Mycelia.Rhizomorph.Forward, UInt8[63, 63, 63])  # Q30 + 33
        short = Mycelia.Rhizomorph.QualityEvidenceEntry(1, Mycelia.Rhizomorph.Forward, UInt8[63, 63])     # length 2
        vertex.evidence["test"] = Dict(
            "read_a" => Set([long]),
            "read_b" => Set([short]),
        )
        err = Test.@test_throws ArgumentError Mycelia.Rhizomorph.get_vertex_joint_quality(vertex, "test")
        Test.@test occursin("length", sprint(showerror, err.value))
    end

    Test.@testset "60.0 default's withdrawn band rationale is not stated as fact" begin
        assembly_src = read(joinpath(REPO_ROOT, "src", "rhizomorph", "assembly.jl"), String)
        # Isolate the traversal_min_quality field comment (before the constructor).
        m = match(r"traversal_min_quality::Float64\n"s, assembly_src)
        Test.@test m !== nothing
        # The comment block immediately above the field.
        idx = findfirst("JOINT-quality floor consulted ONLY when traversal_weighting=:quality", assembly_src)
        Test.@test idx !== nothing
        block = assembly_src[idx.start:m.offset]
        Test.@test occursin(r"(?i)withdrawn", block)
        Test.@test !occursin(
            r"100-255\s+extreme\s+\(many high-quality observations; essentially certain\)",
            block)
        # The probe README justified the same default with the withdrawn bands.
        readme = read(joinpath(REPO_ROOT, "benchmarking", "results",
            "qualmer_quality_channel_probe", "README.md"), String)
        Test.@test !occursin(r"60-100 high \(multiple\), 100-255 extreme\. The 60\.0 default", readme)
    end
end
