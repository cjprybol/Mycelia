# End-to-end parity of `qualmer_memory_profile = :compact` with `:full` on the
# `:iterative` corrector (`:scalable` strategy): corrected reads, contigs, FASTQ
# contigs and `assembly_stats` must be byte-identical, apart from the profile
# field (if recorded) and `assembly_date`, the one field that also differs
# between two `:full` runs of the same input. One fixture is ONT-like with
# indels and exercises the indel decode; one is Illumina-like (substitutions
# only).
#
# Run directly:
#   julia --project=. test/4_assembly/compact_qualmer_corrector_parity_test.jl

import Test
import Mycelia
import FASTX
import StableRNGs

"""
Reads from a random genome with substitution, insertion and deletion errors at
`error_rate` (`indel_fraction` of the errors are indels), half
reverse-complemented. Per-base Phred qualities are drawn from `quality_range`,
or are a constant Q15 when it is `nothing`.
"""
function corrector_parity_reads(; seed::Int, genome_length::Int = 800,
        read_length::Int = 150, coverage::Int = 20, error_rate::Float64 = 0.06,
        indel_fraction::Float64 = 2 / 3, quality_range = 8:30)
    rng = StableRNGs.StableRNG(seed)
    bases = ('A', 'C', 'G', 'T')
    genome = String([rand(rng, bases) for _ in 1:genome_length])
    complement = Dict('A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A')
    n_reads = ceil(Int, coverage * genome_length / read_length)
    substitution_rate = error_rate * (1 - indel_fraction)
    deletion_rate = substitution_rate + error_rate * indel_fraction / 2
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
            if draw < substitution_rate
                push!(observed, rand(rng, filter(!=(base), bases)))
            elseif draw < deletion_rate
                continue
            elseif draw < error_rate
                push!(observed, rand(rng, bases))
                push!(observed, base)
            else
                push!(observed, base)
            end
        end
        sequence = String(observed)
        quality = quality_range === nothing ? repeat(Char(15 + 33), length(sequence)) :
                  String([Char(33 + rand(rng, quality_range)) for _ in sequence])
        push!(records, FASTX.FASTQ.Record("read_$(read_index)", sequence, quality))
    end
    return records
end

# `assembly_date` is the wall-clock stamp of the run, the only field that differs
# between two `:full` runs of the same input; the profile itself is allowed to
# differ. Every other field must match.
const NON_OUTPUT_STATS = ("assembly_date", "qualmer_memory_profile")

function comparable_stats(stats::AbstractDict)
    return Dict(key => value for (key, value) in stats if !(key in NON_OUTPUT_STATS))
end

function corrector_run(records; qualmer_memory_profile::Symbol, k::Int,
        sequencing_tech::Symbol)
    return mktempdir() do output_dir
        result = Mycelia.Rhizomorph.assemble_genome(records; k = k,
            corrector = :iterative, strategy = :scalable,
            sequencing_tech = sequencing_tech, verbose = false,
            reassembly_k_policy = :fixed, output_dir = output_dir,
            qualmer_memory_profile = qualmer_memory_profile)
        corrected = read(joinpath(output_dir, "corrected.fastq"), String)
        (; result, corrected)
    end
end

Test.@testset "compact qualmer profile: :iterative corrector output matches :full" begin
    fixtures = [
        (name = "nanopore, indels", sequencing_tech = :nanopore, k = 15,
            records = corrector_parity_reads(seed = 2026, error_rate = 0.06,
                quality_range = nothing)),
        (name = "illumina, substitutions", sequencing_tech = :illumina, k = 15,
            records = corrector_parity_reads(seed = 2027, error_rate = 0.01,
                indel_fraction = 0.0, quality_range = 20:40))
    ]
    Test.@testset "$(fixture.name)" for fixture in fixtures
        full = corrector_run(fixture.records; qualmer_memory_profile = :full,
            k = fixture.k, sequencing_tech = fixture.sequencing_tech)
        full_again = corrector_run(fixture.records; qualmer_memory_profile = :full,
            k = fixture.k, sequencing_tech = fixture.sequencing_tech)
        compact = corrector_run(fixture.records; qualmer_memory_profile = :compact,
            k = fixture.k, sequencing_tech = fixture.sequencing_tech)
        full_stats = full.result.assembly_stats
        compact_stats = compact.result.assembly_stats

        if fixture.sequencing_tech == :nanopore
            # The fixture must reach the indel decode, or it pins nothing there.
            Test.@test full_stats["indel_attempted"] > 0
            Test.@test full_stats["indel_completed"] > 0
        else
            Test.@test full_stats["indel_attempted"] == 0
        end
        Test.@test !isempty(full.result.contigs)

        # Prove each run used its profile: the contig graph (the corrector's
        # final-pass graph when it is reused, a rebuild otherwise) has the
        # profile's vertex type. The corrector itself is checked directly below.
        Test.@test full_stats["reassembly_graph_reused"] ==
                   compact_stats["reassembly_graph_reused"]
        vertex_type(result) = valtype(result.graph.vertex_properties).parameters[2]
        Test.@test full.result.graph !== nothing
        Test.@test compact.result.graph !== nothing
        Test.@test vertex_type(full.result) <: Mycelia.Rhizomorph.QualmerVertexData
        Test.@test vertex_type(compact.result) <: Mycelia.Rhizomorph.CompactQualmerVertexData

        # The comparison is meaningful only where :full reproduces itself.
        Test.@test full_again.corrected == full.corrected
        Test.@test full_again.result.contigs == full.result.contigs
        Test.@test comparable_stats(full_again.result.assembly_stats) ==
                   comparable_stats(full_stats)

        Test.@test compact.corrected == full.corrected
        Test.@test compact.result.contigs == full.result.contigs
        Test.@test compact.result.contig_names == full.result.contig_names
        Test.@test string.(compact.result.fastq_contigs) ==
                   string.(full.result.fastq_contigs)
        Test.@test comparable_stats(compact_stats) == comparable_stats(full_stats)
        differing = [key
                     for key in union(keys(full_stats), keys(compact_stats))
                     if !isequal(get(full_stats, key, nothing), get(compact_stats, key, nothing))]
        isempty(setdiff(differing, NON_OUTPUT_STATS)) ||
            @info "assembly_stats fields differing between profiles" differing
        Test.@test Set(keys(comparable_stats(compact_stats))) ==
                   Set(keys(comparable_stats(full_stats)))
    end

    Test.@testset "the corrector builds its pass graphs with the requested profile" begin
        records = fixtures[1].records
        runs = Dict{Symbol, Any}()
        for profile in (:full, :compact)
            runs[profile] = mktempdir() do directory
                input = joinpath(directory, "reads.fastq")
                open(input, "w") do io
                    writer = FASTX.FASTQ.Writer(io)
                    for record in records
                        write(writer, record)
                    end
                    close(writer)
                end
                result = Mycelia.mycelia_iterative_assemble(input; max_k = 53,
                    n_k_rungs = 1, max_iterations_per_k = 1, graph_mode = :doublestrand,
                    qualmer_memory_profile = profile, verbose = false,
                    enable_checkpointing = false,
                    output_dir = joinpath(directory, "corrector"))
                final_graph = result[:final_graph]
                (vertex_type = final_graph === nothing ? Nothing :
                               valtype(final_graph.vertex_properties).parameters[2],
                    corrected = read(result[:metadata][:final_fastq_file], String))
            end
        end
        Test.@test runs[:full].vertex_type <: Mycelia.Rhizomorph.QualmerVertexData
        Test.@test runs[:compact].vertex_type <: Mycelia.Rhizomorph.CompactQualmerVertexData
        Test.@test runs[:compact].corrected == runs[:full].corrected
    end
end
