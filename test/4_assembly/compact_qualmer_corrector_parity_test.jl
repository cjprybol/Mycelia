# End-to-end parity of `qualmer_memory_profile = :compact` with `:full` on the
# `:iterative` corrector (`:scalable` strategy): corrected reads, contigs, FASTQ
# contigs and `assembly_stats` must be byte-identical, apart from the
# `qualmer_memory_profile` field itself and fields that differ between two
# `:full` runs of the same input (wall-clock timings and run-local paths). One
# fixture is ONT-like with indels and exercises the indel decode; one is
# Illumina-like (substitutions only).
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
reverse-complemented, with random per-base Phred qualities.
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
        quality = String([Char(33 + rand(rng, quality_range)) for _ in sequence])
        push!(records, FASTX.FASTQ.Record("read_$(read_index)", sequence, quality))
    end
    return records
end

# Fields that differ between two `:full` runs of the same input: elapsed times
# and the run's own output paths. Every other field must match.
const RUN_LOCAL_STATS_PATTERN = r"(time|seconds|elapsed|_path$|fastq$|_dir$)"

function comparable_stats(stats::AbstractDict)
    return Dict(key => value
    for (key, value) in stats
    if key != "qualmer_memory_profile" && !occursin(RUN_LOCAL_STATS_PATTERN, key))
end

function corrector_run(records, profile::Symbol; k::Int, sequencing_tech::Symbol)
    return mktempdir() do output_dir
        result = Mycelia.Rhizomorph.assemble_genome(records; k = k,
            corrector = :iterative, strategy = :scalable,
            sequencing_tech = sequencing_tech, verbose = false,
            reassembly_k_policy = :fixed, output_dir = output_dir,
            qualmer_memory_profile = profile)
        corrected = read(joinpath(output_dir, "corrected.fastq"), String)
        (; result, corrected)
    end
end

Test.@testset "compact qualmer profile: :iterative corrector output matches :full" begin
    fixtures = [
        (name = "nanopore, indels", sequencing_tech = :nanopore, k = 15,
            records = corrector_parity_reads(seed = 2026, error_rate = 0.06)),
        (name = "illumina, substitutions", sequencing_tech = :illumina, k = 15,
            records = corrector_parity_reads(seed = 2027, error_rate = 0.01,
                indel_fraction = 0.0, quality_range = 20:40))
    ]
    Test.@testset "$(fixture.name)" for fixture in fixtures
        full = corrector_run(fixture.records, :full; k = fixture.k,
            sequencing_tech = fixture.sequencing_tech)
        full_again = corrector_run(fixture.records, :full; k = fixture.k,
            sequencing_tech = fixture.sequencing_tech)
        compact = corrector_run(fixture.records, :compact; k = fixture.k,
            sequencing_tech = fixture.sequencing_tech)
        full_stats = full.result.assembly_stats
        compact_stats = compact.result.assembly_stats

        Test.@test full_stats["qualmer_memory_profile"] == "full"
        Test.@test compact_stats["qualmer_memory_profile"] == "compact"
        if fixture.sequencing_tech == :nanopore
            # The fixture must reach the indel decode, or it pins nothing there.
            Test.@test full_stats["indel_attempted"] > 0
            Test.@test full_stats["indel_completed"] > 0
        else
            Test.@test full_stats["indel_attempted"] == 0
        end
        Test.@test !isempty(full.result.contigs)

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
        isempty(setdiff(differing, ["qualmer_memory_profile"])) ||
            @info "assembly_stats fields differing between profiles" differing
        Test.@test issubset(keys(comparable_stats(full_stats)), keys(compact_stats))
    end
end
