# Pins the contigs of the `:iterative` corrector on a small nanopore-like read
# set, at the value recorded before the allocation work (Mycelia a9f83724).
# The settings match the D5 grid's (:scalable strategy, nanopore profile, fixed
# reassembly k), which take the frontier-budgeted indel schedule with threaded
# window probes. Corrected reads are not pinned: identical code differed by a
# few quality bytes in 2 of 12 runs, for a reason not yet identified (at the
# default 32 GB limit every memory gate admits this genome, so the gates are
# not it). The contigs were identical in all 12 runs.
#
# Run directly:
#   julia --project=. -e 'include("test/4_assembly/corrector_contig_equivalence_test.jl")'

import Test
import Mycelia
import FASTX
import SHA
import StableRNGs

# Contig sha256 at a9f83724 (before #565), on 1 and on 4 threads, recorded on
# Perlmutter (Linux x86_64, Julia 1.10.10); 386 contigs.
const CORRECTOR_EQUIVALENCE_CONTIGS_SHA256 =
    "4bfcb1a984406166ceae934352b382e6cfc7f9cf088bed6b743d4f0d27000df6"

"""
Reads sampled from a random genome with substitution, insertion and deletion
errors, half of them reverse-complemented, all from one StableRNG stream.
"""
function corrector_equivalence_reads(; genome_length = 1200, read_length = 150,
        coverage = 25, error_rate = 0.06, seed = 2026)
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
        quality = repeat(Char(15 + 33), length(sequence))
        push!(records, FASTX.FASTQ.Record("read_$(read_index)", sequence, quality))
    end
    return records
end

Test.@testset "Corrector contigs match the pre-#565 value" begin
    records = corrector_equivalence_reads()
    result = mktempdir() do output_dir
        Mycelia.Rhizomorph.assemble_genome(records; k = 15, corrector = :iterative,
            strategy = :scalable, sequencing_tech = :nanopore, verbose = false,
            reassembly_k_policy = :fixed, output_dir = output_dir)
    end
    stats = result.assembly_stats
    # The fixture must reach the frontier-budgeted indel schedule, or this test
    # pins nothing the allocation work changed.
    Test.@test stats["indel_schedule"] == "frontier_budgeted"
    Test.@test stats["indel_attempted"] > 0
    contig_sha256 = bytes2hex(SHA.sha256(join(string.(result.contigs), "\n")))
    @info "corrector equivalence fixture" contig_sha256 n_contigs=length(
        result.contigs) threads=Threads.nthreads() indel_attempted=stats["indel_attempted"]
    Test.@test length(result.contigs) == 386
    Test.@test contig_sha256 == CORRECTOR_EQUIVALENCE_CONTIGS_SHA256
end
