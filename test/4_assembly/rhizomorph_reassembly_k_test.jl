# Re-assembly-k must ADAPT to the residual error of the corrected reads, not pin
# to the corrector's k ceiling. High-error long reads (nanopore) leave a shattered
# k-mer spectrum at high k, so the re-assembly k must drop to keep the contig graph
# connected; clean (Illumina) corrected reads keep a high k for specificity.
#
# The criterion is COVERAGE-AWARE CONNECTIVITY (not a residual-error → survival
# chain): median_solid_kmer_multiplicity(reads, k) measures C·(1-e)^k directly (the
# median count of k-mers that recur >= 2x, i.e. the genomic peak). select_reassembly_k
# returns the LARGEST prime k (ceiling honored as-is) whose solid median stays above
# connectivity_floor. Clean 30x reads keep the ceiling; high-error nanopore reads
# see the solid median collapse at high k and drop to a lower prime.
import Test
import BioSequences
import FASTX
import Random
import Mycelia

# --- deterministic clean + nanopore-noisy read sets from a synthetic reference ---
Random.seed!(42)
const _RK_BASES = ['A', 'C', 'G', 'T']
_rk_ref = String(rand(_RK_BASES, 3000))

function _rk_tile(seq::String, readlen::Int, cov::Int)
    n = max(1, round(Int, length(seq) * cov / readlen))
    starts = rand(1:(length(seq) - readlen + 1), n)
    return [seq[s:(s + readlen - 1)] for s in starts]
end

function _rk_noisy(clean::Vector{String}, err::Float64)
    out = String[]
    for r in clean
        obs = Mycelia.observe(BioSequences.LongDNA{4}(r); error_rate = err, tech = :nanopore)
        push!(out, String(obs isa Tuple ? obs[1] : obs))
    end
    return out
end

_rk_clean = _rk_tile(_rk_ref, 1000, 30)
_rk_n05 = _rk_noisy(_rk_clean, 0.05)
_rk_n10 = _rk_noisy(_rk_clean, 0.10)

Test.@testset "Rhizomorph Re-assembly K Selection" begin
    Test.@testset "residual-error estimate rises with injected error (k-mer spectrum)" begin
        e0 = Mycelia.Rhizomorph.estimate_residual_error(_rk_clean)
        e5 = Mycelia.Rhizomorph.estimate_residual_error(_rk_n05)
        e10 = Mycelia.Rhizomorph.estimate_residual_error(_rk_n10)
        Test.@test e0 < e5
        Test.@test e5 < e10
        Test.@test e0 < 0.02      # clean reads are ~error-free
        Test.@test e10 > 0.04     # 10% nanopore leaves substantial residual error
    end

    Test.@testset "reassembly-k drops as error rises; bounded; adapted k is prime" begin
        k0 = Mycelia.Rhizomorph.select_reassembly_k(_rk_clean, 21)
        k5 = Mycelia.Rhizomorph.select_reassembly_k(_rk_n05, 21)
        k10 = Mycelia.Rhizomorph.select_reassembly_k(_rk_n10, 21)
        for k in (k0, k5, k10)
            Test.@test 7 <= k <= 21
        end
        # Clean corrected reads honor the requested ceiling exactly (identical to
        # legacy behavior; keeps graph-reuse eligible). Non-prime ceiling is allowed
        # here because it is the caller's explicit k, not an adaptive choice.
        Test.@test k0 == 21
        # High-error reads adapt DOWN, and the adapted k is prime.
        Test.@test k5 < 21
        Test.@test k10 < 21
        Test.@test Mycelia.Primes.isprime(k5)
        Test.@test Mycelia.Primes.isprime(k10)
        Test.@test k0 >= k5      # monotonic non-increasing
        Test.@test k5 >= k10
        Test.@test k10 <= 11     # heavy nanopore residual drops k low
    end

    Test.@testset "never exceeds the requested ceiling" begin
        Test.@test Mycelia.Rhizomorph.select_reassembly_k(_rk_clean, 11) <= 11
        Test.@test Mycelia.Rhizomorph.select_reassembly_k(_rk_n10, 13) <= 13
    end

    Test.@testset "connectivity signal: solid-backbone median separates clean vs shattered" begin
        # The criterion driving select_reassembly_k is median_solid_kmer_multiplicity:
        # the median count of the SOLID (count>=2) canonical k-mers = backbone coverage
        # C·(1-e)^k. A well-covered backbone stays high; a shattered one sits low. The
        # 6.0 connectivity floor lives between the two clusters (calibration finding).
        ms(reads, k) = Mycelia.Rhizomorph.median_solid_kmer_multiplicity(reads, k)
        # Clean backbone recurs ~coverage even at high k — safely above the floor.
        Test.@test ms(_rk_clean, 21) >= 6.0
        Test.@test ms(_rk_clean, 21) > 10.0
        # Shattered (raw high-error) backbone barely survives — below the floor at the
        # ceiling, which is exactly what forces the k drop.
        Test.@test ms(_rk_n05, 21) < 6.0
        Test.@test ms(_rk_n10, 21) < 6.0
        # Clean dominates noisy by a wide margin (drives the keep-vs-drop split).
        Test.@test ms(_rk_clean, 21) > ms(_rk_n05, 21)
    end

    Test.@testset "survival S(k) drives the level-set selector" begin
        R = Mycelia.Rhizomorph
        sv(reads, k) = R.solid_kmer_survival(reads, k)
        # Clean reads: nearly every read window recurs, at the ceiling too.
        Test.@test sv(_rk_clean, 21) >= 0.5
        # Shattered raw reads: most windows at the ceiling are singleton errors.
        Test.@test sv(_rk_n05, 21) < 0.5
        Test.@test sv(_rk_n10, 21) < 0.5
        # Non-increasing in k on the noisy sets (the level-set premise).
        Test.@test sv(_rk_n05, 7) >= sv(_rk_n05, 13) >= sv(_rk_n05, 21)
        Test.@test sv(_rk_n10, 7) >= sv(_rk_n10, 13) >= sv(_rk_n10, 21)
        # Default is median-solid. Survival stays opt-in and still drops here.
        Test.@test R.select_reassembly_k(_rk_n05, 21) ==
                   R.select_reassembly_k(_rk_n05, 21; criterion = :median_solid)
        Test.@test R.select_reassembly_k(_rk_n05, 21; criterion = :survival) < 21
        Test.@test_throws ArgumentError R.select_reassembly_k(_rk_clean, 21; criterion = :bogus)
    end

    Test.@testset "effective_kmer_coverage (secondary diagnostic) shows error-driven decay" begin
        # effective_kmer_coverage (mean over ALL distinct canonical k-mers, singletons
        # included) is retained as an interpretable cross-check: it decays smoothly with
        # k as errors fragment long windows. NOT the primary signal — its clean-vs-
        # shattered range is too narrow for a byte-identical oracle (see docstring).
        eff(reads, k) = Mycelia.Rhizomorph.effective_kmer_coverage(reads, k)
        Test.@test eff(_rk_clean, 21) > eff(_rk_n05, 21)
        Test.@test eff(_rk_n10, 7) > eff(_rk_n10, 13)
        Test.@test eff(_rk_n10, 13) > eff(_rk_n10, 21)
        Test.@test eff(_rk_n05, 7) > eff(_rk_n05, 21)
    end

    Test.@testset "Q-values inform residual error when present (FASTQ)" begin
        # identical clean sequence, differing only in per-base quality: the estimate
        # must reflect the Q-value signal (Q10 ~ 0.1 err) above the k-mer signal (~0).
        seq = _rk_ref[1:200]
        hi_q = [FASTX.FASTQ.Record("hi$i", seq, repeat("I", length(seq))) for i in 1:20]  # Q40
        lo_q = [FASTX.FASTQ.Record("lo$i", seq, repeat("+", length(seq))) for i in 1:20]  # Q10
        e_hi = Mycelia.Rhizomorph.estimate_residual_error(hi_q)
        e_lo = Mycelia.Rhizomorph.estimate_residual_error(lo_q)
        Test.@test e_lo > e_hi
    end

    Test.@testset "reassembly_k_policy=:fixed holds the requested k (td-yddpr.5)" begin
        # Low-coverage, high-error nanopore reads: the regime where the default
        # connectivity criterion drops k below the requested ceiling. A fixed-k
        # benchmark comparator must NOT be silently lowered there.
        thin = _rk_n10[1:max(1, length(_rk_n10) ÷ 3)]
        recs = [FASTX.FASTQ.Record("n$i", s, repeat("5", length(s)))
                for (i, s) in enumerate(thin)]
        common = (; k = 21, corrector = :iterative, strategy = :scalable,
            sequencing_tech = :nanopore, verbose = false)
        asm_fixed = Mycelia.Rhizomorph.assemble_genome(recs; common..., reassembly_k_policy = :fixed)
        asm_conn = Mycelia.Rhizomorph.assemble_genome(recs; common...)
        Test.@test asm_fixed.assembly_stats["reassembly_k"] == 21
        Test.@test asm_fixed.assembly_stats["reassembly_k_ceiling"] == 21
        Test.@test asm_fixed.assembly_stats["reassembly_k_policy"] == "fixed"
        # Default unchanged: still the connectivity criterion, stamped as such, and
        # on this fixture it really does lower k (so the :fixed assertion above is
        # not tautological).
        Test.@test asm_conn.assembly_stats["reassembly_k_policy"] == "connectivity"
        Test.@test asm_conn.assembly_stats["reassembly_k"] < 21

        bad = try
            Mycelia.Rhizomorph.AssemblyConfig(; k = 21, corrector = :iterative, reassembly_k_policy = :smallest)
            nothing
        catch e
            e
        end
        Test.@test bad isa ErrorException
        Test.@test occursin("reassembly_k_policy must be :connectivity or :fixed",
            sprint(showerror, bad))

        nok = try
            Mycelia.Rhizomorph.AssemblyConfig(; corrector = :iterative, reassembly_k_policy = :fixed)
            nothing
        catch e
            e
        end
        Test.@test nok isa ErrorException
        Test.@test occursin("requires an explicit k", sprint(showerror, nok))
        Test.@test Mycelia.Rhizomorph.AssemblyConfig(; k = 21).reassembly_k_policy == :connectivity
    end

    Test.@testset "corrector_memory_limit reaches the corrector (td-yddpr.5)" begin
        # Validation: positive bytes or nothing; stored as Int.
        Test.@test Mycelia.Rhizomorph.AssemblyConfig(; k = 21).corrector_memory_limit ===
                   nothing
        cfg = Mycelia.Rhizomorph.AssemblyConfig(; k = 21, corrector = :iterative,
            corrector_memory_limit = Int32(5_000))
        Test.@test cfg.corrector_memory_limit === 5_000
        for bad in (0, -1, true, typemax(UInt64))
            err = try
                Mycelia.Rhizomorph.AssemblyConfig(; k = 21, corrector = :iterative,
                    corrector_memory_limit = bad)
                nothing
            catch e
                e
            end
            Test.@test err isa ErrorException
            Test.@test occursin("corrector_memory_limit must be a positive number of bytes",
                sprint(showerror, err))
        end
        Test.@test_logs (:warn, r"corrector_memory_limit is only used when corrector=:iterative") Mycelia.Rhizomorph.AssemblyConfig(;
            k = 21, corrector_memory_limit = 10^9)

        # Forwarding: the default budget runs the ladder; a 1-byte budget fits no
        # graph, so the corrector stops (with a warning) before its first pass and
        # refuses to return an uncorrected result. Only a forwarded budget can
        # produce that difference.
        thin = _rk_n10[1:max(1, length(_rk_n10) ÷ 3)]
        recs = [FASTX.FASTQ.Record("m$i", s, repeat("5", length(s)))
                for (i, s) in enumerate(thin)]
        common = (; k = 21, corrector = :iterative, strategy = :scalable,
            sequencing_tech = :nanopore, verbose = false, reassembly_k_policy = :fixed)
        default_asm = Mycelia.Rhizomorph.assemble_genome(recs; common...)
        Test.@test default_asm.assembly_stats["corrector_memory_limit"] === nothing
        Test.@test length(default_asm.assembly_stats["decode_fraction_per_pass"]) >= 1
        # The call throws, so its logs are captured with a TestLogger (`@test_logs`
        # never checks logs when the expression throws).
        logger = Test.TestLogger()
        starved = Base.CoreLogging.with_logger(logger) do
            try
                Mycelia.Rhizomorph.assemble_genome(recs; common...,
                    corrector_memory_limit = 1)
                nothing
            catch e
                sprint(showerror, e)
            end
        end
        Test.@test starved !== nothing
        Test.@test occursin("no correction pass completed at k=", starved)
        Test.@test occursin("memory limit", starved)
        Test.@test any(r -> r.level == Base.CoreLogging.Warn &&
                                occursin("memory limit stopped the k-ladder", string(r.message)),
            logger.logs)
    end

    Test.@testset "genome-size-aware uniqueness floor (td-jt7r)" begin
        R = Mycelia.Rhizomorph
        # A multi-kb genome's distinct k-mer set exceeds the 7-mer space (4^7=16384),
        # so the drop-down floor must rise above 7 to keep genomic k-mers ~unique.
        f_multi = R._genome_size_floor_k(_rk_clean, 7, 21)
        Test.@test 7 < f_multi <= 21
        # A tiny genome (~150 bp) fits comfortably in the 7-mer space ⇒ floor stays 7.
        tiny = [FASTX.FASTQ.Record("t$i", _rk_ref[1:150], repeat("I", 150)) for i in 1:30]
        Test.@test R._genome_size_floor_k(tiny, 7, 21) == 7
        # Never exceeds the ceiling.
        Test.@test R._genome_size_floor_k(_rk_clean, 7, 11) <= 11
        # ORACLE: clean reads still honor the ceiling — the floor is inert on the
        # no-drop path, byte-identical with the floor on or off.
        Test.@test R.select_reassembly_k(_rk_clean, 21) == 21
        Test.@test R.select_reassembly_k(_rk_clean, 21; genome_size_floor = false) == 21
        # ACTIVE-PATH (non-tautological): on a shattered multi-kb read set the floor
        # RAISES the drop-down vs floor-off, and the genome never collapses to the k=7
        # fallback. (The genome-size estimate is most reliable at moderate error, where
        # the backbone still yields solid k_ref-mers; _rk_n10 is that regime.)
        gfloor = R._genome_size_floor_k(_rk_n10, 7, 21)
        k_on = R.select_reassembly_k(_rk_n10, 21; genome_size_floor = true)
        k_off = R.select_reassembly_k(_rk_n10, 21; genome_size_floor = false)
        Test.@test gfloor > 7        # multi-kb genome: the uniqueness floor is non-trivial
        Test.@test k_on >= k_off     # the floor can only RAISE the drop-down, never lower it
        Test.@test k_on > 7          # never collapses to the k=7 fallback
        Test.@test k_on >= gfloor    # select_reassembly_k actually applies the floor (wiring)
    end

    Test.@testset "k_ref saturation refuses instead of returning 0.0 (td-jkuq)" begin
        R = Mycelia.Rhizomorph
        # Scale model from benchmarking/kmer_space_saturation_probe.jl: hold a
        # 20 kb genome and shrink k_ref so the same occupancy ratio is cheap.
        # At k_ref=5 the 4-letter space has 1024 slots, saturates, and the
        # unguarded estimator returned exactly 0.0 for reads that carry 5% error.
        rng = Random.MersenneTwister(42)
        bases = ['A', 'C', 'G', 'T']
        genome_length = 20_000
        read_length = 5_000
        coverage = 30
        true_error = 0.05
        genome = String([rand(rng, bases) for _ in 1:genome_length])
        read_count = cld(coverage * genome_length, read_length)
        reads = String[]
        for _ in 1:read_count
            start_index = rand(rng, 1:(genome_length - read_length + 1))
            fragment = genome[start_index:(start_index + read_length - 1)]
            observed = Char[]
            sizehint!(observed, read_length)
            for character in fragment
                if rand(rng) < true_error
                    push!(observed, rand(rng, filter(b -> b != character, bases)))
                else
                    push!(observed, character)
                end
            end
            push!(reads, String(observed))
        end

        # These DNA reads are counted canonically, so distinct keys top out at
        # the 4^5/2 = 512 reverse-complement classes; occupancy measured against
        # 4^5 = 1024 would stay near 0.5 and never reach the limit.
        saturated = Test.@test_throws ArgumentError R.estimate_residual_error(reads; k_ref = 5)
        Test.@test occursin("saturat", lowercase(saturated.value.msg))
        Test.@test occursin("k_ref=5", saturated.value.msg)
        Test.@test occursin("space of 512 (reverse-complement classes)",
            saturated.value.msg)

        # One N must not hide the saturation: N is not part of the DNA space and
        # its windows are not counted toward occupancy.
        with_n = copy(reads)
        with_n[1] = "N" * with_n[1][2:end]
        n_saturated = Test.@test_throws ArgumentError R.estimate_residual_error(
            with_n; k_ref = 5)
        Test.@test occursin("|A|=4", n_saturated.value.msg)
        Test.@test occursin("space of 512 (reverse-complement classes)",
            n_saturated.value.msg)

        # Unsaturated default k_ref=13 on this small genome still returns a
        # finite, non-zero estimate (the validation harness lives in this regime).
        estimate_13 = R.estimate_residual_error(reads; k_ref = 13)
        Test.@test 0.0 < estimate_13 < 0.499
        Test.@test isfinite(estimate_13)

        # Alphabet-general: a binary alphabet fills 2^8 = 256 long before
        # 4^8 = 65536. A hard-coded log4 / 4^k_ref rule would miss this and
        # return 0.0 (every 8-mer is solid).
        binary_reads = String[]
        for i in 0:255
            chars = Char[]
            x = i
            for _ in 1:8
                pushfirst!(chars, iseven(x) ? 'A' : 'B')
                x >>= 1
            end
            push!(binary_reads, String(chars))
        end
        append!(binary_reads, copy(binary_reads))
        binary = Test.@test_throws ArgumentError R.estimate_residual_error(
            binary_reads; k_ref = 8)
        Test.@test occursin("saturat", lowercase(binary.value.msg))
        Test.@test occursin("|A|=2", binary.value.msg)
        Test.@test occursin("space of 256 (|A|^k_ref)", binary.value.msg)
    end

    Test.@testset "saturation limit boundary on DNA (td-jkuq)" begin
        R = Mycelia.Rhizomorph
        k = 5
        classes = Set{String}()
        for word in Iterators.product(ntuple(_ -> "ACGT", k)...)
            kmer = String(collect(word))
            rc = String(reverse(map(R._dna_complement_char, collect(kmer))))
            push!(classes, min(kmer, rc))
        end
        representatives = sort!(collect(classes))
        Test.@test length(representatives) == 512
        # One read per class representative, each read twice so every key is
        # solid. The first 486 representatives already use all four bases, so
        # the space is 512.
        doubled(n) = vcat(representatives[1:n], representatives[1:n])
        Test.@test Set(Iterators.flatten(representatives[1:486])) ==
                   Set(['A', 'C', 'G', 'T'])
        # 486 / 512 = 0.9492 < 0.95: the estimate proceeds.
        Test.@test R._kmer_spectrum_residual_error(doubled(486), k, 2) == 0.0
        # 487 / 512 = 0.9512 >= 0.95: refuse.
        Test.@test_throws ArgumentError R._kmer_spectrum_residual_error(
            doubled(487), k, 2)
    end

    Test.@testset "k-mer space counts reverse-complement classes for DNA (td-jkuq)" begin
        R = Mycelia.Rhizomorph
        acgt = [collect("ACGT")]
        # Strand-sensitive: |A|^k.
        Test.@test R._dynamic_k_kmer_space(acgt, 5, false) == (4, 1024.0)
        Test.@test R._dynamic_k_kmer_space([collect("AB")], 8, false) == (2, 256.0)
        # Canonical, odd k: no 5-mer over A/C/G/T is its own reverse complement.
        Test.@test R._dynamic_k_kmer_space(acgt, 5, true) == (4, 512.0)
        # Canonical, even k: 4^2 = 16 palindromic 4-mers, (256 + 16) / 2 = 136.
        Test.@test R._dynamic_k_kmer_space(acgt, 4, true) == (4, 136.0)
        # Reads over only A and C reach 2^5 = 32 classes: no class holds two
        # A/C words, so the other 480 classes are unreachable.
        Test.@test R._dynamic_k_kmer_space([collect("AC")], 5, true) == (2, 32.0)
        # Only C/G is complement-closed in {A,C,G}: 3^2 - (2^2 - 2) / 2 = 8.
        Test.@test R._dynamic_k_kmer_space([collect("ACG")], 2, true) == (3, 8.0)
        # N is an unknown base, not part of the space.
        Test.@test R._dynamic_k_kmer_space([collect("ACGTN")], 3, true) == (4, 32.0)
        # Brute force: count the classes reachable from words over each
        # alphabet, and the distinct production canonical hash keys of those
        # words; both must equal the formula.
        for letters in ("ACGT", "AC", "ACG", "AT")
            for k in 1:5
                classes = Set{String}()
                hash_keys = Set{UInt64}()
                for word in Iterators.product(ntuple(_ -> letters, k)...)
                    characters = collect(word)
                    kmer = String(characters)
                    rc = String(reverse(map(R._dna_complement_char, characters)))
                    push!(classes, min(kmer, rc))
                    push!(hash_keys, R._dynamic_k_canonical_window_hash(characters, 1, k))
                end
                space = R._dynamic_k_kmer_space([collect(letters)], k, true)[2]
                Test.@test space == length(classes)
                Test.@test space == length(hash_keys)
            end
        end
    end
end

# td-etyf: canonical window hash must be case-insensitive so soft-masked
# (lowercase) input does not split a locus from its reverse complement.
Test.@testset "canonical k-mer hash is case-insensitive (td-etyf)" begin
    R = Mycelia.Rhizomorph
    k = 11
    upper = collect("ACGTAAACCGTTAGC")
    lower = collect("acgtaaaccgttagc")
    mixed = collect("acGTAAAccgTTAgc")

    Test.@test R._dynamic_k_canonical_window_hash(upper, 1, k) ==
               R._dynamic_k_canonical_window_hash(lower, 1, k)
    Test.@test R._dynamic_k_canonical_window_hash(upper, 1, k) ==
               R._dynamic_k_canonical_window_hash(mixed, 1, k)
    # A k-mer and its reverse complement must hash identically even when
    # one side is lowercased. The current helper uppercases only the
    # reverse-complement half, so this fails on soft-masked input.
    window = "ACGTAAACCGT"
    rc = string(BioSequences.reverse_complement(BioSequences.LongDNA{4}(window)))
    Test.@test R._dynamic_k_canonical_window_hash(collect(lowercase(window)), 1, k) ==
               R._dynamic_k_canonical_window_hash(collect(rc), 1, k)
    Test.@test R._dynamic_k_canonical_window_hash(collect(window), 1, k) ==
               R._dynamic_k_canonical_window_hash(collect(lowercase(rc)), 1, k)
    # Uppercase-only input stays self-consistent (no regression on the live path).
    Test.@test R._dynamic_k_canonical_window_hash(collect(window), 1, k) ==
               R._dynamic_k_canonical_window_hash(collect(rc), 1, k)
end

# td-etyf: every hash and equality path in dynamic-k-selection.jl folds case,
# including the raw window hash. A UnitRange view is 1-based (`Base.OneTo(k)`),
# so a lowercase window folded into a k-length buffer matches the uppercase
# view at the same start index, including indexes far from 1. Also covered:
# the observed-k-mer set, the singleton split, the residual-error spectrum,
# the non-canonical count spectrum, and the DNA complement.
Test.@testset "dynamic-k hashes and complements are case-insensitive (td-etyf)" begin
    window = collect("ACGTACGT")
    lower = collect("acgtacgt")
    mixed = collect("AcGtAcGt")
    k = 4
    for start_index in (1, 5)
        Test.@test Mycelia.Rhizomorph._dynamic_k_window_hash(window, start_index, k) ==
                   Mycelia.Rhizomorph._dynamic_k_window_hash(lower, start_index, k)
        Test.@test Mycelia.Rhizomorph._dynamic_k_window_hash(window, start_index, k) ==
                   Mycelia.Rhizomorph._dynamic_k_window_hash(mixed, start_index, k)
    end

    # A lowercase window at a large start index must match its uppercase twin.
    # Folding into a k-length buffer is enough; the view axes are 1-based.
    k_far = 5
    start_far = 10_000
    motif = collect("ACGTA")
    upper_far = fill('N', start_far + k_far - 1)
    lower_far = fill('n', start_far + k_far - 1)
    for offset in 1:k_far
        upper_far[start_far + offset - 1] = motif[offset]
        lower_far[start_far + offset - 1] = lowercase(motif[offset])
    end
    Test.@test Mycelia.Rhizomorph._dynamic_k_window_hash(upper_far, start_far, k_far) ==
               Mycelia.Rhizomorph._dynamic_k_window_hash(lower_far, start_far, k_far)

    # Observed-k-mer set: a lowercase twin must not look like a second k-mer.
    alphabet = 2
    one = Mycelia.Rhizomorph._dynamic_k_character_sequences(["AC"])
    both = Mycelia.Rhizomorph._dynamic_k_character_sequences(["AC", "ac"])
    Test.@test Mycelia.Rhizomorph._calculate_dynamic_k_sparsity(one, alphabet, 2) ==
               Mycelia.Rhizomorph._calculate_dynamic_k_sparsity(both, alphabet, 2)

    # Six uppercase copies plus one lowercase twin are one k-mer, not a singleton split.
    reads = ["ACGT", "ACGT", "ACGT", "ACGT", "ACGT", "ACGT", "acgt"]
    Test.@test Mycelia.Rhizomorph._dynamic_k_errors_are_singletons(
        Mycelia.Rhizomorph._dynamic_k_character_sequences(reads), 4;
        singleton_threshold = 1) == false

    # The lowercase copy is the observation that makes the k-mer solid.
    Test.@test Mycelia.Rhizomorph._kmer_spectrum_residual_error(["ACGT", "acgt"], 4, 2) == 0.0

    Test.@test Mycelia.Rhizomorph._kmer_count_spectrum(["ACGT", "acgt"], 4; canonical = false) ==
               Mycelia.Rhizomorph._kmer_count_spectrum(["ACGT", "ACGT"], 4; canonical = false)

    Test.@test Mycelia.Rhizomorph._dna_complement_char('a') ==
               Mycelia.Rhizomorph._dna_complement_char('A')
    Test.@test Mycelia.Rhizomorph._dna_complement_char('c') ==
               Mycelia.Rhizomorph._dna_complement_char('C')
    Test.@test Mycelia.Rhizomorph._dna_complement_char('n') ==
               Mycelia.Rhizomorph._dna_complement_char('N')
end

# td-05hf: residual-error counting must use the canonical window hash. The
# case-equality check above makes a lowercase twin solid; it does not cover
# reverse complement. A strand-sensitive hash counts a read and its reverse
# complement as different k-mers, so one observation of each strand stays a
# pair of singletons and the residual jumps to the clamp.
Test.@testset "residual error matches for a read and its reverse complement (td-05hf)" begin
    read = "ATGCGATACGCT"
    rc = string(BioSequences.reverse_complement(BioSequences.LongDNA{4}(read)))
    Test.@test read != rc
    k = length(read)
    forward_chars = collect(read)
    rc_chars = collect(rc)
    # The window is not its own reverse complement, so a strand-sensitive
    # hash would not treat the two observations as the same k-mer.
    Test.@test Mycelia.Rhizomorph._dynamic_k_window_hash(forward_chars, 1, k) !=
               Mycelia.Rhizomorph._dynamic_k_window_hash(rc_chars, 1, k)

    forward_pair = Mycelia.Rhizomorph._kmer_spectrum_residual_error([read, read], k, 2)
    mixed_pair = Mycelia.Rhizomorph._kmer_spectrum_residual_error([read, rc], k, 2)
    mixed_lower = Mycelia.Rhizomorph._kmer_spectrum_residual_error(
        [read, lowercase(rc)], k, 2)
    rc_pair = Mycelia.Rhizomorph._kmer_spectrum_residual_error([rc, rc], k, 2)
    Test.@test forward_pair == mixed_pair == mixed_lower == rc_pair
    Test.@test mixed_pair == 0.0

    Test.@test Mycelia.Rhizomorph.estimate_residual_error([read, rc]; k_ref = k) ==
               Mycelia.Rhizomorph.estimate_residual_error([read, read]; k_ref = k)
    # Strand counts add: two forward copies plus one reverse complement reach
    # solid_min = 3 (a strand-sensitive count leaves the reverse complement a
    # singleton and the forward window below the threshold).
    Test.@test Mycelia.Rhizomorph._kmer_spectrum_residual_error([read, read, rc], k, 3) ==
               0.0

    # Several windows, none repeated inside the read and none shared with the
    # reverse complement under the strand-sensitive hash. Two forward copies
    # are solid; one forward plus its reverse complement must be solid too.
    long_read = "ATGCGATACGCTAA"
    long_rc = string(BioSequences.reverse_complement(BioSequences.LongDNA{4}(long_read)))
    k_win = 8
    Test.@test long_read != long_rc
    fwd_hashes = [
        Mycelia.Rhizomorph._dynamic_k_window_hash(collect(long_read), start, k_win)
        for start in 1:(length(long_read) - k_win + 1)
    ]
    rc_hashes = [
        Mycelia.Rhizomorph._dynamic_k_window_hash(collect(long_rc), start, k_win)
        for start in 1:(length(long_rc) - k_win + 1)
    ]
    Test.@test length(unique(fwd_hashes)) == length(fwd_hashes)
    Test.@test isempty(intersect(Set(fwd_hashes), Set(rc_hashes)))
    long_forward = Mycelia.Rhizomorph._kmer_spectrum_residual_error(
        [long_read, long_read], k_win, 2)
    long_mixed = Mycelia.Rhizomorph._kmer_spectrum_residual_error(
        [long_read, long_rc], k_win, 2)
    Test.@test long_forward == long_mixed
    Test.@test long_mixed == 0.0
    Test.@test Mycelia.Rhizomorph.estimate_residual_error(
        [long_read, long_rc]; k_ref = k_win) ==
               Mycelia.Rhizomorph.estimate_residual_error(
        [long_read, long_read]; k_ref = k_win)

    # Noisy reads at realistic scale: reverse-complementing every other read must
    # not change the estimate. Every window of a reverse-complemented read is the
    # reverse complement of a window of the original, so canonical counts are
    # identical and the estimates are equal exactly. A strand-sensitive count
    # splits each locus across strands and inflates the mixed-strand estimate.
    mixed_n05 = [
        isodd(i) ? r :
        string(BioSequences.reverse_complement(BioSequences.LongDNA{4}(r)))
        for (i, r) in enumerate(_rk_n05)
    ]
    Test.@test mixed_n05 != _rk_n05
    Test.@test Mycelia.Rhizomorph.estimate_residual_error(mixed_n05) ==
               Mycelia.Rhizomorph.estimate_residual_error(_rk_n05)
end

# Canonical counting is DNA-only. The DNA complement maps A<->T and C<->G, which
# are also amino-acid letters, so canonicalizing a protein read set would merge a
# window with an unrelated one. A non-DNA read set keeps strand-sensitive counts.
Test.@testset "residual error stays strand-sensitive for protein reads (td-05hf)" begin
    protein = "MKALWQ"
    pseudo_rc = String(reverse(map(
        Mycelia.Rhizomorph._dna_complement_char, collect(protein))))
    Test.@test pseudo_rc != protein
    k = length(protein)
    Test.@test !Mycelia.Rhizomorph._dynamic_k_is_dna_alphabet([collect(protein)])
    Test.@test Mycelia.Rhizomorph._dynamic_k_is_dna_alphabet([collect("ACGTN")])
    # The two unrelated windows stay singletons: residual at the clamp.
    Test.@test Mycelia.Rhizomorph._kmer_spectrum_residual_error(
        [protein, pseudo_rc], k, 2) == 0.499
    # A repeated protein window is still solid.
    Test.@test Mycelia.Rhizomorph._kmer_spectrum_residual_error(
        [protein, protein], k, 2) == 0.0
end
