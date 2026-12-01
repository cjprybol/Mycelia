# Pin: per-base match emission (introduced in #497, e60db11a).
#
# After its seed k-mer, the indel decoder's match move charges only the read
# base it consumes, so one substitution costs one per-base mismatch (about
# 4.52 nats at Q15), not one per overlapping k-mer.
#
# What each part checks:
# - The emission block calls the per-base helper the indel kernel's match move
#   uses. `path_emissions` reproduces the kernel's emission recurrence (a
#   whole-unit seed with `count_length_penalty = false`, then one new base per
#   column). It pins the helper's value, that the canonical branch of the helper
#   charges the same value whichever orientation the node is stored in, and
#   that the per-base gate is on for this graph's label type on a
#   default-emission config (the kind the decoder builds). It does not run the
#   decoder.
# - The decode loops run the real indel decoder (`try_viterbi_path_improvement`
#   with `indel_params`) on a single substitution, insertion and deletion. The
#   `:singlestrand` cases are the end-to-end pin: under whole-k-mer emission,
#   leaving the read's own coverage-1 path for the truth costs at least about k
#   mismatches (exactly k for the substitution; more for an insertion or
#   deletion, whose overlapping k-mers are also shifted), so the decoder would
#   keep the uncorrected read. That margin is reasoned, not demonstrated by a
#   mutant run.
# - The `:canonical` cases, including reverse-complemented reads, are marked
#   broken. The canonical indel decode currently returns a shorter read whose
#   consecutive k-mers do not overlap (`path_to_sequence` warns "no (k-1)
#   overlap") instead of the truth. When that is fixed these become unexpected
#   passes and should be switched to `Test.@test`. Until then a kernel call
#   site that passed the wrong strand mode to the emission helper would only be
#   caught by these broken cases.
import Test
import Mycelia
import FASTX
import BioSequences
import Random
import Kmers

Test.@testset "per-base match emission charges one substitution once; indel decoder corrects sub/ins/del" begin
    k = 17
    Q = 15
    rng = Random.MersenneTwister(11)
    genome_string = string(BioSequences.randdnaseq(rng, 200))
    quality_string(n) = repeat(Char(Q + 33), n)
    reads = FASTX.FASTQ.Record[]
    for i in 1:60
        start = rand(rng, 1:141)
        push!(reads,
            FASTX.FASTQ.Record(
                "c$i", genome_string[start:(start + 59)], quality_string(60)))
    end
    truth = genome_string[71:130]
    # Every edit is made at truth position 31, mid-read, so in every case
    # (including the reverse-complemented reads) all k = 17 k-mers overlapping
    # it fit inside the read.
    mutate(t,
        kind) = kind == :sub ? t[1:30] * (t[31] == 'A' ? "C" : "A") * t[32:end] :
                kind == :ins ? t[1:30] * (t[31] == 'A' ? "C" : "A") * t[31:end] :
                kind == :del ? t[1:30] * t[32:end] : t
    reverse_complement(s) = string(BioSequences.reverse_complement(BioSequences.LongDNA{4}(s)))
    profile = Mycelia.indel_error_profile(:nanopore)
    # The three positional fields after the five rates are deletion_max_run,
    # max_insertion_run and band_width (`nothing` = no band).
    indel_params = Mycelia.IndelDecodeParams(profile.base_error_rate,
        profile.insertion_fraction, profile.deletion_fraction,
        profile.insertion_extend_probability, profile.deletion_extend_probability,
        3, 3, nothing)
    # Log-likelihood ratio of a Q15 base matching versus being one specific
    # wrong base (the error mass split over 3 alternatives).
    single_mismatch = log1p(-10^(-Q / 10)) - log(10^(-Q / 10) / 3)
    quality_observation(s,
        i) = Mycelia.QualityObservation(
        Kmers.DNAKmer{k}(s[i:(i + k - 1)]), UInt8.(fill(Q, k)))

    # Emission sum of `hidden` against `observed` under the kernel's recurrence,
    # and the number of columns whose per-base charge differs from `observed`'s own.
    function path_emissions(graph, config, observed, hidden)
        n = length(observed) - k + 1
        seed_emission = Mycelia._call_viterbi_state_emission_logp(graph, config,
            quality_observation(observed, 1), Kmers.DNAKmer{k}(hidden[1:k]),
            :DNA, :singlestrand; count_length_penalty = false)
        rest = 0.0
        charged = 0
        for i in 2:n
            e = Mycelia._call_viterbi_new_base_emission_logp(graph, config,
                quality_observation(observed, i),
                Kmers.DNAKmer{k}(hidden[i:(i + k - 1)]), :DNA, :singlestrand)
            rest += e
            e_own = Mycelia._call_viterbi_new_base_emission_logp(graph, config,
                quality_observation(observed, i),
                Kmers.DNAKmer{k}(observed[i:(i + k - 1)]), :DNA, :singlestrand)
            e != e_own && (charged += 1)
        end
        return seed_emission + rest, charged
    end

    observed = mutate(truth, :sub)
    test_record = FASTX.FASTQ.Record("test", observed, quality_string(length(observed)))
    graph = Mycelia.Rhizomorph.build_qualmer_graph(
        vcat(reads, [test_record]), k; mode = :singlestrand)
    config = Mycelia.ViterbiCorrectionConfig(error_rate = profile.base_error_rate)
    # The per-base gate is on for this graph's label type with the default emission.
    Test.@test Mycelia._viterbi_uses_per_base_emission(
        Mycelia._viterbi_graph_label_type(graph), config)
    own_emission, _ = path_emissions(graph, config, observed, observed)
    truth_emission, n_charged = path_emissions(graph, config, observed, truth)
    # Whole-k-mer emission would charge the substitution in every overlapping
    # k-mer (about k columns); per-base charges it in exactly one.
    Test.@test n_charged == 1
    Test.@test isapprox(own_emission - truth_emission, single_mismatch; atol = 0.05)

    # The canonical branch of the helper (the one canonical decoding uses) picks
    # the node orientation that matches the observation, so a node stored either
    # as the truth k-mer or as its reverse complement must be charged what the
    # singlestrand path charges for the truth k-mer. Both stored orientations are
    # checked in every column, including the edited one, whatever the seed.
    n_columns = length(observed) - k + 1
    canonical_mismatches = Tuple{Int, Symbol}[]
    for i in 2:n_columns
        truth_kmer = Kmers.DNAKmer{k}(truth[i:(i + k - 1)])
        reference = Mycelia._call_viterbi_new_base_emission_logp(graph, config,
            quality_observation(observed, i), truth_kmer, :DNA, :singlestrand)
        for (stored, label) in ((truth_kmer, :as_is),
            (BioSequences.reverse_complement(truth_kmer), :reverse_complemented))
            charged = Mycelia._call_viterbi_new_base_emission_logp(graph, config,
                quality_observation(observed, i), stored, :DNA, :canonical)
            isapprox(charged, reference; rtol = 1e-12) ||
                push!(canonical_mismatches, (i, label))
        end
    end
    Test.@test isempty(canonical_mismatches)

    cases = [(mode, kind, false) for mode in (:singlestrand, :canonical)
             for kind in (:sub, :ins, :del)]
    append!(cases, [(:canonical, kind, true) for kind in (:sub, :ins, :del)])
    for (mode, kind, flipped) in cases
        Test.@testset "$(mode) $(kind)$(flipped ? " reverse-complemented" : "")" begin
            edited = mutate(truth, kind)
            read_string = flipped ? reverse_complement(edited) : edited
            # Assumes the decoder returns the corrected read in the input read's
            # orientation (path reconstruction follows read order).
            expected = flipped ? reverse_complement(truth) : truth
            record = FASTX.FASTQ.Record(
                "t_$(mode)_$(kind)", read_string, quality_string(length(read_string)))
            decode_graph = Mycelia.Rhizomorph.build_qualmer_graph(
                vcat(reads, [record]), k; mode = mode)
            result = Mycelia.try_viterbi_path_improvement(
                record, decode_graph, k; graph_mode = mode, indel_params = indel_params)
            if mode == :canonical
                # One broken assertion covers both conditions, so the current wrong
                # (but non-nothing) result is not pinned as correct, and a partial
                # fix that rejects the bad path and returns `nothing` stays broken
                # rather than failing.
                Test.@test_broken result !== nothing &&
                                  FASTX.sequence(String, first(result)) == expected
            else
                Test.@test result !== nothing
                if result !== nothing
                    Test.@test FASTX.sequence(String, first(result)) == expected
                end
            end
        end
    end
end
