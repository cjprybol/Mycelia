# Calibrated decode gate (td-4osf Stage 3): byte-identity when OFF, and correct
# gating direction when ON.
#
# The gate reverts a decoded base to the OBSERVED base wherever the per-position
# Viterbi gap is below `calibrated_gap_threshold`. Two guarantees:
#   1. OFF (threshold === nothing) and the permissive limit (threshold = -Inf,
#      which engages gap recording + the gate but reverts nothing) produce
#      BYTE-IDENTICAL output — the telemetry + no-op gate never perturb the decode.
#   2. A large threshold reverts every finite-gap correction back toward the
#      observed read, so the gated result can only move AWAY from the corrector's
#      output and TOWARD the raw read (the gate suppresses, never fabricates).
#
# Run:
#   julia --project=. test/4_assembly/calibrated_gap_gate_identity_test.jl

import Test
import Mycelia
import FASTX
import Random

rec(id, seq) = FASTX.FASTQ.Record(id, seq, String(fill('I', length(seq))))
seqs(reads) = [FASTX.sequence(String, r) for r in reads]
mismatches(a, b) = count(x -> x[1] != x[2], zip(collect(a), collect(b)))

# Q40 everywhere except Q5 ('&') at `low_pos`. A low-quality error base is what
# makes the gate-engagement fixtures below DISCRIMINATING: (i) at the decode, the
# per-base emission cost of the mismatch is ~1.9 nats at Q5 (vs ~10.3 at Q40),
# well below the branch + spur transition penalty, so the ungated Viterbi path takes
# the high-coverage clean branch and actually corrects the base; (ii) in the
# graph, the Q5 base lowers the error k-mers' joint quality, so the corrected
# read clears the likelihood-improvement acceptance gate. The error branch
# survives in the frontier at that depth, so its Viterbi gap is finite and
# every finite gap is below GATE_STRICT_GAP_THRESHOLD, which reverts the base.
gate_low_quality_at(len, low_pos) = String([i == low_pos ? '&' : 'I' for i in 1:len])
# Larger than any finite top-2 log-prob margin a read of these lengths can produce,
# so every position the gate can see (finite gap) is reverted to the observed base.
const GATE_STRICT_GAP_THRESHOLD = 1.0e6

Test.@testset "calibrated gap gate: OFF byte-identity + ON reverts to observed" begin
    k = 7
    clean_seq = "ATGCGTACGTACGTTAGCCGATACAGGTCA"
    reads = [rec("clean$i", clean_seq) for i in 1:10]
    err_seq = collect(clean_seq)
    err_seq[15] = err_seq[15] == 'A' ? 'C' : 'A'          # single substitution
    err_seq = String(err_seq)
    push!(reads, rec("err1", err_seq))
    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k;
        dataset_id = "gate", mode = :canonical, memory_profile = :full)

    run_at(thresh) = begin
        Random.seed!(11)   # deterministic: pin any global-RNG draws
        out,
        _ = Mycelia.improve_read_set_likelihood(reads, graph, k;
            graph_mode = :canonical, calibrated_gap_threshold = thresh)
        out
    end

    off = run_at(nothing)
    permissive = run_at(-Inf)
    strict = run_at(100.0)

    # (1) BYTE-IDENTITY (the core guarantee): gate OFF === gate engaged-but-permissive.
    # Proves the gap-recording telemetry + the no-op gate never perturb the decode.
    Test.@test seqs(off) == seqs(permissive)
    Test.@test length(off) == length(reads)

    # (2) MONOTONE REVERT-TOWARD-OBSERVED: gating can only move a corrected base back
    # to the observed base, so under any threshold each read is at least as close to
    # its OWN observed input as the ungated correction is (the gate suppresses, never
    # fabricates). Guaranteed regardless of whether a correction actually fired.
    # (Behavioral proof that the gate changes real corrections lives in the
    # full-pipeline frontier smoke, where err=0.10 reliably triggers corrections.)
    obs = seqs(reads)
    for i in eachindex(reads)
        Test.@test mismatches(seqs(strict)[i], obs[i]) <= mismatches(seqs(off)[i], obs[i])
    end

    # Solid clean reads are untouched under every setting (no spurious edits).
    for out in (off, permissive, strict)
        for i in 1:10
            Test.@test seqs(out)[i] == clean_seq
        end
    end
end

# td-ufsu item 1: the same OFF vs -Inf guarantee on the windowed path, which
# applies the gate per sub-read. Residual risk is a sub-read coordinate-frame
# bug; this smoke needs a >1024-observation read with hard windows that decode.
Test.@testset "windowed path: OFF byte-identity + gate engaged" begin
    k = 13
    rng = Random.MersenneTwister(42)
    reflen = 2000
    readlen = 1200
    n_clean = 20
    n_err = 3
    err_locus = 1000
    bases = ['A', 'C', 'G', 'T']
    ref = join(rand(rng, bases, reflen))
    reads = FASTX.FASTQ.Record[]
    for i in 1:n_clean
        s = rand(rng, 1:(reflen - readlen + 1))
        push!(reads, rec("c$i", ref[s:(s + readlen - 1)]))
    end
    err_reads = FASTX.FASTQ.Record[]
    for i in 1:n_err
        s = err_locus - div(readlen, 2)
        off = div(readlen, 2) + 1
        seq = collect(ref[s:(s + readlen - 1)])
        seq[off] = first(filter(!=(seq[off]), bases))
        er = rec("e$i", String(seq))
        push!(err_reads, er)
        push!(reads, er)
    end

    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k;
        dataset_id = "win-gate", mode = :canonical, memory_profile = :full)
    hard = Mycelia._hard_vertex_set(graph, k)
    Test.@test !isempty(hard)

    r = err_reads[1]
    n_obs = length(FASTX.sequence(r)) - k + 1
    Test.@test n_obs > 1024
    wins = Mycelia._hard_window_ranges(r, k, hard; pad = k, max_window = 500)
    Test.@test !isempty(wins)

    function run_at(thresh)
        diag = Mycelia.CorrectorDiagnostics()
        record, _improved,
        decoded,
        _divergent = Mycelia.improve_read_likelihood_windowed_detail(
            r, graph, k, hard;
            graph_mode = :canonical, calibrated_gap_threshold = thresh,
            diagnostics = diag)
        return (record = record, decoded = decoded, diag = diag)
    end

    off = run_at(nothing)
    permissive = run_at(-Inf)
    strict = run_at(100.0)

    # Hard windows actually decoded (otherwise this is a passthrough, not a gate smoke).
    Test.@test off.decoded > 0
    Test.@test permissive.decoded > 0
    Test.@test permissive.decoded == off.decoded

    # BYTE-IDENTITY: gate OFF === gate engaged-but-permissive.
    Test.@test FASTX.sequence(String, off.record) ==
               FASTX.sequence(String, permissive.record)

    # Gate engaged and did not fall open: the contract (path + gaps) held.
    Test.@test permissive.diag.gate_skipped[] == 0

    # Gating can only move a corrected base back toward the observed read.
    # NOT a proof that the threshold reaches the per-window decode: on this
    # fixture the ungated windowed decode does not correct the read (CI on the
    # td-ufsu review head showed OFF == observed even with a Q5 error base), so
    # strict == OFF and this holds at equality. A windowed fixture that the
    # decode actually corrects is tracked as follow-up; until then the windowed
    # forward is covered only by the byte-identity and gate_skipped checks above.
    obs = FASTX.sequence(String, r)
    Test.@test mismatches(FASTX.sequence(String, strict.record), obs) <=
               mismatches(FASTX.sequence(String, off.record), obs)
end

# td-ufsu item 3: AbstractString overloads must forward calibrated_gap_threshold
# so the string API is not a silent completeness hole off the production path.
#
# Discriminating design (td-ufsu review). Comparing threshold=nothing against
# -Inf cannot catch a dropped forward: those two are byte-identical by contract.
# Instead: (1) precondition — on this fixture the RECORD API's output at a strict
# threshold DIFFERS from its output at `nothing`; (2) the string overload at the
# strict threshold EQUALS the record API at that threshold. An overload that
# accepts the kwarg but does not forward it returns the `nothing` output, which
# (1) proves is different, so (2) fails.
#
# Fixture: a 30-mer with no repeated 6- or 7-mer (canonical, RC included), so the
# single substitution at base 15 creates exactly k=7 novel k-mers — a clean
# bubble. (The first testset's sequence repeats CGTACGT, and its base-15 error
# recreates the existing k-mer GTACGTA, which makes the decode outcome hard to
# reason about.) The error base is Q5 in both the graph read and the decoded read.
Test.@testset "AbstractString overloads forward calibrated_gap_threshold" begin
    # :singlestrand, not :canonical: canonical-mode decoding currently returns
    # wrong and run-to-run-unstable reads (observed in CI on this fixture: a
    # degenerate AG-repeat decode, and no correction), which would make these
    # preconditions flaky for reasons unrelated to the forward under test.
    k = 7
    clean_seq = "GATTGCAGCGCGAAGACTCCAGGGGTGAGC"
    err_pos = 15
    reads = [rec("clean$i", clean_seq) for i in 1:10]
    err_seq = collect(clean_seq)
    err_seq[err_pos] = err_seq[err_pos] == 'A' ? 'C' : 'A'
    err_seq = String(err_seq)
    qual = gate_low_quality_at(length(err_seq), err_pos)
    push!(reads, FASTX.FASTQ.Record("err1", err_seq, qual))
    graph = Mycelia.Rhizomorph.build_qualmer_graph(reads, k;
        dataset_id = "str-gate", mode = :singlestrand, memory_profile = :full)
    # The string overloads wrap their input as a record with this identifier.
    err_record = FASTX.FASTQ.Record("input_sequence", err_seq, qual)

    # --- find_optimal_sequence_path --------------------------------------------
    record_path(thresh) = begin
        improved,
        improvement = Mycelia.find_optimal_sequence_path(err_record, graph, k;
            graph_mode = :singlestrand, calibrated_gap_threshold = thresh)
        (FASTX.sequence(String, improved), improvement)
    end
    record_path_off = record_path(nothing)
    record_path_strict = record_path(GATE_STRICT_GAP_THRESHOLD)
    Test.@test record_path_off[1] != err_seq                    # OFF corrected the read
    Test.@test record_path_strict[1] != record_path_off[1]      # precondition: gate bites
    string_path_strict = Mycelia.find_optimal_sequence_path(err_seq, qual, graph, k;
        graph_mode = :singlestrand, calibrated_gap_threshold = GATE_STRICT_GAP_THRESHOLD)
    Test.@test string_path_strict == record_path_strict

    # --- try_viterbi_path_improvement ------------------------------------------
    record_viterbi(thresh) = begin
        result = Mycelia.try_viterbi_path_improvement(err_record, graph, k;
            graph_mode = :singlestrand, calibrated_gap_threshold = thresh)
        result === nothing ? nothing : (FASTX.sequence(String, result[1]), result[2])
    end
    record_viterbi_off = record_viterbi(nothing)
    record_viterbi_strict = record_viterbi(GATE_STRICT_GAP_THRESHOLD)
    Test.@test record_viterbi_off !== nothing
    Test.@test record_viterbi_strict !== nothing
    Test.@test record_viterbi_strict[1] != record_viterbi_off[1]   # precondition
    string_viterbi_strict = Mycelia.try_viterbi_path_improvement(err_seq, qual, graph, k;
        graph_mode = :singlestrand, calibrated_gap_threshold = GATE_STRICT_GAP_THRESHOLD)
    Test.@test string_viterbi_strict == record_viterbi_strict

    # OFF and the permissive limit stay byte-identical through the string API too.
    off_seq,
    _ = Mycelia.find_optimal_sequence_path(err_seq, qual, graph, k;
        graph_mode = :singlestrand, calibrated_gap_threshold = nothing)
    perm_seq,
    _ = Mycelia.find_optimal_sequence_path(err_seq, qual, graph, k;
        graph_mode = :singlestrand, calibrated_gap_threshold = -Inf)
    Test.@test off_seq == perm_seq

    off_v = Mycelia.try_viterbi_path_improvement(err_seq, qual, graph, k;
        graph_mode = :singlestrand, calibrated_gap_threshold = nothing)
    perm_v = Mycelia.try_viterbi_path_improvement(err_seq, qual, graph, k;
        graph_mode = :singlestrand, calibrated_gap_threshold = -Inf)
    Test.@test off_v == perm_v
end
