# td-o90v: indel-aware pair-HMM decoding and frontier probing must be
# deterministic across processes, precompile caches, graph insertion order,
# and serial vs threaded execution.
#
# Run directly:
#   julia --project=. -e 'include("test/4_assembly/viterbi_indel_determinism_test.jl")'

import BioSequences
import FASTX
import Graphs
import Kmers
import MetaGraphsNext
import Mycelia
import SHA
import StableRNGs
import Test

function _vid_build_tie_graph(
        vertices::AbstractVector{V},
        edges::AbstractVector,
)::MetaGraphsNext.MetaGraph where {V}
    graph = MetaGraphsNext.MetaGraph(
        Graphs.DiGraph();
        label_type = V,
        vertex_data_type = Any,
        edge_data_type = Mycelia.Rhizomorph.StrandWeightedEdgeData,
        weight_function = Mycelia.Rhizomorph.edge_data_weight,
        default_weight = 0.0,
    )
    for vertex in vertices
        graph[vertex] = nothing
    end
    for (src, dst, src_strand, dst_strand, weight) in edges
        graph[src, dst] = Mycelia.Rhizomorph.StrandWeightedEdgeData(
            weight, src_strand, dst_strand)
    end
    return graph
end

function _vid_tie_config(; beam_width::Int = typemax(Int))::Mycelia.ViterbiCorrectionConfig
    return Mycelia.ViterbiCorrectionConfig(
        error_rate = 0.10,
        strand_mode = :doublestrand,
        indel_moves = true,
        insertion_fraction = 0.30,
        deletion_fraction = 0.30,
        insertion_extend_probability = 0.10,
        deletion_extend_probability = 0.10,
        deletion_max_run = 3,
        max_insertion_run = 3,
        band_width = 4,
        beam_width = beam_width,
    )
end

function _vid_reads(; genome_length = 1200, read_length = 150,
        coverage = 25, error_rate = 0.06, seed = 2026)::Vector{FASTX.FASTQ.Record}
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

Test.@testset "Indel pair-HMM determinism (td-o90v)" begin
    Test.@testset "_IndelFrontierCell uses value-based hashing, not objectid" begin
        kmer = Kmers.DNAKmer{5}("ACGTA")
        cell = Mycelia._IndelFrontierCell(
            kmer, Mycelia.Rhizomorph.Forward, :M, 1, 2)

        expected_hash = hash(2, hash(1, hash(0x01, hash(0x00, hash(kmer, UInt(0))))))
        Test.@test hash(cell) == expected_hash
        Test.@test hash(cell) != Base.hash_uint(UInt(0) - objectid(cell))
        seeded = UInt(0x12345678)
        expected_seeded = hash(2, hash(1, hash(0x01, hash(0x00, hash(kmer, seeded)))))
        Test.@test hash(cell, seeded) == expected_seeded

        str_a = "ACGTA"
        str_b = String(collect("ACGTA"))
        cell_a = Mycelia._IndelFrontierCell(
            str_a, Mycelia.Rhizomorph.Reverse, :D, -1, 1)
        cell_b = Mycelia._IndelFrontierCell(
            str_b, Mycelia.Rhizomorph.Reverse, :D, -1, 1)
        Test.@test cell_a == cell_b
        Test.@test isequal(cell_a, cell_b)
        Test.@test hash(cell_a) == hash(cell_b)

        sym_cell = Mycelia._IndelFrontierCell(
            Symbol("sym_", "vertex"), Mycelia.Rhizomorph.Forward, :custom, 0, 0)
        expected_sym_hash = hash(
            0, hash(0, hash("custom", hash(0x00, hash("sym_vertex", UInt(0))))))
        Test.@test hash(sym_cell) == expected_sym_hash
    end

    Test.@testset "Equal-score DP, beam, and strand endpoint tie-breaks ignore insertion order" begin
        v_start = Kmers.DNAKmer{5}("AAAAA")
        v_b1 = Kmers.DNAKmer{5}("AAACA")
        v_b2 = Kmers.DNAKmer{5}("AAAGA")
        v_target = Kmers.DNAKmer{5}("CAAAA")
        v_obs_mid = Kmers.DNAKmer{5}("AAATA")

        F = Mycelia.Rhizomorph.Forward
        R = Mycelia.Rhizomorph.Reverse

        # Reorder branches B1 vs B2 AND endpoints Reverse vs Forward to reverse Dict iteration order.
        edges_order_a = [
            (v_start, v_b1, F, F, 10.0),
            (v_start, v_b2, F, F, 10.0),
            (v_b1, v_target, F, F, 10.0),
            (v_b2, v_target, F, F, 10.0),
        ]
        edges_order_b = reverse(edges_order_a)

        graph_a = _vid_build_tie_graph([v_start, v_b1, v_b2, v_target], edges_order_a)
        graph_b = _vid_build_tie_graph([v_target, v_b2, v_b1, v_start], edges_order_b)

        # 1. Exact equal-score DP convergence tie-break at v_target.
        obs_converge = [v_start, v_obs_mid, v_target]
        cfg_exact = _vid_tie_config(; beam_width = typemax(Int))
        res_a = Mycelia._viterbi_correct_observation_indel(
            graph_a, obs_converge, :DNA; config = cfg_exact, strand_mode = :doublestrand)
        res_b = Mycelia._viterbi_correct_observation_indel(
            graph_b, obs_converge, :DNA; config = cfg_exact, strand_mode = :doublestrand)
        Test.@test res_a.score == res_b.score
        Test.@test [step.vertex_label for step in res_a.path.steps] ==
                   [step.vertex_label for step in res_b.path.steps]
        Test.@test [step.vertex_label for step in res_a.path.steps] ==
                   [v_start, v_b1, v_target]
        Test.@test res_a.diagnostics[:move_trace] == res_b.diagnostics[:move_trace]
        Test.@test res_a.diagnostics[:read_index_trace] == res_b.diagnostics[:read_index_trace]

        # 2. Equal-score beam pruning tie-break (beam_width = 1 retains v_b1 deterministically).
        obs_beam = [v_start, v_obs_mid]
        cfg_beam = _vid_tie_config(; beam_width = 1)
        beam_a = Mycelia._viterbi_correct_observation_indel(
            graph_a, obs_beam, :DNA; config = cfg_beam, strand_mode = :doublestrand)
        beam_b = Mycelia._viterbi_correct_observation_indel(
            graph_b, obs_beam, :DNA; config = cfg_beam, strand_mode = :doublestrand)
        Test.@test beam_a.score == beam_b.score
        Test.@test [step.vertex_label for step in beam_a.path.steps] == [v_start, v_b1]
        Test.@test [step.vertex_label for step in beam_b.path.steps] == [v_start, v_b1]

        # 3. Equal-score Forward vs Reverse endpoint tie-break prefers Forward deterministically.
        strand_edges_rev_branch_first = [
            (v_start, v_b1, F, R, 10.0),
            (v_b1, v_target, R, R, 10.0),
            (v_start, v_b2, F, F, 10.0),
            (v_b2, v_target, F, F, 10.0),
        ]
        strand_edges_fwd_branch_first = reverse(strand_edges_rev_branch_first)
        sg_a = _vid_build_tie_graph([v_start, v_b1, v_b2, v_target], strand_edges_rev_branch_first)
        sg_b = _vid_build_tie_graph([v_target, v_b2, v_b1, v_start], strand_edges_fwd_branch_first)
        obs_strand = [v_start, v_obs_mid, v_target]
        sres_a = Mycelia._viterbi_correct_observation_indel(
            sg_a, obs_strand, :DNA; config = cfg_exact, strand_mode = :doublestrand)
        sres_b = Mycelia._viterbi_correct_observation_indel(
            sg_b, obs_strand, :DNA; config = cfg_exact, strand_mode = :doublestrand)
        Test.@test sres_a.score == sres_b.score
        Test.@test sres_a.path.steps[end].strand == F
        Test.@test sres_b.path.steps[end].strand == F
        Test.@test [step.vertex_label for step in sres_a.path.steps] == [v_start, v_b2, v_target]
        Test.@test [step.vertex_label for step in sres_b.path.steps] == [v_start, v_b2, v_target]
    end

    Test.@testset "Nanopore assembly replicates and serial vs parallel are byte-identical" begin
        records = _vid_reads()
        run_once = () -> mktempdir() do out_dir
            asm = Mycelia.Rhizomorph.assemble_genome(
                deepcopy(records);
                k = 15,
                corrector = :iterative,
                strategy = :scalable,
                sequencing_tech = :nanopore,
                verbose = false,
                reassembly_k_policy = :fixed,
                output_dir = out_dir,
            )
            fq_bytes = read(joinpath(out_dir, "corrected.fastq"))
            return asm, fq_bytes
        end

        asm1, fq1 = run_once()
        asm2, fq2 = run_once()
        Test.@test asm1.assembly_stats["indel_attempted"] > 0
        Test.@test asm1.contigs == asm2.contigs
        Test.@test fq1 == fq2
        Test.@test asm1.assembly_stats["indel_engaged"] ==
                   asm2.assembly_stats["indel_engaged"]
        Test.@test asm1.assembly_stats["substitution_length_divergences"] ==
                   asm2.assembly_stats["substitution_length_divergences"]

        # Direct serial vs parallel comparison on the same nanopore reads.
        mktempdir() do workdir
            in_fq = joinpath(workdir, "reads.fastq")
            Mycelia.write_fastq(records = records, filename = in_fq)
            knobs = Mycelia.Rhizomorph._corrector_strategy_knobs(:scalable)
            profile = Mycelia.indel_error_profile(:nanopore)
            indel_params = Mycelia.IndelDecodeParams(
                profile.base_error_rate,
                profile.insertion_fraction,
                profile.deletion_fraction,
                profile.insertion_extend_probability,
                profile.deletion_extend_probability,
                knobs.deletion_max_run,
                knobs.max_insertion_run,
                knobs.band_width,
            )
            run_corrector = (parallel, sub) -> Mycelia.mycelia_iterative_assemble(
                in_fq;
                max_k = 15,
                skip_solid = knobs.skip_solid,
                graph_mode = knobs.graph_mode,
                n_k_rungs = knobs.n_k_rungs,
                max_iterations_per_k = knobs.max_iterations_per_k,
                hard_window = knobs.hard_window,
                windowed_decode = knobs.windowed_decode,
                soft_em = knobs.soft_em,
                cheap_correct = knobs.cheap_correct,
                beam_width = knobs.beam_width,
                indel_schedule = knobs.indel_schedule,
                indel_params = indel_params,
                enable_parallel = parallel,
                verbose = false,
                enable_checkpointing = false,
                output_dir = joinpath(workdir, sub),
            )
            serial_res = run_corrector(false, "serial")
            parallel_res = run_corrector(true, "parallel")
            serial_fq = read(serial_res[:metadata][:final_fastq_file])
            parallel_fq = read(parallel_res[:metadata][:final_fastq_file])
            Test.@test serial_fq == parallel_fq
            Test.@test bytes2hex(SHA.sha256(serial_fq)) == bytes2hex(SHA.sha256(parallel_fq))
        end
    end
end
