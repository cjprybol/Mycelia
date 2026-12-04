# From the Mycelia base directory, run the tests with:
#
# ```bash
# julia --project=. -e 'include("test/4_assembly/quality_functions_test.jl")'
# ```
#
# And to turn this file into a jupyter notebook, run:
# ```bash
# julia --project=. -e 'import Literate; Literate.notebook("test/4_assembly/quality_functions_test.jl", "test/4_assembly", execute=false)'
# ```

## If running Literate notebook, ensure the package is activated:
## import Pkg
## if isinteractive()
##     Pkg.activate(joinpath(@__DIR__, "..", ".."))
## end
## using Revise

# Quality Functions Test
# Tests for joint quality calculation and quality-aware operations.

import Test
import Mycelia
import StableRNGs
import BioSequences
import FASTX
import Kmers

Test.@testset "Quality Functions" begin
    Test.@testset "combine_phred_scores - Basic" begin
        # Two Q10 observations combine to Q20
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[10, 10])
        Test.@test combined == UInt8(20)

        # Three Q20 observations combine to Q60
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[20, 20, 20])
        Test.@test combined == UInt8(60)

        # Single observation returns same score
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[30])
        Test.@test combined == UInt8(30)
    end

    Test.@testset "combine_phred_scores - Can Exceed 60" begin
        # Three Q30 observations combine to Q90
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[30, 30, 30])
        Test.@test combined == UInt8(90)

        # Ten Q20 observations combine to Q200
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[20, 20, 20, 20, 20, 20, 20, 20, 20, 20])
        Test.@test combined == UInt8(200)
    end

    Test.@testset "combine_phred_scores - Clamps at 255" begin
        # Many high-quality observations clamp at 255
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[60, 60, 60, 60, 60])
        Test.@test combined == UInt8(255)
    end

    Test.@testset "combine_phred_scores - Empty" begin
        combined = Mycelia.Rhizomorph.combine_phred_scores(UInt8[])
        Test.@test combined == UInt8(0)
    end

    Test.@testset "get_vertex_joint_quality - Single Observation" begin
        seq = "ATGC"
        qual = [30, 30, 30, 30]
        qual_str = String([Char(q + 33) for q in qual])
        record = FASTX.FASTQ.Record("read_001", seq, qual_str)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record], 3; dataset_id = "test")
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, kmer)

        joint_qual = Mycelia.Rhizomorph.get_vertex_joint_quality(vertex_data, "test")

        # Single observation: joint quality = original quality
        Test.@test joint_qual == UInt8[30, 30, 30]
    end

    Test.@testset "get_vertex_joint_quality - Multiple Observations" begin
        # Two observations with Q10
        seq = "ATGC"
        qual1 = [10, 10, 10, 10]
        qual_str1 = String([Char(q + 33) for q in qual1])
        record1 = FASTX.FASTQ.Record("read_001", seq, qual_str1)

        qual2 = [10, 10, 10, 10]
        qual_str2 = String([Char(q + 33) for q in qual2])
        record2 = FASTX.FASTQ.Record("read_002", seq, qual_str2)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record1, record2], 3; dataset_id = "test")
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, kmer)

        joint_qual = Mycelia.Rhizomorph.get_vertex_joint_quality(vertex_data, "test")

        # Two Q10 observations combine to Q20
        Test.@test joint_qual == UInt8[20, 20, 20]
    end

    Test.@testset "get_vertex_joint_quality - Different Quality Profiles" begin
        # Two observations with different qualities
        seq = "ATGC"
        qual1 = [20, 30, 25, 15]
        qual_str1 = String([Char(q + 33) for q in qual1])
        record1 = FASTX.FASTQ.Record("read_001", seq, qual_str1)

        qual2 = [30, 20, 25, 35]
        qual_str2 = String([Char(q + 33) for q in qual2])
        record2 = FASTX.FASTQ.Record("read_002", seq, qual_str2)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record1, record2], 3; dataset_id = "test")
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, kmer)

        joint_qual = Mycelia.Rhizomorph.get_vertex_joint_quality(vertex_data, "test")

        # Position-wise combination: [20+30, 30+20, 25+25]
        Test.@test joint_qual == UInt8[50, 50, 50]
    end

    Test.@testset "get_vertex_mean_quality" begin
        seq = "ATGC"
        qual1 = [20, 30, 40, 50]
        qual_str1 = String([Char(q + 33) for q in qual1])
        record1 = FASTX.FASTQ.Record("read_001", seq, qual_str1)

        qual2 = [30, 30, 30, 30]
        qual_str2 = String([Char(q + 33) for q in qual2])
        record2 = FASTX.FASTQ.Record("read_002", seq, qual_str2)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record1, record2], 3; dataset_id = "test")
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, kmer)

        mean_qual = Mycelia.Rhizomorph.get_vertex_mean_quality(vertex_data, "test")

        # Mean of [20,30] [30,30] [40,30]
        Test.@test mean_qual ≈ [25.0, 30.0, 35.0]
    end

    Test.@testset "get_vertex_min_quality" begin
        seq = "ATGC"
        qual1 = [20, 30, 40, 50]
        qual_str1 = String([Char(q + 33) for q in qual1])
        record1 = FASTX.FASTQ.Record("read_001", seq, qual_str1)

        qual2 = [30, 20, 30, 40]
        qual_str2 = String([Char(q + 33) for q in qual2])
        record2 = FASTX.FASTQ.Record("read_002", seq, qual_str2)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record1, record2], 3; dataset_id = "test")
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, kmer)

        min_qual = Mycelia.Rhizomorph.get_vertex_min_quality(vertex_data, "test")

        # Min of [20,30] [30,20] [40,30]
        Test.@test min_qual == UInt8[20, 20, 30]
    end

    Test.@testset "filter_by_quality" begin
        # Create graph with k-mers of varying quality
        seq1 = "ATGC"  # High quality
        qual1 = [40, 40, 40, 40]
        qual_str1 = String([Char(q + 33) for q in qual1])
        record1 = FASTX.FASTQ.Record("read_001", seq1, qual_str1)

        seq2 = "CGTA"  # Low quality
        qual2 = [10, 10, 10, 10]
        qual_str2 = String([Char(q + 33) for q in qual2])
        record2 = FASTX.FASTQ.Record("read_002", seq2, qual_str2)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record1, record2], 3; dataset_id = "test")

        # Filter for Q30+
        high_qual = Mycelia.Rhizomorph.filter_by_quality(graph, 30, "test")

        # Should include ATG and TGC (from high-quality read)
        Test.@test Kmers.DNAKmer{3}("ATG") in high_qual
        Test.@test Kmers.DNAKmer{3}("TGC") in high_qual

        # Should NOT include CGT and GTA (from low-quality read)
        Test.@test !(Kmers.DNAKmer{3}("CGT") in high_qual)
        Test.@test !(Kmers.DNAKmer{3}("GTA") in high_qual)
    end

    Test.@testset "get_vertex_joint_quality - rejects a sub-33 byte instead of wrapping" begin
        # QualityEvidenceEntry stores Phred+33 bytes (Q0 is 33, Q30 is 63),
        # matching FASTX.quality. Unsigned subtraction of the offset wraps a
        # sub-33 byte: UInt8(30) - UInt8(33) == 0xfd (253), the "essentially
        # certain" band. get_vertex_joint_quality rejects that byte instead of
        # turning a low-confidence symbol into near-maximum confidence.
        Test.@test (UInt8(30) - UInt8(33)) == 0xfd

        kmer = Kmers.DNAKmer{3}("ATG")
        vertex = Mycelia.Rhizomorph.QualmerVertexData(kmer)
        Mycelia.Rhizomorph.add_evidence!(
            vertex, "test", "read_001",
            Mycelia.Rhizomorph.QualityEvidenceEntry(
                1, Mycelia.Rhizomorph.Forward, UInt8[30, 30, 30]))

        Test.@test_throws ArgumentError Mycelia.Rhizomorph.get_vertex_joint_quality(vertex, "test")

        # A valid Phred+33 encoding of the same Q30 scores is accepted.
        ok_vertex = Mycelia.Rhizomorph.QualmerVertexData(kmer)
        Mycelia.Rhizomorph.add_evidence!(
            ok_vertex, "test", "read_001",
            Mycelia.Rhizomorph.QualityEvidenceEntry(
                1, Mycelia.Rhizomorph.Forward, UInt8[63, 63, 63]))
        Test.@test Mycelia.Rhizomorph.get_vertex_joint_quality(ok_vertex, "test") == UInt8[30, 30, 30]
    end

    Test.@testset "Quality Functions - Nonexistent Dataset" begin
        seq = "ATGC"
        qual = [30, 30, 30, 30]
        qual_str = String([Char(q + 33) for q in qual])
        record = FASTX.FASTQ.Record("read_001", seq, qual_str)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand([record], 3; dataset_id = "test")
        kmer = Kmers.DNAKmer{3}("ATG")
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, kmer)

        # Query nonexistent dataset
        Test.@test isnothing(Mycelia.Rhizomorph.get_vertex_joint_quality(vertex_data, "nonexistent"))
        Test.@test isnothing(Mycelia.Rhizomorph.get_vertex_mean_quality(vertex_data, "nonexistent"))
        Test.@test isnothing(Mycelia.Rhizomorph.get_vertex_min_quality(vertex_data, "nonexistent"))
    end
end

Test.@testset "lightweight and ultralight paths reject sub-33 bytes" begin
    # The full QualmerVertexData path already throws. These storage tiers used
    # unsigned `s - UInt8(33)`, which wraps byte 30 to 0xfd (td-ozts).
    kmer = Kmers.DNAKmer{3}("ATG")
    good = Mycelia.Rhizomorph.QualityEvidenceEntry(
        1, Mycelia.Rhizomorph.Forward, UInt8[63, 68, 65])  # Q30, Q35, Q32
    bad = Mycelia.Rhizomorph.QualityEvidenceEntry(
        1, Mycelia.Rhizomorph.Forward, UInt8[30, 63, 63])
    good_edge = Mycelia.Rhizomorph.EdgeQualityEvidenceEntry(
        1, 2, Mycelia.Rhizomorph.Forward, UInt8[63], UInt8[68])
    bad_from = Mycelia.Rhizomorph.EdgeQualityEvidenceEntry(
        1, 2, Mycelia.Rhizomorph.Forward, UInt8[30], UInt8[63])
    bad_to = Mycelia.Rhizomorph.EdgeQualityEvidenceEntry(
        1, 2, Mycelia.Rhizomorph.Forward, UInt8[63], UInt8[30])

    function rejects_sub33(f)
        try
            f()
            return false
        catch e
            return e isa ArgumentError && occursin("below the Phred+33", e.msg)
        end
    end

    for ctor in (
            Mycelia.Rhizomorph.UltralightQualityKmerVertexData,
            Mycelia.Rhizomorph.LightweightQualityKmerVertexData,
            )
        empty_vertex = ctor(kmer)
        Test.@test rejects_sub33() do
            Mycelia.Rhizomorph.add_evidence!(empty_vertex, "ds", "obs", bad)
        end
        Test.@test isempty(empty_vertex.joint_quality)
        Test.@test !any(==(0xfd), empty_vertex.joint_quality)

        vertex = ctor(kmer)
        Mycelia.Rhizomorph.add_evidence!(vertex, "ds", "obs1", good)
        Test.@test vertex.joint_quality == UInt8[30, 35, 32]
        kept = copy(vertex.joint_quality)
        Test.@test rejects_sub33() do
            Mycelia.Rhizomorph.add_evidence!(vertex, "ds", "obs2", bad)
        end
        Test.@test vertex.joint_quality == kept
    end

    for ctor in (
            Mycelia.Rhizomorph.UltralightQualityEdgeData,
            Mycelia.Rhizomorph.LightweightQualityEdgeData,
            )
        from_edge = ctor()
        Test.@test rejects_sub33() do
            Mycelia.Rhizomorph.add_evidence!(from_edge, "ds", "obs", bad_from)
        end
        Test.@test !any(==(0xfd), from_edge.from_joint_quality)
        Test.@test !any(==(0xfd), from_edge.to_joint_quality)

        to_edge = ctor()
        Test.@test rejects_sub33() do
            Mycelia.Rhizomorph.add_evidence!(to_edge, "ds", "obs", bad_to)
        end
        Test.@test !any(==(0xfd), to_edge.from_joint_quality)
        Test.@test !any(==(0xfd), to_edge.to_joint_quality)

        edge = ctor()
        Mycelia.Rhizomorph.add_evidence!(edge, "ds", "obs1", good_edge)
        Test.@test edge.from_joint_quality == UInt8[30]
        Test.@test edge.to_joint_quality == UInt8[35]
        kept_from = copy(edge.from_joint_quality)
        kept_to = copy(edge.to_joint_quality)
        Test.@test rejects_sub33() do
            Mycelia.Rhizomorph.add_evidence!(edge, "ds", "obs2", bad_from)
        end
        Test.@test edge.from_joint_quality == kept_from
        Test.@test edge.to_joint_quality == kept_to
    end

    # A bad byte must not commit counts or earlier quality positions. The
    # checks above use a sub-33 byte in the first slot, which throws before
    # the in-place loop writes. These cases fail only when decode happens
    # after mutation has already started.
    function unchanged_after_reject(f, data, joint_fields)
        before_total = data.total_count
        before_counts = copy(data.dataset_counts)
        before_joints = Dict(name => copy(getfield(data, name)) for name in joint_fields)
        Test.@test rejects_sub33(f)
        Test.@test data.total_count == before_total
        Test.@test data.dataset_counts == before_counts
        for name in joint_fields
            Test.@test getfield(data, name) == before_joints[name]
        end
    end

    Test.@testset "valid prefix plus a trailing sub-33 byte leaves state unchanged" begin
        # Q30, Q35, then byte 32 (below the Phred+33 offset).
        trailing_bad = Mycelia.Rhizomorph.QualityEvidenceEntry(
            1, Mycelia.Rhizomorph.Forward, UInt8[63, 68, 32])
        for ctor in (
                Mycelia.Rhizomorph.UltralightQualityKmerVertexData,
                Mycelia.Rhizomorph.LightweightQualityKmerVertexData,
                )
            empty_vertex = ctor(kmer)
            unchanged_after_reject(empty_vertex, (:joint_quality,)) do
                Mycelia.Rhizomorph.add_evidence!(empty_vertex, "ds", "obs", trailing_bad)
            end

            vertex = ctor(kmer)
            Mycelia.Rhizomorph.add_evidence!(vertex, "ds", "obs1", good)
            Test.@test vertex.total_count == 1
            Test.@test vertex.joint_quality == UInt8[30, 35, 32]
            unchanged_after_reject(vertex, (:joint_quality,)) do
                Mycelia.Rhizomorph.add_evidence!(vertex, "ds", "obs2", trailing_bad)
            end
        end
    end

    Test.@testset "bad to_quality after a good from_quality leaves state unchanged" begin
        good_pair = Mycelia.Rhizomorph.EdgeQualityEvidenceEntry(
            1, 2, Mycelia.Rhizomorph.Forward, UInt8[63, 68], UInt8[65, 70])
        # from is valid Phred+33; to has a valid prefix and a trailing sub-33 byte.
        bad_to_after_from = Mycelia.Rhizomorph.EdgeQualityEvidenceEntry(
            1, 2, Mycelia.Rhizomorph.Forward, UInt8[63, 68], UInt8[65, 32])
        for ctor in (
                Mycelia.Rhizomorph.UltralightQualityEdgeData,
                Mycelia.Rhizomorph.LightweightQualityEdgeData,
                )
            empty_edge = ctor()
            unchanged_after_reject(
                empty_edge, (:from_joint_quality, :to_joint_quality)) do
                Mycelia.Rhizomorph.add_evidence!(
                    empty_edge, "ds", "obs", bad_to_after_from)
            end

            edge = ctor()
            Mycelia.Rhizomorph.add_evidence!(edge, "ds", "obs1", good_pair)
            Test.@test edge.total_count == 1
            Test.@test edge.from_joint_quality == UInt8[30, 35]
            Test.@test edge.to_joint_quality == UInt8[32, 37]
            unchanged_after_reject(edge, (:from_joint_quality, :to_joint_quality)) do
                Mycelia.Rhizomorph.add_evidence!(edge, "ds", "obs2", bad_to_after_from)
            end
        end
    end
end

Test.@testset "Vertex quality summaries match the per-position formula" begin
    rng = StableRNGs.StableRNG(266)
    kmer = Kmers.DNAKmer{7}("ACGTACG")
    vertex = Mycelia.Rhizomorph.QualmerVertexData(kmer)
    for read_index in 1:37, copy_index in 1:rand(rng, 1:3)
        quality = UInt8.(rand(rng, 33:73, 7))
        Mycelia.Rhizomorph.add_evidence!(vertex, "dataset_01", "read_$(read_index)",
            Mycelia.Rhizomorph.QualityEvidenceEntry(
                read_index * 10 + copy_index, Mycelia.Rhizomorph.Forward, quality))
    end
    vectors = Vector{UInt8}[]
    for observations in values(vertex.evidence["dataset_01"])
        for entry in observations
            push!(vectors, entry.quality_scores)
        end
    end
    expected_mean = [sum([Float64(v[pos] - 0x21) for v in vectors]) / length(vectors)
                     for pos in 1:7]
    expected_joint = [UInt8(clamp(sum(Int(v[pos] - 0x21) for v in vectors), 0, 255))
                      for pos in 1:7]
    mean = Mycelia.Rhizomorph.get_vertex_mean_quality(vertex, "dataset_01")
    joint = Mycelia.Rhizomorph.get_vertex_joint_quality(vertex, "dataset_01")
    Test.@test mean == expected_mean
    Test.@test all(map(===, mean, expected_mean))
    Test.@test joint == expected_joint

    # Per-position sums that differ and stay below the 255 cap, so the joint
    # summary must keep the positions apart (the case above saturates at 255).
    small = Mycelia.Rhizomorph.QualmerVertexData(Kmers.DNAKmer{3}("ACG"))
    Mycelia.Rhizomorph.add_evidence!(small, "dataset_01", "read_a",
        Mycelia.Rhizomorph.QualityEvidenceEntry(
            1, Mycelia.Rhizomorph.Forward, UInt8[5, 10, 20] .+ 0x21))
    Mycelia.Rhizomorph.add_evidence!(small, "dataset_01", "read_b",
        Mycelia.Rhizomorph.QualityEvidenceEntry(
            1, Mycelia.Rhizomorph.Forward, UInt8[1, 2, 3] .+ 0x21))
    Test.@test Mycelia.Rhizomorph.get_vertex_joint_quality(small, "dataset_01") ==
               UInt8[6, 12, 23]
    Test.@test Mycelia.Rhizomorph.get_vertex_mean_quality(small, "dataset_01") ==
               [3.0, 6.0, 11.5]

    bad = Mycelia.Rhizomorph.QualmerVertexData(kmer)
    Mycelia.Rhizomorph.add_evidence!(bad, "dataset_01", "read_bad",
        Mycelia.Rhizomorph.QualityEvidenceEntry(1, Mycelia.Rhizomorph.Forward,
            UInt8[40, 40, 20, 40, 40, 40, 40]))
    for summary in (Mycelia.Rhizomorph.get_vertex_mean_quality,
        Mycelia.Rhizomorph.get_vertex_joint_quality)
        failure = try
            summary(bad, "dataset_01")
            nothing
        catch exception
            exception
        end
        Test.@test failure isa ArgumentError
        Test.@test occursin("below the Phred+33 offset", sprint(showerror, failure))
    end
end

println("✓ Quality functions tests completed")
