# From the Mycelia base directory, run the tests with:
#
# ```bash
# julia --project=. -e 'include("test/4_assembly/dna_qualmer_doublestrand_test.jl")'
# ```
#
# And to turn this file into a jupyter notebook, run:
# ```bash
# julia --project=. -e 'import Literate; Literate.notebook("test/4_assembly/dna_qualmer_doublestrand_test.jl", "test/4_assembly", execute=false)'
# ```

## If running Literate notebook, ensure the package is activated:
## import Pkg
## if isinteractive()
##     Pkg.activate(joinpath(@__DIR__, "..", ".."))
## end
## using Revise

# DNA Qualmer Doublestrand (Canonical) Graph Test
# Tests for canonical DNA qualmer graph construction where forward and reverse
# complement k-mers with quality scores are merged into canonical representation.

import Test
import Mycelia
import StableRNGs
import BioSequences
import FASTX
import Kmers
import MetaGraphsNext

if !isdefined(Main, :test_throws_message)
    include(joinpath(dirname(@__DIR__), "test_helpers.jl"))
end

Test.@testset "DNA Qualmer Doublestrand Graph" begin
    Test.@testset "Canonical Qualmer Merging - Basic" begin
        # DNA sequence with quality scores
        seq = "ATGCAT"
        qual = [30, 35, 32, 28, 31, 29]
        qual_str = String([Char(q + 33) for q in qual])
        record = FASTX.FASTQ.Record("read_001", seq, qual_str)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_doublestrand([record], 3; dataset_id = "test")

        # In "ATGCAT": ATG, TGC, GCA, CAT
        # Doublestrand preserves forward + RC vertices (no canonical merge here)
        Test.@test Mycelia.Rhizomorph.vertex_count(graph) == 4
    end

    Test.@testset "Quality Scores Preserved in Canonical Form" begin
        seq = "ATGC"
        qual = [30, 35, 32, 28]
        qual_str = String([Char(q + 33) for q in qual])
        record = FASTX.FASTQ.Record("read_001", seq, qual_str)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_doublestrand([record], 3; dataset_id = "test")

        canon_atg = BioSequences.canonical(Kmers.DNAKmer{3}("ATG"))
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, canon_atg)

        # Should have quality evidence
        evidence_set = vertex_data.evidence["test"]["read_001"]
        Test.@test length(evidence_set) >= 1

        # At least one entry should be QualityEvidenceEntry
        has_quality = any(e -> e isa Mycelia.Rhizomorph.QualityEvidenceEntry, evidence_set)
        Test.@test has_quality
    end

    Test.@testset "Evidence Merging from Both Strands with Quality" begin
        # Forward read
        record1 = FASTX.FASTQ.Record("read_fwd", "ATGC", "IIII")  # Q40

        # Reverse read (RC of ATGC is GCAT)
        record2 = FASTX.FASTQ.Record("read_rev", "GCAT", "JJJJ")  # Q41

        graph = Mycelia.Rhizomorph.build_qualmer_graph_doublestrand([record1, record2], 3; dataset_id = "test")

        # Both reads should contribute to canonical k-mers
        canon_atg = BioSequences.canonical(Kmers.DNAKmer{3}("ATG"))
        count = Mycelia.Rhizomorph.get_vertex_observation_count(graph, canon_atg)

        # Should have 2 observations (one from each read)
        Test.@test count == 2
    end

    Test.@testset "Quality Functions Work on Doublestrand" begin
        seq = "ATGC"
        qual1 = [30, 30, 30, 30]
        qual_str1 = String([Char(q + 33) for q in qual1])
        record1 = FASTX.FASTQ.Record("read_001", seq, qual_str1)

        qual2 = [30, 30, 30, 30]
        qual_str2 = String([Char(q + 33) for q in qual2])
        record2 = FASTX.FASTQ.Record("read_002", seq, qual_str2)

        graph = Mycelia.Rhizomorph.build_qualmer_graph_doublestrand([record1, record2], 3; dataset_id = "test")

        canon_atg = BioSequences.canonical(Kmers.DNAKmer{3}("ATG"))
        vertex_data = Mycelia.Rhizomorph.get_vertex_data(graph, canon_atg)

        # Joint quality should combine both observations
        joint_qual = Mycelia.Rhizomorph.get_vertex_joint_quality(vertex_data, "test")
        Test.@test !isnothing(joint_qual)

        # Two Q30 observations should combine to Q60
        Test.@test all(q == 60 for q in joint_qual)
    end

    Test.@testset "AA Sequences Rejected for Doublestrand" begin
        record = FASTX.FASTQ.Record("protein_001", "MKVLW", "IIIII")

        # AA sequences don't have reverse complement
        test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
            Mycelia.Rhizomorph.build_qualmer_graph_doublestrand([record], 3)
        end
    end
end

println("✓ DNA doublestrand qualmer graph tests completed")

# Evidence of every vertex and edge, in iteration order at every level, so two
# graphs compare equal only if their tables iterate identically.
function qualmer_evidence_layout(graph)
    nested(data) = [
        (dataset_id, [(obs_id, collect(entries)) for (obs_id, entries) in observations])
        for (dataset_id, observations) in data.evidence]
    return (
        labels = collect(MetaGraphsNext.labels(graph)),
        edges = collect(MetaGraphsNext.edge_labels(graph)),
        vertex_evidence = [nested(graph[label]) for label in MetaGraphsNext.labels(graph)],
        edge_evidence = [nested(graph[edge...]) for edge in MetaGraphsNext.edge_labels(graph)],
    )
end

Test.@testset "Consuming doublestrand conversion matches the copying conversion" begin
    rng = StableRNGs.StableRNG(677)
    for k in (4, 5, 7)
        records = FASTX.FASTQ.Record[]
        genome = BioSequences.randdnaseq(rng, 120)
        for read_index in 1:30
            start = rand(rng, 1:80)
            fragment = genome[start:(start + 39)]
            # Some reads on the reverse strand, and an exact palindrome, so that
            # reverse-complement vertices and edges are also observed directly.
            isodd(read_index) && (fragment = BioSequences.reverse_complement(fragment))
            sequence = string(fragment)
            read_index == 7 && (sequence = "ACGTACGTTAACGTACGT")
            quality = String(Char.(rand(rng, 35:70, length(sequence))))
            push!(records, FASTX.FASTQ.Record("read_$(read_index)", sequence, quality))
        end
        singlestrand = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand(
            records, k; count_canonical = true)
        input_layout = qualmer_evidence_layout(singlestrand)
        copied = Mycelia.Rhizomorph.convert_to_doublestrand(singlestrand)
        # The copying conversion leaves its input unchanged.
        Test.@test qualmer_evidence_layout(singlestrand) == input_layout
        # A second, identically built input (not `deepcopy`, which rebuilds each
        # `Dict` by insertion and so changes table layouts).
        consumed_input = Mycelia.Rhizomorph.build_qualmer_graph_singlestrand(
            records, k; count_canonical = true)
        Test.@test qualmer_evidence_layout(consumed_input) == input_layout
        consumed = Mycelia.Rhizomorph._convert_to_doublestrand(
            consumed_input; consume_input = true)
        Test.@test qualmer_evidence_layout(consumed) == qualmer_evidence_layout(copied)
        Test.@test qualmer_evidence_layout(
            Mycelia.Rhizomorph.build_qualmer_graph_doublestrand(records, k)) ==
                   qualmer_evidence_layout(copied)
        Test.@test any(label -> label == BioSequences.reverse_complement(label),
            MetaGraphsNext.labels(copied)) == iseven(k)
    end
end
