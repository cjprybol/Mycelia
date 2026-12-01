# From the Mycelia base directory, run the tests with:
#
# ```bash
# julia --project=. -e 'include("test/4_assembly/t4_ksweep_size_ratio_test.jl")'
# ```
#
# td-ouix: both k-sweep harnesses (t4_ksweep.jl, real_genome_benchmark.jl) name
# the size column size_ratio and pick the most contiguous k by n50/n_contigs,
# through shared helpers in benchmarking/ksweep_selection.jl. The helpers are
# called directly here; the harnesses download genomes at load time, so their
# call sites are checked by reading the source.

import Test
import DataFrames

include(joinpath(@__DIR__, "..", "..", "benchmarking", "ksweep_selection.jl"))

const KSWEEP_REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const KSWEEP_HARNESSES = [
    joinpath(KSWEEP_REPO_ROOT, "benchmarking", "t4_ksweep.jl"),
    joinpath(KSWEEP_REPO_ROOT, "benchmarking", "real_genome_benchmark.jl")
]
const KSWEEP_CAVEAT = joinpath(KSWEEP_REPO_ROOT, "benchmarking", "results",
    "size_ratio_caveat_real_genome_benchmark.md")

Test.@testset "k-sweep size_ratio and most contiguous k (td-ouix)" begin
    Test.@testset "assembly_size_ratio" begin
        Test.@test assembly_size_ratio(718, 359) == 200.0
        Test.@test assembly_size_ratio(97_004, 48_502) == 200.0
        Test.@test assembly_size_ratio(5_000, 48_502) == 10.3
        Test.@test assembly_size_ratio(100, 0) == 0.0
        Test.@test assembly_size_ratio(100, -5) == 0.0
    end

    Test.@testset "most_contiguous_score" begin
        Test.@test most_contiguous_score(48_502, 2) == 24_251.0
        Test.@test most_contiguous_score(61, 2_670) ≈ 61 / 2_670
        Test.@test most_contiguous_score(500, 0) == 0.0
        Test.@test most_contiguous_score(500, -1) == 0.0
    end

    Test.@testset "most_contiguous_k_row picks contiguity, not size ratio" begin
        # Lambda-like sweep from the committed tables: k = 11 has the largest
        # size ratio and is the most fragmented, which the old
        # argmax(genome_fraction) picked.
        sweep = DataFrames.DataFrame(
            k = [11, 15, 21, 25],
            n_contigs = [2_670, 21, 2, 2],
            n50 = [61, 9_346, 48_502, 48_502],
            size_ratio = [250.0, 200.5, 200.0, 200.0])
        best = most_contiguous_k_row(sweep)
        Test.@test best.k == 21  # tie between 21 and 25 goes to the first
        Test.@test argmax(sweep.size_ratio) == 1  # the old rule would pick k = 11

        # Every row failed metrics (n50 = 0, n_contigs = 0): first row, score 0.
        failed = DataFrames.DataFrame(k = [11, 21], n_contigs = [0, 0], n50 = [0, 0])
        Test.@test most_contiguous_k_row(failed).k == 11

        Test.@test_throws ArgumentError most_contiguous_k_row(
            DataFrames.DataFrame(k = Int[], n_contigs = Int[], n50 = Int[]))
    end

    Test.@testset "both harnesses use the shared helpers" begin
        for path in KSWEEP_HARNESSES
            src = read(path, String)
            name = basename(path)
            # Anchored at line start, so a commented-out line does not match.
            Test.@test occursin(
                r"^\s*include\(joinpath\(@__DIR__, \"ksweep_selection\.jl\"\)\)"m, src)
            Test.@test occursin(r"^\s*best = most_contiguous_k_row\(subset\)"m, src)
            Test.@test occursin(r"^\s*assembly_results\[!, :size_ratio\]"m, src)
            Test.@test !occursin(r"argmax\(subset\.genome_fraction\)", src)
            Test.@test !occursin(r"assembly_results\[!, :genome_fraction\]", src)
            Test.@test !occursin("by genome fraction", src)
            # Neither harness keeps its own copy of the helpers.
            Test.@test !occursin("function most_contiguous_k_row", src)
        end
    end

    Test.@testset "committed evidence CSVs carry a caveat" begin
        Test.@test isfile(KSWEEP_CAVEAT)
        text = isfile(KSWEEP_CAVEAT) ? read(KSWEEP_CAVEAT, String) : ""
        Test.@test occursin("size ratio", text)
        Test.@test occursin("total_length / ref_size", text)
        Test.@test occursin("324.4%", text)
        Test.@test occursin("most contiguous", text)
        # The caveat must not match the CSV glob that readers use.
        Test.@test !startswith(basename(KSWEEP_CAVEAT), "real_genome_benchmark_")
    end
end
