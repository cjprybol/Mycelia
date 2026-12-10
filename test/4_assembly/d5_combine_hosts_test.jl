# D5 cross-host combine (td-yddpr.5): union of per-host `--phase merge` outputs.
# Builds tiny synthetic host roots (d5_cells.tsv, d5_survival.tsv,
# merge_provenance.json) with the run script's own writers, over a handful of
# real registered cells passed in as the expected set. No simulator, assembler
# or QUAST runs.
#
# Run directly:
#   julia --project=. -e 'include("test/4_assembly/d5_combine_hosts_test.jl")'

module D5CombineHostsTest

import CSV
import DataFrames
import JSON
import Test

include(joinpath(@__DIR__, "..", "..", "benchmarking", "d5_combine_hosts.jl"))

function error_message(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return nothing
end

const SHA_A = "a"^40
const SHA_B = "b"^40

as_dict(nt) = Dict{String, Any}(String(k) => v for (k, v) in pairs(nt))

function host_context(; sha = SHA_A, dirty = false, host = "hostA")
    merge(D5OntAdaptiveGridDriver.EMPTY_CONTEXT,
        (; mycelia_git_sha = sha, git_dirty = dirty, host))
end

"""A clean Phase A row; `nga50 = missing` gives a censored (NA) metric."""
function measured_row(cell; nga50 = 1000.0, kwargs...)
    metrics = nga50 === missing ? D5OntAdaptiveGridDriver.empty_metrics() :
              merge(D5OntAdaptiveGridDriver.empty_metrics(),
        (; NGA50 = nga50, genome_fraction = 95.0))
    nga50_status = nga50 === missing ? "no_contigs_ge_min" : "measured"
    return as_dict(D5OntAdaptiveGridDriver.cell_row(cell, host_context(; kwargs...);
        phase = :A, status = "ok", metrics, nga50_status))
end

"""Survival inputs for one read set, as Phase A writes them (raw reads, two rungs)."""
function write_read_set!(root, rs; S = 0.9)
    rs_dir = joinpath(root, "readsets", D5OntAdaptiveGridDriver.read_set_id(rs))
    D5OntAdaptiveGridDriver.save_json_atomically(joinpath(rs_dir, "readset.json"),
        Dict("technology" => String(rs.technology), "identity_target" => rs.identity,
            "identity_measured_mean" => nothing, "coverage" => rs.coverage,
            "organism" => String(rs.organism), "seed" => rs.seed,
            "error_rate_estimate_diagnostic" => 0.0125))
    rungs = [Dict("k" => k, "S" => S, "n_ref_positions" => 1000,
                 "n_ref_positions_observed" => 900, "n_distinct_read_kmers" => 1500,
                 "S_hat" => nothing, "s_hat_v" => nothing, "s_hat_m" => nothing,
                 "s_hat_status" => "undefined") for k in (17, 21)]
    D5OntAdaptiveGridDriver.save_json_atomically(joinpath(rs_dir, "survival.json"),
        Dict("rungs" => rungs))
end

"""
A host root as `--phase merge` leaves it: every expected cell once (`absent`
unless in `measured`), plus any `measured` rows for unregistered ids.
"""
function write_host!(root, expected, measured; sha = SHA_A, dirty = false,
        host = "hostA", read_sets = [])
    by_id = Dict(r["cell_id"] => r for r in measured)
    rows = Dict{String, Any}[]
    for c in expected
        id = D5OntAdaptiveGridDriver.cell_id(c)
        push!(rows,
            haskey(by_id, id) ? pop!(by_id, id) :
            as_dict(D5OntAdaptiveGridDriver.absent_row(c; phase = :A)))
    end
    append!(rows, values(by_id))
    publish_tsv(joinpath(root, "d5_cells.tsv"),
        frame(rows, D5OntAdaptiveGridDriver.cell_row_columns()))
    for (rs, S) in read_sets
        write_read_set!(root, rs; S)
    end
    publish_tsv(joinpath(root, "d5_survival.tsv"), survival_table(root))
    D5OntAdaptiveGridDriver.save_json_atomically(joinpath(root, "merge_provenance.json"),
        Dict("mycelia_git_sha" => sha, "git_dirty" => dirty, "host" => host,
            "unreadable_checkpoints" => String[], "generated" => "2026-12-10T00:00:00"))
    return root
end

"""Header plus SORTED body lines: table equality independent of groupby order."""
function sorted_lines(path)
    lines = readlines(path)
    return (first(lines), sort(lines[2:end]))
end

function read_back(path)
    CSV.read(path, DataFrames.DataFrame; delim = '\t', missingstring = "NA",
        stringtype = String)
end

Test.@testset "D5 cross-host combine" begin
    phase_a = D5OntAdaptiveGridDriver.phase_a_cells()
    calib = filter(
        c -> c.technology === :illumina && c.corrector === :none &&
             c.organism === :Lambda && c.coverage == 30, phase_a)
    k21 = filter(c -> c.k_policy == 21, calib)
    k31 = filter(c -> c.k_policy == 31, calib)
    onts = first(filter(c -> c.technology === :ont && c.corrector === :none, phase_a), 2)
    Test.@test length(k21) == 3 && length(k31) == 3
    expected = vcat(k21, k31, onts)
    # k21 and k31 cells of one seed draw from the same read set.
    shared_rs = D5OntAdaptiveGridDriver.read_set_of(k21[1])
    other_rs = D5OntAdaptiveGridDriver.read_set_of(k21[2])
    Test.@test shared_rs == D5OntAdaptiveGridDriver.read_set_of(k31[1])

    rows_a() = [measured_row(c; nga50 = 9000.0 + i) for (i, c) in enumerate(k21)]
    function rows_b(; kwargs...)
        vcat([measured_row(k31[1]; nga50 = missing, kwargs...)],
            [measured_row(c; nga50 = 8000.0 + i, kwargs...)
             for (i, c) in enumerate(k31[2:end])],
            [measured_row(c; kwargs...) for c in onts])
    end
    function two_hosts(dir; a = rows_a(), b = rows_b(), b_kwargs = (;),
            a_sets = [(shared_rs, 0.9), (other_rs, 0.8)], b_sets = [(shared_rs, 0.9)])
        ra = write_host!(mkpath(joinpath(dir, "hostA")), expected, a;
            read_sets = a_sets)
        rb = write_host!(mkpath(joinpath(dir, "hostB")), expected, b; host = "hostB",
            read_sets = b_sets, b_kwargs...)
        return ra, rb
    end
    # `stub`, not `expected`: a keyword default naming itself is an UndefVarError.
    function run_combine(dir, roots...; flags = String[], stub = expected)
        args = vcat(["--out", joinpath(dir, "out")], collect(roots), flags)
        return main(args; expected = stub)
    end
    provenance(dir) = JSON.parsefile(joinpath(dir, "out", "combine_provenance.json"))

    Test.@testset "disjoint union: one row per cell, recomputed tables match" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir)
            Test.@test run_combine(dir, ra, rb) == 0
            out = joinpath(dir, "out")
            cells = read_back(joinpath(out, "d5_cells.tsv"))
            Test.@test DataFrames.nrow(cells) == length(expected)
            Test.@test sort(cells.cell_id) ==
                       sort(D5OntAdaptiveGridDriver.cell_id.(expected))
            Test.@test all(==("ok"), cells.status)
            # A censored metric stays NA through both TSV round trips.
            censored = cells[cells.cell_id .== D5OntAdaptiveGridDriver.cell_id(k31[1]), :]
            Test.@test ismissing(censored.NGA50[1])
            # Survival: the read set on both hosts is identical, so it appears once.
            survival = read_back(joinpath(out, "d5_survival.tsv"))
            Test.@test DataFrames.nrow(survival) == 4
            Test.@test count(==(D5OntAdaptiveGridDriver.read_set_id(shared_rs)),
                survival.read_set_id) == 2
            prov = provenance(dir)
            Test.@test prov["blocking_problems"] == 0 && isempty(prov["blocking_reasons"])
            Test.@test prov["n_survival_identical_duplicates"] == 2
            Test.@test [i["n_cells_contributed"] for i in prov["inputs"]] == [3, 5]
            Test.@test prov["provenance_mycelia_shas"] == [SHA_A]

            # The run script's own functions on the in-memory union, written by its
            # own writer, give the same tables the combine recomputed.
            union_rows = vcat(rows_a(), rows_b())
            by_id = Dict(r["cell_id"] => r for r in union_rows)
            ordered = [by_id[D5OntAdaptiveGridDriver.cell_id(c)] for c in expected]
            reference = frame(ordered, D5OntAdaptiveGridDriver.cell_row_columns())
            ref_dir = mkpath(joinpath(dir, "reference"))
            publish_tsv(joinpath(ref_dir, "illumina_none_optimum.tsv"),
                illumina_optimum(reference))
            publish_tsv(joinpath(ref_dir, "replicate_evaluability.tsv"),
                replicate_evaluability(reference))
            for name in ("illumina_none_optimum.tsv", "replicate_evaluability.tsv")
                Test.@test sorted_lines(joinpath(out, name)) ==
                           sorted_lines(joinpath(ref_dir, name))
            end
            optimum = read_back(joinpath(out, "illumina_none_optimum.tsv"))
            per_cov = optimum[optimum.scope .== "per_coverage", :]
            # k31 lost a seed to censoring, so only k21 can be the optimum.
            Test.@test per_cov[per_cov.is_optimum, :].k == [21]
        end
    end

    Test.@testset "collision: a cell measured on two hosts blocks, never waivable" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; b = vcat(rows_b(), [measured_row(k21[1])]))
            Test.@test run_combine(dir, ra, rb) == 3
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 3
            prov = provenance(dir)
            id = D5OntAdaptiveGridDriver.cell_id(k21[1])
            Test.@test any(r -> occursin("more than one host", r) && occursin(id, r),
                prov["blocking_reasons"])
            Test.@test prov["cell_collisions"][1]["cell_id"] == id
            # No winner: the collided cell is written as absent, exactly once.
            cells = read_back(joinpath(dir, "out", "d5_cells.tsv"))
            Test.@test cells[cells.cell_id .== id, :status] == ["absent"]
        end
    end

    Test.@testset "code version: SHA mismatch and unclean rows block" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; b = rows_b(; sha = SHA_B), b_kwargs = (; sha = SHA_B))
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 3
            reasons = provenance(dir)["blocking_reasons"]
            Test.@test any(r -> occursin("different Mycelia SHAs", r), reasons)
            Test.@test any(r -> occursin("mixed code versions", r), reasons)
        end
        mktempdir() do dir
            # Rows disagree with their own host's provenance.
            ra, rb = two_hosts(dir; b = rows_b(; sha = SHA_B))
            Test.@test run_combine(dir, ra, rb) == 3
            Test.@test any(r -> occursin("other than their host's merge_provenance", r),
                provenance(dir)["blocking_reasons"])
        end
        mktempdir() do dir
            ra, rb = two_hosts(dir; b = rows_b(; dirty = true))
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 3
            Test.@test any(r -> occursin("unclean tree", r),
                provenance(dir)["blocking_reasons"])
        end
        mktempdir() do dir
            ra, rb = two_hosts(dir; b_kwargs = (; dirty = true))
            Test.@test run_combine(dir, ra, rb) == 3
            Test.@test any(r -> occursin("unclean or unknown Mycelia checkout", r),
                provenance(dir)["blocking_reasons"])
        end
    end

    Test.@testset "absent on every host: incomplete, waivable" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; b = rows_b()[1:(end - 1)])
            Test.@test run_combine(dir, ra, rb) == 3
            prov = provenance(dir)
            Test.@test prov["n_absent"] == 1
            Test.@test any(r -> occursin("1 incomplete cell(s) (1 absent", r),
                prov["blocking_reasons"])
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 0
            prov = provenance(dir)
            Test.@test prov["blocking_problems"] == 0 && prov["waived_problems"] == 1
            Test.@test length(prov["waived_reasons"]) == 1
            cells = read_back(joinpath(dir, "out", "d5_cells.tsv"))
            missing_id = D5OntAdaptiveGridDriver.cell_id(onts[end])
            Test.@test cells[cells.cell_id .== missing_id, :status] == ["absent"]
        end
    end

    Test.@testset "survival: differing values for one read set block" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; b_sets = [(shared_rs, 0.85)])
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 3
            prov = provenance(dir)
            rs_id = D5OntAdaptiveGridDriver.read_set_id(shared_rs)
            Test.@test any(
                r -> occursin("survival row(s) differ", r) && occursin(rs_id, r),
                prov["blocking_reasons"])
            Test.@test all(c -> c["columns"] == ["S"], prov["survival_conflicts"])
        end
    end

    Test.@testset "unknown cell ids are an error, never waivable" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir)
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"],
                stub = expected[1:(end - 1)]) == 3
            Test.@test any(
                r -> occursin("not registered", r) &&
                     occursin(D5OntAdaptiveGridDriver.cell_id(onts[end]), r),
                provenance(dir)["blocking_reasons"])
        end
    end

    Test.@testset "bad arguments exit 1; malformed input throws" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir)
            Test.@test main(String[]) == 1
            Test.@test main([ra, rb]) == 1
            Test.@test main(["--out", joinpath(dir, "o"), ra, "--bogus"]) == 1
            Test.@test main(["--out", ra, ra, rb]) == 1
            Test.@test main(["--out", joinpath(dir, "o"), ra, ra]) == 1
            Test.@test main(["--out", joinpath(dir, "o"), joinpath(dir, "nope")]) == 1
            msg = error_message(() -> parse_combine_cli(["--out", ra, ra]))
            Test.@test msg !== nothing && occursin("is a host root", msg)
            rm(joinpath(rb, "merge_provenance.json"))
            msg = error_message(() -> run_combine(dir, ra, rb))
            Test.@test msg !== nothing && occursin("merge_provenance.json not found", msg)
        end
    end
end

end # module
