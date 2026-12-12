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
# The combiner's own checkout, as git_provenance() reports it (tests stub it).
const CLEAN_GIT = (; sha = SHA_A, dirty = false)

as_dict(nt) = Dict{String, Any}(String(k) => v for (k, v) in pairs(nt))

function host_context(; sha = SHA_A, dirty = false, host = "hostA")
    merge(D5OntAdaptiveGridDriver.EMPTY_CONTEXT,
        (; mycelia_git_sha = sha, git_dirty = dirty, host))
end

"""
A clean row (Phase A unless `phase`); `nga50 = missing` gives a censored (NA)
metric. `row_kwargs` go to `cell_row` (budget columns, tau, ...).
"""
function measured_row(cell; nga50 = 1000.0, phase = :A, row_kwargs = (;), kwargs...)
    metrics = nga50 === missing ? D5OntAdaptiveGridDriver.empty_metrics() :
              merge(D5OntAdaptiveGridDriver.empty_metrics(),
        (; NGA50 = nga50, genome_fraction = 95.0))
    nga50_status = nga50 === missing ? "no_contigs_ge_min" : "measured"
    return as_dict(D5OntAdaptiveGridDriver.cell_row(cell, host_context(; kwargs...);
        phase, status = "ok", metrics, nga50_status, row_kwargs...))
end

const BUDGET_ENV = (; corrector_memory_limit_bytes = 300_000_000_000,
    corrector_memory_limit_source = "env")

sets_of(cells) = unique(D5OntAdaptiveGridDriver.read_set_of.(cells))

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
        host = "hostA", read_sets = [], toy = false)
    D5OntAdaptiveGridDriver.save_json_atomically(joinpath(root, "run_manifest.json"),
        Dict("toy" => toy, "mycelia_git_sha" => sha))
    by_id = Dict(r["cell_id"] => r for r in measured)
    rows = Dict{String, Any}[]
    for c in expected
        id = D5OntAdaptiveGridDriver.cell_id(c)
        push!(rows,
            haskey(by_id, id) ? pop!(by_id, id) :
            as_dict(D5OntAdaptiveGridDriver.absent_row(c;
                phase = D5OntAdaptiveGridDriver.cell_phase(c))))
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

"""
The run script's own `replicate_evaluability` (and `illumina_optimum`) on the
in-memory rows, written by its own writer, must equal the combine's output:
in-memory `policy_level` is a String, so a loaded column read as Int would split
replicate groups and show up here.
"""
function same_tables_as_reference(dir, ordered_rows;
        names = ("illumina_none_optimum.tsv", "replicate_evaluability.tsv"))
    reference = frame(ordered_rows, D5OntAdaptiveGridDriver.cell_row_columns())
    ref_dir = mkpath(joinpath(dir, "reference"))
    publish_tsv(joinpath(ref_dir, "illumina_none_optimum.tsv"), illumina_optimum(reference))
    publish_tsv(joinpath(ref_dir, "replicate_evaluability.tsv"),
        replicate_evaluability(reference))
    return all(sorted_lines(joinpath(dir, "out", n)) == sorted_lines(joinpath(ref_dir, n))
    for n in names)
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
    # Host A holds survival for every read set of the expected cells.
    all_sets(cells = expected) = [(rs, 0.9) for rs in sets_of(cells)]
    function two_hosts(dir; a = rows_a(), b = rows_b(), b_kwargs = (;),
            a_sets = all_sets(), b_sets = [(shared_rs, 0.9)], cells = expected)
        ra = write_host!(mkpath(joinpath(dir, "hostA")), cells, a;
            read_sets = a_sets)
        rb = write_host!(mkpath(joinpath(dir, "hostB")), cells, b; host = "hostB",
            read_sets = b_sets, b_kwargs...)
        return ra, rb
    end
    # `stub`, not `expected`: a keyword default naming itself is an UndefVarError.
    function run_combine(dir, roots...; flags = String[], stub = expected,
            git = CLEAN_GIT)
        args = vcat(["--out", joinpath(dir, "out")], collect(roots), flags)
        return main(args; expected = stub, combiner_git = git)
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
            Test.@test DataFrames.nrow(survival) == 2 * length(sets_of(expected))
            Test.@test count(==(D5OntAdaptiveGridDriver.read_set_id(shared_rs)),
                survival.read_set_id) == 2
            prov = provenance(dir)
            Test.@test prov["blocking_problems"] == 0 && isempty(prov["blocking_reasons"])
            Test.@test prov["n_survival_identical_duplicates"] == 2
            Test.@test [i["n_cells_contributed"] for i in prov["inputs"]] == [3, 5]
            Test.@test prov["provenance_mycelia_shas"] == [SHA_A]
            Test.@test prov["combiner_matches_grid_sha"] == true

            # The run script's own functions on the in-memory union, written by its
            # own writer, give the same tables the combine recomputed.
            union_rows = vcat(rows_a(), rows_b())
            by_id = Dict(r["cell_id"] => r for r in union_rows)
            ordered = [by_id[D5OntAdaptiveGridDriver.cell_id(c)] for c in expected]
            Test.@test same_tables_as_reference(dir, ordered)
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
            # The absent row is built in memory (policy_level a String) and shares a
            # replicate group with loaded rows: the typed read keeps them together.
            by_id = Dict(r["cell_id"] => r for r in vcat(rows_a(), rows_b()[1:(end - 1)]))
            ordered = [get(by_id, D5OntAdaptiveGridDriver.cell_id(c),
                           as_dict(D5OntAdaptiveGridDriver.absent_row(c; phase = :A)))
                       for c in expected]
            Test.@test same_tables_as_reference(dir, ordered)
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
            # One conflict per rung, each naming both hosts and only S.
            Test.@test length(prov["survival_conflicts"]) == 2
            Test.@test all(c -> c["columns"] == ["S"] && length(c["hosts"]) == 2,
                prov["survival_conflicts"])
            Test.@test prov["n_survival_identical_duplicates"] == 0
            # No host wins: the conflicting rows are dropped from the table.
            survival = read_back(joinpath(dir, "out", "d5_survival.tsv"))
            Test.@test !(rs_id in survival.read_set_id)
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
            # The same root spelled another way is still refused.
            alias = joinpath(dir, "alias")
            symlink(ra, alias)
            for spelling in (alias, joinpath(ra, "."))
                msg = error_message(() -> parse_combine_cli(["--out", spelling, ra]))
                Test.@test msg !== nothing && occursin("is a host root", msg)
            end
            msg = error_message(() -> parse_combine_cli(["--out", "--toy", ra]))
            Test.@test msg !== nothing && occursin("needs a path", msg)
            msg = error_message(() -> parse_combine_cli(["--out", joinpath(dir, "o"),
                "--cell-tasks-only", ra]))
            Test.@test msg !== nothing && occursin("every root is --cell-tasks-only", msg)
            rm(joinpath(rb, "merge_provenance.json"))
            msg = error_message(() -> run_combine(dir, ra, rb))
            Test.@test msg !== nothing && occursin("merge_provenance.json not found", msg)
        end
    end

    # :iterative cells that run alone (cell tasks), same read sets as `calib`.
    iters = filter(
        c -> c.technology === :illumina && c.corrector === :iterative &&
             c.organism === :Lambda && c.coverage == 30 && c.k_policy == 21, phase_a)
    Test.@test length(iters) == 3 && all(D5OntAdaptiveGridDriver.runs_alone, iters)
    expected_ct = vcat(expected, iters)
    iter_rows(; source = "env") = [measured_row(c; nga50 = 7000.0 + i,
                                       row_kwargs = merge(BUDGET_ENV,
                                           (; corrector_memory_limit_source = source)))
                                   for (i, c) in enumerate(iters)]

    Test.@testset "--cell-tasks-only: only cells run alone, its duplicates ignored" begin
        mktempdir() do dir
            # Host B prepared the shared read set itself (it must, to run cell tasks),
            # so it also holds k21 :none rows with other values and its own survival.
            # Host B also left an unreadable checkpoint (row and entry, as a real
            # merge writes both) for a cell host A owns.
            unreadable_k31 = as_dict(D5OntAdaptiveGridDriver.absent_row(k31[1]; phase = :A))
            unreadable_k31["status"] = D5OntAdaptiveGridDriver.STATUS_UNREADABLE
            ra, rb = two_hosts(dir; cells = expected_ct, a = vcat(rows_a(), rows_b()),
                b = vcat(iter_rows(), [measured_row(c; nga50 = 1.0) for c in k21],
                    [unreadable_k31]),
                a_sets = all_sets(expected_ct), b_sets = [(shared_rs, 0.9)])
            prov_b = JSON.parsefile(joinpath(rb, "merge_provenance.json"))
            prov_b["unreadable_checkpoints"] = [D5OntAdaptiveGridDriver.cell_id(k31[1])]
            D5OntAdaptiveGridDriver.save_json_atomically(
                joinpath(rb, "merge_provenance.json"), prov_b)
            Test.@test run_combine(dir, ra; flags = ["--cell-tasks-only", rb],
                stub = expected_ct) == 0
            prov = provenance(dir)
            Test.@test prov["blocking_problems"] == 0
            b_input = prov["inputs"][2]
            Test.@test b_input["cell_tasks_only"] == true
            Test.@test b_input["n_ignored_rows"] == 3
            Test.@test b_input["ignored_unreadable_checkpoints"] ==
                       [D5OntAdaptiveGridDriver.cell_id(k31[1])]
            Test.@test prov["n_unreadable"] == 0
            # Its survival matched the owner's: compared, counted, not a source.
            Test.@test b_input["n_survival_rows_without_owner"] == 0
            Test.@test prov["n_survival_identical_duplicates"] == 2
            Test.@test b_input["n_cells_contributed"] == 3
            Test.@test isempty(prov["cell_collisions"]) && isempty(prov["survival_conflicts"])
            cells = read_back(joinpath(dir, "out", "d5_cells.tsv"))
            k21_id = D5OntAdaptiveGridDriver.cell_id(k21[1])
            Test.@test cells[cells.cell_id .== k21_id, :NGA50] == [9001.0]
            ordered_ids = Dict(r["cell_id"] => r
            for r in vcat(rows_a(), rows_b(), iter_rows()))
            Test.@test same_tables_as_reference(dir,
                [ordered_ids[D5OntAdaptiveGridDriver.cell_id(c)] for c in expected_ct])
        end
        mktempdir() do dir
            # Different survival on the cell-task host: its reads differ from the
            # owner's, so its :iterative cells cannot be combined with them.
            ra, rb = two_hosts(dir; cells = expected_ct, a = vcat(rows_a(), rows_b()),
                b = iter_rows(), a_sets = all_sets(expected_ct),
                b_sets = [(shared_rs, 0.5), (other_rs, 0.9)])
            Test.@test run_combine(dir, ra; flags = ["--cell-tasks-only", rb],
                stub = expected_ct) == 3
            prov = provenance(dir)
            Test.@test any(r -> occursin("survival row(s) differ", r),
                prov["blocking_reasons"])
            Test.@test all(c -> length(c["hosts"]) == 2, prov["survival_conflicts"])
        end
        mktempdir() do dir
            # An unreadable checkpoint for a cell the cell-task host DOES own counts.
            lost = as_dict(D5OntAdaptiveGridDriver.absent_row(iters[3]; phase = :A))
            lost["status"] = D5OntAdaptiveGridDriver.STATUS_UNREADABLE
            ra, rb = two_hosts(dir; cells = expected_ct, a = vcat(rows_a(), rows_b()),
                b = vcat(iter_rows()[1:2], [lost]), a_sets = all_sets(expected_ct))
            prov_b = JSON.parsefile(joinpath(rb, "merge_provenance.json"))
            prov_b["unreadable_checkpoints"] = [D5OntAdaptiveGridDriver.cell_id(iters[3])]
            D5OntAdaptiveGridDriver.save_json_atomically(
                joinpath(rb, "merge_provenance.json"), prov_b)
            Test.@test run_combine(dir, ra; flags = ["--cell-tasks-only", rb],
                stub = expected_ct) == 3
            prov = provenance(dir)
            Test.@test prov["n_unreadable"] == 1
            Test.@test isempty(prov["inputs"][2]["ignored_unreadable_checkpoints"])
        end
        mktempdir() do dir
            # Survival only the cell-task host has is never a source.
            ra, rb = two_hosts(dir; cells = expected_ct, a = vcat(rows_a(), rows_b()),
                b = iter_rows(), a_sets = filter(s -> s[1] != shared_rs, all_sets(expected_ct)),
                b_sets = [(shared_rs, 0.9)])
            Test.@test run_combine(dir, ra; flags = ["--cell-tasks-only", rb],
                stub = expected_ct) == 3
            prov = provenance(dir)
            Test.@test prov["inputs"][2]["n_survival_rows_without_owner"] == 2
            Test.@test D5OntAdaptiveGridDriver.read_set_id(shared_rs) in
                       prov["survival_missing_read_sets"]
        end
        mktempdir() do dir
            # The same :iterative cell run on both hosts is still a collision.
            ra, rb = two_hosts(dir; cells = expected_ct,
                a = vcat(rows_a(), rows_b(), iter_rows()[1:1]), b = iter_rows(),
                a_sets = all_sets(expected_ct), b_sets = [(shared_rs, 0.9)])
            Test.@test run_combine(dir, ra; flags = ["--cell-tasks-only", rb],
                stub = expected_ct) == 3
            id = D5OntAdaptiveGridDriver.cell_id(iters[1])
            Test.@test any(r -> occursin("more than one host", r) && occursin(id, r),
                provenance(dir)["blocking_reasons"])
        end
    end

    Test.@testset "corrector budget: default-budget rows block unless waived" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; cells = expected_ct, a = rows_a(),
                b = vcat(rows_b(), iter_rows(; source = "explicit_default")),
                a_sets = all_sets(expected_ct))
            Test.@test run_combine(dir, ra, rb; stub = expected_ct) == 3
            prov = provenance(dir)
            Test.@test prov["n_default_budget"] == 3
            Test.@test any(r -> occursin("without a corrector memory budget", r),
                prov["blocking_reasons"])
            Test.@test run_combine(dir, ra, rb; stub = expected_ct,
                flags = ["--allow-default-budget"]) == 0
            prov = provenance(dir)
            Test.@test prov["overrides"]["allow_default_budget"] == true
            Test.@test prov["waived_problems"] == 3
        end
        mktempdir() do dir
            # Rows with a real budget pass without the flag.
            ra, rb = two_hosts(dir; cells = expected_ct, a = rows_a(),
                b = vcat(rows_b(), iter_rows()), a_sets = all_sets(expected_ct))
            Test.@test run_combine(dir, ra, rb; stub = expected_ct) == 0
            Test.@test provenance(dir)["n_default_budget"] == 0
        end
    end

    Test.@testset "Phase B rows: policy_level round trip and tau pairs" begin
        b_cells = first(filter(
                c -> c.technology === :illumina && c.corrector === :none &&
                     c.organism === :Lambda && c.coverage == 30,
                D5OntAdaptiveGridDriver.phase_b_cells()), 2)
        Test.@test length(b_cells) == 2
        expected_b = vcat(expected, b_cells)
        b_row(c; tau = 0.9) = measured_row(c; phase = :B,
            row_kwargs = (; tau, tau_hat = 0.8, k_selected = 21))
        mktempdir() do dir
            # Host A's policy_level is all digits; host B's includes "adaptive".
            ra, rb = two_hosts(dir; cells = expected_b, a = rows_a(),
                b = vcat(rows_b(), [b_row(c) for c in b_cells]),
                a_sets = all_sets(expected_b))
            Test.@test run_combine(dir, ra, rb; stub = expected_b) == 0
            by_id = Dict(r["cell_id"] => r
            for r in vcat(rows_a(), rows_b(), [b_row(c) for c in b_cells]))
            Test.@test same_tables_as_reference(dir,
                [by_id[D5OntAdaptiveGridDriver.cell_id(c)] for c in expected_b])
        end
        mktempdir() do dir
            ra, rb = two_hosts(dir; cells = expected_b,
                a = vcat(rows_a(), [b_row(b_cells[1]; tau = 0.7)]),
                b = vcat(rows_b(), [b_row(b_cells[2])]), a_sets = all_sets(expected_b))
            Test.@test run_combine(dir, ra, rb; stub = expected_b,
                flags = ["--allow-incomplete"]) == 3
            Test.@test any(r -> occursin("different (tau, tau_hat) pairs", r),
                provenance(dir)["blocking_reasons"])
        end
    end

    Test.@testset "survival: last-bit float differences are not conflicts" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; b_sets = [(shared_rs, nextfloat(0.9))])
            Test.@test run_combine(dir, ra, rb) == 0
            prov = provenance(dir)
            Test.@test isempty(prov["survival_conflicts"])
            Test.@test prov["n_survival_identical_duplicates"] == 2
        end
        Test.@test same_survival_value("0.9", "0.9000000000000001")
        Test.@test !same_survival_value("0.9", "0.85")
        Test.@test !same_survival_value("0.9", missing)
        Test.@test !same_survival_value("defined", "undefined")
    end

    Test.@testset "survival: three hosts, one differs" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir)
            rc = write_host!(mkpath(joinpath(dir, "hostC")), expected,
                Dict{String, Any}[]; host = "hostC", read_sets = [(shared_rs, 0.7)])
            Test.@test run_combine(dir, ra, rb, rc; flags = ["--allow-incomplete"]) == 3
            prov = provenance(dir)
            Test.@test length(prov["survival_conflicts"]) == 2
            # Every host holding the key is listed; the dropped key is no duplicate.
            Test.@test all(c -> length(c["hosts"]) == 3, prov["survival_conflicts"])
            Test.@test prov["n_survival_identical_duplicates"] == 0
        end
    end

    Test.@testset "survival completeness: missing waivable, unregistered never" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; a_sets = [(shared_rs, 0.9)])
            Test.@test run_combine(dir, ra, rb) == 3
            prov = provenance(dir)
            n_missing = length(sets_of(expected)) - 1
            Test.@test length(prov["survival_missing_read_sets"]) == n_missing
            Test.@test any(r -> occursin("have no survival rows on any host", r),
                prov["blocking_reasons"])
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 0
            Test.@test provenance(dir)["waived_problems"] == n_missing
        end
        mktempdir() do dir
            registered = sets_of(expected)
            extra = first(rs for rs in sets_of(phase_a) if !(rs in registered))
            ra, rb = two_hosts(dir; a_sets = vcat(all_sets(), [(extra, 0.9)]))
            Test.@test run_combine(dir, ra, rb; flags = ["--allow-incomplete"]) == 3
            Test.@test any(r -> occursin("not registered in this grid", r) &&
                                occursin(D5OntAdaptiveGridDriver.read_set_id(extra), r),
                provenance(dir)["blocking_reasons"])
        end
    end

    Test.@testset "input checks: mode, statuses, combiner checkout" begin
        mktempdir() do dir
            ra, rb = two_hosts(dir; b_kwargs = (; toy = true))
            msg = error_message(() -> run_combine(dir, ra, rb))
            Test.@test msg !== nothing && occursin("records a toy grid", msg)
        end
        mktempdir() do dir
            odd = measured_row(onts[1])
            odd["status"] = "weird"
            ra, rb = two_hosts(dir; b = vcat(rows_b()[1:(end - 1)], [odd]))
            msg = error_message(() -> run_combine(dir, ra, rb))
            Test.@test msg !== nothing && occursin("unknown status", msg) &&
                       occursin("weird", msg)
        end
        mktempdir() do dir
            ra, rb = two_hosts(dir)
            Test.@test run_combine(dir, ra, rb; git = (; sha = SHA_A, dirty = true)) == 3
            Test.@test any(r -> occursin("combiner's own Mycelia checkout", r),
                provenance(dir)["blocking_reasons"])
            Test.@test provenance(dir)["blocking_problems"] == 1
            Test.@test run_combine(dir, ra, rb; git = (; sha = SHA_B, dirty = false)) == 0
            Test.@test provenance(dir)["combiner_matches_grid_sha"] == false
        end
        # The failure injection relies on file permissions, which root ignores.
        ccall(:getuid, Cuint, ()) == 0 || mktempdir() do dir
            # A rerun that fails part-way leaves no earlier verdict next to new tables.
            ra, rb = two_hosts(dir)
            Test.@test run_combine(dir, ra, rb) == 0
            prov_path = joinpath(dir, "out", "combine_provenance.json")
            Test.@test isfile(prov_path)
            # Make the survival write fail: a file inside a read-only directory at
            # its path cannot be removed (mv's force) by a non-root user.
            rm(joinpath(dir, "out", "d5_survival.tsv"))
            locked = mkpath(joinpath(dir, "out", "d5_survival.tsv", "locked"))
            touch(joinpath(locked, "f"))
            chmod(locked, 0o555)
            try
                Test.@test error_message(() -> run_combine(dir, ra, rb)) !== nothing
                Test.@test !isfile(prov_path)
            finally
                chmod(locked, 0o755)
            end
        end
    end

    Test.@testset "every numeric column read back is a cell_row column" begin
        Test.@test issubset(CELL_NUMERIC_COLUMNS,
            Set(D5OntAdaptiveGridDriver.cell_row_columns()))
        Test.@test "corrector_memory_limit_bytes" in CELL_NUMERIC_COLUMNS
    end
end

end # module
