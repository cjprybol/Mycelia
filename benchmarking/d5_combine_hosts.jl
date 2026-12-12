# D5 ONT adaptive-grid CROSS-HOST COMBINE (td-yddpr.5).
#
# The D5 Phase A grid runs on more than one host (Perlmutter, Lawrencium,
# Lovelace), each writing its own output root. Each host runs
#
#   julia --project=. benchmarking/d5_ont_adaptive_grid_run.jl --phase merge \
#       --allow-incomplete --output-dir <root>
#
# which writes, in that root, d5_cells.tsv (one row per registered cell; cells
# run on OTHER hosts appear as `absent`), d5_survival.tsv and
# merge_provenance.json. This tool unions those per-host tables into one grid:
#
#   julia --project=. benchmarking/d5_combine_hosts.jl --out <dir> \
#       <host_root_1> <host_root_2> ... [--allow-incomplete] [--toy]
#
# Writes into --out (each file atomically, with the run script's own helpers):
#   d5_cells.tsv, d5_survival.tsv, illumina_none_optimum.tsv,
#   replicate_evaluability.tsv   recomputed on the UNION by the run script's
#                                own functions, never re-implemented here
#   combine_provenance.json      inputs, counts, collisions, blocking / waived reasons
#
# Mirrors track_a_merge_hosts.jl: collision detection, never last-write-wins.
#
#   * Cells: for each registered cell id, the single non-absent row across hosts.
#     A cell with a non-absent row on two hosts is a COLLISION (overlapping
#     shards or a rerun): there is no defensible winner, so the cell is written
#     as `absent` and the combine is blocked. Never waivable.
#   * Survival: rows keyed by (read_set_id, k). A read set prepared on two hosts
#     must carry identical values; identical duplicates are fine, differing ones
#     are a collision. Never waivable.
#   * Code version: every host's merge_provenance.json and every measured row
#     must report ONE clean Mycelia SHA. Never waivable (a host merge can waive
#     mixed code with --allow-mixed-code; the combined grid cannot).
#   * Ids outside the registered grid are an error. Never waivable.
#   * Cells absent on every host are incomplete: waivable with --allow-incomplete.
#
# Exit codes: 0 ok; 3 blocked (the tables are still written, as run_merge does,
# but must not be used as the grid result); 1 bad arguments or unreadable input.

import CSV
import DataFrames
import Dates
import JSON

include(joinpath(@__DIR__, "d5_ont_adaptive_grid_run.jl"))

const COMBINE_USAGE = """
usage: julia --project=. benchmarking/d5_combine_hosts.jl --out <dir> \\
           <host_root> [<host_root> ...] [--allow-incomplete] [--toy]

  <host_root>          an output root on which `--phase merge` has run
                       (holds d5_cells.tsv, d5_survival.tsv, merge_provenance.json)
  --out <dir>          destination; must not be one of the host roots
  --allow-incomplete   publish (exit 0) even when registered cells are absent,
                       unreadable or retryable on every host
  --toy                the host roots hold the toy grid"""

# === Reading the per-host tables ===
#
# The run script writes TSVs with `missingstring = "NA"` (publish_tsv) and never
# reads them back, so this is the only reader. Types must come back as cell_row
# builds them, or the recomputed tables group wrongly: `policy_level` is "21" (a
# String) in a run_merge frame, but type inference would read an all-fixed
# host's column as Int and split each replicate group in two across hosts. So
# every column is read as a String EXCEPT the numeric ones below (inferred; a
# Float64 is written with its shortest round-tripping repr, so it reads back
# exactly) and `git_dirty` (Bool). A numeric column added to cell_row later and
# missing here reads as String: its text still round-trips, and any arithmetic
# on it fails loudly instead of silently.

const CELL_NUMERIC_COLUMNS = Set([
    "seed", "coverage", "identity_target", "k_requested", "tau", "tau_hat", "k_floor",
    "reassembly_k", "n_reads", "read_bases", "n_contigs", "contigs_ge_min",
    "quast_min_contig", "NGA50", "genome_fraction", "misassemblies",
    "duplication_ratio", "largest_contig", "N50", "total_length", "quast_contigs",
    "n_corrector_passes", "decode_fraction", "error_rate_estimate_diagnostic",
    "corrector_memory_limit_bytes", "wall_seconds", "peak_rss_bytes"])

"""Column types for reading d5_cells.tsv (see the note above); numeric columns are inferred."""
function cell_column_types()
    types = Dict{String, Type}()
    for c in D5OntAdaptiveGridDriver.cell_row_columns()
        c in CELL_NUMERIC_COLUMNS && continue
        types[c] = c == "git_dirty" ? Union{Missing, Bool} : Union{Missing, String}
    end
    return types
end

"""
    read_tsv_rows(path; types) -> (; columns, rows)

Read a TSV written by the run script's `publish_tsv`: `"NA"` is `missing`,
strings stay `String`, and an unparseable value for a declared type is an
error (`strict`), never a silent `missing`. Rows are `Dict{String, Any}` keyed
by column name, like the rows `run_merge` frames.
"""
function read_tsv_rows(path::AbstractString; types)
    isfile(path) || error("$(path) not found; run --phase merge on that host first")
    df = CSV.read(path, DataFrames.DataFrame; delim = '\t', missingstring = "NA",
        stringtype = String, pool = false, strict = true, validate = false, types)
    columns = names(df)
    rows = [Dict{String, Any}(c => row[c] for c in columns) for row in eachrow(df)]
    return (; columns, rows)
end

const PROVENANCE_REQUIRED_KEYS = ("mycelia_git_sha", "git_dirty", "host",
    "unreadable_checkpoints")

"""
    load_host(root) -> NamedTuple

One host's merge output: `merge_provenance.json`, `d5_cells.tsv` (whose columns
must equal `cell_row_columns()` exactly, so a table from other code is refused)
and `d5_survival.tsv` (read entirely as text: survival is only compared and
copied, never computed on, so text equality is the exact test).
"""
function load_host(root::AbstractString)
    isdir(root) || error("host root $(root) is not a directory")
    prov_path = joinpath(root, "merge_provenance.json")
    isfile(prov_path) ||
        error("$(prov_path) not found; run --phase merge on that host first")
    provenance = JSON.parsefile(prov_path)
    for key in PROVENANCE_REQUIRED_KEYS
        haskey(provenance, key) || error("$(prov_path) has no \"$(key)\"")
    end
    cells = read_tsv_rows(joinpath(root, "d5_cells.tsv"); types = cell_column_types())
    expected_columns = D5OntAdaptiveGridDriver.cell_row_columns()
    cells.columns == expected_columns ||
        error("$(joinpath(root, "d5_cells.tsv")) has columns $(cells.columns); this code's " *
              "cell_row has $(expected_columns). Re-run --phase merge on that host with " *
              "the grid's code.")
    survival = read_tsv_rows(joinpath(root, "d5_survival.tsv");
        types = Union{Missing, String})
    for key in ("read_set_id", "k")
        key in survival.columns ||
            error("$(joinpath(root, "d5_survival.tsv")) has no $(key) column")
    end
    label = "$(provenance["host"]) ($(root))"
    return (; root = String(root), label, provenance, cell_rows = cells.rows,
        survival_columns = survival.columns, survival_rows = survival.rows)
end

# === Union ===

row_dict(nt) = Dict{String, Any}(String(k) => v for (k, v) in pairs(nt))

"""A row backed by a readable checkpoint (not `absent`, not `unreadable`)."""
function is_measured(row)
    status = get(row, "status", missing)
    return !isequal(status, D5OntAdaptiveGridDriver.STATUS_ABSENT) &&
           !isequal(status, D5OntAdaptiveGridDriver.STATUS_UNREADABLE)
end

"""True when any host table holds a Phase B row (then Phase B cells are expected)."""
function has_phase_b(hosts)
    any(isequal(get(r, "phase", missing), "B")
    for h in hosts for r in h.cell_rows)
end

"""
    union_cells(hosts, expected) -> NamedTuple

One row per cell of `expected` (registered cells, in registry order): the single
non-absent row across hosts, else an `absent` row. A cell with a non-absent row
on more than one host is a collision and is written `absent` (no winner is
picked). Ids in a host table that are not in `expected` are returned as
`unknown_ids`; a cell id twice in ONE host table is malformed input (error).
"""
function union_cells(hosts, expected)
    expected_ids = [D5OntAdaptiveGridDriver.cell_id(c) for c in expected]
    registered = Set(expected_ids)
    found = Dict{String, Vector{Tuple{String, Dict{String, Any}}}}()
    unknown = Set{String}()
    for h in hosts
        seen = Set{String}()
        for row in h.cell_rows
            id = get(row, "cell_id", missing)
            id isa AbstractString || error("$(h.label): a d5_cells.tsv row has no cell_id")
            id in seen && error("$(h.label): cell $(id) appears twice in d5_cells.tsv")
            push!(seen, id)
            if !(id in registered)
                push!(unknown, id)
                continue
            end
            isequal(get(row, "status", missing), D5OntAdaptiveGridDriver.STATUS_ABSENT) &&
                continue
            push!(get!(found, id, Tuple{String, Dict{String, Any}}[]), (h.label, row))
        end
    end
    rows = Dict{String, Any}[]
    origin = Dict{String, String}()
    collisions = NamedTuple[]
    for (cell, id) in zip(expected, expected_ids)
        entries = get(found, id, Tuple{String, Dict{String, Any}}[])
        if length(entries) == 1
            push!(rows, entries[1][2])
            origin[id] = entries[1][1]
        else
            length(entries) > 1 &&
                push!(collisions, (; cell_id = id, hosts = [e[1] for e in entries]))
            push!(rows,
                row_dict(D5OntAdaptiveGridDriver.absent_row(cell;
                    phase = D5OntAdaptiveGridDriver.cell_phase(cell))))
        end
    end
    return (; rows, origin, collisions, unknown_ids = sort(collect(unknown)))
end

"""
    union_survival(hosts) -> NamedTuple

Survival rows keyed by (read_set_id, k), sorted by read set then rung. Every
host must have the same survival columns. A key on two hosts with any differing
value is a conflict (reported with the differing columns); identical duplicates
are counted and kept once. A key twice in ONE host table is an error.
"""
function union_survival(hosts)
    columns = hosts[1].survival_columns
    for h in hosts
        h.survival_columns == columns ||
            error("$(h.label): d5_survival.tsv columns $(h.survival_columns) differ from " *
                  "$(hosts[1].label)'s $(columns)")
    end
    chosen = Dict{Tuple{String, String}, Tuple{String, Dict{String, Any}}}()
    conflicts = NamedTuple[]
    n_duplicates = 0
    for h in hosts
        seen = Set{Tuple{String, String}}()
        for row in h.survival_rows
            rs, k = row["read_set_id"], row["k"]
            (rs isa AbstractString && k isa AbstractString) ||
                error("$(h.label): a d5_survival.tsv row has no read_set_id or k")
            key = (rs, k)
            key in seen && error("$(h.label): survival row $(rs) k=$(k) appears twice")
            push!(seen, key)
            if haskey(chosen, key)
                prior_label, prior = chosen[key]
                differing = [c for c in columns if !isequal(prior[c], row[c])]
                if isempty(differing)
                    n_duplicates += 1
                else
                    push!(conflicts,
                        (; read_set_id = rs, k, hosts = [prior_label, h.label],
                            columns = differing))
                end
            else
                chosen[key] = (h.label, row)
            end
        end
    end
    function rung(key)
        k = tryparse(Int, key[2])
        k === nothing &&
            error("survival row $(key[1]) has a non-integer k $(repr(key[2]))")
        return k
    end
    ordered = sort(collect(keys(chosen)); by = key -> (key[1], rung(key)))
    rows = [chosen[key][2] for key in ordered]
    return (; rows, columns, conflicts, n_duplicates)
end

# === Verdict ===

"""
    code_version_problems(hosts) -> NamedTuple

Code-version evidence the row-level `merge_problems` cannot see: the SHA and
clean state each host's merge recorded, and measured rows (collided ones
included) whose SHA differs from their own host's provenance.
"""
function code_version_problems(hosts)
    sha(h) = h.provenance["mycelia_git_sha"]
    provenance_shas = unique(string(sha(h)) for h in hosts)
    unclean_hosts = [h.label
                     for h in hosts
                     if h.provenance["git_dirty"] !== false ||
                        sha(h) in (nothing, "unknown")]
    off_provenance = String[]
    for h in hosts, r in h.cell_rows

        is_measured(r) || continue
        isequal(get(r, "mycelia_git_sha", missing), sha(h)) ||
            push!(off_provenance, "$(r["cell_id"]) on $(h.label)")
    end
    return (; provenance_shas, unclean_hosts, off_provenance)
end

preview(ids; n = 10) = join(first(ids, n), ", ") * (length(ids) > n ? ", ..." : "")

"""
    combine_verdict(p, extra; allow_incomplete) -> NamedTuple

The run script's `merge_verdict` with `allow_mixed_code = false` (a combined
grid is one code version, no flag), plus the combine's own blocking problems
`extra`, a vector of `(count, reason)`, none of them waivable.
"""
function combine_verdict(p, extra; allow_incomplete::Bool)
    v = merge_verdict(p; allow_incomplete, allow_mixed_code = false)
    blocking = v.blocking
    blocking_reasons = copy(v.blocking_reasons)
    for (n, reason) in extra
        n > 0 || continue
        blocking += n
        push!(blocking_reasons, reason)
    end
    return (; blocking, waived = v.waived, blocking_reasons,
        waived_reasons = v.waived_reasons)
end

"""
    combine_hosts(hosts; toy, allow_incomplete, expected) -> NamedTuple

Pure combine over `load_host` results. `expected` defaults to the run script's
`expected_cells(toy, has_b)` (Phase B only once a host table has a Phase B row);
tests pass a small registered subset. Returns the union frames, the recomputed
`illumina_optimum` / `replicate_evaluability` tables, and the verdict.
"""
function combine_hosts(hosts; toy::Bool = false, allow_incomplete::Bool = false,
        expected = nothing)
    isempty(hosts) && error("no host roots given")
    has_b = has_phase_b(hosts)
    expected = expected === nothing ? expected_cells(toy, has_b) : expected
    cells_union = union_cells(hosts, expected)
    survival_union = union_survival(hosts)
    cells = frame(cells_union.rows, D5OntAdaptiveGridDriver.cell_row_columns())
    survival = frame(survival_union.rows, survival_union.columns)

    n_unreadable_entries = length(unique(String(e)
    for h in hosts for e in h.provenance["unreadable_checkpoints"]))
    p = merge_problems(cells_union.rows; n_unreadable_entries)
    code = code_version_problems(hosts)
    collided = [c.cell_id for c in cells_union.collisions]
    conflict_sets = unique(c.read_set_id for c in survival_union.conflicts)
    extra = [
        (length(collided),
            "$(length(collided)) cell(s) have a non-absent row on more than one host " *
            "(written as absent; never waivable): $(preview(collided))"),
        (length(cells_union.unknown_ids),
            "$(length(cells_union.unknown_ids)) cell id(s) are not registered cells of " *
            "this grid (never waivable): $(preview(cells_union.unknown_ids))"),
        (max(0, length(code.provenance_shas) - 1),
            "hosts report different Mycelia SHAs in merge_provenance.json " *
            "$(code.provenance_shas); never waivable"),
        (length(code.unclean_hosts),
            "merge_provenance.json records an unclean or unknown Mycelia checkout on " *
            "$(code.unclean_hosts); never waivable"),
        (length(code.off_provenance),
            "$(length(code.off_provenance)) measured row(s) carry a Mycelia SHA other " *
            "than their host's merge_provenance.json (never waivable): " *
            "$(preview(code.off_provenance))"),
        (length(survival_union.conflicts),
            "$(length(survival_union.conflicts)) survival row(s) differ between hosts " *
            "for read set(s) $(preview(conflict_sets)) (never waivable)")]
    verdict = combine_verdict(p, extra; allow_incomplete)
    return (; cells, survival, illumina = illumina_optimum(cells),
        replicate = replicate_evaluability(cells), problems = p, verdict, code,
        has_b, n_expected = length(expected), origin = cells_union.origin,
        collisions = cells_union.collisions, unknown_ids = cells_union.unknown_ids,
        survival_conflicts = survival_union.conflicts,
        n_survival_duplicates = survival_union.n_duplicates)
end

# === Output ===

"""JSON-ready provenance for one combine (inputs, counts, collisions, verdict)."""
function combine_provenance(hosts, result; allow_incomplete::Bool, toy::Bool,
        invocation::AbstractString)
    git = git_provenance()
    p = result.problems
    v = result.verdict
    inputs = [Dict{String, Any}("root" => h.root, "host" => h.provenance["host"],
                  "mycelia_git_sha" => h.provenance["mycelia_git_sha"],
                  "git_dirty" => h.provenance["git_dirty"],
                  "merge_generated" => get(h.provenance, "generated", nothing),
                  "merge_overrides" => get(h.provenance, "overrides", nothing),
                  "unreadable_checkpoints" => h.provenance["unreadable_checkpoints"],
                  "n_cell_rows" => length(h.cell_rows),
                  "n_measured_rows" => count(is_measured, h.cell_rows),
                  "n_cells_contributed" => count(==(h.label), values(result.origin)),
                  "n_survival_rows" => length(h.survival_rows))
              for h in hosts]
    jsonable = D5OntAdaptiveGridDriver.jsonable
    return Dict{String, Any}("generated" => string(Dates.now()),
        "combiner_mycelia_git_sha" => git.sha,
        "combiner_git_dirty" => jsonable(git.dirty), "combiner_host" => gethostname(),
        "inputs" => inputs, "toy" => toy,
        "overrides" => Dict("allow_incomplete" => allow_incomplete),
        "n_rows" => DataFrames.nrow(result.cells), "n_expected" => result.n_expected,
        "phase_b_expected" => result.has_b,
        "n_absent" => p.n_absent, "n_unreadable" => p.n_unreadable,
        "n_retryable" => p.n_retry, "phase_b_tau_pairs" => p.tau_pairs,
        "row_mycelia_shas" => [jsonable(s) for s in p.shas],
        "provenance_mycelia_shas" => result.code.provenance_shas,
        "n_dirty_rows" => p.n_dirty_rows,
        "n_corrected_survival_failed" => p.n_corrected_survival_failed,
        "n_corrected_survival_unavailable" => p.n_corrected_survival_unavailable,
        "cell_collisions" => [Dict("cell_id" => c.cell_id, "hosts" => c.hosts)
                              for c in result.collisions],
        "unknown_cell_ids" => result.unknown_ids,
        "survival_conflicts" => [Dict("read_set_id" => c.read_set_id, "k" => c.k,
                                     "hosts" => c.hosts, "columns" => c.columns)
                                 for c in result.survival_conflicts],
        "n_survival_rows" => DataFrames.nrow(result.survival),
        "n_survival_identical_duplicates" => result.n_survival_duplicates,
        "blocking_problems" => v.blocking, "waived_problems" => v.waived,
        "blocking_reasons" => v.blocking_reasons, "waived_reasons" => v.waived_reasons,
        "invocation" => invocation)
end

"""Write the four tables and combine_provenance.json into `out`, each atomically."""
function write_combined(out::AbstractString, hosts, result; allow_incomplete::Bool,
        toy::Bool, invocation::AbstractString)
    mkpath(out)
    publish_tsv(joinpath(out, "d5_cells.tsv"), result.cells)
    publish_tsv(joinpath(out, "d5_survival.tsv"), result.survival)
    publish_tsv(joinpath(out, "illumina_none_optimum.tsv"), result.illumina)
    publish_tsv(joinpath(out, "replicate_evaluability.tsv"), result.replicate)
    D5OntAdaptiveGridDriver.save_json_atomically(joinpath(out, "combine_provenance.json"),
        combine_provenance(hosts, result; allow_incomplete, toy, invocation))
    return out
end

# === CLI ===

"""Resolve a path through symlinks when it exists, so two spellings compare equal."""
resolved(path) = ispath(path) ? realpath(path) : normpath(abspath(path))

"""
    parse_combine_cli(args) -> (; out, roots, allow_incomplete, toy)

Throws `ArgumentError` on bad arguments: no --out, --out given twice or empty,
an unknown flag, no host root, a root that is not a directory, a root given
twice, or --out equal to a host root (it would overwrite that host's tables).
"""
function parse_combine_cli(args::AbstractVector{<:AbstractString})
    out = nothing
    roots = String[]
    allow_incomplete = false
    toy = false
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--out"
            out === nothing || throw(ArgumentError("--out given more than once"))
            i < length(args) || throw(ArgumentError("--out requires a value"))
            out = args[i + 1]
            isempty(strip(out)) && throw(ArgumentError("--out must be a non-empty path"))
            i += 2
            continue
        elseif a == "--allow-incomplete"
            allow_incomplete = true
        elseif a == "--toy"
            toy = true
        elseif startswith(a, "--")
            throw(ArgumentError("unknown argument $(repr(a))"))
        else
            push!(roots, a)
        end
        i += 1
    end
    out === nothing && throw(ArgumentError("--out is required"))
    isempty(roots) && throw(ArgumentError("at least one host root is required"))
    for r in roots
        isdir(r) || throw(ArgumentError("host root $(repr(r)) is not a directory"))
    end
    resolved_roots = resolved.(roots)
    allunique(resolved_roots) ||
        throw(ArgumentError("a host root is given more than once: $(roots)"))
    resolved(out) in resolved_roots &&
        throw(ArgumentError("--out $(repr(out)) is a host root; it would overwrite " *
                            "that host's tables"))
    return (; out = resolved(out), roots = resolved_roots, allow_incomplete, toy)
end

"""
    main(args; expected) -> Int

0 ok; 3 blocked (tables written); 1 bad arguments. Unreadable or malformed
input throws (Julia then exits 1). `expected` is passed to `combine_hosts`
(tests only).
"""
function main(args::AbstractVector{<:AbstractString} = ARGS; expected = nothing)
    cli = try
        parse_combine_cli(args)
    catch e
        e isa ArgumentError || rethrow()
        println(stderr, "ERROR: ", e.msg)
        println(stderr, COMBINE_USAGE)
        return 1
    end
    println("=== D5 cross-host combine$(cli.toy ? " (toy)" : "")  $(Dates.now()) ===")
    hosts = [load_host(r) for r in cli.roots]
    for h in hosts
        println("  $(h.label): $(count(is_measured, h.cell_rows)) measured row(s), " *
                "$(length(h.survival_rows)) survival row(s), Mycelia " *
                "$(h.provenance["mycelia_git_sha"])")
    end
    result = combine_hosts(hosts; cli.toy, cli.allow_incomplete, expected)
    invocation = "julia --project=. benchmarking/d5_combine_hosts.jl " * join(args, " ")
    write_combined(cli.out, hosts, result; cli.allow_incomplete, cli.toy, invocation)
    v = result.verdict
    n_ok = count(isequal(D5OntAdaptiveGridDriver.STATUS_OK), result.cells.status)
    println("combined $(DataFrames.nrow(result.cells)) rows ($(n_ok) ok, " *
            "$(result.problems.n_absent) absent) and " *
            "$(DataFrames.nrow(result.survival)) survival rows into $(cli.out)")
    v.waived > 0 &&
        @warn "combine WAIVED $(v.waived) problem(s) by flag; the tables are not a " *
              "complete grid" waived = v.waived_reasons
    if v.blocking > 0
        @error "combine found $(v.blocking) blocking problem(s); the tables are written " *
               "but must not be used as the grid result" blocking = v.blocking_reasons
        return 3
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
