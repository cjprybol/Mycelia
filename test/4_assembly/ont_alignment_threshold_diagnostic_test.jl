# Contract tests for the ONT alignment-threshold diagnostic (td-4e19d.28).
#
# The defect these pin is a DATA-INTEGRITY one, not a crash. The script maps
# every QUAST failure to all-missing metrics, and an all-missing row is exactly
# what its own INTERPRETATION block reads as "genome fraction stays near zero
# even at 80%" — i.e. as evidence for an assembler defect, the most consequential
# hypothesis the sweep tests. A broken conda env would have supplied that
# evidence while looking entirely normal in the output table.
#
# Run:
#   julia --project=. test/4_assembly/ont_alignment_threshold_diagnostic_test.jl

# Wrapped in a module: runtests.jl includes every test file into one shared
# `Main`, and this script (via ont_k_sweep.jl) defines top-level consts that
# collide with the other benchmarking harnesses already included there.
module OntAlignmentThresholdDiagnosticTest

import Test
import JSON

include(joinpath(@__DIR__, "..", "..", "benchmarking",
    "ont_alignment_threshold_diagnostic.jl"))

Test.@testset "ONT alignment-threshold diagnostic helpers" begin
    Test.@testset "a QUAST failure is distinguishable from a no-alignment result" begin
        # Exit 0 with a report is the only unambiguous measurement. Everything
        # else has to be excluded before the table is read as evidence, because
        # all four cases produce the same all-missing metrics.
        Test.@test rescore_status_for(false, true) == "ok"
        Test.@test rescore_status_for(true, true) == "nonzero_with_report"
        Test.@test rescore_status_for(true, false) == "nonzero_no_report"
        Test.@test rescore_status_for(false, false) == "no_report"

        # Only the two report-bearing cases carry metrics at all, so only those
        # can be read as a statement about the assembly.
        Test.@test "ok" in INTERPRETABLE_RESCORE_STATUSES
        Test.@test "nonzero_with_report" in INTERPRETABLE_RESCORE_STATUSES
        Test.@test !("nonzero_no_report" in INTERPRETABLE_RESCORE_STATUSES)
        Test.@test !("no_report" in INTERPRETABLE_RESCORE_STATUSES)

        # Every status must be classifiable — a value outside the set below would
        # silently fall through the interpretation filter.
        all_statuses = [rescore_status_for(a, b)
                        for a in (true, false), b in (true, false)]
        Test.@test length(unique(all_statuses)) == 4
    end

    Test.@testset "candidate_cells skips an unreadable checkpoint" begin
        # A checkpoint truncated by a crash mid-write used to abort the whole
        # diagnostic from JSON.parsefile, rather than costing one cell.
        mktempdir() do dir
            cells = joinpath(dir, "cells")
            mkpath(cells)

            good_id = cell_id_for("Lambda", "ont", 21, 30, 42)
            good = cell_row("Lambda", "NC_001416", "ont", 21, 30, 42;
                n_reads = 10, asm = contig_stats(["A"^600], MIN_CONTIG),
                metrics = merge(empty_metrics(),
                    (; genome_fraction = 31.663, quast_contigs = 1.0)),
                nga50_status = "censored_partial_alignment",
                outcome = "degenerate", wall_seconds = 1.0, status = "ok")
            mkpath(joinpath(cells, good_id))
            save_cell_json(joinpath(cells, good_id, "cell_result.json"), good)

            bad_id = cell_id_for("Lambda", "ont", 31, 30, 42)
            mkpath(joinpath(cells, bad_id))
            write(joinpath(cells, bad_id, "cell_result.json"), "{ truncated")

            found = candidate_cells(dir)
            Test.@test length(found) == 1
            Test.@test found[1]["cell_id"] == good_id
            # Reclassification still happens on the surviving cell.
            Test.@test found[1]["nga50_status"] == "censored_partial_alignment"
        end
    end

    Test.@testset "write_threshold_table refuses to shrink the committed table" begin
        # td-4blm in its worse form. This script had no union at all — it wrote
        # only the rows the current invocation computed — and --output-dir
        # defaults to the git-tracked results directory. Its OWN documented
        # usage line, `--cells Lambda__ont__k31__30x__seed42`, would therefore
        # have replaced the committed 152-row table with 4 rows. Rescoring is
        # expensive enough that narrowing is the normal way to run it, so the
        # truncating shape was the common one, not the exotic one.
        #
        # Conditional, not past tense: git history shows both committed tables
        # only ever GREW (the diagnostic table 57 -> 153 lines, the sweep table
        # 97 -> 241). Nothing establishes the loss actually occurred.
        row(cell,
            k,
            seed,
            idy) = (
            cell_id = cell, organism = "Lambda", technology = "ont",
            k = k, coverage = 30, seed = seed, min_identity = idy,
            asm_contigs_ge_min = 1, asm_max_contig = 600,
            rescore_status = "ok", genome_fraction = 31.663,
            NGA50 = missing, NA50 = missing, largest_alignment = 400,
            unaligned_length = 200, misassemblies = 0)
        # 80.5 is in the real default ladder and is the float most likely to
        # expose a key-normalisation bug, so it stays in the fixture.
        idys = (95.0, 90.0, 85.0, 80.5)
        a = cell_id_for("Lambda", "ont", 31, 30, 42)
        b = cell_id_for("Lambda", "ont", 21, 30, 42)
        full = vcat([row(a, 31, 42, i) for i in idys],
            [row(b, 21, 42, i) for i in idys])
        table_of(dir) = joinpath(dir, "alignment_threshold_diagnostic.tsv")
        nrows(dir) = DataFrames.nrow(CSV.read(table_of(dir),
            DataFrames.DataFrame; delim = '\t', missingstring = "NA"))

        # Seed with a plain CSV.write, NOT through write_threshold_table. A
        # fixture built by the symbol under test cannot run against pre-change
        # code at all — it fails to resolve the name — so every assertion below
        # it would be an artifact of symbol resolution rather than a statement
        # about behaviour. The sweep testset was corrected for exactly this and
        # this file was missed.
        seed_table(dir) = CSV.write(table_of(dir), DataFrames.DataFrame(full);
            delim = '\t', missingstring = "NA")

        mktempdir() do dir
            seed_table(dir)
            Test.@test nrows(dir) == 8

            # The documented --cells example: one cell, four thresholds.
            #
            # sweep_dir is passed EXPLICITLY, pointing at an empty tree. The
            # default resolves to the real <repo>/benchmarking/results/
            # ont_k_sweep/cells, which is gitignored and machine-dependent —
            # absent here and on CI, but populated on a dev box that has run the
            # sweep, which would silently flip this case to the other remedy arm.
            # A test's arm should be chosen, not inherited from the machine.
            one_cell = filter(r -> r.cell_id == a, full)
            err = mktempdir() do bare
                try
                    write_threshold_table(dir, one_cell; sweep_dir = bare)
                    nothing
                catch e
                    e
                end
            end
            Test.@test err isa ShrinkRefusal
            Test.@test occursin("refusing to shrink", err.msg)
            Test.@test occursin("--allow-shrink", err.msg)
            # The committed table survives the attempt intact.
            Test.@test nrows(dir) == 8

            # write_threshold_table's OWN cells_dir routing, pinned.
            #
            # The delta made cells_dir a parameter and updated both diagnostic
            # call sites, but only preflight's was tested — deleting the kwarg
            # here alone left the suite green. The backstop is genuinely
            # reachable when preflight passed: preflight builds its prospective
            # keys from selected x identities, while this receives the rows QUAST
            # actually produced, so a cell that fails QUAST drops keys preflight
            # never saw. That is exactly the path where the wrong remedy reaches
            # the operator.
            mktempdir() do sweep
                cells = joinpath(sweep, "cells")
                mkpath(cells)
                for id in (a, b)
                    mkpath(joinpath(cells, id))
                    write(joinpath(cells, id, "cell_result.json"), "{}")
                end
                err_w = try
                    write_threshold_table(dir, one_cell; sweep_dir = sweep)
                    nothing
                catch e
                    e
                end
                Test.@test err_w isa ShrinkRefusal
                Test.@test occursin("is the wrong tool", err_w.msg)
                Test.@test occursin("always safe", err_w.msg)
                Test.@test !occursin("cells/ is absent", err_w.msg)
                Test.@test nrows(dir) == 8
            end

            # An empty run writes nothing at all rather than a headerless file
            # over a populated table.
            Test.@test write_threshold_table(dir, NamedTuple[]) === nothing
            Test.@test nrows(dir) == 8

            # Rewriting the same key set is not a shrink, so a legitimate
            # full re-run still lands.
            Test.@test write_threshold_table(dir, reverse(full)) !== nothing
            Test.@test nrows(dir) == 8
        end
    end

    Test.@testset "preflight refuses before any QUAST work is spent" begin
        # write_threshold_table is the backstop; this is the check that matters
        # operationally. The output key set is exactly selected x identities and
        # both are known before the rescoring loop, so an unpublishable run is
        # detectable up front. Without this the refusal lands AFTER every QUAST
        # invocation has completed — 152 of them for the committed cell set —
        # and the rows are then discarded in memory, with no per-cell
        # checkpoints to salvage the work.
        idys = (95.0, 90.0, 85.0, 80.5)
        a = cell_id_for("Lambda", "ont", 31, 30, 42)
        b = cell_id_for("Lambda", "ont", 21, 30, 42)
        committed = DataFrames.DataFrame(
            cell_id = [c for c in (a, b) for _ in idys],
            min_identity = [i for _ in (a, b) for i in idys],
            value = 1:8)
        cell_of(id) = Dict{String, Any}("cell_id" => id)

        mktempdir() do dir
            target = joinpath(dir, "alignment_threshold_diagnostic.tsv")
            CSV.write(target, committed; delim = '\t', missingstring = "NA")

            # The documented --cells invocation: one of the two cells.
            err = try
                preflight_threshold_table(dir, [cell_of(a)], idys)
                nothing
            catch e
                e
            end
            Test.@test err isa ShrinkRefusal
            Test.@test occursin("refusing to shrink", err.msg)

            # A narrowed --identities ladder is the other narrowing flag, and
            # reaches the same refusal by dropping half of every cell's rows.
            err2 = try
                preflight_threshold_table(dir, [cell_of(a), cell_of(b)],
                    (95.0, 90.0))
                nothing
            catch e
                e
            end
            Test.@test err2 isa ShrinkRefusal
            Test.@test occursin("refusing to shrink", err2.msg)

            # The full run passes preflight, so the check does not block the
            # invocation it is meant to permit.
            Test.@test preflight_threshold_table(
                dir, [cell_of(a), cell_of(b)], idys) === nothing

            # A duplicated threshold (--identities 95,95) is refused up front.
            # check_no_keys_lost ALONE cannot see this: the duplicate pairs
            # dedupe through a Set, so the shrink check passes and the run
            # burned every QUAST invocation before dying at the real write.
            err3 = try
                preflight_threshold_table(dir, [cell_of(a), cell_of(b)],
                    (95.0, 95.0, 90.0, 85.0))
                nothing
            catch e
                e
            end
            Test.@test err3 isa ErrorException
            Test.@test occursin("is not a key for this table", err3.msg)

            # The refusal must read the SWEEP's cells/, not OUT_DIR's.
            #
            # This script reads checkpoints from SWEEP_DIR and writes its table
            # to OUT_DIR, so deriving the checkpoint directory from the table's
            # own location named a directory that never exists — n_cells was
            # structurally 0 and the refusal always claimed cells/ was absent
            # and always offered --allow-shrink. That silently dropped the
            # "those cells were measured" caveat here, in the script where
            # --allow-shrink is most reachable (the file header advertises it)
            # and where a partial prune of the gitignored contigs/refs is how a
            # run gets narrowed in the first place.
            mktempdir() do sweep
                cells = joinpath(sweep, "cells")
                mkpath(cells)
                for id in (a, b)
                    mkpath(joinpath(cells, id))
                    write(joinpath(cells, id, "cell_result.json"), "{}")
                end
                err5 = try
                    preflight_threshold_table(dir, [cell_of(a)], idys;
                        sweep_dir = sweep)
                    nothing
                catch e
                    e
                end
                Test.@test err5 isa ShrinkRefusal
                # The populated-cells/ branch: --allow-shrink is the WRONG tool.
                Test.@test occursin("checkpoint(s)", err5.msg)
                Test.@test occursin("is the wrong tool", err5.msg)
                Test.@test occursin("always safe", err5.msg)
                Test.@test !occursin("cells/ is absent", err5.msg)

                # And with the sweep tree empty, the fresh-clone branch returns.
                mktempdir() do bare
                    err6 = try
                        preflight_threshold_table(dir, [cell_of(a)], idys;
                            sweep_dir = bare)
                        nothing
                    catch e
                        e
                    end
                    Test.@test err6 isa ShrinkRefusal
                    Test.@test occursin("cells/ is absent", err6.msg)
                    # Symmetric with err5's pair, so neither arm can drift into
                    # the other's text unnoticed.
                    Test.@test !occursin("is the wrong tool", err6.msg)
                    # The scratch-dir escape is correct in BOTH arms, so
                    # it must appear in both. Putting a universally-
                    # applicable remedy inside the conditional is what
                    # made two successive arm-selection bugs possible.
                    Test.@test occursin("always safe", err6.msg)
                end
            end

            # No table yet => nothing to SHRINK => never refuse on that ground.
            mktempdir() do fresh
                Test.@test preflight_threshold_table(
                    fresh, [cell_of(a)], idys) === nothing
                # ...but key validity is unconditional, exactly as it is in
                # write_table_guarded, so a duplicated threshold still refuses
                # even with no committed table present.
                err4 = try
                    preflight_threshold_table(fresh, [cell_of(a)], (95.0, 95.0))
                    nothing
                catch e
                    e
                end
                Test.@test err4 isa ErrorException
                Test.@test occursin("is not a key for this table", err4.msg)
            end
        end
    end

    Test.@testset "assert_reference_matches_organism fails loud on a mismatch" begin
        # td-19c7. The path is built from the organism's own accession, so a
        # filename check cannot see a file that contains the wrong genome.
        # The helper checks the FASTA header accession and the sequence length
        # against ORGANISMS' size.
        organisms = [("Lambda", "NC_001416", 8), ("T4", "NC_000866", 12)]
        mktempdir() do dir
            lambda_ref = joinpath(dir, "NC_001416.fna")
            t4_ref = joinpath(dir, "NC_000866.fna")
            write(lambda_ref, ">NC_001416.1 Escherichia phage Lambda\nACGTACGT\n")
            write(t4_ref, ">NC_000866.4 Enterobacteria phage T4\nACGTACGTACGT\n")
            Test.@test assert_reference_matches_organism(
                "Lambda", lambda_ref; organisms = organisms) === nothing
            Test.@test assert_reference_matches_organism(
                "T4", t4_ref; organisms = organisms) === nothing

            err = try
                assert_reference_matches_organism("T4", lambda_ref; organisms = organisms)
                nothing
            catch e
                e
            end
            Test.@test err isa ErrorException
            Test.@test occursin("T4", err.msg)
            Test.@test occursin("NC_001416", err.msg)
            Test.@test occursin("NC_000866", err.msg)

            # Right filename, wrong genome: Lambda's sequence stored at T4's path.
            wrong = joinpath(dir, "placed", "NC_000866.fna")
            mkpath(dirname(wrong))
            write(wrong, ">NC_001416.1 Escherichia phage Lambda\nACGTACGT\n")
            err_header = try
                assert_reference_matches_organism("T4", wrong; organisms = organisms)
                nothing
            catch e
                e
            end
            Test.@test err_header isa ErrorException
            Test.@test occursin("FASTA header", err_header.msg)
            Test.@test occursin("NC_000866", err_header.msg)

            # Right header accession, wrong length.
            write(t4_ref, ">NC_000866.4 Enterobacteria phage T4\nACGT\n")
            err_len = try
                assert_reference_matches_organism("T4", t4_ref; organisms = organisms)
                nothing
            catch e
                e
            end
            Test.@test err_len isa ErrorException
            Test.@test occursin("sequence length 4 does not match", err_len.msg)
            Test.@test occursin("size 12", err_len.msg)
        end

        err_unknown = try
            assert_reference_matches_organism("phi29", joinpath("refs", "NC_001416.fna"))
            nothing
        catch e
            e
        end
        Test.@test err_unknown isa ErrorException
        Test.@test occursin("phi29", err_unknown.msg)

        # The entry point must build its reference map through build_references,
        # which validates every file (tested below). The pattern is anchored to
        # the start of a line, so a commented-out call does not satisfy it.
        src = read(
            joinpath(@__DIR__, "..", "..", "benchmarking",
                "ont_alignment_threshold_diagnostic.jl"),
            String)
        Test.@test occursin(r"^\s*references\s*=\s*build_references\(SWEEP_DIR\)"m, src)
    end

    Test.@testset "build_references validates every reference before returning" begin
        # td-19c7. build_references is the production caller of
        # assert_reference_matches_organism, and it runs before the pre-flight,
        # so a bad reference stops the run before any QUAST work.
        organisms = [("Lambda", "NC_001416", 8), ("T4", "NC_000866", 12)]
        mktempdir() do sweep_dir
            refs = joinpath(sweep_dir, "refs")
            mkpath(refs)
            write(joinpath(refs, "NC_001416.fna"),
                ">NC_001416.1 Escherichia phage Lambda\nACGTACGT\n")

            # T4 has no file yet: it is left out, not an error.
            only_lambda = build_references(sweep_dir; organisms = organisms)
            Test.@test only_lambda == Dict("Lambda" => joinpath(refs, "NC_001416.fna"))

            # Correct T4 file: both organisms are returned.
            write(joinpath(refs, "NC_000866.fna"),
                ">NC_000866.4 Enterobacteria phage T4\nACGTACGTACGT\n")
            both = build_references(sweep_dir; organisms = organisms)
            Test.@test sort(collect(keys(both))) == ["Lambda", "T4"]

            # Right filename, wrong genome: Lambda's record saved as T4's file.
            write(joinpath(refs, "NC_000866.fna"),
                ">NC_001416.1 Escherichia phage Lambda\nACGTACGT\n")
            err = try
                build_references(sweep_dir; organisms = organisms)
                nothing
            catch e
                e
            end
            Test.@test err isa ErrorException
            Test.@test occursin("FASTA header", err.msg)
            Test.@test occursin("organism T4", err.msg)

            # Right header, truncated sequence.
            write(joinpath(refs, "NC_000866.fna"),
                ">NC_000866.4 Enterobacteria phage T4\nACGTACGT\n")
            err_len = try
                build_references(sweep_dir; organisms = organisms)
                nothing
            catch e
                e
            end
            Test.@test err_len isa ErrorException
            Test.@test occursin("sequence length 8 does not match", err_len.msg)

            # A header that only mentions the accession later in its text no
            # longer passes: the first token must be the accession.
            write(joinpath(refs, "NC_000866.fna"),
                ">X99999.1 similar to NC_000866\nACGTACGTACGT\n")
            err_tok = try
                build_references(sweep_dir; organisms = organisms)
                nothing
            catch e
                e
            end
            Test.@test err_tok isa ErrorException
            Test.@test occursin("FASTA header", err_tok.msg)
        end
    end

    Test.@testset "rescorable_cells drops unusable cells and is testable (td-6mzb)" begin
        # The skip predicates and the all-skipped failure used to live only
        # inside `if abspath(PROGRAM_FILE) == @__FILE__`, which no test
        # enters. Extracting them lets both skip reasons, and the
        # every-cell-skipped failure, be pinned.
        mktempdir() do dir
            function cell(id, organism; contigs = false)
                cell_dir = joinpath(dir, id)
                mkpath(cell_dir)
                if contigs
                    write(joinpath(cell_dir, "contigs.fasta"), ">c\nACGT\n")
                end
                return Dict(
                    "cell_id" => id,
                    "cell_dir" => cell_dir,
                    "organism" => organism
                )
            end
            good = cell("Lambda__ont__k21__30x__seed42", "Lambda"; contigs = true)
            missing_fa = cell("T4__ont__k21__30x__seed42", "T4"; contigs = false)
            unknown = cell("X__ont__k21__30x__seed42", "UnknownOrg"; contigs = true)
            references = Dict("Lambda" => "/tmp/fake-lambda.fna",
                "T4" => "/tmp/fake-t4.fna")

            kept = rescorable_cells([good, missing_fa, unknown], references)
            Test.@test length(kept) == 1
            Test.@test kept[1]["cell_id"] == good["cell_id"]

            Test.@test !all_selected_cells_unusable([good, missing_fa], kept)
            Test.@test all_selected_cells_unusable(
                [missing_fa, unknown], rescorable_cells([missing_fa, unknown], references))
            Test.@test !all_selected_cells_unusable(NamedTuple[], NamedTuple[])
        end
    end
end

end  # module
