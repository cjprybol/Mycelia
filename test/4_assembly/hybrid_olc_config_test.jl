# td-yymj: hybrid-OLC route (a) CONFIG + routing tests (no external tools).
#
# The hybrid-OLC route hands Stage-1-corrected reads to an external OLC assembler
# (layout=:olc). This file covers the parts that need NO external assembler and so
# run in default CI: the AssemblyConfig validation surface (layout / olc_tool /
# olc_options), the :auto tool resolution, and the per-tool adapter's guard. The
# real end-to-end run (corrected reads -> megahit/metaspades -> contigs) is the
# gated companion test in third_party_assemblers_hybrid_olc_route.jl.
#
# Run directly:
#   julia --project=. -e 'include("test/4_assembly/hybrid_olc_config_test.jl")'

import Test
import Mycelia

const R = Mycelia.Rhizomorph

Test.@testset "hybrid-OLC route (a) config + routing (td-yymj)" begin
    Test.@testset "layout selector validation" begin
        # Default: native layout, auto tool.
        default_cfg = R.AssemblyConfig(; k = 13)
        Test.@test default_cfg.layout == :native
        Test.@test default_cfg.olc_tool == :auto
        Test.@test default_cfg.olc_options == (;)

        # Valid :olc config (short-read tech + iterative corrector).
        olc_cfg = R.AssemblyConfig(; k = 13, corrector = :iterative,
            strategy = :scalable, layout = :olc, sequencing_tech = :illumina)
        Test.@test olc_cfg.layout == :olc
        Test.@test olc_cfg.olc_tool == :auto

        # Unknown layout is rejected.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13, layout = :bogus)

        # :olc requires the corrector — an OLC layout with no correction is just the
        # plain external assembler.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13, layout = :olc,
            corrector = :none)
    end

    Test.@testset "olc_tool <-> sequencing_tech compatibility" begin
        # Unknown tool rejected under :olc.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :not_a_tool)

        # Explicit short-read tools are accepted with a short-read tech.
        for tool in (:megahit, :metaspades)
            cfg = R.AssemblyConfig(; k = 13, corrector = :iterative,
                strategy = :scalable, layout = :olc, olc_tool = tool,
                sequencing_tech = :illumina)
            Test.@test cfg.olc_tool == tool
        end

        # Short-read tool with a long-read tech is a mismatch.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :megahit, sequencing_tech = :nanopore)

        # Long-read tools (td-wvto) are accepted with a compatible long-read tech.
        for (tool, tech, opts) in (
            (:flye, :nanopore, (;)),
            (:flye, :pacbio_clr, (;)),
            (:metaflye, :nanopore, (;)),
            (:hifiasm, :pacbio_hifi, (;)),
            (:canu, :pacbio_clr, (; genome_size = "5m")),
        )
            cfg = R.AssemblyConfig(; k = 13, corrector = :iterative,
                strategy = :scalable, layout = :olc, olc_tool = tool,
                sequencing_tech = tech, olc_options = opts)
            Test.@test cfg.olc_tool == tool
        end

        # Long-read tool with a short-read tech is a mismatch.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :flye, sequencing_tech = :illumina)

        # hifiasm is PacBio-HiFi-specific: a Nanopore tech is rejected.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :hifiasm, sequencing_tech = :nanopore)
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :hifiasm, sequencing_tech = :pacbio_clr)
        legacy_hifiasm = R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :hifiasm, sequencing_tech = :pacbio)
        Test.@test legacy_hifiasm.sequencing_tech == :pacbio_hifi

        # canu requires an estimated genome_size in olc_options.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :canu, sequencing_tech = :pacbio)  # no genome_size → error
    end

    Test.@testset ":auto tool resolution" begin
        # :auto resolves to :megahit for a short-read tech, :flye for a long-read tech.
        cfg_short = R.AssemblyConfig(; k = 13, corrector = :iterative,
            strategy = :scalable, layout = :olc, olc_tool = :auto,
            sequencing_tech = :illumina)
        Test.@test R._resolve_olc_tool(cfg_short) == :megahit
        for tech in (:nanopore, :pacbio, :pacbio_clr, :pacbio_hifi)
            cfg_long = R.AssemblyConfig(; k = 13, corrector = :iterative,
                strategy = :scalable, layout = :olc, olc_tool = :auto,
                sequencing_tech = tech)
            Test.@test R._resolve_olc_tool(cfg_long) == :flye
        end

        # An explicit tool passes through unchanged.
        cfg_ms = R.AssemblyConfig(; k = 13, corrector = :iterative,
            strategy = :scalable, layout = :olc, olc_tool = :metaspades,
            sequencing_tech = :illumina)
        Test.@test R._resolve_olc_tool(cfg_ms) == :metaspades
    end

    Test.@testset "taxonomy single-source + adapter guard" begin
        tax = R._olc_taxonomy()
        wired = (tax.short_read_tools..., tax.long_read_tools...)
        # This testset verifies what it can WITHOUT external tools: (1) :auto
        # resolves to a member of the wired-tool set for every valid tech, and
        # (2) _run_olc_tool rejects a tool not in the taxonomy. That every wired
        # tool has a live _run_olc_tool branch, and what each branch passes to its
        # wrapper, is pinned by the "adapter exhaustiveness" testset below via the
        # `wrappers` stub seam (td-yguy).
        for tech in (tax.short_read_techs..., tax.long_read_techs...)
            cfg = R.AssemblyConfig(; k = 13, corrector = :iterative,
                strategy = :scalable, layout = :olc, olc_tool = :auto,
                sequencing_tech = tech)
            Test.@test R._resolve_olc_tool(cfg) in wired
        end
        # An unknown tool fails loud in the adapter (guards a routing bug reaching
        # _run_olc_tool with a tool that has no wrapper branch).
        cfg = R.AssemblyConfig(; k = 13, corrector = :iterative,
            strategy = :scalable, layout = :olc, sequencing_tech = :illumina)
        Test.@test_throws ErrorException R._run_olc_tool(:bogus_tool, "unused.fastq",
            mktempdir(), cfg)

        # read-type mappers: pure functions, deterministic, cover the pacbio path
        # the gated flye run never exercises. Fail loud on an unexpected tech.
        Test.@test R._flye_read_type(:nanopore) == "nano-corr"
        Test.@test R._flye_read_type(:pacbio) == "pacbio-corr"
        Test.@test R._flye_read_type(:pacbio_clr) == "pacbio-corr"
        Test.@test R._flye_read_type(:pacbio_hifi) == "pacbio-hifi"
        Test.@test_throws ErrorException R._flye_read_type(:illumina)
        Test.@test R._canu_read_type(:nanopore) == "nanopore"
        Test.@test R._canu_read_type(:pacbio) == "pacbio"
        Test.@test R._canu_read_type(:pacbio_clr) == "pacbio"
        Test.@test R._canu_read_type(:pacbio_hifi) == "pacbio"
        Test.@test_throws ErrorException R._canu_read_type(:illumina)

        # The correction-profile and OLC-family taxonomies are intentionally
        # independent, but every accepted profile must still have an adapter family.
        Test.@test Set((tax.short_read_techs..., tax.long_read_techs...)) ==
                   Set(R._correction_profile_technologies())
    end

    Test.@testset "read_type is a reserved olc_options key" begin
        # read_type is route-managed (derived from sequencing_tech) — a caller
        # cannot override it via olc_options.
        Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
            corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :flye, sequencing_tech = :nanopore,
            olc_options = (; read_type = "nano-hq"))
    end

    Test.@testset "discoverability + incompatibility warnings" begin
        # olc_tool/olc_options are inert unless layout=:olc → warn (mirrors the
        # output_dir/skip_solid inert-field warnings). match_mode=:any tolerates
        # other construction-time logs.
        Test.@test_logs (:warn, r"only used when layout=:olc") R.AssemblyConfig(;
            k = 13, olc_tool = :megahit)  # layout defaults to :native → inert → warn
        Test.@test_logs (:warn, r"only used when layout=:olc") R.AssemblyConfig(;
            k = 13, olc_options = (; threads = 4))  # non-empty olc_options under :native → warn
        # metaspades needs paired-end; the single-end corrected handoff will fail →
        # warn at construction (kept selectable, per follow-on paired-end support).
        Test.@test_logs (:warn, r"expects paired-end") R.AssemblyConfig(;
            k = 13, corrector = :iterative, strategy = :scalable, layout = :olc,
            olc_tool = :metaspades, sequencing_tech = :illumina)
    end

    Test.@testset "olc_options reserved-key rejection" begin
        # Route-managed keys cannot be overridden via olc_options (they would
        # redirect the assembler / break cleanup / bypass the corrected handoff).
        for k in (:fastq1, :fastq2, :fastq, :outdir, :out_dir, :executor)
            Test.@test_throws ErrorException R.AssemblyConfig(; k = 13,
                corrector = :iterative, strategy = :scalable, layout = :olc,
                sequencing_tech = :illumina,
                olc_options = NamedTuple{(k,)}(("x",)))
        end
        # A non-reserved key is accepted.
        Test.@test R.AssemblyConfig(; k = 13, corrector = :iterative,
            strategy = :scalable, layout = :olc, sequencing_tech = :illumina,
            olc_options = (; k_list = "21")) isa R.AssemblyConfig
    end

    Test.@testset "adapter exhaustiveness + argument mapping (td-yguy)" begin
        # Every tool in `_olc_taxonomy()` must have a live `_run_olc_tool` branch,
        # AND each branch must hand its wrapper the real corrected FASTQ, the real
        # output directory, the caller's `olc_options` unchanged, and the read-type
        # flag of THAT tool's mapper for THAT sequencing tech. The wrappers keyword
        # is the stub seam so conda/subprocess never run; each stub RECORDS its
        # arguments and the test compares them against independently written
        # literals (never against the mapper under test).
        tax = R._olc_taxonomy()
        wired = (tax.short_read_tools..., tax.long_read_tools...)
        calls = Any[]
        touch_fa(out, name) = begin
            path = joinpath(out, "$(name).fa")
            write(path, ">c\nACGT\n")
            path
        end
        record!(tool, fastq, out, options, read_type) = push!(calls,
            (; tool, fastq, out, options, read_type))
        stubs = (
            megahit = (fastq, out, options) -> begin
                record!(:megahit, fastq, out, options, nothing)
                (; contigs = touch_fa(out, "megahit"))
            end,
            metaspades = (fastq, out, options) -> begin
                record!(:metaspades, fastq, out, options, nothing)
                (; contigs = touch_fa(out, "metaspades"))
            end,
            flye = (fastq, out, options, read_type) -> begin
                record!(:flye, fastq, out, options, read_type)
                (; assembly = touch_fa(out, "flye"))
            end,
            metaflye = (fastq, out, options, read_type) -> begin
                record!(:metaflye, fastq, out, options, read_type)
                (; assembly = touch_fa(out, "metaflye"))
            end,
            canu = (fastq, out, options, read_type) -> begin
                record!(:canu, fastq, out, options, read_type)
                (; assembly = touch_fa(out, "canu"))
            end,
            hifiasm = (fastq, out, options) -> begin
                record!(:hifiasm, fastq, out, options, nothing)
                prefix = joinpath(out, "hifiasm")
                write(prefix * ".p_ctg.fa", ">c\nACGT\n")
                (; hifiasm_outprefix = prefix)
            end,
        )
        Test.@test issetequal(keys(stubs), wired)

        # (tool, sequencing_tech, olc_options, expected read_type or nothing).
        # Expected read types are literals: Flye/metaFlye use the -corr profiles
        # for Nanopore/CLR and pacbio-hifi for HiFi; Canu uses its coarse
        # nanopore|pacbio flag. Each tool runs under >1 tech where the taxonomy
        # allows it, so a mapper swap (flye <-> canu) or a hard-coded read type
        # is visible. Every case carries a distinctive non-empty olc_options so a
        # dropped or substituted options argument is visible too.
        cases = (
            (:megahit, :illumina, (; k_list = "21"), nothing),
            (:metaspades, :illumina, (; threads = 3), nothing),
            (:flye, :nanopore, (; threads = 2), "nano-corr"),
            (:flye, :pacbio_clr, (; threads = 5), "pacbio-corr"),
            (:flye, :pacbio_hifi, (; threads = 6), "pacbio-hifi"),
            (:metaflye, :nanopore, (; threads = 7), "nano-corr"),
            (:metaflye, :pacbio_clr, (; threads = 8), "pacbio-corr"),
            (:canu, :nanopore, (; genome_size = "5m"), "nanopore"),
            (:canu, :pacbio_clr, (; genome_size = "4.6m"), "pacbio"),
            (:hifiasm, :pacbio_hifi, (; threads = 4), nothing),
        )
        # The case table must cover every wired tool (a newly wired tool without
        # a case fails here, not silently).
        Test.@test issetequal(Set(first.(cases)), wired)

        mktempdir() do tmp
            fq = joinpath(tmp, "reads.fastq")
            write(fq, "@r\nACGT\n+\nIIII\n")
            for (tool, tech, opts, expected_read_type) in cases
                cfg = R.AssemblyConfig(; k = 13, corrector = :iterative,
                    strategy = :scalable, layout = :olc, olc_tool = tool,
                    sequencing_tech = tech, olc_options = opts)
                out = mkpath(joinpath(tmp, "$(tool)_$(tech)"))
                empty!(calls)
                path = R._run_olc_tool(tool, fq, out, cfg; wrappers = stubs)
                Test.@test calls == [(; tool = tool, fastq = fq, out = out,
                    options = opts, read_type = expected_read_type)]
                Test.@test isfile(path)
                Test.@test startswith(path, out)
            end
        end
    end

    Test.@testset "production default wrappers stay in lockstep (td-yguy)" begin
        # The stub test above cannot see the PRODUCTION wrapper table. Pin it
        # directly: same key set as the wired taxonomy, each value takes the
        # arity its _run_olc_tool branch calls it with, and each value's body
        # calls the real Mycelia.run_* wrapper for that tool (not a stub and
        # not a neighbouring tool's wrapper). Introspection only; nothing runs.
        tax = R._olc_taxonomy()
        wired = (tax.short_read_tools..., tax.long_read_tools...)
        defaults = R._default_olc_tool_wrappers()
        Test.@test issetequal(keys(defaults), wired)

        real_wrapper = (
            megahit = :run_megahit,
            metaspades = :run_metaspades,
            flye = :run_flye,
            metaflye = :run_metaflye,
            canu = :run_canu,
            hifiasm = :run_hifiasm,
        )
        Test.@test issetequal(keys(real_wrapper), wired)
        takes_read_type = (:flye, :metaflye, :canu)
        three = Tuple{String, String, NamedTuple}
        four = Tuple{String, String, NamedTuple, String}
        for tool in wired
            f = getproperty(defaults, tool)
            target = getproperty(real_wrapper, tool)
            Test.@test isdefined(Mycelia, target)
            Test.@test getproperty(Mycelia, target) isa Function
            argtypes = tool in takes_read_type ? four : three
            other = tool in takes_read_type ? three : four
            Test.@test hasmethod(f, argtypes)
            Test.@test !hasmethod(f, other)
            lowered = sprint(show, only(Base.code_lowered(f, argtypes)))
            Test.@test occursin(Regex("\\b" * String(target) * "\\b"), lowered)
        end
    end
end
