# From the Mycelia base directory, run the tests with:
#
# ```bash
# julia --project=. -e 'include("test/4_assembly/enum_flag_fail_loud_guard_test.jl")'
# ```
#
# td-70kz: fail-loud guard so a known-broken-but-exposed GraphMode or
# AssemblyConfig mode flag cannot ship silently. Every public GraphMode value
# and every closed mode-flag value must either have a functional assembly
# test or emit a @warn (or a louder error) when used.
#
# The set of mode FLAGS is derived from the AssemblyConfig type itself: every
# field typed Symbol or GraphMode must have a key in discovered_mode_values(),
# so a newly added flag fails this file instead of slipping past it.
#
# memory_profile, qualmer_memory_profile, corrector, strategy, layout, and
# traversal_weighting VALUES are read from the constants AssemblyConfig
# validates against. graph_mode, sequencing_tech, and olc_tool are discovered
# from GraphMode, _correction_profile_technologies, and _olc_taxonomy.
# reassembly_k_policy has no src constant yet, so its values are listed here
# and pinned against the constructor below.

import Test
import Mycelia
import FASTX
import BioSequences
import Logging

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const GUARD_TEST_FILE = normpath(@__FILE__)

# A small reference with no exact repeats at k=7 (same fixture idea as the
# efficiency-modes tests), so a working mode produces a non-empty assembly.
const GUARD_REF = "ATCGGCTAATGCCGATTGCACGTACGTTAGCTAGGCATG"

# AssemblyConfig validates reassembly_k_policy inline against this literal
# (src/rhizomorph/assembly.jl); there is no _VALID_* constant to read.
const GUARD_REASSEMBLY_K_POLICIES = (:connectivity, :fixed)

function guard_tiling_reads(ref::AbstractString; read_len::Int = 15)
    reads = FASTX.FASTA.Record[]
    for i in 1:(length(ref) - read_len + 1)
        push!(reads, FASTX.FASTA.Record("r$(i)", ref[i:(i + read_len - 1)]))
    end
    return reads
end

function guard_tiling_fastq(ref::AbstractString; read_len::Int = 15)
    reads = FASTX.FASTQ.Record[]
    for i in 1:(length(ref) - read_len + 1)
        sub = ref[i:(i + read_len - 1)]
        push!(reads, FASTX.FASTQ.Record("r$(i)", sub, repeat("I", length(sub))))
    end
    return reads
end

struct WarnCollector <: Logging.AbstractLogger
    msgs::Vector{String}
end
Logging.min_enabled_level(::WarnCollector) = Logging.Warn
Logging.shouldlog(::WarnCollector, args...) = true
Logging.catch_exceptions(::WarnCollector) = false
function Logging.handle_message(logger::WarnCollector, level, message, _module, group, id,
        file, line; kwargs...)
    push!(logger.msgs, string(message))
    return nothing
end

function run_capturing_warnings(f)
    collector = WarnCollector(String[])
    result = nothing
    err = nothing
    try
        Logging.with_logger(collector) do
            result = f()
        end
    catch e
        err = e
    end
    return result, collector.msgs, err
end

# Only for a value with NO coverage claim (a brand-new enum member): it may
# assemble, warn, or throw. A value the inventory claims works must instead
# pass assembles_cleanly.
function is_fail_loud(result, warnings, err)
    ok = result !== nothing && !isempty(result.contigs)
    loud = !isempty(warnings) || err !== nothing
    return ok || loud
end

function assembles_cleanly(result, err)
    err === nothing && result !== nothing && !isempty(result.contigs)
end

# Relative test paths that already exercise a mode. Each entry names another
# test file and a needle that appears there; entries pointing at this file are
# rejected, because this file's own table literal would always match.
const MODE_FLAG_COVERAGE = Dict{Tuple{Symbol, Any}, Tuple{String, String}}(
    # GraphMode (enum values, not Symbols)
    (:graph_mode,
        Mycelia.Rhizomorph.SingleStrand) => (
        "test/4_assembly/dna_kmer_singlestrand_test.jl", "SingleStrand"),
    (:graph_mode,
        Mycelia.Rhizomorph.DoubleStrand) => (
        "test/4_assembly/rhizomorph_efficiency_modes_test.jl",
        "graph_mode = Mycelia.Rhizomorph.DoubleStrand"),
    (:graph_mode,
        Mycelia.Rhizomorph.Canonical) => (
        "test/4_assembly/rhizomorph_efficiency_modes_test.jl",
        "graph_mode = Mycelia.Rhizomorph.Canonical"),
    # memory_profile
    (:memory_profile,
        :full) => (
        "test/4_assembly/rhizomorph_efficiency_modes_test.jl", "memory_profile = :full"),
    (:memory_profile,
        :lightweight) => ("test/4_assembly/rhizomorph_efficiency_modes_test.jl",
        "memory_profile = :lightweight"),
    (:memory_profile,
        :ultralight) => ("test/4_assembly/rhizomorph_efficiency_modes_test.jl",
        "memory_profile = :ultralight"),
    (:memory_profile,
        :lightweight_quality) => (
        "test/4_assembly/rhizomorph_qualmer_aggregate_quality_test.jl",
        "memory_profile = :lightweight_quality"),
    (:memory_profile,
        :ultralight_quality) => (
        "test/4_assembly/rhizomorph_qualmer_aggregate_quality_test.jl",
        "memory_profile = :ultralight_quality"),
    # qualmer_memory_profile (:lightweight_quality is covered by SELF_SMOKED_MODES)
    (:qualmer_memory_profile,
        :full) => ("test/4_assembly/rhizomorph_qualmer_aggregate_quality_test.jl",
        "qualmer_memory_profile = :full"),
    (:qualmer_memory_profile,
        :ultralight_quality) => (
        "test/4_assembly/rhizomorph_qualmer_aggregate_quality_test.jl",
        "qualmer_memory_profile = :ultralight_quality"),
    (:qualmer_memory_profile,
        :compact) => (
        "test/4_assembly/compact_qualmer_corrector_parity_test.jl",
        "qualmer_memory_profile = :compact"),
    # corrector / strategy / layout / traversal_weighting
    (:corrector,
        :none) => (
        "test/4_assembly/variation_preservation_holdout_test.jl", "corrector = :none"),
    (:corrector,
        :iterative) => ("test/4_assembly/rhizomorph_iterative_corrector_wiring_test.jl",
        "corrector = :iterative"),
    (:strategy,
        :scalable) => (
        "test/4_assembly/scalable_corrector_strategy_test.jl", "strategy = :scalable"),
    (:strategy,
        :exhaustive) => (
        "test/4_assembly/scalable_corrector_strategy_test.jl", "strategy = :exhaustive"),
    (:layout,
        :native) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "default_cfg.layout == :native"),
    (:layout, :olc) => ("test/4_assembly/hybrid_olc_config_test.jl", "layout = :olc"),
    (:traversal_weighting,
        :evidence) => ("test/4_assembly/qualmer_quality_channel_test.jl",
        "assembly_stats[\"traversal_weighting\"] == \"evidence\""),
    (:traversal_weighting,
        :quality) => ("test/4_assembly/qualmer_quality_channel_test.jl",
        "traversal_weighting = :quality"),
    # reassembly_k_policy
    (:reassembly_k_policy,
        :connectivity) => ("test/4_assembly/rhizomorph_reassembly_k_test.jl",
        "assembly_stats[\"reassembly_k_policy\"] == \"connectivity\""),
    (:reassembly_k_policy,
        :fixed) => (
        "test/4_assembly/rhizomorph_reassembly_k_test.jl", "reassembly_k_policy = :fixed"),
    # sequencing_tech
    (:sequencing_tech,
        :illumina) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "sequencing_tech = :illumina"),
    (:sequencing_tech,
        :ultima) => (
        "test/4_assembly/indel_profile_assembly_test.jl", "sequencing_tech = :ultima"),
    (:sequencing_tech,
        :nanopore) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "sequencing_tech = :nanopore"),
    (:sequencing_tech,
        :pacbio) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "sequencing_tech = :pacbio"),
    (:sequencing_tech,
        :pacbio_clr) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "sequencing_tech = :pacbio_clr"),
    (:sequencing_tech,
        :pacbio_hifi) => (
        "test/4_assembly/indel_profile_assembly_test.jl", "sequencing_tech = :pacbio_hifi"),
    # olc_tool
    (:olc_tool, :auto) => ("test/4_assembly/hybrid_olc_config_test.jl", "olc_tool = :auto"),
    (:olc_tool,
        :megahit) => ("test/4_assembly/hybrid_olc_config_test.jl", "olc_tool = :megahit"),
    (:olc_tool,
        :metaspades) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "olc_tool = :metaspades"),
    (:olc_tool, :flye) => ("test/4_assembly/hybrid_olc_config_test.jl", "olc_tool = :flye"),
    (:olc_tool,
        :metaflye) => (
        "test/4_assembly/hybrid_olc_config_test.jl", "(:metaflye, :nanopore"),
    (:olc_tool, :canu) => ("test/4_assembly/hybrid_olc_config_test.jl", "olc_tool = :canu"),
    (:olc_tool,
        :hifiasm) => ("test/4_assembly/hybrid_olc_config_test.jl", "olc_tool = :hifiasm")
)

# Mode values with no assemble_genome coverage elsewhere. Each one is
# exercised by the "self-smoked modes assemble" testset below, which requires a
# clean, non-empty assembly; listing a value here is that claim.
const SELF_SMOKED_MODES = Set{Tuple{Symbol, Any}}([
    (:qualmer_memory_profile, :lightweight_quality),
])

function discovered_mode_values()
    tax = Mycelia.Rhizomorph._olc_taxonomy()
    return Dict{Symbol, Vector}(
        :graph_mode => collect(instances(Mycelia.Rhizomorph.GraphMode)),
        :memory_profile => collect(Mycelia.Rhizomorph._VALID_MEMORY_PROFILES),
        :qualmer_memory_profile => collect(Mycelia.Rhizomorph._VALID_QUALMER_MEMORY_PROFILES),
        :corrector => collect(Mycelia.Rhizomorph._VALID_CORRECTORS),
        :strategy => collect(Mycelia.Rhizomorph._VALID_STRATEGIES),
        :layout => collect(Mycelia.Rhizomorph._VALID_LAYOUTS),
        :traversal_weighting => collect(Mycelia.Rhizomorph._VALID_TRAVERSAL_WEIGHTINGS),
        :reassembly_k_policy => collect(GUARD_REASSEMBLY_K_POLICIES),
        :sequencing_tech => collect(Mycelia.Rhizomorph._correction_profile_technologies()),
        :olc_tool => collect((:auto, tax.short_read_tools..., tax.long_read_tools...))
    )
end

# Every AssemblyConfig field typed Symbol or GraphMode. At the time of writing
# each such field is a closed mode flag, so no exclusion list is needed.
function assembly_config_mode_fields()
    config_type = Mycelia.Rhizomorph.AssemblyConfig
    mode_fields = Set{Symbol}()
    for (field, field_type) in zip(fieldnames(config_type), fieldtypes(config_type))
        if field_type === Symbol || field_type === Mycelia.Rhizomorph.GraphMode
            push!(mode_fields, field)
        end
    end
    return mode_fields
end

function repo_file_has(relpath::AbstractString, needle::AbstractString)
    path = normpath(joinpath(REPO_ROOT, relpath))
    # This file's own table literal contains every needle; never count it.
    path == GUARD_TEST_FILE && return false
    isfile(path) || return false
    return occursin(needle, read(path, String))
end

Test.@testset "enum/flag fail-loud guard (td-70kz)" begin
    Test.@testset "every AssemblyConfig mode field is inventoried" begin
        mode_fields = assembly_config_mode_fields()
        discovered_flags = Set(keys(discovered_mode_values()))
        # A non-empty setdiff names the field that was added without an
        # inventory entry (or the inventory key whose field was removed).
        Test.@test isempty(setdiff(mode_fields, discovered_flags))
        Test.@test isempty(setdiff(discovered_flags, mode_fields))
    end

    Test.@testset "reassembly_k_policy values match the constructor" begin
        for policy in GUARD_REASSEMBLY_K_POLICIES
            cfg = Mycelia.Rhizomorph.AssemblyConfig(;
                k = 21, corrector = :iterative, reassembly_k_policy = policy)
            Test.@test cfg.reassembly_k_policy == policy
        end
        Test.@test_throws ErrorException Mycelia.Rhizomorph.AssemblyConfig(;
            k = 21, corrector = :iterative, reassembly_k_policy = :not_a_policy)
    end

    Test.@testset "every GraphMode assembles or is fail-loud" begin
        reads = guard_tiling_reads(GUARD_REF)
        for mode in instances(Mycelia.Rhizomorph.GraphMode)
            Test.@testset "GraphMode $(mode)" begin
                cfg = Mycelia.Rhizomorph.AssemblyConfig(;
                    k = 7, graph_mode = mode, use_quality_scores = false)
                result, warnings, err = run_capturing_warnings() do
                    Mycelia.Rhizomorph.assemble_genome(reads, cfg)
                end
                if haskey(MODE_FLAG_COVERAGE, (:graph_mode, mode))
                    # The inventory claims this mode works: it must assemble
                    # without throwing and produce contigs, warning or not.
                    Test.@test assembles_cleanly(result, err)
                else
                    # A brand-new, uninventoried value may warn or error instead.
                    Test.@test is_fail_loud(result, warnings, err)
                end
            end
        end
    end

    Test.@testset "self-smoked modes assemble" begin
        reads = guard_tiling_fastq(GUARD_REF)
        for (flag, value) in SELF_SMOKED_MODES
            Test.@testset "$(flag) = $(value)" begin
                kwargs = NamedTuple{(flag,)}((value,))
                cfg = Mycelia.Rhizomorph.AssemblyConfig(; k = 7, use_quality_scores = true, kwargs...)
                Test.@test getfield(cfg, flag) == value
                result, warnings, err = run_capturing_warnings() do
                    Mycelia.Rhizomorph.assemble_genome(reads, cfg)
                end
                Test.@test assembles_cleanly(result, err)
            end
        end
    end

    Test.@testset "inventory covers every discovered mode flag" begin
        discovered = discovered_mode_values()
        for (flag, values) in discovered
            Test.@testset "$(flag)" begin
                for value in values
                    key = (flag, value)
                    entry = get(MODE_FLAG_COVERAGE, key, nothing)
                    # missing coverage for $(flag)=$(value)
                    Test.@test entry !== nothing || key in SELF_SMOKED_MODES
                    if entry !== nothing
                        relpath, needle = entry
                        Test.@test repo_file_has(relpath, needle)  # $(flag)=$(value) in $(relpath)
                    end
                end
            end
        end
        # The tables must not list a stale value the constructor no longer accepts.
        for (flag, value) in union(keys(MODE_FLAG_COVERAGE), SELF_SMOKED_MODES)
            Test.@test haskey(discovered, flag)
            Test.@test value in discovered[flag]
        end
        # A value is either covered elsewhere or self-smoked, not both.
        Test.@test isempty(intersect(Set(keys(MODE_FLAG_COVERAGE)), SELF_SMOKED_MODES))
    end
end
