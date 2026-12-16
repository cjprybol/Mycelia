# ============================================================================
# Phase 3: Unified Assembly Pipeline Interface
# ============================================================================

"""
Assembly method enumeration for unified interface.
"""
@enum AssemblyMethod begin
    # Fixed-length graph types (assembly foundation)
    NgramGraph       # N-gram graph assembly (for unicode character analysis)
    KmerGraph        # K-mer graph assembly with DNAKmer/RNAKmer/AAKmer (for FASTA data)
    QualmerGraph     # Quality-aware k-mer graph assembly (for FASTQ data) - PRIMARY METHOD

    # Variable-length graph types (simplified products)
    StringGraph      # String graph assembly (simplified from N-gram graphs)
    BioSequenceGraph # BioSequence graph assembly (simplified from K-mer graphs)
    QualityBioSequenceGraph # Quality-aware BioSequence graph assembly (simplified from Qualmer graphs)
    TokenGraph       # Token graph assembly (SentencePiece/word-token sequences, SingleStrand only)

    # Hybrid approaches
    HybridOLC        # Hybrid OLC + qualmer graph approach
    # DISPOSITION (DEC-2026-08-09, rhizomorph-paper decisions/): NON-PRODUCTION.
    # Declared here, dispatched nowhere. `_assemble_multi_k` exists but is
    # unreachable (no caller) and falls back to single-k. Do not treat MultiK as
    # an available method; if removed, remove the stub too.
    MultiK           # Multi-k assembly with merging -- NOT IMPLEMENTED
end
# NOTE: this enum is documentation, not dispatch. Nothing in src/ dispatches on
# `AssemblyMethod`. The real routing lives in `assemble_genome`, which branches
# in order on: `corrector == :iterative`, then `layout == :olc`, then
# `token_sequences` present, then sequence type, then quality present. The tests
# assert only `X isa AssemblyMethod`, which cannot fail for any member, so they
# pin no behaviour beyond the members' existence -- and neither `MultiK` nor
# `HybridOLC` appears even in those. (`HybridOLC` does have real behavioural
# coverage elsewhere, via an `assembly_stats["method"]` assertion.)

function _graph_mode_symbol(graph_mode::GraphMode)
    if graph_mode == SingleStrand
        return :singlestrand
    elseif graph_mode == DoubleStrand
        return :doublestrand
    elseif graph_mode == Canonical
        return :canonical
    end
    return :singlestrand
end

# NOTE ON NAMING (td-4e19d.2): despite "quality" appearing at every call site of these
# two functions (`vertex_quality`, `edge_quality`, `min_quality`), the ONE-ARGUMENT
# methods below contain no quality term whatsoever — `count_evidence` is a pure count of
# evidence entries (src/rhizomorph/core/evidence-functions.jl:393-401). They are the
# evidence-weighted scores, and they remain the default so existing results are
# unchanged. The two-argument methods add the genuinely Phred-derived alternative,
# selected by `AssemblyConfig.traversal_weighting`.
function _qualmer_vertex_score(vertex_data)
    return Float64(Rhizomorph.count_evidence(vertex_data))
end

function _qualmer_edge_score(edge_data)
    return Float64(max(1, Rhizomorph.count_evidence(edge_data)))
end

"""
Vertex score under an explicit `weighting`. `:evidence` reproduces the count-based
default exactly; `:quality` returns the vertex's JOINT-quality confidence
(`_qualmer_joint_confidence`), which compounds across independent observations.

A vertex carrying no recoverable quality falls back to the evidence score rather than
scoring 0.0: a missing measurement must not be read as a confident "bad", which would
silently delete real structure whenever quality is absent.
"""
function _qualmer_vertex_score(vertex_data, weighting::Symbol)
    weighting == :evidence && return _qualmer_vertex_score(vertex_data)
    confidence = _qualmer_joint_confidence(vertex_data)
    confidence === nothing && return _qualmer_vertex_score(vertex_data)
    return confidence
end

"""
Per-position JOINT quality for a qualmer vertex: Phred SUMMED across every independent
observation of that k-mer, per `planning-docs/rhizomorph-graph-ecosystem-plan.md`
(`aggregate_quality_scores_independence`). Returns a VECTOR of length k, or `nothing`
when the vertex carries no recoverable quality.

Summing, not averaging. Phred adds in log space, so summing multiplies error
probabilities: ten independent Q40 observations are far more trustworthy than one and
the joint score says so, where a mean returns 40 either way. Reading this as a mean is
the specific error `be677b0f` existed to fix, and this docstring previously described
the deleted mean-based helper — corrected in PR #453 review.

Reads only `first(get_all_dataset_ids(...))`. Single-dataset is an ASSUMPTION here, not
a property: `get_all_dataset_ids` collects `Dict` keys, so on a multi-dataset vertex the
choice is arbitrary and unstable across builds. See `_qualmer_joint_confidence` for the
reduction to a scalar.
"""
function _qualmer_vertex_joint_quality_scores(vertex_data)
    dataset_ids = Rhizomorph.get_all_dataset_ids(vertex_data)
    isempty(dataset_ids) && return nothing
    joint = Rhizomorph.get_vertex_joint_quality(vertex_data, first(dataset_ids))
    (joint === nothing || isempty(joint)) && return nothing
    return Float64.(joint)
end

"""
Reduce a k-mer's per-position JOINT quality to one confidence number: its WEAKEST
position.

Two distinct reductions are at work here and both are deliberate.

ACROSS OBSERVATIONS, quality COMPOUNDS (the sum above) — repeated high-quality
observation of a position earns confidence, which is the design's core claim.

ACROSS THE k POSITIONS of the k-mer, confidence is limited by the WEAKEST position,
because a k-mer is a conjunction: it is correct only if every one of its bases is. A
mean over positions would break this — a sequencing error corrupts a single base while
the k-mer spans `k`, so at k=11 one bad position among ten strong ones still averages
high and every error k-mer would pass the filter.

Combining the two gives the intended behaviour: a k-mer observed once with a bad base
scores low and is dropped, while a k-mer observed ten times with nine clean reads at
that position accumulates enough joint quality to survive. Coverage still earns trust;
it just has to earn it at high quality, and it cannot launder a consistently bad base.
"""
function _qualmer_joint_confidence(vertex_data)
    joint = _qualmer_vertex_joint_quality_scores(vertex_data)
    joint === nothing && return nothing
    return minimum(joint)
end

"""
Per-position JOINT quality for a qualmer EDGE, reduced to its weakest position — the
edge-side counterpart of `_qualmer_joint_confidence`, and deliberately the same two
reductions in the same order.

ACROSS OBSERVATIONS, Phred is SUMMED (log-space addition = multiplying error
probabilities) and clamped to `[0, 255]`, matching `combine_phred_scores` exactly, so
the number returned here is on the identical scale as the vertex confidence.

ACROSS POSITIONS, the minimum is taken, because a transition is a conjunction of the
bases spanning it in the same sense that a k-mer is a conjunction of its own.

Returns `nothing` — NOT `0.0` — when the edge carries no recoverable quality, so the
caller can fall back to the evidence score instead of reading absent evidence as
confidently bad. Reduced edge types (`AllReducedEdgeData`) keep no per-entry quality
vectors at all, so they return `nothing` by construction.

Entries of unequal length are truncated to the shortest, which under-counts rather than
indexing out of bounds; the reduction is a minimum, so truncation can only make the
score more conservative.
"""
function _qualmer_edge_joint_quality_confidence(edge_data)
    edge_data isa Rhizomorph.AllReducedEdgeData && return nothing
    entries = Rhizomorph.collect_evidence_entries(edge_data.evidence)
    isempty(entries) && return nothing

    observations = Vector{Vector{Float64}}()
    for entry in entries
        entry isa Rhizomorph.EdgeQualityEvidenceEntry || continue
        combined = vcat(
            Rhizomorph.decode_quality_scores(entry.from_quality),
            Rhizomorph.decode_quality_scores(entry.to_quality))
        isempty(combined) || push!(observations, combined)
    end
    isempty(observations) && return nothing

    width = minimum(length, observations)
    width == 0 && return nothing
    weakest = Inf
    for position in 1:width
        total = 0.0
        for observation in observations
            total += observation[position]
        end
        weakest = min(weakest, clamp(total, 0.0, 255.0))
    end
    return weakest
end

"""
Edge score under an explicit `weighting`.

`:quality` returns the edge's JOINT-quality confidence
(`_qualmer_edge_joint_quality_confidence`), which is the SAME reduction, on the SAME
clamped 0-255 joint-Phred scale, as the vertex score returned by
`_qualmer_vertex_score(_, :quality)`. `_quality_weighted_walk` multiplies the two, so
they have to be commensurable: this call site previously delegated to
`Rhizomorph.edge_quality_weight`, which averages decoded Phred WITHIN an evidence entry
and then SUMS those per-entry means ACROSS entries — an unbounded quantity that grows
linearly in edge coverage. Multiplied against a bounded vertex confidence, that edge
term dominated the product's variance and made the walk MORE coverage-driven under
`:quality` than under `:evidence`, which is the opposite of the option's purpose.
Caught in PR #453 review.

An edge carrying no recoverable quality falls back to the evidence score, for the same
reason `_qualmer_vertex_score` does: absent evidence is not bad evidence. The `max(1.0,
…)` floor keeps a legitimately-observed edge from zeroing the product outright, so a
weak edge is deprioritised rather than made unreachable.

The independence assumption behind summing Phred is unvalidated (see the ASSUMPTION
NOTICE on `combine_phred_scores`); this score inherits it, and the dependence-aware
rework is tracked as td-2tg8.
"""
function _qualmer_edge_score(edge_data, weighting::Symbol)
    weighting == :evidence && return _qualmer_edge_score(edge_data)
    confidence = _qualmer_edge_joint_quality_confidence(edge_data)
    confidence === nothing && return _qualmer_edge_score(edge_data)
    return max(1.0, confidence)
end

"""
Drop qualmer vertices whose JOINT-quality confidence (see `_qualmer_joint_confidence`)
falls below `min_quality`.

This is what makes `traversal_weighting = :quality` reach the PRIMARY extraction path.
`find_contigs_next` / `find_eulerian_paths_next` are purely topological — they expose no
scoring hook — so the only way per-base quality can influence which contigs they produce
is by changing the vertex set they traverse.

Operates on a deepcopy: the caller's graph (which may be the corrector's reused
final-pass graph) must not be mutated. Vertices with no recoverable quality are KEPT,
for the same reason as `_qualmer_vertex_score`: absent evidence is not bad evidence.

Returns `(pruned_graph, n_deleted, quality_mass_before, quality_mass_pruned)`. The two
mass terms are evidence-entry counts (`Rhizomorph.count_evidence`) summed over the
vertices that HAVE recoverable quality — before pruning, and over the vertices pruned —
so the caller can judge how much observation mass the floor removed, not just how many
vertices. They are gathered in the same pass that reads each vertex's quality.
"""
function _prune_qualmer_graph_by_quality(graph, min_quality::Float64)
    pruned = deepcopy(graph)
    # Read the quality vector DIRECTLY rather than going through
    # `_qualmer_vertex_score(_, :quality)`. That helper falls back to the evidence
    # COUNT when quality is missing, and comparing a count against a Phred threshold
    # is a category error: a well-supported quality-less vertex with count 5 would be
    # deleted for scoring "below Q20". Here, no quality means no opinion, so keep it.
    labels = collect(MetaGraphsNext.labels(pruned))
    doomed = eltype(labels)[]
    quality_mass_before = 0
    quality_mass_pruned = 0
    for label in labels
        vertex_data = pruned[label]
        confidence = _qualmer_joint_confidence(vertex_data)
        confidence === nothing && continue
        mass = Rhizomorph.count_evidence(vertex_data)
        quality_mass_before += mass
        if confidence < min_quality
            push!(doomed, label)
            quality_mass_pruned += mass
        end
    end
    n_deleted = 0
    for label in doomed
        if haskey(pruned, label)
            delete!(pruned, label)
            n_deleted += 1
        end
    end
    return pruned, n_deleted, quality_mass_before, quality_mass_pruned
end

function _qualmer_vertex_quality_scores(vertex_data)
    dataset_ids = Rhizomorph.get_all_dataset_ids(vertex_data)
    if isempty(dataset_ids)
        return UInt8[]
    end

    joint_quality = Rhizomorph.get_vertex_mean_quality(vertex_data, first(dataset_ids))
    if joint_quality === nothing
        return UInt8[]
    end

    return UInt8.(round.(clamp.(joint_quality, 0.0, 60.0)))
end

"""
Detect sequence type from input records using existing robust functions.
"""
function _detect_sequence_type(reads)
    if isempty(reads)
        return BioSequences.LongDNA{4}  # Default to DNA
    end

    # Get first sequence
    first_seq = if reads[1] isa FASTX.FASTA.Record
        FASTX.FASTA.sequence(reads[1])
    elseif reads[1] isa FASTX.FASTQ.Record
        FASTX.FASTQ.sequence(reads[1])
    elseif reads[1] isa String
        return String
    else
        error("Unsupported input type: $(typeof(reads[1]))")
    end

    # Use existing robust convert_sequence function which handles detection internally
    biosequence = Mycelia.convert_sequence(first_seq)
    return typeof(biosequence)
end

"""
Determine k-mer type from observations and k value.
"""
function _determine_kmer_type(observations, k::Int)
    if isempty(observations)
        return Kmers.DNAKmer{k}  # Default to DNA k-mers
    end

    # Extract first sequence to determine type
    first_seq = if observations[1] isa FASTX.FASTA.Record
        FASTX.FASTA.sequence(observations[1])
    elseif observations[1] isa FASTX.FASTQ.Record
        FASTX.FASTQ.sequence(observations[1])
    else
        error("Unsupported observation type: $(typeof(observations[1]))")
    end

    # Use existing robust convert_sequence function for type detection
    biosequence = Mycelia.convert_sequence(first_seq)

    # Determine appropriate k-mer type based on sequence type
    if biosequence isa BioSequences.LongDNA
        return Kmers.DNAKmer{k}
    elseif biosequence isa BioSequences.LongRNA
        return Kmers.RNAKmer{k}
    elseif biosequence isa BioSequences.LongAA
        return Kmers.AAKmer{k}
    else
        error("Unsupported sequence type for k-mer graph: $(typeof(biosequence))")
    end
end

# Closed sets AssemblyConfig accepts. The fail-loud guard reads these rather
# than a second handwritten list (td-70kz).
const _VALID_MEMORY_PROFILES = (
    :full, :lightweight, :ultralight, :lightweight_quality, :ultralight_quality)
const _VALID_QUALMER_MEMORY_PROFILES = (
    :full, :compact, :lightweight_quality, :ultralight_quality)
const _VALID_CORRECTORS = (:none, :iterative)
const _VALID_STRATEGIES = (:scalable, :exhaustive)
const _VALID_LAYOUTS = (:native, :olc)
const _VALID_TRAVERSAL_WEIGHTINGS = (:evidence, :quality)

"""
Enhanced assembly configuration structure with input validation.
"""
struct AssemblyConfig
    # Core parameters - exactly one of these should be specified
    k::Union{Int, Nothing}                                              # k-mer size (Nothing for overlap-based)
    min_overlap::Union{Int, Nothing}                                    # Min overlap (Nothing for k-mer based)

    # Input constraints
    sequence_type::Union{Type{<:BioSequences.BioSequence}, Type{String}}  # Type of input sequences
    graph_mode::GraphMode                                               # SingleStrand or DoubleStrand

    # Assembly parameters
    error_rate::Float64                     # Expected sequencing error rate
    min_coverage::Int                       # Minimum coverage for k-mer inclusion
    use_quality_scores::Bool                # Whether to use FASTQ quality scores
    polish_iterations::Int                  # Number of polishing iterations
    bubble_resolution::Bool                 # Whether to resolve bubble structures
    repeat_resolution::Bool                 # Whether to resolve repeat regions
    verbose::Bool                           # Whether to emit info logs during assembly
    tda::Union{Nothing, Mycelia.TDAConfig}  # Optional TDA configuration for topology-aware metrics/cleaning

    # Additive efficiency modes (all default to today's behavior, so existing
    # assemblies are byte-for-byte unchanged unless a caller opts in).
    # NOTE: with dedup_revcomp on, a reported contig may be the reverse-complement
    # (canonical) orientation of the sequence that was actually assembled. Wired into
    # BOTH the k-mer and qualmer arms (td-47di): structural rc_aware traversal in
    # find_contigs_next plus a post-hoc canonical collapse. Defaults ON for the
    # corrector=:iterative route, OFF otherwise (see constructor).
    dedup_revcomp::Bool                     # Collapse RC-pair contigs to one canonical rep
    compact_unitigs::Bool                   # Populate simplified_graph via linear-chain compaction
    memory_profile::Symbol                  # build_kmer_graph evidence footprint (:full|:lightweight|:ultralight|...)
    qualmer_prefilter_min_count::Int        # Opt-in qualmer-graph coverage prefilter floor (1 = no-op on every path); DISTINCT from min_coverage (td-ck03)
    qualmer_memory_profile::Symbol          # Opt-in qualmer-graph quality storage: :full = per-observation (byte-identical default); :compact = OPT-IN, the same per-observation evidence in flat append-only arrays with fewer heap objects; graph contents, accessors and corrector output match :full whenever the memory gate is not near a decision threshold, but near one decode decisions can differ (the :full gate walk varies under collection, the previous pass's graph is unadjusted, gc_live_bytes overhead differs by profile), so it is not a drop-in for pre-registered or benchmark runs; unlike :full it rejects merge_strands!, a third double-strand conversion of the same data, mixed-length quality vectors and non-Int32 positions; :ultralight_quality = O(distinct) exact-mean (memory-bound profile); :lightweight_quality = exact-mean but keeps a per-occurrence obs-id Set (O(occurrences), ~2x only) for multi-sample tracking (td-n8ax)

    # Optional read-correction front-end (opt-in; default :none preserves today's
    # single-k-from-uncorrected-reads behavior byte-for-byte).
    corrector::Symbol                       # :none (default) or :iterative (mycelia_iterative_assemble)
    skip_solid::Bool                        # When corrector=:iterative, skip already-solid/clean reads

    # Corrector TIER selector (td-fuo8). Only consulted when corrector=:iterative.
    # :scalable (DEFAULT) — coarse k-ladder + low iteration cap + skip-solid +
    #   hard-read gating + soft-EM v2 competing-path responsibilities with an
    #   M-step support floor + frontier-budgeted indel scheduling. Built for
    #   real-scale inputs.
    # :exhaustive — maximum-sensitivity EXACT-ML tier: prime-by-prime k-walk,
    #   10 iterations/k, exact UNBOUNDED (typemax) Viterbi beam, no skip, no
    #   hard-window, no soft-EM. This is NOT a reproduction of the prior corrector
    #   default: master's corrector route used the size-aware auto-beam
    #   (beam_width=nothing, bounded on large reads), so forcing an exact unbounded
    #   beam here can OOM above the auto-beam threshold (the td-63qy regime). Use
    #   :exhaustive for small-scale / high-sensitivity inputs; use :scalable at
    #   scale. None of the :scalable-gated behavior perturbs :exhaustive.
    strategy::Symbol

    # Optional pre-tokenized input (opt-in; default `nothing` preserves the
    # read-driven pipeline). When supplied, assemble_genome routes to the token
    # graph and IGNORES `reads` — the tokens ARE the input. SingleStrand only
    # (reverse complement is undefined for general string tokens).
    token_sequences::Union{Nothing, Vector{Vector{String}}}

    # Linear-time defragmentation of the (qualmer) assembly graph BEFORE contig
    # extraction (td-969e): conservative support/length/topology heuristics for
    # tips, bubbles, and disconnected components. Three-state sentinel so the
    # DEFAULT can differ by context (see _qualmer_graph_to_assembly): `nothing` =
    # context default (ON for the iterative corrector's re-assembly, OFF for a
    # plain qualmer assembly), `true` / `false` = force. These heuristics can
    # remove genuine low-coverage structures that meet the configured thresholds;
    # cleanup therefore runs on a private copy and remains explicitly disableable.
    graph_cleanup::Union{Bool, Nothing}

    # Persistent directory for the Stage-1 corrector handoff (hybrid-OLC route,
    # td-ohob). Only consulted on the corrector=:iterative path. `nothing`
    # (default) = ephemeral: Stage-1 moves the corrected FASTQ to a `tempname()`
    # path the native re-assembly deletes after use, preserving the historical
    # no-stray-file behavior. When set, the corrected FASTQ is persisted to the
    # FIXED path `joinpath(output_dir, "corrected.fastq")` and left in place so an
    # external OLC assembler (Stage-2 route (a)) can consume it; give each Stage-1
    # run its own output_dir since the basename is fixed.
    output_dir::Union{String, Nothing}

    # Sequencing-technology ERROR PROFILE driving the corrector's indel-aware decode
    # (td-9q84 / 4a). Only consulted when corrector=:iterative. The profile maps to
    # per-base indel fractions (see `Mycelia.indel_error_profile`); indel-prone
    # technologies (:nanopore, :pacbio_clr, and legacy :pacbio) enable the pair-HMM
    # gap moves, while the DEFAULT :illumina, :ultima, and high-accuracy
    # :pacbio_hifi profiles stay on the substitution-only path. Wiring the profile
    # — not read length or a hardcoded tech — keeps the chemistry boundary explicit.
    sequencing_tech::Symbol

    # Stage-2 layout selector (hybrid-OLC route (a), td-yymj). `:native` (default)
    # keeps the current behavior — for corrector=:iterative that is the graph-HMM
    # re-assembly. `:olc` diverts corrected reads to an EXTERNAL overlap-layout-
    # consensus assembler so contiguity is inherited from a tool tuned for it.
    # `:olc` requires corrector=:iterative (an OLC layout with no correction is just
    # the plain external assembler, reachable via the wrapper directly).
    layout::Symbol

    # Which external assembler the `:olc` layout dispatches to. `:auto` (default)
    # picks by read type (sequencing_tech): short-read techs (:illumina, :ultima)
    # → :megahit, long-read techs (:nanopore and PacBio profiles) → :flye. Tools:
    # short-read :megahit/:metaspades (td-yymj), long-read :flye/:metaflye/:canu/
    # :hifiasm (td-wvto). An explicit tool must match the corrected read type
    # (hifiasm is PacBio-HiFi only; canu also needs an olc_options genome_size).
    olc_tool::Symbol

    # Pass-through options forwarded to the external-assembler wrapper (e.g.
    # (; k_list = "21,33", threads = 8)). Empty by default; keys must match the
    # chosen wrapper's keyword arguments. Route-managed keys (fastq1/fastq2/fastq/
    # outdir/out_dir/executor) are RESERVED and rejected at construction — they are
    # set by the route and cannot be overridden here.
    olc_options::NamedTuple

    # Qualmer TRAVERSAL weighting (td-4e19d.2). `:evidence` (default) is an EXACT
    # no-op on every path and preserves existing behavior byte-for-byte; `:quality`
    # makes the greedy qualmer arm's traversal actually depend on per-base Phred.
    #
    # Why this option exists: with `:evidence`, per-base quality reaches contig
    # EMISSION only (`_qualmer_path_to_consensus_fastq`) and never a traversal
    # decision, so the qualmer arm returns byte-identical contigs to the k-mer arm
    # on every assembly metric. That is a deliberate design choice (PR #335 moved
    # the arm onto the k-mer arm's `find_contigs_next` to fix degenerate assemblies),
    # NOT a bug — so it stays the default. `:quality` is the opt-in that makes the
    # quality channel load-bearing, for callers who want it.
    #
    # It must never become a silent default: turning it on CHANGES assembly output,
    # which would invalidate every existing benchmark result (same rule as
    # qualmer_prefilter_min_count).
    traversal_weighting::Symbol

    # JOINT-quality floor consulted ONLY when traversal_weighting=:quality. Qualmer
    # vertices whose joint-quality confidence falls below this are dropped before contig
    # extraction, which is what makes the traversal quality-dependent. Inert under
    # `:evidence`.
    #
    # This is on the JOINT (summed-across-observations) Phred scale of
    # `planning-docs/rhizomorph-graph-ecosystem-plan.md`, which runs 0-255, NOT
    # the 0-60 single-observation scale. The planning-doc confidence bands that
    # once justified the 60.0 default ("60-100 high, 100-255 extreme /
    # essentially certain") are withdrawn by
    # `docs/design/2026-08-05-joint-quality-aggregation-adr.md`. The default
    # itself is unchanged. Under real binned Illumina quality the floor is
    # often just a coverage gate (n >= 2). Set it explicitly for low-coverage
    # data, where demanding multiple observations of every k-mer will prune
    # real sequence. An in-range floor that would empty a non-empty graph is
    # an error. The pruned vertex and evidence-mass shares are reported in
    # assembly_stats (traversal_quality_* keys); a partial prune does not warn.
    traversal_min_quality::Float64

    # How the corrector route picks its RE-ASSEMBLY k (td-yddpr.5). Only consulted
    # when corrector=:iterative. `:connectivity` (default) keeps today's behavior
    # byte-for-byte: `config.k` is a CEILING and `select_reassembly_k` may lower it
    # to keep the corrected-read graph connected. `:fixed` re-assembles at exactly
    # the requested k, which a fixed-k benchmark comparator needs: under
    # `:connectivity` a "k=31" cell can silently assemble at a smaller k, and the
    # registered D5 comparator rungs would no longer be fixed.
    reassembly_k_policy::Symbol

    # Memory budget, in bytes, handed to the :iterative corrector as its
    # `memory_limit` (td-yddpr.5). The corrector refuses a decode, and stops its
    # k-ladder, when its graph estimate does not fit this budget. `nothing`
    # (default) keeps the corrector's own default (32 GB) byte-for-byte. Set it
    # from the job's real allocation: under the default, a host with far more
    # memory still gates decode at 32 GB (measured on D5 T4 100x: every pass of
    # every cell skipped decode on a 2 TB host).
    corrector_memory_limit::Union{Nothing, Int}

    # Constructor with validation
    function AssemblyConfig(;
            k::Union{Int, Nothing} = nothing,
            min_overlap::Union{Int, Nothing} = nothing,
            sequence_type::Union{Type{<:BioSequences.BioSequence}, Type{String}} = BioSequences.LongDNA{4},
            graph_mode::GraphMode = DoubleStrand,
            error_rate::Float64 = 0.01,
            min_coverage::Int = 3,
            use_quality_scores::Bool = true,
            polish_iterations::Int = 3,
            bubble_resolution::Bool = true,
            repeat_resolution::Bool = true,
            verbose::Bool = false,
            tda::Union{Nothing, Mycelia.TDAConfig} = nothing,
            dedup_revcomp::Union{Bool, Nothing} = nothing,
            compact_unitigs::Bool = false,
            memory_profile::Symbol = :full,
            qualmer_prefilter_min_count::Union{Int, Nothing} = nothing,
            qualmer_memory_profile::Union{Symbol, Nothing} = nothing,
            corrector::Symbol = :none,
            skip_solid::Union{Bool, Nothing} = nothing,
            strategy::Union{Symbol, Nothing} = nothing,
            token_sequences::Union{Nothing, Vector{Vector{String}}} = nothing,
            graph_cleanup::Union{Bool, Nothing} = nothing,
            output_dir::Union{String, Nothing} = nothing,
            sequencing_tech::Symbol = :illumina,
            layout::Symbol = :native,
            olc_tool::Symbol = :auto,
            olc_options::NamedTuple = (;),
            traversal_weighting::Symbol = :evidence,
            traversal_min_quality::Float64 = 60.0,
            reassembly_k_policy::Symbol = :connectivity,
            corrector_memory_limit::Union{Nothing, Integer} = nothing
    )
        # Sentinel `nothing` defaults let us DETECT whether the caller set
        # strategy/skip_solid explicitly (FIX 4) so we can warn on the silent
        # :scalable default and on a skip_solid the tier will override, without
        # changing the stored field types. Resolve to concrete values here.
        strategy_explicit = strategy !== nothing
        skip_solid_explicit = skip_solid !== nothing
        effective_strategy = strategy === nothing ? :scalable : strategy
        effective_skip_solid = skip_solid === nothing ? false : skip_solid
        # Default decision (td-47di): a DoubleStrand assembly emits BOTH strands of
        # every contig, so on that path canonical (RC-deduped) output — one contig
        # per genomic locus rather than a forward/reverse twin pair — is the sensible
        # default. The iterative corrector always re-assembles DNA on a DoubleStrand
        # graph, so dedup_revcomp defaults ON for corrector=:iterative. It stays OFF
        # for the plain (corrector=:none) k-mer/qualmer route, preserving the existing
        # both-strands behavior that current tests assert. Either default can be
        # overridden by passing an explicit dedup_revcomp=true/false.
        effective_dedup_revcomp = dedup_revcomp === nothing ?
                                  (corrector == :iterative) : dedup_revcomp
        # Opt-in qualmer coverage prefilter (td-ck03). Default 1 = EXACT no-op on
        # every path (the prefilter drops low-coverage k-mers, which CHANGES
        # assembly output, so it must be explicitly requested — not a silent
        # default; e.g. bacterial-scale runs pass qualmer_prefilter_min_count=2).
        # DISTINCT from min_coverage (the downstream solidity threshold).
        effective_qualmer_prefilter_min_count = qualmer_prefilter_min_count === nothing ?
                                                1 : qualmer_prefilter_min_count
        # Opt-in aggregate qualmer quality storage (td-n8ax). Default :full =
        # per-observation evidence = byte-identical to today. Both aggregate
        # profiles store a coverage counter + exact per-position mean and compose
        # with the prefilter. ONLY :ultralight_quality is truly O(distinct) (no
        # per-observation tracking) — the memory-bound profile for bacterial scale.
        # :lightweight_quality ALSO keeps a per-occurrence obs-id Set (O(occurrences),
        # ~2x reduction only) for multi-sample provenance, NOT the memory bound. Like
        # the prefilter, aggregate storage CHANGES output, so it is never a silent
        # default.
        effective_qualmer_memory_profile = qualmer_memory_profile === nothing ?
                                           :full : qualmer_memory_profile
        # Capture this before the k=31 default below. `:fixed` must see whether
        # the caller passed k; checking `k === nothing` after the default is
        # dead code (`AssemblyConfig(; reassembly_k_policy=:fixed)` would
        # otherwise store k=31 and return).
        k_explicit = k !== nothing
        # Validation: Must specify exactly one of k or min_overlap
        if k === nothing && min_overlap === nothing
            k = 31  # Default to k-mer mode with k=31
        elseif k !== nothing && min_overlap !== nothing
            error("Cannot specify both k ($(k)) and min_overlap ($(min_overlap)). Choose one approach.")
        end

        # Validation: Check strand compatibility with sequence types.
        # DoubleStrand and Canonical both require a defined reverse complement,
        # so both are rejected for amino acids and general strings.
        if sequence_type <: BioSequences.LongAA &&
           (graph_mode == DoubleStrand || graph_mode == Canonical)
            error("Amino acid sequences can only use SingleStrand mode (reverse complement undefined for proteins)")
        end
        if sequence_type == String &&
           (graph_mode == DoubleStrand || graph_mode == Canonical)
            error("String sequences can only use SingleStrand mode (reverse complement undefined for general strings)")
        end

        # Validation: token-graph input is SingleStrand only. Tokens are opaque
        # strings (SentencePiece pieces / words) with no defined reverse
        # complement, so DoubleStrand/Canonical are meaningless for them.
        if token_sequences !== nothing && graph_mode != SingleStrand
            error("token_sequences requires SingleStrand mode (reverse complement undefined for string tokens)")
        end

        # Validation: memory_profile must be one recognized by build_kmer_graph
        if !(memory_profile in _VALID_MEMORY_PROFILES)
            error("memory_profile must be one of $(_VALID_MEMORY_PROFILES), got :$(memory_profile)")
        end

        # Validation: corrector front-end must be a recognized mode
        if !(corrector in _VALID_CORRECTORS)
            error("corrector must be one of $(_VALID_CORRECTORS), got :$(corrector)")
        end

        # Validation: corrector tier (only meaningful when corrector=:iterative,
        # but validate unconditionally so a typo is caught at construction time).
        if !(effective_strategy in _VALID_STRATEGIES)
            error("strategy must be one of $(_VALID_STRATEGIES), got :$(effective_strategy)")
        end

        # Validation: sequencing_tech selects a correction ERROR PROFILE, not an
        # assembler family. Keep its exact-chemistry taxonomy independent from the
        # OLC short/long adapter taxonomy so PacBio CLR and HiFi cannot collapse to
        # the same corrector merely because both use long-read assemblers.
        _valid_seq_techs = _correction_profile_technologies()
        if !(sequencing_tech in _valid_seq_techs)
            error("sequencing_tech must be one of $(_valid_seq_techs), got :$(sequencing_tech)")
        end

        # FIX 4 (silent-default + skip_solid-override provenance). corrector=:iterative
        # now DEFAULTS to strategy=:scalable, which is a materially different engine
        # than the prior corrector route (coarse ladder / low iteration cap /
        # skip-solid / doublestrand graph mode / hard-read gate). Announce the default
        # once so a caller relying on old behavior is not silently switched.
        if corrector == :iterative && !strategy_explicit
            @warn "corrector=:iterative now defaults to strategy=:scalable — a coarse " *
                  "k-ladder + low iteration cap with skip-solid, doublestrand graph mode, " *
                  "and hard-read gating enabled. This is NOT the prior corrector " *
                  "behavior; pass strategy=:exhaustive for the maximum-sensitivity " *
                  "exact-ML engine, or strategy=:scalable to silence this warning." maxlog = 1
        end
        # The tier fully determines skip_solid (see _corrector_strategy_knobs):
        # :scalable ⇒ true, :exhaustive ⇒ false. An explicit config.skip_solid that
        # disagrees is silently overridden by the corrector route; warn so the
        # override is visible.
        if corrector == :iterative && skip_solid_explicit
            _tier_skip_solid = effective_strategy == :scalable
            if effective_skip_solid != _tier_skip_solid
                @warn "strategy=:$(effective_strategy) forces skip_solid=$(_tier_skip_solid); " *
                      "your explicit skip_solid=$(effective_skip_solid) is overridden by the " *
                      "corrector tier. assembly_stats records both requested and effective." maxlog = 1
            end
        end

        # Validation: Parameter ranges
        if k !== nothing && (k < 1 || k > 64)
            error("k-mer size must be between 1 and 64, got k=$(k)")
        end
        if min_overlap !== nothing && min_overlap < 1
            error("min_overlap must be positive, got min_overlap=$(min_overlap)")
        end
        if !(0.0 <= error_rate <= 1.0)
            error("error_rate must be between 0.0 and 1.0, got error_rate=$(error_rate)")
        end
        if min_coverage < 1
            error("min_coverage must be positive, got min_coverage=$(min_coverage)")
        end
        if effective_qualmer_prefilter_min_count < 1
            error("qualmer_prefilter_min_count must be positive, got " *
                  "qualmer_prefilter_min_count=$(effective_qualmer_prefilter_min_count)")
        end
        if !(effective_qualmer_memory_profile in _VALID_QUALMER_MEMORY_PROFILES)
            error("qualmer_memory_profile must be :full, :compact, :lightweight_quality, or :ultralight_quality, " *
                  "got qualmer_memory_profile=:$(effective_qualmer_memory_profile)")
        end
        if !(traversal_weighting in _VALID_TRAVERSAL_WEIGHTINGS)
            error("traversal_weighting must be :evidence or :quality, got " *
                  "traversal_weighting=:$(traversal_weighting)")
        end
        # Bounded by the JOINT Phred scale [0, 255] (combine_phred_scores clamps there),
        # not the 0-60 single-observation scale. An out-of-range floor would silently
        # make the option either a no-op or a total wipe, both of which look like a
        # working quality filter from the outside.
        if !(0.0 <= traversal_min_quality <= 255.0)
            error("traversal_min_quality must be between 0.0 and 255.0, got " *
                  "traversal_min_quality=$(traversal_min_quality)")
        end
        # Discoverability: mirrors the olc_tool / skip_solid / efficiency-mode
        # warnings — a caller who sets the floor but forgets the selector would
        # otherwise get evidence-weighted traversal and no indication why.
        if traversal_weighting == :evidence && traversal_min_quality != 60.0
            @warn "traversal_min_quality is only used when traversal_weighting=:quality " *
                  "and is ignored for traversal_weighting=:$(traversal_weighting)."
        end
        if !(reassembly_k_policy in (:connectivity, :fixed))
            error("reassembly_k_policy must be :connectivity or :fixed, got " *
                  "reassembly_k_policy=:$(reassembly_k_policy)")
        end
        if reassembly_k_policy == :fixed && !k_explicit
            error("reassembly_k_policy=:fixed requires an explicit k: there is no " *
                  "requested k to hold the re-assembly at.")
        end
        if reassembly_k_policy != :connectivity && corrector != :iterative
            @warn "reassembly_k_policy is only used when corrector=:iterative and is " *
                  "ignored for corrector=:$(corrector)."
        end
        if corrector_memory_limit !== nothing &&
           (corrector_memory_limit isa Bool || corrector_memory_limit <= 0 ||
            corrector_memory_limit > typemax(Int))
            error("corrector_memory_limit must be a positive number of bytes (at most " *
                  "typemax(Int)) or nothing, got " *
                  "corrector_memory_limit=$(repr(corrector_memory_limit))")
        end
        if corrector_memory_limit !== nothing && corrector != :iterative
            @warn "corrector_memory_limit is only used when corrector=:iterative and is " *
                  "ignored for corrector=:$(corrector)."
        end

        # dedup_revcomp is now wired into the qualmer arm too (td-47di): the
        # quality-aware find_contigs_next calls in _qualmer_graph_to_assembly pass
        # rc_aware=config.dedup_revcomp, matching the k-mer arm, so it is NO LONGER
        # ignored on the quality path. The remaining efficiency modes
        # (compact_unitigs / memory_profile) are still only implemented on the
        # non-quality k-mer path (_assemble_kmer_graph); FASTQ input auto-sets
        # use_quality_scores=true, which dispatches to the qualmer arm and silently
        # ignores them. Warn so a caller opting in on quality data is not left
        # believing those flags took effect.
        if use_quality_scores &&
           (compact_unitigs || memory_profile != :full)
            @warn "Efficiency modes (compact_unitigs / memory_profile) are only " *
                  "implemented on the non-quality k-mer path and are ignored on " *
                  "the quality/qualmer path. Set use_quality_scores=false to use them."
        end

        # Validation: output_dir, when supplied, must be a non-empty path. An empty
        # string is a footgun — it takes the persist branch (only `nothing` is
        # ephemeral) and `joinpath("", "corrected.fastq")` silently writes into the
        # process cwd, the exact stray-file behavior the ephemeral path avoids.
        if output_dir !== nothing && isempty(output_dir)
            error("output_dir must be a non-empty directory path (got \"\"); " *
                  "pass nothing for the ephemeral tempfile behavior.")
        end
        # output_dir only affects the corrector=:iterative Stage-1 handoff; warn
        # rather than silently ignore it on other paths (mirrors the skip_solid /
        # efficiency-mode warnings above).
        if output_dir !== nothing && corrector != :iterative
            @warn "output_dir is only used by corrector=:iterative (the Stage-1 " *
                  "corrected-FASTQ handoff) and is ignored for corrector=:$(corrector)."
        end

        # Validation: Stage-2 layout selector (hybrid-OLC route (a), td-yymj).
        if !(layout in _VALID_LAYOUTS)
            error("layout must be :native or :olc, got :$(layout)")
        end
        # Read-type <-> tool taxonomy from the SINGLE source of truth (_olc_taxonomy).
        # sequencing_tech is the read-type proxy: short-read techs run short-read
        # layout assemblers, long-read techs run long-read assemblers (design doc
        # "Read-type mapping"). Both arms are wired (short-read td-yymj, long-read
        # td-wvto).
        _tax = _olc_taxonomy()
        _valid_olc_tools = (:auto, _tax.short_read_tools..., _tax.long_read_tools...)
        if layout == :olc
            if olc_tool == :hifiasm && sequencing_tech == :pacbio
                @warn "sequencing_tech=:pacbio is deprecated for hifiasm; " *
                      "normalizing this legacy contract to :pacbio_hifi. " *
                      "Pass :pacbio_hifi explicitly."
                sequencing_tech = :pacbio_hifi
            end
            # An OLC layout with no correction is just the plain external assembler,
            # reachable via the wrapper directly — the route exists to compose Stage-1
            # correction with external layout, so it requires the corrector.
            if corrector != :iterative
                error("layout=:olc requires corrector=:iterative (the hybrid-OLC " *
                      "route hands Stage-1-corrected reads to an external assembler); " *
                      "got corrector=:$(corrector).")
            end
            if !(olc_tool in _valid_olc_tools)
                error("olc_tool must be one of $(_valid_olc_tools), got :$(olc_tool)")
            end
            is_short = sequencing_tech in _tax.short_read_techs
            if olc_tool == :auto
                # :auto always resolves to a WIRED tool (short-read tech → :megahit,
                # long-read tech → :flye), so no rejection is needed here.
                nothing
            elseif olc_tool in _tax.short_read_tools
                is_short || error("olc_tool=:$(olc_tool) is a short-read assembler but " *
                      "sequencing_tech=:$(sequencing_tech) is a long-read tech; pair a short-read " *
                      "tool with a short-read tech.")
            elseif olc_tool in _tax.long_read_tools
                sequencing_tech in _tax.long_read_techs ||
                    error("olc_tool=:$(olc_tool) is a " *
                          "long-read assembler but sequencing_tech=:$(sequencing_tech) is a short-read " *
                          "tech; pair a long-read tool with a long-read profile.")
                # hifiasm assembles PacBio HiFi reads specifically. The legacy
                # :pacbio symbol is CLR-like elsewhere, so it must not cross this
                # exact chemistry boundary.
                if olc_tool == :hifiasm && sequencing_tech != :pacbio_hifi
                    error("olc_tool=:hifiasm assembles PacBio HiFi reads; " *
                          "sequencing_tech=:$(sequencing_tech) is not HiFi. " *
                          "Use :pacbio_hifi, or select " *
                          ":flye/:canu for other long reads.")
                end
                # canu requires an estimated genome size (the wrapper has no default).
                if olc_tool == :canu && !haskey(olc_options, :genome_size)
                    error("olc_tool=:canu requires an estimated genome size; pass it via " *
                          "olc_options=(; genome_size=\"5m\").")
                end
            end
            # Reserved-key guard: olc_options is splatted into the wrapper, so a key
            # that collides with a route-managed keyword would redirect the assembler
            # (wrong output dir → broken cleanup + megahit's recursive rm; wrong fastq
            # → bypasses the Stage-1 corrected handoff). Reject those keys up front.
            _reserved_olc_keys = (:fastq1, :fastq2, :fastq, :outdir, :out_dir,
                :executor, :read_type)
            for _k in keys(olc_options)
                _k in _reserved_olc_keys && error("olc_options key :$(_k) is managed by " *
                      "the hybrid-OLC route and cannot be overridden; drop it from olc_options.")
            end
            # metaSPAdes targets PAIRED-END libraries; the hybrid-OLC route emits a
            # SINGLE corrected FASTQ (single-end), which metaSPAdes rejects at runtime.
            # Keep it selectable (paired-end support is a follow-on) but warn loudly —
            # :megahit is the single-end-robust short-read default.
            if olc_tool == :metaspades
                @warn "olc_tool=:metaspades expects paired-end reads, but the hybrid-OLC " *
                      "route feeds a single corrected FASTQ (single-end); metaSPAdes will " *
                      "likely fail at runtime. Use :megahit for the single-end short-read arm."
            end
        elseif olc_tool != :auto || !isempty(olc_options)
            # Discoverability: olc_tool/olc_options are inert unless layout=:olc
            # (mirrors the output_dir / skip_solid / efficiency-mode warnings above).
            @warn "olc_tool / olc_options are only used when layout=:olc and are " *
                  "ignored for layout=:$(layout)."
        end

        new(
            k,
            min_overlap,
            sequence_type,
            graph_mode,
            error_rate,
            min_coverage,
            use_quality_scores,
            polish_iterations,
            bubble_resolution,
            repeat_resolution,
            verbose,
            tda,
            effective_dedup_revcomp,
            compact_unitigs,
            memory_profile,
            effective_qualmer_prefilter_min_count,
            effective_qualmer_memory_profile,
            corrector,
            effective_skip_solid,
            effective_strategy,
            token_sequences,
            graph_cleanup,
            output_dir,
            sequencing_tech,
            layout,
            olc_tool,
            olc_options,
            traversal_weighting,
            traversal_min_quality,
            reassembly_k_policy,
            corrector_memory_limit === nothing ? nothing : Int(corrector_memory_limit)
        )
    end
end

"""
Common supertype for paired-short plus long-read assembly workflow configs.

These configs are deliberately separate from `AssemblyConfig`: the existing
single-read-set route has a one-FASTQ contract, whereas these workflows correct
three inputs independently and dispatch them through a sibling multi-input
adapter.
"""
abstract type AbstractPairedShortLongAssemblyConfig end

const _DEFAULT_MULTI_INPUT_SNAPSHOT_BYTE_CEILING = 1_000_000_000_000

const _HYBRID_CORRECTION_RESERVED_KEYS = (
    :corrector,
    :layout,
    :sequencing_tech,
    :output_dir,
    :olc_tool,
    :olc_options,
)

const _HYBRID_CORRECTION_ALLOWED_KEYS = (
    :k,
    :graph_mode,
    :verbose,
    :qualmer_prefilter_min_count,
    :strategy,
)

const _UNICYCLER_HYBRID_ASSEMBLER_ALLOWED_KEYS = (
    :spades_options,
    :kmers,
    :conda_runner,
    :environment_prefix,
)

const _AUTOCYCLER_POLISH_ASSEMBLER_ALLOWED_KEYS = (
    :conda_runner,
    :environment_prefix,
)

function _reject_route_managed_options(
        options::NamedTuple,
        reserved::Tuple,
        label::AbstractString,
)::Nothing
    for key in keys(options)
        if key in reserved
            throw(ArgumentError(
                "$(label) option :$(key) is managed by the multi-input route " *
                "and cannot be overridden.",
            ))
        end
    end
    return nothing
end

function _reject_unsupported_hybrid_options(
        options::NamedTuple,
        allowed::Tuple,
        label::AbstractString,
)::Nothing
    for key in keys(options)
        if !(key in allowed)
            throw(ArgumentError(
                "$(label) option :$(key) is unsupported. Supported options " *
                "are $(allowed).",
            ))
        end
    end
    return nothing
end

function _validate_hybrid_option_value(
        options::NamedTuple,
        key::Symbol,
        predicate::Function,
        expected::AbstractString,
        label::AbstractString,
)::Nothing
    key in keys(options) || return nothing
    value = getproperty(options, key)
    predicate(value) || throw(ArgumentError(
        "$(label) option :$(key) must be $(expected), got " *
        "$(typeof(value)).",
    ))
    return nothing
end

function _validate_hybrid_correction_option_shapes(
        correction_options::NamedTuple,
        short_read_tech::Symbol,
        long_read_tech::Symbol,
)::Nothing
    for (label, technology) in (
            (:short_r1, short_read_tech),
            (:short_r2, short_read_tech),
            (:long_reads, long_read_tech),
    )
        try
            AssemblyConfig(;
                correction_options...,
                corrector = :iterative,
                sequencing_tech = technology,
                layout = :native,
                output_dir = nothing,
            )
        catch caught
            caught isa InterruptException && rethrow()
            throw(ArgumentError(
                "correction_options are invalid for $(label) " *
                "technology=:$(technology): $(sprint(showerror, caught))",
            ))
        end
    end
    return nothing
end

function _validate_unicycler_hybrid_assembler_option_shapes(
        assembler_options::NamedTuple,
)::Nothing
    for key in (:spades_options, :kmers)
        _validate_hybrid_option_value(
            assembler_options,
            key,
            value -> value === nothing || value isa String,
            "nothing or String",
            "Unicycler",
        )
    end
    _validate_hybrid_option_value(
        assembler_options,
        :conda_runner,
        value -> value isa AbstractString && !isempty(strip(value)),
        "a non-empty AbstractString",
        "Unicycler",
    )
    _validate_hybrid_option_value(
        assembler_options,
        :environment_prefix,
        value -> value === nothing ||
                 (value isa AbstractString && !isempty(strip(value))),
        "nothing or a non-empty AbstractString",
        "Unicycler",
    )
    return nothing
end

function _validate_autocycler_polish_assembler_option_shapes(
        assembler_options::NamedTuple,
)::Nothing
    _validate_hybrid_option_value(
        assembler_options,
        :conda_runner,
        value -> value isa AbstractString && !isempty(strip(value)),
        "a non-empty AbstractString",
        "Autocycler-polished",
    )
    _validate_hybrid_option_value(
        assembler_options,
        :environment_prefix,
        value -> value === nothing ||
                 (value isa AbstractString && !isempty(strip(value))),
        "nothing or a non-empty AbstractString",
        "Autocycler-polished",
    )
    return nothing
end

function _validate_hybrid_technology(
        technology::Symbol,
        allowed::Tuple,
        label::AbstractString,
)::Nothing
    if !(technology in allowed)
        throw(ArgumentError(
            "$(label) must be one of $(allowed), got :$(technology).",
        ))
    end
    return nothing
end

function _validate_hybrid_output_dir(
        output_dir::Union{Nothing, AbstractString},
)::Union{Nothing, String}
    if output_dir === nothing
        return nothing
    end
    isempty(strip(output_dir)) && throw(ArgumentError(
        "output_dir must be a non-empty path; pass nothing for ephemeral output.",
    ))
    return String(output_dir)
end

"""
Configuration for independently corrected paired short reads plus long reads,
assembled with Unicycler. `input_snapshot_byte_ceiling` bounds cumulative
workflow-owned source and correction-output copies across the complete
high-level lifecycle; exhaustion fails before the next correction or assembler
side effect. Exact identity-bound cleanup of workflow-owned partial snapshots
is attempted; cleanup failures are fail-loud and may retain or report evidence.
The child consumes those already-bound corrected snapshots directly, so child-
spool and scheduler-only keywords are unsupported here. Route-owned input/
output/thread keywords are rejected.
"""
struct UnicyclerHybridConfig{
        CorrectionOptions<:NamedTuple,
        AssemblerOptions<:NamedTuple,
} <: AbstractPairedShortLongAssemblyConfig
    short_read_tech::Symbol
    long_read_tech::Symbol
    correction_options::CorrectionOptions
    assembler_options::AssemblerOptions
    output_dir::Union{Nothing, String}
    threads::Int
    input_snapshot_byte_ceiling::Int

    function UnicyclerHybridConfig(;
            short_read_tech::Symbol = :illumina,
            long_read_tech::Symbol = :nanopore,
            correction_options::NamedTuple = (; k = 13, strategy = :scalable),
            assembler_options::NamedTuple = (;),
            output_dir::Union{Nothing, AbstractString} = nothing,
            threads::Int = Mycelia.get_default_threads(),
            input_snapshot_byte_ceiling::Integer =
                _DEFAULT_MULTI_INPUT_SNAPSHOT_BYTE_CEILING,
    )
        _validate_hybrid_technology(
            short_read_tech,
            _olc_taxonomy().short_read_techs,
            "short_read_tech",
        )
        _validate_hybrid_technology(
            long_read_tech,
            _olc_taxonomy().long_read_techs,
            "long_read_tech",
        )
        _reject_route_managed_options(
            correction_options,
            _HYBRID_CORRECTION_RESERVED_KEYS,
            "correction",
        )
        _reject_route_managed_options(
            assembler_options,
            (:short_1, :short_2, :long_reads, :outdir, :threads, :executor),
            "Unicycler",
        )
        _reject_unsupported_hybrid_options(
            correction_options,
            _HYBRID_CORRECTION_ALLOWED_KEYS,
            "correction",
        )
        _reject_unsupported_hybrid_options(
            assembler_options,
            _UNICYCLER_HYBRID_ASSEMBLER_ALLOWED_KEYS,
            "Unicycler",
        )
        normalized_long_read_tech = long_read_tech == :pacbio ?
                                    :pacbio_clr : long_read_tech
        _validate_hybrid_correction_option_shapes(
            correction_options,
            short_read_tech,
            normalized_long_read_tech,
        )
        _validate_unicycler_hybrid_assembler_option_shapes(assembler_options)
        threads > 0 || throw(ArgumentError("threads must be positive, got $(threads)."))
        input_snapshot_byte_ceiling > 0 || throw(ArgumentError(
            "input_snapshot_byte_ceiling must be positive, got " *
            "$(input_snapshot_byte_ceiling).",
        ))
        input_snapshot_byte_ceiling <= typemax(Int) || throw(ArgumentError(
            "input_snapshot_byte_ceiling exceeds the platform Int range.",
        ))
        return new{
            typeof(correction_options),
            typeof(assembler_options),
        }(
            short_read_tech,
            long_read_tech,
            correction_options,
            assembler_options,
            _validate_hybrid_output_dir(output_dir),
            threads,
            Int(input_snapshot_byte_ceiling),
        )
    end
end

"""
Configuration for a corrected long-read Autocycler consensus followed by
paired-short Polypolish and careful Pypolca polishing.

`autocycler_read_type` controls both the upstream assembler chemistry and the
long-read correction chemistry route. In particular, PacBio CLR and HiFi never
share a correction model. Correction emissions remain FASTQ-quality driven;
the technology profile selects whether indel moves are enabled and their rates.
`input_snapshot_byte_ceiling` bounds cumulative workflow-owned snapshots.
The child consumes the workflow-owned corrected snapshots directly;
child-spool keywords are therefore unsupported here. Route-owned input,
chemistry, concurrency, and output keywords remain rejected.
"""
struct AutocyclerPolishConfig{
        CorrectionOptions<:NamedTuple,
        AssemblerOptions<:NamedTuple,
} <: AbstractPairedShortLongAssemblyConfig
    short_read_tech::Symbol
    long_read_tech::Symbol
    autocycler_read_type::Symbol
    correction_options::CorrectionOptions
    assembler_options::AssemblerOptions
    output_dir::Union{Nothing, String}
    threads::Int
    jobs::Int
    polypolish_careful::Bool
    keep_intermediates::Bool
    input_snapshot_byte_ceiling::Int

    function AutocyclerPolishConfig(;
            short_read_tech::Symbol = :illumina,
            long_read_tech::Symbol = :nanopore,
            autocycler_read_type::Union{Nothing, Symbol} = nothing,
            correction_options::NamedTuple = (; k = 13, strategy = :scalable),
            assembler_options::NamedTuple = (;),
            output_dir::Union{Nothing, AbstractString} = nothing,
            threads::Int = Mycelia.get_default_threads(),
            jobs::Int = 1,
            polypolish_careful::Bool = true,
            keep_intermediates::Bool = false,
            input_snapshot_byte_ceiling::Integer =
                _DEFAULT_MULTI_INPUT_SNAPSHOT_BYTE_CEILING,
    )
        _validate_hybrid_technology(
            short_read_tech,
            _olc_taxonomy().short_read_techs,
            "short_read_tech",
        )
        _validate_hybrid_technology(
            long_read_tech,
            _olc_taxonomy().long_read_techs,
            "long_read_tech",
        )
        resolved_read_type = if autocycler_read_type === nothing
            if long_read_tech == :nanopore
                :ont_r10
            elseif long_read_tech in (:pacbio, :pacbio_clr)
                :pacbio_clr
            else
                :pacbio_hifi
            end
        else
            autocycler_read_type
        end
        valid_read_types = (:ont_r9, :ont_r10, :pacbio_clr, :pacbio_hifi)
        resolved_read_type in valid_read_types || throw(ArgumentError(
            "autocycler_read_type must be one of $(valid_read_types), got " *
            ":$(resolved_read_type).",
        ))
        compatible = if long_read_tech == :nanopore
            resolved_read_type in (:ont_r9, :ont_r10)
        elseif long_read_tech in (:pacbio, :pacbio_clr)
            resolved_read_type == :pacbio_clr
        elseif long_read_tech == :pacbio_hifi
            resolved_read_type == :pacbio_hifi
        end
        compatible || throw(ArgumentError(
            "autocycler_read_type=:$(resolved_read_type) is incompatible with " *
            "long_read_tech=:$(long_read_tech).",
        ))
        _reject_route_managed_options(
            correction_options,
            _HYBRID_CORRECTION_RESERVED_KEYS,
            "correction",
        )
        _reject_route_managed_options(
            assembler_options,
            (
                :long_reads,
                :short_reads_1,
                :short_reads_2,
                :out_dir,
                :threads,
                :jobs,
                :read_type,
                :polypolish_careful,
                :keep_intermediates,
            ),
            "Autocycler-polished",
        )
        _reject_unsupported_hybrid_options(
            correction_options,
            _HYBRID_CORRECTION_ALLOWED_KEYS,
            "correction",
        )
        _reject_unsupported_hybrid_options(
            assembler_options,
            _AUTOCYCLER_POLISH_ASSEMBLER_ALLOWED_KEYS,
            "Autocycler-polished",
        )
        long_read_correction_tech = if resolved_read_type in (:ont_r9, :ont_r10)
            :nanopore
        elseif resolved_read_type == :pacbio_clr
            :pacbio_clr
        else
            :pacbio_hifi
        end
        _validate_hybrid_correction_option_shapes(
            correction_options,
            short_read_tech,
            long_read_correction_tech,
        )
        _validate_autocycler_polish_assembler_option_shapes(assembler_options)
        threads > 0 || throw(ArgumentError("threads must be positive, got $(threads)."))
        jobs > 0 || throw(ArgumentError("jobs must be positive, got $(jobs)."))
        input_snapshot_byte_ceiling > 0 || throw(ArgumentError(
            "input_snapshot_byte_ceiling must be positive, got " *
            "$(input_snapshot_byte_ceiling).",
        ))
        input_snapshot_byte_ceiling <= typemax(Int) || throw(ArgumentError(
            "input_snapshot_byte_ceiling exceeds the platform Int range.",
        ))
        normalized_output_dir = _validate_hybrid_output_dir(output_dir)
        if keep_intermediates && normalized_output_dir === nothing
            throw(ArgumentError(
                "keep_intermediates=true requires a persistent output_dir.",
            ))
        end
        return new{
            typeof(correction_options),
            typeof(assembler_options),
        }(
            short_read_tech,
            long_read_tech,
            resolved_read_type,
            correction_options,
            assembler_options,
            normalized_output_dir,
            threads,
            jobs,
            polypolish_careful,
            keep_intermediates,
            Int(input_snapshot_byte_ceiling),
        )
    end
end

"""
Assembly result structure containing contigs and metadata.
"""
struct AssemblyResult
    contigs::Vector{String}             # Final assembled contigs
    contig_names::Vector{String}        # Contig identifiers
    graph::Union{Nothing, MetaGraphsNext.MetaGraph}  # Complete assembly graph (optional)
    simplified_graph::Union{Nothing, MetaGraphsNext.MetaGraph}  # Simplified graph with collapsed paths
    paths::Dict{String, Vector}         # Path mappings for GFA P-lines (path_id -> vertex_sequence)
    assembly_stats::Dict{String, Any}   # Assembly statistics and metrics
    fastq_contigs::Vector{FASTX.FASTQ.Record}  # Quality-aware contigs (FASTQ format)
    gfa_compatible::Bool                # Whether graph structure is valid for GFA export

    function AssemblyResult(contigs::Vector{String}, contig_names::Vector{String};
            graph = nothing, simplified_graph = nothing, paths = Dict{String, Vector}(),
            assembly_stats = Dict{String, Any}(), fastq_contigs = FASTX.FASTQ.Record[],
            gfa_compatible = true)
        new(contigs, contig_names, graph, simplified_graph,
            paths, assembly_stats, fastq_contigs, gfa_compatible)
    end
end

"""
    get_fastq_contigs(result::AssemblyResult) -> Vector{FASTX.FASTQ.Record}

Extract quality-aware FASTQ contigs from assembly result if available.
Returns empty vector if no quality information was preserved during assembly.
"""
function get_fastq_contigs(result::AssemblyResult)
    return result.fastq_contigs
end

"""
    has_quality_information(result::AssemblyResult) -> Bool

Check if the assembly result preserves quality information from the original reads.
"""
function has_quality_information(result::AssemblyResult)
    return !isempty(result.fastq_contigs) &&
           get(result.assembly_stats, "quality_preserved", false)
end

"""
    write_fastq_contigs(result::AssemblyResult, output_file::String)

Write quality-aware contigs to a FASTQ file if quality information is available.
"""
function write_fastq_contigs(result::AssemblyResult, output_file::String)
    if !has_quality_information(result)
        error("Assembly result does not contain quality information")
    end

    FASTX.FASTQ.Writer(open(output_file, "w")) do writer
        for record in result.fastq_contigs
            write(writer, record)
        end
    end

    @info "Quality-aware contigs written to $(output_file)"
    return output_file
end

"""
    write_gfa(result::AssemblyResult, output_file::String)

Write assembly result to GFA (Graphical Fragment Assembly) format.
Exports both graph topology and path information leveraging existing infrastructure.
"""
function write_gfa(result::AssemblyResult, output_file::String)
    if isnothing(result.graph)
        error("AssemblyResult contains no graph - cannot write GFA format")
    end

    if !result.gfa_compatible
        @warn "AssemblyResult is marked as not GFA compatible - output may be invalid"
    end

    # Use the simplified graph if available, otherwise the full graph
    graph_to_write = isnothing(result.simplified_graph) ? result.graph :
                     result.simplified_graph

    # Write base GFA structure using existing function
    Rhizomorph.write_gfa_next(graph_to_write, output_file)

    # Append path information if available
    if !isempty(result.paths)
        _append_gfa_paths(output_file, result.paths, result.contigs, result.contig_names)
    end

    @info "Assembly written to GFA format: $(output_file)"
    return output_file
end

"""
    save_assembly(result::AssemblyResult, output_file::String)

Save complete assembly result using robust JLD2 serialization.
"""
function save_assembly(result::AssemblyResult, output_file::String)
    Mycelia.JLD2.save(output_file, "assembly_result", result)
    @info "Assembly saved to $(output_file)"
    return output_file
end

"""
    load_assembly(input_file::String) -> AssemblyResult

Load complete assembly result from JLD2 file.
"""
function load_assembly(input_file::String)
    return Mycelia.JLD2.load(input_file, "assembly_result")
end

"""
    has_graph_structure(result::AssemblyResult) -> Bool

Check if assembly result contains graph structure information.
"""
has_graph_structure(result::AssemblyResult) = !isnothing(result.graph)

"""
    has_simplified_graph(result::AssemblyResult) -> Bool

Check if assembly result contains simplified graph with collapsed paths.
"""
has_simplified_graph(result::AssemblyResult) = !isnothing(result.simplified_graph)

"""
    has_paths(result::AssemblyResult) -> Bool

Check if assembly result contains path mapping information.
"""
has_paths(result::AssemblyResult) = !isempty(result.paths)

"""
    validate_assembly_structure(result::AssemblyResult) -> Dict{String, Any}

Validate the internal consistency of an AssemblyResult structure.
Returns validation report complementing the existing validate_assembly function.
"""
function validate_assembly_structure(result::AssemblyResult)
    report = Dict{String, Any}(
        "valid" => true,
        "issues" => String[],
        "warnings" => String[]
    )

    # Check contig/name consistency
    if length(result.contigs) != length(result.contig_names)
        push!(report["issues"], "Contigs and contig_names have different lengths")
        report["valid"] = false
    end

    # Check graph consistency if present
    if !isnothing(result.graph) && !isnothing(result.simplified_graph)
        if typeof(result.graph) != typeof(result.simplified_graph)
            push!(report["warnings"], "Graph and simplified_graph have different types")
        end
    end

    # Check path consistency
    if !isempty(result.paths) && isnothing(result.graph)
        push!(report["warnings"], "Paths provided but no graph structure available")
    end

    # Check GFA compatibility
    if result.gfa_compatible && isnothing(result.graph)
        push!(report["issues"], "Marked as GFA compatible but no graph structure")
        report["valid"] = false
    end

    return report
end

"""
    _append_gfa_paths(gfa_file::String, paths::Dict{String, Vector}, contigs::Vector{String}, contig_names::Vector{String})

Append path information to an existing GFA file.
Adds GFA P-lines (path lines) that describe walks through the graph corresponding to assembled contigs.
"""
function _append_gfa_paths(gfa_file::String, paths::Dict{String, Vector},
        contigs::Vector{String}, contig_names::Vector{String})
    open(gfa_file, "a") do io
        println(io, "# Path information for assembled contigs")

        for (i, contig_name) in enumerate(contig_names)
            if haskey(paths, contig_name) && i <= length(contigs)
                path_vertices = paths[contig_name]
                if !isempty(path_vertices)
                    # Format: P <path_name> <vertex_list> <overlaps>
                    vertex_list = join(string.(path_vertices) .* "+", ",")
                    overlaps = repeat("*,", length(path_vertices) - 1) * "*"  # Default overlaps
                    println(io, "P\t$(contig_name)\t$(vertex_list)\t$(overlaps)")
                end
            end
        end
    end
end

function _log_info(config::AssemblyConfig, msg, args...)
    if config.verbose
        @info msg args...
    end
    return nothing
end

"""
Auto-configure assembly based on input type and parameters.
"""
function _auto_configure_assembly(
        reads; k = nothing, min_overlap = nothing, graph_mode = nothing, kwargs...)
    # Detect input format and sequence type
    sequence_type = _detect_sequence_type(reads)

    # Determine if quality scores are available
    use_quality_scores = all(r -> r isa FASTX.FASTQ.Record, reads)

    # Auto-detect graph mode if not specified
    if graph_mode === nothing
        graph_mode = if sequence_type <: BioSequences.LongAA || sequence_type == String
            SingleStrand  # AA and strings can only be single strand
        else
            DoubleStrand  # DNA/RNA default to double strand
        end
    end

    # Create config with detected parameters
    return AssemblyConfig(;
        k = k,
        min_overlap = min_overlap,
        sequence_type = sequence_type,
        graph_mode = graph_mode,
        use_quality_scores = use_quality_scores,
        kwargs...
    )
end

"""
    assemble_genome(reads; k=31, kwargs...) -> AssemblyResult
    assemble_genome(reads, config::AssemblyConfig) -> AssemblyResult

Unified genome assembly interface with auto-detection and type-stable dispatch.

# Auto-Detection Convenience Method
```julia
# Auto-detect sequence type and format, use k-mer approach
result = Mycelia.Rhizomorph.assemble_genome(fasta_records; k=25)

# Auto-detect sequence type and format, use overlap approach
result = Mycelia.Rhizomorph.assemble_genome(fasta_records; min_overlap=100)

# Override auto-detected parameters
result = Mycelia.Rhizomorph.assemble_genome(reads; k=31, graph_mode=Mycelia.Rhizomorph.SingleStrand, error_rate=0.005)
```

# Type-Stable Direct Method
```julia
# Explicit configuration for maximum performance
config = Mycelia.Rhizomorph.AssemblyConfig(k=25, sequence_type=BioSequences.LongDNA{4},
                                           graph_mode=Mycelia.Rhizomorph.DoubleStrand, use_quality_scores=true)
result = Mycelia.Rhizomorph.assemble_genome(reads, config)
```

# Arguments
- `reads`: Vector of FASTA/FASTQ records or file paths
- `config`: Assembly configuration (for type-stable version)

# Keyword Arguments (auto-detection version)
- `k`: k-mer size (mutually exclusive with min_overlap)
- `min_overlap`: Minimum overlap length (mutually exclusive with k)
- `graph_mode`: Mycelia.Rhizomorph.SingleStrand or Mycelia.Rhizomorph.DoubleStrand (auto-detected if not specified)
- `corrector`: `:none` (default, single-k from uncorrected reads) or `:iterative`
  (route through the iterative maximum-likelihood read corrector before assembly)
- `strategy`: iterative-corrector scheduling tier. The default `:scalable` tier
  uses a sparse three-rung ladder and applies the score-free branching/frontier
  runtime classifier to each eligible hard window. Affordable windows are
  admitted to pair-HMM decoding on the raw graph or a privately cleaned rescue
  copy; rejected windows retain the bounded substitution-only decode when its
  measured raw+weighted graph footprint fits the configured memory ceiling.
  Otherwise the pass fails closed and records the memory gate. `:exhaustive`
  selects explicit `:unrestricted` indel scheduling: it bypasses frontier
  admission and its private rescue cleaning, uses an exact unbounded Viterbi
  beam, and can exhaust memory on large or highly branching inputs.
- `sequencing_tech`: exact error-profile intent driving iterative correction; only
  consulted when `corrector=:iterative`. Default `:illumina` is substitution-only
  and preserves the pre-wiring oracle. `:nanopore`, `:pacbio_clr`, and legacy
  `:pacbio` request indel-aware pair-HMM correction; `:pacbio_hifi` and `:ultima`
  remain substitution-only. A profile with indels records intent
  (`assembly_stats["indel_moves"] == true`), not proof that a pair-HMM decode ran
  or used a gap move; runtime admission and engagement are reported separately in
  the indel telemetry below.
- `error_rate`, `min_coverage`, etc.: Assembly parameters

# Returns
- `AssemblyResult`: Structure containing contigs, names, and assembly metadata

# Details
This interface automatically:
1. **Detects sequence type**: DNA, RNA, AA, or String from input
2. **Chooses assembly method**: k-mer vs overlap-based on parameters
3. **Validates compatibility**: AA/String sequences -> SingleStrand only
4. **Dispatches optimally**: Based on input type and quality scores

For an iterative correction, `assembly_stats["indel_rung_telemetry"]` contains
one row per actual k-rung iteration. Its counters have the following meanings:

- `requested`: eligible hard windows requesting pair-HMM service under
  `:scalable`, or non-skipped reads under `:unrestricted` semantics.
- `attempted`: pair-HMM kernel calls actually entered after scheduling.
- `completed`: full, nontruncated, trace-valid pair-HMM decodes.
- `truncated`: pair-HMM calls that did not produce a full trace-valid completion
  (decoded prefix, valid no-path, malformed result, or post-dispatch failure).
  These are rejected before correction or soft-EM side effects.
- `engaged`: completed traces containing at least one insertion or deletion move.

Every attempted call is exactly one `completed` or `truncated` outcome.
`trace_contract_errors` is an orthogonal contract-failure flag, not another
terminal outcome. It can accompany a malformed/failed truncated call or a
completed kernel decode that is later rejected by the window-splice contract,
and must not be added to the terminal counters.

The aggregate `indel_requested`, `indel_attempted`, `indel_completed`,
`indel_truncated`, and `indel_engaged` fields sum those counters over all rows.
In particular, selecting `sequencing_tech=:nanopore`, `:pacbio_clr`, or legacy
`:pacbio` does not imply
`engaged > 0`: admission may reject every scalable window, or completed traces
may remain substitution-only. Frontier metric samples are intentionally empty
under `strategy=:exhaustive` because its `:unrestricted` semantics bypass the
classifier entirely.

**Method Selection Logic:**
- String input + k -> N-gram graph
- String input + min_overlap -> String graph
- BioSequence input + k + quality -> Qualmer graph
- BioSequence input + k -> K-mer graph
- BioSequence input + min_overlap + quality -> Quality BioSequence graph
- BioSequence input + min_overlap -> BioSequence graph
"""
function assemble_genome(reads; kwargs...)
    # Auto-detect configuration and dispatch to type-stable version
    config = _auto_configure_assembly(reads; kwargs...)
    return assemble_genome(reads, config)
end

"""
Type-stable main assembly function that dispatches based on configuration.
"""
function assemble_genome(reads, config::AssemblyConfig)
    # Opt-in read-correction front-end. The default (corrector=:none) falls
    # through to the byte-identical single-k pipeline below; only an explicit
    # corrector=:iterative diverts to the iterative+skip corrector.
    if config.corrector == :iterative
        # Stage-2 layout selector (hybrid-OLC route (a), td-yymj). :olc diverts the
        # Stage-1-corrected reads to an external OLC assembler; :native (default)
        # keeps the graph-HMM re-assembly. The constructor guarantees layout=:olc
        # implies corrector=:iterative, so this branch is only reachable here.
        if config.layout == :olc
            return _assemble_hybrid_olc(reads, config)
        end
        return _assemble_with_iterative_corrector(reads, config)
    end

    # Token-graph route. When the caller supplies pre-tokenized sequences, the
    # tokens ARE the input and `reads` is ignored — token assembly is driven by
    # config.token_sequences, not by loaded read observations. SingleStrand only
    # (enforced in the AssemblyConfig constructor).
    if config.token_sequences !== nothing
        _log_info(config, "Routing to token graph assembly (token_sequences supplied)")
        return _assemble_token_graph(config.token_sequences, config)
    end

    _log_info(config, "Starting unified genome assembly", config.sequence_type,
        config.graph_mode, config.k, config.min_overlap)

    # Phase 1: Load and validate input
    observations = _prepare_observations(reads)
    _log_info(config, "Loaded $(length(observations)) sequence observations")

    # Phase 2: Type-stable dispatch based on config parameters
    result = if config.sequence_type == String
        if config.k !== nothing
            _assemble_ngram_graph(observations, config)  # N-gram
        else
            _assemble_string_graph(observations, config)  # String graph (overlap-based)
        end
    elseif config.sequence_type <: BioSequences.BioSequence
        if config.use_quality_scores
            if config.k !== nothing
                _assemble_qualmer_graph(observations, config)  # Qualmer
            else
                _assemble_quality_biosequence_graph(observations, config)  # Quality overlap-based
            end
        else
            if config.k !== nothing
                _assemble_kmer_graph(observations, config)  # K-mer
            else
                _assemble_biosequence_graph(observations, config)  # BioSequence overlap-based
            end
        end
    else
        throw(ArgumentError("Unsupported sequence type: $(config.sequence_type)"))
    end

    _log_info(config, "Assembly completed: $(length(result.contigs)) contigs generated")
    return result
end

"""
Write assembly input `reads` to a FASTQ file at `path` for the iterative
corrector, which consumes a FASTQ file path. Handles FASTQ records (written
verbatim), FASTA records and file paths (assigned a placeholder max quality,
since the corrector requires per-base quality strings).
"""
function _write_reads_to_fastq(reads, path::String)
    _placeholder_qual(n) = repeat("I", n)  # Phred+33 'I' == Q40
    placeholder_used = Ref(false)
    open(path, "w") do io
        writer = FASTX.FASTQ.Writer(io)
        if reads isa AbstractVector{<:AbstractString}
            for file_path in reads
                reader = Mycelia.open_fastx(file_path)
                try
                    for record in reader
                        if record isa FASTX.FASTQ.Record
                            write(writer, record)
                        elseif record isa FASTX.FASTA.Record
                            seq = FASTX.FASTA.sequence(String, record)
                            placeholder_used[] = true
                            write(writer,
                                FASTX.FASTQ.Record(
                                    FASTX.FASTA.identifier(record), seq,
                                    _placeholder_qual(length(seq))))
                        else
                            error("Unsupported read type for iterative corrector: " *
                                  "$(typeof(record))")
                        end
                    end
                finally
                    close(reader)
                end
            end
        else
            for record in reads
                if record isa FASTX.FASTQ.Record
                    write(writer, record)
                elseif record isa FASTX.FASTA.Record
                    seq = FASTX.FASTA.sequence(String, record)
                    placeholder_used[] = true
                    write(writer,
                        FASTX.FASTQ.Record(
                            FASTX.FASTA.identifier(record), seq, _placeholder_qual(length(seq))))
                else
                    error("Unsupported read type for iterative corrector: $(typeof(record))")
                end
            end
        end
        close(writer)
    end
    if placeholder_used[]
        @warn "corrector=:iterative: input lacked per-base quality (FASTA / quality-less); " *
              "assigned placeholder Q40. The corrector's quality model is degenerate (uniform) " *
              "for these reads — its decisions become coverage-driven only."
    end
    return path
end

"""
    _corrector_strategy_knobs(strategy::Symbol) -> NamedTuple

Map a corrector `strategy` tier onto the concrete engine knobs threaded into
`Mycelia.mycelia_iterative_assemble` (td-fuo8). Pure + side-effect-free so the
routing can be unit-tested without running the (slow) corrector.

- `:scalable` — coarse LoRMA-style 3-rung k-ladder, a low (2) iteration cap,
  skip-solid volume reduction, Stage 0 cheap k-mer-spectrum correction (td-bjnt,
  linear single-substitution fix before the decode), hard-read gating (Stage 3,
  now narrowed to bubble/repeat vertices only), soft-EM v2 competing-path
  responsibilities plus an M-step support floor (Stage 2),
  branching/frontier-budgeted indel scheduling, the size-aware
  auto-beam (`beam_width=nothing`), and
  `graph_mode=:doublestrand` (td-nt69 — canonical was over-constrained by the skip
  machinery and was the cause of the quality gap; the skip/classification is
  coverage-based and mode-agnostic).
- `:exhaustive` — maximum-sensitivity EXACT-ML tier: prime-by-prime k-walk
  (`n_k_rungs=nothing`), 10 iterations/k, no skip, no hard-window, no soft-EM,
  unrestricted indel scheduling,
  `graph_mode=nothing` (derive from `config.graph_mode`, byte-identical
  passthrough), and an exact UNBOUNDED (`typemax(Int)`) Viterbi beam. This is NOT a reproduction
  of the prior corrector default: master's corrector route used the size-aware
  auto-beam (`beam_width=nothing`, bounded on large reads), so forcing an exact
  unbounded beam here reintroduces the td-63qy OOM ABOVE the auto-beam threshold.
  Intended for SMALL-SCALE / high-sensitivity inputs; the exact beam can OOM on
  very large reads — use `:scalable` at scale.
"""
function _corrector_strategy_knobs(strategy::Symbol)::NamedTuple
    if strategy == :scalable
        return (
            n_k_rungs = 3,
            max_iterations_per_k = 2,
            skip_solid = true,
            hard_window = true,
            # Stage 3c (td-nn6l): decode each hard read WINDOW-BY-WINDOW (only the
            # boundary-constrained hard sub-window(s), <=500 bp) instead of
            # whole-read, bounding a long read's decode to O(window) not
            # O(read_length) — the #375 long-read super-linear term.
            windowed_decode = true,
            # Stage 2 soft-EM v2 (td-e70t) with the td-h6w9 support floor. E-step:
            # each decoded read's COMPETING candidate paths (its own path plus a
            # consensus alternative re-routed through the best-supported sibling
            # branch) softmax-split one unit of responsibility by normalized-
            # transition log-probability, and that responsibility is accumulated
            # onto the edges each path traverses. M-step: the accumulated soft
            # weights are registered onto the NEXT EM iteration's graph, so
            # `compute_edge_weight` — and therefore the Viterbi transition score —
            # sees the decayed weight and the next decode routes away from the
            # error edge. The M-step also clamps any edge with at least
            # `SOFT_EM_MIN_SUPPORT` backing observations to AT LEAST its raw
            # coverage — the floor is `max(soft_weight, raw)`, a lower bound, so a
            # soft weight ABOVE raw coverage is registered unchanged — meaning a
            # real but SKEWED minority allele (a 10x branch in a 20x/10x bubble)
            # cannot decay toward zero; only near-zero-support error edges are free
            # to decay below their raw coverage in the transition score. The soft
            # weight travels ONLY through `compute_edge_weight`; it is never
            # CONSUMED by `clean_corrector_graph!`. The soft-weight scope is in
            # fact still live while cleaning runs — the task-local scope is opened
            # around a `clean_graph!` call — so the accurate statement is about
            # consumption, not reach. Two independent facts make the decay
            # invisible there: the tip and bubble predicates gate on RAW
            # `_vertex_support` and never read edge weights at all, and cleaning
            # operates on a `deepcopy` of the graph, whose fresh edge-data objects
            # cannot match the identity-keyed `IdDict` the soft weights live in.
            # Cleaning is a separate configured heuristic, not a downstream
            # consumer of this decay.
            soft_em = true,
            # Stage 0 cheap correction (td-bjnt): a LINEAR k-mer-spectrum pass
            # (BFC/Lighter/Bloocoo-style) run BEFORE the expensive per-read graph
            # Viterbi. A run of WEAK k-mers flanked by SOLID k-mers on both sides
            # AND no longer than `k` is the signature of a single-base
            # substitution (a longer run has no base position shared by every
            # k-mer in it, so one substitution cannot explain it); the fix is
            # applied only when EXACTLY ONE (position, base) candidate makes the
            # whole run solid. Zero-candidate (real low-coverage allele) and
            # multi-candidate (balanced heterozygous site) runs are left untouched
            # for the graph decode, so Stage 0 never collapses real variation. This
            # is the main decode-VOLUME lever: clearing the easy errors cheaply
            # reserves Viterbi for genuine bubble/repeat ambiguity.
            cheap_correct = true,
            beam_width = nothing,  # size-aware auto-beam (bounded on huge reads)
            # graph_mode=:doublestrand (td-nt69): forcing :canonical was THE cause of
            # the :scalable quality gap. On a controlled 1kb fixture, flipping ONLY
            # canonical→doublestrand (all other knobs held) collapses 197→16 contigs
            # and lifts N50 43→891 — the historical near-complete regime. Canonical
            # was forced only because the skip machinery was (wrongly) wired to
            # require it; the k-mer classification is coverage-based and mode-agnostic
            # (each vertex + its RC are separate doublestrand vertices, still
            # separable by coverage), so skip_solid + hard_window work under
            # :doublestrand too — the naive contig path stays valid.
            graph_mode = :doublestrand,
            # Indel-decode bounds (td-9q84 / 4a), consulted ONLY when the error
            # profile enables indels (nanopore/pacbio). :scalable keeps the pair-HMM
            # tractable at scale: a bounded diagonal band on the net gap + small run
            # caps (the bounded Bellman-Ford relaxation replacing the O(V³)
            # Floyd-Warshall). Ignored on substitution-only profiles (:illumina),
            # whose decode threads no indel params at all.
            indel_schedule = :frontier_budgeted,
            band_width = 16,
            deletion_max_run = 3,
            max_insertion_run = 3,
            # opt1 (td-vmiy / td-jbjd): :scalable defaults to the thread-safe
            # parallel decode path whenever multiple threads are available — the
            # per-window ordered capture + flat replay makes it byte-identical to
            # serial (see the Task 1 soft-EM fix), so there is no quality cost to
            # turning it on by default.
            enable_parallel = Threads.nthreads() > 1
        )
    elseif strategy == :exhaustive
        return (
            n_k_rungs = nothing,    # prime-by-prime hyper-sensitive walk
            max_iterations_per_k = 10,
            skip_solid = false,
            hard_window = false,
            windowed_decode = false,
            # Exact-ML tier: soft-EM is OFF, so edge weights stay raw observed
            # counts and no accumulator is allocated or registered — the decode is
            # a byte-identical passthrough of the pre-soft-EM behavior.
            soft_em = false,
            # No Stage 0 pre-correction: every read reaches the graph decode, so
            # the tier's exact-ML claim covers the whole read set rather than only
            # the residue the cheap pass left behind.
            cheap_correct = false,
            beam_width = typemax(Int),  # exact ML decode
            # nothing ⇒ derive the corrector graph_mode from config.graph_mode below,
            # keeping :exhaustive a byte-identical passthrough of prior behavior.
            graph_mode = nothing,
            # Indel-decode bounds (td-9q84 / 4a): maximum-sensitivity tier ⇒ UNBOUNDED
            # band (`band_width=nothing`, the exact/oracle setting) + larger run caps.
            # The unrestricted schedule preserves the tier's explicit exact/oracle
            # semantics rather than applying the scalable frontier classifier.
            # Consulted only when the error profile enables indels.
            indel_schedule = :unrestricted,
            band_width = nothing,
            deletion_max_run = 10,
            max_insertion_run = 10,
            # :exhaustive stays serial/exact — it is the small-scale, maximum-
            # sensitivity oracle tier and is never opted into the parallel decode.
            enable_parallel = false
        )
    else
        error("unknown corrector strategy :$(strategy); expected :scalable or :exhaustive")
    end
end

"""
Copy a corrected FASTQ to a temporary sibling, validate it, then atomically
promote it.

The existing destination is untouched until the staged FASTQ parses and contains
exactly the expected positive number of corrected records. The count binds the
handoff to the staged corrector input's one-output-record-per-input contract.
`Base.Filesystem.rename` performs the same-filesystem atomic replacement after
validation, so malformed, empty, or partial output cannot destroy a prior
successful handoff.
"""
function _validate_and_promote_corrected_fastq!(
        source_path::AbstractString,
        destination_path::AbstractString;
        materialize_corrected_reads::Bool,
        expected_record_count::Int,
)::NamedTuple
    expected_record_count > 0 || throw(
        ArgumentError("expected_record_count must be positive"))
    source = abspath(normpath(String(source_path)))
    destination = abspath(normpath(String(destination_path)))
    isfile(source) || error("corrected FASTQ source does not exist: $(source)")
    mkpath(dirname(destination))
    staged_fastq, staged_stream = mktemp(dirname(destination); cleanup = false)
    close(staged_stream)
    staged_owned = true
    try
        # The corrector writes under a system temporary root, while persistent
        # output may live on another filesystem (for example, HPC scratch).
        # Copy into a destination sibling before validation so the final rename
        # is same-filesystem and atomic; the caller removes the source temp tree.
        Base.cp(source, staged_fastq; force = true)
        corrected_reads, n_corrected = open(
            FASTX.FASTQ.Reader, staged_fastq) do reader
            if materialize_corrected_reads
                records = collect(reader)
                return records, length(records)
            end
            return nothing, count(_ -> true, reader)
        end
        n_corrected > 0 || error(
            "iterative corrector produced 0 corrected reads; refusing to " *
            "replace $(destination)")
        n_corrected == expected_record_count || error(
            "iterative corrector produced $(n_corrected) corrected reads; " *
            "expected $(expected_record_count); refusing to replace " *
            "$(destination)")
        Base.Filesystem.rename(staged_fastq, destination)
        staged_owned = false
        return (; corrected_reads, n_corrected, corrected_fastq = destination)
    finally
        staged_owned && rm(staged_fastq; force = true)
    end
end

function _substitution_error_rate(
        sequencing_tech::Symbol,
)::Union{Nothing, Float64}
    sequencing_tech == :pacbio_hifi || return nothing
    return Mycelia.indel_error_profile(sequencing_tech).base_error_rate
end

function _owned_assembly_artifact_identity(
        path::AbstractString,
        artifact_kind::Symbol,
        label::AbstractString,
)::NamedTuple
    normalized_path = normpath(abspath(String(path)))
    valid_kind = artifact_kind in (:file, :directory)
    valid_kind || throw(ArgumentError(
        "owned assembly artifact kind must be :file or :directory.",
    ))
    valid_entry = artifact_kind == :file ?
                  isfile(normalized_path) : isdir(normalized_path)
    valid_entry && !islink(normalized_path) || error(
        "$(label) must be an existing, non-symlink $(artifact_kind): " *
        "$(normalized_path).",
    )
    realpath(normalized_path) == normalized_path || error(
        "$(label) must not resolve through a symlink component: " *
        "$(normalized_path).",
    )
    status = stat(normalized_path)
    return (;
        path = normalized_path,
        device = status.device,
        inode = status.inode,
    )
end

function _normalize_stage1_corrected_fastq_identity(
        corrected_fastq::AbstractString,
        raw_identity::Any,
        label::AbstractString,
)::NamedTuple
    raw_identity isa NamedTuple || error(
        "$(label) corrected_fastq_identity must be a NamedTuple.",
    )
    required_fields = (:path, :device, :inode)
    all(field -> hasproperty(raw_identity, field), required_fields) || error(
        "$(label) corrected_fastq_identity must contain path, device, and " *
        "inode fields.",
    )
    normalized_path = normpath(abspath(String(corrected_fastq)))
    identity_path = try
        normpath(abspath(String(raw_identity.path)))
    catch caught
        caught isa InterruptException && rethrow()
        error(
            "$(label) corrected_fastq_identity path is invalid. Cause: " *
            sprint(showerror, caught),
        )
    end
    identity_path == normalized_path || error(
        "$(label) corrected_fastq_identity path does not match corrected_fastq: " *
        "$(identity_path) != $(normalized_path).",
    )
    for field in (:device, :inode)
        value = getproperty(raw_identity, field)
        value isa Integer && 0 <= value <= typemax(UInt64) || error(
            "$(label) corrected_fastq_identity $(field) must be a nonnegative " *
            "UInt64-compatible integer.",
        )
    end
    return (;
        path = normalized_path,
        device = UInt64(raw_identity.device),
        inode = UInt64(raw_identity.inode),
    )
end

function _require_current_stage1_corrected_fastq_identity(
        expected_identity::NamedTuple,
        label::AbstractString,
)::NamedTuple
    observed_identity = try
        _owned_assembly_artifact_identity(
            expected_identity.path,
            :file,
            "$(label) corrected FASTQ",
        )
    catch caught
        caught isa InterruptException && rethrow()
        error(
            "$(label) corrected FASTQ no longer matches its producer-bound " *
            "filesystem identity at $(expected_identity.path). Cause: " *
            sprint(showerror, caught),
        )
    end
    if observed_identity.device != expected_identity.device ||
       observed_identity.inode != expected_identity.inode
        error(
            "$(label) corrected FASTQ changed filesystem identity after " *
            "producer capture at $(expected_identity.path); expected " *
            "device=$(expected_identity.device), inode=$(expected_identity.inode), " *
            "observed device=$(observed_identity.device), " *
            "inode=$(observed_identity.inode).",
        )
    end
    return expected_identity
end

function _adopt_stage1_corrected_fastq_identity(
        stage::Any,
        corrected_fastq::AbstractString,
        label::AbstractString;
        allow_legacy_identity_fallback::Bool = false,
)::NamedTuple
    if !hasproperty(stage, :corrected_fastq_identity)
        allow_legacy_identity_fallback || error(
            "$(label) correction result is missing corrected_fastq_identity.",
        )
        @debug(
            "$(label): binding corrected FASTQ identity for an injected legacy " *
            "correction runner that did not report corrected_fastq_identity",
            corrected_fastq,
        )
        return _owned_assembly_artifact_identity(
            corrected_fastq,
            :file,
            "$(label) legacy corrected FASTQ",
        )
    end
    expected_identity = _normalize_stage1_corrected_fastq_identity(
        corrected_fastq,
        stage.corrected_fastq_identity,
        label,
    )
    return _require_current_stage1_corrected_fastq_identity(
        expected_identity,
        label,
    )
end

function _remove_exact_owned_assembly_file!(
        path::AbstractString,
        expected_identity::NamedTuple,
)::Nothing
    Mycelia._remove_exact_assembly_durable_file!(path, expected_identity)
    return nothing
end

function _remove_exact_owned_assembly_directory!(
        path::AbstractString,
        expected_identity::NamedTuple,
)::Nothing
    Mycelia._remove_exact_assembly_durable_directory!(
        path,
        expected_identity;
        recursive = true,
    )
    return nothing
end

function _remove_bound_owned_assembly_artifact!(
        expected_identity::NamedTuple,
        remover::Function,
)::Nothing
    _workflow_path_entry_exists(expected_identity.path) || return nothing
    remover(expected_identity.path, expected_identity)
    return nothing
end

function _cleanup_owned_assembly_artifacts!(
        file_identities::Tuple,
        directory_identities::Tuple,
        cleanup_label::AbstractString;
        exact_file_remover::Function = _remove_exact_owned_assembly_file!,
        exact_directory_remover::Function =
            _remove_exact_owned_assembly_directory!,
)::Nothing
    file_cleanup_steps = Tuple(
        () -> _remove_bound_owned_assembly_artifact!(
            identity,
            exact_file_remover,
        ) for identity in file_identities
    )
    directory_cleanup_steps = Tuple(
        () -> _remove_bound_owned_assembly_artifact!(
            identity,
            exact_directory_remover,
        ) for identity in directory_identities
    )
    Mycelia._run_cleanup_steps!(
        (file_cleanup_steps..., directory_cleanup_steps...),
        cleanup_label,
    )
    return nothing
end

function _finalize_stage1_correction_cleanup!(
        temporary_directory_identities::Tuple,
        promoted_fastq_identity::Union{Nothing, NamedTuple},
        ephemeral::Bool;
        exact_file_remover::Function = _remove_exact_owned_assembly_file!,
        exact_directory_remover::Function =
            _remove_exact_owned_assembly_directory!,
)::Nothing
    try
        _cleanup_owned_assembly_artifacts!(
            (),
            temporary_directory_identities,
            "Stage-1 correction temporary-root cleanup";
            exact_file_remover,
            exact_directory_remover,
        )
    catch primary_cleanup_error
        if ephemeral && promoted_fastq_identity !== nothing
            Mycelia._run_cleanup_after_primary_error!(
                () -> _cleanup_owned_assembly_artifacts!(
                    (promoted_fastq_identity,),
                    (),
                    "Stage-1 corrected FASTQ cleanup after root-cleanup " *
                    "failure";
                    exact_file_remover,
                    exact_directory_remover,
                ),
                primary_cleanup_error,
                "Stage-1 corrected FASTQ cleanup failed while preserving " *
                "the primary temporary-root cleanup failure";
                cleanup_evidence = promoted_fastq_identity.path,
            )
        end
        Base.rethrow()
    end
    return nothing
end

"""
    _run_stage1_correction(
        reads,
        config::AssemblyConfig;
        materialize_corrected_reads=true,
        persistent_output_dir=config.output_dir,
        exact_file_remover=_remove_exact_owned_assembly_file!,
        exact_directory_remover=_remove_exact_owned_assembly_directory!,
    ) -> (;
        corrected_reads,
        corrected_read_count,
        corrected_fastq,
        corrected_fastq_identity,
        result_dict,
        knobs,
        max_k,
        ephemeral,
        indel_params,
        substitution_error_rate,
    )

Run Stage-1 correction (`Mycelia.mycelia_iterative_assemble`, the iterative +
skip-solid maximum-likelihood corrector) and PERSIST the corrected FASTQ to a
caller-owned location so it outlives the corrector's internal temp dirs.

This is the reusable Stage-1 correction half of the corrector route. The native
re-assembly path materializes corrected reads, while disk-backed OLC and Stage-2
callers pass `materialize_corrected_reads = false` to retain only the validated
read count and persistent FASTQ hand-off.
The corrected FASTQ produced by the corrector normally lives in an `mktempdir`
that is deleted here on return; this helper copies it to a validated sibling of
`corrected_fastq` before atomic promotion, so an external OLC assembler can
consume it.

Destination: `persistent_output_dir` defaults to `config.output_dir`.
`nothing` selects a fresh `tempname()` path the CALLER owns and must delete
(`ephemeral == true`; preserving the native path's historical no-stray-file
behavior). Otherwise the fixed path
`joinpath(persistent_output_dir, "corrected.fastq")` is left in place for the
disk-backed handoff (`ephemeral == false`). Stage-2 supplies its atomically
reserved attempt directory here. Because the basename is fixed, other callers
must give each concurrent Stage-1 run its own output directory.

Returns a NamedTuple: optionally materialized `corrected_reads`, the validated
`corrected_read_count`, persistent FASTQ path (`corrected_fastq`), whether the
caller owns cleanup (`ephemeral`), its exact `corrected_fastq_identity`, and the
corrector's `result_dict`, tier `knobs`, and `max_k`. Callers should consume the
returned `corrected_fastq`, not
`result_dict[:metadata][:final_fastq_file]` (both point at the same persisted
path after this returns). Fails loud (never returns) on a missing/absent
corrected FASTQ or a 0-read correction, guarding both callers.
"""
function _run_stage1_correction(
        reads::Any,
        config::AssemblyConfig;
        materialize_corrected_reads::Bool = true,
        persistent_output_dir::Union{Nothing, AbstractString} = config.output_dir,
        exact_file_remover::Function = _remove_exact_owned_assembly_file!,
        exact_directory_remover::Function =
            _remove_exact_owned_assembly_directory!,
)::NamedTuple
    _log_info(config,
        "Routing assembly through iterative corrector " *
        "(corrector=:iterative, strategy=:$(config.strategy))")

    # Discoverability nudge (PR #408 review, FIX 3): the corrector defaults to the
    # substitution-only :illumina profile, so a user correcting long / indel-prone
    # reads (Nanopore/CLR) without setting sequencing_tech silently gets NO indel
    # correction. Surface it once (@info, not @warn — :illumina is a valid, common
    # choice) so the off-by-default indel path is discoverable.
    if config.sequencing_tech == :illumina
        @info "corrector=:iterative is running with sequencing_tech=:illumina " *
              "(substitution-only correction). For long / indel-prone reads set " *
              "sequencing_tech=:nanopore or :pacbio_clr to enable indel-aware " *
              "correction." maxlog = 1
    end

    # The corrector is k-mer based; a min_overlap-only config has no k, so the
    # k-progression floors at 13 and min_overlap is not used — surface that rather
    # than silently drop the OLC intent (review Important #3).
    if config.k === nothing
        @warn "corrector=:iterative is k-mer based; min_overlap is ignored and the k-progression floors at 13."
    end
    max_k = config.k === nothing ? 13 : max(config.k, 13)

    # Resolve the persistent corrected-FASTQ destination up front (td-ohob).
    # Stage-2 may override the config root with an atomically reserved attempt
    # directory; all other callers retain the historical config.output_dir behavior.
    effective_output_dir = persistent_output_dir === nothing ?
                           nothing : String(persistent_output_dir)
    effective_output_dir === nothing || !isempty(effective_output_dir) ||
        error("persistent_output_dir must be nonempty")
    ephemeral = effective_output_dir === nothing
    persistent_fastq = ephemeral ?
                       tempname(; cleanup = false) * ".fastq" :
                       joinpath(mkpath(effective_output_dir), "corrected.fastq")
    destination_existed = isfile(persistent_fastq)

    input_dir = mktempdir(; cleanup = false)
    input_dir_identity = _owned_assembly_artifact_identity(
        input_dir,
        :directory,
        "Stage-1 correction input root",
    )
    corrector_output_dir = try
        mktempdir(; cleanup = false)
    catch primary_error
        Mycelia._run_cleanup_after_primary_error!(
            () -> _cleanup_owned_assembly_artifacts!(
                (),
                (input_dir_identity,),
                "Stage-1 correction temporary-root cleanup";
                exact_file_remover,
                exact_directory_remover,
            ),
            primary_error,
            "Stage-1 correction temporary-root cleanup failed while " *
            "preserving the primary root-creation failure";
            cleanup_evidence = input_dir,
        )
        Base.rethrow()
    end
    corrector_output_dir_identity = _owned_assembly_artifact_identity(
        corrector_output_dir,
        :directory,
        "Stage-1 correction output root",
    )
    temporary_directory_identities = (
        input_dir_identity,
        corrector_output_dir_identity,
    )
    promoted_here = false
    promoted_fastq_identity = nothing
    stage1_result = try
        temp_fastq = joinpath(input_dir, "corrector_input.fastq")
        _write_reads_to_fastq(reads, temp_fastq)
        expected_corrected_read_count = open(
            FASTX.FASTQ.Reader, temp_fastq) do reader
            count(_ -> true, reader)
        end
        expected_corrected_read_count > 0 || error(
            "iterative corrector input contains 0 reads")

        # Fork the engine knobs by tier (td-fuo8). :exhaustive is the
        # maximum-sensitivity exact-ML engine (n_k_rungs=nothing / 10 iters /
        # exact UNBOUNDED beam / no skip / no hard-window / no soft-EM) — NOT a
        # byte-for-byte reproduction of the prior corrector default (which used the
        # bounded auto-beam), so it can OOM on very large reads; :scalable opts into
        # the coarse ladder + low iteration cap + skip-solid + hard-read gate +
        # soft-EM. The per-tier knobs live in _corrector_strategy_knobs so the
        # routing is unit-testable without running the corrector.
        knobs = _corrector_strategy_knobs(config.strategy)
        # td-nt69: :scalable now runs the corrector on a :doublestrand graph
        # (`knobs.graph_mode == :doublestrand`). Forcing :canonical was THE cause of
        # the quality gap — the skip machinery was over-constrained to require it,
        # but skip-solid + hard-window classification is coverage-based and
        # mode-agnostic, so both gates stay ACTIVE under :doublestrand and the naive
        # contig path stays valid. :exhaustive threads `knobs.graph_mode === nothing`
        # ⇒ derive from config.graph_mode, a byte-identical passthrough.
        corrector_graph_mode = knobs.graph_mode === nothing ?
                               _graph_mode_symbol(config.graph_mode) : knobs.graph_mode
        # Indel-aware correction wiring (td-9q84 / 4a): map the sequencing-tech error
        # profile to indel fractions and gate on the ABSOLUTE indel rate
        # (base_error_rate × summed fractions). Only indel-prone profiles
        # (:nanopore, :pacbio_clr, and legacy :pacbio) build a non-nothing
        # IndelDecodeParams; :illumina, :ultima, and :pacbio_hifi resolve to
        # `nothing`, so the corrector threads NO indel params. The base error rate,
        # gap-open fractions, and extend probabilities come from the profile; run
        # caps + band come from the tier knobs above. HiFi is a separate low-error
        # profile: it deliberately does not inherit CLR moves and threads 0.001 as
        # the substitution decoder's quality-free fallback.
        error_profile = Mycelia.indel_error_profile(config.sequencing_tech)
        indel_params = if Mycelia.profile_enables_indels(config.sequencing_tech)
            Mycelia.IndelDecodeParams(
                error_profile.base_error_rate,
                error_profile.insertion_fraction,
                error_profile.deletion_fraction,
                error_profile.insertion_extend_probability,
                error_profile.deletion_extend_probability,
                knobs.deletion_max_run,
                knobs.max_insertion_run,
                knobs.band_width
            )
        else
            nothing
        end
        substitution_error_rate = _substitution_error_rate(config.sequencing_tech)
        # Only an explicit budget is forwarded, so the default call is unchanged.
        corrector_memory_kwargs = config.corrector_memory_limit === nothing ? (;) :
                                  (; memory_limit = config.corrector_memory_limit)
        result_dict = Mycelia.mycelia_iterative_assemble(
            temp_fastq;
            corrector_memory_kwargs...,
            max_k = max_k,
            skip_solid = knobs.skip_solid,
            graph_mode = corrector_graph_mode,
            qualmer_prefilter_min_count = config.qualmer_prefilter_min_count,
            qualmer_memory_profile = config.qualmer_memory_profile,
            n_k_rungs = knobs.n_k_rungs,
            max_iterations_per_k = knobs.max_iterations_per_k,
            hard_window = knobs.hard_window,
            windowed_decode = knobs.windowed_decode,
            soft_em = knobs.soft_em,
            cheap_correct = knobs.cheap_correct,
            beam_width = knobs.beam_width,
            indel_params = indel_params,
            indel_schedule = knobs.indel_schedule,
            substitution_error_rate = substitution_error_rate,
            enable_parallel = knobs.enable_parallel,
            verbose = false,
            enable_checkpointing = false,
            output_dir = corrector_output_dir,
            materialize_final_assembly = materialize_corrected_reads
        )

        # mycelia_iterative_assemble is a read CORRECTOR: when requested, its
        # :final_assembly contains corrected READ sequences, not contigs. Disk-backed
        # callers disable that legacy materialization and consume only the persisted
        # FASTQ, avoiding a redundant all-read sequence copy during finalization.
        corrected_fastq = get(result_dict[:metadata], :final_fastq_file, nothing)
        if corrected_fastq === nothing
            error("iterative corrector metadata is missing the :final_fastq_file key; " *
                  "keys=$(collect(keys(result_dict[:metadata])))")
        elseif !isfile(corrected_fastq)
            error("iterative corrector :final_fastq_file points at a nonexistent path: " *
                  "$(corrected_fastq) (output_dir=$(corrector_output_dir))")
        end
        # Validate in a temporary sibling before atomically replacing the
        # persistent handoff. A malformed/empty new output leaves any prior
        # corrected.fastq untouched.
        promotion = _validate_and_promote_corrected_fastq!(
            corrected_fastq,
            persistent_fastq;
            materialize_corrected_reads,
            expected_record_count = expected_corrected_read_count,
        )
        promoted_here = true
        persistent_fastq = promotion.corrected_fastq
        promoted_fastq_identity = _owned_assembly_artifact_identity(
            persistent_fastq,
            :file,
            "Stage-1 corrected FASTQ",
        )
        corrected_reads = promotion.corrected_reads
        n_corrected = promotion.n_corrected
        # Keep returned metadata honest: the original corrector path is inside the
        # doomed temporary directory; downstream consumers must see the promoted path.
        result_dict[:metadata][:final_fastq_file] = persistent_fastq
        (; corrected_reads, corrected_read_count = n_corrected,
            corrected_fastq = persistent_fastq,
            corrected_fastq_identity = promoted_fastq_identity,
            result_dict, knobs, max_k, ephemeral, indel_params,
            substitution_error_rate)
    catch primary_error
        # Invalid output never replaces a prior destination. If a later in-memory
        # bookkeeping error occurs after a first-time promotion, clean only the file
        # this call introduced; a validated replacement of a prior file is retained.
        cleanup_file_identities = if promoted_here &&
                                     !destination_existed &&
                                     promoted_fastq_identity !== nothing
            (promoted_fastq_identity,)
        else
            ()
        end
        Mycelia._run_cleanup_after_primary_error!(
            () -> _cleanup_owned_assembly_artifacts!(
                cleanup_file_identities,
                temporary_directory_identities,
                "Stage-1 correction owned-artifact cleanup";
                exact_file_remover,
                exact_directory_remover,
            ),
            primary_error,
            "Stage-1 correction owned-artifact cleanup failed while " *
            "preserving the primary correction failure";
            cleanup_evidence = (
                persistent_fastq,
                input_dir,
                corrector_output_dir,
            ),
        )
        Base.rethrow()
    end
    # Prompt cleanup so repeated assemblies in a long-lived process do not leak
    # the input FASTQ + corrector output dirs until process exit (review #2).
    _finalize_stage1_correction_cleanup!(
        temporary_directory_identities,
        promoted_fastq_identity,
        ephemeral;
        exact_file_remover,
        exact_directory_remover,
    )
    return stage1_result
end

"""
Route assembly through `Mycelia.mycelia_iterative_assemble` (the iterative +
skip-solid maximum-likelihood corrector), then RE-ASSEMBLE the corrected reads
into a real `AssemblyResult`.

`mycelia_iterative_assemble` is a read CORRECTOR: its `:final_assembly` is the
corrected READS (not contigs). This function reads the corrected FASTQ back and
re-assembles it through the naive path (`assemble_genome(...; corrector=:none)`),
so the returned `AssemblyResult` has real contigs + graph (`gfa_compatible=true`)
— NOT raw corrected reads (that v0 shortcut made QUAST comparisons invalid,
td-zru6). Corrector provenance (`corrector`, `strategy`, `skip_solid`,
`k_progression`, `corrected_read_count`) is stamped onto the re-assembly's
`assembly_stats`.

The re-assembly deliberately lets `assemble_genome` auto-detect its graph mode
(DoubleStrand for DNA) rather than inheriting `config.graph_mode`. Corrected
reads are FASTQ, so the re-assembly runs the same
quality-aware (qualmer) path a naive `assemble_genome` on FASTQ reads would —
i.e. it mirrors the naive-on-FASTQ baseline, keeping the comparison apples-to-
apples.
"""
function _assemble_with_iterative_corrector(
        reads::Any,
        config::AssemblyConfig;
        correction_runner::Function = _run_stage1_correction,
        after_corrected_identity_adoption_hook::Function =
            (_path::AbstractString, _identity::NamedTuple) -> nothing,
        exact_file_remover::Function = _remove_exact_owned_assembly_file!,
)::AssemblyResult
    # Stage 1: materialize + persist the corrected reads (shared with the hybrid
    # OLC route, td-ohob). The helper owns the corrector's temp dirs and returns
    # the corrected reads in memory plus everything the re-assembly tail consumes
    # (result_dict for graph reuse + stat stamps, tier knobs, max_k) with no
    # recomputation — so the native output stays byte-identical.
    stage1 = correction_runner(reads, config)
    corrected_fastq_identity = _adopt_stage1_corrected_fastq_identity(
        stage1,
        stage1.corrected_fastq,
        "native iterative-corrector consumer";
        allow_legacy_identity_fallback =
            correction_runner !== _run_stage1_correction,
    )
    cleanup_runner = () -> _cleanup_owned_assembly_artifacts!(
        (corrected_fastq_identity,),
        (),
        "native iterative-corrector FASTQ cleanup";
        exact_file_remover,
    )
    assembly_result = try
        after_corrected_identity_adoption_hook(
            corrected_fastq_identity.path,
            corrected_fastq_identity,
        )
        _require_current_stage1_corrected_fastq_identity(
            corrected_fastq_identity,
            "native iterative-corrector consumer",
        )
        # `indel_params` is a correction-phase value the tail stamps into
        # assembly_stats["indel_moves"] (merged from sequencing_tech/indel work) —
        # thread it through the helper's return so the extracted tail keeps that
        # stamp.
        (; corrected_reads, result_dict, knobs, max_k, indel_params,
            substitution_error_rate) = stage1
        n_corrected = length(corrected_reads)
        # mycelia_iterative_assemble is a read CORRECTOR: its :final_assembly is the
        # corrected READS, not an assembly. Re-assemble the corrected reads through
        # the naive path so assemble_genome returns real contigs + a graph —
        # otherwise downstream (QUAST, GFA) would treat raw corrected reads as an
        # assembly, which is not an apples-to-apples assembly result (td-zru6).
        _log_info(config, "Corrected $(n_corrected) reads; re-assembling them (corrector=:none)")
        # Coverage-aware re-assembly k (td-jt7r). Pinning re-assembly to the
        # corrector's k CEILING shatters the de Bruijn graph on high-error long
        # reads (nanopore/pacbio), fragmenting the assembly and MASKING the
        # correction gain. select_reassembly_k measures solid-k-mer connectivity
        # directly and drops k to the largest prime that keeps the corrected-read
        # graph connected; clean / high-coverage (Illumina) reads keep the ceiling
        # UNCHANGED (byte-identical, graph-reuse stays eligible).
        reassembly_ceiling = config.k === nothing ? max_k : config.k
        # `:fixed` (opt-in, td-yddpr.5) bypasses the connectivity criterion so a
        # fixed-k comparator really assembles at the k it names.
        reassembly_k = config.reassembly_k_policy == :fixed ? reassembly_ceiling :
                       select_reassembly_k(corrected_reads, reassembly_ceiling)
        if reassembly_k != reassembly_ceiling
            _log_info(config,
                "Re-assembly k adapted $(reassembly_ceiling) -> $(reassembly_k) " *
                "(coverage-aware connectivity floor) to keep the corrected-read graph connected")
        end
        # Re-assemble with AUTO-DETECTED graph_mode (not config.graph_mode): match
        # the mode the naive baseline uses (DoubleStrand for DNA), which auto-config
        # selects, so the corrected-read re-assembly is apples-to-apples.
        #
        # Final-pass graph reuse (td-04tb). The corrector already built a qualmer
        # graph in its final pass; when that pass converged (0 improvements), the
        # graph is byte-identical to the one a from-scratch re-assembly would build
        # from the corrected reads. Resolve the re-assembly config exactly as
        # `assemble_genome(corrected_reads; k=reassembly_k, corrector=:none)` would
        # (same auto-detected sequence type / graph mode / quality flag), then reuse
        # the corrector's graph ONLY when every parameter matches AND the corrector
        # marked it reusable. Otherwise fall back to a full rebuild. The reuse path
        # calls the SAME downstream contig extraction the rebuild would, so contigs /
        # N50 / sequences are identical — this is a pure-performance change.
        # The re-assembly config is built with corrector=:none, so two additive
        # corrector behaviors must be threaded through explicitly (both default ON
        # for corrector=:iterative; a caller can force either off):
        #   * dedup_revcomp (td-47di): forward the OUTER config's resolved value so
        #     the corrected re-assembly emits the canonical (RC-deduped) contig set
        #     instead of re-inflating with both-strand twins.
        #   * graph_cleanup (td-969e): the corrector's final graph retains error-
        #     induced branch points that fragment the re-assembly; clean it BEFORE
        #     contig extraction. nothing = context default ON for the corrector.
        # Ordering inside _qualmer_graph_to_assembly is cleanup -> extract -> dedup:
        # clean_corrector_graph! runs first on the graph, find_contigs_next then
        # extracts, and the RC-dedup collapses strands last.
        corrector_cleanup = config.graph_cleanup === nothing ? true : config.graph_cleanup
        # This rebuilds the config from a HAND-LISTED kwarg subset, so any option not
        # named here is silently dropped on the corrector route — no error, no warning,
        # and `assembly_stats` then reports the un-requested value as though it were
        # what the caller asked for. `traversal_weighting` / `traversal_min_quality`
        # were dropped exactly that way (found by execution in PR #453 review, not by
        # inspection). Anything added to AssemblyConfig that affects re-assembly must
        # be forwarded here too.
        reassembly_config = _auto_configure_assembly(corrected_reads;
            k = reassembly_k, corrector = :none,
            dedup_revcomp = config.dedup_revcomp,
            graph_cleanup = corrector_cleanup,
            # Forward the memory levers (td-n8ax): on the REBUILD-fallback path the
            # re-assembly builds a fresh qualmer graph, so without these it would
            # revert to :full / no-prefilter and re-inflate memory at bacterial scale.
            qualmer_memory_profile = config.qualmer_memory_profile,
            qualmer_prefilter_min_count = config.qualmer_prefilter_min_count,
            traversal_weighting = config.traversal_weighting,
            traversal_min_quality = config.traversal_min_quality)
        reused_graph = get(result_dict, :final_graph, nothing)
        _rmeta = result_dict[:metadata]
        can_reuse_graph = reused_graph !== nothing &&
                          get(_rmeta, :final_graph_reusable, false) === true &&
                          get(_rmeta, :final_graph_k, nothing) == reassembly_config.k &&
                          get(_rmeta, :final_graph_mode, nothing) ==
                          _graph_mode_symbol(reassembly_config.graph_mode) &&
                          reassembly_config.k !== nothing &&
                          reassembly_config.use_quality_scores &&
                          reassembly_config.sequence_type <: BioSequences.BioSequence
        assembly = if can_reuse_graph
            _log_info(config,
                "Reusing corrector final-pass qualmer graph (k=$(reassembly_config.k), " *
                "mode=$(_graph_mode_symbol(reassembly_config.graph_mode))); " *
                "skipping redundant from-scratch build_qualmer_graph (td-04tb)")
            _qualmer_graph_to_assembly(reused_graph, n_corrected, reassembly_config;
                graph_cleanup = corrector_cleanup)
        else
            _log_info(config,
                "Corrector final-pass graph not reusable " *
                "(reusable=$(get(_rmeta, :final_graph_reusable, false)), " *
                "graph_k=$(get(_rmeta, :final_graph_k, nothing)) vs reassembly_k=$(reassembly_config.k)); " *
                "rebuilding from corrected reads")
            assemble_genome(corrected_reads, reassembly_config)
        end
        # Stamp the corrector provenance onto the real assembly's stats.
        assembly.assembly_stats["corrector"] = "iterative"
        assembly.assembly_stats["strategy"] = String(config.strategy)
        # Indel-aware correction provenance (td-9q84 / 4a): the driving error
        # profile and whether it requested pair-HMM gap moves. `indel_moves` is the
        # retained profile-intent field; it does not claim that any rung engaged.
        # `indel_engaged` below carries that runtime outcome explicitly.
        assembly.assembly_stats["sequencing_tech"] = String(config.sequencing_tech)
        assembly.assembly_stats["indel_moves"] = indel_params !== nothing
        assembly.assembly_stats["substitution_error_rate"] = substitution_error_rate
        # Final-pass graph reuse provenance (td-04tb): true when the re-assembly
        # reused the corrector's already-built final-pass graph (converged run),
        # false when it rebuilt from scratch. Pure telemetry — does not affect the
        # contigs/N50/sequences (identical either way).
        assembly.assembly_stats["reassembly_graph_reused"] = can_reuse_graph
        # Coverage-aware re-assembly k provenance (td-jt7r): the ceiling requested
        # (corrector k) and the k actually used after the connectivity criterion.
        # When they differ the corrected-read graph was adapted DOWN to stay
        # connected (the un-shatter fix for high-error long reads).
        assembly.assembly_stats["reassembly_k_ceiling"] = reassembly_ceiling
        assembly.assembly_stats["reassembly_k"] = reassembly_k
        assembly.assembly_stats["reassembly_k_policy"] = String(config.reassembly_k_policy)
        # `nothing` = the corrector's built-in default budget was used.
        assembly.assembly_stats["corrector_memory_limit"] = config.corrector_memory_limit
        # Provenance (FIX 4): stamp BOTH the caller's requested skip_solid and the
        # value the tier actually used, so the tier's silent override cannot hide.
        # `skip_solid` is retained as the EFFECTIVE value for back-compat.
        assembly.assembly_stats["skip_solid_requested"] = config.skip_solid
        assembly.assembly_stats["skip_solid_effective"] = knobs.skip_solid
        assembly.assembly_stats["skip_solid"] = knobs.skip_solid
        assembly.assembly_stats["k_progression"] = result_dict[:k_progression]
        assembly.assembly_stats["corrected_read_count"] = n_corrected
        # Scalable-tier telemetry (hard-read skip fraction + honest gate flags).
        _corr_meta = result_dict[:metadata]
        # `hard_window`/`hard_read_gate` = the skip gate (active on :scalable);
        # `windowed_decode` = per-hard-region windowed decode (td-nn6l Stage 3c),
        # now ACTIVE on :scalable ⇒ hard reads decoded window-by-window (bounded),
        # not whole. Kept distinct from the skip gate so the surfaced flag is honest.
        assembly.assembly_stats["hard_window"] = get(_corr_meta, :hard_window, false)
        assembly.assembly_stats["hard_read_gate"] = get(_corr_meta, :hard_read_gate, false)
        assembly.assembly_stats["windowed_decode"] = get(_corr_meta, :windowed_decode, false)
        corrector_errors = get(_corr_meta, :corrector_errors, Dict{Symbol, Int}())
        assembly.assembly_stats["corrector_errors"] = corrector_errors
        indel_rung_telemetry = get(
            _corr_meta,
            :indel_rung_telemetry,
            Dict{Symbol, Any}[],
        )
        indel_requested = get(_corr_meta, :indel_requested, 0)
        indel_attempted = get(
            _corr_meta,
            :indel_attempted,
            get(corrector_errors, :indel_attempts, 0),
        )
        indel_completed = get(
            _corr_meta,
            :indel_completed,
            get(corrector_errors, :indel_decodes, 0),
        )
        indel_truncated = get(
            _corr_meta,
            :indel_truncated,
            get(corrector_errors, :truncated_decodes, 0),
        )
        indel_engaged = get(
            _corr_meta,
            :indel_engaged,
            get(corrector_errors, :indel_engaged, 0),
        )
        assembly.assembly_stats["indel_rung_telemetry"] = indel_rung_telemetry
        assembly.assembly_stats["indel_schedule"] =
            String(get(_corr_meta, :indel_schedule, knobs.indel_schedule))
        assembly.assembly_stats["indel_requested"] = indel_requested
        assembly.assembly_stats["indel_attempted"] = indel_attempted
        assembly.assembly_stats["indel_completed"] = indel_completed
        assembly.assembly_stats["indel_truncated"] = indel_truncated
        assembly.assembly_stats["indel_engaged"] = indel_engaged
        # Backward-compatible aliases for callers predating per-rung telemetry.
        assembly.assembly_stats["indel_decodes"] = indel_completed
        assembly.assembly_stats["truncated_decodes"] = indel_truncated
        assembly.assembly_stats["trace_contract_errors"] =
            get(corrector_errors, :trace_contract_errors, 0)
        assembly.assembly_stats["window_anchor_rejections"] =
            get(corrector_errors, :window_anchor_rejections, 0)
        assembly.assembly_stats["window_divergences"] =
            get(corrector_errors, :window_divergences, 0)
        # Hoist fail-open contract counters to the flat telemetry surface used by
        # completeness dashboards. Nonzero values reveal correction paths that
        # preserved safety by skipping a gate or retaining an uncorrected read.
        assembly.assembly_stats["gate_skipped"] =
            get(corrector_errors, :gate_skipped, 0)
        assembly.assembly_stats["substitution_length_divergences"] =
            get(corrector_errors, :substitution_length_divergences, 0)
        # soft-EM v2 runs competing-path E- and support-floored M-steps, so the
        # stamped value is "v2-competing-paths-floor" (or false on
        # :exhaustive), never a bare `true`.
        assembly.assembly_stats["soft_em"] = get(_corr_meta, :soft_em, false)
        # opt1 actuation counter surfaced end-to-end: total parallel decode batches
        # (>0 proves the parallel path ran; 0 on serial/exhaustive).
        assembly.assembly_stats["parallel_decode_batches"] =
            get(_corr_meta, :parallel_decode_batches, 0)
        assembly.assembly_stats["skip_fraction"] = get(_corr_meta, :last_skip_fraction, 0.0)
        assembly.assembly_stats["skip_fraction_per_pass"] = get(_corr_meta, :skip_fraction_per_pass, Float64[])
        # Stage 0 cheap correction + graph-decode fraction (td-bjnt). The decode
        # fraction is the critical-path win metric (reads that reached graph
        # Viterbi); Stage 0 + hard-set narrowing drive it toward the true ~5-15%.
        assembly.assembly_stats["cheap_correct"] = get(_corr_meta, :cheap_correct, false)
        assembly.assembly_stats["cheap_corrections_total"] = get(_corr_meta, :cheap_corrections_total, 0)
        assembly.assembly_stats["cheap_corrections_per_pass"] = get(
            _corr_meta, :cheap_corrections_per_pass, Int[])
        assembly.assembly_stats["decode_fraction"] = get(_corr_meta, :decode_fraction_mean, 0.0)
        assembly.assembly_stats["decode_fraction_per_pass"] = get(
            _corr_meta, :decode_fraction_per_pass, Float64[])
        if isempty(assembly.contigs)
            @warn "corrector=:iterative re-assembled $(n_corrected) corrected reads into 0 " *
                  "contigs — the corrected read set did not assemble."
        end
        _log_info(config, "Re-assembled corrected reads into $(length(assembly.contigs)) contigs")
        assembly
    catch primary_error
        if stage1.ephemeral
            Mycelia._run_cleanup_after_primary_error!(
                cleanup_runner,
                primary_error,
                "native iterative-corrector FASTQ cleanup failed while " *
                "preserving the primary re-assembly failure";
                cleanup_evidence = corrected_fastq_identity.path,
            )
        end
        Base.rethrow()
    end
    # The corrected FASTQ is ours only on the ephemeral route. Exact removal binds
    # cleanup to the producer-captured inode and refuses a same-path replacement.
    stage1.ephemeral && cleanup_runner()
    return assembly_result
end

"""
    polish_assembly(assembly::AssemblyResult, reads; iterations=3) -> AssemblyResult

Polish assembled contigs using quality-aware error correction.

# Arguments  
- `assembly`: Initial assembly result to polish
- `reads`: Original reads for polishing (FASTQ with quality scores preferred)
- `iterations`: Number of polishing iterations (default: 3)

# Returns
- `AssemblyResult`: Polished assembly with improved accuracy

# Details
Uses Phase 2 enhanced Viterbi algorithms with quality score integration for:
- Error correction based on k-mer graph traversals
- Consensus calling from multiple observations
- Iterative improvement until convergence
"""
function polish_assembly(assembly::AssemblyResult, reads; iterations::Int = 3)
    @info "Starting assembly polishing" iterations

    observations = _prepare_observations(reads)
    polished_contigs = copy(assembly.contigs)

    for iter in 1:iterations
        @info "Polishing iteration $iter/$iterations"

        # Build k-mer graph from current contigs + reads
        graph = Rhizomorph.build_kmer_graph(
            vcat(observations, _contigs_to_records(polished_contigs)),
            31
        )

        # Polish each contig using Viterbi error correction
        for (i, contig) in enumerate(polished_contigs)
            polished_contigs[i] = _polish_contig_viterbi(contig, graph, observations)
        end
    end

    # Update assembly stats
    new_stats = merge(assembly.assembly_stats, Dict(
        "polishing_iterations" => iterations,
        "polished" => true
    ))

    @info "Polishing completed"
    return AssemblyResult(polished_contigs, assembly.contig_names;
        graph = assembly.graph, assembly_stats = new_stats)
end

"""
    validate_assembly(assembly::AssemblyResult; reference=nothing) -> Dict{String, Any}

Validate assembly quality using various metrics and optional reference comparison.

# Arguments
- `assembly`: Assembly result to validate
- `reference`: Optional reference sequence for comparison

# Returns  
- `Dict{String, Any}`: Comprehensive validation metrics

# Details
Computes assembly quality metrics including:
- N50, N90 statistics
- Total assembly length and number of contigs
- Coverage uniformity (if reference provided)
- Structural variant detection (if reference provided)
- Gap analysis and repeat characterization
"""
function validate_assembly(assembly::AssemblyResult; reference = nothing)
    @info "Validating assembly quality"

    contigs = assembly.contigs
    metrics = Dict{String, Any}()

    # Basic assembly statistics
    contig_lengths = [length(contig) for contig in contigs]
    total_length = sum(contig_lengths)
    sort!(contig_lengths, rev = true)

    metrics["num_contigs"] = length(contigs)
    metrics["total_length"] = total_length
    metrics["mean_contig_length"] = Statistics.mean(contig_lengths)
    metrics["max_contig_length"] = maximum(contig_lengths)
    metrics["min_contig_length"] = minimum(contig_lengths)

    # N-statistics
    metrics["N50"] = _calculate_n_statistic(contig_lengths, 0.5)
    metrics["N90"] = _calculate_n_statistic(contig_lengths, 0.9)
    metrics["L50"] = _calculate_l_statistic(contig_lengths, 0.5)
    metrics["L90"] = _calculate_l_statistic(contig_lengths, 0.9)

    # Reference-based validation (if provided)
    if !isnothing(reference)
        ref_metrics = _validate_against_reference(contigs, reference)
        merge!(metrics, ref_metrics)
    end

    @info "Assembly validation completed" metrics["N50"] metrics["num_contigs"]
    return metrics
end

# ============================================================================
# Phase 3: Helper Functions for Assembly Pipeline
# ============================================================================

"""
Prepare observations from various input formats (FASTA/FASTQ records or file paths).

Quality note (graph-as-HMM correction redesign,
`docs/design/2026-07-06-graph-as-hmm-correction-redesign.md`): this helper
normalizes to FASTA records, which DROPS per-base quality. That is intentional
for the naive k-mer / string / n-gram graph builders, which do not consume
quality. The iterative CORRECTOR does NOT use this path — it preserves real
FASTQ quality end-to-end via `_write_reads_to_fastq` (FASTQ written verbatim;
FASTA flagged quality-absent with a warning, never silently Q40) and the per-read
per-base emission wrapping in `try_viterbi_path_improvement`. The remaining gap is
the qualmer GRAPH builder (`_assemble_qualmer_graph`), which currently receives
these quality-stripped observations and then re-injects a Q40 placeholder in
`_prepare_fastq_observations`; giving it real FASTQ quality requires routing raw
reads through the `assemble_genome` dispatch (a separate track) rather than this
FASTA-normalizing helper.
"""
function _prepare_observations(reads)
    if reads isa Vector{String}
        # File paths - load FASTA/FASTQ records
        observations = FASTX.FASTA.Record[]
        for file_path in reads
            if endswith(file_path, ".fastq") || endswith(file_path, ".fq")
                # Load FASTQ and convert to FASTA records
                open(FASTX.FASTQ.Reader, file_path) do reader
                    for record in reader
                        push!(observations,
                            FASTX.FASTA.Record(FASTX.FASTQ.identifier(record),
                                FASTX.FASTQ.sequence(record)))
                    end
                end
            else
                # Load FASTA records
                open(FASTX.FASTA.Reader, file_path) do reader
                    for record in reader
                        push!(observations, record)
                    end
                end
            end
        end
        return observations
    elseif reads isa Vector{<:FASTX.FASTA.Record}
        return reads
    elseif reads isa Vector{<:FASTX.FASTQ.Record}
        # PRESERVE FASTQ records (do NOT strip quality). FASTQ input always routes to
        # the quality-aware paths (use_quality_scores=true → qualmer / quality-biosequence),
        # which consume per-base quality; stripping to FASTA here forced the downstream
        # _prepare_fastq_observations to re-inject placeholder Q40 (td-tps5). FASTA input
        # (which legitimately lacks quality) still flows through the FASTA branch above.
        return reads
    else
        throw(ArgumentError("Unsupported reads format: $(typeof(reads))"))
    end
end

"""
String graph assembly implementation (variable-length simplified from N-gram graphs).
"""
function _assemble_string_graph(observations, config)
    _log_info(config, "Using string graph assembly strategy (variable-length OLC)")

    strings = [String(FASTX.FASTA.sequence(obs)) for obs in observations]
    min_overlap = isnothing(config.min_overlap) ? 1 : config.min_overlap
    string_graph = Rhizomorph.build_string_graph(strings; min_overlap = min_overlap)

    if config.bubble_resolution
        _simplify_string_graph(string_graph)
    end

    contig_paths = Rhizomorph.find_contigs_next(string_graph; min_contig_length = 1)
    contigs = [string(contig.sequence) for contig in contig_paths]
    if isempty(contigs)
        contigs = strings
    end
    contig_names = ["string_contig_$i" for i in 1:length(contigs)]

    stats = Dict{String, Any}(
        "method" => "StringGraph",
        "graph_type" => "variable_length",
        "vertex_type" => "unicode_strings",
        "min_overlap" => min_overlap,
        "num_input_sequences" => length(observations),
        "assembly_date" => string(Mycelia.Dates.now())
    )

    return AssemblyResult(contigs, contig_names; graph = string_graph, assembly_stats = stats)
end

"""
K-mer graph assembly implementation (fixed-length k-mer foundation).
"""
function _assemble_kmer_graph(observations, config)
    _log_info(config, "Using k-mer graph assembly strategy (fixed-length k-mer foundation)")
    mode = _graph_mode_symbol(config.graph_mode)
    # Canonical graph_mode now supports correct contig reconstruction. The
    # undirected canonical graph merges each k-mer with its reverse complement
    # onto one vertex; find_eulerian_paths_next handles undirected graphs
    # (degree-parity feasibility + symmetric Hierholzer) and path_to_sequence /
    # generate_contig_sequence recover each k-mer's orientation from the (k-1)
    # overlap, reverse-complementing where the overlap is on the reverse strand.
    # Canonical reconstruction therefore matches DoubleStrand (verified in
    # test/4_assembly/rhizomorph_efficiency_modes_test.jl Mode 2), so the result
    # is flagged valid and no warning is emitted.
    reconstruction_valid = true
    # Mode 3a (opt-in): memory_profile selects the k-mer graph's evidence footprint
    # (:full default, or :lightweight / :ultralight / *_quality). This is an internal
    # representation change; the assembled contigs are expected to be identical.
    graph = Rhizomorph.build_kmer_graph(
        observations, config.k; mode = mode, memory_profile = config.memory_profile)

    # NOTE: detect_bubbles_next / resolve_repeats_next are intentionally NOT run
    # here. They return analysis structures that this function only logged and
    # never used (they do not simplify the graph), while scaling ~O(V^2) — on a
    # real read graph (errors create thousands of branch vertices) they took tens
    # of minutes on a single phage genome. They remain available as standalone
    # analysis functions; wire them in only once they actually mutate the graph.
    # Until then the config flags below have no effect on the k-mer arm; surface
    # that so a caller setting them does not silently get unmodified behavior.
    if config.bubble_resolution || config.repeat_resolution
        _log_info(config,
            "bubble/repeat resolution not yet implemented for k-mer graphs; flags ignored")
    end

    # Find contigs. find_eulerian_paths_next is a fast path that only succeeds on
    # (near-)balanced graphs — i.e. toy or error-free inputs; it returns no paths
    # the moment any vertex is unbalanced, which is guaranteed on real read graphs
    # (errors create tips/bubbles). On such inputs the unitig fallback below
    # (find_contigs_next via _generate_contigs_probabilistic) is the real contig
    # generator.
    paths = Rhizomorph.find_eulerian_paths_next(graph)

    # Convert paths to sequences
    contigs = String[]
    for path in paths
        if length(path) > 1
            sequence = Rhizomorph.path_to_sequence(path, graph)
            push!(contigs, string(sequence))
        end
    end

    # If no Eulerian paths, use probabilistic walks
    if isempty(contigs)
        _log_info(config, "No Eulerian paths found, using linear contigs")
        contigs = _generate_contigs_probabilistic(graph, config)
    end

    # Mode 1 (opt-in): collapse contigs that are reverse complements of each other
    # to a single canonical representative. Default (dedup_revcomp=false) leaves the
    # RC pairs a DoubleStrand assembly naturally emits, preserving today's behavior.
    if config.dedup_revcomp
        n_before = length(contigs)
        contigs = _dedup_reverse_complements(contigs)
        _log_info(config, "Reverse-complement dedup: $(n_before) -> $(length(contigs)) contigs")
    end

    contig_names = ["kmer_contig_$i" for i in 1:length(contigs)]

    # Mode 3b (opt-in): populate simplified_graph via linear-chain (unitig)
    # compaction. collapse_linear_chains! is a no-op on fixed-length k-mer graphs
    # (collapsing a linear chain produces a sequence longer than k, which would
    # change the vertex label type from Kmer to BioSequence and violate
    # MetaGraphsNext's parametric label_type). The keystone fix is to first run
    # convert_fixed_to_variable(), which relabels each k-mer vertex as a
    # variable-length BioSequence vertex (overlap = k-1) while preserving evidence
    # and edge topology; collapse_linear_chains! can then merge non-branching runs
    # into single unitig vertices, reducing the vertex count. The k-mer `graph`
    # returned in the result is unchanged (n_full is measured against it), and the
    # emitted contigs are untouched (they come from the k-mer traversal above), so
    # the "contigs unchanged" contract still holds.
    simplified = nothing
    unitig_compaction_effective = false
    if config.compact_unitigs
        variable_graph = Rhizomorph.convert_fixed_to_variable(graph)
        simplified = Rhizomorph.collapse_linear_chains!(variable_graph)
        n_full = length(MetaGraphsNext.labels(graph))
        n_simpl = length(MetaGraphsNext.labels(simplified))
        # Effective when the collapsed variable-length graph has strictly fewer
        # vertices than the fixed-length k-mer graph (a linear tiling collapses to
        # a handful of unitigs). Remains false only when the graph is already
        # maximally branchy (no non-branching runs to merge).
        unitig_compaction_effective = n_simpl < n_full
        _log_info(config,
            "Unitig compaction: $(n_full) k-mer vertices -> $(n_simpl) unitig " *
            "vertices (via convert_fixed_to_variable + collapse_linear_chains!)")
        if !unitig_compaction_effective
            @warn "compact_unitigs requested but the graph had no non-branching " *
                  "runs to collapse: simplified_graph has the same vertex count " *
                  "as the k-mer graph."
        end
    end

    # Assembly statistics
    stats = Dict{String, Any}(
        "method" => "KmerGraph",
        "graph_type" => "fixed_length",
        "vertex_type" => isempty(MetaGraphsNext.labels(graph)) ? "unknown" :
                         string(typeof(first(MetaGraphsNext.labels(graph)))),
        "k" => config.k,
        "graph_mode" => string(config.graph_mode),
        "num_vertices" => length(MetaGraphsNext.labels(graph)),
        "num_edges" => length(MetaGraphsNext.edge_labels(graph)),
        "num_input_sequences" => length(observations),
        # Record that the requested bubble/repeat resolution was NOT applied, so
        # callers can detect the ignored flags regardless of the `verbose` setting
        # (the _log_info above is silent when verbose=false).
        "bubble_resolution_requested" => config.bubble_resolution,
        "repeat_resolution_requested" => config.repeat_resolution,
        "graph_cleaning_applied" => false,
        "unitig_compaction_requested" => config.compact_unitigs,
        "unitig_compaction_effective" => unitig_compaction_effective,
        # Always true here: canonical (undirected) traversal is now orientation-
        # aware, so its contigs are a valid reconstruction (matching DoubleStrand).
        "reconstruction_valid" => reconstruction_valid,
        "assembly_date" => string(Mycelia.Dates.now())
    )

    return AssemblyResult(contigs, contig_names;
        graph = graph, simplified_graph = simplified, assembly_stats = stats)
end

"""
Quality-aware k-mer graph assembly implementation (fixed-length qualmer foundation).
"""
function _assemble_qualmer_graph(observations, config)
    _log_info(config, "Using quality-aware k-mer graph assembly strategy (fixed-length qualmer foundation)")

    # Convert observations to FASTQ records for quality processing
    fastq_records = _prepare_fastq_observations(observations)

    # Build qualmer graph using Phase 2 quality-aware algorithms
    mode = _graph_mode_symbol(config.graph_mode)
    graph = Rhizomorph.build_qualmer_graph(fastq_records, config.k; mode = mode,
        min_count = config.qualmer_prefilter_min_count,
        memory_profile = config.qualmer_memory_profile)

    # Contig extraction + AssemblyResult assembly is factored into
    # `_qualmer_graph_to_assembly` so the iterative corrector can REUSE its already-
    # built final-pass qualmer graph (td-04tb) and skip the redundant from-scratch
    # build_qualmer_graph here — the two paths share this exact downstream code, so
    # the reused-graph assembly is byte-identical to a from-scratch re-assembly.
    # A plain qualmer assembly cleans only when the caller explicitly opts in
    # (config.graph_cleanup === true). The corrector's re-assembly path opts in
    # via the reuse call in the :iterative branch and via reassembly_config below.
    return _qualmer_graph_to_assembly(graph, length(observations), config;
        graph_cleanup = config.graph_cleanup === true)
end

"""
    _qualmer_graph_to_assembly(graph, num_input_sequences::Int, config) -> AssemblyResult

Extract contigs from an already-built qualmer `graph` and assemble the
`AssemblyResult` (paths -> consensus FASTQ contigs -> stats). Split out of
`_assemble_qualmer_graph` (td-04tb) so the iterative corrector's re-assembly can
REUSE the corrector's final-pass qualmer graph instead of rebuilding an identical
one from scratch. Given the same `graph`, `num_input_sequences`, and `config`
this is a pure function of the graph structure, so a reused graph yields
byte-identical contigs/N50/sequences.

The graph in the returned `AssemblyResult` shares vertex and edge data objects
with `graph`: it is `graph` itself without `graph_cleanup`, and a topology-only
copy of it (`_copy_graph_topology`) with cleanup. Modifying evidence on the
result therefore modifies the input graph too; `deepcopy` it first if needed.
"""
function _qualmer_graph_to_assembly(graph, num_input_sequences::Int, config;
        graph_cleanup::Bool = false)
    # Canonical graph_mode now supports correct contig reconstruction on the qualmer
    # arm as well. Contigs are reconstructed by the SAME orientation-aware path used
    # by the k-mer arm (_qualmer_path_to_consensus_fastq -> path_to_sequence ->
    # _reconstruct_oriented_kmer_path), and per-base quality is oriented to match
    # (reverse-oriented k-mers take reversed / [1]-indexed quality). Canonical
    # reconstruction therefore matches DoubleStrand for both sequence AND quality,
    # so the result is flagged valid and no warning is emitted (see
    # _assemble_kmer_graph for the sequence-side rationale).
    reconstruction_valid = true

    # Apply Phase 2 graph algorithms if enabled
    if config.bubble_resolution
        # Note: This would use detect_bubbles_next adapted for qualmer graphs
        _log_info(config, "Bubble resolution enabled for qualmer graphs")
    end

    if config.repeat_resolution
        # Note: This would use resolve_repeats_next adapted for qualmer graphs
        _log_info(config, "Repeat resolution enabled for qualmer graphs")
    end

    # Linear-time graph defragmentation BEFORE contig extraction (td-969e).
    # find_contigs_next breaks a unitig at every residual branch vertex, so the
    # configured support/length/topology heuristics remove qualifying tips,
    # bubbles, and components before extraction. These are conservative assembly
    # heuristics, not biological proofs: genuine low-coverage structures can meet
    # their thresholds. Operate on a copy so a REUSED corrector final-pass graph
    # (td-04tb) is not mutated for other consumers; the cleaned copy is what we
    # both extract contigs from AND return in the AssemblyResult. Cleaning only
    # deletes vertices and edges, so the copy shares vertex/edge data with the
    # input (`Rhizomorph._copy_graph_topology`; same codes and iteration order as
    # a deepcopy).
    # Opt-in quality-weighted traversal (td-4e19d.2). Under the `:evidence` default this
    # block is an EXACT no-op, so every existing benchmark result is unchanged. Under
    # `:quality` it prunes low-Phred vertices BEFORE extraction, which is the only way
    # per-base quality can influence `find_contigs_next` / `find_eulerian_paths_next` —
    # both are purely topological and expose no scoring hook.
    quality_pruned_vertices = 0
    quality_mass_before = 0
    quality_mass_pruned = 0
    traversal_quality_vertices_before = Graphs.nv(graph)
    if config.traversal_weighting == :quality
        vertices_before = traversal_quality_vertices_before
        graph,
        quality_pruned_vertices,
        quality_mass_before,
        quality_mass_pruned = _prune_qualmer_graph_by_quality(
            graph, config.traversal_min_quality)
        if vertices_before > 0 && Graphs.nv(graph) == 0
            throw(ArgumentError(
                "traversal_min_quality=$(config.traversal_min_quality) pruned all " *
                "$(vertices_before) vertices from a non-empty qualmer graph. Lower " *
                "traversal_min_quality (the joint floor sums Phred across " *
                "observations, so low-coverage or low-quality reads need a lower " *
                "floor) or use traversal_weighting=:evidence."))
        end
        # No partial-prune warning, deliberately. Neither candidate signal separates
        # a dangerous floor from a normal one:
        #   * The share of VERTICES pruned is high on almost every legitimate :quality
        #     run, because error k-mers outnumber genomic k-mers.
        #   * The share of EVIDENCE MASS pruned is bounded below by roughly
        #     1 - (1 - e)^k for per-base error rate e when errors are random (not
        #     recurring): with a floor above the error bases' Phred, every such
        #     error-containing k-mer occurrence is pruned. So on
        #     noisy long reads or a high k it is high on every legitimate run, and it
        #     stays low when a floor removes a whole low-coverage region while
        #     high-coverage sequence keeps most of the mass.
        # Both shares are recorded in assembly_stats (traversal_quality_* keys) so a
        # caller can inspect them; only the unambiguous case, an emptied graph, is
        # an error. A warning measured against an error-rate baseline is future work.
        _log_info(config,
            "Quality-weighted traversal (td-4e19d.2): pruned $(quality_pruned_vertices) " *
            "of $(vertices_before) vertices below joint Q$(config.traversal_min_quality)")
    end

    cleanup_stats = nothing
    if graph_cleanup
        graph = Rhizomorph._copy_graph_topology(graph)
        cleanup_stats = Rhizomorph.clean_corrector_graph!(
            graph; k = config.k === nothing ? 21 : config.k)
        _log_info(config,
            "Graph cleanup (td-969e): $(cleanup_stats["graph_cleanup_vertices_before"]) -> " *
            "$(cleanup_stats["graph_cleanup_vertices_after"]) vertices " *
            "($(cleanup_stats["graph_cleanup_tips_removed"]) tips clipped, " *
            "$(cleanup_stats["graph_cleanup_bubbles_collapsed"]) error bubbles collapsed, " *
            "$(get(cleanup_stats, "graph_cleanup_components_pruned", 0)) error components pruned)")
    end

    # Find contigs by extracting maximal unitigs (non-branching paths), mirroring
    # the k-mer arm. The prior heaviest-path / iterative-Viterbi heuristics found
    # no substantial paths on branchy read graphs and fell to a placeholder walk
    # that emitted ~one short fragment per vertex, collapsing the largest contig
    # far below the genome length. find_contigs_next returns the vertex path
    # (ContigPath.vertices); per-base quality is then propagated by
    # _qualmer_path_to_consensus_fastq below.
    #
    # Canonical exception: on the UNDIRECTED canonical qualmer graph, unitig
    # extraction does not yield an overlap-ordered traversal (adjacent canonical
    # labels are stored lexicographically-minimal, so a non-branching-path walk
    # fragments and its reconstruction is invalid). Mirror the k-mer arm and prefer
    # the Eulerian traversal, which IS orientation-reconstructable by
    # _qualmer_path_to_consensus_fastq -> path_to_sequence. Fall back to unitig
    # extraction only when no Eulerian path exists (branchy/error-laden real inputs),
    # preserving the existing behavior for single/doublestrand and hard cases.
    # rc_aware=config.dedup_revcomp (td-47di): on a DoubleStrand qualmer graph the
    # unitig walk otherwise emits BOTH strands of every contig (forward + reverse-
    # complement twin), ~2x-inflating the assembly. Passing rc_aware marks each walked
    # vertex's RC partner visited so the reverse strand is never independently
    # traversed — the same structural dedup the k-mer arm uses via
    # _generate_contigs_probabilistic.
    paths = if config.graph_mode == Canonical
        eulerian_paths = Rhizomorph.find_eulerian_paths_next(graph)
        if isempty(eulerian_paths)
            [contig_path.vertices
             for contig_path in
                 Rhizomorph.find_contigs_next(
                graph; min_contig_length = config.k + 1,
                rc_aware = config.dedup_revcomp)]
        else
            eulerian_paths
        end
    else
        [contig_path.vertices
         for contig_path in
             Rhizomorph.find_contigs_next(
            graph; min_contig_length = config.k + 1,
            rc_aware = config.dedup_revcomp)]
    end

    # Convert paths to FASTQ records with quality propagation
    contig_records = FASTX.FASTQ.Record[]
    for (i, path) in enumerate(paths)
        if !isempty(path)
            contig_name = "qualmer_contig_$i"
            # Use consensus quality calculation for better accuracy
            fastq_record = _qualmer_path_to_consensus_fastq(path, graph, contig_name)
            if length(FASTX.sequence(fastq_record)) > config.k  # Only keep substantial contigs
                push!(contig_records, fastq_record)
            end
        end
    end

    # If no paths found, use probabilistic walks on qualmer graph
    if isempty(contig_records)
        _log_info(config, "No quality-aware paths found, using probabilistic walks")
        contig_records = _generate_fastq_contigs_from_qualmer_graph(graph, config)
    end

    # Belt-and-suspenders RC dedup (td-47di): the structural rc_aware traversal above
    # removes twins that share a breakpoint, but RC twins with OFFSET fragment
    # breakpoints (or the probabilistic-walk fallback, which does not honor rc_aware)
    # can still slip through — the same case the k-mer arm covers with a post-hoc
    # _dedup_reverse_complements. We dedup by canonical key AND emit each survivor in
    # its CANONICAL orientation (min(seq, reverse_complement(seq))), reversing the
    # per-base quality when the reverse complement is canonical so quality stays
    # registered against the emitted sequence. Emitting the canonical orientation
    # (rather than keeping whichever strand was traversed) makes the output
    # ORDER-INDEPENDENT: rc_aware picks one strand per pair based on graph iteration
    # order, so the corrector's REUSED final-pass graph and a from-scratch REBUILD
    # could otherwise emit opposite strands for the same locus and diverge. Canonical
    # emission keeps them byte-identical (reassembly_graph_reuse_test invariant).
    # Gated on config.dedup_revcomp (default ON for the corrector route), so plain
    # both-strands assemblies are unchanged.
    if config.dedup_revcomp && length(contig_records) > 1
        seen = Set{String}()
        deduped = FASTX.FASTQ.Record[]
        for record in contig_records
            canonical_record = _canonical_fastq_record(record)
            canonical_seq = String(FASTX.sequence(canonical_record))
            if !(canonical_seq in seen)
                push!(seen, canonical_seq)
                push!(deduped, canonical_record)
            end
        end
        if length(deduped) < length(contig_records)
            _log_info(config,
                "Reverse-complement dedup (qualmer): $(length(contig_records)) -> " *
                "$(length(deduped)) contig records")
        end
        contig_records = deduped
    end

    # Convert FASTQ records to strings for backward compatibility with existing code
    contigs = [String(FASTX.sequence(record)) for record in contig_records]
    contig_names = [String(FASTX.identifier(record)) for record in contig_records]

    # Assembly statistics
    stats = Dict{String, Any}(
        "method" => "QualmerGraph",
        "graph_type" => "fixed_length",
        "vertex_type" => "quality_aware_kmers",
        "k" => config.k,
        "graph_mode" => string(config.graph_mode),
        "num_vertices" => length(MetaGraphsNext.labels(graph)),
        # `quality_preserved` means quality SURVIVES into the emitted contig's FASTQ
        # quality string. It has never meant quality influenced which contigs were
        # produced — under the `:evidence` default it does not. The two keys below make
        # that distinction explicit rather than leaving it to be inferred from a name
        # that reads as stronger than it is (td-4e19d.2).
        "quality_preserved" => true,
        "traversal_weighting" => string(config.traversal_weighting),
        "quality_influences_traversal" => config.traversal_weighting == :quality,
        "traversal_quality_pruned_vertices" => quality_pruned_vertices,
        "traversal_quality_vertices_before" => traversal_quality_vertices_before,
        "traversal_quality_mass_before" => quality_mass_before,
        "traversal_quality_mass_pruned" => quality_mass_pruned,
        # Always true: canonical (undirected) qualmer reconstruction is now
        # orientation-aware for both sequence and per-base quality.
        "reconstruction_valid" => reconstruction_valid,
        "num_fastq_contigs" => length(contig_records),
        "num_edges" => length(MetaGraphsNext.edge_labels(graph)),
        "num_input_sequences" => num_input_sequences,
        "assembly_date" => string(Mycelia.Dates.now())
    )

    # Add quality-specific statistics
    if !isempty(MetaGraphsNext.labels(graph))
        qualmer_stats = Rhizomorph.get_qualmer_statistics(graph)
        for (key, value) in qualmer_stats
            stats[string(key)] = value
        end
    end

    # Graph-cleanup provenance (td-969e). Present only when the defrag pass ran.
    stats["graph_cleanup_applied"] = graph_cleanup
    if cleanup_stats !== nothing
        for (key, value) in cleanup_stats
            stats[key] = value
        end
    end

    return AssemblyResult(contigs, contig_names; graph = graph,
        assembly_stats = stats, fastq_contigs = contig_records)
end

"""
    _assemble_hybrid_olc(reads, config::AssemblyConfig) -> AssemblyResult

Hybrid-OLC route (a), td-yymj: run Stage-1 correction, then hand the corrected
reads to an EXTERNAL overlap-layout-consensus assembler instead of the native
graph-HMM re-assembly. Contiguity is inherited from a tool tuned for it while the
per-base accuracy gain is contributed by Stage 1.

Reuses `_run_stage1_correction` (which persists the corrected FASTQ) and honors its
ephemeral-cleanup contract: when `stage1.ephemeral` (no `config.output_dir`), this
function deletes the corrected FASTQ and the external assembler's temp output dir
after reading the contigs; when the caller supplied `output_dir`, both are left in
place under it. Dispatched only via `assemble_genome` when `config.layout == :olc`
(the constructor guarantees that implies `corrector == :iterative`).

Both single-input arms are wired: short-read (:megahit/:metaspades, td-yymj)
and long-read (:flye/:metaflye/:canu/:hifiasm, td-wvto), routed by
sequencing_tech. Paired-short R1/R2 plus long reads use the separate
three-input `assemble_hybrid` contract below.
"""
function _assemble_hybrid_olc(
        reads::Any,
        config::AssemblyConfig;
        correction_runner::Function = _run_stage1_correction,
        olc_runner::Function = _run_olc_tool,
        contig_wrapper::Function = _wrap_external_contigs,
        after_corrected_identity_adoption_hook::Function =
            (_path::AbstractString, _identity::NamedTuple) -> nothing,
        temp_directory_creator::Function = () -> mktempdir(; cleanup = false),
        exact_file_remover::Function = _remove_exact_owned_assembly_file!,
        exact_directory_remover::Function =
            _remove_exact_owned_assembly_directory!,
)::Any
    tool = _resolve_olc_tool(config)
    _log_info(config,
        "Hybrid-OLC route (a): Stage-1 correction -> external assembler :$(tool)")
    stage1 = correction_runner(
        reads,
        config;
        materialize_corrected_reads = false,
    )
    corrected_fastq_identity = _adopt_stage1_corrected_fastq_identity(
        stage1,
        stage1.corrected_fastq,
        "hybrid-OLC consumer";
        allow_legacy_identity_fallback =
            correction_runner !== _run_stage1_correction,
    )
    corrected_fastq_cleanup_runner = () ->
        _cleanup_owned_assembly_artifacts!(
            (corrected_fastq_identity,),
            (),
            "hybrid-OLC corrected FASTQ cleanup";
            exact_file_remover,
            exact_directory_remover,
        )
    try
        after_corrected_identity_adoption_hook(
            corrected_fastq_identity.path,
            corrected_fastq_identity,
        )
        _require_current_stage1_corrected_fastq_identity(
            corrected_fastq_identity,
            "hybrid-OLC consumer",
        )
    catch primary_error
        if stage1.ephemeral
            Mycelia._run_cleanup_after_primary_error!(
                corrected_fastq_cleanup_runner,
                primary_error,
                "hybrid-OLC corrected FASTQ cleanup failed while preserving " *
                "the primary identity-adoption failure";
                cleanup_evidence = corrected_fastq_identity.path,
            )
        end
        Base.rethrow()
    end
    # The external assembler writes into its own output dir. Co-locate it with the
    # persisted corrected FASTQ when the caller owns output_dir; otherwise a temp
    # dir cleaned alongside the ephemeral corrected FASTQ.
    olc_outdir = if config.output_dir === nothing
        try
            temp_directory_creator()
        catch primary_error
            cleanup_file_identities = stage1.ephemeral ?
                                      (corrected_fastq_identity,) : ()
            Mycelia._run_cleanup_after_primary_error!(
                () -> _cleanup_owned_assembly_artifacts!(
                    cleanup_file_identities,
                    (),
                    "hybrid-OLC owned-artifact cleanup";
                    exact_file_remover,
                    exact_directory_remover,
                ),
                primary_error,
                "hybrid-OLC cleanup failed while preserving the primary " *
                "assembler-root creation failure";
                cleanup_evidence = corrected_fastq_identity.path,
            )
            Base.rethrow()
        end
    else
        mkpath(joinpath(config.output_dir, "olc_$(tool)"))
    end
    olc_outdir_identity = config.output_dir === nothing ?
                          _owned_assembly_artifact_identity(
        olc_outdir,
        :directory,
        "hybrid-OLC assembler root",
    ) : nothing
    cleanup_file_identities = stage1.ephemeral ?
                              (corrected_fastq_identity,) : ()
    cleanup_directory_identities = olc_outdir_identity === nothing ?
                                   () : (olc_outdir_identity,)
    cleanup_runner = () -> _cleanup_owned_assembly_artifacts!(
        cleanup_file_identities,
        cleanup_directory_identities,
        "hybrid-OLC owned-artifact cleanup";
        exact_file_remover,
        exact_directory_remover,
    )
    # Stale-output guard: the external wrappers skip re-running when their contigs
    # file already exists, so a reused (non-empty) output_dir would silently return
    # a PRIOR run's assembly, ignoring THESE corrected reads. Warn loudly.
    if config.output_dir !== nothing && !isempty(readdir(olc_outdir))
        @warn "hybrid-OLC: assembler output dir is non-empty; the external tool may " *
              "skip re-running and return a STALE prior assembly — use a fresh " *
              "output_dir per run." olc_outdir
    end
    assembled_result = try
        _require_current_stage1_corrected_fastq_identity(
            corrected_fastq_identity,
            "hybrid-OLC consumer before assembler consumption",
        )
        contigs_fasta = olc_runner(
            tool,
            corrected_fastq_identity.path,
            olc_outdir,
            config,
        )
        if !isfile(contigs_fasta)
            error("external OLC assembler :$(tool) produced no contigs file " *
                  "(expected at $(contigs_fasta))")
        end
        _log_info(config, "External :$(tool) assembly complete; wrapping contigs")
        contig_wrapper(contigs_fasta, tool, config, stage1)
    catch primary_error
        Mycelia._run_cleanup_after_primary_error!(
            cleanup_runner,
            primary_error,
            "hybrid-OLC cleanup failed while preserving the primary " *
            "assembly failure";
            cleanup_evidence = (
                corrected_fastq_identity.path,
                olc_outdir,
            ),
        )
        Base.rethrow()
    end
    cleanup_runner()
    return assembled_result
end

"""
    _correction_profile_technologies() -> Tuple

Exact sequencing-technology profiles understood by the read corrector. This is
intentionally distinct from assembler-family routing: PacBio CLR and HiFi are
both long reads, but they must not share an error model.
"""
function _correction_profile_technologies()::Tuple
    return (
        :illumina,
        :ultima,
        :nanopore,
        :pacbio,
        :pacbio_clr,
        :pacbio_hifi,
    )
end

"""
    _olc_taxonomy() -> NamedTuple

Single source of truth for the hybrid-OLC tool taxonomy: which sequencing techs
are short- vs long-read, and which external assemblers serve each class. The
constructor validation (`_valid_seq_techs`, `:auto` resolution) and the per-tool
adapter all read from THIS table so they cannot drift out of sync. (Drift is
exactly what let a stale `:metaflye` branch masquerade as "wired" before td-yymj's
review.) The "taxonomy single-source" test in `hybrid_olc_config_test.jl` asserts
`:auto` resolves to a member of the wired-tool set for every valid tech, and that
`_run_olc_tool` rejects a tool not in it. The adapter-exhaustiveness test in the
same file iterates every wired tool through `_run_olc_tool` via the `wrappers`
stub seam, so conda and the real assembler wrappers do not run (td-yguy).
"""
function _olc_taxonomy()
    return (
        short_read_techs = (:illumina, :ultima),
        long_read_techs = (
            :nanopore,
            :pacbio,
            :pacbio_clr,
            :pacbio_hifi,
        ),
        short_read_tools = (:megahit, :metaspades),
        long_read_tools = (:flye, :metaflye, :canu, :hifiasm)
    )
end

"""
    _resolve_olc_tool(config::AssemblyConfig) -> Symbol

Resolve `config.olc_tool` to a concrete external assembler. An explicit tool is
returned as-is (the constructor already validated it against `sequencing_tech`).
`:auto` picks by read type: a short-read tech → `:megahit` (single-end-robust
short-read layout), a long-read tech → `:flye` (general long-read assembler that
handles both Nanopore and PacBio via its read-type flag).
"""
function _resolve_olc_tool(config::AssemblyConfig)
    config.olc_tool == :auto || return config.olc_tool
    return config.sequencing_tech in _olc_taxonomy().short_read_techs ? :megahit : :flye
end

"""
    _flye_read_type(sequencing_tech::Symbol) -> String

Map the corrector's read tech to a Flye/metaFlye `--read-type` flag. The reads are
Stage-1 corrector output, so the error-corrected (`-corr`) profiles fit for
Nanopore and CLR. HiFi retains Flye's exact `pacbio-hifi` chemistry flag.
Fails loud on an unexpected tech rather than silently defaulting.
"""
function _flye_read_type(sequencing_tech::Symbol)::String
    if sequencing_tech == :nanopore
        return "nano-corr"
    elseif sequencing_tech in (:pacbio, :pacbio_clr)
        return "pacbio-corr"
    elseif sequencing_tech == :pacbio_hifi
        return "pacbio-hifi"
    else
        error("_flye_read_type: unexpected sequencing_tech :$(sequencing_tech) " *
              "(expected :nanopore, :pacbio, :pacbio_clr, or :pacbio_hifi).")
    end
end

"""
    _canu_read_type(sequencing_tech::Symbol) -> String

Canu's coarse read-type flag (`nanopore` | `pacbio`). Fails loud on an unexpected
tech rather than silently defaulting to PacBio.
"""
function _canu_read_type(sequencing_tech::Symbol)::String
    if sequencing_tech == :nanopore
        return "nanopore"
    elseif sequencing_tech in (:pacbio, :pacbio_clr, :pacbio_hifi)
        return "pacbio"
    else
        error("_canu_read_type: unexpected sequencing_tech :$(sequencing_tech) " *
              "(expected :nanopore or a PacBio profile).")
    end
end

"""
    _default_olc_tool_wrappers() -> NamedTuple

Default assembler wrappers used by `_run_olc_tool`. Tests pass a stub
NamedTuple via the `wrappers` keyword so conda and subprocess never run
(td-yguy). Keys must stay in lockstep with `_olc_taxonomy()`'s wired tools;
the "production default wrappers stay in lockstep" test in
`hybrid_olc_config_test.jl` pins the key set, each value's arity and its
`Mycelia.run_*` target.
"""
function _default_olc_tool_wrappers()
    return (
        megahit = (fastq, out, options) -> Mycelia.run_megahit(;
            options..., fastq1 = fastq, outdir = out),
        metaspades = (fastq, out, options) -> Mycelia.run_metaspades(;
            options..., fastq1 = fastq, outdir = out),
        flye = (fastq, out, options, read_type) -> Mycelia.run_flye(;
            options..., fastq = fastq, outdir = out, read_type = read_type),
        metaflye = (fastq, out, options, read_type) -> Mycelia.run_metaflye(;
            options..., fastq = fastq, outdir = out, read_type = read_type),
        canu = (fastq, out, options, read_type) -> Mycelia.run_canu(;
            options..., fastq = fastq, outdir = out, read_type = read_type),
        hifiasm = (fastq, out, options) -> Mycelia.run_hifiasm(;
            options..., fastq = fastq, outdir = out),
    )
end

"""
    _run_olc_tool(tool, corrected_fastq, outdir, config; wrappers) -> contigs_fasta_path::String

Per-tool argument adapter: the external-assembler wrappers have non-uniform
signatures, so map each wired `tool` onto its wrapper call and return the path to
its primary-contigs FASTA. Short-read assemblers (`:megahit`, `:metaspades`) take
`fastq1` (single-end — the corrector emits ONE corrected FASTQ); long-read
assemblers take a single `fastq` plus a read-type flag derived from
`sequencing_tech`. hifiasm exposes contigs via `hifiasm_primary_contigs` rather
than a return field; Flye/metaFlye/Canu return their assembly under `.assembly`.

`config.olc_options` is splatted in FIRST so the route's managed keywords
(`fastq1`/`fastq`/`outdir`/`read_type`) always win over a caller-supplied option —
Julia resolves duplicate keywords rightmost-wins, so managed keys must come last.
(The constructor also rejects reserved keys — incl. `:read_type` — but this
ordering keeps the invariant even if that guard is ever relaxed.)

`wrappers` defaults to `_default_olc_tool_wrappers()`. Tests replace it with
stubs so this adapter can be exercised without conda or a real assembler.
"""
function _run_olc_tool(tool::Symbol, corrected_fastq::AbstractString,
        outdir::AbstractString, config::AssemblyConfig;
        wrappers::NamedTuple = _default_olc_tool_wrappers())::String
    fastq = String(corrected_fastq)
    out = String(outdir)
    if tool == :megahit
        result = wrappers.megahit(fastq, out, config.olc_options)
        return result.contigs
    elseif tool == :metaspades
        result = wrappers.metaspades(fastq, out, config.olc_options)
        return result.contigs
    elseif tool == :flye
        result = wrappers.flye(fastq, out, config.olc_options,
            _flye_read_type(config.sequencing_tech))
        return result.assembly
    elseif tool == :metaflye
        result = wrappers.metaflye(fastq, out, config.olc_options,
            _flye_read_type(config.sequencing_tech))
        return result.assembly
    elseif tool == :canu
        # genome_size comes from olc_options (required — constructor-validated).
        result = wrappers.canu(fastq, out, config.olc_options,
            _canu_read_type(config.sequencing_tech))
        return result.assembly
    elseif tool == :hifiasm
        result = wrappers.hifiasm(fastq, out, config.olc_options)
        contigs = Mycelia.hifiasm_primary_contigs(result)
        contigs === nothing && error("_run_olc_tool: hifiasm produced no primary " *
              "contigs (.p_ctg.fa) in $(out)")
        return contigs
    else
        _tax = _olc_taxonomy()
        error("_run_olc_tool: :$(tool) is not a wired OLC tool; expected one of " *
              "$((_tax.short_read_tools..., _tax.long_read_tools...)).")
    end
end

"""
One independently corrected read set supplied to a multi-input assembler.
"""
struct _CorrectedReadSet
    path::String
    count::Int
    technology::Symbol
    provenance::Dict{String, Any}
end

function _unreported_correction_provenance(
        technology::Symbol,
)::Dict{String, Any}
    availability = Dict{String, Bool}(
        "knobs" => false,
        "max_k" => false,
        "indel_params" => false,
        "substitution_error_rate" => false,
    )
    return Dict{String, Any}(
        "status" => "unavailable",
        "technology" => String(technology),
        "availability" => availability,
        "knobs" => nothing,
        "max_k" => nothing,
        "indel_params" => nothing,
        "substitution_error_rate" => nothing,
    )
end

function _CorrectedReadSet(
        path::AbstractString,
        count::Int,
        technology::Symbol,
)::_CorrectedReadSet
    return _CorrectedReadSet(
        String(path),
        count,
        technology,
        _unreported_correction_provenance(technology),
    )
end

struct _CorrectedPairedShortLong
    short_r1::_CorrectedReadSet
    short_r2::_CorrectedReadSet
    long_reads::_CorrectedReadSet
end

function _multi_input_prebound_snapshot_contract(
        corrected::_CorrectedReadSet,
        label::AbstractString,
)::NamedTuple
    haskey(corrected.provenance, "consumed_snapshot_content") || error(
        "corrected $(label) is missing its workflow-owned snapshot contract.",
    )
    bound = corrected.provenance["consumed_snapshot_content"]
    bound isa AbstractDict || error(
        "corrected $(label) snapshot contract has an invalid shape.",
    )
    for key in ("path", "size_bytes", "sha256")
        haskey(bound, key) || error(
            "corrected $(label) snapshot contract is missing $(key).",
        )
    end
    normalized_path = normpath(abspath(corrected.path))
    normalized_path == normpath(abspath(String(bound["path"]))) || error(
        "corrected $(label) path diverged from its bound snapshot contract.",
    )
    isfile(normalized_path) && !islink(normalized_path) || error(
        "corrected $(label) snapshot must be a regular non-symlink file.",
    )
    canonical_path = realpath(normalized_path)
    canonical_path == normalized_path || error(
        "corrected $(label) snapshot resolves through a symlink component.",
    )
    status = stat(normalized_path)
    filesize(normalized_path) == bound["size_bytes"] || error(
        "corrected $(label) snapshot size diverged from its bound contract.",
    )
    return (;
        path = normalized_path,
        canonical_path,
        size_bytes = Int(bound["size_bytes"]),
        sha256 = String(bound["sha256"]),
        device = UInt64(status.device),
        inode = UInt64(status.inode),
    )
end

function _multi_input_prebound_snapshot_contract(
        inputs::_CorrectedPairedShortLong,
)::NamedTuple
    return (;
        short_r1 = _multi_input_prebound_snapshot_contract(
            inputs.short_r1,
            "short_r1",
        ),
        short_r2 = _multi_input_prebound_snapshot_contract(
            inputs.short_r2,
            "short_r2",
        ),
        long_reads = _multi_input_prebound_snapshot_contract(
            inputs.long_reads,
            "long_reads",
        ),
    )
end

struct _WorkflowPathIdentity
    device::UInt64
    inode::UInt64
end

function _workflow_path_identity(
        path::AbstractString,
        label::AbstractString,
)::_WorkflowPathIdentity
    normalized_path = normpath(abspath(String(path)))
    if islink(normalized_path) || !ispath(normalized_path)
        error(
            "$(label) must be an existing, non-symlink path before its " *
            "filesystem identity can be captured: $(normalized_path).",
        )
    end
    status = stat(normalized_path)
    return _WorkflowPathIdentity(status.device, status.inode)
end

function _require_unchanged_workflow_path_identity(
        path::AbstractString,
        expected::_WorkflowPathIdentity,
        label::AbstractString,
)::_WorkflowPathIdentity
    observed = _workflow_path_identity(path, label)
    observed == expected || error(
        "$(label) changed filesystem identity: expected " *
        "device=$(expected.device), inode=$(expected.inode); observed " *
        "device=$(observed.device), inode=$(observed.inode) at " *
        "$(normpath(abspath(String(path)))).",
    )
    return observed
end

"""
Minimal ownership record retained until multi-input workflow cleanup.

Stage-1 correction results can contain full graphs and in-memory read vectors.
Keeping only the corrected FASTQ path and its ownership bit prevents three
independent correction graphs from remaining live while the external assembler
runs. The captured filesystem identity also prevents cleanup from deleting a
regular-file replacement installed at the same path.
"""
struct _Stage1CleanupToken
    corrected_fastq::String
    ephemeral::Bool
    identity::_WorkflowPathIdentity
end

function _Stage1CleanupToken(
        corrected_fastq::AbstractString,
        ephemeral::Bool,
)::_Stage1CleanupToken
    # Compatibility-only constructor for injected legacy correction runners and
    # direct tests that predate the producer identity contract. Production
    # consumers call the identity-bearing constructor below.
    normalized_fastq = normpath(abspath(String(corrected_fastq)))
    identity = _workflow_path_identity(
        normalized_fastq,
        "corrected FASTQ cleanup target",
    )
    return _Stage1CleanupToken(normalized_fastq, ephemeral, identity)
end

function _Stage1CleanupToken(
        corrected_fastq::AbstractString,
        ephemeral::Bool,
        producer_identity::NamedTuple,
)::_Stage1CleanupToken
    normalized_identity = _normalize_stage1_corrected_fastq_identity(
        corrected_fastq,
        producer_identity,
        "multi-input cleanup token",
    )
    _require_current_stage1_corrected_fastq_identity(
        normalized_identity,
        "multi-input cleanup token",
    )
    return _Stage1CleanupToken(
        normalized_identity.path,
        ephemeral,
        _WorkflowPathIdentity(
            normalized_identity.device,
            normalized_identity.inode,
        ),
    )
end

function _prepare_read_source(source::AbstractString)::Vector{String}
    return [String(source)]
end

function _prepare_read_source(
        sources::AbstractVector{<:AbstractString},
)::Vector{String}
    return String.(sources)
end

function _prepare_read_source(records::Any)::Any
    prepared = collect(records)
    if all(record -> record isa AbstractString, prepared)
        return String[String(record) for record in prepared]
    end
    return prepared
end

function _validate_distinct_read_source_objects(
        short_r1::Any,
        short_r2::Any,
        long_reads::Any,
)::Nothing
    short_r1 === short_r2 && throw(ArgumentError(
        "input paired short-read R1 and R2 sources must be distinct.",
    ))
    if short_r1 === long_reads || short_r2 === long_reads
        throw(ArgumentError(
            "Long-read input must be distinct from paired short-read R1 and R2 sources.",
        ))
    end
    return nothing
end

function _validate_distinct_in_memory_read_records(
        short_r1::Any,
        short_r2::Any,
        long_reads::Any,
)::Nothing
    first_owners = IdDict{FASTX.FASTQ.Record, Tuple{String, Int}}()
    for (label, reads) in (
            ("short_r1", short_r1),
            ("short_r2", short_r2),
            ("long_reads", long_reads),
    )
        _read_source_paths(reads) === nothing || continue
        for (record_index, record) in enumerate(reads)
            record isa FASTX.FASTQ.Record || continue
            if haskey(first_owners, record)
                first_label, first_index = first_owners[record]
                first_label == label && continue
                throw(ArgumentError(
                    "input read roles share an in-memory FASTQ record object: " *
                    "$(first_label) record $(first_index) and $(label) record " *
                    "$(record_index).",
                ))
            end
            first_owners[record] = (label, record_index)
        end
    end
    return nothing
end

struct _ReadIdentity
    identifier::String
    description::String
end

function _read_identity(record::Any)::_ReadIdentity
    record isa FASTX.FASTQ.Record || throw(ArgumentError(
        "Read identifier validation requires FASTQ records.",
    ))
    return _ReadIdentity(
        String(FASTX.identifier(record)),
        String(FASTX.description(record)),
    )
end

function _validate_explicit_pair_roles(
        r1_identity::_ReadIdentity,
        r2_identity::_ReadIdentity,
        stage::AbstractString,
        record_number::Int,
)::Nothing
    r1_role = Mycelia._fastq_explicit_pair_role(
        r1_identity.identifier,
        r1_identity.description,
    )
    r2_role = Mycelia._fastq_explicit_pair_role(
        r2_identity.identifier,
        r2_identity.description,
    )
    roles_valid = (r1_role === nothing && r2_role === nothing) ||
                  (r1_role == 1 && r2_role == 2)
    roles_valid || throw(ArgumentError(
        "$(stage) paired short reads have invalid explicit mate roles at " *
        "record $(record_number): R1=$(repr(r1_identity.identifier)), " *
        "R2=$(repr(r2_identity.identifier)); expected R1 role 1 then R2 " *
        "role 2 from /1,/2 suffixes or CASAVA descriptions.",
    ))
    return nothing
end

function _validate_corrected_explicit_pair_roles(
        input_r1_identity::_ReadIdentity,
        input_r2_identity::_ReadIdentity,
        corrected_r1_identity::_ReadIdentity,
        corrected_r2_identity::_ReadIdentity,
        record_number::Int,
)::Nothing
    input_r1_role = Mycelia._fastq_explicit_pair_role(
        input_r1_identity.identifier,
        input_r1_identity.description,
    )
    input_r2_role = Mycelia._fastq_explicit_pair_role(
        input_r2_identity.identifier,
        input_r2_identity.description,
    )
    corrected_r1_role = Mycelia._fastq_explicit_pair_role(
        corrected_r1_identity.identifier,
        corrected_r1_identity.description,
    )
    corrected_r2_role = Mycelia._fastq_explicit_pair_role(
        corrected_r2_identity.identifier,
        corrected_r2_identity.description,
    )
    effective_r1_role = corrected_r1_role === nothing ?
                        input_r1_role : corrected_r1_role
    effective_r2_role = corrected_r2_role === nothing ?
                        input_r2_role : corrected_r2_role
    roles_valid =
        (effective_r1_role === nothing && effective_r2_role === nothing) ||
        (effective_r1_role == 1 && effective_r2_role == 2)
    roles_valid || throw(ArgumentError(
        "corrected paired short reads have invalid explicit mate roles at " *
        "record $(record_number): " *
        "R1=$(repr(corrected_r1_identity.identifier)), " *
        "R2=$(repr(corrected_r2_identity.identifier)); expected R1 role 1 " *
        "then R2 role 2, allowing omitted corrected descriptions to inherit " *
        "their validated input roles.",
    ))
    return nothing
end

abstract type _AbstractReadIdentifierCursor end

mutable struct _FileReadIdentifierCursor <: _AbstractReadIdentifierCursor
    sources::Vector{String}
    source_index::Int
    reader::Any
    reader_state::Any
    reader_started::Bool
end

mutable struct _RecordReadIdentifierCursor <: _AbstractReadIdentifierCursor
    records::Any
    record_index::Int
end

function _read_identifier_cursor(
        sources::AbstractVector{<:AbstractString},
)::_FileReadIdentifierCursor
    return _FileReadIdentifierCursor(String.(sources), 1, nothing, nothing, false)
end

function _read_identifier_cursor(records::Any)::_RecordReadIdentifierCursor
    return _RecordReadIdentifierCursor(records, 1)
end

function _next_read_identity!(
        cursor::_RecordReadIdentifierCursor,
)::Union{Nothing, _ReadIdentity}
    if cursor.record_index > length(cursor.records)
        return nothing
    end
    record = cursor.records[cursor.record_index]
    cursor.record_index += 1
    return _read_identity(record)
end

function _next_read_identity!(
        cursor::_FileReadIdentifierCursor,
)::Union{Nothing, _ReadIdentity}
    while cursor.source_index <= length(cursor.sources)
        if cursor.reader === nothing
            cursor.reader = Mycelia.open_fastx(cursor.sources[cursor.source_index])
            cursor.reader_state = nothing
            cursor.reader_started = false
        end

        next_record = if cursor.reader_started
            iterate(cursor.reader, cursor.reader_state)
        else
            cursor.reader_started = true
            iterate(cursor.reader)
        end
        if next_record === nothing
            close(cursor.reader)
            cursor.reader = nothing
            cursor.source_index += 1
            continue
        end

        record, cursor.reader_state = next_record
        return _read_identity(record)
    end
    return nothing
end

function _close_read_identifier_cursor!(
        cursor::_RecordReadIdentifierCursor,
)::Nothing
    return nothing
end

function _close_read_identifier_cursor!(
        cursor::_FileReadIdentifierCursor,
)::Nothing
    if cursor.reader !== nothing
        close(cursor.reader)
        cursor.reader = nothing
    end
    return nothing
end

function _drain_read_identifier_cursor!(
        cursor::_AbstractReadIdentifierCursor,
        count::Int,
)::Int
    while _next_read_identity!(cursor) !== nothing
        count += 1
    end
    return count
end

function _read_paths_refer_to_same_file(
        path_1::AbstractString,
        path_2::AbstractString,
)::Bool
    if ispath(path_1) && ispath(path_2)
        return Base.Filesystem.samefile(path_1, path_2)
    end
    return abspath(path_1) == abspath(path_2)
end

function _read_source_paths(reads::Any)::Union{Nothing, Vector{String}}
    if reads isa AbstractString
        return [String(reads)]
    elseif reads isa AbstractVector{<:AbstractString}
        return String.(reads)
    end
    return nothing
end

function _require_path_backed_fastq_sources(
        reads::Any,
        label::AbstractString,
        ;
        reader_closer::Function = close,
)::Nothing
    paths = _read_source_paths(reads)
    paths === nothing && return nothing
    for (source_index, path) in enumerate(paths)
        normalized_path = abspath(path)
        isfile(normalized_path) || throw(ArgumentError(
            "$(label) source $(source_index) is not a file: " *
            "$(normalized_path).",
        ))
        reader = try
            Mycelia.open_fastx(normalized_path)
        catch caught
            caught isa InterruptException && rethrow()
            throw(ArgumentError(
                "$(label) source $(source_index) is not valid FASTQ: " *
                "$(normalized_path). Cause: $(sprint(showerror, caught))",
            ))
        end
        try
            Mycelia._run_with_cleanup!(
                () -> begin
                    for (record_index, record) in enumerate(reader)
                        record isa FASTX.FASTQ.Record || throw(ArgumentError(
                            "$(label) source $(source_index) record " *
                            "$(record_index) is not FASTQ: $(normalized_path).",
                        ))
                    end
                    return nothing
                end,
                () -> reader_closer(reader),
                "$(label) source $(source_index) FASTQ reader cleanup failed " *
                "while preserving the primary validation failure";
                cleanup_evidence = normalized_path,
            )
        catch caught
            caught isa InterruptException && rethrow()
            throw(ArgumentError(
                "$(label) source $(source_index) is not valid FASTQ: " *
                "$(normalized_path). Cause: $(sprint(showerror, caught))",
            ))
        end
    end
    return nothing
end

function _validate_unique_read_source_paths(
        reads::Any,
        label::AbstractString,
)::Nothing
    paths = _read_source_paths(reads)
    paths === nothing && return nothing
    for first_index in eachindex(paths)
        for second_index in (first_index + 1):lastindex(paths)
            _read_paths_refer_to_same_file(
                paths[first_index],
                paths[second_index],
            ) || continue
            throw(ArgumentError(
                "input $(label) sources must be distinct; entries " *
                "$(first_index) and $(second_index) refer to the same file.",
            ))
        end
    end
    return nothing
end

function _read_sources_overlap(reads_1::Any, reads_2::Any)::Bool
    reads_1 === reads_2 && return true
    paths_1 = _read_source_paths(reads_1)
    paths_2 = _read_source_paths(reads_2)
    if paths_1 !== nothing && paths_2 !== nothing
        return any(
            _read_paths_refer_to_same_file(path_1, path_2)
            for path_1 in paths_1 for path_2 in paths_2
        )
    end
    return false
end

function _update_multi_input_digest_uint64!(
        context::Mycelia.SHA.SHA2_256_CTX,
        value::UInt64,
)::Nothing
    buffer = Vector{UInt8}(undef, 8)
    @inbounds for index in eachindex(buffer)
        shift = 64 - 8 * index
        buffer[index] = UInt8((value >> shift) & 0xff)
    end
    Mycelia.SHA.update!(context, buffer)
    return nothing
end

function _update_multi_input_digest_field!(
        context::Mycelia.SHA.SHA2_256_CTX,
        value::AbstractString,
)::Nothing
    bytes = codeunits(String(value))
    _update_multi_input_digest_uint64!(context, UInt64(length(bytes)))
    Mycelia.SHA.update!(context, bytes)
    return nothing
end

function _multi_input_file_sha256(path::AbstractString)::String
    return open(path, "r") do input
        bytes2hex(Mycelia.SHA.sha256(input))
    end
end

function _multi_input_path_content_identity(
        path::AbstractString,
        label::AbstractString,
        source_index::Int,
)::Dict{String, Any}
    normalized_path = normpath(abspath(String(path)))
    isfile(normalized_path) || throw(ArgumentError(
        "$(label) source $(source_index) is not a file: $(normalized_path).",
    ))
    canonical_path = realpath(normalized_path)
    return Dict{String, Any}(
        "kind" => "path",
        "source_index" => source_index,
        "path" => normalized_path,
        "canonical_path" => canonical_path,
        "size_bytes" => filesize(normalized_path),
        "sha256" => _multi_input_file_sha256(normalized_path),
    )
end

function _multi_input_path_set_sha256(
        sources::Vector{Dict{String, Any}},
)::String
    context = Mycelia.SHA.SHA2_256_CTX()
    _update_multi_input_digest_field!(context, "mycelia-path-set-v1")
    _update_multi_input_digest_uint64!(context, UInt64(length(sources)))
    for source in sources
        _update_multi_input_digest_field!(
            context,
            String(source["canonical_path"]),
        )
        _update_multi_input_digest_field!(context, String(source["sha256"]))
        _update_multi_input_digest_uint64!(
            context,
            UInt64(source["size_bytes"]),
        )
    end
    return bytes2hex(Mycelia.SHA.digest!(context))
end

function _multi_input_record_stream_content_identity(
        reads::Any,
        label::AbstractString,
        expected_count::Int,
)::Dict{String, Any}
    expected_count >= 0 || throw(ArgumentError(
        "$(label) expected FASTQ record count must be nonnegative.",
    ))
    content_context = Mycelia.SHA.SHA2_256_CTX()
    identifier_context = Mycelia.SHA.SHA2_256_CTX()
    _update_multi_input_digest_field!(content_context, "mycelia-fastq-set-v1")
    _update_multi_input_digest_field!(identifier_context, "mycelia-fastq-ids-v1")
    _update_multi_input_digest_uint64!(content_context, UInt64(expected_count))
    _update_multi_input_digest_uint64!(
        identifier_context,
        UInt64(expected_count),
    )
    observed_count = 0
    for (record_index, record) in enumerate(reads)
        record isa FASTX.FASTQ.Record || throw(ArgumentError(
            "$(label) in-memory source record $(record_index) is not FASTQ.",
        ))
        observed_count += 1
        identifier = String(FASTX.identifier(record))
        description = String(FASTX.description(record))
        sequence = FASTX.sequence(String, record)
        quality = String(FASTX.quality(record))
        _update_multi_input_digest_field!(identifier_context, identifier)
        for field in (identifier, description, sequence, quality)
            _update_multi_input_digest_field!(content_context, field)
        end
    end
    observed_count == expected_count || error(
        "$(label) stable FASTQ snapshot contains $(observed_count) records, " *
        "but $(expected_count) records were expected.",
    )
    return Dict{String, Any}(
        "kind" => "in_memory_fastq",
        "source_identity" => "in_memory:$(label)",
        "record_count" => observed_count,
        "identifier_sha256" => bytes2hex(
            Mycelia.SHA.digest!(identifier_context),
        ),
        "sha256" => bytes2hex(Mycelia.SHA.digest!(content_context)),
    )
end

function _multi_input_record_set_content_identity(
        reads::Any,
        label::AbstractString,
)::Dict{String, Any}
    return _multi_input_record_stream_content_identity(
        reads,
        label,
        length(reads),
    )
end

function _multi_input_source_content_identity(
        reads::Any,
        label::AbstractString,
)::Dict{String, Any}
    paths = _read_source_paths(reads)
    if paths === nothing
        return _multi_input_record_set_content_identity(reads, label)
    end
    sources = Dict{String, Any}[
        _multi_input_path_content_identity(path, label, source_index)
        for (source_index, path) in enumerate(paths)
    ]
    return Dict{String, Any}(
        "kind" => "path_set",
        "source_count" => length(sources),
        "sources" => sources,
        "sha256" => _multi_input_path_set_sha256(sources),
    )
end

function _multi_input_source_content_contract(
        short_r1::Any,
        short_r2::Any,
        long_reads::Any,
        ;
        identity_reader::Function = _multi_input_source_content_identity,
)::Dict{String, Any}
    return Dict{String, Any}(
        "schema" => "mycelia-paired-short-long-input-content-v1",
        "short_r1" => identity_reader(
            short_r1,
            "short_r1",
        ),
        "short_r2" => identity_reader(
            short_r2,
            "short_r2",
        ),
        "long_reads" => identity_reader(
            long_reads,
            "long_reads",
        ),
    )
end

function _multi_input_snapshot_source_content_identity(
        snapshot::AbstractDict,
)::Dict{String, Any}
    snapshot["kind"] == "workflow_owned_stable_snapshot_set" || error(
        "multi-input source snapshot has an unsupported contract kind.",
    )
    sources = Dict{String, Any}[
        Dict{String, Any}(
            "kind" => "path",
            "source_index" => source_index,
            "path" => String(source["path"]),
            "canonical_path" => String(source["path"]),
            "size_bytes" => source["size_bytes"],
            "sha256" => String(source["sha256"]),
        ) for (source_index, source) in enumerate(snapshot["sources"])
    ]
    return Dict{String, Any}(
        "kind" => "path_set",
        "source_count" => length(sources),
        "sources" => sources,
        "sha256" => _multi_input_path_set_sha256(sources),
    )
end

mutable struct _MultiInputSnapshotBudget
    root::String
    ceiling::BigInt
    used::BigInt
    available_bytes_reader::Function
end

function _reserve_multi_input_snapshot_bytes!(
        budget::_MultiInputSnapshotBudget,
        byte_count::Integer,
        label::AbstractString,
)::Nothing
    bytes = BigInt(byte_count)
    bytes >= 0 || throw(ArgumentError(
        "$(label) snapshot byte reservation must be nonnegative.",
    ))
    next_used = budget.used + bytes
    next_used <= budget.ceiling || throw(ArgumentError(
        "$(label) would raise cumulative stable snapshot usage to " *
        "$(next_used) bytes, exceeding the configured ceiling of " *
        "$(budget.ceiling) bytes.",
    ))
    available_bytes = BigInt(budget.available_bytes_reader(budget.root))
    available_bytes >= bytes || throw(ArgumentError(
        "$(label) requires $(bytes) stable snapshot bytes but only " *
        "$(available_bytes) bytes are available under $(budget.root).",
    ))
    budget.used = next_used
    return nothing
end

function _cleanup_multi_input_partial_snapshot_after_error!(
        destination_path::AbstractString,
        destination_identity::Union{Nothing, NamedTuple},
        primary_error::Any,
        label::AbstractString,
        exact_file_remover::Function,
)::Nothing
    destination_identity === nothing && return nothing
    normalized_destination = normpath(abspath(String(destination_path)))
    _workflow_path_entry_exists(normalized_destination) || return nothing
    Mycelia._run_cleanup_after_primary_error!(
        () -> exact_file_remover(
            normalized_destination,
            destination_identity,
        ),
        primary_error,
        "$(label) exact partial-snapshot cleanup failed while preserving " *
        "the primary snapshot failure";
        cleanup_evidence = (;
            path = normalized_destination,
            expected_identity = destination_identity,
        ),
    )
    return nothing
end

function _multi_input_stable_path_snapshot!(
        source_path::AbstractString,
        destination_path::AbstractString,
        label::AbstractString,
        budget::_MultiInputSnapshotBudget;
        after_destination_open_hook::Function =
            (label, source, destination) -> nothing,
        after_stream_copy_hook::Function =
            (label, source, destination) -> nothing,
        descriptor_closer::Function = close,
        exact_file_remover::Function =
            Mycelia._remove_exact_assembly_durable_file!,
)::Dict{String, Any}
    normalized_source = normpath(abspath(String(source_path)))
    isfile(normalized_source) || throw(ArgumentError(
        "$(label) snapshot source is not a file: $(normalized_source).",
    ))
    canonical_source = realpath(normalized_source)
    initial_status = stat(canonical_source)
    initial_size = filesize(canonical_source)
    initial_size > 0 || throw(ArgumentError(
        "$(label) snapshot source must be non-empty: $(normalized_source).",
    ))
    _reserve_multi_input_snapshot_bytes!(budget, initial_size, label)
    normalized_destination = normpath(abspath(String(destination_path)))
    mkpath(dirname(normalized_destination))
    destination_parent = dirname(normalized_destination)
    destination_parent_identity = _workflow_path_identity(
        destination_parent,
        "$(label) stable snapshot parent",
    )
    destination_identity = nothing
    source_sha256 = nothing
    consumed_sha256 = nothing
    input = nothing
    output = nothing
    try
        input = Base.Filesystem.open(
            canonical_source,
            Base.JL_O_RDONLY |
            Base.JL_O_NOFOLLOW |
            Base.JL_O_CLOEXEC,
        )
        Mycelia._run_with_cleanup!(
            () -> begin
                input_status = stat(input)
                input_status.device == initial_status.device &&
                    input_status.inode == initial_status.inode &&
                    filesize(input) == initial_size || error(
                        "$(label) changed before its stable snapshot was copied.",
                    )
                output = Base.Filesystem.open(
                    normalized_destination,
                    Base.JL_O_RDWR |
                    Base.JL_O_CREAT |
                    Base.JL_O_EXCL |
                    Base.JL_O_NOFOLLOW |
                    Base.JL_O_CLOEXEC,
                    0o600,
                )
                output_status = stat(output)
                destination_identity = (;
                    path = normalized_destination,
                    device = output_status.device,
                    inode = output_status.inode,
                )
                after_destination_open_hook(
                    label,
                    canonical_source,
                    normalized_destination,
                )
                streamed_context = Mycelia.SHA.SHA2_256_CTX()
                remaining = initial_size
                buffer = Vector{UInt8}(undef, 1024 * 1024)
                while remaining > 0
                    requested = min(length(buffer), remaining)
                    count = readbytes!(input, buffer, requested)
                    count > 0 || error(
                        "$(label) shrank while its stable snapshot was copied.",
                    )
                    bytes = @view buffer[1:count]
                    Mycelia.SHA.update!(streamed_context, bytes)
                    write(output, bytes) == count || error(
                        "$(label) stable snapshot write was incomplete.",
                    )
                    remaining -= count
                end
                eof(input) || error(
                    "$(label) grew while its stable snapshot was copied.",
                )
                streamed_sha256 = bytes2hex(
                    Mycelia.SHA.digest!(streamed_context),
                )
                source_sha256 = streamed_sha256
                after_stream_copy_hook(
                    label,
                    canonical_source,
                    normalized_destination,
                )
                seekstart(input)
                rebound_source_sha256 = bytes2hex(Mycelia.SHA.sha256(input))
                rebound_input_status = stat(input)
                rebound_input_status.device == initial_status.device &&
                    rebound_input_status.inode == initial_status.inode &&
                    filesize(input) == initial_size || error(
                        "$(label) changed physical identity or size during its " *
                        "stable snapshot copy.",
                    )
                ccall(
                    :fsync,
                    Cint,
                    (Cint,),
                    reinterpret(Cint, Base.fd(output)),
                ) == 0 || throw(SystemError(
                    "fsync $(label) stable snapshot",
                    Base.Libc.errno(),
                ))
                seekstart(output)
                consumed_sha256 = bytes2hex(Mycelia.SHA.sha256(output))
                rebound_output_status = stat(output)
                rebound_output_status.device == destination_identity.device &&
                    rebound_output_status.inode == destination_identity.inode &&
                    filesize(output) == initial_size || error(
                        "$(label) stable snapshot destination changed while " *
                        "being hashed.",
                    )
                source_sha256 == rebound_source_sha256 == consumed_sha256 || error(
                        "$(label) source bytes changed while its stable snapshot " *
                        "was copied; refusing mixed consumed bytes.",
                    )
                ccall(
                    :fchmod,
                    Cint,
                    (Cint, Base.Cmode_t),
                    reinterpret(Cint, Base.fd(output)),
                    Base.Cmode_t(0o400),
                ) == 0 || throw(SystemError(
                    "fchmod $(label) stable snapshot",
                    Base.Libc.errno(),
                ))
                return nothing
            end,
            () -> Mycelia._run_cleanup_steps!(
                (
                    () -> begin
                        if output !== nothing && isopen(output)
                            descriptor_closer(output)
                        end
                        return nothing
                    end,
                    () -> begin
                        if input !== nothing && isopen(input)
                            descriptor_closer(input)
                        end
                        return nothing
                    end,
                ),
                "$(label) stable snapshot descriptors",
            ),
            "$(label) stable snapshot descriptor cleanup failed while " *
            "preserving the primary copy failure";
            cleanup_evidence = (;
                source = canonical_source,
                destination = normalized_destination,
            ),
        )
        final_status = stat(normalized_source)
        final_canonical = realpath(normalized_source)
        stable_source = initial_status.device == final_status.device &&
                        initial_status.inode == final_status.inode &&
                        initial_size == filesize(normalized_source) &&
                        canonical_source == final_canonical
        stable_source || error(
            "$(label) changed physical identity or size while its stable " *
            "snapshot was copied.",
        )
        _require_unchanged_workflow_path_identity(
            destination_parent,
            destination_parent_identity,
            "$(label) stable snapshot parent",
        )
        isfile(normalized_destination) && !islink(normalized_destination) ||
            error(
                "$(label) stable snapshot destination was replaced while " *
                "copied.",
            )
        destination_status = stat(normalized_destination)
        destination_identity == (;
            path = normalized_destination,
            device = destination_status.device,
            inode = destination_status.inode,
        ) || error(
            "$(label) stable snapshot destination was replaced while copied.",
        )
        return Dict{String, Any}(
            "kind" => "stable_path_snapshot",
            "source_path" => normalized_source,
            "source_canonical_path" => canonical_source,
            "path" => normalized_destination,
            "size_bytes" => initial_size,
            "source_sha256" => source_sha256,
            "consumed_sha256" => consumed_sha256,
            "sha256" => consumed_sha256,
        )
    catch caught
        _cleanup_multi_input_partial_snapshot_after_error!(
            normalized_destination,
            destination_identity,
            caught,
            label,
            exact_file_remover,
        )
        rethrow()
    end
end

function _multi_input_snapshot_extension(path::AbstractString)::String
    return endswith(lowercase(String(path)), ".gz") ? ".fastq.gz" : ".fastq"
end

function _multi_input_snapshot_semantic_identity(
        path::AbstractString,
        label::AbstractString,
        expected_count::Int,
        ;
        reader_closer::Function = close,
)::Dict{String, Any}
    reader = Mycelia.open_fastx(path)
    return Mycelia._run_with_cleanup!(
        () -> _multi_input_record_stream_content_identity(
            reader,
            label,
            expected_count,
        ),
        () -> reader_closer(reader),
        "$(label) stable snapshot reader cleanup failed while preserving " *
        "the primary semantic-validation failure";
        cleanup_evidence = String(path),
    )
end

function _materialize_multi_input_source_snapshot(
        reads::Any,
        label::AbstractString,
        workflow_root::AbstractString,
        budget::_MultiInputSnapshotBudget;
        after_in_memory_preflight_hook::Function =
            (label, records) -> nothing,
        after_destination_open_hook::Function =
            (label, source, destination) -> nothing,
        after_stream_copy_hook::Function =
            (label, source, destination) -> nothing,
        descriptor_closer::Function = close,
        exact_file_remover::Function =
            Mycelia._remove_exact_assembly_durable_file!,
)::NamedTuple
    snapshot_root = _require_workflow_child_directory(
        joinpath(workflow_root, "stable_inputs", String(label)),
        workflow_root,
        "$(label) stable input snapshot";
        create = true,
        require_existing = true,
    )
    paths = _read_source_paths(reads)
    snapshot_paths = String[]
    snapshot_records = Dict{String, Any}[]
    if paths === nothing
        snapshot_path = joinpath(snapshot_root, "input.fastq")
        serialized_bytes = 0
        record_count = 0
        for (record_index, record) in enumerate(reads)
            record isa FASTX.FASTQ.Record || throw(ArgumentError(
                "$(label) in-memory source record $(record_index) is not " *
                "FASTQ.",
            ))
            record_count += 1
            serialized_bytes += ncodeunits(string(record)) + 1
        end
        after_in_memory_preflight_hook(label, reads)
        _reserve_multi_input_snapshot_bytes!(
            budget,
            serialized_bytes,
            "$(label) in-memory source",
        )
        snapshot_root_identity = _workflow_path_identity(
            snapshot_root,
            "$(label) stable input snapshot root",
        )
        output = nothing
        writer = nothing
        output_identity = nothing
        try
            output = Base.Filesystem.open(
                snapshot_path,
                Base.JL_O_WRONLY |
                Base.JL_O_CREAT |
                Base.JL_O_EXCL |
                Base.JL_O_NOFOLLOW |
                Base.JL_O_CLOEXEC,
                0o600,
            )
            output_status = stat(output)
            output_identity = (;
                path = snapshot_path,
                device = output_status.device,
                inode = output_status.inode,
            )
            Mycelia._run_with_cleanup!(
                () -> begin
                    after_destination_open_hook(label, nothing, snapshot_path)
                    writer = FASTX.FASTQ.Writer(output)
                    for (record_index, record) in enumerate(reads)
                        record isa FASTX.FASTQ.Record || throw(ArgumentError(
                            "$(label) in-memory source record $(record_index) " *
                            "is not FASTQ.",
                        ))
                        FASTX.write(writer, record)
                    end
                    ccall(
                        :fchmod,
                        Cint,
                        (Cint, Base.Cmode_t),
                        reinterpret(Cint, Base.fd(output)),
                        Base.Cmode_t(0o400),
                    ) == 0 || throw(SystemError(
                        "fchmod $(label) stable in-memory snapshot",
                        Base.Libc.errno(),
                    ))
                    return nothing
                end,
                () -> Mycelia._run_cleanup_steps!(
                    (
                        () -> begin
                            if writer !== nothing
                                descriptor_closer(writer)
                            end
                            return nothing
                        end,
                        () -> begin
                            if output !== nothing && isopen(output)
                                descriptor_closer(output)
                            end
                            return nothing
                        end,
                    ),
                    "$(label) stable in-memory snapshot descriptors",
                ),
                "$(label) stable in-memory snapshot descriptor cleanup failed " *
                "while preserving the primary serialization failure";
                cleanup_evidence = snapshot_path,
            )
            _require_unchanged_workflow_path_identity(
                snapshot_root,
                snapshot_root_identity,
                "$(label) stable input snapshot root",
            )
            isfile(snapshot_path) && !islink(snapshot_path) || error(
                "$(label) stable in-memory snapshot was replaced while written.",
            )
            final_status = stat(snapshot_path)
            output_identity == (;
                path = snapshot_path,
                device = final_status.device,
                inode = final_status.inode,
            ) || error(
                "$(label) stable in-memory snapshot changed physical identity.",
            )
            filesize(snapshot_path) > 0 || error(
                "$(label) stable input snapshot is empty.",
            )
            filesize(snapshot_path) == serialized_bytes || error(
                "$(label) in-memory FASTQ serialization changed its exact " *
                "preflight byte count.",
            )
            push!(snapshot_paths, snapshot_path)
            push!(snapshot_records, Dict{String, Any}(
                "kind" => "stable_in_memory_snapshot",
                "path" => snapshot_path,
                "size_bytes" => filesize(snapshot_path),
                "sha256" => _multi_input_file_sha256(snapshot_path),
            ))
        catch caught
            _cleanup_multi_input_partial_snapshot_after_error!(
                snapshot_path,
                output_identity,
                caught,
                "$(label) stable in-memory snapshot",
                exact_file_remover,
            )
            rethrow()
        end
    else
        for (source_index, path) in enumerate(paths)
            snapshot_path = joinpath(
                snapshot_root,
                "source_$(source_index)$(_multi_input_snapshot_extension(path))",
            )
            push!(snapshot_records, _multi_input_stable_path_snapshot!(
                path,
                snapshot_path,
                "$(label) source $(source_index)",
                budget;
                after_destination_open_hook,
                after_stream_copy_hook,
                descriptor_closer,
                exact_file_remover,
            ))
            push!(snapshot_paths, snapshot_path)
        end
    end
    contract = Dict{String, Any}(
        "kind" => "workflow_owned_stable_snapshot_set",
        "source_count" => length(snapshot_records),
        "sources" => snapshot_records,
        "semantic_identity" => paths === nothing ?
                               _multi_input_snapshot_semantic_identity(
            only(snapshot_paths),
            label,
            record_count;
            reader_closer = descriptor_closer,
        ) : nothing,
        "sha256" => _multi_input_path_set_sha256(
            Dict{String, Any}[
                Dict{String, Any}(
                    "canonical_path" => record["path"],
                    "size_bytes" => record["size_bytes"],
                    "sha256" => record["sha256"],
                ) for record in snapshot_records
            ],
        ),
    )
    return (; reads = snapshot_paths, contract)
end

function _require_multi_input_snapshot_matches_original_contract(
        original::AbstractDict,
        snapshot::AbstractDict,
        label::AbstractString,
)::Nothing
    if original["kind"] == "in_memory_fastq"
        original == snapshot["semantic_identity"] || error(
            "$(label) in-memory source content changed while its stable " *
            "consumed snapshot was materialized.",
        )
        return nothing
    end
    original["kind"] == "path_set" || error(
        "$(label) has an unsupported original source-content contract.",
    )
    original_sources = original["sources"]
    snapshot_sources = snapshot["sources"]
    length(original_sources) == length(snapshot_sources) || error(
        "$(label) source count changed while stable snapshots were " *
        "materialized.",
    )
    for (source_index, (original_source, snapshot_source)) in enumerate(
            zip(original_sources, snapshot_sources),
    )
        original_source["size_bytes"] == snapshot_source["size_bytes"] &&
            original_source["sha256"] == snapshot_source["sha256"] || error(
                "$(label) source $(source_index) changed after original " *
                "provenance was bound and before its stable consumed " *
                "snapshot was materialized.",
            )
    end
    return nothing
end

function _materialize_multi_input_corrected_snapshot(
        corrected::_CorrectedReadSet,
        label::AbstractString,
        workflow_root::AbstractString,
        budget::_MultiInputSnapshotBudget;
        after_destination_open_hook::Function =
            (label, source, destination) -> nothing,
        after_stream_copy_hook::Function =
            (label, source, destination) -> nothing,
)::NamedTuple
    snapshot_root = _require_workflow_child_directory(
        joinpath(workflow_root, "stable_corrected"),
        workflow_root,
        "stable corrected-read snapshots";
        create = true,
        require_existing = true,
    )
    snapshot_path = joinpath(
        snapshot_root,
        "$(label)$(_multi_input_snapshot_extension(corrected.path))",
    )
    consumed_identity = _multi_input_stable_path_snapshot!(
        corrected.path,
        snapshot_path,
        "corrected $(label) FASTQ",
        budget;
        after_destination_open_hook,
        after_stream_copy_hook,
    )
    consumed_contract_identity = Dict{String, Any}(
        "kind" => "path",
        "source_index" => 1,
        "path" => snapshot_path,
        "canonical_path" => realpath(snapshot_path),
        "size_bytes" => consumed_identity["size_bytes"],
        "sha256" => consumed_identity["consumed_sha256"],
    )
    correction_output_identity = Dict{String, Any}(
        "kind" => "path",
        "source_index" => 1,
        "path" => consumed_identity["source_path"],
        "canonical_path" => consumed_identity["source_canonical_path"],
        "size_bytes" => consumed_identity["size_bytes"],
        "sha256" => consumed_identity["source_sha256"],
    )
    provenance = deepcopy(corrected.provenance)
    provenance["correction_output_content"] = correction_output_identity
    provenance["consumed_snapshot_content"] = consumed_identity
    consumed = _CorrectedReadSet(
        snapshot_path,
        corrected.count,
        corrected.technology,
        provenance,
    )
    return (;
        consumed,
        correction_output_identity,
        consumed_identity,
        consumed_contract_identity,
    )
end

function _verify_multi_input_source_content_contract(
        expected::Dict{String, Any},
        short_r1::Any,
        short_r2::Any,
        long_reads::Any,
        ;
        change_context::AbstractString = "during independent correction",
        identity_reader::Function = _multi_input_source_content_identity,
)::Nothing
    for (label, reads) in (
            ("short_r1", short_r1),
            ("short_r2", short_r2),
            ("long_reads", long_reads),
    )
        _verify_multi_input_source_read_set_content_identity(
            expected[label],
            reads,
            label;
            change_context,
            identity_reader,
        )
    end
    return nothing
end

function _verify_multi_input_source_read_set_content_identity(
        expected::AbstractDict,
        reads::Any,
        label::AbstractString;
        change_context::AbstractString,
        identity_reader::Function = _multi_input_source_content_identity,
)::Nothing
    observed = identity_reader(reads, label)
    expected == observed || error(
        "input $(label) content changed $(change_context); " *
        "refusing to run the combined-input assembler.",
    )
    return nothing
end

function _multi_input_corrected_content_contract(
        inputs::_CorrectedPairedShortLong,
)::Dict{String, Any}
    return _multi_input_corrected_content_contract(
        _multi_input_corrected_read_set_content_identity(
            inputs.short_r1,
            "short_r1",
        ),
        _multi_input_corrected_read_set_content_identity(
            inputs.short_r2,
            "short_r2",
        ),
        _multi_input_corrected_read_set_content_identity(
            inputs.long_reads,
            "long_reads",
        ),
    )
end

function _multi_input_corrected_read_set_content_identity(
        corrected::_CorrectedReadSet,
        label::AbstractString,
)::Dict{String, Any}
    return _multi_input_path_content_identity(
        corrected.path,
        "corrected $(label)",
        1,
    )
end

function _multi_input_corrected_content_contract(
        short_r1::Dict{String, Any},
        short_r2::Dict{String, Any},
        long_reads::Dict{String, Any},
)::Dict{String, Any}
    return Dict{String, Any}(
        "schema" => "mycelia-corrected-fastq-content-v1",
        "short_r1" => short_r1,
        "short_r2" => short_r2,
        "long_reads" => long_reads,
    )
end

function _verify_multi_input_corrected_read_set_content_identity(
        expected::Dict{String, Any},
        corrected::_CorrectedReadSet,
        label::AbstractString;
        change_context::AbstractString,
        identity_reader::Function =
            _multi_input_corrected_read_set_content_identity,
)::Nothing
    observed = identity_reader(
        corrected,
        label,
    )
    expected == observed || error(
        "corrected $(label) FASTQ content changed $(change_context); " *
        "refusing stale corrected-read provenance.",
    )
    return nothing
end

function _verify_multi_input_corrected_content_contract(
        expected::Dict{String, Any},
        inputs::_CorrectedPairedShortLong,
        ;
        change_context::AbstractString = "during combined-input assembly",
        identity_reader::Function =
            _multi_input_corrected_read_set_content_identity,
)::Nothing
    for (label, corrected) in (
            ("short_r1", inputs.short_r1),
            ("short_r2", inputs.short_r2),
            ("long_reads", inputs.long_reads),
    )
        _verify_multi_input_corrected_read_set_content_identity(
            expected[label],
            corrected,
            label;
            change_context,
            identity_reader,
        )
    end
    return nothing
end

function _validate_paired_reads(
        short_r1::Any,
        short_r2::Any,
        stage::AbstractString,
        ;
        cursor_closer::Function = _close_read_identifier_cursor!,
)::Int
    _read_sources_overlap(short_r1, short_r2) && throw(ArgumentError(
        "$(stage) paired short-read R1 and R2 sources must be distinct.",
    ))
    r1_cursor = _read_identifier_cursor(short_r1)
    r2_cursor = _read_identifier_cursor(short_r2)
    paired_count = 0
    return Mycelia._run_with_cleanup!(
        () -> begin
            while true
                r1_identity = _next_read_identity!(r1_cursor)
                r2_identity = _next_read_identity!(r2_cursor)
                if r1_identity === nothing && r2_identity === nothing
                    paired_count > 0 || throw(ArgumentError(
                        "$(stage) paired short reads must be non-empty; " *
                        "observed R1=0, R2=0.",
                    ))
                    return paired_count
                elseif r1_identity === nothing || r2_identity === nothing
                    r1_count = paired_count + (r1_identity === nothing ? 0 : 1)
                    r2_count = paired_count + (r2_identity === nothing ? 0 : 1)
                    r1_count = _drain_read_identifier_cursor!(
                        r1_cursor,
                        r1_count,
                    )
                    r2_count = _drain_read_identifier_cursor!(
                        r2_cursor,
                        r2_count,
                    )
                    throw(ArgumentError(
                        "$(stage) paired short reads have different counts: " *
                        "R1=$(r1_count), R2=$(r2_count).",
                    ))
                end

                paired_count += 1
                _validate_explicit_pair_roles(
                    r1_identity,
                    r2_identity,
                    stage,
                    paired_count,
                )
                r1_identifier = Mycelia._fastq_pair_identifier(
                    r1_identity.identifier,
                )
                r2_identifier = Mycelia._fastq_pair_identifier(
                    r2_identity.identifier,
                )
                r1_identifier == r2_identifier && continue
                throw(ArgumentError(
                    "$(stage) paired short reads are out of sync at record " *
                    "$(paired_count): R1=$(repr(r1_identity.identifier)), " *
                    "R2=$(repr(r2_identity.identifier)).",
                ))
            end
        end,
        () -> Mycelia._run_cleanup_steps!(
            (
                () -> cursor_closer(r1_cursor),
                () -> cursor_closer(r2_cursor),
            ),
            "$(stage) paired-read identifier cursors",
        ),
        "$(stage) paired-read cursor cleanup failed while preserving the " *
        "primary pairing-validation failure";
        cleanup_evidence = stage,
    )
end

function _validate_corrected_identifiers_preserved(
        input_reads::Any,
        corrected_fastq::AbstractString,
        label::AbstractString,
        ;
        cursor_closer::Function = _close_read_identifier_cursor!,
)::Int
    input_cursor = _read_identifier_cursor(input_reads)
    corrected_cursor = _read_identifier_cursor([String(corrected_fastq)])
    record_count = 0
    return Mycelia._run_with_cleanup!(
        () -> begin
            while true
                input_identity = _next_read_identity!(input_cursor)
                corrected_identity = _next_read_identity!(corrected_cursor)
                if input_identity === nothing && corrected_identity === nothing
                    return record_count
                elseif input_identity === nothing || corrected_identity === nothing
                    input_count =
                        record_count + (input_identity === nothing ? 0 : 1)
                    corrected_count =
                        record_count + (corrected_identity === nothing ? 0 : 1)
                    input_count = _drain_read_identifier_cursor!(
                        input_cursor,
                        input_count,
                    )
                    corrected_count = _drain_read_identifier_cursor!(
                        corrected_cursor,
                        corrected_count,
                    )
                    throw(ArgumentError(
                        "$(label) correction changed read count: " *
                        "input=$(input_count), corrected=$(corrected_count).",
                    ))
                end

                record_count += 1
                input_identity.identifier == corrected_identity.identifier &&
                    continue
                throw(ArgumentError(
                    "$(label) correction changed read order or identifier at " *
                    "record $(record_count): " *
                    "input=$(repr(input_identity.identifier)), " *
                    "corrected=$(repr(corrected_identity.identifier)).",
                ))
            end
        end,
        () -> Mycelia._run_cleanup_steps!(
            (
                () -> cursor_closer(input_cursor),
                () -> cursor_closer(corrected_cursor),
            ),
            "$(label) identifier-preservation cursors",
        ),
        "$(label) identifier-preservation cursor cleanup failed while " *
        "preserving the primary validation failure";
        cleanup_evidence = corrected_fastq,
    )
end

function _validate_corrected_identifiers_preserved(
        input_reads::Any,
        corrected::_CorrectedReadSet,
        label::AbstractString,
)::Int
    observed_count = _validate_corrected_identifiers_preserved(
        input_reads,
        corrected.path,
        label,
    )
    corrected.count == observed_count || error(
        "$(label) correction reported $(corrected.count) corrected reads, but " *
        "$(corrected.path) contains $(observed_count) FASTQ records.",
    )
    return observed_count
end

"""
Validate corrected R1/R2 synchronization and preservation in one streaming pass.

`_correct_read_set!` deliberately retains its immediate FASTQ/count pass so a
malformed stage fails before the next correction starts. This combined pass
replaces the previous corrected-pair pass plus two separate identifier-
preservation passes, reducing each compressed corrected mate from three reads to
two without changing correction side-effect ordering or error precedence.
"""
function _validate_corrected_pair_preserved(
        input_r1::Any,
        input_r2::Any,
        corrected_r1::_CorrectedReadSet,
        corrected_r2::_CorrectedReadSet,
        expected_pair_count::Int,
        ;
        cursor_closer::Function = _close_read_identifier_cursor!,
)::Int
    input_r1_cursor = _read_identifier_cursor(input_r1)
    input_r2_cursor = _read_identifier_cursor(input_r2)
    corrected_r1_cursor = _read_identifier_cursor([corrected_r1.path])
    corrected_r2_cursor = _read_identifier_cursor([corrected_r2.path])
    input_r1_count = 0
    input_r2_count = 0
    corrected_r1_count = 0
    corrected_r2_count = 0
    first_r1_mismatch = nothing
    first_r2_mismatch = nothing
    Mycelia._run_with_cleanup!(
        () -> begin
            while true
                input_r1_identity = _next_read_identity!(input_r1_cursor)
                input_r2_identity = _next_read_identity!(input_r2_cursor)
                corrected_r1_identity = _next_read_identity!(corrected_r1_cursor)
                corrected_r2_identity = _next_read_identity!(corrected_r2_cursor)

                input_r1_identity === nothing || (input_r1_count += 1)
                input_r2_identity === nothing || (input_r2_count += 1)
                corrected_r1_identity === nothing || (corrected_r1_count += 1)
                corrected_r2_identity === nothing || (corrected_r2_count += 1)

                if corrected_r1_identity !== nothing &&
                   corrected_r2_identity !== nothing
                    if input_r1_identity !== nothing &&
                       input_r2_identity !== nothing
                        _validate_corrected_explicit_pair_roles(
                            input_r1_identity,
                            input_r2_identity,
                            corrected_r1_identity,
                            corrected_r2_identity,
                            corrected_r1_count,
                        )
                    else
                        _validate_explicit_pair_roles(
                            corrected_r1_identity,
                            corrected_r2_identity,
                            "corrected",
                            corrected_r1_count,
                        )
                    end
                    if Mycelia._fastq_pair_identifier(
                            corrected_r1_identity.identifier,
                    ) != Mycelia._fastq_pair_identifier(
                            corrected_r2_identity.identifier,
                    )
                        throw(ArgumentError(
                            "corrected paired short reads are out of sync at " *
                            "record $(corrected_r1_count): " *
                            "R1=$(repr(corrected_r1_identity.identifier)), " *
                            "R2=$(repr(corrected_r2_identity.identifier)).",
                        ))
                    end
                end

                if first_r1_mismatch === nothing &&
                   input_r1_identity !== nothing &&
                   corrected_r1_identity !== nothing &&
                   input_r1_identity.identifier !=
                   corrected_r1_identity.identifier
                    first_r1_mismatch = (
                        input_r1_count,
                        input_r1_identity.identifier,
                        corrected_r1_identity.identifier,
                    )
                end
                if first_r2_mismatch === nothing &&
                   input_r2_identity !== nothing &&
                   corrected_r2_identity !== nothing &&
                   input_r2_identity.identifier !=
                   corrected_r2_identity.identifier
                    first_r2_mismatch = (
                        input_r2_count,
                        input_r2_identity.identifier,
                        corrected_r2_identity.identifier,
                    )
                end

                if input_r1_identity === nothing &&
                   input_r2_identity === nothing &&
                   corrected_r1_identity === nothing &&
                   corrected_r2_identity === nothing
                    break
                end
            end
            return nothing
        end,
        () -> Mycelia._run_cleanup_steps!(
            (
                () -> cursor_closer(input_r1_cursor),
                () -> cursor_closer(input_r2_cursor),
                () -> cursor_closer(corrected_r1_cursor),
                () -> cursor_closer(corrected_r2_cursor),
            ),
            "corrected paired-read identifier cursors",
        ),
        "corrected paired-read cursor cleanup failed while preserving the " *
        "primary pairing or identifier-validation failure";
        cleanup_evidence = (;
            corrected_r1 = corrected_r1.path,
            corrected_r2 = corrected_r2.path,
        ),
    )

    corrected_r1_count == corrected_r2_count || throw(ArgumentError(
        "corrected paired short reads have different counts: " *
        "R1=$(corrected_r1_count), R2=$(corrected_r2_count).",
    ))
    corrected_r1.count == corrected_r1_count || error(
        "short_r1 correction reported $(corrected_r1.count) corrected reads, but " *
        "$(corrected_r1.path) contains $(corrected_r1_count) FASTQ records.",
    )
    corrected_r2.count == corrected_r2_count || error(
        "short_r2 correction reported $(corrected_r2.count) corrected reads, but " *
        "$(corrected_r2.path) contains $(corrected_r2_count) FASTQ records.",
    )
    if first_r1_mismatch !== nothing
        record_number, input_identifier, corrected_identifier = first_r1_mismatch
        throw(ArgumentError(
            "short_r1 correction changed read order or identifier at record " *
            "$(record_number): input=$(repr(input_identifier)), " *
            "corrected=$(repr(corrected_identifier)).",
        ))
    end
    input_r1_count == corrected_r1_count || throw(ArgumentError(
        "short_r1 correction changed read count: " *
        "input=$(input_r1_count), corrected=$(corrected_r1_count).",
    ))
    if first_r2_mismatch !== nothing
        record_number, input_identifier, corrected_identifier = first_r2_mismatch
        throw(ArgumentError(
            "short_r2 correction changed read order or identifier at record " *
            "$(record_number): input=$(repr(input_identifier)), " *
            "corrected=$(repr(corrected_identifier)).",
        ))
    end
    input_r2_count == corrected_r2_count || throw(ArgumentError(
        "short_r2 correction changed read count: " *
        "input=$(input_r2_count), corrected=$(corrected_r2_count).",
    ))
    corrected_r1_count == expected_pair_count || error(
        "Corrected paired-short count diverged from the validated input count.",
    )
    return corrected_r1_count
end

function _count_nonempty_reads(
        sources::AbstractVector{<:AbstractString},
        label::AbstractString,
        ;
        reader_closer::Function = close,
)::Int
    count = 0
    for source in sources
        reader = Mycelia.open_fastx(source)
        Mycelia._run_with_cleanup!(
            () -> begin
                for _ in reader
                    count += 1
                end
                return nothing
            end,
            () -> reader_closer(reader),
            "$(label) read-count reader cleanup failed while preserving the " *
            "primary parse failure";
            cleanup_evidence = String(source),
        )
    end
    count > 0 || throw(ArgumentError("$(label) must contain at least one read."))
    return count
end

function _count_nonempty_reads(reads::Any, label::AbstractString)::Int
    count = length(reads)
    count > 0 || throw(ArgumentError("$(label) must contain at least one read."))
    return count
end

function _count_nonempty_fastq_reads(
        path::AbstractString,
        label::AbstractString,
        ;
        reader_closer::Function = close,
)::Int
    reader = Mycelia.open_fastx(path)
    count = 0
    Mycelia._run_with_cleanup!(
        () -> begin
            for record in reader
                record isa FASTX.FASTQ.Record || error(
                    "$(label) correction output is not FASTQ: $(path).",
                )
                count += 1
            end
            return nothing
        end,
        () -> reader_closer(reader),
        "$(label) corrected FASTQ reader cleanup failed while preserving the " *
        "primary validation failure";
        cleanup_evidence = String(path),
    )
    count > 0 || error("$(label) correction produced 0 corrected FASTQ records.")
    return count
end

function _workflow_path_entry_exists(path::AbstractString)::Bool
    return ispath(path) || islink(path)
end

const _MULTI_INPUT_WORKFLOW_LOCK_STALE_AGE_SECONDS =
    Mycelia._OUTPUT_ROOT_RESERVATION_STALE_AGE_SECONDS

function _multi_input_workflow_lock_path(
        workflow_root::AbstractString,
)::String
    # Keep the claim adjacent: the workflow root must remain empty before use,
    # and assembler child directories must not contend on the high-level lock.
    # Canonicalizing the existing ancestor collapses symlink aliases onto one
    # interprocess claim even when the final workflow directory is still absent.
    normalized_root = _canonical_planned_workflow_path(workflow_root)
    return Mycelia._output_root_reservation_lock_path_from_canonical(
        normalized_root,
    )
end

function _require_exclusive_multi_input_workflow_domain(
        workflow_root::AbstractString,
        own_lock_path::AbstractString,
)::Nothing
    return Mycelia._require_exclusive_output_root_reservation(
        workflow_root,
        own_lock_path;
        subject = "Persistent multi-input output_dir",
        reservation_kind = "workflow",
        stale_age = _MULTI_INPUT_WORKFLOW_LOCK_STALE_AGE_SECONDS,
    )
end

function _require_available_multi_input_workflow_domain(
        workflow_root::AbstractString,
        lock_path::AbstractString,
)::Nothing
    normalized_lock_path = normpath(abspath(String(lock_path)))
    if Mycelia._output_root_reservation_is_active(
            normalized_lock_path;
            stale_age = _MULTI_INPUT_WORKFLOW_LOCK_STALE_AGE_SECONDS,
    )
        throw(ArgumentError(
            "Persistent multi-input output_dir is already reserved by " *
            "another workflow: $(normalized_lock_path)",
        ))
    end
    return _require_exclusive_multi_input_workflow_domain(
        workflow_root,
        normalized_lock_path,
    )
end

function _with_multi_input_workflow_lock(
        action::Function,
        lock_path::AbstractString,
        ;
        lock_closer::Function = Base.close,
)::Any
    normalized_lock_path = abspath(lock_path)
    mkpath(dirname(normalized_lock_path))
    stale_age = _MULTI_INPUT_WORKFLOW_LOCK_STALE_AGE_SECONDS
    lock_handle = Mycelia.FileWatching.Pidfile.trymkpidlock(
        normalized_lock_path;
        stale_age,
        refresh = stale_age / 2,
    )
    lock_handle === false && throw(ArgumentError(
        "Persistent multi-input output_dir is already reserved by another " *
        "workflow: $(normalized_lock_path)",
    ))
    return Mycelia._run_with_cleanup!(
        action,
        () -> lock_closer(lock_handle),
        "multi-input workflow PID-lock cleanup failed while preserving the " *
        "primary workflow failure";
        cleanup_evidence = normalized_lock_path,
    )
end

function _nearest_existing_workflow_ancestor(path::AbstractString)::String
    ancestor = String(path)
    while !_workflow_path_entry_exists(ancestor)
        parent = dirname(ancestor)
        parent == ancestor && return ancestor
        ancestor = parent
    end
    return ancestor
end

function _canonical_planned_workflow_path(
        path::AbstractString,
)::String
    normalized_path = abspath(path)
    ancestor = _nearest_existing_workflow_ancestor(normalized_path)
    isdir(ancestor) || throw(ArgumentError(
        "output_dir has a non-directory ancestor: $(ancestor)",
    ))
    canonical_ancestor = realpath(ancestor)
    relative_path = relpath(normalized_path, ancestor)
    return relative_path == "." ? canonical_ancestor :
           normpath(joinpath(canonical_ancestor, relative_path))
end

function _require_canonical_workflow_root(
        workflow_root::AbstractString,
        label::AbstractString,
)::String
    normalized_root = normpath(abspath(String(workflow_root)))
    if islink(normalized_root) || !isdir(normalized_root)
        throw(ArgumentError(
            "$(label) requires a regular, non-symlink workflow root: " *
            "$(normalized_root).",
        ))
    end
    canonical_root = realpath(normalized_root)
    canonical_root == normalized_root || throw(ArgumentError(
        "$(label) workflow root changed physical identity: expected " *
        "$(normalized_root), resolved $(canonical_root).",
    ))
    return normalized_root
end

function _require_workflow_child_directory(
        child_path::AbstractString,
        workflow_root::AbstractString,
        label::AbstractString;
        create::Bool = false,
        require_existing::Bool = false,
)::String
    canonical_root = _require_canonical_workflow_root(workflow_root, label)
    normalized_child = normpath(abspath(String(child_path)))
    relative_child = relpath(normalized_child, canonical_root)
    relative_parts = splitpath(relative_child)
    if relative_child == "." ||
       isabspath(relative_child) ||
       isempty(relative_parts) ||
       first(relative_parts) == ".."
        throw(ArgumentError(
            "$(label) escapes the canonical workflow root " *
            "$(canonical_root): $(normalized_child).",
        ))
    end

    current_path = canonical_root
    for component in relative_parts
        current_path = joinpath(current_path, component)
        if islink(current_path)
            throw(ArgumentError(
                "$(label) contains a symbolic-link path component: " *
                "$(current_path).",
            ))
        elseif ispath(current_path) && !isdir(current_path)
            throw(ArgumentError(
                "$(label) contains a non-directory path component: " *
                "$(current_path).",
            ))
        elseif !ispath(current_path)
            break
        end
    end

    create && mkpath(normalized_child)
    if require_existing && !isdir(normalized_child)
        throw(ArgumentError(
            "$(label) did not create its reserved workflow child directory: " *
            "$(normalized_child).",
        ))
    end
    if ispath(normalized_child) || islink(normalized_child)
        if islink(normalized_child) || !isdir(normalized_child)
            throw(ArgumentError(
                "$(label) must be a regular, non-symlink directory: " *
                "$(normalized_child).",
            ))
        end
        canonical_child = realpath(normalized_child)
        canonical_child == normalized_child || throw(ArgumentError(
            "$(label) changed physical identity: expected " *
            "$(normalized_child), resolved $(canonical_child).",
        ))
        canonical_relative_child = relpath(canonical_child, canonical_root)
        canonical_relative_parts = splitpath(canonical_relative_child)
        if canonical_relative_child == "." ||
           isabspath(canonical_relative_child) ||
           isempty(canonical_relative_parts) ||
           first(canonical_relative_parts) == ".."
            throw(ArgumentError(
                "$(label) resolves outside the canonical workflow root " *
                "$(canonical_root): $(canonical_child).",
            ))
        end
    end
    return normalized_child
end

function _validate_workflow_root_shape(
        requested_path::AbstractString,
)::Nothing
    normalized_path = abspath(String(requested_path))
    if _workflow_path_entry_exists(normalized_path) && !isdir(normalized_path)
        throw(ArgumentError(
            "output_dir exists but is not a directory: $(normalized_path)",
        ))
    end
    ancestor = _nearest_existing_workflow_ancestor(normalized_path)
    isdir(ancestor) || throw(ArgumentError(
        "output_dir has a non-directory ancestor: $(ancestor)",
    ))
    return nothing
end

function _plan_workflow_root(
        output_dir::Union{Nothing, String},
)::NamedTuple
    if output_dir === nothing
        return (; path = nothing, ephemeral = true)
    end
    requested_path = abspath(output_dir)
    _validate_workflow_root_shape(requested_path)
    path = _canonical_planned_workflow_path(requested_path)
    return (; path, ephemeral = false)
end

function _validate_workflow_root(
        output_dir::Union{Nothing, String},
)::NamedTuple
    root_plan = _plan_workflow_root(output_dir)
    root_plan.ephemeral && return root_plan
    path = String(root_plan.path)
    if isdir(path) && !isempty(readdir(path))
        throw(ArgumentError(
            "output_dir must be absent or empty to prevent stale hybrid " *
            "assembly reuse: $(path)",
        ))
    end
    return root_plan
end

function _prepare_workflow_root(root_plan::NamedTuple)::NamedTuple
    if root_plan.ephemeral
        path = mktempdir(; cleanup = false)
        identity = _workflow_path_identity(path, "ephemeral workflow root")
        return (; path, ephemeral = true, identity)
    end
    path = abspath(String(root_plan.path))
    validated_plan = _validate_workflow_root(path)
    String(validated_plan.path) == path || throw(ArgumentError(
        "Persistent output_dir changed physical identity after reservation: " *
        "planned $(path), observed $(validated_plan.path).",
    ))
    mkpath(path)
    realpath(path) == path || throw(ArgumentError(
        "Persistent output_dir changed physical identity while being created: " *
        "$(path).",
    ))
    identity = _workflow_path_identity(path, "persistent workflow root")
    return (; path, ephemeral = false, identity)
end

function _stage1_multi_input_config(
        correction_options::NamedTuple,
        technology::Symbol,
        output_dir::Union{Nothing, String},
)::AssemblyConfig
    return AssemblyConfig(;
        correction_options...,
        corrector = :iterative,
        sequencing_tech = technology,
        layout = :native,
        output_dir = output_dir,
    )
end

function _run_multi_input_stage1_correction(
        reads::Any,
        config::AssemblyConfig,
)::NamedTuple
    return _run_stage1_correction(
        reads,
        config;
        materialize_corrected_reads = false,
    )
end

function _correct_read_set!(
        cleanup_tokens::Vector{_Stage1CleanupToken},
        reads::Any,
        technology::Symbol,
        label::Symbol,
        correction_options::NamedTuple,
        workflow_root::AbstractString,
        persist::Bool,
        correction_runner::Function,
        protected_paths::Vector{String} = String[],
        workflow_root_identity::Union{Nothing, _WorkflowPathIdentity} = nothing,
        ;
        after_corrected_identity_adoption_hook::Function =
            (_path::AbstractString, _identity::NamedTuple) -> nothing,
)::_CorrectedReadSet
    stage_label = "$(label) correction stage"
    expected_root_identity = workflow_root_identity === nothing ?
                             _workflow_path_identity(
        workflow_root,
        "multi-input workflow root",
    ) : workflow_root_identity
    _require_canonical_workflow_root(workflow_root, stage_label)
    _require_unchanged_workflow_path_identity(
        workflow_root,
        expected_root_identity,
        "multi-input workflow root",
    )
    stage_output_dir = _require_workflow_child_directory(
        joinpath(workflow_root, "corrected", String(label)),
        workflow_root,
        stage_label;
        create = true,
        require_existing = true,
    )
    stage_output_identity = _workflow_path_identity(
        stage_output_dir,
        stage_label,
    )
    stage_config = _stage1_multi_input_config(
        correction_options,
        technology,
        stage_output_dir,
    )
    stage = correction_runner(reads, stage_config)
    _require_unchanged_workflow_path_identity(
        workflow_root,
        expected_root_identity,
        "multi-input workflow root",
    )
    _require_workflow_child_directory(
        stage_output_dir,
        workflow_root,
        stage_label;
        require_existing = true,
    )
    _require_unchanged_workflow_path_identity(
        stage_output_dir,
        stage_output_identity,
        stage_label,
    )
    hasproperty(stage, :corrected_fastq) || error(
        "$(label) correction result is missing corrected_fastq.",
    )
    corrected_fastq = abspath(String(stage.corrected_fastq))
    if islink(corrected_fastq) || !isfile(corrected_fastq)
        error(
            "$(label) correction must produce a regular, non-symlink FASTQ " *
            "inside its reserved stage directory: $(corrected_fastq).",
        )
    end
    canonical_corrected_fastq = realpath(corrected_fastq)
    canonical_corrected_fastq == corrected_fastq || error(
        "$(label) correction output resolves through a symbolic-link path " *
        "component: $(corrected_fastq) resolves to " *
        "$(canonical_corrected_fastq).",
    )
    corrected_fastq_identity = _adopt_stage1_corrected_fastq_identity(
        stage,
        corrected_fastq,
        "$(label) multi-input consumer";
        allow_legacy_identity_fallback =
            correction_runner !== _run_multi_input_stage1_correction,
    )
    corrected_fastq = corrected_fastq_identity.path
    relative_corrected_path = relpath(
        canonical_corrected_fastq,
        stage_output_dir,
    )
    relative_parts = splitpath(relative_corrected_path)
    if relative_corrected_path == "." ||
       (!isempty(relative_parts) && first(relative_parts) == "..")
        error(
            "$(label) correction output is outside its reserved stage " *
            "directory $(stage_output_dir): $(corrected_fastq).",
        )
    end
    for protected_path in protected_paths
        if ispath(protected_path) &&
           Base.Filesystem.samefile(corrected_fastq, protected_path)
            error(
                "$(label) correction output aliases an input source and " *
                "cannot be accepted for cleanup ownership: " *
                "$(corrected_fastq).",
            )
        end
    end
    for cleanup_token in cleanup_tokens
        if ispath(cleanup_token.corrected_fastq) &&
           Base.Filesystem.samefile(
               corrected_fastq,
               cleanup_token.corrected_fastq,
           )
            error(
                "$(label) correction output aliases another corrected read " *
                "set: $(corrected_fastq).",
            )
        end
    end
    push!(
        cleanup_tokens,
        _Stage1CleanupToken(
            corrected_fastq,
            !persist,
            corrected_fastq_identity,
        ),
    )
    after_corrected_identity_adoption_hook(
        corrected_fastq,
        corrected_fastq_identity,
    )
    _require_current_stage1_corrected_fastq_identity(
        corrected_fastq_identity,
        "$(label) multi-input consumer before corrected-read consumption",
    )
    if filesize(corrected_fastq) == 0
        error(
            "$(label) correction produced no non-empty corrected FASTQ at " *
            "$(corrected_fastq).",
        )
    end
    corrected_count = if hasproperty(stage, :corrected_read_count)
        Int(stage.corrected_read_count)
    elseif hasproperty(stage, :corrected_reads)
        length(stage.corrected_reads)
    else
        error(
            "$(label) correction result is missing corrected_read_count " *
            "and corrected_reads.",
        )
    end
    corrected_count > 0 || error("$(label) correction produced 0 corrected reads.")
    observed_count = _count_nonempty_fastq_reads(corrected_fastq, String(label))
    corrected_count == observed_count || error(
        "$(label) correction reported $(corrected_count) corrected reads, but " *
        "$(corrected_fastq) contains $(observed_count) FASTQ records.",
    )
    provenance = _correction_stage_provenance(stage, technology)
    return _CorrectedReadSet(
        corrected_fastq,
        corrected_count,
        technology,
        provenance,
    )
end

function _cleanup_multi_input_stage!(
        token::_Stage1CleanupToken,
        retained_files::Vector{String};
        pre_remove_hook::Function = path -> nothing,
)::Nothing
    token.ephemeral || return nothing
    _workflow_path_entry_exists(token.corrected_fastq) || return nothing
    cleanup_path = normpath(abspath(token.corrected_fastq))
    cleanup_is_safe = try
        !islink(cleanup_path) &&
            isfile(cleanup_path) &&
            realpath(cleanup_path) == cleanup_path &&
            _workflow_path_identity(
                cleanup_path,
                "corrected FASTQ cleanup target",
            ) == token.identity
    catch cleanup_identity_error
        if cleanup_identity_error isa InterruptException
            _workflow_path_entry_exists(cleanup_path) &&
                push!(retained_files, cleanup_path)
            rethrow()
        end
        false
    end
    if !cleanup_is_safe
        @warn(
            "multi-input assembly: refusing corrected FASTQ cleanup " *
            "after path identity changed",
            corrected_fastq = cleanup_path,
        )
        push!(retained_files, cleanup_path)
        return nothing
    end
    cleanup_failed = false
    try
        expected_identity = (;
            path = cleanup_path,
            device = token.identity.device,
            inode = token.identity.inode,
        )
        pre_remove_hook(cleanup_path)
        Mycelia._remove_exact_assembly_durable_file!(
            cleanup_path,
            expected_identity,
        )
    catch cleanup_error
        if cleanup_error isa InterruptException
            _workflow_path_entry_exists(cleanup_path) &&
                push!(retained_files, cleanup_path)
            rethrow()
        end
        cleanup_failed = true
        @warn "multi-input assembly: corrected FASTQ cleanup failed" cleanup_error
    end
    if _workflow_path_entry_exists(cleanup_path)
        push!(retained_files, cleanup_path)
        cleanup_failed || @warn(
            "multi-input assembly: corrected FASTQ cleanup retained path",
            corrected_fastq = cleanup_path,
        )
    end
    return nothing
end

function _cleanup_multi_input_stages!(
        cleanup_tokens::Vector{_Stage1CleanupToken};
        pre_remove_hook::Function = path -> nothing,
        retained_files::Vector{String} = String[],
)::Vector{String}
    cleanup_steps = Tuple(
        () -> _cleanup_multi_input_stage!(
            token,
            retained_files;
            pre_remove_hook,
        ) for token in cleanup_tokens
    )
    Mycelia._run_cleanup_steps!(
        cleanup_steps,
        "multi-input corrected FASTQ cleanup",
    )
    return unique!(retained_files)
end

function _cleanup_multi_input_root!(
        workflow_root::AbstractString;
        expected_identity::Union{Nothing, _WorkflowPathIdentity} = nothing,
        pre_remove_hook::Function = path -> nothing,
)::Bool
    normalized_root = normpath(abspath(String(workflow_root)))
    if !_workflow_path_entry_exists(normalized_root)
        return false
    end
    observed_identity = try
        if !islink(normalized_root) &&
           isdir(normalized_root) &&
           realpath(normalized_root) == normalized_root
            _workflow_path_identity(normalized_root, "ephemeral workflow root")
        else
            nothing
        end
    catch cleanup_identity_error
        cleanup_identity_error isa InterruptException && rethrow()
        nothing
    end
    root_cleanup_is_safe = observed_identity !== nothing &&
                           (expected_identity === nothing ||
                            observed_identity == expected_identity)
    if !root_cleanup_is_safe
        @warn(
            "multi-input assembly: refusing ephemeral root cleanup after " *
            "path identity changed",
            workflow_root = normalized_root,
        )
        return true
    end
    cleanup_failed = false
    try
        exact_identity = (;
            path = normalized_root,
            device = observed_identity.device,
            inode = observed_identity.inode,
        )
        pre_remove_hook(normalized_root)
        Mycelia._remove_exact_assembly_durable_directory!(
            normalized_root,
            exact_identity;
            recursive = true,
        )
    catch cleanup_error
        cleanup_error isa InterruptException && rethrow()
        cleanup_failed = true
        @warn "multi-input assembly: ephemeral output cleanup failed" cleanup_error
    end
    retained = _workflow_path_entry_exists(normalized_root)
    if retained && !cleanup_failed
        @warn(
            "multi-input assembly: ephemeral output cleanup retained root",
            workflow_root = normalized_root,
        )
    end
    return retained
end

"""
    _run_multi_input_assembler(Val(:unicycler), inputs, outdir, config)

Sibling adapter for corrected paired-short plus long inputs. This is separate
from `_run_olc_tool`, whose contract remains exactly one corrected FASTQ.
"""
function _run_multi_input_assembler(
        ::Val{:unicycler},
        inputs::_CorrectedPairedShortLong,
        outdir::AbstractString,
        config::UnicyclerHybridConfig;
        runner::Function = Mycelia._run_unicycler,
)::NamedTuple
    route_options = (;
        config.assembler_options...,
        short_1 = inputs.short_r1.path,
        short_2 = inputs.short_r2.path,
        long_reads = inputs.long_reads.path,
        outdir = String(outdir),
        threads = config.threads,
    )
    result = if runner === Mycelia._run_unicycler
        snapshots = _multi_input_prebound_snapshot_contract(inputs)
        runner(;
            route_options...,
            prebound_input_contract = (;
                short_1 = snapshots.short_r1,
                short_2 = snapshots.short_r2,
                long_reads = snapshots.long_reads,
            ),
        )
    else
        runner(; route_options...)
    end
    hasproperty(result, :toolchain) || error(
        "Unicycler workflow did not report realized toolchain provenance.",
    )
    toolchain = Mycelia._require_unicycler_toolchain_provenance(
        result.toolchain,
    )
    normalized_result = merge(result, (; toolchain))
    if hasproperty(normalized_result, :contract) &&
       normalized_result.contract isa AbstractString &&
       isfile(normalized_result.contract)
        child_integrity = _multi_input_unicycler_child_integrity(
            normalized_result,
            String(outdir),
        )
        return merge(normalized_result, (; child_integrity))
    end
    return normalized_result
end

function _run_multi_input_assembler(
        ::Val{:autocycler_polished},
        inputs::_CorrectedPairedShortLong,
        outdir::AbstractString,
        config::AutocyclerPolishConfig;
        runner::Function = Mycelia._run_autocycler_polished,
)::NamedTuple
    route_options = (;
        config.assembler_options...,
        long_reads = inputs.long_reads.path,
        short_reads_1 = inputs.short_r1.path,
        short_reads_2 = inputs.short_r2.path,
        out_dir = String(outdir),
        threads = config.threads,
        jobs = config.jobs,
        read_type = String(config.autocycler_read_type),
        polypolish_careful = config.polypolish_careful,
        keep_intermediates = config.keep_intermediates,
    )
    result = if runner === Mycelia._run_autocycler_polished
        snapshots = _multi_input_prebound_snapshot_contract(inputs)
        runner(
            inputs.long_reads.path,
            inputs.short_r1.path,
            inputs.short_r2.path,
            String(outdir);
            config.assembler_options...,
            threads = config.threads,
            jobs = config.jobs,
            read_type = String(config.autocycler_read_type),
            polypolish_careful = config.polypolish_careful,
            keep_intermediates = config.keep_intermediates,
            prebound_input_contract = (;
                long_reads = snapshots.long_reads,
                short_reads_1 = snapshots.short_r1,
                short_reads_2 = snapshots.short_r2,
            ),
        )
    else
        runner(; route_options...)
    end
    if hasproperty(result, :lifecycle_artifact_snapshots)
        child_integrity = _multi_input_autocycler_child_integrity(
            result,
            String(outdir),
        )
        return merge(result, (; child_integrity))
    end
    return result
end

function _primary_assembly_path(result::NamedTuple)::String
    if hasproperty(result, :assembly)
        return String(result.assembly)
    elseif hasproperty(result, :contigs)
        return String(result.contigs)
    end
    error("multi-input assembler result has neither :assembly nor :contigs.")
end

function _artifact_graph_path(result::NamedTuple)::Union{Nothing, String}
    return hasproperty(result, :graph) ? String(result.graph) : nothing
end

function _normalize_provenance_value(value::Symbol)::String
    return String(value)
end

function _normalize_provenance_value(value::NamedTuple)::Dict{String, Any}
    normalized = Dict{String, Any}()
    for key in sort!(collect(keys(value)); by = String)
        normalized[String(key)] = _normalize_provenance_value(getproperty(value, key))
    end
    return normalized
end

function _normalize_provenance_value(value::Tuple)::Vector{Any}
    return Any[_normalize_provenance_value(item) for item in value]
end

function _normalize_provenance_value(value::AbstractVector)::Vector{Any}
    return Any[_normalize_provenance_value(item) for item in value]
end

function _normalize_provenance_value(
        value::AbstractDict,
)::Dict{String, Any}
    normalized = Dict{String, Any}()
    for key in sort!(collect(keys(value)); by = String)
        normalized[String(key)] = _normalize_provenance_value(value[key])
    end
    return normalized
end

function _normalize_correction_parameter(value::Any)::Any
    value === nothing && return nothing
    if value isa NamedTuple || value isa AbstractDict || value isa AbstractVector
        return _normalize_provenance_value(value)
    end
    fields = fieldnames(typeof(value))
    isempty(fields) && return _normalize_provenance_value(value)
    return Dict{String, Any}(
        String(field) => _normalize_provenance_value(getfield(value, field))
        for field in fields
    )
end

function _normalize_provenance_value(value::Any)::Any
    return value
end

function _correction_stage_provenance(
        stage::NamedTuple,
        technology::Symbol,
)::Dict{String, Any}
    fields = (
        :knobs,
        :max_k,
        :indel_params,
        :substitution_error_rate,
    )
    availability = Dict{String, Bool}(
        String(field) => hasproperty(stage, field) for field in fields
    )
    available_count = count(values(availability))
    status = if available_count == length(fields)
        "reported"
    elseif available_count == 0
        "unavailable"
    else
        "partial"
    end
    provenance = Dict{String, Any}(
        "status" => status,
        "technology" => String(technology),
        "availability" => availability,
    )
    for field in fields
        value = if hasproperty(stage, field)
            reported_value = getproperty(stage, field)
            if field == :indel_params
                _normalize_correction_parameter(reported_value)
            else
                _normalize_provenance_value(reported_value)
            end
        else
            nothing
        end
        provenance[String(field)] = value
    end
    return provenance
end

function _normalized_workflow_settings(
        config::UnicyclerHybridConfig,
)::Dict{String, Any}
    return Dict{String, Any}(
        "workflow" => "unicycler",
        "assembler" => "unicycler",
        "threads" => config.threads,
        "correction_options" => _normalize_provenance_value(
            config.correction_options,
        ),
        "assembler_options" => _normalize_provenance_value(
            config.assembler_options,
        ),
        "input_snapshot_byte_ceiling" =>
            config.input_snapshot_byte_ceiling,
    )
end

function _normalized_workflow_settings(
        config::AutocyclerPolishConfig,
)::Dict{String, Any}
    correction_technology = _long_read_correction_technology(config)
    return Dict{String, Any}(
        "workflow" => "autocycler_polished",
        "assembler" => "autocycler",
        "threads" => config.threads,
        "autocycler_assembly_threads" =>
            Mycelia._effective_autocycler_assembly_threads(config.threads),
        "polishing_threads" => config.threads,
        "jobs" => config.jobs,
        "autocycler_read_type" => String(config.autocycler_read_type),
        "long_read_correction_tech" => String(correction_technology),
        "polypolish_careful" => config.polypolish_careful,
        "pypolca_careful" => true,
        "keep_intermediates" => config.keep_intermediates,
        "assembler_options" => _normalize_provenance_value(
            config.assembler_options,
        ),
        "input_snapshot_byte_ceiling" =>
            config.input_snapshot_byte_ceiling,
        "correction_options" => _normalize_provenance_value(
            config.correction_options,
        ),
    )
end

function _long_read_correction_technology(
        config::UnicyclerHybridConfig,
)::Symbol
    return config.long_read_tech == :pacbio ? :pacbio_clr : config.long_read_tech
end

function _long_read_correction_technology(
        config::AutocyclerPolishConfig,
)::Symbol
    if config.autocycler_read_type in (:ont_r9, :ont_r10)
        return :nanopore
    elseif config.autocycler_read_type == :pacbio_clr
        return :pacbio_clr
    end
    return :pacbio_hifi
end

function _paired_input_technologies(
        config::AbstractPairedShortLongAssemblyConfig,
)::Dict{String, String}
    long_read_technology = _long_read_correction_technology(config)
    return Dict(
        "short_r1" => String(config.short_read_tech),
        "short_r2" => String(config.short_read_tech),
        "long_reads" => String(long_read_technology),
    )
end

function _require_tool_artifact(
        path::AbstractString,
        label::AbstractString,
)::String
    normalized_path = abspath(String(path))
    if !isfile(normalized_path) || filesize(normalized_path) == 0
        error("multi-input assembler produced no non-empty $(label) at $(normalized_path).")
    end
    return normalized_path
end

function _require_reserved_multi_input_artifact(
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString,
)::String
    normalized_outdir = abspath(String(reserved_outdir))
    if islink(normalized_outdir) || !isdir(normalized_outdir) ||
       realpath(normalized_outdir) != normalized_outdir
        error(
            "multi-input assembler did not preserve its exact reserved " *
            "output directory: $(normalized_outdir).",
        )
    end
    normalized_path = _require_tool_artifact(path, label)
    islink(normalized_path) && error(
        "multi-input assembler $(label) must be a regular, non-symlink " *
        "file: $(normalized_path).",
    )
    canonical_path = realpath(normalized_path)
    canonical_path == normalized_path || error(
        "multi-input assembler $(label) resolves through a symbolic-link " *
        "path component: $(normalized_path) resolves to $(canonical_path).",
    )
    relative_path = relpath(canonical_path, normalized_outdir)
    relative_parts = splitpath(relative_path)
    if relative_path == "." ||
       (!isempty(relative_parts) && first(relative_parts) == "..")
        error(
            "multi-input assembler $(label) is outside its exact reserved " *
            "output directory $(normalized_outdir): $(normalized_path).",
        )
    end
    return normalized_path
end

function _multi_input_artifact_binding(
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString,
)::NamedTuple
    normalized_path = _require_reserved_multi_input_artifact(
        path,
        label,
        reserved_outdir,
    )
    path_status = stat(normalized_path)
    return (
        path = normalized_path,
        canonical_path = realpath(normalized_path),
        device = path_status.device,
        inode = path_status.inode,
        size_bytes = filesize(normalized_path),
    )
end

function _multi_input_with_bound_artifact_input(
        action::Function,
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString;
        descriptor_opener::Function = path -> Base.Filesystem.open(
            path,
            Base.JL_O_RDONLY |
            Base.JL_O_NOFOLLOW |
            Base.JL_O_CLOEXEC,
        ),
        descriptor_closer::Function = close,
)::Any
    binding = _multi_input_artifact_binding(
        path,
        label,
        reserved_outdir,
    )
    descriptor::Base.Filesystem.File = descriptor_opener(binding.path)
    input::IOStream = try
        Base.fdio(
            binding.path,
            reinterpret(Cint, Base.fd(descriptor)),
            false,
        )
    catch primary_error
        Mycelia._run_cleanup_after_primary_error!(
            () -> isopen(descriptor) ? close(descriptor) : nothing,
            primary_error,
            "multi-input assembler $(label) raw descriptor cleanup failed " *
            "while preserving the primary stream-binding failure";
            cleanup_evidence = binding.path,
        )
        rethrow()
    end
    cleanup_runner = () -> Mycelia._run_cleanup_steps!(
        (
            () -> isopen(input) ? descriptor_closer(input) : nothing,
            () -> isopen(descriptor) ? close(descriptor) : nothing,
        ),
        "multi-input assembler $(label) descriptor streams",
    )
    result = try
        descriptor_status = stat(descriptor)
        descriptor_status.device == binding.device &&
            descriptor_status.inode == binding.inode &&
            filesize(input) == binding.size_bytes || error(
                "multi-input assembler $(label) changed before its " *
                "descriptor-bound streaming read: $(binding.path).",
            )
        snapshot = (;
            path = binding.path,
            canonical_path = binding.canonical_path,
            size_bytes = binding.size_bytes,
            sha256 = _multi_input_descriptor_sha256(input),
        )
        streamed_result = action(input, binding, snapshot)
        rebound_status = stat(descriptor)
        rebound_status.device == binding.device &&
            rebound_status.inode == binding.inode &&
            filesize(input) == binding.size_bytes || error(
                "multi-input assembler $(label) changed during its " *
                "descriptor-bound streaming read: $(binding.path).",
            )
        rebound_binding = _multi_input_artifact_binding(
            binding.path,
            label,
            reserved_outdir,
        )
        rebound_binding == binding || error(
            "multi-input assembler $(label) path changed during its " *
            "descriptor-bound streaming read: $(binding.path).",
        )
        streamed_result
    catch primary_error
        Mycelia._run_cleanup_after_primary_error!(
            cleanup_runner,
            primary_error,
            "multi-input assembler $(label) descriptor cleanup failed " *
            "while preserving the primary streaming-validation failure";
            cleanup_evidence = binding.path,
        )
        rethrow()
    end
    cleanup_runner()
    return result
end

function _multi_input_artifact_snapshot(
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString;
        descriptor_opener::Function = path -> Base.Filesystem.open(
            path,
            Base.JL_O_RDONLY |
            Base.JL_O_NOFOLLOW |
            Base.JL_O_CLOEXEC,
        ),
        descriptor_closer::Function = close,
)::NamedTuple
    return _multi_input_with_bound_artifact_input(
        path,
        label,
        reserved_outdir;
        descriptor_opener,
        descriptor_closer,
    ) do input, binding, snapshot
        return snapshot
    end
end

function _multi_input_descriptor_sha256(
        input::IOStream,
)::String
    seekstart(input)
    return bytes2hex(Mycelia.SHA.sha256(input))
end

const _MULTI_INPUT_CHILD_CONTRACT_BYTE_CEILING = 1024 * 1024

function _multi_input_bounded_artifact_snapshot(
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString;
        byte_ceiling::Integer = _MULTI_INPUT_CHILD_CONTRACT_BYTE_CEILING,
)::NamedTuple
    byte_ceiling > 0 || throw(ArgumentError(
        "multi-input bounded artifact byte ceiling must be positive.",
    ))
    return _multi_input_with_bound_artifact_input(
        path,
        label,
        reserved_outdir,
    ) do input, binding, snapshot
        binding.size_bytes <= byte_ceiling || error(
            "multi-input assembler $(label) exceeds its bounded read ceiling " *
            "of $(byte_ceiling) bytes: $(binding.path).",
        )
        bytes = Vector{UInt8}(undef, binding.size_bytes)
        seekstart(input)
        readbytes!(input, bytes, binding.size_bytes) == binding.size_bytes ||
            error(
                "multi-input assembler $(label) ended before its bounded " *
                "descriptor read completed: $(binding.path).",
            )
        eof(input) || error(
            "multi-input assembler $(label) grew during its bounded " *
            "descriptor read: $(binding.path).",
        )
        bytes2hex(Mycelia.SHA.sha256(bytes)) == snapshot.sha256 || error(
            "multi-input assembler $(label) changed during its bounded " *
            "descriptor read: $(binding.path).",
        )
        return (; snapshot, bytes)
    end
end

function _multi_input_expected_artifact_snapshot(
        value::Any,
        label::AbstractString,
)::NamedTuple
    path = if value isa NamedTuple && hasproperty(value, :path)
        getproperty(value, :path)
    elseif value isa AbstractDict && haskey(value, "canonical_path")
        value["canonical_path"]
    else
        error("$(label) immutable snapshot does not report its artifact path.")
    end
    size_bytes = if value isa NamedTuple && hasproperty(value, :size_bytes)
        getproperty(value, :size_bytes)
    elseif value isa AbstractDict && haskey(value, "size_bytes")
        value["size_bytes"]
    else
        error("$(label) immutable snapshot does not report size_bytes.")
    end
    sha256 = if value isa NamedTuple && hasproperty(value, :sha256)
        getproperty(value, :sha256)
    elseif value isa AbstractDict && haskey(value, "sha256")
        value["sha256"]
    else
        error("$(label) immutable snapshot does not report sha256.")
    end
    size_bytes isa Integer || error(
        "$(label) immutable snapshot size_bytes must be an integer.",
    )
    (sha256 isa AbstractString && occursin(r"^[0-9a-f]{64}$", sha256)) || error(
        "$(label) immutable snapshot SHA-256 must be 64 lowercase hex digits.",
    )
    normalized_path = normpath(abspath(String(path)))
    return (
        path = normalized_path,
        canonical_path = normalized_path,
        size_bytes = Int(size_bytes),
        sha256 = String(sha256),
    )
end

function _require_matching_multi_input_artifact_snapshot(
        expected::NamedTuple,
        observed::NamedTuple,
        label::AbstractString,
)::Nothing
    expected == observed && return nothing
    error(
        "multi-input assembler $(label) changed after its child wrapper " *
        "bound an immutable artifact snapshot: expected path=$(expected.path), " *
        "size=$(expected.size_bytes), sha256=$(expected.sha256); observed " *
        "path=$(observed.path), size=$(observed.size_bytes), " *
        "sha256=$(observed.sha256).",
    )
end

function _multi_input_unicycler_child_integrity(
        result::NamedTuple,
        reserved_outdir::AbstractString,
)::NamedTuple
    hasproperty(result, :contract) || error(
        "Unicycler child result did not report its durable run contract.",
    )
    contract_path = getproperty(result, :contract)
    contract_path isa AbstractString || error(
        "Unicycler child result reported a non-path durable run contract.",
    )
    contract = _multi_input_bounded_artifact_snapshot(
        contract_path,
        "Unicycler durable run contract",
        reserved_outdir,
    )
    parsed = try
        Mycelia.JSON.parse(String(contract.bytes))
    catch caught
        caught isa InterruptException && rethrow()
        error(
            "Unicycler durable run contract is not valid JSON: " *
            sprint(showerror, caught),
        )
    end
    parsed isa AbstractDict || error(
        "Unicycler durable run contract must be a JSON object.",
    )
    get(parsed, "schema", nothing) == Mycelia._UNICYCLER_CONTRACT_SCHEMA || error(
        "Unicycler durable run contract has an unsupported schema.",
    )
    artifacts = get(parsed, "artifacts", nothing)
    artifacts isa AbstractDict || error(
        "Unicycler durable run contract does not bind output artifacts.",
    )
    expected = Dict{Symbol, NamedTuple}()
    for (field, contract_key, label) in (
            (:assembly, "assembly", "Unicycler assembly FASTA"),
            (:graph, "graph", "Unicycler assembly GFA"),
    )
        haskey(artifacts, contract_key) || error(
            "Unicycler durable run contract does not bind $(contract_key).",
        )
        result_path = field == :assembly ?
                      _primary_assembly_path(result) :
                      _required_multi_input_result_path(
            result,
            :unicycler,
            field,
            label,
        )
        child_snapshot = _multi_input_expected_artifact_snapshot(
            artifacts[contract_key],
            label,
        )
        observed = _multi_input_artifact_snapshot(
            result_path,
            label,
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            child_snapshot,
            observed,
            label,
        )
        expected[field] = child_snapshot
    end
    return (;
        workflow = :unicycler,
        expected,
        contract = contract.snapshot,
    )
end

function _multi_input_autocycler_child_integrity(
        result::NamedTuple,
        reserved_outdir::AbstractString,
)::NamedTuple
    hasproperty(result, :lifecycle_artifact_snapshots) || error(
        "Autocycler-polished child result did not report immutable lifecycle " *
        "artifact snapshots.",
    )
    lifecycle = result.lifecycle_artifact_snapshots
    expected = Dict{Symbol, NamedTuple}()
    for (field, snapshot_field, label) in (
            (:assembly, :assembly, "Pypolca-polished assembly FASTA"),
            (:graph, :graph, "Autocycler consensus GFA"),
            (
                :autocycler_assembly,
                :autocycler_assembly,
                "Autocycler consensus FASTA",
            ),
            (
                :polypolish_assembly,
                :polypolish_assembly,
                "Polypolish assembly FASTA",
            ),
            (:pypolca_report, :pypolca_report, "Pypolca report"),
    )
        hasproperty(lifecycle, snapshot_field) || error(
            "Autocycler-polished lifecycle snapshots do not bind " *
            "$(snapshot_field).",
        )
        result_path = field == :assembly ?
                      _primary_assembly_path(result) :
                      _required_multi_input_result_path(
            result,
            :autocycler_polished,
            field,
            label,
        )
        child_snapshot = _multi_input_expected_artifact_snapshot(
            getproperty(lifecycle, snapshot_field),
            label,
        )
        observed = _multi_input_artifact_snapshot(
            result_path,
            label,
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            child_snapshot,
            observed,
            label,
        )
        expected[field] = child_snapshot
    end
    hasproperty(lifecycle, :intermediates) || error(
        "Autocycler-polished lifecycle snapshots do not bind retained " *
        "intermediates.",
    )
    intermediate_snapshots = NamedTuple[]
    for (intermediate_index, retained) in enumerate(lifecycle.intermediates)
        (
            retained isa NamedTuple && hasproperty(retained, :path) &&
            hasproperty(retained, :snapshot)
        ) || error(
            "Autocycler retained-intermediate snapshot $(intermediate_index) " *
            "is malformed.",
        )
        label = hasproperty(retained, :label) ?
                String(retained.label) :
                "Autocycler retained intermediate $(intermediate_index)"
        child_snapshot = _multi_input_expected_artifact_snapshot(
            retained.snapshot,
            label,
        )
        observed = _multi_input_artifact_snapshot(
            String(retained.path),
            label,
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            child_snapshot,
            observed,
            label,
        )
        push!(intermediate_snapshots, (;
            path = String(retained.path),
            snapshot = child_snapshot,
            label,
        ))
    end
    reported_intermediates = hasproperty(result, :intermediates) ?
                             String.(result.intermediates) : String[]
    bound_intermediates = String[
        retained.path for retained in intermediate_snapshots
    ]
    allunique(bound_intermediates) || error(
        "Autocycler-polished retained-intermediate lifecycle binding " *
        "contains duplicate paths.",
    )
    reported_intermediates == bound_intermediates || error(
        "Autocycler-polished retained-intermediate paths do not exactly match " *
        "their immutable lifecycle snapshots.",
    )
    hasproperty(lifecycle, :planned_intermediates) || error(
        "Autocycler-polished lifecycle snapshots do not bind planned " *
        "intermediates.",
    )
    planned_values = lifecycle.planned_intermediates
    (planned_values isa AbstractVector || planned_values isa Tuple) || error(
        "Autocycler-polished planned-intermediate lifecycle binding is not " *
        "a collection.",
    )
    planned_intermediates = String[]
    for (planned_index, planned_value) in enumerate(planned_values)
        planned_value isa AbstractString || error(
            "Autocycler-polished planned intermediate $(planned_index) is " *
            "not a path.",
        )
        push!(
            planned_intermediates,
            Mycelia._require_planned_autocycler_path_containment(
                planned_value,
                reserved_outdir,
                "Autocycler planned polishing intermediate " *
                "$(planned_index)",
            ),
        )
    end
    allunique(planned_intermediates) || error(
        "Autocycler-polished planned-intermediate lifecycle binding " *
        "contains duplicate paths.",
    )
    all(path -> path in planned_intermediates, bound_intermediates) || error(
        "Autocycler-polished retained intermediates are not all present in " *
        "the immutable planned-intermediate lifecycle binding.",
    )
    return (;
        workflow = :autocycler_polished,
        expected,
        contract = nothing,
        intermediates = intermediate_snapshots,
        planned_intermediates,
    )
end

function _multi_input_child_integrity(
        result::NamedTuple,
        workflow::Symbol,
        reserved_outdir::AbstractString,
)::NamedTuple
    if hasproperty(result, :child_integrity)
        integrity = result.child_integrity
        integrity isa NamedTuple && hasproperty(integrity, :workflow) || error(
            "multi-input child integrity binding is malformed.",
        )
        integrity.workflow == workflow || error(
            "multi-input child integrity workflow does not match :$(workflow).",
        )
        if workflow == :unicycler
            (
                hasproperty(result, :contract) &&
                result.contract isa AbstractString
            ) || error(
                "Unicycler child result did not propagate its durable run " *
                "contract path.",
            )
            normpath(abspath(String(result.contract))) ==
                integrity.contract.path || error(
                "Unicycler child result contract path changed after its " *
                "immutable adapter binding.",
            )
        elseif workflow == :autocycler_polished
            hasproperty(result, :lifecycle_artifact_snapshots) || error(
                "Autocycler-polished child result did not propagate lifecycle " *
                "artifact snapshots.",
            )
            propagated_integrity =
                _multi_input_autocycler_child_integrity(
                    result,
                    reserved_outdir,
                )
            propagated_integrity == integrity || error(
                "Autocycler-polished lifecycle artifact snapshots changed " *
                "after their immutable adapter binding.",
            )
        end
        _require_unchanged_multi_input_child_integrity(
            result,
            reserved_outdir,
            integrity,
        )
        return integrity
    end
    if workflow == :unicycler
        return _multi_input_unicycler_child_integrity(result, reserved_outdir)
    elseif workflow == :autocycler_polished
        return _multi_input_autocycler_child_integrity(result, reserved_outdir)
    end
    error("unsupported multi-input workflow :$(workflow).")
end

function _validate_multi_input_assembler_result(
        result::NamedTuple,
        workflow::Symbol,
        reserved_outdir::AbstractString,
)::NamedTuple
    primary_fields = Symbol[]
    hasproperty(result, :assembly) && push!(primary_fields, :assembly)
    hasproperty(result, :contigs) && push!(primary_fields, :contigs)
    isempty(primary_fields) && error(
        "multi-input assembler result has neither :assembly nor :contigs.",
    )
    for field in primary_fields
        path = _required_multi_input_result_path(
            result,
            workflow,
            field,
            replace(String(field), '_' => ' '),
        )
        _require_reserved_multi_input_artifact(
            path,
            replace(String(field), '_' => ' '),
            reserved_outdir,
        )
    end

    required_fields = if workflow == :autocycler_polished
        (
            :graph => "graph",
            :autocycler_assembly => "Autocycler consensus FASTA",
            :polypolish_assembly => "Polypolish assembly FASTA",
            :pypolca_report => "Pypolca report",
        )
    else
        (:graph => "graph",)
    end
    for (field, label) in required_fields
        path = _required_multi_input_result_path(
            result,
            workflow,
            field,
            label,
        )
        _require_reserved_multi_input_artifact(path, label, reserved_outdir)
    end

    optional_fields = (
        :autocycler_assembly => "Autocycler consensus FASTA",
        :polypolish_assembly => "Polypolish assembly FASTA",
        :pypolca_report => "Pypolca report",
    )
    for (field, label) in optional_fields
        field in first.(required_fields) && continue
        hasproperty(result, field) || continue
        path = _required_multi_input_result_path(
            result,
            workflow,
            field,
            label,
        )
        _require_reserved_multi_input_artifact(path, label, reserved_outdir)
    end

    if hasproperty(result, :intermediates)
        intermediates = result.intermediates
        (intermediates isa AbstractVector || intermediates isa Tuple) || error(
            "multi-input workflow :$(workflow) reported non-collection " *
            "intermediates.",
        )
        for (intermediate_index, intermediate) in enumerate(intermediates)
            intermediate isa AbstractString || error(
                "multi-input workflow :$(workflow) reported a non-path " *
                "intermediate at index $(intermediate_index).",
            )
            _require_reserved_multi_input_artifact(
                intermediate,
                "intermediate $(intermediate_index)",
                reserved_outdir,
            )
        end
    end
    return _multi_input_child_integrity(result, workflow, reserved_outdir)
end

function _is_multi_input_iupac_dna(sequence::AbstractString)::Bool
    return occursin(r"^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$", sequence)
end

function _require_valid_multi_input_fasta(
        path::AbstractString,
        label::AbstractString,
        ;
        reader_closer::Function = close,
)::Vector{FASTX.FASTA.Record}
    normalized_path = _require_tool_artifact(path, label)
    islink(normalized_path) && error(
        "$(label) must be a regular, non-symlink FASTA file: $(normalized_path).",
    )
    reader = try
        Mycelia.open_fastx(normalized_path)
    catch caught
        caught isa InterruptException && rethrow()
        error(
            "$(label) is not valid FASTA: $(normalized_path). Cause: " *
            sprint(showerror, caught),
        )
    end
    records = FASTX.FASTA.Record[]
    contig_identifiers = Set{String}()
    Mycelia._run_with_cleanup!(
        () -> begin
            try
                for (record_number, record) in enumerate(reader)
                    record isa FASTX.FASTA.Record || error(
                        "$(label) is not valid FASTA: $(normalized_path).",
                    )
                    identifier = String(FASTX.identifier(record))
                    isempty(identifier) && error(
                        "$(label) contains an empty FASTA identifier at " *
                        "record $(record_number): $(normalized_path).",
                    )
                    identifier in contig_identifiers && error(
                        "$(label) contains duplicate FASTA identifier " *
                        "$(repr(identifier)): $(normalized_path).",
                    )
                    sequence = FASTX.sequence(String, record)
                    isempty(sequence) && error(
                        "$(label) contains an empty FASTA sequence at record " *
                        "$(record_number): $(normalized_path).",
                    )
                    _is_multi_input_iupac_dna(sequence) || error(
                        "$(label) contains invalid DNA at FASTA record " *
                        "$(record_number): $(normalized_path).",
                    )
                    try
                        BioSequences.LongDNA{4}(sequence)
                    catch caught
                        caught isa InterruptException && rethrow()
                        error(
                            "$(label) contains invalid DNA at FASTA record " *
                            "$(record_number): $(normalized_path). Cause: " *
                            sprint(showerror, caught),
                        )
                    end
                    push!(contig_identifiers, identifier)
                    push!(records, record)
                end
                isempty(records) && error(
                    "$(label) contains no FASTA records: " *
                    "$(normalized_path).",
                )
            catch caught
                caught isa InterruptException && rethrow()
                if caught isa ErrorException &&
                   startswith(caught.msg, String(label))
                    rethrow()
                end
                error(
                    "$(label) is not valid FASTA: $(normalized_path). Cause: " *
                    sprint(showerror, caught),
                )
            end
            return nothing
        end,
        () -> reader_closer(reader),
        "$(label) FASTA reader cleanup failed while preserving the primary " *
        "semantic-validation failure";
        cleanup_evidence = normalized_path,
    )
    return records
end

function _require_matching_multi_input_contig_identifiers(
        records::Vector{FASTX.FASTA.Record},
        expected_identifiers::Set{String},
        label::AbstractString,
)::Nothing
    observed_identifiers = Set(
        String(FASTX.identifier(record)) for record in records
    )
    return _require_matching_multi_input_contig_identifiers(
        observed_identifiers,
        expected_identifiers,
        label,
    )
end

function _require_matching_multi_input_contig_identifiers(
        observed_identifiers::Set{String},
        expected_identifiers::Set{String},
        label::AbstractString,
)::Nothing
    observed_identifiers == expected_identifiers && return nothing
    missing_identifiers = sort!(collect(setdiff(
        expected_identifiers,
        observed_identifiers,
    )))
    unexpected_identifiers = sort!(collect(setdiff(
        observed_identifiers,
        expected_identifiers,
    )))
    error(
        "$(label) contig identifier set does not match final assembly; " *
        "missing identifiers: $(repr(missing_identifiers)); unexpected " *
        "identifiers: $(repr(unexpected_identifiers)).",
    )
end

function _persistent_tool_artifacts(
        result::NamedTuple,
        output_dir::Union{Nothing, String},
)::Union{Nothing, Dict{String, String}}
    output_dir === nothing && return nothing
    artifacts = Dict{String, String}(
        "final_assembly" => _require_tool_artifact(
            _primary_assembly_path(result),
            "final assembly",
        ),
    )
    artifact_fields = (
        :graph => "raw_graph",
        :autocycler_assembly => "autocycler_assembly",
        :polypolish_assembly => "polypolish_assembly",
        :pypolca_report => "pypolca_report",
    )
    for (field, label) in artifact_fields
        if hasproperty(result, field)
            artifacts[label] = _require_tool_artifact(
                String(getproperty(result, field)),
                replace(label, '_' => ' '),
            )
        end
    end
    return artifacts
end

function _multi_input_result_artifact_path(
        result::NamedTuple,
        field::Symbol,
)::String
    return field == :assembly ?
           _primary_assembly_path(result) :
           String(getproperty(result, field))
end

function _multi_input_normalized_sequence_sha256(
        sequence::AbstractString,
)::String
    normalized_sequence = uppercase(String(sequence))
    return bytes2hex(Mycelia.SHA.sha256(codeunits(normalized_sequence)))
end

function _multi_input_streamed_fasta_artifact(
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString,
        expected::NamedTuple;
        materialize_records::Bool = false,
)::NamedTuple
    reader_ref = Ref{Any}(nothing)
    stream_ref = Ref{Any}(nothing)
    descriptor_closer = input -> begin
        reader = reader_ref[]
        stream = stream_ref[]
        if reader !== nothing
            close(reader)
        elseif stream !== nothing && stream !== input
            close(stream)
        elseif isopen(input)
            close(input)
        end
        return nothing
    end
    return _multi_input_with_bound_artifact_input(
        path,
        label,
        reserved_outdir;
        descriptor_closer,
    ) do input, binding, snapshot
        _require_matching_multi_input_artifact_snapshot(
            expected,
            snapshot,
            label,
        )
        seekstart(input)
        magic = read(input, min(binding.size_bytes, 2))
        seekstart(input)
        stream = length(magic) == 2 &&
                 magic[1] == 0x1f &&
                 magic[2] == 0x8b ?
                 Mycelia.CodecZlib.GzipDecompressorStream(input) : input
        stream_ref[] = stream
        reader = FASTX.FASTA.Reader(stream)
        reader_ref[] = reader
        sequence_digests = Dict{String, String}()
        records = FASTX.FASTA.Record[]
        try
            for (record_number, record) in enumerate(reader)
                record isa FASTX.FASTA.Record || error(
                    "$(label) is not valid FASTA: $(binding.path).",
                )
                identifier = strip(String(FASTX.identifier(record)))
                isempty(identifier) && error(
                    "$(label) contains an empty FASTA identifier at record " *
                    "$(record_number): $(binding.path).",
                )
                haskey(sequence_digests, identifier) && error(
                    "$(label) contains duplicate FASTA identifier " *
                    "$(repr(identifier)): $(binding.path).",
                )
                sequence = FASTX.sequence(String, record)
                isempty(sequence) && error(
                    "$(label) contains an empty FASTA sequence at record " *
                    "$(record_number): $(binding.path).",
                )
                _is_multi_input_iupac_dna(sequence) || error(
                    "$(label) contains invalid DNA at FASTA record " *
                    "$(record_number): $(binding.path).",
                )
                try
                    BioSequences.LongDNA{4}(sequence)
                catch caught
                    caught isa InterruptException && rethrow()
                    error(
                        "$(label) contains invalid DNA at FASTA record " *
                        "$(record_number): $(binding.path). Cause: " *
                        sprint(showerror, caught),
                    )
                end
                sequence_digests[identifier] =
                    _multi_input_normalized_sequence_sha256(sequence)
                materialize_records && push!(
                    records,
                    FASTX.FASTA.Record(identifier, sequence),
                )
            end
        catch caught
            caught isa InterruptException && rethrow()
            if caught isa ErrorException &&
               startswith(caught.msg, String(label))
                rethrow()
            end
            error(
                "$(label) is not valid FASTA: $(binding.path). Cause: " *
                sprint(showerror, caught),
            )
        end
        isempty(sequence_digests) && error(
            "$(label) contains no FASTA records: $(binding.path).",
        )
        return (; snapshot, sequence_digests, records)
    end
end

function _multi_input_streamed_gfa_artifact(
        path::AbstractString,
        label::AbstractString,
        reserved_outdir::AbstractString,
        expected::NamedTuple,
)::NamedTuple
    return _multi_input_with_bound_artifact_input(
        path,
        label,
        reserved_outdir,
    ) do input, binding, snapshot
        _require_matching_multi_input_artifact_snapshot(
            expected,
            snapshot,
            label,
        )
        seekstart(input)
        Mycelia._require_valid_assembly_gfa_input(
            input,
            label,
            binding.path,
        )
        seekstart(input)
        sequence_digests = Dict{String, String}()
        for raw_line in eachline(input)
            line = chomp(raw_line)
            isempty(strip(line)) && continue
            startswith(line, "#") && continue
            fields = split(line, '\t'; keepempty = true)
            first(fields) == "S" || continue
            identifier = String(fields[2])
            sequence = String(fields[3])
            sequence_digests[identifier] =
                _multi_input_normalized_sequence_sha256(sequence)
        end
        isempty(sequence_digests) && error(
            "$(label) contains no sequence-bearing GFA segments: " *
            "$(binding.path).",
        )
        return (; snapshot, sequence_digests)
    end
end

function _multi_input_semantic_child_artifacts(
        result::NamedTuple,
        workflow::Symbol,
        reserved_outdir::AbstractString,
        integrity::NamedTuple,
)::NamedTuple
    assembly = _multi_input_streamed_fasta_artifact(
        _multi_input_result_artifact_path(result, :assembly),
        "multi-input $(workflow) assembly FASTA",
        reserved_outdir,
        integrity.expected[:assembly];
        materialize_records = true,
    )
    graph = _multi_input_streamed_gfa_artifact(
        _multi_input_result_artifact_path(result, :graph),
        "multi-input $(workflow) assembly GFA",
        reserved_outdir,
        integrity.expected[:graph],
    )
    companion = if workflow == :unicycler
        assembly
    else
        _multi_input_streamed_fasta_artifact(
            _multi_input_result_artifact_path(
                result,
                :autocycler_assembly,
            ),
            "Autocycler consensus FASTA",
            reserved_outdir,
            integrity.expected[:autocycler_assembly],
        )
    end
    if workflow == :unicycler
        Mycelia._require_matching_unicycler_artifact_sequences(
            companion.sequence_digests,
            graph.sequence_digests,
        )
    else
        Mycelia._require_matching_autocycler_companion_sequence_maps(
            companion.sequence_digests,
            graph.sequence_digests,
        )
    end
    sequence_digests = Dict{Symbol, Dict{String, String}}(
        :assembly => assembly.sequence_digests,
        :graph => graph.sequence_digests,
    )
    if workflow == :autocycler_polished
        polypolish = _multi_input_streamed_fasta_artifact(
            _multi_input_result_artifact_path(
                result,
                :polypolish_assembly,
            ),
            "Polypolish assembly FASTA",
            reserved_outdir,
            integrity.expected[:polypolish_assembly],
        )
        pypolca_report = _multi_input_artifact_snapshot(
            _multi_input_result_artifact_path(result, :pypolca_report),
            "Pypolca report",
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            integrity.expected[:pypolca_report],
            pypolca_report,
            "Pypolca report",
        )
        sequence_digests[:autocycler_assembly] =
            companion.sequence_digests
        sequence_digests[:polypolish_assembly] =
            polypolish.sequence_digests
    end
    isempty(assembly.records) && error(
        "multi-input workflow :$(workflow) produced 0 contigs from corrected reads.",
    )
    return (;
        records = assembly.records,
        sequence_digests,
    )
end

function _require_unchanged_multi_input_child_integrity(
        result::NamedTuple,
        reserved_outdir::AbstractString,
        integrity::NamedTuple,
)::Nothing
    for (field, expected) in integrity.expected
        observed = _multi_input_artifact_snapshot(
            _multi_input_result_artifact_path(result, field),
            replace(String(field), '_' => ' '),
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            expected,
            observed,
            replace(String(field), '_' => ' '),
        )
    end
    if integrity.contract !== nothing
        observed_contract = _multi_input_artifact_snapshot(
            integrity.contract.path,
            "Unicycler durable run contract",
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            integrity.contract,
            observed_contract,
            "Unicycler durable run contract",
        )
    end
    if hasproperty(integrity, :intermediates)
        reported_intermediates = hasproperty(result, :intermediates) ?
                                 String.(result.intermediates) : String[]
        bound_intermediates = String[
            retained.path for retained in integrity.intermediates
        ]
        reported_intermediates == bound_intermediates || error(
            "Autocycler-polished retained-intermediate paths changed after " *
            "their immutable child binding.",
        )
        for retained in integrity.intermediates
            observed = _multi_input_artifact_snapshot(
                retained.path,
                retained.label,
                reserved_outdir,
            )
            _require_matching_multi_input_artifact_snapshot(
                retained.snapshot,
                observed,
                retained.label,
            )
        end
        hasproperty(integrity, :planned_intermediates) || error(
            "Autocycler-polished child integrity does not bind planned " *
            "intermediates.",
        )
        retained_paths = Set(bound_intermediates)
        for (planned_index, planned_path) in enumerate(
                integrity.planned_intermediates,
        )
            normalized_path =
                Mycelia._require_planned_autocycler_path_containment(
                    planned_path,
                    reserved_outdir,
                    "Autocycler planned polishing intermediate " *
                    "$(planned_index)",
                )
            if (ispath(normalized_path) || islink(normalized_path)) &&
               !(normalized_path in retained_paths)
                error(
                    "Autocycler polishing intermediate reappeared after its " *
                    "completed child cleanup: $(normalized_path).",
                )
            end
        end
    end
    return nothing
end

function _multi_input_artifact_content_provenance(
        integrity::NamedTuple,
)::Dict{String, Any}
    content = Dict{String, Any}()
    for (field, snapshot) in integrity.expected
        content[String(field)] = Dict{String, Any}(
            "path" => snapshot.path,
            "size_bytes" => snapshot.size_bytes,
            "sha256" => snapshot.sha256,
        )
    end
    if integrity.contract !== nothing
        content["child_contract"] = Dict{String, Any}(
            "path" => integrity.contract.path,
            "size_bytes" => integrity.contract.size_bytes,
            "sha256" => integrity.contract.sha256,
        )
    end
    if hasproperty(integrity, :intermediates)
        content["retained_intermediates"] = Any[
            Dict{String, Any}(
                "path" => retained.snapshot.path,
                "size_bytes" => retained.snapshot.size_bytes,
                "sha256" => retained.snapshot.sha256,
            ) for retained in integrity.intermediates
        ]
    end
    return content
end

function _multi_input_tool_artifact_label(label::AbstractString)::String
    label == "assembly" && return "final_assembly"
    label == "graph" && return "raw_graph"
    return String(label)
end

function _multi_input_tool_artifact_hash_value(
        label::AbstractString,
        value::Any,
)::Any
    if label == "retained_intermediates"
        return String[artifact["sha256"] for artifact in value]
    end
    return value["sha256"]
end

function _require_unchanged_multi_input_artifact_content(
        content::AbstractDict,
        reserved_outdir::AbstractString,
)::Nothing
    for (label, value) in content
        if label == "retained_intermediates"
            for (index, retained) in enumerate(value)
                expected = _multi_input_expected_artifact_snapshot(
                    Dict{String, Any}(
                        "canonical_path" => retained["path"],
                        "size_bytes" => retained["size_bytes"],
                        "sha256" => retained["sha256"],
                    ),
                    "retained intermediate $(index)",
                )
                observed = _multi_input_artifact_snapshot(
                    expected.path,
                    "retained intermediate $(index)",
                    reserved_outdir,
                )
                _require_matching_multi_input_artifact_snapshot(
                    expected,
                    observed,
                    "retained intermediate $(index)",
                )
            end
            continue
        end
        expected = _multi_input_expected_artifact_snapshot(
            Dict{String, Any}(
                "canonical_path" => value["path"],
                "size_bytes" => value["size_bytes"],
                "sha256" => value["sha256"],
            ),
            String(label),
        )
        observed = _multi_input_artifact_snapshot(
            expected.path,
            String(label),
            reserved_outdir,
        )
        _require_matching_multi_input_artifact_snapshot(
            expected,
            observed,
            String(label),
        )
    end
    return nothing
end

function _read_external_fasta(path::AbstractString)::Vector{FASTX.FASTA.Record}
    if !isfile(path) || filesize(path) == 0
        error("external assembler produced no non-empty contigs FASTA at $(path).")
    end
    return _require_valid_multi_input_fasta(
        path,
        "external assembler contigs FASTA",
    )
end

function _required_multi_input_result_path(
        result::NamedTuple,
        workflow::Symbol,
        field::Symbol,
        label::AbstractString,
)::String
    hasproperty(result, field) || error(
        "multi-input workflow :$(workflow) did not report required $(label) " *
        "field :$(field).",
    )
    path = getproperty(result, field)
    path isa AbstractString || error(
        "multi-input workflow :$(workflow) reported a non-path $(label) " *
        "field :$(field).",
    )
    return String(path)
end

function _wrap_multi_input_assembly(
        result::NamedTuple,
        workflow::Symbol;
        input_counts::Dict{String, Int},
        corrected_counts::Dict{String, Int},
        corrected_paths::Union{Nothing, Dict{String, String}},
        short_read_tech::Union{Nothing, Symbol},
        long_read_tech::Union{Nothing, Symbol},
        correction_options::NamedTuple,
        correction_provenance::Dict{String, Any},
        output_dir::Union{Nothing, String},
        polishers::Vector{String},
        workflow_settings::Dict{String, Any},
        input_technologies::Dict{String, String},
        retained_cleanup_files::Vector{String},
        retained_cleanup_roots::Vector{String},
        retained_intermediates::Union{Nothing, Vector{String}} = nothing,
        source_content_contract::Dict{String, Any} = Dict{String, Any}(),
        corrected_content_contract::Dict{String, Any} = Dict{String, Any}(),
        assembler_output_dir::Union{Nothing, String} = nothing,
)::AssemblyResult
    child_integrity = if assembler_output_dir === nothing
        nothing
    else
        _validate_multi_input_assembler_result(
            result,
            workflow,
            assembler_output_dir,
        )
    end
    assembly_path = _primary_assembly_path(result)
    semantic_artifacts = child_integrity === nothing ?
                         nothing :
                         _multi_input_semantic_child_artifacts(
        result,
        workflow,
        something(assembler_output_dir),
        child_integrity,
    )
    records = semantic_artifacts === nothing ?
              _read_external_fasta(assembly_path) :
              semantic_artifacts.records
    isempty(records) && error(
        "multi-input workflow :$(workflow) produced 0 contigs from corrected reads.",
    )
    contigs = [FASTX.sequence(String, record) for record in records]
    contig_names = [String(FASTX.identifier(record)) for record in records]
    graph_path = if workflow in (:unicycler, :autocycler_polished)
        _required_multi_input_result_path(
            result,
            workflow,
            :graph,
            "graph",
        )
    else
        _artifact_graph_path(result)
    end
    if graph_path !== nothing && semantic_artifacts === nothing
        if !isfile(graph_path) || filesize(graph_path) == 0
            error(
                "multi-input workflow :$(workflow) produced no graph at " *
                "$(graph_path).",
            )
        end
        Mycelia._require_valid_assembly_gfa(
            graph_path,
            "multi-input workflow :$(workflow) graph",
        )
    end
    intermediate_fasta_fields = (
        :autocycler_assembly => "Autocycler consensus FASTA",
        :polypolish_assembly => "Polypolish assembly FASTA",
    )
    if workflow == :autocycler_polished
        final_identifiers = Set(contig_names)
        for (field, label) in intermediate_fasta_fields
            intermediate_path = _required_multi_input_result_path(
                result,
                workflow,
                field,
                label,
            )
            if semantic_artifacts === nothing
                intermediate_records = _require_valid_multi_input_fasta(
                    intermediate_path,
                    label,
                )
                _require_matching_multi_input_contig_identifiers(
                    intermediate_records,
                    final_identifiers,
                    label,
                )
            else
                intermediate_identifiers = Set(keys(
                    semantic_artifacts.sequence_digests[field],
                ))
                _require_matching_multi_input_contig_identifiers(
                    intermediate_identifiers,
                    final_identifiers,
                    label,
                )
            end
        end
    else
        for (field, label) in intermediate_fasta_fields
            hasproperty(result, field) || continue
            _require_valid_multi_input_fasta(
                String(getproperty(result, field)),
                label,
            )
        end
    end
    if workflow == :autocycler_polished
        _require_tool_artifact(
            _required_multi_input_result_path(
                result,
                workflow,
                :pypolca_report,
                "Pypolca report",
            ),
            "Pypolca report",
        )
    elseif hasproperty(result, :pypolca_report)
        _require_tool_artifact(
            String(result.pypolca_report),
            "Pypolca report",
        )
    end
    assembler = workflow == :autocycler_polished ? "autocycler" : String(workflow)
    tool_artifacts = _persistent_tool_artifacts(result, output_dir)
    tool_artifact_content = child_integrity === nothing ?
                            nothing :
                            _multi_input_artifact_content_provenance(
        child_integrity,
    )
    tool_artifact_hashes = tool_artifact_content === nothing ?
                           nothing :
                           Dict{String, Any}(
        _multi_input_tool_artifact_label(label) =>
            _multi_input_tool_artifact_hash_value(label, value)
        for (label, value) in tool_artifact_content
    )
    toolchain = if workflow == :unicycler
        hasproperty(result, :toolchain) || error(
            "Unicycler workflow did not report realized toolchain provenance.",
        )
        Mycelia._require_unicycler_toolchain_provenance(
            result.toolchain,
        )
    elseif workflow == :autocycler_polished
        hasproperty(result, :toolchain) || error(
            "Autocycler-polished workflow did not report realized toolchain " *
            "provenance.",
        )
        Mycelia._require_autocycler_toolchain_provenance(result.toolchain)
    elseif hasproperty(result, :toolchain)
        _normalize_provenance_value(result.toolchain)
    else
        nothing
    end
    reported_intermediates = hasproperty(result, :intermediates) ?
                             String.(result.intermediates) : String[]
    effective_retained_intermediates = if retained_intermediates === nothing
        reported_intermediates
    else
        empty!(retained_intermediates)
        append!(retained_intermediates, reported_intermediates)
        retained_intermediates
    end
    stats = Dict{String, Any}(
        "method" => "HybridAssembly",
        "workflow" => String(workflow),
        "assembler" => assembler,
        "input_contract" => "paired_short_long",
        "polishers" => polishers,
        "workflow_settings" => workflow_settings,
        "toolchain" => toolchain,
        "retained_intermediates" => effective_retained_intermediates,
        "input_technologies" => input_technologies,
        "tool_artifacts" => tool_artifacts,
        "tool_artifact_content" => tool_artifact_content,
        "tool_artifact_hashes" => tool_artifact_hashes,
        "short_read_tech" => short_read_tech === nothing ? nothing :
                             String(short_read_tech),
        "long_read_tech" => long_read_tech === nothing ? nothing :
                            String(long_read_tech),
        "input_read_counts" => input_counts,
        "corrected_read_counts" => corrected_counts,
        "corrected_fastqs" => corrected_paths,
        "correction_options" => _normalize_provenance_value(correction_options),
        "correction_provenance" => correction_provenance,
        "read_content_provenance" => Dict{String, Any}(
            "source_inputs" => source_content_contract,
            "corrected_fastqs" => corrected_content_contract,
        ),
        "retained_cleanup_files" => retained_cleanup_files,
        "retained_cleanup_roots" => retained_cleanup_roots,
        "raw_graph" => output_dir === nothing ? nothing : graph_path,
        "output_dir" => output_dir,
        "num_contigs" => length(contigs),
        "assembly_date" => string(Mycelia.Dates.now()),
    )
    if child_integrity !== nothing
        _require_unchanged_multi_input_child_integrity(
            result,
            something(assembler_output_dir),
            child_integrity,
        )
    end
    return AssemblyResult(
        contigs,
        contig_names;
        assembly_stats = stats,
        gfa_compatible = false,
    )
end

function _assemble_paired_short_long(
        short_reads::Tuple{Any, Any},
        long_reads::Any,
        config::AbstractPairedShortLongAssemblyConfig,
        workflow::Symbol;
        correction_runner::Function = _run_multi_input_stage1_correction,
        assembler_runner::Function,
        workflow_lock_runner::Function = _with_multi_input_workflow_lock,
        after_source_semantic_validation_hook::Function =
            (short_r1, short_r2, long_reads) -> nothing,
        after_in_memory_snapshot_preflight_hook::Function =
            (label, records) -> nothing,
        after_snapshot_destination_open_hook::Function =
            (label, source, destination) -> nothing,
        after_snapshot_stream_copy_hook::Function =
            (label, source, destination) -> nothing,
        after_corrected_semantic_validation_hook::Function = inputs -> nothing,
        after_assembler_return_hook::Function = result -> nothing,
        snapshot_available_bytes_reader::Function =
            root -> diskstat(root).available,
        source_content_identity_reader::Function =
            _multi_input_source_content_identity,
        corrected_content_identity_reader::Function =
            _multi_input_corrected_read_set_content_identity,
        corrected_fastq_cleanup_hook::Function = path -> nothing,
        workflow_root_cleanup_hook::Function = path -> nothing,
)::AssemblyResult
    _validate_distinct_read_source_objects(
        short_reads[1],
        short_reads[2],
        long_reads,
    )
    reserved_root_plan = if config.output_dir === nothing
        nothing
    else
        planned_root = _plan_workflow_root(String(config.output_dir))
        preflight_lock_path = _multi_input_workflow_lock_path(
            String(planned_root.path),
        )
        _require_available_multi_input_workflow_domain(
            String(planned_root.path),
            preflight_lock_path,
        )
        _validate_workflow_root(String(planned_root.path))
    end
    short_r1 = _prepare_read_source(short_reads[1])
    short_r2 = _prepare_read_source(short_reads[2])
    prepared_long_reads = _prepare_read_source(long_reads)
    source_content_contract = _multi_input_source_content_contract(
        short_r1,
        short_r2,
        prepared_long_reads,
        identity_reader = source_content_identity_reader,
    )
    _validate_distinct_in_memory_read_records(
        short_r1,
        short_r2,
        prepared_long_reads,
    )
    _validate_unique_read_source_paths(short_r1, "short_r1")
    _validate_unique_read_source_paths(short_r2, "short_r2")
    _validate_unique_read_source_paths(prepared_long_reads, "long_reads")
    _read_sources_overlap(short_r1, short_r2) && throw(ArgumentError(
        "input paired short-read R1 and R2 sources must be distinct.",
    ))
    if _read_sources_overlap(short_r1, prepared_long_reads) ||
       _read_sources_overlap(short_r2, prepared_long_reads)
        throw(ArgumentError(
            "Long-read input must be distinct from paired short-read R1 " *
            "and R2 sources.",
        ))
    end
    _require_path_backed_fastq_sources(short_r1, "short_r1")
    _require_path_backed_fastq_sources(short_r2, "short_r2")
    _require_path_backed_fastq_sources(prepared_long_reads, "long_reads")
    paired_count = _validate_paired_reads(short_r1, short_r2, "input")
    long_count = _count_nonempty_reads(prepared_long_reads, "long_reads")
    after_source_semantic_validation_hook(
        short_r1,
        short_r2,
        prepared_long_reads,
    )
    _verify_multi_input_source_content_contract(
        source_content_contract,
        short_r1,
        short_r2,
        prepared_long_reads;
        change_context = "after source semantic preflight",
        identity_reader = source_content_identity_reader,
    )
    long_read_correction_technology = _long_read_correction_technology(config)
    function run_reserved_workflow(
            reserved_root_plan::NamedTuple,
            assembler_ancestor_locks::Tuple = (),
    )::AssemblyResult
        _validate_distinct_read_source_objects(
            short_reads[1],
            short_reads[2],
            long_reads,
        )
        root = _prepare_workflow_root(reserved_root_plan)
        snapshot_budget = _MultiInputSnapshotBudget(
            root.path,
            BigInt(config.input_snapshot_byte_ceiling),
            BigInt(0),
            snapshot_available_bytes_reader,
        )
        cleanup_tokens = _Stage1CleanupToken[]
        # AssemblyResult retains these vectors by reference. The finally block
        # fills them only after all best-effort cleanup attempts have completed.
        retained_cleanup_files = String[]
        retained_cleanup_roots = String[]
        retained_intermediates = String[]
        try
            short_r1_snapshot = _materialize_multi_input_source_snapshot(
                short_r1,
                "short_r1",
                root.path,
                snapshot_budget;
                after_in_memory_preflight_hook =
                    after_in_memory_snapshot_preflight_hook,
                after_destination_open_hook =
                    after_snapshot_destination_open_hook,
                after_stream_copy_hook = after_snapshot_stream_copy_hook,
            )
            short_r2_snapshot = _materialize_multi_input_source_snapshot(
                short_r2,
                "short_r2",
                root.path,
                snapshot_budget;
                after_in_memory_preflight_hook =
                    after_in_memory_snapshot_preflight_hook,
                after_destination_open_hook =
                    after_snapshot_destination_open_hook,
                after_stream_copy_hook = after_snapshot_stream_copy_hook,
            )
            long_reads_snapshot = _materialize_multi_input_source_snapshot(
                prepared_long_reads,
                "long_reads",
                root.path,
                snapshot_budget;
                after_in_memory_preflight_hook =
                    after_in_memory_snapshot_preflight_hook,
                after_destination_open_hook =
                    after_snapshot_destination_open_hook,
                after_stream_copy_hook = after_snapshot_stream_copy_hook,
            )
            _require_multi_input_snapshot_matches_original_contract(
                source_content_contract["short_r1"],
                short_r1_snapshot.contract,
                "short_r1",
            )
            _require_multi_input_snapshot_matches_original_contract(
                source_content_contract["short_r2"],
                short_r2_snapshot.contract,
                "short_r2",
            )
            _require_multi_input_snapshot_matches_original_contract(
                source_content_contract["long_reads"],
                long_reads_snapshot.contract,
                "long_reads",
            )
            consumed_short_r1 = short_r1_snapshot.reads
            consumed_short_r2 = short_r2_snapshot.reads
            consumed_long_reads = long_reads_snapshot.reads
            source_content_contract["consumed_snapshots"] =
                Dict{String, Any}(
                    "short_r1" => short_r1_snapshot.contract,
                    "short_r2" => short_r2_snapshot.contract,
                    "long_reads" => long_reads_snapshot.contract,
                )
            consumed_source_content_contract = Dict{String, Any}(
                "schema" => "mycelia-paired-short-long-input-content-v1",
                "short_r1" => _multi_input_snapshot_source_content_identity(
                    short_r1_snapshot.contract,
                ),
                "short_r2" => _multi_input_snapshot_source_content_identity(
                    short_r2_snapshot.contract,
                ),
                "long_reads" => _multi_input_snapshot_source_content_identity(
                    long_reads_snapshot.contract,
                ),
            )
            _validate_paired_reads(
                consumed_short_r1,
                consumed_short_r2,
                "stable input snapshot",
            ) == paired_count || error(
                "Stable paired-short input snapshots changed the validated " *
                "input record count.",
            )
            _count_nonempty_reads(
                consumed_long_reads,
                "stable long_reads input snapshot",
            ) == long_count || error(
                "Stable long-read input snapshots changed the validated " *
                "input record count.",
            )
            protected_source_paths = String[]
            for read_set in (
                    short_r1,
                    short_r2,
                    prepared_long_reads,
                    consumed_short_r1,
                    consumed_short_r2,
                    consumed_long_reads,
            )
                paths = _read_source_paths(read_set)
                paths === nothing || append!(protected_source_paths, paths)
            end
            _verify_multi_input_source_read_set_content_identity(
                consumed_source_content_contract["short_r1"],
                consumed_short_r1,
                "short_r1";
                change_context = "before short_r1 correction",
                identity_reader = source_content_identity_reader,
            )
            corrected_r1 = _correct_read_set!(
                cleanup_tokens,
                consumed_short_r1,
                config.short_read_tech,
                :short_r1,
                config.correction_options,
                root.path,
                !root.ephemeral,
                correction_runner,
                protected_source_paths,
                root.identity,
            )
            corrected_r1_binding = _materialize_multi_input_corrected_snapshot(
                corrected_r1,
                "short_r1",
                root.path,
                snapshot_budget;
                after_destination_open_hook =
                    after_snapshot_destination_open_hook,
                after_stream_copy_hook = after_snapshot_stream_copy_hook,
            )
            _verify_multi_input_source_read_set_content_identity(
                consumed_source_content_contract["short_r1"],
                consumed_short_r1,
                "short_r1";
                change_context = "during short_r1 correction",
                identity_reader = source_content_identity_reader,
            )
            _verify_multi_input_source_read_set_content_identity(
                consumed_source_content_contract["short_r2"],
                consumed_short_r2,
                "short_r2";
                change_context = "before short_r2 correction",
                identity_reader = source_content_identity_reader,
            )
            corrected_r2 = _correct_read_set!(
                cleanup_tokens,
                consumed_short_r2,
                config.short_read_tech,
                :short_r2,
                config.correction_options,
                root.path,
                !root.ephemeral,
                correction_runner,
                protected_source_paths,
                root.identity,
            )
            corrected_r2_binding = _materialize_multi_input_corrected_snapshot(
                corrected_r2,
                "short_r2",
                root.path,
                snapshot_budget;
                after_destination_open_hook =
                    after_snapshot_destination_open_hook,
                after_stream_copy_hook = after_snapshot_stream_copy_hook,
            )
            _verify_multi_input_source_read_set_content_identity(
                consumed_source_content_contract["short_r2"],
                consumed_short_r2,
                "short_r2";
                change_context = "during short_r2 correction",
                identity_reader = source_content_identity_reader,
            )
            _verify_multi_input_source_read_set_content_identity(
                consumed_source_content_contract["long_reads"],
                consumed_long_reads,
                "long_reads";
                change_context = "before long_reads correction",
                identity_reader = source_content_identity_reader,
            )
            corrected_long = _correct_read_set!(
                cleanup_tokens,
                consumed_long_reads,
                long_read_correction_technology,
                :long_reads,
                config.correction_options,
                root.path,
                !root.ephemeral,
                correction_runner,
                protected_source_paths,
                root.identity,
            )
            corrected_long_binding = _materialize_multi_input_corrected_snapshot(
                corrected_long,
                "long_reads",
                root.path,
                snapshot_budget;
                after_destination_open_hook =
                    after_snapshot_destination_open_hook,
                after_stream_copy_hook = after_snapshot_stream_copy_hook,
            )
            _verify_multi_input_source_read_set_content_identity(
                consumed_source_content_contract["long_reads"],
                consumed_long_reads,
                "long_reads";
                change_context = "during long_reads correction",
                identity_reader = source_content_identity_reader,
            )
            _verify_multi_input_source_content_contract(
                consumed_source_content_contract,
                consumed_short_r1,
                consumed_short_r2,
                consumed_long_reads;
                change_context = "after independent correction",
                identity_reader = source_content_identity_reader,
            )
            inputs = _CorrectedPairedShortLong(
                corrected_r1_binding.consumed,
                corrected_r2_binding.consumed,
                corrected_long_binding.consumed,
            )
            corrected_content_contract = _multi_input_corrected_content_contract(
                corrected_r1_binding.consumed_contract_identity,
                corrected_r2_binding.consumed_contract_identity,
                corrected_long_binding.consumed_contract_identity,
            )
            corrected_content_contract["correction_outputs"] =
                Dict{String, Any}(
                    "short_r1" =>
                        corrected_r1_binding.correction_output_identity,
                    "short_r2" =>
                        corrected_r2_binding.correction_output_identity,
                    "long_reads" =>
                        corrected_long_binding.correction_output_identity,
                )
            for (label, corrected) in (
                    ("short_r1", inputs.short_r1),
                    ("short_r2", inputs.short_r2),
            )
                _verify_multi_input_corrected_read_set_content_identity(
                    corrected_content_contract[label],
                    corrected,
                    label;
                    change_context = "before corrected paired-read validation",
                    identity_reader = corrected_content_identity_reader,
                )
            end
            corrected_pair_count = _validate_corrected_pair_preserved(
                consumed_short_r1,
                consumed_short_r2,
                inputs.short_r1,
                inputs.short_r2,
                paired_count,
            )
            for (label, corrected) in (
                    ("short_r1", inputs.short_r1),
                    ("short_r2", inputs.short_r2),
            )
                _verify_multi_input_corrected_read_set_content_identity(
                    corrected_content_contract[label],
                    corrected,
                    label;
                    change_context =
                        "during corrected paired-read semantic validation",
                    identity_reader = corrected_content_identity_reader,
                )
            end
            _verify_multi_input_corrected_read_set_content_identity(
                corrected_content_contract["long_reads"],
                inputs.long_reads,
                "long_reads";
                change_context = "before corrected long-read validation",
                identity_reader = corrected_content_identity_reader,
            )
            corrected_long_count = _validate_corrected_identifiers_preserved(
                consumed_long_reads,
                inputs.long_reads,
                "long_reads",
            )
            _verify_multi_input_corrected_read_set_content_identity(
                corrected_content_contract["long_reads"],
                inputs.long_reads,
                "long_reads";
                change_context = "during corrected long-read semantic validation",
                identity_reader = corrected_content_identity_reader,
            )
            corrected_long_count == long_count || error(
                "Corrected long-read count diverged from the validated input count.",
            )
            after_corrected_semantic_validation_hook(inputs)
            _verify_multi_input_corrected_content_contract(
                corrected_content_contract,
                inputs;
                change_context = "after corrected-read semantic validation",
                identity_reader = corrected_content_identity_reader,
            )
            _require_unchanged_workflow_path_identity(
                root.path,
                root.identity,
                "multi-input workflow root",
            )
            assembler_label = "$(workflow) assembler output"
            assembler_output_dir = _require_workflow_child_directory(
                joinpath(root.path, "assembler_$(workflow)"),
                root.path,
                assembler_label,
            )
            tool_result =
                Mycelia._with_allowed_output_root_ancestor_locks(
                    assembler_ancestor_locks,
                ) do
                    assembler_runner(inputs, assembler_output_dir)
                end
            prehook_child_integrity = hasproperty(
                tool_result,
                :child_integrity,
            ) ? deepcopy(tool_result.child_integrity) : nothing
            after_assembler_return_hook(tool_result)
            if prehook_child_integrity !== nothing
                tool_result = merge(
                    tool_result,
                    (; child_integrity = prehook_child_integrity),
                )
            end
            _require_unchanged_workflow_path_identity(
                root.path,
                root.identity,
                "multi-input workflow root",
            )
            _require_workflow_child_directory(
                assembler_output_dir,
                root.path,
                assembler_label;
                require_existing = true,
            )
            assembler_output_identity = _workflow_path_identity(
                assembler_output_dir,
                assembler_label,
            )
            corrected_paths = if root.ephemeral
                nothing
            else
                Dict(
                    "short_r1" => inputs.short_r1.path,
                    "short_r2" => inputs.short_r2.path,
                    "long_reads" => inputs.long_reads.path,
                )
            end
            polishers = if workflow == :autocycler_polished
                polypolish = config.polypolish_careful ?
                             "polypolish-careful" : "polypolish"
                [polypolish, "pypolca-careful"]
            else
                String[]
            end
            persistent_output_dir = root.ephemeral ? nothing : root.path
            correction_provenance = Dict{String, Any}(
                "short_r1" => inputs.short_r1.provenance,
                "short_r2" => inputs.short_r2.provenance,
                "long_reads" => inputs.long_reads.provenance,
            )
            wrapped_result = _wrap_multi_input_assembly(
                tool_result,
                workflow;
                input_counts = Dict(
                    "short_r1" => paired_count,
                    "short_r2" => paired_count,
                    "long_reads" => long_count,
                ),
                corrected_counts = Dict(
                    "short_r1" => corrected_pair_count,
                    "short_r2" => corrected_pair_count,
                    "long_reads" => corrected_long.count,
                ),
                corrected_paths = corrected_paths,
                short_read_tech = config.short_read_tech,
                long_read_tech = long_read_correction_technology,
                correction_options = config.correction_options,
                correction_provenance = correction_provenance,
                output_dir = persistent_output_dir,
                polishers = polishers,
                workflow_settings = _normalized_workflow_settings(config),
                input_technologies = _paired_input_technologies(config),
                retained_cleanup_files = retained_cleanup_files,
                retained_cleanup_roots = retained_cleanup_roots,
                retained_intermediates = retained_intermediates,
                source_content_contract,
                corrected_content_contract,
                assembler_output_dir,
            )
            _require_unchanged_workflow_path_identity(
                root.path,
                root.identity,
                "multi-input workflow root",
            )
            _require_workflow_child_directory(
                assembler_output_dir,
                root.path,
                assembler_label;
                require_existing = true,
            )
            _require_unchanged_workflow_path_identity(
                assembler_output_dir,
                assembler_output_identity,
                assembler_label,
            )
            tool_artifact_content = wrapped_result.assembly_stats[
                "tool_artifact_content"
            ]
            tool_artifact_content isa AbstractDict || error(
                "multi-input workflow did not persist immutable child " *
                "artifact hashes.",
            )
            _require_unchanged_multi_input_artifact_content(
                tool_artifact_content,
                assembler_output_dir,
            )
            _verify_multi_input_corrected_content_contract(
                corrected_content_contract,
                inputs;
                change_context = "during combined-input assembly and finalization",
                identity_reader = corrected_content_identity_reader,
            )
            return wrapped_result
        finally
            cleanup_steps = (
                () -> begin
                    _cleanup_multi_input_stages!(
                        cleanup_tokens;
                        pre_remove_hook = corrected_fastq_cleanup_hook,
                        retained_files = retained_cleanup_files,
                    )
                    return nothing
                end,
                () -> begin
                    root.ephemeral || return nothing
                    retained_root = try
                        _cleanup_multi_input_root!(
                            root.path;
                            expected_identity = root.identity,
                            pre_remove_hook = workflow_root_cleanup_hook,
                        )
                    catch cleanup_error
                        _workflow_path_entry_exists(root.path) &&
                            push!(retained_cleanup_roots, root.path)
                        rethrow()
                    end
                    retained_root && push!(retained_cleanup_roots, root.path)
                    return nothing
                end,
                () -> begin
                    # A failed per-file removal may still be recovered by
                    # recursive root cleanup; report only paths that exist
                    # after the full cleanup chain.
                    filter!(
                        _workflow_path_entry_exists,
                        retained_cleanup_files,
                    )
                    filter!(
                        _workflow_path_entry_exists,
                        retained_cleanup_roots,
                    )
                    filter!(
                        _workflow_path_entry_exists,
                        retained_intermediates,
                    )
                    unique!(retained_cleanup_files)
                    unique!(retained_cleanup_roots)
                    unique!(retained_intermediates)
                    return nothing
                end,
            )
            Mycelia._run_cleanup_steps!(
                cleanup_steps,
                "multi-input workflow cleanup",
            )
        end
    end

    if config.output_dir === nothing
        return run_reserved_workflow((; path = nothing, ephemeral = true))
    end
    reserved_root_plan === nothing && error(
        "Persistent output_dir preflight did not produce a root plan.",
    )
    lock_path = _multi_input_workflow_lock_path(
        String(reserved_root_plan.path),
    )
    _require_available_multi_input_workflow_domain(
        String(reserved_root_plan.path),
        lock_path,
    )
    return workflow_lock_runner(lock_path) do
        _require_exclusive_multi_input_workflow_domain(
            String(reserved_root_plan.path),
            lock_path,
        )
        validated_root_plan = _validate_workflow_root(
            String(reserved_root_plan.path),
        )
        validated_root_plan == reserved_root_plan || throw(ArgumentError(
            "Persistent output_dir changed physical identity after " *
            "reservation: planned $(reserved_root_plan.path), observed " *
            "$(validated_root_plan.path).",
        ))
        return run_reserved_workflow(reserved_root_plan, (lock_path,))
    end
end

"""
    assemble_hybrid((short_r1, short_r2), long_reads; config)

Correct paired-short R1/R2 and long reads independently with their own
sequencing-technology error profiles, validate mate preservation, and run the
combined-input workflow selected by the typed config. Each validated source and
each correction output is materialized once as a workflow-owned stable FASTQ;
correction and assembly consume only those lifecycle-retained snapshots while
provenance preserves both original-source and consumed-snapshot hashes.
"""
function assemble_hybrid(
        short_reads::Tuple{Any, Any},
        long_reads::Any;
        config::AbstractPairedShortLongAssemblyConfig = UnicyclerHybridConfig(),
)::AssemblyResult
    return assemble_hybrid(short_reads, long_reads, config)
end

function assemble_hybrid(
        short_reads::Tuple{Any, Any},
        long_reads::Any,
        config::UnicyclerHybridConfig,
)::AssemblyResult
    function assembler_runner(
            inputs::_CorrectedPairedShortLong,
            outdir::AbstractString,
    )::NamedTuple
        return _run_multi_input_assembler(
            Val(:unicycler),
            inputs,
            outdir,
            config,
        )
    end
    return _assemble_paired_short_long(
        short_reads,
        long_reads,
        config,
        :unicycler;
        assembler_runner,
    )
end

function assemble_hybrid(
        short_reads::Tuple{Any, Any},
        long_reads::Any,
        config::AutocyclerPolishConfig,
)::AssemblyResult
    function assembler_runner(
            inputs::_CorrectedPairedShortLong,
            outdir::AbstractString,
    )::NamedTuple
        return _run_multi_input_assembler(
            Val(:autocycler_polished),
            inputs,
            outdir,
            config,
        )
    end
    return _assemble_paired_short_long(
        short_reads,
        long_reads,
        config,
        :autocycler_polished;
        assembler_runner,
    )
end

"""
$(DocStringExtensions.TYPEDSIGNATURES)

Correct paired-short R1/R2 and long reads independently, then assemble all
three corrected FASTQs with Unicycler.

This convenience entry point is equivalent to `assemble_hybrid` with an
`UnicyclerHybridConfig`. Inputs may be FASTQ paths, collections of FASTQ paths,
or in-memory FASTQ records. Mate identifiers and counts are validated before
Unicycler runs. Corrections and Unicycler consume stable workflow-owned FASTQ
snapshots, while result provenance retains the original and consumed hashes.
`config.input_snapshot_byte_ceiling` bounds cumulative workflow copies. The
private child adapter revalidates and consumes the already-bound corrected
snapshots without making a second scratch copy.
Use `config.output_dir = nothing` for ephemeral artifacts or a
new, empty persistent directory to retain corrected FASTQs and tool outputs.
"""
function assemble_unicycler_hybrid(
        short_r1::Any,
        short_r2::Any,
        long_reads::Any;
        config::UnicyclerHybridConfig = UnicyclerHybridConfig(),
)::AssemblyResult
    return assemble_hybrid((short_r1, short_r2), long_reads, config)
end

"""
$(DocStringExtensions.TYPEDSIGNATURES)

Correct paired-short R1/R2 and long reads independently, build an Autocycler
long-read consensus, and polish it with Polypolish followed by careful Pypolca.

This convenience entry point is equivalent to `assemble_hybrid` with an
`AutocyclerPolishConfig`. `config.autocycler_read_type` selects the long-read
assembly and correction chemistry. Corrections, Autocycler, and both polishing
stages consume stable workflow-owned FASTQ snapshots with original and consumed
hashes retained in provenance. `config.input_snapshot_byte_ceiling` bounds the
workflow copies. The private child adapter revalidates and consumes the
already-bound corrected snapshots without making a second scratch copy. Use a
new, empty persistent `output_dir`
when retaining corrected FASTQs or polishing intermediates.
"""
function assemble_autocycler_polished(
        short_r1::Any,
        short_r2::Any,
        long_reads::Any;
        config::AutocyclerPolishConfig = AutocyclerPolishConfig(),
)::AssemblyResult
    return assemble_hybrid((short_r1, short_r2), long_reads, config)
end

"""
    _wrap_external_contigs(contigs_fasta, tool, config, stage1) -> AssemblyResult

Read an external assembler's primary-contigs FASTA and wrap it in an
`AssemblyResult`. An external contig-only assembly has NO Mycelia graph, so
`gfa_compatible` MUST be false (a GFA-compatible result requires a graph, enforced
by `validate_assembly_structure`). Corrector + layout provenance is stamped into
`assembly_stats`. Fails loud on a 0-contig assembly (parity with Stage-1's
0-corrected-reads guard) rather than returning a silently-empty result.
"""
function _wrap_external_contigs(contigs_fasta::AbstractString, tool::Symbol,
        config::AssemblyConfig, stage1)
    records = _read_external_fasta(contigs_fasta)
    # FASTX.sequence(String, r) already yields a String; FASTX.identifier returns a
    # StringView, so wrap it — AssemblyResult requires Vector{String} for both.
    contigs = [FASTX.sequence(String, r) for r in records]
    contig_names = [String(FASTX.identifier(r)) for r in records]
    if isempty(contigs)
        # Fail loud, matching _run_stage1_correction's 0-reads guard: an empty
        # external assembly must not flow downstream as a "successful" 0-contig
        # result. (megahit errors upstream on empty input; metaspades can write an
        # empty contigs.fasta, so guard here for tool-agnostic parity.)
        error("hybrid-OLC: external assembler :$(tool) produced 0 contigs from the " *
              "$(stage1.corrected_read_count) corrected reads (from $(contigs_fasta)); " *
              "refusing to return an empty assembly.")
    end
    stats = Dict{String, Any}(
        "method" => "HybridOLC",
        "corrector" => "iterative",
        "strategy" => String(config.strategy),
        "layout" => "olc",
        "olc_tool" => String(tool),
        "sequencing_tech" => String(config.sequencing_tech),
        "corrected_read_count" => stage1.corrected_read_count,
        "corrected_fastq" => stage1.corrected_fastq,
        "num_contigs" => length(contigs),
        "assembly_date" => string(Mycelia.Dates.now())
    )
    return AssemblyResult(contigs, contig_names;
        assembly_stats = stats, gfa_compatible = false)
end

# DISPOSITION (DEC-2026-08-09, rhizomorph-paper decisions/): NON-PRODUCTION and
# UNREACHABLE -- nothing calls this, and `AssemblyMethod`/`MultiK` is not
# dispatched on anywhere in src/. It is the stub half of the MultiK enum member;
# remove both together or neither.
#
# If multi-k is ever implemented, note it is NOT the retired
# `error_optimized_k_sequence` ladder by another name: that ladder's start is
# derived from a biased error estimate. A registered multi-k schedule would need
# its own decision record.
"""
Multi-k assembly (placeholder for future implementation).
"""
function _assemble_multi_k(observations, config)
    _log_info(config, "Using multi-k assembly strategy")

    # For now, fall back to single-k assembly
    # Future implementation would use multiple k-mer sizes and merge results
    @warn "Multi-k assembly not fully implemented, using single-k assembly"
    return _assemble_kmer_graph(observations, config)
end

"""
    _dedup_reverse_complements(contigs::Vector{String}) -> Vector{String}

Collapse contigs that are reverse complements of one another onto a single
canonical representative (the lexicographically-smaller of a sequence and its
reverse complement), preserving first-seen order.

A DoubleStrand assembly emits both orientations of each traversal, so the
contig set contains RC pairs. This is a lossless deduplication for downstream
consumers that treat a sequence and its reverse complement as equivalent: the
genome content is fully retained (every input contig maps to a canonical rep
that is either itself or its RC), while the redundant second orientation is
removed. Sequences that cannot be reverse-complemented as DNA (e.g. amino-acid
or general-string contigs) are passed through unchanged.
"""
function _dedup_reverse_complements(contigs::Vector{String})::Vector{String}
    canonical_reps = String[]
    seen = Set{String}()
    for contig in contigs
        canonical = _canonical_string(contig)
        if !(canonical in seen)
            push!(seen, canonical)
            push!(canonical_reps, canonical)
        end
    end
    return canonical_reps
end

"""
    _canonical_string(seq::AbstractString) -> String

Return `min(seq, reverse_complement(seq))` as an uppercase DNA string. If `seq`
is not valid DNA it is returned unchanged (no reverse complement is defined).
"""
function _canonical_string(seq::AbstractString)::String
    fwd = String(seq)
    rc = try
        String(BioSequences.reverse_complement(BioSequences.LongDNA{4}(fwd)))
    catch e
        # Only a genuine invalid-DNA conversion failure means "not DNA — pass the
        # sequence through unchanged". BioSequences.LongDNA{4} throws an
        # ErrorException on unencodable characters (verified). Let anything else
        # (InterruptException, OutOfMemoryError, MethodError, ...) propagate rather
        # than silently masking a real fault.
        e isa ErrorException || rethrow()
        return fwd
    end
    return min(fwd, rc)
end

"""
    _canonical_fastq_record(record::FASTX.FASTQ.Record) -> FASTX.FASTQ.Record

Return `record` re-oriented to its canonical strand: if the reverse complement of
the sequence is lexicographically smaller than the forward sequence, emit a new
record holding the reverse-complemented sequence with its per-base quality REVERSED
(Phred values are strand-invariant; only their order flips under reverse-complement),
otherwise return `record` unchanged. Sequences that are not valid DNA (no defined
reverse complement) are passed through unchanged. Used by the qualmer RC-dedup so a
contig's emitted orientation is a deterministic function of its content, not of the
graph-traversal order — keeping the corrector's reused-graph and from-scratch-rebuild
assemblies byte-identical under dedup.
"""
function _canonical_fastq_record(record::FASTX.FASTQ.Record)::FASTX.FASTQ.Record
    seq = String(FASTX.sequence(record))
    canonical = _canonical_string(seq)
    canonical == seq && return record
    id = String(FASTX.identifier(record))
    quality = reverse(collect(FASTX.quality_scores(record)))
    return FASTX.FASTQ.Record(id, canonical, quality)
end

"""
Generate contigs using probabilistic walks when Eulerian paths are not available.
"""
function _generate_contigs_probabilistic(graph, config)
    # dedup_revcomp: prefer STRUCTURAL reverse-complement dedup during traversal
    # over the post-hoc whole-contig string dedup applied later. The structural
    # form marks each walked vertex's RC partner visited, so the reverse strand is
    # never independently traversed. This removes RC twins with OFFSET fragment
    # breakpoints that the string-level _dedup_reverse_complements misses (the
    # empirically-observed case where contig-level dedup halves the count but
    # leaves QUAST duplication at ~2.0).
    contig_paths = Rhizomorph.find_contigs_next(
        graph; min_contig_length = 1, rc_aware = config.dedup_revcomp)
    contigs = String[]

    for contig in contig_paths
        if length(contig.sequence) > config.k
            push!(contigs, string(contig.sequence))
        end
    end

    return contigs
end

"""
Polish a single contig using Viterbi error correction.
"""
function _polish_contig_viterbi(contig, graph, observations)
    # Create observation sequence from contig
    contig_kmers = [contig[i:(i + 30)] for i in 1:(length(contig) - 30)]  # Assuming k=31

    # Use Viterbi decoding for error correction
    try
        path = Mycelia.viterbi_decode_next(graph, contig_kmers)
        return string(Rhizomorph.path_to_sequence(path, graph))
    catch e
        @warn "Viterbi polishing failed for contig" error=e
        return contig  # Return original if polishing fails
    end
end

"""
Convert contigs to FASTA records for graph construction.
"""
function _contigs_to_records(contigs)
    records = FASTX.FASTA.Record[]
    for (i, contig) in enumerate(contigs)
        push!(records, FASTX.FASTA.Record("contig_$i", contig))
    end
    return records
end

"""
Calculate N-statistic (N50, N90, etc.) for contig lengths.
"""
function _calculate_n_statistic(sorted_lengths, threshold)
    total_length = sum(sorted_lengths)
    target_length = total_length * threshold

    cumulative_length = 0
    for length in sorted_lengths
        cumulative_length += length
        if cumulative_length >= target_length
            return length
        end
    end

    return 0
end

"""
    _calculate_l_statistic(sorted_lengths, threshold)

Calculate L-statistic (number of contigs needed to reach a given percentage of total assembly length).
For example, L50 is the number of contigs needed to reach 50% of the total assembly length.

# Arguments
- `sorted_lengths`: Vector of contig lengths sorted in descending order
- `threshold`: Fraction of total length (e.g., 0.5 for L50, 0.9 for L90)

# Returns
- `Int`: Number of contigs needed to reach the threshold
"""
function _calculate_l_statistic(sorted_lengths, threshold)
    total_length = sum(sorted_lengths)
    target_length = total_length * threshold

    cumulative_length = 0
    contig_count = 0

    for length in sorted_lengths
        cumulative_length += length
        contig_count += 1
        if cumulative_length >= target_length
            return contig_count
        end
    end

    return length(sorted_lengths)  # Return total number of contigs if threshold not reached
end

"""
Validate assembly against reference sequence (placeholder).
"""
function _validate_against_reference(contigs, reference)
    # Placeholder for reference-based validation
    # Would implement alignment-based metrics, coverage analysis, etc.
    return Dict{String, Any}(
        "reference_provided" => true,
        "reference_length" => length(reference)
    )
end

"""
Simplify string graph by removing unnecessary complexity.
"""
function _simplify_string_graph(graph)
    # Basic graph simplification - remove low-weight edges, merge linear paths
    # This is a placeholder for more sophisticated graph simplification
    return graph
end

# ============================================================================
# Qualmer Graph Assembly Helper Functions
# ============================================================================

"""
Convert observations to FASTQ records for quality processing.
"""
function _prepare_fastq_observations(observations)
    fastq_records = FASTX.FASTQ.Record[]
    # Mirror `_write_reads_to_fastq`: any FASTA (quality-less) input that gets a
    # placeholder Q40 must be SURFACED once per call, never silently substituted.
    # A degenerate uniform-Q40 model makes the corrector's decisions
    # coverage-driven only, so a silent substitution masks that the quality model
    # is inert (review: silent Q40).
    placeholder_used = false

    for (i, obs) in enumerate(observations)
        # Handle different observation formats
        if obs isa FASTX.FASTQ.Record
            push!(fastq_records, obs)
        elseif obs isa FASTX.FASTA.Record
            # Convert FASTA to FASTQ with placeholder quality (Q40).
            seq = FASTX.FASTA.sequence(obs)
            qual = repeat('I', length(seq))  # Phred+33 'I' == Q40 placeholder
            record = FASTX.FASTQ.Record(FASTX.FASTA.identifier(obs), seq, qual)
            push!(fastq_records, record)
            placeholder_used = true
        elseif obs isa Tuple && length(obs) >= 1
            # Handle tuple format like (record, index) or (record, other_data)
            record = obs[1]
            if record isa FASTX.FASTQ.Record
                push!(fastq_records, record)
            elseif record isa FASTX.FASTA.Record
                # Convert FASTA to FASTQ with placeholder quality (Q40).
                seq = FASTX.FASTA.sequence(record)
                qual = repeat('I', length(seq))  # Phred+33 'I' == Q40 placeholder
                fastq_record = FASTX.FASTQ.Record(FASTX.FASTA.identifier(record), seq, qual)
                push!(fastq_records, fastq_record)
                placeholder_used = true
            else
                @warn "Unsupported record type in tuple: $(typeof(record))"
            end
        else
            @warn "Unsupported observation type: $(typeof(obs))"
        end
    end

    if placeholder_used
        @warn "corrector: observation input lacked per-base quality (FASTA / quality-less); " *
              "assigned placeholder Q40. The corrector's quality model is degenerate (uniform) " *
              "for these reads — its decisions become coverage-driven only."
    end

    return fastq_records
end

"""
Convert qualmer path to DNA sequence.
"""
function _qualmer_path_to_sequence(path, graph)
    if isempty(path)
        return ""
    end
    return string(Rhizomorph.path_to_sequence(path, graph))
end

"""
Enhanced qualmer path to FASTQ record conversion with quality propagation.
"""
function _qualmer_path_to_consensus_fastq(path, graph, contig_name::String)
    if isempty(path)
        return FASTX.FASTQ.Record("", "", UInt8[])
    end

    sequence = Rhizomorph.path_to_sequence(path, graph)

    # Per-vertex orientation for the emitted contig. On an undirected (canonical)
    # nucleotide graph, path_to_sequence reverse-complements reverse-oriented
    # k-mers; the per-base quality vector MUST follow the same orientation or the
    # quality string will be mis-registered against the (corrected) sequence. The
    # stored quality vector is aligned to the canonical label, so for a reverse-
    # oriented k-mer the emitted base at position j is label[k+1-j] complemented and
    # its quality is quality[k+1-j] (i.e. reverse the vector; the emitted LAST base
    # takes quality[1], not quality[end]). Directed (single/doublestrand) graphs and
    # non-nucleotide labels keep the plain forward orientation.
    T = eltype(path)
    orientation_aware = !Graphs.is_directed(graph) &&
                        Rhizomorph._label_has_reverse_complement(T) &&
                        Rhizomorph._sequence_type_from_kmer_type(T) <:
                        BioSequences.LongSequence
    forward_flags = orientation_aware ? Rhizomorph._resolve_path_orientations(path, graph) :
                    trues(length(path))

    quality_scores = UInt8[]

    for (idx, vertex) in enumerate(path)
        vertex_quality = _qualmer_vertex_quality_scores(graph[vertex])
        kmer_len = length(string(vertex))
        forward = forward_flags[idx]

        if idx == 1
            if length(vertex_quality) == kmer_len
                # Full first k-mer: reverse the quality vector when the k-mer is
                # emitted reverse-complemented so quality[j] tracks the emitted base.
                append!(quality_scores, forward ? vertex_quality : reverse(vertex_quality))
            else
                append!(quality_scores, fill(UInt8(2), kmer_len))
            end
        else
            # Only the last emitted base of this k-mer is appended. Forward: that is
            # label[end] -> quality[end]. Reverse: it is complement(label[1]) ->
            # quality[1].
            if isempty(vertex_quality)
                push!(quality_scores, UInt8(2))
            else
                push!(quality_scores, forward ? vertex_quality[end] : vertex_quality[1])
            end
        end
    end

    # Sequence and quality are both length (k + (n-1)) by construction, so this
    # guard is defensive and should not fire; it must never silently SHORTEN a
    # correctly-reconstructed contig, so surface a mismatch if one ever occurs.
    if length(quality_scores) != length(sequence)
        @warn "qualmer consensus: quality/sequence length mismatch " *
              "($(length(quality_scores)) vs $(length(sequence))) for $(contig_name); " *
              "clamping to the shorter length."
        min_len = min(length(quality_scores), length(sequence))
        quality_scores = quality_scores[1:min_len]
        sequence = sequence[1:min_len]
    end

    return FASTX.FASTQ.Record(contig_name, sequence, quality_scores)
end

"""
Generate FASTQ contigs from qualmer graph using probabilistic walks when no paths are found.
"""
function _generate_fastq_contigs_from_qualmer_graph(graph, config)
    contig_records = FASTX.FASTQ.Record[]
    vertices = collect(MetaGraphsNext.labels(graph))

    if isempty(vertices)
        return contig_records
    end

    # Track visited vertices to avoid duplicates
    visited = Set()

    # Start walks from high-confidence vertices.
    #
    # Under `:evidence` this is the historical count >= 1 filter.
    #
    # Under `:quality` the floor is on the JOINT Phred scale (0-255), so the score must
    # be read the same way `_prune_qualmer_graph_by_quality` reads it — via
    # `_qualmer_joint_confidence`, NOT via `_qualmer_vertex_score(_, :quality)`. That
    # helper falls back to an evidence COUNT when quality is missing, and comparing a
    # count against a joint-Phred floor is the category error the prune helper documents
    # itself as avoiding: a quality-less vertex with count 5 would be dropped for
    # "scoring below 60", and one with count 100 admitted as though it were joint Q100.
    # This call site committed that error until PR #453 review caught it.
    #
    # Absent quality means NO OPINION, so such vertices are KEPT — the same policy the
    # prune step applies. The two steps must agree: the prune deliberately preserves
    # quality-less vertices, so a start filter that excluded them would do nothing but
    # discard exactly what the prune chose to keep.
    weighting = config.traversal_weighting
    start_vertices = if weighting == :quality
        filter(vertices) do v
            confidence = _qualmer_joint_confidence(graph[v])
            confidence === nothing || confidence >= config.traversal_min_quality
        end
    else
        filter(v -> _qualmer_vertex_score(graph[v]) >= 1.0, vertices)
    end

    # If no high-confidence vertices, use all vertices
    if isempty(start_vertices)
        start_vertices = vertices
    end

    contig_id = 1
    for start_vertex in start_vertices
        if start_vertex in visited
            continue
        end

        # Perform the walk from this vertex. NOTE: the name has always said
        # "quality-weighted", but under the `:evidence` default the walk scores purely on
        # evidence counts; `weighting` is what actually makes it quality-driven.
        path = _quality_weighted_walk(
            graph, start_vertex, config.k * 10; weighting = weighting)  # Reasonable max length

        if length(path) > 1  # Need at least 2 vertices to form a meaningful contig
            # Mark all vertices in path as visited
            union!(visited, path)

            # Convert path to FASTQ record
            contig_name = "qualmer_probabilistic_contig_$(contig_id)"
            fastq_record = _qualmer_path_to_consensus_fastq(path, graph, contig_name)

            # Only keep contigs longer than k
            if length(FASTX.sequence(fastq_record)) > config.k
                push!(contig_records, fastq_record)
                contig_id += 1
            end
        end
    end

    return contig_records
end

"""
Perform quality-weighted walk through qualmer graph.
"""
function _quality_weighted_walk(graph, start_vertex, max_length::Int = 1000;
        weighting::Symbol = :evidence)
    path = [start_vertex]
    current = start_vertex
    visited = Set([current])

    while length(path) < max_length
        # Get outgoing neighbors
        neighbors = collect(MetaGraphsNext.outneighbor_labels(graph, current))

        # Filter out visited vertices
        unvisited = filter(n -> !(n in visited), neighbors)

        if isempty(unvisited)
            break
        end

        # Choose next vertex based on evidence scores
        best_neighbor = nothing
        best_score = -1.0

        for neighbor in unvisited
            # Calculate score based on vertex evidence and edge evidence
            vertex_quality = _qualmer_vertex_score(graph[neighbor], weighting)

            # Check if edge exists and get its quality weight
            edge_quality = 1.0
            if haskey(graph, current, neighbor)
                edge_data = graph[current, neighbor]
                edge_quality = _qualmer_edge_score(edge_data, weighting)
            end

            # Combined score (vertex quality * edge quality)
            score = vertex_quality * edge_quality

            if score > best_score
                best_score = score
                best_neighbor = neighbor
            end
        end

        if best_neighbor === nothing
            break
        end

        push!(path, best_neighbor)
        push!(visited, best_neighbor)
        current = best_neighbor
    end

    return path
end

"""
Generate contigs from qualmer graph using probabilistic walks.
"""
function _generate_contigs_from_qualmer_graph(graph, config)
    contigs = String[]
    vertices = collect(MetaGraphsNext.labels(graph))

    # Start probabilistic walks from high-quality vertices
    for start_vertex in vertices
        vertex_data = graph[start_vertex]

        # Only start from high-quality k-mers
        if _qualmer_vertex_score(vertex_data) > 0.0
            # Simple random walk (placeholder for more sophisticated algorithm)
            path = [start_vertex]
            current = start_vertex

            for _ in 1:100  # Max walk length
                # Find outgoing edges
                outgoing = []
                for edge in MetaGraphsNext.edge_labels(graph)
                    src, dst = edge
                    if src == current && !(dst in path)  # Avoid cycles
                        push!(outgoing, dst)
                    end
                end

                if isempty(outgoing)
                    break
                end

                # Choose randomly weighted by quality
                current = rand(outgoing)
                push!(path, current)
            end

            if length(path) > 1
                sequence = _qualmer_path_to_sequence(path, graph)
                if length(sequence) > config.k
                    push!(contigs, sequence)
                end
            end
        end
    end

    return contigs
end

# ============================================================================
# Additional Assembly Methods for 6-Graph Hierarchy
# ============================================================================

"""
N-gram graph assembly implementation (fixed-length unicode character analysis).
"""
function _assemble_ngram_graph(observations, config)
    _log_info(config, "Using N-gram graph assembly strategy (fixed-length unicode analysis)")

    strings = [String(FASTX.FASTA.sequence(obs)) for obs in observations]
    graph = Rhizomorph.build_ngram_graph(strings, config.k)

    if config.bubble_resolution
        _simplify_ngram_graph(graph)
    end

    paths = Rhizomorph.find_eulerian_paths_next(graph)
    contigs = String[]
    for path in paths
        if length(path) > 1
            push!(contigs, string(Rhizomorph.path_to_sequence(path, graph)))
        end
    end

    if isempty(contigs)
        contig_paths = Rhizomorph.find_contigs_next(graph; min_contig_length = 1)
        contigs = [string(contig.sequence) for contig in contig_paths]
    end

    contig_names = ["ngram_contig_$i" for i in 1:length(contigs)]

    stats = Dict{String, Any}(
        "method" => "NgramGraph",
        "graph_type" => "fixed_length",
        "vertex_type" => "unicode_character_vectors",
        "k" => config.k,
        "num_input_sequences" => length(observations),
        "assembly_date" => string(Mycelia.Dates.now())
    )

    return AssemblyResult(contigs, contig_names; graph = graph, assembly_stats = stats)
end

"""
Token graph assembly implementation (variable-length SentencePiece/word-token
analysis).

Assembles pre-tokenized sequences (e.g. SentencePiece pieces or whitespace
tokens) into contigs. It builds a token graph over the String token labels,
finds an Eulerian path when one exists (or, when it does not, the maximal linear
contigs), and reconstructs each contig by joining that path's token labels with
`token_separator`.

Modeled on `_assemble_ngram_graph`, with one deliberate difference: token
vertices are whole opaque strings, not fixed-length character windows, so the
character-overlap reconstruction used by `path_to_sequence` /
`generate_contig_sequence` (append only the last char of each subsequent vertex)
is wrong here. Instead the ordered token labels are joined directly. Tokens are
SingleStrand only — reverse complement is undefined for general string tokens —
so no reverse-complement handling is performed.
"""
function _assemble_token_graph(
        token_sequences::Vector{Vector{String}}, config;
        token_separator::AbstractString = " "
)
    _log_info(config, "Using token graph assembly strategy (variable-length token analysis)")

    graph = Rhizomorph.build_token_graph(token_sequences)

    # Fast path: a single Eulerian traversal covering every edge, if one exists.
    paths = Rhizomorph.find_eulerian_paths_next(graph)
    contigs = String[]
    for path in paths
        if length(path) > 1
            push!(contigs, join(path, token_separator))
        end
    end

    # Fallback: emit maximal linear contigs (token label paths). `min_contig_length`
    # is measured against find_contigs_next's character-overlap string, so use 1
    # to keep short token contigs (single-token paths included).
    if isempty(contigs)
        contig_paths = Rhizomorph.find_contigs_next(graph; min_contig_length = 1)
        for contig in contig_paths
            if !isempty(contig.vertices)
                push!(contigs, join(contig.vertices, token_separator))
            end
        end
    end

    contig_names = ["token_contig_$i" for i in 1:length(contigs)]

    stats = Dict{String, Any}(
        "method" => "TokenGraph",
        "graph_type" => "variable_length",
        "vertex_type" => "string_tokens",
        "token_separator" => String(token_separator),
        "graph_mode" => string(config.graph_mode),
        "num_vertices" => length(MetaGraphsNext.labels(graph)),
        "num_edges" => length(MetaGraphsNext.edge_labels(graph)),
        "num_input_sequences" => length(token_sequences),
        "assembly_date" => string(Mycelia.Dates.now())
    )

    return AssemblyResult(contigs, contig_names; graph = graph, assembly_stats = stats)
end

"""
BioSequence graph assembly implementation (variable-length simplified from k-mer graphs).
"""
function _assemble_biosequence_graph(observations, config)
    _log_info(config, "Using BioSequence graph assembly strategy (variable-length simplified from k-mer)")

    min_overlap = isnothing(config.min_overlap) ? 1 : config.min_overlap
    biosequence_graph = Rhizomorph.build_fasta_graph(observations; min_overlap = min_overlap)

    # Extract sequences from graph vertices
    contigs = String[]
    contig_names = String[]

    for (i, vertex_label) in enumerate(MetaGraphsNext.labels(biosequence_graph))
        sequence = string(vertex_label)
        push!(contigs, sequence)
        push!(contig_names, "biosequence_contig_$i")
    end

    # Assembly statistics
    stats = Dict{String, Any}(
        "method" => "BioSequenceGraph",
        "graph_type" => "variable_length",
        "vertex_type" => "biosequences",
        "min_overlap" => min_overlap,
        "graph_mode" => string(config.graph_mode),
        "num_vertices" => length(MetaGraphsNext.labels(biosequence_graph)),
        "num_edges" => length(MetaGraphsNext.edge_labels(biosequence_graph)),
        "num_input_sequences" => length(observations),
        "assembly_date" => string(Mycelia.Dates.now())
    )

    return AssemblyResult(contigs, contig_names; graph = biosequence_graph, assembly_stats = stats)
end

"""
Quality-aware BioSequence graph assembly implementation (variable-length simplified from qualmer graphs).
"""
function _assemble_quality_biosequence_graph(observations, config)
    _log_info(config,
        "Using quality-aware BioSequence graph assembly strategy (variable-length simplified from qualmer)")

    # Convert observations to FASTQ records for quality processing
    fastq_records = _prepare_fastq_observations(observations)

    min_overlap = isnothing(config.min_overlap) ? 1 : config.min_overlap
    quality_biosequence_graph = Rhizomorph.build_fastq_graph(fastq_records; min_overlap = min_overlap)

    # Extract sequences from graph vertices
    contigs = String[]
    contig_names = String[]

    for (i, vertex_label) in enumerate(MetaGraphsNext.labels(quality_biosequence_graph))
        sequence = string(vertex_label)
        push!(contigs, sequence)
        push!(contig_names, "quality_biosequence_contig_$i")
    end

    # Assembly statistics
    stats = Dict{String, Any}(
        "method" => "QualityBioSequenceGraph",
        "graph_type" => "variable_length",
        "vertex_type" => "quality_aware_biosequences",
        "min_overlap" => min_overlap,
        "graph_mode" => string(config.graph_mode),
        "num_vertices" => length(MetaGraphsNext.labels(quality_biosequence_graph)),
        "num_edges" => length(MetaGraphsNext.edge_labels(quality_biosequence_graph)),
        "num_input_sequences" => length(observations),
        "assembly_date" => string(Mycelia.Dates.now())
    )

    return AssemblyResult(contigs, contig_names; graph = quality_biosequence_graph, assembly_stats = stats)
end

"""
Simplify N-gram graph by removing unnecessary complexity.
"""
function _simplify_ngram_graph(graph)
    # Basic graph simplification - remove low-weight edges, merge linear paths
    # This is a placeholder for more sophisticated graph simplification
    return graph
end

"""
Convert N-gram graph to variable-length string graph.
"""
function _simplify_ngram_to_string_graph(ngram_graph)
    # Placeholder for N-gram to string graph conversion
    # This would implement path collapsing and simplification
    return ngram_graph
end
