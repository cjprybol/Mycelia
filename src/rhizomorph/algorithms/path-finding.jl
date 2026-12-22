# Path Finding and Sequence Reconstruction Algorithms
#
# This file contains algorithms for finding paths through assembly graphs
# and reconstructing sequences from those paths.
#
# Key algorithms:
# - Eulerian path finding (Hierholzer's algorithm)
# - Sequence reconstruction from paths
# - Type-stable path traversal
# - K-shortest paths (Yen's algorithm)
#
# Based on legacy sequence-graph utilities now ported to Rhizomorph

# ============================================================================
# Path Data Structures
# ============================================================================

"""
    WalkStep{T}

Represents a single step in a graph walk.

# Fields
- `vertex_label::T`: Vertex visited at this step
- `strand::StrandOrientation`: Strand orientation used for traversal
- `probability::Float64`: Transition probability for this step
- `cumulative_probability::Float64`: Product of step probabilities up to this step

# Example
```julia
step = Mycelia.Rhizomorph.WalkStep("AAA", Mycelia.Rhizomorph.Forward, 0.5, 0.5)
```
"""
struct WalkStep{T}
    vertex_label::T
    strand::StrandOrientation
    probability::Float64
    cumulative_probability::Float64
end

"""
    GraphPath{T}

Represents a complete walk through a Rhizomorph graph.

# Fields
- `steps::Vector{WalkStep{T}}`: Ordered walk steps
- `total_probability::Float64`: Cumulative probability of the full walk

# Notes
`GraphPath` stores traversal metadata only. Use
`Mycelia.Rhizomorph.path_to_sequence` to reconstruct the assembled sequence.

# Example
```julia
steps = [Mycelia.Rhizomorph.WalkStep("AAA", Mycelia.Rhizomorph.Forward, 1.0, 1.0)]
path = Mycelia.Rhizomorph.GraphPath(steps)
```
"""
struct GraphPath{T}
    steps::Vector{WalkStep{T}}
    total_probability::Float64

    function GraphPath{T}(steps::Vector{WalkStep{T}}) where {T}
        total_prob = isempty(steps) ? 0.0 : last(steps).cumulative_probability
        new{T}(steps, total_prob)
    end
end

"""
    GraphPath(steps::Vector{WalkStep{T}}) where T

Construct a `GraphPath` and infer the vertex label type from `steps`.

# Arguments
- `steps::Vector{WalkStep{T}}`: Ordered traversal steps

# Returns
- `GraphPath{T}`: Path with `total_probability` derived from the final step

# Example
```julia
steps = [Mycelia.Rhizomorph.WalkStep("AAA", Mycelia.Rhizomorph.Forward, 1.0, 1.0)]
path = Mycelia.Rhizomorph.GraphPath(steps)
```
"""
function GraphPath(steps::Vector{WalkStep{T}}) where {T}
    return GraphPath{T}(steps)
end

"""
    ViterbiDecodingResult

Result bundle returned by Viterbi-style graph decoders.

# Fields
- `path::Union{Nothing, GraphPath}`: Best decoded path, or `nothing` if no
  requested target is reachable within the decoding horizon
- `score::Float64`: Log-probability score of the decoded path
- `diagnostics::Dict{Symbol, Any}`: Algorithm metadata for benchmarks and debugging

# Notes
Scores are in log-probability space. The returned `GraphPath.total_probability`
is the corresponding probability product. Diagnostics include algorithm identity,
target status, beam parameters, completed step count, generated/expanded/pruned
state counts, retained frontier size, and scoring metadata.

# Example
```julia
result = Mycelia.Rhizomorph.viterbi_decode_next(weighted, source, 100)
path = result.path
```
"""
struct ViterbiDecodingResult
    path::Union{Nothing, GraphPath}
    score::Float64
    diagnostics::Dict{Symbol, Any}
end

"""
    LocalPathEnumerationProvenance{T}

Records how a local path enumeration was bounded and whether it was truncated.

# Fields
- `entry_vertex::T`: Local region entry vertex
- `exit_vertex::T`: Local region exit vertex
- `method::Symbol`: Enumeration method used
- `max_paths::Int`: Maximum alternatives requested
- `max_depth::Int`: Maximum edge depth explored per path
- `max_expansions::Int`: Maximum partial-path expansions allowed
- `expansions::Int`: Number of partial paths expanded
- `truncated::Bool`: Whether a guard stopped enumeration before exhaustion
- `reason::Symbol`: Completion reason (`:complete`, `:max_paths`,
  `:max_depth`, or `:max_expansions`)

# Example
```julia
result = Mycelia.Rhizomorph.enumerate_local_paths(weighted, source, target)
result.provenance.truncated
```
"""
struct LocalPathEnumerationProvenance{T}
    entry_vertex::T
    exit_vertex::T
    method::Symbol
    max_paths::Int
    max_depth::Int
    max_expansions::Int
    expansions::Int
    truncated::Bool
    reason::Symbol
end

"""
    RankedPathAlternative{T}

A ranked local path alternative with score and provenance metadata.

# Fields
- `rank::Int`: One-based rank after deterministic sorting
- `path::GraphPath{T}`: Enumerated graph path
- `score::Float64`: Path score; currently the path total probability
- `provenance::LocalPathEnumerationProvenance{T}`: Shared enumeration metadata

# Example
```julia
alternative = first(Mycelia.Rhizomorph.enumerate_local_paths(weighted, "A", "D").alternatives)
alternative.score == alternative.path.total_probability
```
"""
struct RankedPathAlternative{T}
    rank::Int
    path::GraphPath{T}
    score::Float64
    provenance::LocalPathEnumerationProvenance{T}
end

"""
    LocalPathEnumerationResult{T}

Result container for bounded local path enumeration.

# Fields
- `alternatives::Vector{RankedPathAlternative{T}}`: Ranked alternatives
- `provenance::LocalPathEnumerationProvenance{T}`: Search bounds and status

# Example
```julia
result = Mycelia.Rhizomorph.enumerate_local_paths(weighted, source, target; max_paths=5)
paths = [alternative.path for alternative in result.alternatives]
```
"""
struct LocalPathEnumerationResult{T}
    alternatives::Vector{RankedPathAlternative{T}}
    provenance::LocalPathEnumerationProvenance{T}
end

"""
    UNRECORDED_LABEL_OVERLAP

Value of `StrandWeightedEdgeData.label_overlap` for an edge with no recorded
overlap. Sequence reconstruction then treats the destination vertex as sharing
all but its last symbol with the source, which is what fixed-length k-mer and
n-gram graphs imply.
"""
const UNRECORDED_LABEL_OVERLAP = -1

"""
    StrandWeightedEdgeData

Edge payload for probabilistic path algorithms with explicit strand tracking.

# Fields
- `weight::Float64`: Edge transition weight
- `src_strand::StrandOrientation`: Strand at the source vertex
- `dst_strand::StrandOrientation`: Strand at the destination vertex
- `label_overlap::Int`: Number of leading symbols of the destination label that
  the source label already spells, or `UNRECORDED_LABEL_OVERLAP`. Token graphs
  record 0, n-gram graphs `n - 1`, and overlap graphs the overlap found between
  the two sequences. `path_to_sequence` appends only what follows the overlap.

The three-argument constructor leaves `label_overlap` unrecorded.

# Example
```julia
edge = Mycelia.Rhizomorph.StrandWeightedEdgeData(
    3.0,
    Mycelia.Rhizomorph.Forward,
    Mycelia.Rhizomorph.Forward,
)
```
"""
struct StrandWeightedEdgeData
    weight::Float64
    src_strand::StrandOrientation
    dst_strand::StrandOrientation
    label_overlap::Int
end

function StrandWeightedEdgeData(weight, src_strand, dst_strand)
    return StrandWeightedEdgeData(
        weight, src_strand, dst_strand, UNRECORDED_LABEL_OVERLAP)
end

"""
    edge_data_weight(edge_data)

Extract the numeric weight used for path scoring and random-walk sampling.

# Arguments
- `edge_data`: Rhizomorph edge payload or `StrandWeightedEdgeData`

# Returns
- `Float64`: Edge weight for traversal algorithms

# Example
```julia
edge = Mycelia.Rhizomorph.StrandWeightedEdgeData(
    2.5,
    Mycelia.Rhizomorph.Forward,
    Mycelia.Rhizomorph.Forward,
)
weight = Mycelia.Rhizomorph.edge_data_weight(edge)
```
"""
function edge_data_weight(edge_data::StrandWeightedEdgeData)
    return edge_data.weight
end

function edge_data_weight(edge_data)
    return compute_edge_weight(edge_data)
end

"""
    edge_quality_weight(edge_data)

Compute an edge weight from quality evidence when available.
Falls back to evidence counts for non-quality edges.

# Arguments
- `edge_data`: Rhizomorph edge payload with quality or evidence annotations

# Returns
- `Float64`: Quality-derived edge weight, or evidence count fallback

# Example
```julia
weight = Mycelia.Rhizomorph.edge_quality_weight(edge_data)
```
"""
function edge_quality_weight(edge_data)
    # TYPE-CHECK-AUDIT: super-union guard — must cover all reduced edge types
    if edge_data isa AllReducedEdgeData
        return Float64(count_evidence(edge_data))
    end
    entries = collect_evidence_entries(edge_data.evidence)
    if isempty(entries)
        return 0.0
    end

    total = 0.0
    quality_found = false

    for entry in entries
        if entry isa EdgeQualityEvidenceEntry
            quality_found = true
            combined = vcat(
                decode_quality_scores(entry.from_quality),
                decode_quality_scores(entry.to_quality)
            )
            if !isempty(combined)
                total += Statistics.mean(combined)
            end
        end
    end

    if quality_found && total > 0
        return total
    end

    return Float64(count_evidence(edge_data))
end

# Overlap recorded on an edge payload, or UNRECORDED_LABEL_OVERLAP when the
# payload type does not carry one.
function _recorded_edge_overlap(edge_data)::Int
    edge_data isa StrandWeightedEdgeData && return edge_data.label_overlap
    hasproperty(edge_data, :overlap_length) && return Int(edge_data.overlap_length)
    return UNRECORDED_LABEL_OVERLAP
end

_graph_label_type(::MetaGraphsNext.MetaGraph{<:Any, <:Any, L}) where {L} = L

# True when `dst` starts with everything in `src` after its first character.
# Both strings must have at least two characters.
function _repeats_all_but_first_character(src::AbstractString, dst::AbstractString)::Bool
    src_tail = SubString(src, nextind(src, firstindex(src)))
    dst_head = SubString(dst, firstindex(dst), prevind(dst, lastindex(dst)))
    return src_tail == dst_head
end

"""
    inferred_ngram_overlap(graph) -> Union{Nothing, Int}

Detect a string graph that is an n-gram graph in everything but the overlap its
edges record.

Returns `n - 1` when all of these hold, and `nothing` otherwise:

- the graph is directed and its vertex labels are strings of one length `n >= 2`
- every edge records an overlap of 0
- on every edge, the destination repeats the last `n - 1` characters of the source

`build_token_graph` records an overlap of 0 unless it is given one, so an n-gram
graph built through it without the `overlap` keyword fits this description.
`weighted_graph_from_rhizomorph` and `path_to_sequence` use the inferred value
for such a graph, so its paths still spell overlapping text rather than
concatenated n-grams. A token graph whose vertices merely share a length does
not fit unless every one of its edges also overlaps.

Weighted graphs return `nothing`: their overlaps were resolved when they were
built. The check stops at the first vertex or edge that rules the pattern out;
only a graph that fits it is scanned in full.

# Example
```julia
grams = ["the", "he ", "e c", " ca", "cat"]
graph = Mycelia.Rhizomorph.build_token_graph([grams])
Mycelia.Rhizomorph.inferred_ngram_overlap(graph)  # 2
```
"""
function inferred_ngram_overlap(graph::MetaGraphsNext.MetaGraph)::Union{Nothing, Int}
    _graph_label_type(graph) <: AbstractString || return nothing
    Graphs.is_directed(graph.graph) || return nothing

    first_edge = iterate(MetaGraphsNext.edge_labels(graph))
    first_edge === nothing && return nothing
    first_src, first_dst = first_edge[1]
    first_edge_data = graph[first_src, first_dst]
    first_edge_data isa StrandWeightedEdgeData && return nothing
    _recorded_edge_overlap(first_edge_data) == 0 || return nothing

    n = length(first_src)
    n >= 2 || return nothing
    for label in MetaGraphsNext.labels(graph)
        length(label) == n || return nothing
    end

    for (src, dst) in MetaGraphsNext.edge_labels(graph)
        _recorded_edge_overlap(graph[src, dst]) == 0 || return nothing
        _repeats_all_but_first_character(src, dst) || return nothing
    end

    return n - 1
end

# Overlap to use when appending `dst` after `src` during reconstruction.
# K-mer labels always imply k - 1 (reduced k-mer edges record 0 for a different
# reason), so their overlap is reported as unrecorded and handled by the caller.
function _edge_label_overlap(
        graph::MetaGraphsNext.MetaGraph, src, dst, inferred_overlap::Union{Nothing, Int})::Int
    src isa Kmers.Kmer && return UNRECORDED_LABEL_OVERLAP
    inferred_overlap === nothing || return inferred_overlap
    haskey(graph, src, dst) || return UNRECORDED_LABEL_OVERLAP
    return _recorded_edge_overlap(graph[src, dst])
end

# The part of `sequence` to append after a predecessor that already spells its
# first `overlap` symbols. An unrecorded overlap means all but the last symbol.
function _sequence_after_label_overlap(sequence, overlap::Int)
    isempty(sequence) && return sequence
    overlap == UNRECORDED_LABEL_OVERLAP && return sequence[end:end]
    return _suffix_after_overlap(sequence, overlap)
end

"""
    weighted_graph_from_rhizomorph(source_graph; default_weight=1e-10, edge_weight=count_evidence)

Convert a Rhizomorph evidence graph into a weighted graph suitable for
probabilistic path algorithms. Edge weights are derived from evidence counts
by default. Each weighted edge carries one strand: `Forward` when any evidence
entry is `Forward`, otherwise the evidence strand (see
`preferred_evidence_strand`). Reduced (lightweight/ultralight) edges, which
carry no strand, are labelled `Forward`. Undirected graphs are expanded into
bidirectional edges.

Each weighted edge also carries the overlap its source edge records, so that
`path_to_sequence` can rebuild text from token graphs (overlap 0), n-gram graphs
(overlap `n - 1`) and overlap graphs alike. K-mer edges leave it unrecorded,
since their labels always overlap by `k - 1`. A string graph that
`inferred_ngram_overlap` recognizes as an n-gram graph recorded with overlap 0
is given `n - 1`, with a warning.

# Arguments
- `source_graph::MetaGraphsNext.MetaGraph`: Evidence-backed graph to convert
- `default_weight::Float64=1e-10`: Fallback weight for zero-support edges
- `edge_weight::Function=count_evidence`: Callback used to score each edge

# Returns
- `MetaGraphsNext.MetaGraph`: Directed graph with `StrandWeightedEdgeData` edges

# Example
```julia
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw_graph)
```
"""
function weighted_graph_from_rhizomorph(
        source_graph::MetaGraphsNext.MetaGraph;
        default_weight::Float64 = 1e-10,
        edge_weight::Function = count_evidence
)
    labels = collect(MetaGraphsNext.labels(source_graph))
    label_type = isempty(labels) ? String : typeof(first(labels))

    weighted = MetaGraphsNext.MetaGraph(
        MetaGraphsNext.DiGraph(),
        label_type = label_type,
        vertex_data_type = Any,
        edge_data_type = StrandWeightedEdgeData,
        weight_function = edge_data_weight,
        default_weight = 0.0
    )

    for label in labels
        weighted[label] = nothing
    end

    is_directed = Graphs.is_directed(source_graph.graph)

    inferred_overlap = inferred_ngram_overlap(source_graph)
    if inferred_overlap !== nothing
        @warn "weighted_graph_from_rhizomorph: every edge records an overlap of 0, " *
              "but every vertex is a $(inferred_overlap + 1)-character string that " *
              "repeats the last $(inferred_overlap) characters of its predecessor. " *
              "Treating the graph as an n-gram graph with overlap " *
              "$(inferred_overlap). Build it with build_ngram_graph, or pass " *
              "overlap = $(inferred_overlap) to build_token_graph, to record this."
    end

    for (src, dst) in MetaGraphsNext.edge_labels(source_graph)
        edge_data = source_graph[src, dst]
        weight_value = Float64(edge_weight(edge_data))
        weight = weight_value > 0 ? weight_value : default_weight
        strand = if edge_data isa AllReducedEdgeData  # TYPE-CHECK-AUDIT: super-union guard
            Forward  # Reduced types don't track strand
        else
            # Not first_evidence_strand: on an edge with evidence on both
            # strands that picks by Dict order, and a mixed labelling breaks the
            # single-strand walk the decoders follow (td-tg05).
            preferred_evidence_strand(edge_data.evidence; default = Forward)
        end
        label_overlap = _edge_label_overlap(source_graph, src, dst, inferred_overlap)
        weighted[src, dst] = StrandWeightedEdgeData(
            weight, strand, strand, label_overlap)
        if !is_directed
            weighted[dst, src] = StrandWeightedEdgeData(
                weight, strand, strand, label_overlap)
        end
    end

    return weighted
end

"""
    probabilistic_walk_next(graph::MetaGraphsNext.MetaGraph, start_vertex, max_steps; seed=nothing)

Generate a weighted random walk from `start_vertex`.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted Rhizomorph graph
- `start_vertex`: Vertex label to start from
- `max_steps::Int`: Maximum number of edge traversals
- `seed::Union{Nothing, Int}=nothing`: Optional RNG seed for reproducibility

# Returns
- `GraphPath`: Walk annotated with per-step and cumulative probabilities

# Example
```julia
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw_graph)
path = Mycelia.Rhizomorph.probabilistic_walk_next(weighted, first(MetaGraphsNext.labels(weighted)), 25)
```
"""
function probabilistic_walk_next(
        graph::MetaGraphsNext.MetaGraph,
        start_vertex::T,
        max_steps::Int;
        seed::Union{Nothing, Int} = nothing
) where {T}
    if seed !== nothing
        Mycelia.Random.seed!(seed)
    end

    if !(start_vertex in MetaGraphsNext.labels(graph))
        throw(ArgumentError("Start vertex $start_vertex not found in graph"))
    end

    steps = WalkStep{T}[]
    current_vertex = start_vertex
    current_strand = Forward
    cumulative_prob = 1.0

    push!(steps, WalkStep(current_vertex, current_strand, 1.0, cumulative_prob))

    for _ in 1:max_steps
        valid_transitions = _get_valid_transitions(graph, current_vertex, current_strand)

        if isempty(valid_transitions)
            break
        end

        transition_probs = _calculate_transition_probabilities(valid_transitions)
        idx = _sample_transition_index(valid_transitions, transition_probs)
        next_transition = valid_transitions[idx]

        # Record the NORMALIZED transition probability, not the raw edge weight, so
        # cumulative_prob / GraphPath.total_probability stays a valid path probability.
        step_prob = transition_probs[idx]
        cumulative_prob *= step_prob

        current_vertex = next_transition[:target_vertex]
        current_strand = next_transition[:target_strand]

        push!(steps, WalkStep(current_vertex, current_strand, step_prob, cumulative_prob))
    end

    return GraphPath(steps)
end

"""
    maximum_weight_walk_next(graph::MetaGraphsNext.MetaGraph, start_vertex, max_steps; weight_function=edge_data_weight)

Generate a greedy walk that chooses the highest-weight outgoing transition at
each step.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted Rhizomorph graph
- `start_vertex`: Vertex label to start from
- `max_steps::Int`: Maximum number of edge traversals
- `weight_function::Function=edge_data_weight`: Scoring callback for transitions

# Returns
- `GraphPath`: Greedy walk through the graph

# Example
```julia
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw_graph)
path = Mycelia.Rhizomorph.maximum_weight_walk_next(weighted, first(MetaGraphsNext.labels(weighted)), 25)
```
"""
function maximum_weight_walk_next(
        graph::MetaGraphsNext.MetaGraph,
        start_vertex::T,
        max_steps::Int;
        weight_function::Function = edge_data_weight
) where {T}
    if !(start_vertex in MetaGraphsNext.labels(graph))
        throw(ArgumentError("Start vertex $start_vertex not found in graph"))
    end

    steps = WalkStep{T}[]
    current_vertex = start_vertex
    current_strand = Forward
    cumulative_prob = 1.0

    push!(steps, WalkStep(current_vertex, current_strand, 1.0, cumulative_prob))

    for _ in 1:max_steps
        valid_transitions = _get_valid_transitions(graph, current_vertex, current_strand)

        if isempty(valid_transitions)
            break
        end

        best_transition = nothing
        max_weight = -Inf

        for transition in valid_transitions
            weight = weight_function(transition[:edge_data])
            if weight > max_weight
                max_weight = weight
                best_transition = transition
            end
        end

        if best_transition === nothing
            break
        end

        step_prob = best_transition[:probability]
        cumulative_prob *= step_prob

        current_vertex = best_transition[:target_vertex]
        current_strand = best_transition[:target_strand]

        push!(steps, WalkStep(current_vertex, current_strand, step_prob, cumulative_prob))
    end

    return GraphPath(steps)
end

function _normalize_strand(strand)
    if strand == Forward || strand == Reverse
        return strand
    end
    if isdefined(Mycelia, :Forward) && strand == Mycelia.Forward
        return Forward
    end
    if isdefined(Mycelia, :Reverse) && strand == Mycelia.Reverse
        return Reverse
    end
    return Forward
end

# Apply the strand filter + positive-weight filter to one candidate out-edge and,
# if it passes, append the transition Dict. Shared by both enumeration paths below.
function _maybe_push_transition!(transitions, graph, vertex_label, target_vertex, strand)
    edge_data = graph[vertex_label, target_vertex]
    if _normalize_strand(edge_data.src_strand) == strand
        probability = _edge_transition_weight(edge_data)
        probability <= 0.0 && return
        push!(transitions,
            Dict(
                :target_vertex => target_vertex,
                :target_strand => _normalize_strand(edge_data.dst_strand),
                :probability => probability,
                :edge_data => edge_data
            ))
    end
    return
end

function _get_valid_transitions(graph, vertex_label, strand)
    transitions = []
    haskey(graph, vertex_label) || return transitions

    if Graphs.is_directed(graph.graph)
        # Directed graphs (the production walk path: every walk caller routes
        # through weighted_graph_from_rhizomorph, which builds a DiGraph) — read
        # out-edges from the adjacency in O(out-degree) instead of scanning every
        # edge label in the graph (O(E)). The previous full-scan made each call
        # O(E); since this runs once per vertex during start-vertex selection and
        # once per step during every walk, the old cost was O(V*E)/O(steps*E) and
        # dominated large-graph generative modeling (notebook 15). For a DiGraph,
        # outneighbors enumerates exactly the edges whose stored source is
        # vertex_label, so the returned transition set and probabilities are
        # identical; only within-vertex order may differ (distribution-preserving
        # under a fixed seed).
        src_code = MetaGraphsNext.code_for(graph, vertex_label)
        for dst_code in Graphs.outneighbors(graph.graph, src_code)
            target_vertex = MetaGraphsNext.label_for(graph, dst_code)
            _maybe_push_transition!(transitions, graph, vertex_label, target_vertex, strand)
        end
    else
        # Undirected graphs store each edge once with a fixed src/dst orientation,
        # but their adjacency is symmetric — outneighbors would return both
        # endpoints (a superset) with strand fields oriented backwards for the
        # reverse-stored direction. Preserve the exact original semantics by
        # scanning edge labels and keeping only edges whose stored source is
        # vertex_label.
        for edge_labels in MetaGraphsNext.edge_labels(graph)
            if length(edge_labels) == 2 && edge_labels[1] == vertex_label
                _maybe_push_transition!(
                    transitions, graph, vertex_label, edge_labels[2], strand)
            end
        end
    end

    return transitions
end

function _calculate_transition_probabilities(transitions)
    if isempty(transitions)
        return Float64[]
    end

    weights = [t[:probability] for t in transitions]
    total_weight = sum(weights)

    if total_weight == 0
        return fill(1.0 / length(transitions), length(transitions))
    end

    return weights ./ total_weight
end

# Draw the INDEX of a sampled transition so callers can recover the matching
# normalized probability from their probability vector (see probabilistic_walk_next).
function _sample_transition_index(transitions, probabilities)
    if isempty(transitions)
        return nothing
    end

    if length(transitions) == 1
        return 1
    end

    r = Mycelia.Random.rand()
    cumulative = 0.0

    for (i, prob) in enumerate(probabilities)
        cumulative += prob
        if r <= cumulative
            return i
        end
    end

    return length(transitions)
end

function _sample_transition(transitions, probabilities)
    idx = _sample_transition_index(transitions, probabilities)
    return idx === nothing ? nothing : transitions[idx]
end

"""
    shortest_probability_path_next(graph::MetaGraphsNext.MetaGraph, source, target)

Find the highest-probability path between `source` and `target` by minimizing
negative log transition probabilities.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted Rhizomorph graph
- `source`: Source vertex label
- `target`: Target vertex label

# Returns
- `Union{Nothing, GraphPath}`: Most probable path, or `nothing` if unreachable

# Example
```julia
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw_graph)
labels = collect(MetaGraphsNext.labels(weighted))
path = Mycelia.Rhizomorph.shortest_probability_path_next(weighted, labels[1], labels[end])
```
"""
function shortest_probability_path_next(
        graph::MetaGraphsNext.MetaGraph,
        source::T,
        target::T
) where {T}
    if !(source in MetaGraphsNext.labels(graph)) ||
       !(target in MetaGraphsNext.labels(graph))
        return nothing
    end

    distances = Dict{Tuple{T, StrandOrientation}, Float64}()
    predecessors = Dict{
        Tuple{T, StrandOrientation}, Union{Nothing, Tuple{T, StrandOrientation}}}()
    visited = Set{Tuple{T, StrandOrientation}}()
    pq = DataStructures.PriorityQueue{Tuple{T, StrandOrientation}, Float64}()

    for strand in (Forward, Reverse)
        start_state = (source, strand)
        distances[start_state] = 0.0
        predecessors[start_state] = nothing
        DataStructures.enqueue!(pq, start_state, 0.0)
    end

    while !isempty(pq)
        current_state = DataStructures.dequeue!(pq)
        if current_state in visited
            continue
        end

        push!(visited, current_state)
        current_vertex, current_strand = current_state

        if current_vertex == target
            return _reconstruct_shortest_path(
                predecessors, distances, (source, Forward), current_state, graph)
        end

        transitions = _get_valid_transitions(graph, current_vertex, current_strand)
        for transition in transitions
            next_vertex = transition[:target_vertex]
            next_strand = transition[:target_strand]
            next_state = (next_vertex, next_strand)

            edge_prob = transition[:probability]
            distance = -log(edge_prob)
            new_distance = distances[current_state] + distance

            if !haskey(distances, next_state) || new_distance < distances[next_state]
                distances[next_state] = new_distance
                predecessors[next_state] = current_state
                DataStructures.enqueue!(pq, next_state, new_distance)
            end
        end
    end

    return nothing
end

function _reconstruct_shortest_path(predecessors, distances, start_state, end_state, graph)
    path_states = []
    current_state = end_state

    while current_state !== nothing
        pushfirst!(path_states, current_state)
        current_state = predecessors[current_state]
    end

    if isempty(path_states)
        return GraphPath(WalkStep{Any}[])
    end
    vertex_type = typeof(path_states[1][1])
    steps = WalkStep{vertex_type}[]

    for (i, (vertex, strand)) in enumerate(path_states)
        step_prob = if i == 1
            1.0
        else
            prev_state = path_states[i - 1]
            step_distance = distances[(vertex, strand)] - distances[prev_state]
            exp(-step_distance)
        end

        cumulative_prob = exp(-distances[(vertex, strand)])
        push!(steps, WalkStep(vertex, strand, step_prob, cumulative_prob))
    end

    return GraphPath(steps)
end

# ============================================================================
# K-Shortest Paths (Yen's Algorithm)
# ============================================================================

# Minimum weight floor to prevent -log(0) = Inf in Dijkstra distance calculations.
# This is a numerical stability guard, not a real probability.
const _KSP_MIN_WEIGHT = 1e-10

function _edge_transition_weight(edge_data)
    weight = Float64(edge_data_weight(edge_data))
    if !isfinite(weight)
        return 0.0
    end
    return max(weight, _KSP_MIN_WEIGHT)
end

"""
    _total_outgoing_weight(graph, vertex)

Sum the original outgoing edge weights from `vertex`.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted Rhizomorph graph
- `vertex`: Vertex label whose outgoing mass should be measured

# Returns
- `Float64`: Total outgoing edge weight from `vertex`, floored at `_KSP_MIN_WEIGHT`

# Example
```julia
total = Mycelia.Rhizomorph._total_outgoing_weight(weighted, source)
```
"""
function _total_outgoing_weight(graph::MetaGraphsNext.MetaGraph, vertex)
    total = 0.0
    for (src, dst) in MetaGraphsNext.edge_labels(graph)
        if src == vertex
            total += _edge_transition_weight(graph[src, dst])
        end
    end
    return max(total, _KSP_MIN_WEIGHT)
end

function _total_outgoing_weight(
        graph::MetaGraphsNext.MetaGraph,
        vertex,
        strand::StrandOrientation
)
    total = 0.0
    haskey(graph, vertex) || return max(total, _KSP_MIN_WEIGHT)
    if Graphs.is_directed(graph.graph)
        # Directed graphs (the production decode path: the weighted graph is a
        # DiGraph from weighted_graph_from_rhizomorph) — sum out-edge mass from
        # the adjacency in O(out-degree) instead of scanning every edge label
        # (O(E)). This runs once per active state per depth inside the per-read
        # Viterbi decode, so with n_reads ∝ genome and E ∝ genome the old full
        # scan made the decode O(genome^2). This is the dominant super-linear term
        # (td-y4oj); the sibling `_get_valid_transitions` was already converted to
        # this pattern. For a DiGraph, `outneighbors` enumerates exactly the edges
        # whose stored source is `vertex`, in the same (ascending dst-code) order
        # as `edge_labels`, so the strand-filtered sum is bit-identical to the full
        # scan (verified: 0 bit-differences over 48,844 (vertex,strand) pairs).
        src_code = MetaGraphsNext.code_for(graph, vertex)
        for dst_code in Graphs.outneighbors(graph.graph, src_code)
            dst = MetaGraphsNext.label_for(graph, dst_code)
            edge_data = graph[vertex, dst]
            if _normalize_strand(edge_data.src_strand) == strand
                total += _edge_transition_weight(edge_data)
            end
        end
    else
        # Undirected graphs store each edge once with a fixed orientation; their
        # symmetric adjacency would over-count via outneighbors, so preserve the
        # original semantics by scanning edge labels and keeping stored sources.
        for (src, dst) in MetaGraphsNext.edge_labels(graph)
            src == vertex || continue
            edge_data = graph[src, dst]
            _normalize_strand(edge_data.src_strand) == strand || continue
            total += _edge_transition_weight(edge_data)
        end
    end
    return max(total, _KSP_MIN_WEIGHT)
end

struct _Transition{L, E}
    target_vertex::L
    target_strand::StrandOrientation
    edge_data::E
end

# opt2: one outneighbors pass building the typed transition list AND summing the
# outgoing weight - fuses _get_valid_transitions + _total_outgoing_weight. Sum is
# over ALL strand-matched edges in outneighbors order (0.0-weight edges add 0.0,
# so bit-identical to _total_outgoing_weight); a _Transition is pushed only for
# weight > 0.0 (identical to the positive-weight skip in _maybe_push_transition!).
# graph's Label/EdgeData type parameters (L, E) are pulled from the MetaGraph type
# via dispatch so the returned vector is concretely typed Vector{_Transition{L,E}}
# (fix round 1: `_Transition[]` was Vector{_Transition}, an abstract eltype that
# would box every field access in the hot loop and defeat the typed struct).
function _valid_transitions_and_total(
        graph::MetaGraphsNext.MetaGraph{<:Any, <:Any, L, <:Any, E},
        vertex_label,
        strand
) where {L, E}
    total = 0.0
    transitions = _Transition{L, E}[]
    haskey(graph, vertex_label) || return transitions, max(total, _KSP_MIN_WEIGHT)
    if Graphs.is_directed(graph.graph)
        src_code = MetaGraphsNext.code_for(graph, vertex_label)
        for dst_code in Graphs.outneighbors(graph.graph, src_code)
            target_vertex = MetaGraphsNext.label_for(graph, dst_code)
            edge_data = graph[vertex_label, target_vertex]
            _normalize_strand(edge_data.src_strand) == strand || continue
            w = _edge_transition_weight(edge_data)
            total += w
            w <= 0.0 && continue
            push!(transitions,
                _Transition(target_vertex, _normalize_strand(edge_data.dst_strand),
                    edge_data))
        end
    else
        for edge_labels in MetaGraphsNext.edge_labels(graph)
            if length(edge_labels) == 2 && edge_labels[1] == vertex_label
                target_vertex = edge_labels[2]
                edge_data = graph[vertex_label, target_vertex]
                _normalize_strand(edge_data.src_strand) == strand || continue
                w = _edge_transition_weight(edge_data)
                total += w
                w <= 0.0 && continue
                push!(transitions,
                    _Transition(target_vertex,
                        _normalize_strand(edge_data.dst_strand), edge_data))
            end
        end
    end
    return transitions, max(total, _KSP_MIN_WEIGHT)
end

"""
    _total_outgoing_weight_excluding(graph, vertex, excluded_edges)

Sum the remaining outgoing edge weights from `vertex` after suppressing
`excluded_edges`.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted Rhizomorph graph
- `vertex`: Vertex label whose outgoing mass should be measured
- `excluded_edges::Set{Tuple{T, T}}`: Edge label pairs `(src, dst)` to omit

# Returns
- `Float64`: Remaining outgoing edge weight from `vertex`, floored at `_KSP_MIN_WEIGHT`

# Example
```julia
excluded = Set([(source, blocked_neighbor)])
total = Mycelia.Rhizomorph._total_outgoing_weight_excluding(weighted, source, excluded)
```
"""
function _total_outgoing_weight_excluding(
        graph::MetaGraphsNext.MetaGraph,
        vertex,
        excluded_edges::Set{Tuple{T, T}}
) where {T}
    total = 0.0
    for (src, dst) in MetaGraphsNext.edge_labels(graph)
        if src == vertex && !((src, dst) in excluded_edges)
            total += _edge_transition_weight(graph[src, dst])
        end
    end
    return max(total, _KSP_MIN_WEIGHT)
end

"""
    _build_graph_path_from_vertices(graph, vertices)

Construct a `GraphPath` from an ordered list of vertex labels or `(vertex, strand)`
states, computing transition probabilities from the original graph weights.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted Rhizomorph graph
- `vertices`: Ordered path as vertex labels or `(vertex, strand)` states

# Returns
- `GraphPath`: Path annotated with per-step and cumulative probabilities

# Example
```julia
path = Mycelia.Rhizomorph._build_graph_path_from_vertices(weighted, [source, target])
```
"""
function _build_graph_path_from_vertices(
        graph::MetaGraphsNext.MetaGraph,
        vertices::Vector{T}
) where {T}
    path_states = Tuple{T, StrandOrientation}[(vertex, Forward) for vertex in vertices]
    return _build_graph_path_from_vertices(graph, path_states)
end

function _build_graph_path_from_vertices(
        graph::MetaGraphsNext.MetaGraph,
        path_states::Vector{Tuple{T, StrandOrientation}}
) where {T}
    if isempty(path_states)
        return GraphPath(WalkStep{T}[])
    end

    steps = WalkStep{T}[]
    cumulative_prob = 1.0

    for (i, (vertex, strand)) in enumerate(path_states)
        if i == 1
            push!(steps, WalkStep(vertex, strand, 1.0, 1.0))
        else
            prev_vertex, prev_strand = path_states[i - 1]
            if !haskey(graph, prev_vertex, vertex)
                throw(ArgumentError(
                    "Cannot build path: no edge from $(prev_vertex) to $(vertex) in graph"))
            end
            edge_data = graph[prev_vertex, vertex]
            edge_src_strand = _normalize_strand(edge_data.src_strand)
            edge_dst_strand = _normalize_strand(edge_data.dst_strand)
            if edge_src_strand != prev_strand || edge_dst_strand != strand
                throw(ArgumentError(
                    "Cannot build path: edge $(prev_vertex) => $(vertex) uses " *
                    "strand $(edge_src_strand) => $(edge_dst_strand), not " *
                    "$(prev_strand) => $(strand)"))
            end
            total_out = _total_outgoing_weight(graph, prev_vertex, prev_strand)
            edge_w = _edge_transition_weight(edge_data)
            if !isfinite(total_out) || total_out <= 0.0 || edge_w <= 0.0
                throw(ArgumentError(
                    "Cannot build path: invalid transition weight from " *
                    "$(prev_vertex) to $(vertex)"))
            end
            step_prob = edge_w / total_out
            cumulative_prob *= step_prob
            push!(steps, WalkStep(vertex, strand, step_prob, cumulative_prob))
        end
    end

    return GraphPath(steps)
end

# ============================================================================
# Viterbi Decoding
# ============================================================================

"""
    viterbi_decode_next(graph, start_vertex, max_steps; target_vertex=nothing, start_strand=Forward)

Run exact dynamic-programming Viterbi decoding over a weighted Rhizomorph graph.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted graph from `weighted_graph_from_rhizomorph`
- `start_vertex`: Vertex label where decoding starts
- `max_steps::Int`: Maximum number of edge traversals to decode
- `target_vertex=nothing`: Optional target label. If provided, the best path
  reaching this target within `max_steps` is returned.
- `start_strand=Forward`: Strand state used for the initial vertex

# Returns
- `ViterbiDecodingResult`: Contains `path`, log-probability `score`, and
  diagnostic metadata.

# Notes
Transition scores are normalized outgoing edge weights:
`edge_weight / total_outgoing_weight(source, strand)`. Without a target, the
decoder returns the best path on the deepest non-empty dynamic-programming
frontier, stopping early only when no frontier can be expanded.

!!! warning "Without a target, this is not the global maximum-probability path"
    In no-target mode the deepest-frontier path always wins: a shorter path with
    a *higher* log-probability is intentionally discarded in favor of one that
    reaches a deeper frontier. If you need the true maximum-probability path to a
    specific vertex (the usual "Viterbi" semantics), pass `target_vertex`.

# Example
```julia
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw_graph)
result = Mycelia.Rhizomorph.viterbi_decode_next(weighted, source, 50)
```
"""
function viterbi_decode_next(
        graph::MetaGraphsNext.MetaGraph,
        start_vertex::T,
        max_steps::Int;
        target_vertex::Union{Nothing, T} = nothing,
        start_strand::StrandOrientation = Forward
)::ViterbiDecodingResult where {T}
    return _viterbi_decode_next_impl(
        graph,
        start_vertex,
        max_steps;
        target_vertex = target_vertex,
        start_strand = start_strand,
        beam_width = typemax(Int),
        beam_log_threshold = Inf,
        exact = true
    )
end

"""
    beam_pruned_viterbi_decode_next(graph, start_vertex, max_steps; target_vertex=nothing,
                                    start_strand=Forward, beam_width=64,
                                    beam_log_threshold=Inf)

Run beam-pruned Viterbi decoding over a weighted Rhizomorph graph.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted graph from `weighted_graph_from_rhizomorph`
- `start_vertex`: Vertex label where decoding starts
- `max_steps::Int`: Maximum number of edge traversals to decode
- `target_vertex=nothing`: Optional target label. If provided, the best retained
  path reaching this target within `max_steps` is returned.
- `start_strand=Forward`: Strand state used for the initial vertex
- `beam_width::Int=64`: Maximum number of dynamic-programming states retained
  after each expansion
- `beam_log_threshold::Float64=Inf`: Keep states within this log-score distance
  of the best state in the frontier. `Inf` disables threshold pruning.

# Returns
- `ViterbiDecodingResult`: Contains `path`, log-probability `score`, and
  diagnostic metadata.

# Notes
The safe default beam keeps up to 64 states and performs no score-threshold
pruning. Narrower beams are faster but can prune the exact optimum.

# Example
```julia
result = Mycelia.Rhizomorph.beam_pruned_viterbi_decode_next(
    weighted,
    source,
    200;
    beam_width = 128,
)
```
"""
function beam_pruned_viterbi_decode_next(
        graph::MetaGraphsNext.MetaGraph,
        start_vertex::T,
        max_steps::Int;
        target_vertex::Union{Nothing, T} = nothing,
        start_strand::StrandOrientation = Forward,
        beam_width::Int = 64,
        beam_log_threshold::Float64 = Inf
)::ViterbiDecodingResult where {T}
    return _viterbi_decode_next_impl(
        graph,
        start_vertex,
        max_steps;
        target_vertex = target_vertex,
        start_strand = start_strand,
        beam_width = beam_width,
        beam_log_threshold = beam_log_threshold,
        exact = false
    )
end

function _viterbi_decode_next_impl(
        graph::MetaGraphsNext.MetaGraph,
        start_vertex::T,
        max_steps::Int;
        target_vertex::Union{Nothing, T},
        start_strand::StrandOrientation,
        beam_width::Int,
        beam_log_threshold::Float64,
        exact::Bool
)::ViterbiDecodingResult where {T}
    if max_steps < 0
        throw(ArgumentError("max_steps must be non-negative, got $max_steps"))
    end
    if beam_width <= 0
        throw(ArgumentError("beam_width must be positive, got $beam_width"))
    end
    if beam_log_threshold < 0
        throw(ArgumentError(
            "beam_log_threshold must be non-negative, got $beam_log_threshold"))
    end
    if !(start_vertex in MetaGraphsNext.labels(graph))
        throw(ArgumentError("Start vertex $start_vertex not found in graph"))
    end

    algorithm = exact ? :viterbi_exact : :viterbi_beam_pruned
    diagnostics = Dict{Symbol, Any}(
        :algorithm => algorithm,
        :exact => exact,
        :max_steps => max_steps,
        :target_vertex => target_vertex,
        :start_strand => _normalize_strand(start_strand),
        :score_domain => :log_probability,
        :transition_scoring => :normalized_edge_weight,
        :beam_width => exact ? nothing : beam_width,
        :beam_log_threshold => exact ? nothing : beam_log_threshold,
        :expanded_states => 0,
        :generated_states => 0,
        :retained_states => 1,
        :cumulative_retained_states => 1,
        :max_retained_states => 1,
        :pruned_states => 0,
        :skipped_transitions => 0,
        :completed_steps => 0,
        :reached_target => target_vertex === nothing ? nothing : false
    )

    if target_vertex !== nothing && !(target_vertex in MetaGraphsNext.labels(graph))
        diagnostics[:reason] = :target_not_found
        return ViterbiDecodingResult(nothing, -Inf, diagnostics)
    end
    if target_vertex !== nothing && start_vertex == target_vertex
        diagnostics[:reached_target] = true
    end

    start_state = (start_vertex, _normalize_strand(start_strand))
    active_scores = Dict{Tuple{T, StrandOrientation}, Float64}(start_state => 0.0)
    predecessors_by_depth = Vector{
        Dict{Tuple{T, StrandOrientation}, Tuple{Tuple{T, StrandOrientation}, Float64}}
    }()

    best_state = start_state
    best_depth = 0
    best_score = if target_vertex === nothing || start_vertex == target_vertex
        0.0
    else
        -Inf
    end

    for depth in 1:max_steps
        next_scores = Dict{Tuple{T, StrandOrientation}, Float64}()
        next_predecessors = Dict{
            Tuple{T, StrandOrientation}, Tuple{Tuple{T, StrandOrientation}, Float64}}()

        for (state, state_score) in active_scores
            current_vertex, current_strand = state
            transitions = _get_valid_transitions(graph, current_vertex, current_strand)
            diagnostics[:expanded_states] += 1

            if isempty(transitions)
                continue
            end

            total_out = _total_outgoing_weight(graph, current_vertex, current_strand)
            if !isfinite(total_out) || total_out <= 0.0
                diagnostics[:skipped_transitions] += length(transitions)
                continue
            end
            for transition in transitions
                next_vertex = convert(T, transition[:target_vertex])
                next_strand = _normalize_strand(transition[:target_strand])
                edge_w = _edge_transition_weight(transition[:edge_data])
                if edge_w <= 0.0
                    diagnostics[:skipped_transitions] += 1
                    continue
                end
                transition_prob = edge_w / total_out
                if !isfinite(transition_prob) || transition_prob <= 0.0
                    diagnostics[:skipped_transitions] += 1
                    continue
                end

                next_state = (next_vertex, next_strand)
                next_score = state_score + log(transition_prob)
                if !isfinite(next_score)
                    diagnostics[:skipped_transitions] += 1
                    continue
                end
                diagnostics[:generated_states] += 1

                if !haskey(next_scores, next_state) ||
                   next_score > next_scores[next_state]
                    next_scores[next_state] = next_score
                    next_predecessors[next_state] = (state, transition_prob)
                end
            end
        end

        if isempty(next_scores)
            break
        end

        if !exact
            pre_prune_count = length(next_scores)
            next_scores,
            next_predecessors = _prune_viterbi_beam(
                next_scores,
                next_predecessors,
                beam_width,
                beam_log_threshold
            )
            diagnostics[:pruned_states] += pre_prune_count - length(next_scores)
        end

        if isempty(next_scores)
            break
        end

        push!(predecessors_by_depth, next_predecessors)
        active_scores = next_scores
        retained_count = length(active_scores)
        diagnostics[:retained_states] = retained_count
        diagnostics[:cumulative_retained_states] += retained_count
        diagnostics[:max_retained_states] = max(
            diagnostics[:max_retained_states],
            retained_count
        )
        diagnostics[:completed_steps] = depth

        if target_vertex === nothing
            best_state, best_score = _best_viterbi_state(active_scores)
            best_depth = depth
        else
            target_state,
            target_score = _best_viterbi_target_state(active_scores, target_vertex)
            if target_state !== nothing && target_score > best_score
                best_state = target_state
                best_score = target_score
                best_depth = depth
                diagnostics[:reached_target] = true
            end
        end
    end

    if target_vertex !== nothing && !isfinite(best_score)
        diagnostics[:reason] = :target_unreachable
        return ViterbiDecodingResult(nothing, -Inf, diagnostics)
    end

    path = _reconstruct_viterbi_path(
        graph,
        best_state,
        best_depth,
        predecessors_by_depth
    )
    diagnostics[:path_length] = length(path.steps)
    return ViterbiDecodingResult(path, best_score, diagnostics)
end

function _best_viterbi_state(scores::Dict{Tuple{T, StrandOrientation}, Float64}) where {T}
    best_state = nothing
    best_score = -Inf
    for (state, score) in scores
        if _is_better_viterbi_candidate(state, score, best_state, best_score)
            best_state = state
            best_score = score
        end
    end
    return best_state, best_score
end

function _best_viterbi_target_state(
        scores::Dict{Tuple{T, StrandOrientation}, Float64},
        target_vertex
) where {T}
    best_state = nothing
    best_score = -Inf
    for (state, score) in scores
        if state[1] == target_vertex &&
           _is_better_viterbi_candidate(state, score, best_state, best_score)
            best_state = state
            best_score = score
        end
    end
    return best_state, best_score
end

function _is_better_viterbi_candidate(state, score, best_state, best_score)
    if best_state === nothing
        return true
    end
    if score > best_score
        return true
    end
    if isapprox(score, best_score; atol = eps(Float64), rtol = eps(Float64)) &&
       _viterbi_state_sort_key(state) < _viterbi_state_sort_key(best_state)
        return true
    end
    return false
end

function _viterbi_state_sort_key(state)
    # StrandOrientation is an @enum backed by Int; include it for deterministic ties.
    return (string(state[1]), Int(state[2]))
end

function _prune_viterbi_beam(
        scores::Dict{Tuple{T, StrandOrientation}, Float64},
        predecessors::Dict{
            Tuple{T, StrandOrientation}, Tuple{Tuple{T, StrandOrientation}, Float64}},
        beam_width::Int,
        beam_log_threshold::Float64
) where {T}
    ordered = sort(
        collect(scores);
        by = item -> (-item[2], _viterbi_state_sort_key(item[1]))
    )
    best_score = first(ordered)[2]

    retained_scores = Dict{Tuple{T, StrandOrientation}, Float64}()
    retained_predecessors = Dict{
        Tuple{T, StrandOrientation}, Tuple{Tuple{T, StrandOrientation}, Float64}}()

    for (state, score) in ordered
        if length(retained_scores) >= beam_width
            break
        end
        if best_score - score > beam_log_threshold
            continue
        end
        retained_scores[state] = score
        retained_predecessors[state] = predecessors[state]
    end

    return retained_scores, retained_predecessors
end

function _reconstruct_viterbi_path(
        graph::MetaGraphsNext.MetaGraph,
        end_state::Tuple{T, StrandOrientation},
        depth::Int,
        predecessors_by_depth::Vector{
            Dict{Tuple{T, StrandOrientation}, Tuple{Tuple{T, StrandOrientation}, Float64}}
        }
) where {T}
    if depth < 0
        throw(ArgumentError("Cannot reconstruct Viterbi path with negative depth $depth"))
    end
    if length(predecessors_by_depth) < depth
        throw(ArgumentError(
            "Cannot reconstruct Viterbi path at depth $depth with only " *
            "$(length(predecessors_by_depth)) predecessor layers"))
    end

    path_states = Vector{Tuple{T, StrandOrientation}}(undef, depth + 1)
    current_state = end_state

    for path_index in reverse(2:(depth + 1))
        path_states[path_index] = current_state
        predecessors = predecessors_by_depth[path_index - 1]
        if !haskey(predecessors, current_state)
            throw(ArgumentError(
                "Cannot reconstruct Viterbi path: missing predecessor for state " *
                "$(current_state) at depth $(path_index - 1)"))
        end
        predecessor_entry = predecessors[current_state]
        current_state = predecessor_entry[1]
    end
    path_states[1] = current_state

    return _build_graph_path_from_vertices(graph, path_states)
end

"""
    _shortest_path_excluding(graph, source, target, excluded_vertices, excluded_edges)

Dijkstra shortest path that skips excluded vertices and edges. Edge weights
are `-log(probability)` where probability = edge_weight / total_outgoing_weight.
Returns a `GraphPath` or `nothing` if no path exists.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted graph from `weighted_graph_from_rhizomorph`
- `source`: Source vertex label
- `target`: Target vertex label
- `excluded_vertices::Set`: Vertex labels to skip during traversal
- `excluded_edges::Set{Tuple}`: Edge label pairs `(src, dst)` to skip

# Returns
- `Union{Nothing, GraphPath}`: Most probable constrained path, or `nothing` if unreachable

# Example
```julia
path = Mycelia.Rhizomorph._shortest_path_excluding(
    weighted,
    source,
    target,
    Set([blocked_vertex]),
    Set([(source, blocked_neighbor)]),
)
```
"""
function _shortest_path_excluding(
        graph::MetaGraphsNext.MetaGraph,
        source::T,
        target::T,
        excluded_vertices::Set{T},
        excluded_edges::Set{Tuple{T, T}};
        initial_states::Union{Nothing, Vector{Tuple{T, StrandOrientation}}} = nothing
) where {T}
    if source in excluded_vertices || target in excluded_vertices
        return nothing
    end
    if !(source in MetaGraphsNext.labels(graph)) ||
       !(target in MetaGraphsNext.labels(graph))
        return nothing
    end

    start_states = if isnothing(initial_states)
        [(source, Forward), (source, Reverse)]
    else
        initial_states
    end

    distances = Dict{Tuple{T, StrandOrientation}, Float64}()
    predecessors = Dict{
        Tuple{T, StrandOrientation}, Union{Nothing, Tuple{T, StrandOrientation}}}()
    visited = Set{Tuple{T, StrandOrientation}}()
    pq = DataStructures.PriorityQueue{Tuple{T, StrandOrientation}, Float64}()

    for start_state in start_states
        distances[start_state] = 0.0
        predecessors[start_state] = nothing
        DataStructures.enqueue!(pq, start_state, 0.0)
    end

    while !isempty(pq)
        current_state = DataStructures.dequeue!(pq)

        if current_state in visited
            continue
        end
        push!(visited, current_state)

        current, current_strand = current_state

        if current == target
            path_states = Tuple{T, StrandOrientation}[]
            node = current_state
            while node !== nothing
                pushfirst!(path_states, node)
                node = predecessors[node]
            end
            return _build_graph_path_from_vertices(graph, path_states)
        end

        total_out = _total_outgoing_weight(graph, current, current_strand)

        for transition in _get_valid_transitions(graph, current, current_strand)
            src = current
            dst = transition[:target_vertex]
            if dst in excluded_vertices || (src, dst) in excluded_edges
                continue
            end

            next_state = (dst, transition[:target_strand])
            edge_w = _edge_transition_weight(transition[:edge_data])
            if edge_w <= 0.0
                continue
            end
            transition_prob = edge_w / total_out
            if !isfinite(transition_prob) || transition_prob <= 0.0
                continue
            end
            distance = -log(transition_prob)
            new_distance = distances[current_state] + distance

            if !haskey(distances, next_state) || new_distance < distances[next_state]
                distances[next_state] = new_distance
                predecessors[next_state] = current_state
                if haskey(pq, next_state)
                    pq[next_state] = new_distance
                else
                    DataStructures.enqueue!(pq, next_state, new_distance)
                end
            end
        end
    end

    return nothing
end

"""
    _paths_equal(a, b)

Check if two `GraphPath`s traverse the same sequence of vertex/strand states.

# Arguments
- `a::GraphPath`: First path to compare
- `b::GraphPath`: Second path to compare

# Returns
- `Bool`: `true` when both paths visit the same vertices with the same strands

# Example
```julia
same_path = Mycelia.Rhizomorph._paths_equal(path_a, path_b)
```
"""
function _paths_equal(a::GraphPath, b::GraphPath)
    if length(a.steps) != length(b.steps)
        return false
    end
    for (sa, sb) in zip(a.steps, b.steps)
        if sa.vertex_label != sb.vertex_label || sa.strand != sb.strand
            return false
        end
    end
    return true
end

"""
    k_shortest_paths(graph, source, target, k)

Find up to `k` most probable loopless paths between `source` and `target`
using Yen's algorithm. Internally, edge transition probabilities are converted
to distances via `-log(p)`, so the shortest distance path corresponds to the
most probable path. Returns paths sorted by **descending** total_probability
(most probable first).

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Weighted graph from `weighted_graph_from_rhizomorph`
- `source`: Source vertex label
- `target`: Target vertex label
- `k::Int`: Maximum number of paths to return (must be non-negative)

# Returns
- `Vector{GraphPath}`: Up to `k` paths, sorted by descending probability

# Throws
- `ArgumentError`: If `source` or `target` is not in the graph, or `k < 0`

# Notes
- When `source == target`, returns a single trivial single-vertex path with
  probability 1.0. Cycle detection (finding non-trivial paths from a vertex
  back to itself) is not currently supported.

# Example
```julia
graph = Mycelia.Rhizomorph.build_kmer_graph(records, k; mode = :singlestrand)
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
paths = Mycelia.Rhizomorph.k_shortest_paths(weighted, source, target, 5)
for (i, path) in enumerate(paths)
    println("Path \$i: probability = \$(path.total_probability)")
end
```
"""
function k_shortest_paths(
        graph::MetaGraphsNext.MetaGraph,
        source::T,
        target::T,
        k::Int
) where {T}
    if !(source in MetaGraphsNext.labels(graph))
        throw(ArgumentError("Source vertex $source not found in graph"))
    end
    if !(target in MetaGraphsNext.labels(graph))
        throw(ArgumentError("Target vertex $target not found in graph"))
    end
    if k < 0
        throw(ArgumentError("k must be non-negative, got $k"))
    end
    if k == 0
        return GraphPath{T}[]
    end

    # Handle trivial source == target case
    if source == target
        step = WalkStep(source, Forward, 1.0, 1.0)
        return [GraphPath(WalkStep{T}[step])]
    end

    # A holds the confirmed k-shortest paths
    A = GraphPath{T}[]

    # Find the shortest path (A_1)
    empty_verts = Set{T}()
    empty_edges = Set{Tuple{T, T}}()
    a1 = _shortest_path_excluding(graph, source, target, empty_verts, empty_edges)
    if a1 === nothing
        return A
    end
    push!(A, a1)

    # B is the candidate list
    B = GraphPath{T}[]

    for ki in 2:k
        prev_path = A[ki - 1]
        prev_states = [(s.vertex_label, s.strand) for s in prev_path.steps]
        prev_vertices = [state[1] for state in prev_states]

        for i in 1:(length(prev_vertices) - 1)
            spur_node, spur_strand = prev_states[i]
            root_path_vertices = prev_vertices[1:i]
            root_path_states = prev_states[1:i]

            # Exclude edges that share the same root path prefix in already-found paths
            excluded_edges = Set{Tuple{T, T}}()
            for path in A
                path_verts = [s.vertex_label for s in path.steps]
                if length(path_verts) >= i + 1 && path_verts[1:i] == root_path_vertices
                    push!(excluded_edges, (path_verts[i], path_verts[i + 1]))
                end
            end

            # Exclude root path vertices except the spur node
            excluded_vertices = Set{T}()
            for j in 1:(i - 1)
                push!(excluded_vertices, root_path_vertices[j])
            end

            spur_path = _shortest_path_excluding(
                graph,
                spur_node,
                target,
                excluded_vertices,
                excluded_edges;
                initial_states = [(spur_node, spur_strand)]
            )

            if spur_path !== nothing
                spur_states = [(s.vertex_label, s.strand) for s in spur_path.steps]
                # Combine root + spur (root_path_vertices[1:i-1] + spur_path)
                combined_states = vcat(root_path_states[1:(i - 1)], spur_states)
                # Note: Path probabilities are computed against the full graph (all edges),
                # not the constrained graph used during spur path search. This is intentional:
                # the search uses exclusions to find alternative routes, but the final
                # probabilities reflect each path's likelihood in the original graph.
                candidate = _build_graph_path_from_vertices(graph, combined_states)

                # Only add if not a duplicate
                is_duplicate = false
                for existing in B
                    if _paths_equal(existing, candidate)
                        is_duplicate = true
                        break
                    end
                end
                for existing in A
                    if _paths_equal(existing, candidate)
                        is_duplicate = true
                        break
                    end
                end
                if !is_duplicate
                    push!(B, candidate)
                end
            end
        end

        if isempty(B)
            break
        end

        # Pick the candidate with highest probability (shortest -log distance)
        sort!(B; by = p -> p.total_probability, rev = true)
        push!(A, popfirst!(B))
    end

    # Sort results by descending probability
    sort!(A; by = p -> p.total_probability, rev = true)
    return A
end

# ============================================================================
# Bounded Local Path Enumeration
# ============================================================================

function _path_state_sort_key(states::Vector{Tuple{T, StrandOrientation}}) where {T}
    return join((string(vertex) * ":" * string(strand) for (vertex, strand) in states), ">")
end

function _graph_path_sort_key(path::GraphPath)
    return join(
        (string(step.vertex_label) * ":" * string(step.strand) for step in path.steps),
        ">"
    )
end

function _is_strand_weighted_graph(graph::MetaGraphsNext.MetaGraph)
    for edge_label in MetaGraphsNext.edge_labels(graph)
        return graph[edge_label...] isa StrandWeightedEdgeData
    end
    return true
end

function _path_enumeration_graph(
        graph::MetaGraphsNext.MetaGraph;
        default_weight::Float64,
        edge_weight::Function
)
    if _is_strand_weighted_graph(graph)
        return graph
    end
    return weighted_graph_from_rhizomorph(
        graph; default_weight = default_weight, edge_weight = edge_weight)
end

function _validate_local_path_enumeration_args(
        graph::MetaGraphsNext.MetaGraph,
        source::T,
        target::T,
        max_paths::Int,
        max_depth::Int,
        max_expansions::Int,
        min_probability::Float64
) where {T}
    labels = collect(MetaGraphsNext.labels(graph))
    if !(source in labels)
        throw(ArgumentError("Source vertex $source not found in graph"))
    end
    if !(target in labels)
        throw(ArgumentError("Target vertex $target not found in graph"))
    end
    if max_paths < 0
        throw(ArgumentError("max_paths must be non-negative, got $max_paths"))
    end
    if max_depth < 0
        throw(ArgumentError("max_depth must be non-negative, got $max_depth"))
    end
    if max_expansions < 0
        throw(ArgumentError("max_expansions must be non-negative, got $max_expansions"))
    end
    if min_probability < 0.0 || min_probability > 1.0
        throw(ArgumentError("min_probability must be in [0, 1], got $min_probability"))
    end
    return nothing
end

function _rank_local_path_alternatives(
        paths::Vector{GraphPath{T}},
        provenance::LocalPathEnumerationProvenance{T}
) where {T}
    sort!(paths; by = path -> (-path.total_probability, _graph_path_sort_key(path)))

    alternatives = RankedPathAlternative{T}[]
    for (rank, path) in enumerate(paths)
        push!(alternatives, RankedPathAlternative(rank, path, path.total_probability, provenance))
    end

    return alternatives
end

function _local_path_result(
        paths::Vector{GraphPath{T}},
        entry_vertex::T,
        exit_vertex::T,
        method::Symbol,
        max_paths::Int,
        max_depth::Int,
        max_expansions::Int,
        expansions::Int,
        truncated::Bool,
        reason::Symbol
) where {T}
    provenance = LocalPathEnumerationProvenance(
        entry_vertex,
        exit_vertex,
        method,
        max_paths,
        max_depth,
        max_expansions,
        expansions,
        truncated,
        reason
    )
    alternatives = _rank_local_path_alternatives(paths, provenance)
    return LocalPathEnumerationResult(alternatives, provenance)
end

function _enumerate_local_paths_impl(
        graph::MetaGraphsNext.MetaGraph,
        source::T,
        target::T,
        method::Symbol;
        max_paths::Int = 10,
        max_depth::Int = 100,
        max_expansions::Int = 10_000,
        min_probability::Float64 = 0.0,
        default_weight::Float64 = 1e-10,
        edge_weight::Function = count_evidence
) where {T}
    _validate_local_path_enumeration_args(
        graph, source, target, max_paths, max_depth, max_expansions, min_probability)

    search_graph = _path_enumeration_graph(
        graph; default_weight = default_weight, edge_weight = edge_weight)

    if max_paths == 0
        return _local_path_result(
            GraphPath{T}[],
            source,
            target,
            method,
            max_paths,
            max_depth,
            max_expansions,
            0,
            true,
            :max_paths
        )
    end

    if source == target
        path = _build_graph_path_from_vertices(search_graph, [(source, Forward)])
        return _local_path_result(
            GraphPath{T}[path],
            source,
            target,
            method,
            max_paths,
            max_depth,
            max_expansions,
            0,
            false,
            :complete
        )
    end

    paths = GraphPath{T}[]
    seen_paths = Set{String}()
    candidate_states = Dict{Int, Vector{Tuple{T, StrandOrientation}}}()
    candidate_distances = Dict{Int, Float64}()
    candidate_probabilities = Dict{Int, Float64}()
    queue = DataStructures.PriorityQueue{Int, Tuple{Float64, String}}()
    next_candidate_id = 0

    for strand in (Forward, Reverse)
        states = Tuple{T, StrandOrientation}[(source, strand)]
        next_candidate_id += 1
        candidate_states[next_candidate_id] = states
        candidate_distances[next_candidate_id] = 0.0
        candidate_probabilities[next_candidate_id] = 1.0
        DataStructures.enqueue!(queue, next_candidate_id, (
            0.0, _path_state_sort_key(states)))
    end

    expansions = 0
    truncated = false
    reason = :complete

    while !isempty(queue)
        candidate_id = DataStructures.dequeue!(queue)
        states = candidate_states[candidate_id]
        distance = candidate_distances[candidate_id]
        probability = candidate_probabilities[candidate_id]
        current_vertex, current_strand = last(states)

        delete!(candidate_states, candidate_id)
        delete!(candidate_distances, candidate_id)
        delete!(candidate_probabilities, candidate_id)

        if current_vertex == target
            path_key = _path_state_sort_key(states)
            if !(path_key in seen_paths) && probability >= min_probability
                path = _build_graph_path_from_vertices(search_graph, states)
                push!(paths, path)
                push!(seen_paths, path_key)
            end
            if length(paths) >= max_paths
                if !isempty(queue)
                    truncated = true
                    reason = :max_paths
                end
                break
            end
            continue
        end

        if length(states) - 1 >= max_depth
            if !isempty(_get_valid_transitions(search_graph, current_vertex, current_strand))
                truncated = true
                reason = :max_depth
            end
            continue
        end

        if expansions >= max_expansions
            truncated = true
            reason = :max_expansions
            break
        end
        expansions += 1

        transitions = _get_valid_transitions(search_graph, current_vertex, current_strand)
        sort!(transitions;
            by = transition -> (
                string(transition[:target_vertex]),
                string(transition[:target_strand])
            ))

        total_out = _total_outgoing_weight(search_graph, current_vertex, current_strand)

        for transition in transitions
            next_vertex = transition[:target_vertex]::T
            next_strand = transition[:target_strand]::StrandOrientation
            if any(state -> state[1] == next_vertex, states)
                continue
            end

            edge_w = max(edge_data_weight(transition[:edge_data]), _KSP_MIN_WEIGHT)
            step_probability = edge_w / total_out
            if step_probability <= 0.0
                continue
            end

            next_probability = probability * step_probability
            if next_probability < min_probability
                continue
            end

            next_states = copy(states)
            push!(next_states, (next_vertex, next_strand))
            next_distance = distance - log(step_probability)
            next_candidate_id += 1
            candidate_states[next_candidate_id] = next_states
            candidate_distances[next_candidate_id] = next_distance
            candidate_probabilities[next_candidate_id] = next_probability
            DataStructures.enqueue!(
                queue,
                next_candidate_id,
                (next_distance, _path_state_sort_key(next_states))
            )
        end
    end

    return _local_path_result(
        paths,
        source,
        target,
        method,
        max_paths,
        max_depth,
        max_expansions,
        expansions,
        truncated,
        reason
    )
end

"""
    enumerate_local_paths(graph, source, target; max_paths=10, max_depth=100, max_expansions=10000, min_probability=0.0)

Enumerate ranked loopless alternatives between two local graph vertices with
explicit bounds to prevent global path explosion.

The search uses a best-first queue ordered by negative log transition
probability, then deterministically breaks equal-score ties by the vertex/strand
path key. Source graphs with evidence-backed Rhizomorph edge data are converted
with `weighted_graph_from_rhizomorph`; already weighted graphs with
`StrandWeightedEdgeData` are used directly.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Rhizomorph or weighted graph
- `source`: Entry vertex label
- `target`: Exit vertex label

# Keywords
- `max_paths::Int=10`: Maximum number of alternatives to return
- `max_depth::Int=100`: Maximum number of edges per path
- `max_expansions::Int=10000`: Maximum partial paths to expand
- `min_probability::Float64=0.0`: Prune paths below this cumulative probability
- `default_weight::Float64=1e-10`: Fallback edge weight during conversion
- `edge_weight::Function=count_evidence`: Edge scoring callback during conversion

# Returns
- `LocalPathEnumerationResult`: Ranked alternatives plus provenance metadata

# Notes
- Enumerated paths are vertex-simple. Non-trivial cycles from a vertex back to
  itself are intentionally not enumerated.
- Highly repetitive regions should be bounded with `max_paths`, `max_depth`, and
  `max_expansions`. If a guard stops the search, `result.provenance.truncated`
  is `true` and `result.provenance.reason` identifies the guard.

# Example
```julia
result = Mycelia.Rhizomorph.enumerate_local_paths(
    weighted_graph,
    "A",
    "D";
    max_paths = 5,
    max_depth = 20,
)
scores = [alternative.score for alternative in result.alternatives]
```
"""
function enumerate_local_paths(
        graph::MetaGraphsNext.MetaGraph,
        source::T,
        target::T;
        max_paths::Int = 10,
        max_depth::Int = 100,
        max_expansions::Int = 10_000,
        min_probability::Float64 = 0.0,
        default_weight::Float64 = 1e-10,
        edge_weight::Function = count_evidence
) where {T}
    return _enumerate_local_paths_impl(
        graph,
        source,
        target,
        :bounded_best_first;
        max_paths = max_paths,
        max_depth = max_depth,
        max_expansions = max_expansions,
        min_probability = min_probability,
        default_weight = default_weight,
        edge_weight = edge_weight
    )
end

# ============================================================================
# Eulerian Path Finding
# ============================================================================

"""
    find_eulerian_paths_next(graph::MetaGraphsNext.MetaGraph{<:Integer, <:Any, <:Any, <:Any})

Efficient Eulerian path finder that works directly with the underlying Graphs.jl structure.
No temporary graph creation - works with vertex indices and translates back to labels.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: The graph to find paths in

# Returns
- `Vector{Vector{T}}`: Vector containing the Eulerian path (or empty if no path exists)

# Details
Uses Hierholzer's algorithm to find an Eulerian path. An Eulerian path visits every edge
exactly once. The algorithm checks that:
- At most one vertex has (out-degree - in-degree) = 1 (start vertex)
- At most one vertex has (out-degree - in-degree) = -1 (end vertex)
- All other vertices have equal in-degree and out-degree

# Example
```julia
paths = Mycelia.Rhizomorph.find_eulerian_paths_next(graph)
```
"""
function find_eulerian_paths_next(graph::MetaGraphsNext.MetaGraph{
        <:Integer, <:Any, T, <:Any, <:Any, <:Any, <:Any, <:Any}) where {T}
    labels = collect(MetaGraphsNext.labels(graph))
    if isempty(labels)
        return Vector{Vector{T}}()
    end

    # NOTE on canonical (undirected) graphs: even though the graph is undirected,
    # the canonical builder stores each edge in the (src, dst) orientation of the
    # observed read, so MetaGraphsNext.edge_labels yields a directionally-usable
    # edge set and Hierholzer over it recovers the read traversal order. (A strict
    # undirected degree-parity test would wrongly reject these graphs: an RC self-
    # overlap fold can raise one vertex to odd undirected degree while its stored
    # directed in/out-degrees stay balanced.) The single remaining problem for
    # canonical mode is that adjacent CANONICAL labels are stored in their
    # lexicographically-minimal orientation and therefore need not overlap as
    # stored; path_to_sequence resolves that below by recovering each k-mer's
    # orientation from the (k-1) overlap with its predecessor.

    adj_list = Dict{T, Vector{T}}()
    in_degrees = Dict{T, Int}()
    out_degrees = Dict{T, Int}()

    for label in labels
        adj_list[label] = T[]
        in_degrees[label] = 0
        out_degrees[label] = 0
    end

    for (src, dst) in MetaGraphsNext.edge_labels(graph)
        # Treat each edge once for Eulerian feasibility; evidence counts are coverage, not topology.
        out_degrees[src] += 1
        in_degrees[dst] += 1
        push!(adj_list[src], dst)
    end

    # Check Eulerian path conditions
    start_vertices = T[]
    end_vertices = T[]

    for label in labels
        diff = out_degrees[label] - in_degrees[label]
        if diff == 1
            push!(start_vertices, label)
        elseif diff == -1
            push!(end_vertices, label)
        elseif diff != 0
            return Vector{Vector{T}}()
        end
    end

    if length(start_vertices) > 1 || length(end_vertices) > 1
        return Vector{Vector{T}}()
    end
    if length(start_vertices) != length(end_vertices)
        return Vector{Vector{T}}()
    end

    start_vertex = if !isempty(start_vertices)
        start_vertices[1]
    else
        first(labels)
    end

    path = _find_eulerian_path_hierholzer_labels(adj_list, start_vertex)
    if isempty(path)
        return Vector{Vector{T}}()
    end

    return [path]
end

"""
Hierholzer's algorithm implementation working directly on Graphs.jl structure.

# Arguments
- `graph::Graphs.AbstractGraph`: The underlying graph
- `start_vertex::Int`: Starting vertex index

# Returns
- `Vector{Int}`: Path as vertex indices (empty if no Eulerian path exists)

# Algorithm
Hierholzer's algorithm for finding Eulerian paths:
1. Start from the designated starting vertex
2. Follow edges, marking them as used
3. When stuck (no unused outgoing edges), backtrack
4. Insert subcircuits when encountering vertices with unused edges
5. Continue until all edges are used
"""
function _find_eulerian_path_hierholzer(graph::Graphs.AbstractGraph, start_vertex::Int)
    # Create mutable adjacency lists (using Sets for easier removal)
    adj_list = Dict{Int, Set{Int}}()

    for v in Graphs.vertices(graph)
        adj_list[v] = Set(Graphs.outneighbors(graph, v))
    end

    # Stack-based Hierholzer's algorithm
    path = Int[]
    stack = [start_vertex]

    while !isempty(stack)
        v = stack[end]

        if !isempty(adj_list[v])
            # Take an edge (any edge) from v
            next_v = pop!(adj_list[v])
            push!(stack, next_v)
        else
            # No more edges from v - add to path
            push!(path, pop!(stack))
        end
    end

    # Path is built in reverse order
    reverse!(path)

    # Verify all edges were used
    total_edges_used = Graphs.ne(graph) -
                       sum(length(neighbors) for neighbors in values(adj_list))

    if total_edges_used != Graphs.ne(graph)
        return Int[]  # Failed to find Eulerian path
    end

    return path
end

function _find_eulerian_path_hierholzer_labels(adj_list::Dict{T, Vector{T}}, start_vertex::T) where {T}
    path = T[]
    stack = T[start_vertex]

    while !isempty(stack)
        v = stack[end]
        if !isempty(adj_list[v])
            next_v = pop!(adj_list[v])
            push!(stack, next_v)
        else
            push!(path, pop!(stack))
        end
    end

    reverse!(path)

    if any(values(adj_list)) do neighbors
        !isempty(neighbors)
    end
        return T[]
    end

    return path
end

"""
    _find_eulerian_path_dfs(graph, start_vertex) -> Vector{Int}

Alternative Eulerian path finder using depth-first search with backtracking.

This is a simpler alternative to Hierholzer's algorithm that may handle
certain graph structures more robustly. Uses recursive DFS with edge removal.

# Algorithm
1. Start from the given vertex
2. Recursively follow edges, removing them as we go
3. Add vertices to path in post-order (after exploring all edges)
4. Reverse the final path
"""
function _find_eulerian_path_dfs(graph::Graphs.AbstractGraph, start_vertex::Int)
    # Create mutable adjacency lists
    adj_list = Dict{Int, Vector{Int}}()

    for v in Graphs.vertices(graph)
        adj_list[v] = collect(Graphs.outneighbors(graph, v))
    end

    # DFS with edge removal
    path = Int[]

    function dfs(v::Int)
        while !isempty(adj_list[v])
            next_v = pop!(adj_list[v])
            dfs(next_v)
        end
        push!(path, v)
    end

    dfs(start_vertex)
    reverse!(path)

    # Verify all edges used
    total_edges_remaining = sum(length(neighbors) for neighbors in values(adj_list))

    if total_edges_remaining > 0
        return Int[]  # Failed - not all edges used
    end

    return path
end

# ============================================================================
# Sequence Reconstruction from Paths
# ============================================================================

# ----------------------------------------------------------------------------
# Orientation-aware reconstruction for undirected (canonical) k-mer paths
# ----------------------------------------------------------------------------

"""
    _label_has_reverse_complement(::Type{T}) -> Bool

True when a label type `T` is a nucleotide k-mer that has a defined reverse
complement (so orientation-aware canonical reconstruction applies). False for
amino-acid k-mers, strings, and everything else.
"""
_label_has_reverse_complement(::Type) = false
function _label_has_reverse_complement(
        ::Type{<:Kmers.Kmer{A}}) where {A <: BioSequences.NucleicAcidAlphabet}
    return true
end

"""
    _oriented_label(kmer, forward::Bool)

Return `kmer` as-is when `forward`, else its reverse complement.
"""
function _oriented_label(kmer, forward::Bool)
    return forward ? kmer : BioSequences.reverse_complement(kmer)
end

# True when the trailing (k-1) of `a` equals the leading (k-1) of `b` — i.e. `a`
# and `b` overlap as a valid k-mer transition a→b.
function _kmers_overlap(a, b, k::Int)
    a_str = string(a)
    b_str = string(b)
    return @views a_str[2:k] == b_str[1:(k - 1)]
end

"""
    _vertex_forward_pref(graph, label) -> Union{Bool, Missing}

Recover a canonical vertex's authoritative orientation from the STORED strand
evidence the builder recorded (the observed-read strand, carried on each
`EvidenceEntry` and flipped into canonical frame by `convert_to_canonical`).

`convert_to_canonical` stores each observation's strand relative to the canonical
label: `Forward` means the k-mer was observed as the canonical label itself,
`Reverse` means it was observed as the label's reverse complement. The one
exception is a palindromic label (`rc(label) == label`): `convert_to_canonical`
records every observation of it a second time with the strand flipped, so its
evidence always holds both strands. So:

- all evidence `Forward`  → `true`    (emit the label as-is)
- all evidence `Reverse`  → `false`   (emit the reverse complement)
- mixed / no strand data  → `missing` (orientation genuinely ambiguous here, e.g.
  an inverted-repeat vertex that was observed in both orientations; always the
  case for a palindromic vertex, where both orientations are the same sequence)
- no `evidence` field (reduced memory profiles) or label absent → `missing`

This is the same strand signal the DoubleStrand arm keeps as separate oriented
vertices; here it is the tie-breaker used to disambiguate reverse-complement
overlaps that pure sequence-derivation cannot resolve.
"""
function _vertex_forward_pref(graph, label)::Union{Bool, Missing}
    haskey(graph, label) || return missing
    vdata = graph[label]
    hasproperty(vdata, :evidence) || return missing
    strands = collect_evidence_strands(vdata.evidence)
    isempty(strands) && return missing
    all(==(Forward), strands) && return true
    all(==(Reverse), strands) && return false
    return missing
end

# Score an orientation choice against a stored-strand preference: reward a match,
# stay neutral when the preference is missing (ambiguous vertex).
function _orientation_pref_score(pref::Union{Bool, Missing}, forward::Bool)::Int
    ismissing(pref) && return 0
    return pref == forward ? 1 : 0
end

"""
    _resolve_path_orientations(path::Vector{T}, graph) where {T} -> Vector{Bool}

Return, for each vertex on an UNDIRECTED (canonical) k-mer path, whether it
should be emitted in its stored (forward) orientation (`true`) or reverse-
complemented (`false`).

Canonical labels are stored in lexicographically-minimal orientation, so adjacent
labels need not overlap as stored. Relative orientation is propagated by the
(k-1) overlap with the previously-oriented k-mer, which is unique at ordinary
junctions. At reverse-complement-symmetric junctions BOTH orientations of the
next k-mer overlap the predecessor (this is exactly where naive sequence-
derivation silently picks the wrong strand and corrupts the contig); there the
tie is broken by the vertex's STORED strand evidence via `_vertex_forward_pref`.
Overlap remains authoritative for contiguity — the stored strand is consulted
only to break a genuine overlap tie — so the emitted contig is always a valid
k-1-overlapping walk.
"""
function _resolve_path_orientations(path::Vector{T}, graph) where {T}
    n = length(path)
    flags = Vector{Bool}(undef, n)
    n == 0 && return flags
    k = length(path[1])

    prefs = Union{Bool, Missing}[_vertex_forward_pref(graph, path[i]) for i in 1:n]

    if n == 1
        flags[1] = coalesce(prefs[1], true)
        return flags
    end

    # Orient the first pair by overlap; when several (orientation-a, orientation-b)
    # combinations overlap, prefer the one that best matches the stored strands.
    best = nothing
    best_score = -1
    # Palindromic vertices always have pref = missing (both strands stored);
    # they rely on the (true, false) order plus the strict `>` to keep a_fwd = true.
    for a_fwd in (true, false), b_fwd in (true, false)
        if _kmers_overlap(_oriented_label(path[1], a_fwd),
                _oriented_label(path[2], b_fwd), k)
            score = _orientation_pref_score(prefs[1], a_fwd) +
                    _orientation_pref_score(prefs[2], b_fwd)
            if score > best_score
                best_score = score
                best = a_fwd
            end
        end
    end
    flags[1] = best === nothing ? coalesce(prefs[1], true) : best

    prev = _oriented_label(path[1], flags[1])
    for i in 2:n
        candidates = Bool[]
        for fwd in (true, false)
            if _kmers_overlap(prev, _oriented_label(path[i], fwd), k)
                push!(candidates, fwd)
            end
        end
        chosen = if isempty(candidates)
            # No overlap on a supposedly-valid path: the traversal is broken. Keep
            # the stored orientation (or forward) and surface it rather than
            # silently emitting a garbage join.
            @warn "path_to_sequence: no (k-1) overlap for canonical k-mer at " *
                  "step $(i)/$(n); falling back to stored/forward orientation " *
                  "(reconstruction may be incomplete)."
            coalesce(prefs[i], true)
        elseif length(candidates) == 1
            candidates[1]
        elseif ismissing(prefs[i]) || !(prefs[i] in candidates)
            candidates[1]
        else
            prefs[i]
        end
        flags[i] = chosen
        prev = _oriented_label(path[i], chosen)
    end

    return flags
end

"""
    _reconstruct_oriented_kmer_path(path::Vector{T}, SequenceType, graph) where {T}

Reconstruct a contig from an UNDIRECTED (canonical) k-mer label path, consuming
the builder-recorded strand orientation. `_resolve_path_orientations` walks the
path resolving each k-mer's orientation from the (k-1) overlap with its
predecessor and, at reverse-complement-symmetric junctions where the overlap is
ambiguous, from the STORED strand evidence on the vertex (the observed-read
strand the canonical builder recorded). Each k-mer is emitted in the resolved
orientation (reverse-complementing where required), so canonical reconstruction
matches DoubleStrand even across repeats / RC-overlaps that defeat pure
sequence-derivation.
"""
function _reconstruct_oriented_kmer_path(path::Vector{T}, SequenceType, graph) where {T}
    n = length(path)
    if n == 0
        return SequenceType()
    end
    if n == 1
        return SequenceType(string(_oriented_label(path[1],
            coalesce(_vertex_forward_pref(graph, path[1]), true))))
    end

    flags = _resolve_path_orientations(path, graph)
    result = SequenceType(string(_oriented_label(path[1], flags[1])))
    for i in 2:n
        oriented = _oriented_label(path[i], flags[i])
        result = result * SequenceType(string(oriented)[end:end])
    end
    return result
end

"""
    path_to_sequence(path::Vector{T}, graph::MetaGraphsNext.MetaGraph) where T

Convert a vector of k-mer labels (from find_eulerian_paths_next) to a biological sequence.

This is an overload that accepts raw k-mer vectors directly, which is the output format
of find_eulerian_paths_next. For k-mer graphs, reconstructs by overlapping k-mers.

# Arguments
- `path::Vector{T}`: Path as vector of k-mer labels
- `graph::MetaGraphsNext.MetaGraph`: Assembly graph

# Returns
Appropriate sequence type based on the k-mer type.

# Example
```julia
paths = Mycelia.Rhizomorph.find_eulerian_paths_next(graph)
sequence = Mycelia.Rhizomorph.path_to_sequence(first(paths), graph)
```
"""
function path_to_sequence(path::Vector{T}, graph::MetaGraphsNext.MetaGraph) where {T}
    if isempty(path)
        return _get_empty_sequence_for_label_type(T)
    end

    # Determine the sequence type from the first k-mer
    SequenceType = _sequence_type_from_kmer_type(T)

    # Undirected (canonical) nucleotide graphs merge each k-mer with its reverse
    # complement onto one canonical vertex, so consecutive labels do NOT
    # necessarily overlap in their as-stored (canonical) orientation. Naive
    # trailing-base concatenation would emit an invalid contig. Recover each
    # k-mer's orientation from the k-1 overlap with its predecessor and emit the
    # oriented k-mer (reverse-complementing where the overlap is on the reverse
    # strand). This makes canonical reconstruction match DoubleStrand.
    if !Graphs.is_directed(graph) && _label_has_reverse_complement(T) &&
       SequenceType <: BioSequences.LongSequence
        return _reconstruct_oriented_kmer_path(path, SequenceType, graph)
    end

    # First vertex in full, then whatever each later vertex adds beyond the
    # overlap with its predecessor. K-mer labels overlap by k - 1, so they add
    # their last symbol; other labels add what follows the overlap their edge
    # records (a token adds all of itself, an n-gram its last character).
    inferred_overlap = inferred_ngram_overlap(graph)
    if SequenceType <: BioSequences.LongSequence
        result = SequenceType(string(path[1]))
        for i in 2:length(path)
            overlap = _edge_label_overlap(graph, path[i - 1], path[i], inferred_overlap)
            append!(result,
                _sequence_after_label_overlap(SequenceType(string(path[i])), overlap))
        end
        return result
    else
        buffer = IOBuffer()
        print(buffer, string(path[1]))
        for i in 2:length(path)
            overlap = _edge_label_overlap(graph, path[i - 1], path[i], inferred_overlap)
            print(buffer, _sequence_after_label_overlap(string(path[i]), overlap))
        end
        return String(take!(buffer))
    end
end

"""
    path_to_sequence(path::GraphPath{T}, graph::MetaGraphsNext.MetaGraph) where T

Convert a graph path to a biological sequence.

# Arguments
- `path::GraphPath{T}`: Path through the assembly graph
- `graph::MetaGraphsNext.MetaGraph`: Assembly graph

# Returns
Appropriate sequence type based on the graph content (maintains type stability).
For k-mer graphs, reconstructs by overlapping k-mers. For variable-length graphs,
concatenates sequences.

# Details
- For k-mer graphs: Takes first k-mer in full, then adds last base of each subsequent k-mer
- For BioSequence graphs: Handles overlap based on edge data
- Maintains type stability - returns same sequence type as graph contains
- Handles strand orientation correctly (forward/reverse complement)

# Example
```julia
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(raw_graph)
start_vertex = first(MetaGraphsNext.labels(weighted))
path = Mycelia.Rhizomorph.probabilistic_walk_next(weighted, start_vertex, 25)
sequence = Mycelia.Rhizomorph.path_to_sequence(path, weighted)
```
"""
function path_to_sequence(path::GraphPath{T}, graph::MetaGraphsNext.MetaGraph) where {T}
    if isempty(path.steps)
        # Return appropriate empty sequence type
        return _get_empty_sequence_for_label_type(T)
    end

    # Determine the sequence type from the first vertex
    first_step = path.steps[1]
    SequenceType = _get_sequence_type_for_path(first_step, graph)

    # First vertex in full, then whatever each later vertex adds beyond the
    # overlap with its predecessor: the last symbol for k-mers and for edges
    # with no recorded overlap, otherwise what follows the recorded overlap.
    inferred_overlap = inferred_ngram_overlap(graph)
    sequence_parts = Vector{SequenceType}()

    for (i, step) in enumerate(path.steps)
        seq_part = _extract_sequence_from_step(step, graph, SequenceType)
        if i == 1
            push!(sequence_parts, seq_part)
        else
            overlap = _edge_label_overlap(
                graph, path.steps[i - 1].vertex_label, step.vertex_label, inferred_overlap)
            addition = _sequence_after_label_overlap(seq_part, overlap)
            isempty(addition) || push!(sequence_parts, addition)
        end
    end

    return _join_sequence_parts(sequence_parts)
end

_join_sequence_parts(parts::Vector{<:AbstractString}) = join(parts)

function _join_sequence_parts(parts::Vector)
    result = copy(first(parts))
    for part in Iterators.drop(parts, 1)
        append!(result, part)
    end
    return result
end

"""
Extract sequence from a single step, maintaining type stability.
"""
function _extract_sequence_from_step(step::WalkStep{T}, graph, SequenceType) where {T}
    vertex_data = graph[step.vertex_label]

    # Handle different vertex data types
    if hasfield(typeof(vertex_data), :sequence)
        # BioSequence graph: vertex data contains the sequence directly
        return vertex_data.sequence
    elseif hasfield(typeof(vertex_data), :Kmer)
        # K-mer graph: extract k-mer and convert to appropriate sequence type
        kmer = vertex_data.Kmer
        return _convert_kmer_to_sequence(kmer, SequenceType, step.strand)
    elseif hasfield(typeof(vertex_data), :canonical_kmer)
        # Legacy K-mer graph: extract k-mer and convert to appropriate sequence type
        kmer = vertex_data.canonical_kmer
        return _convert_kmer_to_sequence(kmer, SequenceType, step.strand)
    else
        # Direct k-mer labels: vertex label IS the k-mer
        return _convert_kmer_to_sequence(step.vertex_label, SequenceType, step.strand)
    end
end

"""
Convert k-mer to appropriate sequence type, handling strand orientation.
"""
function _convert_kmer_to_sequence(kmer, SequenceType, strand::StrandOrientation)
    # Convert k-mer to sequence
    if SequenceType <: BioSequences.LongSequence
        seq = SequenceType(string(kmer))
        # Handle reverse strand for biological sequences
        if strand == Reverse
            try
                seq = BioSequences.reverse_complement(seq)
            catch
                # If reverse complement fails (e.g., for AA), keep original
            end
        end
        return seq
    else
        # For string types or others, convert to string
        kmer_str = string(kmer)
        return strand == Forward ? kmer_str : kmer_str  # No rev comp for strings
    end
end

"""
Determine the appropriate sequence type for reconstruction from the first step.
"""
function _get_sequence_type_for_path(step::WalkStep{T}, graph) where {T}
    vertex_data = graph[step.vertex_label]

    if hasfield(typeof(vertex_data), :sequence)
        # BioSequence graph: use the sequence type from vertex data
        return typeof(vertex_data.sequence)
    elseif hasfield(typeof(vertex_data), :Kmer)
        # K-mer graph: determine sequence type from k-mer
        kmer = vertex_data.Kmer
        return _sequence_type_from_kmer_type(typeof(kmer))
    elseif hasfield(typeof(vertex_data), :canonical_kmer)
        # Legacy K-mer graph: determine sequence type from k-mer
        kmer = vertex_data.canonical_kmer
        return _sequence_type_from_kmer_type(typeof(kmer))
    else
        # Direct k-mer labels
        return _sequence_type_from_kmer_type(T)
    end
end

"""
Map k-mer type to corresponding sequence type.
"""
function _sequence_type_from_kmer_type(kmer_type::Type)
    if kmer_type <: AbstractString
        return String
    end

    # For Kmers.jl types
    if kmer_type <: Kmers.DNAKmer
        return BioSequences.LongDNA{4}
    elseif kmer_type <: Kmers.RNAKmer
        return BioSequences.LongRNA{4}
    elseif kmer_type <: Kmers.AAKmer
        return BioSequences.LongAA
    end

    # Fallback: try to infer from type parameters
    if length(kmer_type.parameters) >= 1
        alphabet_type = kmer_type.parameters[1]
        if alphabet_type <: BioSequences.DNAAlphabet
            return BioSequences.LongDNA{4}
        elseif alphabet_type <: BioSequences.RNAAlphabet
            return BioSequences.LongRNA{4}
        elseif alphabet_type <: BioSequences.AminoAcidAlphabet
            return BioSequences.LongAA
        end
    end

    # Default fallback
    return String
end

"""
Get empty sequence for a given label type.
"""
function _get_empty_sequence_for_label_type(::Type{T}) where {T}
    if T <: Kmers.DNAKmer
        return BioSequences.LongDNA{4}()
    elseif T <: Kmers.RNAKmer
        return BioSequences.LongRNA{4}()
    elseif T <: Kmers.AAKmer
        return BioSequences.LongAA()
    elseif T <: BioSequences.LongDNA
        return BioSequences.LongDNA{4}()
    elseif T <: BioSequences.LongRNA
        return BioSequences.LongRNA{4}()
    elseif T <: BioSequences.LongAA
        return BioSequences.LongAA()
    else
        return ""
    end
end
