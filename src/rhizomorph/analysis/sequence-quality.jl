# Quality metrics for evaluating generated sequences.
#
# Provides GC content, k-mer profiles, character frequency profiles,
# and composite generation quality evaluation.

"""
    gc_content(seq::AbstractString)

Compute GC content of a nucleotide sequence (case-insensitive).

# Returns
- `Float64`: Fraction of G and C characters (0.0 to 1.0). Returns 0.0 for empty sequences.
"""
function gc_content(seq::AbstractString)
    n = length(seq)
    if n == 0
        return 0.0
    end
    gc_count = count(c -> c in ('G', 'C', 'g', 'c'), seq)
    return gc_count / n
end

"""
    kmer_frequency_profile(seq::AbstractString, k::Int)

Compute normalized k-mer frequency profile using a sliding window.

# Returns
- `Dict{String, Float64}`: K-mer to normalized frequency (sums to 1.0).
  Returns empty Dict for sequences shorter than k.
"""
function kmer_frequency_profile(seq::AbstractString, k::Int)
    s = string(seq)
    n = length(s)
    if n < k
        return Dict{String, Float64}()
    end

    counts = Dict{String, Int}()
    total = 0
    for i in 1:(n - k + 1)
        kmer = s[i:(i + k - 1)]
        counts[kmer] = get(counts, kmer, 0) + 1
        total += 1
    end

    if total == 0
        return Dict{String, Float64}()
    end

    profile = Dict{String, Float64}()
    for (kmer, count) in counts
        profile[kmer] = count / total
    end

    return profile
end

"""
    char_frequency_profile(text::AbstractString)

Compute normalized character frequency profile.

# Returns
- `Dict{Char, Float64}`: Character to normalized frequency (sums to 1.0).
  Returns empty Dict for empty strings.
"""
function char_frequency_profile(text::AbstractString)
    n = length(text)
    if n == 0
        return Dict{Char, Float64}()
    end

    counts = Dict{Char, Int}()
    for c in text
        counts[c] = get(counts, c, 0) + 1
    end

    profile = Dict{Char, Float64}()
    for (c, count) in counts
        profile[c] = count / n
    end

    return profile
end

# Metrics that compare the vertices a generated sequence visits with the
# vertices of the training graph.
const _VERTEX_VISIT_METRICS = (:kmer_divergence, :diversity)

const _DEFAULT_QUALITY_METRICS = [:gc_content, :kmer_divergence, :zipf, :diversity]

# Window length assumed for a training graph with no vertices.
const _EMPTY_GRAPH_WINDOW_LENGTH = 3

_label_length(label::AbstractString) = length(label)
_label_length(label) = length(string(label))

function _throw_not_sliding_windows(reason::AbstractString)
    throw(ArgumentError(
        "evaluate_generation_quality: $(reason), so sliding a window over generated " *
        "strings does not recover the vertices they visit and :kmer_divergence and " *
        ":diversity cannot be computed from strings. Pass the results of " *
        "generate_sequences in place of the strings; each result records the " *
        "vertices its walk visited."))
end

# Length `k` of the windows that the vertices of `graph` are, when `graph` is a
# k-mer or n-gram graph: every label has `k` symbols and each vertex repeats the
# last `k - 1` symbols of its predecessor. Throws an `ArgumentError` for any
# other graph (token graphs, overlap graphs), whose vertices a sliding window
# cannot recover.
function _sliding_window_length(graph::MetaGraphsNext.MetaGraph)::Int
    Graphs.nv(graph.graph) == 0 && return _EMPTY_GRAPH_WINDOW_LENGTH
    # K-mer labels share one length by type, and their edges imply k - 1.
    if _graph_label_type(graph) <: Kmers.Kmer
        return length(first(MetaGraphsNext.labels(graph)))
    end

    shortest, longest = extrema(_label_length, MetaGraphsNext.labels(graph))
    if shortest != longest
        _throw_not_sliding_windows(
            "the vertex labels of training_graph have different lengths " *
            "($(shortest) to $(longest) characters)")
    end

    k = shortest
    inferred_overlap = inferred_ngram_overlap(graph)
    for (src, dst) in MetaGraphsNext.edge_labels(graph)
        overlap = _edge_label_overlap(graph, src, dst, inferred_overlap)
        if overlap != UNRECORDED_LABEL_OVERLAP && overlap != k - 1
            _throw_not_sliding_windows(
                "the vertex labels of training_graph have $(k) characters but the " *
                "edge $(repr(src)) -> $(repr(dst)) records an overlap of $(overlap) " *
                "rather than $(k - 1)")
        end
    end
    return k
end

# How often each length-`k` window occurs in `sequences`, counted by character
# so that multibyte text (such as the U+2581 word-boundary marker in
# SentencePiece tokens) is never sliced inside a character.
function _window_visit_counts(sequences::Vector{String}, k::Int)::Dict{String, Int}
    visits = Dict{String, Int}()
    for sequence in sequences
        chars = collect(sequence)
        for i in 1:(length(chars) - k + 1)
            window = String(chars[i:(i + k - 1)])
            visits[window] = get(visits, window, 0) + 1
        end
    end
    return visits
end

# How often the walks behind `generated` visited each vertex.
function _path_visit_counts(generated::AbstractVector{<:NamedTuple})::Dict{String, Int}
    visits = Dict{String, Int}()
    for result in generated
        for step in result.path.steps
            label = string(step.vertex_label)
            visits[label] = get(visits, label, 0) + 1
        end
    end
    return visits
end

function _normalized_profile(counts::Dict{String, Int})::Dict{String, Float64}
    total = sum(values(counts); init = 0)
    profile = Dict{String, Float64}()
    total > 0 || return profile
    for (key, count) in counts
        profile[key] = count / total
    end
    return profile
end

# Share of the training observations that fall on each vertex.
function _training_vertex_profile(graph::MetaGraphsNext.MetaGraph)::Dict{String, Float64}
    counts = Dict{String, Int}()
    for label in MetaGraphsNext.labels(graph)
        vertex_data = graph[label]
        if vertex_data === nothing
            throw(ArgumentError(
                "evaluate_generation_quality: training_graph stores no evidence on " *
                "its vertices, so there is no training profile for :kmer_divergence. " *
                "Pass the evidence graph, not the graph returned by " *
                "weighted_graph_from_rhizomorph."))
        end
        counts[string(label)] = count_evidence(vertex_data)
    end
    return _normalized_profile(counts)
end

function _add_text_metrics!(
        quality::Dict{Symbol, Float64}, metrics::Vector{Symbol}, sequences::Vector{String})
    if :gc_content in metrics
        quality[:gc_content] = Statistics.mean(gc_content(seq) for seq in sequences)
    end

    if :zipf in metrics
        char_counts = Dict{Char, Int}()
        for seq in sequences
            for c in seq
                char_counts[c] = get(char_counts, c, 0) + 1
            end
        end
        freq_vec = collect(values(char_counts))
        quality[:zipf] = isempty(freq_vec) ? 0.0 : estimate_zipf_exponent(freq_vec)
    end
    return quality
end

function _add_vertex_visit_metrics!(
        quality::Dict{Symbol, Float64}, metrics::Vector{Symbol},
        visits::Dict{String, Int}, training_graph::MetaGraphsNext.MetaGraph)
    if :kmer_divergence in metrics
        quality[:kmer_divergence] = jensen_shannon_divergence(
            _normalized_profile(visits), _training_vertex_profile(training_graph))
    end

    if :diversity in metrics
        n_training = Graphs.nv(training_graph.graph)
        quality[:diversity] = n_training > 0 ?
                              min(1.0, length(visits) / n_training) : 0.0
    end
    return quality
end

function _zero_quality(metrics::Vector{Symbol})::Dict{Symbol, Float64}
    return Dict{Symbol, Float64}(metric => 0.0 for metric in metrics)
end

"""
    evaluate_generation_quality(generated, training_graph; metrics=[:gc_content, :kmer_divergence, :zipf, :diversity])

Compare generated sequences against the training data summarized by
`training_graph`.

`generated` is either the generated strings or the results of
`generate_sequences`. The two forms agree on single-strand k-mer and n-gram
graphs. Only the results work for token graphs and overlap graphs, whose
vertices are not fixed-length windows of the text: there the strings alone do not
say which vertices a sequence visited.

# Arguments
- `generated`: `Vector{<:AbstractString}`, or the `Vector` of named tuples
  returned by `generate_sequences` (each with a `sequence` and a `path`)
- `training_graph::MetaGraphsNext.MetaGraph`: Evidence graph the sequences were
  generated from. The graph returned by `weighted_graph_from_rhizomorph` holds no
  evidence and is rejected for `:kmer_divergence`.
- `metrics::Vector{Symbol}`: Metrics to compute

# Metrics
- `:gc_content`: Mean GC content of the generated sequences
- `:kmer_divergence`: Jensen-Shannon divergence (base 2) between how often the
  generated sequences visit each vertex and how often the training data
  observed it. For strings, a visit is a window of one vertex length.
- `:zipf`: Zipf exponent of the generated character frequencies
- `:diversity`: Number of distinct vertices visited divided by the number of
  vertices in `training_graph`, capped at 1.0

# Returns
- `Dict{Symbol, Float64}`: Metric name to value. Every metric is 0.0 when
  `generated` is empty.

# Throws
- `ArgumentError` when `generated` holds strings, `:kmer_divergence` or
  `:diversity` is requested, and `training_graph` is not a k-mer or n-gram graph
- `ArgumentError` when `:kmer_divergence` is requested and `training_graph`
  stores no evidence
- `ArgumentError` when `generated` holds named tuples without the `sequence` and
  `path` of a `generate_sequences` result

# Example
```julia
graph = Mycelia.Rhizomorph.build_token_graph(token_sequences)
weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
results = Mycelia.Rhizomorph.generate_sequences(weighted, 100; walk_length = 50, seed = 42)
quality = Mycelia.Rhizomorph.evaluate_generation_quality(
    results, graph; metrics = [:kmer_divergence, :diversity, :zipf])
```
"""
function evaluate_generation_quality(
        generated::Vector{<:AbstractString},
        training_graph::MetaGraphsNext.MetaGraph;
        metrics::Vector{Symbol} = _DEFAULT_QUALITY_METRICS
)
    needs_visits = any(in(_VERTEX_VISIT_METRICS), metrics)
    # Checked before the empty case so that a graph this method cannot score is
    # reported whether or not any sequences were generated.
    k = needs_visits ? _sliding_window_length(training_graph) : 0
    isempty(generated) && return _zero_quality(metrics)

    sequences = String[string(seq) for seq in generated]
    quality = Dict{Symbol, Float64}()
    _add_text_metrics!(quality, metrics, sequences)
    if needs_visits
        _add_vertex_visit_metrics!(
            quality, metrics, _window_visit_counts(sequences, k), training_graph)
    end
    return quality
end

function evaluate_generation_quality(
        generated::AbstractVector{<:NamedTuple},
        training_graph::MetaGraphsNext.MetaGraph;
        metrics::Vector{Symbol} = _DEFAULT_QUALITY_METRICS
)
    isempty(generated) && return _zero_quality(metrics)
    for result in generated
        if !(haskey(result, :sequence) && haskey(result, :path))
            throw(ArgumentError(
                "evaluate_generation_quality: expected the results of " *
                "generate_sequences, each with a `sequence` and a `path`, but got a " *
                "named tuple with fields $(keys(result))."))
        end
    end

    sequences = String[string(result.sequence) for result in generated]
    quality = Dict{Symbol, Float64}()
    _add_text_metrics!(quality, metrics, sequences)
    if any(in(_VERTEX_VISIT_METRICS), metrics)
        _add_vertex_visit_metrics!(
            quality, metrics, _path_visit_counts(generated), training_graph)
    end
    return quality
end
