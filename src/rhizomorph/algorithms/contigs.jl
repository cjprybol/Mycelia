# Contig Extraction Algorithms
#
# Ports contig finding utilities from legacy graph code and adapts them
# to Rhizomorph's type-safe vertex data (k-mers, BioSequences, and strings).

"""
    ContigPath{T, S}

Represents a linear path through the graph forming a contig.

# Fields
- `vertices::Vector{T}`: Ordered vertex labels in the contig
- `sequence::S`: Reconstructed contig sequence
- `coverage_profile::Vector{Float64}`: Per-vertex support profile
- `length::Int`: Sequence length
- `n50_contribution::Float64`: Reserved slot for downstream N50 calculations

# Example
```julia
contigs = Mycelia.Rhizomorph.find_contigs_next(graph; min_contig_length=500)
```
"""
struct ContigPath{T, S}
    vertices::Vector{T}
    sequence::S
    coverage_profile::Vector{Float64}
    length::Int
    n50_contribution::Float64

    function ContigPath(vertices::Vector{T}, sequence::S, coverage::Vector{Float64}) where {
            T, S}
        new{T, S}(vertices, sequence, coverage, length(sequence), 0.0)
    end
end

# Reverse-complement partner of a vertex label, or `nothing` when the label has
# no defined RC (string / BioSequence / amino-acid graphs). Only nucleotide
# k-mer labels are RC-dedupable; the typed methods below give a zero-overhead,
# type-stable dispatch (the generic fallback returns `nothing`). Defined above
# the docstring so the docstring binds to `find_contigs_next`, not this helper.
_rc_partner_label(::Any) = nothing
function _rc_partner_label(
        label::Kmers.Kmer{A}) where {A <: BioSequences.NucleicAcidAlphabet}
    return BioSequences.reverse_complement(label)
end

"""
    find_contigs_next(graph::MetaGraphsNext.MetaGraph; min_contig_length::Int=500)

Extract linear contigs from the assembly graph. Returns contigs whose assembled
sequence length is at least `min_contig_length`.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Graph to scan for linear contigs
- `min_contig_length::Int=500`: Minimum reconstructed contig length to retain

# Returns
- `Vector{ContigPath}`: Contigs sorted by descending sequence length

# Example
```julia
contigs = Mycelia.Rhizomorph.find_contigs_next(graph; min_contig_length=1000)
```
"""
function find_contigs_next(graph::MetaGraphsNext.MetaGraph; min_contig_length::Int = 500,
        rc_aware::Bool = false)
    labels = collect(MetaGraphsNext.labels(graph))
    if isempty(labels)
        return ContigPath{Any, Any}[]
    end

    contigs = Vector{ContigPath}()
    visited = Set{eltype(labels)}()

    for start_vertex in labels
        if start_vertex in visited
            continue
        end

        path = find_linear_path(graph, start_vertex, visited)

        if !isempty(path)
            sequence = generate_contig_sequence(graph, path)
            coverage_profile = generate_coverage_profile(graph, path)

            if length(sequence) >= min_contig_length
                push!(contigs, ContigPath(path, sequence, coverage_profile))
            end

            for vertex in path
                push!(visited, vertex)
                # rc_aware: on a DoubleStrand nucleotide k-mer graph, every vertex
                # has a distinct reverse-complement vertex representing the SAME
                # genomic locus read on the opposite strand. Marking that RC partner
                # visited prevents the traversal from independently walking the
                # reverse strand and emitting a second, redundant copy of every
                # contig (the source of QUAST duplication ~2.0). This is a
                # structural fix: unlike post-hoc whole-contig string dedup, it also
                # removes RC twins whose fragment breakpoints are OFFSET between the
                # two strands (which string dedup silently misses). Dispatch is
                # type-based (nucleotide k-mer labels only), so it is inert on
                # string / BioSequence / amino-acid graphs; on a nucleotide graph it
                # is a true no-op only when no RC vertex is present. Caveat: like all
                # RC-collapsing (canonical) de Bruijn assembly, a genuine inverted-
                # repeat locus shares vertices with another locus's RC and collapses
                # too — the standard de Bruijn RC ambiguity, not a regression.
                if rc_aware
                    rc = _rc_partner_label(vertex)
                    if rc !== nothing
                        push!(visited, rc)
                    end
                end
            end
        end
    end

    return sort_contigs_by_length(contigs)
end

"""
    find_linear_path(graph::MetaGraphsNext.MetaGraph, start_vertex, visited::Set)

Trace a maximal linear path extending forward and backward from `start_vertex`.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Graph to traverse
- `start_vertex`: Seed vertex label
- `visited::Set`: Vertices already assigned to earlier contigs

# Returns
- `Vector`: Ordered path of vertex labels, or an empty vector if `start_vertex`
  has already been visited

# Example
```julia
labels = collect(MetaGraphsNext.labels(graph))
path = Mycelia.Rhizomorph.find_linear_path(graph, first(labels), Set())
```
"""
function find_linear_path(graph::MetaGraphsNext.MetaGraph, start_vertex, visited::Set)
    if start_vertex in visited
        return Vector{typeof(start_vertex)}()
    end

    path = [start_vertex]
    current = start_vertex
    # `path`/`backward_path` remain ordered Vectors (needed to return the path in
    # order), but membership tests against a Vector are an O(L) linear scan, so a
    # contig of length L costs O(L^2) — the residual super-linear term that made
    # 48kb reassembly quadratic (td-kokn). Maintain a parallel Set for O(1)
    # membership; push to both the Vector (order) and the Set (membership) at each
    # extension. `visited` is already a Set (O(1)).
    path_set = Set{typeof(start_vertex)}((start_vertex,))

    while true
        out_neighbors = Rhizomorph.get_outgoing_neighbors(graph, current)
        valid_neighbors = [n for n in out_neighbors if !(n in visited) && !(n in path_set)]

        next_vertex = _select_linear_neighbor(graph, current, valid_neighbors; direction = :out)
        if next_vertex === nothing
            break
        end

        if !_edge_is_dominant_among_incoming(graph, current, next_vertex)
            break
        end

        push!(path, next_vertex)
        push!(path_set, next_vertex)
        current = next_vertex
    end

    current = start_vertex
    backward_path = Vector{typeof(start_vertex)}()
    backward_set = Set{typeof(start_vertex)}()

    while true
        in_neighbors = Rhizomorph.get_incoming_neighbors(graph, current)
        valid_neighbors = [n
                           for n in in_neighbors
                           if !(n in visited) && !(n in path_set) && !(n in backward_set)]

        prev_vertex = _select_linear_neighbor(graph, current, valid_neighbors; direction = :in)
        if prev_vertex === nothing
            break
        end

        if !_edge_is_dominant_among_outgoing(graph, prev_vertex, current)
            break
        end

        pushfirst!(backward_path, prev_vertex)
        push!(backward_set, prev_vertex)
        current = prev_vertex
    end

    return [backward_path; path]
end

const _DOMINANT_EDGE_RATIO = 2.0

function _edge_support(graph, src, dst)
    if !haskey(graph, src, dst)
        return 0
    end
    edge_data = graph[src, dst]
    if Rhizomorph._type_has_evidence_map(typeof(edge_data))
        return Rhizomorph.count_evidence(edge_data)
    end
    # Reduced edge types (Lightweight/Ultralight/*Quality) drop the evidence dict
    # and store aggregated coverage as `total_count`. Without this branch every
    # reduced edge falls through to the constant `1` below, so at any branch
    # vertex `_dominant_neighbor` sees all-tied support (1 >= 2*1 is false),
    # never resolves the branch, and `find_linear_path` breaks. On real reads
    # (ubiquitous error tips) this fragments the assembly and collapses genome
    # fraction, while clean/linear fixtures — which never hit a branch — stay
    # identical to :full. `count_evidence` is defined for the reduced types and
    # returns `total_count`, matching full-mode edge coverage.
    if hasfield(typeof(edge_data), :total_count)
        return Rhizomorph.count_evidence(edge_data)
    end
    if hasfield(typeof(edge_data), :coverage)
        return length(edge_data.coverage)
    end
    return 1
end

function _select_linear_neighbor(graph, current, neighbors; direction::Symbol)
    if isempty(neighbors)
        return nothing
    end
    if length(neighbors) == 1
        return neighbors[1]
    end
    return _dominant_neighbor(graph, current, neighbors; direction = direction)
end

function _dominant_neighbor(graph, current, neighbors; direction::Symbol)
    supports = Vector{Tuple{eltype(neighbors), Int}}(undef, length(neighbors))
    for (idx, neighbor) in enumerate(neighbors)
        support = direction == :out ? _edge_support(graph, current, neighbor) :
                  _edge_support(graph, neighbor, current)
        supports[idx] = (neighbor, support)
    end
    sort!(supports, by = last, rev = true)

    best_neighbor, best_support = supports[1]
    second_support = length(supports) > 1 ? supports[2][2] : 0

    if best_support >= _DOMINANT_EDGE_RATIO * max(second_support, 1)
        return best_neighbor
    end

    return nothing
end

function _edge_is_dominant_among_incoming(graph, src, dst)
    incoming = Rhizomorph.get_incoming_neighbors(graph, dst)
    if length(incoming) <= 1
        return true
    end
    dominant = _dominant_neighbor(graph, dst, incoming; direction = :in)
    return dominant == src
end

function _edge_is_dominant_among_outgoing(graph, src, dst)
    outgoing = Rhizomorph.get_outgoing_neighbors(graph, src)
    if length(outgoing) <= 1
        return true
    end
    dominant = _dominant_neighbor(graph, src, outgoing; direction = :out)
    return dominant == dst
end

"""
    generate_contig_sequence(graph::MetaGraphsNext.MetaGraph, path::Vector)

Reconstruct the contig sequence represented by `path`.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Source graph
- `path::Vector`: Ordered path of vertex labels

# Returns
- Sequence object or `String`: Assembled sequence using graph-specific overlap rules

# Example
```julia
contigs = Mycelia.Rhizomorph.find_contigs_next(graph; min_contig_length=1)
sequence = Mycelia.Rhizomorph.generate_contig_sequence(graph, first(contigs).vertices)
```
"""
function generate_contig_sequence(
        graph::MetaGraphsNext.MetaGraph{
            <:Integer, <:Any, T, <:Any, <:Any, <:Any, <:Any, <:Any},
        path::Vector{T}) where {T}
    if isempty(path)
        return ""
    end

    first_vertex_data = graph[path[1]]

    if hasfield(typeof(first_vertex_data), :Kmer)
        # Canonical (undirected) nucleotide k-mer graphs merge each k-mer with its
        # reverse complement onto one canonical vertex, so consecutive labels are
        # not guaranteed to overlap in their stored orientation. assemble_path_sequence
        # assumes a fixed forward orientation, which yields an invalid contig on a
        # canonical graph. Recover each k-mer's orientation from the (k-1) overlap
        # instead, so canonical contigs match the DoubleStrand reconstruction.
        SequenceType = Rhizomorph._sequence_type_from_kmer_type(T)
        if !Graphs.is_directed(graph) && Rhizomorph._label_has_reverse_complement(T) &&
           SequenceType <: BioSequences.LongSequence
            return Rhizomorph._reconstruct_oriented_kmer_path(path, SequenceType, graph)
        end
        # K-mer graph: reconstruct using overlap logic without string conversion
        return Rhizomorph.assemble_path_sequence(path)
    elseif hasfield(typeof(first_vertex_data), :sequence)
        # Variable-length BioSequence graph
        assembled = first_vertex_data.sequence
        SequenceType = typeof(assembled)

        for i in 2:length(path)
            src = path[i - 1]
            dst = path[i]
            edge_overlap = _edge_overlap_length(graph, src, dst)
            next_sequence = graph[dst].sequence

            overlap = min(edge_overlap, length(next_sequence))
            append_part = overlap < length(next_sequence) ?
                          next_sequence[(overlap + 1):end] : SequenceType()
            assembled = assembled * append_part
        end

        return assembled
    else
        # String graphs or other label-only paths
        sequence = string(path[1])

        for i in 2:length(path)
            sequence *= string(path[i])[end:end]
        end

        return sequence
    end
end

"""
    generate_coverage_profile(graph::MetaGraphsNext.MetaGraph, path::Vector)

Compute a per-vertex coverage profile for a contig path.

# Arguments
- `graph::MetaGraphsNext.MetaGraph`: Source graph
- `path::Vector`: Ordered path of vertex labels

# Returns
- `Vector{Float64}`: Coverage estimate for each vertex in `path`

# Example
```julia
profile = Mycelia.Rhizomorph.generate_coverage_profile(graph, path)
```
"""
function generate_coverage_profile(graph::MetaGraphsNext.MetaGraph, path::Vector)
    coverage = Float64[]

    for vertex in path
        if haskey(graph, vertex)
            vertex_data = graph[vertex]
            vertex_coverage = Float64(Rhizomorph.count_evidence(vertex_data))
            push!(coverage, vertex_coverage)
        else
            push!(coverage, 0.0)
        end
    end

    return coverage
end

"""
    sort_contigs_by_length(contigs::Vector{ContigPath})

Sort contigs by descending sequence length.

# Arguments
- `contigs::Vector{ContigPath}`: Contigs to sort

# Returns
- `Vector{ContigPath}`: Sorted contig collection

# Example
```julia
sorted = Mycelia.Rhizomorph.sort_contigs_by_length(contigs)
```
"""
function sort_contigs_by_length(contigs::Vector{ContigPath})
    return sort(contigs, by = c -> c.length, rev = true)
end

"""
Retrieve overlap length from edge data when available.
"""
function _edge_overlap_length(graph::MetaGraphsNext.MetaGraph, src, dst)
    if haskey(graph, src, dst)
        edge_data = graph[src, dst]
        if hasfield(typeof(edge_data), :overlap_length)
            return edge_data.overlap_length
        end
    end
    return 0
end
