# Evidence interface for the `:compact` qualmer profile.
#
# Every function here returns what the same call returns for the equivalent
# `QualmerVertexData` / `QualmerEdgeData` (`:full`), including iteration order.
# Order-free queries read the flat entries directly and allocate nothing per
# entry. Order-dependent queries either reproduce the `:full` key order with a
# keys-only `Dict` replay (`_compact_dataset_key_order`,
# `_compact_observation_key_order`) or build the `:full` containers once
# (`_compact_full_evidence`).

# ============================================================================
# Property interface
# ============================================================================

function Base.getproperty(x::CompactQualmerVertexData{T}, name::Symbol) where {T}
    if name === :evidence
        return CompactEvidenceView{CompactQualmerVertexData{T}, QualityEvidenceEntry}(
            x, nothing)
    end
    return getfield(x, name)
end

function Base.getproperty(x::CompactQualmerEdgeData, name::Symbol)
    if name === :evidence
        return CompactEvidenceView{CompactQualmerEdgeData, EdgeQualityEvidenceEntry}(
            x, nothing)
    end
    return getfield(x, name)
end

# `hasproperty` answers exactly as for the `:full` types, so every
# `hasproperty(x, :evidence)` consumer takes the same branch.
function Base.propertynames(x::CompactQualmerVertexData, private::Bool = false)
    return private ? (fieldnames(typeof(x))..., :evidence) : (:Kmer, :evidence)
end

function Base.propertynames(x::CompactQualmerEdgeData, private::Bool = false)
    return private ? (fieldnames(typeof(x))..., :evidence) : (:evidence,)
end

"""
    _type_has_evidence_map(T) -> Bool

Whether vertex or edge data of type `T` exposes per-observation evidence through
`.evidence`: the `:full` types (an `evidence` field) and the `:compact` types (a
read-only view). Replaces `hasfield(T, :evidence)` where a `:compact` graph must
take the `:full` branch.
"""
function _type_has_evidence_map(::Type{T}) where {T}
    hasfield(T, :evidence) ||
        T <: CompactQualmerData
end

# ============================================================================
# Storage selection for qualmer graph builders and conversions
# ============================================================================

# `:full` storage: `QualmerVertexData` / `QualmerEdgeData`.
struct _FullQualmerStorage end

# `:compact` storage: every vertex and edge of one graph shares `table`.
struct _CompactQualmerStorage
    table::ObservationTable
end

const _QUALMER_STORAGE_PROFILES = (:full, :compact)

function _qualmer_storage(memory_profile::Symbol)
    memory_profile == :full && return _FullQualmerStorage()
    memory_profile == :compact && return _CompactQualmerStorage(ObservationTable())
    throw(ArgumentError(
        "per-observation qualmer storage must be one of $(_QUALMER_STORAGE_PROFILES), " *
        "got :$(memory_profile)"))
end

_qualmer_vertex_type(::_FullQualmerStorage, ::Type{K}) where {K} = QualmerVertexData{K}
function _qualmer_vertex_type(::_CompactQualmerStorage, ::Type{K}) where {K}
    CompactQualmerVertexData{K}
end
_qualmer_edge_type(::_FullQualmerStorage) = QualmerEdgeData
_qualmer_edge_type(::_CompactQualmerStorage) = CompactQualmerEdgeData

_new_qualmer_vertex(::_FullQualmerStorage, kmer) = QualmerVertexData(kmer)
function _new_qualmer_vertex(storage::_CompactQualmerStorage, kmer)
    CompactQualmerVertexData(
        kmer, storage.table)
end
_new_qualmer_edge(::_FullQualmerStorage) = QualmerEdgeData()
_new_qualmer_edge(storage::_CompactQualmerStorage) = CompactQualmerEdgeData(storage.table)

# The storage an existing vertex or edge of a graph uses, so conversions and
# incremental additions create data of the same kind (sharing the same table).
_qualmer_storage_of(::Any) = _FullQualmerStorage()
_qualmer_storage_of(x::CompactQualmerData) = _CompactQualmerStorage(x.table)

# ============================================================================
# Interning
# ============================================================================

# `===` compares `String`s by content, but `Base.summarysize` charges each
# `String` object it reaches by address, so object identity is the data pointer.
_compact_same_string_object(a::String, b::String)::Bool = pointer(a) == pointer(b)

function _compact_note_alias!(table::ObservationTable, stored::String, incoming::String)
    _compact_same_string_object(stored, incoming) && return nothing
    last_alias = table.last_alias
    if last_alias !== nothing && _compact_same_string_object(last_alias, incoming)
        return nothing
    end
    table.alias_string_bytes += sizeof(Int) + sizeof(incoming)
    table.last_alias = incoming
    return nothing
end

function _compact_intern_observation!(table::ObservationTable, id::String)::UInt32
    index = get(table.observation_index, id, UInt32(0))
    if index == UInt32(0)
        length(table.observation_ids) < typemax(UInt32) || throw(ArgumentError(
            "compact qualmer evidence holds at most $(typemax(UInt32) - 1) observation IDs"))
        push!(table.observation_ids, id)
        index = UInt32(length(table.observation_ids))
        table.observation_index[id] = index
    else
        _compact_note_alias!(table, table.observation_ids[index], id)
    end
    return index
end

function _compact_intern_dataset!(table::ObservationTable, id::String)::UInt16
    index = get(table.dataset_index, id, UInt16(0))
    if index == UInt16(0)
        length(table.dataset_ids) < typemax(UInt16) || throw(ArgumentError(
            "compact qualmer evidence holds at most $(typemax(UInt16) - 1) dataset IDs"))
        push!(table.dataset_ids, id)
        index = UInt16(length(table.dataset_ids))
        table.dataset_index[id] = index
    else
        _compact_note_alias!(table, table.dataset_ids[index], id)
    end
    return index
end

# Table index of `dataset_id`, or 0 when it was never interned. Entries never
# hold dataset 0, so a 0 matches nothing.
function _compact_dataset_lookup(table::ObservationTable, dataset_id)::UInt16
    return get(table.dataset_index, dataset_id, UInt16(0))
end

function _compact_position(position::Integer)::Int32
    if !(typemin(Int32) <= position <= typemax(Int32))
        throw(ArgumentError(
            "compact qualmer evidence stores positions as Int32; got $(position)"))
    end
    return Int32(position)
end

function _compact_bytes_equal(
        buffer::Vector{UInt8}, offset::Int, scores::AbstractVector{UInt8})::Bool
    @inbounds for j in eachindex(scores)
        buffer[offset + j] == scores[j] || return false
    end
    return true
end

function _compact_width_error(kind::String, expected::Int, got::Int)
    throw(ArgumentError(
        "compact qualmer evidence requires every $(kind) quality vector on one " *
        "vertex or edge to have the same length; expected $(expected), got $(got)"))
end

# ============================================================================
# Adding evidence
# ============================================================================

"""
    add_evidence!(vertex::CompactQualmerVertexData, dataset_id, observation_id, entry::QualityEvidenceEntry)

Add a quality evidence entry. An entry equal (dataset, observation, position,
strand, quality bytes) to one already present is ignored, as the `:full` `Set`
ignores it.

# Throws
- `ArgumentError` if `entry.quality_scores` differs in length from the vertex's
  existing entries, or `entry.position` does not fit in `Int32`. Graph builders
  always store length-k vectors.
"""
function add_evidence!(
        vertex::CompactQualmerVertexData,
        dataset_id::String,
        observation_id::String,
        entry::QualityEvidenceEntry
)
    position = _compact_position(entry.position)
    scores = entry.quality_scores
    width = length(scores)
    entries = vertex.entries
    quality = vertex.quality
    n = length(entries)
    if n > 0
        stored_width = div(length(quality), n)
        stored_width == width || _compact_width_error("vertex", stored_width, width)
    end
    table = vertex.table
    dataset = _compact_intern_dataset!(table, dataset_id)
    observation = _compact_intern_observation!(table, observation_id)
    strand = entry.strand
    first_of_observation = true
    @inbounds for i in 1:n
        stored = entries[i]
        (stored.observation == observation && stored.dataset == dataset) || continue
        first_of_observation = false
        if stored.position == position && stored.strand == strand &&
           _compact_bytes_equal(quality, (i - 1) * width, scores)
            return vertex
        end
    end
    push!(entries,
        CompactQualityEntry(observation, position, dataset, first_of_observation, strand))
    append!(quality, scores)
    if first_of_observation
        vertex.observation_count += UInt32(1)
    end
    return vertex
end

"""
    add_evidence!(edge::CompactQualmerEdgeData, dataset_id, observation_id, entry::EdgeQualityEvidenceEntry)

Edge counterpart of the vertex method. `from_quality` and `to_quality` must have
the same length, and that length must match the edge's existing entries.
"""
function add_evidence!(
        edge::CompactQualmerEdgeData,
        dataset_id::String,
        observation_id::String,
        entry::EdgeQualityEvidenceEntry
)
    from_position = _compact_position(entry.from_position)
    to_position = _compact_position(entry.to_position)
    from_scores = entry.from_quality
    to_scores = entry.to_quality
    width = length(from_scores)
    length(to_scores) == width || _compact_width_error("edge to", width, length(to_scores))
    entries = edge.entries
    quality = edge.quality
    n = length(entries)
    if n > 0
        stored_width = div(length(quality), 2n)
        stored_width == width || _compact_width_error("edge", stored_width, width)
    end
    table = edge.table
    dataset = _compact_intern_dataset!(table, dataset_id)
    observation = _compact_intern_observation!(table, observation_id)
    strand = entry.strand
    first_of_observation = true
    @inbounds for i in 1:n
        stored = entries[i]
        (stored.observation == observation && stored.dataset == dataset) || continue
        first_of_observation = false
        offset = (i - 1) * 2width
        if stored.from_position == from_position && stored.to_position == to_position &&
           stored.strand == strand &&
           _compact_bytes_equal(quality, offset, from_scores) &&
           _compact_bytes_equal(quality, offset + width, to_scores)
            return edge
        end
    end
    push!(entries,
        CompactEdgeQualityEntry(observation, from_position, to_position, dataset,
            first_of_observation, strand))
    append!(quality, from_scores)
    append!(quality, to_scores)
    if first_of_observation
        edge.observation_count += UInt32(1)
    end
    return edge
end

# ============================================================================
# Strand-flipped copies (double-strand conversion)
# ============================================================================
#
# `_convert_to_doublestrand` adds `flip_evidence_strand(entry)` of every entry of
# a vertex (edge) to its reverse-complement vertex (edge), in `:full` iteration
# order. For `:compact` data the same additions are made here directly on the
# flat arrays: the table indices are reused, the strand is flipped and each
# quality slice is copied reversed, with the deduplication of `add_evidence!`.

@inline function _compact_slice_byte(
        source::Vector{UInt8}, offset::Int, width::Int, j::Int, reversed::Bool)::UInt8
    return @inbounds reversed ? source[offset + width + 1 - j] : source[offset + j]
end

function _compact_slice_equal(buffer::Vector{UInt8}, buffer_offset::Int,
        source::Vector{UInt8}, source_offset::Int, width::Int, reversed::Bool)::Bool
    @inbounds for j in 1:width
        buffer[buffer_offset + j] ==
        _compact_slice_byte(source, source_offset, width, j, reversed) || return false
    end
    return true
end

function _compact_append_slice!(buffer::Vector{UInt8}, source::Vector{UInt8},
        source_offset::Int, width::Int, reversed::Bool)
    start = length(buffer)
    resize!(buffer, start + width)
    @inbounds for j in 1:width
        buffer[start + j] = _compact_slice_byte(source, source_offset, width, j, reversed)
    end
    return buffer
end

_compact_flip(strand::StrandOrientation) = strand == Forward ? Reverse : Forward

function _compact_add_flipped!(
        dest::CompactQualmerVertexData, source::CompactQualmerVertexData, i::Int)
    source_entries = source.entries
    width = div(length(source.quality), length(source_entries))
    stored = source_entries[i]
    strand = _compact_flip(stored.strand)
    source_offset = (i - 1) * width
    entries = dest.entries
    quality = dest.quality
    n = length(entries)
    if n > 0
        stored_width = div(length(quality), n)
        stored_width == width || _compact_width_error("vertex", stored_width, width)
    end
    first_of_observation = true
    @inbounds for j in 1:n
        candidate = entries[j]
        (candidate.observation == stored.observation &&
         candidate.dataset == stored.dataset) || continue
        first_of_observation = false
        if candidate.position == stored.position && candidate.strand == strand &&
           _compact_slice_equal(quality, (j - 1) * width, source.quality, source_offset,
               width, true)
            return dest
        end
    end
    push!(entries,
        CompactQualityEntry(stored.observation, stored.position, stored.dataset,
            first_of_observation, strand))
    _compact_append_slice!(quality, source.quality, source_offset, width, true)
    if first_of_observation
        dest.observation_count += UInt32(1)
    end
    return dest
end

function _compact_add_flipped!(
        dest::CompactQualmerEdgeData, source::CompactQualmerEdgeData, i::Int)
    source_entries = source.entries
    width = div(length(source.quality), 2 * length(source_entries))
    stored = source_entries[i]
    strand = _compact_flip(stored.strand)
    source_offset = (i - 1) * 2width
    entries = dest.entries
    quality = dest.quality
    n = length(entries)
    if n > 0
        stored_width = div(length(quality), 2n)
        stored_width == width || _compact_width_error("edge", stored_width, width)
    end
    first_of_observation = true
    @inbounds for j in 1:n
        candidate = entries[j]
        (candidate.observation == stored.observation &&
         candidate.dataset == stored.dataset) || continue
        first_of_observation = false
        offset = (j - 1) * 2width
        if candidate.from_position == stored.from_position &&
           candidate.to_position == stored.to_position && candidate.strand == strand &&
           _compact_slice_equal(
               quality, offset, source.quality, source_offset, width, true) &&
           _compact_slice_equal(quality, offset + width, source.quality,
               source_offset + width, width, true)
            return dest
        end
    end
    push!(entries,
        CompactEdgeQualityEntry(stored.observation, stored.from_position,
            stored.to_position, stored.dataset, first_of_observation, strand))
    _compact_append_slice!(quality, source.quality, source_offset, width, true)
    _compact_append_slice!(quality, source.quality, source_offset + width, width, true)
    if first_of_observation
        dest.observation_count += UInt32(1)
    end
    return dest
end

"""
    _compact_full_order(x) -> Vector{Int}

Indices of `x.entries` in the order the equivalent `:full` evidence iterates
(dataset `Dict`, then observation `Dict`, then entry `Set`). Builds key-only
`Dict` replays, and a `Set` only for an observation with more than one entry.
"""
function _compact_full_order(x::CompactQualmerData)::Vector{Int}
    entries = x.entries
    n = length(entries)
    n <= 1 && return collect(1:n)
    table = x.table
    first_dataset = entries[1].dataset
    dataset_order = if all(stored -> stored.dataset == first_dataset, entries)
        UInt16[first_dataset]
    else
        UInt16[table.dataset_index[key] for key in keys(_compact_dataset_key_order(x))]
    end
    order = Int[]
    sizehint!(order, n)
    E = _compact_full_entry_type(x)
    for dataset in dataset_order
        observation_count = 0
        only_observation = UInt32(0)
        for stored in entries
            (stored.dataset == dataset && stored.first_of_observation) || continue
            observation_count += 1
            only_observation = stored.observation
        end
        observation_order = observation_count == 1 ? UInt32[only_observation] :
                            UInt32[table.observation_index[key]
                                   for key in
                                       keys(_compact_observation_key_order(x, dataset))]
        for observation in observation_order
            first_index = length(order) + 1
            for i in 1:n
                stored = entries[i]
                (stored.dataset == dataset && stored.observation == observation) &&
                    push!(order, i)
            end
            group = length(order) - first_index + 1
            group <= 1 && continue
            # Several entries for one observation: order them as the `Set`
            # `:full` grew from them (in insertion order) iterates.
            indices = order[first_index:end]
            entry_set = Set{E}()
            for i in indices
                push!(entry_set, _compact_quality_entry(x, i))
            end
            position = first_index
            for entry in entry_set
                match = findfirst(i -> isequal(_compact_quality_entry(x, i), entry), indices)
                order[position] = indices[match]
                position += 1
            end
        end
    end
    return order
end

"""
    _compact_add_flipped_evidence!(dest, source)

Add the strand-flipped copy of every entry of `source` to `dest`, in `:full`
iteration order: what `_convert_to_doublestrand` does for `:full` data with
`add_evidence!(dest, dataset_id, observation_id, flip_evidence_strand(entry))`.
"""
function _compact_add_flipped_evidence!(
        dest::CompactQualmerData, source::CompactQualmerData)
    dest.table === source.table || throw(ArgumentError(
        "flipped compact evidence must stay within one ObservationTable"))
    for i in _compact_full_order(source)
        _compact_add_flipped!(dest, source, i)
    end
    return dest
end

# ============================================================================
# Container-rebuild marks and the :full replay
# ============================================================================

# Record that `:full` would rebuild this object's evidence containers now
# (`_copy_evidence_data` / `_move_evidence_containers`). A rebuild of empty
# evidence leaves nothing to rebuild and is not recorded.
function _compact_push_mark(marks::NTuple{2, UInt32}, count::Int)::NTuple{2, UInt32}
    count == 0 && return marks
    mark = UInt32(count)
    marks[1] == 0 && return (mark, UInt32(0))
    marks[2] == 0 && return (marks[1], mark)
    throw(ArgumentError(
        "compact qualmer evidence records at most two evidence-container rebuilds " *
        "(double-strand conversions) per vertex or edge; convert from a :full graph " *
        "or rebuild the graph instead"))
end

function _compact_quality_entry(x::CompactQualmerVertexData, i::Int)::QualityEvidenceEntry
    entries = x.entries
    width = div(length(x.quality), length(entries))
    stored = entries[i]
    offset = (i - 1) * width
    return QualityEvidenceEntry(Int(stored.position), stored.strand,
        x.quality[(offset + 1):(offset + width)])
end

function _compact_quality_entry(x::CompactQualmerEdgeData, i::Int)::EdgeQualityEvidenceEntry
    entries = x.entries
    width = div(length(x.quality), 2 * length(entries))
    stored = entries[i]
    offset = (i - 1) * 2width
    return EdgeQualityEvidenceEntry(Int(stored.from_position), Int(stored.to_position),
        stored.strand, x.quality[(offset + 1):(offset + width)],
        x.quality[(offset + width + 1):(offset + 2width)])
end

function _compact_replay_range!(full, x::CompactQualmerData, first_index::Int, last_index::Int)
    table = x.table
    entries = x.entries
    for i in first_index:last_index
        stored = entries[i]
        add_evidence!(full, table.dataset_ids[stored.dataset],
            table.observation_ids[stored.observation], _compact_quality_entry(x, i))
    end
    return full
end

_compact_empty_full(x::CompactQualmerVertexData) = QualmerVertexData(x.Kmer)
_compact_empty_full(::CompactQualmerEdgeData) = QualmerEdgeData()

"""
    _compact_full_data(x) -> QualmerVertexData or QualmerEdgeData

The `:full` object holding `x`'s evidence, built by the operations `:full` would
have performed: `add_evidence!` for every entry in insertion order, with
`_move_evidence_containers` at each recorded rebuild mark. Its containers
therefore have the same layout, and iterate in the same order, as the `:full`
object would. (Duplicate entries are absent from the replay; adding one to a
`Set` that holds it changes nothing.)
"""
function _compact_full_data(x::CompactQualmerData)
    full = _compact_empty_full(x)
    first_index = 1
    for mark in x.rebuild_marks
        mark == 0 && break
        _compact_replay_range!(full, x, first_index, Int(mark))
        full = _move_evidence_containers(full)
        first_index = Int(mark) + 1
    end
    _compact_replay_range!(full, x, first_index, length(x.entries))
    return full
end

_compact_full_evidence(x::CompactQualmerData) = getfield(_compact_full_data(x), :evidence)

# Keys-only replays. A `Dict`'s slot layout depends only on its keys and the
# sequence of insertions and resizes, not on its values, so a `Dict{String,
# Nothing}` driven through the same insertions (and the same rebuild at each
# mark: an empty dataset `Dict`, an observation `Dict` pre-sized with
# `sizehint!`) iterates its keys in the order the `:full` container does.
function _compact_rebuilt_keys(keys::Dict{String, Nothing}, presize::Bool)
    rebuilt = presize ? sizehint!(Dict{String, Nothing}(), length(keys)) :
              Dict{String, Nothing}()
    for key in Base.keys(keys)
        rebuilt[key] = nothing
    end
    return rebuilt
end

function _compact_dataset_key_order(x::CompactQualmerData)::Dict{String, Nothing}
    table = x.table
    entries = x.entries
    keys = Dict{String, Nothing}()
    first_index = 1
    for mark in x.rebuild_marks
        mark == 0 && break
        for i in first_index:Int(mark)
            stored = entries[i]
            stored.first_of_observation || continue
            keys[table.dataset_ids[stored.dataset]] = nothing
        end
        keys = _compact_rebuilt_keys(keys, false)
        first_index = Int(mark) + 1
    end
    for i in first_index:length(entries)
        stored = entries[i]
        stored.first_of_observation || continue
        keys[table.dataset_ids[stored.dataset]] = nothing
    end
    return keys
end

function _compact_observation_key_order(
        x::CompactQualmerData, dataset::UInt16)::Dict{String, Nothing}
    table = x.table
    entries = x.entries
    keys = Dict{String, Nothing}()
    first_index = 1
    for mark in x.rebuild_marks
        mark == 0 && break
        for i in first_index:Int(mark)
            stored = entries[i]
            (stored.first_of_observation && stored.dataset == dataset) || continue
            keys[table.observation_ids[stored.observation]] = nothing
        end
        keys = _compact_rebuilt_keys(keys, true)
        first_index = Int(mark) + 1
    end
    for i in first_index:length(entries)
        stored = entries[i]
        (stored.first_of_observation && stored.dataset == dataset) || continue
        keys[table.observation_ids[stored.observation]] = nothing
    end
    return keys
end

# ============================================================================
# Rebuild hooks used by the double-strand conversion
# ============================================================================

function _empty_evidence_data(x::CompactQualmerVertexData)
    return CompactQualmerVertexData(x.Kmer, x.table)
end
_empty_evidence_data(x::CompactQualmerEdgeData) = CompactQualmerEdgeData(x.table)

function _compact_rebuilt_copy(x::CompactQualmerData, entries, quality)
    dest = _empty_evidence_data(x)
    append!(dest.entries, entries)
    append!(dest.quality, quality)
    dest.rebuild_marks = _compact_push_mark(x.rebuild_marks, length(x.entries))
    dest.observation_count = x.observation_count
    return dest
end

"""
    _copy_evidence_data(x::CompactQualmerData)

`:compact` counterpart of the `:full` container copy: a new object with copies of
`x`'s entries and quality bytes, recording the rebuild `:full` performs here so
its view keeps the `:full` iteration order.
"""
_copy_evidence_data(x::CompactQualmerData) = _compact_rebuilt_copy(x, x.entries, x.quality)

"""
    _move_evidence_containers(x::CompactQualmerData)

Same as `_copy_evidence_data`, recording the same rebuild. The arrays are
copied, not taken, so `x` stays valid: the double-strand conversion reads each
input vertex's flipped entries from `x` after this call
(`_compact_add_flipped_evidence!`).
"""
function _move_evidence_containers(x::CompactQualmerData)
    return _compact_rebuilt_copy(x, x.entries, x.quality)
end

# ============================================================================
# Read-only views
# ============================================================================

function _compact_readonly_error()
    throw(ArgumentError(
        "compact qualmer evidence is read-only through `.evidence`; " *
        "use `add_evidence!` to add evidence"))
end

function _compact_materialize!(view::CompactEvidenceView{D, E}) where {D, E}
    materialized = view.materialized
    if materialized === nothing
        materialized = _compact_full_evidence(view.data)::Dict{
            String, Dict{String, Set{E}}}
        view.materialized = materialized
    end
    return materialized
end

function _compact_dataset_count(x::CompactQualmerData)::Int
    entries = x.entries
    isempty(entries) && return 0
    first_dataset = entries[1].dataset
    all(stored -> stored.dataset == first_dataset, entries) && return 1
    return length(_compact_dataset_key_order(x))
end

Base.length(view::CompactEvidenceView) = _compact_dataset_count(view.data)
Base.isempty(view::CompactEvidenceView) = isempty(view.data.entries)

function Base.haskey(view::CompactEvidenceView, dataset_id)
    dataset_id isa AbstractString || return false
    dataset = _compact_dataset_lookup(view.data.table, dataset_id)
    dataset == 0 && return false
    return any(stored -> stored.dataset == dataset, view.data.entries)
end

function Base.iterate(view::CompactEvidenceView{D, E}, state...) where {D, E}
    next = iterate(_compact_materialize!(view), state...)
    next === nothing && return nothing
    (dataset_id, observations), new_state = next
    return (dataset_id => ReadOnlyObservationEvidence{E}(observations), new_state)
end

function Base.getindex(view::CompactEvidenceView{D, E}, dataset_id) where {D, E}
    return ReadOnlyObservationEvidence{E}(_compact_materialize!(view)[dataset_id])
end

function Base.get(view::CompactEvidenceView{D, E}, dataset_id, default) where {D, E}
    observations = get(_compact_materialize!(view), dataset_id, nothing)
    return observations === nothing ? default :
           ReadOnlyObservationEvidence{E}(observations)
end

function Base.get(f::Base.Callable, view::CompactEvidenceView{D, E}, dataset_id) where {
        D, E}
    observations = get(_compact_materialize!(view), dataset_id, nothing)
    return observations === nothing ? f() : ReadOnlyObservationEvidence{E}(observations)
end

Base.keys(view::CompactEvidenceView) = keys(_compact_materialize!(view))

Base.setindex!(::CompactEvidenceView, value, key) = _compact_readonly_error()
Base.delete!(::CompactEvidenceView, key) = _compact_readonly_error()
Base.empty!(::CompactEvidenceView) = _compact_readonly_error()
Base.pop!(::CompactEvidenceView, key) = _compact_readonly_error()
Base.pop!(::CompactEvidenceView, key, default) = _compact_readonly_error()
Base.get!(::CompactEvidenceView, key, default) = _compact_readonly_error()
Base.get!(::Base.Callable, ::CompactEvidenceView, key) = _compact_readonly_error()

Base.length(observations::ReadOnlyObservationEvidence) = length(observations.dict)
Base.isempty(observations::ReadOnlyObservationEvidence) = isempty(observations.dict)
Base.haskey(observations::ReadOnlyObservationEvidence, key) = haskey(observations.dict, key)
Base.keys(observations::ReadOnlyObservationEvidence) = keys(observations.dict)

function Base.iterate(observations::ReadOnlyObservationEvidence{E}, state...) where {E}
    next = iterate(observations.dict, state...)
    next === nothing && return nothing
    (observation_id, entries), new_state = next
    return (observation_id => ReadOnlyEvidenceSet{E}(entries), new_state)
end

function Base.getindex(observations::ReadOnlyObservationEvidence{E}, key) where {E}
    return ReadOnlyEvidenceSet{E}(observations.dict[key])
end

function Base.get(observations::ReadOnlyObservationEvidence{E}, key, default) where {E}
    entries = get(observations.dict, key, nothing)
    return entries === nothing ? default : ReadOnlyEvidenceSet{E}(entries)
end

function Base.get(f::Base.Callable, observations::ReadOnlyObservationEvidence{E},
        key) where {E}
    entries = get(observations.dict, key, nothing)
    return entries === nothing ? f() : ReadOnlyEvidenceSet{E}(entries)
end

Base.setindex!(::ReadOnlyObservationEvidence, value, key) = _compact_readonly_error()
Base.delete!(::ReadOnlyObservationEvidence, key) = _compact_readonly_error()
Base.empty!(::ReadOnlyObservationEvidence) = _compact_readonly_error()
Base.pop!(::ReadOnlyObservationEvidence, key) = _compact_readonly_error()
Base.pop!(::ReadOnlyObservationEvidence, key, default) = _compact_readonly_error()
Base.get!(::ReadOnlyObservationEvidence, key, default) = _compact_readonly_error()
Base.get!(::Base.Callable, ::ReadOnlyObservationEvidence, key) = _compact_readonly_error()

Base.length(entries::ReadOnlyEvidenceSet) = length(entries.set)
Base.isempty(entries::ReadOnlyEvidenceSet) = isempty(entries.set)
Base.iterate(entries::ReadOnlyEvidenceSet, state...) = iterate(entries.set, state...)
Base.in(entry, entries::ReadOnlyEvidenceSet) = in(entry, entries.set)

Base.push!(::ReadOnlyEvidenceSet, entry) = _compact_readonly_error()
Base.delete!(::ReadOnlyEvidenceSet, entry) = _compact_readonly_error()
Base.empty!(::ReadOnlyEvidenceSet) = _compact_readonly_error()
Base.pop!(::ReadOnlyEvidenceSet) = _compact_readonly_error()
Base.pop!(::ReadOnlyEvidenceSet, entry) = _compact_readonly_error()
Base.pop!(::ReadOnlyEvidenceSet, entry, default) = _compact_readonly_error()

# ============================================================================
# Counting and IDs
# ============================================================================

count_total_observations(x::CompactQualmerData) = Int(x.observation_count)
count_evidence_entries(x::CompactQualmerData) = length(x.entries)
count_evidence(x::CompactQualmerData) = length(x.entries)

function count_dataset_observations(x::CompactQualmerData, dataset_id::String)
    dataset = _compact_dataset_lookup(x.table, dataset_id)
    total = 0
    for stored in x.entries
        (stored.dataset == dataset && stored.first_of_observation) && (total += 1)
    end
    return total
end

function get_all_dataset_ids(x::CompactQualmerData)
    entries = x.entries
    isempty(entries) && return String[]
    first_dataset = entries[1].dataset
    if all(stored -> stored.dataset == first_dataset, entries)
        return String[x.table.dataset_ids[first_dataset]]
    end
    return collect(keys(_compact_dataset_key_order(x)))
end

function get_all_observation_ids(x::CompactQualmerData, dataset_id::String)
    dataset = _compact_dataset_lookup(x.table, dataset_id)
    count = 0
    only_observation = UInt32(0)
    for stored in x.entries
        (stored.dataset == dataset && stored.first_of_observation) || continue
        count += 1
        only_observation = stored.observation
    end
    count == 0 && return String[]
    count == 1 && return String[x.table.observation_ids[only_observation]]
    return collect(keys(_compact_observation_key_order(x, dataset)))
end

# ============================================================================
# Strand helpers
# ============================================================================

function preferred_evidence_strand(
        view::CompactEvidenceView; default::StrandOrientation = Forward)
    entries = view.data.entries
    isempty(entries) && return default
    for stored in entries
        stored.strand == Forward && return Forward
    end
    # No Forward entry: every entry carries the other strand, which is what
    # `:full` returns from its first entry in any order.
    return entries[1].strand
end

function first_evidence_strand(view::CompactEvidenceView; default::StrandOrientation = Forward)
    entries = view.data.entries
    isempty(entries) && return default
    strand = entries[1].strand
    all(stored -> stored.strand == strand, entries) && return strand
    # Mixed strands: the answer depends on `:full` iteration order.
    return invoke(first_evidence_strand, Tuple{Any}, view; default = default)
end

"""
    merge_strand_evidence!(x::CompactQualmerData; target_strand=Forward)

Not supported for `:compact` data: `:full` rebuilds every evidence `Set` here,
and the compact layout records container rebuilds only for the double-strand
conversion. Throws `ArgumentError`; use a `:full` graph.
"""
function merge_strand_evidence!(x::CompactQualmerData; target_strand::StrandOrientation = Forward)
    throw(ArgumentError(
        "merge_strand_evidence! is not supported for qualmer_memory_profile=:compact " *
        "evidence; build the graph with the :full profile"))
end

# ============================================================================
# Quality queries
# ============================================================================

# Sub-33 bytes are stored as given (as `:full` stores them); the direct
# accessors below defer to the generic `:full` implementation on the view when
# they meet one, so the same `ArgumentError` is thrown for the same byte.
function _compact_quality_fold(
        x::CompactQualmerVertexData, dataset_id::String, fallback::F, init::I, step::S,
        finish::G) where {F, I, S, G}
    dataset = _compact_dataset_lookup(x.table, dataset_id)
    entries = x.entries
    count = 0
    for stored in entries
        stored.dataset == dataset && (count += 1)
    end
    count == 0 && return nothing
    quality = x.quality
    width = div(length(quality), length(entries))
    result = finish(width)
    @inbounds for position in 1:width
        accumulator = init
        for i in eachindex(entries)
            entries[i].dataset == dataset || continue
            byte = quality[(i - 1) * width + position]
            byte < PHRED33_OFFSET && return fallback(x, dataset_id)
            accumulator = step(accumulator, Int(byte - PHRED33_OFFSET))
        end
        result[position] = accumulator
    end
    return (result, count)
end

"""
    get_vertex_joint_quality(vertex::CompactQualmerVertexData, dataset_id::String)

Per-position joint Phred (sum across the dataset's entries, clamped to 255), as
for `:full`; allocates nothing per entry.
"""
function get_vertex_joint_quality(x::CompactQualmerVertexData, dataset_id::String)
    fallback = (data, id) -> invoke(get_vertex_joint_quality, Tuple{Any, String}, data, id)
    folded = _compact_quality_fold(
        x, dataset_id, fallback, 0, +, width -> zeros(Int, width))
    folded === nothing && return nothing
    folded isa Tuple || return folded
    totals, _ = folded
    return UInt8[UInt8(clamp(total, 0, 255)) for total in totals]
end

"""
    get_vertex_mean_quality(vertex::CompactQualmerVertexData, dataset_id::String)

Per-position mean Phred across the dataset's entries, as for `:full`. The sum of
integer Phred scores is exact in `Float64` in any order, so the result is
bit-identical.
"""
function get_vertex_mean_quality(x::CompactQualmerVertexData, dataset_id::String)
    fallback = (data, id) -> invoke(get_vertex_mean_quality, Tuple{Any, String}, data, id)
    folded = _compact_quality_fold(
        x, dataset_id, fallback, 0, +, width -> zeros(Int, width))
    folded === nothing && return nothing
    folded isa Tuple || return folded
    totals, count = folded
    return Float64[Float64(total) / count for total in totals]
end

"""
    get_vertex_min_quality(vertex::CompactQualmerVertexData, dataset_id::String)

Per-position minimum Phred across the dataset's entries, as for `:full`.
"""
function get_vertex_min_quality(x::CompactQualmerVertexData, dataset_id::String)
    fallback = (data, id) -> invoke(get_vertex_min_quality, Tuple{Any, String}, data, id)
    folded = _compact_quality_fold(x, dataset_id, fallback, typemax(Int), min,
        width -> zeros(Int, width))
    folded === nothing && return nothing
    folded isa Tuple || return folded
    minima, _ = folded
    return UInt8[UInt8(value) for value in minima]
end

# Edges hold `EdgeQualityEvidenceEntry`s, which the vertex quality accessors skip,
# so `:full` returns `nothing` for every edge.
get_vertex_joint_quality(::CompactQualmerEdgeData, ::String) = nothing
get_vertex_mean_quality(::CompactQualmerEdgeData, ::String) = nothing
get_vertex_min_quality(::CompactQualmerEdgeData, ::String) = nothing

# ============================================================================
# :full-equivalent memory charge
# ============================================================================

# A `Dict` (or `Set`) created empty has 16 slots and keeps them through 10 keys:
# it grows only on the insertion that makes `3 * count > 2 * slots`, and a probe
# for a free slot cannot run past `maxallowedprobe = 16` while at least six of its
# 16 slots are free. A `sizehint!` for at most 10 keys also leaves 16 slots.
# Larger containers can also grow when a probe sequence runs too long, which
# depends on the keys' hashes, so their slot counts are taken from a replay of
# the same insertions (exact by construction) rather than computed.
const _COMPACT_EMPTY_DICT_SLOTS = 16
const _COMPACT_SMALL_DICT_KEYS = 10

const _COMPACT_ARRAY_HEADER_BYTES = 4 * sizeof(Int) + 8

_compact_vector_bytes(length::Int,
    element_bytes::Int)::Int = _COMPACT_ARRAY_HEADER_BYTES + length * element_bytes

# Bytes `Base.summarysize` charges for a `Dict{K, V}` struct and its three arrays
# (Julia 1.10 layout), not counting what the arrays hold.
function _compact_dict_bytes(::Type{K}, ::Type{V}, slots::Int)::Int where {K, V}
    key_bytes = Base.allocatedinline(K) ? sizeof(K) : sizeof(Ptr{Cvoid})
    value_bytes = Base.allocatedinline(V) ? sizeof(V) : sizeof(Ptr{Cvoid})
    return sizeof(Dict{K, V}) + _compact_vector_bytes(slots, 1) +
           _compact_vector_bytes(slots, key_bytes) +
           _compact_vector_bytes(slots, value_bytes)
end

_compact_full_entry_type(::CompactQualmerVertexData) = QualityEvidenceEntry
_compact_full_entry_type(::CompactQualmerEdgeData) = EdgeQualityEvidenceEntry

# Quality vectors per `:full` entry and the length of each.
function _compact_payload_shape(x::CompactQualmerVertexData)::Tuple{Int, Int}
    return (1, isempty(x.entries) ? 0 : div(length(x.quality), length(x.entries)))
end
function _compact_payload_shape(x::CompactQualmerEdgeData)::Tuple{Int, Int}
    return (2, isempty(x.entries) ? 0 : div(length(x.quality), 2 * length(x.entries)))
end

# Number of entries holding the (dataset, observation) pair of entry `i`.
function _compact_pair_size(entries, i::Int)::Int
    stored = entries[i]
    size = 0
    @inbounds for candidate in entries
        (candidate.observation == stored.observation &&
         candidate.dataset == stored.dataset) && (size += 1)
    end
    return size
end

# Distinct observations of `dataset` in `x`.
function _compact_dataset_observations(x::CompactQualmerData, dataset::UInt16)::Int
    count = 0
    @inbounds for stored in x.entries
        (stored.dataset == dataset && stored.first_of_observation) && (count += 1)
    end
    return count
end

# Slots of the `Set` `:full` grows for the (dataset, observation) pair of entry
# `i`, which holds `pair_size` entries.
function _compact_set_slots(x::CompactQualmerData, i::Int, pair_size::Int)::Int
    pair_size <= _COMPACT_SMALL_DICT_KEYS && return _COMPACT_EMPTY_DICT_SLOTS
    entries = x.entries
    stored = entries[i]
    entry_set = Set{_compact_full_entry_type(x)}()
    for j in eachindex(entries)
        candidate = entries[j]
        (candidate.observation == stored.observation &&
         candidate.dataset == stored.dataset) || continue
        push!(entry_set, _compact_quality_entry(x, j))
    end
    return length(entry_set.dict.slots)
end

"""
    _compact_full_evidence_bytes(x) -> (containers, boxes)

What `Base.summarysize` (Julia 1.10, no collection during the walk) charges for
the `evidence` containers the equivalent `:full` object would hold, computed from
counts without building them:

- `containers`: each `Dict` struct with its `slots`, `keys` and `vals` arrays, and
  every quality vector: exactly what `_evidence_container_storage_bytes!` charges
  a `:full` object.
- `boxes`: the copies `Base.summarysize` also charges when it reads an inline
  immutable element out of an array: one `Set` wrapper per observation and one
  entry struct per entry.

Container sizes follow the `:full` history: a container with at most 10 keys has
16 slots; a larger one is replayed (keys-only for the dataset and observation
`Dict`s, including the `sizehint!` rebuild at each mark; the pair's entries for a
`Set`) and its slot count read off. Observation-ID and dataset-ID strings are
charged separately (`_compact_full_string_bytes`), once per graph.
"""
function _compact_full_evidence_bytes(x::CompactQualmerData)::Tuple{Int, Int}
    entries = x.entries
    E = _compact_full_entry_type(x)
    isempty(entries) && return (
        _compact_dict_bytes(String, Dict{String, Set{E}}, _COMPACT_EMPTY_DICT_SLOTS), 0)
    payload_vectors, payload_length = _compact_payload_shape(x)
    entry_payload = payload_vectors * _compact_vector_bytes(payload_length, 1)

    containers = 0
    boxes = 0
    datasets = 0
    @inbounds for i in eachindex(entries)
        stored = entries[i]
        stored.first_of_observation || continue
        # One `Set` per (dataset, observation) pair, grown from empty.
        pair_size = _compact_pair_size(entries, i)
        set_slots = _compact_set_slots(x, i, pair_size)
        containers += _compact_dict_bytes(E, Nothing, set_slots) + pair_size * entry_payload
        boxes += sizeof(Set{E}) + pair_size * sizeof(E)
        # One observation `Dict` per dataset, charged at the dataset's first entry.
        dataset = stored.dataset
        is_first_of_dataset = true
        for j in 1:(i - 1)
            if entries[j].dataset == dataset
                is_first_of_dataset = false
                break
            end
        end
        is_first_of_dataset || continue
        datasets += 1
        observations = _compact_dataset_observations(x, dataset)
        slots = observations <= _COMPACT_SMALL_DICT_KEYS ? _COMPACT_EMPTY_DICT_SLOTS :
                length(_compact_observation_key_order(x, dataset).slots)
        containers += _compact_dict_bytes(String, Set{E}, slots)
    end
    dataset_slots = datasets <= _COMPACT_SMALL_DICT_KEYS ? _COMPACT_EMPTY_DICT_SLOTS :
                    length(_compact_dataset_key_order(x).slots)
    containers += _compact_dict_bytes(String, Dict{String, Set{E}}, dataset_slots)
    return (containers, boxes)
end

"""
    _compact_full_string_bytes(graph) -> Int

Bytes `Base.summarysize` charges for the observation- and dataset-ID strings the
equivalent `:full` graph references: each distinct ID used by some vertex or edge
of `graph`, plus any equal-content `String` objects the table saw (duplicate read
IDs; see `ObservationTable`), which can only over-charge.
"""
function _compact_full_string_bytes(graph::MetaGraphsNext.MetaGraph)::Int
    tables = Base.IdSet{ObservationTable}()
    used_observations = Base.IdDict{ObservationTable, BitVector}()
    used_datasets = Base.IdDict{ObservationTable, BitVector}()
    function mark!(data)
        data isa CompactQualmerData || return nothing
        table = data.table
        if !(table in tables)
            push!(tables, table)
            used_observations[table] = falses(length(table.observation_ids))
            used_datasets[table] = falses(length(table.dataset_ids))
        end
        observations = used_observations[table]
        datasets = used_datasets[table]
        for stored in data.entries
            observations[stored.observation] = true
            datasets[stored.dataset] = true
        end
        return nothing
    end
    for label in MetaGraphsNext.labels(graph)
        mark!(graph[label])
    end
    for (source, target) in MetaGraphsNext.edge_labels(graph)
        mark!(graph[source, target])
    end
    total = 0
    for table in tables
        for (i, used) in enumerate(used_observations[table])
            used && (total += sizeof(Int) + sizeof(table.observation_ids[i]))
        end
        for (i, used) in enumerate(used_datasets[table])
            used && (total += sizeof(Int) + sizeof(table.dataset_ids[i]))
        end
        total += table.alias_string_bytes
    end
    return total
end

"""
    _is_compact_qualmer_graph(graph) -> Bool

Whether `graph`'s vertex or edge data type is a `:compact` qualmer type.
"""
function _is_compact_qualmer_graph(graph::MetaGraphsNext.MetaGraph)::Bool
    vertex_value = valtype(graph.vertex_properties)
    vertex_data = vertex_value <: Tuple && length(vertex_value.parameters) == 2 ?
                  vertex_value.parameters[2] : Any
    return (vertex_data isa Type && vertex_data <: CompactQualmerVertexData) ||
           valtype(graph.edge_data) <: CompactQualmerEdgeData
end

"""
    _compact_full_equivalent_summarysize(graph) -> Int

`Base.summarysize` of the `:full` graph holding the same evidence as the
`:compact` `graph`, without building it: the walk of `graph` with the compact
data excluded (topology and label tables, which the two profiles share), plus
what the `:full` vertex and edge data would add (the wider inline vertex tuples,
the boxed copies the walk charges, the evidence containers and the ID strings).

Exact on Julia 1.10 when no collection runs during either walk (a collection can
only make the `:full` walk report less) and read IDs are unique; with duplicated
read IDs it can exceed the `:full` value (see `ObservationTable`), never fall
below it.
"""
function _compact_full_equivalent_summarysize(graph::MetaGraphsNext.MetaGraph)::Int
    topology = Int(Base.summarysize(graph;
        exclude = Union{DataType, Core.TypeName, Core.MethodInstance,
            CompactQualmerVertexData, CompactQualmerEdgeData}))
    total = topology
    vertex_value = valtype(graph.vertex_properties)
    if vertex_value <: Tuple{Any, CompactQualmerVertexData}
        label_type = keytype(graph.vertex_properties)
        full_vertex = QualmerVertexData{label_type}
        full_value = Tuple{vertex_value.parameters[1], full_vertex}
        # The `vals` array holds the wider `:full` tuple inline in every slot.
        slots = length(graph.vertex_properties.slots)
        total += slots * (sizeof(full_value) - sizeof(vertex_value))
        for (_, (_, vertex)) in graph.vertex_properties
            # Boxed tuple (the walk charges the narrower compact one in
            # `topology`), the boxed `QualmerVertexData` and its evidence.
            containers, boxes = _compact_full_evidence_bytes(vertex)
            total += (sizeof(full_value) - sizeof(vertex_value)) + sizeof(full_vertex) +
                     containers + boxes
        end
    end
    if valtype(graph.edge_data) <: CompactQualmerEdgeData
        for (_, edge) in graph.edge_data
            containers, boxes = _compact_full_evidence_bytes(edge)
            total += sizeof(QualmerEdgeData) + containers + boxes
        end
    end
    return total + _compact_full_string_bytes(graph)
end
