# Evidence interface for the `:compact` qualmer profile.
#
# Every function here returns what the same call returns for the equivalent
# `QualmerVertexData` / `QualmerEdgeData` (`:full`), including iteration order.
# Order-free queries read the flat entries directly and allocate nothing per
# entry. Order-dependent queries either reproduce the `:full` key order with a
# keys-only `Dict` replay (`_compact_dataset_key_order`,
# `_compact_observation_key_order`) or build the `:full` containers
# (`_compact_full_evidence`).

# ============================================================================
# Property interface and display
# ============================================================================

function Base.getproperty(x::CompactQualmerVertexData{T}, name::Symbol) where {T}
    if name === :evidence
        return CompactEvidenceView{CompactQualmerVertexData{T}, QualityEvidenceEntry}(
            x, nothing, -1)
    end
    return getfield(x, name)
end

function Base.getproperty(x::CompactQualmerEdgeData, name::Symbol)
    if name === :evidence
        return CompactEvidenceView{CompactQualmerEdgeData, EdgeQualityEvidenceEntry}(
            x, nothing, -1)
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

# The shared table can hold millions of IDs; never print it per vertex.
function Base.show(io::IO, x::CompactQualmerVertexData)
    print(io, "CompactQualmerVertexData(", x.Kmer, "; ", length(x.entries),
        " entries, ", x.observation_count, " observations)")
end

function Base.show(io::IO, x::CompactQualmerEdgeData)
    print(io, "CompactQualmerEdgeData(", length(x.entries), " entries, ",
        x.observation_count, " observations)")
end

function Base.show(io::IO, table::ObservationTable)
    print(io, "ObservationTable(", length(table.observation_ids), " observations, ",
        length(table.dataset_ids), " datasets)")
end

"""
    _type_has_evidence_map(T) -> Bool

Whether vertex or edge data of type `T` exposes per-observation evidence through
`.evidence`: the `:full` types (an `evidence` field) and the `:compact` types (a
read-only view). Replaces `hasfield(T, :evidence)` where a `:compact` graph must
take the `:full` branch.
"""
function _type_has_evidence_map(::Type{T}) where {T}
    hasfield(T, :evidence) || T <: CompactQualmerData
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
    CompactQualmerVertexData(kmer, storage.table)
end
_new_qualmer_edge(::_FullQualmerStorage) = QualmerEdgeData()
_new_qualmer_edge(storage::_CompactQualmerStorage) = CompactQualmerEdgeData(storage.table)

# The storage an existing vertex or edge of a graph uses, so conversions and
# incremental additions create data of the same kind (sharing the same table).
_qualmer_storage_of(::Any) = _FullQualmerStorage()
_qualmer_storage_of(x::CompactQualmerData) = _CompactQualmerStorage(x.table)

# ============================================================================
# Transient build index
# ============================================================================

"""
    _compact_begin_index!(storage_or_data) -> Union{Nothing, ObservationTable}

Give the table of a `:compact` build a transient `_CompactBuildIndex`, so every
insertion until `_compact_end_index!` is O(1) amortized. Returns the table to
pass to `_compact_end_index!`, or `nothing` for `:full` data or when an
enclosing builder already holds an index (that builder releases it).
"""
_compact_begin_index!(::Any) = nothing
function _compact_begin_index!(storage::_CompactQualmerStorage)
    _compact_begin_index!(storage.table)
end
_compact_begin_index!(x::CompactQualmerData) = _compact_begin_index!(x.table)
function _compact_begin_index!(table::ObservationTable)
    table.build_index === nothing || return nothing
    table.build_index = _CompactBuildIndex()
    return table
end

"""
    _compact_end_index!(table)

Drop the transient index `_compact_begin_index!` created.
"""
_compact_end_index!(::Nothing) = nothing
function _compact_end_index!(table::ObservationTable)
    table.build_index = nothing
    return nothing
end

# ============================================================================
# Interning
# ============================================================================

# `===` compares `String`s by content, but `Base.summarysize` charges each
# `String` object it reaches by address, so object identity is the data pointer.
_compact_same_string_object(a::String, b::String)::Bool = pointer(a) == pointer(b)

# `incoming` when it is a different object from the interned `stored`, else
# `nothing`.
function _compact_alias(stored::String, incoming::String)::Union{Nothing, String}
    return _compact_same_string_object(stored, incoming) ? nothing : incoming
end

# Charge an alias object once: `:full` holds it as a container key (see
# `ObservationTable`).
function _compact_charge_alias!(table::ObservationTable, alias::String)
    key = UInt(pointer(alias))
    haskey(table.counted_aliases, key) && return nothing
    table.counted_aliases[key] = alias
    table.alias_string_bytes += sizeof(Int) + sizeof(alias)
    return nothing
end

# (index, alias object or `nothing`)
function _compact_intern_observation!(table::ObservationTable, id::String)
    index = get(table.observation_index, id, UInt32(0))
    if index == UInt32(0)
        length(table.observation_ids) < typemax(UInt32) || throw(ArgumentError(
            "compact qualmer evidence holds at most $(typemax(UInt32)) observation IDs"))
        push!(table.observation_ids, id)
        index = UInt32(length(table.observation_ids))
        table.observation_index[id] = index
        return (index, nothing)
    end
    return (index, _compact_alias(table.observation_ids[index], id))
end

# (index, alias object or `nothing`)
function _compact_intern_dataset!(table::ObservationTable, id::String)
    index = get(table.dataset_index, id, UInt16(0))
    if index == UInt16(0)
        length(table.dataset_ids) < typemax(UInt16) || throw(ArgumentError(
            "compact qualmer evidence holds at most $(typemax(UInt16)) dataset IDs"))
        push!(table.dataset_ids, id)
        index = UInt16(length(table.dataset_ids))
        table.dataset_index[id] = index
        return (index, nothing)
    end
    return (index, _compact_alias(table.dataset_ids[index], id))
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

# ============================================================================
# Layout helpers
# ============================================================================

_compact_halves(::CompactQualmerVertexData) = 1
_compact_halves(::CompactQualmerEdgeData) = 2

# Quality bytes per entry.
_compact_stride(x::CompactQualmerData)::Int = _compact_halves(x) * Int(x.quality_width)

function _compact_check_layout(x::CompactQualmerData)
    if length(x.quality) != _compact_stride(x) * length(x.entries)
        throw(ErrorException(
            "compact qualmer evidence is inconsistent: $(length(x.entries)) entries " *
            "of $(_compact_stride(x)) quality bytes, but $(length(x.quality)) bytes stored"))
    end
    return nothing
end

function _compact_width_error(kind::String, expected::Int, got::Int)
    throw(ArgumentError(
        "compact qualmer evidence requires every $(kind) quality vector on one " *
        "vertex or edge to have the same length; expected $(expected), got $(got)"))
end

function _compact_check_width(x::CompactQualmerData, width::Int, kind::String)
    isempty(x.entries) || Int(x.quality_width) == width ||
        _compact_width_error(kind, Int(x.quality_width), width)
    width <= typemax(UInt32) || throw(ArgumentError(
        "compact qualmer evidence quality vectors are limited to $(typemax(UInt32)) bytes"))
    return nothing
end

_compact_observation_key(dataset::UInt16,
    observation::UInt32)::UInt64 = (UInt64(dataset) <<
                                    32) |
                                   UInt64(observation)
function _compact_observation_key(entry)::UInt64
    _compact_observation_key(entry.dataset, entry.observation)
end

function _compact_position_key(entry::CompactQualityEntry)::UInt64
    UInt64(reinterpret(UInt32, entry.position))
end
function _compact_position_key(entry::CompactEdgeQualityEntry)::UInt64
    (UInt64(reinterpret(UInt32, entry.from_position)) << 32) |
    UInt64(reinterpret(UInt32, entry.to_position))
end

function _compact_with_first(entry::CompactQualityEntry, first::Bool)
    CompactQualityEntry(
        entry.observation, entry.position, entry.dataset, first, entry.strand)
end
function _compact_with_first(entry::CompactEdgeQualityEntry, first::Bool)
    CompactEdgeQualityEntry(entry.observation, entry.from_position, entry.to_position,
        entry.dataset, first, entry.strand)
end

function _compact_same_fields(a::CompactQualityEntry, b::CompactQualityEntry)::Bool
    a.observation == b.observation && a.dataset == b.dataset &&
        a.position == b.position && a.strand == b.strand
end
function _compact_same_fields(a::CompactEdgeQualityEntry, b::CompactEdgeQualityEntry)::Bool
    a.observation == b.observation && a.dataset == b.dataset &&
        a.from_position == b.from_position && a.to_position == b.to_position &&
        a.strand == b.strand
end

"""
    _QualitySource

Where a candidate entry's quality bytes come from: `first` (from offset
`first_offset`) for the first `width` bytes and, for edges, `second` for the
next `width`, each read in reverse when `reversed` (a strand flip).
"""
struct _QualitySource{A <: AbstractVector{UInt8}, B <: AbstractVector{UInt8}}
    first::A
    first_offset::Int
    second::B
    second_offset::Int
    reversed::Bool
end

@inline function _compact_source_byte(
        source::_QualitySource, half::Int, j::Int, width::Int)::UInt8
    if half == 1
        return @inbounds source.reversed ?
                         source.first[source.first_offset + width + 1 - j] :
                         source.first[source.first_offset + j]
    end
    return @inbounds source.reversed ? source.second[source.second_offset + width + 1 - j] :
                     source.second[source.second_offset + j]
end

function _compact_stored_source(x::CompactQualmerData, i::Int)
    offset = (i - 1) * _compact_stride(x)
    return _QualitySource(
        x.quality, offset, x.quality, offset + Int(x.quality_width), false)
end

# FNV-1a over the strand and the quality bytes: the index key for an entry.
function _compact_entry_hash(strand::StrandOrientation, source::_QualitySource,
        halves::Int, width::Int)::UInt64
    hash = 0xcbf29ce484222325
    hash = (hash ⊻ UInt64(Integer(strand) & 0xff)) * 0x00000100000001b3
    for half in 1:halves, j in 1:width

        hash = (hash ⊻ UInt64(_compact_source_byte(source, half, j, width))) *
               0x00000100000001b3
    end
    return hash
end

function _compact_same_entry(x::CompactQualmerData, i::Int, candidate,
        source::_QualitySource, width::Int)::Bool
    _compact_same_fields(x.entries[i], candidate) || return false
    offset = (i - 1) * _compact_stride(x)
    quality = x.quality
    for half in 1:_compact_halves(x), j in 1:width

        @inbounds quality[offset + (half - 1) * width + j] ==
                  _compact_source_byte(source, half, j, width) || return false
    end
    return true
end

# Objects with fewer entries than this are scanned, never indexed: a scan of
# that many isbits entries costs about as much as a hash lookup, and keeping
# small objects (most vertices) out of the index keeps it small.
const _COMPACT_INDEX_MIN_ENTRIES = 32

# Whether `x` is large enough to be looked up through `index`.
function _compact_use_index(index, x::CompactQualmerData)::Bool
    return index !== nothing && length(x.entries) >= _COMPACT_INDEX_MIN_ENTRIES
end

# The index's integer id for `x`. The `IdDict` holds `x` itself, so `x` stays
# alive while indexed and no other object can ever be mistaken for it.
function _compact_index_id!(index::_CompactBuildIndex, x::CompactQualmerData)::Int
    id = get(index.ids, x, 0)
    if id == 0
        push!(index.indexed, 0)
        id = length(index.indexed)
        index.ids[x] = id
    end
    return id
end

function _compact_index_entry!(
        index::_CompactBuildIndex, x::CompactQualmerData, id::Int, i::Int)
    stored = x.entries[i]
    observation = _compact_observation_key(stored)
    push!(index.observations, (id, observation))
    push!(index.datasets, (id, stored.dataset))
    hash = _compact_entry_hash(stored.strand, _compact_stored_source(x, i),
        _compact_halves(x), Int(x.quality_width))
    get!(index.entries, (id, observation, _compact_position_key(stored), hash), Int32(i))
    return nothing
end

# Index the entries of `x` not yet indexed (all of them on first touch), and
# return its id.
function _compact_index_catch_up!(index::_CompactBuildIndex, x::CompactQualmerData)::Int
    id = _compact_index_id!(index, x)
    done = index.indexed[id]
    n = length(x.entries)
    for i in (done + 1):n
        _compact_index_entry!(index, x, id, i)
    end
    index.indexed[id] = n
    return id
end

# Whether `x` already holds an entry of `dataset`.
function _compact_has_dataset(x::CompactQualmerData, dataset::UInt16)::Bool
    index = x.table.build_index
    if _compact_use_index(index, x)
        id = _compact_index_catch_up!(index, x)
        return (id, dataset) in index.datasets
    end
    return any(stored -> stored.dataset == dataset, x.entries)
end

# Linear scan: (first entry of its observation?, duplicate of a stored entry?).
function _compact_scan(x::CompactQualmerData, candidate, source::_QualitySource,
        width::Int)::Tuple{Bool, Bool}
    first = true
    entries = x.entries
    @inbounds for i in eachindex(entries)
        stored = entries[i]
        (stored.observation == candidate.observation &&
         stored.dataset == candidate.dataset) || continue
        first = false
        _compact_same_entry(x, i, candidate, source, width) && return (false, true)
    end
    return (first, false)
end

function _compact_find(x::CompactQualmerData, candidate, source::_QualitySource,
        width::Int)::Tuple{Bool, Bool}
    index = x.table.build_index
    _compact_use_index(index, x) || return _compact_scan(x, candidate, source, width)
    id = _compact_index_catch_up!(index, x)
    observation = _compact_observation_key(candidate)
    (id, observation) in index.observations || return (true, false)
    hash = _compact_entry_hash(candidate.strand, source, _compact_halves(x), width)
    i = get(index.entries,
        (id, observation, _compact_position_key(candidate), hash), Int32(0))
    i == 0 && return (false, false)
    _compact_same_entry(x, Int(i), candidate, source, width) && return (false, true)
    # A hash collision between different entries: fall back to the scan.
    return _compact_scan(x, candidate, source, width)
end

# Add `candidate` (its `first_of_observation` is recomputed) with quality bytes
# from `source`, unless an equal entry is already stored.
function _compact_insert!(x::CompactQualmerData, candidate, source::_QualitySource,
        width::Int; dataset_alias::Union{Nothing, String} = nothing,
        observation_alias::Union{Nothing, String} = nothing)
    _compact_check_layout(x)
    if isempty(x.entries)
        x.quality_width = UInt32(width)
    end
    first, duplicate = _compact_find(x, candidate, source, width)
    duplicate && return x
    if first && observation_alias !== nothing
        _compact_charge_alias!(x.table, observation_alias)
    end
    if dataset_alias !== nothing && !_compact_has_dataset(x, candidate.dataset)
        _compact_charge_alias!(x.table, dataset_alias)
    end
    entries = x.entries
    quality = x.quality
    push!(entries, _compact_with_first(candidate, first))
    start = length(quality)
    halves = _compact_halves(x)
    resize!(quality, start + halves * width)
    for half in 1:halves, j in 1:width

        @inbounds quality[start + (half - 1) * width + j] = _compact_source_byte(
            source, half, j, width)
    end
    if first
        x.observation_count = Base.checked_add(x.observation_count, UInt32(1))
    end
    # An indexed object picks up this entry at its next lookup
    # (`_compact_index_catch_up!`).
    return x
end

# ============================================================================
# Adding evidence
# ============================================================================

"""
    add_evidence!(vertex::CompactQualmerVertexData, dataset_id, observation_id, entry::QualityEvidenceEntry)

Add a quality evidence entry. An entry equal (dataset, observation, position,
strand, quality bytes) to one already present is ignored, as the `:full` `Set`
ignores it. O(1) amortized while a builder holds the table's build index, a
scan of the vertex's entries otherwise.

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
    _compact_check_width(vertex, width, "vertex")
    table = vertex.table
    dataset, dataset_alias = _compact_intern_dataset!(table, dataset_id)
    observation, observation_alias = _compact_intern_observation!(table, observation_id)
    candidate = CompactQualityEntry(observation, position, dataset, false, entry.strand)
    return _compact_insert!(vertex, candidate,
        _QualitySource(scores, 0, scores, 0, false), width;
        dataset_alias = dataset_alias, observation_alias = observation_alias)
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
    _compact_check_width(edge, width, "edge")
    table = edge.table
    dataset, dataset_alias = _compact_intern_dataset!(table, dataset_id)
    observation, observation_alias = _compact_intern_observation!(table, observation_id)
    candidate = CompactEdgeQualityEntry(observation, from_position, to_position, dataset,
        false, entry.strand)
    return _compact_insert!(edge, candidate,
        _QualitySource(from_scores, 0, to_scores, 0, false), width;
        dataset_alias = dataset_alias, observation_alias = observation_alias)
end

# ============================================================================
# Grouping by (dataset, observation)
# ============================================================================

"""
    _compact_groups(x) -> (order, groups)

Entries of `x` grouped by (dataset, observation) in one pass: `order` lists entry
indices sorted stably by that pair (so insertion order within a pair), and
`groups` maps each pair key to its range in `order`.
"""
function _compact_groups(x::CompactQualmerData)
    entries = x.entries
    n = length(entries)
    keys = UInt64[_compact_observation_key(stored) for stored in entries]
    order = n <= 1 ? collect(1:n) : sortperm(keys; alg = Base.Sort.MergeSort)
    groups = Dict{UInt64, UnitRange{Int}}()
    start = 1
    for p in 2:(n + 1)
        if p > n || keys[order[p]] != keys[order[start]]
            groups[keys[order[start]]] = start:(p - 1)
            start = p
        end
    end
    return order, groups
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

_compact_flip(strand::StrandOrientation) = strand == Forward ? Reverse : Forward

function _compact_add_flipped!(dest::D, source::D, i::Int) where {D <: CompactQualmerData}
    stored = source.entries[i]
    width = Int(source.quality_width)
    _compact_check_width(dest, width, dest isa CompactQualmerEdgeData ? "edge" : "vertex")
    candidate = _compact_with_first(stored, false)
    candidate = if candidate isa CompactQualityEntry
        CompactQualityEntry(candidate.observation, candidate.position, candidate.dataset,
            false, _compact_flip(candidate.strand))
    else
        CompactEdgeQualityEntry(candidate.observation, candidate.from_position,
            candidate.to_position, candidate.dataset, false, _compact_flip(candidate.strand))
    end
    offset = (i - 1) * _compact_stride(source)
    flipped = _QualitySource(source.quality, offset, source.quality, offset + width, true)
    return _compact_insert!(dest, candidate, flipped, width)
end

"""
    _compact_full_order(x) -> Vector{Int}

Indices of `x.entries` in the order the equivalent `:full` evidence iterates
(dataset `Dict`, then observation `Dict`, then entry `Set`). Groups entries by
observation once, replays keys-only `Dict`s for the key orders, and builds a
`Set` only for an observation with more than one entry.
"""
function _compact_full_order(x::CompactQualmerData)::Vector{Int}
    entries = x.entries
    n = length(entries)
    n <= 1 && return collect(1:n)
    table = x.table
    grouped, groups = _compact_groups(x)
    first_dataset = entries[1].dataset
    dataset_order = if all(stored -> stored.dataset == first_dataset, entries)
        UInt16[first_dataset]
    else
        UInt16[table.dataset_index[key] for key in keys(_compact_dataset_key_order(x))]
    end
    E = _compact_full_entry_type(x)
    order = Int[]
    sizehint!(order, n)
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
            indices = grouped[groups[_compact_observation_key(dataset, observation)]]
            if length(indices) == 1
                push!(order, indices[1])
                continue
            end
            # Several entries for one observation: order them as the `Set`
            # `:full` grew from them (in insertion order) iterates.
            entry_set = Set{E}()
            position_of = Dict{E, Int}()
            for i in indices
                entry = _compact_quality_entry(x, i)
                push!(entry_set, entry)
                position_of[entry] = i
            end
            for entry in entry_set
                push!(order, position_of[entry])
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
    width = Int(x.quality_width)
    stored = x.entries[i]
    offset = (i - 1) * width
    return QualityEvidenceEntry(Int(stored.position), stored.strand,
        x.quality[(offset + 1):(offset + width)])
end

function _compact_quality_entry(x::CompactQualmerEdgeData, i::Int)::EdgeQualityEvidenceEntry
    width = Int(x.quality_width)
    stored = x.entries[i]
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
    _compact_check_layout(x)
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

function _compact_rebuilt_copy(x::CompactQualmerData)
    _compact_check_layout(x)
    dest = _empty_evidence_data(x)
    append!(dest.entries, x.entries)
    append!(dest.quality, x.quality)
    dest.quality_width = x.quality_width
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
_copy_evidence_data(x::CompactQualmerData) = _compact_rebuilt_copy(x)

"""
    _move_evidence_containers(x::CompactQualmerData)

Same as `_copy_evidence_data`, recording the same rebuild. The arrays are
copied, not taken, so `x` stays valid: the double-strand conversion reads each
input vertex's flipped entries from `x` after this call
(`_compact_add_flipped_evidence!`).
"""
_move_evidence_containers(x::CompactQualmerData) = _compact_rebuilt_copy(x)

# ============================================================================
# Read-only views
# ============================================================================

function _compact_readonly_error()
    throw(ArgumentError(
        "compact qualmer evidence is read-only through `.evidence`; " *
        "use `add_evidence!` to add evidence"))
end

# The `:full` containers for the view's data, rebuilt whenever entries were
# added since they were last built (the layout is append-only).
function _compact_materialize!(view::CompactEvidenceView{D, E}) where {D, E}
    current = length(view.data.entries)
    materialized = view.materialized
    if materialized === nothing || view.materialized_entries != current
        materialized = _compact_full_evidence(view.data)::Dict{
            String, Dict{String, Set{E}}}
        view.materialized = materialized
        view.materialized_entries = current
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
    (dataset_id, _), new_state = next
    return (dataset_id => ReadOnlyObservationEvidence{E}(view, dataset_id), new_state)
end

function Base.getindex(view::CompactEvidenceView{D, E}, dataset_id) where {D, E}
    observations = _compact_materialize!(view)
    haskey(observations, dataset_id) || throw(KeyError(dataset_id))
    return ReadOnlyObservationEvidence{E}(view, String(dataset_id))
end

function Base.get(view::CompactEvidenceView{D, E}, dataset_id, default) where {D, E}
    haskey(_compact_materialize!(view), dataset_id) || return default
    return ReadOnlyObservationEvidence{E}(view, String(dataset_id))
end

function Base.get(f::Base.Callable, view::CompactEvidenceView{D, E}, dataset_id) where {
        D, E}
    haskey(_compact_materialize!(view), dataset_id) || return f()
    return ReadOnlyObservationEvidence{E}(view, String(dataset_id))
end

Base.keys(view::CompactEvidenceView) = keys(_compact_materialize!(view))

Base.setindex!(::CompactEvidenceView, value, key) = _compact_readonly_error()
Base.delete!(::CompactEvidenceView, key) = _compact_readonly_error()
Base.empty!(::CompactEvidenceView) = _compact_readonly_error()
Base.pop!(::CompactEvidenceView, key) = _compact_readonly_error()
Base.pop!(::CompactEvidenceView, key, default) = _compact_readonly_error()
Base.get!(::CompactEvidenceView, key, default) = _compact_readonly_error()
Base.get!(::Base.Callable, ::CompactEvidenceView, key) = _compact_readonly_error()

function _compact_resolve(observations::ReadOnlyObservationEvidence{E}) where {E}
    return _compact_materialize!(observations.view)[observations.dataset_id]::Dict{
        String, Set{E}}
end

function _compact_resolve(entries::ReadOnlyEvidenceSet{E}) where {E}
    return _compact_materialize!(entries.view)[entries.dataset_id][entries.observation_id]::Set{E}
end

function Base.length(observations::ReadOnlyObservationEvidence)
    length(_compact_resolve(observations))
end
function Base.isempty(observations::ReadOnlyObservationEvidence)
    isempty(_compact_resolve(observations))
end
function Base.haskey(observations::ReadOnlyObservationEvidence, key)
    haskey(_compact_resolve(observations), key)
end
Base.keys(observations::ReadOnlyObservationEvidence) = keys(_compact_resolve(observations))

function Base.iterate(observations::ReadOnlyObservationEvidence{E}, state...) where {E}
    next = iterate(_compact_resolve(observations), state...)
    next === nothing && return nothing
    (observation_id, _), new_state = next
    return (
        observation_id => ReadOnlyEvidenceSet{E}(
            observations.view, observations.dataset_id,
            observation_id),
        new_state)
end

function Base.getindex(observations::ReadOnlyObservationEvidence{E}, key) where {E}
    haskey(_compact_resolve(observations), key) || throw(KeyError(key))
    return ReadOnlyEvidenceSet{E}(observations.view, observations.dataset_id, String(key))
end

function Base.get(observations::ReadOnlyObservationEvidence{E}, key, default) where {E}
    haskey(_compact_resolve(observations), key) || return default
    return ReadOnlyEvidenceSet{E}(observations.view, observations.dataset_id, String(key))
end

function Base.get(f::Base.Callable, observations::ReadOnlyObservationEvidence{E},
        key) where {E}
    haskey(_compact_resolve(observations), key) || return f()
    return ReadOnlyEvidenceSet{E}(observations.view, observations.dataset_id, String(key))
end

Base.setindex!(::ReadOnlyObservationEvidence, value, key) = _compact_readonly_error()
Base.delete!(::ReadOnlyObservationEvidence, key) = _compact_readonly_error()
Base.empty!(::ReadOnlyObservationEvidence) = _compact_readonly_error()
Base.pop!(::ReadOnlyObservationEvidence, key) = _compact_readonly_error()
Base.pop!(::ReadOnlyObservationEvidence, key, default) = _compact_readonly_error()
Base.get!(::ReadOnlyObservationEvidence, key, default) = _compact_readonly_error()
Base.get!(::Base.Callable, ::ReadOnlyObservationEvidence, key) = _compact_readonly_error()

Base.length(entries::ReadOnlyEvidenceSet) = length(_compact_resolve(entries))
Base.isempty(entries::ReadOnlyEvidenceSet) = isempty(_compact_resolve(entries))
function Base.iterate(entries::ReadOnlyEvidenceSet, state...)
    iterate(_compact_resolve(entries), state...)
end
Base.in(entry, entries::ReadOnlyEvidenceSet) = in(entry, _compact_resolve(entries))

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
    _compact_check_layout(x)
    dataset = _compact_dataset_lookup(x.table, dataset_id)
    entries = x.entries
    count = 0
    for stored in entries
        stored.dataset == dataset && (count += 1)
    end
    count == 0 && return nothing
    quality = x.quality
    width = Int(x.quality_width)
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
#
# The byte model below follows `Base.summarysize` and `Dict` on Julia 1.10
# (array header, inline element sizes, growth rule) and is verified there by the
# memory-gate tests. On any other version the charge is taken from the `:full`
# objects themselves (`_compact_full_data`), which never undercharges.

"""
Whether the computed `:full`-equivalent byte model applies to this Julia (1.10,
where it is verified against `Base.summarysize`). Elsewhere the charge is
measured on materialized `:full` objects.
"""
const _COMPACT_VERIFIED_LAYOUT = v"1.10" <= VERSION < v"1.11"

# The per-array header `Base.summarysize` charges on Julia 1.10; 0 elsewhere, as
# `_SUMMARYSIZE_VECTOR_HEADER_BYTES` does for the `:full` bound.
const _COMPACT_ARRAY_HEADER_BYTES = VERSION < v"1.11" ? 4 * sizeof(Int) + 8 : 0

# A `Dict` (or `Set`) created empty has 16 slots and keeps them through 10 keys:
# it grows only on the insertion that makes `3 * count > 2 * slots`, and a probe
# for a free slot cannot run past `maxallowedprobe = 16` while at least six of its
# 16 slots are free. A `sizehint!` for at most 10 keys also leaves 16 slots.
# Larger containers can also grow when a probe sequence runs too long, which
# depends on the keys' hashes, so their slot counts are taken from a replay of
# the same insertions (exact by construction) rather than computed.
const _COMPACT_EMPTY_DICT_SLOTS = 16
const _COMPACT_SMALL_DICT_KEYS = 10

function _compact_vector_bytes(length::Int, element_bytes::Int)::Int
    _COMPACT_ARRAY_HEADER_BYTES + length * element_bytes
end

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

# Slots of the `Set` `:full` grows from the entries `indices` (one observation,
# in insertion order).
function _compact_set_slots(x::CompactQualmerData, indices)::Int
    length(indices) <= _COMPACT_SMALL_DICT_KEYS && return _COMPACT_EMPTY_DICT_SLOTS
    entry_set = Set{_compact_full_entry_type(x)}()
    for i in indices
        push!(entry_set, _compact_quality_entry(x, i))
    end
    return length(entry_set.dict.slots)
end

"""
    _compact_full_evidence_bytes(x) -> (containers, boxes)

What `Base.summarysize` (Julia 1.10, no collection during the walk) charges for
the `evidence` containers the equivalent `:full` object would hold, computed from
counts without building them, in one grouping pass over the entries:

- `containers`: each `Dict` struct with its `slots`, `keys` and `vals` arrays, and
  every quality vector: exactly what `_evidence_container_storage_bytes!` charges
  a `:full` object.
- `boxes`: the copies `Base.summarysize` also charges when it reads an inline
  immutable element out of an array: one `Set` wrapper per observation and one
  entry struct per entry.

Container sizes follow the `:full` history: a container with at most 10 keys has
16 slots; a larger one is replayed (keys-only for the dataset and observation
`Dict`s, including the `sizehint!` rebuild at each mark; the observation's entries
for a `Set`) and its slot count read off. Observation-ID and dataset-ID strings
are charged separately (`_compact_full_string_bytes`), once per graph. Applies on
Julia 1.10 only (`_COMPACT_VERIFIED_LAYOUT`).
"""
function _compact_full_evidence_bytes(x::CompactQualmerData)::Tuple{Int, Int}
    _compact_check_layout(x)
    entries = x.entries
    E = _compact_full_entry_type(x)
    isempty(entries) && return (
        _compact_dict_bytes(String, Dict{String, Set{E}}, _COMPACT_EMPTY_DICT_SLOTS), 0)
    entry_payload = _compact_halves(x) *
                    _compact_vector_bytes(Int(x.quality_width), 1)
    containers = length(entries) * entry_payload
    boxes = length(entries) * sizeof(E)
    grouped, groups = _compact_groups(x)
    observations_per_dataset = Dict{UInt16, Int}()
    for (key, range) in groups
        set_slots = _compact_set_slots(x, view(grouped, range))
        containers += _compact_dict_bytes(E, Nothing, set_slots)
        boxes += sizeof(Set{E})
        dataset = UInt16(key >> 32)
        observations_per_dataset[dataset] = get(observations_per_dataset, dataset, 0) + 1
    end
    for (dataset, observations) in observations_per_dataset
        slots = observations <= _COMPACT_SMALL_DICT_KEYS ? _COMPACT_EMPTY_DICT_SLOTS :
                length(_compact_observation_key_order(x, dataset).slots)
        containers += _compact_dict_bytes(String, Set{E}, slots)
    end
    datasets = length(observations_per_dataset)
    dataset_slots = datasets <= _COMPACT_SMALL_DICT_KEYS ? _COMPACT_EMPTY_DICT_SLOTS :
                    length(_compact_dataset_key_order(x).slots)
    containers += _compact_dict_bytes(String, Dict{String, Set{E}}, dataset_slots)
    return (containers, boxes)
end

# Every `:compact` vertex and edge of `graph`, as `(vertices, edges)`.
function _compact_graph_data(graph::MetaGraphsNext.MetaGraph)
    vertices = CompactQualmerVertexData[]
    edges = CompactQualmerEdgeData[]
    for (_, (_, vertex)) in graph.vertex_properties
        vertex isa CompactQualmerVertexData && push!(vertices, vertex)
    end
    for (_, edge) in graph.edge_data
        edge isa CompactQualmerEdgeData && push!(edges, edge)
    end
    return vertices, edges
end

function _compact_graph_tables(graph::MetaGraphsNext.MetaGraph)
    tables = Base.IdSet{ObservationTable}()
    for (_, (_, vertex)) in graph.vertex_properties
        vertex isa CompactQualmerData && push!(tables, vertex.table)
    end
    for (_, edge) in graph.edge_data
        edge isa CompactQualmerData && push!(tables, edge.table)
    end
    return tables
end

"""
    _compact_full_string_bytes(graph) -> Int

Bytes `Base.summarysize` charges for the observation- and dataset-ID strings the
equivalent `:full` graph references: each distinct ID used by some vertex or edge
of `graph`, plus any equal-content `String` objects the table saw (duplicate read
IDs; see `ObservationTable`), which can only over-charge.
"""
function _compact_full_string_bytes(graph::MetaGraphsNext.MetaGraph)::Int
    used_observations = Base.IdDict{ObservationTable, BitVector}()
    used_datasets = Base.IdDict{ObservationTable, BitVector}()
    function mark!(data)
        data isa CompactQualmerData || return nothing
        table = data.table
        if !haskey(used_observations, table)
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
    for (_, (_, vertex)) in graph.vertex_properties
        mark!(vertex)
    end
    for (_, edge) in graph.edge_data
        mark!(edge)
    end
    total = 0
    for (table, observations) in used_observations
        for (i, used) in enumerate(observations)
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

const _COMPACT_SUMMARYSIZE_EXCLUDE = Union{DataType, Core.TypeName, Core.MethodInstance,
    CompactQualmerVertexData, CompactQualmerEdgeData}

# Bytes the `:full` vertex/edge data would add to `Base.summarysize` of `graph`
# beyond the walk with the compact data excluded: the wider inline vertex tuples,
# the boxed copies, the evidence containers and the ID strings.
function _compact_full_data_bytes(graph::MetaGraphsNext.MetaGraph)::Int
    total = 0
    vertex_value = valtype(graph.vertex_properties)
    if vertex_value <: Tuple{Any, CompactQualmerVertexData}
        label_type = keytype(graph.vertex_properties)
        full_vertex = QualmerVertexData{label_type}
        full_value = Tuple{vertex_value.parameters[1], full_vertex}
        widening = sizeof(full_value) - sizeof(vertex_value)
        # The `vals` array holds the wider `:full` tuple inline in every slot.
        total += length(graph.vertex_properties.slots) * widening
        for (_, (_, vertex)) in graph.vertex_properties
            # The walk charges each boxed tuple (wider under :full), the boxed
            # `QualmerVertexData` and its evidence.
            if _COMPACT_VERIFIED_LAYOUT
                containers, boxes = _compact_full_evidence_bytes(vertex)
                total += widening + sizeof(full_vertex) + containers + boxes
            else
                # Charged per object, so shared ID strings are counted once per
                # vertex: never less than :full.
                total += widening + Int(Base.summarysize(_compact_full_data(vertex)))
            end
        end
    end
    if valtype(graph.edge_data) <: CompactQualmerEdgeData
        for (_, edge) in graph.edge_data
            if _COMPACT_VERIFIED_LAYOUT
                containers, boxes = _compact_full_evidence_bytes(edge)
                total += sizeof(QualmerEdgeData) + containers + boxes
            else
                total += Int(Base.summarysize(_compact_full_data(edge)))
            end
        end
    end
    if _COMPACT_VERIFIED_LAYOUT
        total += _compact_full_string_bytes(graph)
    end
    return total
end

# Bytes the `:compact` data adds to `Base.summarysize` of `graph` beyond the walk
# with the compact data excluded: each vertex and edge object with its two
# arrays, and each shared table once (without a transient build index).
function _compact_actual_data_bytes(graph::MetaGraphsNext.MetaGraph)::Int
    vertices, edges = _compact_graph_data(graph)
    total = 0
    if _COMPACT_VERIFIED_LAYOUT
        for vertex in vertices
            total += sizeof(typeof(vertex)) +
                     _compact_vector_bytes(length(vertex.entries), sizeof(CompactQualityEntry)) +
                     _compact_vector_bytes(length(vertex.quality), 1)
        end
        for edge in edges
            total += sizeof(CompactQualmerEdgeData) +
                     _compact_vector_bytes(length(edge.entries),
                         sizeof(CompactEdgeQualityEntry)) +
                     _compact_vector_bytes(length(edge.quality), 1)
        end
    else
        exclude = Union{DataType, Core.TypeName, Core.MethodInstance, ObservationTable}
        for data in Iterators.flatten((vertices, edges))
            total += Int(Base.summarysize(data; exclude = exclude))
        end
    end
    for table in _compact_graph_tables(graph)
        total += Int(Base.summarysize(table;
            exclude = Union{DataType, Core.TypeName, Core.MethodInstance,
                _CompactBuildIndex}))
    end
    return total
end

"""
    _compact_full_equivalent_summarysize(graph) -> Int

`Base.summarysize` of the `:full` graph holding the same evidence as the
`:compact` `graph`, without building it: the walk of `graph` with the compact
data excluded (topology and label tables, which the two profiles share), plus
`_compact_full_data_bytes`.

On Julia 1.10 it is exact when no collection runs during either walk (a
collection can only make the `:full` walk report less), including duplicated
read IDs (see `ObservationTable`); after vertices or edges are deleted it can
exceed the `:full` value by at most the table's `alias_string_bytes`, never fall
below it. On other versions it is measured on
materialized `:full` objects and can only exceed the `:full` value.
"""
function _compact_full_equivalent_summarysize(graph::MetaGraphsNext.MetaGraph)::Int
    topology = Int(Base.summarysize(graph; exclude = _COMPACT_SUMMARYSIZE_EXCLUDE))
    return topology + _compact_full_data_bytes(graph)
end

"""
    _compact_live_heap_adjustment(graph) -> Int

Bytes to add to a live-heap reading taken while the `:compact` `graph` is alive so
the reading matches what it would be with the `:full` graph alive instead: the
`:full`-equivalent data bytes minus the `:compact` data bytes (both beyond the
shared topology, so no walk of the topology is needed).

The difference can legitimately be negative: the compact side charges the whole
shared `ObservationTable`, while the `:full`-equivalent side charges only the IDs
the graph's remaining vertices and edges use. A heavily pruned or cleaned copy
that shares the table (such as a cleaned decode graph) can therefore come out
below its table. A negative difference is returned as 0, meaning "no
adjustment": the reading is then lower than `:full`'s would be, which is
acceptable for an opt-in profile whose gate decisions are not guaranteed to
match `:full` anyway.
"""
function _compact_live_heap_adjustment(graph::MetaGraphsNext.MetaGraph)::Int
    return max(0, _compact_full_data_bytes(graph) - _compact_actual_data_bytes(graph))
end
