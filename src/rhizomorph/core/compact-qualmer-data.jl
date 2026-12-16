"""
Compact qualmer evidence storage (`memory_profile = :compact`).

`QualmerVertexData` / `QualmerEdgeData` keep evidence in a
`Dict{String, Dict{String, Set{...}}}`: at one observation a vertex owns about
fifteen heap objects (three nested containers, an entry and its quality vector).
The types below keep the SAME evidence in flat, pointer-free arrays, so a vertex
owns three heap objects regardless of how many observations it has, and the
garbage collector never scans the entries.

They are an implementation of `:full`, not a reduced profile: every observation,
dataset, position, strand and quality byte is kept, entries are deduplicated
exactly as the `:full` `Set` deduplicates them, and `getproperty(x, :evidence)`
returns a read-only view that iterates in the order the `:full` containers would
(see `CompactEvidenceView`).

The profile is opt-in. Graph contents, accessor results and corrector output
match :full whenever the memory gate is not near a decision threshold. Near a
threshold, decode decisions can differ, because the gate's inputs cannot be made
identical: :full measures its graph with Base.summarysize while collection runs
(which varies between calls), the previous pass's graph is still alive and not
adjusted, and Base.gc_live_bytes includes allocator overhead and uncollected
garbage that differ by profile. :compact is therefore opt-in and not a drop-in
for pre-registered or benchmark runs.

# Layout invariants
1. Entries are isbits (`CompactQualityEntry`, `CompactEdgeQualityEntry`).
2. Observation and dataset IDs live once per graph in a shared `ObservationTable`
   and entries hold indices into it. The table keeps the `String` objects the
   caller passed in.
3. Entries are kept in insertion order and deduplicated on (dataset,
   observation, position(s), strand, quality bytes), the fields `==` compares
   for `QualityEvidenceEntry` / `EdgeQualityEvidenceEntry` under the `Set`.
4. `count_total_observations` counts distinct (dataset, observation) pairs, as
   the nested `Dict`s do.
5. Each vertex and edge is a distinct mutable object with a stable identity (the
   soft-EM snapshot is an `IdDict` keyed by edge object).
6. Evidence-container rebuilds (`_copy_evidence_data` /
   `_move_evidence_containers` during the double-strand conversion) are recorded
   as marks, so the read-only view replays the same container history and
   therefore the same iteration order as `:full`.
7. The layout is append-only: entries and quality bytes are never removed or
   rewritten, and `length(quality) == stride * length(entries)` always holds
   (`stride` is `quality_width` for vertices, `2 * quality_width` for edges).

# Where `:compact` differs from `:full` (each throws `ArgumentError`)
- `merge_strand_evidence!` / `merge_strands!` (no production caller).
- A third evidence-container rebuild of one object (a third double-strand
  conversion of the same data).
- Quality vectors of different lengths on one vertex or edge, or an edge entry
  whose `from_quality` and `to_quality` differ in length (graph builders always
  store length-k vectors).
- Positions outside `Int32`.
"""

"""
    _CompactBuildIndex

Transient lookup index for building `:compact` data in O(1) amortized time per
insertion. It exists only while a graph builder or conversion holds it on the
table (`_compact_begin_index!` / `_compact_end_index!`, released in a `finally`);
it is not part of the graph and is never charged as graph memory. Only objects
with at least `_COMPACT_INDEX_MIN_ENTRIES` entries are indexed; smaller ones,
and every object while no index exists, are scanned, which is correct but
linear in the object's size.

- `ids`: indexed objects, keyed by the object itself (so it stays alive and its
  identity cannot be reused), mapped to a small integer id
- `indexed`: entries already indexed, per id; entries added since are indexed at
  the object's next lookup
- `observations`: (id, dataset/observation key) pairs that have an entry
- `datasets`: (id, dataset) pairs that have an entry
- `entries`: (id, dataset/observation key, position key, strand/quality hash) of
  each stored entry, mapped to its index; a hit is confirmed byte for byte
"""
mutable struct _CompactBuildIndex
    const ids::IdDict{Any, Int}
    const indexed::Vector{Int}
    const observations::Set{Tuple{Int, UInt64}}
    const datasets::Set{Tuple{Int, UInt16}}
    const entries::Dict{Tuple{Int, UInt64, UInt64, UInt64}, Int32}

    function _CompactBuildIndex()
        new(IdDict{Any, Int}(), Int[], Set{Tuple{Int, UInt64}}(),
            Set{Tuple{Int, UInt16}}(), Dict{Tuple{Int, UInt64, UInt64, UInt64}, Int32}())
    end
end

"""
    ObservationTable()

Per-graph interning table for observation and dataset IDs, shared by every
`CompactQualmerVertexData` and `CompactQualmerEdgeData` of a graph (and by graphs
converted from it).

Entries refer to IDs by index. Indices are assigned in first-seen order and never
change, so the table may only grow. It is not thread-safe for writes: interning
happens during graph construction, which is single-threaded per graph.

# Fields
- `observation_ids::Vector{String}`: observation ID for each index (the first
  `String` object seen with that content)
- `observation_index::Dict{String, UInt32}`: content-keyed lookup
- `dataset_ids::Vector{String}` / `dataset_index::Dict{String, UInt16}`: the same
  for dataset IDs
- `alias_string_bytes::Int`: bytes `Base.summarysize` would charge for the
  extra `String` objects the equivalent `:full` graph holds: an ID object whose
  content was already interned under a different object (duplicate read IDs, or
  the same dataset ID passed as two objects) is a key of the `:full` containers
  wherever its insertion created the key (a new observation, or a new dataset,
  on that vertex or edge). Each such object is charged once, when that first
  happens. Only the memory gate reads it. After vertices or edges are deleted
  the `:full` graph may no longer hold an object charged here, so the charge can
  then exceed the `:full` size by at most these bytes (decisions can differ only
  within that band).
- `counted_aliases`: the alias objects already charged, by data address (which
  stays unique because the object is kept here).
- `build_index`: the transient `_CompactBuildIndex` while a builder holds one.
"""
mutable struct ObservationTable
    const observation_ids::Vector{String}
    const observation_index::Dict{String, UInt32}
    const dataset_ids::Vector{String}
    const dataset_index::Dict{String, UInt16}
    alias_string_bytes::Int
    const counted_aliases::Dict{UInt, String}
    build_index::Union{Nothing, _CompactBuildIndex}

    function ObservationTable()
        new(String[], Dict{String, UInt32}(), String[], Dict{String, UInt16}(), 0,
            Dict{UInt, String}(), nothing)
    end
end

"""
    CompactQualityEntry

Isbits vertex evidence entry for the `:compact` profile. Holds the fields of a
`QualityEvidenceEntry` except the quality bytes, which live in the owning
vertex's `quality` buffer, plus table indices for its dataset and observation.

`first_of_observation` is true on the first entry of each (dataset, observation)
pair in insertion order; it lets the observation count and the memory charge be
computed without a lookup structure.
"""
struct CompactQualityEntry
    observation::UInt32
    position::Int32
    dataset::UInt16
    first_of_observation::Bool
    strand::StrandOrientation
end

"""
    CompactEdgeQualityEntry

Isbits edge evidence entry for the `:compact` profile: the fields of an
`EdgeQualityEvidenceEntry` except the two quality vectors, which live in the
owning edge's `quality` buffer (`from` bytes then `to` bytes per entry).
"""
struct CompactEdgeQualityEntry
    observation::UInt32
    from_position::Int32
    to_position::Int32
    dataset::UInt16
    first_of_observation::Bool
    strand::StrandOrientation
end

"""
    CompactQualmerVertexData{T}(kmer, table)

Vertex data for the `:compact` qualmer profile; holds the same evidence as
`QualmerVertexData{T}`.

# Fields
- `Kmer::T`: the k-mer as observed
- `table::ObservationTable`: the graph's shared ID table
- `entries::Vector{CompactQualityEntry}`: evidence in insertion order, deduplicated
- `quality::Vector{UInt8}`: every entry's Phred+33 quality bytes, concatenated
- `quality_width::UInt32`: quality bytes per entry (set by the first entry)
- `rebuild_marks::NTuple{2, UInt32}`: entry counts at which `:full` would have
  rebuilt its evidence containers (0 = unused)
- `observation_count::UInt32`: distinct (dataset, observation) pairs

`getproperty(vertex, :evidence)` returns a read-only `CompactEvidenceView`.
"""
mutable struct CompactQualmerVertexData{T}
    const Kmer::T
    const table::ObservationTable
    const entries::Vector{CompactQualityEntry}
    const quality::Vector{UInt8}
    quality_width::UInt32
    rebuild_marks::NTuple{2, UInt32}
    observation_count::UInt32

    function CompactQualmerVertexData(kmer::T, table::ObservationTable) where {T}
        new{T}(kmer, table, CompactQualityEntry[], UInt8[], UInt32(0),
            (UInt32(0), UInt32(0)), UInt32(0))
    end
end

function CompactQualmerVertexData{T}(kmer::T, table::ObservationTable) where {T}
    CompactQualmerVertexData(kmer, table)
end

"""
    CompactQualmerEdgeData(table)

Edge data for the `:compact` qualmer profile; holds the same evidence as
`QualmerEdgeData`. Fields as for `CompactQualmerVertexData`, with
`CompactEdgeQualityEntry` entries and `2 * quality_width` quality bytes per entry
(`from` then `to`).
"""
mutable struct CompactQualmerEdgeData
    const table::ObservationTable
    const entries::Vector{CompactEdgeQualityEntry}
    const quality::Vector{UInt8}
    quality_width::UInt32
    rebuild_marks::NTuple{2, UInt32}
    observation_count::UInt32

    function CompactQualmerEdgeData(table::ObservationTable)
        new(table, CompactEdgeQualityEntry[], UInt8[], UInt32(0), (UInt32(0), UInt32(0)),
            UInt32(0))
    end
end

const CompactQualmerData = Union{CompactQualmerVertexData, CompactQualmerEdgeData}

"""
Vertex data types that hold per-observation qualmer evidence: `QualmerVertexData`
(`:full`) and `CompactQualmerVertexData` (`:compact`).
"""
const AnyQualmerVertexData = Union{QualmerVertexData, CompactQualmerVertexData}

"""
Edge data types that hold per-observation qualmer evidence: `QualmerEdgeData`
(`:full`) and `CompactQualmerEdgeData` (`:compact`).
"""
const AnyQualmerEdgeData = Union{QualmerEdgeData, CompactQualmerEdgeData}

# ----------------------------------------------------------------------------
# Read-only evidence views
# ----------------------------------------------------------------------------

"""
    ReadOnlyEvidenceSet{E}

Read-only view of one observation's evidence `Set` within a
`CompactEvidenceView`. It resolves through its parent on every access, so it
reflects evidence added after it was created, as the live `:full` `Set` does.
"""
struct ReadOnlyEvidenceSet{E} <: AbstractSet{E}
    view::AbstractDict{String}
    dataset_id::String
    observation_id::String
end

"""
    ReadOnlyObservationEvidence{E}

Read-only view of one dataset's `observation_id => Set` map within a
`CompactEvidenceView`; values are `ReadOnlyEvidenceSet`s. Resolves through its
parent on every access.
"""
struct ReadOnlyObservationEvidence{E} <: AbstractDict{String, ReadOnlyEvidenceSet{E}}
    view::AbstractDict{String}
    dataset_id::String
end

"""
    CompactEvidenceView{D, E}

What `getproperty(x, :evidence)` returns for `:compact` data: a read-only
`AbstractDict{String, ReadOnlyObservationEvidence{E}}` with the same keys,
values and iteration order as the `evidence` field of the equivalent `:full`
object.

Order-free queries (`length`, `isempty`, `haskey`, `preferred_evidence_strand`)
are answered from the flat entries. Anything that iterates or indexes builds the
`:full` containers by replaying the entries through `add_evidence!` and the
recorded container rebuilds (`_compact_full_evidence`), which reproduces the
`:full` iteration order exactly. The built containers are cached with the entry
count they were built from and rebuilt when evidence has been added since, so a
view always agrees with the live data. Writes throw.
"""
mutable struct CompactEvidenceView{D, E} <:
               AbstractDict{String, ReadOnlyObservationEvidence{E}}
    const data::D
    materialized::Union{Nothing, Dict{String, Dict{String, Set{E}}}}
    materialized_entries::Int
    # Inner constructor only: the default outer constructor leaves `E` unbound
    # when `materialized === nothing` (flagged by Aqua's unbound-args check).
    function CompactEvidenceView{D, E}(data::D,
            materialized::Union{Nothing, Dict{String, Dict{String, Set{E}}}},
            materialized_entries::Int) where {D, E}
        return new{D, E}(data, materialized, materialized_entries)
    end
end
