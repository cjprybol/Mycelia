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
(see `CompactEvidenceView`). Assembly and correction output is therefore the same
as under `:full`.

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
"""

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
- `alias_string_bytes::Int`: bytes `Base.summarysize` would charge for distinct
  `String` objects whose content was already interned (duplicate read IDs). Only
  the memory gate reads it, to keep its `:full`-equivalent charge from falling
  below what `:full` holds.
- `last_alias`: the last such alias object, so one object passed for many
  entries in a row is charged once.
"""
mutable struct ObservationTable
    const observation_ids::Vector{String}
    const observation_index::Dict{String, UInt32}
    const dataset_ids::Vector{String}
    const dataset_index::Dict{String, UInt16}
    alias_string_bytes::Int
    last_alias::Union{Nothing, String}

    function ObservationTable()
        new(String[], Dict{String, UInt32}(), String[], Dict{String, UInt16}(), 0, nothing)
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
- `quality::Vector{UInt8}`: every entry's Phred+33 quality bytes, concatenated;
  all entries of one vertex have the same width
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
    rebuild_marks::NTuple{2, UInt32}
    observation_count::UInt32

    function CompactQualmerVertexData(kmer::T, table::ObservationTable) where {T}
        new{T}(
            kmer, table, CompactQualityEntry[], UInt8[], (UInt32(0), UInt32(0)), UInt32(0))
    end
end

function CompactQualmerVertexData{T}(kmer::T, table::ObservationTable) where {T}
    CompactQualmerVertexData(kmer, table)
end

"""
    CompactQualmerEdgeData(table)

Edge data for the `:compact` qualmer profile; holds the same evidence as
`QualmerEdgeData`. Fields as for `CompactQualmerVertexData`, with
`CompactEdgeQualityEntry` entries and `2w` quality bytes per entry (`from` then
`to`).
"""
mutable struct CompactQualmerEdgeData
    const table::ObservationTable
    const entries::Vector{CompactEdgeQualityEntry}
    const quality::Vector{UInt8}
    rebuild_marks::NTuple{2, UInt32}
    observation_count::UInt32

    function CompactQualmerEdgeData(table::ObservationTable)
        new(table, CompactEdgeQualityEntry[], UInt8[], (UInt32(0), UInt32(0)), UInt32(0))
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

Read-only wrapper of one observation's evidence `Set` in a materialized compact
view. Iterates in the wrapped `Set`'s order.
"""
struct ReadOnlyEvidenceSet{E} <: AbstractSet{E}
    set::Set{E}
end

"""
    ReadOnlyObservationEvidence{E}

Read-only wrapper of one dataset's `observation_id => Set` map in a materialized
compact view. Values are returned as `ReadOnlyEvidenceSet`s.
"""
struct ReadOnlyObservationEvidence{E} <: AbstractDict{String, ReadOnlyEvidenceSet{E}}
    dict::Dict{String, Set{E}}
end

"""
    CompactEvidenceView{D, E}

What `getproperty(x, :evidence)` returns for `:compact` data: a read-only
`AbstractDict{String, ReadOnlyObservationEvidence{E}}` with the same keys,
values and iteration order as the `evidence` field of the equivalent `:full`
object.

Order-free queries (`length`, `isempty`, `haskey`, `preferred_evidence_strand`)
are answered from the flat entries. Anything that iterates or indexes builds the
`:full` containers once per view by replaying the entries through `add_evidence!`
and the recorded container rebuilds (`_compact_full_evidence`), which reproduces
the `:full` iteration order exactly. Writes throw.
"""
mutable struct CompactEvidenceView{D, E} <:
               AbstractDict{String, ReadOnlyObservationEvidence{E}}
    const data::D
    materialized::Union{Nothing, Dict{String, Dict{String, Set{E}}}}
end
