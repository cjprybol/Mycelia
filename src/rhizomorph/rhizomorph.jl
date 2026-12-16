"""
Rhizomorph Graph Ecosystem

A comprehensive graph construction framework for bioinformatics that properly
handles all graph types as directed, strand-aware graphs where vertices and
edges are added only when observed.

# Core Principles
1. **Record exactly what we observe** - no inference, no canonicalization during construction
2. **Strand-specific by default** - preserve orientation as observed
3. **Evidence-based** - efficient tracking of observations through nested Dict structure
4. **Type-stable** - generic parameterization for performance

# Module Organization
- `core/`: Fundamental data structures and operations
  - `enums.jl`: StrandOrientation, GraphMode
  - `evidence-structures.jl`: Evidence entry types
  - `vertex-data.jl`: Vertex data structures for all graph types
  - `edge-data.jl`: Edge data structures for all graph types
  - `compact-qualmer-data.jl`: Flat qualmer evidence types (`memory_profile = :compact`)
  - `evidence-functions.jl`: Evidence manipulation and query functions
  - `graph-construction.jl`: Graph construction algorithms
  - `quality-functions.jl`: Quality score utilities
  - `compact-evidence-functions.jl`: Evidence interface for the `:compact` qualmer types
  - `graph-query.jl`: Graph query helpers
- `fixed-length/`: Fixed-length graph builders (k-mers, qualmers, n-grams)
- `variable-length/`: Variable-length graph builders (FASTA, FASTQ, strings)
- `algorithms/`: Graph algorithms
  - `path-finding.jl`: Eulerian paths and sequence reconstruction
  - `io.jl`: GFA and serialization I/O
  - `simplification.jl`: Bubble detection and graph simplification
  - `generation.jl`: Batch sequence generation via random walks
  - `metrics.jl`: Graph metrics (centrality, modularity, Betti numbers)
  - `error-correction.jl`: Greedy error correction via k-mer graph
- `analysis/`: Statistical analysis functions
  - `information-theory.jl`: Entropy, divergence, Zipf estimation
  - `sequence-quality.jl`: GC content, k-mer profiles, quality evaluation
"""
module Rhizomorph

# Access parent module bindings for shared helpers/types.
import ..Mycelia

# Import necessary packages for Rhizomorph functionality
import BioSequences
import CSV
import DataFrames
import DataStructures
import Distributions
import DocStringExtensions
import FASTX
import Graphs
import Kmers
import MetaGraphsNext
import Statistics

# Load core components
include("core/enums.jl")
include("core/evidence-structures.jl")
include("core/vertex-data.jl")
include("core/edge-data.jl")
include("core/compact-qualmer-data.jl")
include("core/evidence-functions.jl")
include("core/quality-functions.jl")
include("core/compact-evidence-functions.jl")
include("core/graph-query.jl")
include("core/graph-construction.jl")
include("core/graph-type-conversions.jl")

# Load algorithm modules
include("algorithms/path-finding.jl")
include("algorithms/io.jl")
include("algorithms/simplification.jl")
include("algorithms/repeats.jl")
include("algorithms/contigs.jl")
include("algorithms/generation.jl")
include("algorithms/metrics.jl")
include("algorithms/dynamic-k-selection.jl")
include("algorithms/error-correction.jl")
include("algorithms/filtering.jl")
include("algorithms/kmer-classification.jl")
include("algorithms/assembly-router.jl")
include("algorithms/momentum-fork-resolution.jl")

# Load analysis modules
include("analysis/information-theory.jl")
include("analysis/sequence-quality.jl")

# Load graph builders
include("fixed-length/kmer-graphs.jl")
include("fixed-length/qualmer-graphs.jl")
include("fixed-length/ngram-graphs.jl")
include("variable-length/string-graphs.jl")
include("variable-length/fasta-graphs.jl")
include("variable-length/fastq-graphs.jl")
include("variable-length/strand-conversions.jl")
include("assembly.jl")
include("stage2-inference.jl")
include("stage2-deconvolution.jl")

end  # module Rhizomorph
