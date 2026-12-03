# Shared k-sweep column and selection helpers for benchmarking/t4_ksweep.jl and
# benchmarking/real_genome_benchmark.jl (td-ouix).
#
# Kept in their own file so both harnesses use one definition and a test can
# include and call them directly; the harnesses themselves download genomes at
# load time, so they cannot be included by a test.

import DataFrames

"""
    assembly_size_ratio(total_length, ref_size) -> Float64

Assembly size ratio in percent: `total_length / ref_size * 100`, rounded to one
decimal. This is not QUAST's aligned genome fraction. It can exceed 100%, for
example when self-assembly emits both the forward and reverse-complement copy
of a genome. A non-positive `ref_size` gives 0.0.
"""
function assembly_size_ratio(total_length::Integer, ref_size::Integer)::Float64
    ref_size <= 0 && return 0.0
    return round(Float64(total_length) / Float64(ref_size) * 100; digits = 1)
end

"""
    most_contiguous_score(n50, n_contigs) -> Float64

Contiguity score `n50 / n_contigs`. Higher means more contiguous, not more
accurate. A non-positive contig count scores 0.0.
"""
function most_contiguous_score(n50::Integer, n_contigs::Integer)::Float64
    n_contigs <= 0 && return 0.0
    return Float64(n50) / Float64(n_contigs)
end

"""
    most_contiguous_k_row(subset) -> DataFrameRow

The row of `subset` with the highest `most_contiguous_score`, i.e. the most
contiguous k, not the most accurate one. Ties go to the first such row in
`subset`'s order (the sweep order). `subset` must have `n50` and `n_contigs`
columns and at least one row.
"""
function most_contiguous_k_row(subset::DataFrames.AbstractDataFrame)
    DataFrames.nrow(subset) > 0 ||
        throw(ArgumentError("most_contiguous_k_row needs at least one row"))
    scores = [most_contiguous_score(row.n50, row.n_contigs) for row in eachrow(subset)]
    return subset[argmax(scores), :]
end
