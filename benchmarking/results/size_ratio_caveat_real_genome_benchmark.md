# Caveat: `genome_fraction` in committed real_genome_benchmark_*.csv files

The `genome_fraction` column in the committed
`benchmarking/results/real_genome_benchmark_*.csv` files is
`total_length / ref_size * 100`. That is an assembly **size ratio**, not
QUAST's aligned reference coverage. A fragmented or over-assembled result can
exceed 100%: in these tables it reaches 250.0% (Lambda, k = 11) and 324.4%
(CCCVd, from the wrong 246 bp denominator noted in `docs/src/benchmarks.md`).
Self-assembly of a single sequence also emits both the forward and
reverse-complement copies, which puts many rows near 200%.

Both harnesses that write these files, `benchmarking/t4_ksweep.jl` and
`benchmarking/real_genome_benchmark.jl`, now name the column `size_ratio` and
pick the most contiguous k by `n50 / n_contigs` (shared helpers in
`benchmarking/ksweep_selection.jl`). That is the most contiguous k, not the
most accurate one.

The CSVs committed before this change are historical evidence and were not
rewritten. Do not cite their `genome_fraction` column as aligned coverage, and
do not treat an argmax of that column as the most accurate k.
