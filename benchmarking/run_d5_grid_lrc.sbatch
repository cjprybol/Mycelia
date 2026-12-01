#!/bin/bash
#SBATCH --job-name=d5_grid
#SBATCH --account=pc_mfnanofabio
#SBATCH --partition=lr8
#SBATCH --qos=lr8_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=200G
#SBATCH --time=72:00:00
#SBATCH --array=0-2
#SBATCH --output=d5_grid_%A_%a.out
#SBATCH --error=d5_grid_%A_%a.err
#
# LBNL Lawrencium wrapper for one D5 grid array task (td-yddpr.5). The task
# itself (toy gate, julia version check, temp root, runner call) is
# d5_grid_task.sh, shared with run_d5_grid_nersc.sbatch; this file holds only
# Lawrencium's directives, its julia, and its depot. Phases, the toy gate,
# D5_FULL and the two-array Phase A are as described in run_d5_grid_nersc.sbatch.
#
# Why these directives (cluster facts from 2026-11-19; timings from the LRC toy
# runs started 2026-11-19 and the 2-CPU toy submitted 2026-11-20):
#   lr8 (QOS lr8_normal, 72 h; 128 cores, 773 GB nodes) ran the toy's Lambda
#   ONT 10x and 100x :iterative cells at 0.95-1.18x Perlmutter's wall time;
#   lr7 ran them at 1.07-1.42x. lr6 is whole-node only, with 95 GB on most
#   nodes, under the memory a T4 100x :iterative cell needs.
#   72 h is the QOS limit, not a measured fit: T4 100x :iterative cells hit
#   Perlmutter's 48 h limit without finishing, so whether they fit 72 h is
#   unknown.
#   2 CPUs: on LRC the toy's :iterative cells kept 1.17-1.30 cores busy (sacct
#   TotalCPU / Elapsed), and the lr8 toy at 2 CPUs (28087251) was not slower
#   on them. The earlier 12-CPU default rested on ~9.7 busy cores per task on
#   Perlmutter, which did not describe this work. Read-set tasks (simulation,
#   minimap2, QUAST, the :none cells) have not been timed at 2 CPUs. The 4
#   Julia threads pinned in d5_grid_task.sh share the 2 CPUs.
#   --mem=200G is the un-sized envelope. Peaks differ by stratum: Lambda
#   :iterative cells ~18 GB at 10x and ~60 GiB at 100x; T4 100x read sets
#   123.8 GiB (sacct MaxRSS) and 153 GB (runner peak, unfinished task); T4 100x
#   :iterative cells 164-182 GiB MaxRSS before timing out. Submit each memory
#   class as its own array slice with its own --mem, and lower the envelope
#   from the cgroup memory.peak logged at exit. KillWait is 30 s, as on
#   Perlmutter.
# /global/scratch is Lustre, so the temp root is node-local /tmp (D5_TMPDIR
# overrides); the runner checks the corrector's rename there before any cell.
#
# PRE-STAGE ONCE on a login node (from the checkout root), with the julia the
# tasks use. The staged depot was built on 2026-11-19 by juliaup's lts channel,
# which was then 1.10.10 (the binary the 1.10.10 channel now points to). julia
# is pinned to juliaup's 1.10.10 channel (JULIAUP_CHANNEL, also set in
# d5_load_julia below), not lts or the juliaup default, which an update or
# `juliaup default` would move. d5_grid_task.sh refuses any other version, so
# another julia first on the submit shell's PATH stops the task, and a removed
# channel stops it with juliaup's own message in the log.
#   juliaup add 1.10.10
#   export JULIAUP_CHANNEL=1.10.10
#   export JULIA_DEPOT_PATH=/global/home/groups-sw/pc_mfnanofabio/cjprybol/.julia_depot_d5
#   export LD_LIBRARY_PATH=""
#   # The grid's own depot (5.5 GB with the conda envs, staged 2026-11-19). On
#   # 2026-11-19 the group's shared .julia_depot did not precompile (observed:
#   # Xorg_xkbcomp_jll's src/wrappers missing), and a depot staged on
#   # /global/scratch was cut off when that Lustre client returned ESHUTDOWN on
#   # the login node, so this one is on home (VAST). Tasks use it whatever the
#   # submit shell exports (login shells export the group depot); set D5_DEPOT
#   # to override.
#   julia --project=. -e 'import Pkg; Pkg.instantiate(); Pkg.precompile()'
#   julia --project=. -e 'import Mycelia; foreach(Mycelia.add_bioconda_env,
#       ["badread", "art", "minimap2", "quast"])'
#   # QUAST 5.3.0 imports distutils; the env resolved on 2026-11-19 (python
#   # 3.13.18) had no setuptools, so every QUAST call failed. Perlmutter's
#   # working env has setuptools 82.0.1; install the same:
#   "${JULIA_DEPOT_PATH}/conda/3/x86_64/bin/conda" install -y -n quast \
#       -c conda-forge setuptools=82.0.1
#   "${JULIA_DEPOT_PATH}/conda/3/x86_64/bin/conda" run -n quast quast.py --version
#   # references: copy <toy root>/refs/ into a new full root before its read-set
#   # array starts, so 96 tasks do not download the same files at once.
#
# USAGE (submit from benchmarking/; output roots under /global/scratch/users/$USER):
#   Toy: 3 read sets (the default array), then its 4 :iterative cells:
#     D5_ARGS="--toy" D5_OUTDIR=/global/scratch/users/$USER/d5_grid_toy \
#       sbatch --parsable --time=02:00:00 run_d5_grid_lrc.sbatch
#     D5_PHASE=A-cells D5_ARGS="--toy" \
#       D5_OUTDIR=/global/scratch/users/$USER/d5_grid_toy \
#       sbatch --array=0-3 --time=24:00:00 \
#       --dependency=afterany:<read_set_job_id> run_d5_grid_lrc.sbatch
#   Full Phase A, only after the user approves the launch (D5_FULL=1 and the
#   array override together, as on Perlmutter). This single-array form gives
#   every task the 200G envelope and the read sets 6 h. T4 100x tasks need
#   more: one :none cell of the T4 90%/100x read set took 10,951 s, so that
#   read set will not fit 6 h. Split by memory class as described above:
#     D5_FULL=1 D5_OUTDIR=/global/scratch/users/$USER/d5_grid \
#       sbatch --parsable --array=0-95%16 --time=06:00:00 run_d5_grid_lrc.sbatch
#     D5_FULL=1 D5_PHASE=A-cells D5_OUTDIR=/global/scratch/users/$USER/d5_grid \
#       sbatch --array=0-719%<cap> --dependency=afterany:<read_set_job_id> \
#       run_d5_grid_lrc.sbatch
#   Merge after both arrays finish:
#     D5_PHASE=merge D5_OUTDIR=... sbatch --array=0 --time=01:00:00 \
#       --dependency=afterany:<cell_job_id> run_d5_grid_lrc.sbatch
set -uo pipefail

D5_SITE_NAME="Lawrencium"
D5_SITE_DEPOT="/global/home/groups-sw/pc_mfnanofabio/cjprybol/.julia_depot_d5"
# juliaup's julia, unless one is already on PATH, on the pinned 1.10.10 channel
# (`juliaup add 1.10.10`). A missing channel makes juliaup exit with an error,
# which d5_grid_task.sh quotes when it refuses the task.
d5_load_julia() {
  export JULIAUP_CHANNEL=1.10.10
  command -v julia >/dev/null 2>&1 || export PATH="${HOME}/.juliaup/bin:${PATH}"
}
# sbatch runs a spooled copy of this file, so the shared body is found from the
# submit directory (benchmarking/); `bash <this file>` finds it next to the file.
D5_BENCH_DIR="${SLURM_SUBMIT_DIR:-$(dirname -- "${BASH_SOURCE[0]}")}"
[[ -r "${D5_BENCH_DIR}/d5_grid_task.sh" ]] || {
  echo "ERROR: no readable ${D5_BENCH_DIR}/d5_grid_task.sh; submit from the benchmarking/ directory of the checkout." >&2
  exit 1
}
# shellcheck source=d5_grid_task.sh
source "${D5_BENCH_DIR}/d5_grid_task.sh"
# d5_grid_task.sh always ends in exit; reaching this line means it stopped early
# (a return, or a syntax error, which bash reports just above).
echo "ERROR: ${D5_BENCH_DIR}/d5_grid_task.sh stopped without exiting (status $?)." >&2
exit 1
