#!/bin/bash
# M cells of a cells file per array task, one after the other, on a CPU partition. Fill in the placeholders <...> first.
#   sbatch --array=0-<T-1>%<max at once> array_cpu_chunk.sbatch <cells file> <M>
# Cells = the lines that are not empty and do not start with '#'; T = ceil(cells / M); task i runs cells i*M .. i*M+M-1
# (0-based, in file order). A failing cell does not stop the others of the bundle, but the task exits with the first
# non-zero exit code, so afterok / sacct see the failure. EXCORR2_B / EXCORR2_EXP / EXCORR2_PY override the folders and
# the interpreter (for a local logic test).
# BASE: a folder that holds the clone of the repository (BASE/<REPO>/experiments) and a Python environment (BASE/env)
#SBATCH --job-name=excorr2_cpuchunk
#SBATCH --account=<ACCOUNT>
#SBATCH --partition=<CPU_PARTITION>
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=<BASE>/logs/%x_%A_%a.out
B=${EXCORR2_B:-<BASE>}
EXP=${EXCORR2_EXP:-$B/<REPO>/experiments}
PY=${EXCORR2_PY:-$B/env/bin/python -X utf8}
F=${1:?cells file}
M=${2:?bundle size}
cd "$EXP" || exit 1
mapfile -t CELLS < <(grep -v '^[[:space:]]*#' "$F" | tr -d '\r' | grep '[^[:space:]]')
N=${#CELLS[@]}
ID=${SLURM_ARRAY_TASK_ID:?no array task id}
first=$((ID * M))
if [ "$first" -ge "$N" ]; then
    echo "task $ID: no cell (file $F has $N cells, bundle size $M)"
    exit 3
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16} PYTHONUNBUFFERED=1
rc=0
for ((i = first; i < first + M && i < N; i++)); do
    line=${CELLS[$i]}
    echo "=== task $ID cell $i of $N on $(hostname) at $(date '+%F %T'): $line"
    eval "$PY $line"
    c=$?
    echo "=== cell $i exit $c at $(date '+%F %T')"
    if [ "$c" -ne 0 ] && [ "$rc" -eq 0 ]; then rc=$c; fi
done
exit $rc
