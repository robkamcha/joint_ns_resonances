#!/bin/bash

# ======================= USER SETTINGS =======================
NAME_RUN="run7_loudest10_rerun"            # change this for every new run
SNR_FILE=results/snrdistr_results.txt      # lines: index snr duration_s
N_LOUDEST=10                               # number of loudest events to select
SNR_MAX=""                                 # optional: ignore events with SNR above this (e.g. 500); empty = no cutoff
MAX_PARALLEL=2
SCRIPT=PE_with_resonances_update3.py
NOISE_SEEDS=()                             # leave empty to generate new seeds; or paste e.g. (123 456 ...) to reuse
RESULTS_DIR=results/NS_resonance_transdimensional

# Write your explanation of this run between the EXPLANATION lines:
read -r -d '' EXPLANATION << 'EXPLANATION'
This runs checks whethter the luminosity distance is recovered well after the bug fix (run5_rerun5 more explanation) for the 
loudest signals.
EXPLANATION
# ==============================================================

# CHANGED: per-run directories
OUT_DIR="outputfiles/${NAME_RUN}"          # .out / .err files
RUN_DIR="${RESULTS_DIR}/${NAME_RUN}"       # results + explanation file

# ---------------- Select the N loudest events ----------------
if [[ ! -f "$SNR_FILE" ]]; then
    echo "Error: $SNR_FILE not found." >&2
    exit 1
fi

# Keep only valid data lines (integer index, numeric SNR), optionally apply
# an SNR cutoff, sort by SNR descending (numeric), take the top N.
SELECTED=$(
    LC_ALL=C awk -v max="$SNR_MAX" '
        $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ {
            if (max == "" || $2 + 0 <= max + 0) print $1, $2
        }' "$SNR_FILE" \
    | LC_ALL=C sort -k2,2gr \
    | head -n "$N_LOUDEST"
)

if [[ -z "$SELECTED" ]]; then
    echo "Error: no valid events found in $SNR_FILE." >&2
    exit 1
fi

mapfile -t STARS < <(awk '{print $1}' <<< "$SELECTED")

if (( ${#STARS[@]} < N_LOUDEST )); then
    echo "Warning: only ${#STARS[@]} events available (requested $N_LOUDEST)." >&2
fi
# --------------------------------------------------------------

# CHANGED: refuse to reuse an existing run directory (replaces the old
# check on the explanation file, which now lives inside RUN_DIR)
if [[ -e "$RUN_DIR" ]]; then
    echo "Error: $RUN_DIR already exists. Change NAME_RUN or remove the directory." >&2
    exit 1
fi

# CHANGED: create the new directories
mkdir -p "$OUT_DIR" "$RUN_DIR"

# Generate seeds if none given
if (( ${#NOISE_SEEDS[@]} == 0 )); then
    for idx in "${!STARS[@]}"; do
        NOISE_SEEDS+=( $(( RANDOM * 32768 + RANDOM )) )
    done
elif (( ${#NOISE_SEEDS[@]} != ${#STARS[@]} )); then
    echo "Error: NOISE_SEEDS must have the same length as STARS" >&2
    exit 1
fi

# Record star -> seed mapping (also covers stars that get rejected on SNR)
SEED_FILE="${RUN_DIR}/${NAME_RUN}_noise_seeds.txt"
for idx in "${!STARS[@]}"; do
    echo "${STARS[idx]} ${NOISE_SEEDS[idx]}"
done > "$SEED_FILE"

# CHANGED: explanation file now lives in the run directory
EXPL_FILE="${RUN_DIR}/${NAME_RUN}_explanation.txt"
{
    echo "Run name:   ${NAME_RUN}"
    echo "Started:    $(date)"
    echo "STARS=(${STARS[*]})  MAX_PARALLEL=$MAX_PARALLEL  SCRIPT=$SCRIPT"
    echo "Selection:  ${N_LOUDEST} loudest from ${SNR_FILE} (SNR_MAX='${SNR_MAX}')"
    echo "Index  SNR:"
    echo "$SELECTED"
    echo "------------------------------------------------------------"
    echo "$EXPLANATION"
} > "$EXPL_FILE"

echo "NOISE_SEEDS=(${NOISE_SEEDS[*]})" >> "$EXPL_FILE"

run_one() {
    local i=$1
    local star=$2
    local seed=$3
    local status

    echo "$(date): run $i, star $star"

    # CHANGED: output files go to outputfiles/NAME_RUN/std_PE_run{i}.out/.err
    nohup uv run python "$SCRIPT" --star "$star" --run "$i" --name_run "$NAME_RUN" --noise_seed "$seed" \
        > "${OUT_DIR}/std_PE_run${i}.out" \
        2> "${OUT_DIR}/std_PE_run${i}.err"
    status=$?

    if (( status == 3 )); then
        echo "$(date): run $i, star $star rejected (SNR outside [12, 500])"
    else
        echo "$(date): run $i finished with exit code $status (star $star)"
    fi
    return "$status"
}

for idx in "${!STARS[@]}"; do
    i=$((idx + 1))                   # run number: 1, 2, 3, ...

    # Once MAX_PARALLEL jobs are running, wait until one has finished
    if (( i > MAX_PARALLEL )); then
        wait -n
    fi
    run_one "$i" "${STARS[idx]}" "${NOISE_SEEDS[idx]}" &
done

wait
echo "$(date): all runs finished"