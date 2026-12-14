#!/bin/bash

# ======================= USER SETTINGS =======================
NAME_RUN="run5_rerun6"                      # change this for every new run
#STARS=(31218 46523 35067 29551 25004 38985 38923 10347 31586 21991) # stars to run, separated by spaces (any number)
STARS=(31218)
NOISE_SEEDS=(495370463)   # leave empty to generate new seeds; or paste e.g. (123 456 ...) to reuse
MAX_PARALLEL=2
SCRIPT=PE_with_resonance_n0.py
RESULTS_DIR=results/NS_resonance_transdimensional

# Write your explanation of this run between the EXPLANATION lines:
read -r -d '' EXPLANATION << 'EXPLANATION'
Rerun of star 1 from previous run. Same noise seed. Now NMAX=0 in the script, so there shouldn't be any resonance.
EXPLANATION
# ==============================================================

# CHANGED: per-run directories
OUT_DIR="outputfiles/${NAME_RUN}"          # .out / .err files
RUN_DIR="${RESULTS_DIR}/${NAME_RUN}"       # results + explanation file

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