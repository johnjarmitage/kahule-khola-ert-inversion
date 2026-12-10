#!/usr/bin/env bash
# Run optimal lambda inversions for the ERT profiles as suggested from find-optimal-lambda-all-ERTs.sh.

set -u

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PYGIMLI_DIR="/home/irsrvshare3/R16/hydrogeom/kahule-kola/ert-inversion/"
DATA_DIR="${PYGIMLI_DIR}/pyGIMLi_files"
OUTPUT_DIR="${PYGIMLI_DIR}/site-specific-inversions-blocky-output/optimal-models"
PYTHON="${PYTHON:-python}"
FAILED=0

mkdir -p "$OUTPUT_DIR"

run_location() {
    local name="$1"
    local lambda="$2"
    local paradepth="$3"
    shift 3

    echo "${name}"
    if "$PYTHON" "${SCRIPT_DIR}/save_optimal_model.py" \
        "$@" \
        --name "$name" \
        --lambda "$lambda" \
        --paradepth "$paradepth" \
        --output-dir "$OUTPUT_DIR" \
        --blocky \
        > "${SCRIPT_DIR}/logs/log_save_optimal_model_${name}.txt" 2>&1; then
        echo "Completed ${name}"
    else
        local status=$?
        echo "Failed ${name} (exit ${status}); see log_save_optimal_model_${name}.txt" >&2
        FAILED=1
    fi
}

#run_location "ERT6011_Gumba" 5 30 \
#    --before "${DATA_DIR}/before_ISM_2023/9_beforeISM.ohm" \
#    --during "${DATA_DIR}/during_ISM_2023/6011_duringISM.ohm" \
#    --after "${DATA_DIR}/after_ISM_2022/6011_afterISM.ohm"

#run_location "ERT6012_Meadow" 4 60 \
#    --before "${DATA_DIR}/before_ISM_2023/10_beforeISM.ohm" \
#    --during "${DATA_DIR}/during_ISM_2023/6012_duringISM.ohm" \
#    --after "${DATA_DIR}/after_ISM_2022/6012_afterISM.ohm"

#run_location "ERT6013_FilledGully" 4 80 \
#    --before "${DATA_DIR}/before_ISM_2023/6_beforeISM.ohm" \
#    --during "${DATA_DIR}/during_ISM_2023/6013_duringISM.ohm" \
#    --after "${DATA_DIR}/after_ISM_2022/6013_afterISM.ohm"

#run_location "ERT6015_KahuleVillage" 4 60 \
#    --before "${DATA_DIR}/before_ISM_2023/12_beforeISM.ohm" \
#    --after "${DATA_DIR}/after_ISM_2022/6015_afterISM.ohm"

run_location "ERT6020_Outlet" 8 30 \
    --before "${DATA_DIR}/before_ISM_2023/20_beforeISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6020_afterISM.ohm"

if (( FAILED )); then
    echo "One or more locations failed; inspect the per-location logs." >&2
    exit 1
fi

echo "All locations completed."
