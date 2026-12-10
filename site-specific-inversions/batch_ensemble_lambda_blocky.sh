#!/usr/bin/env bash

# slurm job batch file for running shared-lambda inversions for the ERT profiles in find-lambda-all-ERTs.sh.

#SBATCH --wckey MPH12001
#SBATCH --job-name=PYTHON-ert-inversion
#SBATCH --output=logs/ert-inversion_%j.out
#SBATCH --error=logs/ert-inversion_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --qos=long
#SBATCH --time=4-00:00:00

module load GCCcore/13.2.0
module load Python/3.11.5

source $WORK$USER/ert-inversion-env/bin/activate

SCRIPT_DIR="${WORK}${USER}/ert-inversion/site-specific-inversions"
PYGIMLI_DIR="/home/irsrvshare3/R16/hydrogeom/kahule-kola/ert-inversion/"
DATA_DIR="${PYGIMLI_DIR}/pyGIMLi_files"
OUTPUT_DIR="${PYGIMLI_DIR}/site-specific-inversions-ensemble-blocky-output"
PYTHON="${PYTHON:-python}"
FAILED=0

mkdir -p "$OUTPUT_DIR"

run_location() {
    local name="$1"
    local paradepth="$2"
    shift 2

    echo "${name}"
    if "$PYTHON" "${SCRIPT_DIR}/ensemble_lambda_blocky.py" \
        "$@" \
        --name "$name" \
        --paradepth "$paradepth" \
        --lambda_min 3.0 \
        --lambda_max 20.0 \
        --output-dir "$OUTPUT_DIR" \
        > "${OUTPUT_DIR}/log_${name}.txt" 2>&1; then
        echo "Completed ${name}"
    else
        local status=$?
        echo "Failed ${name} (exit ${status}); see log_${name}.txt" >&2
        FAILED=1
    fi
}

run_location "ERT6010_ListiRidge" 30 \
    --before "${DATA_DIR}/before_ISM_2023/8_beforeISM_adjusted.ohm" \
    --during "${DATA_DIR}/during_ISM_2023/6010_duringISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6010_afterISM.ohm"

run_location "ERT6011_Gumba" 30 \
    --before "${DATA_DIR}/before_ISM_2023/9_beforeISM.ohm" \
    --during "${DATA_DIR}/during_ISM_2023/6011_duringISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6011_afterISM.ohm"

run_location "ERT6012_Meadow" 60 \
    --before "${DATA_DIR}/before_ISM_2023/10_beforeISM.ohm" \
    --during "${DATA_DIR}/during_ISM_2023/6012_duringISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6012_afterISM.ohm"

run_location "ERT6013_FilledGully" 80 \
    --before "${DATA_DIR}/before_ISM_2023/6_beforeISM.ohm" \
    --during "${DATA_DIR}/during_ISM_2023/6013_duringISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6013_afterISM.ohm"

run_location "ERT6014_GullyListi_WesternSide" 60 \
    --before "${DATA_DIR}/before_ISM_2023/11_beforeISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6014_afterISM.ohm"

run_location "ERT6015_KahuleVillage" 60 \
    --before "${DATA_DIR}/before_ISM_2023/12_beforeISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6015_afterISM.ohm"

run_location "ERT6020_Outlet" 30 \
    --before "${DATA_DIR}/before_ISM_2023/20_beforeISM.ohm" \
    --after "${DATA_DIR}/after_ISM_2022/6020_afterISM.ohm"


if (( FAILED )); then
    echo "One or more locations failed; inspect the per-location logs." >&2
    exit 1
fi

echo "All locations completed."
