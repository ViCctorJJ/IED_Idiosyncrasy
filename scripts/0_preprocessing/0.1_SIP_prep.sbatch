#!/bin/bash
#SBATCH --job-name=s${SUBJ}_SIP_fprep
#SBATCH --partition=partition
#SBATCH --account=account
#SBATCH --time=03:00:00
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --mem-per-cpu=2800
#SBATCH --cpus-per-task=1

# Load Singularity module
module load singularity

# Set environment variables
export TEMPLATEFLOW_HOST_HOME="/TEMPLATEFLOW_HOST_HOME"
export SINGULARITYENV_TEMPLATEFLOW_HOME="/templateflow"

#User inputs:
SUBJ=$1
BIDS_DIR="/BIDS_DIR" # where the raw BIDS data is located
WORK_DIR="/WORK_DIR"
OUTPUT_DIR="/OUTPUT_DIR/sub-${SUBJ}"

#Run fmriprep
echo "Processing subject-${SUBJ}"
singularity run -e \
    --bind "${TEMPLATEFLOW_HOST_HOME}:${SINGULARITYENV_TEMPLATEFLOW_HOME}" \
    /project/ycleong/my_images/fmriprep-24.0.1.simg \
    ${BIDS_DIR} ${OUTPUT_DIR} participant \
    -w ${WORK_DIR} \
    --participant-label ${SUBJ} \
    --output-spaces MNI152NLin6Asym \
    --skip_bids_validation \
    --md-only-boilerplate \
    --fs-license-file /fs-license_DIR/license.txt \
    --fs-no-reconall \
    --stop-on-first-crash
