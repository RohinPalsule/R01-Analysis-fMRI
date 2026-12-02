#!/bin/bash

usage() {
    echo "Usage: $0 <sublist.txt>"
    echo ""
    echo "Arguments:"
    echo "  sublist.txt   Text file containing one subject ID per line"
    echo ""
    echo "Example:"
    echo "  $0 sublist.txt"
    exit 1
}

if [[ $# -lt 1 ]] || [[ $1 == "-h" ]] || [[ $1 == "--help" ]]; then
    usage
fi

SUBLIST=$1

if [[ ! -f "$SUBLIST" ]]; then
    echo "Error: Subject list '$SUBLIST' does not exist."
    exit 1
fi
module load ants/2.3.5
REF=/data/opt/apps/fsl/6.0.4/data/standard/MNI152_T1_2mm_brain.nii.gz
mkdir -p MNI_masks/

while IFS= read -r SUBJECT_ID || [[ -n "$SUBJECT_ID" ]]; do
    [[ -z "$SUBJECT_ID" ]] && continue
	SUBJECT_ID="${SUBJECT_ID%%_*}"
    echo "Processing subject: $SUBJECT_ID"

    INFILE="../RSA/transformed_masks/sub-${SUBJECT_ID}/roi_t/b_gray_dilD_3.45mm.nii.gz"
    OUTFILE="MNI_masks/sub-${SUBJECT_ID}_b_gray_dilD_3.45mm.nii.gz"
    TRANSFORM="../../R01-fmri/fmriprep_pepolar/sub-${SUBJECT_ID}/ses-3/anat/sub-${SUBJECT_ID}_ses-3_acq-mprage_from-T1w_to-MNI152NLin2009cAsym_mode-image_xfm.h5"
#    TRANSFORM="../../R01-fmri/fmriprep_pepolar/sub-${SUBJECT_ID}/ses-3/anat/sub-${SUBJECT_ID}_ses-3_acq-mpragelowres_from-T1w_to-MNI152NLin2009cAsym_mode-image_xfm.h5"
#    TRANSFORM="../../R01-fmri/fmriprep_pepolar/sub-${SUBJECT_ID}/anat/sub-${SUBJECT_ID}_acq-mprage_from-T1w_to-MNI152NLin2009cAsym_mode-image_xfm.h5"

    antsApplyTransforms \
        -d 3 \
        -i $INFILE \
        -r $REF \
        -o $OUTFILE \
        -t $TRANSFORM
done < "$SUBLIST"
