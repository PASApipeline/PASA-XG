#!/bin/bash
# Released LRAA: the LRAA inside an lraa-core image (no source checkout). Use as --lraa_cmd
# or $PASA_XG_LRAA. LRAA_SIF selects the image (default: the v0.51.1 release, commit bd1655e;
# the first release with --pasa_mode and --preassembled_input is v0.47.x or later).
P=/broad/hptmp/bhaas/PASAPIPELINE_PAPER
SIF=${LRAA_SIF:-/broad/hptmp/bhaas/resources/containers/lraa-core_0.51.1-bd1655e.sif}
APPTAINER=${APPTAINER:-/broad/hptmp/bhaas/tools/apptainer-1.5.3/bin/apptainer}
mkdir -p $P/PASA-XG/scratch/tmp
run() {
  "$APPTAINER" exec --containall --no-mount hostfs --pwd "$PWD" -B $P \
    --env TMPDIR=$P/PASA-XG/scratch/tmp,OMP_NUM_THREADS=1 "$SIF" LRAA "$@"
}
if [ "$1" == "--version" ]; then  # PASA-XG keys its cache on this: include the image
  echo "$(run --version 2>/dev/null | tail -1) image $(basename "$SIF" .sif)"
  exit 0
fi
run "$@"
