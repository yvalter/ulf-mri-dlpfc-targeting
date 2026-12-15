#!/bin/bash
# Step 3: rigid alignment of the SynthSR brain to the 3T brain with mri_robust_register (6 dof, --satit --iscale),
# initialized with the SynthMorph rigid alignment from run_fs_all.sh (--ixform). Applied identically to all subjects.
# Output: ss2t1_robustinit_ras.lta (RAS-to-RAS, SynthSR -> 3T), used for every low-field target (T1-T16).
# SynthMorph's matrix maps fixed(3T) RAS -> moving(SynthSR) RAS, i.e. NiftyReg ("inverse RAS2RAS") convention.
T=/data/targeting; P=$T/logs/robust_progress.txt
log() { echo "$(date '+%F %T')  $*" | tee -a $P; }
log "START robust (initialized with SynthMorph rigid)"
for i in $(seq -w 0 22); do
  S=sub-HYPE$i; O=$T/$S
  [ -f $O/ss2t1_robustinit_ras.lta ] && { log "$S already done"; continue; }
  lta_convert --inniftyreg $O/ss2t1_synthmorph.lta --src $O/ss_brain.nii.gz --trg $O/t1_brain.nii.gz \
              --outlta $O/ss2t1_init.lta > $O/log_robustinit.txt 2>&1
  mri_robust_register --mov $O/ss_brain.nii.gz --dst $O/t1_brain.nii.gz --ixform $O/ss2t1_init.lta \
      --lta $O/ss2t1_robustinit.lta --satit --iscale --mapmov $O/ss_brain_in_t1_robustinit.nii.gz >> $O/log_robustinit.txt 2>&1
  lta_convert --inlta $O/ss2t1_robustinit.lta --outlta $O/ss2t1_robustinit_ras.lta >> $O/log_robustinit.txt 2>&1
  if [ -f $O/ss2t1_robustinit_ras.lta ]; then log "$S done"; else log "$S FAILED (see log_robustinit.txt)"; fi
done
log "ALL DONE"
