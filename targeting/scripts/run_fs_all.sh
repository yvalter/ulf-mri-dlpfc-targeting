#!/bin/bash
# Steps 1-4 of the DLPFC targeting study, all subjects, inside freesurfer/freesurfer:7.4.1.
#   1  SynthStrip: 3T T1 (charm m2m T1.nii.gz = head-mesh space) and SynthSR(T1w)
#   2  SynthStrip: MNI152_T1_1mm (SimNIBS/FSL template)
#   3  SynthMorph rigid SynthSR brain -> 3T brain (initialization for mri_robust_register, see run_robust.sh)
#   4  SynthMorph MNI brain -> subject brain: affine, then deformable (-e 192) initialized with the affine
# Re-runnable: finished outputs are skipped. Writes only under /data/targeting.
T=/data/targeting; M=$T/template/mni_brain.nii.gz; P=$T/logs/fs_progress.txt
log() { echo "$(date '+%F %T')  $*" | tee -a $P; }
[ -f $M ] || mri_synthstrip -i $T/template/MNI152_T1_1mm.nii.gz -o $M -m $T/template/mni_mask.nii.gz
log "START"
for i in $(seq -w 0 22); do
  S=sub-HYPE$i; O=$T/$S; mkdir -p $O
  [ -f $O/t1_brain.nii.gz ] || mri_synthstrip -i /data/charm/m2m_$S/T1.nii.gz -o $O/t1_brain.nii.gz -m $O/t1_mask.nii.gz > $O/log_strip_t1.txt 2>&1
  [ -f $O/ss_brain.nii.gz ] || mri_synthstrip -i /data/synthsr/output/$S/${S}_ses-HFC_acq-iso_T1w_SynthSR.nii -o $O/ss_brain.nii.gz -m $O/ss_mask.nii.gz > $O/log_strip_ss.txt 2>&1
  [ -f $O/ss2t1_synthmorph.lta ] || mri_synthmorph -m rigid -t $O/ss2t1_synthmorph.lta -o $O/ss_brain_in_t1_synthmorph.nii.gz $O/ss_brain.nii.gz $O/t1_brain.nii.gz > $O/log_rigid_sm.txt 2>&1
  for tgt in t1 ss; do
    F=$O/${tgt}_brain.nii.gz
    [ -f $O/mni2${tgt}_aff.lta ] || mri_synthmorph -m affine -t $O/mni2${tgt}_aff.lta $M $F > $O/log_aff_$tgt.txt 2>&1
    [ -f $O/mni2${tgt}_warp.nii.gz ] || mri_synthmorph -m deform -e 192 -i $O/mni2${tgt}_aff.lta -t $O/mni2${tgt}_warp.nii.gz -o $O/mni_in_${tgt}.nii.gz $M $F > $O/log_warp_$tgt.txt 2>&1
  done
  ok=1; for f in t1_brain.nii.gz ss_brain.nii.gz ss2t1_synthmorph.lta mni2t1_warp.nii.gz mni2ss_warp.nii.gz; do [ -f $O/$f ] || { ok=0; log "$S MISSING $f"; }; done
  [ $ok = 1 ] && log "$S done"
done
log "ALL DONE"
