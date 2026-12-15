#!/bin/bash
# Runs FreeSurfer 7.4.1 recon-all on 23 x (3T T1w, SynthSR T1w). Resumable: finished subjects are skipped,
# incomplete ones are restarted from scratch. Runs inside freesurfer/freesurfer:7.4.1 with /data = the study folder.
# Put your own FreeSurfer license at targeting/license.txt (not included in this repository).
export SUBJECTS_DIR=/data/parcel/fs
export FS_LICENSE=/data/targeting/license.txt
LOG=/data/parcel/logs/recon.status
NCPU=$(nproc); MEMG=$(awk '/MemTotal/{print int($2/1048576)}' /proc/meminfo)
NJOB=$(( NCPU/2 )); MJ=$(( MEMG/2 )); [ $MJ -lt $NJOB ] && NJOB=$MJ; [ $NJOB -gt 4 ] && NJOB=4; [ $NJOB -lt 1 ] && NJOB=1
NTHR=$(( NCPU/NJOB )); [ $NTHR -lt 1 ] && NTHR=1
echo "$(date) start: nproc=$NCPU memGB=$MEMG jobs=$NJOB threads/job=$NTHR" >> $LOG
done_ok() { local d=$SUBJECTS_DIR/$1
  [ -f $d/surf/lh.sphere.reg ] && [ -f $d/surf/lh.pial ] && [ -f $d/label/lh.aparc.annot ] && \
  grep -q "finished without error" $d/scripts/recon-all.log 2>/dev/null; }
export -f done_ok; export LOG NTHR
one() { s=$1; t=$2
  if [ "$t" = 3T ]; then id=${s}_3T; in=/data/nifti/$s/${s}_ses-GE_acq-MPRAGE_T1w.nii
  else id=${s}_SS; in=/data/synthsr/output/$s/${s}_ses-HFC_acq-iso_T1w_SynthSR.nii; fi
  if done_ok $id; then echo "$(date) $id already done" >> $LOG; return 0; fi
  rm -rf $SUBJECTS_DIR/$id
  echo "$(date) $id started" >> $LOG
  recon-all -s $id -i $in -all -parallel -openmp $NTHR > /data/parcel/logs/$id.out 2>&1
  if done_ok $id; then echo "$(date) $id finished OK" >> $LOG; else echo "$(date) $id FAILED (see logs/$id.out)" >> $LOG; fi
}
export -f one
for i in $(seq -w 0 22); do echo "sub-HYPE$i 3T"; echo "sub-HYPE$i SS"; done | xargs -P $NJOB -L 1 bash -c 'one $0 $1'
echo "$(date) all recon-all jobs ended" >> $LOG
