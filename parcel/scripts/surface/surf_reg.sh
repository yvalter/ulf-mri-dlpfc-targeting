#!/bin/bash
# HCP-style left-hemisphere registration of one FreeSurfer subject to fs_LR and HCP-MMP1.0 label mapping.
# Follows HCPpipelines PostFreeSurfer (FreeSurfer2CaretConvertAndRegisterNonlinear.sh + MSMSulc.sh):
#   1. FS sphere.reg (fsaverage) -> fs_LR via the HCP fsaverage->fs_LR deformed sphere      (sphere.reg.reg_LR)
#   2. affine rotation of the native sphere to reg_LR, radius 100                         (sphere.rot)
#   3. MSMSulc: msm --conf=MSMSulcStrainFinalconf, native sulc -> L.refsulc.164k_fs_LR      (sphere.MSMSulc)
#   4. HCP-MMP1.0 (32k fs_LR) labels -> native mesh through the MSMSulc sphere (BARYCENTRIC, -largest)
# Usage: surf_reg.sh <fs_subject_dir> <out_dir>
# Needs HCPpipelines (HCPPIPEDIR), Connectome Workbench (wb_command) and MSM v3 (msm); see README.
set -euo pipefail
SD=$1; OUT=$2; REG=MSMSulc
HERE=$(cd "$(dirname "$0")" && pwd); ATLAS=${ATLAS_DIR:-$HERE/../../atlas}
HCPPIPEDIR=${HCPPIPEDIR:?set HCPPIPEDIR to the HCPpipelines folder}
ATL=$HCPPIPEDIR/global/templates/standard_mesh_atlases
CONF=$HCPPIPEDIR/MSMConfig/MSMSulcStrainFinalconf
WB=${WB:-wb_command}; MSM=${MSM:-msm}
mkdir -p "$OUT"
python3 "$HERE/fs2gii.py" "$SD" "$OUT" > "$OUT/fs2gii.log"
cd "$OUT"
for f in L.white L.pial L.midthickness L.sphere L.sphere.reg; do $WB -set-structure $f.native.surf.gii CORTEX_LEFT; done
$WB -set-structure L.sulc.native.shape.gii CORTEX_LEFT
$WB -surface-sphere-project-unproject L.sphere.reg.native.surf.gii $ATL/fs_L/fsaverage.L.sphere.164k_fs_L.surf.gii \
    $ATL/fs_L/fs_L-to-fs_LR_fsaverage.L_LR.spherical_std.164k_fs_L.surf.gii L.sphere.reg.reg_LR.native.surf.gii
if [ ! -f L.sphere.MSMSulc.native.surf.gii ]; then
  $WB -surface-affine-regression L.sphere.native.surf.gii L.sphere.reg.reg_LR.native.surf.gii rotate.L.mat
  $WB -surface-apply-affine L.sphere.native.surf.gii rotate.L.mat L.sphere_rot.surf.gii
  $WB -surface-modify-sphere L.sphere_rot.surf.gii 100 L.sphere.rot.native.surf.gii
  mkdir -p MSMSulc
  ( cd MSMSulc && $MSM --conf=$CONF --inmesh=../L.sphere.rot.native.surf.gii \
      --refmesh=$ATL/fsaverage.L_LR.spherical_std.164k_fs_LR.surf.gii --indata=../L.sulc.native.shape.gii \
      --refdata=$ATL/L.refsulc.164k_fs_LR.shape.gii --out=L. --verbose > msm.log 2>&1 )
  cp MSMSulc/L.sphere.reg.surf.gii L.sphere.MSMSulc.native.surf.gii
  $WB -set-structure L.sphere.MSMSulc.native.surf.gii CORTEX_LEFT
  $WB -surface-distortion L.sphere.native.surf.gii L.sphere.MSMSulc.native.surf.gii L.ArealDistortion_MSMSulc.native.shape.gii
fi
RS=L.sphere.MSMSulc.native.surf.gii
$WB -label-resample $ATLAS/L.HCP-MMP1.32k_fs_LR.label.gii $ATL/L.sphere.32k_fs_LR.surf.gii $RS BARYCENTRIC \
    L.HCP-MMP1.$REG.native.label.gii -largest
echo "done $REG"
