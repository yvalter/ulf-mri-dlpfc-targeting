"""Convert one FreeSurfer subject's left-hemisphere surfaces to GIFTI, HCP style.

Writes into <out>:
  L.white/pial/midthickness.native.surf.gii   coordinates in SCANNER RAS (mm) of the recon-all input volume
  L.sphere.native.surf.gii, L.sphere.reg.native.surf.gii
  L.sulc.native.shape.gii                     sulc * -1 (HCP convention: positive = sulcal fundus... as HCP)
  scanner_from_tkr.txt                        4x4, scanner RAS = M @ tkr RAS (from orig.mgz)
Usage: python3 fs2gii.py <fs_subject_dir> <out_dir>
"""
import os, sys
import numpy as np
import nibabel as nib
from nibabel.freesurfer import io as fsio

sd, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
orig = nib.load(os.path.join(sd, 'mri', 'orig.mgz'))
M = orig.header.get_vox2ras() @ np.linalg.inv(orig.header.get_vox2ras_tkr())
np.savetxt(os.path.join(out, 'scanner_from_tkr.txt'), M, fmt='%.8f')

def surf(coords, faces, fn, primary=None, secondary=None):
    meta = nib.gifti.GiftiMetaData({'AnatomicalStructurePrimary': 'CortexLeft'})
    pmeta = {'AnatomicalStructurePrimary': 'CortexLeft'}
    if secondary: pmeta['AnatomicalStructureSecondary'] = secondary
    if primary: pmeta['GeometricType'] = primary
    da_p = nib.gifti.GiftiDataArray(coords.astype(np.float32), intent='NIFTI_INTENT_POINTSET',
                                    datatype='NIFTI_TYPE_FLOAT32', meta=nib.gifti.GiftiMetaData(pmeta))
    da_t = nib.gifti.GiftiDataArray(faces.astype(np.int32), intent='NIFTI_INTENT_TRIANGLE',
                                    datatype='NIFTI_TYPE_INT32')
    nib.save(nib.gifti.GiftiImage(darrays=[da_p, da_t], meta=meta), fn)

def to_scanner(x): return (M @ np.c_[x, np.ones(len(x))].T).T[:, :3]

w, f = fsio.read_geometry(os.path.join(sd, 'surf', 'lh.white'))
p, f2 = fsio.read_geometry(os.path.join(sd, 'surf', 'lh.pial'))
assert (f == f2).all()
w, p = to_scanner(w), to_scanner(p)
surf(w, f, os.path.join(out, 'L.white.native.surf.gii'), 'Anatomical', 'GrayWhite')
surf(p, f, os.path.join(out, 'L.pial.native.surf.gii'), 'Anatomical', 'Pial')
surf((w + p) / 2, f, os.path.join(out, 'L.midthickness.native.surf.gii'), 'Anatomical', 'MidThickness')
for nm in ('sphere', 'sphere.reg'):
    c, ff = fsio.read_geometry(os.path.join(sd, 'surf', 'lh.' + nm))
    assert (ff == f).all()
    surf(c, f, os.path.join(out, f'L.{nm}.native.surf.gii'), 'Spherical')
s = -fsio.read_morph_data(os.path.join(sd, 'surf', 'lh.sulc')).astype(np.float32)
da = nib.gifti.GiftiDataArray(s, intent='NIFTI_INTENT_SHAPE', datatype='NIFTI_TYPE_FLOAT32')
nib.save(nib.gifti.GiftiImage(darrays=[da], meta=nib.gifti.GiftiMetaData({'AnatomicalStructurePrimary': 'CortexLeft'})),
         os.path.join(out, 'L.sulc.native.shape.gii'))
print(f'{sd}: {len(w)} vertices')
