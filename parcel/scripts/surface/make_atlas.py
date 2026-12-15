"""Build the left-hemisphere HCP-MMP1.0 label file on the 32k fs_LR mesh used by surf_reg.sh.

Inputs (from the hcp_utils 0.1.0 Python package, folder hcp_utils/data):
  mmp_1.0.npz               HCP-MMP1.0 parcellation on the 91,282 CIFTI grayordinates (map_all, labels, rgba, ids)
  fMRI_vertex_info_32k.npz  CIFTI-to-mesh vertex indices (grayl = left-cortex vertices of the 32,492-vertex mesh)
Output:
  L.HCP-MMP1.32k_fs_LR.label.gii   label 0 = medial wall ('???'), labels 1-180 = left-hemisphere areas
                                   (46 = 84, a9-46v = 85, 9-46d = 86)
Usage: python3 make_atlas.py <hcp_utils_data_dir> <out_dir>
"""
import os, sys
import numpy as np
import nibabel as nib

src, out = sys.argv[1], sys.argv[2]
mmp = np.load(os.path.join(src, 'mmp_1.0.npz'))
vi = np.load(os.path.join(src, 'fMRI_vertex_info_32k.npz'))
grayl, nl = vi['grayl'], int(vi['num_meshl'])
lab = np.zeros(nl, dtype=np.int32)
lab[grayl] = mmp['map_all'][:len(grayl)]                 # left cortex comes first in the CIFTI grayordinate order
assert lab.max() <= 180, 'left-hemisphere labels expected'

table = nib.gifti.GiftiLabelTable()
names = {int(i): str(n) for i, n in zip(mmp['ids'], mmp['labels'])}
cols = {int(i): c for i, c in zip(mmp['ids'], mmp['rgba'])}
for k in range(181):
    L = nib.gifti.GiftiLabel(key=k)
    L.label = '???' if k == 0 else names[k]
    r, g, b, a = (0.0, 0.0, 0.0, 0.0) if k == 0 else (float(x) for x in cols[k])
    L.red, L.green, L.blue, L.alpha = r, g, b, a
    table.labels.append(L)
img = nib.GiftiImage(labeltable=table, meta=nib.gifti.GiftiMetaData({'AnatomicalStructurePrimary': 'CortexLeft'}))
img.add_gifti_data_array(nib.gifti.GiftiDataArray(lab, intent='NIFTI_INTENT_LABEL', datatype='NIFTI_TYPE_INT32'))
os.makedirs(out, exist_ok=True)
nib.save(img, os.path.join(out, 'L.HCP-MMP1.32k_fs_LR.label.gii'))
print('labels on', int((lab > 0).sum()), 'of', nl, 'vertices')
