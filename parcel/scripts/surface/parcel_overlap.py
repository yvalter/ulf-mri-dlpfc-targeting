"""Secondary outcome: agreement of the native 3T vs low-field parcellations and surfaces, in 3T space.

For each subject: low-field midthickness is moved to 3T space (rigid robust transform). Each 3T vertex is matched to its
nearest low-field vertex. Reported: Dice of parcels 46, a9-46v and 9-46d over 3T vertices, and the surface
distance (median, P95) within 25 mm of the 3T junction.
Usage: python3 parcel_overlap.py <surf_root> <targeting_root> <out_csv>
"""
import os, sys, csv, json
import numpy as np, nibabel as nib
from scipy.spatial import cKDTree

SR, TR, OUT = sys.argv[1:4]


def lta(fn):
    t = open(fn).read().splitlines(); i = [k for k, l in enumerate(t) if l.strip() == '1 4 4'][0]
    return np.array([list(map(float, l.split())) for l in t[i + 1:i + 5]])


rows = []
for i in range(23):
    s = 'sub-HYPE%02d' % i
    a, b = os.path.join(SR, s + '_3T'), os.path.join(SR, s + '_SS')
    if not (os.path.exists(os.path.join(a, 'junction_MSMSulc.json')) and os.path.exists(os.path.join(b, 'junction_MSMSulc.json'))):
        continue
    R = lta(os.path.join(TR, s, 'ss2t1_robustinit_ras.lta'))
    m3 = nib.load(os.path.join(a, 'L.midthickness.native.surf.gii')).darrays[0].data
    ms = nib.load(os.path.join(b, 'L.midthickness.native.surf.gii')).darrays[0].data
    ms = (R @ np.c_[ms, np.ones(len(ms))].T).T[:, :3]
    l3 = nib.load(os.path.join(a, 'L.HCP-MMP1.MSMSulc.native.label.gii')).darrays[0].data
    ls = nib.load(os.path.join(b, 'L.HCP-MMP1.MSMSulc.native.label.gii')).darrays[0].data
    d, idx = cKDTree(ms).query(m3)
    j3 = np.array(json.load(open(os.path.join(a, 'junction_MSMSulc.json')))['target_scanner_ras'])
    near = np.linalg.norm(m3 - j3, axis=1) < 25
    dice = []
    for k in (84, 85, 86):
        x, y = l3 == k, ls[idx] == k
        dice.append(round(float(2 * (x & y).sum() / (x.sum() + y.sum())), 4))
    rows.append([s, *dice, round(float(np.median(d[near])), 3), round(float(np.percentile(d[near], 95)), 3)])
    print(rows[-1])
with open(OUT, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['subject', 'dice_46', 'dice_a9-46v', 'dice_9-46d', 'surfdist_median_mm', 'surfdist_p95_mm'])
    w.writerows(rows)
