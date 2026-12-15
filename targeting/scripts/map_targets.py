"""Step 4-5 of the DLPFC targeting study: map MNI targets into each subject and compute 3T-vs-low-field errors.

For every subject and each of the 15 MNI targets P (plus a handle-reference point Q 20 mm posterior-lateral of P,
i.e. 45 deg from the midline, used later to orient the TMS coil):
  - 3T target   : invert the SynthMorph warp MNI->3T (fixed = 3T brain)        -> point in 3T (head-mesh) space
  - LF target   : invert the SynthMorph warp MNI->SynthSR (fixed = SynthSR)    -> point in SynthSR native space,
                  then move it into 3T space with the rigid SynthSR->3T transform
  - error       : Euclidean distance between the LF target (in 3T space) and the 3T target
SynthMorph deformable fields are displacements on the fixed grid: x_moving(MNI) = x_fixed + d(x_fixed). Points are
mapped MNI->subject by solving x + d(x) = P (fixed-point iteration; residuals are reported).

The rigid SynthSR->3T transform is mri_robust_register initialized with SynthMorph (run_robust.sh).
Usage: python3 map_targets.py <targeting_dir>
"""
import os, sys, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nii import load
from warp import invert_points

T = sys.argv[1]
P = np.loadtxt(os.path.join(T, 'dlpfc_coords_mni.txt'))
ang = np.deg2rad(45.0)
lat = np.sign(P[:, 0])                                      # lateral = away from midline (-x for left targets)
Q = P + 20.0 * np.c_[lat * np.sin(ang), -np.cos(ang) * np.ones(len(P)), np.zeros(len(P))]


def read_rigid(sdir):
    """Return 4x4 RAS matrix mapping SynthSR world coords -> 3T world coords."""
    # mri_robust_register initialized with the SynthMorph rigid result (see run_robust.sh)
    txt = open(os.path.join(sdir, 'ss2t1_robustinit_ras.lta')).read().splitlines()
    assert any('LINEAR_RAS_TO_RAS' in l for l in txt), 'expected a RAS2RAS LTA'
    i = [k for k, l in enumerate(txt) if l.strip() == '1 4 4'][0]
    return np.array([list(map(float, l.split())) for l in txt[i + 1:i + 5]])           # src(SynthSR) -> dst(3T)


def apply(M, x): return (M @ np.c_[x, np.ones(len(x))].T).T[:, :3]


out_dir = os.path.join(T, 'results'); os.makedirs(out_dir, exist_ok=True)
rows, worst = [], 0.0
for i in range(23):
    s = 'sub-HYPE%02d' % i; sd = os.path.join(T, s)
    need = ['mni2t1_warp.nii.gz', 'mni2ss_warp.nii.gz', 'ss2t1_robustinit_ras.lta']
    if not all(os.path.exists(os.path.join(sd, f)) for f in need):
        print(f'{s}: SKIPPED (inputs not ready)'); continue
    w3, a3, _ = load(os.path.join(sd, 'mni2t1_warp.nii.gz'))
    wl, al, _ = load(os.path.join(sd, 'mni2ss_warp.nii.gz'))
    R = read_rigid(sd)
    t3, r1 = invert_points(w3, a3, P); q3, r2 = invert_points(w3, a3, Q)
    ln, r3 = invert_points(wl, al, P); qln, r4 = invert_points(wl, al, Q)
    lf, qlf = apply(R, ln), apply(R, qln)
    worst = max(worst, r1.max(), r2.max(), r3.max(), r4.max())
    d = np.linalg.norm(lf - t3, axis=1)
    for k in range(len(P)):
        rows.append([s, k + 1, *P[k], *t3[k].round(3), *lf[k].round(3), round(float(d[k]), 3),
                     *q3[k].round(3), *qlf[k].round(3), *ln[k].round(3)])
    print(f'{s}: mean error {d.mean():.2f} mm, max {d.max():.2f} mm')

hdr = ['subject', 'target', 'mni_x', 'mni_y', 'mni_z', 't3_x', 't3_y', 't3_z', 'lf_x', 'lf_y', 'lf_z', 'error_mm',
       'handle3t_x', 'handle3t_y', 'handle3t_z', 'handlelf_x', 'handlelf_y', 'handlelf_z',
       'lf_native_x', 'lf_native_y', 'lf_native_z']
fn = os.path.join(out_dir, 'targets_and_errors_rigid-robust.csv')
with open(fn, 'w', newline='') as f:
    wtr = csv.writer(f); wtr.writerow(hdr); wtr.writerows(rows)
e = np.array([r[11] for r in rows])
print(f'ALL: n={len(e)} mean {e.mean():.2f} sd {e.std(ddof=1):.2f} median {np.median(e):.2f} max {e.max():.2f} mm; '
      f'max inversion residual {worst:.2e} mm; wrote {fn}')
