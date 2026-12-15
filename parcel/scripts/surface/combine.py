"""Parcel-guided study: put the 3T and low-field junction targets in 3T space and compute the error.

For each subject:
  t3  = junction from the 3T recon (3T scanner RAS)
  lf  = junction from the SynthSR recon (SynthSR scanner RAS), moved to 3T space with the rigid
        mri_robust_register transform used in the MNI study (ss2t1_robustinit_ras.lta, RAS2RAS SynthSR -> 3T)
  error = |lf - t3|
Coil-handle reference (same rule as the MNI study: a point 20 mm from the target, 45 deg posterior-lateral in MNI
orientation): the MNI direction (-sin45, -cos45, 0) is carried into each scan through that scan's SynthMorph affine
(mni2t1_aff.lta / mni2ss_aff.lta, x_MNI = A x_subject); the low-field reference is then moved to 3T space rigidly.
Usage: python3 combine.py <surf_root> <targeting_root> <REG> <out_csv>
"""
import os, sys, csv, json
import numpy as np

SR, TR, REG, OUTF = sys.argv[1:5]


def lta_ras(fn):
    t = open(fn).read().splitlines(); i = [k for k, l in enumerate(t) if l.strip() == '1 4 4'][0]
    return np.array([list(map(float, l.split())) for l in t[i + 1:i + 5]])


def apply(M, x): return (M @ np.r_[x, 1.0])[:3]


dmni = 20.0 * np.array([-np.sin(np.pi / 4), -np.cos(np.pi / 4), 0.0])
rows = []
for i in range(23):
    s = 'sub-HYPE%02d' % i
    f3, fl = os.path.join(SR, s + '_3T', f'junction_{REG}.json'), os.path.join(SR, s + '_SS', f'junction_{REG}.json')
    if not (os.path.exists(f3) and os.path.exists(fl)):
        continue
    j3, jl = json.load(open(f3)), json.load(open(fl))
    R = lta_ras(os.path.join(TR, s, 'ss2t1_robustinit_ras.lta'))
    A3 = np.loadtxt(os.path.join(TR, s, 'mni2t1_aff.lta')); AL = np.loadtxt(os.path.join(TR, s, 'mni2ss_aff.lta'))
    t3 = np.array(j3['target_scanner_ras']); ln = np.array(jl['target_scanner_ras']); lf = apply(R, ln)
    d3 = np.linalg.solve(A3[:3, :3], dmni); d3 *= 20.0 / np.linalg.norm(d3)
    dl = np.linalg.solve(AL[:3, :3], dmni); dl *= 20.0 / np.linalg.norm(dl)
    q3 = t3 + d3; qlf = apply(R, ln + dl)
    err = float(np.linalg.norm(lf - t3))
    rows.append([s, 'junction', *t3.round(4), *lf.round(4), round(err, 4), *q3.round(4), *qlf.round(4), *ln.round(4),
                 j3['method'], jl['method'], j3['n_junction_vertices'], jl['n_junction_vertices']])
    print(f'{s}: error {err:.2f} mm ({j3["method"]}/{jl["method"]})')
hdr = ['subject', 'target', 't3_x', 't3_y', 't3_z', 'lf_x', 'lf_y', 'lf_z', 'error_mm', 'handle3t_x', 'handle3t_y',
       'handle3t_z', 'handlelf_x', 'handlelf_y', 'handlelf_z', 'lf_native_x', 'lf_native_y', 'lf_native_z',
       'method_3t', 'method_lf', 'njv_3t', 'njv_lf']
with open(OUTF, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(rows)
e = np.array([r[8] for r in rows])
if len(e):
    print(f'n={len(e)} mean {e.mean():.2f} sd {e.std(ddof=1) if len(e) > 1 else 0:.2f} median {np.median(e):.2f} '
          f'max {e.max():.2f} mm -> {OUTF}')
