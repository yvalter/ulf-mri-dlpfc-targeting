"""QC of steps 3-4: brain-mask Dice for the MNI->3T and MNI->SynthSR warps and for the rigid SynthSR->3T alignment
(mri_robust_register initialized with SynthMorph)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nii import load; from warp import trilinear, world2vox, vox2world, phi
T = sys.argv[1]; mm, maff, _ = load(os.path.join(T, 'template', 'mni_mask.nii.gz'))
def grid(mask, aff, step=2):
    g = np.argwhere(np.ones(mask.shape, bool)[::step, ::step, ::step]) * step
    return vox2world(aff, g), mask[g[:, 0], g[:, 1], g[:, 2]] > 0.5
def dice(a, b): return 2 * (a & b).sum() / (a.sum() + b.sum())
def apply(M, x): return (M @ np.c_[x, np.ones(len(x))].T).T[:, :3]
def robust_mat(sd):
    txt = open(os.path.join(sd, 'ss2t1_robustinit_ras.lta')).read().splitlines()
    i = [k for k, l in enumerate(txt) if l.strip() == '1 4 4'][0]
    return np.array([list(map(float, l.split())) for l in txt[i + 1:i + 5]])
print('subject  dice_MNI->3T  dice_MNI->SynthSR  dice_rigid_SynthSR->3T')
for i in [int(a) for a in sys.argv[2:]] or range(23):
    s = 'sub-HYPE%02d' % i; sd = os.path.join(T, s)
    if not os.path.exists(os.path.join(sd, 'mni2ss_warp.nii.gz')): print(s, 'not ready'); continue
    out = [s]
    for tgt in ('t1', 'ss'):
        m, a, _ = load(os.path.join(sd, f'{tgt}_mask.nii.gz')); xyz, ins = grid(m, a)
        w, wa, _ = load(os.path.join(sd, f'mni2{tgt}_warp.nii.gz'))
        out.append(round(dice(np.nan_to_num(trilinear(mm, world2vox(maff, phi(w, wa, xyz)))) > 0.5, ins), 4))
    t1m, t1a, _ = load(os.path.join(sd, 't1_mask.nii.gz')); xyz, ins = grid(t1m, t1a)
    ssm, ssa, _ = load(os.path.join(sd, 'ss_mask.nii.gz'))
    Rr = robust_mat(sd)                                                    # x_t1 = Rr x_ss
    out.append(round(dice(np.nan_to_num(trilinear(ssm, world2vox(ssa, apply(np.linalg.inv(Rr), xyz)))) > 0.5, ins), 4))
    print(*out, flush=True)
