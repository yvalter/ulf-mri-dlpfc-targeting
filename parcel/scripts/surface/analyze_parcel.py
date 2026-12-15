"""Summary statistics for the parcel-guided study (junction of HCP-MMP1.0 46 / 9-46d / a9-46v).
Usage: python3 analyze_parcel.py <results_dir>
Inputs: junction_targets_MSMSulc.csv, efield_junction_MSMSulc.csv, parcel_overlap_MSMSulc.csv
Also compares with the MNI study (../targeting results) when given as a second argument.
"""
import sys, os, csv
import numpy as np
from scipy import stats

R = sys.argv[1]
MNI = sys.argv[2] if len(sys.argv) > 2 else None
t = {r['subject']: r for r in csv.DictReader(open(os.path.join(R, 'junction_targets_MSMSulc.csv')))}
e = {r['subject']: r for r in csv.DictReader(open(os.path.join(R, 'efield_junction_MSMSulc.csv')))}
o = {r['subject']: r for r in csv.DictReader(open(os.path.join(R, 'parcel_overlap_MSMSulc.csv')))}
S = sorted(t)


def d(x, k=1.0):
    x = np.asarray(x, float)
    return (f'mean {x.mean():.2f} ± {x.std(ddof=1):.2f}, median {np.median(x):.2f} '
            f'(IQR {np.percentile(x, 25):.2f}–{np.percentile(x, 75):.2f}), range {x.min():.2f}–{x.max():.2f}')


err = np.array([float(t[s]['error_mm']) for s in S])
print('n subjects', len(S))
print('Targeting error (mm):', d(err))
for thr in (3, 5, 7, 10):
    print(f'  > {thr} mm: {np.sum(err > thr)}/{len(err)} ({100 * np.mean(err > thr):.1f}%)')
dxyz = np.array([[float(t[s]['lf_' + a]) - float(t[s]['t3_' + a]) for a in 'xyz'] for s in S])
print('Signed LF-3T offset x/y/z (mm): mean', dxyz.mean(0).round(2), 'sd', dxyz.std(0, ddof=1).round(2))
print('  one-sample t tests p:', [round(float(stats.ttest_1samp(dxyz[:, k], 0).pvalue), 3) for k in range(3)])

if e:
    E3 = np.array([float(e[s]['E_3T_mean']) for s in S]); EL = np.array([float(e[s]['E_LF_mean']) for s in S])
    pct = 100 * (EL - E3) / E3
    print('E_3T (V/m):', d(E3)); print('E_LF (V/m):', d(EL))
    print('dE% :', d(pct)); print('|dE%|:', d(np.abs(pct)))
    for thr in (1, 2, 5):
        print(f'  |dE| > {thr}%: {np.sum(np.abs(pct) > thr)}/{len(pct)}')
    w = stats.wilcoxon(EL, E3); print(f'Wilcoxon E_LF vs E_3T: W={w.statistic:.1f} p={w.pvalue:.3f}')
    sh = np.array([float(e[s]['coil_centre_shift_mm']) for s in S]); an = np.array([float(e[s]['coil_angle_diff_deg']) for s in S])
    print('coil center shift (mm):', d(sh)); print('coil angle diff (deg):', d(an))
    for nm, v in (('error', err), ('shift', sh), ('angle', an)):
        r = stats.spearmanr(v, np.abs(pct)); print(f'Spearman {nm} vs |dE%|: rho={r.correlation:.2f} p={r.pvalue:.3f}')
    snap = np.array([float(e[s]['snap_dist_mm']) for s in S]); print('3T junction to nearest GM element (mm):', d(snap))
if o:
    for k in ('dice_46', 'dice_a9-46v', 'dice_9-46d', 'surfdist_median_mm', 'surfdist_p95_mm'):
        print(k, d([float(o[s][k]) for s in S]))
    md = np.array([np.mean([float(o[s][k]) for k in ('dice_46', 'dice_a9-46v', 'dice_9-46d')]) for s in S])
    r = stats.spearmanr(md, err); print(f'Spearman mean Dice vs error: rho={r.correlation:.2f} p={r.pvalue:.4f}')
    sd = np.array([float(o[s]['surfdist_median_mm']) for s in S])
    r = stats.spearmanr(sd, err); print(f'Spearman surface distance vs error: rho={r.correlation:.2f} p={r.pvalue:.3f}')
if MNI:
    m = list(csv.DictReader(open(os.path.join(MNI, 'targets_and_errors_rigid-robust.csv'))))
    me = np.array([np.mean([float(r['error_mm']) for r in m if r['subject'] == s]) for s in S])
    print('MNI-study per-subject mean error (mm):', d(me))
    w = stats.wilcoxon(err, me); print(f'Wilcoxon parcel vs MNI per-subject error: p={w.pvalue:.4f}')
    r = stats.spearmanr(err, me); print(f'Spearman parcel vs MNI error: rho={r.correlation:.2f} p={r.pvalue:.3f}')
