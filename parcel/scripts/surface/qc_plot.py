"""QC figure: native midthickness around the junction, coloured by HCP-MMP1.0 parcel, 3T vs SynthSR.
Usage: python3 qc_plot.py <surf_root> <subject> <out.png>
"""
import sys, os, json
import numpy as np, nibabel as nib
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

root, s, out = sys.argv[1:4]
COL = {84: '#e4572e', 85: '#29a3d6', 86: '#76b041'}   # 46, a9-46v, 9-46d
NAME = {84: '46', 85: 'a9-46v', 86: '9-46d'}
fig = plt.figure(figsize=(11, 5.2))
for k, tag in enumerate(['3T', 'SS']):
    d = os.path.join(root, f'{s}_{tag}')
    g = nib.load(os.path.join(d, 'L.midthickness.native.surf.gii')); X, F = g.darrays[0].data, g.darrays[1].data
    lab = nib.load(os.path.join(d, 'L.HCP-MMP1.MSMSulc.native.label.gii')).darrays[0].data
    j = json.load(open(os.path.join(d, 'junction_MSMSulc.json'))); c = np.array(j['target_scanner_ras'])
    keep = np.linalg.norm(X[F].mean(1) - c, axis=1) < 30
    Fk = F[keep]; fl = lab[Fk]
    cols = []
    for t in fl:
        vals, cnt = np.unique(t, return_counts=True); m = vals[np.argmax(cnt)]
        cols.append(COL.get(m, '#d9d9d9'))
    ax = fig.add_subplot(1, 2, k + 1, projection='3d')
    ax.add_collection3d(Poly3DCollection(X[Fk], facecolors=cols, edgecolors='none', linewidths=0))
    ax.scatter(*c, s=60, c='k', marker='x', depthshade=False)
    ax.set_xlim(c[0] - 30, c[0] + 30); ax.set_ylim(c[1] - 30, c[1] + 30); ax.set_zlim(c[2] - 30, c[2] + 30)
    ax.view_init(elev=10, azim=180); ax.set_axis_off()
    ax.set_title(f'{s} {"3T" if tag == "3T" else "SynthSR (64 mT)"}\n{j["method"]}, {j["n_junction_vertices"]} junction vertices', fontsize=10)
fig.legend(handles=[plt.Line2D([], [], marker='s', ls='', color=v, label=NAME[k]) for k, v in COL.items()]
           + [plt.Line2D([], [], marker='x', ls='', color='k', label='junction target')], loc='lower center', ncol=4)
fig.savefig(out, dpi=110, bbox_inches='tight')
print(out)
