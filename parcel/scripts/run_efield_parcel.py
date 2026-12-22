"""Parcel-guided study, E-field step (same as targeting/scripts/run_efield.py; only the target list and output differ).
Target = junction of HCP-MMP1.0 parcels 46 / 9-46d / a9-46v. Original description follows.

Steps 6-7 of the DLPFC targeting study (run with SimNIBS 4.5: simnibs_python run_efield.py [subjects...]).

For every subject, on the 3T charm head mesh (ground-truth anatomy):
  * coil = MagStim D70 (Drakaki et al. 2022 model shipped with SimNIBS), dI/dt = 1e6 A/s (SimNIBS default),
    default SimNIBS conductivities, coil-scalp distance 4 mm (SimNIBS default)
  * for each target, two coil placements:
      3T : coil centered on the scalp node nearest the 3T-derived target, handle pointing toward the 3T-derived 45-deg posterior-lateral reference (see coil_mat)
      LF : the same, using the low-field (SynthSR) target and reference moved into 3T space
  * outcome: volume-weighted mean |E| over gray-matter tetrahedra whose centroid lies within 5 mm of the TRUE target
    (3T target snapped to the nearest gray-matter element), for both placements.
Solving uses SimNIBS' OnlineFEM (one stiffness-matrix factorization per subject, then one solve per coil position);
fields are evaluated element-wise (nearest_neighbor=True), as in a standard SimNIBS output mesh.
Results are appended per subject to the output CSV; finished subjects are skipped on re-runs.
"""
import os, sys, csv, time
import numpy as np
import simnibs
from simnibs import mesh_io
from simnibs.simulation.onlinefem import OnlineFEM, FemTargetPointCloud

ROOT = os.environ.get('DS006557_ROOT', os.path.join(os.path.expanduser('~'), 'data', 'ds006557_3T'))   # study folder
T = os.path.join(ROOT, 'targeting')
ONLY = sys.argv[1:]
COIL = os.path.join(os.path.dirname(simnibs.__file__), 'resources', 'coil_models',
                    'Drakaki_BrainStim_2022', 'MagStim_D70.ccd')
DIDT, DIST, RADIUS, GM = 1e6, 4.0, 5.0, 2

PR = os.path.join(ROOT, 'parcel', 'results')
targets = list(csv.DictReader(open(os.path.join(PR, 'junction_targets_MSMSulc.csv'))))
out_fn = os.path.join(PR, 'efield_junction_MSMSulc.csv')
done = set()
if os.path.exists(out_fn):
    done = {r['subject'] for r in csv.DictReader(open(out_fn))}
hdr = ['subject', 'target', 'error_mm', 'true_gm_x', 'true_gm_y', 'true_gm_z', 'snap_dist_mm', 'roi_n_elements',
       'roi_volume_mm3', 'coil3t_x', 'coil3t_y', 'coil3t_z', 'coillf_x', 'coillf_y', 'coillf_z',
       'coil_centre_shift_mm', 'coil_angle_diff_deg', 'E_3T_mean', 'E_LF_mean', 'E_diff', 'E_diff_pct',
       'E_3T_max', 'E_LF_max']
new = not os.path.exists(out_fn)
fout = open(out_fn, 'a', newline=''); w = csv.writer(fout)
if new: w.writerow(hdr)

def col(r, p): return np.array([float(r[p + '_x']), float(r[p + '_y']), float(r[p + '_z'])])


def coil_mat(msh, t, h, surf):
    """matsimnibs for a coil centered over target t with its HANDLE pointing along the projection of (h - t) onto the
    scalp tangent plane, h being the 45-deg posterior-lateral reference point. calc_matsimnibs supplies the coil center
    and the scalp normal (z); the y-axis is then set explicitly. In SimNIBS the coil y-axis points AWAY from the handle
    (the MagStim D70 casing of Drakaki et al. 2022 has its handle on the -y side), so y = -(h - t), projected."""
    m = msh.calc_matsimnibs(t, h, DIST, msh_surf=surf)
    z = m[:3, 2]
    v = h - t
    v = v - v.dot(z) * z
    y = -v / np.linalg.norm(v)
    m[:3, 1] = y
    m[:3, 0] = np.cross(y, z)
    return m


subjects = sorted({r['subject'] for r in targets})
for s in subjects:
    if s in done or (ONLY and s not in ONLY):
        continue
    t0 = time.time()
    rows = [r for r in targets if r['subject'] == s]
    msh = mesh_io.read_msh(os.path.join(ROOT, 'charm', f'm2m_{s}', f'{s}.msh'))
    tet = msh.crop_mesh(elm_type=4)                      # same nodes/elements order OnlineFEM uses internally
    bar = tet.elements_baricenters().value
    vol = tet.elements_volumes_and_areas().value
    gm = np.where(tet.elm.tag1 == GM)[0]
    surf = msh.crop_mesh(elm_type=2)

    pts, spans, info, mats = [], [], [], []
    for r in rows:
        t3 = col(r, 't3')
        snap_i = gm[np.argmin(np.linalg.norm(bar[gm] - t3, axis=1))]
        snap = bar[snap_i]
        roi = gm[np.linalg.norm(bar[gm] - snap, axis=1) <= RADIUS]
        spans.append((len(pts), len(pts) + len(roi))); pts.extend(bar[roi]);
        info.append((snap, float(np.linalg.norm(snap - t3)), roi))
        m3 = coil_mat(msh, t3, col(r, 'handle3t'), surf)
        ml = coil_mat(msh, col(r, 'lf'), col(r, 'handlelf'), surf)
        mats += [m3, ml]
    pts = np.array(pts)
    cloud = FemTargetPointCloud(msh, center=pts, nearest_neighbor=True)
    fem = OnlineFEM(msh, 'TMS', roi=[cloud], fn_coil=COIL, dataType=[0], useElements=True)
    e = fem.update_field(matsimnibs=np.stack(mats, axis=2), didt=DIDT)
    for k, r in enumerate(rows):
        a, b = spans[k]; snap, sd, roi = info[k]; wts = vol[roi]
        e3 = np.asarray(e[2 * k][0]).ravel()[a:b]; el = np.asarray(e[2 * k + 1][0]).ravel()[a:b]
        m3, ml = mats[2 * k], mats[2 * k + 1]
        E3, EL = float(np.sum(e3 * wts) / wts.sum()), float(np.sum(el * wts) / wts.sum())
        ang = np.degrees(np.arccos(np.clip(np.dot(m3[:3, 1], ml[:3, 1]), -1, 1)))
        w.writerow([s, r['target'], r['error_mm'], *snap.round(3), round(sd, 3), len(roi), round(float(wts.sum()), 2),
                    *m3[:3, 3].round(3), *ml[:3, 3].round(3), round(float(np.linalg.norm(m3[:3, 3] - ml[:3, 3])), 3),
                    round(float(ang), 2), round(E3, 5), round(EL, 5), round(EL - E3, 5),
                    round(100 * (EL - E3) / E3, 3), round(float(e3.max()), 5), round(float(el.max()), 5)])
    fout.flush()
    print(f'{s}: {len(rows)} targets x 2 placements in {time.time() - t0:.0f} s', flush=True)
fout.close()
print('ALL DONE', flush=True)
