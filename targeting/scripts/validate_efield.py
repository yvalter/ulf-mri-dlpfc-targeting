"""Cross-check OnlineFEM against a standard SimNIBS TMS simulation for one coil position
(sub-HYPE00, target 1, 3T placement). Run with simnibs_python. Writes into targeting/validation."""
import os, csv, glob
import numpy as np
import simnibs
from simnibs import mesh_io, sim_struct, run_simnibs
from simnibs.simulation.onlinefem import OnlineFEM, FemTargetPointCloud

ROOT = os.environ.get('DS006557_ROOT', os.path.join(os.path.expanduser('~'), 'data', 'ds006557_3T')); T = os.path.join(ROOT, 'targeting')
S, K = 'sub-HYPE00', '1'
COIL = os.path.join(os.path.dirname(simnibs.__file__), 'resources', 'coil_models', 'Drakaki_BrainStim_2022', 'MagStim_D70.ccd')
r = [x for x in csv.DictReader(open(os.path.join(T, 'results', 'targets_and_errors_rigid-robust.csv')))
     if x['subject'] == S and x['target'] == K][0]
t3 = np.array([float(r['t3_' + a]) for a in 'xyz']); q3 = np.array([float(r['handle3t_' + a]) for a in 'xyz'])
m2m = os.path.join(ROOT, 'charm', f'm2m_{S}')
msh = mesh_io.read_msh(os.path.join(m2m, f'{S}.msh'))
# handle along the projection of (q3 - t3) onto the scalp tangent plane, as in run_efield.coil_mat;
# the SimNIBS coil y-axis points away from the handle, so y = -(q3 - t3), projected
mat = msh.calc_matsimnibs(t3, q3, 4.0)
z = mat[:3, 2]; v = q3 - t3; v = v - v.dot(z) * z; y = -v / np.linalg.norm(v)
mat[:3, 1] = y; mat[:3, 0] = np.cross(y, z)

def roi_of(mesh):
    tet = mesh.crop_mesh(elm_type=4); bar = tet.elements_baricenters().value; vol = tet.elements_volumes_and_areas().value
    gm = np.where(tet.elm.tag1 == 2)[0]; snap = bar[gm[np.argmin(np.linalg.norm(bar[gm] - t3, axis=1))]]
    roi = gm[np.linalg.norm(bar[gm] - snap, axis=1) <= 5.0]
    return tet, bar, vol, roi

tet, bar, vol, roi = roi_of(msh)
fem = OnlineFEM(msh, 'TMS', roi=[FemTargetPointCloud(msh, center=bar[roi], nearest_neighbor=True)], fn_coil=COIL, dataType=[0])
e_online = np.asarray(fem.update_field(matsimnibs=mat, didt=1e6)[0][0]).ravel()

out = os.path.join(T, 'validation')
s = sim_struct.SESSION(); s.subpath = m2m; s.pathfem = out; s.fields = 'e'; s.open_in_gmsh = False; s.map_to_surf = False
tms = s.add_tmslist(); tms.fnamecoil = COIL; pos = tms.add_position(); pos.matsimnibs = mat; pos.didt = 1e6
run_simnibs(s)
res = mesh_io.read_msh(glob.glob(os.path.join(out, '*TMS*.msh'))[0])
rt = res.crop_mesh(elm_type=4)
assert np.allclose(rt.elements_baricenters().value, bar), 'element order differs'
e_std = rt.field['magnE'].value[roi]
w = vol[roi]
print('ROI elements', len(roi))
print('OnlineFEM mean |E| %.5f  max %.5f' % ((e_online * w).sum() / w.sum(), e_online.max()))
print('standard  mean |E| %.5f  max %.5f' % ((e_std * w).sum() / w.sum(), e_std.max()))
print('max abs elementwise diff %.6f V/m, relative %.4f %%' % (np.abs(e_online - e_std).max(), 100 * np.abs(e_online - e_std).max() / e_std.max()))
