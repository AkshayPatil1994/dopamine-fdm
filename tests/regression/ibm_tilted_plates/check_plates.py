#!/usr/bin/env python3
"""Surface-aligned staircase wall model (ibm_wm_mode = 1) on exactly periodic tilted plates (make_plates.py).
At 26.6 and 45 degrees: the true surface area summed over the wall cells equals the exact wetted area (the stair
faces overstate it by 34 % and 41 %), the column normals equal the plate normal, every wall cell finds a fluid
stencil, the applied shear reported in ibm_forces.csv equals the column sum of the dump, and 1 and 4 ranks agree."""
import argparse, os, shutil, subprocess, sys, tempfile
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--exe', required=True)
ap.add_argument('--mpirun', default='mpirun')
a = ap.parse_args()
src = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(src, '..', '..', '..', 'postProcessing'))
from dopamine_post.ibm_tau import IBMTau  # noqa: E402

INPUT = """&DOMAIN
  nx = 34, ny = 9, nz = {nz}, Lx = 8.25, Ly = 2.0, Lz = {lz}, grid_type = 1, p_row = {pr}, p_col = {pc},
/
&PHYSICS
  nu = 1.0e-4, dPdx = {gx:.15f}, dPdz = {gz:.15f}, sgs_model = 2, flat_wall_model_flag = 0,
/
&NUMERICS
  dt = 0.002, nsteps = 4, nsave = 4, nmonitor = 1, cfl_adaptive = 0,
/
&BOUNDARY_CONDITIONS
  bc_face_ylo = 2, bc_face_yhi = 2, x_bc_type = 0, y_bc_type = 1, z_bc_type = 0,
/
&INITIAL_CONDITIONS
  Utarget = 5.0, ic_type = 4, noise_percent = 5.0, nstep_init = 0, restart = 0,
/
&IO
  filein = 'none', fileout = 'pl',
/
&IBM
  ibm_input_mode = 1, ibm_method = 1, ibm_pressure = 2, ibm_wall_model_flag = 1, ibm_sdf_file = 'SDF_in',
  ibm_z0(0) = 1d-3, ibm_wm_mode = 1, ibm_wm_dm = 0.375, nsampling = 1, ibm_tau_nsampling = 1,
/
"""
tmp = tempfile.mkdtemp(prefix='tiltplates_')


def run(tag, nz, np_):
    wd = os.path.join(tmp, tag)
    os.makedirs(wd)
    pz = (nz - 2) * 0.25
    th = np.arctan2(pz, 8.0)
    open(os.path.join(wd, 'input_parameters'), 'w').write(INPUT.format(
        nz=nz, lz=(nz - 1) * 0.25, pr=2 if np_ > 1 else 0, pc=2 if np_ > 1 else 0, gx=np.cos(th), gz=np.sin(th)))
    out = subprocess.run([sys.executable, os.path.join(src, 'make_plates.py'), '--nx', '34', '--ny', '9', '--nz', str(nz),
                          '--dx', '0.25', '--ly', '2', '--thick', '1', os.path.join(wd, 'SDF_in')],
                         capture_output=True, text=True, check=True).stdout
    exact = float(out.split('exact wetted area')[1])
    r = subprocess.run([a.mpirun, '--oversubscribe', '-np', str(np_), a.exe], cwd=wd, capture_output=True, text=True,
                       timeout=900)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:])
        sys.exit(1)
    T = IBMTau(os.path.join(wd, 'ibm_tau', 'tau'))
    g = T.geom()
    _, F = T.read()
    csv = np.loadtxt(os.path.join(wd, 'ibm_forces.csv'), delimiter=',', skiprows=1)
    w = g['A_true'] > 0
    ndot = np.abs(g['n_x'] * -np.sin(th) + g['n_z'] * np.cos(th))[w]
    fw = F[-1, 0:3].sum(axis=(1, 2))
    return dict(area=g['A_true'].sum(), exact=exact, stair=(g['A_tread'] + g['A_riser']).sum(), ndot=ndot.min(),
                ok=g['ok_frac'][w].min(), fw=fw, csv=csv[-1, 8:11])


try:
    ok = True
    for tag, nz in (('t27', 18), ('t45', 34)):
        res = {np_: run(f'{tag}_np{np_}', nz, np_) for np_ in (1, 4)}
        r1, r4 = res[1], res[4]
        e_area = abs(r1['area'] / r1['exact'] - 1)
        e_csv = np.abs(r1['fw'] - r1['csv']).max() / np.abs(r1['csv']).max()
        e_np = np.abs(r1['fw'] - r4['fw']).max() / np.abs(r1['fw']).max()
        print(f'{tag}: A_true/exact - 1 = {e_area:.1e} (stairs {r1["stair"] / r1["exact"] - 1:+.0%}), min |n.n_plate| '
              f'{r1["ndot"]:.7f}, min ok_frac {r1["ok"]:.2f}, dump vs csv {e_csv:.1e}, np1 vs np4 {e_np:.1e}')
        ok = ok and e_area < 1e-5 and r1['ndot'] > 1 - 1e-6 and r1['ok'] == 1.0 and e_csv < 1e-5 and e_np < 1e-6 \
            and abs(r4['area'] / r1['area'] - 1) < 1e-6 and np.abs(r1['fw']).max() > 0
    print('ok' if ok else 'FAIL')
    sys.exit(0 if ok else 1)
finally:
    shutil.rmtree(tmp, ignore_errors=True)
