#!/usr/bin/env python3
"""morph_bed_small: the in-solver bed (morpho_flag = 1) against the SDF-file route. Runs the case with
morph_write_sdf = 1, checks the dumped SDF is a pure height-field column structure (phi + h = y, h from
&MORPHO), then reruns with ibm_sdf_file = that dump and requires an identical final snapshot, and with the geometry
rebuilt from the bed every 3 steps (morph_refresh_every) and requires the same again."""
import argparse, glob, os, re, shutil, subprocess, sys, tempfile
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--case-dir', required=True)
ap.add_argument('--exe', required=True)
ap.add_argument('--mpirun', default='mpirun')
ap.add_argument('--np', type=int, default=1)
a = ap.parse_args()
a.exe = os.path.abspath(a.exe)


def run(d):
    for sub in ('fields', 'restart'):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    r = subprocess.run([a.mpirun, '-np', str(a.np), a.exe], cwd=d, capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-2000:], r.stderr[-2000:]); sys.exit('run failed in ' + d)
    return r.stdout


def snap(d):
    f = sorted((f for f in glob.glob(os.path.join(d, 'fields', '*.[0-9]*')) if not f.endswith(('.wmf', '.bed'))),
               key=lambda f: int(f.rsplit('.', 1)[1]))[-1]
    return open(f, 'rb').read()


tmp = tempfile.mkdtemp()
da, db, dc = [os.path.join(tmp, n) for n in 'abc']
os.makedirs(da); os.makedirs(db); os.makedirs(dc)
txt = open(os.path.join(a.case_dir, 'input_parameters')).read()
open(os.path.join(da, 'input_parameters'), 'w').write(txt)
run(da)

sdf = np.fromfile(os.path.join(da, 'morph_SDF'), dtype='>f8')
nx, ny, nz = [int(re.search(k + r'\s*=\s*(\d+)', txt).group(1)) for k in ('nx', 'ny', 'nz')]
phi = sdf.reshape((nx + 1, ny + 1, nz - 1), order='F') if sdf.size == (nx + 1) * (ny + 1) * (nz - 1) else None
if phi is None:
    sys.exit('unexpected SDF size %d for nx,ny,nz = %d,%d,%d' % (sdf.size, nx, ny, nz))
# phi = y - h(x,z): the x- and z-dependence is a pure offset, so phi - phi[:, :, :1 col] is column independent
dphi = phi[:, 3:-3, :] - phi[:, 2:-4, :]
if np.ptp(dphi, axis=(0, 2)).max() > 1e-12:
    sys.exit('FAIL: phi is not a height-field offset in y')
rows = phi[:, 5, :] - phi[0, 5, 0]
hx = float(re.search(r'morph_bump_h\s*=\s*([\d.eE+-]+)', txt).group(1))
span = -(rows.min() - rows.max())
if abs(span - hx) > 1e-2 * hx:
    sys.exit('FAIL: bed relief %g does not match morph_bump_h %g' % (span, hx))
print('bed relief %.6f (morph_bump_h %.3f)' % (span, hx))

tb = re.sub(r'^&MORPHO.*?\n/\n', '', txt, flags=re.S | re.M).replace("ibm_sdf_file = 'SDF_in'", "ibm_sdf_file = 'morph_SDF'")
open(os.path.join(db, 'input_parameters'), 'w').write(tb)
shutil.copy(os.path.join(da, 'morph_SDF'), db)
run(db)
if snap(da) != snap(db):
    sys.exit('FAIL: final snapshots differ between the in-solver bed and the SDF-file route')
open(os.path.join(dc, 'input_parameters'), 'w').write(txt.replace('morph_write_sdf = 1,', 'morph_refresh_every = 3,'))
out = run(dc)
if snap(da) != snap(dc):
    sys.exit('FAIL: rebuilding the geometry from an unchanged bed changed the solution')
print([l for l in out.splitlines() if 'MORPHO' in l])
print('PASS: identical final snapshots')
shutil.rmtree(tmp)
