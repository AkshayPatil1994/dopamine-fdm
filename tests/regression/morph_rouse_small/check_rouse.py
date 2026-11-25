#!/usr/bin/env python3
"""morph_rouse_small: quiescent column over an erodible bed with a prescribed friction velocity. At the end the
bed-cell concentration must equal the Garcia and Parker (1991) entrainment E_s(u*) (pickup = settling), the profile
above must decay as exp(-ws y/kappa), and suspended + bed mass must be conserved to round-off."""
import argparse, glob, os, re, shutil, struct, subprocess, sys, tempfile
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--case-dir', required=True)
ap.add_argument('--exe', required=True)
ap.add_argument('--mpirun', default='mpirun')
ap.add_argument('--np', type=int, default=2)
a = ap.parse_args()

tmp = tempfile.mkdtemp()
txt = open(os.path.join(a.case_dir, 'input_parameters')).read()
open(os.path.join(tmp, 'input_parameters'), 'w').write(txt)
for sub in ('fields', 'restart'):
    os.makedirs(os.path.join(tmp, sub))
r = subprocess.run([a.mpirun, '-np', str(a.np), os.path.abspath(a.exe)], cwd=tmp, capture_output=True, text=True)
if r.returncode:
    sys.exit('run failed:\n' + r.stdout[-1500:] + r.stderr[-1500:])


def par(name):
    return float(re.search(name + r'\s*=\s*([\d.eE+-]+)', txt).group(1))


ws = float(re.search(r'ws \(Soulsby 1997\) =\s*([\d.eE+-]+)', r.stdout).group(1))
nu, Sc, d, ust, h0 = par('nu'), par('Sc'), par('d_s'), par('morph_ustar_fixed'), par('morph_h0')
Rp = np.sqrt(1.65 * 9.81 * d) * d / nu
Zu = ust / ws * Rp ** 0.6 if Rp > 3.5 else 0.586 * ust / ws * Rp ** 1.23
Es = 1.3e-7 * Zu ** 5 / (1 + 1.3e-7 * Zu ** 5 / 0.3)

f = [g for g in glob.glob(os.path.join(tmp, 'fields', '*.[0-9]*')) if g.rsplit('.', 1)[1].isdigit()][-1]
b = open(f, 'rb').read(); p = 0; mesh = []
for _ in range(6):
    n, = struct.unpack_from('>i', b, p); mesh.append(np.frombuffer(b, '>f8', n, p + 4)); p += 4 + 8 * n
blocks = []
while p < len(b):
    nx, ny, nz = struct.unpack_from('>iii', b, p); p += 12
    blocks.append(np.frombuffer(b, '>f8', nx * ny * nz, p).reshape((nx, ny, nz), order='F')); p += 8 * nx * ny * nz
C = blocks[4][5, :, 5]
y = mesh[4]                                   # cell centres, y[0] is the ghost row
j0 = int(np.argmax(C > 0))                    # first fluid cell: the solid cells hold exactly zero
Cb = C[j0]
dy = y[j0 + 1] - y[j0]
ratio = C[j0 + 1:j0 + 11] / C[j0:j0 + 10]
want = np.exp(-ws * dy / (nu / Sc))
bud = np.loadtxt(os.path.join(tmp, 'morph_budget.dat'))
M = bud[-1, 2]
print('C_b = %.6f  E_s = %.6f  (bed cell centre %.4f > h0 %.3f)' % (Cb, Es, y[j0], h0))
print('cell ratio %.4f..%.4f, exp(-ws dy/kappa) = %.4f' % (ratio.min(), ratio.max(), want))
print('budget total %.3e of suspended %.3e' % (bud[-1, 4], M))
ok = abs(Cb / Es - 1) < 0.01 and np.abs(ratio / want - 1).max() < 0.03 and abs(bud[-1, 4]) < 1e-12 * max(M, 1e-30) * 1e3
shutil.rmtree(tmp)
print('PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
