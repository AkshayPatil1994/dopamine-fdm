#!/usr/bin/env python3
"""Solitary wave inlet (wave_type = 5, H/d = 0.3): at the gauges x = 1..9 the crest height stays within 5 % of H, the crest arrives
at the third-order celerity (within 2 %), the trailing tail behind the crest stays below 5 % of H, and the liquid ledger closes.
--keep DIR keeps the run (vof_gauges.dat, vof_diag.dat) for plotting."""
import argparse, os, shutil, subprocess, sys, tempfile
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--exe', required=True)
ap.add_argument('--mpirun', default='mpirun')
ap.add_argument('--np', type=int, default=1)
ap.add_argument('--keep', default='')
a = ap.parse_args()
src = os.path.dirname(os.path.abspath(__file__))
tmp = a.keep or tempfile.mkdtemp(prefix='vofsol_')
H, d, g = 0.12, 0.4, 9.81
eps = H/d
al = np.sqrt(0.75*eps)*(1 - 5/8*eps + 71/128*eps**2)
c = np.sqrt(g*d*(1 + eps - eps**2/20 - 3/70*eps**3))
t0 = np.arctanh(np.sqrt(1 - 1e-3))*d/al/c          # crest at x = 0
try:
    os.makedirs(os.path.join(tmp, 'restart'), exist_ok=True)
    shutil.copy(os.path.join(src, 'input_parameters'), tmp)
    r = subprocess.run([a.mpirun, '--oversubscribe', '-np', str(a.np), a.exe], cwd=tmp, capture_output=True, text=True, timeout=3600)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:]); sys.exit(1)
    d_ = np.loadtxt(os.path.join(tmp, 'vof_diag.dat'))
    resid = (d_[-1, 3] - d_[0, 3] - d_[-1, 21] - d_[-1, 22])/d_[0, 3]
    gz = np.loadtxt(os.path.join(tmp, 'vof_gauges.dat'))
    t = gz[:, 0]
    ok = d_[-1, 1] > 6.49 and abs(resid) < 1e-5
    print('t_end %.2f  ledger residual %.2e  (c = %.4f m/s, crest at x=0 at t=%.3f s)' % (d_[-1, 1], resid, c, t0))
    tpk = []
    for col, x in enumerate((1.0, 3.0, 5.0, 7.0, 9.0), start=1):
        e = gz[:, col] - gz[0, col]
        i = np.argmax(e)
        # parabolic peak through the three samples around the maximum
        y0, y1, y2 = e[i-1:i+2]; dt_ = t[i+1] - t[i]
        s = 0.5*(y0 - y2)/(y0 - 2*y1 + y2)
        tp, hp = t[i] + s*dt_, y1 - 0.25*(y0 - y2)*s
        tpk.append(tp)
        tail = np.abs(e[t > tp + 4.5*d/al/c]).max() if (t > tp + 4.5*d/al/c).any() else 0.0
        good = abs(hp/H - 1) < 0.05 and abs(tp - (t0 + x/c)) < 0.02*x/c + 0.05 and tail < 0.05*H
        ok = ok and good
        print('gauge x=%.0f: crest %.4f (H %.3f, %+5.1f %%), at t=%.3f (theory %.3f), tail %.4f  %s'
              % (x, hp, H, 100*(hp/H - 1), tp, t0 + x/c, tail, 'ok' if good else 'FAIL'))
    cm = np.polyfit(tpk, [1, 3, 5, 7, 9], 1)[0]
    good = abs(cm/c - 1) < 0.02
    ok = ok and good
    print('measured celerity %.4f m/s vs %.4f (%+.2f %%)  %s' % (cm, c, 100*(cm/c - 1), 'ok' if good else 'FAIL'))
    sys.exit(0 if ok else 1)
finally:
    if not a.keep:
        shutil.rmtree(tmp, ignore_errors=True)
