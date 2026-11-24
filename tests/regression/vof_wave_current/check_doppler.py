#!/usr/bin/env python3
"""Wave on a following uniform current in the two-fluid flume: the wave number measured from the phase of the fundamental along the gauges
matches the Doppler-shifted dispersion relation (omega - k U)^2 = g k tanh(k d) within 3 % (the no-current value is 22 % higher), the gauge
amplitudes are within 10 % of H/2 (uniform depth and current: no amplitude change along x), and the liquid-volume ledger closes."""
import argparse, math, os, shutil, subprocess, sys, tempfile
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--exe', required=True)
ap.add_argument('--mpirun', default='mpirun')
a = ap.parse_args()
src = os.path.dirname(os.path.abspath(__file__))
tmp = tempfile.mkdtemp(prefix='vofwc_')
d, g, U, T, H = 0.5, 9.81, 0.2, 1.0, 0.04
xs = np.array([2.0, 2.4, 2.8, 3.2, 3.6, 4.0])
om = 2*math.pi/T


def root(u):
    k = om**2/g
    for _ in range(100):
        s = om - k*u
        f = s*s - g*k*math.tanh(k*d)
        df = -2*u*s - g*math.tanh(k*d) - g*k*d/math.cosh(k*d)**2
        k -= f/df
    return k


try:
    os.makedirs(os.path.join(tmp, 'restart'))
    shutil.copy(os.path.join(src, 'input_parameters'), tmp)
    r = subprocess.run([a.mpirun, '--oversubscribe', '-np', '4', a.exe], cwd=tmp, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:]); sys.exit(1)
    gd = np.loadtxt(os.path.join(tmp, 'vof_gauges.dat')); t = gd[:, 0]
    m = (t >= 7.0) & (t <= 9.0)
    c = np.array([2*np.mean((gd[m, 1+i] - gd[m, 1+i].mean())*np.exp(1j*om*t[m])) for i in range(len(xs))])
    k_meas = abs(np.polyfit(xs, np.unwrap(np.angle(c)), 1)[0])
    k_th, k_0 = root(U), root(0.0)
    amp = np.abs(c)
    dg = np.loadtxt(os.path.join(tmp, 'vof_diag.dat'))
    resid = (dg[-1, 3] - dg[0, 3] - dg[-1, 21] - dg[-1, 22])/dg[0, 3]
    ok = abs(k_meas/k_th - 1) < 0.03 and np.all(abs(amp/(0.5*H) - 1) < 0.1) and abs(resid) < 1e-5
    print('k measured %.4f  Doppler %.4f  no current %.4f  amplitudes %s  ledger residual %.1e  %s'
          % (k_meas, k_th, k_0, np.round(amp, 4), resid, 'ok' if ok else 'FAIL'))
    sys.exit(0 if ok else 1)
finally:
    shutil.rmtree(tmp, ignore_errors=True)
