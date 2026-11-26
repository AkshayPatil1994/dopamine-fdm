#!/usr/bin/env python3
"""In-phase / quadrature bed shear stress over a fixed sinusoidal bed h = h0 + zeta cos(k (x - x0)) (morph_init_type = 3,
morph_morfac = 0): fits the time-filtered stress (bed_tfx of the last .bed) to tau0 [1 + k zeta (A cos k(x-x0) - B sin k(x-x0))]
after averaging over z, and prints A, B and the phase atan(B/A) with tau0. Reference: Charru, Andreotti & Claudin (2013, Annu.
Rev. Fluid Mech. 45), figure 3. Usage: sinebed_AB.py RUNDIR [RUNDIR ...]"""
import glob, os, re, sys
import numpy as np


def par(txt, name):
    return float(re.search(r'\b' + name + r'\s*=\s*([\d.eE+-]+)', txt).group(1))


for d in sys.argv[1:]:
    txt = open(os.path.join(d, 'input_parameters')).read()
    nx, nz, Lx = int(par(txt, 'nx')), int(par(txt, 'nz')), par(txt, 'Lx')
    zeta, lam, x0 = par(txt, 'morph_bump_h'), par(txt, 'morph_bump_sx'), par(txt, 'morph_bump_x0')
    f = sorted(glob.glob(os.path.join(d, 'fields', '*.bed')), key=lambda s: int(s.split('.')[-2]))[-1]
    b = np.fromfile(f, dtype='>f8').reshape((nx + 1, 10, nz - 1), order='F')
    dx = Lx / (nx - 1)
    x = (np.arange(1, nx - 1) - 0.5) * dx            # unique columns (file index 1 .. nx-2)
    tau = b[1:nx - 1, 7, 1:nz - 2].mean(axis=1)       # time-filtered streamwise stress, averaged over z
    k = 2 * np.pi / lam
    c, s = np.cos(k * (x - x0)), np.sin(k * (x - x0))
    M = np.c_[np.ones_like(x), c, -s]
    coef, *_ = np.linalg.lstsq(M, tau, rcond=None)
    tau0 = coef[0]
    A, B = coef[1] / (tau0 * k * zeta), coef[2] / (tau0 * k * zeta)
    res = np.sqrt(np.mean((tau - M @ coef) ** 2)) / abs(tau0)
    print('%-40s tau0 = %.3e  u* = %.4f  A = %.2f  B = %.2f  phase = %.1f deg  fit residual %.3f' %
          (os.path.basename(os.path.normpath(d)) + ' (' + os.path.basename(f) + ')', tau0, np.sqrt(abs(tau0)), A, B,
           np.degrees(np.arctan2(B, A)), res))
