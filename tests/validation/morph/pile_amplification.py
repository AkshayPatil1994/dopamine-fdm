#!/usr/bin/env python3
"""Bed shear stress amplification around a pile on a frozen bed: |tau| (time-filtered, bed_tfx/tfz of the last .bed) divided by
the far-field value, as a map and against the angle from the upstream direction on rings r/D = 0.6 .. 1.0. Reference: Roulund et
al. (2005, J. Fluid Mech. 534), figures 26/27/36: maximum about 5-6 at 45-70 deg from upstream for delta/D = 2.
Usage: pile_amplification.py RUNDIR --xp --zp --R [--png out.png]"""
import argparse, glob, os, re
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('rundirs', nargs='+')
ap.add_argument('--xp', type=float, default=0.6); ap.add_argument('--zp', type=float, default=0.4); ap.add_argument('--R', type=float, default=0.05)
ap.add_argument('--png', default=None)
a = ap.parse_args()


def par(txt, name):
    return float(re.search(r'\b' + name + r'\s*=\s*([\d.eE+-]+)', txt).group(1))


maps = []
for d in a.rundirs:
    txt = open(os.path.join(d, 'input_parameters')).read()
    nx, nz, Lx, Lz = int(par(txt, 'nx')), int(par(txt, 'nz')), par(txt, 'Lx'), par(txt, 'Lz')
    f = sorted(glob.glob(os.path.join(d, 'fields', '*.bed')), key=lambda s: int(s.split('.')[-2]))[-1]
    b = np.fromfile(f, dtype='>f8').reshape((nx + 1, 10, nz - 1), order='F')
    dx, dz = Lx / (nx - 1), Lz / (nz - 1)
    x = (np.arange(nx + 1) - 0.5) * dx; z = (np.arange(nz - 1) + 0.5) * dz
    X, Z = np.meshgrid(x, z, indexing='ij')
    tau = np.hypot(b[:, 7, :], b[:, 8, :])
    D = 2 * a.R
    r = np.hypot(X - a.xp, Z - a.zp) / D
    far = (np.abs(Z - a.zp) / D > 2.5) | ((X - a.xp) / D < -3)
    tinf = np.median(tau[far & (b[:, 0, :] > 0)])
    amp = tau / tinf
    phi = np.degrees(np.arctan2(np.abs(Z - a.zp), -(X - a.xp)))   # 0 = upstream, 180 = downstream
    ring = (r > 0.5 + 0.6 * dx / D) & (r < 1.0)
    out = []
    for p0 in range(0, 180, 15):
        m = ring & (phi >= p0) & (phi < p0 + 15)
        out.append('%3d-%3d: mean %.2f max %.2f' % (p0, p0 + 15, amp[m].mean(), amp[m].max()))
    print('%s (%s): tau_inf %.3e (u* %.4f), D = %.1f cells, overall max on the ring %.2f at %.0f deg' %
          (os.path.basename(os.path.normpath(d)), os.path.basename(f), tinf, np.sqrt(tinf), D / dx, amp[ring].max(),
           phi[ring][np.argmax(amp[ring])]))
    print('   ' + '\n   '.join(out))
    maps.append((os.path.basename(os.path.normpath(d)), (X - a.xp) / D, (Z - a.zp) / D, amp))
if a.png:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, len(maps), figsize=(4.2 * len(maps), 3.6), constrained_layout=True, squeeze=False)
    for q, (n, XX, ZZ, amp) in zip(ax[0], maps):
        pc = q.pcolormesh(XX, ZZ, amp, vmin=0, vmax=6, cmap='viridis', shading='auto')
        q.set_xlim(-2.5, 3); q.set_ylim(-2, 2); q.set_aspect('equal'); q.set_title(n); q.set_xlabel('(x - xp)/D')
    fig.colorbar(pc, ax=ax[0, :], label='|tau| / tau_inf')
    fig.savefig(a.png, dpi=110)
