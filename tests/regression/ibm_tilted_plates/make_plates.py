#!/usr/bin/env python3
"""Exactly periodic tilted-plate channel for the staircase IBM: vertical plates (spanning y) inclined in x-z
at tan(theta) = Pz/Px over the periodic box (Px = (nx-2) dx, the last cell duplicates the first), one plate per
period, normal period P = Pz cos(theta) for theta > 0 (Pz for theta = 0, plates normal to z). Writes the
analytic signed distance SDF_in (big-endian Real64, shape (nx+1, ny+1, nz-1), Fortran order, cell centres).

    make_plates.py --nx 34 --ny 17 --nz 18 --dx 0.25 --ly 2 --thick 1 SDF_in    # tan(theta) = 16/32
"""
import argparse
import numpy as np


def plate_sdf(xc, zc, px, pz, flat, thick):
    if flat:
        s, per = zc, pz
    else:
        th = np.arctan2(pz, px)
        s, per = zc * np.cos(th) - xc * np.sin(th), pz * np.cos(th)
    d = np.abs(np.mod(s + per / 2, per) - per / 2)
    return d - thick / 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--nx', type=int, required=True)
    ap.add_argument('--ny', type=int, required=True)
    ap.add_argument('--nz', type=int, required=True)
    ap.add_argument('--dx', type=float, required=True, help='dx = dz')
    ap.add_argument('--ly', type=float, required=True)
    ap.add_argument('--flat', action='store_true', help='theta = 0: plates normal to z')
    ap.add_argument('--thick', type=float, required=True)
    ap.add_argument('out')
    a = ap.parse_args()
    px, pz = (a.nx - 2) * a.dx, (a.nz - 2) * a.dx
    xc = (np.arange(a.nx + 1) - 0.5) * a.dx           # Fortran i = 1..nx+1 -> (i - 1.5) dx
    zc = (np.arange(a.nz - 1) + 0.5) * a.dx           # interior k = 2..nz -> (k - 1.5) dx
    X, Z = np.meshgrid(xc, zc, indexing='ij')
    phi2 = plate_sdf(X, Z, px, pz, a.flat, a.thick)
    phi = np.repeat(phi2[:, None, :], a.ny + 1, axis=1)
    phi.astype('>f8').flatten(order='F').tofile(a.out)
    th = 0.0 if a.flat else np.degrees(np.arctan2(pz, px))
    L = px if a.flat else np.hypot(px, pz)
    print(f'theta {th:.3f} deg, plate length per period {L:.4f}, exact wetted area {2 * L * a.ly:.4f}')


if __name__ == '__main__':
    main()
