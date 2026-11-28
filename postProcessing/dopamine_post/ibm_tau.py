"""Column-integrated staircase IBM wall forces (ibm_tau_nsampling / ibm_tau_interval).

Each record is one time: Real64 t, then Real32 (nfield, nx, nz) in Fortran order, big-endian. Version 2 fields,
forces on the body per (x, z) column (kinematic, m^4/s^2):
  0-2  Fw  applied wall-model shear (column sums = (Fx, Fy, Fz)_visc of ibm_forces.csv)
  3-5  Fp  staircase pressure (column sums = (Fx, Fy, Fz)_pres of ibm_forces.csv)
  6-8  us  velocity sampled ibm_wm_dm from the true surface along its normal, wall-cell area weighted [m/s]
<base>_geom.bin (written once, Real32 (ngeo, nx, nz)): A_tread, A_riser [m^2], y_tread [m] (-1e30: no tread),
n_x, n_y, n_z (area-weighted surface normal), A_true [m^2] (true surface area of the column), d_s [m] (sampling
distance), ok_frac (area fraction sampled along the normal; the rest uses the cell centre).
Version 1 files (no 'version' in the meta) have the 6 fields Ax_tau_x/y/z, A_tread, A_riser, y_tread.

    tau = IBMTau("ibm_tau/tau")
    t, F = tau.read(slice(0, None, 10))      # F: (nt, nfield, nx, nz) float32
    g = tau.geom()                           # dict of (nx, nz) arrays (version 2)
    tw = tau.wall_traction(F)                # (nt, 3, nx, nz): (Fw + Fp) / A_true, kinematic m^2/s^2
"""
import os

import numpy as np

FIELDS_V1 = ("Ax_tau_x", "Ax_tau_y", "Ax_tau_z", "A_tread", "A_riser", "y_tread")


class IBMTau:
    def __init__(self, base):
        self.base = base
        meta = {}
        with open(base + "_meta.txt") as fh:
            for line in fh:
                if "=" in line and not line.startswith("#"):
                    k, v = line.split("=", 1)
                    meta[k.strip()] = v.strip()
        self.meta = meta
        self.version = int(meta.get("version", 1))
        self.nfield, self.nx, self.nz = int(meta["nfield"]), int(meta["nx"]), int(meta["nz"])
        self.fields = tuple(meta["fields"].split()) if "fields" in meta else FIELDS_V1
        self.dx = float(meta["dx"])
        self.dm = float(meta["dm"]) if "dm" in meta else None
        self.recbytes = 8 + 4 * self.nfield * self.nx * self.nz
        self.nt = os.path.getsize(base + ".bin") // self.recbytes

    def times(self):
        """All record times (reads only the 8-byte headers)."""
        t = np.empty(self.nt)
        with open(self.base + ".bin", "rb") as fh:
            for n in range(self.nt):
                fh.seek(n * self.recbytes)
                t[n] = np.frombuffer(fh.read(8), ">f8")[0]
        return t

    def read(self, sel=slice(None)):
        """Records selected by a slice or index array -> (t[nt], F[nt, nfield, nx, nz])."""
        idx = np.arange(self.nt)[sel]
        mm = np.memmap(self.base + ".bin", dtype=np.uint8, mode="r", shape=(self.nt, self.recbytes))
        t = np.array([np.frombuffer(mm[i, :8].tobytes(), ">f8")[0] for i in idx])
        F = np.empty((len(idx), self.nfield, self.nx, self.nz), np.float32)
        for n, i in enumerate(idx):
            F[n] = np.frombuffer(mm[i, 8:].tobytes(), ">f4").reshape((self.nfield, self.nx, self.nz), order="F")
        return t, F

    def geom(self):
        """Static per-column fields of a version-2 dump, as a dict of (nx, nz) arrays."""
        names = self.meta["geom"].split()
        g = np.fromfile(self.base + "_geom.bin", ">f4").reshape((len(names), self.nx, self.nz), order="F")
        return dict(zip(names, g))

    def planform_stress(self, F, dz=None):
        """Wall-shear force per unit planform area (kinematic); dz defaults to dx (uniform z)."""
        dz = self.dx if dz is None else dz
        return F[:, :3] / (self.dx * dz)

    def wall_traction(self, F):
        """Total force (shear + staircase pressure) per unit true surface area (version 2). Its tangential part
        is the traction the solver exerts along the real surface; the tangential part of Fp alone is the
        staircase form drag, which a smooth wall would not have."""
        A = self.geom()["A_true"]
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(A > 0, (F[:, 0:3] + F[:, 3:6]) / A, np.nan)

    def tangential(self, vec):
        """Project (nt, 3, nx, nz) vectors onto the column's tangent plane (version 2)."""
        g = self.geom()
        n = np.stack([g["n_x"], g["n_y"], g["n_z"]])
        return vec - (vec * n).sum(axis=1, keepdims=True) * n
