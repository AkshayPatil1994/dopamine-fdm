"""Column-integrated staircase IBM wall-model stress (ibm_tau_nsampling / ibm_tau_interval).

Each record is one time: Real64 t, then Real32 (nfield, nx, nz) in Fortran order, big-endian, with fields
  0-2  sum over the column's closed faces of area * tau_i  (kinematic, m^4/s^2)
  3    closed y-face (tread) area  [m^2]
  4    closed x/z-face (riser) area [m^2]
  5    y of the highest tread with fluid above it (-1e30 where the column has none) [m]
The stress is evaluated exactly as for ibm_forces.csv (cell-centred velocity at half a cell from the closed
face, the code's log law), so the column sums add up to (Fx, Fy, Fz)_visc there.

    tau = IBMTau("ibm_tau/tau")
    t, F = tau.read(slice(0, None, 10))      # F: (nt, 6, nx, nz) float32
    tx_planform = tau.planform_stress(F)     # (nt, 3, nx, nz): sum(A tau)/(dx dz), kinematic m^2/s^2
"""
import os

import numpy as np

FIELDS = ("Ax_tau_x", "Ax_tau_y", "Ax_tau_z", "A_tread", "A_riser", "y_tread")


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
        self.nfield, self.nx, self.nz = int(meta["nfield"]), int(meta["nx"]), int(meta["nz"])
        self.dx = float(meta["dx"])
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

    def planform_stress(self, F, dz=None):
        """Wall-shear force per unit planform area (kinematic); dz defaults to dx (uniform z)."""
        dz = self.dx if dz is None else dz
        return F[:, :3] / (self.dx * dz)
