#!/usr/bin/env python3
"""Single-run checks of the erodible-bed transport (no flow): relax = bed-load layer relaxation and bed/layer
bookkeeping, wave = kinematic wave speed of a ridge, aval = avalanching to the angle of repose with the bed volume
conserved, closed = the total sediment budget of a coupled run (bed moving, flips) stays constant. Usage: check_exner.py relax|wave|aval|closed --case-dir D --exe E [--mpirun M] [--np N]"""
import argparse, glob, os, re, shutil, subprocess, sys, tempfile
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('what', choices=['relax', 'wave', 'aval', 'closed', 'ground', 'body', 'bodyfile'])
ap.add_argument('--case-dir', required=True)
ap.add_argument('--exe', required=True)
ap.add_argument('--mpirun', default='mpirun')
ap.add_argument('--np', type=int, default=2)
ap.add_argument('--max-div', type=float, default=None, help='closed: bound on the max divergence of the monitor lines')
a = ap.parse_args()

txt = open(os.path.join(a.case_dir, 'input_parameters')).read()


def run(text):
    """Run the case with this input; returns (bed array, budget table)."""
    tmp = tempfile.mkdtemp()
    open(os.path.join(tmp, 'input_parameters'), 'w').write(text)
    for sub in ('fields', 'restart'):
        os.makedirs(os.path.join(tmp, sub))
    r = subprocess.run([a.mpirun, '-np', str(a.np), os.path.abspath(a.exe)], cwd=tmp, capture_output=True, text=True)
    if r.returncode:
        sys.exit('run failed:\n' + r.stdout[-1500:] + r.stderr[-1500:])
    f = glob.glob(os.path.join(tmp, 'fields', '*.bed'))[-1]
    nx_, nz_ = [int(re.search(k + r'\s*=\s*(\d+)', text).group(1)) for k in ('nx', 'nz')]
    out = (np.fromfile(f, dtype='>f8').reshape((nx_ + 1, 10, nz_ - 1), order='F'),
           np.loadtxt(os.path.join(tmp, 'morph_budget.dat'), ndmin=2))
    shutil.rmtree(tmp)
    return out + (r.stdout,)


def par(name, default=None):
    m = re.search(r'\b' + re.escape(name) + r'\s*=\s*([\d.eE+-]+)', txt)
    if m is None:
        if default is None:
            raise KeyError(name)
        return default
    return float(m.group(1))


nx, nz = int(par('nx')), int(par('nz'))
Lx, Lz = par('Lx'), par('Lz')
dx, dz = Lx / (nx - 1), Lz / (nz - 1)
bed, bud, log = run(txt)
# unique cells: file x index 1..nx-2 (the first and last columns are ghost and duplicate), z likewise
h, gam = [bed[1:nx - 1, c, 1:nz - 2] for c in (0, 3)]
ok = True

d, rho_s, rho_f, g_ = par('d_s'), par('rho_s', 2650.), par('rho_f', 1000.), 9.81
p_, th_c, phi_r = par('morph_porosity', 0.4), par('morph_theta_c', 0.047), par('morph_phi_r', 33.)
Rg = (rho_s / rho_f - 1) * g_ * d
ust, h0, dt, nst = par('morph_ustar_fixed', 0.), par('morph_h0'), par('dt'), int(par('nsteps'))
tau0 = ust ** 2
th = tau0 / Rg
qsat = 8 * max(th - th_c, 0) ** 1.5 * d * np.sqrt(Rg)
ub = par('morph_ub_fac', 10.) * np.sqrt(max(tau0, th_c * Rg))
Lsat = 25 * d


def report(name, val, want, tol):
    global ok
    good = abs(val - want) <= tol * abs(want) if want != 0 else abs(val) <= tol
    ok = ok and good
    print('%-34s %.8e  expected %.8e  %s' % (name, val, want, 'ok' if good else 'FAIL'))


if a.what == 'ground':
    hfl = h.min()
    dy = par("Ly") / (par("ny") - 1)
    floor_h = 0.5 * dy + 1e-3 * dy   # first cell centre + a thousandth of a cell
    print('lowest bed %.6f, floor %.6f' % (hfl, floor_h))
    ok = ok and hfl >= floor_h - 1e-9   # nothing eroded below the floor (deposit may lie on it)
    xg = (np.arange(1, nx - 1) + 0.5) * dx
    w1 = (h - hfl).mean(axis=1)
    A, x0, sig = par('morph_bump_h'), par('morph_bump_x0'), par('morph_bump_sx')
    wi = A * np.exp(-0.5 * ((xg - x0) / sig) ** 2)
    shift = (xg * w1).sum() / w1.sum() - (xg * wi).sum() / wi.sum()
    print('bump centroid shift %.4f m (must be > 0)' % shift)
    ok = ok and shift > 0
    report('closed budget (bed + layer)', bud[-1, 4] - bud[0, 4], 0, 1e-15)
    report('bed volume change (nothing created at the floor)', (bud[-1, 6] - bud[0, 6]) / bud[0, 6], 0, 1e-9)
elif a.what == 'closed':
    report('suspended + bed-load + bed, drift', bud[-1, 4] / bud[0, 4] - 1, 0, 1e-11)
    if a.max_div is not None:
        divs = [float(m.group(1)) for m in re.finditer(r'^\s*\d+\s+\S+\s+\S+\s+\S+\s+(\S+)\s+\S+\s+\S+\s+\S+\s+\S+\s+[-\d.]+\s*$', log, re.M)]
        report('max divergence of the monitor lines', max(divs), a.max_div, 1.0)
        ok = ok and max(divs) <= a.max_div
    report('bed volume change vs step 1 (nonzero)', 1.0 if abs(bud[-1, 6]/bud[0, 6] - 1) > 1e-3 else 0.0, 1.0, 0)
elif a.what == 'relax':
    rr = 1 / (1 + dt * ub / Lsat)
    gs = qsat / ub * (1 - rr ** nst)
    report('layer content Gam', gam.mean(), gs, 1e-6)
    report('layer uniformity (max-min)/Gam', (gam.max() - gam.min()) / gs, 0, 1e-9)
    report('bed height change (layer build-up is not a height change)', (h.mean() - h0) * (1 - p_), 0, 1e-12)
    report('closed budget (susp+bed+layer)', bud[-1, 4], 0, 1e-15)
elif a.what == 'aval':
    tanphi = np.tan(np.radians(phi_r))
    sx = np.abs(np.roll(h, -1, axis=0) - h).max() / dx
    sz = np.abs(np.roll(h, -1, axis=1) - h).max() / dz
    print('max face slope x %.4f z %.4f (tan phi_r %.4f)' % (sx, sz, tanphi))
    ok = ok and max(sx, sz) <= 1.02 * tanphi
    report('bed volume change', bud[-1, 6] / bud[0, 6] - 1, 0, 1e-12)
elif a.what == 'bodyfile':
    # the bodies from an SDF file (written by the solver from the analytic list, morph_write_sdf = 2) give the identical bed
    tmpA = tempfile.mkdtemp()
    ta = txt.replace('morpho_flag = 1,', 'morpho_flag = 1, morph_write_sdf = 2,', 1)
    for sub in ('fields', 'restart'):
        os.makedirs(os.path.join(tmpA, sub))
    open(os.path.join(tmpA, 'input_parameters'), 'w').write(ta)
    r = subprocess.run([a.mpirun, '-np', str(a.np), os.path.abspath(a.exe)], cwd=tmpA, capture_output=True, text=True)
    if r.returncode or not os.path.exists(os.path.join(tmpA, 'body_SDF')):
        sys.exit('run A failed:\n' + r.stdout[-1500:] + r.stderr[-1500:])
    tmpB = tempfile.mkdtemp()
    for sub in ('fields', 'restart'):
        os.makedirs(os.path.join(tmpB, sub))
    shutil.copy(os.path.join(tmpA, 'body_SDF'), os.path.join(tmpB, 'body_SDF'))
    tb = re.sub(r'morph_nbody\s*=\s*\d+,', "morph_nbody = 0, morph_body_sdf_file = 'body_SDF',", txt)
    open(os.path.join(tmpB, 'input_parameters'), 'w').write(tb)
    r = subprocess.run([a.mpirun, '-np', str(a.np), os.path.abspath(a.exe)], cwd=tmpB, capture_output=True, text=True)
    if r.returncode:
        sys.exit('run B failed:\n' + r.stdout[-1500:] + r.stderr[-1500:])
    def last_bed(d):
        f = sorted(glob.glob(os.path.join(d, 'fields', '*.bed')))[-1]
        return np.fromfile(f, dtype='>f8').reshape((nx + 1, 10, nz - 1), order='F')
    bA, bB = last_bed(tmpA), last_bed(tmpB)
    budA, budB = [np.loadtxt(os.path.join(d, 'morph_budget.dat'), ndmin=2) for d in (tmpA, tmpB)]
    shutil.rmtree(tmpA);  shutil.rmtree(tmpB)
    report('bed (all fields), SDF file vs analytic list', np.abs(bA - bB).max(), 0, 1e-14)
    report('budget, SDF file vs analytic list', np.abs(budA[:, 2:] - budB[:, 2:]).max(), 0, 1e-14)
    ok = ok and np.abs(bA[:, 0, :] - bA[:, 0, :].min()).max() > 0
elif a.what == 'body':
    # fixed cylinders in the erodible-bed domain: the bed under a body is frozen (height, stress, layer), sediment is conserved,
    # the flow stays divergence-free, and the bed away from the bodies still evolves
    bed0, _, _ = run(re.sub(r'nsave\s*=\s*\d+', 'nsave = 1', re.sub(r'nsteps\s*=\s*\d+', 'nsteps = 1', re.sub(r'morph_morfac\s*=\s*[\d.eE+-]+', 'morph_morfac = 0.0', txt))))
    xc = (np.arange(nx + 1) - 0.5) * dx      # file x index i: cell centre (i - 1/2) dx, interior z index k: (k + 1/2) dz
    zc = (np.arange(nz - 1) + 0.5) * dz
    X, Z = np.meshgrid(xc, zc, indexing='ij')
    inner = np.zeros(X.shape, bool)
    outer = np.ones(X.shape, bool)
    for n in range(1, int(par('morph_nbody')) + 1):
        bx, bz, br = par('morph_body_x(%d)' % n), par('morph_body_z(%d)' % n), par('morph_body_r(%d)' % n)
        r = np.hypot(X - bx, Z - bz)
        inner |= r < br - 1.2 * max(dx, dz)
        outer &= r > br + 1.5 * max(dx, dz)
    print('columns well inside the bodies: %d, outside: %d' % (inner.sum(), outer.sum()))
    ok = ok and inner.sum() > 0
    report('height change under the bodies', np.abs(bed[:, 0, :] - bed0[:, 0, :])[inner].max(), 0, 1e-14)
    report('bed stress under the bodies', max(np.abs(bed[:, 1, :])[inner].max(), np.abs(bed[:, 2, :])[inner].max()), 0, 1e-14)
    report('bed-load layer under the bodies', np.abs(bed[:, 3, :])[inner].max(), 0, 1e-14)
    ch = np.abs(bed[:, 0, :] - bed0[:, 0, :])[outer].max()
    print('largest height change away from the bodies %.4f' % ch)
    ok = ok and ch > 1e-3
    report('sediment budget drift', bud[-1, 4] / bud[0, 4] - 1, 0, 1e-11)
    if a.max_div is not None:
        divs = [float(m.group(1)) for m in re.finditer(r'^\s*\d+\s+\S+\s+\S+\s+\S+\s+(\S+)\s+\S+\s+\S+\s+\S+\s+\S+\s+[-\d.]+\s*$', log, re.M)]
        report('max divergence of the monitor lines', max(divs), a.max_div, 1.0)
        ok = ok and max(divs) <= a.max_div
else:
    gain, A, x0, sig = par('morph_tau_gain'), par('morph_bump_h'), par('morph_bump_x0'), par('morph_bump_sx')
    mf, T = par('morph_morfac'), nst * dt
    dqdh = 12 * (th - th_c) ** 0.5 * d / np.sqrt(Rg) * tau0 * gain
    c = mf * dqdh / (1 - p_)
    xg = (np.arange(1, nx - 1) + 0.5) * dx
    w0 = A * np.exp(-0.5 * ((xg - x0) / sig) ** 2)
    # control run without the stress feedback: the ridge stays put, so the difference is the transport of the ridge
    bed0, _, _ = run(re.sub(r'morph_tau_gain\s*=\s*[\d.eE+-]+', 'morph_tau_gain = 0.0', txt))
    dh = (bed[1:nx - 1, 0, 1:nz - 2] - bed0[1:nx - 1, 0, 1:nz - 2]).mean(axis=1)
    xc0 = (xg * w0).sum() / w0.sum()   # about the ridge centre, so the monopole of the spin-up transient drops out
    report('ridge displacement / (c T)', ((xg - xc0) * dh).sum() / w0.sum() / (c * T), 1.0, 0.05)
    report('bed volume change (flux divergence only)', (bud[-1, 6] - bud[0, 6]) / bud[0, 6], 0, 1e-9)

print('PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
