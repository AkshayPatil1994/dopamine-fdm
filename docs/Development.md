# Development

For maintainers and contributors: repository layout, the CPU/GPU consistency guarantees and debugging tools, and how to contribute. Contents: [Code structure](#code-structure) · [Decomposition consistency](#decomposition-consistency-cpu--multi-cpu--gpu--multi-gpu) · [Contributing](#contributing)

## Code structure

Repository layout and the role of each Fortran module.

```
fdm-dopamine/
├── CMakeLists.txt           # CMake build definition
├── cmake/
│   └── FindFFTW.cmake       # FFTW3 finder module
├── src/                     # Fortran 90 source files
│   ├── mpi.f90              # MPI setup and domain decomposition
│   ├── profiler.f90         # Per-stage MPI_Wtime() profiler (printed at shutdown; incl. the two-fluid stages)
│   ├── restart_output.f90   # Restart of time-series outputs: truncate probe files, drop rows written after the restart snapshot
│   ├── global.f90           # Shared global variables
│   ├── decomp.f90           # 2decomp&fft pencil-decomposition bookkeeping (main + Poisson pencil grids)
│   ├── interpolation.f90    # Velocity interpolation utilities
│   ├── sem.f90              # Synthetic Eddy Method inflow (ESEM/SEM, recycling)
│   ├── sgs_model.f90        # SGS closures: AMD (default) and Vreman, AMD scalar diffusivity, shared ghost fill
│   ├── equations.f90        # RHS convection + diffusion
│   ├── boundary_conditions.f90
│   ├── ibm.f90              # Ghost-cell IBM module (extended halo for image-point stencils)
│   ├── halo_pad.f90         # Host-side padded copies (extra x/z planes) of decomposed fields, used by the IBM and particles
│   ├── particles.f90        # Lagrangian point particles (tracers, inertial, IBM collisions, reinjection)
│   ├── debug_trace.f90      # DOPAMINE_TRACE_DIR stage tracing for layout-consistency debugging
│   ├── genGridandIC.f90     # Grid generation and initial conditions
│   ├── input_output.f90     # Namelist reader and field I/O
│   ├── initialization.f90
│   ├── adv_hybrid.f90       # advection_scheme=2: conservative higher-order dissipative flux added to the skew-symmetric central scheme (CPU and GPU)
│   ├── scalar_transport.f90 # Suspended sediment: van Leer MUSCL advection, settling
│   ├── thermal_transport.f90 # Passive thermal scalar transport
│   ├── wallmodel.f90        # Flat-wall and IBM EQWM
│   ├── ibm_stress.f90       # Wall-model stress on the staircase faces of an immersed body (ibm_method=1)
│   ├── poisson_gpu.f90      # [ENABLE_GPU only] cuFFT + cuSPARSE GPU Poisson solve
│   ├── projection.f90       # Pressure projection (FFTW + 2decomp&fft pencil transposes, or GPU when ENABLE_GPU=ON)
│   ├── time_integration.f90 # RK3 time stepping
│   ├── monitor.f90          # Runtime statistics
│   ├── morpho_bed.f90       # Erodible bed (morpho_flag): bed height, pickup, exchange bookkeeping, .bed sidecar, budget
│   ├── morpho_exner.f90     # Bed update: bed-load layer, Exner height with MORFAC, floor, avalanche, cell flips
│   ├── morpho_geometry.f90  # Rebuild of the bed-derived staircase IBM data when cells change phase
│   ├── reynolds_stress_budget.f90  # Pope §7.4 budget (all 6 components)
│   ├── probe_output.f90     # Line/slice probe output
│   ├── uav_actuator.f90     # UAV actuator-disk rotor forcing (moving marker ring)
│   ├── waves.f90            # Target waves of the numerical wave flume: Airy, Rienecker-Fenton stream function, JONSWAP (inlet + relaxation zones)
│   ├── vof_plic.f90         # PLIC geometry: plane constants, volume below a plane in a box (no solver dependencies)
│   ├── vof_normals.f90      # Interface normals (Youngs, centred-column height function)
│   ├── vof_advect.f90       # Split-sweep Weymouth-Yue advection of C with exact PLIC fluxes (or THINC); serial kernels, unit-tested
│   ├── vof_state.f90        # C on the decomposed grid: halos, initial shapes, prescribed test fields, diagnostics (vof_diag.dat)
│   ├── vof_pressure.f90     # Variable-density pressure operator, geometric face density, PCG with the fast Poisson solver as preconditioner
│   ├── vof_mg.f90           # Mask-aware geometric multigrid preconditioner of the masked PCG (pcg_precond=1)
│   ├── vof_ibm.f90          # Hydrodynamic loads on immersed bodies in the two-fluid solver (ibm_forces.csv)
│   ├── vof_curv.f90         # Height-function curvature for surface tension
│   ├── mom_recon.f90        # Momentum face-value kernels (central, Koren, QUICK, WENO3-Z/WENO5-Z), pure functions
│   ├── vof_twofluid.f90     # Two-fluid time step: consistent momentum transport, forces (viscous, gravity, surface tension), projections
│   ├── gpu_device.f90       # [ENABLE_GPU only] rank-to-GPU binding for multi-GPU runs
│   ├── dopamine_esem_main.f90  # Standalone ESEM inflow precursor generator (dopamine-ESEM executable)
│   ├── finalization.f90
│   └── main.f90             # Entry point
├── tests/
│   ├── regression/          # Small deterministic cases: np / layout parity, restart, VOF cases (vof_check.py)
│   └── vof/                 # Standalone VOF unit tests: PLIC geometry, prescribed-velocity advection, momentum kernels
├── postProcessing/
│   ├── pyproject.toml       # dopamine-fdm-post: pip install -e postProcessing/
│   ├── dopamine_post/       # Post-processing library (see Tools page) + `dopamine-post` CLI
│   ├── examples/            # Short demonstration scripts, one per dopamine_post module
│   └── animations/          # Showcase GIF scripts (see Tools page)
├── preProcessing/
│   └── GenSDF/              # Signed-distance field generator for IBM
├── docs/                    # Documentation (this folder) and README animations
├── input_parameters         # Runtime namelist, no comments (edit before running)
├── input_parameters_with_comments  # Same file, annotated, with all optional groups
└── .gitignore
```

## Decomposition consistency (CPU / multi-CPU / GPU / multi-GPU)

Goal: the same case gives the same answer (to roundoff) at every rank count and layout, on CPU and GPU, for every feature
combination (LES, IBM, Boussinesq, scalars, UAV, inflow/outflow, point particles). This is enforced by the regression suite:
each case is compared at np=1 vs 2, 2x2 and 4x1 (particles also 3), restart vs uninterrupted, and CPU vs GPU.

### Tools

| Tool | Use |
|---|---|
| `DOPAMINE_TRACE_DIR=<dir>` (+ `DOPAMINE_TRACE_STEPS`, `DOPAMINE_TRACE_START`) | `src/debug_trace.f90`: dump U,V,W,P,nu_t,T,C (and the scalar RHS) at named points of each RK stage, assembled by global index; `seam.log` lists every ghost cell that disagrees with the owning rank. Also writes the IBM ghost lists and local `phi`. Off unless the variable is set. |
| `tests/regression/trace_case.sh <case> <exe> [layout_a] [layout_b] [steps] [tol]` | Run a case at two layouts (`2`, `2x2`, ...) and report the first trace point / field / cell that differs. |
| `tests/regression/trace_restart.sh <case> <exe> [layout]` | Same for hot-start restart vs an uninterrupted run. |
| `tests/regression/restart_outputs_check.py --case-dir <case> --exe <exe> [--np N]` | Stop-after-snapshot and plain restart of a VOF case: line/slice probes, `vof_diag.dat`, `vof_gauges.dat` and `ibm_forces.csv` must equal an uninterrupted run (no duplicated or lost records, one header). |
| `tests/regression/compare_particles.py` | Final particle state by ID between two runs (layouts or CPU/GPU). |
| `tests/regression/restart_check.py [--particles]` | Hot-start restart vs an uninterrupted run, field by field; `--particles` also compares the particle state by ID. |
| `tests/regression/ibm_ghost_counts.py`, `ibm_ghost_diff.py` | IBM ghost-cell bookkeeping between layouts (counts / cell by cell). |

`trace_compare.py` gates on the *interior* of the global array and scales by the field spread (with a floor of 1e-8 of the
field magnitude). `compare_monitor.py --field-tol` scales by the field maximum, which hides differences in a
fluctuation on a large offset (Boussinesq `T` around `T_ref`).

### Notes

- Multi-GPU needs `ibm_E` interior cells per rank in x and z (checked at setup, with a message).
- CPU-vs-GPU comparisons use a gfortran CPU build and an nvfortran GPU build; results agree to roundoff. The two-fluid VOF cases are the exception: the GPU preconditions the pressure PCG with the multigrid V-cycle and the CPU with the W-cycle (`mg_cycle=-1`), so both reach the same PCG tolerance by different iterates and agree to about 1e-8 (the parity tests use 1e-7).
- NVHPC compiler messages (`-Minfo=accel`) containing `Conditional loop will be executed in scalar mode` or `Accelerator serial kernel generated` mark kernels that run on one GPU thread (a multi-array `a = b` in one `kernels` region did this); use `dev_copy` (`vof_pressure.f90`) or an explicit `parallel loop`. `NV_ACC_TIME=1` prints the per-kernel device time and launch counts, `NVCOMPILER_ACC_NOTIFY=2` every host-device transfer.
- `Cscal` and `Tscal` live on the device (their boundary conditions do not copy them to the host at one rank): a host reader must `!$acc update host(...)` first, as `output_data`, `write_probes`, `advance_particles` (Boussinesq coupling) and `accumulate_rsb` do. A stale host copy shows up only in what those readers write, and the monitor never copies the scalars; give a parity case an `nsave` that is not a multiple of `nmonitor` (`vof_scalar_flume`, `vof_scalar_ibm`).
- Verification status (RTX 3060 and a CPU build): the CPU suite passes completely (218 tests). The GPU suite passes except `vof_ibm_slosh_np1_vs_np4_2x2` (the two-fluid solver with an immersed body at 4 ranks on one GPU:
  the volume drift is 4.6e-9 against a limit of 1e-12; a known multi-rank GPU VOF limit). Configure the GPU build with `-DCPU_REFERENCE_EXE=<CPU build>/dopamine`
  (and `-DCPU_REFERENCE_MPIRUN=<its mpirun>`) to add the CPU-vs-GPU comparisons; without it the GPU suite only compares GPU layouts and restarts. Rank counts above one on a single GPU oversubscribe the device: they test the MPI logic but not real
  multi-GPU transfers (not verified here), and 4-rank two-fluid cases take tens of minutes.
- The AMD closure (`sgs_model = 2`) has parity cases `chan_les_amd_small`, `bouss_amd_small`, `ibm_amd_small`, `vof_les_flume_amd_small` and `vof_scalar_flume_amd`; the wall-model filter state is restored from the `<snapshot>.wmf` sidecar, so the
  restart tests run with the filter on. The AMD buoyancy production term (`amd_buoyancy`) runs on the GPU with a device reduction for the horizontal mean temperature.
- In a GPU build every test carries the label `gpu` and the resource lock `gpu`, so `ctest -j` never overlaps two GPU tests; the CPU tests of a CPU build may run in parallel (mind the rank count of each).

## Contributing

License: AGPL-3.0-or-later, see [LICENSE](../LICENSE). Citation information is in the [README](../README.md#citing-this-solver) and [`CITATION.cff`](../CITATION.cff); the methods implemented are listed in [References](References.md).

- Report mistakes in the docs, bugs and pull requests as GitHub issues or PRs; there is no separate CONTRIBUTING template.
