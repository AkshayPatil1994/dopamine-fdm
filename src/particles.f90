!> Lagrangian point-particle tracking. A rank owns a particle whose (x,z) lies in its cell-centre interior
!  range, extended to +-infinity at the true global x/z edges (owns_particle); y is never decomposed.
!  Particles advance once per RK3 step against the frozen post-step U/V/W (caller: time_integration.f90) with
!  a self-contained RK3 for the tracer ODE dx/dt = u(x). Migration is a two-pass (x then z) exchange over
!  decomp.f90's halo-neighbour/periodic-partner topology.
Module particles

  Use iso_fortran_env, Only : error_unit, Int32, Int64
  Use global
  Use mpi
  Use decomp, Only : x_halo_neighbors, z_halo_neighbors, x_periodic_partner, z_periodic_partner
  Use halo_pad, Only : pad_axis, pad_field
  Use synthetic_eddy_method, Only : random_seed_from

  Implicit None

  ! Structure-of-Arrays particle storage (per-rank; capacity grows by doubling). Particle IDs are Int32: seed
  ! particles get 0..n_particles_init-1 (identical candidate list generated on every rank, see
  ! seed_particles_fresh, so IDs are globally unique without communication); inflow-reinjected particles get
  ! myid*10_000_000 + a per-rank running counter, unique as long as n_particles_init and per-rank reinjection
  ! counts both stay under 10 million.
  Integer(Int32) :: n_particles_local = 0
  Integer(Int32) :: particle_capacity = 0
  Integer(Int32), Allocatable :: p_id(:)
  Real   (Int64), Allocatable :: p_x(:), p_y(:), p_z(:)
  Real   (Int64), Allocatable :: p_u(:), p_v(:), p_w(:)
  ! Per-step acceleration: inertial mode stores the exact total (drag+gravity+added-mass) acceleration of its
  ! exponential integrator; tracer mode stores (k3-k1)/dt from the RK3 stage velocity samples (2nd order in
  ! dt). The persistent SGS fluctuation (p_sgs_u/v/w) is added identically to all 3 stages, so it cancels in
  ! that difference.
  Real   (Int64), Allocatable :: p_ax(:), p_ay(:), p_az(:)
  Real   (Int64), Allocatable :: p_age(:)
  ! SGS velocity fluctuation of each particle (sgs_particle_model==1 only), evolved by advance_sgs_velocity
  ! and added to the resolved fluid velocity
  Real   (Int64), Allocatable :: p_sgs_u(:), p_sgs_v(:), p_sgs_w(:)

  ! Resolved per-direction BC codes (0=periodic,1=exit,2=reflect,3=absorb) and this rank's
  ! position in the periodic topology, both set once in setup_particles
  Integer(Int32) :: bcx_resolved, bcy_resolved, bcz_resolved
  Logical        :: is_first_x_m, is_last_x_m, is_first_z_m, is_last_z_m
  Integer(Int32) :: partner_x_m, partner_z_m

  ! Per-rank event counters since the last report_particle_counts call
  Integer(Int64) :: n_exited_local = 0, n_deposited_local = 0, n_reinjected_local = 0
  Integer(Int32) :: n_exit_outflow_local = 0   ! outflow (is_last_x, x exit) exits this step, feeds reinject_at_inflow
  ! Reinjection is layout independent: every step the IDs of the particles that left through the outflow are
  ! gathered over all ranks and sorted; the j-th of them is replaced by a new particle with the next global
  ! ID, placed from a hash of that ID, and created by whichever inlet-row rank owns its (x,z).
  ! next_particle_id is identical on every rank.
  Integer(Int32), Allocatable :: exit_ids_local(:)
  Integer(Int32) :: n_exit_ids_local = 0
  Integer(Int32) :: next_particle_id = 0

  ! Stokes response time (particle_mode==1 only), computed once in setup_particles
  Real(Int64) :: tau_p_stokes

  ! Per-rank streamwise deposition-rate accumulator, sized nxg_global and indexed by global cell-centre index
  ! (bracket_index on xg_global, see apply_ibm_collision). Each rank increments only its own x-range, so
  ! summing over ranks gives the profile without double counting. Reset after each write: the output is a
  ! RATE per particle_deposit_freq*nmonitor steps.
  Real(Int64), Allocatable :: particle_deposit_x(:)

  ! Padded copies of U, V, W with one extra plane on each x and z side (local indices 0 and n+1, filled from
  ! the neighbouring rank, the periodic partner, or by clamping at a non-periodic domain edge) and the
  ! matching padded coordinate axes. The tracer's RK3 evaluates the velocity at positions displaced by up to
  ! about one step of travel, which near a rank seam can lie beyond the single ghost cell; without the extra
  ! plane the interpolation clamps there and the result depends on the rank layout.
  Real(Int64), Allocatable :: Upad(:,:,:), Vpad(:,:,:), Wpad(:,:,:)
  ! Tracer mode only: the padded fields of the two previous steps (Upad1 = t^n, Upad2 = t^(n-1); Upad is t^(n+1)),
  ! the number of such levels held, and the length of the previous step. They give the time-quadratic
  ! reconstruction of the velocity used by the tracer RK3 stages (see interpolate_velocity_t).
  Real(Int64), Allocatable :: Upad1(:,:,:), Vpad1(:,:,:), Wpad1(:,:,:)
  Real(Int64), Allocatable :: Upad2(:,:,:), Vpad2(:,:,:), Wpad2(:,:,:)
  Integer(Int32) :: n_pad_hist = 0
  Real(Int64) :: dt_pad_prev = 0d0
  Real(Int64), Allocatable :: xpad_f(:), xpad_c(:), zpad_f(:), zpad_c(:)
  ! padded SDF for the IBM collision normal (a finite difference over +-0.5 cell, which also reaches past the
  ! ghost cell); static
  Real(Int64), Allocatable :: phipad(:,:,:)
  ! two-fluid VOF: padded liquid fraction (particles live in the liquid and reflect at the free surface) and
  ! the carrier's viscosity
  Real(Int64), Allocatable :: Cvpad(:,:,:)
  Logical :: surf_on = .False.
  Real(Int64) :: p_nu_f = 0d0

Contains

  !> Seed (or restart-load) particles; no-op unless particles_active>=1. Called once from
  !  initialize() (initialization.f90), after the grid and x/z periodic-partner topology exist.
  Subroutine setup_particles

    Logical :: loaded
    Integer(Int32) :: n_tot, n_min, n_max, i

    If ( particles_active < 1 ) Return

    Call x_periodic_partner(is_first_x_m, is_last_x_m, partner_x_m)
    Call z_periodic_partner(is_first_z_m, is_last_z_m, partner_z_m)

    bcx_resolved = bc_particle_x
    bcy_resolved = bc_particle_y
    bcz_resolved = bc_particle_z

    ! Stokes response time tau_p = rho_p*d_p^2/(18*mu_f), mu_f = rho_f*nu (particle_mode==1 only,
    ! but harmless to precompute unconditionally)
    p_nu_f = Merge(vof_nu_l, nu, vof_flow >= 1)
    tau_p_stokes = particle_rho * particle_diam**2 / (18d0 * particle_rho_f * p_nu_f)

    n_particles_local = 0
    particle_capacity = 0
    next_particle_id = n_particles_init
    ! per-rank stream for the stochastic terms (Brownian kick, SGS Langevin); seeding and reinjection use
    ! id_uniform instead, which does not depend on it
    Call random_seed_from( particle_seed_seed + 7919*myid )

    If ( ibm_input_mode >= 1 ) Then
       Allocate ( particle_deposit_x(nxg_global) )
       particle_deposit_x = 0d0
    End If

    If ( ibm_input_mode >= 1 ) Then
       Call ensure_pad_axes
       Allocate( phipad(0:nxg+1, nyg, 0:nzg+1) )
       Call pad_field( phi, nxg, nyg, nzg, .False., .False., 1, phipad )
    End If

    loaded = .False.
    If ( restart == 1 .And. particle_restart_load == 1 ) Call read_particle_restart(loaded)
    If ( .Not. loaded ) Call seed_particles_fresh
    If ( .Not. loaded .And. particle_init_fluid == 1 ) Then
       Call build_velocity_pads
       Do i = 1, n_particles_local
          Call interpolate_velocity(p_x(i), p_y(i), p_z(i), p_u(i), p_v(i), p_w(i))
       End Do
    End If

    Call Mpi_reduce(n_particles_local, n_tot, 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    Call Mpi_reduce(n_particles_local, n_min, 1, MPI_INTEGER, MPI_MIN, 0, MPI_COMM_WORLD, ierr)
    Call Mpi_reduce(n_particles_local, n_max, 1, MPI_INTEGER, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
    If ( myid == 0 ) Write(*,'(A,I8,A,I8,A,I8,A)') &
       ' particles: ', n_tot, ' on the ranks (min ', n_min, ', max ', n_max, ' per rank)'
    If ( .Not. loaded ) Then
       Call Mpi_bcast(n_tot, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       If ( n_tot /= n_particles_init ) Then
          If ( myid == 0 ) Write(*,'(A,I0,A,I0)') ' ERROR: seeded ', n_tot, ' particles, expected ', n_particles_init
          Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
       End If
    End If

  End Subroutine setup_particles

  !> Uniform-random seed within the particle_seed_[xyz]min/max box: every rank draws the SAME n_particles_init
  !  candidates (identical RNG seed/sequence), then keeps only the ones it owns -- avoids any seed-time
  !  communication while keeping candidate index i-1 (globally unique, no rank collision) as each kept
  !  particle's ID.
  Subroutine seed_particles_fresh

    Integer(Int32) :: i, ib, n_in_box, n_solid, n_solid_all
    Real   (Int64) :: xp, yp, zp, rx, ry, rz, xmin_s, xmax_s, ymin_s, ymax_s, zmin_s, zmax_s, slope_s

    ! particle_nboxes==0: the single particle_seed_* box; else candidate i falls in box ib by cumulative count
    ib = 1;  n_in_box = 0
    n_solid = 0
    Do i = 1, n_particles_init
       If ( particle_nboxes > 0 ) Then
          Do While ( i - 1 - n_in_box >= particle_box_n(ib) )
             n_in_box = n_in_box + particle_box_n(ib)
             ib = ib + 1
          End Do
          xmin_s = particle_box_xmin(ib);  xmax_s = particle_box_xmax(ib)
          ymin_s = particle_box_ymin(ib);  ymax_s = particle_box_ymax(ib)
          zmin_s = particle_box_zmin(ib);  zmax_s = particle_box_zmax(ib)
          slope_s = particle_box_slope(ib)
       Else
          xmin_s = particle_seed_xmin;  xmax_s = particle_seed_xmax
          ymin_s = particle_seed_ymin;  ymax_s = particle_seed_ymax
          zmin_s = particle_seed_zmin;  zmax_s = particle_seed_zmax
          slope_s = 0d0
       End If
       ! a periodic direction has period Lxp = Lx - dx: seeding into the duplicate last cell would double its
       ! weight
       If ( bcx_resolved == 0 ) xmax_s = Min( xmax_s, x_global(1) + Lxp )
       If ( bcz_resolved == 0 ) zmax_s = Min( zmax_s, z_global(1) + Lzp )
       If ( bcy_resolved == 0 ) ymax_s = Min( ymax_s, y_global(1) + Real(ny_global-2, Int64)*(y_global(2) - y_global(1)) )
       Call id_uniform(i - 1, particle_seed_seed, rx, ry, rz)
       xp = xmin_s + rx*(xmax_s - xmin_s)
       yp = ymin_s + ry*(ymax_s - ymin_s) + slope_s*(xp - xmin_s)
       zp = zmin_s + rz*(zmax_s - zmin_s)
       If ( owns_particle(xp, zp) ) Then
          Call ensure_capacity(n_particles_local + 1)
          n_particles_local = n_particles_local + 1
          p_id (n_particles_local) = i - 1
          p_x  (n_particles_local) = xp
          p_y  (n_particles_local) = yp
          p_z  (n_particles_local) = zp
          p_u  (n_particles_local) = 0d0
          p_v  (n_particles_local) = 0d0
          p_w  (n_particles_local) = 0d0
          p_ax (n_particles_local) = 0d0
          p_ay (n_particles_local) = 0d0
          p_az (n_particles_local) = 0d0
          p_age(n_particles_local) = 0d0
          If ( sgs_particle_model == 1 ) Then
             p_sgs_u(n_particles_local) = 0d0
             p_sgs_v(n_particles_local) = 0d0
             p_sgs_w(n_particles_local) = 0d0
          End If
          If ( ibm_input_mode >= 1 ) Then
             If ( interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, xp, yp, zp) < 0d0 ) n_solid = n_solid + 1
          End If
       End If
    End Do

    If ( ibm_input_mode >= 1 ) Then
       Call Mpi_reduce(n_solid, n_solid_all, 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
       If ( myid == 0 .And. n_solid_all > 0 ) Write(*,'(A,I0,A)') ' WARNING: ', n_solid_all, &
            ' particle(s) seeded inside the solid (phi<0); adjust the seed boxes'
    End If

  End Subroutine seed_particles_fresh

  !> True if this rank owns (xp,zp): the half-open range [xg(2),xg(nxg))/[zg(2),zg(nzg)), extended to
  !  +-infinity at the true global edges (is_first/is_last) so seeding/restart never drops an out-of-domain
  !  point. The upper bound is the ghost coordinate (nxg/nzg), which coincides with the right neighbour's
  !  first interior coordinate (kg2_global(A) = kg1_global(A_right)+1); using the last interior point instead
  !  leaves a one-cell band at each internal seam that no rank claims.
  Logical Function owns_particle(xp, zp) Result(owns)

    Real(Int64), Intent(In) :: xp, zp
    Logical :: owns_x, owns_z

    owns_x = ( xp >= xg(2) .Or. is_first_x_m ) .And. ( xp < xg(nxg) .Or. is_last_x_m )
    owns_z = ( zp >= zg(2) .Or. is_first_z_m ) .And. ( zp < zg(nzg) .Or. is_last_z_m )
    owns = owns_x .And. owns_z

  End Function owns_particle

  !> Binary search for the bracket lo such that arr(lo)<=pos<arr(lo+1) (clamped at the ends), for a
  !  monotonically increasing arr. Same structure as sem.f90's invert_cdf and uav_actuator.f90's
  !  nearest_zg_index; reused here for every interpolation axis (x,y,z, whichever grid -- face or cell-centre
  !  -- a given field component is staggered on).
  Integer(Int32) Function bracket_index(arr, n, pos) Result(lo)

    Integer(Int32), Intent(In) :: n
    Real   (Int64), Intent(In) :: arr(n)
    Real   (Int64), Intent(In) :: pos
    Integer(Int32) :: hi, m

    If ( pos <= arr(1) ) Then
       lo = 1
       Return
    Else If ( pos >= arr(n) ) Then
       lo = n - 1
       Return
    End If

    lo = 1
    hi = n - 1
    Do While ( lo < hi )
       m = (lo + hi) / 2
       If ( arr(m+1) < pos ) Then
          lo = m + 1
       Else
          hi = m
       End If
    End Do

  End Function bracket_index

  !> Trilinear interpolation of F at (xp,yp,zp), where F is staggered on (ax,ay,az) --
  !  whichever face/cell-centre grid arrays the caller passes for F's own staggering.
  Real(Int64) Function interp3(F, ax, na, ay, nb, az, nc, xp, yp, zp) Result(val)

    Integer(Int32), Intent(In) :: na, nb, nc
    Real   (Int64), Intent(In) :: F(na,nb,nc)
    Real   (Int64), Intent(In) :: ax(na), ay(nb), az(nc)
    Real   (Int64), Intent(In) :: xp, yp, zp

    Integer(Int32) :: i0, j0, k0
    Real   (Int64) :: fx, fy, fz

    i0 = bracket_index(ax, na, xp)
    fx = Min( Max( (xp-ax(i0)) / (ax(i0+1)-ax(i0)), 0d0 ), 1d0 )
    j0 = bracket_index(ay, nb, yp)
    fy = Min( Max( (yp-ay(j0)) / (ay(j0+1)-ay(j0)), 0d0 ), 1d0 )
    k0 = bracket_index(az, nc, zp)
    fz = Min( Max( (zp-az(k0)) / (az(k0+1)-az(k0)), 0d0 ), 1d0 )

    val = (1d0-fx)*(1d0-fy)*(1d0-fz)*F(i0  ,j0  ,k0  ) + &
          (   fx)*(1d0-fy)*(1d0-fz)*F(i0+1,j0  ,k0  ) + &
          (1d0-fx)*(   fy)*(1d0-fz)*F(i0  ,j0+1,k0  ) + &
          (1d0-fx)*(1d0-fy)*(   fz)*F(i0  ,j0  ,k0+1) + &
          (   fx)*(   fy)*(1d0-fz)*F(i0+1,j0+1,k0  ) + &
          (   fx)*(1d0-fy)*(   fz)*F(i0+1,j0  ,k0+1) + &
          (1d0-fx)*(   fy)*(   fz)*F(i0  ,j0+1,k0+1) + &
          (   fx)*(   fy)*(   fz)*F(i0+1,j0+1,k0+1)

  End Function interp3

  !> Padded axes (built once)
  Subroutine ensure_pad_axes

    If ( Allocated(xpad_f) ) Return
    Allocate( xpad_f(0:nx+1), xpad_c(0:nxg+1), zpad_f(0:nz+1), zpad_c(0:nzg+1) )
    Call pad_axis( x,  nx,  x_global,  nx_global,  i1_global(myid),  1, xpad_f )
    Call pad_axis( xg, nxg, xg_global, nxg_global, ig1_global(myid), 1, xpad_c )
    Call pad_axis( z,  nz,  z_global,  nz_global,  k1_global(myid),  1, zpad_f )
    Call pad_axis( zg, nzg, zg_global, nzg_global, kg1_global(myid), 1, zpad_c )

  End Subroutine ensure_pad_axes

  !> Refresh Upad/Vpad/Wpad from the current host U,V,W (once per step, before the particles are advanced)
  Subroutine build_velocity_pads

    If ( .Not. Allocated(Upad) ) Then
       Allocate( Upad(0:nx+1, nyg, 0:nzg+1), Vpad(0:nxg+1, ny, 0:nzg+1), Wpad(0:nxg+1, nyg, 0:nz+1) )
       Call ensure_pad_axes
    End If
    Call pad_field( U, nx,  nyg, nzg, .True.,  .False., 1, Upad )
    Call pad_field( V, nxg, ny,  nzg, .False., .False., 1, Vpad )
    Call pad_field( W, nxg, nyg, nz,  .False., .True.,  1, Wpad )

  End Subroutine build_velocity_pads

  !> Fluid velocity at (xp,yp,zp), one trilinear read per staggered component (U on x-face/
  !  yg/zg centres, V on xg/y-face/zg, W on xg/yg/z-face -- this solver's usual staggering).
  Subroutine interpolate_velocity(xp, yp, zp, up, vp, wp)

    Real(Int64), Intent(In)  :: xp, yp, zp
    Real(Int64), Intent(Out) :: up, vp, wp

    Call interpolate_pads(Upad, Vpad, Wpad, xp, yp, zp, up, vp, wp)

  End Subroutine interpolate_velocity

  Subroutine interpolate_pads(Ua, Va, Wa, xp, yp, zp, up, vp, wp)

    Real(Int64), Intent(In)  :: Ua(:,:,:), Va(:,:,:), Wa(:,:,:)
    Real(Int64), Intent(In)  :: xp, yp, zp
    Real(Int64), Intent(Out) :: up, vp, wp

    up = interp3(Ua, xpad_f, nx+2,  yg, nyg, zpad_c, nzg+2, xp, yp, zp)
    vp = interp3(Va, xpad_c, nxg+2, y,  ny,  zpad_c, nzg+2, xp, yp, zp)
    wp = interp3(Wa, xpad_c, nxg+2, yg, nyg, zpad_f, nz+2,  xp, yp, zp)

  End Subroutine interpolate_pads

  !> Fluid velocity at the RK3 stage time t^n + (stage-1)/2*dt (stage 1, 2, 3), reconstructed from the stored
  !  fields: stage 1 and 3 are the t^n and t^(n+1) fields themselves, stage 2 the Lagrange interpolant through
  !  t^(n-1), t^n, t^(n+1) (linear in t^n, t^(n+1) while there is no t^(n-1) field yet)
  Subroutine interpolate_velocity_t(xp, yp, zp, stage, up, vp, wp)

    Real(Int64), Intent(In)  :: xp, yp, zp
    Integer(Int32), Intent(In) :: stage
    Real(Int64), Intent(Out) :: up, vp, wp

    Real(Int64) :: a(3), b(3), c(3), wm, w0, wpl

    If ( stage == 3 ) Then
       Call interpolate_pads(Upad, Vpad, Wpad, xp, yp, zp, up, vp, wp)
       Return
    End If
    Call interpolate_pads(Upad1, Vpad1, Wpad1, xp, yp, zp, up, vp, wp)
    If ( stage == 1 ) Return

    Call interpolate_pads(Upad, Vpad, Wpad, xp, yp, zp, c(1), c(2), c(3))
    If ( n_pad_hist < 2 ) Then
       up = 0.5d0*(up + c(1));  vp = 0.5d0*(vp + c(2));  wp = 0.5d0*(wp + c(3))
       Return
    End If
    Call interpolate_pads(Upad2, Vpad2, Wpad2, xp, yp, zp, a(1), a(2), a(3))
    b = (/ up, vp, wp /)
    wm  = -dt*dt / (4d0*dt_pad_prev*(dt_pad_prev + dt))
    w0  = (dt + 2d0*dt_pad_prev) / (4d0*dt_pad_prev)
    wpl = (dt + 2d0*dt_pad_prev) / (4d0*(dt + dt_pad_prev))
    up = wm*a(1) + w0*b(1) + wpl*c(1)
    vp = wm*a(2) + w0*b(2) + wpl*c(2)
    wp = wm*a(3) + w0*b(3) + wpl*c(3)

  End Subroutine interpolate_velocity_t

  !> Shift the pad history by one level (t^(n+1) -> t^n -> t^(n-1)) after a tracer step; the buffers are moved,
  !  not copied, and the vacated Upad/Vpad/Wpad are re-allocated by the next build_velocity_pads
  Subroutine rotate_velocity_pads

    Real(Int64), Allocatable :: Ut(:,:,:), Vt(:,:,:), Wt(:,:,:)

    Call Move_Alloc(Upad2, Ut);  Call Move_Alloc(Upad1, Upad2);  Call Move_Alloc(Upad, Upad1);  Call Move_Alloc(Ut, Upad)
    Call Move_Alloc(Vpad2, Vt);  Call Move_Alloc(Vpad1, Vpad2);  Call Move_Alloc(Vpad, Vpad1);  Call Move_Alloc(Vt, Vpad)
    Call Move_Alloc(Wpad2, Wt);  Call Move_Alloc(Wpad1, Wpad2);  Call Move_Alloc(Wpad, Wpad1);  Call Move_Alloc(Wt, Wpad)
    n_pad_hist = Min(n_pad_hist + 1, 2)
    dt_pad_prev = dt

  End Subroutine rotate_velocity_pads

  !> Advance local particle i one step with the inertial (Maxey-Riley-reduced) model dv/dt = (u_f-v)/tau_eff +
  !  a_other. With u_f, tau_eff (Schiller-Naumann drag correction) and a_other (gravity + optional added mass)
  !  frozen at the step start the ODE is linear, so the exponential solution is exact with no sub-cycling even
  !  for tau_eff << dt. Optional Brownian motion (particle_brownian==1) is added as an independent random
  !  walk. Saffman-Mei lift is not implemented.
  Subroutine advance_particle_inertial(i, dt_s)

    Integer(Int32), Intent(In) :: i
    Real(Int64), Intent(In), Optional :: dt_s

    Real(Int64) :: uf, vf, wf, uf_o, vf_o, wf_o
    Real(Int64) :: urel, Re_p, f_drag, tau_eff
    Real(Int64) :: ax, ay, az, rho_f_local
    Real(Int64) :: ex, ey, ez, dv, dsig, dts, beta_mr, DuDt(3)

    dts = dt
    If ( Present(dt_s) ) dts = dt_s
    Call interpolate_velocity(p_x(i), p_y(i), p_z(i), uf, vf, wf)
    If ( sgs_particle_model == 1 ) Then
       uf = uf + p_sgs_u(i);  vf = vf + p_sgs_v(i);  wf = wf + p_sgs_w(i)
    End If

    urel = Sqrt( (uf-p_u(i))**2 + (vf-p_v(i))**2 + (wf-p_w(i))**2 )
    Re_p = urel * particle_diam / p_nu_f
    f_drag = 1d0 + 0.15d0 * Re_p**0.687d0            ! Schiller-Naumann, valid Re_p ~< 1000
    If ( particle_stokes_drag == 1 ) f_drag = 1d0
    tau_eff = tau_p_stokes / f_drag
    ! Maxey-Riley: the added mass enters the inertia, (rho_p + rho_f/2) d^2/(18 mu)
    If ( particle_added_mass == 2 ) tau_eff = tau_eff * (1d0 + 0.5d0*particle_rho_f/particle_rho)

    rho_f_local = particle_rho_f
    If ( particle_boussinesq_coupling == 1 .And. boussinesq_flag >= 1 ) Then
       ! local Boussinesq fluid density at the particle, buoyancy term only (see global.f90)
       rho_f_local = particle_rho_f * ( 1d0 - beta_T * &
            (interp3(Tscal, xg, nxg, yg, nyg, zg, nzg, p_x(i), p_y(i), p_z(i)) - T_ref) )
    End If
    ax = 0d0;  ay = -grav*(1d0 - rho_f_local/particle_rho);  az = 0d0   ! gravity acts along -y (Boussinesq convention)

    If ( particle_added_mass == 1 ) Then
       ! Simplified added-mass: local Eulerian dU/dt at the particle's own position (Uo/Vo/Wo
       ! are the previous RK-step's start-of-step field, global.f90) -- omits the convective
       ! (u.grad)u term of the true material derivative, a deliberate simplification to avoid
       ! an expensive on-the-fly velocity-gradient evaluation at an arbitrary particle position.
       Call interpolate_velocity_old(p_x(i), p_y(i), p_z(i), uf_o, vf_o, wf_o)
       ax = ax + 0.5d0*(particle_rho_f/particle_rho) * (uf-uf_o)/Max(dt,1d-14)
       ay = ay + 0.5d0*(particle_rho_f/particle_rho) * (vf-vf_o)/Max(dt,1d-14)
       az = az + 0.5d0*(particle_rho_f/particle_rho) * (wf-wf_o)/Max(dt,1d-14)
    End If

    If ( particle_added_mass == 2 ) Then
       ! Maxey-Riley without Basset and Faxen: dv/dt = beta Du/Dt + (u-v)/tau + (1-beta) g, beta = 3 rho_f/(rho_f+2 rho_p)
       beta_mr = 3d0*particle_rho_f/(particle_rho_f + 2d0*particle_rho)
       Call fluid_material_accel(p_x(i), p_y(i), p_z(i), uf, vf, wf, DuDt)
       ax = beta_mr*DuDt(1);  ay = -grav*(1d0 - beta_mr) + beta_mr*DuDt(2);  az = beta_mr*DuDt(3)
    End If

    ! Total instantaneous acceleration at the start of the step: drag, (uf-v0)/tau_eff, plus
    ! the gravity/added-mass forcing 'a' above -- both frozen over the step, so this is the
    ! exact dv/dt at t0 from the ODE dv/dt=(u-v)/tau+a (the exp_integrate calls below solve
    ! it exactly, but overwrite p_u/p_v/p_w in place, so this must be computed first).
    p_ax(i) = (uf-p_u(i))/tau_eff + ax
    p_ay(i) = (vf-p_v(i))/tau_eff + ay
    p_az(i) = (wf-p_w(i))/tau_eff + az

    Call exp_integrate(p_x(i), p_u(i), uf, ax, tau_eff, dts)
    Call exp_integrate(p_y(i), p_v(i), vf, ay, tau_eff, dts)
    Call exp_integrate(p_z(i), p_w(i), wf, az, tau_eff, dts)

    If ( particle_brownian == 1 ) Then
       ! Isotropic Stokes-Einstein Brownian kick: D = kB*T/(3*pi*mu_f*d_p), displacement
       ! std dev = sqrt(2*D*dt) per axis (independent Box-Muller draws)
       dsig = Sqrt( 2d0 * (1.380649d-23*particle_temp_abs) / &
            (3d0*pi*particle_rho_f*p_nu_f*particle_diam) * dts )
       Call gaussian_pair(ex, ey);  Call gaussian_pair(ez, dv)
       p_x(i) = p_x(i) + dsig*ex
       p_y(i) = p_y(i) + dsig*ey
       p_z(i) = p_z(i) + dsig*ez
    End If

  End Subroutine advance_particle_inertial

  !> Material derivative of the fluid velocity at the particle, Du/Dt = du/dt (old-to-new field difference) + (u.grad)u
  !  with the gradient by central differences of the interpolated field over one grid spacing
  Subroutine fluid_material_accel(xp, yp, zp, uf, vf, wf, DuDt)

    Real(Int64), Intent(In)  :: xp, yp, zp, uf, vf, wf
    Real(Int64), Intent(Out) :: DuDt(3)

    Real(Int64) :: uo, vo, wo, a(3), b(3), hx, hy, hz

    Call interpolate_velocity_old(xp, yp, zp, uo, vo, wo)
    DuDt = (/ uf-uo, vf-vo, wf-wo /) / Max(dt, 1d-14)
    hx = dx;  hy = dymin;  hz = dzmin
    Call interpolate_velocity(xp+hx, yp, zp, a(1), a(2), a(3))
    Call interpolate_velocity(xp-hx, yp, zp, b(1), b(2), b(3))
    DuDt = DuDt + uf*(a-b)/(2d0*hx)
    Call interpolate_velocity(xp, yp+hy, zp, a(1), a(2), a(3))
    Call interpolate_velocity(xp, yp-hy, zp, b(1), b(2), b(3))
    DuDt = DuDt + vf*(a-b)/(2d0*hy)
    Call interpolate_velocity(xp, yp, zp+hz, a(1), a(2), a(3))
    Call interpolate_velocity(xp, yp, zp-hz, b(1), b(2), b(3))
    DuDt = DuDt + wf*(a-b)/(2d0*hz)

  End Subroutine fluid_material_accel

  !> Exact solution of dv/dt=(u-v)/tau+a (u,a frozen) over [0,dt], advancing both x and v in place.
  Subroutine exp_integrate(x, v, u, a, tau, dt_in)

    Real(Int64), Intent(InOut) :: x, v
    Real(Int64), Intent(In)    :: u, a, tau, dt_in

    Real(Int64) :: vterm, dv0, edt

    vterm = u + a*tau
    dv0   = v - vterm
    edt   = Exp(-dt_in/Max(tau,1d-14))

    x = x + vterm*dt_in + tau*dv0*(1d0 - edt)
    v = vterm + dv0*edt

  End Subroutine exp_integrate

  !> Fluid velocity at (xp,yp,zp) from the PREVIOUS step's start-of-step field (Uo,Vo,Wo, global.f90) -- same
  !  staggering/interpolation as interpolate_velocity, used only by the simplified added-mass term above.
  Subroutine interpolate_velocity_old(xp, yp, zp, up, vp, wp)

    Real(Int64), Intent(In)  :: xp, yp, zp
    Real(Int64), Intent(Out) :: up, vp, wp

    up = interp3(Uo, x,  nx,  yg, nyg, zg, nzg, xp, yp, zp)
    vp = interp3(Vo, xg, nxg, y,  ny,  zg, nzg, xp, yp, zp)
    wp = interp3(Wo, xg, nxg, yg, nyg, z,  nz,  xp, yp, zp)

  End Subroutine interpolate_velocity_old

  !> Two independent standard-normal draws via Box-Muller (Fortran's Random_Number is uniform only)
  Subroutine gaussian_pair(g1, g2)

    Real(Int64), Intent(Out) :: g1, g2
    Real(Int64) :: u1, u2, r

    Call random_number(u1);  Call random_number(u2)
    u1 = Max(u1, 1d-300)   ! avoid Log(0)
    r  = Sqrt(-2d0*Log(u1))
    g1 = r*Cos(2d0*pi*u2)
    g2 = r*Sin(2d0*pi*u2)

  End Subroutine gaussian_pair

  !> Diagnose SGS turbulent kinetic energy and dissipation rate at (xp,yp,zp) from the eddy-
  !  viscosity SGS model's nu_t (sgs_model.f90/global.f90), via a Deardorff-style mixing-length
  !  closure nu_t=C_k*sqrt(k_sgs)*Delta => k_sgs=(nu_t/(C_k*Delta))^2, and eps_sgs=C_eps*
  !  k_sgs^1.5/Delta. C_k=0.1, C_eps=1.0 are standard textbook LES values, not case-tuned.
  Subroutine compute_sgs_stats(xp, yp, zp, k_sgs, eps_sgs)

    Real(Int64), Intent(In)  :: xp, yp, zp
    Real(Int64), Intent(Out) :: k_sgs, eps_sgs

    Real(Int64) :: nut_local, Dl
    Integer(Int32) :: jl, kl
    Real(Int64), Parameter :: C_k = 0.1d0, C_eps = 1.0d0

    nut_local = interp3(nu_t, xg, nxg, yg, nyg, zg, nzg, xp, yp, zp)
    ! local filter width (cell volume)^(1/3) of the cell holding the particle: the grid may be stretched
    jl = Min(Max(Minloc(Abs(yg - yp), 1), 2), nyg-1)
    kl = Min(Max(Minloc(Abs(zg - zp), 1), 2), nzg-1)
    Dl = ( dx*(y(jl)-y(jl-1))*(z(kl)-z(kl-1)) )**(1d0/3d0)
    k_sgs   = ( Max(nut_local,0d0) / (C_k*Max(Dl,1d-14)) )**2
    eps_sgs = C_eps * k_sgs**1.5d0 / Max(Dl,1d-14)

  End Subroutine compute_sgs_stats

  !> Explicit-Euler step of the simplified (isotropic) Langevin SGS model (simplified Thomson/
  !  Weil-Sullivan-Moeng well-mixed model): du_sgs = -u_sgs/T_L*dt + sqrt(C0*eps_sgs)*dW, with
  !  T_L=2*k_sgs/(C0*eps_sgs). Assumes dt<<T_L (typical for LES time steps); a documented
  !  simplification rather than the exact-exponential treatment used for drag (exp_integrate).
  Subroutine advance_sgs_velocity(i)

    Integer(Int32), Intent(In) :: i

    Real(Int64) :: k_sgs, eps_sgs, T_L, b, g1, g2, g3, g4

    Call compute_sgs_stats(p_x(i), p_y(i), p_z(i), k_sgs, eps_sgs)
    If ( k_sgs < 1d-20 .Or. eps_sgs < 1d-20 ) Then
       p_sgs_u(i) = 0d0;  p_sgs_v(i) = 0d0;  p_sgs_w(i) = 0d0
       Return
    End If

    T_L = 2d0*k_sgs / (particle_langevin_C0*eps_sgs)
    b   = Sqrt(particle_langevin_C0*eps_sgs)

    Call gaussian_pair(g1, g2)
    Call gaussian_pair(g3, g4)
    p_sgs_u(i) = p_sgs_u(i)*(1d0 - dt/T_L) + b*Sqrt(dt)*g1
    p_sgs_v(i) = p_sgs_v(i)*(1d0 - dt/T_L) + b*Sqrt(dt)*g2
    p_sgs_w(i) = p_sgs_w(i)*(1d0 - dt/T_L) + b*Sqrt(dt)*g3

  End Subroutine advance_sgs_velocity

  !> Grow every per-particle array to at least n_needed (doubling), preserving existing data.
  Subroutine ensure_capacity(n_needed)

    Integer(Int32), Intent(In) :: n_needed
    Integer(Int32) :: new_cap

    If ( n_needed <= particle_capacity ) Return
    new_cap = Max(n_needed, Max(2*particle_capacity, 16))

    Call grow_int (p_id,  new_cap)
    Call grow_real(p_x,   new_cap)
    Call grow_real(p_y,   new_cap)
    Call grow_real(p_z,   new_cap)
    Call grow_real(p_u,   new_cap)
    Call grow_real(p_v,   new_cap)
    Call grow_real(p_w,   new_cap)
    Call grow_real(p_ax,  new_cap)
    Call grow_real(p_ay,  new_cap)
    Call grow_real(p_az,  new_cap)
    Call grow_real(p_age, new_cap)
    If ( sgs_particle_model == 1 ) Then
       Call grow_real(p_sgs_u, new_cap)
       Call grow_real(p_sgs_v, new_cap)
       Call grow_real(p_sgs_w, new_cap)
    End If
    particle_capacity = new_cap

  End Subroutine ensure_capacity

  Subroutine grow_real(arr, new_cap)
    Real(Int64), Allocatable, Intent(InOut) :: arr(:)
    Integer(Int32), Intent(In) :: new_cap
    Real(Int64), Allocatable :: tmp(:)
    Allocate(tmp(new_cap))
    tmp = 0d0
    If ( Allocated(arr) ) tmp(1:Size(arr)) = arr
    Call Move_Alloc(tmp, arr)
  End Subroutine grow_real

  Subroutine grow_int(arr, new_cap)
    Integer(Int32), Allocatable, Intent(InOut) :: arr(:)
    Integer(Int32), Intent(In) :: new_cap
    Integer(Int32), Allocatable :: tmp(:)
    Allocate(tmp(new_cap))
    tmp = 0
    If ( Allocated(arr) ) tmp(1:Size(arr)) = arr
    Call Move_Alloc(tmp, arr)
  End Subroutine grow_int

  !> Remove local particle i by swapping the last particle into its slot (order doesn't
  !  matter physically) and shrinking the count; O(1), no compaction pass needed.
  Subroutine remove_particle(i)

    Integer(Int32), Intent(In) :: i
    Integer(Int32) :: n

    n = n_particles_local
    If ( i /= n ) Then
       p_id (i) = p_id (n)
       p_x  (i) = p_x  (n)
       p_y  (i) = p_y  (n)
       p_z  (i) = p_z  (n)
       p_u  (i) = p_u  (n)
       p_v  (i) = p_v  (n)
       p_w  (i) = p_w  (n)
       p_ax (i) = p_ax (n)
       p_ay (i) = p_ay (n)
       p_az (i) = p_az (n)
       p_age(i) = p_age(n)
       If ( sgs_particle_model == 1 ) Then
          p_sgs_u(i) = p_sgs_u(n)
          p_sgs_v(i) = p_sgs_v(n)
          p_sgs_w(i) = p_sgs_w(n)
       End If
    End If
    n_particles_local = n - 1

  End Subroutine remove_particle

  !> Per-particle boundary handling on the just-updated position, applied per direction (x,y,z independently);
  !  returns .True. if the particle should be removed (exit/absorb/ aged-out). Reflect mirrors the position
  !  and flips the matching velocity component; periodic x and z (case 0) do nothing here -- the true-global-edge
  !  crossing is detected and handled (with wrap) by exchange_particles_1d, which alone knows the periodic
  !  partner; periodic y is wrapped here (y is not decomposed).
  Logical Function apply_particle_bc(i) Result(do_remove)

    Integer(Int32), Intent(In) :: i

    do_remove = .False.

    If ( p_age(i) > particle_max_age ) Then
       do_remove = .True.
       n_exited_local = n_exited_local + 1
       Return
    End If

    ! x
    Select Case (bcx_resolved)
    Case (1)
       If ( p_x(i) < x_global(1) .Or. p_x(i) >= x_global(nx_global) ) Then
          do_remove = .True.
          n_exited_local = n_exited_local + 1
          If ( is_last_x_m .And. p_x(i) >= x_global(nx_global) ) Then
             n_exit_outflow_local = n_exit_outflow_local + 1
             Call record_exit_id(p_id(i))
          End If
          Return
       End If
    Case (2)
       If ( p_x(i) < x_global(1) ) Then
          p_x(i) = 2d0*x_global(1) - p_x(i);  p_u(i) = -p_u(i)
       Else If ( p_x(i) >= x_global(nx_global) ) Then
          p_x(i) = 2d0*x_global(nx_global) - p_x(i);  p_u(i) = -p_u(i)
       End If
    Case (3)
       If ( p_x(i) < x_global(1) .Or. p_x(i) >= x_global(nx_global) ) Then
          do_remove = .True.
          n_deposited_local = n_deposited_local + 1
          Return
       End If
    End Select

    ! y
    Select Case (bcy_resolved)
    Case (0)
       ! y is not decomposed, so the periodic wrap is local; the period is (ny-2)*dy (apply_periodic_bc_y repeats face 2 at face ny)
       p_y(i) = y_global(1) + Modulo( p_y(i) - y_global(1), Real(ny_global-2, Int64)*(y_global(2) - y_global(1)) )
    Case (1)
       If ( p_y(i) < y_global(1) .Or. p_y(i) >= y_global(ny_global) ) Then
          do_remove = .True.
          n_exited_local = n_exited_local + 1
          Return
       End If
    Case (2)
       If ( p_y(i) < y_global(1) ) Then
          p_y(i) = 2d0*y_global(1) - p_y(i);  p_v(i) = -p_v(i)
       Else If ( p_y(i) >= y_global(ny_global) ) Then
          p_y(i) = 2d0*y_global(ny_global) - p_y(i);  p_v(i) = -p_v(i)
       End If
    Case (3)
       If ( p_y(i) < y_global(1) .Or. p_y(i) >= y_global(ny_global) ) Then
          do_remove = .True.
          n_deposited_local = n_deposited_local + 1
          Return
       End If
    End Select

    ! z
    Select Case (bcz_resolved)
    Case (1)
       If ( p_z(i) < z_global(1) .Or. p_z(i) >= z_global(nz_global) ) Then
          do_remove = .True.
          n_exited_local = n_exited_local + 1
          Return
       End If
    Case (2)
       If ( p_z(i) < z_global(1) ) Then
          p_z(i) = 2d0*z_global(1) - p_z(i);  p_w(i) = -p_w(i)
       Else If ( p_z(i) >= z_global(nz_global) ) Then
          p_z(i) = 2d0*z_global(nz_global) - p_z(i);  p_w(i) = -p_w(i)
       End If
    Case (3)
       If ( p_z(i) < z_global(1) .Or. p_z(i) >= z_global(nz_global) ) Then
          do_remove = .True.
          n_deposited_local = n_deposited_local + 1
          Return
       End If
    End Select

  End Function apply_particle_bc

  !> IBM/SDF collision (ibm_input_mode>=1). Reads phi/Umask_cc/ibm_obj_id from global.f90 directly (no `Use
  !  ibm`), so particles.f90 stays usable by dopamine-ESEM, which never compiles ibm.f90. phi<0 means
  !  penetration: the particle is pushed out along the interpolated phi gradient by about its penetration
  !  depth. particle_ibm_bc selects absorb/reflect/ deposit_resuspend (restitution heuristic: see
  !  particle_ibm_tau_crit in global.f90). Returns .True. if the particle is removed.
  Logical Function apply_ibm_collision(i) Result(do_remove)

    Integer(Int32), Intent(In) :: i

    Real(Int64) :: phi_c, eps, gx, gy, gz, gmag, vn, e_rest, urel, obj_r
    Integer(Int32) :: obj_id, bc_code, k

    do_remove = .False.

    phi_c = interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i), p_y(i), p_z(i))
    If ( phi_c >= 0d0 ) Return   ! still on the fluid side, nothing to do

    eps = 0.5d0*dxmin
    gx = interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i)+eps, p_y(i), p_z(i)) - &
         interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i)-eps, p_y(i), p_z(i))
    gy = interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i), p_y(i)+eps, p_z(i)) - &
         interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i), p_y(i)-eps, p_z(i))
    gz = interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i), p_y(i), p_z(i)+eps) - &
         interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i), p_y(i), p_z(i)-eps)
    gmag = Sqrt(gx*gx + gy*gy + gz*gz)
    If ( gmag < 1d-14 ) Return   ! degenerate gradient: leave the particle as-is rather than divide by ~0
    gx = gx/gmag;  gy = gy/gmag;  gz = gz/gmag   ! unit normal, points from solid toward fluid

    obj_r = interp3(ibm_obj_id, xg, nxg, yg, nyg, zg, nzg, p_x(i), p_y(i), p_z(i))
    obj_id = Max(0, Min(max_ibm_objects, Nint(obj_r)))
    bc_code = particle_ibm_bc(obj_id)

    If ( bc_code == 3 ) Then
       ! deposit_resuspend: resuspend (treat as reflect) only if the local relative speed
       ! exceeds particle_resuspend_ucrit, otherwise deposit -- simplified Shields/van Rijn proxy
       urel = Sqrt( p_u(i)**2 + p_v(i)**2 + p_w(i)**2 )
       bc_code = Merge(2, 1, urel > particle_resuspend_ucrit)
    End If

    If ( bc_code == 1 ) Then
       do_remove = .True.
       n_deposited_local = n_deposited_local + 1
       k = bracket_index(xg_global, nxg_global, p_x(i))
       particle_deposit_x(k) = particle_deposit_x(k) + 1d0
       Return
    End If

    ! reflect (bc_code==2, the default): push back out along the normal by the penetration
    ! depth (+ a small margin so it doesn't land exactly on phi=0), and mirror the velocity's
    ! normal component with the Stokes-dependent restitution coefficient
    p_x(i) = p_x(i) + (-phi_c + eps)*gx
    p_y(i) = p_y(i) + (-phi_c + eps)*gy
    p_z(i) = p_z(i) + (-phi_c + eps)*gz

    e_rest = Min(1d0, tau_p_stokes/particle_ibm_tau_crit)
    vn = p_u(i)*gx + p_v(i)*gy + p_w(i)*gz
    ! only a velocity heading into the body is reflected (gx,gy,gz point out of it)
    If ( vn < 0d0 ) Then
       p_u(i) = p_u(i) - (1d0+e_rest)*vn*gx
       p_v(i) = p_v(i) - (1d0+e_rest)*vn*gy
       p_w(i) = p_w(i) - (1d0+e_rest)*vn*gz
    End If

  End Function apply_ibm_collision

  !> Refresh the padded liquid fraction the free-surface reflection reads (two-fluid VOF; Cv with its ghost
  !  cells, nxg x nyg x nzg)
  Subroutine particles_load_surface(Cv_in)

    Real(Int64), Intent(In) :: Cv_in(nxg,nyg,nzg)

    If ( .Not. Allocated(Cvpad) ) Then
       Call ensure_pad_axes
       Allocate( Cvpad(0:nxg+1, nyg, 0:nzg+1) )
    End If
    Call pad_field( Cv_in, nxg, nyg, nzg, .False., .False., 1, Cvpad )
    surf_on = .True.

  End Subroutine particles_load_surface

  !> Liquid fraction at a point (trilinear on the padded cell-centred field)
  Real(Int64) Function liquid_fraction_at(xp, yp, zp) Result(c)

    Real(Int64), Intent(In) :: xp, yp, zp

    c = interp3(Cvpad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, xp, yp, zp)

  End Function liquid_fraction_at

  !> Abort when a particle (fresh seed or restart) sits in the gas: the particles are liquid-only
  Subroutine particles_check_gas_seeds

    Integer(Int32) :: i, n_bad, n_bad_all

    If ( particle_free_surface == 1 ) Return
    n_bad = 0
    Do i = 1, n_particles_local
       ! a seed inside a solid body is pushed out by the IBM collision on the first step
       If ( ibm_input_mode >= 1 ) Then
          If ( interp3(phipad, xpad_c, nxg+2, yg, nyg, zpad_c, nzg+2, p_x(i), p_y(i), p_z(i)) < 0d0 ) Cycle
       End If
       If ( liquid_fraction_at(p_x(i), p_y(i), p_z(i)) < 0.5d0 ) n_bad = n_bad + 1
    End Do
    Call MPI_Allreduce(n_bad, n_bad_all, 1, MPI_integer, MPI_SUM, MPI_COMM_WORLD, ierr)
    If ( n_bad_all > 0 ) Then
       If ( myid == 0 ) Write(*,'(A,I0,A)') ' ERROR: ', n_bad_all, &
            ' particle(s) are seeded in the gas (liquid fraction < 0.5): the particles of vof_flow=1 are liquid-only, ' // &
            'move the seed box below the free surface'
       Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    End If

  End Subroutine particles_check_gas_seeds

  !> Gas-phase flight (particle_free_surface==1): free fall under gravity only, no drag and no gas velocity
  Subroutine advance_particle_ballistic(i, dts)

    Integer(Int32), Intent(In) :: i
    Real(Int64),    Intent(In) :: dts

    p_x(i) = p_x(i) + p_u(i)*dts
    p_y(i) = p_y(i) + p_v(i)*dts - 0.5d0*grav*dts*dts
    p_z(i) = p_z(i) + p_w(i)*dts
    p_v(i) = p_v(i) - grav*dts
    p_ax(i) = 0d0;  p_ay(i) = -grav;  p_az(i) = 0d0

  End Subroutine advance_particle_ballistic

  !> Liquid step of an inertial particle (particle_free_surface==1). When it ends in the gas the step is redone
  !  as a liquid sub-step up to the C=0.5 crossing (bisected on the straight start-end segment) followed by
  !  gas flight for the rest of dt
  Subroutine advance_particle_free_surface(i)

    Integer(Int32), Intent(In) :: i

    Integer(Int32) :: it
    Real(Int64) :: x0, y0, z0, u0, v0, w0, xe, ye, ze, s_lo, s_hi, s

    x0 = p_x(i);  y0 = p_y(i);  z0 = p_z(i);  u0 = p_u(i);  v0 = p_v(i);  w0 = p_w(i)
    Call advance_particle_inertial(i)
    If ( liquid_fraction_at(p_x(i), p_y(i), p_z(i)) >= 0.5d0 ) Return

    xe = p_x(i);  ye = p_y(i);  ze = p_z(i)
    s_lo = 0d0;  s_hi = 1d0
    Do it = 1, 20
       s = 0.5d0*(s_lo + s_hi)
       If ( liquid_fraction_at(x0+s*(xe-x0), y0+s*(ye-y0), z0+s*(ze-z0)) >= 0.5d0 ) Then
          s_lo = s
       Else
          s_hi = s
       End If
    End Do
    p_x(i) = x0;  p_y(i) = y0;  p_z(i) = z0;  p_u(i) = u0;  p_v(i) = v0;  p_w(i) = w0
    Call advance_particle_inertial(i, s_lo*dt)
    Call advance_particle_ballistic(i, (1d0 - s_lo)*dt)

  End Subroutine advance_particle_free_surface

  !> A particle that ended the step in the gas goes back to where it started and its velocity is mirrored
  !  about the surface normal n = -grad(Cv)/|grad(Cv)| (pointing into the gas) taken at the start position;
  !  only an outward normal velocity is reversed
  Subroutine reflect_at_surface(i, xo, yo, zo)

    Integer(Int32), Intent(In) :: i
    Real(Int64),    Intent(In) :: xo, yo, zo

    Real(Int64) :: eps, nx_, ny_, nz_, nmag, vn

    If ( liquid_fraction_at(p_x(i), p_y(i), p_z(i)) >= 0.5d0 ) Return
    eps = 0.5d0*dxmin
    nx_ = liquid_fraction_at(xo-eps, yo, zo) - liquid_fraction_at(xo+eps, yo, zo)
    ny_ = liquid_fraction_at(xo, yo-eps, zo) - liquid_fraction_at(xo, yo+eps, zo)
    nz_ = liquid_fraction_at(xo, yo, zo-eps) - liquid_fraction_at(xo, yo, zo+eps)
    nmag = Sqrt(nx_*nx_ + ny_*ny_ + nz_*nz_)
    p_x(i) = xo;  p_y(i) = yo;  p_z(i) = zo
    If ( nmag < 1d-14 ) Return
    nx_ = nx_/nmag;  ny_ = ny_/nmag;  nz_ = nz_/nmag
    vn = p_u(i)*nx_ + p_v(i)*ny_ + p_w(i)*nz_
    If ( vn > 0d0 ) Then
       p_u(i) = p_u(i) - 2d0*vn*nx_;  p_v(i) = p_v(i) - 2d0*vn*ny_;  p_w(i) = p_w(i) - 2d0*vn*nz_
    End If

  End Subroutine reflect_at_surface

  !> Advance every local particle one step against the frozen post-projection U/V/W, apply boundary handling,
  !  migrate, and report counters at the monitor cadence. Called once per step from compute_time_step_RK3
  !  (time_integration.f90) after the final host U/V/W sync. particle_mode==0: classical RK3 on
  !  dx/dt=u_fluid(x); ==1: see advance_particle_inertial.
  Subroutine advance_particles

    Integer(Int32) :: i
    Real(Int64) :: x0, y0, z0, xs, ys, zs
    Real(Int64) :: k1u, k1v, k1w, k2u, k2v, k2w, k3u, k3v, k3w
    Logical :: do_remove, in_gas

    If ( particles_active < 1 ) Return

    Call build_velocity_pads
    If ( particle_mode == 0 .And. n_pad_hist == 0 ) Then
       ! first step (or restart): no history yet, take t^n from the solver's start-of-step copy Uo/Vo/Wo
       !$acc update host(Uo,Vo,Wo)
       Allocate( Upad1(0:nx+1, nyg, 0:nzg+1), Vpad1(0:nxg+1, ny, 0:nzg+1), Wpad1(0:nxg+1, nyg, 0:nz+1) )
       Call pad_field( Uo, nx,  nyg, nzg, .True.,  .False., 1, Upad1 )
       Call pad_field( Vo, nxg, ny,  nzg, .False., .False., 1, Vpad1 )
       Call pad_field( Wo, nxg, nyg, nz,  .False., .True.,  1, Wpad1 )
       n_pad_hist = 1
    End If
    If ( particle_boussinesq_coupling == 1 .And. boussinesq_flag >= 1 ) Then
       !$acc update host(Tscal)
    End If

    n_exit_outflow_local = 0
    n_exit_ids_local = 0

    i = 1
    Do While ( i <= n_particles_local )

       in_gas = particle_free_surface == 1 .And. surf_on
       If ( in_gas ) in_gas = liquid_fraction_at(p_x(i), p_y(i), p_z(i)) < 0.5d0
       If ( sgs_particle_model == 1 .And. .Not. in_gas ) Call advance_sgs_velocity(i)
       xs = p_x(i);  ys = p_y(i);  zs = p_z(i)

       If ( in_gas ) Then
          Call advance_particle_ballistic(i, dt)
       Else If ( particle_mode == 1 .And. particle_free_surface == 1 .And. surf_on ) Then
          Call advance_particle_free_surface(i)
       Else If ( particle_mode == 1 ) Then
          Call advance_particle_inertial(i)
       Else
          x0 = p_x(i);  y0 = p_y(i);  z0 = p_z(i)

          Call interpolate_velocity_t(x0, y0, z0, 1, k1u, k1v, k1w)
          Call interpolate_velocity_t(x0 + 0.5d0*dt*k1u, y0 + 0.5d0*dt*k1v, z0 + 0.5d0*dt*k1w, 2, k2u, k2v, k2w)
          Call interpolate_velocity_t(x0 - dt*k1u + 2d0*dt*k2u, y0 - dt*k1v + 2d0*dt*k2v, z0 - dt*k1w + 2d0*dt*k2w, &
               3, k3u, k3v, k3w)

          ! SGS fluctuation held frozen across the 3 RK evaluations (see advance_sgs_velocity)
          If ( sgs_particle_model == 1 ) Then
             k1u = k1u+p_sgs_u(i);  k1v = k1v+p_sgs_v(i);  k1w = k1w+p_sgs_w(i)
             k2u = k2u+p_sgs_u(i);  k2v = k2v+p_sgs_v(i);  k2w = k2w+p_sgs_w(i)
             k3u = k3u+p_sgs_u(i);  k3v = k3v+p_sgs_v(i);  k3w = k3w+p_sgs_w(i)
          End If

          p_x(i) = x0 + dt/6d0*(k1u + 4d0*k2u + k3u)
          p_y(i) = y0 + dt/6d0*(k1v + 4d0*k2v + k3v)
          p_z(i) = z0 + dt/6d0*(k1w + 4d0*k2w + k3w)
          p_u(i) = k1u;  p_v(i) = k1v;  p_w(i) = k1w
          ! Convective acceleration along the trajectory over this step, central difference of
          ! the RK3 sub-stage velocities at t0 and t0+dt (2nd-order accurate -- see the p_ax
          ! declaration comment). The identical SGS term added to k1/k3 above cancels here.
          p_ax(i) = (k3u-k1u)/dt;  p_ay(i) = (k3v-k1v)/dt;  p_az(i) = (k3w-k1w)/dt
       End If
       p_age(i) = p_age(i) + dt

       ! IBM collision first: it may push the position back to the fluid side before the domain-boundary check
       do_remove = .False.
       If ( ibm_input_mode >= 1 ) do_remove = apply_ibm_collision(i)
       If ( .Not. do_remove .And. apply_particle_bc(i) ) do_remove = .True.
       If ( .Not. do_remove .And. surf_on .And. particle_free_surface == 0 ) Call reflect_at_surface(i, xs, ys, zs)

       If ( do_remove ) Then
          Call remove_particle(i)   ! swaps the last particle into slot i; re-check the same slot
       Else
          i = i + 1
       End If
    End Do

    If ( particle_mode == 0 ) Call rotate_velocity_pads

    Call migrate_particles

    If ( particle_reinit_on_exit == 1 .And. bcx_resolved == 1 ) Call reinject_at_inflow

    If ( Mod(istep, Max(nmonitor,1)) == 0 ) Call report_particle_counts

    If ( ibm_input_mode >= 1 .And. Mod(istep, Max(nmonitor*particle_deposit_freq,1)) == 0 ) &
         Call write_deposit_profile

  End Subroutine advance_particles

  Subroutine migrate_particles

    Call exchange_particles_1d(1)   ! x
    Call exchange_particles_1d(2)   ! z

  End Subroutine migrate_particles

  !> Two-directional particle exchange (Mpi_sendrecv) along one axis. At a true global edge the "missing"
  !  neighbour (MPI_PROC_NULL from x/z_halo_neighbors) is used only when that direction is periodic, where it
  !  is the periodic partner and the coordinate is unwrapped by the domain length at hand-off, so no multi-hop
  !  relay is needed. Non-periodic edge crossings were already resolved (exit/absorb/reflect) by
  !  apply_particle_bc.
  Subroutine exchange_particles_1d(dir)

    Integer(Int32), Intent(In) :: dir

    Integer(Int32) :: up, down
    Integer(Int32) :: i, n_up, n_down, n_recv_up, n_recv_down
    Integer(Int32), Allocatable :: id_up(:), id_down(:), id_ru(:), id_rd(:)
    Real   (Int64), Allocatable :: dat_up(:,:), dat_down(:,:), dat_ru(:,:), dat_rd(:,:)
    Logical :: goes_up, goes_down, is_first_m, is_last_m, periodic
    Integer(Int32) :: partner
    Real   (Int64) :: pos, domain_len, xp_send

    If ( dir == 1 ) Then
       Call x_halo_neighbors(up, down)
       is_first_m = is_first_x_m;  is_last_m = is_last_x_m;  partner = partner_x_m
       periodic = ( bcx_resolved == 0 )
       domain_len = Lxp   ! periodic period (the last cell duplicates the first): Lx - dx
    Else
       Call z_halo_neighbors(up, down)
       is_first_m = is_first_z_m;  is_last_m = is_last_z_m;  partner = partner_z_m
       periodic = ( bcz_resolved == 0 )
       domain_len = Lzp   ! periodic period: Lz - dz
    End If
    If ( is_last_m  .And. periodic ) up   = partner
    If ( is_first_m .And. periodic ) down = partner

    Allocate ( id_up(Max(n_particles_local,1)), id_down(Max(n_particles_local,1)) )
    Allocate ( dat_up(10,Max(n_particles_local,1)), dat_down(10,Max(n_particles_local,1)) )
    n_up = 0;  n_down = 0

    i = 1
    Do While ( i <= n_particles_local )
       If ( dir == 1 ) Then
          pos = p_x(i)
       Else
          pos = p_z(i)
       End If

       If ( is_last_m ) Then
          goes_up = ( periodic .And. pos >= x_edge_lo(dir) + domain_len )
       Else
          goes_up = ( pos >= xg_edge_hi(dir) )
       End If
       If ( is_first_m ) Then
          goes_down = ( periodic .And. pos < x_edge_lo(dir) )
       Else
          goes_down = ( pos < xg_edge_lo(dir) )
       End If

       If ( goes_up ) Then
          n_up = n_up + 1
          xp_send = pos
          If ( is_last_m ) xp_send = xp_send - domain_len   ! unwrap on hand-off to the periodic partner
          Call pack_particle(i, dir, xp_send, id_up(n_up), dat_up(:,n_up))
          Call remove_particle(i)
       Else If ( goes_down ) Then
          n_down = n_down + 1
          xp_send = pos
          If ( is_first_m ) xp_send = xp_send + domain_len   ! unwrap on hand-off to the periodic partner
          Call pack_particle(i, dir, xp_send, id_down(n_down), dat_down(:,n_down))
          Call remove_particle(i)
       Else
          i = i + 1
       End If
    End Do

    n_recv_down = 0
    Call Mpi_sendrecv(n_up,   1, MPI_INTEGER, up,   200, n_recv_down, 1, MPI_INTEGER, down, 200, MPI_COMM_WORLD, istat, ierr)
    Allocate ( id_rd(Max(n_recv_down,1)), dat_rd(10,Max(n_recv_down,1)) )
    Call Mpi_sendrecv(id_up,  n_up,   MPI_INTEGER, up, 201, id_rd,  n_recv_down,   MPI_INTEGER, down, 201, &
         MPI_COMM_WORLD, istat, ierr)
    Call Mpi_sendrecv(dat_up, 10*n_up, Mpi_real8,   up, 202, dat_rd, 10*n_recv_down, Mpi_real8,   down, 202, &
         MPI_COMM_WORLD, istat, ierr)

    n_recv_up = 0
    Call Mpi_sendrecv(n_down,   1, MPI_INTEGER, down, 203, n_recv_up, 1, MPI_INTEGER, up, 203, MPI_COMM_WORLD, istat, ierr)
    Allocate ( id_ru(Max(n_recv_up,1)), dat_ru(10,Max(n_recv_up,1)) )
    Call Mpi_sendrecv(id_down,  n_down,   MPI_INTEGER, down, 204, id_ru,  n_recv_up,   MPI_INTEGER, up, 204, &
         MPI_COMM_WORLD, istat, ierr)
    Call Mpi_sendrecv(dat_down, 10*n_down, Mpi_real8,   down, 205, dat_ru, 10*n_recv_up, Mpi_real8,   up, 205, &
         MPI_COMM_WORLD, istat, ierr)

    Do i = 1, n_recv_down
       Call unpack_particle(id_rd(i), dat_rd(:,i))
    End Do
    Do i = 1, n_recv_up
       Call unpack_particle(id_ru(i), dat_ru(:,i))
    End Do

    Deallocate ( id_up, id_down, dat_up, dat_down, id_rd, id_ru, dat_rd, dat_ru )

  End Subroutine exchange_particles_1d

  !> This rank's ordinary-interior-neighbour ownership bound on axis dir (1=x,2=z), from
  !  the cell-centre ghost arrays (xg/zg) -- see owns_particle for why xg/zg, not x/z.
  Real(Int64) Function xg_edge_lo(dir) Result(v)
    Integer(Int32), Intent(In) :: dir
    If ( dir == 1 ) Then;  v = xg(2);  Else;  v = zg(2);  End If
  End Function xg_edge_lo

  Real(Int64) Function xg_edge_hi(dir) Result(v)
    Integer(Int32), Intent(In) :: dir
    If ( dir == 1 ) Then;  v = xg(nxg);  Else;  v = zg(nzg);  End If
  End Function xg_edge_hi

  !> The true global domain edge on axis dir (1=x,2=z) -- only consulted on is_first/is_last.
  Real(Int64) Function x_edge_lo(dir) Result(v)
    Integer(Int32), Intent(In) :: dir
    If ( dir == 1 ) Then;  v = x_global(1);  Else;  v = z_global(1);  End If
  End Function x_edge_lo

  Subroutine pack_particle(i, dir, pos_send, id_out, dat_out)
    Integer(Int32), Intent(In)  :: i, dir
    Real   (Int64), Intent(In)  :: pos_send
    Integer(Int32), Intent(Out) :: id_out
    Real   (Int64), Intent(Out) :: dat_out(10)
    id_out = p_id(i)
    dat_out(1) = p_x(i);  dat_out(2) = p_y(i);  dat_out(3) = p_z(i)
    dat_out(4) = p_u(i);  dat_out(5) = p_v(i);  dat_out(6) = p_w(i)
    dat_out(7) = p_age(i)
    dat_out(8) = p_ax(i);  dat_out(9) = p_ay(i);  dat_out(10) = p_az(i)
    If ( dir == 1 ) Then
       dat_out(1) = pos_send
    Else
       dat_out(3) = pos_send
    End If
  End Subroutine pack_particle

  Subroutine unpack_particle(id_in, dat_in)
    Integer(Int32), Intent(In) :: id_in
    Real   (Int64), Intent(In) :: dat_in(10)
    Call ensure_capacity(n_particles_local + 1)
    n_particles_local = n_particles_local + 1
    p_id (n_particles_local) = id_in
    p_x  (n_particles_local) = dat_in(1)
    p_y  (n_particles_local) = dat_in(2)
    p_z  (n_particles_local) = dat_in(3)
    p_u  (n_particles_local) = dat_in(4)
    p_v  (n_particles_local) = dat_in(5)
    p_w  (n_particles_local) = dat_in(6)
    p_age(n_particles_local) = dat_in(7)
    p_ax (n_particles_local) = dat_in(8)
    p_ay (n_particles_local) = dat_in(9)
    p_az (n_particles_local) = dat_in(10)
    ! SGS fluctuation state is not carried across migration (documented simplification --
    ! the well-mixed model's timescale T_L is normally short compared to a full-domain
    ! transit, so restarting it at 0 on migration has limited practical impact)
    If ( sgs_particle_model == 1 ) Then
       p_sgs_u(n_particles_local) = 0d0
       p_sgs_v(n_particles_local) = 0d0
       p_sgs_w(n_particles_local) = 0d0
    End If
  End Subroutine unpack_particle

  !> Remember the ID of a particle that left through the outflow face this step
  Subroutine record_exit_id(id)

    Integer(Int32), Intent(In) :: id
    Integer(Int32), Allocatable :: tmp(:)

    If ( .Not. Allocated(exit_ids_local) ) Allocate( exit_ids_local(64) )
    If ( n_exit_ids_local >= Size(exit_ids_local) ) Then
       Allocate( tmp(2*Size(exit_ids_local)) )
       tmp(1:n_exit_ids_local) = exit_ids_local(1:n_exit_ids_local)
       Call Move_Alloc(tmp, exit_ids_local)
    End If
    n_exit_ids_local = n_exit_ids_local + 1
    exit_ids_local(n_exit_ids_local) = id

  End Subroutine record_exit_id

  !> 31-bit integer avalanche hash (xorshift-multiply), Int64 arithmetic without overflow
  Elemental Function mix31(h0) Result(h)

    Integer(Int64), Intent(In) :: h0
    Integer(Int64) :: h
    Integer(Int64), Parameter :: m31 = 2147483647_Int64, c = 73244475_Int64

    h = Ieor(h0, Ishft(h0, -16))
    h = Iand(h*c, m31)
    h = Ieor(h, Ishft(h, -16))
    h = Iand(h*c, m31)
    h = Ieor(h, Ishft(h, -16))

  End Function mix31

  !> Uniform (0,1) draws that depend only on (id, salt): Park-Miller minimal standard generator seeded from a
  !  mix of the two, in Int64 arithmetic without overflow, so a seeded or reinjected particle's position is
  !  the same for every rank layout and every compiler (Fortran's Random_Number is not: gfortran and nvfortran
  !  give different streams)
  Subroutine id_uniform(id, salt, r1, r2, r3)

    Integer(Int32), Intent(In)  :: id, salt
    Real   (Int64), Intent(Out) :: r1, r2
    Real   (Int64), Intent(Out), Optional :: r3
    Integer(Int64), Parameter :: m = 2147483647_Int64
    Integer(Int64) :: st
    Integer(Int32) :: k

    ! the hash makes the start state nonlinear in (id, salt); a linear start would make every draw a rank-1 lattice in id
    ! and a different salt only a translation of it
    st = Mod( mix31( Ieor( mix31( Iand(Int(salt,Int64), m) ), Iand(Int(id,Int64)+1_Int64, m) ) ), m )
    If ( st <= 0_Int64 ) st = st + m - 1_Int64
    Do k = 1, 6                                   ! warm up: neighbouring IDs give unrelated first draws
       st = Mod( 48271_Int64*st, m )
    End Do
    st = Mod( 48271_Int64*st, m );  r1 = Real(st,Int64) / Real(m,Int64)
    st = Mod( 48271_Int64*st, m );  r2 = Real(st,Int64) / Real(m,Int64)
    If ( Present(r3) ) Then
       st = Mod( 48271_Int64*st, m );  r3 = Real(st,Int64) / Real(m,Int64)
    End If

  End Subroutine id_uniform

  !> Replace particles that exited through the outflow face (particle_reinit_on_exit==1) by fresh ones at the
  !  inflow, at a hash-determined (y,z) with zero velocity. Collective: every rank takes part in the gather.
  Subroutine reinject_at_inflow

    Integer(Int32), Allocatable :: counts(:), displs(:), all_ids(:)
    Integer(Int32) :: total, i, j, new_id, tmpid
    Real   (Int64) :: eps, xp, yp, zp, r1, r2

    Allocate( counts(0:nprocs-1), displs(0:nprocs-1) )
    Call Mpi_allgather(n_exit_ids_local, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    total = Sum(counts)
    If ( total == 0 ) Then
       Deallocate( counts, displs )
       Return
    End If
    displs(0) = 0
    Do i = 1, nprocs-1
       displs(i) = displs(i-1) + counts(i-1)
    End Do
    Allocate( all_ids(total) )
    If ( .Not. Allocated(exit_ids_local) ) Allocate( exit_ids_local(1) )
    Call Mpi_allgatherv(exit_ids_local, n_exit_ids_local, MPI_INTEGER, all_ids, counts, displs, MPI_INTEGER, MPI_COMM_WORLD, ierr)

    ! sort ascending (insertion sort: only the few particles that left this step)
    Do i = 2, total
       tmpid = all_ids(i)
       j = i - 1
       Do While ( j >= 1 )
          If ( all_ids(j) <= tmpid ) Exit
          all_ids(j+1) = all_ids(j)
          j = j - 1
       End Do
       all_ids(j+1) = tmpid
    End Do

    eps = 1d-6 * (x_global(2) - x_global(1))
    xp  = x_global(1) + eps
    Do i = 1, total
       new_id = next_particle_id + i - 1
       Call id_uniform(new_id, 1, r1, r2)
       yp = particle_seed_ymin + r1*(particle_seed_ymax - particle_seed_ymin)
       zp = z_global(1) + r2*Merge(Lzp, z_global(nz_global) - z_global(1), bcz_resolved == 0)
       If ( owns_particle(xp, zp) ) Then
          Call ensure_capacity(n_particles_local + 1)
          n_particles_local = n_particles_local + 1
          p_id (n_particles_local) = new_id
          p_x  (n_particles_local) = xp
          p_y  (n_particles_local) = yp
          p_z  (n_particles_local) = zp
          p_u  (n_particles_local) = 0d0
          p_v  (n_particles_local) = 0d0
          p_w  (n_particles_local) = 0d0
          p_ax (n_particles_local) = 0d0
          p_ay (n_particles_local) = 0d0
          p_az (n_particles_local) = 0d0
          p_age(n_particles_local) = 0d0
          If ( sgs_particle_model == 1 ) Then
             p_sgs_u(n_particles_local) = 0d0
             p_sgs_v(n_particles_local) = 0d0
             p_sgs_w(n_particles_local) = 0d0
          End If
          n_reinjected_local = n_reinjected_local + 1
       End If
    End Do
    next_particle_id = next_particle_id + total

    Deallocate( counts, displs, all_ids )

  End Subroutine reinject_at_inflow

  !> Reduce per-rank event counters (global sums) and append one row to fields/particle_count.dat
  !  (istep,t,exited,deposited,reinjected,active), then reset the running totals
  Subroutine report_particle_counts

    Integer(Int64) :: local_buf(4), global_buf(4)
    Integer(Int32) :: funit
    Logical :: dir_exists, file_exists

    local_buf = (/ n_exited_local, n_deposited_local, n_reinjected_local, Int(n_particles_local, Int64) /)
    Call MPI_Reduce(local_buf, global_buf, 4, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)

    If ( myid == 0 ) Then
       Inquire(file='fields/.', exist=dir_exists)
       If ( .Not. dir_exists ) Call system('mkdir -p fields/')

       Inquire(file='fields/particle_count.dat', exist=file_exists)
       Open(newunit=funit, file='fields/particle_count.dat', status='unknown', &
            position='append', action='write')
       If ( .Not. file_exists ) Then
          Write(funit,'(A)') 'istep,t,exited,deposited,reinjected,active'
       End If
       Write(funit,'(I10,A,ES14.6,A,I10,A,I10,A,I10,A,I12)') istep, ',', t, ',', &
            global_buf(1), ',', global_buf(2), ',', global_buf(3), ',', global_buf(4)
       Close(funit)
    End If

    n_exited_local = 0;  n_deposited_local = 0;  n_reinjected_local = 0

  End Subroutine report_particle_counts

  !> Sum every rank's particle_deposit_x (each rank only ever populated indices in its own
  !  owned x-range, so the sum has no double-counting) and append one row to
  !  particle_deposit_file: istep, t, then nxg_global deposit counts since the last write.
  Subroutine write_deposit_profile

    Real(Int64), Allocatable :: global_x(:)
    Integer(Int32) :: funit, k
    Logical :: file_exists

    Allocate ( global_x(nxg_global) )
    Call MPI_Reduce(particle_deposit_x, global_x, nxg_global, Mpi_real8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)

    If ( myid == 0 ) Then
       Inquire(file=Trim(particle_deposit_file), exist=file_exists)
       Open(newunit=funit, file=Trim(particle_deposit_file), status='unknown', &
            position='append', action='write')
       If ( .Not. file_exists ) Then
          Write(funit,'(A)') 'istep,t,deposit_count_per_x_cell...'
       End If
       Write(funit,'(I10,A,ES14.6,999999(A,ES14.6))') istep, ',', t, (',', global_x(k), k=1,nxg_global)
       Close(funit)
    End If

    particle_deposit_x = 0d0
    Deallocate ( global_x )

  End Subroutine write_deposit_profile

  !> Rank-0 gather of every particle's (id) and (x,y,z,u,v,w,ax,ay,az,age) into flat arrays, shared by
  !  write_particle_restart and write_particle_snapshot. On return, id_all/ dat_all are allocated and
  !  populated on EVERY rank the same way write_particle_restart always did (harmless on non-root ranks:
  !  Mpi_gatherv only reads counts/displs at the root) -- total is 0 (and the arrays size-1 placeholders) on
  !  non-root ranks.
  Subroutine gather_all_particles(id_all, dat_all, total)

    Integer(Int32), Allocatable, Intent(Out) :: id_all(:)
    Real   (Int64), Allocatable, Intent(Out) :: dat_all(:)
    Integer(Int32), Intent(Out) :: total

    Integer(Int32) :: counts(0:nprocs-1), displs(0:nprocs-1), rcounts(0:nprocs-1), rdispls(0:nprocs-1)
    Integer(Int32) :: r, i
    Real(Int64), Allocatable :: dat_local(:)

    Call Mpi_gather(n_particles_local, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    total = 0
    If ( myid == 0 ) Then
       displs(0) = 0
       Do r = 1, nprocs-1
          displs(r) = displs(r-1) + counts(r-1)
       End Do
       total = Sum(counts)
       rcounts = counts * 10
       rdispls = displs * 10
    End If
    Allocate ( id_all(Max(total,1)), dat_all(Max(total*10,1)) )

    Allocate ( dat_local(10*Max(n_particles_local,1)) )
    Do i = 1, n_particles_local
       dat_local(10*(i-1)+1) = p_x(i);   dat_local(10*(i-1)+2) = p_y(i);   dat_local(10*(i-1)+3) = p_z(i)
       dat_local(10*(i-1)+4) = p_u(i);   dat_local(10*(i-1)+5) = p_v(i);   dat_local(10*(i-1)+6) = p_w(i)
       dat_local(10*(i-1)+7) = p_ax(i);  dat_local(10*(i-1)+8) = p_ay(i);  dat_local(10*(i-1)+9) = p_az(i)
       dat_local(10*(i-1)+10) = p_age(i)
    End Do

    Call Mpi_gatherv(p_id,      n_particles_local,    MPI_INTEGER, id_all,  counts,  displs,  MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    Call Mpi_gatherv(dat_local, 10*n_particles_local, Mpi_real8,   dat_all, rcounts, rdispls, Mpi_real8,   0, MPI_COMM_WORLD, ierr)

    Deallocate ( dat_local )

  End Subroutine gather_all_particles

  !> Write a flat particle-restart file (rank-0 gather): a global count header, then (id,
  !  x,y,z,u,v,w,ax,ay,az,age) records. Overwrites particle_restart_file on every call (latest state for hot
  !  restart; the time series is write_particle_snapshot). Called from output_data at the field-snapshot
  !  cadence.
  Subroutine write_particle_restart

    Integer(Int32) :: total, funit
    Integer(Int32), Allocatable :: id_all(:)
    Real   (Int64), Allocatable :: dat_all(:)

    If ( particles_active < 1 ) Return

    Call gather_all_particles(id_all, dat_all, total)

    If ( myid == 0 ) Then
       Open(newunit=funit, file=Trim(particle_restart_file), access='stream', form='unformatted', status='replace')
       Write(funit) total
       If ( total > 0 ) Then
          Write(funit) id_all(1:total)
          Write(funit) dat_all(1:10*total)
       End If
       Close(funit)
    End If

    Deallocate ( id_all, dat_all )

  End Subroutine write_particle_restart

  !> Write a timestamped particle snapshot for visualization (same (id,x,y,z,u,v,w,ax,ay,az, age) binary
  !  layout as write_particle_restart, but to fname -- normally 'fields/<fileout> _particles.<istep>', one
  !  file per saved step, called from output_data alongside the main field snapshot so
  !  postProcessing/generate_particles_xmf.py can build a ParaView time series that scrubs together with the
  !  field snapshots' own XDMF timeline).
  Subroutine write_particle_snapshot(fname)

    Character(*), Intent(In) :: fname

    Integer(Int32) :: total, funit
    Integer(Int32), Allocatable :: id_all(:)
    Real   (Int64), Allocatable :: dat_all(:)

    If ( particles_active < 1 ) Return

    Call gather_all_particles(id_all, dat_all, total)

    If ( myid == 0 ) Then
       Open(newunit=funit, file=Trim(fname), access='stream', form='unformatted', status='replace')
       Write(funit) total
       If ( total > 0 ) Then
          Write(funit) id_all(1:total)
          Write(funit) dat_all(1:10*total)
       End If
       Close(funit)
    End If

    Deallocate ( id_all, dat_all )

  End Subroutine write_particle_snapshot

  !> Read the particle-restart file (if present) and redistribute every record to whichever
  !  rank owns it now (owns_particle), independent of p_row/p_col matching the writing run.
  !  loaded=.False. (no file found) tells setup_particles to seed fresh particles instead.
  Subroutine read_particle_restart(loaded)

    Logical, Intent(Out) :: loaded

    Logical :: file_exists
    Integer(Int32) :: total, funit, i
    Integer(Int32), Allocatable :: id_all(:)
    Real   (Int64), Allocatable :: dat_all(:)
    Real   (Int64) :: xp, zp

    file_exists = .False.
    If ( myid == 0 ) Inquire(file=Trim(particle_restart_file), exist=file_exists)
    Call Mpi_bcast(file_exists, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)

    loaded = .False.
    If ( .Not. file_exists ) Then
       If ( myid == 0 ) Write(*,'(A)') ' particles: no restart file found, seeding fresh particles instead'
       Return
    End If

    total = 0
    If ( myid == 0 ) Then
       Open(newunit=funit, file=Trim(particle_restart_file), access='stream', form='unformatted', status='old', action='read')
       Read(funit) total
    End If
    Call Mpi_bcast(total, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    Allocate ( id_all(Max(total,1)), dat_all(Max(total*10,1)) )
    If ( myid == 0 .And. total > 0 ) Then
       Read(funit) id_all(1:total)
       Read(funit) dat_all(1:10*total)
    End If
    If ( myid == 0 ) Close(funit)

    If ( total > 0 ) Then
       Call Mpi_bcast(id_all,  total,    MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       Call Mpi_bcast(dat_all, 10*total, Mpi_real8,   0, MPI_COMM_WORLD, ierr)
    End If

    Do i = 1, total
       xp = dat_all(10*(i-1)+1);  zp = dat_all(10*(i-1)+3)
       If ( owns_particle(xp, zp) ) Then
          Call ensure_capacity(n_particles_local + 1)
          n_particles_local = n_particles_local + 1
          p_id (n_particles_local) = id_all(i)
          p_x  (n_particles_local) = dat_all(10*(i-1)+1)
          p_y  (n_particles_local) = dat_all(10*(i-1)+2)
          p_z  (n_particles_local) = dat_all(10*(i-1)+3)
          p_u  (n_particles_local) = dat_all(10*(i-1)+4)
          p_v  (n_particles_local) = dat_all(10*(i-1)+5)
          p_w  (n_particles_local) = dat_all(10*(i-1)+6)
          p_ax (n_particles_local) = dat_all(10*(i-1)+7)
          p_ay (n_particles_local) = dat_all(10*(i-1)+8)
          p_az (n_particles_local) = dat_all(10*(i-1)+9)
          p_age(n_particles_local) = dat_all(10*(i-1)+10)
          If ( sgs_particle_model == 1 ) Then
             p_sgs_u(n_particles_local) = 0d0
             p_sgs_v(n_particles_local) = 0d0
             p_sgs_w(n_particles_local) = 0d0
          End If
       End If
    End Do

    If ( total > 0 ) next_particle_id = Max( next_particle_id, MaxVal(id_all(1:total)) + 1 )

    Deallocate ( id_all, dat_all )
    loaded = .True.
    If ( myid == 0 ) Write(*,'(A,I8,A)') ' particles: loaded ', total, ' particles from restart file'

  End Subroutine read_particle_restart

End Module particles
