!     Wall-model stress on the staircase faces of an immersed body
Module ibm_stress

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi
  Use ieee_arithmetic, Only : ieee_value, ieee_quiet_nan
  Use wallmodel, Only : solve_u_tau_reichardt, solve_u_tau_rough, kappa_wm
  Use input_output, Only : write_distributed_field_block, read_distributed_field_block
  Use boundary_conditions, Only : update_ghost_interior_planes, update_ghost_interior_planes_x, &
                                  apply_periodic_bc_x, apply_periodic_bc_z
  Use ibm, Only : dup_cell_flags, ibm_wm_sample, ibm_E, phie, xe, xge, ze, zge, Uext, Vext, Wext, stencil_out, &
                  ext_fx_lo, ext_fx_hi, ext_cx_lo, ext_cx_hi, ext_fz_lo, ext_fz_hi, ext_cz_lo, ext_cz_hi, &
                  compute_normal_at_cc, find_stencil_u, find_stencil_v, find_stencil_w, trilinear_weights_u, &
                  trilinear_weights_v, trilinear_weights_w, trilinear_interp, ibm_fill_ext_uvw

  Implicit None

  ! Kinematic momentum flux through an edge between a fluid and a closed face, replacing the viscous stencil
  ! flux. Last index: U faces (y-lo, y-hi, z-lo, z-hi), V (x-lo, x-hi, z-lo, z-hi), W (x-lo, x-hi, y-lo,
  ! y-hi); ovr_none = no override
  Real(Int64), Parameter :: ovr_none = Huge(1d0)
  Real(Int64), Allocatable, Dimension(:,:,:,:) :: ovr_u, ovr_v, ovr_w
  Real(Int64), Allocatable, Dimension(:,:,:)   :: nu_const

  ! Column-integrated wall-stress dump (ibm_tau_nsampling / ibm_tau_interval), forces on the body per interior
  ! (x,z) column (kinematic, m^4/s^2): fields 1-3 = applied wall-model shear, 4-6 = staircase pressure, 7-9 =
  ! velocity sampled ibm_wm_dm from the surface along its normal (wall-cell area weighted). Same evaluation
  ! as ibm_stair_forces, so the column sums of 1-3 and 4-6 are (Fx,Fy,Fz)_visc and _pres of ibm_forces.csv.
  ! Static fields (_geom.bin, NGEO): tread area, riser area, y of the highest tread with fluid above (-1e30 if
  ! none), area-weighted unit normal (3), true surface area, sampling distance, fraction with a fluid stencil
  Integer(Int32), Parameter :: NTAU = 9, NGEO = 9
  Integer(Int32) :: tau_funit = -1, tau_nwrit = 0
  Real(Int64)    :: tau_tnext = 0d0
  Real(Int64), Allocatable, Dimension(:,:,:) :: tau_col

  ! Near-wall fluid cells (a solid face-neighbour), ordered by column: wc_cs/wc_ce = first/last entry of column
  ! (i,k), empty when wc_ce < wc_cs. Per cell: indices, unit normal grad(phi), share of the true surface
  ! A = sum over its closed faces of A_f |n_d| with n the normal at that face (exact over a staircase period
  ! of a plane), distance of the sample point from the surface, solid id, and the U/V/W stencil anchors and
  ! weights at the sample point; wc_ok = 0: no fluid stencil within reach, the cell-centre velocity at
  ! distance phi is sampled instead. wc_us = sampled velocity, wc_tau = log-law shear on the wall (kinematic,
  ! along the tangential wc_us)
  Integer(Int32) :: n_wc = 0
  Integer(Int32), Allocatable :: wc_idx(:,:), wc_img(:,:,:), wc_oid(:), wc_ok(:), wc_cs(:,:), wc_ce(:,:)
  Real(Int64),    Allocatable :: wc_nrm(:,:), wc_area(:), wc_d(:), wc_wgt(:,:,:), wc_us(:,:), wc_tau(:,:)

  ! ibm_wm_mode = 1: wc_fa = shear force tau*A applied on the body by each wall cell (0 for a component without
  ! a usable face), wc_no = number of its faces per component that are open and solved (not a domain-boundary
  ! face of a non-periodic axis), gwm_* = its share per such face, fwm_* = the resulting momentum source of U, V, W
  ! (kinematic, per unit volume); the closed-edge overrides are 0, set once (ovr_static)
  Real(Int64), Allocatable :: wc_fa(:,:), wc_no(:,:), wc_uf(:,:)
  ! ibm_wm_slip = 1: wc_dv = control volume of each of the cell's faces (-x,+x,-y,+y,-z,+z) when it is a closed
  ! stair face inside the arrays, else 0; dsl_* = right-hand side minus forcing on the closed faces (the momentum the
  ! stage zeroing deletes); wc_fs = its tangential part returned to the cell (force on the fluid)
  Real(Int64), Allocatable :: wc_dv(:,:), wc_fs(:,:)
  Real(Int64), Allocatable, Dimension(:,:,:) :: dsl_u, dsl_v, dsl_w
  Logical :: wc_uf_seeded = .False.
  Real(Int64), Allocatable, Dimension(:,:,:) :: fwm_u, fwm_v, fwm_w, gwm_x, gwm_y, gwm_z
  Logical :: ovr_static = .False.

Contains

  !> Allocate the override arrays: full size when the stress is used, one element otherwise (the viscous
  !  kernels always list them); nu_const is the single-phase kinematic viscosity
  Subroutine ibm_stress_init(full)

    Logical, Intent(In) :: full

    If ( Allocated(ovr_u) ) Then
       !$acc exit data delete(ovr_u,ovr_v,ovr_w,nu_const,fwm_u,fwm_v,fwm_w,gwm_x,gwm_y,gwm_z,dsl_u,dsl_v,dsl_w)
       Deallocate( ovr_u, ovr_v, ovr_w, nu_const, fwm_u, fwm_v, fwm_w, gwm_x, gwm_y, gwm_z, dsl_u, dsl_v, dsl_w )
    End If
    If ( full .And. ibm_wm_slip == 1 ) Then
       Allocate( dsl_u(nx,nyg,nzg), dsl_v(nxg,ny,nzg), dsl_w(nxg,nyg,nz) )
    Else
       Allocate( dsl_u(1,1,1), dsl_v(1,1,1), dsl_w(1,1,1) )
    End If
    dsl_u = 0d0;  dsl_v = 0d0;  dsl_w = 0d0
    !$acc enter data copyin(dsl_u,dsl_v,dsl_w)
    If ( full .And. ibm_wm_mode == 1 ) Then
       Allocate( fwm_u(nx,nyg,nzg), fwm_v(nxg,ny,nzg), fwm_w(nxg,nyg,nz) )
       Allocate( gwm_x(nxg,nyg,nzg), gwm_y(nxg,nyg,nzg), gwm_z(nxg,nyg,nzg) )
    Else
       Allocate( fwm_u(1,1,1), fwm_v(1,1,1), fwm_w(1,1,1), gwm_x(1,1,1), gwm_y(1,1,1), gwm_z(1,1,1) )
    End If
    fwm_u = 0d0;  fwm_v = 0d0;  fwm_w = 0d0;  gwm_x = 0d0;  gwm_y = 0d0;  gwm_z = 0d0
    If ( full .And. ibm_wm_mode == 1 .And. ibm_wm_Tf_fac > 0d0 ) snapshot_sidecar_hook => ibm_write_filter_state
    !$acc enter data copyin(fwm_u,fwm_v,fwm_w,gwm_x,gwm_y,gwm_z)
    If ( full ) Then
       Allocate( ovr_u(nx,nyg,nzg,4), ovr_v(nxg,ny,nzg,4), ovr_w(nxg,nyg,nz,4), nu_const(nxg,nyg,nzg) )
    Else
       Allocate( ovr_u(1,1,1,4), ovr_v(1,1,1,4), ovr_w(1,1,1,4), nu_const(1,1,1) )
    End If
    ovr_u = ovr_none;  ovr_v = ovr_none;  ovr_w = ovr_none;  nu_const = nu
    !$acc enter data copyin(ovr_u,ovr_v,ovr_w,nu_const)

  End Subroutine ibm_stress_init


  !> Log-law wall shear at distance d from the closed face along the tangential velocity (ua along the
  !  component, ub the other); sg = +1 if the closed face is on the low side, -1 on the high side
  Function wall_flux(ua, ub, d, nul, oid, sg) Result(f)
    !$acc routine seq

    Real(Int64),    Intent(In) :: ua, ub, d, nul, sg
    Integer(Int32), Intent(In) :: oid
    Real(Int64) :: f, ut, um

    um = Sqrt(ua*ua + ub*ub)
    f = 0d0
    If ( um == 0d0 ) Return
    If ( ibm_z0(oid) > 0d0 ) Then
       Call solve_u_tau_rough(um, d, ibm_z0(oid), ut)
    Else
       Call solve_u_tau_reichardt(um, d, nul, ut)
    End If
    f = sg*ut*ut*ua/um

  End Function wall_flux


  Pure Function solid_id(ob, i, j, k) Result(oid)
    !$acc routine seq

    Real(Int64),    Intent(In) :: ob(nxg,nyg,nzg)
    Integer(Int32), Intent(In) :: i, j, k
    Integer(Int32) :: oid

    oid = Min(Max(Nint(ob(i,j,k)), 0), max_ibm_objects)

  End Function solid_id


  !> Mean of the open faces among four (mask 1 = open); 0 when all four are closed
  Pure Function open_mean4(f1, f2, f3, f4, m1, m2, m3, m4) Result(f)
    !$acc routine seq

    Real(Int64), Intent(In) :: f1, f2, f3, f4, m1, m2, m3, m4
    Real(Int64) :: f, n

    n = m1 + m2 + m3 + m4
    f = 0d0
    If ( n > 0.5d0 ) f = ( m1*f1 + m2*f2 + m3*f3 + m4*f4 )/n

  End Function open_mean4


  !> Roughness id of the closed face between two cells: that of the solid cell (phi < 0), the larger one when
  !  both are solid
  Pure Function face_id(ph, ob, i1, j1, k1, i2, j2, k2) Result(oid)
    !$acc routine seq

    Real(Int64),    Intent(In) :: ph(nxg,nyg,nzg), ob(nxg,nyg,nzg)
    Integer(Int32), Intent(In) :: i1, j1, k1, i2, j2, k2
    Integer(Int32) :: oid

    oid = 0
    If ( ph(i1,j1,k1) < 0d0 ) oid = solid_id(ob, i1, j1, k1)
    If ( ph(i2,j2,k2) < 0d0 ) oid = Max( oid, solid_id(ob, i2, j2, k2) )

  End Function face_id


  !> Pressure on the closed face of fluid cell (i,j,k) towards de: linear extrapolation from the cell and the
  !  fluid cell behind it, the cell value when that one is solid
  Pure Function stair_face_p(pp, ph, i, j, k, de) Result(pf)
    !$acc routine seq

    Real(Int64),    Intent(In) :: pp(nxg,nyg,nzg), ph(nxg,nyg,nzg)
    Integer(Int32), Intent(In) :: i, j, k, de(3)
    Real(Int64) :: pf

    pf = pp(i,j,k)
    If ( ph(i-de(1),j-de(2),k-de(3)) >= 0d0 ) pf = pf + 0.5d0*( pf - pp(i-de(1),j-de(2),k-de(3)) )

  End Function stair_face_p


  !> Set the flux overrides from the current velocity. mu, mv, mw: 1 (open) / 0 (closed) face masks; nu_cell:
  !  kinematic viscosity at cell centres, <= 0 where the wall model is off. Domain-wall rows stay with the
  !  flat-wall model.
  Subroutine ibm_stress_update(U, V, W, mu, mv, mw, nu_cell)

    Real(Int64), Intent(In) :: U(nx,nyg,nzg), V(nxg,ny,nzg), W(nxg,nyg,nz)
    Real(Int64), Intent(In) :: mu(nx,nyg,nzg), mv(nxg,ny,nzg), mw(nxg,nyg,nz), nu_cell(nxg,nyg,nzg)

    Integer(Int32) :: i, j, k
    Real(Int64) :: nul, ua, ub, wsc

    If ( ibm_wm_mode == 1 ) Then
       Call ibm_wall_force(U, V, W, mu, mv, mw)
       If ( ovr_static ) Return
    End If
    ! ibm_wm_mode = 1: the same closed edges, flux 0 (the shear enters as fwm_*)
    wsc = Merge(0d0, 1d0, ibm_wm_mode == 1)
    ovr_static = ( ibm_wm_mode == 1 )

    !$acc kernels present(ovr_u,ovr_v,ovr_w)
    ovr_u = ovr_none;  ovr_v = ovr_none;  ovr_w = ovr_none
    !$acc end kernels

    !$acc parallel loop collapse(3) private(nul,ua,ub) present(U,V,W,mu,mv,mw,nu_cell,ovr_u,phi,ibm_obj_id,y,yg,z,zg)
    Do k = 2, nzg-1
       Do j = 2, nyg-1
          Do i = 2, nx-1
             If ( mu(i,j,k) < 0.5d0 ) Cycle
             nul = Min(nu_cell(i,j,k), nu_cell(i+1,j,k))
             If ( nul <= 0d0 ) Cycle
             ua = U(i,j,k)
             ub = open_mean4( W(i,j,k-1), W(i,j,k), W(i+1,j,k-1), W(i+1,j,k), mw(i,j,k-1), mw(i,j,k), mw(i+1,j,k-1), mw(i+1,j,k) )
             If ( j-1 >= 2 ) Then;  If ( mu(i,j-1,k) < 0.5d0 ) &
                ovr_u(i,j,k,1) = wsc*wall_flux(ua, ub, yg(j) - y(j-1), nul, &
                    face_id(phi, ibm_obj_id, i,j-1,k, i+1,j-1,k), 1d0);  End If
             If ( j+1 <= nyg-1 ) Then;  If ( mu(i,j+1,k) < 0.5d0 ) &
                ovr_u(i,j,k,2) = wsc*wall_flux(ua, ub, y(j) - yg(j), nul, &
                    face_id(phi, ibm_obj_id, i,j+1,k, i+1,j+1,k), -1d0);  End If
             ub = open_mean4( V(i,j-1,k), V(i,j,k), V(i+1,j-1,k), V(i+1,j,k), mv(i,j-1,k), mv(i,j,k), mv(i+1,j-1,k), mv(i+1,j,k) )
             If ( mu(i,j,k-1) < 0.5d0 ) ovr_u(i,j,k,3) = wsc*wall_flux(ua, ub, zg(k) - z(k-1), nul, &
                face_id(phi, ibm_obj_id, i,j,k-1, i+1,j,k-1), 1d0)
             If ( mu(i,j,k+1) < 0.5d0 ) ovr_u(i,j,k,4) = wsc*wall_flux(ua, ub, z(k) - zg(k), nul, &
                face_id(phi, ibm_obj_id, i,j,k+1, i+1,j,k+1), -1d0)
          End Do
       End Do
    End Do

    !$acc parallel loop collapse(3) private(nul,ua,ub) present(U,V,W,mu,mv,mw,nu_cell,ovr_v,phi,ibm_obj_id,x,xg,z,zg)
    Do k = 2, nzg-1
       Do j = 2, ny-1
          Do i = 2, nxg-1
             If ( mv(i,j,k) < 0.5d0 ) Cycle
             nul = Min(nu_cell(i,j,k), nu_cell(i,j+1,k))
             If ( nul <= 0d0 ) Cycle
             ua = V(i,j,k)
             ub = open_mean4( W(i,j,k-1), W(i,j,k), W(i,j+1,k-1), W(i,j+1,k), mw(i,j,k-1), mw(i,j,k), mw(i,j+1,k-1), mw(i,j+1,k) )
             If ( mv(i-1,j,k) < 0.5d0 ) ovr_v(i,j,k,1) = wsc*wall_flux(ua, ub, xg(i) - x(i-1), nul, &
                face_id(phi, ibm_obj_id, i-1,j,k, i-1,j+1,k), 1d0)
             If ( mv(i+1,j,k) < 0.5d0 ) ovr_v(i,j,k,2) = wsc*wall_flux(ua, ub, x(i) - xg(i), nul, &
                face_id(phi, ibm_obj_id, i+1,j,k, i+1,j+1,k), -1d0)
             ub = open_mean4( U(i-1,j,k), U(i,j,k), U(i-1,j+1,k), U(i,j+1,k), mu(i-1,j,k), mu(i,j,k), mu(i-1,j+1,k), mu(i,j+1,k) )
             If ( mv(i,j,k-1) < 0.5d0 ) ovr_v(i,j,k,3) = wsc*wall_flux(ua, ub, zg(k) - z(k-1), nul, &
                face_id(phi, ibm_obj_id, i,j,k-1, i,j+1,k-1), 1d0)
             If ( mv(i,j,k+1) < 0.5d0 ) ovr_v(i,j,k,4) = wsc*wall_flux(ua, ub, z(k) - zg(k), nul, &
                face_id(phi, ibm_obj_id, i,j,k+1, i,j+1,k+1), -1d0)
          End Do
       End Do
    End Do

    !$acc parallel loop collapse(3) private(nul,ua,ub) present(U,V,W,mu,mv,mw,nu_cell,ovr_w,phi,ibm_obj_id,x,xg,y,yg)
    Do k = 2, nz-1
       Do j = 2, nyg-1
          Do i = 2, nxg-1
             If ( mw(i,j,k) < 0.5d0 ) Cycle
             nul = Min(nu_cell(i,j,k), nu_cell(i,j,k+1))
             If ( nul <= 0d0 ) Cycle
             ua = W(i,j,k)
             ub = open_mean4( V(i,j-1,k), V(i,j,k), V(i,j-1,k+1), V(i,j,k+1), mv(i,j-1,k), mv(i,j,k), mv(i,j-1,k+1), mv(i,j,k+1) )
             If ( mw(i-1,j,k) < 0.5d0 ) ovr_w(i,j,k,1) = wsc*wall_flux(ua, ub, xg(i) - x(i-1), nul, &
                face_id(phi, ibm_obj_id, i-1,j,k, i-1,j,k+1), 1d0)
             If ( mw(i+1,j,k) < 0.5d0 ) ovr_w(i,j,k,2) = wsc*wall_flux(ua, ub, x(i) - xg(i), nul, &
                face_id(phi, ibm_obj_id, i+1,j,k, i+1,j,k+1), -1d0)
             ub = open_mean4( U(i-1,j,k), U(i,j,k), U(i-1,j,k+1), U(i,j,k+1), mu(i-1,j,k), mu(i,j,k), mu(i-1,j,k+1), mu(i,j,k+1) )
             If ( j-1 >= 2 ) Then;  If ( mw(i,j-1,k) < 0.5d0 ) &
                ovr_w(i,j,k,3) = wsc*wall_flux(ua, ub, yg(j) - y(j-1), nul, &
                    face_id(phi, ibm_obj_id, i,j-1,k, i,j-1,k+1), 1d0);  End If
             If ( j+1 <= nyg-1 ) Then;  If ( mw(i,j+1,k) < 0.5d0 ) &
                ovr_w(i,j,k,4) = wsc*wall_flux(ua, ub, y(j) - yg(j), nul, &
                    face_id(phi, ibm_obj_id, i,j+1,k, i,j+1,k+1), -1d0);  End If
          End Do
       End Do
    End Do

  End Subroutine ibm_stress_update


  !> Loads on the staircase body (ibm_method = 1): pressure on closed faces (linear extrapolation of the two
  !  fluid cells normal to the face) and wall shear: log-law stress if ibm_wall_model_flag = 1, else (nu +
  !  nu_t) u/(h/2), with ibm_wm_mode = 1 the force applied at the last stage; the impulse column is NaN
  Subroutine ibm_stair_forces(U, V, W, Fx_ibm, Fy_ibm, Fz_ibm, Fx_pres, Fy_pres, Fz_pres, Fx_visc, Fy_visc, Fz_visc)

    Real(Int64), Intent(In)  :: U(nx,nyg,nzg), V(nxg,ny,nzg), W(nxg,nyg,nz)
    Real(Int64), Intent(Out) :: Fx_ibm, Fy_ibm, Fz_ibm, Fx_pres, Fy_pres, Fz_pres, Fx_visc, Fy_visc, Fz_visc

    Integer(Int32) :: i, j, k, d, e, e2, sgn, ii, jj, kk, ihi, khi, n, de(3)
    Real(Int64) :: lpres(3), lvisc(3), gp(3), gv(3), uc(3), area, hn
    Logical :: skip_x, skip_z

    Call dup_cell_flags(skip_x, skip_z)
    ihi = nxg-1;  khi = nzg-1
    If ( skip_x ) ihi = nxg-2
    If ( skip_z ) khi = nzg-2
    lpres = 0d0;  lvisc = 0d0

    Do k = 2, khi
       Do j = 2, nyg-1
          Do i = 2, ihi
             If ( phi(i,j,k) < 0d0 ) Cycle
             uc(1) = 0.5d0*( U(i-1,j,k) + U(i,j,k) )
             uc(2) = 0.5d0*( V(i,j-1,k) + V(i,j,k) )
             uc(3) = 0.5d0*( W(i,j,k-1) + W(i,j,k) )
             Do d = 1, 3
                Do sgn = -1, 1, 2
                   de = 0;  de(d) = sgn
                   ii = i + de(1);  jj = j + de(2);  kk = k + de(3)
                   If ( phi(ii,jj,kk) >= 0d0 ) Cycle
                   If ( d == 1 ) Then
                      area = (y(j)-y(j-1))*(z(k)-z(k-1));  hn = dx
                   Else If ( d == 2 ) Then
                      area = dx*(z(k)-z(k-1));  hn = y(j)-y(j-1)
                   Else
                      area = dx*(y(j)-y(j-1));  hn = z(k)-z(k-1)
                   End If
                   lpres(d) = lpres(d) + Real(sgn,Int64)*stair_face_p(P, phi, i, j, k, de)*area
                   Do e = 1, 3
                      If ( e == d ) Cycle
                      e2 = 6 - d - e
                      If ( ibm_wall_model_flag == 1 ) Then
                         lvisc(e) = lvisc(e) + area*wall_flux( uc(e), uc(e2), 0.5d0*hn, nu, &
                              solid_id(ibm_obj_id, i+de(1), j+de(2), k+de(3)), 1d0 )
                      Else
                         lvisc(e) = lvisc(e) + (nu + nu_t(i,j,k))*uc(e)/(0.5d0*hn)*area
                      End If
                   End Do
                End Do
             End Do
          End Do
       End Do
    End Do

    If ( ibm_wm_mode == 1 ) Then
       !$acc update host(wc_fa)
       lvisc = 0d0
       Do k = 2, khi
          Do i = 2, ihi
             Do n = wc_cs(i,k), wc_ce(i,k)
                lvisc = lvisc + wc_fa(:,n)
             End Do
          End Do
       End Do
    End If

    Fx_ibm = ieee_value(1d0, ieee_quiet_nan);  Fy_ibm = Fx_ibm;  Fz_ibm = Fx_ibm
    Call MPI_Allreduce(lpres, gp, 3, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr)
    Call MPI_Allreduce(lvisc, gv, 3, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr)
    Fx_pres = gp(1);  Fy_pres = gp(2);  Fz_pres = gp(3)
    Fx_visc = gv(1);  Fy_visc = gv(2);  Fz_visc = gv(3)

  End Subroutine ibm_stair_forces



  !> Build the near-wall cell list (host, static geometry); no-op unless ibm_wm_sample
  Subroutine ibm_wall_cells_init

    Integer(Int32) :: i, j, k, n, d, sgn, m, ii, jj, kk, ig, kg, de(3), nfb, gfb, nin
    Real(Int64) :: nv(3), xb(3), xs(3), a, dd, dstep
    Logical :: ok

    If ( .Not. ibm_wm_sample .Or. Allocated(wc_idx) ) Return

    ! the upper ghost columns (i = nxg, k = nzg) are included: the face gather of ibm_wall_force reaches them
    ! on ranks whose U (W) has nxg (nzg) points, and every input they need is in the extended copies
    n_wc = 0
    Do k = 2, nzg
       Do i = 2, nxg
          Do j = 2, nyg-1
             If ( near_wall(i,j,k) ) n_wc = n_wc + 1
          End Do
       End Do
    End Do
    Allocate( wc_idx(3,n_wc), wc_img(3,3,n_wc), wc_oid(n_wc), wc_ok(n_wc), wc_cs(nxg,nzg), wc_ce(nxg,nzg) )
    Allocate( wc_nrm(3,n_wc), wc_area(n_wc), wc_d(n_wc), wc_wgt(8,3,n_wc), wc_us(3,n_wc), wc_tau(3,n_wc) )
    Allocate( wc_fa(3,n_wc), wc_no(3,n_wc), wc_uf(3,n_wc), wc_dv(6,n_wc), wc_fs(3,n_wc) )
    wc_img = 1;  wc_wgt = 0d0;  wc_us = 0d0;  wc_tau = 0d0;  wc_fa = 0d0;  wc_uf = 0d0;  wc_dv = 0d0;  wc_fs = 0d0
    wc_cs = 1;  wc_ce = 0

    n = 0;  nfb = 0
    Do k = 2, nzg
       Do i = 2, nxg
          wc_cs(i,k) = n + 1
          Do j = 2, nyg-1
             If ( .Not. near_wall(i,j,k) ) Cycle
             n = n + 1
             wc_idx(:,n) = (/ i, j, k /)
             Call compute_normal_at_cc(i, j, k, nv(1), nv(2), nv(3))
             wc_nrm(:,n) = nv
             a = 0d0
             Do d = 1, 3
                Do sgn = -1, 1, 2
                   de = 0;  de(d) = sgn
                   If ( phie(i+de(1),j+de(2),k+de(3)) < 0d0 ) a = a + face_area(d, j, k)*face_nd(i, j, k, d, de)
                End Do
             End Do
             wc_area(n) = a
             ig = ig1_global(myid) + i - 2;  kg = kg1_global(myid) + k - 2
             wc_no(1,n) = n_open(phie(i-1,j,k), ig > 1 .Or. x_bc_type == 0) + &
                          n_open(phie(i+1,j,k), ig < nxm_global .Or. x_bc_type == 0)
             wc_no(2,n) = n_open(phie(i,j-1,k), j > 2) + n_open(phie(i,j+1,k), j < nyg-1)
             wc_no(3,n) = n_open(phie(i,j,k-1), kg > 1 .Or. z_bc_type == 0) + &
                          n_open(phie(i,j,k+1), kg < nzm_global .Or. z_bc_type == 0)
             If ( phie(i-1,j,k) < 0d0 ) wc_dv(1,n) = dx*(y(j)-y(j-1))*(ze(k)-ze(k-1))
             If ( phie(i+1,j,k) < 0d0 .And. i <= nx ) wc_dv(2,n) = dx*(y(j)-y(j-1))*(ze(k)-ze(k-1))
             If ( phie(i,j-1,k) < 0d0 ) wc_dv(3,n) = dx*(yg(j)-yg(j-1))*(ze(k)-ze(k-1))
             If ( phie(i,j+1,k) < 0d0 ) wc_dv(4,n) = dx*(yg(j+1)-yg(j))*(ze(k)-ze(k-1))
             If ( phie(i,j,k-1) < 0d0 ) wc_dv(5,n) = dx*(y(j)-y(j-1))*(zge(k)-zge(k-1))
             If ( phie(i,j,k+1) < 0d0 .And. k <= nz ) wc_dv(6,n) = dx*(y(j)-y(j-1))*(zge(k+1)-zge(k))
             wc_oid(n)  = 0
             Do d = 1, 3
                Do sgn = -1, 1, 2
                   de = 0;  de(d) = sgn
                   ii = i + de(1);  jj = j + de(2);  kk = k + de(3)
                   ! ibm_obj_id has one ghost plane: beyond it the id of the neighbouring solid cell is used
                   If ( phie(ii,jj,kk) < 0d0 ) wc_oid(n) = Max( wc_oid(n), &
                        solid_id(ibm_obj_id, Min(ii,nxg), jj, Min(kk,nzg)) )
                End Do
             End Do
             ! foot point on the surface, then outward along n until all three stencils are fluid
             xb = (/ xge(i), yg(j), zge(k) /) - phie(i,j,k)*nv
             dstep = 0.25d0*Max( dx, y(j)-y(j-1), ze(k)-ze(k-1) )
             ok = .False.
             Do m = 0, 4
                dd = ibm_wm_dm + Real(m,Int64)*dstep
                xs = xb + dd*nv
                Call sample_stencils(xs, wc_img(:,:,n), wc_wgt(:,:,n), ok)
                If ( ok ) Exit
             End Do
             If ( ok ) Then
                wc_ok(n) = 1;  wc_d(n) = dd
             Else
                wc_ok(n) = 0;  wc_d(n) = Max( phie(i,j,k), 0.5d0*Min(dx, y(j)-y(j-1), ze(k)-ze(k-1)) )
                wc_img(:,:,n) = 1;  wc_wgt(:,:,n) = 0d0
                If ( i < nxg .And. k < nzg ) nfb = nfb + 1
             End If
          End Do
          wc_ce(i,k) = n
       End Do
    End Do

    nin = Count( wc_idx(1,:) < nxg .And. wc_idx(3,:) < nzg )
    Call MPI_Reduce(nfb, gfb, 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    Call MPI_Reduce(nin, n, 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    If ( myid == 0 ) Write(*,'(A,I0,A,ES10.3,A,I0,A)') ' IBM wall cells: ', n, ', sampled at ', ibm_wm_dm, &
         ' m along the normal; ', gfb, ' without a fluid stencil (cell-centre fallback)'
    !$acc enter data copyin(wc_idx,wc_img,wc_oid,wc_ok,wc_cs,wc_ce,wc_nrm,wc_area,wc_d,wc_wgt,wc_us,wc_tau,wc_fa,wc_no,wc_uf)
    !$acc enter data copyin(wc_dv,wc_fs)

  Contains

    !> 1 when the face to a neighbour with SDF ph is open and solved, else 0
    Real(Int64) Function n_open(ph, solved)
      Real(Int64), Intent(In) :: ph
      Logical,     Intent(In) :: solved
      n_open = Merge(1d0, 0d0, ph >= 0d0 .And. solved)
    End Function n_open

    Logical Function near_wall(i, j, k)
      Integer(Int32), Intent(In) :: i, j, k
      near_wall = ( phie(i,j,k) >= 0d0 ) .And. &
                  ( Min( phie(i-1,j,k), phie(i+1,j,k), phie(i,j-1,k), phie(i,j+1,k), phie(i,j,k-1), phie(i,j,k+1) ) < 0d0 )
    End Function near_wall

    !> |n_d| of the surface normal at the closed face of (i,j,k) towards de: one-sided difference across the
    !  face, central differences at the fluid cell along it. Exact on a plane like the cell-centre normal, but
    !  in a concave corner each face keeps its own wall's normal, so the two walls are not merged into one
    Real(Int64) Function face_nd(i, j, k, d, de)
      Integer(Int32), Intent(In) :: i, j, k, d, de(3)
      Real(Int64) :: g(3)
      g(1) = ( phie(i+1,j,k) - phie(i-1,j,k) )/( xge(i+1) - xge(i-1) )
      g(2) = ( phie(i,j+1,k) - phie(i,j-1,k) )/( yg(j+1) - yg(j-1) )
      g(3) = ( phie(i,j,k+1) - phie(i,j,k-1) )/( zge(k+1) - zge(k-1) )
      If ( d == 1 ) g(1) = ( phie(i+de(1),j,k) - phie(i,j,k) )/( xge(i+de(1)) - xge(i) )
      If ( d == 2 ) g(2) = ( phie(i,j+de(2),k) - phie(i,j,k) )/( yg(j+de(2)) - yg(j) )
      If ( d == 3 ) g(3) = ( phie(i,j,k+de(3)) - phie(i,j,k) )/( zge(k+de(3)) - zge(k) )
      face_nd = Abs(g(d))/Max( Sqrt(g(1)**2 + g(2)**2 + g(3)**2), 1d-14 )
    End Function face_nd

    Real(Int64) Function face_area(d, j, k)
      Integer(Int32), Intent(In) :: d, j, k
      If ( d == 1 ) Then
         face_area = (y(j)-y(j-1))*(ze(k)-ze(k-1))
      Else If ( d == 2 ) Then
         face_area = dx*(ze(k)-ze(k-1))
      Else
         face_area = dx*(y(j)-y(j-1))
      End If
    End Function face_area

  End Subroutine ibm_wall_cells_init


  !> U, V, W stencils at xs (anchors img(:,c), weights w(:,c), c = 1..3); ok when all are inside the extended
  !  arrays and every corner is an open staggered face (both adjacent cells fluid)
  Subroutine sample_stencils(xs, img, w, ok)

    Real(Int64),    Intent(In)  :: xs(3)
    Integer(Int32), Intent(Out) :: img(3,3)
    Real(Int64),    Intent(Out) :: w(8,3)
    Logical,        Intent(Out) :: ok
    Integer(Int32) :: a, b, c

    ok = .False.
    Call find_stencil_u(xs(1), xs(2), xs(3), img(1,1), img(2,1), img(3,1))
    If ( stencil_out .Or. img(1,1) < ext_fx_lo .Or. img(1,1) > ext_fx_hi .Or. img(2,1) < 1 .Or. img(2,1) > nyg-1 &
         .Or. img(3,1) < ext_cz_lo .Or. img(3,1) > ext_cz_hi ) Return
    Call find_stencil_v(xs(1), xs(2), xs(3), img(1,2), img(2,2), img(3,2))
    If ( stencil_out .Or. img(1,2) < ext_cx_lo .Or. img(1,2) > ext_cx_hi .Or. img(2,2) < 2 .Or. img(2,2) > ny-1 &
         .Or. img(3,2) < ext_cz_lo .Or. img(3,2) > ext_cz_hi ) Return
    Call find_stencil_w(xs(1), xs(2), xs(3), img(1,3), img(2,3), img(3,3))
    If ( stencil_out .Or. img(1,3) < ext_cx_lo .Or. img(1,3) > ext_cx_hi .Or. img(2,3) < 1 .Or. img(2,3) > nyg-1 &
         .Or. img(3,3) < ext_fz_lo .Or. img(3,3) > ext_fz_hi ) Return
    Do c = 0, 1
       Do b = 0, 1
          Do a = 0, 1
             If ( Min( phie(img(1,1)+a,img(2,1)+b,img(3,1)+c), phie(img(1,1)+a+1,img(2,1)+b,img(3,1)+c) ) < 0d0 ) Return
             If ( Min( phie(img(1,2)+a,img(2,2)+b,img(3,2)+c), phie(img(1,2)+a,img(2,2)+b+1,img(3,2)+c) ) < 0d0 ) Return
             If ( Min( phie(img(1,3)+a,img(2,3)+b,img(3,3)+c), phie(img(1,3)+a,img(2,3)+b,img(3,3)+c+1) ) < 0d0 ) Return
          End Do
       End Do
    End Do
    Call trilinear_weights_u(xs(1), xs(2), xs(3), img(1,1), img(2,1), img(3,1), w(:,1))
    Call trilinear_weights_v(xs(1), xs(2), xs(3), img(1,2), img(2,2), img(3,2), w(:,2))
    Call trilinear_weights_w(xs(1), xs(2), xs(3), img(1,3), img(2,3), img(3,3), w(:,3))
    ok = .True.

  End Subroutine sample_stencils


  !> Sample the velocity of every near-wall cell (wc_us) and evaluate the log law with its tangential part
  Subroutine ibm_wall_sample(U, V, W)

    Real(Int64), Intent(In) :: U(nx,nyg,nzg), V(nxg,ny,nzg), W(nxg,nyg,nz)
    Integer(Int32) :: n, i, j, k, ee

    Call ibm_fill_ext_uvw(U, V, W)
    ee = ibm_E
    !$acc parallel loop gang vector private(i,j,k) present(Uext,Vext,Wext,wc_idx,wc_img,wc_wgt,wc_ok,wc_us)
    Do n = 1, n_wc
       If ( wc_ok(n) == 1 ) Then
          wc_us(1,n) = trilinear_interp(Uext, wc_wgt(:,1,n), wc_img(:,1,n), ee)
          wc_us(2,n) = trilinear_interp(Vext, wc_wgt(:,2,n), wc_img(:,2,n), ee)
          wc_us(3,n) = trilinear_interp(Wext, wc_wgt(:,3,n), wc_img(:,3,n), ee)
       Else
          i = wc_idx(1,n);  j = wc_idx(2,n);  k = wc_idx(3,n)
          wc_us(1,n) = 0.5d0*( Uext(i-1,j,k) + Uext(i,j,k) )
          wc_us(2,n) = 0.5d0*( Vext(i,j-1,k) + Vext(i,j,k) )
          wc_us(3,n) = 0.5d0*( Wext(i,j,k-1) + Wext(i,j,k) )
       End If
    End Do
    Call wall_loglaw(wc_us)

  End Subroutine ibm_wall_sample


  !> wc_tau from the log law at wc_d with the tangential part of the velocities us(3, n_wc)
  Subroutine wall_loglaw(us)

    Real(Int64), Intent(In) :: us(:,:)
    Integer(Int32) :: n
    Real(Int64) :: t1, t2, t3, un, um, utau

    !$acc parallel loop gang vector private(t1,t2,t3,un,um,utau) present(us,wc_nrm,wc_d,wc_oid,wc_tau,ibm_z0)
    Do n = 1, n_wc
       un = us(1,n)*wc_nrm(1,n) + us(2,n)*wc_nrm(2,n) + us(3,n)*wc_nrm(3,n)
       t1 = us(1,n) - un*wc_nrm(1,n);  t2 = us(2,n) - un*wc_nrm(2,n);  t3 = us(3,n) - un*wc_nrm(3,n)
       um = Sqrt( t1*t1 + t2*t2 + t3*t3 )
       utau = 0d0
       If ( um > 0d0 ) Then
          If ( ibm_z0(wc_oid(n)) > 0d0 ) Then
             Call solve_u_tau_rough(um, wc_d(n), ibm_z0(wc_oid(n)), utau)
          Else
             Call solve_u_tau_reichardt(um, wc_d(n), nu, utau)
          End If
          utau = utau*utau/um
       End If
       wc_tau(1,n) = utau*t1;  wc_tau(2,n) = utau*t2;  wc_tau(3,n) = utau*t3
    End Do

  End Subroutine wall_loglaw


  !> Temporal filter of the sampled velocity (ibm_wm_Tf_fac > 0, Yang, Park & Moin 2017), once per step:
  !  u_f = (1-eps) u_f + eps u_s, eps = dt kappa u_tau/(ibm_wm_Tf_fac d) with the u_tau of the raw sample.
  !  Seeded with the raw sample on the first call unless a restart read the saved state (.ibmf)
  Subroutine ibm_wall_filter_step(U, V, W)

    Real(Int64), Intent(In) :: U(nx,nyg,nzg), V(nxg,ny,nzg), W(nxg,nyg,nz)
    Integer(Int32) :: n
    Real(Int64) :: eps, ut

    If ( ibm_wm_mode /= 1 .Or. ibm_wm_Tf_fac <= 0d0 ) Return
    If ( .Not. Allocated(wc_idx) ) Call ibm_wall_cells_init
    Call ibm_wall_sample(U, V, W)
    !$acc parallel loop gang vector private(eps,ut) present(wc_us,wc_uf,wc_tau,wc_d)
    Do n = 1, n_wc
       eps = 1d0
       If ( wc_uf_seeded ) Then
          ut  = Sqrt( Sqrt( wc_tau(1,n)**2 + wc_tau(2,n)**2 + wc_tau(3,n)**2 ) )
          eps = Min( 1d0, dt*kappa_wm*ut/(ibm_wm_Tf_fac*wc_d(n)) )
       End If
       wc_uf(1,n) = (1d0-eps)*wc_uf(1,n) + eps*wc_us(1,n)
       wc_uf(2,n) = (1d0-eps)*wc_uf(2,n) + eps*wc_us(2,n)
       wc_uf(3,n) = (1d0-eps)*wc_uf(3,n) + eps*wc_us(3,n)
    End Do
    wc_uf_seeded = .True.

  End Subroutine ibm_wall_filter_step


  !> Filter state (ibm_wm_mode = 1, ibm_wm_Tf_fac > 0) next to a snapshot, as <snapshot>.ibmf: the three
  !  filtered velocity components as cell-centred fields, 0 off the wall cells (snapshot_sidecar_hook)
  Subroutine ibm_write_filter_state(snapshot_name)

    Character(*), Intent(In) :: snapshot_name
    Real(Int64), Allocatable :: f(:,:,:)
    Integer(Int32) :: c, n

    If ( .Not. wc_uf_seeded ) Return
    !$acc update host(wc_uf)
    Allocate( f(nxg,nyg,nzg) )
    If ( myid == 0 ) Open(3, file=snapshot_name//'.ibmf', access='stream', form='unformatted', action='write')
    Do c = 1, 3
       f = 0d0
       Do n = 1, n_wc
          f(wc_idx(1,n),wc_idx(2,n),wc_idx(3,n)) = wc_uf(c,n)
       End Do
       ! interior planes only: a rank's lower ghost plane holds no wall cells and must not overwrite its owner
       Call write_distributed_field_block(3, f, nxg_global, nyg_global, nzg_global, .False., .False., .True.)
    End Do
    If ( myid == 0 ) Close(3)
    Deallocate( f )

  End Subroutine ibm_write_filter_state


  !> Read the state written by ibm_write_filter_state next to the restart snapshot; without the file the filter
  !  is seeded on the first step
  Subroutine ibm_read_filter_state

    Real(Int64), Allocatable :: f(:,:,:)
    Integer(Int32) :: c, n
    Logical :: have

    have = .False.
    If ( myid == 0 ) Inquire( file=Trim(Adjustl(filein))//'.ibmf', exist=have )
    Call MPI_Bcast( have, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr )
    If ( .Not. have ) Return
    If ( .Not. Allocated(wc_idx) ) Call ibm_wall_cells_init
    Allocate( f(nxg,nyg,nzg) )
    If ( myid == 0 ) Open(3, file=Trim(Adjustl(filein))//'.ibmf', access='stream', form='unformatted', action='read')
    Do c = 1, 3
       Call read_distributed_field_block(3, f, .False., .False.)
       Do n = 1, n_wc
          wc_uf(c,n) = f(wc_idx(1,n),wc_idx(2,n),wc_idx(3,n))
       End Do
    End Do
    If ( myid == 0 ) Close(3)
    Deallocate( f )
    !$acc update device(wc_uf)
    wc_uf_seeded = .True.

  End Subroutine ibm_read_filter_state

  !> ibm_wm_mode = 1: sample, then give each wall cell's shear force tau*A (A its true surface share) to its open
  !  faces of each component in equal parts, as a momentum source of the face's control volume. The total
  !  is exactly tau*A_true along the local tangent; on a flat wall it is the edge flux of ibm_wm_mode = 0
  Subroutine ibm_wall_force(U, V, W, mu, mv, mw)

    Real(Int64), Intent(In) :: U(nx,nyg,nzg), V(nxg,ny,nzg), W(nxg,nyg,nz)
    Real(Int64), Intent(In) :: mu(nx,nyg,nzg), mv(nxg,ny,nzg), mw(nxg,nyg,nz)
    Integer(Int32) :: n, i, j, k

    If ( .Not. Allocated(wc_idx) ) Call ibm_wall_cells_init
    If ( ibm_wm_Tf_fac > 0d0 ) Then
       Call wall_loglaw(wc_uf)
    Else
       Call ibm_wall_sample(U, V, W)
    End If

    !$acc kernels present(gwm_x,gwm_y,gwm_z)
    gwm_x = 0d0;  gwm_y = 0d0;  gwm_z = 0d0
    !$acc end kernels
    !$acc parallel loop gang vector private(i,j,k) present(wc_idx,wc_tau,wc_area,wc_no,wc_fa,gwm_x,gwm_y,gwm_z)
    Do n = 1, n_wc
       i = wc_idx(1,n);  j = wc_idx(2,n);  k = wc_idx(3,n)
       wc_fa(1,n) = Merge(wc_tau(1,n)*wc_area(n), 0d0, wc_no(1,n) > 0.5d0)
       wc_fa(2,n) = Merge(wc_tau(2,n)*wc_area(n), 0d0, wc_no(2,n) > 0.5d0)
       wc_fa(3,n) = Merge(wc_tau(3,n)*wc_area(n), 0d0, wc_no(3,n) > 0.5d0)
       gwm_x(i,j,k) = wc_fa(1,n)/Max(wc_no(1,n), 1d0)
       gwm_y(i,j,k) = wc_fa(2,n)/Max(wc_no(2,n), 1d0)
       gwm_z(i,j,k) = wc_fa(3,n)/Max(wc_no(3,n), 1d0)
    End Do

    ! force on the fluid = - force on the body; a closed face (mask 0) takes nothing
    !$acc parallel loop collapse(3) present(fwm_u,gwm_x,mu,y,z)
    Do k = 2, nzg-1
       Do j = 2, nyg-1
          Do i = 2, nx-1
             fwm_u(i,j,k) = -mu(i,j,k)*( gwm_x(i,j,k) + gwm_x(i+1,j,k) )/( dx*(y(j)-y(j-1))*(z(k)-z(k-1)) )
          End Do
       End Do
    End Do
    !$acc parallel loop collapse(3) present(fwm_v,gwm_y,mv,yg,z)
    Do k = 2, nzg-1
       Do j = 2, ny-1
          Do i = 2, nxg-1
             fwm_v(i,j,k) = -mv(i,j,k)*( gwm_y(i,j,k) + gwm_y(i,j+1,k) )/( dx*(yg(j+1)-yg(j))*(z(k)-z(k-1)) )
          End Do
       End Do
    End Do
    !$acc parallel loop collapse(3) present(fwm_w,gwm_z,mw,y,zg)
    Do k = 2, nz-1
       Do j = 2, nyg-1
          Do i = 2, nxg-1
             fwm_w(i,j,k) = -mw(i,j,k)*( gwm_z(i,j,k) + gwm_z(i,j,k+1) )/( dx*(y(j)-y(j-1))*(zg(k+1)-zg(k)) )
          End Do
       End Do
    End Do

  End Subroutine ibm_wall_force


  !> Add the ibm_wm_mode = 1 wall-shear source to the momentum right-hand sides. With ibm_wm_slip = 1 also give
  !  back the tangential part of the momentum that the right-hand side puts on the closed stair faces of each wall
  !  cell (minus the forcing): the stage zeroing deletes it, which acts as a form drag of the steps along a sloped
  !  surface. Its normal part stays deleted (impermeability); on a grid-aligned wall it is all normal or zero
  Subroutine ibm_wall_add_rhs(Fu, Fv, Fw, mu, mv, mw)

    Real(Int64), Intent(InOut) :: Fu(2:nx-1,2:nyg-1,2:nzg-1), Fv(2:nxg-1,2:ny-1,2:nzg-1), Fw(2:nxg-1,2:nyg-1,2:nz-1)
    Real(Int64), Intent(In)    :: mu(nx,nyg,nzg), mv(nxg,ny,nzg), mw(nxg,nyg,nz)
    Integer(Int32) :: n, i, j, k
    Real(Int64) :: d1, d2, d3, dn

    If ( ibm_wm_mode /= 1 ) Return
    !$acc kernels present(Fu,Fv,Fw,fwm_u,fwm_v,fwm_w)
    Fu = Fu + fwm_u(2:nx-1,2:nyg-1,2:nzg-1)
    Fv = Fv + fwm_v(2:nxg-1,2:ny-1,2:nzg-1)
    Fw = Fw + fwm_w(2:nxg-1,2:nyg-1,2:nz-1)
    !$acc end kernels
    If ( ibm_wm_slip /= 1 ) Return

    !$acc kernels present(Fu,Fv,Fw,mu,mv,mw,dsl_u,dsl_v,dsl_w)
    dsl_u = 0d0;  dsl_v = 0d0;  dsl_w = 0d0
    dsl_u(2:nx-1,2:nyg-1,2:nzg-1) = ( Fu - dPdx )*( 1d0 - mu(2:nx-1,2:nyg-1,2:nzg-1) )
    dsl_v(2:nxg-1,2:ny-1,2:nzg-1) = Fv*( 1d0 - mv(2:nxg-1,2:ny-1,2:nzg-1) )
    dsl_w(2:nxg-1,2:nyg-1,2:nz-1) = ( Fw - dPdz )*( 1d0 - mw(2:nxg-1,2:nyg-1,2:nz-1) )
    !$acc end kernels
    ! halo planes as for the velocities: seams, then the periodic wrap
    Call update_ghost_interior_planes(dsl_u, 1);  Call update_ghost_interior_planes(dsl_v, 2)
    Call update_ghost_interior_planes(dsl_w, 3)
    Call update_ghost_interior_planes_x(dsl_u, 1);  Call update_ghost_interior_planes_x(dsl_v, 2)
    Call update_ghost_interior_planes_x(dsl_w, 2)
    If ( x_bc_type == 0 ) Then
       Call apply_periodic_bc_x(dsl_u, 1);  Call apply_periodic_bc_x(dsl_v, 2);  Call apply_periodic_bc_x(dsl_w, 2)
    End If
    If ( z_bc_type == 0 ) Then
       Call apply_periodic_bc_z(dsl_u, 1);  Call apply_periodic_bc_z(dsl_v, 2);  Call apply_periodic_bc_z(dsl_w, 3)
    End If

    !$acc kernels present(gwm_x,gwm_y,gwm_z)
    gwm_x = 0d0;  gwm_y = 0d0;  gwm_z = 0d0
    !$acc end kernels
    !$acc parallel loop gang vector private(i,j,k,d1,d2,d3,dn) &
    !$acc present(wc_idx,wc_dv,wc_nrm,wc_no,wc_fs,dsl_u,dsl_v,dsl_w,gwm_x,gwm_y,gwm_z)
    Do n = 1, n_wc
       i = wc_idx(1,n);  j = wc_idx(2,n);  k = wc_idx(3,n)
       d1 = 0d0;  d2 = 0d0;  d3 = 0d0
       If ( wc_dv(1,n) > 0d0 ) d1 = d1 + wc_dv(1,n)*dsl_u(i-1,j,k)
       If ( wc_dv(2,n) > 0d0 ) d1 = d1 + wc_dv(2,n)*dsl_u(i,j,k)
       If ( wc_dv(3,n) > 0d0 ) d2 = d2 + wc_dv(3,n)*dsl_v(i,j-1,k)
       If ( wc_dv(4,n) > 0d0 ) d2 = d2 + wc_dv(4,n)*dsl_v(i,j,k)
       If ( wc_dv(5,n) > 0d0 ) d3 = d3 + wc_dv(5,n)*dsl_w(i,j,k-1)
       If ( wc_dv(6,n) > 0d0 ) d3 = d3 + wc_dv(6,n)*dsl_w(i,j,k)
       dn = d1*wc_nrm(1,n) + d2*wc_nrm(2,n) + d3*wc_nrm(3,n)
       wc_fs(1,n) = Merge(d1 - dn*wc_nrm(1,n), 0d0, wc_no(1,n) > 0.5d0)
       wc_fs(2,n) = Merge(d2 - dn*wc_nrm(2,n), 0d0, wc_no(2,n) > 0.5d0)
       wc_fs(3,n) = Merge(d3 - dn*wc_nrm(3,n), 0d0, wc_no(3,n) > 0.5d0)
       gwm_x(i,j,k) = wc_fs(1,n)/Max(wc_no(1,n), 1d0)
       gwm_y(i,j,k) = wc_fs(2,n)/Max(wc_no(2,n), 1d0)
       gwm_z(i,j,k) = wc_fs(3,n)/Max(wc_no(3,n), 1d0)
    End Do

    !$acc parallel loop collapse(3) present(Fu,gwm_x,mu,y,z)
    Do k = 2, nzg-1
       Do j = 2, nyg-1
          Do i = 2, nx-1
             Fu(i,j,k) = Fu(i,j,k) + mu(i,j,k)*( gwm_x(i,j,k) + gwm_x(i+1,j,k) )/( dx*(y(j)-y(j-1))*(z(k)-z(k-1)) )
          End Do
       End Do
    End Do
    !$acc parallel loop collapse(3) present(Fv,gwm_y,mv,yg,z)
    Do k = 2, nzg-1
       Do j = 2, ny-1
          Do i = 2, nxg-1
             Fv(i,j,k) = Fv(i,j,k) + mv(i,j,k)*( gwm_y(i,j,k) + gwm_y(i,j+1,k) )/( dx*(yg(j+1)-yg(j))*(z(k)-z(k-1)) )
          End Do
       End Do
    End Do
    !$acc parallel loop collapse(3) present(Fw,gwm_z,mw,y,zg)
    Do k = 2, nz-1
       Do j = 2, nyg-1
          Do i = 2, nxg-1
             Fw(i,j,k) = Fw(i,j,k) + mw(i,j,k)*( gwm_z(i,j,k) + gwm_z(i,j,k+1) )/( dx*(y(j)-y(j-1))*(zg(k+1)-zg(k)) )
          End Do
       End Do
    End Do

  End Subroutine ibm_wall_add_rhs

  !> Open <ibm_tau_fileout>.bin (appended on restart), write <ibm_tau_fileout>_meta.txt and _geom.bin. No-op
  !  unless the staircase wall model is active and ibm_tau_nsampling > 0 or ibm_tau_interval > 0
  Subroutine ibm_tau_init

    Character(512) :: fname
    Integer(Int32) :: munit, slash, i, j, k, d, sgn, n, de(3)
    Real(Int64)    :: a, nn
    Real(Int64), Allocatable :: geo(:,:,:)
    Real(Int32), Allocatable :: gout(:,:,:)
    Logical        :: exists

    If ( .Not. ibm_tau_active() ) Return
    Call ibm_wall_cells_init
    tau_tnext = t + ibm_tau_interval
    Allocate( tau_col(NTAU, nxg, nzg) )
    tau_col = 0d0
    !$acc enter data copyin(tau_col)

    Allocate( geo(NGEO, nxg, nzg) )
    geo = 0d0;  geo(3,:,:) = -1d30
    Do k = 2, nzg-1
       Do i = 2, nxg-1
          Do j = 2, nyg-1
             If ( phi(i,j,k) < 0d0 ) Cycle
             Do d = 1, 3
                Do sgn = -1, 1, 2
                   de = 0;  de(d) = sgn
                   If ( phi(i+de(1),j+de(2),k+de(3)) >= 0d0 ) Cycle
                   If ( d == 1 ) Then
                      geo(2,i,k) = geo(2,i,k) + (y(j)-y(j-1))*(z(k)-z(k-1))
                   Else If ( d == 2 ) Then
                      geo(1,i,k) = geo(1,i,k) + dx*(z(k)-z(k-1))
                      If ( sgn < 0 ) geo(3,i,k) = Max(geo(3,i,k), y(j-1))
                   Else
                      geo(2,i,k) = geo(2,i,k) + dx*(y(j)-y(j-1))
                   End If
                End Do
             End Do
          End Do
          Do n = wc_cs(i,k), wc_ce(i,k)
             a = wc_area(n)
             geo(4:6,i,k) = geo(4:6,i,k) + a*wc_nrm(:,n)
             geo(7,i,k) = geo(7,i,k) + a
             geo(8,i,k) = geo(8,i,k) + a*wc_d(n)
             geo(9,i,k) = geo(9,i,k) + a*Real(wc_ok(n),Int64)
          End Do
          nn = Sqrt( Sum(geo(4:6,i,k)**2) )
          If ( nn > 0d0 ) geo(4:6,i,k) = geo(4:6,i,k)/nn
          If ( geo(7,i,k) > 0d0 ) geo(8:9,i,k) = geo(8:9,i,k)/geo(7,i,k)
       End Do
    End Do
    Call gather_columns(geo, NGEO, gout)
    Deallocate( geo )

    If ( myid /= 0 ) Return
    fname = Trim(ibm_tau_fileout)//'.bin'
    slash = Index(Trim(fname), '/', Back=.True.)
    If ( slash > 1 ) Then
       Inquire(file=fname(1:slash-1)//'/.', exist=exists)
       If ( .Not. exists ) Call execute_command_line('mkdir -p '//fname(1:slash-1), wait=.True.)
    End If
    Inquire(file=Trim(fname), exist=exists)
    If ( restart == 1 .And. exists ) Then
       Open(newunit=tau_funit, file=Trim(fname), access='stream', form='unformatted', status='old', &
            position='append', convert='big_endian')
    Else
       Open(newunit=tau_funit, file=Trim(fname), access='stream', form='unformatted', status='replace', &
            convert='big_endian')
    End If
    Open(newunit=munit, file=Trim(ibm_tau_fileout)//'_geom.bin', access='stream', form='unformatted', &
         status='replace', convert='big_endian')
    Write(munit) gout
    Close(munit)

    Open(newunit=munit, file=Trim(ibm_tau_fileout)//'_meta.txt', form='formatted', status='replace')
    Write(munit,'(A)')        '# column-integrated staircase IBM wall forces on the body (kinematic)'
    Write(munit,'(A)')        '# record: Real64 t (big-endian), then Real32 (nfield, nx, nz) Fortran order'
    Write(munit,'(A)')        '# _geom.bin: Real32 (ngeo, nx, nz), written once'
    Write(munit,'(A)')        'version = 2'
    Write(munit,'(A,I0)')     'nfield = ', NTAU
    Write(munit,'(A,I0)')     'ngeo   = ', NGEO
    Write(munit,'(A,I0)')     'nx     = ', nxm_global
    Write(munit,'(A,I0)')     'nz     = ', nzm_global
    Write(munit,'(A)')        'fields = Fw_x Fw_y Fw_z Fp_x Fp_y Fp_z us_x us_y us_z'
    Write(munit,'(A)')        'units  = m4/s2 m4/s2 m4/s2 m4/s2 m4/s2 m4/s2 m/s m/s m/s'
    Write(munit,'(A)')        'geom   = A_tread A_riser y_tread n_x n_y n_z A_true d_s ok_frac'
    Write(munit,'(A,ES16.8)') 'dx     = ', dx
    Write(munit,'(A,ES16.8)') 'dm     = ', ibm_wm_dm
    Write(munit,'(A,I0)')     'nsampling = ', ibm_tau_nsampling
    Write(munit,'(A,ES16.8)') 'interval  = ', ibm_tau_interval
    Close(munit)
    Write(*,'(A,A,A,I0,A,I0)') ' IBM tau dump: ', Trim(fname), '  columns ', nxm_global, ' x ', nzm_global

  End Subroutine ibm_tau_init


  Logical Function ibm_tau_active()
    ibm_tau_active = ( ibm_input_mode >= 1 .And. ibm_method == 1 .And. ibm_wall_model_flag == 1 .And. &
                       vof_flow < 1 .And. &
                       ( ibm_tau_nsampling > 0 .Or. ibm_tau_interval > 0d0 ) )
  End Function ibm_tau_active


  !> Per-column fields (nf, nxg, nzg) of all ranks into gout (nf, nxm_global, nzm_global) on rank 0, the
  !  periodic duplicate cells left out
  Subroutine gather_columns(buf, nf, gout)

    Integer(Int32), Intent(In) :: nf
    Real(Int64),    Intent(In) :: buf(nf, nxg, nzg)
    Real(Int32), Allocatable, Intent(Out) :: gout(:,:,:)
    Real(Int64), Allocatable :: lbuf(:,:,:), gbuf(:,:,:)
    Integer(Int32) :: i, k, ig, kg, ihi, khi
    Logical :: skip_x, skip_z

    Call dup_cell_flags(skip_x, skip_z)
    ihi = nxg-1;  khi = nzg-1
    If ( skip_x ) ihi = nxg-2
    If ( skip_z ) khi = nzg-2
    Allocate( lbuf(nf, nxm_global, nzm_global), gbuf(nf, nxm_global, nzm_global), gout(nf, nxm_global, nzm_global) )
    lbuf = 0d0
    Do k = 2, khi
       kg = kg1_global(myid) + k - 2
       If ( kg < 1 .Or. kg > nzm_global ) Cycle
       Do i = 2, ihi
          ig = ig1_global(myid) + i - 2
          If ( ig < 1 .Or. ig > nxm_global ) Cycle
          lbuf(:,ig,kg) = buf(:,i,k)
       End Do
    End Do
    ! each column is owned by exactly one rank, so a SUM of the owner's values and zeros is exact
    Call MPI_Reduce(lbuf, gbuf, nf*nxm_global*nzm_global, MPI_REAL8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    gout = Real(gbuf, Int32)
    Deallocate( lbuf, gbuf )

  End Subroutine gather_columns


  !> Called once per step after the time advance: write one record when due
  Subroutine ibm_tau_output

    Real(Int32), Allocatable :: gout(:,:,:)
    Integer(Int32) :: i, j, k, d, sgn, e, e2, ii, jj, kk, n, de(3)
    Real(Int64) :: uc(3), area, hn, f1, f2, f3, p1, p2, p3, s1, s2, s3, sa, pf
    Logical :: due

    If ( .Not. ibm_tau_active() ) Return
    due = .False.
    If ( ibm_tau_nsampling > 0 ) due = ( Mod(istep, ibm_tau_nsampling) == 0 )
    If ( ibm_tau_interval > 0d0 ) Then
       If ( t >= tau_tnext - 1d-10 ) Then
          due = .True.
          Do While ( tau_tnext <= t + 1d-10 )
             tau_tnext = tau_tnext + ibm_tau_interval
          End Do
       End If
    End If
    If ( .Not. due ) Return

    Call ibm_wall_sample(U, V, W)

    ! one gang per column, the y-sweep sequential: no atomics; same stencil as ibm_stair_forces
    !$acc parallel loop collapse(2) gang vector private(uc,de,f1,f2,f3,p1,p2,p3,s1,s2,s3,sa,pf,area,hn) &
    !$acc present(U,V,W,P,phi,ibm_obj_id,y,z,tau_col,wc_cs,wc_ce,wc_area,wc_us,wc_fa)
    Do k = 2, nzg-1
       Do i = 2, nxg-1
          f1 = 0d0;  f2 = 0d0;  f3 = 0d0;  p1 = 0d0;  p2 = 0d0;  p3 = 0d0
          Do j = 2, nyg-1
             If ( phi(i,j,k) < 0d0 ) Cycle
             uc(1) = 0.5d0*( U(i-1,j,k) + U(i,j,k) )
             uc(2) = 0.5d0*( V(i,j-1,k) + V(i,j,k) )
             uc(3) = 0.5d0*( W(i,j,k-1) + W(i,j,k) )
             Do d = 1, 3
                Do sgn = -1, 1, 2
                   de = 0;  de(d) = sgn
                   ii = i + de(1);  jj = j + de(2);  kk = k + de(3)
                   If ( phi(ii,jj,kk) >= 0d0 ) Cycle
                   If ( d == 1 ) Then
                      area = (y(j)-y(j-1))*(z(k)-z(k-1));  hn = dx
                   Else If ( d == 2 ) Then
                      area = dx*(z(k)-z(k-1));  hn = y(j)-y(j-1)
                   Else
                      area = dx*(y(j)-y(j-1));  hn = z(k)-z(k-1)
                   End If
                   pf = Real(sgn,Int64)*stair_face_p(P, phi, i, j, k, de)*area
                   If ( d == 1 ) p1 = p1 + pf
                   If ( d == 2 ) p2 = p2 + pf
                   If ( d == 3 ) p3 = p3 + pf
                   Do e = 1, 3
                      If ( e == d ) Cycle
                      e2 = 6 - d - e
                      If ( e == 1 ) f1 = f1 + area*wall_flux( uc(e), uc(e2), 0.5d0*hn, nu, &
                           solid_id(ibm_obj_id, ii, jj, kk), 1d0 )
                      If ( e == 2 ) f2 = f2 + area*wall_flux( uc(e), uc(e2), 0.5d0*hn, nu, &
                           solid_id(ibm_obj_id, ii, jj, kk), 1d0 )
                      If ( e == 3 ) f3 = f3 + area*wall_flux( uc(e), uc(e2), 0.5d0*hn, nu, &
                           solid_id(ibm_obj_id, ii, jj, kk), 1d0 )
                   End Do
                End Do
             End Do
          End Do
          s1 = 0d0;  s2 = 0d0;  s3 = 0d0;  sa = 0d0
          Do n = wc_cs(i,k), wc_ce(i,k)
             s1 = s1 + wc_area(n)*wc_us(1,n)
             s2 = s2 + wc_area(n)*wc_us(2,n)
             s3 = s3 + wc_area(n)*wc_us(3,n)
             sa = sa + wc_area(n)
          End Do
          If ( sa > 0d0 ) Then
             s1 = s1/sa;  s2 = s2/sa;  s3 = s3/sa
          End If
          If ( ibm_wm_mode == 1 ) Then
             f1 = 0d0;  f2 = 0d0;  f3 = 0d0
             Do n = wc_cs(i,k), wc_ce(i,k)
                f1 = f1 + wc_fa(1,n);  f2 = f2 + wc_fa(2,n);  f3 = f3 + wc_fa(3,n)
             End Do
          End If
          tau_col(1,i,k) = f1;  tau_col(2,i,k) = f2;  tau_col(3,i,k) = f3
          tau_col(4,i,k) = p1;  tau_col(5,i,k) = p2;  tau_col(6,i,k) = p3
          tau_col(7,i,k) = s1;  tau_col(8,i,k) = s2;  tau_col(9,i,k) = s3
       End Do
    End Do
    !$acc update host(tau_col)

    Call gather_columns(tau_col, NTAU, gout)
    If ( myid == 0 ) Then
       Write(tau_funit) t
       Write(tau_funit) gout
       Flush(tau_funit)
       tau_nwrit = tau_nwrit + 1
    End If
    Deallocate( gout )

  End Subroutine ibm_tau_output


  Subroutine ibm_tau_finalize
    If ( Allocated(tau_col) ) Then
       !$acc exit data delete(tau_col)
       Deallocate( tau_col )
    End If
    If ( myid == 0 .And. tau_funit > 0 ) Close(tau_funit)
    tau_funit = -1
  End Subroutine ibm_tau_finalize

End Module ibm_stress
