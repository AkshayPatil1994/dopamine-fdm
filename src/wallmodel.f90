!     Module for LES wall-models
Module wallmodel

  Use iso_fortran_env, Only : error_unit, Int32, Int64
  Use global
  Use mpi
  Use interpolation
  Use boundary_conditions

  Implicit None

  ! Log-law constants
  Real(Int64), Parameter :: kappa_wm  = 0.41d0   ! von Karman constant
  Real(Int64), Parameter :: B_wm      = 5.2d0    ! log-law intercept
  Integer(Int32), Parameter :: n_iter_wm = 20    ! Newton iterations

  ! Reichardt (1951) composite law-of-the-wall constants
  Real(Int64), Parameter :: REICH_A1  = 11.0d0
  Real(Int64), Parameter :: REICH_A2  = 0.33d0
  Real(Int64), Parameter :: c_buf_wm  = B_wm - Log(kappa_wm)/kappa_wm

  ! Minimum y/z0 ratio for a grid point to be trusted as the rough-EQWM matching
  ! height (see j_match_ylo/yhi in global.f90)
  Real(Int64), Parameter :: MATCH_RATIO_MIN = 20d0

Contains

  !> Reichardt (1951) smooth u+(y+) law of the wall
  Pure Subroutine reichardt_uplus(yplus, uplus, duplus)
    !$acc routine seq
    Real(Int64), Intent(In)  :: yplus
    Real(Int64), Intent(Out) :: uplus, duplus
    Real(Int64) :: e1, e2, a1i

    a1i = 1d0 / REICH_A1
    e1  = Exp(-yplus * a1i)
    e2  = Exp(-REICH_A2 * yplus)

    uplus  = Log(1d0 + kappa_wm*yplus) / kappa_wm &
           + c_buf_wm * (1d0 - e1 - yplus*a1i*e2)
    duplus = 1d0 / (1d0 + kappa_wm*yplus) &
           + c_buf_wm * (a1i*e1 - a1i*e2 + yplus*a1i*REICH_A2*e2)
  End Subroutine reichardt_uplus

  !> Newton solve for u_tau from (u_ref, y_ref) via the Reichardt profile
  Subroutine solve_u_tau_reichardt(u_ref, y_ref, nu_l, u_tau)
    !$acc routine seq
    Real(Int64), Intent(In)  :: u_ref, y_ref, nu_l
    Real(Int64), Intent(Out) :: u_tau

    Real(Int64) :: yplus, uplus, duplus, f, fp, u_tau_new
    Integer(Int32) :: iter

    u_tau = Max(1d-3*u_ref, Sqrt(nu_l*u_ref/Max(y_ref,1d-14)))

    Do iter = 1, n_iter_wm
       yplus = u_tau * y_ref / nu_l
       Call reichardt_uplus(yplus, uplus, duplus)

       ! F(u_tau) = u_ref/u_tau - u+(y+) = 0; dF/du_tau adds the y+ chain term.
       f  =  u_ref / Max(u_tau, 1d-20) - uplus
       fp = -u_ref / Max(u_tau**2, 1d-20) - duplus * y_ref / nu_l

       u_tau_new = u_tau - f / ( fp + Sign(1d-14, fp) )
       u_tau_new = Min(Max(u_tau_new, 0.1d0*u_tau), 10d0*u_tau)

       If ( Abs(u_tau_new - u_tau) < 1d-6*u_tau_new ) Then
          u_tau = u_tau_new
          Exit
       End If
       u_tau = u_tau_new
    End Do

  End Subroutine solve_u_tau_reichardt

  !> Explicit fully-rough log-law u_tau from (u_ref, y_ref, z0); no viscous
  !  sublayer term -- valid once y_ref clears the roughness sublayer (y_ref >> z0)
  Pure Subroutine solve_u_tau_rough(u_ref, y_ref, z0, u_tau)
    !$acc routine seq
    Real(Int64), Intent(In)  :: u_ref, y_ref, z0
    Real(Int64), Intent(Out) :: u_tau

    Real(Int64) :: log_ratio

    log_ratio = Log( Max(y_ref, 2d0*z0) / Max(z0, 1d-8) )
    u_tau     = kappa_wm * u_ref / Max(log_ratio, 1d-3)

  End Subroutine solve_u_tau_rough

  !> Rough-wall counterpart to reichardt_uplus: u+ = ln(y/z0)/kappa at a given (dimensional) height y_eval --
  !  used by compute_ibm_wall_model to reconstruct the image-point velocity at the ghost distance once u_tau
  !  is known
  Pure Subroutine rough_uplus(y_eval, z0, uplus)
    !$acc routine seq
    Real(Int64), Intent(In)  :: y_eval, z0
    Real(Int64), Intent(Out) :: uplus

    uplus = Log( Max(y_eval, 2d0*z0) / Max(z0, 1d-8) ) / kappa_wm

  End Subroutine rough_uplus

  !> Dispatch the friction-velocity solve: smooth Reichardt EQWM (mode 1) or
  !  rough z0 log law (mode 2); z0 is unused (but still passed) in mode 1
  Subroutine solve_u_tau_wall(u_ref, y_ref, z0, nu_l, u_tau)
    !$acc routine seq
    Real(Int64), Intent(In)  :: u_ref, y_ref, z0, nu_l
    Real(Int64), Intent(Out) :: u_tau

    If ( flat_wall_model_flag == 2 ) Then
       Call solve_u_tau_rough(u_ref, y_ref, z0, u_tau)
    Else
       Call solve_u_tau_reichardt(u_ref, y_ref, nu_l, u_tau)
    End If

  End Subroutine solve_u_tau_wall

  !> Stability-corrected rough-wall u_tau, u_tau = kappa*u_ref/[ln(y_ref/z0) - psi_m(y_ref/L)], with L lagged
  !  from the thermal EQWM
  Pure Subroutine solve_u_tau_most(u_ref, y_ref, z0, L, u_tau)
    !$acc routine seq
    Real(Int64), Intent(In)  :: u_ref, y_ref, z0, L
    Real(Int64), Intent(Out) :: u_tau

    Real(Int64) :: psi_m, psi_h

    Call most_stability_functions(y_ref / Sign(Max(Abs(L), 1d-3), L), psi_m, psi_h)
    u_tau = kappa_wm * u_ref / Max( Log( Max(y_ref, 2d0*z0) / Max(z0, 1d-8) ) - psi_m, 1d-3 )

  End Subroutine solve_u_tau_most

  !> Businger-Dyer MOST stability functions psi_m/psi_h(zeta), zeta=y/L. Unstable (Paulson 1970 / Dyer 1974
  !  integrated form), stable (linear). zeta is clipped to +-2 -- these empirical forms aren't trusted, and
  !  can blow up, outside roughly that range.
  Pure Subroutine most_stability_functions(zeta, psi_m, psi_h)
    !$acc routine seq
    Real(Int64), Intent(In)  :: zeta
    Real(Int64), Intent(Out) :: psi_m, psi_h

    Real(Int64) :: x, zeta_c

    zeta_c = Max(Min(zeta, 2d0), -2d0)

    If ( zeta_c < 0d0 ) Then
       x     = (1d0 - 16d0*zeta_c)**0.25d0
       psi_m = 2d0*Log((1d0+x)/2d0) + Log((1d0+x**2)/2d0) - 2d0*Atan(x) + pi/2d0
       psi_h = 2d0*Log((1d0+x**2)/2d0)
    Else
       psi_m = -5d0*zeta_c
       psi_h = -5d0*zeta_c
    End If

  End Subroutine most_stability_functions

  !> Coupled MOST solve for (u_tau, theta_tau) and the Obukhov length L (Businger-Dyer, fixed point):
  !    u_tau     = kappa*u_ref  / [ln(y_ref/z0 ) - psi_m(y_ref/L)]
  !    theta_tau = kappa*dtheta / [ln(y_ref/z0h) - psi_h(y_ref/L)]
  !    L         = u_tau^2 / (kappa*beta_T*grav*theta_tau)   (neutral when beta_T*grav = 0)
  !  L is seeded from the caller's persisted value (1-2 passes when quasi-steady), updated in place. Neutral
  !  (psi_m=psi_h=0) reduces to solve_u_tau_rough/solve_theta_tau_rough.
  Subroutine solve_most(u_ref, dtheta, y_ref, z0, z0h, u_tau, theta_tau, L)
    !$acc routine seq
    Real(Int64), Intent(In)    :: u_ref, dtheta, y_ref, z0, z0h
    Real(Int64), Intent(Out)   :: u_tau, theta_tau
    Real(Int64), Intent(InOut) :: L

    Integer(Int32), Parameter :: MOST_MAX_ITER = 10
    Integer(Int32) :: iter
    Real(Int64) :: zeta, psi_m, psi_h, log_m, log_h, L_new

    Do iter = 1, MOST_MAX_ITER
       zeta = y_ref / Sign(Max(Abs(L), 1d-3), L)
       Call most_stability_functions(zeta, psi_m, psi_h)

       log_m = Log( Max(y_ref, 2d0*z0 ) / Max(z0,  1d-8) ) - psi_m
       log_h = Log( Max(y_ref, 2d0*z0h) / Max(z0h, 1d-8) ) - psi_h

       u_tau     = kappa_wm * u_ref  / Max(log_m, 1d-3)
       theta_tau = kappa_wm * dtheta / Max(log_h, 1d-3)

       If ( Abs(theta_tau) > 1d-12 .And. Abs(beta_T*grav) > 0d0 ) Then
          L_new = u_tau**2 / (kappa_wm * beta_T * grav * theta_tau)
       Else
          L_new = Sign(1d10, L)   ! no flux or no buoyancy -> neutral, huge |L|
       End If
       L_new = Sign( Max(Abs(L_new), 1d-3), L_new )

       If ( Abs(L_new - L) < 1d-3*Abs(L_new) ) Then
          L = L_new
          Exit
       End If
       L = L_new
    End Do

  End Subroutine solve_most

  !              Select wall model
  Subroutine compute_wall_model(U_,V_,W_)

    Real(Int64), Dimension(nx,  nyg, nzg), Intent(InOut) :: U_
    Real(Int64), Dimension(nxg, ny,  nzg), Intent(InOut) :: V_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(InOut) :: W_

    If ( y_bc_type == 0 .And. z_bc_type == 0 ) Return   ! no wall model meaning without a wall in either direction

    If ( y_bc_type == 1 ) Then
       If ( vof_flow < 1 .And. ( flat_wall_model_flag == 1 .Or. flat_wall_model_flag == 2 ) ) Then
          ! Flat-wall log-law EQWM (smooth Reichardt or rough z0): compute alpha from local u_tau
          Call compute_flat_wall_eqwm(U_, W_)
       Else
          ! Constant Robin alpha (no-slip or free-slip depending on bc_face_y*)
          Call compute_constant_alpha
       End If

       ! Rough-wall thermal coupling (neutral EQWM): only meaningful alongside the rough
       ! momentum EQWM, and only guarded here since Tscal is unallocated when Boussinesq is off
       If ( boussinesq_flag >= 1 .And. flat_wall_model_flag == 2 .And. &
            ( T_bc_bot == 2 .Or. T_bc_top == 2 ) ) Then
          Call compute_flat_wall_thermal_eqwm(U_, W_, Tscal)
       End If
    End If

    ! Spanwise (z) wall: smooth Reichardt EQWM only (rough is rejected at input); the wall-normal Robin
    ! coefficient is zero, so the pressure operator keeps its Neumann rows
    If ( z_bc_type == 1 .And. flat_wall_model_flag == 1 ) Then
       Call compute_flat_wall_eqwm_z(U_, V_)
    End If

    ! IBM surface wall model (ghost-cell EQWM)
    If ( vof_flow < 1 .And. ibm_input_mode >= 1 .And. ibm_wall_model_flag == 1 ) Then
       Call compute_ibm_wall_model(U_, V_, W_)
    End If

  End Subroutine compute_wall_model

  !> Equilibrium wall model for IBM ghost cells
  Subroutine compute_ibm_wall_model(U_, V_, W_)

    Use ibm, Only : ghost_u_idx, ghost_u_ref, n_ghost_u, ghost_u_nrm, ghost_u_yref, ghost_u_objid, ghost_u_dGB, ghost_u_dGI, &
                    ghost_v_idx, ghost_v_ref, n_ghost_v, ghost_v_nrm, ghost_v_yref, ghost_v_objid, ghost_v_dGB, ghost_v_dGI, &
                    ghost_w_idx, ghost_w_ref, n_ghost_w, ghost_w_nrm, ghost_w_yref, ghost_w_objid, ghost_w_dGB, ghost_w_dGI, &
                    U_wall, V_wall, W_wall, Uext, Vext, Wext, ibm_fill_ext_uvw, ext_fz_lo

    Real(Int64), Dimension(nx,  nyg, nzg), Intent(InOut) :: U_
    Real(Int64), Dimension(nxg, ny,  nzg), Intent(InOut) :: V_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(InOut) :: W_

    Integer(Int32) :: n, i, j, k, ir, jr, kr, oid, kwmin
    Real   (Int64) :: u_ref, u_tau, y_ref
    Real   (Int64) :: uI_x, uI_y, uI_z   ! image-point velocity (all 3 components)
    Real   (Int64) :: uI_n                ! wall-normal projection of image velocity
    Real   (Int64) :: uI_tx, uI_ty, uI_tz ! tangential part of image velocity
    Real   (Int64) :: u_tan               ! tangential magnitude at image point
    Real   (Int64) :: u_I_eqwm
    Real   (Int64) :: yplus, uplus_img, duplus_img
    Real   (Int64) :: nx_, ny_, nz_       ! unit inward wall normal
    Real   (Int64) :: r_gi                ! ghost-to-wall over ghost-to-image distance

    If ( ibm_method == 1 ) Return   ! staircase method: the wall stress comes from ibm_stress

    ! reference-cell velocities come from the extended copies (planes beyond the seam ghost plane)
    Call ibm_fill_ext_uvw(U_, V_, W_)
    kwmin = ext_fz_lo

    !--- EQWM for U ghost cells ---
    !$acc parallel loop present(U_,V_,W_,Uext,Vext,Wext,ghost_u_idx,ghost_u_ref,ghost_u_nrm,ghost_u_yref,ghost_u_dGB,ghost_u_dGI,ghost_u_objid,ibm_z0)
    Do n = 1, n_ghost_u
       i  = ghost_u_idx(1,n);  j  = ghost_u_idx(2,n);  k  = ghost_u_idx(3,n)
       ir = ghost_u_ref(1,n);  jr = ghost_u_ref(2,n);  kr = ghost_u_ref(3,n)
       oid = ghost_u_objid(n)
       nx_ = ghost_u_nrm(1,n);  ny_ = ghost_u_nrm(2,n);  nz_ = ghost_u_nrm(3,n)

       ! Reference-cell velocity averaging
       uI_x = 0.5d0 * (Uext(ir-1, jr, kr) + Uext(ir, jr, kr))
       uI_y = 0.5d0 * (Vext(ir, Max(jr-1,2), kr) + Vext(ir, jr, kr))
       uI_z = 0.5d0 * (Wext(ir, jr, Max(kr-1,kwmin)) + Wext(ir, jr, kr))

       ! Project out wall-normal component: u_tan = u_I - (u_I · n) n
       uI_n  = uI_x*nx_ + uI_y*ny_ + uI_z*nz_
       uI_tx = uI_x - uI_n*nx_
       uI_ty = uI_y - uI_n*ny_
       uI_tz = uI_z - uI_n*nz_
       u_tan = Sqrt(uI_tx**2 + uI_ty**2 + uI_tz**2)

       ! Wall-normal distance to reference cell (n_image_layers from surface)
       y_ref = ghost_u_yref(n)
       u_ref = u_tan

       ! Newton solve (smooth) or explicit log law (rough, per-object z0) for u_tau
       ! using nu only (excluding nu_t avoids SGS contamination of the wall-law).
       If ( ibm_z0(oid) > 0d0 ) Then
          Call solve_u_tau_rough(u_ref, y_ref, ibm_z0(oid), u_tau)
          Call rough_uplus( Min(ghost_u_dGI(n)-ghost_u_dGB(n), y_ref), ibm_z0(oid), uplus_img )
       Else
          Call solve_u_tau_reichardt(u_ref, y_ref, nu, u_tau)
          yplus = Min(ghost_u_dGI(n)-ghost_u_dGB(n), y_ref) * u_tau / nu
          Call reichardt_uplus(yplus, uplus_img, duplus_img)
       End If
       ! EQWM image-point capping at y_ref
       u_I_eqwm = u_tau * uplus_img
       r_gi = ghost_u_dGB(n) / ghost_u_dGI(n)

       ! Two-point reconstruction U_G = (U_wall - r*U_I)/(1-r), r = dGB/dGI (the image sits dGI-dGB from the wall,
       ! not dGB, once dGI is clamped to n_image_layers*dymin); r = 0.5 is the plain mirror 2*U_wall - U_I
       If ( u_tan > 1d-14 ) Then
          U_(i, j, k) = ( U_wall - r_gi*uI_tx * u_I_eqwm / u_tan ) / (1d0 - r_gi)
       Else
          U_(i, j, k) = U_wall
       End If
    End Do
    !$acc end parallel loop

    !--- EQWM for V ghost cells ---
    !$acc parallel loop present(U_,V_,W_,Uext,Vext,Wext,ghost_v_idx,ghost_v_ref,ghost_v_nrm,ghost_v_yref,ghost_v_dGB,ghost_v_dGI,ghost_v_objid,ibm_z0)
    Do n = 1, n_ghost_v
       i  = ghost_v_idx(1,n);  j  = ghost_v_idx(2,n);  k  = ghost_v_idx(3,n)
       ir = ghost_v_ref(1,n);  jr = ghost_v_ref(2,n);  kr = ghost_v_ref(3,n)
       oid = ghost_v_objid(n)
       nx_ = ghost_v_nrm(1,n);  ny_ = ghost_v_nrm(2,n);  nz_ = ghost_v_nrm(3,n)

       uI_x = 0.5d0 * (Uext(ir-1, jr, kr) + Uext(ir, jr, kr))
       uI_y = 0.5d0 * (Vext(ir, Max(jr-1,2), kr) + Vext(ir, jr, kr))
       uI_z = 0.5d0 * (Wext(ir, jr, Max(kr-1,kwmin)) + Wext(ir, jr, kr))

       uI_n  = uI_x*nx_ + uI_y*ny_ + uI_z*nz_
       uI_tx = uI_x - uI_n*nx_
       uI_ty = uI_y - uI_n*ny_
       uI_tz = uI_z - uI_n*nz_
       u_tan = Sqrt(uI_tx**2 + uI_ty**2 + uI_tz**2)

       y_ref = ghost_v_yref(n)
       u_ref = u_tan

       If ( ibm_z0(oid) > 0d0 ) Then
          Call solve_u_tau_rough(u_ref, y_ref, ibm_z0(oid), u_tau)
          Call rough_uplus( Min(ghost_v_dGI(n)-ghost_v_dGB(n), y_ref), ibm_z0(oid), uplus_img )
       Else
          Call solve_u_tau_reichardt(u_ref, y_ref, nu, u_tau)
          yplus = Min(ghost_v_dGI(n)-ghost_v_dGB(n), y_ref) * u_tau / nu
          Call reichardt_uplus(yplus, uplus_img, duplus_img)
       End If
       u_I_eqwm = u_tau * uplus_img
       r_gi = ghost_v_dGB(n) / ghost_v_dGI(n)

       If ( u_tan > 1d-14 ) Then
          V_(i, j, k) = ( V_wall - r_gi*uI_ty * u_I_eqwm / u_tan ) / (1d0 - r_gi)
       Else
          V_(i, j, k) = V_wall
       End If
    End Do
    !$acc end parallel loop

    !--- EQWM for W ghost cells ---
    !$acc parallel loop present(U_,V_,W_,Uext,Vext,Wext,ghost_w_idx,ghost_w_ref,ghost_w_nrm,ghost_w_yref,ghost_w_dGB,ghost_w_dGI,ghost_w_objid,ibm_z0)
    Do n = 1, n_ghost_w
       i  = ghost_w_idx(1,n);  j  = ghost_w_idx(2,n);  k  = ghost_w_idx(3,n)
       ir = ghost_w_ref(1,n);  jr = ghost_w_ref(2,n);  kr = ghost_w_ref(3,n)
       oid = ghost_w_objid(n)
       nx_ = ghost_w_nrm(1,n);  ny_ = ghost_w_nrm(2,n);  nz_ = ghost_w_nrm(3,n)

       uI_x = 0.5d0 * (Uext(ir-1, jr, kr) + Uext(ir, jr, kr))
       uI_y = 0.5d0 * (Vext(ir, Max(jr-1,2), kr) + Vext(ir, jr, kr))
       uI_z = 0.5d0 * (Wext(ir, jr, Max(kr-1,kwmin)) + Wext(ir, jr, kr))

       uI_n  = uI_x*nx_ + uI_y*ny_ + uI_z*nz_
       uI_tx = uI_x - uI_n*nx_
       uI_ty = uI_y - uI_n*ny_
       uI_tz = uI_z - uI_n*nz_
       u_tan = Sqrt(uI_tx**2 + uI_ty**2 + uI_tz**2)

       y_ref = ghost_w_yref(n)
       u_ref = u_tan

       If ( ibm_z0(oid) > 0d0 ) Then
          Call solve_u_tau_rough(u_ref, y_ref, ibm_z0(oid), u_tau)
          Call rough_uplus( Min(ghost_w_dGI(n)-ghost_w_dGB(n), y_ref), ibm_z0(oid), uplus_img )
       Else
          Call solve_u_tau_reichardt(u_ref, y_ref, nu, u_tau)
          yplus = Min(ghost_w_dGI(n)-ghost_w_dGB(n), y_ref) * u_tau / nu
          Call reichardt_uplus(yplus, uplus_img, duplus_img)
       End If
       u_I_eqwm = u_tau * uplus_img
       r_gi = ghost_w_dGB(n) / ghost_w_dGI(n)

       If ( u_tan > 1d-14 ) Then
          W_(i, j, k) = ( W_wall - r_gi*uI_tz * u_I_eqwm / u_tan ) / (1d0 - r_gi)
       Else
          W_(i, j, k) = W_wall
       End If
    End Do
    !$acc end parallel loop

    ! the EQWM values just written into ghost cells next to a rank seam are stale in the neighbour's halo
    ! copy until refreshed
    If ( nprocs > 1 ) Call exchange_velocity_halos

  End Subroutine compute_ibm_wall_model

  !> Advance the temporal filter of the flat-wall EQWM input by one time step (wm_filter_mode == 1): the
  !  tangential velocity vector at the matching height is relaxed with eps = dt/Tf, Tf =
  !  wm_filter_Tf_fac*y_match/(kappa*u_tau) from the u_tau of the last wall-model call. Called once per step,
  !  so the RK stages all see the same filtered input. The first call seeds with the raw field.
  Subroutine update_wm_filter(U_, W_)

    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In) :: U_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(In) :: W_

    Integer(Int32) :: i, k, iw, jm
    Real   (Int64) :: eps, ym, kap
    Logical        :: seed

    If ( wm_filter_mode /= 1 ) Return
    seed = .Not. wmf_seeded
    kap  = kappa_wm

    Do iw = 1, 2
       jm = Merge(j_match_ylo, j_match_yhi, iw == 1)
       ym = Max(Merge(yg(jm), Ly - yg(jm), iw == 1), 1d-14)

       !$acc parallel loop collapse(2) present(U_,W_,wmf_ux,wmf_wx,wmf_tx)
       Do k = 2, nzg-1
          Do i = 2, nx-1
             eps = 1d0
             If ( .Not. seed .And. wmf_tx(i,iw,k) > 0d0 ) eps = Min(1d0, dt*kap*wmf_tx(i,iw,k)/(wm_filter_Tf_fac*ym))
             wmf_ux(i,iw,k) = (1d0-eps)*wmf_ux(i,iw,k) + eps*U_(i,jm,k)
             wmf_wx(i,iw,k) = (1d0-eps)*wmf_wx(i,iw,k) + eps*0.5d0*(W_(i,jm,k-1) + W_(i,jm,k))
          End Do
       End Do
       !$acc end parallel loop

       !$acc parallel loop collapse(2) present(U_,W_,wmf_uz,wmf_wz,wmf_tz)
       Do k = 2, nz-1
          Do i = 2, nxg-1
             eps = 1d0
             If ( .Not. seed .And. wmf_tz(i,iw,k) > 0d0 ) eps = Min(1d0, dt*kap*wmf_tz(i,iw,k)/(wm_filter_Tf_fac*ym))
             wmf_uz(i,iw,k) = (1d0-eps)*wmf_uz(i,iw,k) + eps*0.5d0*(U_(i-1,jm,k) + U_(i,jm,k))
             wmf_wz(i,iw,k) = (1d0-eps)*wmf_wz(i,iw,k) + eps*W_(i,jm,k)
          End Do
       End Do
       !$acc end parallel loop
    End Do

    wmf_seeded = .True.

  End Subroutine update_wm_filter

  !  Flat-wall equilibrium wall model — local per-point EQWM
  Subroutine compute_flat_wall_eqwm(U_, W_)

    ! Local per-point EQWM for flat channel walls. u_tau comes from the log law at the matching height (nu
    ! only: nu_t would contaminate the wall law); the wall shear u_tau^2 along the first-cell velocity goes
    ! to tau_x / tau_z, which compute_rhs_u / _w use in place of the molecular wall-edge flux. The ghost rows
    ! stay a no-slip mirror (alpha = 0): a Robin slip length that reproduced the stress would be negative for
    ! y+ > ~10, and a ghost far from the interior value corrupts the SGS gradient at j=2.

    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In) :: U_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(In) :: W_

    Integer(Int32) :: i, k
    Real   (Int64) :: u_ref, u_match, y_match_lo, y_match_hi, u_tau, W_at_pt, W_match, num
    Logical        :: most_lo, most_hi

    most_lo = boussinesq_flag >= 1 .And. flat_wall_model_flag == 2 .And. T_bc_bot == 2
    most_hi = boussinesq_flag >= 1 .And. flat_wall_model_flag == 2 .And. T_bc_top == 2

    y_match_lo = Max(yg(j_match_ylo), 1d-14)
    y_match_hi = Max(Ly - yg(j_match_yhi), 1d-14)

    !  U faces (nx × nyg × nzg)
    !$acc parallel loop collapse(2) present(U_,W_,alpha_x,tau_x,L_obukhov_ylo,L_obukhov_yhi,wmf_ux,wmf_wx,wmf_tx)
    Do k = 2, nzg-1
       Do i = 2, nx-1
          alpha_x(i, 1, k) = 1.0e10_8;  tau_x(i, 1, k) = 0d0     ! free-slip: Neumann, no stress
          If ( bc_face_ylo /= 2 ) Then
             W_at_pt = 0.5d0*(W_(i, 2, k-1) + W_(i, 2, k))
             u_ref   = Sqrt(U_(i, 2, k)**2 + W_at_pt**2)
             W_match = 0.5d0*(W_(i, j_match_ylo, k-1) + W_(i, j_match_ylo, k))
             u_match = Sqrt(U_(i, j_match_ylo, k)**2 + W_match**2)
             num     = U_(i, 2, k)
             If ( wm_filter_mode == 1 ) Then
                u_match = Sqrt(wmf_ux(i,1,k)**2 + wmf_wx(i,1,k)**2)
                num     = wmf_ux(i,1,k);  u_ref = u_match
             End If
             If ( most_lo ) Then
                Call solve_u_tau_most(u_match, y_match_lo, z0_ylo, L_obukhov_ylo(i,k), u_tau)
             Else
                Call solve_u_tau_wall(u_match, y_match_lo, z0_ylo, nu, u_tau)
             End If
             alpha_x(i, 1, k) = 0d0
             wmf_tx(i, 1, k)  = u_tau
             tau_x(i, 1, k)   = u_tau**2 * num / Max(u_ref, 1d-30)
          End If

          alpha_x(i, 2, k) = 1.0e10_8;  tau_x(i, 2, k) = 0d0
          If ( bc_face_yhi /= 2 ) Then
             W_at_pt = 0.5d0*(W_(i, nyg-1, k-1) + W_(i, nyg-1, k))
             u_ref   = Sqrt(U_(i, nyg-1, k)**2 + W_at_pt**2)
             W_match = 0.5d0*(W_(i, j_match_yhi, k-1) + W_(i, j_match_yhi, k))
             u_match = Sqrt(U_(i, j_match_yhi, k)**2 + W_match**2)
             num     = U_(i, nyg-1, k)
             If ( wm_filter_mode == 1 ) Then
                u_match = Sqrt(wmf_ux(i,2,k)**2 + wmf_wx(i,2,k)**2)
                num     = wmf_ux(i,2,k);  u_ref = u_match
             End If
             If ( most_hi ) Then
                Call solve_u_tau_most(u_match, y_match_hi, z0_yhi, L_obukhov_yhi(i,k), u_tau)
             Else
                Call solve_u_tau_wall(u_match, y_match_hi, z0_yhi, nu, u_tau)
             End If
             alpha_x(i, 2, k) = 0d0
             wmf_tx(i, 2, k)  = u_tau
             tau_x(i, 2, k)   = -u_tau**2 * num / Max(u_ref, 1d-30)
          End If
       End Do
    End Do
    !$acc end parallel loop

    ! Fill x-halo planes (periodic in x), z-halo planes (copy from nearest interior; avoids extra MPI
    ! exchange)
    !$acc kernels present(alpha_x,tau_x)
    alpha_x( 1, :, :) = alpha_x(   2, :, :)
    alpha_x(nx, :, :) = alpha_x(nx-1, :, :)
    alpha_x(:, :,     1) = alpha_x(:, :,       2)
    alpha_x(:, :, nzg  ) = alpha_x(:, :, nzg-1  )
    tau_x( 1, :, :) = tau_x(   2, :, :)
    tau_x(nx, :, :) = tau_x(nx-1, :, :)
    tau_x(:, :,     1) = tau_x(:, :,       2)
    tau_x(:, :, nzg  ) = tau_x(:, :, nzg-1  )
    !$acc end kernels

    !  W faces (nxg × nyg × nz)
    !$acc parallel loop collapse(2) present(U_,W_,alpha_z,tau_z,L_obukhov_ylo,L_obukhov_yhi,wmf_uz,wmf_wz,wmf_tz)
    Do k = 2, nz-1
       Do i = 2, nxg-1
          alpha_z(i, 1, k) = 1.0e10_8;  tau_z(i, 1, k) = 0d0
          If ( bc_face_ylo /= 2 ) Then
             u_ref   = Sqrt((0.5d0*(U_(i-1, 2, k) + U_(i, 2, k)))**2 + W_(i, 2, k)**2)
             u_match = Sqrt((0.5d0*(U_(i-1, j_match_ylo, k) + U_(i, j_match_ylo, k)))**2 + W_(i, j_match_ylo, k)**2)
             num     = W_(i, 2, k)
             If ( wm_filter_mode == 1 ) Then
                u_match = Sqrt(wmf_uz(i,1,k)**2 + wmf_wz(i,1,k)**2)
                num     = wmf_wz(i,1,k);  u_ref = u_match
             End If
             If ( most_lo ) Then
                Call solve_u_tau_most(u_match, y_match_lo, z0_ylo, L_obukhov_ylo(i,k), u_tau)
             Else
                Call solve_u_tau_wall(u_match, y_match_lo, z0_ylo, nu, u_tau)
             End If
             alpha_z(i, 1, k) = 0d0
             wmf_tz(i, 1, k)  = u_tau
             tau_z(i, 1, k)   = u_tau**2 * num / Max(u_ref, 1d-30)
          End If

          alpha_z(i, 2, k) = 1.0e10_8;  tau_z(i, 2, k) = 0d0
          If ( bc_face_yhi /= 2 ) Then
             u_ref   = Sqrt((0.5d0*(U_(i-1, nyg-1, k) + U_(i, nyg-1, k)))**2 + W_(i, nyg-1, k)**2)
             u_match = Sqrt((0.5d0*(U_(i-1, j_match_yhi, k) + U_(i, j_match_yhi, k)))**2 + W_(i, j_match_yhi, k)**2)
             num     = W_(i, nyg-1, k)
             If ( wm_filter_mode == 1 ) Then
                u_match = Sqrt(wmf_uz(i,2,k)**2 + wmf_wz(i,2,k)**2)
                num     = wmf_wz(i,2,k);  u_ref = u_match
             End If
             If ( most_hi ) Then
                Call solve_u_tau_most(u_match, y_match_hi, z0_yhi, L_obukhov_yhi(i,k), u_tau)
             Else
                Call solve_u_tau_wall(u_match, y_match_hi, z0_yhi, nu, u_tau)
             End If
             alpha_z(i, 2, k) = 0d0
             wmf_tz(i, 2, k)  = u_tau
             tau_z(i, 2, k)   = -u_tau**2 * num / Max(u_ref, 1d-30)
          End If
       End Do
    End Do
    !$acc end parallel loop

    !$acc kernels present(alpha_z,alpha_y,tau_z)
    alpha_z(   1, :, :) = alpha_z(     2, :, :)
    alpha_z( nxg, :, :) = alpha_z( nxg-1, :, :)
    alpha_z(:, :,   1) = alpha_z(:, :,     2)
    alpha_z(:, :,  nz) = alpha_z(:, :, nz-1)
    tau_z(   1, :, :) = tau_z(     2, :, :)
    tau_z( nxg, :, :) = tau_z( nxg-1, :, :)
    tau_z(:, :,   1) = tau_z(:, :,     2)
    tau_z(:, :,  nz) = tau_z(:, :, nz-1)

    alpha_y = 0d0
    !$acc end kernels

  End Subroutine compute_flat_wall_eqwm

  !> Spanwise (z) flat-wall EQWM: smooth Reichardt log law only (flat_wall_model_flag==2 with z_bc_type==1 is
  !  rejected at input). U and V are tangential to a z wall; W stays exact no-penetration. The wall shear
  !  u_tau^2 along the first-cell velocity goes to tau_zu/tau_zv, which compute_rhs_u/_v use instead of the
  !  molecular wall-edge flux (as tau_x/tau_z at the y walls); the ghost planes stay a no-slip mirror. z is
  !  decomposed, so only the rank(s) owning z=0/z=Lz compute real values.
  Subroutine compute_flat_wall_eqwm_z(U_, V_)

    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In) :: U_
    Real(Int64), Dimension(nxg, ny,  nzg), Intent(In) :: V_

    Integer(Int32) :: i, j
    Real   (Int64) :: u_ref, v_ref, u_tau, z_ref_lo, z_ref_hi, V_at_pt, U_at_pt
    Logical        :: is_first, is_last
    Integer(Int32) :: partner

    Call z_periodic_partner(is_first, is_last, partner)

    z_ref_lo = Max(zg(2), 1d-14)
    z_ref_hi = Max(Lz - zg(nzg-1), 1d-14)

    If ( is_first ) Then
       !$acc parallel loop collapse(2) present(U_,V_,tau_zu)
       Do j = 2, nyg-1
          Do i = 2, nx-1
             V_at_pt = 0.25d0*(V_(i,j-1,2) + V_(i,j,2) + V_(i+1,j-1,2) + V_(i+1,j,2))
             u_ref   = Sqrt(U_(i,j,2)**2 + V_at_pt**2)
             Call solve_u_tau_reichardt(u_ref, z_ref_lo, nu, u_tau)
             tau_zu(i,j,1) = u_tau**2 * U_(i,j,2) / Max(u_ref, 1d-30)
          End Do
       End Do
       !$acc end parallel loop
       !$acc parallel loop collapse(2) present(U_,V_,tau_zv)
       Do j = 2, ny-1
          Do i = 2, nxg-1
             U_at_pt = 0.25d0*(U_(i-1,j,2) + U_(i,j,2) + U_(i-1,j+1,2) + U_(i,j+1,2))
             v_ref   = Sqrt(V_(i,j,2)**2 + U_at_pt**2)
             Call solve_u_tau_reichardt(v_ref, z_ref_lo, nu, u_tau)
             tau_zv(i,j,1) = u_tau**2 * V_(i,j,2) / Max(v_ref, 1d-30)
          End Do
       End Do
       !$acc end parallel loop
    End If
    If ( is_last ) Then
       !$acc parallel loop collapse(2) present(U_,V_,tau_zu)
       Do j = 2, nyg-1
          Do i = 2, nx-1
             V_at_pt = 0.25d0*(V_(i,j-1,nzg-1) + V_(i,j,nzg-1) + V_(i+1,j-1,nzg-1) + V_(i+1,j,nzg-1))
             u_ref   = Sqrt(U_(i,j,nzg-1)**2 + V_at_pt**2)
             Call solve_u_tau_reichardt(u_ref, z_ref_hi, nu, u_tau)
             tau_zu(i,j,2) = -u_tau**2 * U_(i,j,nzg-1) / Max(u_ref, 1d-30)
          End Do
       End Do
       !$acc end parallel loop
       !$acc parallel loop collapse(2) present(U_,V_,tau_zv)
       Do j = 2, ny-1
          Do i = 2, nxg-1
             U_at_pt = 0.25d0*(U_(i-1,j,nzg-1) + U_(i,j,nzg-1) + U_(i-1,j+1,nzg-1) + U_(i,j+1,nzg-1))
             v_ref   = Sqrt(V_(i,j,nzg-1)**2 + U_at_pt**2)
             Call solve_u_tau_reichardt(v_ref, z_ref_hi, nu, u_tau)
             tau_zv(i,j,2) = -u_tau**2 * V_(i,j,nzg-1) / Max(v_ref, 1d-30)
          End Do
       End Do
       !$acc end parallel loop
    End If

  End Subroutine compute_flat_wall_eqwm_z

  !> Flat-wall rough-EQWM thermal coupling: the kinematic wall heat flux u_tau*theta_tau of the iterated MOST
  !  law at the matching height is stored in qT_wall as the wall-edge flux kappa*dT/dy that replaces the
  !  diffusive flux of the first-cell balance (the temperature analogue of tau_x/tau_z). The ghost row is
  !  zero-gradient. The Obukhov length it stores is read one step later by compute_flat_wall_eqwm for the
  !  momentum stress. Only active on walls where T_bc_bot/top==2.
  Subroutine compute_flat_wall_thermal_eqwm(U_, W_, T_)

    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In) :: U_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(In) :: W_
    Real(Int64), Dimension(nxg, nyg, nzg), Intent(In) :: T_

    Integer(Int32) :: i, k
    Real   (Int64) :: u_match, u_tau, theta_tau, y_match_lo, y_match_hi, U_at_pt, W_at_pt

    y_match_lo = Max(yg(j_match_ylo), 1d-14)
    y_match_hi = Max(Ly - yg(j_match_yhi), 1d-14)

    !$acc parallel loop collapse(2) present(U_,W_,T_,qT_wall,L_obukhov_ylo,L_obukhov_yhi,yg)
    Do k = 2, nzg-1
       Do i = 2, nxg-1

          If ( T_bc_bot == 2 ) Then
             U_at_pt = 0.5d0*(U_(i-1, j_match_ylo, k) + U_(i, j_match_ylo, k))
             W_at_pt = 0.5d0*(W_(i, j_match_ylo, Max(k-1,2)) + W_(i, j_match_ylo, k))
             u_match = Sqrt(U_at_pt**2 + W_at_pt**2)
             Call solve_most(u_match, T_(i, j_match_ylo, k) - T_wall_bot, y_match_lo, z0_ylo, z0h_ylo, &
                              u_tau, theta_tau, L_obukhov_ylo(i,k))
             qT_wall(i, 1, k) = u_tau * theta_tau
          End If

          If ( T_bc_top == 2 ) Then
             U_at_pt = 0.5d0*(U_(i-1, j_match_yhi, k) + U_(i, j_match_yhi, k))
             W_at_pt = 0.5d0*(W_(i, j_match_yhi, Max(k-1,2)) + W_(i, j_match_yhi, k))
             u_match = Sqrt(U_at_pt**2 + W_at_pt**2)
             Call solve_most(u_match, T_(i, j_match_yhi, k) - T_wall_top, y_match_hi, z0_yhi, z0h_yhi, &
                              u_tau, theta_tau, L_obukhov_yhi(i,k))
             qT_wall(i, 2, k) = -u_tau * theta_tau
          End If

       End Do
    End Do
    !$acc end parallel loop

  End Subroutine compute_flat_wall_thermal_eqwm

  !> Sums over this rank's interior wall-parallel columns of the y-wall model state, for the wall_diag.dat
  !  monitor file: s = (u_tau lower, u_tau upper, qT lower, qT upper, 1/L lower, 1/L upper, number of
  !  columns); the thermal sums stay zero unless thermal=.True.
  Subroutine wall_diag_sums(thermal, s)

    Logical,                    Intent(In)  :: thermal
    Real(Int64), Dimension(7),  Intent(Out) :: s

    Integer(Int32) :: i, k
    Real   (Int64) :: s1, s2, s3, s4, s5, s6

    s1 = 0d0;  s2 = 0d0;  s3 = 0d0;  s4 = 0d0;  s5 = 0d0;  s6 = 0d0
    !$acc parallel loop collapse(2) reduction(+:s1,s2,s3,s4,s5,s6) present(wmf_tx,qT_wall,L_obukhov_ylo,L_obukhov_yhi)
    Do k = 2, nzg-1
       Do i = 2, nx-1
          s1 = s1 + wmf_tx(i,1,k);  s2 = s2 + wmf_tx(i,2,k)
          If ( thermal ) Then
             s3 = s3 + qT_wall(i,1,k);  s4 = s4 + qT_wall(i,2,k)
             s5 = s5 + 1d0/L_obukhov_ylo(i,k);  s6 = s6 + 1d0/L_obukhov_yhi(i,k)
          End If
       End Do
    End Do
    !$acc end parallel loop
    s = (/ s1, s2, s3, s4, s5, s6, Real((nx-2)*(nzg-2), Int64) /)

  End Subroutine wall_diag_sums

  !> Set constant Robin BC alpha for y-walls (bc_face=1 -> Dirichlet no-slip alpha=0; bc_face=2 -> Neumann
  !  free-slip alpha=1e10)
  Subroutine compute_constant_alpha

    Real(Int64) :: alpha_lo, alpha_hi

    alpha_lo = Merge(1.0e10_8, 0d0, bc_face_ylo == 2)
    alpha_hi = Merge(1.0e10_8, 0d0, bc_face_yhi == 2)

    !$acc kernels present(alpha_x,alpha_y,alpha_z)
    alpha_x(1:nx,  1, 1:nzg) = alpha_lo
    alpha_x(1:nx,  2, 1:nzg) = alpha_hi
    alpha_y                  = 0d0
    alpha_z(1:nxg, 1, 1:nz ) = alpha_lo
    alpha_z(1:nxg, 2, 1:nz ) = alpha_hi
    !$acc end kernels

  End Subroutine compute_constant_alpha

End Module wallmodel

