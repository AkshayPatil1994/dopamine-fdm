!> Exact Reynolds stress transport budget for all six R_ij = <u_i' u_j'> (Pope 2000 Section 7.4, Eq. 7.176)
Module reynolds_stress_budget

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi

  Implicit None
  Private

  ! ── public interface ─────────────────────────────────────────────────────
  Public :: init_rsb, accumulate_rsb, output_rsb, finalize_rsb
  Public :: reduce_to_rank0_4d
  Public :: n_accum    ! exposed so main.f90 can gate output_rsb calls

  ! component index helpers: 6 independent symmetric-tensor components in order 1=11,2=22,3=33,4=12,5=13,6=23
  Integer(Int32), Parameter :: N_COMP = 6

  ! ── homogeneous direction flags ──────────────────────────────────────────
  Logical :: hom_x = .False., hom_z = .False.

  ! ── output grid sizes after homogeneous averaging ───────────────────────
  !  These are set in init_rsb and never change.
  Integer(Int32) :: out_nx, out_ny, out_nz   ! = nxm_global, nym_global, nzm_global
                                              !   or 1 along homogeneous dirs

  ! ── accumulation counter ─────────────────────────────────────────────────
  Integer(Int32) :: n_accum = 0        ! steps accumulated in current window
  ! physical time accumulated in the current window; accumulators are dt-weighted, so adaptive dt does not
  ! bias averages
  Real   (Int64) :: t_accum = 0d0
  Integer(Int32) :: nsamples = 0       ! windows written so far (across restarts)

  ! accumulators (cell-centre, local z-slab): shape (nxm, nym_global, nzm); MPI decomposition is along z only
  Real(Int64), Allocatable :: acc_U(:,:,:), acc_V(:,:,:), acc_W(:,:,:)
  Real(Int64), Allocatable :: acc_P(:,:,:), acc_Nut(:,:,:)   ! acc_Nut: <nu_t>, for the mean part of the SGS dissipation

  !  2nd moments  (UiUj raw: UU, VV, WW, UV, UW, VW)
  Real(Int64), Allocatable :: acc_UiUj(:,:,:,:)    ! (6, nxm, nym_global, nzm)

  !  Velocity-gradient products for resolved dissipation and production
  !  (dUi/dxk)(dUj/dxk)  →  6 components × 3 grad directions
  Real(Int64), Allocatable :: acc_GijRes(:,:,:,:)   ! (6, nxm, nym_global, nzm)

  !  SGS: 6 components of  2 nu_t s_ij'   where s_ij' = 0.5(du_i'/dx_j + du_j'/dx_i)
  Real(Int64), Allocatable :: acc_GijSGS(:,:,:,:)   ! (6, nxm, nym_global, nzm)

  !  Pressure-strain raw: p * (dui/dxj + duj/dxi) for each of 6 components
  Real(Int64), Allocatable :: acc_PiStrain(:,:,:,:) ! (6, nxm, nym_global, nzm)

  !  Pressure-velocity for pressure diffusion: PU, PV, PW
  Real(Int64), Allocatable :: acc_PVel(:,:,:,:)     ! (3, nxm, nym_global, nzm)

  ! Triple correlations for turbulent diffusion, d<u_i'u_j'u_k'>/dx_k: flux divergences stored per direction
  ! (UiUj*V' for 6 pairs)
  Real(Int64), Allocatable :: acc_TijY(:,:,:,:)    ! (6, nxm, nym_global, nzm)
  Real(Int64), Allocatable :: acc_TijX(:,:,:,:)    ! (6, nxm, nym_global, nzm)  ! only if !hom_x
  Real(Int64), Allocatable :: acc_TijZ(:,:,:,:)    ! (6, nxm, nym_global, nzm)  ! only if !hom_z

  ! Boussinesq T statistics (boussinesq_flag>=1 only): mean, variance, heat flux <u_i'T'>
  Real(Int64), Allocatable :: acc_T(:,:,:), acc_TT(:,:,:)
  Real(Int64), Allocatable :: acc_UiT(:,:,:,:)   ! (3, nxm, nym_global, nzm): uT, vT, wT

Contains

  !> init_rsb: parses rsb_hom_dir, allocates accumulators, opens/appends output files (restart-aware)
  Subroutine init_rsb

    Character(200) :: hd
    Integer(Int32) :: ios, meta_unit, existing_samples
    Character(300) :: meta_path
    Logical        :: meta_exists

    If ( rsb_active /= 1 ) Return

    ! ── parse homogeneous direction string ───────────────────────────────
    hd = Trim(Adjustl(rsb_hom_dir))
    hom_x = ( Index(hd,'x') > 0 .Or. Index(hd,'X') > 0 )
    hom_z = ( Index(hd,'z') > 0 .Or. Index(hd,'Z') > 0 )

    out_nx = Merge(1, nxm_global, hom_x)
    out_ny = nym_global
    out_nz = Merge(1, nzm_global, hom_z)

    If ( myid == 0 ) Then
       Write(*,'(A)')       ' RSB: Reynolds stress budget enabled.'
       Write(*,'(A,A)')     '   hom_dir   = ', Trim(hd)
       Write(*,'(A,3I5)')   '   out shape = ', out_nx, out_ny, out_nz
       Write(*,'(A,I8)')    '   rsb_freq  = ', rsb_freq
       Write(*,'(A,I8)')    '   rsb_nstart= ', rsb_nstart

       ! ── ensure output directory exists ──────────────────────────────
       Call ensure_rsb_dir
    End If

    ! ── restart: read existing sample count from meta file ───────────────
    nsamples = 0
    If ( restart == 1 .And. myid == 0 ) Then
       meta_path = Trim(rsb_fileout) // '.meta'
       Inquire(file=Trim(meta_path), exist=meta_exists)
       If ( meta_exists ) Then
          Open(newunit=meta_unit, file=Trim(meta_path), status='old', &
               action='read', iostat=ios)
          If ( ios == 0 ) Then
             Call parse_meta_nsamples(meta_unit, existing_samples)
             Close(meta_unit)
             nsamples = existing_samples
             Write(*,'(A,I8,A)') '   RSB restart: found ', nsamples, &
                  ' existing samples; will append.'
          End If
       Else
          Write(*,'(A)') '   RSB restart: no meta file found; starting fresh.'
       End If
    End If
    ! Broadcast nsamples so all ranks are consistent
    Call MPI_Bcast(nsamples, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    ! ── allocate accumulator arrays (local z-slab) ────────────────────────
    Allocate( acc_U      (  nxm, nym_global, nzm) )
    Allocate( acc_V      (  nxm, nym_global, nzm) )
    Allocate( acc_W      (  nxm, nym_global, nzm) )
    Allocate( acc_P      (  nxm, nym_global, nzm) )
    Allocate( acc_Nut    (  nxm, nym_global, nzm) )
    Allocate( acc_UiUj   (6,nxm, nym_global, nzm) )
    Allocate( acc_GijRes (6,nxm, nym_global, nzm) )
    Allocate( acc_GijSGS (6,nxm, nym_global, nzm) )
    Allocate( acc_PiStrain(6,nxm,nym_global, nzm) )
    Allocate( acc_PVel   (3,nxm, nym_global, nzm) )
    Allocate( acc_TijY   (6,nxm, nym_global, nzm) )
    If ( .Not. hom_x ) Allocate( acc_TijX(6,nxm,nym_global,nzm) )
    If ( .Not. hom_z ) Allocate( acc_TijZ(6,nxm,nym_global,nzm) )
    If ( boussinesq_flag >= 1 ) Then
       Allocate( acc_T (nxm, nym_global, nzm) )
       Allocate( acc_TT(nxm, nym_global, nzm) )
       Allocate( acc_UiT(3,nxm, nym_global, nzm) )
    End If

    Call zero_accumulators

    ! fresh run: truncate any leftover files
    If ( restart == 0 .And. myid == 0 ) Then
       Call truncate_rsb_files
    End If

  End Subroutine init_rsb


  !> accumulate_rsb: each step once istep >= rsb_nstart; U/V/W to cell centres, gradients, raw moments
  Subroutine accumulate_rsb

    Integer(Int32) :: i, j, k
    Real(Int64)    :: uc, vc, wc, pc
    Real(Int64)    :: nut_c
    Real(Int64)    :: dudx, dudy, dudz
    Real(Int64)    :: dvdx, dvdy, dvdz
    Real(Int64)    :: dwdx, dwdy, dwdz
    Real(Int64)    :: sij_11, sij_22, sij_33
    Real(Int64)    :: sij_12, sij_13, sij_23
    Real(Int64)    :: inv_dx                     ! uniform-grid reciprocal
    Real(Int64)    :: inv_zg_km, inv_zg_kp       ! per-k z-grid reciprocals (cell-centre spacing)
    Real(Int64)    :: inv_dz_k                   ! per-k face-to-face spacing: 1/(z(k)-z(k-1))
    Real(Int64)    :: inv_yg_jm, inv_yg_jp       ! per-j y-grid reciprocals (cell-centre spacing)
    Real(Int64)    :: inv_dy_j                    ! per-j face-to-face spacing: 1/(y(j)-y(j-1))
    Real(Int64)    :: sm(3,3), gm(3,3)           ! strain rate and velocity-gradient tensors of the cell
    Integer(Int32) :: cc
    Integer(Int32), Parameter :: ci_(6) = (/ 1, 2, 3, 1, 1, 2 /), cj_(6) = (/ 1, 2, 3, 2, 3, 3 /)

    If ( rsb_active /= 1 ) Return
    If ( istep < rsb_nstart ) Return

    If ( boussinesq_flag >= 1 ) Then
       !$acc update host(Tscal)
    End If

    inv_dx = 1d0 / dx

    ! interior cell centres (i,j,k) map to accumulator index (i-1,j-1,k-1)
    Do k = 2, nzg-1
       ! per-k z-grid reciprocals (z may be stretched when z_bc_type==1)
       inv_zg_km = 1d0 / ( zg(k)   - zg(k-1) )
       inv_zg_kp = 1d0 / ( zg(k+1) - zg(k  ) )
       inv_dz_k  = 1d0 / ( z (k)   - z (k-1) )
       Do j = 2, nyg-1
          ! per-j y-grid reciprocals
          inv_yg_jm = 1d0 / ( yg(j)   - yg(j-1) )
          inv_yg_jp = 1d0 / ( yg(j+1) - yg(j  ) )
          inv_dy_j  = 1d0 / ( y (j)   - y (j-1) )  ! face-to-face: correct for V at y-faces
          Do i = 2, nxg-1

             ! IBM: skip solid cells
             If ( ibm_input_mode >= 1 ) Then
                If ( phi(i,j,k) < 0d0 ) Cycle
             End If

             ! ── cell-centre velocities and pressure ──────────────────────
             uc = 0.5d0 * ( U(i-1, j,   k  ) + U(i,   j,   k  ) )
             vc = 0.5d0 * ( V(i,   j-1, k  ) + V(i,   j,   k  ) )
             wc = 0.5d0 * ( W(i,   j,   k-1) + W(i,   j,   k  ) )
             pc = P(i, j, k)

             ! ── SGS eddy viscosity at cell centre ─────────────────────
             nut_c = 0d0
             If ( sgs_model > 0 ) nut_c = nu_t(i, j, k)

             ! ── accumulate 1st moments ───────────────────────────────
             acc_U(i-1,j-1,k-1) = acc_U(i-1,j-1,k-1) + dt_step*( uc )
             acc_V(i-1,j-1,k-1) = acc_V(i-1,j-1,k-1) + dt_step*( vc )
             acc_W(i-1,j-1,k-1) = acc_W(i-1,j-1,k-1) + dt_step*( wc )
             acc_P(i-1,j-1,k-1) = acc_P(i-1,j-1,k-1) + dt_step*( pc )
             acc_Nut(i-1,j-1,k-1) = acc_Nut(i-1,j-1,k-1) + dt_step*nut_c

             ! ── accumulate raw 2nd velocity moments (order: 11,22,33,12,13,23) ──
             acc_UiUj(1,i-1,j-1,k-1) = acc_UiUj(1,i-1,j-1,k-1) + dt_step*( uc*uc )
             acc_UiUj(2,i-1,j-1,k-1) = acc_UiUj(2,i-1,j-1,k-1) + dt_step*( vc*vc )
             acc_UiUj(3,i-1,j-1,k-1) = acc_UiUj(3,i-1,j-1,k-1) + dt_step*( wc*wc )
             acc_UiUj(4,i-1,j-1,k-1) = acc_UiUj(4,i-1,j-1,k-1) + dt_step*( uc*vc )
             acc_UiUj(5,i-1,j-1,k-1) = acc_UiUj(5,i-1,j-1,k-1) + dt_step*( uc*wc )
             acc_UiUj(6,i-1,j-1,k-1) = acc_UiUj(6,i-1,j-1,k-1) + dt_step*( vc*wc )

             ! ── pressure-velocity for pressure diffusion ─────────────
             acc_PVel(1,i-1,j-1,k-1) = acc_PVel(1,i-1,j-1,k-1) + dt_step*( pc*uc )
             acc_PVel(2,i-1,j-1,k-1) = acc_PVel(2,i-1,j-1,k-1) + dt_step*( pc*vc )
             acc_PVel(3,i-1,j-1,k-1) = acc_PVel(3,i-1,j-1,k-1) + dt_step*( pc*wc )

             ! ── Boussinesq temperature statistics (already cell-centred, no interpolation) ──
             If ( boussinesq_flag >= 1 ) Then
                acc_T (i-1,j-1,k-1) = acc_T (i-1,j-1,k-1) + dt_step*( Tscal(i,j,k) )
                acc_TT(i-1,j-1,k-1) = acc_TT(i-1,j-1,k-1) + dt_step*( Tscal(i,j,k)*Tscal(i,j,k) )
                acc_UiT(1,i-1,j-1,k-1) = acc_UiT(1,i-1,j-1,k-1) + dt_step*( uc*Tscal(i,j,k) )
                acc_UiT(2,i-1,j-1,k-1) = acc_UiT(2,i-1,j-1,k-1) + dt_step*( vc*Tscal(i,j,k) )
                acc_UiT(3,i-1,j-1,k-1) = acc_UiT(3,i-1,j-1,k-1) + dt_step*( wc*Tscal(i,j,k) )
             End If

             ! ── triple correlations for turbulent diffusion ───────────
             !  y-direction flux (always stored): u_i u_j v
             acc_TijY(1,i-1,j-1,k-1) = acc_TijY(1,i-1,j-1,k-1) + dt_step*( uc*uc*vc )
             acc_TijY(2,i-1,j-1,k-1) = acc_TijY(2,i-1,j-1,k-1) + dt_step*( vc*vc*vc )
             acc_TijY(3,i-1,j-1,k-1) = acc_TijY(3,i-1,j-1,k-1) + dt_step*( wc*wc*vc )
             acc_TijY(4,i-1,j-1,k-1) = acc_TijY(4,i-1,j-1,k-1) + dt_step*( uc*vc*vc )
             acc_TijY(5,i-1,j-1,k-1) = acc_TijY(5,i-1,j-1,k-1) + dt_step*( uc*wc*vc )
             acc_TijY(6,i-1,j-1,k-1) = acc_TijY(6,i-1,j-1,k-1) + dt_step*( vc*wc*vc )
             If ( .Not. hom_x ) Then
                acc_TijX(1,i-1,j-1,k-1) = acc_TijX(1,i-1,j-1,k-1) + dt_step*( uc*uc*uc )
                acc_TijX(2,i-1,j-1,k-1) = acc_TijX(2,i-1,j-1,k-1) + dt_step*( vc*vc*uc )
                acc_TijX(3,i-1,j-1,k-1) = acc_TijX(3,i-1,j-1,k-1) + dt_step*( wc*wc*uc )
                acc_TijX(4,i-1,j-1,k-1) = acc_TijX(4,i-1,j-1,k-1) + dt_step*( uc*vc*uc )
                acc_TijX(5,i-1,j-1,k-1) = acc_TijX(5,i-1,j-1,k-1) + dt_step*( uc*wc*uc )
                acc_TijX(6,i-1,j-1,k-1) = acc_TijX(6,i-1,j-1,k-1) + dt_step*( vc*wc*uc )
             End If
             If ( .Not. hom_z ) Then
                acc_TijZ(1,i-1,j-1,k-1) = acc_TijZ(1,i-1,j-1,k-1) + dt_step*( uc*uc*wc )
                acc_TijZ(2,i-1,j-1,k-1) = acc_TijZ(2,i-1,j-1,k-1) + dt_step*( vc*vc*wc )
                acc_TijZ(3,i-1,j-1,k-1) = acc_TijZ(3,i-1,j-1,k-1) + dt_step*( wc*wc*wc )
                acc_TijZ(4,i-1,j-1,k-1) = acc_TijZ(4,i-1,j-1,k-1) + dt_step*( uc*vc*wc )
                acc_TijZ(5,i-1,j-1,k-1) = acc_TijZ(5,i-1,j-1,k-1) + dt_step*( uc*wc*wc )
                acc_TijZ(6,i-1,j-1,k-1) = acc_TijZ(6,i-1,j-1,k-1) + dt_step*( vc*wc*wc )
             End If

             ! IBM: skip gradient stencils crossing the solid-fluid interface
             If ( ibm_input_mode >= 1 ) Then
                If ( phi(i-1,j,k) < 0d0 .Or. phi(i+1,j,k) < 0d0 .Or. &
                     phi(i,j-1,k) < 0d0 .Or. phi(i,j+1,k) < 0d0 .Or. &
                     phi(i,j,k-1) < 0d0 .Or. phi(i,j,k+1) < 0d0 ) Cycle
             End If

             ! ── velocity gradients ─────────────────────────────────────────────
             dudx = ( U(i,j,k) - U(i-1,j,k) ) * inv_dx
             dudy = 0.5d0*( (U(i,j,k)-U(i,j-1,k))*inv_yg_jm + &
                            (U(i,j+1,k)-U(i,j,k))*inv_yg_jp )
             dudz = 0.5d0*( (U(i,j,k)-U(i,j,k-1))*inv_zg_km + &
                            (U(i,j,k+1)-U(i,j,k))*inv_zg_kp )

             dvdx = 0.5d0*( (V(i,j,k)-V(i-1,j,k)) + &
                            (V(i+1,j,k)-V(i,j,k)) ) * inv_dx
             dvdy = ( V(i,j,k) - V(i,j-1,k) ) * inv_dy_j  ! V on y-faces: use face spacing
             dvdz = 0.5d0*( (V(i,j,k)-V(i,j,k-1))*inv_zg_km + &
                            (V(i,j,k+1)-V(i,j,k))*inv_zg_kp )

             dwdx = 0.5d0*( (W(i,j,k)-W(i-1,j,k)) + &
                            (W(i+1,j,k)-W(i,j,k)) ) * inv_dx
             dwdy = 0.5d0*( (W(i,j,k)-W(i,j-1,k))*inv_yg_jm + &
                            (W(i,j+1,k)-W(i,j,k))*inv_yg_jp )
             dwdz = ( W(i,j,k) - W(i,j,k-1) ) * inv_dz_k

             ! ── strain-rate tensor (symmetric part of grad u) ──────────
             sij_11 = dudx
             sij_22 = dvdy
             sij_33 = dwdz
             sij_12 = 0.5d0 * (dudy + dvdx)
             sij_13 = 0.5d0 * (dudz + dwdx)
             sij_23 = 0.5d0 * (dvdz + dwdy)

             ! ── resolved dissipation products: (dui/dxk)(duj/dxk) ─────
             ! Component 11: sum_k (du/dxk)^2
             acc_GijRes(1,i-1,j-1,k-1) = acc_GijRes(1,i-1,j-1,k-1) + dt_step*( &
                  dudx*dudx + dudy*dudy + dudz*dudz )
             ! Component 22: sum_k (dv/dxk)^2
             acc_GijRes(2,i-1,j-1,k-1) = acc_GijRes(2,i-1,j-1,k-1) + dt_step*( &
                  dvdx*dvdx + dvdy*dvdy + dvdz*dvdz )
             ! Component 33: sum_k (dw/dxk)^2
             acc_GijRes(3,i-1,j-1,k-1) = acc_GijRes(3,i-1,j-1,k-1) + dt_step*( &
                  dwdx*dwdx + dwdy*dwdy + dwdz*dwdz )
             ! Component 12: sum_k (du/dxk)(dv/dxk)
             acc_GijRes(4,i-1,j-1,k-1) = acc_GijRes(4,i-1,j-1,k-1) + dt_step*( &
                  dudx*dvdx + dudy*dvdy + dudz*dvdz )
             ! Component 13: sum_k (du/dxk)(dw/dxk)
             acc_GijRes(5,i-1,j-1,k-1) = acc_GijRes(5,i-1,j-1,k-1) + dt_step*( &
                  dudx*dwdx + dudy*dwdy + dudz*dwdz )
             ! Component 23: sum_k (dv/dxk)(dw/dxk)
             acc_GijRes(6,i-1,j-1,k-1) = acc_GijRes(6,i-1,j-1,k-1) + dt_step*( &
                  dvdx*dwdx + dvdy*dwdy + dvdz*dwdz )

             ! ── SGS dissipation 2 nu_t (s_ik d_k u_j + s_jk d_k u_i); its mean part is removed in compute_budget_terms ──
             sm(1,1) = sij_11;  sm(2,2) = sij_22;  sm(3,3) = sij_33
             sm(1,2) = sij_12;  sm(2,1) = sij_12;  sm(1,3) = sij_13;  sm(3,1) = sij_13;  sm(2,3) = sij_23;  sm(3,2) = sij_23
             gm(1,1) = dudx;  gm(2,1) = dudy;  gm(3,1) = dudz     ! gm(k,j) = d_k u_j
             gm(1,2) = dvdx;  gm(2,2) = dvdy;  gm(3,2) = dvdz
             gm(1,3) = dwdx;  gm(2,3) = dwdy;  gm(3,3) = dwdz
             Do cc = 1, 6
                acc_GijSGS(cc,i-1,j-1,k-1) = acc_GijSGS(cc,i-1,j-1,k-1) + dt_step*2d0*nut_c* &
                     Sum( sm(ci_(cc),:)*gm(:,cj_(cc)) + sm(cj_(cc),:)*gm(:,ci_(cc)) )
             End Do

             ! ── pressure-strain: p * (du_i/dx_j + du_j/dx_i) ────────
             acc_PiStrain(1,i-1,j-1,k-1) = acc_PiStrain(1,i-1,j-1,k-1) + dt_step*( 2d0*pc*dudx )
             acc_PiStrain(2,i-1,j-1,k-1) = acc_PiStrain(2,i-1,j-1,k-1) + dt_step*( 2d0*pc*dvdy )
             acc_PiStrain(3,i-1,j-1,k-1) = acc_PiStrain(3,i-1,j-1,k-1) + dt_step*( 2d0*pc*dwdz )
             acc_PiStrain(4,i-1,j-1,k-1) = acc_PiStrain(4,i-1,j-1,k-1) + dt_step*( pc*(dudy+dvdx) )
             acc_PiStrain(5,i-1,j-1,k-1) = acc_PiStrain(5,i-1,j-1,k-1) + dt_step*( pc*(dudz+dwdx) )
             acc_PiStrain(6,i-1,j-1,k-1) = acc_PiStrain(6,i-1,j-1,k-1) + dt_step*( pc*(dvdz+dwdy) )

          End Do
       End Do
    End Do

    n_accum = n_accum + 1
    t_accum = t_accum + dt_step

  End Subroutine accumulate_rsb


  !> output_rsb: every rsb_freq steps; reduces accumulators, forms central moments and all budget terms,
  !  appends a slice, resets
  Subroutine output_rsb

    ! allocated once on the first call and reused every rsb_freq window (Save + guarded Allocate), avoiding
    ! heap churn on these multi-MB rank-0 arrays
    Real(Int64), Allocatable, Save :: g_U(:,:,:),  g_V(:,:,:),  g_W(:,:,:)
    Real(Int64), Allocatable, Save :: g_P(:,:,:), g_Nut(:,:,:)
    Real(Int64), Allocatable, Save :: g_UiUj(:,:,:,:)
    Real(Int64), Allocatable, Save :: g_GijRes(:,:,:,:), g_GijSGS(:,:,:,:)
    Real(Int64), Allocatable, Save :: g_PiStrain(:,:,:,:), g_PVel(:,:,:,:)
    Real(Int64), Allocatable, Save :: g_TijY(:,:,:,:)
    Real(Int64), Allocatable, Save :: g_TijX(:,:,:,:), g_TijZ(:,:,:,:)
    Real(Int64), Allocatable, Save :: g_T(:,:,:), g_TT(:,:,:), g_UiT(:,:,:,:)

    ! ── budget term arrays (output grid: out_nx × out_ny × out_nz) ───────
    Real(Int64), Allocatable, Save :: Rij(:,:,:,:)     ! Reynolds stresses (central moments)
    Real(Int64), Allocatable, Save :: Pij(:,:,:,:)     ! production
    Real(Int64), Allocatable, Save :: epsRes(:,:,:,:)  ! resolved dissipation
    Real(Int64), Allocatable, Save :: epsSGS(:,:,:,:)  ! SGS dissipation
    Real(Int64), Allocatable, Save :: PiStrain(:,:,:,:)! pressure-strain
    Real(Int64), Allocatable, Save :: DTij(:,:,:,:)    ! turbulent diffusion
    Real(Int64), Allocatable, Save :: Dnuij(:,:,:,:)   ! viscous diffusion
    Real(Int64), Allocatable, Save :: PhiPij(:,:,:,:)  ! pressure diffusion
    Real(Int64), Allocatable, Save :: Umean(:,:,:,:)   ! mean velocities (3 components)
    Real(Int64), Allocatable, Save :: Resid(:,:,:,:)   ! budget residual
    Real(Int64), Allocatable, Save :: Tmean_g(:,:,:), Tvar_g(:,:,:), UiT_g(:,:,:,:), BuoyProd_g(:,:,:)
    Real(Int64), Allocatable, Save :: Tmean(:,:,:,:), Tvar(:,:,:,:), UiT(:,:,:,:), BuoyProd(:,:,:,:)

    Integer(Int32) :: i, j, k
    Real(Int64)    :: dn   ! = 1 / t_accum (for averaging)

    If ( rsb_active /= 1 ) Return
    If ( n_accum == 0 ) Return  ! nothing accumulated yet

    dn = 1d0 / t_accum

    ! ── MPI-reduce accumulators to rank 0 ─────────────────────────────
    If ( .Not. Allocated(g_U) ) Then
       Allocate( g_U      (  nxm_global, nym_global, nzm_global) )
       Allocate( g_V      (  nxm_global, nym_global, nzm_global) )
       Allocate( g_W      (  nxm_global, nym_global, nzm_global) )
       Allocate( g_P      (  nxm_global, nym_global, nzm_global) )
       Allocate( g_Nut    (  nxm_global, nym_global, nzm_global) )
       Allocate( g_UiUj   (6,nxm_global, nym_global, nzm_global) )
       Allocate( g_GijRes (6,nxm_global, nym_global, nzm_global) )
       Allocate( g_GijSGS (6,nxm_global, nym_global, nzm_global) )
       Allocate( g_PiStrain(6,nxm_global,nym_global, nzm_global) )
       Allocate( g_PVel   (3,nxm_global, nym_global, nzm_global) )
       Allocate( g_TijY   (6,nxm_global, nym_global, nzm_global) )
       Allocate( g_TijX(6,nxm_global,nym_global,nzm_global) ); g_TijX = 0d0
       Allocate( g_TijZ(6,nxm_global,nym_global,nzm_global) ); g_TijZ = 0d0
    End If

    Call reduce_to_rank0(acc_U,      g_U,       nxm*nym_global*nzm)
    Call reduce_to_rank0(acc_V,      g_V,       nxm*nym_global*nzm)
    Call reduce_to_rank0(acc_W,      g_W,       nxm*nym_global*nzm)
    Call reduce_to_rank0(acc_P,      g_P,       nxm*nym_global*nzm)
    Call reduce_to_rank0(acc_Nut,    g_Nut,     nxm*nym_global*nzm)
    Call reduce_to_rank0_4d(acc_UiUj,    g_UiUj,    6,nxm,nym_global,nzm)
    Call reduce_to_rank0_4d(acc_GijRes,  g_GijRes,  6,nxm,nym_global,nzm)
    Call reduce_to_rank0_4d(acc_GijSGS,  g_GijSGS,  6,nxm,nym_global,nzm)
    Call reduce_to_rank0_4d(acc_PiStrain,g_PiStrain,6,nxm,nym_global,nzm)
    Call reduce_to_rank0_4d(acc_PVel,    g_PVel,    3,nxm,nym_global,nzm)
    Call reduce_to_rank0_4d(acc_TijY,    g_TijY,    6,nxm,nym_global,nzm)
    If ( .Not. hom_x ) Call reduce_to_rank0_4d(acc_TijX,g_TijX,6,nxm,nym_global,nzm)
    If ( .Not. hom_z ) Call reduce_to_rank0_4d(acc_TijZ,g_TijZ,6,nxm,nym_global,nzm)

    If ( boussinesq_flag >= 1 ) Then
       If ( .Not. Allocated(g_T) ) Then
          Allocate( g_T (nxm_global, nym_global, nzm_global) )
          Allocate( g_TT(nxm_global, nym_global, nzm_global) )
          Allocate( g_UiT(3,nxm_global, nym_global, nzm_global) )
       End If
       Call reduce_to_rank0(acc_T,   g_T,   nxm*nym_global*nzm)
       Call reduce_to_rank0(acc_TT,  g_TT,  nxm*nym_global*nzm)
       Call reduce_to_rank0_4d(acc_UiT, g_UiT, 3, nxm, nym_global, nzm)
    End If

    ! ── rank 0: compute budget and write ─────────────────────────────────
    If ( myid == 0 ) Then

       ! scale by 1/t_accum
       g_U       = g_U       * dn;  g_V  = g_V  * dn;  g_W = g_W * dn
       g_P       = g_P       * dn;  g_Nut = g_Nut * dn
       g_UiUj    = g_UiUj    * dn
       g_GijRes  = g_GijRes  * dn
       g_GijSGS  = g_GijSGS  * dn
       g_PiStrain= g_PiStrain* dn
       g_PVel    = g_PVel    * dn
       g_TijY    = g_TijY    * dn
       If ( .Not. hom_x ) g_TijX = g_TijX * dn
       If ( .Not. hom_z ) g_TijZ = g_TijZ * dn

       ! allocate output budget arrays on the reduced (out_nx x out_ny x out_nz) grid
       If ( .Not. Allocated(Rij) ) Then
          Allocate( Rij     (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( Pij     (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( epsRes  (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( epsSGS  (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( PiStrain(N_COMP, out_nx, out_ny, out_nz) )
          Allocate( DTij    (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( Dnuij   (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( PhiPij  (N_COMP, out_nx, out_ny, out_nz) )
          Allocate( Umean   (3,      out_nx, out_ny, out_nz) )
          Allocate( Resid   (N_COMP, out_nx, out_ny, out_nz) )
       End If

       ! compute central moments and all budget terms on the output grid
       Call compute_budget_terms( &
            g_U, g_V, g_W, g_P, g_Nut, g_UiUj, g_GijRes, g_GijSGS, &
            g_PiStrain, g_PVel, g_TijY, g_TijX, g_TijZ,      &
            Rij, Pij, epsRes, epsSGS, PiStrain,               &
            DTij, Dnuij, PhiPij, Umean, Resid)

       nsamples = nsamples + 1

       ! write one slice of each budget group to its .bin file
       Call write_rsb_slice('Umean',    Umean,    3)
       Call write_rsb_slice('Rij',      Rij,      N_COMP)
       Call write_rsb_slice('Pij',      Pij,      N_COMP)
       Call write_rsb_slice('epsRes',   epsRes,   N_COMP)
       Call write_rsb_slice('epsSGS',   epsSGS,   N_COMP)
       Call write_rsb_slice('PiStrain', PiStrain, N_COMP)
       Call write_rsb_slice('DTij',     DTij,     N_COMP)
       Call write_rsb_slice('Dnuij',    Dnuij,    N_COMP)
       Call write_rsb_slice('PhiPij',   PhiPij,   N_COMP)
       Call write_rsb_slice('Resid',    Resid,    N_COMP)

       ! Boussinesq temperature statistics: mean, variance, turbulent heat flux, buoyancy production
       ! -beta_T*grav*<v'T'>
       If ( boussinesq_flag >= 1 ) Then
          g_T  = g_T  * dn;  g_TT = g_TT * dn;  g_UiT = g_UiT * dn

          If ( .Not. Allocated(Tmean_g) ) Then
             Allocate( Tmean_g   (  nxm_global,nym_global,nzm_global) )
             Allocate( Tvar_g    (  nxm_global,nym_global,nzm_global) )
             Allocate( UiT_g     (3,nxm_global,nym_global,nzm_global) )
             Allocate( BuoyProd_g(  nxm_global,nym_global,nzm_global) )
          End If

          Do k = 1, nzm_global
             Do j = 1, nym_global
                Do i = 1, nxm_global
                   Tmean_g(i,j,k) = g_T(i,j,k)
                   Tvar_g(i,j,k)  = g_TT(i,j,k) - g_T(i,j,k)*g_T(i,j,k)
                   UiT_g(1,i,j,k) = g_UiT(1,i,j,k) - g_U(i,j,k)*g_T(i,j,k)   ! <u'T'>
                   UiT_g(2,i,j,k) = g_UiT(2,i,j,k) - g_V(i,j,k)*g_T(i,j,k)   ! <v'T'>
                   UiT_g(3,i,j,k) = g_UiT(3,i,j,k) - g_W(i,j,k)*g_T(i,j,k)   ! <w'T'>
                   BuoyProd_g(i,j,k) = beta_T*grav*UiT_g(2,i,j,k)
                End Do
             End Do
          End Do

          If ( .Not. Allocated(Tmean) ) Then
             Allocate( Tmean   (1, out_nx, out_ny, out_nz) )
             Allocate( Tvar    (1, out_nx, out_ny, out_nz) )
             Allocate( UiT     (3, out_nx, out_ny, out_nz) )
             Allocate( BuoyProd(1, out_nx, out_ny, out_nz) )
          End If

          Call hom_avg_4d( Reshape(Tmean_g,   [1,nxm_global,nym_global,nzm_global]), 1, Tmean )
          Call hom_avg_4d( Reshape(Tvar_g,    [1,nxm_global,nym_global,nzm_global]), 1, Tvar  )
          Call hom_avg_4d( UiT_g,     3, UiT )
          Call hom_avg_4d( Reshape(BuoyProd_g,[1,nxm_global,nym_global,nzm_global]), 1, BuoyProd )

          Call write_rsb_slice('Tmean',    Tmean,    1)
          Call write_rsb_slice('Tvar',     Tvar,     1)
          Call write_rsb_slice('UiT',      UiT,      3)
          Call write_rsb_slice('BuoyProd', BuoyProd, 1)

       End If

       ! update meta file
       Call write_meta

       Write(*,'(A,I8,A,I8,A)') ' RSB: wrote sample ', nsamples, &
            ' at step ', istep, '.'

    End If

    ! ── reset accumulators for next window ───────────────────────────────
    Call zero_accumulators
    n_accum = 0
    t_accum = 0d0

  End Subroutine output_rsb


  !  finalize_rsb
  Subroutine finalize_rsb

    If ( rsb_active /= 1 ) Return

    Deallocate(acc_U, acc_V, acc_W, acc_P, acc_Nut)
    Deallocate(acc_UiUj, acc_GijRes, acc_GijSGS)
    Deallocate(acc_PiStrain, acc_PVel, acc_TijY)
    If ( Allocated(acc_TijX) ) Deallocate(acc_TijX)
    If ( Allocated(acc_TijZ) ) Deallocate(acc_TijZ)
    If ( Allocated(acc_T) )   Deallocate(acc_T)
    If ( Allocated(acc_TT) )  Deallocate(acc_TT)
    If ( Allocated(acc_UiT) ) Deallocate(acc_UiT)

  End Subroutine finalize_rsb


  !  Private helper: zero_accumulators
  Subroutine zero_accumulators
    acc_U        = 0d0;  acc_V = 0d0;  acc_W = 0d0;  acc_P = 0d0;  acc_Nut = 0d0
    acc_UiUj     = 0d0
    acc_GijRes   = 0d0
    acc_GijSGS   = 0d0
    acc_PiStrain = 0d0
    acc_PVel     = 0d0
    acc_TijY     = 0d0
    If ( Allocated(acc_TijX) ) acc_TijX = 0d0
    If ( Allocated(acc_TijZ) ) acc_TijZ = 0d0
    If ( Allocated(acc_T) )   acc_T   = 0d0
    If ( Allocated(acc_TT) )  acc_TT  = 0d0
    If ( Allocated(acc_UiT) ) acc_UiT = 0d0
  End Subroutine zero_accumulators


  !> ensure_rsb_dir (rank 0): create the directory of rsb_fileout (with parents) if missing
  Subroutine ensure_rsb_dir

    Character(200) :: dir
    Integer(Int32) :: slash_pos
    Logical        :: dir_exists

    slash_pos = Index(Trim(rsb_fileout), '/', Back=.True.)
    If ( slash_pos < 1 ) Return   ! no directory component; output goes to cwd

    dir = rsb_fileout(1:slash_pos-1)
    Inquire(file=Trim(dir)//'/.', exist=dir_exists)
    If ( .Not. dir_exists ) Then
       Call execute_command_line('mkdir -p ' // Trim(dir), wait=.True.)
       Write(*,'(A,A)') '   RSB: created output directory ', Trim(dir)
    End If

  End Subroutine ensure_rsb_dir


  !  Gather a local (x,z)-block scalar array into the full global array on rank 0
  !  (thin wrapper over reduce_to_rank0_4d with nc=1).
  Subroutine reduce_to_rank0(local_arr, global_arr, local_sz)

    Integer(Int32), Intent(In)  :: local_sz
    Real(Int64),    Intent(In)  :: local_arr(local_sz)
    Real(Int64),    Intent(Out) :: global_arr(*)

    Call reduce_to_rank0_4d(local_arr, global_arr, 1, nxm, nym_global, nzm)

  End Subroutine reduce_to_rank0


  !  reduce_to_rank0_4d — gathers a 4D (nc,nx,ny,nz) array to rank 0 for any (p_row,p_col)
  !  decomposition: each rank owns an x-range (ig1_global) and z-range (kg1_global) block of
  !  the interior cells, all of y, so rank 0 receives each block and places it by its global
  !  offsets. The interior index of local cell i is ig1_global + i - 1 (likewise in z).
  Subroutine reduce_to_rank0_4d(local_arr, global_arr, nc, lnx, lny, lnz)

    Integer(Int32), Intent(In)  :: nc, lnx, lny, lnz
    Real(Int64),    Intent(In)  :: local_arr (nc, lnx, lny, lnz)
    Real(Int64),    Intent(Out) :: global_arr(nc, nxm_global, nym_global, nzm_global)

    Real(Int64), Allocatable :: buf(:,:,:,:)
    Integer(Int32) :: iproc, rnx, rnz, i0, k0

    If ( myid /= 0 ) Then
       Call MPI_Send(local_arr, nc*lnx*lny*lnz, MPI_REAL8, 0, myid, MPI_COMM_WORLD, ierr)
       Return
    End If

    Do iproc = 0, nprocs-1
       rnx = ig2_global(iproc) - ig1_global(iproc) - 1
       rnz = kg2_global(iproc) - kg1_global(iproc) - 1
       i0  = ig1_global(iproc)
       k0  = kg1_global(iproc)
       If ( iproc == 0 ) Then
          global_arr(:, i0:i0+rnx-1, :, k0:k0+rnz-1) = local_arr
       Else
          Allocate ( buf(nc, rnx, lny, rnz) )
          Call MPI_Recv(buf, nc*rnx*lny*rnz, MPI_REAL8, iproc, iproc, MPI_COMM_WORLD, istat, ierr)
          global_arr(:, i0:i0+rnx-1, :, k0:k0+rnz-1) = buf
          Deallocate ( buf )
       End If
    End Do

  End Subroutine reduce_to_rank0_4d


  !> compute_budget_terms: rank 0 only, full global grid; homogeneous averaging comes after the central
  !  moments
  Subroutine compute_budget_terms( &
       gU, gV, gW, gP, gNut, gUiUj, gGijRes, gGijSGS,     &
       gPiStrain, gPVel, gTijY, gTijX, gTijZ,         &
       Rij, Pij, epsResOut, epsSGSOut, PiStrainOut,    &
       DTijOut, DnuijOut, PhiPijOut, UmeanOut, ResidOut)

    Real(Int64), Intent(In) :: gU(nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gV(nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gW(nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gP(nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gNut(nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gUiUj   (N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gGijRes (N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gGijSGS (N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gPiStrain(N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gPVel   (3,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gTijY   (N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gTijX   (N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(In) :: gTijZ   (N_COMP,nxm_global,nym_global,nzm_global)
    Real(Int64), Intent(Out):: Rij     (N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: Pij     (N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: epsResOut(N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: epsSGSOut(N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: PiStrainOut(N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: DTijOut (N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: DnuijOut(N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: PhiPijOut(N_COMP,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: UmeanOut(3,out_nx,out_ny,out_nz)
    Real(Int64), Intent(Out):: ResidOut(N_COMP,out_nx,out_ny,out_nz)

    ! ── working arrays on the full global grid (computed before averaging) ──
    Real(Int64), Allocatable :: Rij_g(:,:,:,:)
    Real(Int64), Allocatable :: Pij_g(:,:,:,:)
    Real(Int64), Allocatable :: epsRes_g(:,:,:,:)
    Real(Int64), Allocatable :: epsSGS_g(:,:,:,:)
    Real(Int64), Allocatable :: PiStrain_g(:,:,:,:)
    Real(Int64), Allocatable :: DTij_g(:,:,:,:)
    Real(Int64), Allocatable :: Dnuij_g(:,:,:,:)
    Real(Int64), Allocatable :: PhiP_g(:,:,:,:)
    Real(Int64), Allocatable :: Umean_g(:,:,:,:)
    ! Central-moment triple-flux arrays (corrected from raw accumulator moments)
    Real(Int64), Allocatable :: cTijY(:,:,:,:), cTijX(:,:,:,:), cTijZ(:,:,:,:)
    ! Central-moment pressure-velocity fields: <p'u_i'> = <p*u_i> - <p><u_i>
    Real(Int64), Allocatable :: pu_c(:,:,:), pv_c(:,:,:), pw_c(:,:,:)

    Integer(Int32) :: i, j, k, c
    Real(Int64)    :: Ub, Vb, Wb          ! local mean velocities
    Real(Int64)    :: Rij_val(N_COMP)     ! local central-moment vector
    Real(Int64)    :: dRij_dy, dRij_dx, dRij_dz   ! spatial derivatives for Dnu
    Real(Int64)    :: dTy_dy, dTx_dx, dTz_dz       ! triple-flux divergences
    Real(Int64)    :: dPux_dx, dPuy_dy, dPuz_dz    ! pressure-velocity flux divs
    Real(Int64)    :: dPvx_dx, dPvy_dy, dPvz_dz
    Real(Int64)    :: dPwx_dx, dPwy_dy, dPwz_dz
    Real(Int64)    :: dUdx, dUdy, dUdz              ! mean-velocity gradients
    Real(Int64)    :: dVdx, dVdy, dVdz
    Real(Int64)    :: dWdx, dWdy, dWdz

    Allocate( Rij_g     (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( Pij_g     (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( epsRes_g  (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( epsSGS_g  (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( PiStrain_g(N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( DTij_g    (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( Dnuij_g   (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( PhiP_g    (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( Umean_g   (3,     nxm_global,nym_global,nzm_global) )
    Allocate( cTijY     (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( cTijX     (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( cTijZ     (N_COMP,nxm_global,nym_global,nzm_global) )
    Allocate( pu_c      (nxm_global,nym_global,nzm_global) )
    Allocate( pv_c      (nxm_global,nym_global,nzm_global) )
    Allocate( pw_c      (nxm_global,nym_global,nzm_global) )

    ! strides on the global cell-centre grid

    Umean_g(1,:,:,:) = gU
    Umean_g(2,:,:,:) = gV
    Umean_g(3,:,:,:) = gW

    Do k = 1, nzm_global
       Do j = 1, nym_global
          Do i = 1, nxm_global

             Ub = gU(i,j,k);  Vb = gV(i,j,k);  Wb = gW(i,j,k)

             ! ── Reynolds stress: R_ij = <U_iU_j> - <U_i><U_j> ────────
             Rij_g(1,i,j,k) = gUiUj(1,i,j,k) - Ub*Ub
             Rij_g(2,i,j,k) = gUiUj(2,i,j,k) - Vb*Vb
             Rij_g(3,i,j,k) = gUiUj(3,i,j,k) - Wb*Wb
             Rij_g(4,i,j,k) = gUiUj(4,i,j,k) - Ub*Vb
             Rij_g(5,i,j,k) = gUiUj(5,i,j,k) - Ub*Wb
             Rij_g(6,i,j,k) = gUiUj(6,i,j,k) - Vb*Wb

             ! resolved dissipation eps_ij = 2*nu*<(dui/dxk)(duj/dxk)>; the mean-gradient part is subtracted
             ! below
             epsRes_g(:,i,j,k) = 2d0 * nu * gGijRes(:,i,j,k)

             ! pressure-strain, raw <p(dui/dxj+duj/dxi)>; the mean part ~0 for periodic, so raw = fluctuation
             ! part
             PiStrain_g(:,i,j,k) = gPiStrain(:,i,j,k)

             ! ── SGS dissipation ────────────────────────────────────────
             epsSGS_g(:,i,j,k) = gGijSGS(:,i,j,k)

          End Do
       End Do
    End Do

    ! ── Pre-compute central-moment pressure-velocity fields for PhiP ──────
    pu_c = gPVel(1,:,:,:) - gP * gU
    pv_c = gPVel(2,:,:,:) - gP * gV
    pw_c = gPVel(3,:,:,:) - gP * gW

    ! convert raw triple-flux correlations to central moments
    cTijX = 0d0
    cTijZ = 0d0
    Do k = 1, nzm_global
       Do j = 1, nym_global
          Do i = 1, nxm_global
             Ub = gU(i,j,k); Vb = gV(i,j,k); Wb = gW(i,j,k)
             ! ── y-flux: <u_i u_j v> → <u_i' u_j' v'> ─────────────────
             ! c=1 (u,u): -R11*<v> - 2R12*<u> - <u>^2<v>
             cTijY(1,i,j,k) = gTijY(1,i,j,k) - Rij_g(1,i,j,k)*Vb - 2d0*Rij_g(4,i,j,k)*Ub - Ub**2*Vb
             ! c=2 (v,v): -3R22*<v> - <v>^3
             cTijY(2,i,j,k) = gTijY(2,i,j,k) - 3d0*Rij_g(2,i,j,k)*Vb - Vb**3
             ! c=3 (w,w): -R33*<v> - 2R23*<w> - <w>^2<v>
             cTijY(3,i,j,k) = gTijY(3,i,j,k) - Rij_g(3,i,j,k)*Vb - 2d0*Rij_g(6,i,j,k)*Wb - Wb**2*Vb
             ! c=4 (u,v): -2R12*<v> - R22*<u> - <u><v>^2
             cTijY(4,i,j,k) = gTijY(4,i,j,k) - 2d0*Rij_g(4,i,j,k)*Vb - Rij_g(2,i,j,k)*Ub - Ub*Vb**2
             ! c=5 (u,w): -R13*<v> - R12*<w> - R23*<u> - <u><w><v>
             cTijY(5,i,j,k) = gTijY(5,i,j,k) - Rij_g(5,i,j,k)*Vb - Rij_g(4,i,j,k)*Wb &
                              - Rij_g(6,i,j,k)*Ub - Ub*Wb*Vb
             ! c=6 (v,w): -2R23*<v> - R22*<w> - <v>^2<w>
             cTijY(6,i,j,k) = gTijY(6,i,j,k) - 2d0*Rij_g(6,i,j,k)*Vb - Rij_g(2,i,j,k)*Wb - Vb**2*Wb

             If ( .Not. hom_x ) Then
                ! ── x-flux: <u_i u_j u> → <u_i' u_j' u'> ────────────────
                ! c=1 (u,u): -3R11*<u> - <u>^3
                cTijX(1,i,j,k) = gTijX(1,i,j,k) - 3d0*Rij_g(1,i,j,k)*Ub - Ub**3
                ! c=2 (v,v): -R22*<u> - 2R12*<v> - <v>^2<u>
                cTijX(2,i,j,k) = gTijX(2,i,j,k) - Rij_g(2,i,j,k)*Ub - 2d0*Rij_g(4,i,j,k)*Vb - Vb**2*Ub
                ! c=3 (w,w): -R33*<u> - 2R13*<w> - <w>^2<u>
                cTijX(3,i,j,k) = gTijX(3,i,j,k) - Rij_g(3,i,j,k)*Ub - 2d0*Rij_g(5,i,j,k)*Wb - Wb**2*Ub
                ! c=4 (u,v): -2R12*<u> - R11*<v> - <u>^2<v>
                cTijX(4,i,j,k) = gTijX(4,i,j,k) - 2d0*Rij_g(4,i,j,k)*Ub - Rij_g(1,i,j,k)*Vb - Ub**2*Vb
                ! c=5 (u,w): -2R13*<u> - R11*<w> - <u>^2<w>
                cTijX(5,i,j,k) = gTijX(5,i,j,k) - 2d0*Rij_g(5,i,j,k)*Ub - Rij_g(1,i,j,k)*Wb - Ub**2*Wb
                ! c=6 (v,w): -R23*<u> - R12*<w> - R13*<v> - <u><v><w>
                cTijX(6,i,j,k) = gTijX(6,i,j,k) - Rij_g(6,i,j,k)*Ub - Rij_g(4,i,j,k)*Wb &
                                 - Rij_g(5,i,j,k)*Vb - Ub*Vb*Wb
             End If

             If ( .Not. hom_z ) Then
                ! ── z-flux: <u_i u_j w> → <u_i' u_j' w'> ────────────────
                ! c=1 (u,u): -R11*<w> - 2R13*<u> - <u>^2<w>
                cTijZ(1,i,j,k) = gTijZ(1,i,j,k) - Rij_g(1,i,j,k)*Wb - 2d0*Rij_g(5,i,j,k)*Ub - Ub**2*Wb
                ! c=2 (v,v): -R22*<w> - 2R23*<v> - <v>^2<w>
                cTijZ(2,i,j,k) = gTijZ(2,i,j,k) - Rij_g(2,i,j,k)*Wb - 2d0*Rij_g(6,i,j,k)*Vb - Vb**2*Wb
                ! c=3 (w,w): -3R33*<w> - <w>^3
                cTijZ(3,i,j,k) = gTijZ(3,i,j,k) - 3d0*Rij_g(3,i,j,k)*Wb - Wb**3
                ! c=4 (u,v): -R12*<w> - R13*<v> - R23*<u> - <u><v><w>
                cTijZ(4,i,j,k) = gTijZ(4,i,j,k) - Rij_g(4,i,j,k)*Wb - Rij_g(5,i,j,k)*Vb &
                                 - Rij_g(6,i,j,k)*Ub - Ub*Vb*Wb
                ! c=5 (u,w): -2R13*<w> - R33*<u> - <u><w>^2
                cTijZ(5,i,j,k) = gTijZ(5,i,j,k) - 2d0*Rij_g(5,i,j,k)*Wb - Rij_g(3,i,j,k)*Ub - Ub*Wb**2
                ! c=6 (v,w): -2R23*<w> - R33*<v> - <v><w>^2
                cTijZ(6,i,j,k) = gTijZ(6,i,j,k) - 2d0*Rij_g(6,i,j,k)*Wb - Rij_g(3,i,j,k)*Vb - Vb*Wb**2
             End If
          End Do
       End Do
    End Do

    ! mean-velocity gradients, production P_ij=-R_ik dUj/dxk-R_jk dUi/dxk (Pope 7.176), viscous diffusion
    ! D^nu_ij=nu d^2 R_ij/dxk dxk
    Pij_g   = 0d0
    Dnuij_g = 0d0

    Do k = 1, nzm_global
       Do j = 1, nym_global
          Do i = 1, nxm_global

             ! -- mean velocity gradients (centred where possible, 1-sided at BCs) --
             If ( i > 1 .And. i < nxm_global ) Then
                dUdx = (gU(i+1,j,k) - gU(i-1,j,k)) / (xm_global(i+1) - xm_global(i-1))
                dVdx = (gV(i+1,j,k) - gV(i-1,j,k)) / (xm_global(i+1) - xm_global(i-1))
                dWdx = (gW(i+1,j,k) - gW(i-1,j,k)) / (xm_global(i+1) - xm_global(i-1))
             Else If ( i == 1 ) Then
                dUdx = (gU(2,j,k) - gU(1,j,k)) / (xm_global(2) - xm_global(1))
                dVdx = (gV(2,j,k) - gV(1,j,k)) / (xm_global(2) - xm_global(1))
                dWdx = (gW(2,j,k) - gW(1,j,k)) / (xm_global(2) - xm_global(1))
             Else
                dUdx = (gU(nxm_global,j,k)-gU(nxm_global-1,j,k)) / &
                       (xm_global(nxm_global)-xm_global(nxm_global-1))
                dVdx = (gV(nxm_global,j,k)-gV(nxm_global-1,j,k)) / &
                       (xm_global(nxm_global)-xm_global(nxm_global-1))
                dWdx = (gW(nxm_global,j,k)-gW(nxm_global-1,j,k)) / &
                       (xm_global(nxm_global)-xm_global(nxm_global-1))
             End If

             ! U and W: the stencil of accumulate_rsb (so the subtraction cancels exactly); V: central on cell centres
             dUdy = ddy_raw(gU, i, j, k);  dWdy = ddy_raw(gW, i, j, k)
             dVdy = ddy_wall(gV, i, j, k)

             If ( k > 1 .And. k < nzm_global ) Then
                dUdz = (gU(i,j,k+1) - gU(i,j,k-1)) / (zm_global(k+1) - zm_global(k-1))
                dVdz = (gV(i,j,k+1) - gV(i,j,k-1)) / (zm_global(k+1) - zm_global(k-1))
                dWdz = (gW(i,j,k+1) - gW(i,j,k-1)) / (zm_global(k+1) - zm_global(k-1))
             Else If ( k == 1 ) Then
                dUdz = (gU(i,j,2) - gU(i,j,1)) / (zm_global(2) - zm_global(1))
                dVdz = (gV(i,j,2) - gV(i,j,1)) / (zm_global(2) - zm_global(1))
                dWdz = (gW(i,j,2) - gW(i,j,1)) / (zm_global(2) - zm_global(1))
             Else
                dUdz = (gU(i,j,nzm_global)-gU(i,j,nzm_global-1)) / &
                       (zm_global(nzm_global)-zm_global(nzm_global-1))
                dVdz = (gV(i,j,nzm_global)-gV(i,j,nzm_global-1)) / &
                       (zm_global(nzm_global)-zm_global(nzm_global-1))
                dWdz = (gW(i,j,nzm_global)-gW(i,j,nzm_global-1)) / &
                       (zm_global(nzm_global)-zm_global(nzm_global-1))
             End If

             ! production; components 1=11,2=22,3=33,4=12,5=13,6=23 (symmetric)
             Rij_val = Rij_g(:,i,j,k)

             !  P_11 = -2(R11 dU/dx + R12 dU/dy + R13 dU/dz)
             Pij_g(1,i,j,k) = -2d0*( Rij_val(1)*dUdx + Rij_val(4)*dUdy + Rij_val(5)*dUdz )
             !  P_22 = -2(R21 dV/dx + R22 dV/dy + R23 dV/dz)
             Pij_g(2,i,j,k) = -2d0*( Rij_val(4)*dVdx + Rij_val(2)*dVdy + Rij_val(6)*dVdz )
             !  P_33 = -2(R31 dW/dx + R32 dW/dy + R33 dW/dz)
             Pij_g(3,i,j,k) = -2d0*( Rij_val(5)*dWdx + Rij_val(6)*dWdy + Rij_val(3)*dWdz )
             !  P_12 = -(R11 dV/dx + R12 dV/dy + R13 dV/dz)
             !        -(R21 dU/dx + R22 dU/dy + R23 dU/dz)
             Pij_g(4,i,j,k) = -( Rij_val(1)*dVdx + Rij_val(4)*dVdy + Rij_val(5)*dVdz &
                                + Rij_val(4)*dUdx + Rij_val(2)*dUdy + Rij_val(6)*dUdz )
             !  P_13 = -(R11 dW/dx + R12 dW/dy + R13 dW/dz)
             !        -(R31 dU/dx + R32 dU/dy + R33 dU/dz)
             Pij_g(5,i,j,k) = -( Rij_val(1)*dWdx + Rij_val(4)*dWdy + Rij_val(5)*dWdz &
                                + Rij_val(5)*dUdx + Rij_val(6)*dUdy + Rij_val(3)*dUdz )
             !  P_23 = -(R21 dW/dx + R22 dW/dy + R23 dW/dz)
             !        -(R31 dV/dx + R32 dV/dy + R33 dV/dz)
             Pij_g(6,i,j,k) = -( Rij_val(4)*dWdx + Rij_val(2)*dWdy + Rij_val(6)*dWdz &
                                + Rij_val(5)*dVdx + Rij_val(6)*dVdy + Rij_val(3)*dVdz )

             ! viscous diffusion nu*Laplacian(R_ij): 3-point second derivative on cell-centre spacing,
             ! one-sided at boundaries
             Do c = 1, N_COMP
                ! d^2 R_ij / dy^2  (always computed)
                dRij_dy = d2dy2_wall(Rij_g(c,:,:,:), i, j, k)

                ! d^2 R_ij / dx^2  (only if x is not homogeneous)
                dRij_dx = 0d0
                If ( .Not. hom_x .And. i > 1 .And. i < nxm_global ) Then
                   dRij_dx = ( (Rij_g(c,i+1,j,k)-Rij_g(c,i,j,k))/(xm_global(i+1)-xm_global(i)) &
                              -(Rij_g(c,i,j,k)-Rij_g(c,i-1,j,k))/(xm_global(i)-xm_global(i-1)) ) &
                             / ( 0.5d0*(xm_global(i+1)-xm_global(i-1)) )
                End If

                ! d^2 R_ij / dz^2  (only if z is not homogeneous)
                dRij_dz = 0d0
                If ( .Not. hom_z .And. k > 1 .And. k < nzm_global ) Then
                   dRij_dz = ( (Rij_g(c,i,j,k+1)-Rij_g(c,i,j,k))/(zm_global(k+1)-zm_global(k)) &
                              -(Rij_g(c,i,j,k)-Rij_g(c,i,j,k-1))/(zm_global(k)-zm_global(k-1)) ) &
                             / ( 0.5d0*(zm_global(k+1)-zm_global(k-1)) )
                End If

                Dnuij_g(c,i,j,k) = nu * (dRij_dx + dRij_dy + dRij_dz)
             End Do

             ! epsSGS: remove the mean part 2<nu_t>(S_ik d_k U_j + S_jk d_k U_i) (<nu_t'> correlations are kept)
             Block
               Real(Int64) :: Sb(3,3), Gb(3,3)
               Integer(Int32) :: cs
               Integer(Int32), Parameter :: cia(6) = (/ 1, 2, 3, 1, 1, 2 /), cja(6) = (/ 1, 2, 3, 2, 3, 3 /)
               Gb(1,1) = dUdx;  Gb(2,1) = dUdy;  Gb(3,1) = dUdz
               Gb(1,2) = dVdx;  Gb(2,2) = dVdy;  Gb(3,2) = dVdz
               Gb(1,3) = dWdx;  Gb(2,3) = dWdy;  Gb(3,3) = dWdz
               Do cs = 1, 3
                  Sb(cs,cs) = Gb(cs,cs)
               End Do
               Sb(1,2) = 0.5d0*(Gb(2,1)+Gb(1,2));  Sb(2,1) = Sb(1,2)
               Sb(1,3) = 0.5d0*(Gb(3,1)+Gb(1,3));  Sb(3,1) = Sb(1,3)
               Sb(2,3) = 0.5d0*(Gb(3,2)+Gb(2,3));  Sb(3,2) = Sb(2,3)
               Do cs = 1, 6
                  epsSGS_g(cs,i,j,k) = epsSGS_g(cs,i,j,k) - 2d0*gNut(i,j,k)* &
                       Sum( Sb(cia(cs),:)*Gb(:,cja(cs)) + Sb(cja(cs),:)*Gb(:,cia(cs)) )
               End Do
             End Block

             ! epsRes: subtract the mean-gradient part, 2nu*(d<ui>/dxk)(d<uj>/dxk)
             epsRes_g(1,i,j,k) = epsRes_g(1,i,j,k) - 2d0*nu*(dUdx**2 + dUdy**2 + dUdz**2)
             epsRes_g(2,i,j,k) = epsRes_g(2,i,j,k) - 2d0*nu*(dVdx**2 + dVdy**2 + dVdz**2)
             epsRes_g(3,i,j,k) = epsRes_g(3,i,j,k) - 2d0*nu*(dWdx**2 + dWdy**2 + dWdz**2)
             epsRes_g(4,i,j,k) = epsRes_g(4,i,j,k) - 2d0*nu*(dUdx*dVdx + dUdy*dVdy + dUdz*dVdz)
             epsRes_g(5,i,j,k) = epsRes_g(5,i,j,k) - 2d0*nu*(dUdx*dWdx + dUdy*dWdy + dUdz*dWdz)
             epsRes_g(6,i,j,k) = epsRes_g(6,i,j,k) - 2d0*nu*(dVdx*dWdx + dVdy*dWdy + dVdz*dWdz)

             ! PiStrain: subtract <p>*(d<ui>/dxj + d<uj>/dxi)
             PiStrain_g(1,i,j,k) = PiStrain_g(1,i,j,k) - 2d0*gP(i,j,k)*dUdx
             PiStrain_g(2,i,j,k) = PiStrain_g(2,i,j,k) - 2d0*gP(i,j,k)*dVdy
             PiStrain_g(3,i,j,k) = PiStrain_g(3,i,j,k) - 2d0*gP(i,j,k)*dWdz
             PiStrain_g(4,i,j,k) = PiStrain_g(4,i,j,k) - gP(i,j,k)*(dUdy + dVdx)
             PiStrain_g(5,i,j,k) = PiStrain_g(5,i,j,k) - gP(i,j,k)*(dUdz + dWdx)
             PiStrain_g(6,i,j,k) = PiStrain_g(6,i,j,k) - gP(i,j,k)*(dVdz + dWdy)

          End Do
       End Do
    End Do

    ! ── Turbulent diffusion: D^T_ij = -d<u_i'u_j'u_k'>/dx_k ─────────────
    DTij_g = 0d0
    Do k = 1, nzm_global
       Do j = 1, nym_global
          Do i = 1, nxm_global
             Do c = 1, N_COMP
                ! y-direction (always)
                dTy_dy = ddy_wall(cTijY(c,:,:,:), i, j, k)

                dTx_dx = 0d0
                If ( .Not. hom_x .And. i > 1 .And. i < nxm_global ) Then
                   dTx_dx = (cTijX(c,i+1,j,k)-cTijX(c,i-1,j,k)) / &
                            (xm_global(i+1)-xm_global(i-1))
                End If

                dTz_dz = 0d0
                If ( .Not. hom_z .And. k > 1 .And. k < nzm_global ) Then
                   dTz_dz = (cTijZ(c,i,j,k+1)-cTijZ(c,i,j,k-1)) / &
                            (zm_global(k+1)-zm_global(k-1))
                End If

                DTij_g(c,i,j,k) = -(dTy_dy + dTx_dx + dTz_dz)
             End Do
          End Do
       End Do
    End Do

    ! pressure diffusion Phi^P_ij=-(d<p'u_i'>/dx_j+d<p'u_j'>/dx_i) from central moments pu_c/pv_c/pw_c =
    ! <pu_k>-<p><u_k>
    PhiP_g = 0d0
    Do k = 1, nzm_global
       Do j = 1, nym_global
          Do i = 1, nxm_global

             ! -- pre-compute all 9 directional derivatives at this node -------
             dPux_dx = 0d0
             If ( .Not. hom_x .And. i > 1 .And. i < nxm_global ) &
                dPux_dx = (pu_c(i+1,j,k)-pu_c(i-1,j,k))/(xm_global(i+1)-xm_global(i-1))
             dPuy_dy = ddy_wall(pu_c, i, j, k)
             dPuy_dy = (pu_c(i,j+1,k)-pu_c(i,j-1,k))/(ym_global(j+1)-ym_global(j-1))
             dPuz_dz = 0d0
             If ( .Not. hom_z .And. k > 1 .And. k < nzm_global ) &
                dPuz_dz = (pu_c(i,j,k+1)-pu_c(i,j,k-1))/(zm_global(k+1)-zm_global(k-1))

             dPvx_dx = 0d0
             If ( .Not. hom_x .And. i > 1 .And. i < nxm_global ) &
                dPvx_dx = (pv_c(i+1,j,k)-pv_c(i-1,j,k))/(xm_global(i+1)-xm_global(i-1))
             dPvy_dy = ddy_wall(pv_c, i, j, k)
             dPvy_dy = (pv_c(i,j+1,k)-pv_c(i,j-1,k))/(ym_global(j+1)-ym_global(j-1))
             dPvz_dz = 0d0
             If ( .Not. hom_z .And. k > 1 .And. k < nzm_global ) &
                dPvz_dz = (pv_c(i,j,k+1)-pv_c(i,j,k-1))/(zm_global(k+1)-zm_global(k-1))

             dPwx_dx = 0d0
             If ( .Not. hom_x .And. i > 1 .And. i < nxm_global ) &
                dPwx_dx = (pw_c(i+1,j,k)-pw_c(i-1,j,k))/(xm_global(i+1)-xm_global(i-1))
             dPwy_dy = ddy_wall(pw_c, i, j, k)
             dPwy_dy = (pw_c(i,j+1,k)-pw_c(i,j-1,k))/(ym_global(j+1)-ym_global(j-1))
             dPwz_dz = 0d0
             If ( .Not. hom_z .And. k > 1 .And. k < nzm_global ) &
                dPwz_dz = (pw_c(i,j,k+1)-pw_c(i,j,k-1))/(zm_global(k+1)-zm_global(k-1))

             PhiP_g(1,i,j,k) = -2d0 * dPux_dx              ! -2 d<p'u'>/dx
             PhiP_g(2,i,j,k) = -2d0 * dPvy_dy              ! -2 d<p'v'>/dy
             PhiP_g(3,i,j,k) = -2d0 * dPwz_dz              ! -2 d<p'w'>/dz
             PhiP_g(4,i,j,k) = -(dPvx_dx + dPuy_dy)        ! -(d<p'v'>/dx+d<p'u'>/dy)
             PhiP_g(5,i,j,k) = -(dPwx_dx + dPuz_dz)        ! -(d<p'w'>/dx+d<p'u'>/dz)
             PhiP_g(6,i,j,k) = -(dPwy_dy + dPvz_dz)        ! -(d<p'w'>/dy+d<p'v'>/dz)
          End Do
       End Do
    End Do

    ! ── Homogeneous averaging and assign output ───────────────────────────
    Call hom_avg_4d(Umean_g,    3,      UmeanOut)
    Call hom_avg_4d(Rij_g,      N_COMP, Rij)
    Call hom_avg_4d(Pij_g,      N_COMP, Pij)
    Call hom_avg_4d(epsRes_g,   N_COMP, epsResOut)
    Call hom_avg_4d(epsSGS_g,   N_COMP, epsSGSOut)
    Call hom_avg_4d(PiStrain_g, N_COMP, PiStrainOut)
    Call hom_avg_4d(DTij_g,     N_COMP, DTijOut)
    Call hom_avg_4d(Dnuij_g,    N_COMP, DnuijOut)
    Call hom_avg_4d(PhiP_g,     N_COMP, PhiPijOut)

    ! ── Budget residual: Pij + Pi_ij + D^nu + D^T + PhiP - eps_res - eps_sgs
    !    (advection and unsteady terms are not tracked instantaneously)
    ResidOut = Pij + PiStrainOut + DnuijOut + DTijOut + PhiPijOut &
             - epsResOut - epsSGSOut

    Deallocate(Rij_g, Pij_g, epsRes_g, epsSGS_g, PiStrain_g)
    Deallocate(DTij_g, Dnuij_g, PhiP_g, Umean_g)
    Deallocate(cTijY, cTijX, cTijZ)
    Deallocate(pu_c, pv_c, pw_c)

  Contains

    Logical Function wall_y(side)
      Integer(Int32), Intent(In) :: side   ! 1 low, 2 high: no-slip wall (the fluctuation moments vanish there)
      If ( side == 1 ) Then
         wall_y = ( y_bc_type == 1 .And. bc_face_ylo == 1 )
      Else
         wall_y = ( y_bc_type == 1 .And. bc_face_yhi == 1 )
      End If
    End Function wall_y

    !> d/dy of a cell-centred field on the non-uniform ym grid; next to a no-slip wall the wall value 0 closes the
    !  stencil (the first cell centre is not the wall), periodic y wraps, free slip gives 0
    Real(Int64) Function ddy_wall(F, i, j, k)
      Real(Int64),    Intent(In) :: F(:,:,:)
      Integer(Int32), Intent(In) :: i, j, k
      If ( j > 1 .And. j < nym_global ) Then
         ddy_wall = ( F(i,j+1,k) - F(i,j-1,k) ) / ( ym_global(j+1) - ym_global(j-1) )
      Else If ( y_bc_type == 0 ) Then
         ddy_wall = ( F(i,2,k) - F(i,nym_global-1,k) ) / ( 2d0*( ym_global(2) - ym_global(1) ) )
      Else If ( j == 1 .And. wall_y(1) ) Then
         ddy_wall = F(i,2,k) / ( ym_global(2) - y_global(1) )
      Else If ( j == nym_global .And. wall_y(2) ) Then
         ddy_wall = -F(i,nym_global-1,k) / ( y_global(ny_global) - ym_global(nym_global-1) )
      Else
         ddy_wall = 0d0
      End If
    End Function ddy_wall

    !> d^2/dy^2 of a cell-centred field, same wall closure as ddy_wall
    Real(Int64) Function d2dy2_wall(F, i, j, k)
      Real(Int64),    Intent(In) :: F(:,:,:)
      Integer(Int32), Intent(In) :: i, j, k
      Real(Int64) :: fm, fp, hm, hp
      d2dy2_wall = 0d0
      If ( j > 1 .And. j < nym_global ) Then
         fm = F(i,j-1,k);  fp = F(i,j+1,k)
         hm = ym_global(j) - ym_global(j-1);  hp = ym_global(j+1) - ym_global(j)
      Else If ( y_bc_type == 0 ) Then
         fm = F(i,nym_global-1,k);  fp = F(i,2,k)
         hm = ym_global(2) - ym_global(1);  hp = hm
      Else If ( j == 1 .And. wall_y(1) ) Then
         fm = 0d0;  fp = F(i,2,k)
         hm = ym_global(1) - y_global(1);  hp = ym_global(2) - ym_global(1)
      Else If ( j == nym_global .And. wall_y(2) ) Then
         fm = F(i,nym_global-1,k);  fp = 0d0
         hm = ym_global(nym_global) - ym_global(nym_global-1);  hp = y_global(ny_global) - ym_global(nym_global)
      Else
         Return
      End If
      d2dy2_wall = 2d0*( ( fp - F(i,j,k) )/hp - ( F(i,j,k) - fm )/hm ) / ( hm + hp )
    End Function d2dy2_wall

    !> d/dy of a cell-centred mean U or W with the stencil of accumulate_rsb (mean of the two one-sided differences
    !  on the yg grid, mirror ghost: -F at a no-slip wall, +F at free slip, wrap when periodic)
    Real(Int64) Function ddy_raw(F, i, j, k)
      Real(Int64),    Intent(In) :: F(:,:,:)
      Integer(Int32), Intent(In) :: i, j, k
      Real(Int64) :: fm, fp
      If ( j > 1 ) Then
         fm = F(i,j-1,k)
      Else If ( y_bc_type == 0 ) Then
         fm = F(i,nym_global-1,k)
      Else
         fm = Merge(-F(i,1,k), F(i,1,k), wall_y(1))
      End If
      If ( j < nym_global ) Then
         fp = F(i,j+1,k)
      Else If ( y_bc_type == 0 ) Then
         fp = F(i,2,k)
      Else
         fp = Merge(-F(i,nym_global,k), F(i,nym_global,k), wall_y(2))
      End If
      ddy_raw = 0.5d0*( ( F(i,j,k) - fm )/( yg_global(j+1) - yg_global(j) ) + &
                        ( fp - F(i,j,k) )/( yg_global(j+2) - yg_global(j+1) ) )
    End Function ddy_raw

  End Subroutine compute_budget_terms


  !> hom_avg_4d: average a (nc,nxm_global,nym_global,nzm_global) array along the homogeneous directions
  Subroutine hom_avg_4d(src, nc, dst)

    Integer(Int32), Intent(In)  :: nc
    Real(Int64),    Intent(In)  :: src(nc, nxm_global, nym_global, nzm_global)
    Real(Int64),    Intent(Out) :: dst(nc, out_nx, out_ny, out_nz)

    Integer(Int32) :: i, j, k, c, nxe, nze

    ! a periodic direction's last cell duplicates its first: average the distinct cells only
    nxe = nxm_global - Merge(1, 0, x_bc_type == 0)
    nze = nzm_global - Merge(1, 0, z_bc_type == 0)

    If ( hom_x .And. hom_z ) Then
       ! Average over both x and z → output shape (nc, 1, nym_global, 1)
       Do j = 1, nym_global
          Do c = 1, nc
             dst(c, 1, j, 1) = Sum( src(c, 1:nxe, j, 1:nze) ) / Real(nxe * nze, Int64)
          End Do
       End Do

    Else If ( hom_x ) Then
       ! Average over x only → output shape (nc, 1, nym_global, nzm_global)
       Do k = 1, nzm_global
          Do j = 1, nym_global
             Do c = 1, nc
                dst(c, 1, j, k) = Sum( src(c, 1:nxe, j, k) ) / Real(nxe, Int64)
             End Do
          End Do
       End Do

    Else If ( hom_z ) Then
       ! Average over z only → output shape (nc, nxm_global, nym_global, 1)
       Do i = 1, nxm_global
          Do j = 1, nym_global
             Do c = 1, nc
                dst(c, i, j, 1) = Sum( src(c, i, j, 1:nze) ) / Real(nze, Int64)
             End Do
          End Do
       End Do

    Else
       ! No averaging → copy straight through
       dst = src

    End If

  End Subroutine hom_avg_4d


  !> write_rsb_slice: append one slice to rsb_<base>_<tag>.bin (little-endian float64)
  Subroutine write_rsb_slice(tag, arr, nc)

    Character(*),   Intent(In) :: tag
    Integer(Int32), Intent(In) :: nc
    Real(Int64),    Intent(In) :: arr(nc, out_nx, out_ny, out_nz)

    Character(300)  :: fpath
    Integer(Int32)  :: funit, ios

    fpath = Trim(rsb_fileout) // '_' // Trim(tag) // '.bin'

    ! convert to little-endian before writing (overrides the solver-wide -fconvert=big-endian flag)

    Open(newunit=funit, file=Trim(fpath), form='unformatted', access='stream', &
         status='unknown', position='append', convert='little_endian', iostat=ios)
    If ( ios /= 0 ) Then
       Write(*,'(A,A)') ' RSB WARNING: cannot open file ', Trim(fpath)
       Return
    End If
    Write(funit) arr
    Close(funit)

  End Subroutine write_rsb_slice


  !> write_meta: rewrite the .meta file (grid dimensions, sample count) after each output_rsb
  Subroutine write_meta

    Character(300)  :: fpath
    Integer(Int32)  :: funit, ios

    fpath = Trim(rsb_fileout) // '.meta'
    Open(newunit=funit, file=Trim(fpath), form='formatted', &
         status='replace', action='write', iostat=ios)
    If ( ios /= 0 ) Then
       Write(*,'(A)') ' RSB WARNING: cannot write meta file.'
       Return
    End If
    Write(funit,'(A)')      '# fdm-dopamine Reynolds stress budget metadata'
    Write(funit,'(A,A)')    'hom_dir   = ', Trim(rsb_hom_dir)
    Write(funit,'(A,3I8)')  'out_shape = ', out_nx, out_ny, out_nz
    Write(funit,'(A,I8)')   'nxm       = ', nxm_global
    Write(funit,'(A,I8)')   'nym       = ', nym_global
    Write(funit,'(A,I8)')   'nzm       = ', nzm_global
    Write(funit,'(A,I8)')   'out_nx    = ', out_nx
    Write(funit,'(A,I8)')   'out_ny    = ', out_ny
    Write(funit,'(A,I8)')   'out_nz    = ', out_nz
    Write(funit,'(A,I8)')   'nsamples  = ', nsamples
    Write(funit,'(A,I8)')   'rsb_freq  = ', rsb_freq
    Write(funit,'(A,I8)')   'rsb_nstart= ', rsb_nstart
    Write(funit,'(A,I8)')   'last_step = ', istep
    Write(funit,'(A)')      'endian    = little'
    Write(funit,'(A)')      'dtype     = float64'
    Write(funit,'(A)')      '# component order: 11 22 33 12 13 23'
    Write(funit,'(A)')      '# files: Umean(3) Rij Pij epsRes epsSGS PiStrain DTij Dnuij PhiPij Resid'
    If ( boussinesq_flag >= 1 ) Write(funit,'(A)') &
         '# boussinesq files: Tmean(1) Tvar(1) UiT(3, order u/v/w) BuoyProd(1) = beta_T*grav*<v''T''>'
    Write(funit,'(A)')      '# array layout in each file: (nc, out_nx, out_ny, out_nz, nsamples)'
    Write(funit,'(A)')      '#   i.e. one slice of shape (nc, out_nx, out_ny, out_nz) per sample'
    Close(funit)

  End Subroutine write_meta


  Subroutine parse_meta_nsamples(funit, n)

    Integer(Int32), Intent(In)  :: funit
    Integer(Int32), Intent(Out) :: n

    Character(300) :: line
    Integer(Int32) :: ios, eq_pos

    n = 0
    Do
       Read(funit, '(A)', iostat=ios) line
       If ( ios /= 0 ) Exit
       If ( Index(line, 'nsamples') > 0 ) Then
          eq_pos = Index(line, '=')
          If ( eq_pos > 0 ) Read(line(eq_pos+1:), *, iostat=ios) n
          Exit
       End If
    End Do

  End Subroutine parse_meta_nsamples


  Subroutine truncate_rsb_files

    Character(300)  :: fpath
    Integer(Int32)  :: funit, ios
    Character(10), Dimension(10), Parameter :: tags = [ &
         'Umean     ', 'Rij       ', 'Pij       ', 'epsRes    ', 'epsSGS    ', &
         'PiStrain  ', 'DTij      ', 'Dnuij     ', 'PhiPij    ', 'Resid     ' ]
    Integer(Int32) :: t

    Do t = 1, 10
       fpath = Trim(rsb_fileout) // '_' // Trim(Adjustl(tags(t))) // '.bin'
       Open(newunit=funit, file=Trim(fpath), form='unformatted', &
            access='stream', status='replace', iostat=ios)
       If ( ios == 0 ) Close(funit)
    End Do
    ! meta file is written/replaced at the first output call
    Write(*,'(A)') ' RSB: truncated pre-existing output files for fresh run.'

  End Subroutine truncate_rsb_files

End Module reynolds_stress_budget
