!> Passive suspended-sediment scalar transport (settling, MUSCL advection, diffusion)
Module scalar_transport

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi
  Use sgs_models, Only : compute_scalar_diffusivity
  Use morpho_bed, Only : bed_jb, bed_E, bed_X, bed_pickup
  Use decomp, Only : z_halo_neighbors, x_halo_neighbors, x_periodic_partner, z_periodic_partner
  Use boundary_conditions, Only : apply_periodic_bc_z, apply_periodic_bc_x, update_ghost_interior_planes_x, &
                                  update_ghost_interior_planes, apply_inflow_bc_scalar_x_C, outflow_convection_velocity, &
                                  outflow_stage_dt

  Implicit None

  ! Scalar copy with a second x/z ghost layer (indices 0, nxg+1 / nzg+1) for the MUSCL far-upwind cell: stays
  ! second order across MPI seams and periodic wraps
  Real(Int64), Allocatable, Dimension(:,:,:) :: Cpad
  ! MPI staging planes for scalar_fill_pad (device-resident in GPU builds; the exchange itself runs on the
  ! host copies)
  Real(Int64), Allocatable, Dimension(:,:) :: xs, xr, zs, zr
  ! Cell-wise molecular diffusivity (two-fluid VOF: phase-dependent), face value = harmonic mean; off =
  ! kappa_mol
  Logical :: kf_on = .False.
  Real(Int64), Allocatable, Dimension(:,:,:) :: kfield

Contains

  !> Soulsby (1997) settling velocity, stored in ws (global)
  Subroutine compute_settling_velocity

    Real(Int64) :: Dstar

    Dstar = d_s * ( ((rho_s/rho_f) - 1d0) * grav / nu**2 )**(1d0/3d0)
    ws    = (nu / d_s) * ( Sqrt(10.36d0**2 + 1.049d0*Dstar**3) - 10.36d0 )

  End Subroutine compute_settling_velocity


  !> van Leer (1974) harmonic-mean slope limiter on a non-uniform grid
  Pure Function vanleer_slope(gf, gb) Result(sigma)
    !$acc routine seq

    Real(Int64), Intent(In) :: gf, gb
    Real(Int64)             :: sigma

    If ( gf*gb > 0d0 ) Then
       sigma = 2d0*gf*gb / (gf + gb)
    Else
       sigma = 0d0
    End If

  End Function vanleer_slope


  !> RHS for scalar advection-diffusion (MUSCL advection + central diffusion), Sc/Sc_t diffusivity, settling
  !  velocity
  Subroutine compute_rhs_scalar(C_, U_, V_, W_, Fc_, stage)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(In)    :: C_
    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In)    :: U_
    Real(Int64), Dimension(nxg, ny,  nzg), Intent(In)    :: V_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(In)    :: W_
    Real(Int64), Dimension(2:nxg-1, 2:nyg-1, 2:nzg-1), Intent(Out) :: Fc_
    Integer(Int32), Intent(In) :: stage   ! RK stage 1-3 (the bed exchange of the stage is stored by it)

    If ( morpho_flag >= 1 ) Call bed_pickup
    Call compute_rhs_scalar_core(C_, U_, V_, W_, ws, nu/Sc, 1d0/Sc_t, .False., morpho_flag >= 1, stage, Fc_)

  End Subroutine compute_rhs_scalar


  !> Shared MUSCL advection-diffusion core for any cell-centred scalar (sediment concentration, temperature,
  !  ...)
  Subroutine compute_rhs_scalar_core(C_, U_, V_, W_, w_settle, kappa_mol, kappa_t_inv, temp_wall_flux, use_bed, stage, Fc_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(In)    :: C_
    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In)    :: U_
    Real(Int64), Dimension(nxg, ny,  nzg), Intent(In)    :: V_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(In)    :: W_
    Real(Int64), Intent(In) :: w_settle, kappa_mol, kappa_t_inv
    Logical,     Intent(In) :: temp_wall_flux
    ! use_bed: the faces of the erodible bed (bed_jb) carry no flux except the exchange with the bed: pickup
    ! bed_E in and settling ws C out of the first fluid cell of each column
    Logical,     Intent(In) :: use_bed
    Integer(Int32), Intent(In) :: stage
    Real(Int64), Dimension(2:nxg-1, 2:nyg-1, 2:nzg-1), Intent(Out) :: Fc_

    Integer(Int32) :: i, j, k
    Real   (Int64) :: adv_x, adv_y, adv_z
    Real   (Int64) :: diff_x, diff_y, diff_z
    Real   (Int64) :: uf, vf, wf                   ! face velocity (incl. settling)
    Real   (Int64) :: kappa_lo, kappa_hi            ! face diffusivities
    Real   (Int64) :: C_lo, C_hi                    ! TVD reconstructed face values
    Real   (Int64) :: gf, gb, slp                   ! face gradients & limited slope
    Real   (Int64) :: dx_f, dy_f, dz_f
    Real   (Int64) :: flux_lo, flux_hi
    Real   (Int64) :: km_hi, km_lo
    Logical        :: wall_q_lo, wall_q_hi
    Real   (Int64) :: mxh, mxl, mzh, mzl, myl

    If ( .Not. Allocated(kfield) ) Then
       Allocate( kfield(1,1,1) )
       !$acc enter data create(kfield)
    End If
    wall_q_lo = temp_wall_flux .And. T_bc_bot == 2
    wall_q_hi = temp_wall_flux .And. T_bc_top == 2

    Call compute_scalar_diffusivity(U_, V_, W_, C_, kappa_t_inv)
    Call scalar_fill_pad(C_)

    !$acc parallel loop collapse(3) present(Cpad,U_,V_,W_,Fc_,kappa_t,qT_wall,phi,x,xg,y,yg,z,zg,kfield, &
    !$acc& weight_y_0,weight_y_1,weight_z_0,weight_z_1,bed_jb,bed_E,bed_X)
    Do k = 2, nzg-1
       Do j = 2, nyg-1
          Do i = 2, nxg-1

             ! open (1) or closed (0) lateral and lower faces of the cell
             mxh = 1d0;  mxl = 1d0;  mzh = 1d0;  mzl = 1d0;  myl = 1d0
             If ( use_bed ) Then
                If ( j <= Max(bed_jb(i,k), bed_jb(i+1,k)) ) mxh = 0d0
                If ( j <= Max(bed_jb(i,k), bed_jb(i-1,k)) ) mxl = 0d0
                If ( j <= Max(bed_jb(i,k), bed_jb(i,k+1)) ) mzh = 0d0
                If ( j <= Max(bed_jb(i,k), bed_jb(i,k-1)) ) mzl = 0d0
                If ( j-1 <= bed_jb(i,k) ) myl = 0d0
                ! fixed bodies: the faces next to any solid cell are closed (the same as the bed rule where there is none)
                If ( phi(i+1,j,k) < 0d0 ) mxh = 0d0
                If ( phi(i-1,j,k) < 0d0 ) mxl = 0d0
                If ( phi(i,j,k+1) < 0d0 ) mzh = 0d0
                If ( phi(i,j,k-1) < 0d0 ) mzl = 0d0
                If ( phi(i,j-1,k) < 0d0 ) myl = 0d0
             End If

             ! x-advection (U_ on x-faces): MUSCL reconstruction

             ! -- high face (i+1/2) at x(i): U_(i,j,k)
             uf = U_(i,j,k)
             If ( uf >= 0d0 ) Then
                ! upwind cell = i
                gf  = ( Cpad(i+1,j,k) - Cpad(i,j,k)   ) / ( xg(i+1) - xg(i)   )
                gb  = ( Cpad(i,j,k)   - Cpad(i-1,j,k) ) / ( xg(i)   - xg(i-1) )
                slp = vanleer_slope(gf, gb)
                C_hi = Cpad(i,j,k) + slp * ( x(i) - xg(i) )
             Else
                ! upwind cell = i+1; far-upwind C(i+2) from the padded halo (x uniform, so dx stands in for
                ! xg(i+2)-xg(i+1))
                gf  = ( Cpad(i+2,j,k) - Cpad(i+1,j,k) ) / dx
                gb  = ( Cpad(i+1,j,k) - Cpad(i,j,k)   ) / ( xg(i+1) - xg(i)   )
                slp = vanleer_slope(gf, gb)
                C_hi = Cpad(i+1,j,k) + slp * ( x(i) - xg(i+1) )
             End If

             ! -- low face (i-1/2) at x(i-1): U_(i-1,j,k)
             uf = U_(i-1,j,k)
             If ( uf >= 0d0 ) Then
                ! upwind cell = i-1; far-upwind C(i-2) comes from the padded halo
                gf  = ( Cpad(i,j,k)   - Cpad(i-1,j,k) ) / ( xg(i)   - xg(i-1) )
                gb  = ( Cpad(i-1,j,k) - Cpad(i-2,j,k) ) / dx
                slp = vanleer_slope(gf, gb)
                C_lo = Cpad(i-1,j,k) + slp * ( x(i-1) - xg(i-1) )
             Else
                ! upwind cell = i
                gf  = ( Cpad(i+1,j,k) - Cpad(i,j,k)   ) / ( xg(i+1) - xg(i)   )
                gb  = ( Cpad(i,j,k)   - Cpad(i-1,j,k) ) / ( xg(i)   - xg(i-1) )
                slp = vanleer_slope(gf, gb)
                C_lo = Cpad(i,j,k) + slp * ( x(i-1) - xg(i) )
             End If

             dx_f  = x(i) - x(i-1)
             adv_x = ( mxh*U_(i,j,k)*C_hi - mxl*U_(i-1,j,k)*C_lo ) / dx_f

             !-------- y-advection (V_ - ws on y-faces) --------------------
             ! -- high face (j+1/2) at y(j): V_(i,j,k); subtract ws
             vf = V_(i,j,k) - w_settle
             If ( vf >= 0d0 ) Then
                ! upwind cell = j
                gf  = ( Cpad(i,j+1,k) - Cpad(i,j,k)   ) / ( yg(j+1) - yg(j)   )
                gb  = ( Cpad(i,j,k)   - Cpad(i,j-1,k) ) / ( yg(j)   - yg(j-1) )
                slp = vanleer_slope(gf, gb)
                C_hi = Cpad(i,j,k) + slp * ( y(j) - yg(j) )
             Else
                ! upwind cell = j+1; guard C(i,j+2) out of bounds at j=nyg-1
                If ( j == nyg-1 ) Then
                   C_hi = Cpad(i,j+1,k)
                Else
                   gf  = ( Cpad(i,j+2,k) - Cpad(i,j+1,k) ) / ( yg(j+2) - yg(j+1) )
                   gb  = ( Cpad(i,j+1,k) - Cpad(i,j,k)   ) / ( yg(j+1) - yg(j)   )
                   slp = vanleer_slope(gf, gb)
                   C_hi = Cpad(i,j+1,k) + slp * ( y(j) - yg(j+1) )
                End If
             End If

             ! -- low face (j-1/2) at y(j-1): V_(i,j-1,k); subtract ws
             vf = V_(i,j-1,k) - w_settle
             If ( vf >= 0d0 ) Then
                ! upwind cell = j-1; guard C(i,j-2) out of bounds at j=2
                If ( j == 2 ) Then
                   C_lo = Cpad(i,j-1,k)
                Else
                   gf  = ( Cpad(i,j,k)   - Cpad(i,j-1,k) ) / ( yg(j)   - yg(j-1) )
                   gb  = ( Cpad(i,j-1,k) - Cpad(i,j-2,k) ) / ( yg(j-1) - yg(j-2) )
                   slp = vanleer_slope(gf, gb)
                   C_lo = Cpad(i,j-1,k) + slp * ( y(j-1) - yg(j-1) )
                End If
             Else
                ! upwind cell = j
                gf  = ( Cpad(i,j+1,k) - Cpad(i,j,k)   ) / ( yg(j+1) - yg(j)   )
                gb  = ( Cpad(i,j,k)   - Cpad(i,j-1,k) ) / ( yg(j)   - yg(j-1) )
                slp = vanleer_slope(gf, gb)
                C_lo = Cpad(i,j,k) + slp * ( y(j-1) - yg(j) )
             End If

             dy_f  = y(j) - y(j-1)
             ! the top wall closes the domain: no settling flux enters through it (V = 0 there)
             vf = V_(i,j,k) - w_settle
             If ( y_bc_type == 1 .And. j == nyg-1 ) vf = 0d0
             If ( myl > 0.5d0 ) Then
                adv_y = ( vf*C_hi - (V_(i,j-1,k) - w_settle)*C_lo ) / dy_f
             Else
                adv_y = ( vf*C_hi + w_settle*Cpad(i,j,k) ) / dy_f   ! settling onto the bed
             End If

             !-------- z-advection (W_ on z-faces) -------------------------
             ! -- high face (k+1/2) at z(k): W_(i,j,k)
             wf = W_(i,j,k)
             If ( wf >= 0d0 ) Then
                ! upwind cell = k
                gf  = ( Cpad(i,j,k+1) - Cpad(i,j,k)   ) / ( zg(k+1) - zg(k)   )
                gb  = ( Cpad(i,j,k)   - Cpad(i,j,k-1) ) / ( zg(k)   - zg(k-1) )
                slp = vanleer_slope(gf, gb)
                C_hi = Cpad(i,j,k) + slp * ( z(k) - zg(k) )
             Else
                ! upwind cell = k+1; far-upwind C(k+2) from the padded halo (uniform z required, dz stands in
                ! for zg(k+2)-zg(k+1))
                gf  = ( Cpad(i,j,k+2) - Cpad(i,j,k+1) ) / dz
                gb  = ( Cpad(i,j,k+1) - Cpad(i,j,k)   ) / ( zg(k+1) - zg(k)   )
                slp = vanleer_slope(gf, gb)
                C_hi = Cpad(i,j,k+1) + slp * ( z(k) - zg(k+1) )
             End If

             ! -- low face (k-1/2) at z(k-1): W_(i,j,k-1)
             wf = W_(i,j,k-1)
             If ( wf >= 0d0 ) Then
                ! upwind cell = k-1; far-upwind C(k-2) comes from the padded halo
                gf  = ( Cpad(i,j,k)   - Cpad(i,j,k-1) ) / ( zg(k)   - zg(k-1) )
                gb  = ( Cpad(i,j,k-1) - Cpad(i,j,k-2) ) / dz
                slp = vanleer_slope(gf, gb)
                C_lo = Cpad(i,j,k-1) + slp * ( z(k-1) - zg(k-1) )
             Else
                ! upwind cell = k
                gf  = ( Cpad(i,j,k+1) - Cpad(i,j,k)   ) / ( zg(k+1) - zg(k)   )
                gb  = ( Cpad(i,j,k)   - Cpad(i,j,k-1) ) / ( zg(k)   - zg(k-1) )
                slp = vanleer_slope(gf, gb)
                C_lo = Cpad(i,j,k) + slp * ( z(k-1) - zg(k) )
             End If

             dz_f  = z(k) - z(k-1)
             adv_z = ( mzh*W_(i,j,k)*C_hi - mzl*W_(i,j,k-1)*C_lo ) / dz_f

             !-------- x-diffusion -----------------------------------------
             ! kappa at the high x-face: plain average of nu_t at (i,j,k), (i+1,j,k) (x uniform)
             km_hi = kappa_mol;  km_lo = kappa_mol
             If ( kf_on ) Then
                km_hi = 2d0*kfield(i,j,k)*kfield(i+1,j,k)/( kfield(i,j,k) + kfield(i+1,j,k) )
                km_lo = 2d0*kfield(i,j,k)*kfield(i-1,j,k)/( kfield(i,j,k) + kfield(i-1,j,k) )
             End If
             kappa_hi = km_hi + 0.5d0*(kappa_t(i,j,k) + kappa_t(i+1,j,k))
             kappa_lo = km_lo + 0.5d0*(kappa_t(i,j,k) + kappa_t(i-1,j,k))
             diff_x = ( mxh*kappa_hi*(Cpad(i+1,j,k) - Cpad(i,j,k))/(xg(i+1)-xg(i)) &
                      - mxl*kappa_lo*(Cpad(i,j,k) - Cpad(i-1,j,k))/(xg(i)-xg(i-1)) ) / dx_f

             !-------- y-diffusion -----------------------------------------
             km_hi = kappa_mol;  km_lo = kappa_mol
             If ( kf_on ) Then
                km_hi = 2d0*kfield(i,j,k)*kfield(i,j+1,k)/( kfield(i,j,k) + kfield(i,j+1,k) )
                km_lo = 2d0*kfield(i,j,k)*kfield(i,j-1,k)/( kfield(i,j,k) + kfield(i,j-1,k) )
             End If
             kappa_hi = km_hi + ( weight_y_0(j  )*kappa_t(i,j,k) + weight_y_1(j  )*kappa_t(i,j+1,k) )
             kappa_lo = km_lo + ( weight_y_0(j-1)*kappa_t(i,j-1,k) + weight_y_1(j-1)*kappa_t(i,j,k) )
             flux_hi = kappa_hi*(Cpad(i,j+1,k) - Cpad(i,j,k))/(yg(j+1)-yg(j))
             flux_lo = myl*kappa_lo*(Cpad(i,j,k) - Cpad(i,j-1,k))/(yg(j)-yg(j-1))
             If ( wall_q_lo .And. j == 2     ) flux_lo = qT_wall(i,1,k)
             If ( wall_q_hi .And. j == nyg-1 ) flux_hi = qT_wall(i,2,k)
             diff_y = ( flux_hi - flux_lo ) / dy_f

             !-------- z-diffusion -----------------------------------------
             km_hi = kappa_mol;  km_lo = kappa_mol
             If ( kf_on ) Then
                km_hi = 2d0*kfield(i,j,k)*kfield(i,j,k+1)/( kfield(i,j,k) + kfield(i,j,k+1) )
                km_lo = 2d0*kfield(i,j,k)*kfield(i,j,k-1)/( kfield(i,j,k) + kfield(i,j,k-1) )
             End If
             kappa_hi = km_hi + ( weight_z_0(k  )*kappa_t(i,j,k) + weight_z_1(k  )*kappa_t(i,j,k+1) )
             kappa_lo = km_lo + ( weight_z_0(k-1)*kappa_t(i,j,k-1) + weight_z_1(k-1)*kappa_t(i,j,k) )
             diff_z = ( mzh*kappa_hi*(Cpad(i,j,k+1) - Cpad(i,j,k))/(zg(k+1)-zg(k)) &
                      - mzl*kappa_lo*(Cpad(i,j,k) - Cpad(i,j,k-1))/(zg(k)-zg(k-1)) ) / dz_f

             !-------- Assemble RHS ----------------------------------------
             Fc_(i,j,k) = -adv_x - adv_y - adv_z + diff_x + diff_y + diff_z
             If ( use_bed ) Then
                If ( j == bed_jb(i,k) + 1 ) Then
                   Fc_(i,j,k) = Fc_(i,j,k) + bed_E(i,k)/dy_f
                   bed_X(i,k,stage) = w_settle*Cpad(i,j,k) - bed_E(i,k)
                End If
             End If

             !-------- IBM gate: zero RHS inside solid --------------------
             If ( ibm_input_mode >= 1 ) Then
                If ( phi(i,j,k) < 0d0 ) Fc_(i,j,k) = 0d0
             End If

          End Do
       End Do
    End Do
    !$acc end parallel loop

  End Subroutine compute_rhs_scalar_core


  !> Load C_ into Cpad and fill its outer x/z ghost layer: neighbour rank across seams, periodic partner
  !  across a wrap, else a copy of the adjacent ghost (first-order upwind at true edges)
  Subroutine scalar_fill_pad(C_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(In) :: C_

    Integer(Int32) :: i, j, k, up, down, xsend_up, xsend_dn, zsend_up, zsend_dn
    Logical        :: is_first_x, is_last_x, is_first_z, is_last_z
    Integer(Int32) :: partner_x, partner_z

    If ( .Not. Allocated(Cpad) ) Then
       Allocate( Cpad(0:nxg+1, 1:nyg, 0:nzg+1) )
       Allocate( xs(nyg,nzg), xr(nyg,nzg), zs(nxg+2,nyg), zr(nxg+2,nyg) )
       !$acc enter data create(Cpad,xs,xr,zs,zr)
    End If

    !$acc parallel loop collapse(3) present(C_,Cpad)
    Do k = 1, nzg
       Do j = 1, nyg
          Do i = 1, nxg
             Cpad(i,j,k) = C_(i,j,k)
          End Do
       End Do
    End Do
    !$acc end parallel loop

    Call x_periodic_partner(is_first_x, is_last_x, partner_x)
    Call z_periodic_partner(is_first_z, is_last_z, partner_z)

    If ( is_first_x .And. is_last_x .And. is_first_z .And. is_last_z ) Then
       ! single rank: every outer plane is a local wrap or edge copy (device-resident on GPU builds)
       !$acc kernels present(Cpad)
       If ( x_bc_type == 0 ) Then
          Cpad(0,   :,1:nzg) = Cpad(nxg-3,:,1:nzg)
          Cpad(nxg+1,:,1:nzg) = Cpad(4,   :,1:nzg)
       Else
          Cpad(0,   :,1:nzg) = Cpad(1,  :,1:nzg)
          Cpad(nxg+1,:,1:nzg) = Cpad(nxg,:,1:nzg)
       End If
       Cpad(:,:,0)     = Cpad(:,:,nzg-3)
       Cpad(:,:,nzg+1) = Cpad(:,:,4)
       !$acc end kernels
       Return
    End If

    ! multi-rank: x planes first, then z planes over the x-extended extent (consistent corners); MPI runs on
    ! host copies, in GPU builds only the exchanged planes go through the host
    Call x_halo_neighbors(up, down)
    xsend_up = nxg-2
    xsend_dn = 3
    If ( x_bc_type == 0 ) Then
       If ( is_last_x  ) Then
          up = partner_x
          xsend_up = nxg-3
       End If
       If ( is_first_x ) Then
          down = partner_x
          xsend_dn = 4
       End If
    End If

    ! x planes: pack on the device into contiguous buffers, stage those through the host for MPI, unpack on
    ! the device
    !$acc kernels present(Cpad,xs)
    xs = Cpad(xsend_up,:,1:nzg)
    !$acc end kernels
    !$acc update host(xs)
    Call Mpi_Sendrecv( xs, nyg*nzg, Mpi_real8, up,   20, &
                       xr, nyg*nzg, Mpi_real8, down, 20, MPI_COMM_WORLD, istat, ierr )
    !$acc update device(xr)
    If ( down /= MPI_PROC_NULL ) Then
       !$acc kernels present(Cpad,xr)
       Cpad(0,:,1:nzg) = xr
       !$acc end kernels
    Else
       !$acc kernels present(Cpad)
       Cpad(0,:,1:nzg) = Cpad(1,:,1:nzg)
       !$acc end kernels
    End If
    !$acc kernels present(Cpad,xs)
    xs = Cpad(xsend_dn,:,1:nzg)
    !$acc end kernels
    !$acc update host(xs)
    Call Mpi_Sendrecv( xs, nyg*nzg, Mpi_real8, down, 21, &
                       xr, nyg*nzg, Mpi_real8, up,   21, MPI_COMM_WORLD, istat, ierr )
    !$acc update device(xr)
    If ( up /= MPI_PROC_NULL ) Then
       !$acc kernels present(Cpad,xr)
       Cpad(nxg+1,:,1:nzg) = xr
       !$acc end kernels
    Else
       !$acc kernels present(Cpad)
       Cpad(nxg+1,:,1:nzg) = Cpad(nxg,:,1:nzg)
       !$acc end kernels
    End If

    ! z: scalars are z-periodic only, so first/last columns always wrap
    Call z_halo_neighbors(up, down)
    zsend_up = nzg-2
    zsend_dn = 3
    If ( is_last_z  ) Then
       up = partner_z
       zsend_up = nzg-3
    End If
    If ( is_first_z ) Then
       down = partner_z
       zsend_dn = 4
    End If

    !$acc kernels present(Cpad,zs)
    zs = Cpad(:,:,zsend_up)
    !$acc end kernels
    !$acc update host(zs)
    Call Mpi_Sendrecv( zs, (nxg+2)*nyg, Mpi_real8, up,   22, &
                       zr, (nxg+2)*nyg, Mpi_real8, down, 22, MPI_COMM_WORLD, istat, ierr )
    !$acc update device(zr)
    !$acc kernels present(Cpad,zr)
    Cpad(:,:,0) = zr
    !$acc end kernels
    !$acc kernels present(Cpad,zs)
    zs = Cpad(:,:,zsend_dn)
    !$acc end kernels
    !$acc update host(zs)
    Call Mpi_Sendrecv( zs, (nxg+2)*nyg, Mpi_real8, down, 23, &
                       zr, (nxg+2)*nyg, Mpi_real8, up,   23, MPI_COMM_WORLD, istat, ierr )
    !$acc update device(zr)
    !$acc kernels present(Cpad,zr)
    Cpad(:,:,nzg+1) = zr
    !$acc end kernels

  End Subroutine scalar_fill_pad


  !> z-halo exchange plus periodic x/z wraps for a cell-centred scalar, after the caller's x seam exchange and
  !  inflow/outflow update; host-side (wraps run on device via a round trip)
  Subroutine finish_scalar_halos(C_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(InOut) :: C_

    ! z-halo via MPI (ring exchange, non-periodic)
    Call update_ghost_interior_planes(C_, 4, host_only=.True.)
    ! Push host state to device first: the periodic wraps run device-resident at nprocs==1, else the caller's
    ! later blanket update device clobbers the fill
    !$acc update device(C_)
    If ( x_bc_type == 0 ) Call apply_periodic_bc_x(C_, 2)
    Call apply_periodic_bc_z(C_, 4)
    !$acc update host(C_)

  End Subroutine finish_scalar_halos


  !> Single-rank counterpart of finish_scalar_halos on the device-resident C_: the periodic x and z wraps are
  !  local copies
  Subroutine finish_scalar_halos_dev(C_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(InOut) :: C_

    If ( x_bc_type == 0 ) Call apply_periodic_bc_x(C_, 2)
    Call apply_periodic_bc_z(C_, 4)

  End Subroutine finish_scalar_halos_dev


  !> Single-rank x inflow and convective outflow of the device-resident C_; plane is the Dirichlet inflow
  !  plane built on the host
  Subroutine scalar_x_inflow_outflow_dev(C_, plane)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(InOut) :: C_
    Real(Int64), Dimension(1, nyg, nzg),   Intent(In)    :: plane

    Real(Int64) :: Uc, courant

    Uc = outflow_convection_velocity()
    courant = Min(Max(Uc,0d0)*outflow_stage_dt()/dx, 1d0)
    !$acc kernels present(C_) copyin(plane)
    C_(1,:,:) = plane(1,:,:)
    C_(nxg,:,:) = C_(nxg,:,:) - courant*( C_(nxg,:,:) - C_(nxg-1,:,:) )
    !$acc end kernels

  End Subroutine scalar_x_inflow_outflow_dev


  !> Boundary conditions of scalar C (x periodic or Dirichlet inflow/convective outflow, z-MPI halo, y-wall
  !  fluxes); one rank works on the device copy, several stage the host copy
  Subroutine apply_scalar_bc(C_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(InOut) :: C_

    Real(Int64) :: Uc, courant
    Real(Int64) :: plane(1, nyg, nzg)
    Logical :: is_first_x, is_last_x
    Integer(Int32) :: partner_x

    If ( nprocs == 1 ) Then
       If ( x_bc_type == 1 ) Then
          Call apply_inflow_bc_scalar_x_C(plane)
          Call scalar_x_inflow_outflow_dev(C_, plane)
       End If
       Call finish_scalar_halos_dev(C_)
       !$acc kernels present(C_)
       If ( sed_bc_bot == 0 ) Then
          C_(:,1,:) = C_(:,2,:)
       Else
          C_(:,1,:) = 2d0*C_ref - C_(:,2,:)
       End If
       C_(:,nyg,:) = C_(:,nyg-1,:)
       !$acc end kernels
       Return
    End If

    !$acc update host(C_)

    ! x direction: seam planes, then Dirichlet inflow / convective outflow (periodic wrap is in
    ! finish_scalar_halos); multi-GPU seam exchange runs on device memory: push host state, exchange, bring
    ! planes back
    !$acc update device(C_)
    Call update_ghost_interior_planes_x(C_, 4)
    !$acc update host(C_)
    If ( x_bc_type == 1 ) Then
       Call x_periodic_partner(is_first_x, is_last_x, partner_x)
       Call apply_inflow_bc_scalar_x_C(C_)
       Uc = outflow_convection_velocity()
       courant = Min(Max(Uc,0d0)*outflow_stage_dt()/dx, 1d0)
       If ( is_last_x ) C_(nxg,:,:) = C_(nxg,:,:) - courant*( C_(nxg,:,:) - C_(nxg-1,:,:) )
    End If

    Call finish_scalar_halos(C_)

    ! y-bottom ghost
    If ( sed_bc_bot == 0 ) Then
       C_(:,1,:) = C_(:,2,:)
    Else
       C_(:,1,:) = 2d0*C_ref - C_(:,2,:)
    End If

    ! y-top ghost
    C_(:,nyg,:) = C_(:,nyg-1,:)

    !$acc update device(C_)

    ! IBM solid cells are not zeroed: image-point interpolation and the MUSCL stencil read them and zeros
    ! would drain nearby fluid; apply_ghost_cell_ibm_scalar_noflux supplies the boundary condition

  End Subroutine apply_scalar_bc


End Module scalar_transport
