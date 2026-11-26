!> Erodible bed state: height h(x,z) on the cell-centre columns, and its staircase signed distance
Module morpho_bed

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi
  Use decomp, Only : x_periodic_partner, z_periodic_partner, x_halo_neighbors, z_halo_neighbors

  Implicit None

  Real(Int64), Allocatable, Dimension(:,:) :: bed_h   ! bed height [m] per cell column (nxg,nzg)
  ! kinematic bed shear stress [m^2/s^2] on the top face of each column, along x and z (last wall-model stage)
  Real(Int64), Allocatable, Dimension(:,:) :: bed_tx, bed_tz
  ! index of the top solid cell of each column (cells j <= bed_jb are solid)
  Integer(Int32), Allocatable, Dimension(:,:) :: bed_jb
  ! largest erosion rate [m/s of solids] the bed can supply in a step: 0 on the non-erodible floor, limited by the
  ! sediment left above the floor (so nothing is entrained that the bed does not have)
  Real(Int64), Allocatable, Dimension(:,:) :: bed_erod
  ! suspended-sediment exchange with the bed per unit area [m/s of solids]: pickup bed_E, and the net
  ! deposition (ws C - E) of each scalar RK stage, bed_X(:,:,stage); bed_exch is its time integral [m]
  Real(Int64), Allocatable, Dimension(:,:)   :: bed_E, bed_exch
  ! bed-load layer: Gam = solid volume in motion per area [m], bed_gbl = its time-integrated gain of the bed [m],
  ! bed_seen, bed_seen_g = part of bed_exch, bed_gbl already passed to the bed height, bed_tfx/tfz = filtered wall-model stress
  Real(Int64), Allocatable, Dimension(:,:)   :: bed_gam, bed_gbl, bed_seen, bed_seen_g, bed_tfx, bed_tfz
  Logical :: bed_restarted = .False.   ! the bed state came from the restart file
  Real(Int64), Allocatable, Dimension(:,:,:) :: bed_X
  ! fixed solid bodies: signed distance (>= 0 outside) and object id of the bodies, and the columns whose bed is covered
  ! by a body (bed_dead = 1: the cell above the bed top belongs to a body, so the bed has no fluid face there)
  Real(Int64), Allocatable, Dimension(:,:,:) :: phi_fix, body_idf
  Integer(Int32), Allocatable, Dimension(:,:) :: bed_dead

Contains

  !> Height of the non-erodible floor: a thousandth of a cell above the first cell centre
  Real(Int64) Function bed_floor_h()

    bed_floor_h = yg(2) + 1d-3*(y(2) - y(1))

  End Function bed_floor_h

  !> One-element stand-ins for the device-resident bed arrays that the scalar kernel lists, when the bed is off
  Subroutine bed_stub

    Allocate( bed_jb(1,1), bed_E(1,1), bed_X(1,1,3), bed_erod(1,1) )
    bed_jb = 0;  bed_E = 0d0;  bed_X = 0d0;  bed_erod = Huge(1d0)
    !$acc enter data copyin(bed_jb,bed_E,bed_X,bed_erod)

  End Subroutine bed_stub


  !> Initial bed height from &MORPHO: flat, periodic Gaussian bump, or a step in x
  Subroutine bed_init

    Integer(Int32) :: i, k, bad
    Real(Int64) :: dx, dz

    If ( Allocated(bed_h) ) Then
       !$acc exit data delete(bed_h)
       Deallocate( bed_h )
    End If
    Allocate( bed_h(nxg,nzg) )
    If ( Allocated(bed_tx) ) Then
       !$acc exit data delete(bed_tx,bed_tz)
       Deallocate( bed_tx, bed_tz )
    End If
    Allocate( bed_tx(nxg,nzg), bed_tz(nxg,nzg) )
    bed_tx = 0d0;  bed_tz = 0d0
    !$acc enter data copyin(bed_tx,bed_tz)
    If ( Allocated(bed_jb) ) Then
       !$acc exit data delete(bed_jb,bed_E,bed_exch,bed_X,bed_tfx,bed_tfz,bed_erod)
       Deallocate( bed_jb, bed_E, bed_exch, bed_X, bed_erod )
    End If
    If ( Allocated(bed_dead) ) Then
       !$acc exit data delete(bed_dead)
       Deallocate( bed_dead )
    End If
    Allocate( bed_dead(nxg,nzg) )
    bed_dead = 0
    Allocate( bed_jb(nxg,nzg), bed_E(nxg,nzg), bed_exch(nxg,nzg), bed_X(nxg,nzg,3), bed_erod(nxg,nzg) )
    bed_E = 0d0;  bed_exch = 0d0;  bed_X = 0d0
    If ( Allocated(bed_gam) ) Deallocate( bed_gam, bed_gbl, bed_seen, bed_seen_g, bed_tfx, bed_tfz )
    Allocate( bed_gam(nxg,nzg), bed_gbl(nxg,nzg), bed_seen(nxg,nzg), bed_seen_g(nxg,nzg), bed_tfx(nxg,nzg), bed_tfz(nxg,nzg) )
    bed_gam = 0d0;  bed_gbl = 0d0;  bed_seen = 0d0;  bed_seen_g = 0d0;  bed_tfx = 0d0;  bed_tfz = 0d0

    Do k = 1, nzg
       Do i = 1, nxg
          bed_h(i,k) = morph_h0
          Select Case ( morph_init_type )
          Case (1)
             dx = xg(i) - morph_bump_x0;  dz = zg(k) - morph_bump_z0
             If ( x_bc_type == 0 ) dx = dx - Lx*Nint(dx/Lx)
             If ( z_bc_type == 0 ) dz = dz - Lz*Nint(dz/Lz)
             bed_h(i,k) = bed_h(i,k) + morph_bump_h*Exp( -0.5d0*( (dx/morph_bump_sx)**2 + (dz/morph_bump_sz)**2 ) )
          Case (2)
             If ( xg(i) > morph_bump_x0 ) bed_h(i,k) = bed_h(i,k) + morph_bump_h
          Case (3)
             bed_h(i,k) = bed_h(i,k) + morph_bump_h*Cos( 2d0*acos(-1d0)*(xg(i) - morph_bump_x0)/morph_bump_sx )
          End Select
       End Do
    End Do

    ! ghost and periodic-duplicate columns take the values of the cells they copy
    Call bed_halo(bed_h)
    If ( restart == 1 ) Call read_bed

    ! a bed between the first cell centre and a thousandth of a cell above it is the floor height
    Where ( bed_h > yg(2) .And. bed_h < bed_floor_h() ) bed_h = bed_floor_h()

    ! the domain floor stays buried: the first fluid cell of a column has a solid cell below it
    bad = Merge(1, 0, Minval(bed_h(2:nxg-1,2:nzg-1)) <= yg(2))
    Call MPI_Allreduce(MPI_IN_PLACE, bad, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    If ( bad > 0 ) Then
       If ( myid == 0 ) Write(*,'(A)') ' ERROR: the bed must lie above the first cell centre everywhere (domain floor buried)'
       Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    End If
    Do k = 1, nzg
       Do i = 1, nxg
          bed_jb(i,k) = Count( yg(2:nyg-1) < bed_h(i,k) ) + 1
       End Do
    End Do
    bed_erod = Merge(Huge(1d0), 0d0, bed_h > bed_floor_h() )
    If ( morph_morfac > 0d0 .And. bed_restarted ) &   ! what the step before the snapshot left (fixed dt)
       bed_erod = Max(bed_h - bed_floor_h(), 0d0)*(1d0 - morph_porosity)/(morph_morfac*dt)
    !$acc enter data copyin(bed_jb,bed_E,bed_exch,bed_X,bed_tfx,bed_tfz,bed_erod,bed_dead,bed_h)
    If ( morph_nbody > 0 ) Call body_init

  End Subroutine bed_init


  !> Signed distance and object ids of the fixed bodies (analytic list of &MORPHO) on the local array incl. ghost planes,
  !  with the periodic nearest image so every rank layout sees the same geometry; then the covered columns
  Subroutine body_init

    Integer(Int32) :: i, j, k, n, id
    Real(Int64) :: dxb, dzb, p, pmin

    If ( Allocated(phi_fix) ) Deallocate( phi_fix, body_idf )
    Allocate( phi_fix(nxg,nyg,nzg), body_idf(nxg,nyg,nzg) )
    phi_fix = 1d30;  body_idf = 0d0
    Do k = 1, nzg
       Do j = 2, nyg-1
          Do i = 1, nxg
             pmin = 1d30;  id = 0
             Do n = 1, morph_nbody
                dxb = xg(i) - morph_body_x(n);  dxb = dxb - Lx*Nint(dxb/Lx)
                dzb = zg(k) - morph_body_z(n);  dzb = dzb - Lz*Nint(dzb/Lz)
                If ( morph_body_type(n) == 1 ) Then
                   p = Sqrt(dxb*dxb + dzb*dzb) - morph_body_r(n)
                Else
                   p = Max( Abs(dxb) - morph_body_r(n), Abs(dzb) - morph_body_hz(n) )
                End If
                p = Max( p, morph_body_y0(n) - yg(j), yg(j) - morph_body_y1(n) )
                If ( p < pmin ) Then
                   pmin = p
                   id = Merge(morph_body_id(n), n, morph_body_id(n) > 0)
                End If
             End Do
             phi_fix(i,j,k) = pmin
             If ( pmin < 0d0 ) body_idf(i,j,k) = Real(id,Int64)
          End Do
       End Do
    End Do
    phi_fix(:,1,:) = phi_fix(:,2,:);  phi_fix(:,nyg,:) = phi_fix(:,nyg-1,:)

    Call body_check_up
    Call body_dead_update

  End Subroutine body_init


  !> A body face looking up at fluid that is not the bed (a free horizontal top) would take the settling suspended sediment
  !  without a deposit store: not supported with suspended sediment
  Subroutine body_check_up

    Integer(Int32) :: i, j, k, nup, nup_g

    nup = 0
    If ( sediment_flag >= 1 ) Then
       Do k = 2, nzg-1
          Do i = 2, nxg-1
             Do j = 3, nyg-1
                If ( phi_fix(i,j-1,k) < 0d0 .And. phi_fix(i,j,k) >= 0d0 .And. yg(j) >= bed_h(i,k) ) nup = nup + 1
             End Do
          End Do
       End Do
    End If
    Call MPI_Allreduce(nup, nup_g, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    If ( nup_g > 0 ) Then
       If ( myid == 0 ) Write(*,'(A)') ' ERROR: a fixed body has an upward-facing surface in the fluid; ' // &
            'with sediment_flag >= 1 only bodies reaching the top of the domain or standing in the bed are supported'
       Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    End If

  End Subroutine body_check_up


  !> Union of a fixed-body signed distance read from a file (ghost planes already filled) with the bodies so far
  Subroutine body_add_field(ph)

    Real(Int64), Intent(In) :: ph(nxg,nyg,nzg)

    If ( .Not. Allocated(phi_fix) ) Then
       Allocate( phi_fix(nxg,nyg,nzg), body_idf(nxg,nyg,nzg) )
       phi_fix = 1d30;  body_idf = 0d0
    End If
    phi_fix = Min( phi_fix, ph )
    Call body_check_up
    Call body_dead_update

  End Subroutine body_add_field


  !> Columns whose bed is covered by a body: the cell above the top solid cell of the bed belongs to a body. They carry no
  !  bed stress, entrainment, bed-load flux, avalanche or height change (their bed height stays as it is)
  Subroutine body_dead_update

    Integer(Int32) :: i, k, jf

    If ( .Not. Allocated(phi_fix) ) Return
    Do k = 1, nzg
       Do i = 1, nxg
          jf = bed_jb(i,k) + 1
          bed_dead(i,k) = Merge(1, 0, jf <= nyg-1 .And. phi_fix(i,Min(jf,nyg),k) < 0d0)
       End Do
    End Do
    bed_erod = Merge(0d0, bed_erod, bed_dead /= 0)
    !$acc update device(bed_dead,bed_erod)

  End Subroutine body_dead_update


  !> Object ids of the fixed bodies into the immersed-body id field (the bed keeps id 0)
  Subroutine body_apply_ids(oid)

    Real(Int64), Intent(InOut) :: oid(nxg,nyg,nzg)

    If ( Allocated(body_idf) ) Where ( body_idf > 0d0 ) oid = body_idf

  End Subroutine body_apply_ids


  !> Staircase signed distance from the bed: negative in the cells whose centre lies below the bed. The
  !  staircase IBM only reads the sign. The y wall rows copy their neighbour as the SDF-file path does.
  Subroutine bed_to_phi(ph)

    Real(Int64), Intent(InOut) :: ph(nxg,nyg,nzg)

    Integer(Int32) :: i, j, k

    Do k = 1, nzg
       Do j = 2, nyg-1
          Do i = 1, nxg
             ph(i,j,k) = yg(j) - bed_h(i,k)
          End Do
       End Do
    End Do
    If ( Allocated(phi_fix) ) ph(:,2:nyg-1,:) = Min( ph(:,2:nyg-1,:), phi_fix(:,2:nyg-1,:) )
    ph(:,1,:)   = ph(:,2,:)
    ph(:,nyg,:) = ph(:,nyg-1,:)

  End Subroutine bed_to_phi


  !> Gather a cell-centre field to rank 0 and write it in the IBM SDF file layout (global x with ghost
  !  columns, the middle dimension as is, interior z; big-endian float64), the inverse of
  !  read_distributed_scalar_field
  Subroutine write_field_sdf(filename, field)

    Character(*), Intent(In) :: filename
    Real(Int64),  Intent(In) :: field(:,:,:)

    Integer(Int32) :: iproc, nxge_r, n_interior, unit_out, nm
    Real(Int64), Allocatable :: global_field(:,:,:), recv_buf(:,:,:)

    nm = Size(field,2)
    If ( myid == 0 ) Then
       Allocate( global_field(nxg_global, nm, nzm_global) )
       Do iproc = 0, nprocs-1
          nxge_r     = ig2_global(iproc) - ig1_global(iproc) + 1
          n_interior = kg2_global(iproc) - kg1_global(iproc) - 1
          If ( iproc == 0 ) Then
             global_field( ig1_global(0):ig2_global(0), :, kg1_global(0):kg2_global(0)-2 ) = field(:,:,2:nzg-1)
          Else
             Allocate( recv_buf(nxge_r, nm, n_interior) )
             Call MPI_Recv(recv_buf, nxge_r*nm*n_interior, MPI_real8, iproc, iproc, MPI_COMM_WORLD, istat, ierr)
             global_field( ig1_global(iproc):ig2_global(iproc), :, kg1_global(iproc):kg2_global(iproc)-2 ) = recv_buf
             Deallocate( recv_buf )
          End If
       End Do
       Open(newunit=unit_out, file=Trim(filename), access='stream', form='unformatted', action='write', &
            status='replace', convert='big_endian')
       Write(unit_out) global_field
       Close(unit_out)
       Deallocate( global_field )
    Else
       Call MPI_Send(field(:,:,2:nzg-1), nxg*nm*(nzg-2), MPI_real8, 0, myid, MPI_COMM_WORLD, ierr)
    End If

  End Subroutine write_field_sdf


  !> Ghost and periodic-duplicate columns of a cell-centred (x,z) field, by the rules of the 3D scalar halos
  !  (seam planes from the neighbour ranks, then the periodic wrap of apply_periodic_bc_x/z); x and z periodic
  Subroutine bed_halo(F)

    Real(Int64), Intent(InOut) :: F(nxg,nzg)

    Integer(Int32) :: up, down, partner
    Logical :: is_first, is_last
    Real(Int64) :: sx(nzg), rx(nzg), px(nzg,2), sz(nxg), rz(nxg), pz(nxg,2)

    Call x_halo_neighbors(up, down)
    rx = F(1,:);  sx = F(nxg-1,:)
    Call Mpi_sendrecv(sx, nzg, MPI_real8, up, 31, rx, nzg, MPI_real8, down, 31, MPI_COMM_WORLD, istat, ierr)
    F(1,:) = rx
    rx = F(nxg,:);  sx = F(2,:)
    Call Mpi_sendrecv(sx, nzg, MPI_real8, down, 32, rx, nzg, MPI_real8, up, 32, MPI_COMM_WORLD, istat, ierr)
    F(nxg,:) = rx

    Call z_halo_neighbors(up, down)
    rz = F(:,1);  sz = F(:,nzg-1)
    Call Mpi_sendrecv(sz, nxg, MPI_real8, up, 33, rz, nxg, MPI_real8, down, 33, MPI_COMM_WORLD, istat, ierr)
    F(:,1) = rz
    rz = F(:,nzg);  sz = F(:,2)
    Call Mpi_sendrecv(sz, nxg, MPI_real8, down, 34, rz, nxg, MPI_real8, up, 34, MPI_COMM_WORLD, istat, ierr)
    F(:,nzg) = rz

    Call x_periodic_partner(is_first, is_last, partner)
    If ( is_first .And. is_last ) Then
       F(1,:) = F(nxg-2,:);  F(nxg-1,:) = F(2,:);  F(nxg,:) = F(3,:)
    Else If ( is_first ) Then
       px(:,1) = F(2,:);  px(:,2) = F(3,:)
       Call Mpi_sendrecv(px, 2*nzg, MPI_real8, partner, 35, rx, nzg, MPI_real8, partner, 36, MPI_COMM_WORLD, istat, ierr)
       F(1,:) = rx
    Else If ( is_last ) Then
       sx = F(nxg-2,:)
       Call Mpi_sendrecv(sx, nzg, MPI_real8, partner, 36, px, 2*nzg, MPI_real8, partner, 35, MPI_COMM_WORLD, istat, ierr)
       F(nxg-1,:) = px(:,1);  F(nxg,:) = px(:,2)
    End If

    Call z_periodic_partner(is_first, is_last, partner)
    If ( is_first .And. is_last ) Then
       F(:,1) = F(:,nzg-2);  F(:,nzg-1) = F(:,2);  F(:,nzg) = F(:,3)
    Else If ( is_first ) Then
       pz(:,1) = F(:,2);  pz(:,2) = F(:,3)
       Call Mpi_sendrecv(pz, 2*nxg, MPI_real8, partner, 37, rz, nxg, MPI_real8, partner, 38, MPI_COMM_WORLD, istat, ierr)
       F(:,1) = rz
    Else If ( is_last ) Then
       sz = F(:,nzg-2)
       Call Mpi_sendrecv(sz, nxg, MPI_real8, partner, 38, pz, 2*nxg, MPI_real8, partner, 37, MPI_COMM_WORLD, istat, ierr)
       F(:,nzg-1) = pz(:,1);  F(:,nzg) = pz(:,2)
    End If

  End Subroutine bed_halo


  !> Pickup flux E = ws E_s(u*) [m/s] of every column: Garcia and Parker (1991) entrainment, with the bed
  !  friction velocity from the wall-model stress, or morph_ustar_fixed
  Subroutine bed_pickup

    Integer(Int32) :: i, k
    Real(Int64) :: ustar, Rp, Zu, Aeb, wsl, ufix
    Logical :: filt_pick

    Rp = Sqrt( (rho_s/rho_f - 1d0)*grav*d_s )*d_s/nu
    filt_pick = ( morph_tau_avg > 0d0 )
    wsl = ws;  ufix = morph_ustar_fixed
    !$acc parallel loop collapse(2) private(ustar,Zu,Aeb) present(bed_tx,bed_tz,bed_tfx,bed_tfz,bed_E,bed_erod)
    Do k = 2, nzg-1
       Do i = 2, nxg-1
          ustar = Sqrt( Sqrt( bed_tx(i,k)**2 + bed_tz(i,k)**2 ) )
          If ( filt_pick ) ustar = Sqrt( Sqrt( bed_tfx(i,k)**2 + bed_tfz(i,k)**2 ) )
          If ( ufix > 0d0 ) ustar = ufix
          If ( Rp > 3.5d0 ) Then
             Zu = ustar/wsl*Rp**0.6d0
          Else
             Zu = 0.586d0*ustar/wsl*Rp**1.23d0
          End If
          Aeb = 1.3d-7*Zu**5
          bed_E(i,k) = Min( wsl*Aeb/( 1d0 + Aeb/0.3d0 ), 0.5d0*bed_erod(i,k) )
       End Do
    End Do

  End Subroutine bed_pickup


  !> Add the stage-3 weighted exchange of the scalar step to bed_exch (the same combination of the stage RHS
  !  that advances C, so the bed gains exactly what the scalar loses)
  Subroutine bed_accumulate(dt_, rk3)

    Real(Int64), Intent(In) :: dt_, rk3(3)

    !$acc kernels present(bed_exch,bed_X)
    bed_exch = bed_exch + dt_*( rk3(1)*bed_X(:,:,1) + rk3(2)*bed_X(:,:,2) + rk3(3)*bed_X(:,:,3) )
    !$acc end kernels

  End Subroutine bed_accumulate


  !> Last unique interior column in x and z of this rank (the last cell of the last rank duplicates the first)
  Subroutine bed_unique_range(ie, ke)

    Integer(Int32), Intent(Out) :: ie, ke
    Integer(Int32) :: partner
    Logical :: first_x, last_x, first_z, last_z

    Call x_periodic_partner(first_x, last_x, partner)
    Call z_periodic_partner(first_z, last_z, partner)
    ie = nxg-1;  ke = nzg-1
    If ( last_x ) ie = nxg-2
    If ( last_z ) ke = nzg-2

  End Subroutine bed_unique_range


  !> Mean bed height over the unique cells of the whole domain (uniform cells in x and z)
  Function bed_mean_h() Result(hm)

    Real(Int64) :: hm
    Integer(Int32) :: ie, ke, partner
    Logical :: first_x, last_x, first_z, last_z
    Real(Int64) :: loc(2), glob(2)

    Call x_periodic_partner(first_x, last_x, partner)
    Call z_periodic_partner(first_z, last_z, partner)
    ie = nxg-1;  ke = nzg-1
    If ( last_x ) ie = nxg-2
    If ( last_z ) ke = nzg-2
    loc(1) = Sum( bed_h(2:ie,2:ke) );  loc(2) = Real( (ie-1)*(ke-1), Int64 )
    Call MPI_Allreduce(loc, glob, 2, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr)
    hm = glob(1)/glob(2)

  End Function bed_mean_h


  !> Suspended mass, bed gain and bed-load layer content in solid volume [m^3], summed over the ranks (returned
  !  on every rank): their sum is conserved by the sediment exchange; m_h is the bed volume above the datum.
  !  Cs absent without the scalar.
  Subroutine bed_budget(m_susp, m_bed, m_gam, m_h, Cs)

    Real(Int64), Intent(Out) :: m_susp, m_bed, m_gam, m_h
    Real(Int64), Intent(In), Optional :: Cs(nxg,nyg,nzg)

    Integer(Int32) :: i, j, k, ie, ke, partner
    Logical :: first_x, last_x, first_z, last_z
    Real(Int64) :: loc(4), glob(4), da

    !$acc update host(bed_exch)
    If ( Present(Cs) ) Then
       !$acc update host(Cs)
    End If
    ! with a periodic wrap the last cell of the last rank duplicates the first cell (apply_periodic_bc_x/z)
    Call x_periodic_partner(first_x, last_x, partner)
    Call z_periodic_partner(first_z, last_z, partner)
    ie = nxg-1;  ke = nzg-1
    If ( x_bc_type == 0 .And. last_x ) ie = nxg-2
    If ( z_bc_type == 0 .And. last_z ) ke = nzg-2
    loc = 0d0
    Do k = 2, ke
       Do i = 2, ie
          da = (x(i)-x(i-1))*(z(k)-z(k-1))
          loc(2) = loc(2) + ( bed_exch(i,k) + bed_gbl(i,k) )*da
          loc(3) = loc(3) + bed_gam(i,k)*da
          loc(4) = loc(4) + bed_h(i,k)*da
          If ( Present(Cs) ) Then
             Do j = bed_jb(i,k)+1, nyg-1
                loc(1) = loc(1) + Cs(i,j,k)*da*(y(j)-y(j-1))
             End Do
          End If
       End Do
    End Do
    Call MPI_Allreduce(loc, glob, 4, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr)
    m_susp = glob(1);  m_bed = glob(2);  m_gam = glob(3);  m_h = glob(4)

  End Subroutine bed_budget


  !> Bed state next to a snapshot, as <snapshot>.bed (global x with ghost columns, 10 fields, interior z, the SDF
  !  layout, big-endian): h, tau_x, tau_z, Gam, then the restart state bed_exch, bed_gbl, bed_seen, bed_seen_g and
  !  the filtered stress
  Subroutine write_bed(snapshot_name)

    Character(*), Intent(In) :: snapshot_name

    Real(Int64), Allocatable :: b(:,:,:)

    If ( morpho_flag < 1 ) Return
    !$acc update host(bed_tx,bed_tz,bed_exch)
    ! the ghost columns the ranks overlap on
    Call bed_halo(bed_tx);  Call bed_halo(bed_tz);  Call bed_halo(bed_exch);  Call bed_halo(bed_seen)
    Call bed_halo(bed_tfx);  Call bed_halo(bed_tfz);  Call bed_halo(bed_seen_g)
    Allocate( b(nxg,10,nzg) )
    b(:,1,:) = bed_h;  b(:,2,:) = bed_tx;  b(:,3,:) = bed_tz;  b(:,4,:) = bed_gam
    b(:,5,:) = bed_exch;  b(:,6,:) = bed_gbl;  b(:,7,:) = bed_seen;  b(:,8,:) = bed_tfx;  b(:,9,:) = bed_tfz
    b(:,10,:) = bed_seen_g
    Call write_field_sdf(snapshot_name//'.bed', b)
    Deallocate( b )

  End Subroutine write_bed


  !> Bed state from <filein>.bed (written by write_bed); without the file the bed starts from &MORPHO
  Subroutine read_bed

    Logical :: have
    Real(Int64), Allocatable :: b(:,:,:)

    have = .False.
    If ( myid == 0 ) Inquire( file=Trim(Adjustl(filein))//'.bed', exist=have )
    Call Mpi_bcast( have, 1, MPI_logical, 0, MPI_COMM_WORLD, ierr )
    If ( .Not. have ) Then
       If ( myid == 0 ) Write(*,'(A)') ' WARNING: restart without a .bed file next to the snapshot, the bed starts from &MORPHO'
       Return
    End If
    Allocate( b(nxg,10,nzg) )
    b = 0d0
    Call read_field_sdf(Trim(Adjustl(filein))//'.bed', b)
    bed_h = b(:,1,:);  bed_gam = b(:,4,:);  bed_exch = b(:,5,:);  bed_gbl = b(:,6,:);  bed_seen = b(:,7,:)
    bed_tfx = b(:,8,:);  bed_tfz = b(:,9,:);  bed_seen_g = b(:,10,:)
    Deallocate( b )
    Call bed_halo(bed_h);  Call bed_halo(bed_gam);  Call bed_halo(bed_exch);  Call bed_halo(bed_gbl)
    Call bed_halo(bed_seen);  Call bed_halo(bed_tfx);  Call bed_halo(bed_tfz);  Call bed_halo(bed_seen_g)
    bed_restarted = .True.

  End Subroutine read_bed


  !> Inverse of write_field_sdf: rank 0 reads the file and sends every rank its slice (interior z planes)
  Subroutine read_field_sdf(filename, field)

    Character(*), Intent(In)    :: filename
    Real(Int64),  Intent(InOut) :: field(:,:,:)

    Integer(Int32) :: iproc, nxge_r, n_interior, unit_in, nm
    Real(Int64), Allocatable :: global_field(:,:,:), send_buf(:,:,:)

    nm = Size(field,2)
    If ( myid == 0 ) Then
       Allocate( global_field(nxg_global, nm, nzm_global) )
       Open(newunit=unit_in, file=Trim(filename), access='stream', form='unformatted', action='read', convert='big_endian')
       Read(unit_in) global_field
       Close(unit_in)
       Do iproc = 0, nprocs-1
          nxge_r     = ig2_global(iproc) - ig1_global(iproc) + 1
          n_interior = kg2_global(iproc) - kg1_global(iproc) - 1
          Allocate( send_buf(nxge_r, nm, n_interior) )
          send_buf = global_field( ig1_global(iproc):ig2_global(iproc), :, kg1_global(iproc):kg2_global(iproc)-2 )
          If ( iproc == 0 ) Then
             field(:,:,2:nzg-1) = send_buf
          Else
             Call MPI_Send(send_buf, nxge_r*nm*n_interior, MPI_real8, iproc, iproc, MPI_COMM_WORLD, ierr)
          End If
          Deallocate( send_buf )
       End Do
       Deallocate( global_field )
    Else
       Call MPI_Recv(field(:,:,2:nzg-1), nxg*nm*(nzg-2), MPI_real8, 0, myid, MPI_COMM_WORLD, istat, ierr)
    End If

  End Subroutine read_field_sdf

End Module morpho_bed
