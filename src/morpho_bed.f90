!> Erodible bed state: height h(x,z) on the cell-centre columns, and its staircase signed distance
Module morpho_bed

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi
  Use decomp, Only : x_periodic_partner, z_periodic_partner

  Implicit None

  Real(Int64), Allocatable, Dimension(:,:) :: bed_h   ! bed height [m] per cell column (nxg,nzg)
  ! kinematic bed shear stress [m^2/s^2] on the top face of each column, along x and z (last wall-model stage)
  Real(Int64), Allocatable, Dimension(:,:) :: bed_tx, bed_tz
  ! index of the top solid cell of each column (cells j <= bed_jb are solid)
  Integer(Int32), Allocatable, Dimension(:,:) :: bed_jb
  ! suspended-sediment exchange with the bed per unit area [m/s of solids]: pickup bed_E, and the net
  ! deposition (ws C - E) of each scalar RK stage, bed_X(:,:,stage); bed_exch is its time integral [m]
  Real(Int64), Allocatable, Dimension(:,:)   :: bed_E, bed_exch
  Real(Int64), Allocatable, Dimension(:,:,:) :: bed_X

Contains

  !> One-element stand-ins for the device-resident bed arrays that the scalar kernel lists, when the bed is off
  Subroutine bed_stub

    Allocate( bed_jb(1,1), bed_E(1,1), bed_X(1,1,3) )
    bed_jb = 0;  bed_E = 0d0;  bed_X = 0d0
    !$acc enter data copyin(bed_jb,bed_E,bed_X)

  End Subroutine bed_stub


  !> Initial bed height from &MORPHO: flat, periodic Gaussian bump, or a step in x
  Subroutine bed_init

    Integer(Int32) :: i, k
    Real(Int64) :: dx, dz

    If ( Allocated(bed_h) ) Deallocate( bed_h )
    Allocate( bed_h(nxg,nzg) )
    If ( Allocated(bed_tx) ) Then
       !$acc exit data delete(bed_tx,bed_tz)
       Deallocate( bed_tx, bed_tz )
    End If
    Allocate( bed_tx(nxg,nzg), bed_tz(nxg,nzg) )
    bed_tx = 0d0;  bed_tz = 0d0
    !$acc enter data copyin(bed_tx,bed_tz)
    If ( Allocated(bed_jb) ) Then
       !$acc exit data delete(bed_jb,bed_E,bed_exch,bed_X)
       Deallocate( bed_jb, bed_E, bed_exch, bed_X )
    End If
    Allocate( bed_jb(nxg,nzg), bed_E(nxg,nzg), bed_exch(nxg,nzg), bed_X(nxg,nzg,3) )
    bed_E = 0d0;  bed_exch = 0d0;  bed_X = 0d0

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
          End Select
       End Do
    End Do

    ! the domain floor stays buried: the first fluid cell of a column has a solid cell below it
    If ( Minval(bed_h(2:nxg-1,2:nzg-1)) <= yg(2) ) Then
       If ( myid == 0 ) Write(*,'(A)') ' ERROR: the bed must lie above the first cell centre everywhere (domain floor buried)'
       Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    End If
    Do k = 1, nzg
       Do i = 1, nxg
          bed_jb(i,k) = Count( yg(2:nyg-1) < bed_h(i,k) ) + 1
       End Do
    End Do
    !$acc enter data copyin(bed_jb,bed_E,bed_exch,bed_X)

  End Subroutine bed_init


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


  !> Pickup flux E = ws E_s(u*) [m/s] of every column: Garcia and Parker (1991) entrainment, with the bed
  !  friction velocity from the wall-model stress, or morph_ustar_fixed
  Subroutine bed_pickup

    Integer(Int32) :: i, k
    Real(Int64) :: ustar, Rp, Zu, Aeb

    Rp = Sqrt( (rho_s/rho_f - 1d0)*grav*d_s )*d_s/nu
    !$acc parallel loop collapse(2) private(ustar,Zu,Aeb) present(bed_tx,bed_tz,bed_E)
    Do k = 2, nzg-1
       Do i = 2, nxg-1
          ustar = Sqrt( Sqrt( bed_tx(i,k)**2 + bed_tz(i,k)**2 ) )
          If ( morph_ustar_fixed > 0d0 ) ustar = morph_ustar_fixed
          If ( Rp > 3.5d0 ) Then
             Zu = ustar/ws*Rp**0.6d0
          Else
             Zu = 0.586d0*ustar/ws*Rp**1.23d0
          End If
          Aeb = 1.3d-7*Zu**5
          bed_E(i,k) = ws*Aeb/( 1d0 + Aeb/0.3d0 )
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


  !> Suspended mass and bed gain in solid volume [m^3], summed over the ranks (both returned on every rank):
  !  their sum is conserved by the sediment exchange
  Subroutine bed_budget(Cs, m_susp, m_bed)

    Real(Int64), Intent(In)  :: Cs(nxg,nyg,nzg)
    Real(Int64), Intent(Out) :: m_susp, m_bed

    Integer(Int32) :: i, j, k, ie, ke, partner
    Logical :: first_x, last_x, first_z, last_z
    Real(Int64) :: loc(2), glob(2)

    !$acc update host(bed_exch,Cs)
    ! with a periodic wrap the last cell of the last rank duplicates the first cell (apply_periodic_bc_x/z)
    Call x_periodic_partner(first_x, last_x, partner)
    Call z_periodic_partner(first_z, last_z, partner)
    ie = nxg-1;  ke = nzg-1
    If ( x_bc_type == 0 .And. last_x ) ie = nxg-2
    If ( z_bc_type == 0 .And. last_z ) ke = nzg-2
    loc = 0d0
    Do k = 2, ke
       Do i = 2, ie
          loc(2) = loc(2) + bed_exch(i,k)*(x(i)-x(i-1))*(z(k)-z(k-1))
          Do j = bed_jb(i,k)+1, nyg-1
             loc(1) = loc(1) + Cs(i,j,k)*(x(i)-x(i-1))*(y(j)-y(j-1))*(z(k)-z(k-1))
          End Do
       End Do
    End Do
    Call MPI_Allreduce(loc, glob, 2, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr)
    m_susp = glob(1);  m_bed = glob(2)

  End Subroutine bed_budget


  !> Bed state next to a snapshot, as <snapshot>.bed: h, tau_x, tau_z on the SDF layout (global x with ghost
  !  columns, 3, interior z)
  Subroutine write_bed(snapshot_name)

    Character(*), Intent(In) :: snapshot_name

    Real(Int64), Allocatable :: b(:,:,:)

    If ( morpho_flag < 1 ) Return
    !$acc update host(bed_tx,bed_tz)
    Allocate( b(nxg,3,nzg) )
    b(:,1,:) = bed_h;  b(:,2,:) = bed_tx;  b(:,3,:) = bed_tz
    Call write_field_sdf(snapshot_name//'.bed', b)
    Deallocate( b )

  End Subroutine write_bed

End Module morpho_bed
