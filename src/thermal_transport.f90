!> Boussinesq temperature transport (advection-diffusion) and its boundary conditions
Module thermal_transport

  Use iso_fortran_env,  Only : Int32, Int64
  Use global
  Use mpi
  Use decomp, Only : x_periodic_partner
  Use boundary_conditions, Only : update_ghost_interior_planes_x, apply_inflow_bc_scalar_x, &
                                  outflow_convection_velocity, outflow_stage_dt
  Use scalar_transport,    Only : compute_rhs_scalar_core, finish_scalar_halos, finish_scalar_halos_dev, scalar_x_inflow_outflow_dev

  Implicit None

Contains

  !> Compute RHS for temperature advection-diffusion; molecular+turbulent diffusivity from Pr/Pr_t, no
  !  settling term
  Subroutine compute_rhs_temperature(T_, U_, V_, W_, Ft_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(In)    :: T_
    Real(Int64), Dimension(nx,  nyg, nzg), Intent(In)    :: U_
    Real(Int64), Dimension(nxg, ny,  nzg), Intent(In)    :: V_
    Real(Int64), Dimension(nxg, nyg, nz ), Intent(In)    :: W_
    Real(Int64), Dimension(2:nxg-1, 2:nyg-1, 2:nzg-1), Intent(Out) :: Ft_

    Call compute_rhs_scalar_core(T_, U_, V_, W_, 0d0, nu/Pr, 1d0/Pr_t, .True., .False., 1, Ft_)

  End Subroutine compute_rhs_temperature


  !> Apply boundary conditions to temperature T (x-periodic or SEM-inflow/convective-outflow, z-MPI halo,
  !  y-wall adiabatic/isothermal); one rank works on the device copy, several ranks stage the host copy
  Subroutine apply_temperature_bc(T_)

    Real(Int64), Dimension(nxg, nyg, nzg), Intent(InOut) :: T_

    Real(Int64) :: Uc, courant
    Real(Int64) :: plane(1, nyg, nzg)
    Logical :: is_first_x, is_last_x
    Integer(Int32) :: partner_x
    Integer(Int32) :: i, j, k

    If ( nprocs == 1 ) Then
       If ( x_bc_type == 1 ) Then
          Call apply_inflow_bc_scalar_x(plane)
          Call scalar_x_inflow_outflow_dev(T_, plane)
       End If
       Call finish_scalar_halos_dev(T_)
       !$acc kernels present(T_)
       If ( T_bc_bot == 1 ) Then
          T_(:,1,:) = 2d0*T_wall_bot - T_(:,2,:)
       Else
          T_(:,1,:) = T_(:,2,:)
       End If
       If ( T_bc_top == 1 ) Then
          T_(:,nyg,:) = 2d0*T_wall_top - T_(:,nyg-1,:)
       Else
          T_(:,nyg,:) = T_(:,nyg-1,:)
       End If
       !$acc end kernels
       If ( ibm_input_mode >= 1 .And. Allocated(phi) ) Then
          !$acc parallel loop collapse(3) present(T_,phi)
          Do k = 2, nzg-1
             Do j = 2, nyg-1
                Do i = 2, nxg-1
                   If ( phi(i,j,k) < 0d0 ) T_(i,j,k) = T_ref
                End Do
             End Do
          End Do
       End If
       Return
    End If

    !$acc update host(T_)

    ! x direction: interior-rank seam planes, then Dirichlet-SEM inflow / convective outflow (periodic wrap
    ! comes in finish_scalar_halos) the seam exchange runs on device memory in multi-GPU builds: push the
    ! host state, exchange, bring the planes back
    !$acc update device(T_)
    Call update_ghost_interior_planes_x(T_, 4)
    !$acc update host(T_)
    If ( x_bc_type == 1 ) Then
       Call x_periodic_partner(is_first_x, is_last_x, partner_x)
       Call apply_inflow_bc_scalar_x(T_)
       Uc = outflow_convection_velocity()   ! scalar-only, safe to call from host code (see boundary_conditions.f90)
       courant = Min(Max(Uc,0d0)*outflow_stage_dt()/dx, 1d0)
       If ( is_last_x ) T_(nxg,:,:) = T_(nxg,:,:) - courant*( T_(nxg,:,:) - T_(nxg-1,:,:) )
    End If

    Call finish_scalar_halos(T_)

    ! y-bottom ghost: 0=adiabatic (zero-gradient), 1=isothermal (Dirichlet mirror),
    ! 2=rough EQWM flux BC (zero-gradient ghost, the wall flux qT_wall enters compute_rhs_scalar_core)
    If ( T_bc_bot == 0 ) Then
       T_(:,1,:) = T_(:,2,:)
    Else If ( T_bc_bot == 1 ) Then
       T_(:,1,:) = 2d0*T_wall_bot - T_(:,2,:)
    Else
       T_(:,1,:) = T_(:,2,:)
    End If

    ! y-top ghost
    If ( T_bc_top == 0 ) Then
       T_(:,nyg,:) = T_(:,nyg-1,:)
    Else If ( T_bc_top == 1 ) Then
       T_(:,nyg,:) = 2d0*T_wall_top - T_(:,nyg-1,:)
    Else
       T_(:,nyg,:) = T_(:,nyg-1,:)
    End If

    ! Fallback safety net inside IBM solid cells; apply_ghost_cell_ibm_scalar (ibm.f90) enforces the actual
    ! physical wall condition
    If ( ibm_input_mode >= 1 .And. Allocated(phi) ) Then
       Where ( phi(2:nxg-1, 2:nyg-1, 2:nzg-1) < 0d0 )
          T_(2:nxg-1, 2:nyg-1, 2:nzg-1) = T_ref
       End Where
    End If

    !$acc update device(T_)

  End Subroutine apply_temperature_bc


End Module thermal_transport
