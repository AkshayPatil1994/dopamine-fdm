!> Rebuild of the bed-derived geometry data of the staircase IBM after the bed height changed
Module morpho_geometry

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi
  Use morpho_bed, Only : bed_to_phi
  Use vof_pressure, Only : vp_build_ibm_masks, vp_mu, vp_mv, vp_mw
  Use adv_hybrid, Only : adv_init
  Use sgs_models, Only : sgs_ibm_band

  Implicit None

  Real(Int64) :: refresh_wall_s = 0d0   ! accumulated wall time of the rebuilds on this rank

Contains

  !> phi, Umask_cc, the face masks, the hybrid-advection betas and the SGS band from bed_h (host), then to the
  !  device. phi on the rank seams is analytic in bed_h, so no exchange is needed while bed_h is.
  Subroutine morpho_refresh_geometry

    Integer(Int32) :: i, j, k
    Real(Int64) :: t0

    t0 = MPI_WTIME()
    Call bed_to_phi(phi)
    Do k = 1, nzg
       Do j = 1, nyg
          Do i = 1, nxg
             Umask_cc(i,j,k) = Merge(1d0, 0d0, phi(i,j,k) >= 0d0)
          End Do
       End Do
    End Do
    Call vp_build_ibm_masks
    If ( advection_scheme == 2 ) Call adv_init
    If ( Allocated(sgs_ibm_band) ) Then
       !$acc exit data delete(sgs_ibm_band)
       Deallocate( sgs_ibm_band )
    End If
    !$acc update device(phi,Umask_cc,vp_mu,vp_mv,vp_mw)
    refresh_wall_s = refresh_wall_s + MPI_WTIME() - t0

  End Subroutine morpho_refresh_geometry

End Module morpho_geometry
