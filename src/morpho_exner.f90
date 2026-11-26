!> Exner bed update: bed-load layer Gam (entrainment, saturation-length deposition, upwind transport), bed
!  height h from the bed-load and suspended exchange (scaled by morph_morfac), avalanching to the angle of
!  repose, and the staircase geometry refresh when a cell changes phase
Module morpho_exner

  Use iso_fortran_env, Only : Int32, Int64
  Use global
  Use mpi
  Use morpho_bed
  Use morpho_geometry, Only : morpho_refresh_geometry

  Implicit None

  Real(Int64), Allocatable, Dimension(:,:) :: qs, ub, vx, vz, dgb, dh   ! work arrays (nxg,nzg)
  Real(Int64) :: step_wall_s = 0d0   ! accumulated wall time of morpho_step on this rank
  Logical :: floor_warned = .False., flipped_c_synced = .False., first_call = .True.

Contains

  !> One flow step of the bed: closures from the bed stress, Gam transport, h update, avalanche, flips
  Subroutine morpho_step

    Integer(Int32) :: i, k, n, nsub, iter, jn, nflip_loc, nflip, ie, ke
    Real(Int64) :: Rg, Lsat, tm, ex, ez, hx, hz, dn, tanb, cosb, ust2, th, thce, fx, fz, dts, a, cmax(1), cmaxg(1), &
                   dhmax, hfloor, gs, hbar, dhs, dhi, fm, ft, tanphi, tw0, vc, va, fs, hxp, hxm, hzp, hzm
    Real(Int64), Allocatable :: Fxf(:,:), Fzf(:,:), gnew(:,:)

    ! wall-model stress, filtered over morph_tau_avg (the closures and, with a filter, the suspended pickup use it)
    If ( morph_ustar_fixed <= 0d0 ) Then
       !$acc update host(bed_tx,bed_tz)
       a = 1d0
       If ( morph_tau_avg > 0d0 ) a = Min(dt/morph_tau_avg, 1d0)
       bed_tfx(2:nxg-1,2:nzg-1) = bed_tfx(2:nxg-1,2:nzg-1) + a*(bed_tx(2:nxg-1,2:nzg-1) - bed_tfx(2:nxg-1,2:nzg-1))
       bed_tfz(2:nxg-1,2:nzg-1) = bed_tfz(2:nxg-1,2:nzg-1) + a*(bed_tz(2:nxg-1,2:nzg-1) - bed_tfz(2:nxg-1,2:nzg-1))
       If ( morph_tau_avg > 0d0 ) Then
          !$acc update device(bed_tfx,bed_tfz)
       End If
    End If

    ! frozen bed (morph_morfac = 0) or before morph_t_start: the suspended exchange of this period does not reach the bed height
    tw0 = MPI_WTIME()
    If ( morph_morfac <= 0d0 .Or. t < morph_t_start ) Then
       If ( morph_morfac > 0d0 ) Then
          !$acc update host(bed_exch)
          bed_seen = bed_exch
          bed_seen_g = bed_gbl + bed_gam
       End If
       Return
    End If

    If ( .Not. Allocated(qs) ) Then
       Allocate( qs(nxg,nzg), ub(nxg,nzg), vx(nxg,nzg), vz(nxg,nzg), dgb(nxg,nzg), dh(nxg,nzg) )
    End If
    Allocate( Fxf(nxg,nzg), Fzf(nxg,nzg), gnew(nxg,nzg) )

    tanphi = Tan(morph_phi_r*acos(-1d0)/180d0)
    !$acc update host(bed_exch)
    hbar = 0d0
    If ( morph_tau_gain /= 0d0 ) hbar = bed_mean_h()
    Rg   = (rho_s/rho_f - 1d0)*grav*d_s
    Lsat = morph_L_sat
    If ( Lsat <= 0d0 ) Lsat = Merge(25d0*d_s, 2.2d0*rho_s/rho_f*d_s, morph_regime == 1)
    ! closures per column: stress, transport direction, saturated flux, bed-load speed
    qs = 0d0;  ub = 0d0;  vx = 0d0;  vz = 0d0
    Do k = 2, nzg-1
       Do i = 2, nxg-1
          If ( morph_ustar_fixed > 0d0 ) Then
             bed_tfx(i,k) = morph_ustar_fixed**2*Max(1d0 + morph_tau_gain*(bed_h(i,k) - hbar), 0d0)
             bed_tfz(i,k) = 0d0
          End If
          If ( bed_dead(i,k) /= 0 ) Cycle   ! covered by a fixed body: no transport
          tm = Sqrt(bed_tfx(i,k)**2 + bed_tfz(i,k)**2)
          ex = 1d0;  ez = 0d0
          If ( tm > 1d-30 ) Then
             ex = bed_tfx(i,k)/tm;  ez = bed_tfz(i,k)/tm
          End If
          ! a covered neighbour is a wall: zero gradient across it
          hxp = Merge(bed_h(i,k), bed_h(i+1,k), bed_dead(i+1,k) /= 0);  hxm = Merge(bed_h(i,k), bed_h(i-1,k), bed_dead(i-1,k) /= 0)
          hzp = Merge(bed_h(i,k), bed_h(i,k+1), bed_dead(i,k+1) /= 0);  hzm = Merge(bed_h(i,k), bed_h(i,k-1), bed_dead(i,k-1) /= 0)
          hx = (hxp - hxm)/(2d0*dx)
          hz = (hzp - hzm)/(2d0*dz)
          fx = ex - morph_deflect*hx/Sqrt(Max(tm/Rg, morph_theta_c))
          fz = ez - morph_deflect*hz/Sqrt(Max(tm/Rg, morph_theta_c))
          dn = Sqrt(fx*fx + fz*fz)
          If ( dn > 1d-12 ) Then
             fx = fx/dn;  fz = fz/dn
          Else
             fx = ex;  fz = ez
          End If
          ! critical Shields number along the transport direction (uphill harder, downhill easier)
          tanb = fx*hx + fz*hz
          cosb = 1d0/Sqrt(1d0 + tanb*tanb)
          thce = morph_theta_c*Max(cosb + tanb*cosb/tanphi, 0.1d0)
          th   = tm/Rg
          If ( morph_regime == 1 ) Then
             If ( th > thce ) qs(i,k) = morph_qb_coef*(th - thce)**1.5d0*d_s*Sqrt(Rg)
          Else
             ust2 = thce*Rg
             If ( tm > ust2 ) qs(i,k) = morph_cq*rho_f/rho_s*tm**1.5d0/grav*(1d0 - ust2/tm)
          End If
          qs(i,k) = Min( qs(i,k), 0.5d0*bed_erod(i,k)*Lsat )   ! no more than the bed has above the floor
          ub(i,k) = morph_ub_fac*Sqrt(Max(tm, morph_theta_c*Rg))
          vx(i,k) = ub(i,k)*fx;  vz(i,k) = ub(i,k)*fz
       End Do
    End Do
    Call bed_halo(vx);  Call bed_halo(vz)
    If ( first_call ) Then
       If ( .Not. bed_restarted ) Then
          ! the layer content that exists at the start was taken from the bed (without changing its height)
          bed_gam = morph_gam_init*qs/Max(ub, 1d-30)
          bed_gbl = bed_gbl - bed_gam
          Call bed_halo(bed_gam);  Call bed_halo(bed_gbl)
          bed_seen_g = bed_gbl + bed_gam
       End If
       first_call = .False.
    End If

    ! bed-load layer: explicit upwind transport (substeps for the CFL), implicit relaxation to the saturated flux
    cmax(1) = Maxval(Abs(vx(2:nxg-1,2:nzg-1)))/dx + Maxval(Abs(vz(2:nxg-1,2:nzg-1)))/dz
    Call MPI_Allreduce(cmax, cmaxg, 1, MPI_real8, MPI_MAX, MPI_COMM_WORLD, ierr)
    nsub = Max(1, Ceiling(dt*cmaxg(1)))
    dts  = dt/nsub
    dgb  = 0d0
    Do n = 1, nsub
       Fxf = 0d0;  Fzf = 0d0
       Do k = 2, nzg-1
          Do i = 1, nxg-1
             fx = 0.5d0*(vx(i,k) + vx(i+1,k))
             Fxf(i,k) = fx*Merge(bed_gam(i,k), bed_gam(i+1,k), fx >= 0d0)
             If ( bed_dead(i,k) /= 0 .Or. bed_dead(i+1,k) /= 0 ) Fxf(i,k) = 0d0
          End Do
       End Do
       Do k = 1, nzg-1
          Do i = 2, nxg-1
             fz = 0.5d0*(vz(i,k) + vz(i,k+1))
             Fzf(i,k) = fz*Merge(bed_gam(i,k), bed_gam(i,k+1), fz >= 0d0)
             If ( bed_dead(i,k) /= 0 .Or. bed_dead(i,k+1) /= 0 ) Fzf(i,k) = 0d0
          End Do
       End Do
       Do k = 2, nzg-1
          Do i = 2, nxg-1
             gnew(i,k) = ( bed_gam(i,k) + dts*( -(Fxf(i,k) - Fxf(i-1,k))/dx - (Fzf(i,k) - Fzf(i,k-1))/dz &
                                               + qs(i,k)/Lsat ) )/( 1d0 + dts*ub(i,k)/Lsat )
             dgb(i,k) = dgb(i,k) + dts*( gnew(i,k)*ub(i,k) - qs(i,k) )/Lsat
          End Do
       End Do
       bed_gam(2:nxg-1,2:nzg-1) = gnew(2:nxg-1,2:nzg-1)
       Call bed_halo(bed_gam)
    End Do

    ! bed height: bed-load and suspended gain, scaled by the morphological factor
    hfloor = bed_floor_h()
    ! with a filter time the pending gain reaches the height over morph_tau_avg: the turbulent noise of the exchange is
    ! averaged before MORFAC multiplies it
    ft = 1d0
    If ( morph_tau_avg > 0d0 ) ft = Min(dt/morph_tau_avg, 1d0)
    dhs = 0d0
    Do k = 2, nzg-1
       Do i = 2, nxg-1
          If ( bed_dead(i,k) /= 0 ) Cycle
          bed_gbl(i,k) = bed_gbl(i,k) + dgb(i,k)
          ! gain not yet in the bed height (real volume per area; the bed-load layer content is part of it, so only the
          ! divergence of the bed-load flux changes the height, not the build-up of the layer); a fraction of it
          ! (dt/morph_tau_avg, at most a quarter cell
          ! of accelerated change) reaches the height each step and the rest stays pending, so the height follows MORFAC
          ! times the gain without bias
          gs = (bed_exch(i,k) - bed_seen(i,k)) + (bed_gbl(i,k) + bed_gam(i,k) - bed_seen_g(i,k))
          dhi = morph_morfac*gs/(1d0 - morph_porosity)
          fm = ft
          If ( fm*Abs(dhi) > 0.25d0*dymin ) fm = 0.25d0*dymin/Abs(dhi)
          bed_seen(i,k) = bed_seen(i,k) + fm*(bed_exch(i,k) - bed_seen(i,k))
          bed_seen_g(i,k) = bed_seen_g(i,k) + fm*(bed_gbl(i,k) + bed_gam(i,k) - bed_seen_g(i,k))
          dhs = Max(dhs, fm*Abs(dhi))
          bed_h(i,k) = bed_h(i,k) + fm*dhi
       End Do
    End Do

    ! the floor cannot be eroded: what the flux divergence would take below it is taken from the bed above the floor
    ! instead (every column in proportion to its height above it), so no sediment appears
    Call bed_unique_range(ie, ke)
    vc = 0d0;  va = 0d0
    Do k = 2, ke
       Do i = 2, ie
          If ( bed_dead(i,k) /= 0 ) Cycle
          If ( bed_h(i,k) < hfloor ) vc = vc + (hfloor - bed_h(i,k))
          If ( bed_h(i,k) > hfloor ) va = va + (bed_h(i,k) - hfloor)
       End Do
    End Do
    cmax(1) = vc;  Call MPI_Allreduce(cmax, cmaxg, 1, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr);  vc = cmaxg(1)
    cmax(1) = va;  Call MPI_Allreduce(cmax, cmaxg, 1, MPI_real8, MPI_SUM, MPI_COMM_WORLD, ierr);  va = cmaxg(1)
    If ( vc > 0d0 ) Then
       If ( .Not. floor_warned ) Then
          Write(*,'(A,I0)') ' WARNING: erosion reached the floor, the shortfall is taken from the bed above it (step ', istep
          floor_warned = .True.
       End If
       fs = Max(1d0 - vc/Max(va, 1d-300), 0d0)
       Where ( bed_h > hfloor .And. bed_dead == 0 ) bed_h = hfloor + (bed_h - hfloor)*fs
       Where ( bed_h < hfloor .And. bed_dead == 0 ) bed_h = hfloor
    End If
    Call bed_halo(bed_h);  Call bed_halo(bed_gbl)

    ! time step cap of the next step: the bed moves at most a quarter cell
    cmax(1) = dhs
    Call MPI_Allreduce(cmax, cmaxg, 1, MPI_real8, MPI_MAX, MPI_COMM_WORLD, ierr)
    dt_morph_cap = 1d10
    If ( cmaxg(1) > 0d0 ) dt_morph_cap = 0.25d0*dymin*dt/cmaxg(1)

    ! avalanche: Jacobi sweeps moving the excess of the face slopes over tan(phi_r) downhill (conservative)
    Do iter = 1, morph_aval_iter
       dh = 0d0
       dhmax = 0d0
       Do k = 2, nzg-1
          Do i = 2, nxg-1
             If ( bed_dead(i,k) /= 0 ) Cycle
             If ( bed_dead(i-1,k) == 0 ) Then
                Call face_transfer(bed_h(i,k), bed_h(i-1,k), dx, fx);  dh(i,k) = dh(i,k) + fx
             End If
             If ( bed_dead(i+1,k) == 0 ) Then
                Call face_transfer(bed_h(i,k), bed_h(i+1,k), dx, fx);  dh(i,k) = dh(i,k) + fx
             End If
             If ( bed_dead(i,k-1) == 0 ) Then
                Call face_transfer(bed_h(i,k), bed_h(i,k-1), dz, fx);  dh(i,k) = dh(i,k) + fx
             End If
             If ( bed_dead(i,k+1) == 0 ) Then
                Call face_transfer(bed_h(i,k), bed_h(i,k+1), dz, fx);  dh(i,k) = dh(i,k) + fx
             End If
             dhmax = Max(dhmax, Abs(dh(i,k)))
          End Do
       End Do
       cmax(1) = dhmax
       Call MPI_Allreduce(cmax, cmaxg, 1, MPI_real8, MPI_MAX, MPI_COMM_WORLD, ierr)
       If ( cmaxg(1) < 1d-9*dx ) Exit
       bed_h(2:nxg-1,2:nzg-1) = bed_h(2:nxg-1,2:nzg-1) + dh(2:nxg-1,2:nzg-1)
       Call bed_halo(bed_h)
    End Do

    bed_erod = Max(bed_h - hfloor, 0d0)*(1d0 - morph_porosity)/(morph_morfac*dt)
    bed_erod = Merge(0d0, bed_erod, bed_dead /= 0)
    !$acc update device(bed_erod)

    ! cells that changed phase: the sediment of a cell buried by the bed joins the bed, the geometry follows
    nflip_loc = 0
    Do k = 1, nzg
       Do i = 1, nxg
          jn = Count( yg(2:nyg-1) < bed_h(i,k) ) + 1
          If ( jn /= bed_jb(i,k) ) Then
             nflip_loc = nflip_loc + 1
             If ( sediment_flag >= 1 .And. jn > bed_jb(i,k) ) Then
                If ( .Not. flipped_c_synced ) Call sync_c_host
                ! it joins the exchange like any deposit (scaled by MORFAC when it reaches the height, as the pickup that
                ! put it into suspension was)
                Do n = bed_jb(i,k)+1, jn
                   bed_exch(i,k) = bed_exch(i,k) + Cscal(i,n,k)*(y(n) - y(n-1))
                   Cscal(i,n,k) = 0d0
                End Do
             End If
             bed_jb(i,k) = jn
          End If
       End Do
    End Do
    Call MPI_Allreduce(nflip_loc, nflip, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    If ( nflip > 0 ) Then
       Call bed_halo(bed_h);  Call bed_halo(bed_exch);  Call bed_halo(bed_seen)
       !$acc update device(bed_jb,bed_exch)
       If ( flipped_c_synced ) Then
          !$acc update device(Cscal)
          flipped_c_synced = .False.
       End If
       Call body_dead_update
       Call morpho_refresh_geometry
    End If

    !$acc update device(bed_h)
    step_wall_s = step_wall_s + MPI_WTIME() - tw0
    Deallocate( Fxf, Fzf, gnew )

  Contains

    !> Mass moved off the cell with height h1 towards a neighbour h2 when the face slope exceeds tan(phi_r)
    Subroutine face_transfer(h1, h2, ds, t)

      Real(Int64), Intent(In)  :: h1, h2, ds
      Real(Int64), Intent(Out) :: t
      Real(Int64) :: ex_

      t = 0d0
      ex_ = Abs(h1 - h2) - tanphi*ds
      If ( ex_ > 0d0 ) t = -Sign(0.2d0*ex_, h1 - h2)

    End Subroutine face_transfer

    Subroutine sync_c_host

      !$acc update host(Cscal)
      flipped_c_synced = .True.

    End Subroutine sync_c_host

  End Subroutine morpho_step


  !> Append the mass budget of the step to morph_budget.dat: step, t, suspended, bed (suspended + bed-load
  !  gain), their total with the bed-load layer, the layer content and the bed volume above the datum
  Subroutine morpho_report

    Real(Int64) :: m_susp, m_bed, m_gam, m_h
    Integer(Int32) :: ibud

    If ( sediment_flag >= 1 ) Then
       Call bed_budget(m_susp, m_bed, m_gam, m_h, Cs=Cscal)
    Else
       Call bed_budget(m_susp, m_bed, m_gam, m_h)
    End If
    If ( myid == 0 ) Then
       Open(newunit=ibud, file='morph_budget.dat', position='append', action='write')
       Write(ibud,'(I8,6ES24.15)') istep, t, m_susp, m_bed, m_susp + m_bed + m_gam, m_gam, m_h
       Close(ibud)
    End If

  End Subroutine morpho_report

End Module morpho_exner
