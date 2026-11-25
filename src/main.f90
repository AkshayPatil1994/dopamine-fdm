!			Main Dopamine Program
Program dopamine

  Use iso_fortran_env, Only : error_unit, Int32, Int64
  Use global
  Use input_output
  Use initialization
  Use time_integration
  Use boundary_conditions, Only : apply_boundary_conditions
  Use monitor
  Use finalization
  Use reynolds_stress_budget
  Use time_stats
  Use probe_output
  Use morpho_bed, Only : bed_budget
  Use morpho_geometry, Only : morpho_refresh_geometry, refresh_wall_s
  Use restart_output, Only : trim_restart_text_files
  Use vof_twofluid, Only : vof_flow_init, compute_time_step_vof
  
  Implicit None

  Character(300) :: input_file

  ! initialize everything and read input file and input flow field;
  ! optional positional argument overrides the default ./input_parameters
  If ( Command_Argument_Count() >= 1 ) Then
     Call Get_Command_Argument(1, input_file)
     Call initialize(Trim(input_file))
  Else
     Call initialize
  End If

  Call trim_restart_text_files

  ! initialise Reynolds stress budget module (allocates accumulators)
  Call init_rsb

  ! time-averaged statistics (allocates the device sums, reloads them on a restart)
  Call init_tavg

  ! initialise slice/line probe output (resolve grid indices, open files)
  Call init_probes

  ! two-fluid VOF state (density, pressure predictor, hydrostatic reference) from the initialised C and U,V,W
  If ( vof_flow >= 1 ) Call vof_flow_init

  Call summary
     
  ! fill ghost/halo cells of the initial fields, since the first RK stage's RHS reads them before any
  ! stage-end BC call. Skipped on restart: the file already holds the filled ghost and wall rows, and
  ! re-applying the wall (Robin) BCs would use slip lengths not yet in the file (wall-model alpha), so the run
  ! would differ from an uninterrupted one.
  If ( restart == 0 ) Call apply_boundary_conditions(after_projection=.True.)
  If ( sediment_flag >= 1 .And. ibm_input_mode >= 1 ) Call apply_ghost_cell_ibm_scalar_noflux(Cscal)
  If ( boussinesq_flag >= 1 .And. ibm_input_mode >= 1 ) Call apply_ghost_cell_ibm_scalar(Tscal)

  ! temporal loop: nsteps>0 runs a fixed step count, nsteps<0 runs until t >= sim_end_time
  istep = 0
  Do

     istep = istep + 1

     ! time step
     If ( vof_flow >= 1 ) Then
        Call compute_time_step_vof
     Else
        Call compute_time_step_RK3
     End If

     ! accumulate Reynolds stress statistics (no-op when rsb_active==0)
     If ( morph_refresh_every > 0 ) Then
        If ( Mod(istep, morph_refresh_every) == 0 ) Call morpho_refresh_geometry
     End If

     Call accumulate_rsb

     ! write RSB window average when a full window has been accumulated
     If ( rsb_active == 1 .And. istep >= rsb_nstart .And. &
          n_accum > 0 .And. Mod(istep - rsb_nstart + rsb_freq, rsb_freq) == 0 ) Then
        Call output_rsb
     End If

     Call accumulate_tavg

     Call output_monitor

     Call output_data

     If ( morpho_flag >= 1 .And. sediment_flag >= 1 .And. Mod(istep, nmonitor) == 0 ) Then
        Block
           Real(Int64) :: m_susp, m_bed
           Integer(Int32) :: ibud
           Call bed_budget(Cscal, m_susp, m_bed)
           If ( myid == 0 ) Then
              Open(newunit=ibud, file='morph_budget.dat', position='append', action='write')
              Write(ibud,'(I8,4ES24.15)') istep, t, m_susp, m_bed, m_susp + m_bed
              Close(ibud)
           End If
        End Block
     End If

     ! write 2-D slice and 1-D line probes (gated on slice_freq/line_freq)
     Call write_probes

     ! stopping criteria: step-count based (nsteps>0) or time based (nsteps<0)
     If ( nsteps > 0 ) Then
        If ( istep >= nsteps ) Exit
     Else
        ! tolerance: t can land one ULP short of sim_end_time after dt-snapping in compute_time_step_RK3
        If ( t >= sim_end_time - 1d-10 ) Exit
     End If

  End Do

  If ( morph_refresh_every > 0 ) Then
     Block
        Real(Int64) :: tmax
        Call MPI_Reduce(refresh_wall_s, tmax, 1, MPI_real8, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
        If ( myid == 0 ) Write(*,'(A,I0,A,ES10.3,A)') ' MORPHO: geometry rebuilt every ', morph_refresh_every, &
             ' steps, total wall time (max over ranks) ', tmax, ' s'
     End Block
  End If

  Call finalize_probes
  Call finalize_rsb
  Call finalize_tavg
  Call finalize

End program dopamine
