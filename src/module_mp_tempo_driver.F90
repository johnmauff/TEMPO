module module_mp_tempo_driver
  !! tempo driver that converts 3d model input to 1d arrays used by the main code
  !! also allocates and fills diagnostic arrays
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs, ty_tempo_table_cfgs
  use module_mp_tempo_params, only : wp, sp, dp, nt_c_l, nt_c_o
  use module_mp_tempo_main, only : tempo_main_host, tempo_main_setup, tempo_main_rain_processes, &
    tempo_main_ice_processes, tempo_main_riming_melting, tempo_main_apply_tendencies, &
    tempo_main_saturation_adjustment, tempo_main_sedimentation_rain, &
    tempo_main_sedimentation_graupel, tempo_main_sedimentation_snow_ice_cloud, tempo_main_finalize, &
    ty_tempo_column_diags, n_tend
  use module_mp_tempo_workspace, only : tempo_ws_ensure, ws_t1d, ws_p1d, ws_qv1d, ws_qc1d, &
    ws_qr1d, ws_qi1d, ws_qs1d, ws_qg1d, ws_ni1d, ws_nr1d, ws_w1d, ws_dz1d, ws_nc1d, ws_nwfa1d, &
    ws_nifa1d, ws_ng1d, ws_qb1d, ws_rain_med_vol_diam1d, ws_graupel_med_vol_diam1d, &
    ws_refl10cm1d, ws_re_cloud1d, ws_re_ice1d, ws_re_snow1d, ws_max_hail_diameter1d, &
    ws_cloud_number_mixing_ratio1d
  use module_mp_tempo_utils, only : compute_efrw, compute_efsw, compute_drop_evap, qi_aut_qs
  use module_mp_tempo_ml, only : ty_tempo_ml_data, nc_ml_nodes, nc_ml_input, nc_ml_output, &
    nc_ml_trans_mean, nc_ml_trans_var, nc_ml_w00, nc_ml_w01, nc_ml_b00, nc_ml_b01, save_or_read_ml_data

  implicit none
  private

  public :: tempo_init, tempo_run, ty_tempo_driver_diags, tempo_aerosol_surface_emissions
  public :: tempo_diags_device_exit
#ifdef _OPENACC
  public :: tempo_run_subcycled
#endif
  public :: tempo_set_table_cfgs
  
  type(ty_tempo_table_cfgs) :: tempo_table_cfgs

  ! state between tempo_run_device's stage kernels, one element per workspace column: the
  ! column's precipitation diagnostics and whether it did microphysics (the stages after
  ! setup run only where it did). Device copies follow allocate/deallocate (declare create).
  type(ty_tempo_column_diags), allocatable :: ws_cdiags(:)
  logical, allocatable :: ws_has_micro(:)
  !$acc declare create(ws_cdiags, ws_has_micro)

  type :: ty_tempo_driver_diags
    real(wp), dimension(:,:), allocatable :: rain_precip
    real(wp), dimension(:,:), allocatable :: ice_liquid_equiv_precip
    real(wp), dimension(:,:), allocatable :: snow_liquid_equiv_precip
    real(wp), dimension(:,:), allocatable :: graupel_liquid_equiv_precip
    real(wp), dimension(:,:), allocatable :: frozen_fraction
    real(wp), dimension(:,:), allocatable :: frz_rain_precip
    real(wp), dimension(:,:), allocatable :: max_hail_diameter_sfc
    real(wp), dimension(:,:), allocatable :: max_hail_diameter_column
    real(wp), dimension(:,:,:), allocatable :: refl10cm
    real(wp), dimension(:,:,:), allocatable :: re_cloud
    real(wp), dimension(:,:,:), allocatable :: re_ice
    real(wp), dimension(:,:,:), allocatable :: re_snow
    real(wp), dimension(:,:,:), allocatable :: rain_med_vol_diam
    real(wp), dimension(:,:,:), allocatable :: graupel_med_vol_diam
    real(wp), dimension(:,:,:), allocatable :: cloud_number_mixing_ratio
  end type



  contains

!> initialize tempo microphysics
!! \section arg_table_tempo_init Argument Table
!! \htmlinclude tempo_init.html
!!
  subroutine tempo_init(aerosolaware_flag, hailaware_flag, semi_sedi_flag, cloud_condensation_flag, &
    refl10cm_from_melting_flag, ml_for_bl_nc_flag, ml_for_nc_flag, force_init_flag, tempo_cfgs)
    !! initialize tempo microphysics
    use module_mp_tempo_params, only : get_version, tempo_version, t_efrw, &
      initialize_graupel_vars, initialize_parameters, initialize_bins_for_tables, &
      initialize_array_efrw, initialize_array_efsw, initialize_arrays_drop_evap, &
      initialize_arrays_ccn, initialize_arrays_qi_aut_qs, &
      initialize_arrays_qr_acr_qs, initialize_arrays_qr_acr_qg, initialize_arrays_freezewater, &
      initialize_bins_for_hail_size, initialize_bins_for_radar

    logical, intent(in), optional :: aerosolaware_flag, hailaware_flag, refl10cm_from_melting_flag, &
      ml_for_bl_nc_flag, ml_for_nc_flag, force_init_flag, semi_sedi_flag, cloud_condensation_flag
    type(ty_tempo_cfgs), intent(inout) :: tempo_cfgs

    character(len=100) :: table_filename
    integer :: table_size
    logical :: initialize_mp_vars, force_init

    ! get tempo version from readme file
    call get_version(tempo_version, tempo_cfgs%verbose)

    ! check an allocatable array (t_efrw) to see if initialization can be skipped
    ! but allow for force initialization useful for testing
    force_init = .false.
    if (present(force_init_flag)) force_init = force_init_flag

    initialize_mp_vars = .true.
    if (allocated(t_efrw)) initialize_mp_vars = .false.
    if (force_init) initialize_mp_vars = .true.

    if (initialize_mp_vars) then
      if (present(aerosolaware_flag)) tempo_cfgs%aerosolaware_flag = aerosolaware_flag
      if (present(hailaware_flag)) tempo_cfgs%hailaware_flag = hailaware_flag
      if (present(ml_for_bl_nc_flag)) tempo_cfgs%ml_for_bl_nc_flag = ml_for_bl_nc_flag
      if (present(ml_for_nc_flag)) tempo_cfgs%ml_for_nc_flag = ml_for_nc_flag
      if (present(semi_sedi_flag)) tempo_cfgs%semi_sedi_flag = semi_sedi_flag
      if (present(cloud_condensation_flag)) tempo_cfgs%cloud_condensation_flag = cloud_condensation_flag
      if (present(refl10cm_from_melting_flag)) tempo_cfgs%refl10cm_from_melting_flag = refl10cm_from_melting_flag
#ifdef _OPENACC
      ! the machine-learning cloud number (module_mp_tempo_ml) is not ported to the device yet
      if (tempo_cfgs%ml_for_bl_nc_flag .or. tempo_cfgs%ml_for_nc_flag) then
        error stop 'tempo_init() --- ML cloud number options are not supported in OpenACC builds'
      endif
#endif

      if (tempo_cfgs%verbose) then
        write(*,'(A)') 'tempo_init() --- TEMPO microphysics configuration options: '
        write(*,'(A,L)') 'tempo_init() --- aerosol aware = ', tempo_cfgs%aerosolaware_flag
        write(*,'(A,L)') 'tempo_init() --- hail aware = ', tempo_cfgs%hailaware_flag
        write(*,'(A,L)') 'tempo_init() --- ML for subgrid cloud number = ', tempo_cfgs%ml_for_bl_nc_flag
        write(*,'(A,L)') 'tempo_init() --- ML for cloud number = ', tempo_cfgs%ml_for_nc_flag
        write(*,'(A,L)') 'tempo_init() --- reflectivity from melting snow/graupel = ', tempo_cfgs%refl10cm_from_melting_flag
        write(*,'(A,L)') 'tempo_init() --- semi-lagrangian sedimentation = ', tempo_cfgs%semi_sedi_flag
      endif 

      ! set graupel variables from hail_aware_flag
      call initialize_graupel_vars(tempo_cfgs%hailaware_flag) 
      if (tempo_cfgs%verbose) then
        write(*,'(A,L)') 'tempo_init() --- initialized graupel variables using hail aware = ', tempo_cfgs%hailaware_flag
      endif 

      ! set parameters that can depend on the host model
      call initialize_parameters() 
      if (tempo_cfgs%verbose) write(*,'(A)') 'tempo_init() --- initialized parameters'
      
      ! creates log-spaced bins of hydrometers for tables
      call initialize_bins_for_tables() 
      if (tempo_cfgs%verbose) write(*,'(A)') 'tempo_init() --- initialized bins for lookup tables'

      ! collision efficiencies between rain/snow and cloud water.
      call initialize_array_efrw()
      call compute_efrw()
      if (tempo_cfgs%verbose) then
        write(*,'(A)') 'tempo_init() --- initialized collision efficiency data for rain collecting cloud water'
      endif 
      call initialize_array_efsw()
      call compute_efsw()
      if (tempo_cfgs%verbose) then
        write(*,'(A)') 'tempo_init() --- initialized collision efficiency data for snow collecting cloud water'
      endif 

      ! drop evaporation
      call initialize_arrays_drop_evap()
      call compute_drop_evap()
      if (tempo_cfgs%verbose) write(*,'(A)') 'tempo_init() --- initialized drop evaporation data'

      ! cloud ice to snow and depositional growth
      call initialize_arrays_qi_aut_qs()
      call qi_aut_qs()

      ! CCN activation table
      table_filename = tempo_table_cfgs%ccn_table_name
      call initialize_arrays_ccn(table_size)
      call read_table_ccn(trim(table_filename), table_size, tempo_cfgs)
      if (tempo_cfgs%verbose) write(*,'(A)') 'tempo_init() --- initialized data for ccn lookup table'

      ! freeze water collection lookup table
      table_filename = tempo_table_cfgs%freezewater_table_name
      call initialize_arrays_freezewater(table_size)
      call read_table_freezewater(trim(table_filename), table_size, tempo_cfgs)
      if (tempo_cfgs%verbose) then
        write(*,'(A)') 'tempo_init() --- initialized data for frozen cloud water and rain lookup table'
      endif 

      ! rain-snow collection lookup table
      table_filename = tempo_table_cfgs%qrqs_table_name
      call initialize_arrays_qr_acr_qs(table_size)
      call read_table_qr_acr_qs(trim(table_filename), table_size, tempo_cfgs)
      if (tempo_cfgs%verbose) then
        write(*,'(A)') 'tempo_init() --- initialized data for rain-snow collection lookup table'
      endif 

      ! rain-graupel collection lookup table
      table_filename = tempo_table_cfgs%qrqg_table_name
      call initialize_arrays_qr_acr_qg(table_size)
      call read_table_qr_acr_qg(trim(table_filename), table_size, tempo_cfgs)
      if (tempo_cfgs%verbose) then
        write(*,'(A)') 'tempo_init() --- initialized data for rain-graupel collection lookup table'
      endif 

      ! bins used for optional refl10cm calculation with melting
      if (tempo_cfgs%refl10cm_from_melting_flag) then
        call initialize_bins_for_radar()
        if (tempo_cfgs%verbose) then
          write(*,'(A,L)') 'tempo_init() ---  flag to calcuate reflectivity with contributions from melting snow and graupel = ', &
            tempo_cfgs%refl10cm_from_melting_flag
          write(*,'(A)') 'tempo_init() --- initialized bins for reflectivity calcuation with meting snow and graupel'
        endif 
      endif

      ! bins used for optional hail size calculation
      if (tempo_cfgs%max_hail_diameter_flag) then
        call initialize_bins_for_hail_size()
        if (tempo_cfgs%verbose) then
          write(*,'(A,L)') 'tempo_init() ---  flag to calculate max hail diameter = ', &
            tempo_cfgs%max_hail_diameter_flag
          write(*,'(A)') 'tempo_init() --- initialized bins for hail size calculation'
        endif
      endif

      ! data for machine learning
      if(tempo_cfgs%ml_for_bl_nc_flag .or. tempo_cfgs%ml_for_nc_flag) then
        call init_ml_data()
        if (tempo_cfgs%verbose) write(*,'(A)') 'tempo_init() --- initialized data for cloud number machine learning'
      endif 
    endif
  end subroutine tempo_init

  subroutine tempo_set_table_cfgs(table_cfgs)
    !! set the lookup table names that tempo_init reads (call before tempo_init);
    !! without a call tempo_init uses the defaults in ty_tempo_table_cfgs
    type(ty_tempo_table_cfgs), intent(in) :: table_cfgs

    tempo_table_cfgs = table_cfgs
  end subroutine tempo_set_table_cfgs

!> \section arg_table_tempo_run Argument Table
!! \htmlinclude tempo_run.html
!!
  subroutine tempo_run(tempo_cfgs, dt, itimestep, &
    t, th, pii, p, w, dz, &
    qv, qc, qr, qi, qs, qg, ni, nr, &
    nc, nwfa, nifa, ng, qb, &
    qc_bl, qcfrac_bl, &
    qcfrac, qifrac, &
    thten_bl, qvten_bl, qcten_bl, qiten_bl, &
    thten_lwrad, thten_swrad, &
    land_input, &
    ids, ide, jds, jde, kds, kde, &
    ims, ime, jms, jme, kms, kme, &
    its, ite, jts, jte, kts, kte, tempo_diags)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    real(wp), intent(in) :: dt !! timestep \([s]]\)
    integer, intent(in) :: itimestep !! integer timestep = integration time / dt
    integer, intent(in) :: ids, ide, jds, jde, kds, kde !! domain locations
    integer, intent(in) :: ims, ime, jms, jme, kms, kme !! memory locations
    integer, intent(in) :: its, ite, jts, jte, kts, kte !! tile locations

    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: t !! temperature \([K]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: th !! theta \([K]\)

    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in) :: p !! pressure \([Pa]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in) :: w !! vertical velocity \([m\; s^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in) :: dz !! vertical grid spacing \([m]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: pii !! exner function

    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qv !! 3D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qc !! 3D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qr !! 3D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qi !! 3D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qs !! 3D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qg !! 3D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: ni !! 3D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: nr !! 3D rain water number mixing ratio \([kg^{-1}]\)

    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: nc !! 3D cloud water number mixing ratio \([kg^{-1}]\) (aerosol-aware)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: nwfa !! 3D water-friendly aerosol number mixing ratio \([kg^{-1}]\) (aerosol-aware)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: nifa !! 3D ice-friendly aerosol number mixing ratio \([kg^{-1}]\) (aerosol-aware)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: qb !! 3D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\) (hail-aware)
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: ng !! 3D graupel number mixing ratio \([kg^{-1}]\) (hail-aware)
    integer, dimension(ims:ime, jms:jme), intent(in), optional :: land_input !! land input value to differentiate land from ocean
  
    ! additional optional arguments
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: qcfrac
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: qifrac
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: qc_bl
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: qcfrac_bl
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: thten_bl
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: qvten_bl
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: qcten_bl
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: qiten_bl
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: thten_lwrad
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: thten_swrad
    integer, allocatable :: land1d
  
    real(wp), dimension(kts:kte) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte) :: dz1d !! 1D vertical grid spacing \([m]\)

    real(wp), dimension(:), allocatable :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\) (aerosol-aware)
    real(wp), dimension(:), allocatable :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\) (aerosol-aware)
    real(wp), dimension(:), allocatable :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\) (aerosol-aware)
    real(wp), dimension(:), allocatable :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\) (hail-aware)
    real(wp), dimension(:), allocatable :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\) (hail-aware)

    ! additional optional 1d arrays
    real(wp), dimension(:), allocatable :: qcfrac1d
    real(wp), dimension(:), allocatable :: qifrac1d
    real(wp), dimension(:), allocatable :: qc_bl1d
    real(wp), dimension(:), allocatable :: qcfrac_bl1d
    real(wp), dimension(:), allocatable :: thten_bl1d
    real(wp), dimension(:), allocatable :: qvten_bl1d
    real(wp), dimension(:), allocatable :: qcten_bl1d
    real(wp), dimension(:), allocatable :: qiten_bl1d
    real(wp), dimension(:), allocatable :: thten_lwrad1d
    real(wp), dimension(:), allocatable :: thten_swrad1d

    ! column diagnostics filled by tempo_main; each column starts from the value the
    ! corresponding tempo_diags array was reset to above, so a column without microphysics
    ! (tempo_main returns early) copies back that value
    real(wp), dimension(kts:kte) :: rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, &
      re_cloud1d, re_ice1d, re_snow1d, max_hail_diameter1d, cloud_number_mixing_ratio1d
    real(wp) :: nc_single_moment !! single-moment cloud number (used when nc is absent)

    integer :: i, j, k, nz
    logical :: use_temperature, is_first_step

    type(ty_tempo_column_diags) :: tempo_main_diags
    type(ty_tempo_driver_diags), intent(inout) :: tempo_diags

    nz = kte - kts + 1
    ! allocate 1d arrays if 3d arrays are present
    if (present(nwfa)) allocate(nwfa1d(nz), source=0._wp)
    if (present(nifa)) allocate(nifa1d(nz), source=0._wp)
    if (present(nc)) allocate(nc1d(nz), source=0._wp)
    if (present(ng)) allocate(ng1d(nz), source=0._wp)
    if (present(qb)) allocate(qb1d(nz), source=0._wp)

    ! additional optional 1d arrays
    if (present(qcfrac)) allocate(qcfrac1d(nz), source=0._wp)
    if (present(qifrac)) allocate(qifrac1d(nz), source=0._wp)
    if (present(qc_bl)) allocate(qc_bl1d(nz), source=0._wp)
    if (present(qcfrac_bl)) allocate(qcfrac_bl1d(nz), source=0._wp)
    if (present(thten_bl)) allocate(thten_bl1d(nz), source=0._wp)
    if (present(qvten_bl)) allocate(qvten_bl1d(nz), source=0._wp)
    if (present(qcten_bl)) allocate(qcten_bl1d(nz), source=0._wp)  
    if (present(qiten_bl)) allocate(qiten_bl1d(nz), source=0._wp)
    if (present(thten_lwrad)) allocate(thten_lwrad1d(nz), source=0._wp)
    if (present(thten_swrad)) allocate(thten_swrad1d(nz), source=0._wp) 
    if (present(land_input)) allocate(land1d)

    call tempo_diags_ensure(tempo_cfgs, tempo_diags, its, ite, jts, jte, kts, kte)

    ! temperature or theta and exner
    if (present(t)) then
      use_temperature = .true.
    elseif (present(th) .and. present(pii)) then
      use_temperature = .false.
    ! else
    !   error stop "tempo_run() --- requires either temperature or theta and Exner function"
    endif 

    is_first_step = (itimestep == 1)
#ifdef _OPENACC
    ! tempo_main uses the machine-learning cloud number for boundary-layer clouds; not ported yet
    if (present(qc_bl) .and. present(qcfrac_bl)) then
      error stop 'tempo_run() --- qc_bl/qcfrac_bl (ML cloud number) are not supported in OpenACC builds'
    endif
#endif
    nc_single_moment = tempo_cfgs%get_nc_val(val_land=nt_c_l, val_ocean=nt_c_o)

#ifdef _OPENACC
    ! device path: the same column loop as below, one gang per column (tempo_run_device);
    ! it supports the argument sets CAM-SIMA passes
    if (present(land_input)) then
      error stop 'tempo_run() --- land_input is not supported in OpenACC builds'
    endif
    if (.not. ((present(nc) .eqv. present(nwfa)) .and. (present(nc) .eqv. present(nifa)))) then
      error stop 'tempo_run() --- OpenACC builds need nc, nwfa and nifa all present or all absent'
    endif
    if (.not. (present(ng) .eqv. present(qb))) then
      error stop 'tempo_run() --- OpenACC builds need ng and qb both present or both absent'
    endif
    call tempo_run_device(tempo_cfgs=tempo_cfgs, dt=dt, is_first_step=is_first_step, &
      use_temperature=use_temperature, nc_single_moment=nc_single_moment, &
      t=t, th=th, pii=pii, p=p, w=w, dz=dz, qv=qv, qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, &
      nc=nc, nwfa=nwfa, nifa=nifa, ng=ng, qb=qb, &
      ims=ims, ime=ime, jms=jms, jme=jme, kms=kms, kme=kme, &
      its=its, ite=ite, jts=jts, jte=jte, kts=kts, kte=kte, &
      rain_precip=tempo_diags%rain_precip, ice_liquid_equiv_precip=tempo_diags%ice_liquid_equiv_precip, &
      snow_liquid_equiv_precip=tempo_diags%snow_liquid_equiv_precip, &
      graupel_liquid_equiv_precip=tempo_diags%graupel_liquid_equiv_precip, &
      frozen_fraction=tempo_diags%frozen_fraction, frz_rain_precip=tempo_diags%frz_rain_precip, &
      max_hail_diameter_sfc=tempo_diags%max_hail_diameter_sfc, &
      max_hail_diameter_column=tempo_diags%max_hail_diameter_column, &
      refl10cm=tempo_diags%refl10cm, re_cloud=tempo_diags%re_cloud, re_ice=tempo_diags%re_ice, &
      re_snow=tempo_diags%re_snow, rain_med_vol_diam=tempo_diags%rain_med_vol_diam, &
      graupel_med_vol_diam=tempo_diags%graupel_med_vol_diam, &
      cloud_number_mixing_ratio=tempo_diags%cloud_number_mixing_ratio, nsub=1)
    return
#endif

    ! tempo driver code
    do j = jts, jte
      do i = its, ite
        do k = kts, kte
          if (use_temperature) then
            t1d(k) = t(i,k,j)
          else  
            t1d(k) = th(i,k,j) * pii(i,k,j)
          endif 
          p1d(k) = p(i,k,j)
          w1d(k) = w(i,k,j)
          dz1d(k) = dz(i,k,j)
          qv1d(k) = qv(i,k,j)
          qc1d(k) = qc(i,k,j)
          qi1d(k) = qi(i,k,j)
          qr1d(k) = qr(i,k,j)
          qs1d(k) = qs(i,k,j)
          qg1d(k) = qg(i,k,j)
          ni1d(k) = ni(i,k,j)
          nr1d(k) = nr(i,k,j)

          ! nwfa, nifa, and nc are optional aerosol-aware variables
          if (present(nwfa)) nwfa1d(k) = nwfa(i,k,j)
          if (present(nifa)) nifa1d(k) = nifa(i,k,j)
          if (present(nc)) nc1d(k) = nc(i,k,j)

          ! ng and qb are optional hail-aware variables
          if ((present(ng)) .and. (present(qb))) then
            ng1d(k) = ng(i,k,j)
            qb1d(k) = qb(i,k,j)
          endif 

          ! machine learning for pbl clouds
          if (present(qc_bl) .and. present(qcfrac_bl)) then
            qc_bl1d(k) = qc_bl(i,k,j)
            qcfrac_bl1d(k) = qcfrac_bl(i,k,j)
          endif 
        enddo

        ! land input
        if (present(land_input)) land1d = land_input(i,j)

        rain_med_vol_diam1d = 0._wp
        graupel_med_vol_diam1d = 0._wp
        refl10cm1d = -35._wp
        re_cloud1d = 0._wp
        re_ice1d = 0._wp
        re_snow1d = 0._wp
        max_hail_diameter1d = 0._wp
        cloud_number_mixing_ratio1d = 0._wp

        ! main call to the 1d tempo microphysics
        call tempo_main_host(tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, &
          qv1d=qv1d, qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, &
          ni1d=ni1d, nr1d=nr1d, nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, &
          w1d=w1d, dz1d=dz1d, land1d=land1d, &
          qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, qcfrac_bl1d=qcfrac_bl1d, &
          thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, &
          thten_lwrad1d=thten_lwrad1d, thten_swrad1d=thten_swrad1d, &
          kts=kts, kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
          nc_single_moment=nc_single_moment, &
          rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
          refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
          max_hail_diameter1d=max_hail_diameter1d, &
          cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d)
          
        ! precipitation
        tempo_diags%rain_precip(i,j) = tempo_main_diags%rain_precip
        tempo_diags%ice_liquid_equiv_precip(i,j) = tempo_main_diags%ice_liquid_equiv_precip
        tempo_diags%snow_liquid_equiv_precip(i,j) = tempo_main_diags%snow_liquid_equiv_precip
        tempo_diags%graupel_liquid_equiv_precip(i,j) = tempo_main_diags%graupel_liquid_equiv_precip
        tempo_diags%frozen_fraction(i,j) = tempo_main_diags%frozen_fraction
        tempo_diags%frz_rain_precip(i,j) = tempo_main_diags%frz_rain_precip

        ! 3d diagnostics (tempo_main sets a column diagnostic only when its flag is on; the
        ! effective radii need all three re flags)
        if (allocated(tempo_diags%cloud_number_mixing_ratio) .and. tempo_cfgs%cloud_number_mixing_ratio_flag) then
          tempo_diags%cloud_number_mixing_ratio(i,:,j) = cloud_number_mixing_ratio1d
        endif 
        if (allocated(tempo_diags%rain_med_vol_diam) .and. tempo_cfgs%rain_med_vol_diam_flag) then
          tempo_diags%rain_med_vol_diam(i,:,j) = rain_med_vol_diam1d
        endif 
        if (allocated(tempo_diags%graupel_med_vol_diam) .and. tempo_cfgs%graupel_med_vol_diam_flag) then
          tempo_diags%graupel_med_vol_diam(i,:,j) = graupel_med_vol_diam1d
        endif 
        if (tempo_cfgs%re_cloud_flag .and. tempo_cfgs%re_ice_flag .and. tempo_cfgs%re_snow_flag) then
          if (allocated(tempo_diags%re_cloud)) tempo_diags%re_cloud(i,:,j) = re_cloud1d
          if (allocated(tempo_diags%re_ice)) tempo_diags%re_ice(i,:,j) = re_ice1d
          if (allocated(tempo_diags%re_snow)) tempo_diags%re_snow(i,:,j) = re_snow1d
        endif 
        if (allocated(tempo_diags%refl10cm) .and. tempo_cfgs%refl10cm_flag) then
          tempo_diags%refl10cm(i,:,j) = refl10cm1d
        endif
        if (allocated(tempo_diags%max_hail_diameter_sfc) .and. allocated(tempo_diags%max_hail_diameter_column) &
          .and. tempo_cfgs%max_hail_diameter_flag) then
          tempo_diags%max_hail_diameter_sfc(i,j) = max_hail_diameter1d(kts)
          tempo_diags%max_hail_diameter_column(i,j) = maxval(max_hail_diameter1d)
        endif

        ! return variables to model
        do k = kts, kte
          if (present(nc)) nc(i,k,j) = nc1d(k)
          if (present(nwfa)) nwfa(i,k,j) = nwfa1d(k)
          if (present(nifa)) nifa(i,k,j) = nifa1d(k)
          if ((present(ng)) .and. (present(qb))) then
            ng(i,k,j) = ng1d(k)
            qb(i,k,j) = qb1d(k)
          endif 
          qv(i,k,j) = qv1d(k)
          qc(i,k,j) = qc1d(k)
          qi(i,k,j) = qi1d(k)
          qr(i,k,j) = qr1d(k)
          qs(i,k,j) = qs1d(k)
          qg(i,k,j) = qg1d(k)
          ni(i,k,j) = ni1d(k)
          nr(i,k,j) = nr1d(k)
          
          ! tempo main returns temperature (t1d), so convert to theta if needed
          if (use_temperature) then
            t(i,k,j) = t1d(k)
          else  
            th(i,k,j) = t1d(k) / pii(i,k,j)
          endif 
        enddo
      enddo
    enddo
  end subroutine tempo_run


#ifdef _OPENACC
  subroutine tempo_run_subcycled(tempo_cfgs, dt, itimestep, num_subcycles, &
    t, th, pii, p, w, dz, &
    qv, qc, qr, qi, qs, qg, ni, nr, &
    nc, nwfa, nifa, ng, qb, nwfa2d, &
    ims, ime, jms, jme, kms, kme, &
    its, ite, jts, jte, kts, kte, tempo_diags, &
    rain_precip_sub, ice_liquid_equiv_precip_sub, snow_liquid_equiv_precip_sub, &
    graupel_liquid_equiv_precip_sub)
    !! OpenACC only: num_subcycles calls of tempo_run with time step dt in one kernel launch.
    !! Each column is gathered once, runs every sub-step, and is scattered once; the results are
    !! those of the loop
    !!
    !!   do n = 1, num_subcycles
    !!     if (present(nwfa2d)) nwfa = <nwfa on entry>, then
    !!       call tempo_aerosol_surface_emissions(dt, nwfa, nwfa2d, ...)
    !!     call tempo_run(dt=dt, itimestep=itimestep, ...)
    !!     <x>_precip_sub(:,:,n) = tempo_diags%<x>_precip
    !!   end do
    !!
    !! (as in CAM-SIMA's mp_tempo: with nwfa2d every sub-step restarts nwfa from its input value;
    !! without it nwfa carries over like the other fields). The theta <-> temperature conversion
    !! between sub-steps is repeated, so the answers are the loop's bit for bit. tempo_diags
    !! holds the last sub-step's diagnostics. Same argument restrictions as tempo_run's OpenACC
    !! path (no land_input, qc_bl, qcfrac_bl).
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    real(wp), intent(in) :: dt !! sub-step \([s]\)
    integer, intent(in) :: itimestep, num_subcycles
    integer, intent(in) :: ims, ime, jms, jme, kms, kme
    integer, intent(in) :: its, ite, jts, jte, kts, kte
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: t, th
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: pii
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in) :: p, w, dz
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qv, qc, qr, qi, qs, qg, ni, nr
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: nc, nwfa, nifa, ng, qb
    real(wp), dimension(ims:ime, jms:jme), intent(in), optional :: nwfa2d
    type(ty_tempo_driver_diags), intent(inout) :: tempo_diags
    real(wp), dimension(its:ite, jts:jte, num_subcycles), intent(inout) :: rain_precip_sub, &
      ice_liquid_equiv_precip_sub, snow_liquid_equiv_precip_sub, graupel_liquid_equiv_precip_sub

    logical :: use_temperature

    call tempo_diags_ensure(tempo_cfgs, tempo_diags, its, ite, jts, jte, kts, kte, reset=.false.)
    if (present(t)) then
      use_temperature = .true.
    elseif (present(th) .and. present(pii)) then
      use_temperature = .false.
    else
      error stop 'tempo_run_subcycled() --- requires either temperature or theta and Exner function'
    endif
    if (.not. ((present(nc) .eqv. present(nwfa)) .and. (present(nc) .eqv. present(nifa)))) then
      error stop 'tempo_run_subcycled() --- needs nc, nwfa and nifa all present or all absent'
    endif
    if (.not. (present(ng) .eqv. present(qb))) then
      error stop 'tempo_run_subcycled() --- needs ng and qb both present or both absent'
    endif
    if (present(nwfa2d) .and. .not. present(nwfa)) then
      error stop 'tempo_run_subcycled() --- nwfa2d needs nwfa'
    endif
    if (num_subcycles < 1) then
      error stop 'tempo_run_subcycled() --- num_subcycles must be at least 1'
    endif

    call tempo_run_device(tempo_cfgs=tempo_cfgs, dt=dt, is_first_step=(itimestep == 1), &
      use_temperature=use_temperature, &
      nc_single_moment=tempo_cfgs%get_nc_val(val_land=nt_c_l, val_ocean=nt_c_o), &
      t=t, th=th, pii=pii, p=p, w=w, dz=dz, qv=qv, qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, &
      nc=nc, nwfa=nwfa, nifa=nifa, ng=ng, qb=qb, &
      ims=ims, ime=ime, jms=jms, jme=jme, kms=kms, kme=kme, &
      its=its, ite=ite, jts=jts, jte=jte, kts=kts, kte=kte, &
      rain_precip=tempo_diags%rain_precip, ice_liquid_equiv_precip=tempo_diags%ice_liquid_equiv_precip, &
      snow_liquid_equiv_precip=tempo_diags%snow_liquid_equiv_precip, &
      graupel_liquid_equiv_precip=tempo_diags%graupel_liquid_equiv_precip, &
      frozen_fraction=tempo_diags%frozen_fraction, frz_rain_precip=tempo_diags%frz_rain_precip, &
      max_hail_diameter_sfc=tempo_diags%max_hail_diameter_sfc, &
      max_hail_diameter_column=tempo_diags%max_hail_diameter_column, &
      refl10cm=tempo_diags%refl10cm, re_cloud=tempo_diags%re_cloud, re_ice=tempo_diags%re_ice, &
      re_snow=tempo_diags%re_snow, rain_med_vol_diam=tempo_diags%rain_med_vol_diam, &
      graupel_med_vol_diam=tempo_diags%graupel_med_vol_diam, &
      cloud_number_mixing_ratio=tempo_diags%cloud_number_mixing_ratio, &
      nsub=num_subcycles, nwfa2d=nwfa2d, rain_precip_sub=rain_precip_sub, &
      ice_liquid_equiv_precip_sub=ice_liquid_equiv_precip_sub, &
      snow_liquid_equiv_precip_sub=snow_liquid_equiv_precip_sub, &
      graupel_liquid_equiv_precip_sub=graupel_liquid_equiv_precip_sub)
  end subroutine tempo_run_subcycled
#endif


  subroutine tempo_diags_ensure(tempo_cfgs, tempo_diags, its, ite, jts, jte, kts, kte, reset)
    !! Allocates the tempo_diags arrays the configuration asks for (and, with OpenACC, their
    !! device copies), or resets them on the host if they exist: the start of every tempo_run
    !! and tempo_run_subcycled call.
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    type(ty_tempo_driver_diags), intent(inout) :: tempo_diags
    integer, intent(in) :: its, ite, jts, jte, kts, kte
    !! reset existing arrays on the host (default); .false. where the device kernel writes every
    !! element of the device copies anyway (tempo_run_subcycled), so the host fill is skipped
    logical, intent(in), optional :: reset
    logical :: do_reset

    do_reset = .true.
    if (present(reset)) do_reset = reset

    ! allocate diagnostics
    ! OpenACC: each array is also created on the device when it is allocated and stays there
    ! (no copy per call): tempo_run_device writes every element of every allocated array on
    ! each call, so the device copy never needs the host resets below; callers read the
    ! device copy (present), or "update self" for host use.
    ! 3d diagnostics have configuration flags
    if (tempo_cfgs%cloud_number_mixing_ratio_flag) then
      if (.not. allocated(tempo_diags%cloud_number_mixing_ratio)) then
        allocate(tempo_diags%cloud_number_mixing_ratio(its:ite, kts:kte, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%cloud_number_mixing_ratio)
      elseif (do_reset) then
        tempo_diags%cloud_number_mixing_ratio = 0._wp
      endif
    endif

    if (tempo_cfgs%rain_med_vol_diam_flag) then
      if (.not. allocated(tempo_diags%rain_med_vol_diam)) then
        allocate(tempo_diags%rain_med_vol_diam(its:ite, kts:kte, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%rain_med_vol_diam)
      elseif (do_reset) then
        tempo_diags%rain_med_vol_diam = 0._wp
      endif
    endif

    if (tempo_cfgs%graupel_med_vol_diam_flag) then
      if (.not. allocated(tempo_diags%graupel_med_vol_diam)) then
        allocate(tempo_diags%graupel_med_vol_diam(its:ite, kts:kte, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%graupel_med_vol_diam)
      elseif (do_reset) then
        tempo_diags%graupel_med_vol_diam = 0._wp
      endif
    endif

    if (tempo_cfgs%refl10cm_flag) then
      if (.not. allocated(tempo_diags%refl10cm)) then
        allocate(tempo_diags%refl10cm(its:ite, kts:kte, jts:jte), source=-35._wp)
        !$acc enter data create(tempo_diags%refl10cm)
      elseif (do_reset) then
        tempo_diags%refl10cm = -35._wp
      endif
    endif

    if (tempo_cfgs%re_cloud_flag) then
      if (.not. allocated(tempo_diags%re_cloud)) then
        allocate(tempo_diags%re_cloud(its:ite, kts:kte, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%re_cloud)
      elseif (do_reset) then
        tempo_diags%re_cloud = 0._wp
      endif
    endif

    if (tempo_cfgs%re_ice_flag) then
      if (.not. allocated(tempo_diags%re_ice)) then
        allocate(tempo_diags%re_ice(its:ite, kts:kte, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%re_ice)
      elseif (do_reset) then
        tempo_diags%re_ice = 0._wp
      endif
    endif

    if (tempo_cfgs%re_snow_flag) then
      if (.not. allocated(tempo_diags%re_snow)) then
        allocate(tempo_diags%re_snow(its:ite, kts:kte, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%re_snow)
      elseif (do_reset) then
        tempo_diags%re_snow = 0._wp
      endif
    endif

    ! 2d diagnostics
    if (tempo_cfgs%max_hail_diameter_flag) then
      if (.not. allocated(tempo_diags%max_hail_diameter_sfc)) then
        allocate(tempo_diags%max_hail_diameter_sfc(its:ite, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%max_hail_diameter_sfc)
        allocate(tempo_diags%max_hail_diameter_column(its:ite, jts:jte), source=0._wp)
        !$acc enter data create(tempo_diags%max_hail_diameter_column)
      elseif (do_reset) then
        tempo_diags%max_hail_diameter_sfc = 0._wp
        tempo_diags%max_hail_diameter_column = 0._wp
      endif
    endif

    ! precipitation
    if (.not. allocated(tempo_diags%rain_precip)) then
      allocate(tempo_diags%rain_precip(its:ite, jts:jte), source=0._wp)
      !$acc enter data create(tempo_diags%rain_precip)
      allocate(tempo_diags%ice_liquid_equiv_precip(its:ite, jts:jte), source=0._wp)
      !$acc enter data create(tempo_diags%ice_liquid_equiv_precip)
      allocate(tempo_diags%snow_liquid_equiv_precip(its:ite, jts:jte), source=0._wp)
      !$acc enter data create(tempo_diags%snow_liquid_equiv_precip)
      allocate(tempo_diags%graupel_liquid_equiv_precip(its:ite, jts:jte), source=0._wp)
      !$acc enter data create(tempo_diags%graupel_liquid_equiv_precip)
      allocate(tempo_diags%frozen_fraction(its:ite, jts:jte), source=0._wp)
      !$acc enter data create(tempo_diags%frozen_fraction)
      allocate(tempo_diags%frz_rain_precip(its:ite, jts:jte), source=0._wp)
      !$acc enter data create(tempo_diags%frz_rain_precip)
    elseif (do_reset) then
      tempo_diags%rain_precip = 0._wp
      tempo_diags%ice_liquid_equiv_precip = 0._wp
      tempo_diags%snow_liquid_equiv_precip = 0._wp
      tempo_diags%graupel_liquid_equiv_precip = 0._wp
      tempo_diags%frozen_fraction = 0._wp
      tempo_diags%frz_rain_precip = 0._wp
    endif
  end subroutine tempo_diags_ensure

  subroutine tempo_diags_device_exit(tempo_diags)
    !! OpenACC: removes the device copies of the diagnostics that tempo_run creates when it
    !! allocates them; call it before tempo_diags is deallocated or goes out of scope (a freed
    !! host array left mapped could be found again at a reused address). No-op without OpenACC.
    type(ty_tempo_driver_diags), intent(inout) :: tempo_diags

    if (allocated(tempo_diags%rain_precip)) then
      !$acc exit data delete(tempo_diags%rain_precip, tempo_diags%ice_liquid_equiv_precip, &
      !$acc   tempo_diags%snow_liquid_equiv_precip, tempo_diags%graupel_liquid_equiv_precip, &
      !$acc   tempo_diags%frozen_fraction, tempo_diags%frz_rain_precip)
    endif
    if (allocated(tempo_diags%max_hail_diameter_sfc)) then
      !$acc exit data delete(tempo_diags%max_hail_diameter_sfc, tempo_diags%max_hail_diameter_column)
    endif
    if (allocated(tempo_diags%refl10cm)) then
      !$acc exit data delete(tempo_diags%refl10cm)
    endif
    if (allocated(tempo_diags%re_cloud)) then
      !$acc exit data delete(tempo_diags%re_cloud)
    endif
    if (allocated(tempo_diags%re_ice)) then
      !$acc exit data delete(tempo_diags%re_ice)
    endif
    if (allocated(tempo_diags%re_snow)) then
      !$acc exit data delete(tempo_diags%re_snow)
    endif
    if (allocated(tempo_diags%rain_med_vol_diam)) then
      !$acc exit data delete(tempo_diags%rain_med_vol_diam)
    endif
    if (allocated(tempo_diags%graupel_med_vol_diam)) then
      !$acc exit data delete(tempo_diags%graupel_med_vol_diam)
    endif
    if (allocated(tempo_diags%cloud_number_mixing_ratio)) then
      !$acc exit data delete(tempo_diags%cloud_number_mixing_ratio)
    endif
  end subroutine tempo_diags_device_exit


#ifdef _OPENACC

  subroutine tempo_run_device(tempo_cfgs, dt, is_first_step, use_temperature, nc_single_moment, &
    t, th, pii, p, w, dz, qv, qc, qr, qi, qs, qg, ni, nr, nc, nwfa, nifa, ng, qb, &
    ims, ime, jms, jme, kms, kme, its, ite, jts, jte, kts, kte, &
    rain_precip, ice_liquid_equiv_precip, snow_liquid_equiv_precip, graupel_liquid_equiv_precip, &
    frozen_fraction, frz_rain_precip, max_hail_diameter_sfc, max_hail_diameter_column, &
    refl10cm, re_cloud, re_ice, re_snow, rain_med_vol_diam, graupel_med_vol_diam, &
    cloud_number_mixing_ratio, nsub, nwfa2d, rain_precip_sub, ice_liquid_equiv_precip_sub, &
    snow_liquid_equiv_precip_sub, graupel_liquid_equiv_precip_sub)
    !! tempo_run's column loop on the device: one gang per column, tempo_main_column (routine vector)
    !! spreads its vertical loops over the gang's vector lanes. Gather, diagnostics and scatter
    !! repeat the host loop in tempo_run statement for statement. Arguments already present on
    !! the device (the caller's data region) are not copied; others are copied in and out here.
    !! Supports: nc, nwfa, nifa all present or all absent; ng and qb both present or absent; no
    !! land_input, no qc_bl/qcfrac_bl (tempo_run checks); the other optional tempo_run arguments
    !! (qcfrac, qifrac, *ten_bl, thten_*rad) are not used by tempo_main and are not passed.
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    real(wp), intent(in) :: dt, nc_single_moment
    logical, intent(in) :: is_first_step, use_temperature
    integer, intent(in) :: ims, ime, jms, jme, kms, kme, its, ite, jts, jte, kts, kte
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: t, th
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in), optional :: pii
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(in) :: p, w, dz
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: qv, qc, qr, qi, qs, qg, ni, nr
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout), optional :: nc, nwfa, nifa, ng, qb
    real(wp), dimension(its:ite, jts:jte), intent(inout) :: rain_precip, ice_liquid_equiv_precip, &
      snow_liquid_equiv_precip, graupel_liquid_equiv_precip, frozen_fraction, frz_rain_precip
    real(wp), dimension(its:ite, jts:jte), intent(inout), optional :: max_hail_diameter_sfc, &
      max_hail_diameter_column
    real(wp), dimension(its:ite, kts:kte, jts:jte), intent(inout), optional :: refl10cm, re_cloud, &
      re_ice, re_snow, rain_med_vol_diam, graupel_med_vol_diam, cloud_number_mixing_ratio
    ! sub-stepping (tempo_run_subcycled): nsub sub-steps of dt per column in this launch; with
    ! nwfa2d each sub-step restarts nwfa from its input value plus the surface emission; the
    ! *_sub arrays receive each sub-step's precipitation (tempo_run: nsub = 1, all absent)
    integer, intent(in) :: nsub
    real(wp), dimension(ims:ime, jms:jme), intent(in), optional :: nwfa2d
    real(wp), dimension(its:ite, jts:jte, nsub), intent(inout), optional :: rain_precip_sub, &
      ice_liquid_equiv_precip_sub, snow_liquid_equiv_precip_sub, graupel_liquid_equiv_precip_sub

    ! tempo_main_column's work arrays and the pack/unpack columns live in the module's
    ! device workspace (ws_*, column c = one slice); gang-private arrays were allocated and
    ! freed by the OpenACC runtime at every launch (~64k allocations/day per rank with
    ! NVCOMPILER_ACC_CUDA_MEMALLOCASYNC=1, perf39)
    logical :: aero, hail, do_cnmr, do_rmvd, do_gmvd, do_re, do_refl, do_hail
    logical :: do_rec, do_rei, do_res
    integer :: i, j, k
    logical :: emit, save_sub
    integer :: c, nci, n
    real(wp) :: th_k, nwfa_k

    aero = present(nc)
    hail = present(ng)
    ! the same conditions as the host loop (tempo_diags arrays are allocated iff their flag is on)
    do_cnmr = present(cloud_number_mixing_ratio) .and. tempo_cfgs%cloud_number_mixing_ratio_flag
    do_rmvd = present(rain_med_vol_diam) .and. tempo_cfgs%rain_med_vol_diam_flag
    do_gmvd = present(graupel_med_vol_diam) .and. tempo_cfgs%graupel_med_vol_diam_flag
    do_re = tempo_cfgs%re_cloud_flag .and. tempo_cfgs%re_ice_flag .and. tempo_cfgs%re_snow_flag .and. &
      present(re_cloud) .and. present(re_ice) .and. present(re_snow)
    ! each effective radius array is written whenever it exists (its flag): the column value is
    ! 0 unless do_re (tempo_main computes all three or none), the host loop's reset value, so
    ! the device-resident array is fully defined on every call
    do_rec = present(re_cloud) .and. tempo_cfgs%re_cloud_flag
    do_rei = present(re_ice) .and. tempo_cfgs%re_ice_flag
    do_res = present(re_snow) .and. tempo_cfgs%re_snow_flag
    do_refl = present(refl10cm) .and. tempo_cfgs%refl10cm_flag
    do_hail = present(max_hail_diameter_sfc) .and. present(max_hail_diameter_column) .and. &
      tempo_cfgs%max_hail_diameter_flag
    emit = present(nwfa2d)
    save_sub = present(rain_precip_sub)

    nci = ite - its + 1
    call tempo_ws_ensure(kts, kte, nci*(jte - jts + 1))

    ! data: present data is only reference-counted
    !$acc enter data copyin(tempo_cfgs, p, w, dz, qv, qc, qr, qi, qs, qg, ni, nr)
    if (use_temperature) then
      !$acc enter data copyin(t)
    else
      !$acc enter data copyin(th, pii)
    endif
    if (aero) then
      !$acc enter data copyin(nc, nwfa, nifa)
    endif
    if (hail) then
      !$acc enter data copyin(ng, qb)
    endif
    if (emit) then
      !$acc enter data copyin(nwfa2d)
    endif
    if (save_sub) then
      !$acc enter data create(rain_precip_sub, ice_liquid_equiv_precip_sub, &
      !$acc   snow_liquid_equiv_precip_sub, graupel_liquid_equiv_precip_sub)
    endif
    ! the diagnostics (precipitation, hail, refl10cm, effective radii, median volume diameters,
    ! cloud number) are tempo_diags arrays, created on the device by tempo_run when allocated:
    ! present, written in full by the kernel, not copied

    ! one kernel per stage of tempo_main_column, with the sub-step loop on the host: setup
    ! (ends at the early return), rain processes, ice processes, riming/melting, apply
    ! tendencies, saturation adjustment, sedimentation (rain; graupel; snow, ice and cloud),
    ! finalize. The single kernel (all stages and sub-steps) spent 69% of its samples
    ! waiting for instruction fetch on wet columns (c36n): warps at different points of a
    ! very large kernel missed in the instruction cache; coarser splits left the microphysics
    ! (944 KiB of code) and sedimentation kernels with the same stalls. A stage kernel runs a
    ! fraction of that code, all its warps the same stage. State between stages: the column
    ! workspace, ws_cdiags (the precipitation diagnostics) and ws_has_micro; the stages after
    ! setup run only where setup did not take tempo_main_column's early return.
    ! vector_length(32): as the single kernel.
    call tempo_cdiags_ensure(nci*(jte - jts + 1))

    ! gather
    !$acc parallel loop gang collapse(2) default(present) private(c)
    do j = jts, jte
      do i = its, ite
        c = (j - jts)*nci + (i - its) + 1  ! this column's workspace slice
        !$acc loop vector private(nwfa_k)
        do k = kts, kte
          if (use_temperature) then
            ws_t1d(k, c) = t(i,k,j)
          else
            ws_t1d(k, c) = th(i,k,j) * pii(i,k,j)
          endif
          ws_p1d(k, c) = p(i,k,j)
          ws_w1d(k, c) = w(i,k,j)
          ws_dz1d(k, c) = dz(i,k,j)
          ws_qv1d(k, c) = qv(i,k,j)
          ws_qc1d(k, c) = qc(i,k,j)
          ws_qi1d(k, c) = qi(i,k,j)
          ws_qr1d(k, c) = qr(i,k,j)
          ws_qs1d(k, c) = qs(i,k,j)
          ws_qg1d(k, c) = qg(i,k,j)
          ws_ni1d(k, c) = ni(i,k,j)
          ws_nr1d(k, c) = nr(i,k,j)
          if (aero) then
            nwfa_k = nwfa(i,k,j)
            if (emit .and. k == kts) nwfa_k = nwfa_k + nwfa2d(i,j) * dt
            ws_nwfa1d(k, c) = nwfa_k
            ws_nifa1d(k, c) = nifa(i,k,j)
            ws_nc1d(k, c) = nc(i,k,j)
          endif
          if (hail) then
            ws_ng1d(k, c) = ng(i,k,j)
            ws_qb1d(k, c) = qb(i,k,j)
          endif
          ws_rain_med_vol_diam1d(k, c) = 0._wp
          ws_graupel_med_vol_diam1d(k, c) = 0._wp
          ws_refl10cm1d(k, c) = -35._wp
          ws_re_cloud1d(k, c) = 0._wp
          ws_re_ice1d(k, c) = 0._wp
          ws_re_snow1d(k, c) = 0._wp
          ws_max_hail_diameter1d(k, c) = 0._wp
          ws_cloud_number_mixing_ratio1d(k, c) = 0._wp
        enddo
      enddo
    enddo

    do n = 1, nsub
      if (n > 1) then
        !$acc parallel loop gang collapse(2) default(present) private(c)
        do j = jts, jte
          do i = its, ite
            c = (j - jts)*nci + (i - its) + 1  ! this column's workspace slice
            ! the host loop between two sub-steps: scatter (theta = t/pii) and gather
            ! (t = theta*pii) again, the nwfa restart and emission, and the diagnostics reset
            !$acc loop vector private(th_k, nwfa_k)
            do k = kts, kte
              if (.not. use_temperature) then
                th_k = ws_t1d(k, c) / pii(i,k,j)
                ws_t1d(k, c) = th_k * pii(i,k,j)
              endif
              if (emit) then
                nwfa_k = nwfa(i,k,j)
                if (k == kts) nwfa_k = nwfa_k + nwfa2d(i,j) * dt
                ws_nwfa1d(k, c) = nwfa_k
              endif
              ws_rain_med_vol_diam1d(k, c) = 0._wp
              ws_graupel_med_vol_diam1d(k, c) = 0._wp
              ws_refl10cm1d(k, c) = -35._wp
              ws_re_cloud1d(k, c) = 0._wp
              ws_re_ice1d(k, c) = 0._wp
              ws_re_snow1d(k, c) = 0._wp
              ws_max_hail_diameter1d(k, c) = 0._wp
              ws_cloud_number_mixing_ratio1d(k, c) = 0._wp
            enddo
          enddo
        enddo
      endif

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (aero .and. hail) then
            call tempo_column_aero_hail_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
              nc_single_moment, ws_cdiags(c), ws_has_micro(c))
          elseif (aero) then
            call tempo_column_aero_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
              nc_single_moment, ws_cdiags(c), ws_has_micro(c))
          elseif (hail) then
            call tempo_column_hail_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
              nc_single_moment, ws_cdiags(c), ws_has_micro(c))
          else
            call tempo_column_plain_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
              nc_single_moment, ws_cdiags(c), ws_has_micro(c))
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
        enddo
      enddo

      !$acc parallel loop gang collapse(2) vector_length(32) default(present) private(c)
      do j = jts, jte
        do i = its, ite
          c = (j - jts)*nci + (i - its) + 1
          if (ws_has_micro(c)) then
            if (aero .and. hail) then
              call tempo_column_aero_hail_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (aero) then
              call tempo_column_aero_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            elseif (hail) then
              call tempo_column_hail_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            else
              call tempo_column_plain_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
                nc_single_moment, ws_cdiags(c), ws_has_micro(c))
            endif
          endif
          if (save_sub) then
            rain_precip_sub(i,j,n) = ws_cdiags(c)%rain_precip
            ice_liquid_equiv_precip_sub(i,j,n) = ws_cdiags(c)%ice_liquid_equiv_precip
            snow_liquid_equiv_precip_sub(i,j,n) = ws_cdiags(c)%snow_liquid_equiv_precip
            graupel_liquid_equiv_precip_sub(i,j,n) = ws_cdiags(c)%graupel_liquid_equiv_precip
          endif
        enddo
      enddo
    enddo  ! n

    ! precipitation, 3d diagnostics and return variables to the model
    !$acc parallel loop gang collapse(2) default(present) private(c)
    do j = jts, jte
      do i = its, ite
        c = (j - jts)*nci + (i - its) + 1  ! this column's workspace slice
        ! precipitation (the last sub-step's)
        rain_precip(i,j) = ws_cdiags(c)%rain_precip
        ice_liquid_equiv_precip(i,j) = ws_cdiags(c)%ice_liquid_equiv_precip
        snow_liquid_equiv_precip(i,j) = ws_cdiags(c)%snow_liquid_equiv_precip
        graupel_liquid_equiv_precip(i,j) = ws_cdiags(c)%graupel_liquid_equiv_precip
        frozen_fraction(i,j) = ws_cdiags(c)%frozen_fraction
        frz_rain_precip(i,j) = ws_cdiags(c)%frz_rain_precip
        if (do_hail) then
          max_hail_diameter_sfc(i,j) = ws_max_hail_diameter1d(kts, c)
          max_hail_diameter_column(i,j) = maxval(ws_max_hail_diameter1d(:,c))
        endif

        ! 3d diagnostics and return variables to model
        !$acc loop vector
        do k = kts, kte
          if (do_cnmr) cloud_number_mixing_ratio(i,k,j) = ws_cloud_number_mixing_ratio1d(k, c)
          if (do_rmvd) rain_med_vol_diam(i,k,j) = ws_rain_med_vol_diam1d(k, c)
          if (do_gmvd) graupel_med_vol_diam(i,k,j) = ws_graupel_med_vol_diam1d(k, c)
          if (do_rec) re_cloud(i,k,j) = ws_re_cloud1d(k, c)
          if (do_rei) re_ice(i,k,j) = ws_re_ice1d(k, c)
          if (do_res) re_snow(i,k,j) = ws_re_snow1d(k, c)
          if (do_refl) refl10cm(i,k,j) = ws_refl10cm1d(k, c)
          if (aero) then
            nc(i,k,j) = ws_nc1d(k, c)
            nwfa(i,k,j) = ws_nwfa1d(k, c)
            nifa(i,k,j) = ws_nifa1d(k, c)
          endif
          if (hail) then
            ng(i,k,j) = ws_ng1d(k, c)
            qb(i,k,j) = ws_qb1d(k, c)
          endif
          qv(i,k,j) = ws_qv1d(k, c)
          qc(i,k,j) = ws_qc1d(k, c)
          qi(i,k,j) = ws_qi1d(k, c)
          qr(i,k,j) = ws_qr1d(k, c)
          qs(i,k,j) = ws_qs1d(k, c)
          qg(i,k,j) = ws_qg1d(k, c)
          ni(i,k,j) = ws_ni1d(k, c)
          nr(i,k,j) = ws_nr1d(k, c)
          ! tempo main returns temperature (t1d), so convert to theta if needed
          if (use_temperature) then
            t(i,k,j) = ws_t1d(k, c)
          else
            th(i,k,j) = ws_t1d(k, c) / pii(i,k,j)
          endif
        enddo
      enddo
    enddo

    if (save_sub) then
      !$acc exit data copyout(rain_precip_sub, ice_liquid_equiv_precip_sub, &
      !$acc   snow_liquid_equiv_precip_sub, graupel_liquid_equiv_precip_sub)
    endif
    if (emit) then
      !$acc exit data delete(nwfa2d)
    endif
    if (hail) then
      !$acc exit data copyout(ng, qb)
    endif
    if (aero) then
      !$acc exit data copyout(nc, nwfa, nifa)
    endif
    if (use_temperature) then
      !$acc exit data copyout(t)
    else
      !$acc exit data copyout(th) delete(pii)
    endif
    !$acc exit data copyout(qv, qc, qr, qi, qs, qg, ni, nr) delete(tempo_cfgs, p, w, dz)
  end subroutine tempo_run_device

  subroutine tempo_cdiags_ensure(ncol)
    !! Makes sure ws_cdiags and ws_has_micro cover ncol columns (reallocated, with their device
    !! copies, only when they do not)
    integer, intent(in) :: ncol
    if (allocated(ws_cdiags)) then
      if (size(ws_cdiags) >= ncol) return
      deallocate(ws_cdiags, ws_has_micro)
    endif
    allocate(ws_cdiags(ncol), ws_has_micro(ncol))
  end subroutine tempo_cdiags_ensure

  subroutine tempo_column_aero_hail_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_setup for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out) :: w_has_micro

    call tempo_main_setup(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_setup

  subroutine tempo_column_aero_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_setup for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out) :: w_has_micro

    call tempo_main_setup(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_setup

  subroutine tempo_column_hail_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_setup for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out) :: w_has_micro

    call tempo_main_setup(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_setup

  subroutine tempo_column_plain_setup(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_setup for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out) :: w_has_micro

    call tempo_main_setup(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_setup

  subroutine tempo_column_aero_hail_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_rain_processes for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_rain_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_rain_processes

  subroutine tempo_column_aero_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_rain_processes for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_rain_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_rain_processes

  subroutine tempo_column_hail_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_rain_processes for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_rain_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_rain_processes

  subroutine tempo_column_plain_rain_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_rain_processes for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_rain_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_rain_processes

  subroutine tempo_column_aero_hail_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_ice_processes for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_ice_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_ice_processes

  subroutine tempo_column_aero_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_ice_processes for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_ice_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_ice_processes

  subroutine tempo_column_hail_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_ice_processes for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_ice_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_ice_processes

  subroutine tempo_column_plain_ice_processes(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_ice_processes for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_ice_processes(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_ice_processes

  subroutine tempo_column_aero_hail_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_riming_melting for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_riming_melting(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_riming_melting

  subroutine tempo_column_aero_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_riming_melting for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_riming_melting(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_riming_melting

  subroutine tempo_column_hail_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_riming_melting for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_riming_melting(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_riming_melting

  subroutine tempo_column_plain_riming_melting(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_riming_melting for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_riming_melting(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_riming_melting

  subroutine tempo_column_aero_hail_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_apply_tendencies for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_apply_tendencies(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_apply_tendencies

  subroutine tempo_column_aero_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_apply_tendencies for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_apply_tendencies(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_apply_tendencies

  subroutine tempo_column_hail_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_apply_tendencies for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_apply_tendencies(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_apply_tendencies

  subroutine tempo_column_plain_apply_tendencies(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_apply_tendencies for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_apply_tendencies(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_apply_tendencies

  subroutine tempo_column_aero_hail_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_saturation_adjustment for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_saturation_adjustment(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_saturation_adjustment

  subroutine tempo_column_aero_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_saturation_adjustment for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_saturation_adjustment(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_saturation_adjustment

  subroutine tempo_column_hail_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_saturation_adjustment for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_saturation_adjustment(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_saturation_adjustment

  subroutine tempo_column_plain_saturation_adjustment(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_saturation_adjustment for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_saturation_adjustment(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_saturation_adjustment

  subroutine tempo_column_aero_hail_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_rain for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_rain(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_sedimentation_rain

  subroutine tempo_column_aero_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_rain for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_rain(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_sedimentation_rain

  subroutine tempo_column_hail_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_rain for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_rain(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_sedimentation_rain

  subroutine tempo_column_plain_sedimentation_rain(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_rain for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_rain(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_sedimentation_rain

  subroutine tempo_column_aero_hail_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_graupel for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_graupel(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_sedimentation_graupel

  subroutine tempo_column_aero_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_graupel for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_graupel(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_sedimentation_graupel

  subroutine tempo_column_hail_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_graupel for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_graupel(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_sedimentation_graupel

  subroutine tempo_column_plain_sedimentation_graupel(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_graupel for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_graupel(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_sedimentation_graupel

  subroutine tempo_column_aero_hail_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_snow_ice_cloud for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_snow_ice_cloud(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_sedimentation_snow_ice_cloud

  subroutine tempo_column_aero_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_snow_ice_cloud for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_snow_ice_cloud(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_sedimentation_snow_ice_cloud

  subroutine tempo_column_hail_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_snow_ice_cloud for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_snow_ice_cloud(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_sedimentation_snow_ice_cloud

  subroutine tempo_column_plain_sedimentation_snow_ice_cloud(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_sedimentation_snow_ice_cloud for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_sedimentation_snow_ice_cloud(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_sedimentation_snow_ice_cloud

  subroutine tempo_column_aero_hail_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_finalize for column c of the device workspace,
    !! optional arrays: nc, nwfa, nifa, ng and qb present. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_finalize(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      nc1d=ws_nc1d(:,c), ng1d=ws_ng1d(:,c), nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), &
      t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, &
      kte=kte, dt=dt, ii=i, jj=j, tempo_main_diags=tempo_main_diags, &
      nc_single_moment=nc_single_moment, rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_hail_finalize

  subroutine tempo_column_aero_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_finalize for column c of the device workspace,
    !! optional arrays: nc, nwfa and nifa present (no hail). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_finalize(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), nc1d=ws_nc1d(:,c), &
      nwfa1d=ws_nwfa1d(:,c), nifa1d=ws_nifa1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), &
      w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_aero_finalize

  subroutine tempo_column_hail_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_finalize for column c of the device workspace,
    !! optional arrays: ng and qb present (no aerosols). A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_finalize(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), qb1d=ws_qb1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), &
      ng1d=ws_ng1d(:,c), t1d=ws_t1d(:,c), p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), &
      dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, jj=j, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_hail_finalize

  subroutine tempo_column_plain_finalize(c, i, j, kts, kte, dt, tempo_cfgs, is_first_step, &
    nc_single_moment, tempo_main_diags, w_has_micro)
    !$acc routine vector
    !! tempo_run_device's call of tempo_main_finalize for column c of the device workspace,
    !! optional arrays: none of nc, nwfa, nifa, ng, qb. A routine of its own so the kernel
    !! passes a few scalars: the kernel frame held one argument block per call site (4) and
    !! the sub-step loop's spills (stack 9.5 KB/thread, perf58)
    integer, intent(in) :: c, i, j, kts, kte
    real(wp), intent(in) :: dt, nc_single_moment
    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    logical, intent(in) :: is_first_step
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: w_has_micro

    call tempo_main_finalize(c, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=ws_qv1d(:,c), &
      qc1d=ws_qc1d(:,c), qi1d=ws_qi1d(:,c), qr1d=ws_qr1d(:,c), qs1d=ws_qs1d(:,c), &
      qg1d=ws_qg1d(:,c), ni1d=ws_ni1d(:,c), nr1d=ws_nr1d(:,c), t1d=ws_t1d(:,c), &
      p1d=ws_p1d(:,c), w1d=ws_w1d(:,c), dz1d=ws_dz1d(:,c), kts=kts, kte=kte, dt=dt, ii=i, &
      jj=j, tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=ws_rain_med_vol_diam1d(:,c), &
      graupel_med_vol_diam1d=ws_graupel_med_vol_diam1d(:,c), refl10cm1d=ws_refl10cm1d(:,c), &
      re_cloud1d=ws_re_cloud1d(:,c), re_ice1d=ws_re_ice1d(:,c), re_snow1d=ws_re_snow1d(:,c), &
      max_hail_diameter1d=ws_max_hail_diameter1d(:,c), &
      cloud_number_mixing_ratio1d=ws_cloud_number_mixing_ratio1d(:,c), &
      has_micro=w_has_micro)
  end subroutine tempo_column_plain_finalize
#endif


  subroutine tempo_aerosol_surface_emissions(dt, nwfa, nwfa2d, ims, ime, jms, jme, kms, kme, kts)
    !! adds aerosol surface emissions to the 3D field
    real(wp), intent(in) :: dt
    integer, intent(in) :: ims, ime, jms, jme, kms, kme, kts
    real(wp), dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: nwfa 
    real(wp), dimension(ims:ime, jms:jme), intent(in) :: nwfa2d
    integer :: i, j

    !$acc parallel loop collapse(2) copy(nwfa) copyin(nwfa2d)
    do j = jms, jme
      do i = ims, ime
        nwfa(i,kts,j) = nwfa(i,kts,j) + nwfa2d(i,j) * dt
      enddo
    enddo
  end subroutine tempo_aerosol_surface_emissions


  subroutine read_table_freezewater(filename, table_size, tempo_cfgs)
    !! read lookup table for frozen cloud and rain water
    use module_mp_tempo_params, only : tpi_qrfz, tni_qrfz, &
      tpg_qrfz, tnr_qrfz, tpi_qcfz, tni_qcfz

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    character(len=*), intent(in) :: filename
    integer, intent(in) :: table_size
    
    integer :: mp_unit, istat

    mp_unit = 11
    if (tempo_cfgs%check_tables) call check_before_table_read(filename, table_size)
    open(unit=mp_unit, file=filename, form='unformatted', status='old', access='stream', &
      action='read', iostat=istat &
#ifndef TEMPO_IGNORE_CONVERT_ARG
      , convert='big_endian' &
#endif
    )
    read(mp_unit) tpi_qrfz
    read(mp_unit) tni_qrfz
    read(mp_unit) tpg_qrfz
    read(mp_unit) tnr_qrfz
    read(mp_unit) tpi_qcfz
    read(mp_unit) tni_qcfz
    close(unit=mp_unit)
    !$acc update device(tpi_qrfz, tni_qrfz, tpg_qrfz, tnr_qrfz, tpi_qcfz, tni_qcfz)
  end subroutine read_table_freezewater


  subroutine read_table_qr_acr_qs(filename, table_size, tempo_cfgs)
    !! read lookup table for rain-snow collection
    use module_mp_tempo_params, only : tcs_racs1, tmr_racs1, &
      tcs_racs2, tmr_racs2, tcr_sacr1, tms_sacr1, tcr_sacr2, &
      tms_sacr2, tnr_racs1, tnr_racs2, tnr_sacr1, tnr_sacr2

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    character(len=*), intent(in) :: filename
    integer, intent(in) :: table_size
    
    integer :: mp_unit, istat

    mp_unit = 11
    if (tempo_cfgs%check_tables) call check_before_table_read(filename, table_size)
    open(unit=mp_unit, file=filename, form='unformatted', status='old', access='stream', &
      action='read', iostat=istat &
#ifndef TEMPO_IGNORE_CONVERT_ARG
      , convert='big_endian' &
#endif
    )
    read(mp_unit) tcs_racs1
    read(mp_unit) tmr_racs1
    read(mp_unit) tcs_racs2
    read(mp_unit) tmr_racs2
    read(mp_unit) tcr_sacr1
    read(mp_unit) tms_sacr1
    read(mp_unit) tcr_sacr2
    read(mp_unit) tms_sacr2
    read(mp_unit) tnr_racs1
    read(mp_unit) tnr_racs2
    read(mp_unit) tnr_sacr1
    read(mp_unit) tnr_sacr2
    close(unit=mp_unit)
    !$acc update device(tcs_racs1, tmr_racs1, tcs_racs2, tmr_racs2, tcr_sacr1, tms_sacr1, &
    !$acc   tcr_sacr2, tms_sacr2, tnr_racs1, tnr_racs2, tnr_sacr1, tnr_sacr2)
  end subroutine read_table_qr_acr_qs


  subroutine read_table_qr_acr_qg(filename, table_size, tempo_cfgs)
    !! read lookup table for rain-graupel collection
    use module_mp_tempo_params, only : tcg_racg, tmr_racg, &
      tcr_gacr, tnr_racg, tnr_gacr

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    character(len=*), intent(in) :: filename
    integer, intent(in) :: table_size
    
    integer :: mp_unit, istat

    mp_unit = 11
    if (tempo_cfgs%check_tables) call check_before_table_read(filename, table_size)
    open(unit=mp_unit, file=filename, form='unformatted', status='old', access='stream', &
      action='read', iostat=istat &
#ifndef TEMPO_IGNORE_CONVERT_ARG
      , convert='big_endian' &
#endif
    )
    read(mp_unit) tcg_racg
    read(mp_unit) tmr_racg
    read(mp_unit) tcr_gacr
    read(mp_unit) tnr_racg
    read(mp_unit) tnr_gacr
    close(unit=mp_unit)
    !$acc update device(tcg_racg, tmr_racg, tcr_gacr, tnr_racg, tnr_gacr)
  end subroutine read_table_qr_acr_qg


  subroutine read_table_ccn(filename, table_size, tempo_cfgs)
    !! read static file containing CCN activation of aerosols;
    !! the data were created from a parcel model by Feingold and Heymsfield (1992)
    !! https://doi.org/10.1175/1520-0469(1992)049<2325:POCGOD>2.0.CO;2
    !! with further changes by Eidhammer and Kreidenweis
    use module_mp_tempo_params, only : tnccn_act

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    character(len=*), intent(in) :: filename
    integer, intent(in) :: table_size
    
    integer :: mp_unit, istat

    if (tempo_cfgs%check_tables) call check_before_table_read(filename=filename, table_size=table_size)

    mp_unit = 11
    open(unit=mp_unit, file=filename, form='unformatted', status='old', &
      action='read', iostat=istat &
#ifndef TEMPO_IGNORE_CONVERT_ARG
      , convert='big_endian' &
#endif
    )
    read(mp_unit) tnccn_act
    close(unit=mp_unit)
    !$acc update device(tnccn_act)
  end subroutine read_table_ccn


  subroutine check_before_table_read(filename, table_size)
    !! checks that lookup tables exist and are the correct size
    !! before attempting to read them

    character(len=*), intent(in) :: filename
    integer, intent(in) :: table_size

    logical :: fileexists
    integer :: filesize
    character(len=100) :: int_to_str1, int_to_str2

    inquire(file=filename, size=filesize, exist=fileexists)
    if (.not. fileexists) then
      write(*,'(3A)') 'tempo_init() --- *** FATAL *** file "', filename, &
        '" was not found in this directory.'
      write(*,'(A)') ''
      write(*,'(A)') 'How to fix issues with tables (datasets stored in files):'
      write(*,'(3A)') '   (1) The table ', trim(tempo_table_cfgs%ccn_table_name), &
        ' is located in the TEMPO/tables/ directory. Copy this file to the directory where the model executable is located.'
      write(*,'(8A)') '   (2) Three tables:', trim(tempo_table_cfgs%qrqs_table_name), ', ', trim(tempo_table_cfgs%qrqg_table_name), ', and ', &
        trim(tempo_table_cfgs%freezewater_table_name), &
        ' can be build by compiling and running the executable "build_tables" in the main TEMPO directory. ', &
        'Then copy the file to the directory where the model executable is located.'
      write(*,'(A)') '   (3) Ask the developers for tables. They are willing to share.' 
      write(*,'(A)') ''
      write(*,'(A)') '--- file "' // filename // '" needed for TEMPO microphysics was not found.'
      error stop 'program aborted'
    endif

    if (filesize /= table_size) then
      write(int_to_str1, '(I0)') filesize
      write(int_to_str2, '(I0)') table_size
      write(*,'(7A)') 'tempo_init() --- *** FATAL *** file "', filename, '" has a size of ', &
        trim(int_to_str1), ' bytes but the array allocated to hold the data expects a file size of ', &
          trim(int_to_str2), ' bytes.'
      write(*,'(A)') ''
      write(*,'(A)') 'How to fix issues with tables (datasets stored in files):'
      write(*,'(3A)') '   (1) The table ', trim(tempo_table_cfgs%ccn_table_name), &
        ' is located in the TEMPO/tables/ directory. Copy this file to the directory where the model executable is located.'
      write(*,'(8A)') '   (2) Three tables: ', trim(tempo_table_cfgs%qrqs_table_name), ', ', trim(tempo_table_cfgs%qrqg_table_name), ', and ', &
        trim(tempo_table_cfgs%freezewater_table_name), &
        ' can be build by compiling and running the executable "build_tables" in the main TEMPO directory. ', &
        'Then copy the file to the directory where the model executable is located.'
      write(*,'(A)') '   (3) Ask the developers for tables. They are willing to share.' 
      write(*,'(A)') ''
      write(*,'(A)') '--- size of file "' // filename // '" needed for TEMPO microphysics is inconsistent with expected size.'
      error stop 'program aborted'
    endif
  end subroutine check_before_table_read


  subroutine init_ml_data()
    !! initialize machine learning data for tempo microphysics
    type(ty_tempo_ml_data), dimension(1) :: tempo_ml_data

    ! cloud water
    tempo_ml_data(1)%input_size = nc_ml_input
    tempo_ml_data(1)%node_size = nc_ml_nodes
    tempo_ml_data(1)%output_size = nc_ml_output

    if (.not.allocated(tempo_ml_data(1)%transform_mean)) allocate(tempo_ml_data(1)%transform_mean(nc_ml_input))
    if (.not.allocated(tempo_ml_data(1)%transform_var)) allocate(tempo_ml_data(1)%transform_var(nc_ml_input))

    tempo_ml_data(1)%transform_mean = nc_ml_trans_mean
    tempo_ml_data(1)%transform_var = nc_ml_trans_var

    if (.not.allocated(tempo_ml_data(1)%weights00)) allocate(tempo_ml_data(1)%weights00(nc_ml_nodes,nc_ml_input))
    if (.not.allocated(tempo_ml_data(1)%weights01)) allocate(tempo_ml_data(1)%weights01(nc_ml_output,nc_ml_nodes))
    if (.not.allocated(tempo_ml_data(1)%bias00)) allocate(tempo_ml_data(1)%bias00(nc_ml_nodes))
    if (.not.allocated(tempo_ml_data(1)%bias01)) allocate(tempo_ml_data(1)%bias01(nc_ml_output))

    tempo_ml_data(1)%weights00 = reshape(nc_ml_w00, (/nc_ml_nodes, nc_ml_input/))
    tempo_ml_data(1)%weights01 = reshape(nc_ml_w01, (/nc_ml_output, nc_ml_nodes/))
    tempo_ml_data(1)%bias00 = nc_ml_b00
    tempo_ml_data(1)%bias01 = nc_ml_b01

    ! save neural network
    call save_or_read_ml_data(ml_data_in=tempo_ml_data)
  end subroutine init_ml_data

end module module_mp_tempo_driver
