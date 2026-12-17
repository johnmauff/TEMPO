module module_mp_tempo_workspace
  !! Column work arrays of tempo_main_column, (levels, column) / (levels, n_tend, column):
  !! allocated (and created on the device) by tempo_ws_ensure on first use, reused by every
  !! later call, reallocated only for other levels or more columns; never freed (like the
  !! lookup tables). The device driver's column c uses slice c. The host column loop
  !! (tempo_main_host) uses column 1, so it is not thread safe: a threaded host would pass
  !! its thread number instead (CAM-SIMA physics is not threaded).
  !! Formerly tempo_main's automatic arrays; a module workspace instead of arguments keeps
  !! ~103 addresses out of the device call frames (GPU stack reservation per rank).
  use module_mp_tempo_params, only : wp, dp
  implicit none
  public

  integer, parameter :: n_tend = 74 !! number of process tendencies (tend's second dimension)

  real(wp), dimension(:,:), allocatable :: ws_t1d, ws_p1d, ws_qv1d, ws_qc1d, ws_qr1d, ws_qi1d, &
    ws_qs1d, ws_qg1d, ws_ni1d, ws_nr1d, ws_w1d, ws_dz1d, ws_nc1d, ws_nwfa1d, ws_nifa1d, ws_ng1d, &
    ws_qb1d, ws_rain_med_vol_diam1d, ws_graupel_med_vol_diam1d, ws_refl10cm1d, ws_re_cloud1d, &
    ws_re_ice1d, ws_re_snow1d, ws_max_hail_diameter1d, ws_cloud_number_mixing_ratio1d, ws_tten, &
    ws_qvten, ws_qcten, ws_qiten, ws_qrten, ws_qsten, ws_qgten, ws_qbten, ws_niten, ws_nrten, &
    ws_ncten, ws_ngten, ws_nwfaten, ws_nifaten, ws_temp, ws_pres, ws_qv, ws_rho, ws_rhof, ws_rhof2, &
    ws_qvs, ws_qvsi, ws_delqvs, ws_satw, ws_sati, ws_ssatw, ws_ssati, ws_diffu, ws_visco, ws_vsc2, &
    ws_tcond, ws_lvap, ws_ocp, ws_lvt2, ws_rc, ws_ri, ws_rr, ws_rs, ws_rg, ws_rb, ws_ni, ws_nr, &
    ws_nc, ws_ng, ws_nwfa, ws_nifa, ws_mvd_r, ws_mvd_c, ws_mvd_g, ws_xrx, ws_xnx, ws_xncx, ws_xngx, &
    ws_xqbx, ws_ncsave, ws_xnwfax, ws_xnifax, ws_vtboost, ws_vtrr, ws_vtnr, ws_vtrs, ws_vtri, &
    ws_vtni, ws_vtrg, ws_vtng, ws_vtrc, ws_vtnc, ws_sed_r, ws_t1_subl, ws_ze_rain, ws_ze_snow, &
    ws_ze_graupel, ws_sl_rr_save, ws_sl_zi, ws_sl_wi, ws_sl_dza, &
    ws_sl_qa, ws_sl_qmi, ws_sl_qpi, ws_sl_za
  logical, dimension(:,:), allocatable :: ws_l_qc, ws_l_qi, ws_l_qr, ws_l_qs, ws_l_qg
  integer, dimension(:,:), allocatable :: ws_idx_bg
  real(dp), dimension(:,:), allocatable :: ws_ilamc, ws_ilami, ws_ilamr, ws_ilamg, ws_smob, &
    ws_smo2, ws_smo1, ws_smo0, ws_smoc, ws_smoe, ws_smof, ws_smog, ws_ns, ws_smoz
  real(dp), dimension(:,:,:), allocatable :: ws_tend
  ! device copies follow allocate/deallocate (declare create): device routines
  ! reach the workspace without arguments
  !$acc declare create(ws_t1d, ws_p1d, ws_qv1d, ws_qc1d, ws_qr1d, ws_qi1d, ws_qs1d, ws_qg1d, &
  !$acc   ws_ni1d, ws_nr1d, ws_w1d, ws_dz1d, ws_nc1d, ws_nwfa1d, ws_nifa1d, ws_ng1d, ws_qb1d, &
  !$acc   ws_rain_med_vol_diam1d, ws_graupel_med_vol_diam1d, ws_refl10cm1d, ws_re_cloud1d, &
  !$acc   ws_re_ice1d, ws_re_snow1d, ws_max_hail_diameter1d, ws_cloud_number_mixing_ratio1d, &
  !$acc   ws_tten, ws_qvten, ws_qcten, ws_qiten, ws_qrten, ws_qsten, ws_qgten, ws_qbten, &
  !$acc   ws_niten, ws_nrten, ws_ncten, ws_ngten, ws_nwfaten, ws_nifaten, ws_temp, ws_pres, &
  !$acc   ws_qv, ws_rho, ws_rhof, ws_rhof2, ws_qvs, ws_qvsi, ws_delqvs, ws_satw, ws_sati, &
  !$acc   ws_ssatw, ws_ssati, ws_diffu, ws_visco, ws_vsc2, ws_tcond, ws_lvap, ws_ocp, ws_lvt2, &
  !$acc   ws_rc, ws_ri, ws_rr, ws_rs, ws_rg, ws_rb, ws_ni, ws_nr, ws_nc, ws_ng, ws_nwfa, ws_nifa, &
  !$acc   ws_mvd_r, ws_mvd_c, ws_mvd_g, ws_xrx, ws_xnx, ws_xncx, ws_xngx, ws_xqbx, ws_ncsave, &
  !$acc   ws_xnwfax, ws_xnifax, ws_vtboost, ws_l_qc, ws_l_qi, ws_l_qr, ws_l_qs, ws_l_qg, &
  !$acc   ws_idx_bg, ws_ilamc, ws_ilami, ws_ilamr, ws_ilamg, ws_smob, ws_smo2, ws_smo1, ws_smo0, &
  !$acc   ws_smoc, ws_smoe, ws_smof, ws_smog, ws_ns, ws_smoz, ws_vtrr, ws_vtnr, ws_vtrs, ws_vtri, &
  !$acc   ws_vtni, ws_vtrg, ws_vtng, ws_vtrc, ws_vtnc, ws_tend, ws_sed_r, ws_t1_subl, ws_ze_rain, &
  !$acc   ws_ze_snow, ws_ze_graupel, ws_sl_rr_save, ws_sl_zi, &
  !$acc   ws_sl_wi, ws_sl_dza, ws_sl_qa, ws_sl_qmi, ws_sl_qpi, ws_sl_za)

  contains

  subroutine tempo_ws_ensure(kts, kte, ncol)
    !! Makes sure the workspace covers levels kts:kte and ncol columns; reallocates (and
    !! recreates the device copies) only when it does not.
    integer, intent(in) :: kts, kte, ncol

    if (allocated(ws_t1d)) then
      if (lbound(ws_t1d, 1) == kts .and. ubound(ws_t1d, 1) == kte .and. &
        size(ws_t1d, 2) >= ncol) return
      deallocate(ws_t1d, ws_p1d, ws_qv1d, ws_qc1d, ws_qr1d, ws_qi1d, ws_qs1d, ws_qg1d, ws_ni1d, &
        ws_nr1d, ws_w1d, ws_dz1d, ws_nc1d, ws_nwfa1d, ws_nifa1d, ws_ng1d, ws_qb1d, &
        ws_rain_med_vol_diam1d, ws_graupel_med_vol_diam1d, ws_refl10cm1d, ws_re_cloud1d, &
        ws_re_ice1d, ws_re_snow1d, ws_max_hail_diameter1d, ws_cloud_number_mixing_ratio1d, ws_tten, &
        ws_qvten, ws_qcten, ws_qiten, ws_qrten, ws_qsten, ws_qgten, ws_qbten, ws_niten, ws_nrten, &
        ws_ncten, ws_ngten, ws_nwfaten, ws_nifaten, ws_temp, ws_pres, ws_qv, ws_rho, ws_rhof, &
        ws_rhof2, ws_qvs, ws_qvsi, ws_delqvs, ws_satw, ws_sati, ws_ssatw, ws_ssati, ws_diffu, &
        ws_visco, ws_vsc2, ws_tcond, ws_lvap, ws_ocp, ws_lvt2, ws_rc, ws_ri, ws_rr, ws_rs, ws_rg, &
        ws_rb, ws_ni, ws_nr, ws_nc, ws_ng, ws_nwfa, ws_nifa, ws_mvd_r, ws_mvd_c, ws_mvd_g, ws_xrx, &
        ws_xnx, ws_xncx, ws_xngx, ws_xqbx, ws_ncsave, ws_xnwfax, ws_xnifax, ws_vtboost, ws_l_qc, &
        ws_l_qi, ws_l_qr, ws_l_qs, ws_l_qg, ws_idx_bg, ws_ilamc, ws_ilami, ws_ilamr, ws_ilamg, &
        ws_smob, ws_smo2, ws_smo1, ws_smo0, ws_smoc, ws_smoe, ws_smof, ws_smog, ws_ns, ws_smoz, &
        ws_vtrr, ws_vtnr, ws_vtrs, ws_vtri, ws_vtni, ws_vtrg, ws_vtng, ws_vtrc, ws_vtnc, ws_tend, &
        ws_sed_r, ws_t1_subl, ws_ze_rain, ws_ze_snow, ws_ze_graupel, &
        ws_sl_rr_save, ws_sl_zi, ws_sl_wi, ws_sl_dza, ws_sl_qa, ws_sl_qmi, &
        ws_sl_qpi, ws_sl_za)
    endif
    allocate(ws_t1d(kts:kte, ncol), ws_p1d(kts:kte, ncol), ws_qv1d(kts:kte, ncol), &
      ws_qc1d(kts:kte, ncol), ws_qr1d(kts:kte, ncol), ws_qi1d(kts:kte, ncol), &
      ws_qs1d(kts:kte, ncol), ws_qg1d(kts:kte, ncol), ws_ni1d(kts:kte, ncol), &
      ws_nr1d(kts:kte, ncol), ws_w1d(kts:kte, ncol), ws_dz1d(kts:kte, ncol), &
      ws_nc1d(kts:kte, ncol), ws_nwfa1d(kts:kte, ncol), ws_nifa1d(kts:kte, ncol), &
      ws_ng1d(kts:kte, ncol), ws_qb1d(kts:kte, ncol), ws_rain_med_vol_diam1d(kts:kte, ncol), &
      ws_graupel_med_vol_diam1d(kts:kte, ncol), ws_refl10cm1d(kts:kte, ncol), &
      ws_re_cloud1d(kts:kte, ncol), ws_re_ice1d(kts:kte, ncol), ws_re_snow1d(kts:kte, ncol), &
      ws_max_hail_diameter1d(kts:kte, ncol), ws_cloud_number_mixing_ratio1d(kts:kte, ncol), &
      ws_tten(kts:kte, ncol), ws_qvten(kts:kte, ncol), ws_qcten(kts:kte, ncol), &
      ws_qiten(kts:kte, ncol), ws_qrten(kts:kte, ncol), ws_qsten(kts:kte, ncol), &
      ws_qgten(kts:kte, ncol), ws_qbten(kts:kte, ncol), ws_niten(kts:kte, ncol), &
      ws_nrten(kts:kte, ncol), ws_ncten(kts:kte, ncol), ws_ngten(kts:kte, ncol), &
      ws_nwfaten(kts:kte, ncol), ws_nifaten(kts:kte, ncol), ws_temp(kts:kte, ncol), &
      ws_pres(kts:kte, ncol), ws_qv(kts:kte, ncol), ws_rho(kts:kte, ncol), ws_rhof(kts:kte, ncol), &
      ws_rhof2(kts:kte, ncol), ws_qvs(kts:kte, ncol), ws_qvsi(kts:kte, ncol), &
      ws_delqvs(kts:kte, ncol), ws_satw(kts:kte, ncol), ws_sati(kts:kte, ncol), &
      ws_ssatw(kts:kte, ncol), ws_ssati(kts:kte, ncol), ws_diffu(kts:kte, ncol), &
      ws_visco(kts:kte, ncol), ws_vsc2(kts:kte, ncol), ws_tcond(kts:kte, ncol), &
      ws_lvap(kts:kte, ncol), ws_ocp(kts:kte, ncol), ws_lvt2(kts:kte, ncol), ws_rc(kts:kte, ncol), &
      ws_ri(kts:kte, ncol), ws_rr(kts:kte, ncol), ws_rs(kts:kte, ncol), ws_rg(kts:kte, ncol), &
      ws_rb(kts:kte, ncol), ws_ni(kts:kte, ncol), ws_nr(kts:kte, ncol), ws_nc(kts:kte, ncol), &
      ws_ng(kts:kte, ncol), ws_nwfa(kts:kte, ncol), ws_nifa(kts:kte, ncol), &
      ws_mvd_r(kts:kte, ncol), ws_mvd_c(kts:kte, ncol), ws_mvd_g(kts:kte, ncol), &
      ws_xrx(kts:kte, ncol), ws_xnx(kts:kte, ncol), ws_xncx(kts:kte, ncol), ws_xngx(kts:kte, ncol), &
      ws_xqbx(kts:kte, ncol), ws_ncsave(kts:kte, ncol), ws_xnwfax(kts:kte, ncol), &
      ws_xnifax(kts:kte, ncol), ws_vtboost(kts:kte, ncol), ws_l_qc(kts:kte, ncol), &
      ws_l_qi(kts:kte, ncol), ws_l_qr(kts:kte, ncol), ws_l_qs(kts:kte, ncol), &
      ws_l_qg(kts:kte, ncol), ws_idx_bg(kts:kte, ncol), ws_ilamc(kts:kte, ncol), &
      ws_ilami(kts:kte, ncol), ws_ilamr(kts:kte, ncol), ws_ilamg(kts:kte, ncol), &
      ws_smob(kts:kte, ncol), ws_smo2(kts:kte, ncol), ws_smo1(kts:kte, ncol), &
      ws_smo0(kts:kte, ncol), ws_smoc(kts:kte, ncol), ws_smoe(kts:kte, ncol), &
      ws_smof(kts:kte, ncol), ws_smog(kts:kte, ncol), ws_ns(kts:kte, ncol), ws_smoz(kts:kte, ncol), &
      ws_vtrr(kts:kte+1, ncol), ws_vtnr(kts:kte+1, ncol), ws_vtrs(kts:kte+1, ncol), &
      ws_vtri(kts:kte+1, ncol), ws_vtni(kts:kte+1, ncol), ws_vtrg(kts:kte+1, ncol), &
      ws_vtng(kts:kte+1, ncol), ws_vtrc(kts:kte+1, ncol), ws_vtnc(kts:kte+1, ncol), &
      ws_tend(1:kte-kts+1, n_tend, ncol), ws_sed_r(kts:kte, ncol), ws_t1_subl(kts:kte, ncol), &
      ws_ze_rain(kts:kte, ncol), ws_ze_snow(kts:kte, ncol), ws_ze_graupel(kts:kte, ncol), &
      ws_sl_rr_save(kts:kte, ncol), &
      ws_sl_zi(kts:kte+1, ncol), ws_sl_wi(kts:kte+1, ncol), ws_sl_dza(kts:kte+1, ncol), &
      ws_sl_qa(kts:kte+1, ncol), ws_sl_qmi(kts:kte+1, ncol), ws_sl_qpi(kts:kte+1, ncol), &
      ws_sl_za(kts:kte+2, ncol))
  end subroutine tempo_ws_ensure

end module module_mp_tempo_workspace

module module_mp_tempo_main
  !! main tempo microphysics code
  use module_mp_tempo_workspace ! n_tend; ws_* and tempo_ws_ensure (tempo_main_column)
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs
  use module_mp_tempo_params, only : wp, sp, dp, &
    min_qv, roverrv, rdry, r1, r2, nt_c_max, t0, nrhg, rho_g, &
    meters3_to_liters, eps, aero_max, nwfa_default, nifa_default, nt_c_l, nt_c_o
  use module_mp_tempo_utils, only : get_nuc, get_constant_cloud_number, snow_moments, calc_rslf, calc_rsif
  use module_mp_tempo_diags, only : reflectivity_10cm_col, effective_radius, max_hail_diam, &
    freezing_rain
  use module_mp_tempo_aerosols, only : init_ice_friendly_aerosols, init_water_friendly_aerosols, &
    aerosol_collection_efficiency
  use module_mp_tempo_ml, only : tempo_ml_predict_cloud_number
  implicit none
  private

  public :: tempo_main, ty_tempo_main_diags ! v3.1.2 interface, kept for external callers
  ! internal: the column code with work arrays passed in (device driver, host wrappers)
  public :: tempo_main_host, tempo_main_column, ty_tempo_column_diags, n_tend
  public :: tempo_main_setup, tempo_main_rain_processes, tempo_main_ice_processes, &
    tempo_main_riming_melting, tempo_main_apply_tendencies, tempo_main_saturation_adjustment, &
    tempo_main_sedimentation_rain, tempo_main_sedimentation_graupel, &
    tempo_main_sedimentation_snow_ice_cloud, tempo_main_finalize

  !! needed for effective radius calculations when using FV3 since advection
  !! happens between the effective radius calcuation and call to radiation
  public :: cloud_check_and_update, ice_check_and_update, snow_check_and_update

  
#ifdef unit_testing
  public :: get_cloud_table_index, get_snow_table_index, &
    get_temperature_table_index, get_rain_table_index, &
    get_graupel_table_index, get_ice_table_index
#endif
 
  ! precipitation and frozen fraction of one column (scalars, so a gang-private copy on the device)
  type :: ty_tempo_column_diags
    real(wp) :: rain_precip
    real(wp) :: cloud_precip
    real(wp) :: ice_liquid_equiv_precip
    real(wp) :: snow_liquid_equiv_precip
    real(wp) :: graupel_liquid_equiv_precip
    real(wp) :: frozen_fraction
    real(wp) :: frz_rain_precip
    ! the column diagnostics (rain_med_vol_diam, ..., cloud_number_mixing_ratio) are optional
    ! tempo_main arguments filled by the caller's column arrays, not allocatable components
  end type

  ! v3.1.2 interface, kept for external callers of tempo_main (the column diagnostics are
  ! allocated by tempo_main when their flag is on and the column did microphysics)
  type :: ty_tempo_main_diags
    real(wp) :: rain_precip
    real(wp) :: cloud_precip
    real(wp) :: ice_liquid_equiv_precip
    real(wp) :: snow_liquid_equiv_precip
    real(wp) :: graupel_liquid_equiv_precip
    real(wp) :: frozen_fraction
    real(wp) :: frz_rain_precip
    real(wp), dimension(:), allocatable :: rain_med_vol_diam
    real(wp), dimension(:), allocatable :: graupel_med_vol_diam
    real(wp), dimension(:), allocatable :: refl10cm
    real(wp), dimension(:), allocatable :: re_cloud
    real(wp), dimension(:), allocatable :: re_ice
    real(wp), dimension(:), allocatable :: re_snow
    real(wp), dimension(:), allocatable :: max_hail_diameter
    real(wp), dimension(:), allocatable :: cloud_number_mixing_ratio
  end type

  ! tendency workspace: tend(k, i_<process>) replaces the ty_tend pointer components into
  ! tend_work(:, n) (same column numbers), so device code sees a plain array
  integer, parameter :: i_prr_wau = 1
  integer, parameter :: i_pnr_wau = 2
  integer, parameter :: i_pnc_wau = 3
  integer, parameter :: i_prr_rcw = 4
  integer, parameter :: i_pnc_rcw = 5
  integer, parameter :: i_pnr_rcr = 6
  integer, parameter :: i_prs_scw = 7
  integer, parameter :: i_pnc_scw = 8
  integer, parameter :: i_png_scw = 9
  integer, parameter :: i_pbg_scw = 10
  integer, parameter :: i_prg_gcw = 11
  integer, parameter :: i_pnc_gcw = 12
  integer, parameter :: i_pbg_gcw = 13
  integer, parameter :: i_pri_ihm = 14
  integer, parameter :: i_pni_ihm = 15
  integer, parameter :: i_prs_ihm = 16
  integer, parameter :: i_prg_ihm = 17
  integer, parameter :: i_prg_scw = 18
  integer, parameter :: i_prr_rcs = 19
  integer, parameter :: i_pnr_rcs = 20
  integer, parameter :: i_prg_rcs = 21
  integer, parameter :: i_png_rcs = 22
  integer, parameter :: i_prs_rcs = 23
  integer, parameter :: i_pbg_rcs = 24
  integer, parameter :: i_prr_rcg = 25
  integer, parameter :: i_pnr_rcg = 26
  integer, parameter :: i_prg_rcg = 27
  integer, parameter :: i_png_rcg = 28
  integer, parameter :: i_pbg_rcg = 29
  integer, parameter :: i_pri_inu = 30
  integer, parameter :: i_pni_inu = 31
  integer, parameter :: i_pri_iha = 32
  integer, parameter :: i_pni_iha = 33
  integer, parameter :: i_pri_wfz = 34
  integer, parameter :: i_pni_wfz = 35
  integer, parameter :: i_prg_rfz = 36
  integer, parameter :: i_png_rfz = 37
  integer, parameter :: i_pnr_rfz = 38
  integer, parameter :: i_pri_rfz = 39
  integer, parameter :: i_pni_rfz = 40
  integer, parameter :: i_pbg_rfz = 41
  integer, parameter :: i_prs_sde = 42
  integer, parameter :: i_pri_ide = 43
  integer, parameter :: i_pni_ide = 44
  integer, parameter :: i_prs_ide = 45
  integer, parameter :: i_prg_gde = 46
  integer, parameter :: i_png_gde = 47
  integer, parameter :: i_pni_iau = 48
  integer, parameter :: i_prs_iau = 49
  integer, parameter :: i_prr_sml = 50
  integer, parameter :: i_prr_gml = 51
  integer, parameter :: i_pbg_sml = 52
  integer, parameter :: i_pbg_gml = 53
  integer, parameter :: i_pnr_sml = 54
  integer, parameter :: i_pnr_gml = 55
  integer, parameter :: i_prr_rci = 56
  integer, parameter :: i_pnr_rci = 57
  integer, parameter :: i_pri_rci = 58
  integer, parameter :: i_pni_rci = 59
  integer, parameter :: i_prg_rci = 60
  integer, parameter :: i_png_rci = 61
  integer, parameter :: i_pbg_rci = 62
  integer, parameter :: i_pni_sci = 63
  integer, parameter :: i_prs_sci = 64
  integer, parameter :: i_prw_vcd = 65
  integer, parameter :: i_pnc_wcd = 66
  integer, parameter :: i_prv_rev = 67
  integer, parameter :: i_pnr_rev = 68
  integer, parameter :: i_pna_rca = 69
  integer, parameter :: i_pna_sca = 70
  integer, parameter :: i_pna_gca = 71
  integer, parameter :: i_pnd_rcd = 72
  integer, parameter :: i_pnd_scd = 73
  integer, parameter :: i_pnd_gcd = 74

  interface get_cloud_number
    module procedure tempo_ml_predict_cloud_number
    module procedure get_constant_cloud_number
  end interface

  contains

  subroutine tempo_main(tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags)
    !! tempo main: v3.1.2 interface, kept for external callers. Calls tempo_main_host and
    !! allocates the column diagnostics of tempo_main_diags as v3.1.2 did: when their flag is
    !! on and the column did microphysics (did not return early).

    type(ty_tempo_main_diags), intent(out) :: tempo_main_diags

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(:), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(:), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(:), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: thten_lwrad1d !! potential temperature tendency from longwave radiation scheme
    real(wp), dimension(:), intent(in), optional :: thten_swrad1d !! potential temperature tendency from shortwave radiation scheme

    type(ty_tempo_column_diags) :: column_diags
    real(wp), dimension(kts:kte) :: rmvd, gmvd, refl, rec, rei, res, hail, cnmr
    logical :: has_micro
    integer :: nz

    nz = kte - kts + 1
    rmvd = 0._wp
    gmvd = 0._wp
    refl = -35._wp
    rec = 0._wp
    rei = 0._wp
    res = 0._wp
    hail = 0._wp
    cnmr = 0._wp
    call tempo_main_host(tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=column_diags, &
      nc_single_moment=tempo_cfgs%get_nc_val(val_land=nt_c_l, val_ocean=nt_c_o), &
      rain_med_vol_diam1d=rmvd, graupel_med_vol_diam1d=gmvd, refl10cm1d=refl, &
      re_cloud1d=rec, re_ice1d=rei, re_snow1d=res, max_hail_diameter1d=hail, &
      cloud_number_mixing_ratio1d=cnmr, has_micro=has_micro)

    tempo_main_diags%rain_precip = column_diags%rain_precip
    tempo_main_diags%cloud_precip = column_diags%cloud_precip
    tempo_main_diags%ice_liquid_equiv_precip = column_diags%ice_liquid_equiv_precip
    tempo_main_diags%snow_liquid_equiv_precip = column_diags%snow_liquid_equiv_precip
    tempo_main_diags%graupel_liquid_equiv_precip = column_diags%graupel_liquid_equiv_precip
    tempo_main_diags%frozen_fraction = column_diags%frozen_fraction
    tempo_main_diags%frz_rain_precip = column_diags%frz_rain_precip
    if (.not. has_micro) return
    if (tempo_cfgs%cloud_number_mixing_ratio_flag) then
      allocate(tempo_main_diags%cloud_number_mixing_ratio(nz), source=cnmr)
    endif
    if (tempo_cfgs%rain_med_vol_diam_flag) then
      allocate(tempo_main_diags%rain_med_vol_diam(nz), source=rmvd)
    endif
    if (tempo_cfgs%graupel_med_vol_diam_flag) then
      allocate(tempo_main_diags%graupel_med_vol_diam(nz), source=gmvd)
    endif
    if (tempo_cfgs%max_hail_diameter_flag) then
      allocate(tempo_main_diags%max_hail_diameter(nz), source=hail)
    endif
    if (tempo_cfgs%refl10cm_flag) then
      allocate(tempo_main_diags%refl10cm(nz), source=refl)
    endif
    if ((tempo_cfgs%re_cloud_flag) .and. (tempo_cfgs%re_ice_flag) .and. (tempo_cfgs%re_snow_flag)) then
      allocate(tempo_main_diags%re_cloud(nz), source=rec)
      allocate(tempo_main_diags%re_ice(nz), source=rei)
      allocate(tempo_main_diags%re_snow(nz), source=res)
    endif
  end subroutine tempo_main


  subroutine tempo_main_host(tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !! tempo microphysics for one column: host entry point (tempo_run's host loop); the work
    !! arrays are column 1 of the module workspace (the device driver uses column c)

    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out), optional :: has_micro !! whether the column did microphysics
    logical :: has_micro_col

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(:), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(:), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(:), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(:), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(:), intent(in), optional :: thten_lwrad1d !! potential temperature tendency from longwave radiation scheme
    real(wp), dimension(:), intent(in), optional :: thten_swrad1d !! potential temperature tendency from shortwave radiation scheme
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(:), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(:), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(:), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d


    call tempo_ws_ensure(kts, kte, 1)
    call tempo_main_column(1, &
      tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, qc1d=qc1d, qi1d=qi1d, &
        qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, nc1d=nc1d, ng1d=ng1d, &
        nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, land1d=land1d, &
        qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, qcfrac_bl1d=qcfrac_bl1d, &
        thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, qcten_bl1d=qcten_bl1d, &
        qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, thten_swrad1d=thten_swrad1d, &
        kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, tempo_main_diags=tempo_main_diags, &
        nc_single_moment=nc_single_moment, rain_med_vol_diam1d=rain_med_vol_diam1d, &
        graupel_med_vol_diam1d=graupel_med_vol_diam1d, refl10cm1d=refl10cm1d, &
        re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
        max_hail_diameter1d=max_hail_diameter1d, &
        cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro_col)
    if (present(has_micro)) has_micro = has_micro_col
  end subroutine tempo_main_host


  subroutine tempo_main_column(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !! tempo_main's body for one column, as stages run in sequence: the host path. Stages:
    !! tempo_main_setup (ends at the early return), tempo_main_rain_processes,
    !! tempo_main_ice_processes, tempo_main_riming_melting, tempo_main_apply_tendencies,
    !! tempo_main_saturation_adjustment, tempo_main_sedimentation_rain, _graupel,
    !! _snow_ice_cloud, tempo_main_finalize. The GPU
    !! driver (tempo_run_device) runs each stage as its own kernel over all columns, so each
    !! kernel's code fits the instruction cache.
    !! The work arrays are column c of the module workspace
    !! (module_mp_tempo_workspace; values on entry not used, like the automatic arrays they
    !! replace). Not automatic arrays: nvfortran allocates those of a device routine from
    !! the device heap on every call (~98% of the GPU kernel's instructions when tempo_main
    !! had 88 of them). Not arguments: ~103 addresses cost ~2.8 KB of per-thread stack
    !! (the caller's argument block plus their copies here), which sets each rank's GPU
    !! stack reservation.

    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)

    call tempo_main_setup(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    if (.not. has_micro) return
    call tempo_main_rain_processes(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_ice_processes(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_riming_melting(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_apply_tendencies(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_saturation_adjustment(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_sedimentation_rain(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_sedimentation_graupel(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_sedimentation_snow_ice_cloud(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
    call tempo_main_finalize(c=c, tempo_cfgs=tempo_cfgs, is_first_step=is_first_step, qv1d=qv1d, &
      qc1d=qc1d, qi1d=qi1d, qr1d=qr1d, qs1d=qs1d, qg1d=qg1d, qb1d=qb1d, ni1d=ni1d, nr1d=nr1d, &
      nc1d=nc1d, ng1d=ng1d, nwfa1d=nwfa1d, nifa1d=nifa1d, t1d=t1d, p1d=p1d, w1d=w1d, dz1d=dz1d, &
      land1d=land1d, qcfrac1d=qcfrac1d, qifrac1d=qifrac1d, qc_bl1d=qc_bl1d, &
      qcfrac_bl1d=qcfrac_bl1d, thten_bl1d=thten_bl1d, qvten_bl1d=qvten_bl1d, &
      qcten_bl1d=qcten_bl1d, qiten_bl1d=qiten_bl1d, thten_lwrad1d=thten_lwrad1d, &
      thten_swrad1d=thten_swrad1d, kts=kts, kte=kte, dt=dt, ii=ii, jj=jj, &
      tempo_main_diags=tempo_main_diags, nc_single_moment=nc_single_moment, &
      rain_med_vol_diam1d=rain_med_vol_diam1d, graupel_med_vol_diam1d=graupel_med_vol_diam1d, &
      refl10cm1d=refl10cm1d, re_cloud1d=re_cloud1d, re_ice1d=re_ice1d, re_snow1d=re_snow1d, &
      max_hail_diameter1d=max_hail_diameter1d, &
      cloud_number_mixing_ratio1d=cloud_number_mixing_ratio1d, has_micro=has_micro)
  end subroutine tempo_main_column

  subroutine tempo_main_setup(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column's first stage: initialization, check-and-update of every species,
    !! snow moments, cloud number, thermodynamics, and the early return (has_micro false: no
    !! condensate and no supersaturation); zeroes the process rates.
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(out) :: tempo_main_diags
    logical, intent(out) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m



    ! --------------------------------------------------------------------------------------------
    has_micro = .false.
    local_first_step = .false.
    if (present(is_first_step)) local_first_step = is_first_step

    do_micro = .false.
    supersaturated = .false.
    odt = 1._wp / dt

    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)


    
    ! zero tendencies
    !$acc loop vector
    do k = 1, nz
      ws_tten(k,c) = 0._wp
      ws_qvten(k,c) = 0._wp
      ws_qcten(k,c) = 0._wp
      ws_qiten(k,c) = 0._wp
      ws_qrten(k,c) = 0._wp
      ws_qsten(k,c) = 0._wp
      ws_qgten(k,c) = 0._wp
      ws_ngten(k,c) = 0._wp
      ws_qbten(k,c) = 0._wp
      ws_niten(k,c) = 0._wp
      ws_nrten(k,c) = 0._wp
      ws_ncten(k,c) = 0._wp
      ws_nwfaten(k,c) = 0._wp
      ws_nifaten(k,c) = 0._wp
      ws_smo0(k,c) = 0._dp
      ws_smo1(k,c) = 0._dp
      ws_smo2(k,c) = 0._dp
      ws_smob(k,c) = 0._dp
      ws_smoc(k,c) = 0._dp
      ws_smoe(k,c) = 0._dp
      ws_smof(k,c) = 0._dp
      ws_smog(k,c) = 0._dp
      ws_smoz(k,c) = 0._dp
      ws_ns(k,c) = 0._dp
      ws_vtboost(k,c) = 1._wp
    enddo

    ! fallspeeds and sedimentation
    !$acc loop vector
    do k = 1, nz+1
      ws_vtrr(k,c) = 0._wp
      ws_vtnr(k,c) = 0._wp
      ws_vtrs(k,c) = 0._wp
      ws_vtri(k,c) = 0._wp
      ws_vtni(k,c) = 0._wp
      ws_vtrc(k,c) = 0._wp
      ws_vtnc(k,c) = 0._wp
      ws_vtrg(k,c) = 0._wp
      ws_vtng(k,c) = 0._wp
    enddo

    tempo_main_diags%rain_precip = 0._wp
    tempo_main_diags%cloud_precip = 0._wp
    tempo_main_diags%ice_liquid_equiv_precip = 0._wp
    tempo_main_diags%snow_liquid_equiv_precip = 0._wp
    tempo_main_diags%graupel_liquid_equiv_precip = 0._wp
    tempo_main_diags%frz_rain_precip = 0._wp
    ! Reset with the precipitation it is computed from: a column without condensate or
    ! supersaturation returns early, before frozen_fraction is set, and would otherwise keep
    ! the previous column's value (or, on the first column, uninitialized memory).
    tempo_main_diags%frozen_fraction = 0._wp

    ! initialization -----------------------------------------------------------------------------
    !$acc loop vector
    do k = 1, nz
      ws_temp(k,c) = t1d(k)
      ws_qv(k,c) = max(min_qv, qv1d(k))
      ws_pres(k,c) = p1d(k)
      ws_rho(k,c) = roverrv*ws_pres(k,c)/(rdry*ws_temp(k,c)*(ws_qv(k,c)+roverrv))
    enddo

    if (present(nwfa1d)) then
      if (local_first_step) then
        if (sum(nwfa1d) < eps) call init_water_friendly_aerosols(dz1d, ws_nwfa(:,c))
      endif
    else
      call init_water_friendly_aerosols(dz1d, ws_nwfa(:,c))
    endif
    
    if (present(nifa1d)) then
      if (local_first_step) then
        if (sum(nifa1d) < eps) call init_ice_friendly_aerosols(dz1d, ws_nifa(:,c))
      endif
    else
      call init_ice_friendly_aerosols(dz1d, ws_nifa(:,c))    
    endif

    if (present(nwfa1d)) ws_xnwfax(:,c) = nwfa1d
    if (present(nifa1d)) ws_xnifax(:,c) = nifa1d
    call aerosol_check_and_update(nz, rho=ws_rho(:,c), has_nwfa1d=present(nwfa1d), nwfa1d=ws_xnwfax(:,c), &
      has_nifa1d=present(nifa1d), nifa1d=ws_xnifax(:,c), &
      nwfa=ws_nwfa(:,c), nifa=ws_nifa(:,c), nwfaten=ws_nwfaten(:,c), nifaten=ws_nifaten(:,c), dt=dt)

    call rain_check_and_update(nz, ws_rho(:,c), ws_l_qr(:,c), qr1d, nr1d, ws_rr(:,c), ws_nr(:,c), ws_qrten(:,c), &
        ws_nrten(:,c), ws_ilamr(:,c), ws_mvd_r(:,c), dt, odt)
  
    call ice_check_and_update_col(nz, ws_rho(:,c), ws_l_qi(:,c), qi1d, ni1d, ws_ri(:,c), ws_ni(:,c), ws_qiten(:,c), &
        ws_niten(:,c), ws_ilami(:,c), dt, odt)
  
    call snow_check_and_update_col(nz, ws_rho(:,c), ws_l_qs(:,c), qs1d, ws_rs(:,c), ws_qsten(:,c), dt, odt)
    ! snow moments
    !$acc loop vector private(tc0)
    do k = 1, nz
      if (ws_l_qs(k,c)) then
        tc0 = min(-0.1_wp, ws_temp(k,c)-t0)
        call snow_moments(rs=ws_rs(k,c), tc=tc0, &
          smob=ws_smob(k,c), smoc=ws_smoc(k,c), ns=ws_ns(k,c), &
          smo0=ws_smo0(k,c), smo1=ws_smo1(k,c), smo2=ws_smo2(k,c), &
          smoe=ws_smoe(k,c), smof=ws_smof(k,c), smog=ws_smog(k,c))
      endif 
    enddo

    ! set one-moment cloud number concentration
    if (.not. present(nc1d)) then
      if (tempo_cfgs%ml_for_nc_flag) then
        ws_xrx(:,c) = qc1d
        where(ws_xrx(:,c) <= 1.e-12_wp) ws_xrx(:,c) = 0._wp
        ! ml prediction (not in OpenACC builds: tempo_init and tempo_run refuse the ML options there)
#ifndef _OPENACC
        call get_cloud_number(ws_xrx(:,c), qr1d, qi1d, qs1d, ws_pres(:,c), ws_temp(:,c), w1d, ws_xnx(:,c))
#endif
        ws_nc(:,c) = ws_xnx(:,c) * ws_rho(:,c)
      else
        ! single moment constant value
        if (present(land1d)) then
          call get_cloud_number(land=land1d, nc=ws_nc(:,c))
        else
          ws_nc(:,c) = nc_single_moment
        endif
      endif
      ws_ncsave(:,c) = ws_nc(:,c)
    else
      ws_ncsave(:,c) = nt_c_l
    endif

    if (present(nc1d)) ws_xncx(:,c) = nc1d
    call cloud_check_and_update_col(nz, rho=ws_rho(:,c), l_qc=ws_l_qc(:,c), qc1d=qc1d, has_nc1d=present(nc1d), &
      nc1d=ws_xncx(:,c), ncsave=ws_ncsave(:,c), rc=ws_rc(:,c), nc=ws_nc(:,c), qcten=ws_qcten(:,c), ncten=ws_ncten(:,c), &
          ilamc=ws_ilamc(:,c), &
      mvd_c=ws_mvd_c(:,c), dt=dt, odt=odt)
    if (present(nc1d)) nc1d = ws_xncx(:,c)

    ! init ng and qb
    if (local_first_step) then
      if (present(ng1d) .and. present(qb1d)) then
        if (sum(qg1d) > r1 .and. sum(ng1d) < eps .and. sum(qb1d) < eps) then
          call graupel_init(nz, ws_rho(:,c), qg1d, ng1d, qb1d)
        endif 
      endif
    endif 
    if (has_hail) then
      ws_xngx(:,c) = ng1d
      ws_xqbx(:,c) = qb1d
    endif
    call graupel_check_and_update(nz, rho=ws_rho(:,c), l_qg=ws_l_qg(:,c), qg1d=qg1d, has_hail=has_hail, &
      ng1d=ws_xngx(:,c), qb1d=ws_xqbx(:,c), rg=ws_rg(:,c), ng=ws_ng(:,c), rb=ws_rb(:,c), idx=ws_idx_bg(:,c), &
          qgten=ws_qgten(:,c), ngten=ws_ngten(:,c), &
      qbten=ws_qbten(:,c), ilamg=ws_ilamg(:,c), mvd_g=ws_mvd_g(:,c), dt=dt, odt=odt)
    if (has_hail) then
      ng1d = ws_xngx(:,c)
      qb1d = ws_xqbx(:,c)
    endif

    ! re-zero tendencies after initial check zero tendencies
    !$acc loop vector
    do k = 1, nz
      ws_qcten(k,c) = 0._wp
      ws_qiten(k,c) = 0._wp
      ws_qrten(k,c) = 0._wp
      ws_qsten(k,c) = 0._wp
      ws_qgten(k,c) = 0._wp
      ws_ngten(k,c) = 0._wp
      ws_qbten(k,c) = 0._wp
      ws_niten(k,c) = 0._wp
      ws_nrten(k,c) = 0._wp
      ws_ncten(k,c) = 0._wp
    enddo

    call thermo_vars(nz, ws_qv(:,c), ws_temp(:,c), ws_pres(:,c), ws_rho(:,c), ws_rhof(:,c), ws_rhof2(:,c), ws_qvs(:,c), &
        ws_delqvs(:,c), ws_qvsi(:,c), &
      ws_satw(:,c), ws_sati(:,c), ws_ssatw(:,c), ws_ssati(:,c), ws_diffu(:,c), ws_visco(:,c), ws_vsc2(:,c), &
          ws_ocp(:,c), ws_lvap(:,c), ws_tcond(:,c), ws_lvt2(:,c), &
      supersaturated)

    ! check for hydrometeors or supersaturation --------------------------------------------------
    ! (= any(l_qc) .or. any(l_qr) .or. any(l_qi) .or. any(l_qs) .or. any(l_qg), as one vector
    ! loop)
    do_micro = .false.
    !$acc loop vector reduction(.or.:do_micro)
    do k = 1, nz
      if (ws_l_qc(k,c) .or. ws_l_qr(k,c) .or. ws_l_qi(k,c) .or. ws_l_qs(k,c) .or. ws_l_qg(k,c)) do_micro = .true.
    enddo
    if (.not. do_micro .and. .not. supersaturated) return
    has_micro = .true.

    ! zero out all mp tendencies (vector over k only: collapse(2) costs an index division
    ! per element); after the early return, which does not use them: a column without
    ! condensate or supersaturation skips the n_tend x nz stores
    do m = 1, n_tend
      !$acc loop vector
      do k = 1, nz
        ws_tend(k, m,c) = 0._dp
      enddo
    enddo

  end subroutine tempo_main_setup

  subroutine tempo_main_rain_processes(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: warm rain (cloud-rain) and rain-snow / rain-graupel
    !! collection process rates (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    ! main microphysical processes ---------------------------------------------------------------
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call warm_rain(nz, ws_rhof(:,c), ws_l_qc(:,c), ws_rc(:,c), ws_nc(:,c), ws_ilamc(:,c), ws_mvd_c(:,c), &
          ws_l_qr(:,c), ws_rr(:,c), ws_nr(:,c), ws_mvd_r(:,c), ws_tend(:,:,c), odt)
    endif 
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call rain_snow_rain_graupel(nz, ws_temp(:,c), ws_l_qr(:,c), ws_rr(:,c), ws_nr(:,c), ws_ilamr(:,c), ws_l_qs(:,c), ws_rs(:,c), &
        ws_l_qg(:,c), ws_rg(:,c), ws_ng(:,c), ws_ilamg(:,c), ws_idx_bg(:,c), ws_tend(:,:,c), odt)
    endif 
  end subroutine tempo_main_rain_processes

  subroutine tempo_main_ice_processes(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: ice nucleation and the ice / snow / graupel deposition,
    !! aggregation and conversion process rates (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call ice_nucleation(nz, ws_temp(:,c), ws_rho(:,c), w1d, ws_qv(:,c), ws_qvsi(:,c), ws_ssati(:,c), ws_ssatw(:,c), &
        present(nwfa1d), present(nifa1d), ws_nwfa(:,c), ws_nifa(:,c), ws_ni(:,c), ws_smo0(:,c), ws_rc(:,c), ws_nc(:,c), &
            ws_rr(:,c), ws_nr(:,c), ws_ilamr(:,c), &
        ws_tend(:,:,c), dt, odt)
    endif 
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call ice_processes(nz, ws_rhof(:,c), ws_rhof2(:,c), ws_rho(:,c), w1d, ws_temp(:,c), ws_qv(:,c), ws_qvsi(:,c), &
          ws_tcond(:,c), ws_diffu(:,c), &
        ws_vsc2(:,c), ws_ssati(:,c), ws_l_qi(:,c), ws_ri(:,c), ws_ni(:,c), ws_ilami(:,c), ws_l_qs(:,c), ws_rs(:,c), &
            ws_smoe(:,c), ws_smof(:,c), ws_smo1(:,c), ws_rr(:,c), ws_nr(:,c), &
        ws_ilamr(:,c), ws_mvd_r(:,c), ws_l_qg(:,c), ws_rg(:,c), ws_ng(:,c), ws_ilamg(:,c), ws_idx_bg(:,c), &
            ws_tend(:,:,c), odt, ws_t1_subl(:,c))
    endif
  end subroutine tempo_main_ice_processes

  subroutine tempo_main_riming_melting(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: riming, melting and aerosol scavenging process rates
    !! (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call riming(nz, ws_temp(:,c), ws_rhof(:,c), ws_visco(:,c), ws_l_qc(:,c), ws_rc(:,c), ws_nc(:,c), ws_ilamc(:,c), &
          ws_mvd_c(:,c), ws_l_qs(:,c), ws_rs(:,c), &
        ws_smo0(:,c), ws_smob(:,c), ws_smoc(:,c), ws_smoe(:,c), ws_vtboost(:,c), ws_l_qg(:,c), ws_rg(:,c), ws_ng(:,c), &
            ws_ilamg(:,c), ws_idx_bg(:,c), ws_tend(:,:,c), odt)
    endif 
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call melting(nz, ws_rhof2(:,c), ws_rho(:,c), ws_temp(:,c), ws_qvsi(:,c), ws_tcond(:,c), ws_diffu(:,c), &
          ws_vsc2(:,c), ws_ssati(:,c), ws_delqvs(:,c), &
        ws_l_qs(:,c), ws_rs(:,c), ws_smof(:,c), ws_smo0(:,c), ws_smo1(:,c), ws_l_qg(:,c), ws_rg(:,c), ws_ng(:,c), &
            ws_ilamg(:,c), ws_idx_bg(:,c), ws_tend(:,:,c), dt, odt, ws_t1_subl(:,c))
    endif
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      if (present(nwfa1d) .or. present(nifa1d)) then
        call aerosol_scavenging(nz, ws_temp(:,c), ws_rho(:,c), ws_rhof(:,c), ws_visco(:,c), ws_nwfa(:,c), ws_nifa(:,c), &
            ws_l_qr(:,c), ws_nr(:,c), ws_ilamr(:,c), &
          ws_mvd_r(:,c), ws_l_qs(:,c), ws_rs(:,c), ws_smob(:,c), ws_smoc(:,c), ws_smoe(:,c), ws_l_qg(:,c), ws_rg(:,c), &
              ws_ng(:,c), ws_ilamg(:,c), ws_idx_bg(:,c), ws_tend(:,:,c), odt)
      endif
    endif 

  end subroutine tempo_main_riming_melting

  subroutine tempo_main_apply_tendencies(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: over-depletion limits, tendency sums, the state update and
    !! check-and-update after it, thermodynamics (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    ! check and sum tendencies -------------------------------------------------------------------
    call check_over_depletion(nz, ws_rho(:,c), ws_temp(:,c), ws_qvsi(:,c), ws_qv(:,c), ws_l_qc(:,c), ws_rc(:,c), &
        ws_l_qi(:,c), ws_ri(:,c), &
      ws_l_qr(:,c), ws_rr(:,c), ws_l_qs(:,c), ws_rs(:,c), ws_l_qg(:,c), ws_rg(:,c), ws_tend(:,:,c), odt)

    call sum_tendencies(nz, ws_rho(:,c), ws_temp(:,c), ws_idx_bg(:,c), ws_lvap(:,c), ws_ocp(:,c), ws_tend(:,:,c), &
        ws_tten(:,c), ws_qvten(:,c), ws_qcten(:,c), &
      ws_ncten(:,c), ws_qiten(:,c), ws_niten(:,c), ws_qsten(:,c), ws_qrten(:,c), ws_nrten(:,c), ws_qgten(:,c), &
          ws_ngten(:,c), ws_qbten(:,c))

    ! update after tendencies applied ------------------------------------------------------------
    !$acc loop vector private(tempc)
    do k = 1, nz
      ws_temp(k,c) = t1d(k) + ws_tten(k,c)*dt
      tempc = ws_temp(k,c) - t0
      ws_qv(k,c) = max(min_qv, qv1d(k) + ws_qvten(k,c)*dt)
      ws_rho(k,c) = roverrv*ws_pres(k,c)/(rdry*ws_temp(k,c)*(ws_qv(k,c)+roverrv))
      ws_nwfaten(k,c) = ws_nwfaten(k,c) - (ws_tend(k, i_pna_rca,c) + ws_tend(k, i_pna_sca,c) + ws_tend(k, i_pna_gca,c) + &
        ws_tend(k, i_pni_iha,c)) / ws_rho(k,c)
      ws_nifaten(k,c) = ws_nifaten(k,c) - (ws_tend(k, i_pnd_rcd,c) + ws_tend(k, i_pnd_scd,c) + ws_tend(k, &
          i_pnd_gcd,c)) / ws_rho(k,c)
    enddo 
    
    ! only updates nwfa, nifa
    if (present(nwfa1d)) ws_xnwfax(:,c) = nwfa1d
    if (present(nifa1d)) ws_xnifax(:,c) = nifa1d
    call aerosol_check_and_update(nz, rho=ws_rho(:,c), has_nwfa1d=present(nwfa1d), nwfa1d=ws_xnwfax(:,c), &
      has_nifa1d=present(nifa1d), nifa1d=ws_xnifax(:,c), &
      nwfa=ws_nwfa(:,c), nifa=ws_nifa(:,c), nwfaten=ws_nwfaten(:,c), nifaten=ws_nifaten(:,c), dt=dt)

    ! send temporary arrays to avoid updates to 1d variables at this point
    ws_xrx(:,c) = qc1d
    if (present(nc1d)) ws_xncx(:,c) = nc1d
    call cloud_check_and_update_col(nz, rho=ws_rho(:,c), l_qc=ws_l_qc(:,c), qc1d=ws_xrx(:,c), has_nc1d=present(nc1d), &
      nc1d=ws_xncx(:,c), ncsave=ws_ncsave(:,c), rc=ws_rc(:,c), nc=ws_nc(:,c), qcten=ws_qcten(:,c), ncten=ws_ncten(:,c), &
          ilamc=ws_ilamc(:,c), &
      mvd_c=ws_mvd_c(:,c), dt=dt, odt=odt)

    ws_xrx(:,c) = qr1d
    ws_xnx(:,c) = nr1d
    call rain_check_and_update(nz, ws_rho(:,c), ws_l_qr(:,c), ws_xrx(:,c), ws_xnx(:,c), ws_rr(:,c), ws_nr(:,c), &
        ws_qrten(:,c), ws_nrten(:,c), ws_ilamr(:,c), ws_mvd_r(:,c), dt, odt)

    ws_xrx(:,c) = qi1d
    ws_xnx(:,c) = ni1d
    call ice_check_and_update_col(nz, ws_rho(:,c), ws_l_qi(:,c), ws_xrx(:,c), ws_xnx(:,c), ws_ri(:,c), ws_ni(:,c), &
        ws_qiten(:,c), ws_niten(:,c), ws_ilami(:,c), dt, odt)

    ws_xrx(:,c) = qs1d
    call snow_check_and_update_col(nz, ws_rho(:,c), ws_l_qs(:,c), ws_xrx(:,c), ws_rs(:,c), ws_qsten(:,c), dt, odt)
    ! snow moments
    !$acc loop vector private(tc0)
    do k = 1, nz
      ws_smo0(k,c) = 0._dp
      ws_smo1(k,c) = 0._dp
      ws_smo2(k,c) = 0._dp
      ws_smob(k,c) = 0._dp
      ws_smoc(k,c) = 0._dp
      ws_smoe(k,c) = 0._dp
      ws_smof(k,c) = 0._dp
      ws_smog(k,c) = 0._dp
      ws_ns(k,c) = 0._dp
      if (ws_l_qs(k,c)) then
        tc0 = min(-0.1_wp, ws_temp(k,c)-t0)
        call snow_moments(rs=ws_rs(k,c), tc=tc0, &
          smob=ws_smob(k,c), smoc=ws_smoc(k,c), &
          smo2=ws_smo2(k,c))
      endif 
    enddo

    ws_xrx(:,c) = qg1d
    if (has_hail) then
      ws_xngx(:,c) = ng1d
      ws_xqbx(:,c) = qb1d
    endif
    call graupel_check_and_update(nz, rho=ws_rho(:,c), l_qg=ws_l_qg(:,c), qg1d=ws_xrx(:,c), has_hail=has_hail, &
      ng1d=ws_xngx(:,c), qb1d=ws_xqbx(:,c), rg=ws_rg(:,c), ng=ws_ng(:,c), rb=ws_rb(:,c), idx=ws_idx_bg(:,c), &
          qgten=ws_qgten(:,c), ngten=ws_ngten(:,c), &
      qbten=ws_qbten(:,c), ilamg=ws_ilamg(:,c), mvd_g=ws_mvd_g(:,c), dt=dt, odt=odt)

    call thermo_vars(nz, ws_qv(:,c), ws_temp(:,c), ws_pres(:,c), ws_rho(:,c), ws_rhof(:,c), ws_rhof2(:,c), ws_qvs(:,c), &
        ws_delqvs(:,c), ws_qvsi(:,c), &
      ws_satw(:,c), ws_sati(:,c), ws_ssatw(:,c), ws_ssati(:,c), ws_diffu(:,c), ws_visco(:,c), ws_vsc2(:,c), &
          ws_ocp(:,c), ws_lvap(:,c), ws_tcond(:,c), ws_lvt2(:,c), &
      supersaturated)

  end subroutine tempo_main_apply_tendencies

  subroutine tempo_main_saturation_adjustment(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: cloud condensation and rain evaporation, each with its
    !! check-and-update and thermodynamics (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    ! after update do cloud condensation / rain evaporation --------------------------------------
    ! cloud condensation
    if (.not. tempo_cfgs%turn_off_micro_flag .and. tempo_cfgs%cloud_condensation_flag) then
      call cloud_condensation(nz, ws_rho(:,c), ws_temp(:,c), w1d, ws_ssatw(:,c), ws_lvap(:,c), ws_tcond(:,c), &
          ws_diffu(:,c), ws_lvt2(:,c), &
        present(nwfa1d), ws_nwfa(:,c), ws_ncsave(:,c), ws_qv(:,c), ws_qvs(:,c), ws_l_qc(:,c), ws_rc(:,c), ws_nc(:,c), &
            ws_tend(:,:,c), dt, odt)

      !$acc loop vector
      do k = 1, nz
        ws_qvten(k,c) = ws_qvten(k,c) - ws_tend(k, i_prw_vcd,c)
        ws_qcten(k,c) = ws_qcten(k,c) + ws_tend(k, i_prw_vcd,c)
        ws_ncten(k,c) = ws_ncten(k,c) + ws_tend(k, i_pnc_wcd,c)
        ws_nwfaten(k,c) = ws_nwfaten(k,c) - ws_tend(k, i_pnc_wcd,c)
        ws_tten(k,c) = ws_tten(k,c) + ws_lvap(k,c)*ws_ocp(k,c)*ws_tend(k, i_prw_vcd,c)
      enddo 

      ws_xrx(:,c) = qc1d
      if (present(nc1d)) ws_xncx(:,c) = nc1d
      call cloud_check_and_update_col(nz, rho=ws_rho(:,c), l_qc=ws_l_qc(:,c), qc1d=ws_xrx(:,c), has_nc1d=present(nc1d), &
        nc1d=ws_xncx(:,c), ncsave=ws_ncsave(:,c), rc=ws_rc(:,c), nc=ws_nc(:,c), qcten=ws_qcten(:,c), &
            ncten=ws_ncten(:,c), ilamc=ws_ilamc(:,c), &
        mvd_c=ws_mvd_c(:,c), dt=dt, odt=odt)

      !$acc loop vector
      do k = 1, nz
        ws_qv(k,c) = max(min_qv, qv1d(k) + ws_qvten(k,c)*dt)
        ws_temp(k,c) = t1d(k) + ws_tten(k,c)*dt
        ws_rho(k,c) = roverrv*ws_pres(k,c)/(rdry*ws_temp(k,c)*(ws_qv(k,c)+roverrv))
      enddo 
      
      call thermo_vars(nz, ws_qv(:,c), ws_temp(:,c), ws_pres(:,c), ws_rho(:,c), ws_rhof(:,c), ws_rhof2(:,c), &
          ws_qvs(:,c), ws_delqvs(:,c), ws_qvsi(:,c), &
      ws_satw(:,c), ws_sati(:,c), ws_ssatw(:,c), ws_ssati(:,c), ws_diffu(:,c), ws_visco(:,c), ws_vsc2(:,c), &
          ws_ocp(:,c), ws_lvap(:,c), ws_tcond(:,c), ws_lvt2(:,c), &
      supersaturated)
    endif 

    ! rain evaporation
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      call rain_evaporation(nz, ws_rho(:,c), ws_temp(:,c), ws_ssatw(:,c), ws_lvap(:,c), ws_tcond(:,c), ws_diffu(:,c), &
          ws_vsc2(:,c), ws_rhof2(:,c), &
        ws_qv(:,c), ws_qvs(:,c), ws_l_qr(:,c), ws_rr(:,c), ws_nr(:,c), ws_ilamr(:,c), ws_tend(:,:,c), odt)

      !$acc loop vector
      do k = 1, nz
        ws_qrten(k,c) = ws_qrten(k,c) - ws_tend(k, i_prv_rev,c)
        ws_qvten(k,c) = ws_qvten(k,c) + ws_tend(k, i_prv_rev,c)
        ws_nrten(k,c) = ws_nrten(k,c) - ws_tend(k, i_pnr_rev,c)
        ws_nwfaten(k,c) = ws_nwfaten(k,c) + ws_tend(k, i_pnr_rev,c)
        ws_tten(k,c) = ws_tten(k,c) - ws_lvap(k,c)*ws_ocp(k,c)*ws_tend(k, i_prv_rev,c)
      enddo

      ws_xrx(:,c) = qr1d
      ws_xnx(:,c) = nr1d
      call rain_check_and_update(nz, ws_rho(:,c), ws_l_qr(:,c), ws_xrx(:,c), ws_xnx(:,c), ws_rr(:,c), ws_nr(:,c), &
          ws_qrten(:,c), ws_nrten(:,c), ws_ilamr(:,c), ws_mvd_r(:,c), dt, odt)

      !$acc loop vector
      do k = 1, nz
        ws_qv(k,c) = max(min_qv, qv1d(k) + ws_qvten(k,c)*dt)
        ws_temp(k,c) = t1d(k) + ws_tten(k,c)*dt
        ws_rho(k,c) = roverrv*ws_pres(k,c)/(rdry*ws_temp(k,c)*(ws_qv(k,c)+roverrv))
      enddo 
        
      call thermo_vars(nz, ws_qv(:,c), ws_temp(:,c), ws_pres(:,c), ws_rho(:,c), ws_rhof(:,c), ws_rhof2(:,c), &
          ws_qvs(:,c), ws_delqvs(:,c), ws_qvsi(:,c), &
        ws_satw(:,c), ws_sati(:,c), ws_ssatw(:,c), ws_ssati(:,c), ws_diffu(:,c), ws_visco(:,c), ws_vsc2(:,c), &
            ws_ocp(:,c), ws_lvap(:,c), ws_tcond(:,c), ws_lvt2(:,c), &
        supersaturated)
    endif 

  end subroutine tempo_main_saturation_adjustment


  subroutine tempo_main_sedimentation_rain(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: the interface heights of the semi-Lagrangian scheme (ws_sl_zi,
    !! also read by tempo_main_sedimentation_graupel), then rain mass and number sedimentation
    !! (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags. (Split by species: one sedimentation kernel spent 18
    !! of 31 cycles per instruction waiting for instruction fetch, c36n.)
    !$acc routine vector
    !! tempo_main_column stage: sedimentation of rain, graupel, snow, ice and cloud
    !! water (columns with has_micro only). Same arguments as tempo_main_column; the state
    !! between stages is the column workspace (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    ! sedimentation ------------------------------------------------------------------------------
    precip_discard = 0._wp
    ! interface heights for semilagrangian_sedimentation: the same for every species and
    ! sub-step, so computed once here
    if (tempo_cfgs%semi_sedi_flag) then
      ws_sl_zi(1,c) = 0._wp
      !$acc loop seq
      do k = 1, nz
        ws_sl_zi(k+1,c) = ws_sl_zi(k,c) + dz1d(k)
      enddo
    endif
    
    ! rain
    ktop_sedi = 1
    substeps_sedi = 1
    semi_sedi_factor = 10._wp
    if (any(ws_l_qr(:,c))) then
      call rain_fallspeed(nz, rhof=ws_rhof(:,c), l_qr=ws_l_qr(:,c), rr=ws_rr(:,c), ilamr=ws_ilamr(:,c), dz1d=dz1d, &
        vt=ws_vtrr(:,c), vtn=ws_vtnr(:,c), substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)

      if (tempo_cfgs%semi_sedi_flag) then
        substeps_sedi = max(int(substeps_sedi/semi_sedi_factor) + 1, 1)
        do n = 1, substeps_sedi
          call semilagrangian_sedimentation(nz, dz1d=dz1d, rho=ws_rho(:,c), xr=ws_rr(:,c), xten=ws_qrten(:,c), &
            vt=ws_vtrr(:,c), steps=substeps_sedi, limit=r1, precip=tempo_main_diags%rain_precip, dt=dt, odt=odt, &
            zi=ws_sl_zi(:,c), wi=ws_sl_wi(:,c), dza=ws_sl_dza(:,c), qa=ws_sl_qa(:,c), qmi=ws_sl_qmi(:,c), &
                qpi=ws_sl_qpi(:,c), za=ws_sl_za(:,c), &
            rr_save=ws_sl_rr_save(:,c))
          call semilagrangian_sedimentation(nz, dz1d=dz1d, rho=ws_rho(:,c), xr=ws_nr(:,c), xten=ws_nrten(:,c), &
            vt=ws_vtnr(:,c), steps=substeps_sedi, limit=r2, precip=precip_discard, dt=dt, odt=odt, &
            zi=ws_sl_zi(:,c), wi=ws_sl_wi(:,c), dza=ws_sl_dza(:,c), qa=ws_sl_qa(:,c), qmi=ws_sl_qmi(:,c), &
                qpi=ws_sl_qpi(:,c), za=ws_sl_za(:,c), &
            rr_save=ws_sl_rr_save(:,c))
          ws_vtrr(:,c) = 0._wp
          ws_vtnr(:,c) = 0._wp
          ws_xrx(:,c) = qr1d
          ws_xnx(:,c) = nr1d
          call rain_check_and_update(nz, ws_rho(:,c), ws_l_qr(:,c), ws_xrx(:,c), ws_xnx(:,c), ws_rr(:,c), ws_nr(:,c), &
              ws_qrten(:,c), ws_nrten(:,c), ws_ilamr(:,c), ws_mvd_r(:,c), dt, odt) 
          call rain_fallspeed(nz, rhof=ws_rhof(:,c), l_qr=ws_l_qr(:,c), rr=ws_rr(:,c), ilamr=ws_ilamr(:,c), dz1d=dz1d, &
            vt=ws_vtrr(:,c), vtn=ws_vtnr(:,c), substeps_sedi=substeps_discard, ktop_sedi=ktop_discard, dt=dt)
        enddo 
      else
        do n = 1, substeps_sedi
          call sedimentation(nz, xr=ws_rr(:,c), vt=ws_vtrr(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_qrten(:,c), limit=r1, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%rain_precip, dt=dt, &
          sed_r=ws_sed_r(:,c))
          call sedimentation(nz, xr=ws_nr(:,c), vt=ws_vtnr(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_nrten(:,c), limit=r2, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=precip_discard, dt=dt, &
          sed_r=ws_sed_r(:,c))
          ! vtrr = 0._wp
          ! vtnr = 0._wp
          ! xrx = qr1d
          ! xnx = nr1d
          ! call rain_check_and_update(nz, rho, l_qr, xrx, xnx, rr, nr, qrten, nrten, ilamr, mvd_r, dt, odt)
          ! call rain_fallspeed(nz, rhof=rhof, l_qr=l_qr, rr=rr, ilamr=ilamr, dz1d=dz1d, &
          !   vt=vtrr, vtn=vtnr, dt=dt)
        enddo
      endif 
    endif

  end subroutine tempo_main_sedimentation_rain

  subroutine tempo_main_sedimentation_graupel(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: graupel mass, number and (hail-aware) volume sedimentation
    !! (columns with has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags. (Split by species: one sedimentation kernel spent 18
    !! of 31 cycles per instruction waiting for instruction fetch, c36n.)
    !$acc routine vector
    !! tempo_main_column stage: sedimentation of rain, graupel, snow, ice and cloud
    !! water (columns with has_micro only). Same arguments as tempo_main_column; the state
    !! between stages is the column workspace (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    precip_discard = 0._wp
    ! graupel
    ktop_sedi = 1
    substeps_sedi = 1
    semi_sedi_factor = 10._wp
    if (any(ws_l_qg(:,c))) then
      call graupel_fallspeed(nz, rhof=ws_rhof(:,c), rho=ws_rho(:,c), visco=ws_visco(:,c), &
        l_qg=ws_l_qg(:,c), rg=ws_rg(:,c), rb=ws_rb(:,c), has_qb=present(qb1d), idx=ws_idx_bg(:,c), ilamg=ws_ilamg(:,c), &
        dz1d=dz1d, vt=ws_vtrg(:,c), vtn=ws_vtng(:,c), substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)

      if (tempo_cfgs%semi_sedi_flag) then 
        substeps_sedi = max(int(substeps_sedi/semi_sedi_factor) + 1, 1)
        do n = 1, substeps_sedi
          call semilagrangian_sedimentation(nz, dz1d=dz1d, rho=ws_rho(:,c), xr=ws_rg(:,c), xten=ws_qgten(:,c), &
            vt=ws_vtrg(:,c), steps=substeps_sedi, limit=r1, precip=tempo_main_diags%graupel_liquid_equiv_precip, &
            dt=dt, odt=odt, &
            zi=ws_sl_zi(:,c), wi=ws_sl_wi(:,c), dza=ws_sl_dza(:,c), qa=ws_sl_qa(:,c), qmi=ws_sl_qmi(:,c), &
                qpi=ws_sl_qpi(:,c), za=ws_sl_za(:,c), &
            rr_save=ws_sl_rr_save(:,c))
           call semilagrangian_sedimentation(nz, dz1d=dz1d, rho=ws_rho(:,c), xr=ws_ng(:,c), xten=ws_ngten(:,c), &
            vt=ws_vtng(:,c), steps=substeps_sedi, limit=r2, precip=precip_discard, dt=dt, odt=odt, &
            zi=ws_sl_zi(:,c), wi=ws_sl_wi(:,c), dza=ws_sl_dza(:,c), qa=ws_sl_qa(:,c), qmi=ws_sl_qmi(:,c), &
                qpi=ws_sl_qpi(:,c), za=ws_sl_za(:,c), &
            rr_save=ws_sl_rr_save(:,c))
          call semilagrangian_sedimentation(nz, dz1d=dz1d, rho=ws_rho(:,c), xr=ws_rb(:,c), xten=ws_qbten(:,c), &
            vt=ws_vtrg(:,c), steps=substeps_sedi, limit=meters3_to_liters*r1/rho_g(nrhg), &
            precip=precip_discard, dt=dt, odt=odt, &
            zi=ws_sl_zi(:,c), wi=ws_sl_wi(:,c), dza=ws_sl_dza(:,c), qa=ws_sl_qa(:,c), qmi=ws_sl_qmi(:,c), &
                qpi=ws_sl_qpi(:,c), za=ws_sl_za(:,c), &
            rr_save=ws_sl_rr_save(:,c))
          ws_vtrg(:,c) = 0._wp
          ws_vtng(:,c) = 0._wp
          ws_xrx(:,c) = qg1d
          if (has_hail) then
            ws_xngx(:,c) = ng1d
            ws_xqbx(:,c) = qb1d
          endif
          call graupel_check_and_update(nz, rho=ws_rho(:,c), l_qg=ws_l_qg(:,c), qg1d=ws_xrx(:,c), has_hail=has_hail, &
            ng1d=ws_xngx(:,c), qb1d=ws_xqbx(:,c), rg=ws_rg(:,c), ng=ws_ng(:,c), rb=ws_rb(:,c), idx=ws_idx_bg(:,c), &
                qgten=ws_qgten(:,c), ngten=ws_ngten(:,c), &
            qbten=ws_qbten(:,c), ilamg=ws_ilamg(:,c), mvd_g=ws_mvd_g(:,c), dt=dt, odt=odt)
          call graupel_fallspeed(nz, rhof=ws_rhof(:,c), rho=ws_rho(:,c), visco=ws_visco(:,c), &
            l_qg=ws_l_qg(:,c), rg=ws_rg(:,c), rb=ws_rb(:,c), has_qb=present(qb1d), idx=ws_idx_bg(:,c), ilamg=ws_ilamg(:,c), &
            dz1d=dz1d, vt=ws_vtrg(:,c), vtn=ws_vtng(:,c), substeps_sedi=substeps_discard, &
            ktop_sedi=ktop_discard, dt=dt)
        enddo 
      else
        do n = 1, substeps_sedi
          call sedimentation(nz, xr=ws_rg(:,c), vt=ws_vtrg(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_qgten(:,c), limit=r1, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%graupel_liquid_equiv_precip, dt=dt, &
          sed_r=ws_sed_r(:,c))
          call sedimentation(nz, xr=ws_ng(:,c), vt=ws_vtng(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_ngten(:,c), limit=r2, &
            steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=precip_discard, dt=dt, &
          sed_r=ws_sed_r(:,c))
          call sedimentation(nz, xr=ws_rb(:,c), vt=ws_vtrg(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_qbten(:,c), &
            limit=meters3_to_liters*r1/rho_g(nrhg), steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=precip_discard, dt=dt, &
          sed_r=ws_sed_r(:,c))
          ! vtrg = 0._wp
          ! vtng = 0._wp
          ! xrx = qg1d
          ! if (present(ng1d) .and. present(qb1d)) then
          !   if (.not. allocated(xngx)) allocate(xngx(nz), source=0._wp)
          !   if (.not. allocated(xqbx)) allocate(xqbx(nz), source=0._wp)
          !   xngx = ng1d
          !   xqbx = qb1d
          ! endif 
          ! call graupel_check_and_update(nz, rho=rho, l_qg=l_qg, qg1d=xrx, ng1d=xngx, &
          !   qb1d=xqbx, rg=rg, ng=ng, rb=rb, idx=idx_bg, qgten=qgten, ngten=ngten, &
          !   qbten=qbten, ilamg=ilamg, mvd_g=mvd_g, dt=dt, odt=odt)
          ! call graupel_fallspeed(nz, rhof=rhof, rho=rho, visco=visco, &
          !   l_qg=l_qg, rg=rg, rb=rb, qb1d=qb1d, idx=idx_bg, ilamg=ilamg, dz1d=dz1d, &
          !   vt=vtrg, vtn=vtng, dt=dt)
        enddo
      endif 
    endif

  end subroutine tempo_main_sedimentation_graupel

  subroutine tempo_main_sedimentation_snow_ice_cloud(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column stage: snow, cloud ice and cloud water sedimentation (columns with
    !! has_micro only).
    !! Same arguments as tempo_main_column; the state between stages is the column workspace
    !! (column c) and tempo_main_diags. (Split by species: one sedimentation kernel spent 18
    !! of 31 cycles per instruction waiting for instruction fetch, c36n.)
    !$acc routine vector
    !! tempo_main_column stage: sedimentation of rain, graupel, snow, ice and cloud
    !! water (columns with has_micro only). Same arguments as tempo_main_column; the state
    !! between stages is the column workspace (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    precip_discard = 0._wp
    ! snow
    ktop_sedi = 1
    substeps_sedi = 1
    if (any(ws_l_qs(:,c))) then
      call snow_fallspeed(nz, rhof=ws_rhof(:,c), l_qs=ws_l_qs(:,c), rs=ws_rs(:,c), prr_sml=ws_tend(:, i_prr_sml,c), &
          smob=ws_smob(:,c), smoc=ws_smoc(:,c), &
        rr=ws_rr(:,c), vtrr=ws_vtrr(:,c), dz1d=dz1d, vt=ws_vtrs(:,c), vtboost=ws_vtboost(:,c), &
            substeps_sedi=substeps_sedi, ktop_sedi=ktop_sedi, dt=dt)
      do n = 1, substeps_sedi
        call sedimentation(nz, xr=ws_rs(:,c), vt=ws_vtrs(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_qsten(:,c), limit=r1, &
        steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%snow_liquid_equiv_precip, dt=dt, &
          sed_r=ws_sed_r(:,c))
      enddo
    endif 

    ! ice
    ktop_sedi = 1
    substeps_sedi = 1
    if (any(ws_l_qi(:,c))) then
      call ice_fallspeed(nz, ws_rhof(:,c), ws_l_qi(:,c), ws_ri(:,c), ws_ilami(:,c), dz1d, ws_vtri(:,c), ws_vtni(:,c), &
        substeps_sedi, ktop_sedi, dt=dt)
      call sedimentation(nz, xr=ws_ri(:,c), vt=ws_vtri(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_qiten(:,c), limit=r1, &
        steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%ice_liquid_equiv_precip, dt=dt, &
          sed_r=ws_sed_r(:,c))
      call sedimentation(nz, xr=ws_ni(:,c), vt=ws_vtni(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_niten(:,c), limit=r2, &
        steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=precip_discard, dt=dt, &
          sed_r=ws_sed_r(:,c))
    endif 

    ! cloud
    ktop_sedi = 1
    substeps_sedi = 1
    if (any(ws_l_qc(:,c))) then
      call cloud_fallspeed(nz, ws_rhof(:,c), w1d, ws_l_qc(:,c), ws_rc(:,c), ws_nc(:,c), ws_ilamc(:,c), dz1d, &
          ws_vtrc(:,c), ws_vtnc(:,c), ktop_sedi)
      call sedimentation(nz, xr=ws_rc(:,c), vt=ws_vtrc(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_qcten(:,c), limit=r1, &
        steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=tempo_main_diags%cloud_precip, dt=dt, &
          sed_r=ws_sed_r(:,c))
      call sedimentation(nz, xr=ws_nc(:,c), vt=ws_vtnc(:,c), dz1d=dz1d, rho=ws_rho(:,c), xten=ws_ncten(:,c), limit=r2, &
        steps=substeps_sedi, ktop_sedi=ktop_sedi, precip=precip_discard, dt=dt, &
          sed_r=ws_sed_r(:,c))
    endif 

  end subroutine tempo_main_sedimentation_snow_ice_cloud

  subroutine tempo_main_finalize(c, &
    tempo_cfgs, is_first_step, &
    qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, qb1d, ni1d, nr1d, nc1d, ng1d, &
    nwfa1d, nifa1d, t1d, p1d, w1d, dz1d, land1d, &
    qcfrac1d, qifrac1d, qc_bl1d, qcfrac_bl1d, &
    thten_bl1d, qvten_bl1d, qcten_bl1d, qiten_bl1d, &
    thten_lwrad1d, thten_swrad1d, &
    kts, kte, dt, ii, jj, tempo_main_diags, nc_single_moment, &
    rain_med_vol_diam1d, graupel_med_vol_diam1d, refl10cm1d, re_cloud1d, re_ice1d, re_snow1d, &
    max_hail_diameter1d, cloud_number_mixing_ratio1d, has_micro)
    !$acc routine vector
    !! tempo_main_column's last stage: freeze/melt, final update and checks, diagnostics
    !! (columns with has_micro only). Same arguments as tempo_main_column; the state between
    !! stages is the column workspace (column c) and tempo_main_diags.
    type(ty_tempo_column_diags), intent(inout) :: tempo_main_diags
    logical, intent(in) :: has_micro !! whether the column did microphysics (no early return)

    type(ty_tempo_cfgs), intent(in) :: tempo_cfgs
    integer, intent(in) :: kts, kte, ii, jj
    real(wp), intent(in) :: dt
    logical, intent(in), optional :: is_first_step
    real(wp), dimension(kts:kte), intent(inout) :: t1d !! 1D temperature \([K]\)
    real(wp), dimension(kts:kte), intent(in) :: p1d !! 1D pressure \([Pa]\)
    real(wp), dimension(kts:kte), intent(inout) :: qv1d !! 1D water vapor mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qc1d !! 1D cloud water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qr1d !! 1D rain water mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qi1d !! 1D cloud ice mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qs1d !! 1D snow mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: qg1d !! 1D graupel mass mixing ratio \([kg\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: ni1d !! 1D cloud ice number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout) :: nr1d !! 1D rain water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nc1d !! 1D cloud water number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nwfa1d !! 1D water-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: nifa1d !! 1D ice-friendly aerosol number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: qb1d !! 1D graupel volume mixing ratio \([m^{-3}\; kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(inout), optional :: ng1d !! 1D graupel number mixing ratio \([kg^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: w1d !! 1D vertical velocity \(m\; s^{-1}]\)
    real(wp), dimension(kts:kte), intent(in) :: dz1d !! 1D vertical grid spacing \([m]\)
    integer, intent(in), optional :: land1d !! grid-point land type

    ! additional optional arrays
    real(wp), dimension(kts:kte), intent(inout), optional :: qcfrac1d !! cloud fraction
    real(wp), dimension(kts:kte), intent(inout), optional :: qifrac1d !! cloud ice fraction
    real(wp), dimension(kts:kte), intent(in), optional :: qc_bl1d !! cloud water mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcfrac_bl1d !! cloud fraction from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_bl1d !! potential temperature tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qvten_bl1d !! water vapor mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qcten_bl1d !! cloud water mixing ratio tendency from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: qiten_bl1d !! cloud ice mixing ratio from boundary layer scheme
    real(wp), dimension(kts:kte), intent(in), optional :: thten_lwrad1d !! theta tendency from longwave radiation
    real(wp), dimension(kts:kte), intent(in), optional :: thten_swrad1d !! theta tendency from shortwave radiation
    ! optional column arrays: explicit shape (kts:kte), passed as addresses (no descriptors)
    real(wp), intent(in) :: nc_single_moment !! tempo_cfgs%get_nc_val(nt_c_l, nt_c_o), computed by the caller
    ! column diagnostics, set when present and their configuration flag is on; left unchanged
    ! when the column has no microphysics (early return)
    real(wp), dimension(kts:kte), intent(inout), optional :: rain_med_vol_diam1d, graupel_med_vol_diam1d
    real(wp), dimension(kts:kte), intent(inout), optional :: refl10cm1d, re_cloud1d, re_ice1d, re_snow1d
    real(wp), dimension(kts:kte), intent(inout), optional :: max_hail_diameter1d, cloud_number_mixing_ratio1d

    integer, intent(in) :: c !! workspace column (module_mp_tempo_workspace)
    ! xncx, xngx, xqbx: copies of nc1d, ng1d, qb1d, passed only when those are present.
    ! ncsave: single-moment cloud number, read by callees only when nc1d (or nwfa1d) is
    ! absent; it holds nt_c_l when nc1d is present (what callees use when it is absent).
    ! xnwfax, xnifax: copies of nwfa1d, nifa1d for aerosol_check_and_update. The routine vector
    ! check routines take presence flags and always-present arrays (xncx, xngx, xqbx too): an
    ! absent optional argument to a routine vector traps on the device (nvfortran).
    logical :: has_hail !! present(ng1d) .and. present(qb1d)
    integer :: substeps_sedi, ktop_sedi, n !! sedimentation substepping variables
    real(wp) :: semi_sedi_factor !! semi-lagrangian sedimentation factor
    ! receives sedimentation's surface flux for species whose precipitation is not
    ! kept: an absent optional argument to a routine vector traps on the device (nvfortran)
    real(wp) :: precip_discard
    ! receive rain_fallspeed's substeps and top level where they are not used (same reason)
    integer :: substeps_discard, ktop_discard
  
    
    ! local variables
    real(wp) :: tempc, tc0, odt
    logical :: do_micro, supersaturated, local_first_step
    integer :: k, nz, m

    odt = 1._wp / dt
    nz = size(qv1d)
    has_hail = present(ng1d) .and. present(qb1d)

    ! after sedimentation freeze all cloud water below hgfrz temperature
    ! and melt all cloud ice above freezing
    if (.not. tempo_cfgs%turn_off_micro_flag) then
      if (present(nc1d)) ws_xncx(:,c) = nc1d
      call freeze_cloud_melt_ice(nz, temp=ws_temp(:,c), rho=ws_rho(:,c), ocp=ws_ocp(:,c), lvap=ws_lvap(:,c), &
        qi1d=qi1d, ni1d=ni1d, qiten=ws_qiten(:,c), niten=ws_niten(:,c), qc1d=qc1d, &
        has_nc1d=present(nc1d), nc1d=ws_xncx(:,c), &
        qcten=ws_qcten(:,c), ncten=ws_ncten(:,c), tten=ws_tten(:,c), ncsave=ws_ncsave(:,c), dt=dt, odt=odt)
    endif 

    ! final update -------------------------------------------------------------------------------
    !$acc loop vector
    do k = 1, nz
      t1d(k)  = t1d(k) + ws_tten(k,c)*dt
      qv1d(k) = max(min_qv, (qv1d(k) + ws_qvten(k,c)*dt))
      ws_rho(k,c) = roverrv*ws_pres(k,c)/(rdry*ws_temp(k,c)*(ws_qv(k,c)+roverrv))
      if (present(nwfa1d)) then
        nwfa1d(k) = max(nwfa_default, min(aero_max, (nwfa1d(k)+ws_nwfaten(k,c)*dt)))
      endif 
      if (present(nifa1d)) then
        nifa1d(k) = max(nifa_default, min(aero_max, (nifa1d(k)+ws_nifaten(k,c)*dt)))
      endif 
    enddo
    
    if (present(nc1d)) ws_xncx(:,c) = nc1d
    call cloud_check_and_update_col(nz, rho=ws_rho(:,c), l_qc=ws_l_qc(:,c), qc1d=qc1d, has_nc1d=present(nc1d), &
      nc1d=ws_xncx(:,c), ncsave=ws_ncsave(:,c), rc=ws_rc(:,c), nc=ws_nc(:,c), qcten=ws_qcten(:,c), ncten=ws_ncten(:,c), &
          ilamc=ws_ilamc(:,c), &
      mvd_c=ws_mvd_c(:,c), dt=dt, odt=odt)
    if (present(nc1d)) nc1d = ws_xncx(:,c)

    call rain_check_and_update(nz, ws_rho(:,c), ws_l_qr(:,c), qr1d, nr1d, ws_rr(:,c), ws_nr(:,c), ws_qrten(:,c), &
        ws_nrten(:,c), ws_ilamr(:,c), ws_mvd_r(:,c), dt, odt)
    
    call ice_check_and_update_col(nz, ws_rho(:,c), ws_l_qi(:,c), qi1d, ni1d, ws_ri(:,c), ws_ni(:,c), ws_qiten(:,c), &
        ws_niten(:,c), ws_ilami(:,c), dt, odt)
    
    call snow_check_and_update_col(nz, ws_rho(:,c), ws_l_qs(:,c), qs1d, ws_rs(:,c), ws_qsten(:,c), dt, odt)
    ! snow moments
    !$acc loop vector private(tc0)
    do k = 1, nz
      ws_smo0(k,c) = 0._dp
      ws_smo1(k,c) = 0._dp
      ws_smo2(k,c) = 0._dp
      ws_smob(k,c) = 0._dp
      ws_smoc(k,c) = 0._dp
      ws_smoe(k,c) = 0._dp
      ws_smof(k,c) = 0._dp
      ws_smog(k,c) = 0._dp
      ws_smoz(k,c) = 0._dp
      ws_ns(k,c) = 0._dp
      if (ws_l_qs(k,c)) then
        tc0 = min(-0.1_wp, ws_temp(k,c)-t0)
        call snow_moments(rs=ws_rs(k,c), tc=tc0, &
          smob=ws_smob(k,c), smoc=ws_smoc(k,c), &
          smo2=ws_smo2(k,c), smoz=ws_smoz(k,c))
      endif 
    enddo
  
    if (has_hail) then
      ws_xngx(:,c) = ng1d
      ws_xqbx(:,c) = qb1d
    endif
    call graupel_check_and_update(nz, rho=ws_rho(:,c), l_qg=ws_l_qg(:,c), qg1d=qg1d, has_hail=has_hail, &
      ng1d=ws_xngx(:,c), qb1d=ws_xqbx(:,c), rg=ws_rg(:,c), ng=ws_ng(:,c), rb=ws_rb(:,c), idx=ws_idx_bg(:,c), &
          qgten=ws_qgten(:,c), ngten=ws_ngten(:,c), &
      qbten=ws_qbten(:,c), ilamg=ws_ilamg(:,c), mvd_g=ws_mvd_g(:,c), dt=dt, odt=odt)
    if (has_hail) then
      ng1d = ws_xngx(:,c)
      qb1d = ws_xqbx(:,c)
    endif

    ! diagnostic output --------------------------------------------------------------------------
    ! frozen fraction
    tempo_main_diags%frozen_fraction = &
      (tempo_main_diags%ice_liquid_equiv_precip + tempo_main_diags%snow_liquid_equiv_precip + &
      tempo_main_diags%graupel_liquid_equiv_precip) / &
      (tempo_main_diags%ice_liquid_equiv_precip + tempo_main_diags%snow_liquid_equiv_precip + &
      tempo_main_diags%graupel_liquid_equiv_precip + tempo_main_diags%rain_precip + r1)

    ! freezing rain
    call freezing_rain(temp=ws_temp(1,c), rain_precip=tempo_main_diags%rain_precip, &
      cloud_precip=tempo_main_diags%cloud_precip, &
      frz_rain=tempo_main_diags%frz_rain_precip)

    if (tempo_cfgs%cloud_number_mixing_ratio_flag .and. present(cloud_number_mixing_ratio1d)) then
      cloud_number_mixing_ratio1d = ws_nc(:,c)*ws_rho(:,c)
    endif 

    ! median volume diameter of rain and graupel
    if (tempo_cfgs%rain_med_vol_diam_flag .and. present(rain_med_vol_diam1d)) then
      rain_med_vol_diam1d = ws_mvd_r(:,c)
    endif 
    if (tempo_cfgs%graupel_med_vol_diam_flag .and. present(graupel_med_vol_diam1d)) then
      graupel_med_vol_diam1d = ws_mvd_g(:,c)
    endif 

    ! max hail diameter
    if (tempo_cfgs%max_hail_diameter_flag .and. present(max_hail_diameter1d)) then
      max_hail_diameter1d = 0._wp
      call max_hail_diam(ws_rho(:,c), ws_rg(:,c), ws_ng(:,c), ws_ilamg(:,c), ws_idx_bg(:,c), &
        max_hail_diameter1d)
    endif

    ! 10-cm reflectivity
    if (tempo_cfgs%refl10cm_flag .and. present(refl10cm1d)) then
      refl10cm1d = -35._wp
      call reflectivity_10cm_col(nz, tempo_cfgs%refl10cm_from_melting_flag, &
        ws_temp(:,c), ws_l_qr(:,c), ws_rr(:,c), ws_nr(:,c), ws_ilamr(:,c), &
        ws_l_qs(:,c), ws_rs(:,c), ws_smoc(:,c), ws_smob(:,c), ws_smoz(:,c), ws_l_qg(:,c), ws_rg(:,c), ws_ng(:,c), &
            ws_idx_bg(:,c), ws_ilamg(:,c), &
        refl10cm1d, ws_ze_rain(:,c), ws_ze_snow(:,c), ws_ze_graupel(:,c))
    endif 

    ! effective radii
    if ((tempo_cfgs%re_cloud_flag) .and. (tempo_cfgs%re_ice_flag) .and. (tempo_cfgs%re_snow_flag) .and. &
      present(re_cloud1d) .and. present(re_ice1d) .and. present(re_snow1d)) then
      re_cloud1d = 0._wp
      re_ice1d = 0._wp
      re_snow1d = 0._wp

      ! this next code block optionally adds pbl clouds to resolved clouds 
      ! for the effective radius calculation
      ! thus qc -> qc + qc_bl, a new value of nc is predicted with ML, 
      ! and then ilamc is updated along with rc and nc before re is calculated
      ! please output any cloud diagnostics before this calculation
      ! because rc, nc, ilamc, and mvd_c will include contributions from 
      ! resolved and explicit clouds and qcten and ncten are zeroed
      if (present(qc_bl1d) .and. present(qcfrac_bl1d)) then
        ws_xrx(:,c) = qc1d
        ws_xncx(:,c) = nc1d
        do k = 1, nz
          if ((ws_xrx(k,c) <= r1) .and. & 
            (qc_bl1d(k) > 1.e-9_wp) .and. (qcfrac_bl1d(k) > 0._wp)) then
            ws_xrx(k,c) = ws_xrx(k,c) + qc_bl1d(k) / qcfrac_bl1d(k) ! use in-cloud PBL mass
          endif 
        enddo 
        where(ws_xrx(:,c) <= 1.e-12_wp) ws_xrx(:,c) = 0._wp
        ! ml prediction (not in OpenACC builds: tempo_init and tempo_run refuse the ML options there)
#ifndef _OPENACC
        call get_cloud_number(ws_xrx(:,c), qr1d, qi1d, qs1d, ws_pres(:,c), ws_temp(:,c), w1d, ws_xncx(:,c))
#endif
      
        ! xrx and xncx have been updated to include pbl contribution -> update ilamc and nc 
        ! for effective radius calculation
        ws_qcten(:,c) = 0._wp
        ws_ncten(:,c) = 0._wp
        call cloud_check_and_update_col(nz, rho=ws_rho(:,c), l_qc=ws_l_qc(:,c), qc1d=ws_xrx(:,c), has_nc1d=.true., &
          nc1d=ws_xncx(:,c), ncsave=ws_ncsave(:,c), rc=ws_rc(:,c), nc=ws_nc(:,c), qcten=ws_qcten(:,c), &
              ncten=ws_ncten(:,c), ilamc=ws_ilamc(:,c), &
          mvd_c=ws_mvd_c(:,c), dt=dt, odt=odt)
      endif
      call effective_radius(ws_temp(:,c), ws_l_qc(:,c), ws_nc(:,c), ws_ilamc(:,c), ws_l_qi(:,c), ws_ilami(:,c), &
          ws_l_qs(:,c), ws_rs(:,c), &
        re_cloud1d, re_ice1d, re_snow1d)
    endif
  end subroutine tempo_main_finalize



  subroutine aerosol_check_and_update(nz, rho, has_nwfa1d, nwfa1d, has_nifa1d, nifa1d, &
    nwfa, nifa, nwfaten, nifaten, dt)
    !$acc routine vector
    !! sets aerosol number concentrations and checks bounds
    !! (has_nwfa1d/has_nifa1d replace optional nwfa1d/nifa1d, which are read only when
    !! their flag is set: an absent optional argument to a routine vector traps on the
    !! device with nvfortran)
    use module_mp_tempo_params, only : nwfa_default, aero_max, nifa_default
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt
    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(inout) :: nwfa, nifa, nwfaten, nifaten
    logical, intent(in) :: has_nwfa1d, has_nifa1d
    real(wp), dimension(nz), intent(in) :: nwfa1d, nifa1d
    integer :: k

    !$acc loop vector
    do k = 1, nz
      if (has_nwfa1d) then
        nwfa(k) = (nwfa1d(k)+nwfaten(k)*dt)*rho(k)
      endif 
      if (has_nifa1d) then
        nifa(k) = (nifa1d(k)+nifaten(k)*dt)*rho(k)
      endif
      nwfa(k) = max(nwfa_default*rho(k), min(aero_max*rho(k), nwfa(k)))
      nifa(k) = max(nifa_default*rho(k), min(aero_max*rho(k), nifa(k)))
    enddo 
  end subroutine aerosol_check_and_update


  subroutine cloud_check_and_update_col(nz, rho, l_qc, qc1d, has_nc1d, nc1d, ncsave, rc, nc, &
    qcten, ncten, ilamc, mvd_c, dt, odt)
    !$acc routine vector
    !! computes cloud water contents, ilamc, and mvd_c and checks bounds
    !! (has_nc1d replaces an optional nc1d, which is used only when it is set: an absent
    !! optional argument to a routine vector traps on the device with nvfortran;
    !! ncsave is the cloud number used without nc1d)
    use module_mp_tempo_params, only : r1, nt_c_max, nt_c_min, nu_c_scale, &
      am_r, bm_r, cce, ccg, d0c, d0r, ocg1, ocg2, obmr, nt_c_l, d0r, nt_c_l
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(inout) :: qc1d, qcten, ncten, rc, nc
    real(wp), dimension(nz), intent(out) :: mvd_c
    real(dp), dimension(nz), intent(out) :: ilamc
    logical, intent(in) :: has_nc1d
    real(wp), dimension(nz), intent(inout) :: nc1d
    real(wp), dimension(nz), intent(in) :: ncsave
    logical, dimension(nz), intent(inout) :: l_qc
    integer :: k, nu_c
    real(dp) :: lamc, xdc
    logical :: hit_limit

    !$acc loop vector private(nu_c, lamc, xdc, hit_limit)
    do k = 1, nz
      hit_limit = .false.
      if (qc1d(k)+qcten(k)*dt > r1) then
        l_qc(k) = .true.
        ! update mass
        rc(k) = (qc1d(k)+qcten(k)*dt)*rho(k)
        qc1d(k) = qc1d(k)+qcten(k)*dt

        ! update number
        if (has_nc1d) then
          nc(k) = max(nt_c_min, (nc1d(k)+ncten(k)*dt)*rho(k))
          
          ! number check
          if (nc(k) <= nt_c_min) then
            hit_limit = .true.
            nc(k) = nt_c_min
          endif 
          if (nc(k) > nt_c_max) then
            hit_limit = .true.
            nc(k) = nt_c_max
          endif 
        
          ! size check
          nu_c = get_nuc(nc(k))
          lamc = (nc(k)*am_r*ccg(2,nu_c)*ocg1(nu_c)/rc(k))**obmr
          xdc = (bm_r + nu_c + 1._dp) / lamc
          if (xdc < d0c) then
            lamc = cce(2,nu_c)/d0c
            hit_limit = .true.
          elseif (xdc > d0r*2._dp) then
            lamc = cce(2,nu_c)/(d0r*2._dp)
            hit_limit = .true.
          endif
          ! update number to be consistent with lamc
          nc(k) = ccg(1,nu_c)*ocg2(nu_c)*rc(k) / am_r*lamc**bm_r

          if (hit_limit) ncten(k) = (nc(k)/rho(k) - nc1d(k)) * odt
          nc1d(k) = max(nt_c_min/rho(k), &
            min(real(ccg(1,nu_c)*ocg2(nu_c)*qc1d(k)/am_r*lamc**bm_r, kind=wp), nt_c_max/rho(k)))
        else
          nc(k) = ncsave(k)
        endif
        nu_c = get_nuc(nc(k))
        lamc = (nc(k)*am_r*ccg(2,nu_c)*ocg1(nu_c)/rc(k))**obmr
        ilamc(k) = 1._dp / lamc
        mvd_c(k) = max(min(real((3.0_wp + nu_c + 0.672_wp) * ilamc(k), kind=wp), d0r), d0c)
      else
        l_qc(k) = .false.
        rc(k) = r1
        nc(k) = nt_c_min
        mvd_c(k) = d0c
        ilamc(k) = 0._dp
        qcten(k) = -qc1d(k) * odt
        qc1d(k) = 0.0_wp
        if (has_nc1d) then
          ncten(k) = -nc1d(k) * odt
          nc1d(k) = 0.0_wp
        endif 
      endif
    enddo
  end subroutine cloud_check_and_update_col


  subroutine cloud_check_and_update(rho, l_qc, qc1d, nc1d, ncsave, rc, nc, &
    qcten, ncten, ilamc, mvd_c, dt, odt)
    !! computes cloud water contents, ilamc, and mvd_c and checks bounds: v3.1.2 interface,
    !! kept for external callers (FV3); calls cloud_check_and_update_col
    use module_mp_tempo_params, only : nt_c_l

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qc1d, qcten, ncten, rc, nc
    real(wp), dimension(:), intent(out) :: mvd_c
    real(dp), dimension(:), intent(out) :: ilamc
    real(wp), dimension(:), intent(inout), optional :: nc1d, ncsave
    logical, dimension(:), intent(inout) :: l_qc
    real(wp), dimension(size(qc1d)) :: nc1d_x, ncsave_x

    if (present(nc1d)) nc1d_x = nc1d
    if (present(ncsave)) then
      ncsave_x = ncsave
    else
      ncsave_x = nt_c_l
    endif
    call cloud_check_and_update_col(size(qc1d), rho, l_qc, qc1d, present(nc1d), nc1d_x, ncsave_x, rc, nc, &
      qcten, ncten, ilamc, mvd_c, dt, odt)
    if (present(nc1d)) nc1d = nc1d_x
  end subroutine cloud_check_and_update


  subroutine rain_check_and_update(nz, rho, l_qr, qr1d, nr1d, rr, nr, &
      qrten, nrten, ilamr, mvd_r, dt, odt)
    !$acc routine vector
    !! computes rain water contents, ilamr, and mvd_r and checks bounds
    use module_mp_tempo_params, only : r1, r2, mu_r, crg, &
      am_r, bm_r, obmr, d0r, d0r_max, org2, org3, rho_g
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(inout) :: qr1d, nr1d, qrten, nrten, rr, nr
    real(wp), dimension(nz), intent(out) :: mvd_r
    real(dp), dimension(nz), intent(out) :: ilamr
    logical, dimension(nz), intent(inout) :: l_qr
    integer :: k
    real(dp) :: lamr
    logical :: hit_limit

    !$acc loop vector private(lamr, hit_limit)
    do k = 1, nz
      hit_limit = .false.
      if (qr1d(k)+qrten(k)*dt > r1) then
        l_qr(k) = .true.
        ! update mass
        rr(k) = (qr1d(k)+qrten(k)*dt)*rho(k)
        qr1d(k) = qr1d(k)+qrten(k)*dt

        ! update number
        nr(k) = max(r2, (nr1d(k)+nrten(k)*dt)*rho(k))

        ! number check
        if (nr(k) <= r2) then
          hit_limit = .true.
          mvd_r(k) = 1.0e-3_wp
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          nr(k) = crg(2)*org3*rr(k)*lamr**bm_r / am_r
        endif
        
        ! size check
        lamr = (am_r*crg(3)*org2*nr(k)/rr(k))**obmr
        mvd_r(k) = (3.0_wp + mu_r + 0.672_wp) / lamr
        if (mvd_r(k) > d0r_max) then
          hit_limit = .true.
          mvd_r(k) = d0r_max
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          nr(k) = crg(2)*org3*rr(k)*lamr**bm_r / am_r
        elseif (mvd_r(k) < d0r*0.75_wp) then
          hit_limit = .true.
          mvd_r(k) = d0r*0.75_wp
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          nr(k) = crg(2)*org3*rr(k)*lamr**bm_r / am_r
        endif
        ! update number to be consistent with lamc
        if (hit_limit) nrten(k) = (nr(k)/rho(k) - nr1d(k))*odt
        nr1d(k) = crg(2)*org3*qr1d(k)*lamr**bm_r / am_r
        ilamr(k) = 1._dp / lamr
      else
        l_qr(k) = .false.
        rr(k) = r1
        nr(k) = r2
        mvd_r(k) = d0r
        ilamr(k) = 0._dp
        qrten(k) = -qr1d(k) * odt
        nrten(k) = -nr1d(k) * odt
        qr1d(k) = 0.0_wp
        nr1d(k) = 0.0_wp
      endif
    enddo
  end subroutine rain_check_and_update


 subroutine ice_check_and_update_col(nz, rho, l_qi, qi1d, ni1d, ri, ni, &
      qiten, niten, ilami, dt, odt)
    !$acc routine vector
    !! computes ice contents, ilami and checks bounds
    use module_mp_tempo_params, only : max_ni, r1, r2, cie, cig, &
      mu_i, am_i, bm_i, oig1, oig2, obmi , d0s
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(inout) :: qi1d, ni1d, qiten, niten, ri, ni
    real(dp), dimension(nz), intent(out) :: ilami
    logical, dimension(nz), intent(inout) :: l_qi
    integer :: k
    real(dp) :: lami, xdi
    logical :: hit_limit

    !$acc loop vector private(lami, xdi, hit_limit)
    do k = 1, nz
      hit_limit = .false.
      if (qi1d(k)+qiten(k)*dt > r1) then
        l_qi(k) = .true.
        !update mass
        ri(k) = (qi1d(k)+qiten(k)*dt)*rho(k)
        qi1d(k) = qi1d(k)+qiten(k)*dt

        !update number
        ni(k) = max(r2, (ni1d(k)+niten(k)*dt)*rho(k))
    
        ! check number
        if (ni(k) <= r2) then
          hit_limit = .true.
          lami = cie(2)/5.e-6_dp
          ni(k) = min(max_ni, real(cig(1)*oig2*ri(k)/am_i*lami**bm_i, kind=wp))
        endif

        ! check size
        lami = (am_i*cig(2)*oig1*ni(k)/ri(k))**obmi
        xdi = (bm_i + mu_i + 1._dp) / lami
        if (xdi < 5.e-6_dp) then
          hit_limit = .true.
          lami = cie(2)/5.e-6_dp
          ni(k) = min(max_ni, real(cig(1)*oig2*ri(k)/am_i*lami**bm_i, kind=wp))
        elseif (xdi > d0s) then
          hit_limit = .true.
          lami = cie(2)/d0s
          ni(k) = cig(1)*oig2*ri(k)/am_i*lami**bm_i
        endif
        
        if (hit_limit) niten(k) = (ni(k)/rho(k) - ni1d(k))*odt
        ni1d(k) = max(r2/rho(k), &
          min(real(cig(1)*oig2*qi1d(k)/am_i*lami**bm_i, kind=wp), max_ni/rho(k)))
        ilami(k) = 1._dp / lami
      else
        l_qi(k) = .false.
        ri(k) = r1
        ni(k) = r2
        ilami(k) = 0._dp
        qiten(k) = -qi1d(k) * odt
        niten(k) = -ni1d(k) * odt
        qi1d(k) = 0.0_wp
        ni1d(k) = 0.0_wp
      endif
    enddo
  end subroutine ice_check_and_update_col


 subroutine ice_check_and_update(rho, l_qi, qi1d, ni1d, ri, ni, &
      qiten, niten, ilami, dt, odt)
    !! computes ice contents, ilami and checks bounds: v3.1.2 interface, kept for external
    !! callers (FV3); calls ice_check_and_update_col
    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qi1d, ni1d, qiten, niten, ri, ni
    real(dp), dimension(:), intent(out) :: ilami
    logical, dimension(:), intent(inout) :: l_qi

    call ice_check_and_update_col(size(qi1d), rho, l_qi, qi1d, ni1d, ri, ni, qiten, niten, &
      ilami, dt, odt)
  end subroutine ice_check_and_update


  subroutine snow_check_and_update_col(nz, rho, l_qs, qs1d, rs, qsten, dt, odt)
    !$acc routine vector
    !! computes snow mass
    use module_mp_tempo_params, only : max_ni, r1, r2
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(inout) :: qs1d, rs, qsten
    logical, dimension(nz), intent(inout) :: l_qs
    integer :: k

    !$acc loop vector
    do k = 1, nz
      if (qs1d(k)+qsten(k)*dt > r1) then
        l_qs(k) = .true.
        ! update mass
        rs(k) = (qs1d(k)+qsten(k)*dt)*rho(k)
        qs1d(k) = qs1d(k)+qsten(k)*dt
      else
        l_qs(k) = .false.
        rs(k) = r1
        qsten(k) = -qs1d(k) * odt
        qs1d(k) = 0.0_wp
      endif
    enddo 
  end subroutine snow_check_and_update_col


  subroutine snow_check_and_update(rho, l_qs, qs1d, rs, qsten, dt, odt)
    !! computes snow mass: v3.1.2 interface, kept for external callers (FV3); calls
    !! snow_check_and_update_col
    real(wp), intent(in) :: dt, odt
    real(wp), dimension(:), intent(in) :: rho
    real(wp), dimension(:), intent(inout) :: qs1d, rs, qsten
    logical, dimension(:), intent(inout) :: l_qs

    call snow_check_and_update_col(size(qs1d), rho, l_qs, qs1d, rs, qsten, dt, odt)
  end subroutine snow_check_and_update


 subroutine graupel_check_and_update(nz, rho, l_qg, qg1d, has_hail, ng1d, qb1d, rg, ng, rb, &
      idx, qgten, ngten, qbten, ilamg, mvd_g, dt, odt)
    !$acc routine vector
    !! computes graupel contents, ilamg, and mvd_g and checks bounds
    !! (has_hail replaces optional ng1d and qb1d, which are used only when it is set: an
    !! absent optional argument to a routine vector traps on the device with nvfortran)
    use module_mp_tempo_params, only : r1, r2, nrhg, rho_g, mu_g, &
      am_g, bm_g, ogg3, cgg, ogg2, obmg, d0r, idx_bg1, gonv_max, &
      gonv_min, oge1, ogg1, d0g, meters3_to_liters
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt    
    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(inout) :: qg1d, qgten, rg, ng, rb, ngten, qbten
    logical, intent(in) :: has_hail
    real(wp), dimension(nz), intent(inout) :: ng1d, qb1d
    real(dp), dimension(nz), intent(out) :: ilamg
    real(wp), dimension(nz), intent(out) :: mvd_g
    logical, dimension(nz), intent(inout) :: l_qg
    integer, dimension(nz), intent(inout) :: idx
    integer :: k
    real(dp) :: lamg, ygra1, zans1, n0_exp, lam_exp
    real(wp) :: vol_max
    logical :: hit_limit

    !$acc loop vector private(lamg, ygra1, zans1, n0_exp, lam_exp, hit_limit, vol_max)
    do k = 1, nz
      hit_limit = .false.
      if (qg1d(k)+qgten(k)*dt > r1) then
        l_qg(k) = .true.
        !update mass
        rg(k) = (qg1d(k)+qgten(k)*dt)*rho(k)
        qg1d(k) = qg1d(k)+qgten(k)*dt

        !update number and density
        if (has_hail) then
          ng(k) = max(r2, (ng1d(k)+ngten(k)*dt)*rho(k))
          ! qb1d is L/kg and rb is L/m^3
          ! density bin: nint(density/100)+1. A volume clamped at the lowest density
          ! (rho_g(1) = 50) gives exactly 0.5 in exact arithmetic, a tie that rounding
          ! decides either way (CPU and GPU differed): it gets bin 1, the density it has.
          vol_max = rg(k)*meters3_to_liters/rho_g(1)
          rb(k) = min(max(rg(k)*meters3_to_liters/rho_g(nrhg), &
            (qb1d(k)+qbten(k)*dt)*rho(k)), vol_max)
          if (rb(k) >= vol_max) then
            idx(k) = 1
          else
            idx(k) = max(1, min(nint(10._wp*rg(k)/rb(k))+1, nrhg))
          endif

          ! check number
          if (ng(k) <= r2) then
            hit_limit = .true.
            mvd_g(k) = 1.5e-3_wp
            lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g(k)
            ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          endif

          ! check size
          lamg = (am_g(idx(k))*cgg(3,1)*ogg2*ng(k)/rg(k))**obmg
          mvd_g(k) = (3.0_wp + mu_g + 0.672_wp) / lamg
          if (mvd_g(k) > 25.4e-3_wp) then
            hit_limit = .true.
            mvd_g(k) = 25.4e-3_wp
            lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g(k)
            ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          elseif (mvd_g(k) < d0r) then
            hit_limit = .true.
            mvd_g(k) = d0r
            lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g(k)
            ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          endif

          if (hit_limit) ngten(k) = (ng(k)/rho(k) - ng1d(k)) * odt
          ng1d(k) = cgg(2,1)*ogg3*qg1d(k)*lamg**bm_g / am_g(idx(k))
          ! density bin as above: a volume clamped at the lowest density gets bin 1
          vol_max = meters3_to_liters*qg1d(k)/rho_g(1)
          qb1d(k) = min(max(qg1d(k)*meters3_to_liters/rho_g(nrhg), &
            qb1d(k)+qbten(k)*dt), vol_max)
          if (qb1d(k) >= vol_max) then
            idx(k) = 1
          else
            idx(k) = max(1, min(nint(10._wp*qg1d(k)/qb1d(k))+1, nrhg))
          endif
        else
          idx(k) = idx_bg1
          ygra1 = log10(max(1.e-9_dp, real(rg(k), kind=dp)))
          zans1 = 3.4_dp + 2._dp/7._dp*(ygra1+8._dp)
          n0_exp = max(gonv_min, min(10._dp**(zans1), gonv_max))
          lam_exp = (n0_exp*am_g(idx(k))*cgg(1,1)/rg(k))**oge1
          lamg = lam_exp * (cgg(3,1)*ogg2*ogg1)**obmg
          ng(k) = cgg(2,1)*ogg3*rg(k)*lamg**bm_g / am_g(idx(k))
          rb(k) = meters3_to_liters*rg(k)/rho_g(idx(k))
        endif
        ilamg(k) = 1._dp / lamg
        mvd_g(k) = (3.0_wp + mu_g + 0.672_wp) * ilamg(k)
      else
        l_qg(k) = .false.
        rg(k) = r1
        ng(k) = r2
        mvd_g(k) = d0g
        ilamg(k) = 0._dp
        idx(k) = idx_bg1
        rb(k) = meters3_to_liters*r1/rho_g(idx(k))
        qgten(k) = -qg1d(k) * odt
        qg1d(k) = 0.0_wp
        if (has_hail) then
          ngten(k) = -ng1d(k) * odt
          qbten(k) = -qb1d(k) * odt
          ng1d(k) = 0.0_wp
          qb1d(k) = 0.0_wp
        endif 
      endif
    enddo 
  end subroutine graupel_check_and_update


  subroutine graupel_init(nz, rho, qg1d, ng1d, qb1d)
    !$acc routine seq
    !! initializes graupel number and volume if both are zero
    !! and hail-aware = true
    use module_mp_tempo_params, only : r1, meters3_to_liters, &
      idx_bg1, am_g, bm_g, mu_g, ogg3, cgg
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), dimension(nz), intent(in) :: rho
    real(wp), dimension(nz), intent(in) :: qg1d
    real(wp), dimension(nz), intent(inout) :: ng1d, qb1d
    integer :: k, idx
    real(dp) :: lamg
    real(wp) :: mvd_g, rg, ng, rb

    do k = 1, nz
      if (qg1d(k) > r1) then
        rg = qg1d(k)*rho(k)
        rb = rg*meters3_to_liters/rho_g(idx_bg1)
        idx = max(1, min(nint(10._wp*rg/rb)+1, nrhg))
        mvd_g = 5.e-3_wp
        lamg = (3.0_dp + mu_g + 0.672_dp) / mvd_g
        ng = cgg(2,1)*ogg3*rg*lamg**bm_g / am_g(idx)
        ng1d(k) = ng/rho(k)
        qb1d(k) = rb/rho(k)
      endif
    enddo 
  end subroutine graupel_init


  subroutine thermo_vars(nz, qv, temp, pres, rho, rhof, rhof2, qvs, delqvs, qvsi, &
    satw, sati, ssatw, ssati, diffu, visco, vsc2, ocp, lvap, tcond, lvt2, &
    supersaturated)
    !$acc routine vector
    !! computes thermodynamic variables
    use module_mp_tempo_params, only : t0, rho_not, eps, cp, lvap0, orv
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), dimension(nz), intent(in) :: qv, temp, pres, rho
    real(wp), dimension(nz), intent(out) :: rhof, rhof2, qvs, &
      delqvs, qvsi, satw, sati, ssatw, ssati, diffu, visco, vsc2, &
      ocp, lvap, tcond, lvt2
    logical, intent(inout) :: supersaturated
    integer :: k
    real(wp) :: tempc, otemp
    logical :: any_ssati !! local reduction variable for supersaturated

    any_ssati = .false.
    !$acc loop vector private(tempc, otemp) reduction(.or.:any_ssati)
    do k = 1, nz
      otemp = 1._wp / temp(k)
      tempc = temp(k) - t0
      rhof(k) = sqrt(rho_not/rho(k))
      rhof2(k) = sqrt(rhof(k))
      qvs(k) = calc_rslf(pres(k), temp(k))
      delqvs(k) = max(0._wp, calc_rslf(pres(k), t0)-qv(k))
      if (tempc <= 0._wp) then
        qvsi(k) = calc_rsif(pres(k), temp(k))
      else
        qvsi(k) = qvs(k)
      endif
      satw(k) = qv(k)/qvs(k)
      sati(k) = qv(k)/qvsi(k)
      ssatw(k) = satw(k) - 1._wp
      ssati(k) = sati(k) - 1._wp
      if (abs(ssatw(k)) < eps) ssatw(k) = 0._wp
      if (abs(ssati(k)) < eps) ssati(k) = 0._wp
      if (ssati(k) > 0._wp) any_ssati = .true.
      diffu(k) = 2.11e-5_wp*(temp(k)/t0)**1.94_wp * (101325._wp/pres(k))
      if (tempc >= 0._wp) then
        visco(k) = (1.718_wp+0.0049_wp*tempc)*1.0e-5_wp
      else
        visco(k) = (1.718_wp+0.0049_wp*tempc-1.2e-5_wp*tempc*tempc)*1.0e-5_wp
      endif
      ocp(k) = 1._wp/(cp*(1._wp+0.887_wp*qv(k)))
      vsc2(k) = sqrt(rho(k)/visco(k))
      lvap(k) = lvap0 + (2106.0_wp - 4218.0_wp)*tempc
      tcond(k) = (5.69_wp + 0.0168_wp*tempc)*1.0e-5_wp * 418.936_wp
      lvt2(k) = lvap(k)*lvap(k)*ocp(k)*orv*otemp*otemp
    enddo
    supersaturated = any_ssati
  end subroutine thermo_vars


  subroutine check_over_depletion(nz, rho, temp, qvsi, qv, l_qc, rc, l_qi, ri, &
    l_qr, rr, l_qs, rs, l_qg, rg, tend, odt)
    !$acc routine vector
    !! check to ensure that loss terms don't over-deplete a category and
    !! adjusts tendencies if needed
    use module_mp_tempo_params, only : eps, rho_i, t0, meters3_to_liters
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    logical, dimension(nz), intent(in) :: l_qc, l_qi, l_qr, l_qs, l_qg
    real(wp), dimension(nz), intent(in) :: rho, temp, qvsi, qv, rc, ri, rr, rs, rg
    real(wp) :: sump, rate_max, ratio
    integer :: k

    !$acc loop vector private(sump, rate_max, ratio)
    do k = 1, nz
      ! losses to vapor include, deposition nucleation; ice, snow, and graupel
      ! depositional growth; Koop nucleation
      sump = tend(k, i_pri_inu) + tend(k, i_pri_ide) + tend(k, i_prs_ide) + &
        tend(k, i_prs_sde) + tend(k, i_prg_gde) + tend(k, i_pri_iha)
      rate_max = (qv(k)-qvsi(k))*rho(k)*odt*0.999_wp
      if ((sump > eps .and. sump > rate_max) .or. &
        (sump < -eps .and. sump < rate_max)) then
        ratio = rate_max/sump
        tend(k, i_pri_inu) = tend(k, i_pri_inu) * ratio
        tend(k, i_pri_ide) = tend(k, i_pri_ide) * ratio
        tend(k, i_pni_ide) = tend(k, i_pni_ide) * ratio ! scales with pri_ide
        tend(k, i_prs_ide) = tend(k, i_prs_ide) * ratio
        tend(k, i_prs_sde) = tend(k, i_prs_sde) * ratio
        tend(k, i_prg_gde) = tend(k, i_prg_gde) * ratio
        tend(k, i_pri_iha) = tend(k, i_pri_iha) * ratio
      endif

      ! losses to cloud water include conversion to rain;
      ! freezing; collection by rain, snow, and graupel.
      sump = -tend(k, i_prr_wau) - tend(k, i_pri_wfz) - tend(k, i_prr_rcw) - &
        tend(k, i_prs_scw) - tend(k, i_prg_scw) - tend(k, i_prg_gcw)
      rate_max = -rc(k)*odt
      if (l_qc(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend(k, i_prr_wau) = tend(k, i_prr_wau) * ratio
          tend(k, i_pri_wfz) = tend(k, i_pri_wfz) * ratio
          tend(k, i_prr_rcw) = tend(k, i_prr_rcw) * ratio
          tend(k, i_prs_scw) = tend(k, i_prs_scw) * ratio
          tend(k, i_prg_scw) = tend(k, i_prg_scw) * ratio
          tend(k, i_prg_gcw) = tend(k, i_prg_gcw) * ratio
        endif
      endif 

      ! losses to cloud ice include sublimation; conversion to snow;
      ! collection by snow and rain
      sump = tend(k, i_pri_ide) - tend(k, i_prs_iau) - tend(k, i_prs_sci) - tend(k, i_pri_rci)
      rate_max = -ri(k)*odt
      if (l_qi(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend(k, i_pri_ide) = tend(k, i_pri_ide) * ratio
          tend(k, i_prs_iau) = tend(k, i_prs_iau) * ratio
          tend(k, i_prs_sci) = tend(k, i_prs_sci) * ratio
          tend(k, i_pri_rci) = tend(k, i_pri_rci) * ratio
        endif
      endif 

      ! losses to rain include freezing; collection by ice, snow, and graupel
      ! resulting in freezing
      sump = -tend(k, i_prg_rfz) - tend(k, i_pri_rfz) - tend(k, i_prr_rci) + &
        tend(k, i_prr_rcs) + tend(k, i_prr_rcg)
      rate_max = -rr(k)*odt
      if (l_qr(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend(k, i_prg_rfz) = tend(k, i_prg_rfz) * ratio
          tend(k, i_pbg_rfz) = tend(k, i_pbg_rfz) * ratio ! scales with prg_rfz
          tend(k, i_pri_rfz) = tend(k, i_pri_rfz) * ratio
          tend(k, i_prr_rci) = tend(k, i_prr_rci) * ratio
          tend(k, i_prr_rcs) = tend(k, i_prr_rcs) * ratio
          tend(k, i_prr_rcg) = tend(k, i_prr_rcg) * ratio
        endif
      endif

      ! losses to snow include sublimation; melting; collection by rain; 
      ! rime splintering
      sump = tend(k, i_prs_sde) - tend(k, i_prs_ihm) - tend(k, i_prr_sml) + &
        tend(k, i_prs_rcs)
      rate_max = -rs(k)*odt
      if (l_qs(k)) then 
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend(k, i_prs_sde) = tend(k, i_prs_sde) * ratio
          tend(k, i_prs_ihm) = tend(k, i_prs_ihm) * ratio
          tend(k, i_prr_sml) = tend(k, i_prr_sml) * ratio
          tend(k, i_prs_rcs) = tend(k, i_prs_rcs) * ratio
        endif
      endif

      ! losses to graupel include sublimation; melting; rime splintering; 
      ! collection by rain
      sump = tend(k, i_prg_gde) - tend(k, i_prg_ihm) - tend(k, i_prr_gml) + tend(k, i_prg_rcg)
      rate_max = -rg(k)*odt
      if (l_qg(k)) then
        if (sump < rate_max) then
          ratio = rate_max/sump
          tend(k, i_prg_gde) = tend(k, i_prg_gde) * ratio
          tend(k, i_prg_ihm) = tend(k, i_prg_ihm) * ratio
          tend(k, i_prr_gml) = tend(k, i_prr_gml) * ratio
          tend(k, i_prg_rcg) = tend(k, i_prg_rcg) * ratio
          tend(k, i_pbg_rcg) = tend(k, i_pbg_rcg) * ratio ! scales with prg_rcg
        endif
      endif 

      ! updates after adjustments
      ! reset sum of rime splintering
      tend(k, i_pri_ihm) = tend(k, i_prs_ihm) + tend(k, i_prg_ihm)
      ! reset total rain-graupel collection amount if reduced
      ratio = min(abs(tend(k, i_prr_rcg)), abs(tend(k, i_prg_rcg)))
      tend(k, i_prr_rcg) = ratio * sign(1.0_dp, tend(k, i_prr_rcg))
      tend(k, i_prg_rcg) = -tend(k, i_prr_rcg)
      tend(k, i_pbg_rcg) = meters3_to_liters*tend(k, i_prg_rcg)/rho_i ! scale density change
      ! reset total rain-snow collection amount if reduced
      if (temp(k) > t0) then
        ratio = min(abs(tend(k, i_prr_rcs)), abs(tend(k, i_prs_rcs)))
        tend(k, i_prr_rcs) = ratio * sign(1.0_dp, tend(k, i_prr_rcs))
        tend(k, i_prs_rcs) = -tend(k, i_prr_rcs)
      endif
    enddo
  end subroutine check_over_depletion


  subroutine sum_tendencies(nz, rho, temp, idx, lvap, ocp, tend, tten, qvten, qcten, &
    ncten, qiten, niten, qsten, qrten, nrten, qgten, ngten, qbten)
    !$acc routine vector
    !! sums tendencies for each hydrometeor category and temperature and moisture
    use module_mp_tempo_params, only : lsub, rho_g, t0, lfus, meters3_to_liters
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(dp), dimension(nz, n_tend), intent(in) :: tend
    real(wp), dimension(nz), intent(in) :: rho, temp, lvap, ocp
    integer, dimension(nz), intent(in) :: idx
    real(wp), dimension(nz), intent(inout) :: qvten, qcten, ncten, qiten, niten, &
      qsten, qrten, nrten, qgten, ngten, qbten, tten
    real(wp) :: orho, lfus2
    integer :: k

    ! One loop per tendency (was one loop for all twelve): many rates enter several sums,
    ! so the single loop kept them all live and spilled -- 38% of the apply-tendencies
    ! kernel's local-memory traffic (c36n). Each sum is the same expression in the same
    ! order; the tendencies are independent of each other.
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qvten(k) = qvten(k) + (-tend(k, i_pri_inu) - tend(k, i_pri_iha) - tend(k, i_pri_ide) - &
        tend(k, i_prs_ide) - tend(k, i_prs_sde) - tend(k, i_prg_gde)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qcten(k) = qcten(k) + (-tend(k, i_prr_wau) - tend(k, i_pri_wfz) - tend(k, i_prr_rcw) - &
        tend(k, i_prs_scw) - tend(k, i_prg_scw) - tend(k, i_prg_gcw)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      ncten(k) = ncten(k) + (-tend(k, i_pnc_wau) - tend(k, i_pnc_rcw) - tend(k, i_pni_wfz) - &
        tend(k, i_pnc_scw) - tend(k, i_pnc_gcw)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qiten(k) = qiten(k) + (tend(k, i_pri_inu) + tend(k, i_pri_iha) + tend(k, i_pri_ihm) + &
        tend(k, i_pri_wfz) + tend(k, i_pri_rfz) + tend(k, i_pri_ide) - tend(k, i_prs_iau) - &
        tend(k, i_prs_sci) - tend(k, i_pri_rci)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      niten(k) = niten(k) + (tend(k, i_pni_inu) + tend(k, i_pni_iha) + tend(k, i_pni_ihm) + &
        tend(k, i_pni_wfz) + tend(k, i_pni_rfz) + tend(k, i_pni_ide) - tend(k, i_pni_iau) - &
        tend(k, i_pni_sci) - tend(k, i_pni_rci)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qrten(k) = qrten(k) + (tend(k, i_prr_wau) + tend(k, i_prr_rcw) + tend(k, i_prr_sml) + &
        tend(k, i_prr_gml) + tend(k, i_prr_rcs) + tend(k, i_prr_rcg) - tend(k, i_prg_rfz) - &
        tend(k, i_pri_rfz) - tend(k, i_prr_rci)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      nrten(k) = nrten(k) + (tend(k, i_pnr_wau) + tend(k, i_pnr_sml) + tend(k, i_pnr_gml) - &
        (tend(k, i_pnr_rfz) + tend(k, i_pnr_rcr) + tend(k, i_pnr_rcg) + tend(k, i_pnr_rcs) + &
        tend(k, i_pnr_rci) + tend(k, i_pni_rfz))) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qsten(k) = qsten(k) + (tend(k, i_prs_iau) + tend(k, i_prs_sde) + tend(k, i_prs_sci) + &
        tend(k, i_prs_scw) + tend(k, i_prs_rcs) + tend(k, i_prs_ide) - tend(k, i_prs_ihm) - &
        tend(k, i_prr_sml)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qgten(k) = qgten(k) + (tend(k, i_prg_scw) + tend(k, i_prg_rfz) + tend(k, i_prg_gde) + &
        tend(k, i_prg_rcg) + tend(k, i_prg_gcw) + tend(k, i_prg_rci) + tend(k, i_prg_rcs) - &
        tend(k, i_prg_ihm) - tend(k, i_prr_gml)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      ngten(k) = ngten(k) + (tend(k, i_png_scw) + tend(k, i_png_rfz) - tend(k, i_png_rcg) + &
        tend(k, i_png_rci) + tend(k, i_png_rcs) + tend(k, i_png_gde) - tend(k, i_pnr_gml)) * orho
    enddo
    !$acc loop vector private(orho)
    do k = 1, nz
      orho = 1./rho(k)
      qbten(k) = qbten(k) + (tend(k, i_pbg_scw) + tend(k, i_pbg_rfz) + tend(k, i_pbg_gcw) + &
        tend(k, i_pbg_rci) + tend(k, i_pbg_rcs) + tend(k, i_pbg_rcg) + tend(k, i_pbg_sml) - &
        tend(k, i_pbg_gml) + meters3_to_liters * (tend(k, i_prg_gde) - tend(k, i_prg_ihm)) / rho_g(idx(k))) * orho
    enddo
    !$acc loop vector private(orho, lfus2)
    do k = 1, nz
      orho = 1./rho(k)
      lfus2 = lsub - lvap(k)
      if (temp(k) < t0) then
        tten(k) = tten(k) + &
          (lsub*ocp(k)*(tend(k, i_pri_inu) + tend(k, i_pri_ide) + &
          tend(k, i_prs_ide) + tend(k, i_prs_sde) + tend(k, i_prg_gde) + tend(k, i_pri_iha)) + &
          lfus2*ocp(k)*(tend(k, i_pri_wfz) + tend(k, i_pri_rfz) + tend(k, i_prg_rfz) + &
          tend(k, i_prs_scw) + tend(k, i_prg_scw) + tend(k, i_prg_gcw) + tend(k, i_prg_rcs) + &
          tend(k, i_prs_rcs) + tend(k, i_prr_rci) + tend(k, i_prg_rcg)))*orho
      else
        tten(k) = tten(k) + &
          (lfus*ocp(k)*(-tend(k, i_prr_sml) - tend(k, i_prr_gml) - &
          tend(k, i_prr_rcg) - tend(k, i_prr_rcs)) + &
          lsub*ocp(k)*(tend(k, i_prs_sde) + tend(k, i_prg_gde)))*orho
      endif
    enddo
  end subroutine sum_tendencies


  subroutine sedimentation(nz, xr, vt, dz1d, rho, xten, limit, steps, ktop_sedi, precip, dt, sed_r)
    !$acc routine vector
    !! computes sedimentation fluxes, adds fluxes to tendencies, and updates hydrometeor
    !! mass (and number and volume)
    use module_mp_tempo_params, only : low_limit_mass_for_precip
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt
    integer, intent(in) :: steps
    integer, intent(in), optional :: ktop_sedi
    real(wp), dimension(nz), intent(inout) :: xr, xten
    real(wp), dimension(nz), intent(in) :: dz1d, rho
    real(wp), dimension(nz), intent(in) :: vt
    real(wp), intent(in) :: limit
    real(wp), intent(inout), optional :: precip
    real(wp) :: odz, orho
    ! work array (size(xr)), passed in: an automatic array is a device-heap allocation per call
    real(wp), dimension(nz), intent(inout) :: sed_r
    integer :: k, ktop

    sed_r = 0._wp
    ktop = nz-1
    if (present(ktop_sedi)) ktop = ktop_sedi

    !$acc loop vector
    do k = nz, 1, -1
      sed_r(k) = vt(k)*xr(k)
    enddo
    k = nz
    odz = 1._wp/dz1d(k)
    orho = 1._wp/rho(k)
    xten(k) = xten(k) - sed_r(k)*odz*(1._wp/real(steps, kind=wp))*orho
    xr(k) = max(limit, xr(k) - sed_r(k)*odz*dt*(1._wp/real(steps, kind=wp)))

    ! each level reads only sed_r, computed above, so the levels are independent
    !$acc loop vector private(odz, orho)
    do k = ktop, 1, -1
      odz = 1._wp/dz1d(k)
      orho = 1._wp/rho(k)
      xten(k) = xten(k) + (sed_r(k+1)-sed_r(k))*odz*(1._wp/real(steps, kind=wp))*orho
      xr(k) = max(limit, xr(k) + (sed_r(k+1)-sed_r(k))*odz*dt*(1._wp/real(steps, kind=wp)))
    enddo

    if (present(precip)) then 
      if (xr(1) > low_limit_mass_for_precip) then
        precip = precip + sed_r(1)*dt*(1._wp/real(steps, kind=wp))
      endif 
    endif 
  end subroutine sedimentation


  subroutine semilagrangian_sedimentation(nz, dz1d, rho, xr, xten, vt, steps, limit, precip, dt, odt, &
    zi, wi, dza, qa, qmi, qpi, za, rr_save)
    !$acc routine vector
    !! semi-lagrangian sedimentation scheme from 
    !! [Juang and Hong (2010)](https://doi.org/10.1175/2009MWR3109.1)
    !!
    !! original author: hann-ming henry juang <henry.juang@noaa.gov>
    !! original implemented by: song-you hong

    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)
    real(wp), intent(in) :: dt, odt
    integer, intent(in) :: steps
    real(wp), intent(in) :: limit
    real(wp), dimension(nz), intent(in) :: dz1d, rho
    real(wp), dimension(nz), intent(inout) :: xr, xten
    real(wp), dimension(nz+1), intent(in) :: vt
    real(wp) :: fa1, fa2, con1, decfl, dip, dim, tl, th, tl2, th2, qqd, qqh, qql, zsum, qsum, &
      orho, dql, dqh
    ! work arrays (sizes size(dz1d)+1, +2 and size(dz1d)), passed in: an automatic array is a
    ! device-heap allocation per call
    ! interface heights (zi(1) = 0, zi(k+1) = zi(k) + dz1d(k)), computed by the caller
    real(wp), dimension(nz+1), intent(in) :: zi
    real(wp), dimension(nz+1), intent(inout) :: wi, dza, qa, qmi, qpi
    real(wp), dimension(nz+2), intent(inout) :: za
    real(wp), dimension(nz), intent(inout) :: rr_save
    real(wp), intent(out), optional :: precip
    integer :: k, kk, kb, kt, m, kb0, kt0, klim
    logical :: limit_wi, upward

    ! (GPU: the levels' independent loops vector; the CFL limiter (it reads the level
    ! above's limited wi) and the precipitation loop sequential. Each level of the remapping
    ! searches its source layers from the bottom: zi increases, so the first matching layer
    ! is the one the original search, resumed from the level below's, found. The net and
    ! accumulated precipitation flux profiles (net_flx, precip_flx) were never read and are
    ! not computed.)
    !$acc loop vector
    do k = 1, nz+1
      wi(k) = 0._wp
      dza(k) = 0._wp
      qa(k) = 0._wp
      qmi(k) = 0._wp
      qpi(k) = 0._wp
    enddo
    !$acc loop vector
    do k = 1, nz+2
      za(k) = 0._wp
    enddo
    !$acc loop vector
    do k = 1, nz
      rr_save(k) = xr(k)
    enddo

    ! 3rd order interpolation to get wi
    fa1 = 9._wp/16._wp
    fa2 = 1._wp/16._wp
    wi(1) = vt(1)
    wi(2) = 0.5_wp*(vt(2)+vt(1))
    !$acc loop vector
    do k = 3, nz-1
      wi(k) = fa1*(vt(k)+vt(k-1))-fa2*(vt(k+1)+vt(k-2))
    enddo
    wi(nz) = 0.5_wp*(vt(nz)+vt(nz-1))
    wi(nz+1) = vt(nz+1)

    !$acc loop vector
    do k = 2, nz
      if(vt(k) == 0._wp) wi(k) = vt(k-1)
    enddo

    ! diffusivity of wi
    ! con1 should be > 0 and < 1
    con1 = 0.05_wp
    ! the top-down pass changes wi(k) only where decfl > con1, and decfl at a level reads
    ! the level above's wi: if no level exceeds con1 with the unchanged wi, the pass changes
    ! nothing, so it runs only when one does
    limit_wi = .false.
    klim = 0
    !$acc loop vector private(decfl) reduction(.or.:limit_wi) reduction(max:klim)
    do k = nz, 1, -1
      decfl = (wi(k+1)-wi(k))*dt*(1._wp/real(steps, kind=wp))/dz1d(k)
      if(decfl > con1) then
        limit_wi = .true.
        klim = max(klim, k)
      endif
    enddo
    ! The pass is a true recurrence (a limited level's new wi usually limits the level below
    ! too, down the column: parallel passes to a fixed point needed as many passes as levels,
    ! 5x slower, c36n). Above the highest level that exceeds con1 with the unchanged wi
    ! (klim) nothing changes, so the sequential pass starts there.
    if (limit_wi) then
      !$acc loop seq
      do k = klim, 1, -1
        decfl = (wi(k+1)-wi(k))*dt*(1._wp/real(steps, kind=wp))/dz1d(k)
        if(decfl > con1) then
          wi(k) = wi(k+1) - con1*dz1d(k)*odt*real(steps, kind=wp)
        endif
      enddo
    endif
    ! compute arrival point
    upward = .false.
    !$acc loop vector reduction(.or.:upward)
    do k = 1, nz+1
      za(k) = zi(k) - wi(k)*dt*(1._wp/real(steps, kind=wp))
      if (za(k) > zi(k)) upward = .true.
    enddo
    za(nz+2) = zi(nz+1)
    !$acc loop vector
    do k = 1, nz+1
      dza(k) = za(k+1)-za(k)
    enddo

  ! computer deformation at arrival point
    !$acc loop vector
    do k = 1, nz
      qa(k) = xr(k)*dz1d(k)/dza(k)
    enddo
    qa(nz+1) = 0._wp

    ! estimate values at arrival cell interface with monotone
    !$acc loop vector private(dip, dim)
    do k = 2, nz
      dip=(qa(k+1)-qa(k))/(dza(k+1)+dza(k))
      dim=(qa(k)-qa(k-1))/(dza(k-1)+dza(k))
      if(dip*dim <= 0._wp) then
        qmi(k)=qa(k)
        qpi(k)=qa(k)
      else
        qpi(k)=qa(k)+0.5_wp*(dip+dim)*dza(k)
        qmi(k)=2._wp*qa(k)-qpi(k)
        if(qpi(k) > 0._wp .or. qmi(k) < 0._wp) then
          qpi(k) = qa(k)
          qmi(k) = qa(k)
        endif
      endif
    enddo
    qpi(1) = qa(1)
    qmi(1) = qa(1)
    qmi(nz+1) = qa(nz+1)
    qpi(nz+1) = qa(nz+1)

    ! interpolation to regular point
    ! the original loop exits at the first level with zi(k) >= za(nz+1); zi increases, so
    ! that is every level from there up: those levels are skipped
    ! Search starts: with no upward arrival (za(j) <= zi(j) for every j), za(kk+1) <=
    ! zi(kk+1) < zi(k) for kk <= k-2 and za(kk) <= zi(kk) < zi(k+1) for kk <= k, so the
    ! searches below can start at k-1 (kb) and k+1 (kt) and find the same layers;
    ! otherwise they start at 1, as the original
    !$acc loop vector private(kb, kt, kk, m, tl, th, tl2, th2, qqd, qqh, qql, dql, dqh, &
    !$acc   zsum, qsum, orho, kb0, kt0)
    do k = 1, nz
      if(zi(k) < za(nz+1)) then
        if (upward) then
          kb0 = 1
          kt0 = 1
        else
          kb0 = max(1, k-1)
          kt0 = k+1
        endif
        ! find kb and kt
        kb = 1
        !$acc loop seq
        find_kb : do kk = kb0, nz
          if(zi(k) <= za(kk+1)) then
            kb = kk
            exit find_kb
          endif
        enddo find_kb
        kt = 1
        !$acc loop seq
        find_kt : do kk = kt0, nz+2
          if(zi(k+1) <= za(kk)) then
            kt = kk
            exit find_kt
          endif
        enddo find_kt
        kt = kt - 1
        ! compute q with piecewise constant method

        if(kt == kb) then
          tl = (zi(k)-za(kb))/dza(kb)
          th = (zi(k+1)-za(kb))/dza(kb)
          tl2 = tl*tl
          th2 = th*th
          qqd = 0.5_wp*(qpi(kb)-qmi(kb))
          qqh = qqd*th2+qmi(kb)*th
          qql = qqd*tl2+qmi(kb)*tl
          xr(k) = (qqh-qql)/(th-tl)
        elseif(kt > kb) then
          tl = (zi(k)-za(kb))/dza(kb)
          tl2 = tl*tl
          qqd = 0.5_wp*(qpi(kb)-qmi(kb))
          qql = qqd*tl2+qmi(kb)*tl
          dql = qa(kb)-qql
          zsum = (1._wp-tl)*dza(kb)
          qsum = dql*dza(kb)
          if(kt-kb > 1) then
            !$acc loop seq
            do m = kb+1, kt-1
              zsum = zsum + dza(m)
              qsum = qsum + qa(m) * dza(m)
            enddo
          endif
          th = (zi(k+1)-za(kt))/dza(kt)
          th2 = th*th
          qqd = 0.5_wp*(qpi(kt)-qmi(kt))
          dqh = qqd*th2+qmi(kt)*th
          zsum = zsum + th*dza(kt)
          qsum = qsum + dqh*dza(kt)
          xr(k) = qsum/zsum
        endif
        orho = 1._wp / rho(k)
        xr(k) = max(xr(k), limit)
        xten(k) = xten(k) + (xr(k) - rr_save(k)) * &
          orho*odt
      endif
    enddo

    !$acc loop seq
    precip_loop: do k = 1, nz
      if(za(k) < 0._wp .and. za(k+1) <= 0.0_wp) then
        if (present(precip)) precip = precip + qa(k)*dza(k)
      elseif (za(k) < 0._wp .and. za(k+1) > 0._wp) then
        th = (0._wp-za(k))/dza(k)
        th2 = th*th
        qqd = 0.5_wp*(qpi(k)-qmi(k))
        qqh = qqd*th2+qmi(k)*th
        if (present(precip)) precip = precip + qqh*dza(k)
        exit precip_loop
      endif
    enddo precip_loop
  end subroutine semilagrangian_sedimentation


  subroutine rain_fallspeed(nz, rhof, l_qr, rr, ilamr, dz1d, vt, vtn, substeps_sedi, ktop_sedi, dt)
    !$acc routine vector
    !! calculates mass and number weighted fall speeds for rain
    !! and the substepping required and the top k-level of sedimentation
    !! (three passes, same values as the single top-down loop: see snow_fallspeed)
    use module_mp_tempo_params, only : crg, av_r, org3, fv_r, cre
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt
    real(wp), dimension(nz), intent(in) :: rhof, dz1d, rr
    real(dp), dimension(nz), intent(in) :: ilamr
    logical, dimension(nz), intent(in) :: l_qr
    real(wp), dimension(nz+1), intent(inout) :: vt, vtn
    ! not optional: an absent optional argument to a routine vector traps on the device
    integer, intent(out) :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt
    real(dp) :: lamr
    integer :: k, ktop, nsub

    !$acc loop vector private(lamr)
    do k = nz, 1, -1
      if (rr(k) > r1) then
        lamr = 1._dp / ilamr(k)
        vt(k) = rhof(k)*av_r*crg(6)*org3 * lamr**cre(3) *((lamr+fv_r)**(-cre(6)))
        vtn(k) = rhof(k)*av_r*crg(7)/crg(12) * lamr**cre(12)*((lamr+fv_r)**(-cre(7)))
      endif
    enddo
    !$acc loop seq
    do k = nz, 1, -1
      if (.not. (rr(k) > r1)) then
        vt(k) = vt(k+1)
        vtn(k) = vtn(k+1)
      endif
    enddo
    ktop = 1
    nsub = 1
    !$acc loop vector private(dz_by_vt) reduction(max:ktop, nsub)
    do k = nz, 1, -1
      if (max(vt(k), vtn(k)) > 1.e-3_wp) then
        ktop = max(ktop, k)
        dz_by_vt = dz1d(k) / (max(vt(k), vtn(k)))
        nsub = max(nsub, int(dt/dz_by_vt + 1._wp))
      endif
    enddo
    ktop_sedi = ktop
    substeps_sedi = nsub
    if (ktop_sedi == nz) ktop_sedi = nz-1
  end subroutine rain_fallspeed


  subroutine graupel_fallspeed(nz, rhof, rho, visco, l_qg, rg, rb, has_qb, idx, ilamg, &
      dz1d, vt, vtn, substeps_sedi, ktop_sedi, dt)
    !$acc routine vector
    !! calculates mass and number weighted fall speeds for graupel
    !! and the substepping required and the top k-level of sedimentation
    !! (GPU: the levels' fall speeds vector, the fill-down of levels without graupel
    !! sequential, substeps and top level as max reductions -- as rain_fallspeed. Was a
    !! routine seq: its powers ran on one lane, 9 % of the sedimentation kernel, c36n)
    use module_mp_tempo_params, only : nrhg, rho_g, av_g_old, bv_g_old, &
      cgg, t0, mu_g, ogg2, ogg3, a_coeff, b_coeff, meters3_to_liters, earth_gravity
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt    
    real(wp), dimension(nz), intent(in) :: rhof, rho, visco, dz1d, rg, rb
    !! hail-aware (the caller's qb1d present): graupel density from rg and rb
    logical, intent(in) :: has_qb
    real(dp), dimension(nz), intent(in) :: ilamg
    logical, dimension(nz), intent(in) :: l_qg
    integer, dimension(nz), intent(in) :: idx
    real(wp), dimension(nz+1), intent(inout) :: vt, vtn
    ! not optional: an absent optional argument to a routine vector traps on the device
    integer, intent(out) :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt, dens_g, afall, bfall
    integer :: k, ktop, nsub

    !$acc loop vector private(dens_g, afall, bfall)
    do k = nz, 1, -1
      if (rg(k) > r1) then
        if (has_qb) then
          dens_g = max(rho_g(1), min(meters3_to_liters*rg(k)/rb(k), rho_g(nrhg)))
          afall = a_coeff*((4._wp*dens_g*earth_gravity)/(3._wp*rho(k)))**b_coeff
          afall = afall * visco(k)**(1._wp-2._wp*b_coeff)
          bfall = 3._wp*b_coeff - 1._wp
        else
          afall = av_g_old
          bfall = bv_g_old
        endif
        vt(k) = rhof(k)*afall*cgg(6,idx(k))*ogg3 * ilamg(k)**bfall
        ! idea: if (temp(k) > t0) vt(k) = max(vt(k), vtrr(k))
        if (mu_g == 0) then
          vtn(k) = rhof(k)*afall*cgg(7,idx(k))/cgg(12,idx(k)) * ilamg(k)**bfall
        else
          vtn(k) = rhof(k)*afall*cgg(8,idx(k))*ogg2 * ilamg(k)**bfall
        endif
      endif
    enddo
    !$acc loop seq
    do k = nz, 1, -1
      if (.not. (rg(k) > r1)) then
        vt(k) = vt(k+1)
        vtn(k) = vtn(k+1)
      endif
    enddo
    ktop = 1
    nsub = 1
    !$acc loop vector private(dz_by_vt) reduction(max:ktop, nsub)
    do k = nz, 1, -1
      if (vt(k) > 1.e-3_wp) then
        ktop = max(ktop, k)
        dz_by_vt = dz1d(k) / vt(k)
        nsub = max(nsub, int(dt/dz_by_vt + 1._wp))
      endif
    enddo
    ktop_sedi = ktop
    substeps_sedi = nsub
    if (ktop_sedi == nz) ktop_sedi = nz-1
  end subroutine graupel_fallspeed


  subroutine snow_fallspeed(nz, rhof, l_qs, rs, prr_sml, smob, smoc, &
      rr, vtrr, dz1d, vt, vtboost, substeps_sedi, ktop_sedi, dt)
    !$acc routine vector
    !! calcules mass weighted fall speeds for snow
    !! and the substepping required and the top k-level of sedimentation
    !! (three passes, same values as the single top-down loop: speeds where there is snow
    !! (vector), the levels without snow take the speed of the level above (seq, top
    !! down), then ktop_sedi and substeps_sedi as max reductions; substeps_sedi and
    !! ktop_sedi, optional before, are always passed: an absent optional argument to a
    !! routine vector traps on the device (nvfortran))
    use module_mp_tempo_params, only : lam0, lam1, fv_s, kap0, kap1, mu_s, &
      cse, csg, av_s
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt
    real(wp), dimension(nz), intent(in) :: rhof, dz1d, rs, rr, vtboost
    real(wp), dimension(nz), intent(in) :: vtrr
    logical, dimension(nz), intent(in) :: l_qs
    real(wp), dimension(nz+1), intent(inout) :: vt
    real(dp), dimension(nz), intent(in) :: smob, smoc, prr_sml
    integer, intent(out) :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt, vts, sr
    real(dp) :: xds, mrat, ils1, ils2, t1_vts, t2_vts, t3_vts, t4_vts
    integer :: k, ktop, nsub

    !$acc loop vector private(xds, mrat, ils1, ils2, t1_vts, t2_vts, t3_vts, t4_vts, vts, sr)
    do k = nz, 1, -1
      if (rs(k) > r1) then
        xds = smoc(k) / smob(k)
        mrat = 1._dp/xds
        ils1 = 1._dp/(mrat*lam0 + fv_s)
        ils2 = 1._dp/(mrat*lam1 + fv_s)
        t1_vts = kap0*csg(4)*ils1**cse(4)
        t2_vts = kap1*mrat**mu_s*csg(10)*ils2**cse(10)
        ils1 = 1._dp/(mrat*lam0)
        ils2 = 1._dp/(mrat*lam1)
        t3_vts = kap0*csg(1)*ils1**cse(1)
        t4_vts = kap1*mrat**mu_s*csg(7)*ils2**cse(7)
        vts = rhof(k)*av_s * (t1_vts+t2_vts)/(t3_vts+t4_vts)

        if (prr_sml(k) > 0._dp) then
          sr = rs(k)/(rs(k)+rr(k))
          vt(k) = vts*sr + (1._wp-sr)*vtrr(k)
        else
          vt(k) = vts*vtboost(k)
        endif
      endif
    enddo
    !$acc loop seq
    do k = nz, 1, -1
      if (.not. (rs(k) > r1)) vt(k) = vt(k+1)
    enddo
    ktop = 1
    nsub = 1
    !$acc loop vector private(dz_by_vt) reduction(max:ktop, nsub)
    do k = nz, 1, -1
      if (vt(k) > 1.e-3_wp) then
        ktop = max(ktop, k)
        dz_by_vt = dz1d(k) / vt(k)
        nsub = max(nsub, int(dt/dz_by_vt + 1._wp))
      endif
    enddo
    ktop_sedi = ktop
    substeps_sedi = nsub
    if (ktop_sedi == nz) ktop_sedi = nz-1
  end subroutine snow_fallspeed


  subroutine ice_fallspeed(nz, rhof, l_qi, ri, ilami, dz1d, vt, vtn, &
    substeps_sedi, ktop_sedi, dt)
    !$acc routine vector
    !! calculates mass and number weighted fall speeds for ice
    !! and the substepping required and the top k-level of sedimentation
    !! (three passes, same values as the single top-down loop: see snow_fallspeed)
    use module_mp_tempo_params, only : av_i, cig, oig2, bv_i
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt    
    real(wp), dimension(nz), intent(in) :: rhof, dz1d, ri
    real(dp), dimension(nz), intent(in) :: ilami
    logical, dimension(nz), intent(in) :: l_qi
    real(wp), dimension(nz+1), intent(inout) :: vt, vtn
    integer, intent(out) :: substeps_sedi, ktop_sedi
    real(wp) :: dz_by_vt
    integer :: k, ktop, nsub

    !$acc loop vector
    do k = nz, 1, -1
      if (ri(k) > r1) then
        vt(k) = rhof(k)*av_i*cig(3)*oig2 * ilami(k)**bv_i
        vtn(k) = rhof(k)*av_i*cig(6)/cig(7) * ilami(k)**bv_i
      endif
    enddo
    !$acc loop seq
    do k = nz, 1, -1
      if (.not. (ri(k) > r1)) then
        vt(k) = vt(k+1)
        vtn(k) = vtn(k+1)
      endif
    enddo
    ktop = 1
    nsub = 1
    !$acc loop vector private(dz_by_vt) reduction(max:ktop, nsub)
    do k = nz, 1, -1
      if (vt(k) > 1.e-3_wp) then
        ktop = max(ktop, k)
        dz_by_vt = dz1d(k) / vt(k)
        nsub = max(nsub, int(dt/dz_by_vt + 1._wp))
      endif
    enddo
    ktop_sedi = ktop
    substeps_sedi = nsub
    if (ktop_sedi == nz) ktop_sedi = nz-1 
  end subroutine ice_fallspeed


  subroutine cloud_fallspeed(nz, rhof, w1d, l_qc, rc, nc, ilamc, dz1d, vt, vtn, &
    ktop_sedi)
    !$acc routine seq
    !! calculates mass and number weighted fall speeds for cloud
    !! and the top k-level of sedimentation
    use module_mp_tempo_params, only : av_c, ccg, ocg1, ocg2, bv_c, r2
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), dimension(nz), intent(in) :: rhof, w1d, dz1d, rc, nc
    real(dp), dimension(nz), intent(in) :: ilamc
    logical, dimension(nz), intent(in) :: l_qc
    real(wp), dimension(nz), intent(inout) :: vt, vtn
    integer, intent(out) :: ktop_sedi
    real(wp) :: hgt
    integer :: k, nu_c

    ktop_sedi = 1

    ! clouds/fog settle below 500 m agl
    hgt = 0._wp
    hgt_loop : do k = 1, nz-1
      if (rc(k) > r2) ktop_sedi = k
      hgt = hgt + dz1d(k)
      if (hgt > 500._wp) exit hgt_loop
    enddo hgt_loop

    do k = ktop_sedi, 1, -1
      if (rc(k) > r1 .and. w1d(k) < 0.1_wp) then
        nu_c = get_nuc(nc(k))
        vt(k) = rhof(k)*av_c*ccg(5,nu_c)*ocg2(nu_c) * ilamc(k)**bv_c
        vtn(k) = rhof(k)*av_c*ccg(4,nu_c)*ocg1(nu_c) * ilamc(k)**bv_c
      endif 
    enddo
  end subroutine cloud_fallspeed


  subroutine cloud_condensation(nz, rho, temp, w1d, ssatw, lvap, tcond, diffu, lvt2, &
    has_nwfa1d, nwfa, ncsave, qv, qvs, l_qc, rc, nc, tend, dt, odt)
    !$acc routine vector
    !! cloud condensation and evaporation
    !! (has_nwfa1d: whether the caller has nwfa1d, an optional argument used only through
    !! present(); ncsave, optional before, is always passed: an absent optional argument
    !! to a routine vector traps on the device (nvfortran))
    use module_mp_tempo_params, only : eps, r1, t0, orv, pi, rho_w, nbc, &
      tnc_wev, nt_c_min
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    real(wp), dimension(nz), intent(in) :: rho, temp, w1d, ssatw, lvap, tcond, diffu, lvt2, &
      nwfa, qv, qvs, rc, nc
    logical, intent(in) :: has_nwfa1d
    real(wp), dimension(nz), intent(in) :: ncsave
    logical, dimension(nz), intent(in) :: l_qc
    real(wp) :: clap, fcd, dfcd, xrc, xnc, orho, tempc, otemp, &
      rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat, t1_evap
    real(dp) :: dc_star
    integer :: k, n, idx_d, idx_n, idx_c

    !$acc loop vector private(clap, fcd, dfcd, xrc, xnc, orho, tempc, otemp, rvs, rvs_p, &
    !$acc   rvs_pp, gamsc, alphsc, xsat, t1_evap, dc_star, n, idx_d, idx_n, idx_c)
    do k = 1, nz
      if (abs(ssatw(k)) < eps) cycle ! RH = 100%

      orho = 1._wp/rho(k)
      clap = (qv(k)-qvs(k))/(1._wp + lvt2(k)*qvs(k))
      !$acc loop seq
      do n = 1, 3
        fcd = qvs(k)*exp(lvt2(k)*clap) - qv(k) + clap
        dfcd = qvs(k)*lvt2(k)*exp(lvt2(k)*clap) + 1._wp
        clap = clap - fcd/dfcd
      enddo
      xrc = rc(k) + clap*rho(k)
      xnc = 0._wp

      if (xrc > r1) then
        ! mass tendency
        tend(k, i_prw_vcd) = clap*odt

        if (clap > eps) then ! condensation
          if (has_nwfa1d) then
            xnc = max(nt_c_min, activate_cloud_number(temp(k), w1d(k), nwfa(k)))
          else
            xnc = ncsave(k)
          endif
          tend(k, i_pnc_wcd) = 0.5_wp*(xnc-nc(k) + abs(xnc-nc(k)))*odt*orho
        elseif (l_qc(k) .and. ssatw(k) < -1.e-6_wp .and. clap < -eps) then ! evaporation
          tempc = temp(k) - t0
          otemp = 1._wp/temp(k)
          rvs = rho(k)*qvs(k)
          rvs_p = rvs*otemp*(lvap(k)*otemp*orv - 1._wp)
          rvs_pp = rvs * (otemp*(lvap(k)*otemp*orv - 1._wp) * &
            otemp*(lvap(k)*otemp*orv - 1._wp) + &
            (-2._wp*lvap(k)*otemp*otemp*otemp*orv) + otemp*otemp)
          gamsc = lvap(k)*diffu(k)/tcond(k) * rvs_p
          alphsc = 0.5_wp*(gamsc/(1._wp+gamsc))*(gamsc/(1._wp+gamsc)) * &
            rvs_pp/rvs_p * rvs/rvs_p
          alphsc = max(1.e-9_wp, alphsc)
          xsat = ssatw(k)
          if (abs(xsat) < 1.e-9_wp) xsat = 0._wp
          t1_evap = 2._wp*pi*(1.0_wp - alphsc*xsat + 2._wp*alphsc*alphsc*xsat*xsat - &
            5._wp*alphsc*alphsc*alphsc*xsat*xsat*xsat) / (1._wp+gamsc)

          dc_star = sqrt(-2._dp*dt * t1_evap/(2._dp*pi) * &
            4._dp*diffu(k)*ssatw(k)*rvs/rho_w)
          idx_d = max(1, min(int(1.e6_wp*dc_star), nbc))
          call get_cloud_table_index(rc(k), nc(k), idx_c, idx_n)

          tend(k, i_prw_vcd) = max(real(-rc(k)*0.99_wp*orho*odt, kind=dp), &
            tend(k, i_prw_vcd))
          tend(k, i_pnc_wcd) = max(real(-nc(k)*0.99_wp*orho*odt, kind=dp), &
            -tnc_wev(idx_d, idx_c, idx_n)*orho*odt)
        endif 
      else
        tend(k, i_prw_vcd) = -rc(k)*orho*odt
        tend(k, i_pnc_wcd) = -nc(k)*orho*odt
      endif 
    enddo 
  end subroutine cloud_condensation


  subroutine rain_evaporation(nz, rho, temp, ssatw, lvap, tcond, diffu, &
    vsc2, rhof2, qv, qvs, l_qr, rr, nr, ilamr, tend, odt)
    !$acc routine vector
    !! rain evaporation that includes reduction in the evaporation rate
    !! in the presence of melting graupel
    use module_mp_tempo_params, only : eps, r1, t0, orv, pi, rho_w, &
      org2, cre, t1_qr_ev, t2_qr_ev, fv_r
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    real(wp), dimension(nz), intent(in) :: rho, temp, ssatw, lvap, tcond, diffu, vsc2, rhof2, &
      qv, qvs, rr, nr
    logical, dimension(nz), intent(in) :: l_qr
    real(dp), dimension(nz), intent(in) :: ilamr
    real(wp) :: orho, tempc, otemp, &
      rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat, t1_evap, rate_max, eva_factor
    real(dp) :: lamr, n0_r
    integer :: k

    !$acc loop vector private(orho, tempc, otemp, rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat, t1_evap, &
    !$acc   rate_max, eva_factor, lamr, n0_r)
    do k = 1, nz
      if(l_qr(k)) then
        if ((ssatw(k) < -eps) .and. tend(k, i_prw_vcd) <= 0._dp) then
          orho = 1._wp/rho(k)
          tempc = temp(k) - t0
          otemp = 1._wp/temp(k)
          rvs = rho(k)*qvs(k)
          rvs_p = rvs*otemp*(lvap(k)*otemp*orv - 1._wp)
          rvs_pp = rvs * (otemp*(lvap(k)*otemp*orv - 1._wp) * &
            otemp*(lvap(k)*otemp*orv - 1._wp) + &
            (-2._wp*lvap(k)*otemp*otemp*otemp*orv) + otemp*otemp)
          gamsc = lvap(k)*diffu(k)/tcond(k) * rvs_p
          alphsc = 0.5_wp*(gamsc/(1._wp+gamsc))*(gamsc/(1._wp+gamsc)) * &
            rvs_pp/rvs_p * rvs/rvs_p
          alphsc = max(1.e-9_wp, alphsc)
          xsat = min(-1.e-9_wp, ssatw(k))
          t1_evap = 2._wp*pi*(1.0_wp - alphsc*xsat + 2._wp*alphsc*alphsc*xsat*xsat - &
            5._wp*alphsc*alphsc*alphsc*xsat*xsat*xsat) / (1._wp+gamsc)

          !> @note
          !> rain evaporation rapidly eliminates near zero values when low humidity (<95%)
          !> @endnotes
          if (qv(k)/qvs(k) < 0.95_wp .and. rr(k)*orho <= 1.e-8_wp) then
            tend(k, i_prv_rev) = rr(k)*orho*odt
          else
            lamr = 1._dp/ilamr(k)
            n0_r = nr(k)*org2*lamr**cre(2)
            tend(k, i_prv_rev) = t1_evap*diffu(k)*(-ssatw(k))*n0_r*rvs * &
              (t1_qr_ev*ilamr(k)**cre(10) + t2_qr_ev*vsc2(k)*rhof2(k)* &
              ((lamr+0.5*fv_r)**(-cre(11))))
            rate_max = min((rr(k)*orho*odt), &
              (qvs(k)-qv(k))*odt)
            tend(k, i_prv_rev) = min(real(rate_max, kind=dp), tend(k, i_prv_rev)*orho)
            if (tend(k, i_prr_gml) > 0._dp) then
              eva_factor = min(1._wp, 0.01_wp+(0.99_wp-0.01_wp)*(tempc/20._wp))
              tend(k, i_prv_rev) = tend(k, i_prv_rev)*eva_factor
            endif
          endif
          tend(k, i_pnr_rev) = min(real(nr(k)*0.99*orho*odt, kind=dp),  &
              tend(k, i_prv_rev) * nr(k)/rr(k))
         endif  
        endif 
    enddo 
  end subroutine rain_evaporation


  subroutine freeze_cloud_melt_ice(nz, temp, rho, ocp, lvap, qi1d, ni1d, qiten, niten, &
    qc1d, has_nc1d, nc1d, qcten, ncten, tten, ncsave, dt, odt)
    !$acc routine vector
    ! freezes all cloud water and melts all cloud ice instantly given the temperature
    ! (has_nc1d replaces an optional nc1d, read only when it is set; ncsave, optional
    ! before, is always passed: an absent optional argument to a routine vector traps on the device (nvfortran))
    use module_mp_tempo_params, only : t0, lfus, lsub, hgfrz
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(wp), dimension(nz), intent(in) :: temp, rho, ocp, lvap, qi1d, ni1d, qc1d
    real(wp), dimension(nz), intent(inout) :: qiten, niten, qcten, ncten, tten
    logical, intent(in) :: has_nc1d
    real(wp), dimension(nz), intent(in) :: nc1d, ncsave
    real(wp) :: xri, xrc, lfus2, xnc
    integer :: k

    !$acc loop vector private(xri, xrc, lfus2, xnc)
    do k = 1, nz
      ! instantly melt all cloud ice
      xri = max(0._wp, qi1d(k)+qiten(k)*dt)
      if ((temp(k) > t0) .and. (xri > 0._wp)) then
        qcten(k) = qcten(k) + xri*odt
        ncten(k) = ncten(k) + ni1d(k)*odt
        qiten(k) = qiten(k) - xri*odt
        niten(k) = -ni1d(k)*odt
        tten(k) = tten(k) - lfus*ocp(k)*xri*odt
      endif
      ! instantly freeze all cloud water
      xrc = max(0._wp, qc1d(k)+qcten(k)*dt)
      if ((temp(k) < hgfrz) .and. (xrc > 0._wp)) then
        lfus2 = lsub - lvap(k)
        if (has_nc1d) then
          xnc = nc1d(k) + ncten(k)*dt
        else
          xnc = ncsave(k)/rho(k) + ncten(k)*dt
        endif
        qiten(k) = qiten(k) + xrc*odt
        niten(k) = niten(k) + xnc*odt
        qcten(k) = qcten(k) - xrc*odt
        ncten(k) = ncten(k) - xnc*odt
        tten(k) = tten(k) + lfus2*ocp(k)*xrc*odt
      endif
    enddo
  end subroutine freeze_cloud_melt_ice


  function koop_nucleation(temp, satw, naero, dt) result(nuc)
    !$acc routine seq
    !! aqueous solution freezing of water from 
    !! [Koop et al. (2000)](https://doi.org/10.1038/35020537)
    !! newer research suggests that the freezing rate should be lower 
    !! than original paper, so J_rate is reduced by two orders of magnitude
    use module_mp_tempo_params, only : r_uni, ar_volume

    real(wp), intent(in) :: temp, satw, naero, dt
    real(wp) :: xni, mu_diff, a_w_i, delta_aw, log_j_rate, j_rate, prob_h
    real(wp) :: nuc

    xni = 0.0_wp

    mu_diff = 210368._wp + (131.438_wp*temp) - &
      (3.32373e6_wp/temp) - (41729.1_wp*log(temp))
    a_w_i = exp(mu_diff/(r_uni*temp))
    delta_aw = satw - a_w_i

    log_j_rate = -906.7_wp + (8502._wp*delta_aw) - &
      (26924._wp*delta_aw*delta_aw) + (29180._wp*delta_aw*delta_aw*delta_aw)
    log_j_rate = min(20._wp, log_j_rate)
    j_rate = 10._wp**log_j_rate ! cm-3 s-1
    prob_h = min(1._wp-exp(-j_rate*ar_volume*dt), 1._wp)
    if (prob_h > 0._wp) then
      xni = min(prob_h*naero, 1000.e3_wp)
    endif
    nuc = max(0._wp, xni)
  end function koop_nucleation


  function activate_cloud_number(temp, w1d, nwfa, land) result(activ)
    !$acc routine seq
    !! calculations numer of cloud droplets activated
    use module_mp_tempo_params, only : ta_na, ntb_arc, ta_ww, ntb_arw, &
      ta_tk, ntb_art, tnccn_act

    real(wp), intent(in) :: temp, w1d, nwfa
    integer, intent(in), optional :: land
    real(wp) :: n_local, w_local
    real(wp) :: a, b, c, d, t, u, x1, x2, y1, y2, nx, wy, fraction
    real(wp) :: lower_lim_nuc_frac
    integer :: i, j, k, l, m, n
    real(wp) :: activ

    ! index for number of aerosols
    n_local = nwfa * 1.e-6_wp
    if (n_local >= ta_na(ntb_arc)) then
      n_local = ta_na(ntb_arc) - 1.0_wp
    elseif (n_local <= ta_na(1)) then
      n_local = ta_na(1) + 1.0_wp
    endif
    nindex: do n = 2, ntb_arc
      if (n_local >= ta_na(n-1) .and. n_local < ta_na(n)) exit nindex
    enddo nindex
    i = n
    x1 = log(ta_na(i-1))
    x2 = log(ta_na(i))

    ! index for vertical velocity
    w_local = w1d
    if (w_local >= ta_ww(ntb_arw)) then
        w_local = ta_ww(ntb_arw) - 1.0_wp
    elseif (w_local <= ta_ww(1)) then
        w_local = ta_ww(1) + 0.001_wp
    endif
    windex: do n = 2, ntb_arw
      if (w_local >= ta_ww(n-1) .and. w_local < ta_ww(n)) exit windex
    enddo windex
    j = n
    y1 = log(ta_ww(j-1))
    y2 = log(ta_ww(j))

    k = max(1, min(nint((temp - ta_tk(1))*0.1_wp) + 1, ntb_art))

    ! the next two values are indexes of mean aerosol radius and
    ! hygroscopicity and are currently constant 
    !> @todo
    !> separation tiny size sulfates from larger sea salts
    !> @endtodo
    l = 3
    m = 2

    !> @note
    !> there is a lower limit set for activation over water to improve cloud coverage
    !> @endnote
    lower_lim_nuc_frac = 0.
    if (present(land)) then
      if (land == 1) then ! land
        lower_lim_nuc_frac = 0.
      elseif (land == 0) then ! not land (water/ice)
        lower_lim_nuc_frac = 0.15
      else
        lower_lim_nuc_frac = 0.15 ! catch-all for anything else
      endif
    endif
    
    a = tnccn_act(i-1,j-1,k,l,m)
    b = tnccn_act(i,j-1,k,l,m)
    c = tnccn_act(i,j,k,l,m)
    d = tnccn_act(i-1,j,k,l,m)
    nx = log(n_local)
    wy = log(w_local)
    t = (nx-x1)/(x2-x1)
    u = (wy-y1)/(y2-y1)

    fraction = (1.0_wp-t)*(1.0_wp-u)*a + t*(1.0_wp-u)*b + t*u*c + (1.0_wp-t)*u*d
    fraction = max(fraction, lower_lim_nuc_frac)

    activ = nwfa*fraction
  end function activate_cloud_number


  subroutine warm_rain(nz, rhof, l_qc, rc, nc, ilamc, mvd_c, l_qr, rr, nr, mvd_r, tend, odt)
    !$acc routine vector
    !! computes warm-rain process rates -- condensation/evaporation happen later
    use module_mp_tempo_params, only : d0r, d0c, r1, nbr, t_efrw, &
      t1_qr_qc, mu_r, am_r, ccg, obmr, ocg2, dr, org2, cre, fv_r, &
      autocon_nr_factor
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt
    real(wp), dimension(nz), intent(in) :: rhof, mvd_r, mvd_c, rr, nr, rc, nc
    real(dp), dimension(nz), intent(in) :: ilamc
    logical, dimension(nz), intent(in) :: l_qc, l_qr
    real(dp), dimension(nz, n_tend), intent(inout) :: tend

    real(dp) :: lamr, lamc, n0_r
    real(wp) :: ef_rr, dc_g, dc_b, xdc, zeta1, zeta, taud, tau, ef_rw
    integer :: k, nu_c, idx

    !> @note
    !> rain self-collection is from
    !> [Seifert and Beheng (2001)](https://doi.org/10.1016/S0169-8095(01)00126-0)
    !> and drop break-up follows
    !> [Verlinde and Cotton (1993)](https://doi.org/10.1175/1520-0493(1993)121<2776:FMOONC>2.0.CO;2)
    !$acc loop vector private(lamr, lamc, n0_r, ef_rr, dc_g, dc_b, xdc, zeta1, zeta, taud, tau, ef_rw, nu_c, idx)
    do k = 1, nz
      if (l_qr(k)) then
        if (mvd_r(k) > d0r) then
          ef_rr = max(-0.1_wp, 1.0_wp - exp(2300.0_wp*(mvd_r(k)-1950.0e-6_wp)))
          tend(k, i_pnr_rcr) = ef_rr * 2.0_wp*nr(k)*rr(k)
        endif
      endif

      !>
      !> autoconversion follows 
      !> [Berry and Reinhardt (1974)](https://doi.org/10.1175/1520-0469(1974)031<1814:AAOCDG>2.0.CO;2)
      !> with characteristic diameters correctly computed from gamma distribution of cloud droplets
      if (l_qc(k)) then
        if (rc(k) > 0.01e-3_wp) then
          nu_c = get_nuc(nc(k))
          lamc = 1._dp / ilamc(k)       
          xdc = max(d0c*1.e6_wp, ((rc(k)/(am_r*nc(k)))**obmr) * 1.e6_wp)
          dc_g = ((ccg(3,nu_c)*ocg2(nu_c))**obmr / lamc) * 1.e6_wp
          dc_b = (xdc*xdc*xdc*dc_g*dc_g*dc_g - xdc*xdc*xdc*xdc*xdc*xdc) &
              **(1._wp/6._wp)
          zeta1 = 0.5_wp*((6.25e-6_wp*xdc*dc_b*dc_b*dc_b - 0.4_wp) &
              + abs(6.25e-6_wp*xdc*dc_b*dc_b*dc_b - 0.4_wp))
          zeta = 0.027_wp*rc(k)*zeta1
          taud = 0.5_wp*((0.5_wp*dc_b - 7.5_wp) + abs(0.5_wp*dc_b - 7.5_wp)) + r1
          tau = 3.72_wp/(rc(k)*taud)
          tend(k, i_prr_wau) = zeta/tau
          tend(k, i_prr_wau) = min(real(rc(k)*odt, kind=dp), &
            tend(k, i_prr_wau))
          tend(k, i_pnr_wau) = tend(k, i_prr_wau) / (am_r*nu_c*autocon_nr_factor*d0r*d0r*d0r) 
          tend(k, i_pnc_wau) = min(real(nc(k)*odt, kind=dp), &
            tend(k, i_prr_wau) / (am_r*mvd_c(k)*mvd_c(k)*mvd_c(k)))
        endif
      endif

      !>
      !> rain collecting cloud water - assumes dc << dr and vtc \(\approx 0\)
      !> @endnote
      if (l_qr(k) .and. l_qc(k)) then  
        if (mvd_r(k) > d0r .and. mvd_c(k) > d0c) then
          lamr = (3.0_dp + mu_r + 0.672_dp) / mvd_r(k)
          idx = 1 + int(nbr*log(real(mvd_r(k)/dr(1), kind=dp)) / &
            log(real(dr(nbr)/dr(1), kind=dp)))
          idx = min(idx, nbr)
          ef_rw = t_efrw(idx, int(mvd_c(k)*1.e6_wp))
          n0_r = nr(k)*org2*lamr**cre(2)
          tend(k, i_prr_rcw) = rhof(k)*t1_qr_qc*ef_rw*rc(k)*n0_r * &
            ((lamr+fv_r)**(-cre(9)))
          tend(k, i_prr_rcw) = min(real(rc(k)*odt, kind=dp), tend(k, i_prr_rcw))
          tend(k, i_pnc_rcw) = rhof(k)*t1_qr_qc*ef_rw*nc(k)*n0_r * &
            ((lamr+fv_r)**(-cre(9)))
          tend(k, i_pnc_rcw) = min(real(nc(k)*odt, kind=dp), tend(k, i_pnc_rcw))
        endif
      endif 
    enddo
  end subroutine warm_rain


  subroutine riming(nz, temp, rhof, visco, l_qc, rc, nc, ilamc, mvd_c, &
    l_qs, rs, smo0, smob, smoc, smoe, vtboost, l_qg, rg, ng, ilamg, idx, tend, odt)
    !$acc routine vector
    !! snow and graupel riming
    use module_mp_tempo_params, only : d0c, d0s, nbs, ds, t_efsw, t1_qs_qc, &
      r_g, bm_g, mu_g, av_g, cgg, ogg3, bv_g, rho_w, t0, d0g, pi, cge, ogg2, &
      rime_threshold, rime_conversion, av_s, bv_s, rho_s, xm0i, eps, fv_s, &
      meters3_to_liters
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt    
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    real(wp), dimension(nz), intent(in) :: rhof, visco, temp, rc, nc, rs, rg, ng
    real(wp), dimension(nz), intent(in) :: mvd_c
    real(dp), dimension(nz), intent(in) :: smo0, smob, smoc, smoe, ilamg, ilamc
    logical, dimension(nz), intent(in) :: l_qc, l_qs, l_qg
    integer, dimension(nz), intent(in) :: idx
    real(wp), dimension(nz), intent(out) :: vtboost

    real(dp) :: xds, xdg, n0_g, lamc
    real(wp) :: ef_sw, vtg, stoke_g, const_ri, tempc, rime_dens, ef_gw
    real(wp) :: t1_qg_qc, r_frac, g_frac, vts, tf, snow_dens_frac
    integer :: k, idxs, nu_c

    !$acc loop vector private(xds, xdg, n0_g, lamc, ef_sw, vtg, stoke_g, const_ri, tempc, &
    !$acc   rime_dens, ef_gw, t1_qg_qc, r_frac, g_frac, vts, tf, snow_dens_frac, idxs, nu_c)
    do k = 1, nz
      tempc = temp(k) - t0
      vtboost(k) = 1._wp
      if (l_qc(k) .and. l_qs(k)) then
        nu_c = get_nuc(nc(k))
        lamc = 1._dp / ilamc(k)
        xds = smoc(k) / smob(k)
        if ((mvd_c(k) > d0c) .and. (xds > d0s)) then
          !> @note
          !> snow collecting cloud water - assume dc << ds and vtc \(\approx 0\)
          idxs = 1 + int(nbs*log(real(xds/ds(1), kind=dp)) / log(real(ds(nbs)/ds(1), kind=dp)))
          idxs = min(idxs, nbs)
          ef_sw = t_efsw(idxs, int(mvd_c(k)*1.e6_wp))
          tend(k, i_prs_scw) = rhof(k)*t1_qs_qc*ef_sw*rc(k)*smoe(k)
          tend(k, i_prs_scw) = min(real(rc(k)*odt, kind=dp), tend(k, i_prs_scw))
          tend(k, i_pnc_scw) = rhof(k)*t1_qs_qc*ef_sw*nc(k)*smoe(k)
          tend(k, i_pnc_scw) = min(real(nc(k)*odt, kind=dp), tend(k, i_pnc_scw))

          !>
          !> at temperatures below melting, if the riming rate is greater than the depositional
          !> growth rate for snow by a factor rime_threshold, convert a portion of rimed snow
          !> to graupel
          if (temp(k) < t0) then
            if (tend(k, i_prs_scw) > rime_threshold*tend(k, i_prs_sde) .and. &
              tend(k, i_prs_sde) > eps) then
              r_frac = min(30.0_dp, tend(k, i_prs_scw)/tend(k, i_prs_sde))
              g_frac = min(rime_conversion, 0.15_wp + (r_frac-2._wp)*.028_wp)
              vtboost(k) = min(1.5_wp, 1.1_wp + (r_frac-2.)*.014_wp)
              tend(k, i_prg_scw) = g_frac*tend(k, i_prs_scw)
              tend(k, i_png_scw) = tend(k, i_prg_scw)*smo0(k)/rs(k)
              vts = av_s*xds**bv_s * exp(-fv_s*xds)
              const_ri = -1._wp*(mvd_c(k)*0.5e6_wp)*vts/min(-0.1_wp,tempc)
              const_ri = max(0.1_wp, min(const_ri, 10._wp))
              rime_dens = (0.051_wp + 0.114_wp*const_ri - 0.0055_wp*const_ri*const_ri)*1000._wp
              if(rime_dens < 150._wp) then
                g_frac = 0._wp
                tend(k, i_prg_scw) = 0._dp
                tend(k, i_png_scw) = 0._dp
              endif
              snow_dens_frac = min(1._wp, max(0._wp, real(rs(k)*odt / &
                (rs(k)*odt + tend(k, i_prg_scw)), kind=wp)))
              tend(k, i_pbg_scw) = meters3_to_liters*tend(k, i_prg_scw) / &
                (rho_s * snow_dens_frac + rime_dens * (1._wp-snow_dens_frac))
              ! tend(k, i_pbg_scw) = meters3_to_liters*tend(k, i_prg_scw) / &
              !  (0.5_wp*(rho_s+rime_dens))
              tend(k, i_prs_scw) = (1._wp - g_frac)*tend(k, i_prs_scw)
            endif
          endif 
        endif
      endif 

      if (l_qc(k) .and. l_qg(k)) then
        !>
        !> graupel collecting cloud water - assume dc << dg and vtc \(\approx 0\)
        if (rg(k) >= r_g(1) .and. mvd_c(k) > d0c) then
          xdg = (bm_g + mu_g + 1._wp) * ilamg(k)
          vtg = rhof(k)*av_g(idx(k))*cgg(6,idx(k))*ogg3 * ilamg(k)**bv_g(idx(k))
          stoke_g = mvd_c(k)*mvd_c(k)*vtg*rho_w/(9._wp*visco(k)*xdg)
          !>
          !> rime density formula is from 
          !> [Cober and List (1993)](https://doi.org/10.1175/1520-0469(1993)050<1591:MOTHAM>2.0.CO;2)
          const_ri = -1._wp*(mvd_c(k)*0.5e6_wp)*vtg/min(-0.1_wp, tempc)
          const_ri = max(0.1_wp, min(const_ri, 10._wp))
          rime_dens = (0.051_wp + 0.114_wp*const_ri - 0.0055_wp*const_ri*const_ri)*1000._wp
          if (xdg > d0g) then
            if (stoke_g >= 0.4_wp .and. stoke_g <= 10._wp) then
              ef_gw = 0.55_wp*log10(2.51_wp*stoke_g)
            elseif (stoke_g < 0.4_wp) then
              ef_gw = 0.0_wp
            elseif (stoke_g > 10._wp) then
              ef_gw = 0.77_wp
            endif
            !>
            !> hail size increases below the melting level so the collection efficiency
            !> is reduced (proxy for shedding of collected cloud water)
            if (temp(k) > t0) ef_gw = ef_gw*0.1_wp
            t1_qg_qc = pi*.25_wp*av_g(idx(k)) * cgg(9,idx(k))
            n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
            tend(k, i_prg_gcw) = rhof(k)*t1_qg_qc*ef_gw*rc(k)* &
              n0_g*ilamg(k)**cge(9,idx(k))
            tend(k, i_pnc_gcw) = rhof(k)*t1_qg_qc*ef_gw*nc(k)* &
              n0_g*ilamg(k)**cge(9,idx(k))
            tend(k, i_pnc_gcw) = min(real(nc(k)*odt, kind=dp), tend(k, i_pnc_gcw))
            if (temp(k) < t0) tend(k, i_pbg_gcw) = meters3_to_liters*tend(k, i_prg_gcw)/rime_dens

            if (temp(k) < t0) then
              !>
              !> rime splintering is from
              !> [Hallet and Mossop (1974)](https://doi.org/10.1038/249026a0)
              !> @endnote
              if (tend(k, i_prg_gcw) > eps .and. tempc > -8._wp) then
                tf = 0._wp
                if (tempc >= -5._wp .and. tempc < -3._wp) then
                  tf = 0.5_wp*(-3.0_wp - tempc)
                elseif (tempc > -8._wp .and. tempc < -5._wp) then
                  tf = 0.33333333_wp*(8._wp + tempc)
                endif
                tend(k, i_pni_ihm) = 3.5e8_wp*tf*tend(k, i_prg_gcw)
                tend(k, i_pri_ihm) = xm0i*tend(k, i_pni_ihm)
                tend(k, i_prs_ihm) = tend(k, i_prs_scw)/(tend(k, i_prs_scw)+tend(k, i_prg_gcw)) * &
                  tend(k, i_pri_ihm)
                tend(k, i_prg_ihm) = tend(k, i_prg_gcw)/(tend(k, i_prs_scw)+tend(k, i_prg_gcw)) * &
                  tend(k, i_pri_ihm)
              endif
            endif
          endif 
        endif
      endif 
    end do 
  end subroutine riming


  subroutine get_snow_table_index(rs, idx_s)
    !$acc routine seq
    !! get snow table index from snow mass
    use module_mp_tempo_params, only : ntb_s, nis2

    real(wp), intent(in) :: rs
    integer :: nis, nn, n
    integer, intent(out) :: idx_s

    nis = nint(log10(rs))
    do_loop_rs: do nn = nis-1, nis+1
      n = nn
      if ((rs/10._wp**nn) >= 1._wp .and. (rs/10._wp**nn) < 10._wp) exit do_loop_rs
    enddo do_loop_rs
    idx_s = int(rs/10._wp**n) + 10*(n-nis2) - (n-nis2)
    idx_s = max(1, min(idx_s, ntb_s))
  end subroutine get_snow_table_index


  subroutine get_temperature_table_index(tempk, idx_t)
    !$acc routine seq
    !! get temperature table index
    use module_mp_tempo_params, only : t0, ntb_t
    
    real(wp), intent(in) :: tempk
    real(wp) :: tempc
    integer, intent(out) :: idx_t

    tempc = tempk - t0
    idx_t = int((tempc-2.5_wp)/5._wp) - 1
    idx_t = max(1, -idx_t)
    idx_t = min(idx_t, ntb_t)
  end subroutine get_temperature_table_index


  subroutine get_rain_table_index(rr, ilamr, idx_r, idx_r1)
    !$acc routine seq
    !! get rain table indices from rain mass and lambda
    use module_mp_tempo_params, only : nir2, nir3, ntb_r, ntb_r1, &
      org2, org1, bm_r, am_r, crg, cre

    real(wp), intent(in) :: rr
    real(dp), intent(in) :: ilamr
    real(dp) :: lamr, lam_exp, n0_exp
    integer :: nir, nn, n
    integer, intent(out) :: idx_r, idx_r1

    nir = nint(log10(rr))
    do_loop_rr: do nn = nir-1, nir+1
      n = nn
      if ((rr/10._wp**nn) >= 1._wp .and. (rr/10._wp**nn) < 10._wp) exit do_loop_rr
    enddo do_loop_rr
    idx_r = int(rr/10._wp**n) + 10*(n-nir2) - (n-nir2)
    idx_r = max(1, min(idx_r, ntb_r))

    lamr = 1./ilamr
    lam_exp = lamr * (crg(3)*org2*org1)**bm_r
    n0_exp = org1*rr/am_r * lam_exp**cre(1)
    nir = nint(log10(real(n0_exp, kind=dp)))
    do_loop_nr: do nn = nir-1, nir+1
      n = nn
      if ((n0_exp/10._wp**nn) >= 1._wp .and. (n0_exp/10._wp**nn) < 10._wp) exit do_loop_nr
    enddo do_loop_nr
    idx_r1 = int(n0_exp/10._wp**n) + 10*(n-nir3) - (n-nir3)
    idx_r1 = max(1, min(idx_r1, ntb_r1))
  end subroutine get_rain_table_index


  subroutine get_graupel_table_index(rg, ilamg, idx, idx_g, idx_g1)
    !$acc routine seq
    !! get graupel table indices from graupel mass, lambda, and density index
    use module_mp_tempo_params, only : nig2, ntb_g, ntb_g1, ogg2, ogg1, &
      bm_g, cgg, ogg1, am_g, cge, nig3

    real(wp), intent(in) :: rg
    real(dp), intent(in) :: ilamg
    integer, intent(in) :: idx
    real(dp) :: lamg, lam_exp, n0_exp
    integer :: nig, nn, n
    integer, intent(out) :: idx_g, idx_g1

    nig = nint(log10(rg))
    do_loop_rg: do nn = nig-1, nig+1
      n = nn
      if ( (rg/10._wp**nn) >= 1._wp .and. (rg/10._wp**nn).lt.10._wp) exit do_loop_rg
    enddo do_loop_rg
    idx_g = int(rg/10._wp**n) + 10*(n-nig2) - (n-nig2)
    idx_g = max(1, min(idx_g, ntb_g))

    lamg = 1./ilamg
    lam_exp = lamg * (cgg(3,1)*ogg2*ogg1)**bm_g
    n0_exp = ogg1*rg/am_g(idx) * lam_exp**cge(1,1)
    nig = nint(log10(real(n0_exp, kind=dp)))
    do_loop_ng: do nn = nig-1, nig+1
      n = nn
      if ( (n0_exp/10._wp**nn) >= 1._wp .and. (n0_exp/10._wp**nn) < 10._wp) exit do_loop_ng
    enddo do_loop_ng
    idx_g1 = int(n0_exp/10._wp**n) + 10*(n-nig3) - (n-nig3)
    idx_g1 = max(1, min(idx_g1, ntb_g1))
  end subroutine get_graupel_table_index


  subroutine get_cloud_table_index(rc, nc, idx_c, idx_n)
    !$acc routine seq
    !! get cloud table index from mass and number
    use module_mp_tempo_params, only : nbc, ntb_c, r_c, nic2, t_nc, nic1

    real(wp), intent(in) :: rc, nc
    integer, intent(out) :: idx_c, idx_n
    integer :: nic, nn, n

    nic = nint(log10(rc))
    do_loop_rc: do nn = nic-1, nic+1
      n = nn
      if ( (rc/10._wp**nn) >= 1._wp .and. (rc/10._wp**nn) < 10._wp) exit do_loop_rc
    enddo do_loop_rc
    idx_c = int(rc/10._wp**n) + 10*(n-nic2) - (n-nic2)
    idx_c = max(1, min(idx_c, ntb_c))
          
    idx_n = nint(1._wp + real(nbc, kind=wp) * log(real(nc/t_nc(1), kind=dp)) / nic1)
    idx_n = max(1, min(idx_n, nbc))
  end subroutine get_cloud_table_index


  subroutine get_ice_table_index(ri, ni, idx_i, idx_i1)
    !$acc routine seq
    !! get ice table index from mass and number
    use module_mp_tempo_params, only : ntb_i, ntb_i1, nii2, nii3

    real(wp), intent(in) :: ri, ni
    integer, intent(out) :: idx_i, idx_i1
    integer :: nii, nn, n

    nii = nint(log10(ri))
    do_loop_ri: do nn = nii-1, nii+1
      n = nn
      if ( (ri/10._wp**nn) >= 1._wp .and. (ri/10._wp**nn) < 10._wp) exit do_loop_ri
    enddo do_loop_ri
    idx_i = int(ri/10._wp**n) + 10*(n-nii2) - (n-nii2)
    idx_i = max(1, min(idx_i, ntb_i))
  
    nii = nint(log10(ni))
    do_loop_ni: do nn = nii-1, nii+1
      n = nn
      if ( (ni/10._wp**nn) >= 1._wp .and. (ni/10._wp**nn) < 10._wp) exit do_loop_ni
    enddo do_loop_ni
    idx_i1 = int(ni/10._wp**n) + 10*(n-nii3) - (n-nii3)
    idx_i1 = max(1, min(idx_i1, ntb_i1))
  end subroutine get_ice_table_index


  subroutine rain_snow_rain_graupel(nz, temp, l_qr, rr, nr, ilamr, l_qs, rs, &
      l_qg, rg, ng, ilamg, idx, tend, odt)
    !$acc routine vector
    !! calculates rain-snow and rain-graupel collection
    use module_mp_tempo_params, only : t0, r_r, r_s, r_g, rho_i, rho_g, meters3_to_liters, &
      tmr_racs2, tcr_sacr2, tmr_racs1, tcr_sacr1, tms_sacr1, tcs_racs1, &
      tnr_sacr1, tnr_sacr2, tnr_racs1, tnr_racs2, &
      tcr_gacr, tmr_racg, tcg_racg, tnr_gacr, tnr_racg
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt    
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    real(wp), dimension(nz), intent(in) :: temp, rr, rs, rg, nr, ng
    real(dp), dimension(nz), intent(in) :: ilamr, ilamg
    logical, dimension(nz), intent(in) :: l_qr, l_qs, l_qg
    integer, dimension(nz), intent(in) :: idx
    integer :: k, idx_r, idx_r1, idx_s, idx_t, &
      idx_g, idx_g1

    !$acc loop vector private(idx_r, idx_r1, idx_s, idx_t, idx_g, idx_g1)
    do k = 1, nz
      if (l_qr(k) .and. l_qs(k)) then
        if (rr(k) >= r_r(1) .and. rs(k) >= r_s(1)) then
          call get_temperature_table_index(temp(k), idx_t)
          call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
          call get_snow_table_index(rs(k), idx_s)
          if (temp(k) < t0) then
            tend(k, i_prr_rcs) = -(tmr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr2(idx_s,idx_t,idx_r1,idx_r) &
              + tmr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr1(idx_s,idx_t,idx_r1,idx_r))
            tend(k, i_prs_rcs) = tmr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr2(idx_s,idx_t,idx_r1,idx_r) &
              - tcs_racs1(idx_s,idx_t,idx_r1,idx_r) &
              - tms_sacr1(idx_s,idx_t,idx_r1,idx_r)
            tend(k, i_prg_rcs) = tmr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr1(idx_s,idx_t,idx_r1,idx_r) &
              + tcs_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tms_sacr1(idx_s,idx_t,idx_r1,idx_r)
            tend(k, i_prr_rcs) = max(real(-rr(k)*odt, kind=dp), tend(k, i_prr_rcs))
            tend(k, i_prs_rcs) = max(real(-rs(k)*odt, kind=dp), tend(k, i_prs_rcs))
            tend(k, i_prg_rcs) = min(real((rr(k)+rs(k))*odt, kind=dp), &
              tend(k, i_prg_rcs))
            tend(k, i_pnr_rcs) = tnr_racs1(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_sacr1(idx_s,idx_t,idx_r1,idx_r) &
              + tnr_sacr2(idx_s,idx_t,idx_r1,idx_r)
            tend(k, i_pnr_rcs) = min(real(nr(k)*odt, kind=dp), tend(k, i_pnr_rcs))
            tend(k, i_png_rcs) = tend(k, i_pnr_rcs)
            tend(k, i_pbg_rcs) = meters3_to_liters*tend(k, i_prg_rcs)/rho_i
          else
            tend(k, i_prs_rcs) = -tcs_racs1(idx_s,idx_t,idx_r1,idx_r) &
              - tms_sacr1(idx_s,idx_t,idx_r1,idx_r) &
              + tmr_racs2(idx_s,idx_t,idx_r1,idx_r) &
              + tcr_sacr2(idx_s,idx_t,idx_r1,idx_r)
            tend(k, i_prs_rcs) = max(real(-rs(k)*odt, kind=dp), tend(k, i_prs_rcs))
            tend(k, i_prr_rcs) = -tend(k, i_prs_rcs)
          endif
        endif
      endif 

      if (l_qr(k) .and. l_qg(k)) then
        if (rr(k) >= r_r(1) .and. rg(k) >= r_g(1)) then
          call get_temperature_table_index(temp(k), idx_t)        
          call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
          call get_graupel_table_index(rg(k), ilamg(k), idx(k), idx_g, idx_g1)
          if (temp(k) < t0) then
            tend(k, i_prg_rcg) = tmr_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r) &
              + tcr_gacr(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend(k, i_prg_rcg) = min(real(rr(k)*odt, kind=dp), tend(k, i_prg_rcg))
            tend(k, i_prr_rcg) = -tend(k, i_prg_rcg)
            tend(k, i_pnr_rcg) = tnr_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r) &
              + tnr_gacr(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend(k, i_pnr_rcg) = min(real(nr(k)*odt, kind=dp), tend(k, i_pnr_rcg))
            tend(k, i_pbg_rcg) = meters3_to_liters*tend(k, i_prg_rcg)/rho_i
          else
            tend(k, i_prr_rcg) = tcg_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend(k, i_prr_rcg) = min(real(rg(k)*odt, kind=dp), tend(k, i_prr_rcg))
            tend(k, i_prg_rcg) = -tend(k, i_prr_rcg)
            tend(k, i_png_rcg) = tnr_racg(idx_g1,idx_g,idx(k),idx_r1,idx_r)
            tend(k, i_png_rcg) = min(real(ng(k)*odt, kind=dp), tend(k, i_png_rcg))
            tend(k, i_pbg_rcg) = meters3_to_liters*tend(k, i_prg_rcg)/rho_g(idx(k))
            !> @note
            !> adds explicit rain drop break-up due to collisions with graupel
            !> at temperatures above melting
            !> @endnote
            tend(k, i_pnr_rcg) = -1.5_wp*tnr_gacr(idx_g1,idx_g,idx(k),idx_r1,idx_r)
          endif
        endif
      endif 
    enddo 
  end subroutine rain_snow_rain_graupel


  subroutine ice_nucleation(nz, temp, rho, w1d, qv, qvsi, ssati, ssatw, &
      has_nwfa1d, has_nifa1d, nwfa, nifa, ni, smo0, rc, nc, rr, nr, ilamr, tend, dt, odt)
    !$acc routine vector
    !! ice nulceation
    !! (has_nwfa1d/has_nifa1d: whether the caller has nwfa1d/nifa1d, which were optional
    !! arguments used only through present(); an absent optional argument to a routine vector traps on the device (nvfortran))
    use module_mp_tempo_params, only : r_r, r_c, hgfrz, rho_i, xm0i, &
      tpg_qrfz, tpi_qrfz, tni_qrfz, tnr_qrfz, tpi_qcfz, tni_qcfz, &
      demott_nuc_ssati, eps, icenuc_max, tno, ato, max_ni, meters3_to_liters, &
      demott_nuc_tempc
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    real(wp), dimension(nz), intent(in) :: qv, temp, rho, qvsi, rr, nr, rc, nc, w1d, &
      ssati, ssatw, ni, nwfa, nifa
    real(dp), dimension(nz), intent(in) :: ilamr, smo0
    logical, intent(in) :: has_nwfa1d, has_nifa1d
    real(wp) :: rate_max, tempc, xni, xnc
    integer :: k, idx_in, idx_r, idx_r1, idx_tc, idx_c, idx_n

    !$acc loop vector private(rate_max, tempc, xni, xnc, idx_in, idx_r, idx_r1, idx_tc, &
    !$acc   idx_c, idx_n)
    do k = 1, nz
      if (temp(k) < t0) then
        tempc = temp(k) - t0
        idx_tc = max(1, min(nint(-tempc), 45))
        rate_max = (qv(k)-qvsi(k))*rho(k)*odt*0.999_wp
        if (has_nifa1d) then
          xni = demott_nucleation(tempc, rho(k), nifa(k))
        else  
          xni = 1._wp * 1000._wp ! 1 / Liter
        endif 
        call get_in_table_index(xni, idx_in)

        !> @note
        !> freezing of water drops into either cloud ice or graupel is from 
        !> [Bigg (1953)](https://doi.org/10.1002/qj.49707934207)
        if (rr(k) > r_r(1)) then
          call get_rain_table_index(rr(k), ilamr(k), idx_r, idx_r1)
          tend(k, i_prg_rfz) = tpg_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend(k, i_pri_rfz) = tpi_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend(k, i_pni_rfz) = tni_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend(k, i_pnr_rfz) = tnr_qrfz(idx_r,idx_r1,idx_tc,idx_in)*odt
          tend(k, i_prg_rfz) = min(real(rr(k)*odt, kind=dp), tend(k, i_prg_rfz))
          tend(k, i_pnr_rfz) = min(real(nr(k)*odt, kind=dp), tend(k, i_pnr_rfz))
          ! reduce number of graupel particles created at higher vertical velocities
          tend(k, i_png_rfz) = tend(k, i_pnr_rfz) * &
            max(min((10._wp**(-0.1_wp*w1d(k)) + 0.1_wp), 1._wp), 0.1_wp)
          ! tend(k, i_png_rfz) = tend(k, i_pnr_rfz)
        elseif (rr(k) > r1 .and. temp(k) < hgfrz) then
          tend(k, i_pri_rfz) = rr(k)*odt
          tend(k, i_pni_rfz) = nr(k)*odt
        endif
        tend(k, i_pbg_rfz) = meters3_to_liters*tend(k, i_prg_rfz)/rho_i

        if (rc(k) > r_c(1)) then
          call get_cloud_table_index(rc(k), nc(k), idx_c, idx_n)
          tend(k, i_pri_wfz) = tpi_qcfz(idx_c,idx_n,idx_tc,idx_in)*odt
          tend(k, i_pri_wfz) = min(real(rc(k)*odt, kind=dp), tend(k, i_pri_wfz))
          tend(k, i_pni_wfz) = tni_qcfz(idx_c,idx_n,idx_tc,idx_in)*odt
          tend(k, i_pni_wfz) = min(real(nc(k)*odt, kind=dp), &
            tend(k, i_pri_wfz)/(2.0_dp*xm0i), tend(k, i_pni_wfz))
        elseif (rc(k) > r1 .and. temp(k) < hgfrz) then
          tend(k, i_pri_wfz) = rc(k)*odt
          tend(k, i_pni_wfz) = nc(k)*odt
        endif
        !>
        !> deposition nucleation from dust is from
        !> [DeMott et al. (2010)](https://doi.org/10.1073/pnas.0910818107)
        if ((ssati(k) >= demott_nuc_ssati) .or. (ssatw(k) > eps &
            .and. tempc < demott_nuc_tempc)) then
          if (has_nifa1d) then
            xnc = demott_nucleation(tempc, rho(k), nifa(k))
          else
            xnc = min(icenuc_max, tno*exp(ato*(t0-temp(k))))
          endif
          xni = ni(k) + (tend(k, i_pni_rfz)+tend(k, i_pni_wfz))*dt
          tend(k, i_pni_inu) = 0.5_wp*(xnc-xni + abs(xnc-xni))*odt
          tend(k, i_pri_inu) = min(real(rate_max, kind=dp), xm0i*tend(k, i_pni_inu))
          tend(k, i_pni_inu) = tend(k, i_pri_inu)/xm0i
        endif
        !>
        !> freezing of aqueous aerosols is based on [Koop et al. (2000)](https://doi.org/10.1038/35020537)
        xni = smo0(k)+ni(k) + (tend(k, i_pni_rfz)+tend(k, i_pni_wfz)+tend(k, i_pni_inu))*dt
        if (has_nwfa1d) then
          if ((xni <= max_ni) .and.(temp(k) < 238._wp) .and. (ssati(k) >= 0.4_wp)) then
            xnc = koop_nucleation(temp(k), ssatw(k), nwfa(k), dt)
            tend(k, i_pni_iha) = xnc*odt
            tend(k, i_pri_iha) = min(real(rate_max, kind=dp), xm0i*0.1_wp*tend(k, i_pni_iha))
            tend(k, i_pni_iha) = tend(k, i_pri_iha)/(xm0i*0.1_wp)
          endif
        endif 
      endif 
    enddo 
  end subroutine ice_nucleation


  function demott_nucleation(tempc, rho, nifa) result(nuc)
    !$acc routine seq
    !! DeMott nucleation
    use module_mp_tempo_params, only : rho_not0

    real(wp), intent(in) :: tempc, rho, nifa
    real(wp) :: xni, nifa_cc
    real(wp) :: nuc

    xni = 0._wp
    nifa_cc = max(0.5_wp, nifa*rho_not0*1.e-6_wp/rho)
    xni = (5.94e-5_wp*(-tempc)**3.33_wp) * (nifa_cc**((-0.0264_wp*(tempc))+0.0033_wp))
    xni = xni*rho/rho_not0 * 1000._wp
    nuc = max(0._wp, xni)
  end function demott_nucleation


  subroutine get_in_table_index(xni, idx_in)
    !$acc routine seq
    !! get ice nuclei table index
    use module_mp_tempo_params, only : ntb_in, nt_in, niin2

    real(wp), intent(in) :: xni
    integer, intent(out) :: idx_in
    integer :: niin, nn, n

    if (xni >  nt_in(1)) then
        niin = nint(log10(xni))
        do_loop_xni: do nn = niin-1, niin+1
          n = nn
          if ( (xni/10._wp**nn) >= 1._wp .and. (xni/10._wp**nn) < 10._wp) exit do_loop_xni
        enddo do_loop_xni
        idx_in = int(xni/10._wp**n) + 10*(n-niin2) - (n-niin2)
        idx_in = max(1, min(idx_in, ntb_in))
    else
        idx_in = 1
    endif
  end subroutine get_in_table_index


  subroutine get_t1_subl(nz, rho, temp, qvsi, tcond, diffu, ssati, t1_subl)
    !$acc routine vector
    !! calculations thermodynamic term used in depositional growth and melting
    use module_mp_tempo_params, only : t0, bm_i, mu_i, lsub, orv, &
      pi, c_sqrd, c_cube, d0s, ntb_i, r_s, ef_si, r_r, fv_r, ef_ri, &
      rho_i, eps, rho_w, rho_g
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), dimension(nz), intent(in) :: rho, temp, qvsi, tcond, diffu, ssati
    real(wp) :: otemp, rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat
    real(wp), dimension(nz), intent(out) :: t1_subl
    integer :: k

    !$acc loop vector private(otemp, rvs, rvs_p, rvs_pp, gamsc, alphsc, xsat)
    do k = 1, nz
      otemp = 1._wp/temp(k)
      rvs = rho(k)*qvsi(k)
      rvs_p = rvs*otemp*(lsub*otemp*orv - 1._wp)
      rvs_pp = rvs * (otemp*(lsub*otemp*orv - 1._wp) * otemp*(lsub*otemp*orv - 1._wp) + &
        (-2.*lsub*otemp*otemp*otemp*orv) + otemp*otemp)
      gamsc = lsub*diffu(k)/tcond(k) * rvs_p
      alphsc = 0.5_wp*(gamsc/(1._wp+gamsc))*(gamsc/(1._wp+gamsc)) * &
        rvs_pp/rvs_p * rvs/rvs_p
      alphsc = max(1.e-9_wp, alphsc)
      xsat = ssati(k)
      if (abs(xsat) < 1.e-9_wp) xsat = 0._wp
      t1_subl(k) = 4._wp*pi*(1._wp - alphsc*xsat + 2._wp*alphsc*alphsc*xsat*xsat - &
        5._wp*alphsc*alphsc*alphsc*xsat*xsat*xsat) / (1._wp+gamsc)
    end do  
  end subroutine get_t1_subl


  subroutine ice_processes(nz, rhof, rhof2, rho, w1d, temp, qv, qvsi, tcond, diffu, &
    vsc2, ssati, l_qi, ri, ni, ilami, l_qs, rs, smoe, smof, smo1, rr, nr, ilamr, &
    mvd_r, l_qg, rg, ng, ilamg, idx, tend, odt, t1_subl)
    !$acc routine vector
    !! ice processes including cloud ice depositional growth, conversion of cloud ice
    !! to snow, snow collecting cloud ice, rain collecting cloud ice, snow depositional growth, 
    !! and graupel sublimation
    use module_mp_tempo_params, only : t0, d0i, bm_i, mu_i, am_i, &
      c_sqrd, c_cube, oig1, cig, d0s, ntb_i, tpi_ide, tps_iaus, tni_iaus, &
      obmi, r_s, ef_si, t1_qs_qi, r_r, org2, cre, t1_qr_qi, t2_qr_qi, &
      fv_r, ef_ri, rho_i, t1_qs_sd, t2_qs_sd, eps, t1_qg_sd, &
      sc3, ogg2, cge, cgg, av_g, rho_w, rho_g
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt    
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    logical, dimension(nz), intent(in) :: l_qi, l_qs, l_qg
    real(wp), dimension(nz), intent(in) :: rhof, rhof2, rho, w1d, ri, ni, rs, rr, nr, &
      temp, qv, qvsi, tcond, diffu, ssati, vsc2, mvd_r, rg, ng
    real(dp), dimension(nz), intent(in) :: ilami, smoe, smof, smo1, ilamr, ilamg
    integer, dimension(nz), intent(in) :: idx
    real(wp) :: xdi, xmi, oxmi, c_snow, rate_max, otemp, rvs, t2_qg_sd
    real(dp) :: lami, lamr, n0_r, n0_g
    integer :: k, idx_i, idx_i1
    ! work array (size(rho)), passed in: an automatic array is a device-heap allocation per call
    real(wp), dimension(nz), intent(inout) :: t1_subl

    t1_subl = 0._wp
    call get_t1_subl(nz, rho, temp, qvsi, tcond, diffu, ssati, t1_subl)

    !$acc loop vector private(xdi, xmi, oxmi, c_snow, rate_max, otemp, rvs, t2_qg_sd, &
    !$acc   lami, lamr, n0_r, n0_g, idx_i, idx_i1)
    do k = 1, nz
      otemp = 1._wp/temp(k)
      rvs = rho(k)*qvsi(k)
      rate_max = (qv(k)-qvsi(k))*rho(k)*odt*0.999_wp

      if (temp(k) < t0) then
        if (l_qi(k)) then
          call get_ice_table_index(ri(k), ni(k), idx_i, idx_i1)
          lami = 1._dp/ilami(k)
          xdi = max(real(d0i, kind=dp), (bm_i + mu_i + 1.) * ilami(k))
          xmi = am_i*xdi**bm_i
          oxmi = 1._wp/xmi
          tend(k, i_pri_ide) = c_cube*t1_subl(k)*diffu(k)*ssati(k)*rvs &
            *oig1*cig(5)*ni(k)*ilami(k)
          if (tend(k, i_pri_ide) < 0._dp) then
            tend(k, i_pri_ide) = max(real(-ri(k)*odt, kind=dp), &
              tend(k, i_pri_ide), real(rate_max, kind=dp))
            tend(k, i_pni_ide) = tend(k, i_pri_ide)*oxmi
            tend(k, i_pni_ide) = max(real(-ni(k)*odt, kind=dp), tend(k, i_pni_ide))
          else
            tend(k, i_pri_ide) = min(tend(k, i_pri_ide), real(rate_max, kind=dp))
            tend(k, i_prs_ide) = (1.0_dp-tpi_ide(idx_i,idx_i1))*tend(k, i_pri_ide)
            tend(k, i_pri_ide) = tpi_ide(idx_i,idx_i1)*tend(k, i_pri_ide)
          endif

          ! conversion of cloud ice to snow
          if ((idx_i == ntb_i) .or. (xdi >  5.0_wp*d0s)) then
            tend(k, i_prs_iau) = ri(k)*.99_wp*odt
            tend(k, i_pni_iau) = ni(k)*.95_wp*odt
          elseif (xdi < 0.1_wp*d0s) then
            tend(k, i_prs_iau) = 0._dp
            tend(k, i_pni_iau) = 0._dp
          else
            tend(k, i_prs_iau) = tps_iaus(idx_i,idx_i1)*odt
            tend(k, i_prs_iau) = min(real(ri(k)*.99_wp*odt, kind=dp), tend(k, i_prs_iau))
            tend(k, i_pni_iau) = tni_iaus(idx_i,idx_i1)*odt
            tend(k, i_pni_iau) = min(real(ni(k)*.95_wp*odt, kind=dp), tend(k, i_pni_iau))
          endif

          ! snow collecting cloud ice assumes di << ds and vti ~ 0
          lami = (am_i*cig(2)*oig1*ni(k)/ri(k))**obmi
          xdi = max(real(d0i, kind=dp), (bm_i + mu_i + 1.) * ilami(k))
          xmi = am_i*xdi**bm_i
          oxmi = 1./xmi
          if (rs(k) >= r_s(1)) then
            tend(k, i_prs_sci) = t1_qs_qi*rhof(k)*ef_si*ri(k)*smoe(k)
            tend(k, i_pni_sci) = tend(k, i_prs_sci) * oxmi
          endif

          ! rain collecting cloud ice assumes di << dr and vti= ~ 0
          if (rr(k) >= r_r(1) .and. mvd_r(k) > 4._wp*xdi) then
            lamr = 1._wp/ilamr(k)
            n0_r = nr(k)*org2*lamr**cre(2)
            tend(k, i_pri_rci) = rhof(k)*t1_qr_qi*ef_ri*ri(k)*n0_r * &
              ((lamr+fv_r)**(-cre(9)))
            tend(k, i_pnr_rci) = rhof(k)*t1_qr_qi*ef_ri*ni(k)*n0_r * &
              ((lamr+fv_r)**(-cre(9)))
            tend(k, i_pnr_rci) = min(real(nr(k)*odt, kind=dp), tend(k, i_pnr_rci))
            tend(k, i_png_rci) = tend(k, i_pnr_rci) * &
              max(min((10._wp**(-0.1*w1d(k)) + 0.1_wp), 1._wp), 0.1_wp)
            tend(k, i_pni_rci) = tend(k, i_pri_rci) * oxmi
            tend(k, i_prr_rci) = rhof(k)*t2_qr_qi*ef_ri*ni(k)*n0_r * &
              ((lamr+fv_r)**(-cre(8)))
            tend(k, i_prr_rci) = min(real(rr(k)*odt, kind=dp), tend(k, i_prr_rci))
            tend(k, i_prg_rci) = tend(k, i_pri_rci) + tend(k, i_prr_rci)
            tend(k, i_pbg_rci) = tend(k, i_prg_rci)/rho_i
          endif
        endif

        if (l_qs(k)) then
          c_snow = c_sqrd + (temp(k)-t0+1.5_wp)*(c_cube-c_sqrd)/(-30._wp+1.5_wp)
          c_snow = max(c_sqrd, min(c_snow, c_cube))
          tend(k, i_prs_sde) = c_snow*t1_subl(k)*diffu(k)*ssati(k)*rvs * (t1_qs_sd*smo1(k) + &
            t2_qs_sd*rhof2(k)*vsc2(k)*smof(k))
          if (tend(k, i_prs_sde) < 0._dp) then
            tend(k, i_prs_sde) = max(real(-rs(k)*odt, kind=dp), &
              tend(k, i_prs_sde), real(rate_max, kind=dp))
          else
            tend(k, i_prs_sde) = min(tend(k, i_prs_sde), real(rate_max, kind=dp))
          endif
        endif
        if (l_qg(k)) then
          if (ssati(k) < -eps) then
            n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
            t2_qg_sd = 0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
            tend(k, i_prg_gde) = c_cube*t1_subl(k)*diffu(k)*ssati(k)*rvs &
                * n0_g * (t1_qg_sd*ilamg(k)**cge(10,1) &
                + t2_qg_sd*vsc2(k)*rhof2(k)*ilamg(k)**cge(11,idx(k)))
            if (tend(k, i_prg_gde) < 0._wp) then
                tend(k, i_prg_gde) = max(real(-rg(k)*odt, kind=dp), &
                  tend(k, i_prg_gde), real(rate_max, kind=dp))
                tend(k, i_png_gde) = tend(k, i_prg_gde) * ng(k)/rg(k)
            else
                tend(k, i_prg_gde) = min(tend(k, i_prg_gde), real(rate_max, kind=dp))
            endif
          endif 
        endif
      endif 
    enddo
  end subroutine ice_processes


  subroutine melting(nz, rhof2, rho, temp, qvsi, tcond, diffu, vsc2, ssati, &
    delqvs, l_qs, rs, smof, smo0, smo1, l_qg, rg, ng, ilamg, idx, tend, dt, odt, t1_subl)
    !$acc routine vector
    !! melting of snow and graupel  
    use module_mp_tempo_params, only : t0, bm_i, mu_i, pi, c_sqrd, c_cube, d0s, &
      ntb_i, r_s, ef_si, r_r, fv_r, ef_ri, rho_i, t1_qs_sd, t2_qs_sd, eps, &
      t1_qg_sd, sc3, ogg2, cge, cgg, av_g, t1_qs_me, t2_qs_me, lvap0, olfus, &
      t1_qg_me, rho_w, rho_g, meters3_to_liters, timestep_conversion_rime_to_rain
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: dt, odt
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    logical, dimension(nz), intent(in) :: l_qs, l_qg
    real(wp), dimension(nz), intent(in) :: rhof2, rho, rs, &
      temp, qvsi, tcond, diffu, ssati, delqvs, vsc2, rg, ng
    real(dp), dimension(nz), intent(in) :: smof, smo0, smo1, ilamg
    integer, dimension(nz), intent(in) :: idx
    real(wp) :: tempc, otemp, rvs, melt_f, t2_qg_me, t2_qg_sd
    real(dp) :: n0_g, n0_melt, lamg
    integer :: k
    ! work array (size(rho)), passed in: an automatic array is a device-heap allocation per call
    real(wp), dimension(nz), intent(inout) :: t1_subl

    t1_subl = 0._wp
    call get_t1_subl(nz, rho, temp, qvsi, tcond, diffu, ssati, t1_subl)

    !$acc loop vector private(tempc, otemp, rvs, melt_f, t2_qg_me, t2_qg_sd, n0_g, &
    !$acc   n0_melt, lamg)
    do k = 1, nz
      otemp = 1._wp/temp(k)
      tempc = temp(k) - t0
      rvs = rho(k)*qvsi(k)

      if (temp(k) > t0) then
        if(l_qs(k)) then  
          tend(k, i_prr_sml) = (tempc*tcond(k)-lvap0*diffu(k)*delqvs(k)) * &
            (t1_qs_me*smo1(k) + t2_qs_me*rhof2(k)*vsc2(k)*smof(k))

          if (tend(k, i_prr_sml) > 0._dp) then
            tend(k, i_prr_sml) = tend(k, i_prr_sml) + 4218._wp*olfus*tempc * &
              (tend(k, i_prr_rcs)+tend(k, i_prs_scw))
            tend(k, i_prr_sml) = min(real(rs(k)*odt, kind=dp), &
              max(0._dp, tend(k, i_prr_sml)))
            tend(k, i_pnr_sml) = smo0(k)/rs(k)*tend(k, i_prr_sml) * 10.0_wp**(-0.25_wp*tempc) 
            tend(k, i_pnr_sml) = min(real(smo0(k)*odt, kind=dp), tend(k, i_pnr_sml))
          else
            tend(k, i_prr_sml) = 0._dp
            tend(k, i_pnr_sml) = 0._dp
            if (ssati(k) < 0._wp) then
              tend(k, i_prs_sde) = c_cube*t1_subl(k)*diffu(k)*ssati(k)*rvs * &
                (t1_qs_sd*smo1(k) + t2_qs_sd*rhof2(k)*vsc2(k)*smof(k))
              tend(k, i_prs_sde) = max(real(-rs(k)*odt, kind=dp), tend(k, i_prs_sde))
            endif
          endif
        endif 

        if (l_qg(k)) then
          n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
          n0_melt = ng(k)*ogg2*(1._dp/ilamg(k))**cge(2,1)
          if ((rg(k)*ng(k)) < 1.e-4_wp) then
            lamg = 1./ilamg(k)
            n0_melt = (1.e-4_wp/rg(k))*ogg2*lamg**cge(2,1)
          endif
          t2_qg_me = pi*4._wp * c_cube*olfus * &
            0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
          tend(k, i_prr_gml) = (tempc*tcond(k)-lvap0*diffu(k)*delqvs(k)) * &
            n0_melt*(t1_qg_me*ilamg(k)**cge(10,1) + &
            t2_qg_me*rhof2(k)*vsc2(k)*ilamg(k)**cge(11,idx(k)))
          tend(k, i_prr_gml) = min(real(rg(k)*odt, kind=dp), max(0._dp, tend(k, i_prr_gml)))
          if (tend(k, i_prr_gml) > 0._dp) then
            melt_f = max(0.05_wp, min(real(tend(k, i_prr_gml)*dt/rg(k), kind=wp),1._wp))
            ! 1000 is density water, 50 is lower limit (max ice density is 800)
            tend(k, i_pbg_gml) = meters3_to_liters*tend(k, i_prr_gml) / &
              max(min(melt_f*rho_g(idx(k)), rho_w), 50._wp)
            tend(k, i_pnr_gml) = tend(k, i_prr_gml)*ng(k)/rg(k) * 10.0_wp**(-0.33_wp*(temp(k)-t0))
          else
            tend(k, i_prr_gml) = 0._dp
            tend(k, i_pnr_gml) = 0._dp
            tend(k, i_pbg_gml) = 0._dp
            if (ssati(k) < 0._wp) then
              t2_qg_sd = 0.28_wp*sc3*sqrt(av_g(idx(k))) * cgg(11,idx(k))
              tend(k, i_prg_gde) = c_cube*t1_subl(k)*diffu(k)*ssati(k)*rvs * n0_g * &
                (t1_qg_sd*ilamg(k)**cge(10,1) + &
                t2_qg_sd*vsc2(k)*rhof2(k)*ilamg(k)**cge(11,idx(k)))
              tend(k, i_prg_gde) = max(real(-rg(k)*odt, kind=dp), tend(k, i_prg_gde))
              tend(k, i_png_gde) = tend(k, i_prg_gde) * ng(k)/rg(k)
            endif 
          endif 
        endif 
        !> @note
        !> if snow and graupel collected cloud water at temperatures above melting
        !> and if the timestep is too long, the melting process should have converted
        !> everything to rain
        !> 
        !> credit to Bjorn-Egil Nygaard for this find
        if (dt > timestep_conversion_rime_to_rain) then
          tend(k, i_prr_rcw) = tend(k, i_prr_rcw)+tend(k, i_prs_scw)+tend(k, i_prg_gcw)
          tend(k, i_prs_scw) = 0._dp
          tend(k, i_prg_gcw) = 0._dp
        endif
      endif 
    enddo
  end subroutine melting


  subroutine aerosol_scavenging(nz, temp, rho, rhof, visco, nwfa, nifa, &
    l_qr, nr, ilamr, mvd_r, l_qs, rs, smob, smoc, smoe, &
    l_qg, rg, ng, ilamg, idx, tend, odt)
    !$acc routine vector
    !! scavenging of aerosols by rain, snow, and graupel
    use module_mp_tempo_params, only : d0r, t1_qr_qc, fv_r, cre, &
      org2, r_s, t1_qs_qc, r_g, bm_g, mu_g, av_g, cge, cgg, pi, ogg2
    integer, intent(in) :: nz !! number of vertical levels (explicit-shape dummies: no descriptors)

    real(wp), intent(in) :: odt    
    real(wp), dimension(nz), intent(in) :: temp, rho, rhof, visco, nr, mvd_r, &
      nwfa, nifa, rs, rg, ng
    real(dp), dimension(nz), intent(in) :: smob, smoc, smoe, ilamg, ilamr
    integer, dimension(nz), intent(in) :: idx
    logical, dimension(nz), intent(in) :: l_qr, l_qs, l_qg
    real(dp), dimension(nz, n_tend), intent(inout) :: tend
    real(wp) :: ef_ra, ef_sa, ef_ga, t1_qg_qc 
    real(dp) :: n0_r, xds, xdg, n0_g, lamr
    real(wp), parameter :: wf_aerosol_size = 0.04e-6_wp
    real(wp), parameter :: if_aerosol_size = 0.8e-6_wp
    integer :: k

    !$acc loop vector private(ef_ra, ef_sa, ef_ga, t1_qg_qc, n0_r, xds, xdg, n0_g, lamr)
    do k = 1, nz
      if (l_qr(k) .and. mvd_r(k).gt. d0r) then
        ef_ra = aerosol_collection_efficiency(real(mvd_r(k), kind=dp), &
          wf_aerosol_size, visco(k), rho(k), temp(k), 'r')
        lamr = 1._dp/ilamr(k)
        n0_r = nr(k)*org2*lamr**cre(2)
        tend(k, i_pna_rca) = rhof(k)*t1_qr_qc*ef_ra*nwfa(k)*n0_r * &
          ((lamr+fv_r)**(-cre(9)))
        tend(k, i_pna_rca) = min(real(nwfa(k)*odt, kind=dp), &
          tend(k, i_pna_rca))
        ef_ra = aerosol_collection_efficiency(real(mvd_r(k), kind=dp), &
          if_aerosol_size, visco(k), rho(k), temp(k), 'r')
        tend(k, i_pnd_rcd) = rhof(k)*t1_qr_qc*ef_ra*nifa(k)*n0_r * &
          ((lamr+fv_r)**(-cre(9)))
        tend(k, i_pnd_rcd) = min(real(nifa(k)*odt, kind=dp), &
          tend(k, i_pnd_rcd))
      endif

      if (l_qs(k) .and. rs(k) > r_s(1)) then
        xds = smoc(k) / smob(k)
        ef_sa = aerosol_collection_efficiency(xds,wf_aerosol_size, &
          visco(k), rho(k), temp(k), 's')
        tend(k, i_pna_sca) = rhof(k)*t1_qs_qc*ef_sa*nwfa(k)*smoe(k)
        tend(k, i_pna_sca) = min(real(nwfa(k)*odt, kind=dp), &
          tend(k, i_pna_sca))
        ef_sa = aerosol_collection_efficiency(xds, if_aerosol_size, &
          visco(k), rho(k), temp(k), 's')
        tend(k, i_pnd_scd) = rhof(k)*t1_qs_qc*ef_sa*nifa(k)*smoe(k)
        tend(k, i_pnd_scd) = min(real(nifa(k)*odt, kind=dp), &
          tend(k, i_pnd_scd))
      endif

      if (l_qg(k) .and. rg(k) > r_g(1)) then
        xdg = (bm_g + mu_g + 1._dp) * ilamg(k)
        ef_ga = aerosol_collection_efficiency(xdg, wf_aerosol_size, &
          visco(k), rho(k), temp(k), 'g')
        t1_qg_qc = pi*.25_wp*av_g(idx(k)) * cgg(9,idx(k))
        n0_g = ng(k)*ogg2*(1._wp/ilamg(k))**cge(2,1)
        tend(k, i_pna_gca) = rhof(k)*t1_qg_qc*ef_ga*nwfa(k)*n0_g * &
          ilamg(k)**cge(9,idx(k))
        tend(k, i_pna_gca) = min(real(nwfa(k)*odt, kind=dp), &
          tend(k, i_pna_gca))
        ef_ga = aerosol_collection_efficiency(xdg, if_aerosol_size, &
          visco(k), rho(k), temp(k), 'g')
        tend(k, i_pnd_gcd) = rhof(k)*t1_qg_qc*ef_ga*nifa(k)*n0_g * &
          ilamg(k)**cge(9,idx(k))
        tend(k, i_pnd_gcd) = min(real(nifa(k)*odt, kind=dp), &
          tend(k, i_pnd_gcd))
      endif
    enddo
  end subroutine aerosol_scavenging

end module module_mp_tempo_main
