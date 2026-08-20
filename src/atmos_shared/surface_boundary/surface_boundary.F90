module surface_boundary_mod

! Optional NetCDF-driven surface boundary conditions.  The default LEGACY
! mode is deliberately inert so existing experiments retain their old paths.

#ifdef INTERNAL_FILE_NML
use mpp_mod, only: input_nml_file
#else
use fms_mod, only: open_namelist_file, close_file
#endif

use fms_mod, only: file_exist, check_nml_error, error_mesg, FATAL, WARNING, stdlog, &
                   mpp_pe, mpp_root_pe, uppercase
use time_manager_mod, only: time_type
use interpolator_mod, only: interpolate_type, interpolator_init, &
                            interpolator, interpolator_end, CONSTANT
use diag_manager_mod, only: register_diag_field, send_data
use constants_mod, only: grav, cp_air, stefan

implicit none
private

character(len=32)  :: surface_boundary_mode = 'legacy'
character(len=256) :: surface_temperature_file_name = 'surface_temperature.nc'
character(len=256) :: surface_temperature_field_name = 'surface_temperature'
character(len=256) :: internal_heat_file_name = 'internal_heat_flux.nc'
character(len=256) :: internal_heat_field_name = 'internal_heat_flux'
logical            :: apply_rayleigh_drag_heating = .true.

namelist /surface_boundary_nml/ surface_boundary_mode,                    &
     surface_temperature_file_name, surface_temperature_field_name,       &
     internal_heat_file_name, internal_heat_field_name,                   &
     apply_rayleigh_drag_heating

type(interpolate_type), save :: sst_interp, internal_heat_interp
real, allocatable, save :: prescribed_sst(:,:), internal_heat_flux(:,:)
real, allocatable, save :: radiative_t_surf(:,:), gp_internal_heat_tendency(:,:)
real, allocatable, save :: gp_absorbed_sw_flux(:,:), gp_absorbed_sw_tendency(:,:)

logical, save :: module_is_initialized = .false.
logical, save :: sst_interpolator_initialized = .false.
logical, save :: heat_interpolator_initialized = .false.

integer, save :: id_prescribed_t_surf = -1
integer, save :: id_internal_heat_flux = -1
integer, save :: id_radiative_t_surf = -1
integer, save :: id_gp_internal_heat_tendency = -1
integer, save :: id_gp_absorbed_sw_flux = -1
integer, save :: id_gp_absorbed_sw_tendency = -1

character(len=*), parameter :: mod_name = 'surface_boundary'

public :: surface_boundary_init, surface_boundary_end
public :: surface_boundary_is_fixed_sst, surface_boundary_is_gp
public :: surface_boundary_no_phase_changes
public :: surface_boundary_apply_fixed_sst
public :: surface_boundary_radiative_temperature
public :: surface_boundary_apply_gp_heat
public :: surface_boundary_apply_gp_sw_heat
public :: surface_boundary_apply_rayleigh_heating

contains

subroutine surface_boundary_init(lonb, latb, axes, Time)
  real, intent(in) :: lonb(:,:), latb(:,:)
  integer, intent(in) :: axes(:)
  type(time_type), intent(in) :: Time

  integer :: unit, io, ierr
  character(len=32) :: mode

  if (module_is_initialized) return

#ifdef INTERNAL_FILE_NML
  read(input_nml_file, nml=surface_boundary_nml, iostat=io)
  ierr = check_nml_error(io, 'surface_boundary_nml')
#else
  if (file_exist('input.nml')) then
    unit = open_namelist_file()
    ierr = 1
    do while (ierr /= 0)
      read(unit, nml=surface_boundary_nml, iostat=io, end=10)
      ierr = check_nml_error(io, 'surface_boundary_nml')
    enddo
10  call close_file(unit)
  endif
#endif

  if (mpp_pe() == mpp_root_pe()) write(stdlog(), nml=surface_boundary_nml)

  mode = uppercase(trim(surface_boundary_mode))
  select case (trim(mode))
  case ('LEGACY')
    module_is_initialized = .true.
    return
  case ('FIXED_SST', 'GP_SURFACE')
    continue
  case default
    call error_mesg(mod_name, 'surface_boundary_mode must be LEGACY, FIXED_SST, or GP_SURFACE', FATAL)
  end select
  surface_boundary_mode = trim(mode)

  allocate(internal_heat_flux(size(lonb,1)-1, size(latb,2)-1))
  allocate(radiative_t_surf(size(lonb,1)-1, size(latb,2)-1))
  allocate(gp_internal_heat_tendency(size(lonb,1)-1, size(latb,2)-1))
  allocate(gp_absorbed_sw_flux(size(lonb,1)-1, size(latb,2)-1))
  allocate(gp_absorbed_sw_tendency(size(lonb,1)-1, size(latb,2)-1))
  internal_heat_flux = 0.0
  radiative_t_surf = 0.0
  gp_internal_heat_tendency = 0.0
  gp_absorbed_sw_flux = 0.0
  gp_absorbed_sw_tendency = 0.0

  call interpolator_init(internal_heat_interp, trim(internal_heat_file_name), &
       lonb, latb, data_names=(/internal_heat_field_name/),                  &
       data_out_of_bounds=(/CONSTANT/))
  heat_interpolator_initialized = .true.
  call interpolator(internal_heat_interp, Time, internal_heat_flux, &
                    trim(internal_heat_field_name))

  if (any(internal_heat_flux < 0.0)) then
    call error_mesg(mod_name, 'internal_heat_flux must be non-negative (positive upward), in W m-2', FATAL)
  endif

  if (trim(mode) == 'FIXED_SST') then
    allocate(prescribed_sst(size(lonb,1)-1, size(latb,2)-1))
    call interpolator_init(sst_interp, trim(surface_temperature_file_name), &
         lonb, latb, data_names=(/surface_temperature_field_name/),         &
         data_out_of_bounds=(/CONSTANT/))
    sst_interpolator_initialized = .true.
    call interpolator(sst_interp, Time, prescribed_sst, &
                      trim(surface_temperature_field_name))
    if (any(prescribed_sst <= 0.0)) then
      call error_mesg(mod_name, 'surface_temperature must be positive and supplied in K', FATAL)
    endif
  endif

  id_internal_heat_flux = register_diag_field(mod_name, 'internal_heat_flux', &
       axes(1:2), Time, 'prescribed upward internal heat flux', 'W/m2')
  if (trim(mode) == 'FIXED_SST') then
    id_prescribed_t_surf = register_diag_field(mod_name, 'prescribed_t_surf', &
         axes(1:2), Time, 'prescribed physical surface temperature', 'K')
    id_radiative_t_surf = register_diag_field(mod_name, 'radiative_t_surf', &
         axes(1:2), Time, 'effective SOCRATES surface radiative temperature', 'K')
  else
    id_gp_internal_heat_tendency = register_diag_field(mod_name, &
         'gp_internal_heat_tendency', axes(1:2), Time, &
         'lowest-layer temperature tendency from internal heat', 'K/s')
    id_gp_absorbed_sw_flux = register_diag_field(mod_name, &
         'gp_absorbed_sw_flux', axes(1:2), Time, &
         'net downward SOCRATES SW deposited in the lowest layer', 'W/m2')
    id_gp_absorbed_sw_tendency = register_diag_field(mod_name, &
         'gp_absorbed_sw_tendency', axes(1:2), Time, &
         'lowest-layer temperature tendency from bottom SW absorption', 'K/s')
    call error_mesg(mod_name, &
         'GP_SURFACE deposits net downward SOCRATES SW at the lower boundary into the lowest atmospheric layer.', &
         WARNING)
  endif

  module_is_initialized = .true.
end subroutine surface_boundary_init


logical function surface_boundary_is_fixed_sst()
  surface_boundary_is_fixed_sst = module_is_initialized .and. &
       trim(surface_boundary_mode) == 'FIXED_SST'
end function surface_boundary_is_fixed_sst


logical function surface_boundary_is_gp()
  surface_boundary_is_gp = module_is_initialized .and. &
       trim(surface_boundary_mode) == 'GP_SURFACE'
end function surface_boundary_is_gp


logical function surface_boundary_no_phase_changes()
  surface_boundary_no_phase_changes = surface_boundary_is_fixed_sst() .or. &
                                      surface_boundary_is_gp()
end function surface_boundary_no_phase_changes


logical function surface_boundary_apply_rayleigh_heating()
  surface_boundary_apply_rayleigh_heating = apply_rayleigh_drag_heating
end function surface_boundary_apply_rayleigh_heating


subroutine surface_boundary_apply_fixed_sst(t_surf, delta_t_surf, Time)
  real, intent(inout) :: t_surf(:,:)
  real, intent(out), optional :: delta_t_surf(:,:)
  type(time_type), intent(in), optional :: Time
  logical :: used

  if (.not. surface_boundary_is_fixed_sst()) return
  if (any(shape(t_surf) /= shape(prescribed_sst))) then
    call error_mesg(mod_name, 't_surf shape does not match prescribed SST field', FATAL)
  endif
  if (present(delta_t_surf)) delta_t_surf = prescribed_sst - t_surf
  t_surf = prescribed_sst
  if (present(Time)) then
    if (id_prescribed_t_surf > 0) used = send_data(id_prescribed_t_surf, prescribed_sst, Time)
    if (id_internal_heat_flux > 0) used = send_data(id_internal_heat_flux, internal_heat_flux, Time)
  endif
end subroutine surface_boundary_apply_fixed_sst


subroutine surface_boundary_radiative_temperature(t_surf, emissivity, t_rad, Time)
  real, intent(in) :: t_surf(:,:), emissivity
  real, intent(out) :: t_rad(:,:)
  type(time_type), intent(in), optional :: Time
  logical :: used

  t_rad = t_surf
  if (.not. surface_boundary_is_fixed_sst()) return
  if (emissivity <= 0.0) then
    call error_mesg(mod_name, 'SOCRATES surface emissivity must be positive for fixed-SST internal heat', FATAL)
  endif
  radiative_t_surf = (t_surf**4 + internal_heat_flux/(emissivity*stefan))**0.25
  t_rad = radiative_t_surf
  if (present(Time)) then
    if (id_radiative_t_surf > 0) used = send_data(id_radiative_t_surf, radiative_t_surf, Time)
    if (id_internal_heat_flux > 0) used = send_data(id_internal_heat_flux, internal_heat_flux, Time)
  endif
end subroutine surface_boundary_radiative_temperature


subroutine surface_boundary_apply_gp_heat(dt_tg, p_half, num_levels, Time)
  real, intent(inout) :: dt_tg(:,:,:)
  real, intent(in) :: p_half(:,:,:)
  integer, intent(in) :: num_levels
  type(time_type), intent(in), optional :: Time
  real :: delta_p(size(dt_tg,1), size(dt_tg,2))
  logical :: used

  if (.not. surface_boundary_is_gp()) return
  delta_p = p_half(:,:,num_levels+1) - p_half(:,:,num_levels)
  if (any(delta_p <= 0.0)) then
    call error_mesg(mod_name, 'non-positive lowest-layer pressure thickness', FATAL)
  endif
  gp_internal_heat_tendency = grav*internal_heat_flux/(cp_air*delta_p)
  dt_tg(:,:,num_levels) = dt_tg(:,:,num_levels) + gp_internal_heat_tendency
  if (present(Time)) then
    if (id_gp_internal_heat_tendency > 0) used = send_data( &
         id_gp_internal_heat_tendency, gp_internal_heat_tendency, Time)
    if (id_internal_heat_flux > 0) used = send_data(id_internal_heat_flux, internal_heat_flux, Time)
  endif
end subroutine surface_boundary_apply_gp_heat


subroutine surface_boundary_apply_gp_sw_heat(dt_tg, p_half, num_levels, &
                                              net_surf_sw_down, Time)
  real, intent(inout) :: dt_tg(:,:,:)
  real, intent(in) :: p_half(:,:,:), net_surf_sw_down(:,:)
  integer, intent(in) :: num_levels
  type(time_type), intent(in), optional :: Time
  real :: delta_p(size(dt_tg,1), size(dt_tg,2))
  logical :: used

  if (.not. surface_boundary_is_gp()) return
  if (any(shape(net_surf_sw_down) /= shape(delta_p))) then
    call error_mesg(mod_name, 'bottom SW flux shape does not match the atmospheric grid', FATAL)
  endif
  delta_p = p_half(:,:,num_levels+1) - p_half(:,:,num_levels)
  if (any(delta_p <= 0.0)) then
    call error_mesg(mod_name, 'non-positive lowest-layer pressure thickness', FATAL)
  endif

  ! The GP lower boundary has no material heat reservoir.  Deposit only the
  ! downward part of the net SW flux in the lowest atmospheric layer so that
  ! radiation reaching the bottom does not disappear from the model energy budget.
  gp_absorbed_sw_flux = max(net_surf_sw_down, 0.0)
  gp_absorbed_sw_tendency = grav*gp_absorbed_sw_flux/(cp_air*delta_p)
  dt_tg(:,:,num_levels) = dt_tg(:,:,num_levels) + gp_absorbed_sw_tendency

  if (present(Time)) then
    if (id_gp_absorbed_sw_flux > 0) used = send_data( &
         id_gp_absorbed_sw_flux, gp_absorbed_sw_flux, Time)
    if (id_gp_absorbed_sw_tendency > 0) used = send_data( &
         id_gp_absorbed_sw_tendency, gp_absorbed_sw_tendency, Time)
  endif
end subroutine surface_boundary_apply_gp_sw_heat


subroutine surface_boundary_end()
  if (.not. module_is_initialized) return
  if (sst_interpolator_initialized) call interpolator_end(sst_interp)
  if (heat_interpolator_initialized) call interpolator_end(internal_heat_interp)
  if (allocated(prescribed_sst)) deallocate(prescribed_sst)
  if (allocated(internal_heat_flux)) deallocate(internal_heat_flux)
  if (allocated(radiative_t_surf)) deallocate(radiative_t_surf)
  if (allocated(gp_internal_heat_tendency)) deallocate(gp_internal_heat_tendency)
  if (allocated(gp_absorbed_sw_flux)) deallocate(gp_absorbed_sw_flux)
  if (allocated(gp_absorbed_sw_tendency)) deallocate(gp_absorbed_sw_tendency)
  sst_interpolator_initialized = .false.
  heat_interpolator_initialized = .false.
  module_is_initialized = .false.
end subroutine surface_boundary_end

end module surface_boundary_mod
