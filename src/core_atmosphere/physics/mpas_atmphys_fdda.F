! MPAS-A analysis and scale-selective nudging.
! Based on O. Russell Bullock Jr.'s MPAS FDDA (2016), migrated and extended
! by Yiyuan Cheng with spatial filtering, regional masks and layer selection.
module mpas_atmphys_fdda
   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_log, only: mpas_log_write
   use mpas_timekeeping
   use mpas_stream_manager, only: MPAS_stream_mgr_get_property
   use mpas_dmpar, only: mpas_dmpar_sum_real_array
   use mpas_constants, only: rvord
   use mpas_geometry_utils, only: mpas_distance
   use mpas_atmphys_diffusion, only: filter_fdda_tendency
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: apply_fdda, guard_fdda_input

#include "mpas_halo_interface.inc"

   type :: selection
      logical, pointer :: enabled, in_pbl
      integer, pointer :: lower, upper
      real(RKIND), pointer :: rate, z_start, z_full
   end type

contains

   subroutine get_selection(configs, name, opts)
      type(mpas_pool_type), intent(in) :: configs
      character(*), intent(in) :: name
      type(selection), intent(out) :: opts
      character(len=32) :: key

      key = 'config_fdda_'//name
      call mpas_pool_get_config(configs, trim(key), opts%enabled)
      call mpas_pool_get_config(configs, trim(key)//'_coef', opts%rate)
      call mpas_pool_get_config(configs, trim(key)//'_in_pbl', opts%in_pbl)
      call mpas_pool_get_config(configs, trim(key)//'_min_layer', opts%lower)
      call mpas_pool_get_config(configs, trim(key)//'_max_layer', opts%upper)
      call mpas_pool_get_config(configs, trim(key)//'_z_start', opts%z_start)
      call mpas_pool_get_config(configs, trim(key)//'_z_full', opts%z_full)
      if (.not. opts%enabled) return
      if (opts%lower < 0 .or. opts%upper < 0 .or. (opts%upper > 0 .and. opts%upper <= opts%lower)) &
         call fail(trim(key)//' requires 0 <= min_layer < max_layer or max_layer=0.')
      if (.not. all(ieee_is_finite([opts%rate, opts%z_start, opts%z_full])) .or. opts%rate < 0 .or. &
          opts%z_start < 0 .or. opts%z_full < opts%z_start) &
         call fail(trim(key)//' requires a nonnegative rate and 0 <= z_start <= z_full in metres AGL.')
   end subroutine

   subroutine fail(message)
      character(*), intent(in) :: message
      call mpas_log_write('FDDA: '//message, messageType=MPAS_LOG_CRIT)
   end subroutine

   ! MPAS can issue only a warning when a variable is absent. Mark the
   ! enabled arrays before each read so missing data cannot reuse a
   ! previous record or silently turn into a zero forcing target.
   subroutine guard_fdda_input(domain, restart, before_read)
      type(domain_type), intent(inout) :: domain
      logical, intent(in) :: restart, before_read
      type(mpas_pool_type), pointer :: configs, fdda, mesh
      character(len=StrKIND), pointer :: scheme
      character(len=9) :: suffix
      logical, pointer :: uv, t, q
      integer, pointer :: nc

      configs => domain%blocklist%configs
      call mpas_pool_get_config(configs, 'config_fdda_scheme', scheme)
      if (scheme == 'off') return
      call mpas_pool_get_config(configs, 'config_fdda_uv', uv)
      call mpas_pool_get_config(configs, 'config_fdda_t', t)
      call mpas_pool_get_config(configs, 'config_fdda_q', q)
      call mpas_pool_get_subpool(domain%blocklist%structs, 'mesh', mesh)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nc)
      call mpas_pool_get_subpool(domain%blocklist%structs, 'fdda', fdda)
      suffix = merge('_fdda_old','_fdda_new',restart)
      if (uv) then
         call check_field('u'//suffix)
         call check_field('v'//suffix)
      end if
      if (t) call check_field('th'//suffix)
      if (q) call check_field('qv'//suffix)
   contains
      subroutine check_field(name)
         character(*), intent(in) :: name
         real(RKIND), pointer :: target(:,:)
         call mpas_pool_get_array(fdda, name, target)
         if (before_read) then
            target(:,1:nc) = huge(1.0_RKIND)
         else
            if (.not. all(ieee_is_finite(target(:,1:nc)))) call fail('Nonfinite values in '//name)
            ! Includes the default NetCDF floating-point fill value (~9.97e36).
            if (any(abs(target(:,1:nc)) >= 1.e30_RKIND)) call fail('Missing variable or fill values in '//name)
         end if
      end subroutine
   end subroutine guard_fdda_input

   ! The timestamp labels the beginning of the interpolation window. Per
   ! the original preprocessing convention its payload is the NEXT target.
   subroutine forcing_phase(domain, stamp, interval, first, restart, fraction, advance)
      type(domain_type), intent(inout) :: domain
      character(*), intent(in) :: stamp
      real(RKIND), intent(in) :: interval
      logical, intent(in) :: first, restart
      real(RKIND), intent(out) :: fraction
      logical, intent(out) :: advance
      type(MPAS_Time_Type) :: origin, now, finish
      type(MPAS_TimeInterval_Type) :: period, step, cadence
      character(len=StrKIND) :: text
      integer :: ierr
      real(RKIND) :: elapsed

      if (len_trim(stamp) == 0) call fail('No fdda input was read. Check streams.atmosphere and the reference time.')
      if (.not. ieee_is_finite(interval) .or. interval <= 0) call fail('config_fdda_int must be positive.')
      call mpas_set_time(origin, dateTimeString=stamp, ierr=ierr)
      if (ierr /= 0) call fail('Invalid fdda timestamp '//trim(stamp))
      call mpas_set_timeInterval(period, dt=interval, ierr=ierr)
      if (ierr /= 0) call fail('Invalid config_fdda_int.')
      now = mpas_get_clock_time(domain%clock, MPAS_NOW, ierr)
      step = mpas_get_clock_timestep(domain%clock, ierr)
      finish = origin + period
      if (first) then
         call MPAS_stream_mgr_get_property(domain%streamManager, 'fdda', MPAS_STREAM_PROPERTY_RECORD_INTV, &
                                           text, direction=MPAS_STREAM_INPUT, ierr=ierr)
         if (ierr /= 0 .or. trim(text) == 'none') call fail('Set an input_interval for the fdda stream.')
         call mpas_set_timeInterval(cadence, timeString=text, ierr=ierr)
         if (ierr /= 0) call fail('Cannot parse the fdda record interval.')
         if (period /= cadence) call fail('config_fdda_int must match the fdda input record interval.')
         if (step >= period) call fail('Use a model step shorter than config_fdda_int.')
         if (.not. restart .and. now /= origin) call fail('Align the cold start with an fdda input time.')
      end if
      if (now < origin .or. now >= finish) call fail('Model time outside the fdda window starting '//trim(stamp))
      call mpas_get_timeInterval(now - origin, dt=elapsed, ierr=ierr)
      if (ierr /= 0) call fail('Cannot compute elapsed time in fdda window.')
      fraction = elapsed / interval
      ! Compare clock values, not rounded single-precision seconds. Save the
      ! left endpoint before the next stream read and any boundary restart.
      advance = (now + step >= finish)
   end subroutine

   ! One call per MPI rank, outside worksharing regions. Every rank enters
   ! the same sequence of collectives irrespective of its local mask.
   subroutine apply_fdda(domain, exchange_halo_group, stamp, itimestep)
      type(domain_type), intent(inout) :: domain
      procedure(halo_exchange_routine) :: exchange_halo_group
      character(*), intent(in) :: stamp
      integer, intent(in) :: itimestep
      type(block_type), pointer :: block
      type(mpas_pool_type), pointer :: configs, mesh, state, diag, diag_physics, tend_physics, fdda
      type(selection) :: uv, t, q
      character(len=StrKIND), pointer :: scheme, les, pbl
      logical, pointer :: restart, spatial, diffusion, legacy, mean_mode
      logical :: first, advance, cold, use_pbl
      integer, pointer :: index_qv, nc, nz
      integer, dimension(:), pointer :: kpbl
      real(RKIND), pointer :: interval
      real(RKIND), dimension(:,:), pointer :: u, v, theta_m, qv, zgrid
      real(RKIND), dimension(:,:,:), pointer :: scalars
      real(RKIND), dimension(:), pointer :: area
      real(RKIND), allocatable :: mask(:)
      real(RKIND) :: fraction

      block => domain%blocklist
      configs => block%configs
      call mpas_pool_get_config(configs, 'config_fdda_scheme', scheme)
      if (scheme == 'off') return
      if (scheme /= 'analysis' .and. scheme /= 'scaled') call fail('Unknown config_fdda_scheme: '//trim(scheme))
      if (associated(block%next)) call fail('Use one local block per MPI rank for synchronized filtering.')
      first = itimestep == 1
      call mpas_pool_get_config(configs, 'config_do_restart', restart)
      call mpas_pool_get_config(configs, 'config_fdda_int', interval)
      call mpas_pool_get_config(configs, 'config_les_model', les)
      call mpas_pool_get_config(configs, 'config_pbl_scheme', pbl)
      call mpas_pool_get_config(configs, 'config_nudging_with_spatial_filter', spatial)
      call mpas_pool_get_config(configs, 'config_diffusion_filter', diffusion)
      call mpas_pool_get_config(configs, 'config_gaussian_filter', legacy)
      call mpas_pool_get_config(configs, 'config_fdda_horizontal_mean', mean_mode)
      if (legacy) call fail("Direct Gaussian convolution was retired. Set config_gaussian_filter=.false., "// &
            "config_diffusion_filter=.true., config_nudging_with_spatial_filter=.true. and config_filter_shape='gaussian'.")
      if (spatial .and. .not. diffusion) call fail('Spatial filtering requires config_diffusion_filter=.true.')
      if (mean_mode .and. spatial) call fail('Select horizontal mean or diffusion, not both.')
      call get_selection(configs, 'uv', uv)
      call get_selection(configs, 't', t)
      call get_selection(configs, 'q', q)
      call forcing_phase(domain, stamp, interval, first, restart, fraction, advance)
      cold = first .and. .not. restart

      call mpas_pool_get_subpool(block%structs, 'mesh', mesh)
      call mpas_pool_get_subpool(block%structs, 'state', state)
      call mpas_pool_get_subpool(block%structs, 'diag', diag)
      call mpas_pool_get_subpool(block%structs, 'fdda', fdda)
      call mpas_pool_get_subpool(block%structs, 'tend_physics', tend_physics)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nc)
      call mpas_pool_get_dimension(mesh, 'nVertLevels', nz)
      call mpas_pool_get_array(mesh, 'zgrid', zgrid)
      call mpas_pool_get_array(mesh, 'areaCell', area)
      call mpas_pool_get_array(diag, 'uReconstructZonal', u)
      call mpas_pool_get_array(diag, 'uReconstructMeridional', v)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 1)
      call mpas_pool_get_array(state, 'scalars', scalars, 1)
      call mpas_pool_get_dimension(state, 'index_qv', index_qv)
      if (index_qv < 1 .or. index_qv > size(scalars,1)) call fail('This build requires an active water vapor scalar.')
      qv => scalars(index_qv,:,:)

      ! Do not even request kpbl when the diagnostic is not populated.
      use_pbl = les == 'none' .and. (pbl == 'bl_mynn' .or. pbl == 'bl_ysu')
      nullify(kpbl)
      if (use_pbl) then
         call mpas_pool_get_subpool(block%structs, 'diag_physics', diag_physics)
         call mpas_pool_get_array(diag_physics, 'kpbl', kpbl)
         if (.not. associated(kpbl)) call fail('PBL scheme selected without a kpbl diagnostic.')
      else if (first) then
         if ((uv%enabled .and. .not. uv%in_pbl) .or. (t%enabled .and. .not. t%in_pbl) .or. &
             (q%enabled .and. .not. q%in_pbl)) &
            call mpas_log_write('FDDA: ignoring legacy PBL exclusions in LES or without a PBL scheme. '// &
               'Use z_start and z_full in metres AGL.', messageType=MPAS_LOG_WARN)
      end if

      allocate(mask(nc))
      call horizontal_weights(configs, mesh, scheme, mask)
      if (first) call mpas_log_write('FDDA: active, first window starts at '//trim(stamp)//', fraction $r', &
                                     realArgs=(/fraction/))
      call component('u', 'rufddaten', uv, u)
      call component('v', 'rvfddaten', uv, v)
      call component('th', 'rthfddaten', t, theta_m)
      call component('qv', 'rqvfddaten', q, qv)

   contains
      subroutine component(name, tendency, opts, model)
         character(*), intent(in) :: name, tendency
         type(selection), intent(in) :: opts
         real(RKIND), intent(in) :: model(:,:)
         real(RKIND), dimension(:,:), pointer :: old, new, field
         real(RKIND) :: value, agl
         integer :: i, k, lowest

         call mpas_pool_get_array(tend_physics, tendency, field)
         field(:,:) = 0.0_RKIND
         if (.not. opts%enabled) return
         call mpas_pool_get_array(fdda, name//'_fdda_old', old)
         call mpas_pool_get_array(fdda, name//'_fdda_new', new)
         do i=1,nc
            do k=1,nz
               value = model(k,i)
               ! th_fdda_* contains dry potential temperature. The coupled
               ! tendency is converted to theta_m once in todynamics.
               if (name == 'th') value = value / (1.0_RKIND + rvord*qv(k,i))
               if (cold) old(k,i) = value
               field(k,i) = opts%rate * ((old(k,i)-value) + fraction*(new(k,i)-old(k,i)))
            end do
         end do
         if (advance) old(:,1:nc) = new(:,1:nc)
         if (.not. all(ieee_is_finite(field(:,1:nc)))) call fail('Nonfinite raw tendency for '//name)

         if (mean_mode) then
            call mean_tendency(domain, area, field, nc, nz)
         else if (spatial) then
            call filter_fdda_tendency(domain, exchange_halo_group, mesh, tend_physics, configs, field, 1, nc, 1, nz)
         end if

         ! Constrain the large-scale increment, never the input state.
         ! Multiplying smooth weights twice would distort their transition.
         do i=1,nc
            lowest = opts%lower
            if (use_pbl .and. .not. opts%in_pbl) lowest = max(lowest, kpbl(i))
            do k=1,nz
               if (k <= lowest .or. (opts%upper > 0 .and. k > opts%upper)) then
                  field(k,i) = 0.0_RKIND
               else
                  agl = 0.5_RKIND*(zgrid(k,i) + zgrid(k+1,i)) - zgrid(1,i)
                  field(k,i) = field(k,i)*mask(i)*height_weight(agl, opts%z_start, opts%z_full)
               end if
            end do
         end do
      end subroutine
   end subroutine apply_fdda

   pure real(RKIND) function height_weight(z, start, full) result(weight)
      real(RKIND), intent(in) :: z, start, full
      if (z >= full) then
         weight = 1.0_RKIND
      else if (z <= start) then
         weight = 0.0_RKIND
      else
         weight = 0.5_RKIND * (1.0_RKIND - cos(acos(-1.0_RKIND)*(z-start)/(full-start)))
      end if
   end function

   ! Average errors over the whole domain on each model level. On flat,
   ! homogeneous terrain this leaves the horizontal fluctuations unforced.
   subroutine mean_tendency(domain, area, field, nc, nz)
      type(domain_type), intent(in) :: domain
      real(RKIND), intent(in) :: area(:)
      real(RKIND), intent(inout) :: field(:,:)
      integer, intent(in) :: nc, nz
      real(R8KIND) :: sums(nz+1)
      real(RKIND) :: totals(nz+1)
      integer :: i

      sums = 0.0_R8KIND
      do i=1,nc
         sums(1:nz) = sums(1:nz) + real(area(i),R8KIND)*real(field(:,i),R8KIND)
         sums(nz+1) = sums(nz+1) + real(area(i),R8KIND)
      end do
      call mpas_dmpar_sum_real_array(domain%dminfo, nz+1, real(sums,RKIND), totals)
      if (totals(nz+1) <= 0) call fail('Nonpositive total cell area.')
      do i=1,nc
         field(:,i) = totals(1:nz)/totals(nz+1)
      end do
   end subroutine


   subroutine horizontal_weights(configs, mesh, scheme, weights)
      type(mpas_pool_type), intent(in) :: configs, mesh
      character(*), intent(in) :: scheme
      real(RKIND), intent(out) :: weights(:)
      integer :: nCells, i
      integer, pointer :: nEdgesOnCell(:), edgesOnCell(:,:)
      real(RKIND), pointer :: dx(:), fdda_scale_min, fdda_scale_max, sphere_radius
      real(RKIND), pointer :: xCell(:), yCell(:), zCell(:), latCell(:), lonCell(:)
      real(RKIND), pointer :: config_fdda_mask_lon0, config_fdda_mask_lat0
      real(RKIND), pointer :: config_fdda_mask_radius, config_fdda_mask_transition
      real(RKIND), pointer :: config_fdda_mask_radius_x, config_fdda_mask_radius_y, config_fdda_mask_rotation
      real(RKIND), pointer :: config_fdda_mask_lon_min, config_fdda_mask_lon_max
      real(RKIND), pointer :: config_fdda_mask_lat_min, config_fdda_mask_lat_max
      real(RKIND) :: dist_center, pi_rkind, lon0_rad, lat0_rad, lon_diff
      real(RKIND) :: east_dist, north_dist, ellipse_radius_x, ellipse_radius_y
      real(RKIND) :: box_lon_width, box_lon_center, box_lat_min, box_lat_max
      real(RKIND) :: box_lat_center, box_half_width_x, box_half_width_y
      real(RKIND) :: center_xyz(3), cell_xyz(3), spacing
      logical, pointer :: on_a_sphere, config_fdda_region_mask
      character(len=StrKIND), pointer :: config_fdda_mask_type
      logical :: scaled
      nCells = size(weights)
      weights = 1.0_RKIND
      call mpas_pool_get_config(configs, 'config_fdda_region_mask', config_fdda_region_mask)
      call mpas_pool_get_config(configs, 'config_fdda_mask_type', config_fdda_mask_type)
      scaled = config_fdda_region_mask .and. config_fdda_mask_type == 'scaled'
      if (config_fdda_region_mask .and. .not. scaled) then
         call mpas_pool_get_config(mesh, 'on_a_sphere', on_a_sphere)
         if (.not. on_a_sphere) call fail('Geographic masks require a spherical mesh.')
         call mpas_pool_get_config(mesh, 'sphere_radius', sphere_radius)
         call mpas_pool_get_config(configs,'config_fdda_mask_lon0',config_fdda_mask_lon0)
         call mpas_pool_get_config(configs,'config_fdda_mask_lat0',config_fdda_mask_lat0)
         call mpas_pool_get_config(configs,'config_fdda_mask_radius',config_fdda_mask_radius)
         call mpas_pool_get_config(configs,'config_fdda_mask_radius_x',config_fdda_mask_radius_x)
         call mpas_pool_get_config(configs,'config_fdda_mask_radius_y',config_fdda_mask_radius_y)
         call mpas_pool_get_config(configs,'config_fdda_mask_rotation',config_fdda_mask_rotation)
         call mpas_pool_get_config(configs,'config_fdda_mask_lon_min',config_fdda_mask_lon_min)
         call mpas_pool_get_config(configs,'config_fdda_mask_lon_max',config_fdda_mask_lon_max)
         call mpas_pool_get_config(configs,'config_fdda_mask_lat_min',config_fdda_mask_lat_min)
         call mpas_pool_get_config(configs,'config_fdda_mask_lat_max',config_fdda_mask_lat_max)
         call mpas_pool_get_config(configs,'config_fdda_mask_transition',config_fdda_mask_transition)
         call mpas_pool_get_array(mesh,'xCell',xCell)
         call mpas_pool_get_array(mesh,'yCell',yCell)
         call mpas_pool_get_array(mesh,'zCell',zCell)
         call mpas_pool_get_array(mesh,'latCell',latCell)
         call mpas_pool_get_array(mesh,'lonCell',lonCell)

         pi_rkind = acos(-1.0_RKIND)
         lon0_rad = config_fdda_mask_lon0 * pi_rkind / 180.0_RKIND
         lat0_rad = config_fdda_mask_lat0 * pi_rkind / 180.0_RKIND

         select case (trim(config_fdda_mask_type))
            case ("circle")
               center_xyz(1) = sphere_radius * cos(lat0_rad) * cos(lon0_rad)
               center_xyz(2) = sphere_radius * cos(lat0_rad) * sin(lon0_rad)
               center_xyz(3) = sphere_radius * sin(lat0_rad)

               do i = 1, nCells
                  cell_xyz(1) = xCell(i)
                  cell_xyz(2) = yCell(i)
                  cell_xyz(3) = zCell(i)
                  dist_center = mpas_distance(cell_xyz, center_xyz, on_a_sphere)
                  weights(i) = radial_taper_weight(dist_center, config_fdda_mask_radius, &
                                                          config_fdda_mask_transition)
               enddo

            case ("ellipse")
               ellipse_radius_x = config_fdda_mask_radius_x
               ellipse_radius_y = config_fdda_mask_radius_y
               if (ellipse_radius_x <= 0.0_RKIND) ellipse_radius_x = config_fdda_mask_radius
               if (ellipse_radius_y <= 0.0_RKIND) ellipse_radius_y = config_fdda_mask_radius

               do i = 1, nCells
                  lon_diff = shortest_lon_diff_rad(lonCell(i), lon0_rad)
                  east_dist = sphere_radius * cos(lat0_rad) * lon_diff
                  north_dist = sphere_radius * (latCell(i) - lat0_rad)
                  weights(i) = ellipse_taper_weight(east_dist, north_dist, &
                       ellipse_radius_x, ellipse_radius_y, config_fdda_mask_rotation, &
                       config_fdda_mask_transition)
               enddo

            case ("box")
               box_lon_width = config_fdda_mask_lon_max - config_fdda_mask_lon_min
               if (box_lon_width < 0.0_RKIND) box_lon_width = box_lon_width + 360.0_RKIND
               if (box_lon_width <= 0.0_RKIND) box_lon_width = 360.0_RKIND
               box_lon_center = wrap_lon_rad((config_fdda_mask_lon_min + 0.5_RKIND * box_lon_width) * &
                    pi_rkind / 180.0_RKIND)
               box_lon_width = box_lon_width * pi_rkind / 180.0_RKIND

               box_lat_min = min(config_fdda_mask_lat_min, config_fdda_mask_lat_max) * pi_rkind / 180.0_RKIND
               box_lat_max = max(config_fdda_mask_lat_min, config_fdda_mask_lat_max) * pi_rkind / 180.0_RKIND
               box_lat_center = 0.5_RKIND * (box_lat_min + box_lat_max)
               box_half_width_x = 0.5_RKIND * sphere_radius * abs(cos(box_lat_center)) * box_lon_width
               box_half_width_y = 0.5_RKIND * sphere_radius * max(0.0_RKIND, box_lat_max - box_lat_min)

               do i = 1, nCells
                  lon_diff = shortest_lon_diff_rad(lonCell(i), box_lon_center)
                  east_dist = sphere_radius * cos(box_lat_center) * lon_diff
                  north_dist = sphere_radius * (latCell(i) - box_lat_center)
                  weights(i) = box_taper_weight(east_dist, north_dist, &
                       box_half_width_x, box_half_width_y, config_fdda_mask_transition)
               enddo


            case default
               call fail('Unknown config_fdda_mask_type: '//trim(config_fdda_mask_type))
         end select
      end if
      if (scaled .or. scheme == 'scaled') then
         call mpas_pool_get_config(configs, 'config_fdda_scale_min', fdda_scale_min)
         call mpas_pool_get_config(configs, 'config_fdda_scale_max', fdda_scale_max)
         call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
         call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
         call mpas_pool_get_array(mesh, 'dcEdge', dx)
         do i=1,nCells
            ! Cell and edge indices are unrelated and both change with the decomposition.
            spacing = sum(dx(edgesOnCell(1:nEdgesOnCell(i),i)))/real(nEdgesOnCell(i),RKIND)
            weights(i) = weights(i)*resolution_taper_weight(spacing, fdda_scale_min, fdda_scale_max)
         end do
      end if
   end subroutine

   pure real(kind=RKIND) function resolution_taper_weight(dx, scale_min, scale_max)
      implicit none
      real(kind=RKIND), intent(in) :: dx, scale_min, scale_max

      if (scale_max <= scale_min) then
         if (dx >= scale_max) then
            resolution_taper_weight = 1.0_RKIND
         else
            resolution_taper_weight = 0.0_RKIND
         endif
      else if (dx <= scale_min) then
         resolution_taper_weight = 0.0_RKIND
      else if (dx >= scale_max) then
         resolution_taper_weight = 1.0_RKIND
      else
         resolution_taper_weight = (dx - scale_min) / (scale_max - scale_min)
      endif
   end function resolution_taper_weight


   pure real(kind=RKIND) function radial_taper_weight(dist, radius_outer, transition_width)
      implicit none
      real(kind=RKIND), intent(in) :: dist, radius_outer, transition_width
      real(kind=RKIND) :: radius_inner, pi_rkind

      pi_rkind = acos(-1.0_RKIND)

      if (transition_width <= 0.0_RKIND) then
         if (dist <= radius_outer) then
            radial_taper_weight = 1.0_RKIND
         else
            radial_taper_weight = 0.0_RKIND
         endif
         return
      endif

      radius_inner = max(0.0_RKIND, radius_outer - transition_width)

      if (dist <= radius_inner) then
         radial_taper_weight = 1.0_RKIND
      else if (dist >= radius_outer) then
         radial_taper_weight = 0.0_RKIND
      else
         radial_taper_weight = 0.5_RKIND * (1.0_RKIND + &
              cos(pi_rkind * (dist - radius_inner) / (radius_outer - radius_inner)))
      endif
   end function radial_taper_weight


   pure real(kind=RKIND) function wrap_lon_rad(lon)
      implicit none
      real(kind=RKIND), intent(in) :: lon
      real(kind=RKIND) :: pi_rkind

      pi_rkind = acos(-1.0_RKIND)
      wrap_lon_rad = modulo(lon + pi_rkind, 2.0_RKIND * pi_rkind) - pi_rkind
   end function wrap_lon_rad


   pure real(kind=RKIND) function shortest_lon_diff_rad(lon, lon0)
      implicit none
      real(kind=RKIND), intent(in) :: lon, lon0

      shortest_lon_diff_rad = wrap_lon_rad(lon - lon0)
   end function shortest_lon_diff_rad


   pure real(kind=RKIND) function ellipse_taper_weight(east_dist, north_dist, radius_x, radius_y, &
         rotation_deg, transition_width)
      implicit none
      real(kind=RKIND), intent(in) :: east_dist, north_dist, radius_x, radius_y
      real(kind=RKIND), intent(in) :: rotation_deg, transition_width
      real(kind=RKIND) :: angle, x_rot, y_rot, dist_center, unit_x, unit_y, radius_outer, pi_rkind

      ellipse_taper_weight = 0.0_RKIND
      if (radius_x <= 0.0_RKIND .or. radius_y <= 0.0_RKIND) return

      pi_rkind = acos(-1.0_RKIND)
      angle = rotation_deg * pi_rkind / 180.0_RKIND
      x_rot = east_dist * cos(angle) + north_dist * sin(angle)
      y_rot = -east_dist * sin(angle) + north_dist * cos(angle)
      dist_center = sqrt(x_rot * x_rot + y_rot * y_rot)

      if (dist_center <= 0.0_RKIND) then
         ellipse_taper_weight = 1.0_RKIND
         return
      endif

      unit_x = x_rot / dist_center
      unit_y = y_rot / dist_center
      radius_outer = 1.0_RKIND / sqrt((unit_x / radius_x)**2 + (unit_y / radius_y)**2)
      ellipse_taper_weight = radial_taper_weight(dist_center, radius_outer, transition_width)
   end function ellipse_taper_weight


   pure real(kind=RKIND) function box_taper_weight(east_dist, north_dist, half_width_x, half_width_y, &
         transition_width)
      implicit none
      real(kind=RKIND), intent(in) :: east_dist, north_dist, half_width_x, half_width_y, transition_width
      real(kind=RKIND) :: dist_to_edge, transition, pi_rkind

      box_taper_weight = 0.0_RKIND
      if (half_width_x <= 0.0_RKIND .or. half_width_y <= 0.0_RKIND) return

      dist_to_edge = min(half_width_x - abs(east_dist), half_width_y - abs(north_dist))
      if (dist_to_edge < 0.0_RKIND) return
      if (transition_width <= 0.0_RKIND) then
         box_taper_weight = 1.0_RKIND
         return
      endif

      transition = min(transition_width, min(half_width_x, half_width_y))
      if (transition <= 0.0_RKIND .or. dist_to_edge >= transition) then
         box_taper_weight = 1.0_RKIND
      else
         pi_rkind = acos(-1.0_RKIND)
         box_taper_weight = 0.5_RKIND * (1.0_RKIND - cos(pi_rkind * dist_to_edge / transition))
      endif
   end function box_taper_weight

end module mpas_atmphys_fdda
