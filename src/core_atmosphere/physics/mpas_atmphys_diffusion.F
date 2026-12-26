! Scale-selective nudging on the MPAS cell graph.
module mpas_atmphys_diffusion
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mpas_kind_types, only : RKIND, StrKIND, dp => R8KIND
   use mpas_derived_types, only : domain_type, mpas_pool_type, MPAS_LOG_CRIT, MPAS_LOG_WARN
   use mpas_pool_routines, only : mpas_pool_get_array, mpas_pool_get_config, mpas_pool_get_dimension
   use mpas_dmpar, only : mpas_dmpar_max_real
   use mpas_log, only : mpas_log_write
   use diffusion_filter_coefficients, only : compute_filter_coefficients, max_filter_steps
   implicit none
   private
   public :: filter_fdda_tendency

#include "mpas_halo_interface.inc"

   ! This cache is accessed only by the calling MPI thread. It contains
   ! no domain pointers or mesh data and can be reused across variables.
   real(RKIND), allocatable, save :: coeff(:)
   real(RKIND), save :: cached_scale, cached_dx, cached_request, cached_area
   character(len=StrKIND), save :: cached_shape

contains

   ! Call for one complete block per rank from outside any OpenMP region.
   ! All ranks participate even when the local tendencies are zero.
   subroutine filter_fdda_tendency(domain,exchange_halo_group,mesh,tend_physics,configs,field,its,ite,kts,kte)
      type(domain_type), intent(inout) :: domain
      procedure(halo_exchange_routine) :: exchange_halo_group
      type(mpas_pool_type), intent(in) :: mesh, configs
      type(mpas_pool_type), intent(inout) :: tend_physics
      real(RKIND), intent(inout) :: field(:,:)
      integer, intent(in) :: its, ite, kts, kte

      integer, pointer :: steps, nCells, nEdges
      integer, pointer :: degree(:), edges(:,:), cells(:,:)
      character(len=StrKIND), pointer :: shape
      logical, pointer :: area_scaled
      real(RKIND), pointer :: scale, requested_dx, requested_area
      real(RKIND), pointer :: area(:), dv(:), inv_dc(:)
      real(RKIND), pointer :: curr(:,:), prev(:,:), next(:,:), filtered(:,:)
      real(dp), allocatable :: weight(:,:)
      integer, allocatable :: neighbor(:,:)
      integer :: i, j, edge, other, k, order, ierr
      real(RKIND) :: local_bound, global_bound, max_area, area_ref, dx, sign_j
      real(dp) :: conductance, row_sum, factor, lap(kts:kte)
      logical :: rebuild

      call mpas_pool_get_config(configs,'config_n_steps',steps)
      call mpas_pool_get_config(configs,'config_filter_shape',shape)
      call mpas_pool_get_config(configs,'config_filter_scale',scale)
      call mpas_pool_get_config(configs,'config_dx_min',requested_dx)
      call mpas_pool_get_config(configs,'config_areacellmax',requested_area)
      call mpas_pool_get_config(configs,'config_fdda_diffusion_anisotropic',area_scaled)

      if (steps < 3 .or. steps > max_filter_steps) then
         call mpas_log_write('FDDA requires 3 <= config_n_steps <= $i. Set the order for this filter scale and mesh.', &
                             intArgs=(/ max_filter_steps /), messageType=MPAS_LOG_CRIT)
         return
      end if
      if (requested_dx < 0.0_RKIND .or. .not. ieee_is_finite(requested_dx)) then
         call mpas_log_write('FDDA config_dx_min must be nonnegative (zero selects the mesh bound).', &
                             messageType=MPAS_LOG_CRIT)
         return
      end if

      call mpas_pool_get_dimension(mesh,'nCells',nCells)
      call mpas_pool_get_dimension(mesh,'nEdges',nEdges)
      call mpas_pool_get_array(mesh,'areaCell',area)
      call mpas_pool_get_array(mesh,'nEdgesOnCell',degree)
      call mpas_pool_get_array(mesh,'edgesOnCell',edges)
      call mpas_pool_get_array(mesh,'cellsOnEdge',cells)
      call mpas_pool_get_array(mesh,'dvEdge',dv)
      call mpas_pool_get_array(mesh,'invDcEdge',inv_dc)
      call mpas_pool_get_array(tend_physics,'filtervar_curr',curr)
      call mpas_pool_get_array(tend_physics,'filtervar_prev',prev)
      call mpas_pool_get_array(tend_physics,'filtervar_next',next)
      call mpas_pool_get_array(tend_physics,'filtered',filtered)

      area_ref = 0.0_RKIND
      max_area = 0.0_RKIND
      if (area_scaled) then
         if (requested_area < 0.0_RKIND .or. .not. ieee_is_finite(requested_area)) then
            call mpas_log_write('FDDA config_areacellmax must be nonnegative (zero selects the mesh maximum).', &
                                messageType=MPAS_LOG_CRIT)
            return
         end if
         call mpas_dmpar_max_real(domain%dminfo,maxval(area(its:ite)),max_area)
         area_ref = requested_area
         if (area_ref == 0.0_RKIND) area_ref = max_area
      end if

      ! Lf_i = sum_e g_e (f_neighbor - f_i) / area_i. Both cells use
      ! the same nonnegative edge conductance. Missing cells on physical
      ! boundaries give zero normal flux. Never read an exterior sentinel.
      allocate(weight(size(edges,1),its:ite),neighbor(size(edges,1),its:ite))
      local_bound = 0.0_RKIND
      do i = its, ite
         if (area(i) <= 0.0_RKIND .or. .not. ieee_is_finite(area(i))) then
            call mpas_log_write('FDDA invalid cell area.', messageType=MPAS_LOG_CRIT)
            return
         end if
         row_sum = 0.0_dp
         do j = 1, degree(i)
            neighbor(j,i) = 0
            edge = edges(j,i)
            if (edge < 1 .or. edge > nEdges) cycle
            if (cells(1,edge) == i) then
               other = cells(2,edge)
            else
               other = cells(1,edge)
            end if
            if (other < 1 .or. other > nCells) cycle
            conductance = real(dv(edge),dp)*real(inv_dc(edge),dp)
            if (area_scaled) then
               conductance = conductance * (real(area(i),dp)+real(area(other),dp))/(2.0_dp*real(area_ref,dp))
            end if
            if (.not. ieee_is_finite(conductance) .or. conductance < 0.0_dp) then
               call mpas_log_write('FDDA needs finite nonnegative diffusion conductances.', messageType=MPAS_LOG_CRIT)
               return
            end if
            neighbor(j,i) = other
            weight(j,i) = conductance / real(area(i),dp)
            row_sum = row_sum + weight(j,i)
         end do
         local_bound = max(local_bound,real(2.0_dp*row_sum,RKIND))
      end do

      ! Gershgorin bound for -L, shared by all ranks. The original mapping
      ! s_max = 8/dx**2 may widen this interval but must never narrow it.
      call mpas_dmpar_max_real(domain%dminfo,local_bound,global_bound)
      if (global_bound <= 0.0_RKIND .or. .not. ieee_is_finite(global_bound)) then
         call mpas_log_write('FDDA invalid mesh spectral bound.', messageType=MPAS_LOG_CRIT)
         return
      end if
      dx = sqrt(8.0_RKIND/global_bound) * (1.0_RKIND-8.0_RKIND*epsilon(1.0_RKIND))
      if (requested_dx > 0.0_RKIND) dx = min(dx,requested_dx)
      rebuild = .not. allocated(coeff)
      if (.not. rebuild) then
         rebuild = ubound(coeff,1) /= steps .or. shape /= cached_shape .or. scale /= cached_scale .or. &
                   dx /= cached_dx .or. requested_dx /= cached_request .or. area_ref /= cached_area
      end if
      if (rebuild) then
         if (requested_dx > dx*(1.0_RKIND+16.0_RKIND*epsilon(1.0_RKIND))) then
            call mpas_log_write('FDDA widens the spectral interval. Requested dx $r m, effective dx $r m.', &
                                realArgs=(/ requested_dx,dx /), messageType=MPAS_LOG_WARN, masterOnly=.true.)
         end if
         if (area_scaled .and. abs(area_ref-max_area) > 0.01_RKIND*max_area) then
            call mpas_log_write('FDDA configured reference area $r differs from global maximum $r square metres.', &
                                realArgs=(/ area_ref,max_area /), messageType=MPAS_LOG_WARN, masterOnly=.true.)
         end if
         if (allocated(coeff)) deallocate(coeff)
         allocate(coeff(0:steps))
         call compute_filter_coefficients(steps,scale,dx,shape,coeff)
         cached_shape = shape
         cached_scale = scale
         cached_dx = dx
         cached_request = requested_dx
         cached_area = area_ref
      end if

      ! Use y = 1 + 2 L/s_max. T_j(-y) = (-1)**j T_j(y).
      ! Store first differences in prev. The difference recurrence
      ! preserves constants even in single precision, including the sum
      ! field + sum_j (-1)**j p_j (T_j(y) field - field).
      curr(kts:kte,its:ite) = field(kts:kte,its:ite)
      prev(kts:kte,its:ite) = 0.0_RKIND
      filtered(kts:kte,its:ite) = field(kts:kte,its:ite)
      sign_j = 1.0_RKIND
      do order = 1, steps
         ! The first exchange supplies the unfiltered input halos.
         ! Subsequent exchanges supply T_(j-1). No MPI inside OpenMP.
         call exchange_halo_group(domain,'physics:filtervar_curr',ierr=ierr)
         if (ierr /= 0) then
            call mpas_log_write('FDDA could not exchange physics:filtervar_curr.', messageType=MPAS_LOG_CRIT)
            return
         end if
         factor = real(dx,dp)**2/2.0_dp
         if (order == 1) factor = factor/2.0_dp
         sign_j = -sign_j
!$OMP PARALLEL DO PRIVATE(j,other,k,lap) SCHEDULE(static)
         do i = its, ite
            lap = 0.0_dp
            do j = 1, degree(i)
               other = neighbor(j,i)
               if (other == 0) cycle
               do k = kts, kte
                  lap(k) = lap(k) + weight(j,i)*(real(curr(k,other),dp)-real(curr(k,i),dp))
               end do
            end do
            do k = kts, kte
               prev(k,i) = real(real(prev(k,i),dp)+factor*lap(k),RKIND)
               next(k,i) = curr(k,i) + prev(k,i)
               filtered(k,i) = filtered(k,i) + sign_j*coeff(order)*(next(k,i)-field(k,i))
            end do
         end do
!$OMP END PARALLEL DO
         if (order < steps) curr(kts:kte,its:ite) = next(kts:kte,its:ite)
      end do

      ! Each call commits exactly one variable before reusing the workspace.
      field(kts:kte,its:ite) = filtered(kts:kte,its:ite)
   end subroutine filter_fdda_tendency

end module mpas_atmphys_diffusion
