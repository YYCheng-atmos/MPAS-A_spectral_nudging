! Diffusion filter coefficients for MPAS-A spectral nudging.
! Original implementation by Yiyuan Cheng (2025).
module diffusion_filter_coefficients
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mpas_kind_types, only : RKIND, dp => R8KIND
   use mpas_derived_types, only : MPAS_LOG_CRIT, MPAS_LOG_WARN
   use mpas_log, only : mpas_log_write
   implicit none
   private
   public :: compute_filter_coefficients, max_filter_steps

   real(dp), parameter :: pi = acos(-1.0_dp)
   real(dp), parameter :: warn_error = 0.01_dp, reject_error = 0.05_dp
   integer, parameter :: max_filter_steps = ishft(huge(1),-5) ! 32 samples per degree

contains

   ! kL = L sqrt(s), where s is an eigenvalue of the negative Laplacian.
   pure real(dp) function response(kL, gaussian)
      real(dp), intent(in) :: kL
      logical, intent(in) :: gaussian
      real(dp) :: z

      if (gaussian) then
         response = exp(-kL**2 / 24.0_dp)
      else
         ! PCHIP through the original two flat plateaus has zero slopes
         ! at both transition knots. Evaluate that cubic directly.
         z = max(0.0_dp, min(1.0_dp, (kL - 2.0_dp)/(2.0_dp*pi - 2.0_dp)))
         response = (1.0_dp - z)**2 * (1.0_dp + 2.0_dp*z)
      end if
   end function response

   ! Endpoint-constrained Chebyshev projection. Use the same N+1 Gauss
   ! nodes as the original Galerkin fit. In the T_j basis the mass matrix
   ! is diagonal, and the two constraints decouple into even and odd sums.
   ! This avoids a dense solve and uses O(N) memory.
   subroutine compute_filter_coefficients(n_steps, filter_scale, dx_min, filter_shape, p)
      integer, intent(in) :: n_steps
      real(RKIND), intent(in) :: filter_scale, dx_min
      character(*), intent(in) :: filter_shape
      real(RKIND), intent(out) :: p(0:n_steps)
      real(dp), allocatable :: a(:)
      real(dp) :: kL_max, y, theta, t, tprev, tnext, target, residual, lift
      real(dp) :: gain_min, gain_max, max_error, endpoint
      integer :: j, k, n, m
      logical :: gaussian

      if (n_steps < 3 .or. n_steps > max_filter_steps) then
         call mpas_log_write('FDDA requires config_n_steps >= 3 and a representable sampling count.', &
                             messageType=MPAS_LOG_CRIT)
         return
      end if
      if (.not. ieee_is_finite(filter_scale) .or. .not. ieee_is_finite(dx_min) .or. &
          filter_scale <= 0.0_RKIND .or. dx_min <= 0.0_RKIND) then
         call mpas_log_write('FDDA requires a positive filter scale and effective mesh spacing.', messageType=MPAS_LOG_CRIT)
         return
      end if
      gaussian = trim(filter_shape) == 'gaussian'
      if (.not. gaussian .and. trim(filter_shape) /= 'taper') then
         call mpas_log_write('FDDA config_filter_shape must be gaussian or taper.', messageType=MPAS_LOG_CRIT)
         return
      end if

      n = n_steps
      kL_max = sqrt(8.0_dp) * real(filter_scale,dp) / real(dx_min,dp)
      endpoint = response(kL_max, gaussian)
      allocate(a(0:n))
      a = 0.0_dp
      do k = 0, n
         theta = pi * (real(k,dp)+0.5_dp) / real(n+1,dp)
         y = cos(theta)
         target = response(kL_max * cos(0.5_dp*theta), gaussian)
         tprev = 1.0_dp
         t = y
         a(0) = a(0) + target
         a(1) = a(1) + target*t
         do j = 2, n
            tnext = 2.0_dp*y*t - tprev
            a(j) = a(j) + target*tnext
            tprev = t
            t = tnext
         end do
      end do
      a = a * (2.0_dp / real(n+1,dp))
      a(0) = 0.5_dp*a(0)

      ! P(-1)=1 and P(+1)=F(s_max). T_0 carries twice the weight of T_j, j>0.
      residual = (0.5_dp*(endpoint+1.0_dp) - sum(a(0:n:2))) / (real(n/2,dp)+0.5_dp)
      a(0) = a(0) + 0.5_dp*residual
      a(2:n:2) = a(2:n:2) + residual
      residual = (0.5_dp*(endpoint-1.0_dp) - sum(a(1:n:2))) / real((n+1)/2,dp)
      a(1:n:2) = a(1:n:2) + residual

      ! A negative response would reverse the sign of the relaxation on
      ! that mode. Lift the sampled minimum and renormalize the DC gain.
      ! Log the resulting stop-band leakage and check the rounded coefficients.
      m = max(8192,32*n)
      call measure(a)
      lift = max(0.0_dp,-gain_min)
      if (lift > 64.0_dp*epsilon(1.0_dp)) then
         a(0) = a(0) + lift
         a = a / (1.0_dp+lift)
         call mpas_log_write('FDDA negative gain corrected. Added $r before DC normalization.', &
                             realArgs=(/ real(lift,RKIND) /), masterOnly=.true.)
      end if
      p = real(a,RKIND)
      call measure(real(p,dp))
      call mpas_log_write('FDDA '//trim(filter_shape)//' order $i, effective dx (m) $r, sampled gain [$r, $r], max error $r', &
                          intArgs=(/ n /), realArgs=(/ dx_min, real(gain_min,RKIND), real(gain_max,RKIND), &
                          real(max_error,RKIND) /), masterOnly=.true.)
      if (.not. ieee_is_finite(max_error) .or. max_error > reject_error) then
         call mpas_log_write('FDDA spectral error exceeds 0.05. Increase config_n_steps or decrease config_filter_scale.', &
                             messageType=MPAS_LOG_CRIT)
      else if (max_error > warn_error) then
         call mpas_log_write('FDDA spectral error exceeds 0.01. Consider increasing config_n_steps.', &
                             messageType=MPAS_LOG_WARN, masterOnly=.true.)
      end if

   contains

      ! Uniform angle sampling resolves the steep part close to zero
      ! wavenumber. Include both endpoints and evaluate with Clenshaw.
      subroutine measure(coeff)
         real(dp), intent(in) :: coeff(0:)
         real(dp) :: angle, x, b, b1, b2, gain
         integer :: l, i

         gain_min = huge(1.0_dp)
         gain_max = -huge(1.0_dp)
         max_error = 0.0_dp
         do l = 0, m
            angle = pi*real(l,dp)/real(m,dp)
            x = -cos(angle)
            b1 = 0.0_dp
            b2 = 0.0_dp
            do i = n, 1, -1
               b = coeff(i) + 2.0_dp*x*b1 - b2
               b2 = b1
               b1 = b
            end do
            gain = coeff(0) + x*b1 - b2
            if (.not. ieee_is_finite(gain)) then
               call mpas_log_write('FDDA non-finite filter gain.', messageType=MPAS_LOG_CRIT)
               return
            end if
            gain_min = min(gain_min,gain)
            gain_max = max(gain_max,gain)
            max_error = max(max_error,abs(gain-response(kL_max*sin(0.5_dp*angle),gaussian)))
         end do
      end subroutine measure

   end subroutine compute_filter_coefficients

end module diffusion_filter_coefficients
