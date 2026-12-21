module spectral_operators
   ! FFTW-based spectral derivative operators on a regular grid.
   !
   ! Interface expected by pseudospectralfdtd.f08 and imex.f08:
   !   init_spectral_grid(grid, nx, ny, nz, dx, dy, dz)   (use ny = 1, dy = 1.0 for 2D / 2.5D)
   !   grad2d(grid, F, dF_dx, dF_dz)
   !   grad2d_complex(grid, F, dF_dx, dF_dz)
   !   grad3d(grid, F, dF_dx, dF_dy, dF_dz)
   !   free_spectral_grid(grid)
   !
   ! nx, ny, nz are the FULL padded grid sizes (interior + 2*npml), as set in main.f08.

   use, intrinsic :: iso_c_binding
   use iso_fortran_env, only: real64
   use seidart_types, only: spectral_grid_t
   use constants, only: pi, imag_unit

   implicit none
   include 'fftw3.f03'

   ! Set to .true. to zero the Nyquist wavenumber of even-length axes (keeps the
   ! first derivative of a real field strictly real). .false. reproduces the
   ! original behaviour of this module.
   logical, parameter :: ZERO_NYQUIST = .false.

   private
   public :: spectral_grid_t, init_spectral_grid, free_spectral_grid
   public :: grad, grad2d, grad3d, grad2d_complex

   interface grad
      module procedure grad2d
      module procedure grad3d
   end interface grad

contains

   ! --------------------------------------------------------------------------
   ! Angular wavenumber for 1-based FFT index i on an n-point axis with spacing d.
   ! If ZERO_NYQUIST is .true., the Nyquist mode of an even-length axis is set to zero.
   pure function wavenumber(i, n, d) result(k)
      integer, intent(in) :: i, n
      real(real64), intent(in) :: d
      real(real64) :: k
      integer :: m

      if (n <= 1) then
         k = 0.0_real64
         return
      end if

      m = i - 1
      if (ZERO_NYQUIST .and. mod(n, 2) == 0 .and. m == n / 2) then
         k = 0.0_real64
      else if (m <= n / 2) then
         k = 2.0_real64 * pi * real(m, real64) / (real(n, real64) * d)
      else
         k = 2.0_real64 * pi * real(m - n, real64) / (real(n, real64) * d)
      end if
   end function wavenumber

   ! --------------------------------------------------------------------------
   subroutine init_spectral_grid(grid, nx, ny, nz, dx, dy, dz)
      type(spectral_grid_t), intent(inout) :: grid
      integer, intent(in) :: nx, ny, nz
      real(real64), intent(in) :: dx, dy, dz

      real(real64), allocatable :: dummy_in(:,:,:), dummy_out(:,:,:)
      integer(c_int) :: flags
      integer :: i, j, k

      ! Safe to call on a grid that was initialised before
      call free_spectral_grid(grid)

      grid%nx  = nx
      grid%ny  = ny
      grid%nz  = nz
      grid%nkx = nx / 2 + 1
      grid%nky = ny
      grid%nkz = nz
      grid%inv_n_total = 1.0_real64 / (real(nx, real64) * real(ny, real64) * real(nz, real64))

      allocate(grid%kx(grid%nkx), grid%ky(ny), grid%kz(nz))
      allocate(grid%F_hat(grid%nkx, ny, nz))
      allocate(grid%dFx_hat(grid%nkx, ny, nz))
      allocate(grid%dFy_hat(grid%nkx, ny, nz))
      allocate(grid%dFz_hat(grid%nkx, ny, nz))
      grid%F_hat   = (0.0_real64, 0.0_real64)
      grid%dFx_hat = (0.0_real64, 0.0_real64)
      grid%dFy_hat = (0.0_real64, 0.0_real64)
      grid%dFz_hat = (0.0_real64, 0.0_real64)

      do i = 1, grid%nkx
         grid%kx(i) = wavenumber(i, nx, dx)
      end do
      do j = 1, ny
         grid%ky(j) = wavenumber(j, ny, dy)
      end do
      do k = 1, nz
         grid%kz(k) = wavenumber(k, nz, dz)
      end do

      ! FFTW uses C ordering, so a Fortran (nx,ny,nz) array is planned as (nz,ny,nx).
      ! FFTW_UNALIGNED lets the new-array execute calls accept array sections/temporaries.
      flags = ior(FFTW_ESTIMATE, FFTW_UNALIGNED)

      allocate(dummy_in(nx, ny, nz), dummy_out(nx, ny, nz))
      dummy_in  = 0.0_real64
      dummy_out = 0.0_real64

      grid%plan_fwd   = fftw_plan_dft_r2c_3d(nz, ny, nx, dummy_in,  grid%F_hat,   flags)
      grid%plan_bwd_x = fftw_plan_dft_c2r_3d(nz, ny, nx, grid%dFx_hat, dummy_out, flags)
      grid%plan_bwd_y = fftw_plan_dft_c2r_3d(nz, ny, nx, grid%dFy_hat, dummy_out, flags)
      grid%plan_bwd_z = fftw_plan_dft_c2r_3d(nz, ny, nx, grid%dFz_hat, dummy_out, flags)

      deallocate(dummy_in, dummy_out)

      if (.not. (c_associated(grid%plan_fwd)   .and. c_associated(grid%plan_bwd_x) .and. &
         c_associated(grid%plan_bwd_y) .and. c_associated(grid%plan_bwd_z))) then
         error stop 'init_spectral_grid: FFTW plan creation failed'
      end if
   end subroutine init_spectral_grid

   ! --------------------------------------------------------------------------
   ! 2D derivatives. The grid must have been created with ny = 1.
   subroutine grad2d(grid, F, dF_dx, dF_dz)
      type(spectral_grid_t), intent(inout) :: grid
      real(real64), intent(inout) :: F(grid%nx, grid%nz)
      real(real64), intent(out)   :: dF_dx(grid%nx, grid%nz)
      real(real64), intent(out)   :: dF_dz(grid%nx, grid%nz)

      integer :: i, k

      call fftw_execute_dft_r2c(grid%plan_fwd, F, grid%F_hat)

      !$omp parallel do collapse(2) private(i, k)
      do k = 1, grid%nz
         do i = 1, grid%nkx
            grid%dFx_hat(i, 1, k) = (imag_unit * grid%kx(i) * grid%inv_n_total) * grid%F_hat(i, 1, k)
            grid%dFz_hat(i, 1, k) = (imag_unit * grid%kz(k) * grid%inv_n_total) * grid%F_hat(i, 1, k)
         end do
      end do
      !$omp end parallel do

      call fftw_execute_dft_c2r(grid%plan_bwd_x, grid%dFx_hat, dF_dx)
      call fftw_execute_dft_c2r(grid%plan_bwd_z, grid%dFz_hat, dF_dz)
   end subroutine grad2d

   ! --------------------------------------------------------------------------
   ! 2D derivatives of a complex field (real and imaginary parts transformed separately).
   subroutine grad2d_complex(grid, F, dF_dx, dF_dz)
      type(spectral_grid_t), intent(inout) :: grid
      complex(real64), intent(in)  :: F(grid%nx, grid%nz)
      complex(real64), intent(out) :: dF_dx(grid%nx, grid%nz)
      complex(real64), intent(out) :: dF_dz(grid%nx, grid%nz)

      real(real64) :: work(grid%nx, grid%nz)
      real(real64) :: gx(grid%nx, grid%nz)
      real(real64) :: gz(grid%nx, grid%nz)

      work = real(F, kind=real64)
      call grad2d(grid, work, gx, gz)
      dF_dx = cmplx(gx, 0.0_real64, kind=real64)
      dF_dz = cmplx(gz, 0.0_real64, kind=real64)

      work = aimag(F)
      call grad2d(grid, work, gx, gz)
      dF_dx = dF_dx + cmplx(0.0_real64, gx, kind=real64)
      dF_dz = dF_dz + cmplx(0.0_real64, gz, kind=real64)
   end subroutine grad2d_complex

   ! --------------------------------------------------------------------------
   subroutine grad3d(grid, F, dF_dx, dF_dy, dF_dz)
      type(spectral_grid_t), intent(inout) :: grid
      real(real64), intent(inout) :: F(grid%nx, grid%ny, grid%nz)
      real(real64), intent(out)   :: dF_dx(grid%nx, grid%ny, grid%nz)
      real(real64), intent(out)   :: dF_dy(grid%nx, grid%ny, grid%nz)
      real(real64), intent(out)   :: dF_dz(grid%nx, grid%ny, grid%nz)

      integer :: i, j, k

      call fftw_execute_dft_r2c(grid%plan_fwd, F, grid%F_hat)

      !$omp parallel do collapse(3) private(i, j, k)
      do k = 1, grid%nz
         do j = 1, grid%ny
            do i = 1, grid%nkx
               grid%dFx_hat(i, j, k) = (imag_unit * grid%kx(i) * grid%inv_n_total) * grid%F_hat(i, j, k)
               grid%dFy_hat(i, j, k) = (imag_unit * grid%ky(j) * grid%inv_n_total) * grid%F_hat(i, j, k)
               grid%dFz_hat(i, j, k) = (imag_unit * grid%kz(k) * grid%inv_n_total) * grid%F_hat(i, j, k)
            end do
         end do
      end do
      !$omp end parallel do

      call fftw_execute_dft_c2r(grid%plan_bwd_x, grid%dFx_hat, dF_dx)
      call fftw_execute_dft_c2r(grid%plan_bwd_y, grid%dFy_hat, dF_dy)
      call fftw_execute_dft_c2r(grid%plan_bwd_z, grid%dFz_hat, dF_dz)
   end subroutine grad3d

   ! --------------------------------------------------------------------------
   subroutine free_spectral_grid(grid)
      type(spectral_grid_t), intent(inout) :: grid

      if (c_associated(grid%plan_fwd))   call fftw_destroy_plan(grid%plan_fwd)
      if (c_associated(grid%plan_bwd_x)) call fftw_destroy_plan(grid%plan_bwd_x)
      if (c_associated(grid%plan_bwd_y)) call fftw_destroy_plan(grid%plan_bwd_y)
      if (c_associated(grid%plan_bwd_z)) call fftw_destroy_plan(grid%plan_bwd_z)
      grid%plan_fwd   = c_null_ptr
      grid%plan_bwd_x = c_null_ptr
      grid%plan_bwd_y = c_null_ptr
      grid%plan_bwd_z = c_null_ptr

      if (allocated(grid%kx))      deallocate(grid%kx)
      if (allocated(grid%ky))      deallocate(grid%ky)
      if (allocated(grid%kz))      deallocate(grid%kz)
      if (allocated(grid%F_hat))   deallocate(grid%F_hat)
      if (allocated(grid%dFx_hat)) deallocate(grid%dFx_hat)
      if (allocated(grid%dFy_hat)) deallocate(grid%dFy_hat)
      if (allocated(grid%dFz_hat)) deallocate(grid%dFz_hat)
   end subroutine free_spectral_grid

end module spectral_operators
