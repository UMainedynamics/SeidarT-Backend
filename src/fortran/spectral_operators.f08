module spectral_operators

    use iso_c_binding
    use iso_fortran_env, only: real64
    use seidart_types, only: spectral_grid_t

    
    implicit none
    include 'fftw3.f03'
    public :: spectral_grid_t, init_spectral_grid, free_spectral_grid
    public :: grad, grad2d, grad3d, grad2d_complex 
    
    interface grad
        module procedure grad2d
        module procedure grad3d
    end interface grad
    
    ! -------------------------------------------------------------------------
    contains
    
    subroutine init_spectral_grid(grid, domain)
        type(spectral_grid_t), intent(inout) :: grid 
        type(Domain_Type), intent(in) :: domain
        
        real(real64), allocatable, target :: dummy_in(:,:,:), dummy_out(:,:,:)
        integer :: i,j,k
        
        grid%nkx = nx / 2 + 1
        grid%inv_n_total = 1.0_real64 / real(domain%nx * domain%ny * domain%nz, real64) 
        
        allocate(grid%kx(grid%nkx), grid%%ky(domain%ny), grid%kz(domain%nz))
        allocate(grid%F_hat(grid%nkx, domain%ny, domain%nz))
        allocate(grid%dFx_hat(grid%nkx, domain%ny, domain%nz))
        allocate(grid%dFy_hat(grid%nkx, domain%ny, domain%nz))
        allocate(grid%dFz_hat(grid%nkx, domain%ny, domain%nz))
        
        do i = 1,grid%nkx 
            grid%kx(i) = 2.0_real64 * PI * real(i - 1, real64) / &
                                    (real(domain%nx, real64) * domain%dx)
        end do
        do j = 1,domain%ny
            grid%ky(j) = merge( 2.0_real64 * PI * real(j - 1, real64), &
                                2.0_real64 * PI * real(j - 1 - domain%ny, real64), &
                                j <= ny/2 + 1) / &
                                    (real(domain%ny, real64) * domain%dy )
        end do
        do k = 1,domain%nz
            grid%kz(k) = merge( 2.0_real64 * PI * real(k - 1, real64), &
                                2.0_real64 * PI * real(k - 1 - domain%nz, real64), &
                                k <= domain%nz/2 + 1 ) / &
                                    (real(domain%nz, real64) * domain%dz )
        end do
        
        allocate(dummy_in(nx, ny, nz), dummy_out(nx, ny, nz) )
        grid%plan_fwd = fftw_plan_dft_r2c_3d(nz, ny, nx, dummy_in, grid%F_hat, FFTW_ESTIMATE)
        grid%plan_bwd_x = fftw_plan_dft_c2r_3d(domain%nz, domain%ny, domain%nx, grid%dFx_hat, dummy_out, FFTW_ESTIMATE)
        grid%plan_bwd_y = fftw_plan_dft_c2r_3d(domain%nz, domain%ny, domain%nx, grid%dFy_hat, dummy_out, FFTW_ESTIMATE)
        grid%plan_bwd_z = fftw_plan_dft_c2r_3d(domain%nz, domain%ny, domain%nx, grid%dFz_hat, dummy_out, FFTW_ESTIMATE)
        deallocate(dummy_in, dummy_out)
        
    end subroutine init_spectral_grid

    ! -------------------------------------------------------------------------
    subroutine grad2d(grid, F, dF_dx, dF_dz)
        
        type(spectral_grid_t), intent(inout) :: grid 
        real(real64), intent(inout) :: F(grid%nx, grid%nz)
        real(real64), intent(out)   :: dF_dx(grid%nx, grid%nz)
        real(real64), intent(out)   :: dF_dz(grid%nx, grid%nz)
        
        complex(real64), parameter :: imag_unit = (0.0_real64, 1.0_real64)
        integer :: i, k
        
        ! 1. Forward FFT (2D real array F mapped into 3D grid%F_hat)
        call fftw_execute_dft_r2c(grid%plan_fwd, F, grid%F_hat)
        
        ! 2. Compute spectral derivatives with y index fixed to 1
        !$omp parallel do collapse(2) private(i, k) 
        do k = 1, grid%nz
            do i = 1, grid%nkx
                grid%dFx_hat(i, 1, k) = (imag_unit * grid%kx(i) * &
                        grid%inv_n_total) * grid%F_hat(i, 1, k)
                grid%dFz_hat(i, 1, k) = (imag_unit * grid%kz(k) * &
                        grid%inv_n_total) * grid%F_hat(i, 1, k)
            end do
        end do
        !$omp end parallel do
        
        ! 3. Backward FFT to real space (2D output arrays)
        call fftw_execute_dft_c2r(grid%plan_bwd_x, grid%dFx_hat, dF_dx)
        call fftw_execute_dft_c2r(grid%plan_bwd_z, grid%dFz_hat, dF_dz)
        
    end subroutine grad2d
    
    ! -------------------------------------------------------------------------
    subroutine grad2d_complex(grid, F, dF_dx, dF_dz)

        type(spectral_grid_t), intent(inout) :: grid

        complex(real64), intent(in) :: F(grid%nx, grid%nz)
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
    
    ! -------------------------------------------------------------------------
    subroutine grad3d(grid, F, dF_dx, dF_dy, dF_dz)
        type(spectral_grid_t), intent(inout) :: grid 
        type(Domain_Type), intent(in) :: domain
        real(real64), intent(inout) :: F(domain%nx, domain%ny, domain%nz)
        real(real64), intent(out) :: dF_dx(domain%nx, domain%ny, domain%nz)
        real(real64), intent(out) :: dF_dy(domain%nx, domain%ny, domain%nz)
        real(real64), intent(out) :: dF_dz(domain%nx, domain%ny, domain%nz)
        
        integer :: i,j,k
        
        call fftw_execute_dft_r2c(grid%plan_fwd, F, grid%F_hat)
        
        !$omp parallel do collapse(3) private(i,j,k) 
        do k = 1, domain%nz
            do j = 1, domain%ny
                do i = 1, grid%nkx
                    grid%dFx_hat(i, j, k) = (imag_unit * grid%kx(i) * &
                            grid%inv_n_total) * grid%F_hat(i,j,k )
                    grid%dFy_hat(i, j, k) = (imag_unit * grid%ky(j) * &
                            grid%inv_n_total) * grid%F_hat(i, j, k)
                    grid%dFz_hat(i, j, k) = (imag_unit * grid%kz(k) * &
                            grid%inv_n_total) * grid%F_hat(i, j, k)
                end do
            end do
        end do
        !$omp end parallel do
        
        call fftw_execute_dft_c2r(grid%plan_bwd_x, grid%dFx_hat, dF_dx)
        call fftw_execute_dft_c2r(grid%plan_bwd_y, grid%dFy_hat, dF_dy)
        call fftw_execute_dft_c2r(grid%plan_bwd_z, grid%dFz_hat, dF_dz)
        
    end subroutine grad3d
    
    ! -------------------------------------------------------------------------
    subroutine free_spectral_grid(grid)
        type(spectral_grid_t), intent(inout) :: grid
        if (c_associated(grid%plan_fwd))   call fftw_destroy_plan(grid%plan_fwd)
        if (c_associated(grid%plan_bwd_x)) call fftw_destroy_plan(grid%plan_bwd_x)
        if (c_associated(grid%plan_bwd_y)) call fftw_destroy_plan(grid%plan_bwd_y)
        if (c_associated(grid%plan_bwd_z)) call fftw_destroy_plan(grid%plan_bwd_z)
        if (allocated(grid%kx)) deallocate(grid%kx, grid%ky, grid%kz)
        if (allocated(grid%F_hat)) deallocate(grid%F_hat, grid%dFx_hat, grid%dFy_hat, grid%dFz_hat)
    end subroutine free_spectral_grid
    ! -------------------------------------------------------------------------

end module spectral_operators