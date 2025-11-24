program test_rampgrid
    use makegrid
    implicit none

    type(GridType) :: grid
    integer :: Nx, Ny, i, j
    real(8) :: Lx, Ly, ramp_angle

    ! Grid parameters
    Nx = 200
    Ny = 100
    Lx = 1.0d0
    Ly = 0.25d0
    ramp_angle = 15.0d0   ! degrees

    ! Generate the ramp grid
    call ramp_grid(grid, Nx, Ny, Lx, Ly, ramp_angle)

    ! Write nodal coordinates to file
    open(10, file='ramp_grid.dat', status='replace', action='write')
    do j = 1, grid%Ny
        do i = 1, grid%Nx
            write(10, '(F12.6,1X,F12.6)') grid%xc(i,j), grid%yc(i,j)
        end do
        write(10,*)
    end do
    close(10)

    print *, 'Ramp grid written to ramp_grid.dat'
end program test_rampgrid
