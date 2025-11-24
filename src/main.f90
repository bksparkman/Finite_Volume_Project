program FVM_Project
    use makegrid
    use initial_cond
    use TwoD_SS
    use timestep
    use postpar
    implicit none

    ! Grid / Setup Parameters
    type(GridType)       :: grid
    type(UGridType)      :: ugrid
    type(FaceType)       :: face
    type(CellConn)       :: cconn
    type(FaceConn)       :: fconn
<<<<<<< HEAD
    integer              :: Nx=10, Ny=5, nc
=======
    integer              :: Nx=50, Ny=25, nc
>>>>>>> 92ce431 (Sod shock tube works, still have issues with ramp. Added initialization subroutine for cylinder.)
    real(8)              :: rampangle = 15.0d0, Rcyl, Rox, Roy, theta, stretchFactor
    real(8), parameter   :: Lx = 1.0d0, Ly = 0.25d0
    real(8), allocatable :: x(:,:), y(:,:), xc(:,:), yc(:,:), cell_vol(:,:), xce(:,:)
    character(len=100)   :: gridfile, ifacefile, jfacefile, cellfile

    ! Simulation Inputs
    real(8)              :: CFL, time, dt
    real(8)              :: dx
    integer              :: nstop

    ! Flow Parameters
    real(8)              :: r0, P0, T0, gamma, M

    ! Solution variable
    real(8), allocatable :: U(:,:), F(:,:), deltaU(:,:), U_old(:,:), V(:,:), Ug(:,:)
    real(8), allocatable :: r(:), uvel(:), vvel(:), velmag(:)
    real(8), allocatable :: E(:), P(:), c(:), ho(:)
    real(8), allocatable :: rho_residual(:), rho_residual_L2(:)

    ! Flags
    integer              :: gridflag, probflag

    ! Random initialization
    integer              :: i,j
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

    ! Flow Parameters
    gamma   = 1.4d0 
    r0      = 0.1d0
    P0      = 100000.0d0
    T0      = P0 / (r0 * 287)
    M       = 2.5d0

    gridflag = 3
    ! 1 for rectangular, uniform grid
    ! 2 for Ramp
    ! 3 for Cylinder
    probflag = 1
    
    time    = 0.0d0
<<<<<<< HEAD
    CFL     = 0.5d0
    nstop   = 40
=======
    CFL     = 0.8d0
    nstop   = 600
>>>>>>> 92ce431 (Sod shock tube works, still have issues with ramp. Added initialization subroutine for cylinder.)

    if (gridflag == 1) then
        print *, 'calling square grid'
        gridfile    = 'square_grid.dat'
        call square_grid(grid, Nx, Ny, Lx, Ly, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='square_grid.dat', status='replace', action='write')
        open(11, file='square_gridcc.dat', status='replace', action='write')
    elseif (gridflag == 2) then
        gridfile    = 'ramp_grid.dat'
        call ramp_grid(grid, Nx, Ny, Lx, Ly, rampangle, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='ramp_grid.dat', status='replace', action='write')
        open(11, file='ramp_gridcc.dat', status='replace', action='write')
    elseif (gridflag == 3) then
        gridfile= 'cyl_grid.dat'
        Rcyl    = 0.1d0
        Rox     = 0.25d0
        Roy     = 0.4d0
        theta   = 175.0d0
        stretchFactor = 1.0d0
        call cylinder_grid(grid, Nx, Ny, Rcyl, Rox, Roy, theta, stretchFactor, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='cyl_grid.dat', status='replace', action='write')
        open(11, file='cyl_gridcc.dat', status='replace', action='write')    
    end if

    !call read_grid(gridfile, Nx, Ny, x, y)
    !call compute_face_data(x, y, Nx, Ny, ifacefile, jfacefile)
    !call compute_cell_data(Nx, Ny, x, y, xc, yc, cell_vol, cellfile)

    do j = 1, grid%Ny+1
        do i = 1, grid%Nx+1
            write(10, *) grid%x(i,j), grid%y(i,j)
        end do
        write(10,*)
    end do
    close(10)

    do j = 1, grid%Ny
        do i = 1, grid%Nx
            write(11, *) grid%xc(i,j), grid%yc(i,j), grid%vol(i,j)
        end do
        write(11,*)
    end do
    close(11)
    
    call unwrapgrid(grid, ugrid)

    call faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)

    print *, 'grid unwrapped'
    call gridconn(grid, ugrid, cconn)
    call faceconncart(grid, ugrid, face,fconn)

    ! After ugrid is filled in
    allocate(U(4, ugrid%nc))
    allocate(deltaU(4, ugrid%nc), U_old(4, ugrid%nc), V(4,ugrid%nc))
    allocate(F(4, ugrid%nf))
    allocate(r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc))
    allocate(E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc))
    allocate(Ug(4, ugrid%nf))
    allocate(rho_residual(ugrid%nc), rho_residual_L2(nstop))

    deltaU(:,:) = 0.0d0
    F(:,:) = 0.0d0   

    ! Now, initialize before starting loop
    if (probflag .eq. 0) then
        call initialize_SS(ugrid, U, r0, P0, gamma)
    elseif (probflag .eq. 1) then
        call initialize_Ramp(ugrid, U, r0, P0, gamma, M) 
    elseif (probflag .eq. 2) then
<<<<<<< HEAD
=======
        ! Effectively the same as ramp but with cylinder
>>>>>>> 92ce431 (Sod shock tube works, still have issues with ramp. Added initialization subroutine for cylinder.)
        call initialize_cyl(ugrid, U, r0, P0, gamma, M) 
    end if

    call write_U(ugrid, U, 'U_init.dat')
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), U, Nx, Ny, 'U_init_tec.dat')

    print *, 'Number of cells = ', ugrid%nc
    print *, 'Number of faces = ', ugrid%nf

    dx      = minval(ugrid%vol(:))
    nc      = ugrid%nc
    print *, "Minimum cell volume is ", dx
    print *, "Number of cells is ",     nc

    print *, "---Beginning Iterations"
    print *, " Iter           Time              dt             CFL"
    print *, "-------     ------------     ------------     --------"

    do i = 1, nstop
        U_old(:,:) = U(:,:)
        rho_residual(:) = 0.0d0
        call compute_timestep(dx, CFL, gamma, U, dt, ugrid)
        call makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0)
        time = time + dt

        call MSW1(U, gamma, ugrid, face, fconn, F, M, Ug)

        ! Returns Flux * Face Area. Need to multiply by dt/Vol
        call update_solution(U, F, ugrid, face, fconn, deltaU)
        
        do j = 1, nc
            U(:,j) = U(:,j) + dt / ugrid%vol(j) * deltaU(:,j)
            rho_residual(j) = (U(1,j) - U_old(1,j)) / dt
        end do

        rho_residual_L2(i) = sqrt(sum(rho_residual**2) / real(nc, kind=8))
        
        print *, i, time, dt, CFL, rho_residual_L2(i)
        
        call cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
        V(1,:) = r
        V(2,:) = uvel
        V(3,:) = vvel
        V(4,:) = P

    end do

    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, Nx, Ny, 'U_final.dat')

end program

