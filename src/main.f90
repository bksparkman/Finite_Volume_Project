program FVM_Project
    use makegrid
    use initial_cond
    use TwoD_SS
    use visc_fluxes
    use timestep
    use postpar
    implicit none

    ! Grid / Setup Parameters
    type(GridType)       :: grid
    type(UGridType)      :: ugrid
    type(FaceType)       :: face
    type(CellConn)       :: cconn
    type(FaceConn)       :: fconn
    type(FaceNeighbors)  :: fneigh
    integer              :: Nx=50, Ny=50, nc
    real(8)              :: rampangle = 15.0d0, Rcyl, Rox, Roy, theta, stretchFactor
    real(8), parameter   :: Lx = 1.0d0, Ly = 0.1d0
    real(8), allocatable :: x(:,:), y(:,:), xc(:,:), yc(:,:), cell_vol(:,:), xce(:,:)
    character(len=100)   :: gridfile, ifacefile, jfacefile, cellfile

    ! Simulation Inputs
    real(8)              :: CFL, time, dt
    real(8)              :: dx
    integer              :: nstop
    integer              :: nplot  ! Write output every N iterations
    integer              :: iuem
    integer              :: lim, iflux

    ! Flow Parameters
    real(8)              :: r0, P0, T0, gamma, M, Tw, gxc(2)

    ! Solution variable
    real(8), allocatable :: U(:,:), F(:,:), Fv(:,:), res(:,:), U_old(:,:), V(:,:), Ug(:,:)
    real(8), allocatable :: r(:), uvel(:), vvel(:), velmag(:)
    real(8), allocatable :: E(:), P(:), c(:), ho(:)
    real(8), allocatable :: rho_residual(:), rho_residual_L2(:)
    real(8), allocatable :: Ap(:,:,:), Am(:,:,:)
    real(8), allocatable :: deltaU(:,:)
    real(8), allocatable :: E_mat(:,:,:)

    ! Flags
    integer              :: gridflag, probflag, tflag, ivisc

    ! Random initialization
    integer              :: i,j
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

    ! Flow Parameters
    gamma   = 1.4d0 
    r0      = 0.1d0
    P0      = 1.0d5
    T0      = P0 / (r0 * 287)
    Tw      = 300
    !M       = 2.5d0

    gridflag = 4
    ! 1 for rectangular, uniform grid
    ! 2 for Ramp
    ! 3 for Cylinder
    probflag = 3
    ! 0 for SS
    ! 1 for Ramp
    ! 2 for Cylinder
    ! Mach numbers set in initialization
    tflag    = 1
    ! 1 for Explicit
    ! 2 for Implicit

    iuem      = 1
    ! 0 for Standard MSW1
    ! 1 for MSW1 with MUSCL
    lim       = 1
    ! 0=none, 1=minmod, 2=vanLeer, 3=superbee
    iflux     = 1
    ! 1=first-order, 2=second-order
    ivisc     = 1
    ! 0=inviscid, 1 = viscous
    
    time        = 0.0d0
    CFL         = 0.90d0
    nstop       = 10000
    nplot       = 500  ! Write output every 50 iterations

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
    elseif (gridflag == 4) then
        gridfile    = 'fp_grid.dat'
        call flatplate_grid(grid, Nx, Ny, Lx, Ly, ftype_i, ftype_j, zn_i, zn_j)
        open(10, file='fp_grid.dat', status='replace', action='write')
        open(11, file='fp_gridcc.dat', status='replace', action='write')  
    end if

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
    call gridconn(grid, ugrid, face, cconn)
    call faceconncart(grid, ugrid, face, fconn)
    call cell2cell(ugrid, face, cconn, fconn)
    call face_neighbors(ugrid, face, fconn, cconn, fneigh)

    ! After ugrid is filled in
    allocate(U(4, ugrid%nc))
    allocate(res(4, ugrid%nc), U_old(4, ugrid%nc), V(4,ugrid%nc))
    allocate(F(4, ugrid%nf), Fv(4, ugrid%nf), Ap(4,4,ugrid%nf), Am(4,4,ugrid%nf))
    allocate(r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc))
    allocate(E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc))
    allocate(Ug(4, ugrid%nf))
    allocate(rho_residual(ugrid%nc), rho_residual_L2(nstop))
    allocate(deltaU(4, ugrid%nc))
    allocate(E_mat(4,4,ugrid%nf))

    res(:,:) = 0.0d0
    F(:,:) = 0.0d0   
    Ug(:,:) = 0.0d0  ! Initialize everything to zero

    ! Now, initialize before starting loop
    if (probflag .eq. 0) then
        call initialize_SS(ugrid, U, r0, P0, gamma)
    elseif (probflag .eq. 1) then
        M = 2.5d0 
        call initialize_Ramp(ugrid, U, r0, P0, gamma, M)
    elseif (probflag .eq. 2) then
        M = 5.0d0
        call initialize_cyl(ugrid, U, r0, P0, gamma, M) 
    elseif (probflag .eq. 3) then
        M = 1.5d0
        call initialize_FP(ugrid, U, r0, P0, gamma, M)
    end if

    ! Write initial condition to separate file
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), U, Nx, Ny, 'U_init_tec.dat')

    ! Initialize animation file
    call tecplot_init('solution_animation.plt')
    
    ! Convert conserved to primitive for initial zone
    call cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
    V(1,:) = r
    V(2,:) = uvel
    V(3,:) = vvel
    V(4,:) = P
    
    ! Write initial condition as first zone
    call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, Nx, Ny, time, 0)

    print *, 'Number of cells = ', ugrid%nc
    print *, 'Number of faces = ', ugrid%nf

    dx      = (minval(ugrid%vol(:)))*50
    nc      = ugrid%nc
    print *, "Minimum cell volume is ", dx
    print *, "Number of cells is ",     nc

    print *, "---Beginning Iterations"
    print *, " Iter           Time              dt             CFL          Residual"
    print *, "-------     ------------     ------------     --------     ------------"

    if (tflag .eq. 2) then
        call implicit_BC(ugrid, face, fconn, cconn, E_mat)
    end if

    do i = 1, nstop
        U_old(:,:) = U(:,:)
        rho_residual(:) = 0.0d0
        ! if (i == 200) then
        !     CFL = 20.0d0
        ! elseif (i == 400) then
        !     CFL = 25.0d0
        ! elseif (i == 600) then
        !     CFL = 30.0d0
        ! elseif (i == 800) then
        !     CFL = 40.0d0
        ! ! elseif (i == 1000) then
        ! !     CFL = 50.0d0
        ! ! elseif (i == 1200) then
        ! !     CFL = 65.0d0
        ! ! elseif (i == 5000) then
        ! !     CFL = 100.0d0   
        ! ! elseif (i == 2000) then
        ! !     CFL = 500.0d0
        ! end if

        call compute_timestep(dx, CFL, gamma, U, dt, ugrid)

        !print *, 'DEBUG dt, dx =', dt, dx

        call makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0, Tw)
        time = time + dt

        if (iuem .eq. 0) then
            ! Standard MSW1
            call MSW1(U, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
        elseif (iuem .eq. 1) then
            ! MSW1 with MUSCL reconstruction
            call MSW1_MUSCL(U, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, &
                          lim, iflux)
        end if

        if (ivisc .eq. 1) then
            call viscFlux(U, ugrid, face, fconn, gamma, Ug, Fv)
            F(:,:) = F(:,:) + Fv(:,:)
        end if

        !Returns Flux * Face Area. Need to multiply by dt/Vol
        call update_solution(U, F, ugrid, face, fconn, res)
        
        do j = 1, nc
            rho_residual(j) = rho_residual(j) + res(1,j)**2 / ugrid%vol(j)
        end do
        
        rho_residual_L2(i) = sqrt(sum(rho_residual))

        if (tflag == 1) then
            ! Explicit
            do j = 1, nc
                U(:,j) = U(:,j) + dt / ugrid%vol(j) * res(:,j)
            end do
        elseif (tflag == 2) then
            ! Implicit
            call implicit_timestep(ugrid, face, fconn, cconn, U, Ug, M, dt, Ap, Am, deltaU, res, gamma, E_mat)
            U(:,:) = U(:,:) + deltaU(:,:)
        end if
        
        print '(I8,4E17.8)', i, time, dt, CFL, rho_residual_L2(i)
        
        ! Write output every output_freq iterations
        if (mod(i, nplot) == 0 .or. i == nstop) then
            call cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
            V(1,:) = r
            V(2,:) = uvel
            V(3,:) = vvel
            V(4,:) = P
            
            call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, Nx, Ny, time, i)
            print *, '  --> Output written at iteration ', i
        end if
        
        if (rho_residual_L2(i) < ((1.0d-6)*rho_residual_L2(1))) then
            print *, 'Converged after ', i, ' iterations.'
            
            ! Write final converged solution
            call cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
            V(1,:) = r
            V(2,:) = uvel
            V(3,:) = vvel
            V(4,:) = P
            call tecplot_write_zone(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, Nx, Ny, time, i)
            
            exit
        end if

    end do

    ! Close animation file
    call tecplot_close()
    
    ! Write final solution to separate file as well
    call write_tecplot(ugrid, ugrid%xce(1,:), ugrid%xce(2,:), V, Nx, Ny, 'U_final.dat')
    
    print *, 'Simulation complete!'
    print *, 'Animation file: solution_animation.dat'
    print *, 'Final solution: U_final.dat'

end program FVM_Project
