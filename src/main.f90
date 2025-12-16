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
    integer              :: Nx=50, Ny=25, nc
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
    real(8)              :: r0, P0, T0, gamma, M

    ! Solution variable
    real(8), allocatable :: U(:,:), F(:,:), res(:,:), U_old(:,:), V(:,:), Ug(:,:)
    real(8), allocatable :: r(:), uvel(:), vvel(:), velmag(:)
    real(8), allocatable :: E(:), P(:), c(:), ho(:)
    real(8), allocatable :: rho_residual(:), rho_residual_L2(:)
    real(8), allocatable :: Ap(:,:,:), Am(:,:,:)
    real(8), allocatable :: deltaU(:,:)
    real(8), allocatable :: E_mat(:,:,:)
    real(8), allocatable :: U1(:,:), U2(:,:), U_new(:,:)

    ! Flags
    integer              :: gridflag, probflag, tflag

    ! Random initialization
    integer              :: i,j
    integer, allocatable :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        
    ! Add these arrays for viscous fluxes
    real(8), allocatable :: Fv(:,:)           ! Viscous fluxes
    real(8), allocatable :: res_visc(:,:)     ! Viscous residual
    integer              :: ivisc             ! 0=inviscid, 1=viscous

    ! Flow Parameters
    gamma   = 1.4d0 
    r0      = 0.1d0
    P0      = 1.0d5
    T0      = P0 / (r0 * 287)
    !M       = 2.5d0

    gridflag = 2
    ! 1 for rectangular, uniform grid
    ! 2 for Ramp
    ! 3 for Cylinder
    ! 4 for Flat Plate
    probflag = gridflag - 1
    ! 0 for SS
    ! 1 for Ramp
    ! 2 for Cylinder
    ! Mach numbers set in initialization
    tflag    = 1
    ! 1 for Explicit Euler
    ! 2 for Implicit
    ! 3 for RK3

    iuem      = 1
    ! 0 for Standard MSW1
    ! 1 for MSW1 with MUSCL
    lim       = 2
    ! 0=none, 1=minmod, 2=vanLeer, 3=superbee
    iflux     = 1
    ! 1=first-order, 2=second-order
    ivisc     = 0
    ! 0=inviscid, 1=viscous

    
    time        = 0.0d0
    CFL         = 0.9d0
    nstop       = 100000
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
    allocate(F(4, ugrid%nf), Ap(4,4,ugrid%nf), Am(4,4,ugrid%nf))
    allocate(r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc))
    allocate(E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc))
    allocate(Ug(4, ugrid%nf))
    allocate(rho_residual(ugrid%nc), rho_residual_L2(nstop))
    allocate(deltaU(4, ugrid%nc))
    allocate(E_mat(4,4,ugrid%nf))
    allocate(U1(4,ugrid%nc), U2(4,ugrid%nc), U_new(4,ugrid%nc))

    res(:,:) = 0.0d0
    F(:,:) = 0.0d0   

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

    call implicit_BC(ugrid, face, fconn, cconn, E_mat)

    ! Allocate viscous arrays
    if (ivisc == 1) then
        allocate(Fv(4, ugrid%nf))
        allocate(res_visc(4, ugrid%nc))
    end if
    
    ! ============================================
    ! MAIN TIME-STEPPING LOOP
    ! ============================================
    do i = 1, nstop
        U_old(:,:) = U(:,:)
        rho_residual(:) = 0.0d0
        
        ! Compute timestep
        call compute_timestep(dx, CFL, gamma, U, dt, ugrid)
        time = time + dt
        
        if (tflag == 1) then
            ! ============================================
            ! EXPLICIT EULER with Viscous Fluxes
            ! ============================================
            
            ! Step 1: Compute inviscid ghost cells
            call makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0)
            
            ! Step 2: Compute inviscid fluxes
            if (iuem == 0) then
                call MSW1(U, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
            elseif (iuem == 1) then
                call MSW1_MUSCL(U, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, &
                            lim, iflux)
            end if
            
            ! Step 3: Compute inviscid residual
            call update_solution(U, F, ugrid, face, fconn, res)
            
            ! Step 4: Compute viscous fluxes (SEPARATE from inviscid)
            if (ivisc == 1) then
                call compute_viscous_fluxes(U, gamma, ugrid, face, fconn, cconn, Fv, M)
                
                ! Step 5: Compute viscous residual
                call update_solution(U, Fv, ugrid, face, fconn, res_visc)
                
                ! Step 6: SUBTRACT viscous contribution (convention)
                res(:,:) = res(:,:) - res_visc(:,:)
            end if
            
            ! Step 7: Update solution
            do j = 1, nc
                rho_residual(j) = rho_residual(j) + res(1,j)**2 / ugrid%vol(j)
            end do
            
            rho_residual_L2(i) = sqrt(sum(rho_residual))
            
            do j = 1, nc
                U(:,j) = U(:,j) + dt / ugrid%vol(j) * res(:,j)
            end do
            
        elseif (tflag == 2) then
            ! ============================================
            ! IMPLICIT with Viscous Fluxes
            ! ============================================
            
            ! Ramp up CFL for implicit
            if (i == 200) then
                CFL = 2.0d0
            elseif (i == 400) then
                CFL = 10.0d0
            elseif (i == 600) then
                CFL = 30.0d0
            elseif (i == 800) then
                CFL = 50.0d0
            elseif (i == 1000) then
                CFL = 100.0d0
            ! ... etc
            end if
            
            ! Step 1: Inviscid ghost cells
            call makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0)
            
            ! Step 2: Inviscid fluxes
            if (iuem == 0) then
                call MSW1(U, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
            elseif (iuem == 1) then
                call MSW1_MUSCL(U, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, &
                            lim, iflux)
            end if
            
            ! Step 3: Inviscid residual
            call update_solution(U, F, ugrid, face, fconn, res)
            
            ! Step 4: Viscous fluxes (SEPARATE BCs)
            if (ivisc == 1) then
                call compute_viscous_fluxes(U, gamma, ugrid, face, fconn, cconn, Fv,M)
                call update_solution(U, Fv, ugrid, face, fconn, res_visc)
                res(:,:) = res(:,:) - res_visc(:,:)
            end if
            
            ! Step 5: Residual for monitoring
            do j = 1, nc
                rho_residual(j) = rho_residual(j) + res(1,j)**2 / ugrid%vol(j)
            end do
            rho_residual_L2(i) = sqrt(sum(rho_residual))
            
            ! Step 6: Implicit update
            call implicit_timestep(ugrid, face, fconn, cconn, U, Ug, M, dt, Ap, Am, &
                                deltaU, res, gamma, E_mat, iflux, ivisc)
            
            ! Step 7: Apply update
            U(:,:) = U(:,:) + deltaU(:,:)
            
        elseif (tflag == 3) then
            ! ============================================
            ! RK3 with Viscous Fluxes
            ! ============================================
            
            ! Stage 1
            call makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0)
            
            if (iuem == 0) then
                call MSW1(U, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
            elseif (iuem == 1) then
                call MSW1_MUSCL(U, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, lim, iflux)
            end if
            
            call update_solution(U, F, ugrid, face, fconn, res)
            
            if (ivisc == 1) then
                call compute_viscous_fluxes(U, gamma, ugrid, face, fconn, cconn, Fv,M)
                call update_solution(U, Fv, ugrid, face, fconn, res_visc)
                res(:,:) = res(:,:) - res_visc(:,:)
            end if
            
            do j = 1, nc
                U1(:,j) = U(:,j) + dt / ugrid%vol(j) * res(:,j)
            end do
            
            ! Stage 2
            call makeghosts(ugrid, face, fconn, U1, gamma, Ug, M, r0, P0, T0)
            
            if (iuem == 0) then
                call MSW1(U1, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
            elseif (iuem == 1) then
                call MSW1_MUSCL(U1, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, lim, iflux)
            end if
            
            call update_solution(U1, F, ugrid, face, fconn, res)
            
            if (ivisc == 1) then
                call compute_viscous_fluxes(U1, gamma, ugrid, face, fconn, cconn, Fv,M)
                call update_solution(U1, Fv, ugrid, face, fconn, res_visc)
                res(:,:) = res(:,:) - res_visc(:,:)
            end if
            
            do j = 1, nc
                U2(:,j) = 0.75d0*U(:,j) + 0.25d0*U1(:,j) + 0.25d0*dt / ugrid%vol(j) * res(:,j)
            end do
            
            ! Stage 3
            call makeghosts(ugrid, face, fconn, U2, gamma, Ug, M, r0, P0, T0)
            
            if (iuem == 0) then
                call MSW1(U2, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
            elseif (iuem == 1) then
                call MSW1_MUSCL(U2, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, lim, iflux)
            end if
            
            call update_solution(U2, F, ugrid, face, fconn, res)
            
            if (ivisc == 1) then
                call compute_viscous_fluxes(U2, gamma, ugrid, face, fconn, cconn, Fv,M)
                call update_solution(U2, Fv, ugrid, face, fconn, res_visc)
                res(:,:) = res(:,:) - res_visc(:,:)
            end if
            
            do j = 1, nc
                U_new(:,j) = (1.0d0/3.0d0)*U(:,j) + (2.0d0/3.0d0)*U2(:,j) + &
                            (2.0d0/3.0d0)*dt / ugrid%vol(j) * res(:,j)
            end do
            
            U(:,:) = U_new(:,:)
            
            ! Compute residual for monitoring
            rho_residual(:) = 0.0d0
            do j = 1, nc
                rho_residual(j) = res(1,j)**2 / ugrid%vol(j)
            end do
            rho_residual_L2(i) = sqrt(sum(rho_residual))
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
