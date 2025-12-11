!================================================================
! GRADIENT CALCULATION TEST SUITE
! Tests Green-Gauss gradient implementation with known functions
!================================================================
program test_gradients
    use makegrid
    use visc_fluxes
    implicit none
    
    type(UGridType) :: ugrid
    type(FaceType) :: face
    type(FaceConn) :: fconn
    type(CellConn) :: cconn
    
    real(8), allocatable :: U(:,:)
    real(8), allocatable :: grad_u(:,:), grad_v(:,:), grad_T(:,:)
    real(8) :: gamma, max_error_x, max_error_y, L2_error_x, L2_error_y
    integer :: test_case, nx, ny
    
    ! Test parameters
    gamma = 1.4d0
    
    write(*,*) "================================================================"
    write(*,*) "         GRADIENT CALCULATION TEST SUITE"
    write(*,*) "================================================================"
    write(*,*) ""
    
    ! Run multiple test cases on different grid sizes
    do test_case = 1, 5
        write(*,*) "================================================================"
        select case(test_case)
            case(1)
                write(*,*) "TEST 1: Linear function f(x,y) = x"
                write(*,*) "Expected: df/dx = 1, df/dy = 0"
            case(2)
                write(*,*) "TEST 2: Linear function f(x,y) = y"
                write(*,*) "Expected: df/dx = 0, df/dy = 1"
            case(3)
                write(*,*) "TEST 3: Quadratic function f(x,y) = 0.5(x^2 + y^2)"
                write(*,*) "Expected: df/dx = x, df/dy = y"
            case(4)
                write(*,*) "TEST 4: Mixed quadratic f(x,y) = x^2 + 2*x*y + y^2"
                write(*,*) "Expected: df/dx = 2x + 2y, df/dy = 2x + 2y"
            case(5)
                write(*,*) "TEST 5: Sinusoidal f(x,y) = sin(pi*x)*cos(pi*y)"
                write(*,*) "Expected: df/dx = pi*cos(pi*x)*cos(pi*y)"
                write(*,*) "          df/dy = -pi*sin(pi*x)*sin(pi*y)"
        end select
        write(*,*) "----------------------------------------------------------------"
        
        ! Test on different grid resolutions
        do nx = 10, 40, 10
            ny = nx
            write(*,'(A,I3,A,I3)') " Grid size: ", nx, " x ", ny
            
            ! Create grid
            call create_test_grid(ugrid, face, fconn, cconn, nx, ny)
            
            ! Allocate arrays
            allocate(U(4, ugrid%nc))
            allocate(grad_u(2, ugrid%nc))
            allocate(grad_v(2, ugrid%nc))
            allocate(grad_T(2, ugrid%nc))
            
            ! Initialize with test function
            call initialize_test_function(U, ugrid, test_case, gamma)
            
            ! Compute gradients
            call greengauss(U, ugrid, face, fconn, cconn, gamma, &
                          grad_u, grad_v, grad_T)
            
            ! Check errors
            call compute_gradient_error(U, ugrid, grad_u, test_case, &
                                       max_error_x, max_error_y, &
                                       L2_error_x, L2_error_y)
            
            ! Print results
            write(*,'(A,ES12.4)') "   Max error (x-gradient): ", max_error_x
            write(*,'(A,ES12.4)') "   Max error (y-gradient): ", max_error_y
            write(*,'(A,ES12.4)') "   L2 error (x-gradient):  ", L2_error_x
            write(*,'(A,ES12.4)') "   L2 error (y-gradient):  ", L2_error_y
            
            ! Determine pass/fail (tolerance depends on grid resolution)
            if (max_error_x < 1.0d-8 .and. max_error_y < 1.0d-8) then
                write(*,'(A)') "   STATUS: PASS"
            else if (max_error_x < 1.0d-4 .and. max_error_y < 1.0d-4) then
                write(*,'(A)') "   STATUS: ACCEPTABLE (check for 2nd order accuracy)"
            else
                write(*,'(A)') "   STATUS: FAIL - Check implementation!"
            end if
            write(*,*) ""
            
            ! Cleanup
            deallocate(U, grad_u, grad_v, grad_T)
            call cleanup_grid(ugrid, face, fconn, cconn)
        end do
        write(*,*) ""
    end do
    
    write(*,*) "================================================================"
    write(*,*) "                    TESTING COMPLETE"
    write(*,*) "================================================================"
    
contains

    !================================================================
    ! Create a simple rectangular test grid with proper connectivity
    !================================================================
    subroutine create_test_grid(ugrid, face, fconn, cconn, nx, ny)
        implicit none
        type(UGridType), intent(out) :: ugrid
        type(FaceType), intent(out) :: face
        type(FaceConn), intent(out) :: fconn
        type(CellConn), intent(out) :: cconn
        integer, intent(in) :: nx, ny
        
        integer :: i, j, ic, iface
        real(8) :: dx, dy, x, y
        real(8) :: x_min, x_max, y_min, y_max
        
        ! Domain bounds
        x_min = 0.0d0
        x_max = 1.0d0
        y_min = 0.0d0
        y_max = 1.0d0
        
        ! Grid spacing
        dx = (x_max - x_min) / dble(nx)
        dy = (y_max - y_min) / dble(ny)
        
        ! Number of cells and faces
        ugrid%nc = nx * ny
        ugrid%nf = nx*(ny+1) + ny*(nx+1)  ! Horizontal + vertical faces
        
        ! Allocate grid arrays
        allocate(ugrid%xce(2, ugrid%nc))
        allocate(ugrid%vol(ugrid%nc))
        allocate(face%fcx(ugrid%nf))
        allocate(face%fcy(ugrid%nf))
        allocate(face%nx(ugrid%nf))
        allocate(face%ny(ugrid%nf))
        allocate(face%Sf(ugrid%nf))
        allocate(face%ftype(ugrid%nf))
        allocate(fconn%CL(ugrid%nf))
        allocate(fconn%CR(ugrid%nf))
        allocate(cconn%faceL(ugrid%nc))
        allocate(cconn%faceR(ugrid%nc))
        allocate(cconn%faceB(ugrid%nc))
        allocate(cconn%faceT(ugrid%nc))
        
        ! Initialize cell centers and volumes
        ic = 0
        do j = 1, ny
            do i = 1, nx
                ic = ic + 1
                x = x_min + (dble(i) - 0.5d0) * dx
                y = y_min + (dble(j) - 0.5d0) * dy
                ugrid%xce(1, ic) = x
                ugrid%xce(2, ic) = y
                ugrid%vol(ic) = dx * dy
            end do
        end do
        
        ! Initialize connectivity to invalid values
        cconn%faceL(:) = -1
        cconn%faceR(:) = -1
        cconn%faceB(:) = -1
        cconn%faceT(:) = -1
        
        iface = 0
        
        ! ============================================================
        ! Create HORIZONTAL faces (constant y) - these go LEFT/RIGHT
        ! ============================================================
        do j = 1, ny
            do i = 0, nx
                iface = iface + 1
                face%fcx(iface) = x_min + dble(i) * dx
                face%fcy(iface) = y_min + (dble(j) - 0.5d0) * dy
                face%nx(iface) = 1.0d0
                face%ny(iface) = 0.0d0
                face%Sf(iface) = dy
                
                if (i == 0) then
                    ! Left boundary
                    face%ftype(iface) = 10
                    fconn%CL(iface) = (j-1)*nx + 1
                    fconn%CR(iface) = -1
                    cconn%faceL((j-1)*nx + 1) = iface
                else if (i == nx) then
                    ! Right boundary
                    face%ftype(iface) = 10
                    fconn%CL(iface) = (j-1)*nx + nx
                    fconn%CR(iface) = -1
                    cconn%faceR((j-1)*nx + nx) = iface
                else
                    ! Interior face
                    face%ftype(iface) = 0
                    fconn%CL(iface) = (j-1)*nx + i
                    fconn%CR(iface) = (j-1)*nx + i + 1
                    cconn%faceR((j-1)*nx + i) = iface
                    cconn%faceL((j-1)*nx + i + 1) = iface
                end if
            end do
        end do
        
        ! ============================================================
        ! Create VERTICAL faces (constant x) - these go BOTTOM/TOP
        ! ============================================================
        do j = 0, ny
            do i = 1, nx
                iface = iface + 1
                face%fcx(iface) = x_min + (dble(i) - 0.5d0) * dx
                face%fcy(iface) = y_min + dble(j) * dy
                face%nx(iface) = 0.0d0
                face%ny(iface) = 1.0d0
                face%Sf(iface) = dx
                
                if (j == 0) then
                    ! Bottom boundary
                    face%ftype(iface) = 10
                    fconn%CL(iface) = i
                    fconn%CR(iface) = -1
                    cconn%faceB(i) = iface
                else if (j == ny) then
                    ! Top boundary
                    face%ftype(iface) = 10
                    fconn%CL(iface) = (j-1)*nx + i
                    fconn%CR(iface) = -1
                    cconn%faceT((j-1)*nx + i) = iface
                else
                    ! Interior face
                    face%ftype(iface) = 0
                    fconn%CL(iface) = (j-1)*nx + i
                    fconn%CR(iface) = j*nx + i
                    cconn%faceT((j-1)*nx + i) = iface
                    cconn%faceB(j*nx + i) = iface
                end if
            end do
        end do
        
        ! Verify we created the right number of faces
        if (iface /= ugrid%nf) then
            write(*,*) "ERROR: Face count mismatch!", iface, ugrid%nf
            stop
        end if
        
    end subroutine create_test_grid
    
    !================================================================
    ! Initialize solution with test function
    !================================================================
    subroutine initialize_test_function(U, ugrid, test_case, gamma)
        implicit none
        real(8), intent(out) :: U(:,:)
        type(UGridType), intent(in) :: ugrid
        integer, intent(in) :: test_case
        real(8), intent(in) :: gamma
        
        integer :: i
        real(8) :: x, y, f, rho, P, u_vel, v_vel, E
        real(8), parameter :: pi = 3.141592653589793d0
        
        ! Set uniform flow conditions
        rho = 1.0d0
        P = 1.0d0
        v_vel = 0.0d0  ! Keep v=0 for simplicity
        
        do i = 1, ugrid%nc
            x = ugrid%xce(1, i)
            y = ugrid%xce(2, i)
            
            ! Test function stored in u-velocity
            select case(test_case)
                case(1)
                    f = x
                case(2)
                    f = y
                case(3)
                    f = 0.5d0 * (x**2 + y**2)
                case(4)
                    f = x**2 + 2.0d0*x*y + y**2
                case(5)
                    f = sin(pi*x) * cos(pi*y)
                case default
                    f = x
            end select
            
            u_vel = f
            
            ! Conservative variables
            U(1, i) = rho
            U(2, i) = rho * u_vel
            U(3, i) = rho * v_vel
            E = P / (gamma - 1.0d0) + 0.5d0 * rho * (u_vel**2 + v_vel**2)
            U(4, i) = E
        end do
        
    end subroutine initialize_test_function
    
    !================================================================
    ! Compute gradient error against analytical solution
    !================================================================
    subroutine compute_gradient_error(U, ugrid, grad_u, test_case, &
                                     max_error_x, max_error_y, &
                                     L2_error_x, L2_error_y)
        implicit none
        real(8), intent(in) :: U(:,:)
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in) :: grad_u(:,:)
        integer, intent(in) :: test_case
        real(8), intent(out) :: max_error_x, max_error_y
        real(8), intent(out) :: L2_error_x, L2_error_y
        
        integer :: i
        real(8) :: x, y, exact_dfdx, exact_dfdy, error_x, error_y
        real(8), parameter :: pi = 3.141592653589793d0
        
        max_error_x = 0.0d0
        max_error_y = 0.0d0
        L2_error_x = 0.0d0
        L2_error_y = 0.0d0
        
        do i = 1, ugrid%nc
            x = ugrid%xce(1, i)
            y = ugrid%xce(2, i)
            
            ! Analytical gradient
            select case(test_case)
                case(1)
                    exact_dfdx = 1.0d0
                    exact_dfdy = 0.0d0
                case(2)
                    exact_dfdx = 0.0d0
                    exact_dfdy = 1.0d0
                case(3)
                    exact_dfdx = x
                    exact_dfdy = y
                case(4)
                    exact_dfdx = 2.0d0*x + 2.0d0*y
                    exact_dfdy = 2.0d0*x + 2.0d0*y
                case(5)
                    exact_dfdx = pi * cos(pi*x) * cos(pi*y)
                    exact_dfdy = -pi * sin(pi*x) * sin(pi*y)
            end select
            
            ! Compute errors
            error_x = abs(grad_u(1, i) - exact_dfdx)
            error_y = abs(grad_u(2, i) - exact_dfdy)
            
            max_error_x = max(max_error_x, error_x)
            max_error_y = max(max_error_y, error_y)
            
            L2_error_x = L2_error_x + error_x**2
            L2_error_y = L2_error_y + error_y**2
        end do
        
        L2_error_x = sqrt(L2_error_x / dble(ugrid%nc))
        L2_error_y = sqrt(L2_error_y / dble(ugrid%nc))
        
    end subroutine compute_gradient_error
    
    !================================================================
    ! Cleanup grid arrays
    !================================================================
    subroutine cleanup_grid(ugrid, face, fconn, cconn)
        implicit none
        type(UGridType), intent(inout) :: ugrid
        type(FaceType), intent(inout) :: face
        type(FaceConn), intent(inout) :: fconn
        type(CellConn), intent(inout) :: cconn
        
        if (allocated(ugrid%xce)) deallocate(ugrid%xce)
        if (allocated(ugrid%vol)) deallocate(ugrid%vol)
        if (allocated(face%fcx)) deallocate(face%fcx)
        if (allocated(face%fcy)) deallocate(face%fcy)
        if (allocated(face%nx)) deallocate(face%nx)
        if (allocated(face%ny)) deallocate(face%ny)
        if (allocated(face%Sf)) deallocate(face%Sf)
        if (allocated(face%ftype)) deallocate(face%ftype)
        if (allocated(fconn%CL)) deallocate(fconn%CL)
        if (allocated(fconn%CR)) deallocate(fconn%CR)
        if (allocated(cconn%faceL)) deallocate(cconn%faceL)
        if (allocated(cconn%faceR)) deallocate(cconn%faceR)
        if (allocated(cconn%faceB)) deallocate(cconn%faceB)
        if (allocated(cconn%faceT)) deallocate(cconn%faceT)
        
    end subroutine cleanup_grid

end program test_gradients