!================================================================
! GRADIENT DEBUGGING TOOL
! Prints detailed information to diagnose Green-Gauss issues
!================================================================
program debug_gradients
    use makegrid
    use visc_fluxes
    implicit none
    
    type(UGridType) :: ugrid
    type(FaceType) :: face
    type(FaceConn) :: fconn
    type(CellConn) :: cconn
    
    real(8), allocatable :: U(:,:)
    real(8), allocatable :: grad_u(:,:), grad_v(:,:), grad_T(:,:)
    real(8) :: gamma
    integer :: nx, ny, ic, iface
    
    ! Small test grid
    nx = 3
    ny = 3
    gamma = 1.4d0
    
    write(*,*) "================================================================"
    write(*,*) "         GRADIENT DEBUG - Simple Linear Test"
    write(*,*) "================================================================"
    write(*,*) ""
    write(*,*) "Testing f(x,y) = x, expecting df/dx=1, df/dy=0"
    write(*,*) ""
    
    ! Create small grid
    call create_test_grid(ugrid, face, fconn, cconn, nx, ny)
    
    ! Allocate
    allocate(U(4, ugrid%nc))
    allocate(grad_u(2, ugrid%nc))
    allocate(grad_v(2, ugrid%nc))
    allocate(grad_T(2, ugrid%nc))
    
    ! Initialize with f(x,y) = x
    call initialize_linear_x(U, ugrid, gamma)
    
    ! Print grid info
    write(*,*) "GRID INFORMATION:"
    write(*,'(A,I4)') " Number of cells: ", ugrid%nc
    write(*,'(A,I4)') " Number of faces: ", ugrid%nf
    write(*,*) ""
    
    write(*,*) "CELL CENTERS AND VALUES:"
    write(*,*) " Cell    X       Y      Vol      u-value"
    do ic = 1, min(ugrid%nc, 9)
        write(*,'(I4,4F10.4)') ic, ugrid%xce(1,ic), ugrid%xce(2,ic), &
                               ugrid%vol(ic), U(2,ic)/U(1,ic)
    end do
    write(*,*) ""
    
    write(*,*) "FACE INFORMATION (first 12 faces):"
    write(*,*) " Face   X_f     Y_f    nx   ny   Sf  Type  CL  CR"
    do iface = 1, min(ugrid%nf, 12)
        write(*,'(I4,5F7.3,I5,2I4)') iface, face%fcx(iface), face%fcy(iface), &
                                     face%nx(iface), face%ny(iface), &
                                     face%Sf(iface), face%ftype(iface), &
                                     fconn%CL(iface), fconn%CR(iface)
    end do
    write(*,*) ""
    
    write(*,*) "CELL CONNECTIVITY (cell 5 - center cell):"
    ic = 5
    write(*,'(A,I4)') " Cell: ", ic
    write(*,'(A,I4)') "   Left face:  ", cconn%faceL(ic)
    write(*,'(A,I4)') "   Right face: ", cconn%faceR(ic)
    write(*,'(A,I4)') "   Bottom face:", cconn%faceB(ic)
    write(*,'(A,I4)') "   Top face:   ", cconn%faceT(ic)
    write(*,*) ""
    
    ! Manually compute gradient for center cell
    call manual_gradient_cell(ic, U, ugrid, face, fconn, cconn, gamma)
    write(*,*) ""
    
    ! Compute gradients using greengauss
    call greengauss(U, ugrid, face, fconn, cconn, gamma, &
                   grad_u, grad_v, grad_T)
    
    write(*,*) "COMPUTED GRADIENTS (all cells):"
    write(*,*) " Cell   du/dx   du/dy   (Expected: 1.0, 0.0)"
    do ic = 1, ugrid%nc
        write(*,'(I4,2F10.4)') ic, grad_u(1,ic), grad_u(2,ic)
    end do
    write(*,*) ""
    
    ! Cleanup
    deallocate(U, grad_u, grad_v, grad_T)
    call cleanup_grid(ugrid, face, fconn, cconn)
    
contains

    !================================================================
    ! Manually compute gradient for one cell to see the process
    !================================================================
    subroutine manual_gradient_cell(ic, U, ugrid, face, fconn, cconn, gamma)
        implicit none
        integer, intent(in) :: ic
        real(8), intent(in) :: U(:,:), gamma
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in) :: face
        type(FaceConn), intent(in) :: fconn
        type(CellConn), intent(in) :: cconn
        
        integer :: fL, fR, fB, fT, CL, CR
        real(8) :: sum_ux, sum_uy, vol
        real(8) :: u_face, nx, ny, Sf, contribution_x, contribution_y
        real(8) :: rL, rR, uL, uR
        
        write(*,'(A,I4)') "MANUAL GRADIENT CALCULATION FOR CELL ", ic
        write(*,'(A,F8.4,A,F8.4,A,F8.4)') " Position: (", ugrid%xce(1,ic), &
                                         ",", ugrid%xce(2,ic), "), Vol=", ugrid%vol(ic)
        
        fL = cconn%faceL(ic)
        fR = cconn%faceR(ic)
        fB = cconn%faceB(ic)
        fT = cconn%faceT(ic)
        vol = ugrid%vol(ic)
        
        sum_ux = 0.0d0
        sum_uy = 0.0d0
        
        ! Left face
        if (fL > 0) then
            CL = fconn%CL(fL)
            CR = fconn%CR(fL)
            nx = face%nx(fL)
            ny = face%ny(fL)
            Sf = face%Sf(fL)
            
            rL = U(1, CL)
            uL = U(2, CL) / rL
            
            if (CR > 0 .and. face%ftype(fL) == 0) then
                rR = U(1, CR)
                uR = U(2, CR) / rR
                u_face = 0.5d0 * (uL + uR)
            else
                u_face = uL
            end if
            
            ! Determine sign
            if (CL == ic) then
                contribution_x = u_face * nx * Sf
                contribution_y = u_face * ny * Sf
            else
                contribution_x = -u_face * nx * Sf
                contribution_y = -u_face * ny * Sf
            end if
            
            sum_ux = sum_ux + contribution_x
            sum_uy = sum_uy + contribution_y
            
            write(*,'(A,F8.4,A,2F7.3,A,F8.4,A,2F10.4)') &
                "  Left:  u_face=", u_face, " n=(", nx, ny, &
                ") Sf=", Sf, " contrib=", contribution_x, contribution_y
        end if
        
        ! Right face (similar for R, B, T...)
        if (fR > 0) then
            CL = fconn%CL(fR)
            CR = fconn%CR(fR)
            nx = face%nx(fR)
            ny = face%ny(fR)
            Sf = face%Sf(fR)
            
            rL = U(1, CL)
            uL = U(2, CL) / rL
            
            if (CR > 0 .and. face%ftype(fR) == 0) then
                rR = U(1, CR)
                uR = U(2, CR) / rR
                u_face = 0.5d0 * (uL + uR)
            else
                u_face = uL
            end if
            
            if (CL == ic) then
                contribution_x = u_face * nx * Sf
                contribution_y = u_face * ny * Sf
            else
                contribution_x = -u_face * nx * Sf
                contribution_y = -u_face * ny * Sf
            end if
            
            sum_ux = sum_ux + contribution_x
            sum_uy = sum_uy + contribution_y
            
            write(*,'(A,F8.4,A,2F7.3,A,F8.4,A,2F10.4)') &
                "  Right: u_face=", u_face, " n=(", nx, ny, &
                ") Sf=", Sf, " contrib=", contribution_x, contribution_y
        end if
        
        ! Bottom and Top faces
        if (fB > 0) then
            CL = fconn%CL(fB)
            CR = fconn%CR(fB)
            nx = face%nx(fB)
            ny = face%ny(fB)
            Sf = face%Sf(fB)
            
            rL = U(1, CL)
            uL = U(2, CL) / rL
            
            if (CR > 0 .and. face%ftype(fB) == 0) then
                rR = U(1, CR)
                uR = U(2, CR) / rR
                u_face = 0.5d0 * (uL + uR)
            else
                u_face = uL
            end if
            
            if (CL == ic) then
                contribution_x = u_face * nx * Sf
                contribution_y = u_face * ny * Sf
            else
                contribution_x = -u_face * nx * Sf
                contribution_y = -u_face * ny * Sf
            end if
            
            sum_ux = sum_ux + contribution_x
            sum_uy = sum_uy + contribution_y
            
            write(*,'(A,F8.4,A,2F7.3,A,F8.4,A,2F10.4)') &
                "  Bottom:u_face=", u_face, " n=(", nx, ny, &
                ") Sf=", Sf, " contrib=", contribution_x, contribution_y
        end if
        
        if (fT > 0) then
            CL = fconn%CL(fT)
            CR = fconn%CR(fT)
            nx = face%nx(fT)
            ny = face%ny(fT)
            Sf = face%Sf(fT)
            
            rL = U(1, CL)
            uL = U(2, CL) / rL
            
            if (CR > 0 .and. face%ftype(fT) == 0) then
                rR = U(1, CR)
                uR = U(2, CR) / rR
                u_face = 0.5d0 * (uL + uR)
            else
                u_face = uL
            end if
            
            if (CL == ic) then
                contribution_x = u_face * nx * Sf
                contribution_y = u_face * ny * Sf
            else
                contribution_x = -u_face * nx * Sf
                contribution_y = -u_face * ny * Sf
            end if
            
            sum_ux = sum_ux + contribution_x
            sum_uy = sum_uy + contribution_y
            
            write(*,'(A,F8.4,A,2F7.3,A,F8.4,A,2F10.4)') &
                "  Top:   u_face=", u_face, " n=(", nx, ny, &
                ") Sf=", Sf, " contrib=", contribution_x, contribution_y
        end if
        
        write(*,'(A,2F10.4)') "  Sum before dividing by volume: ", sum_ux, sum_uy
        write(*,'(A,2F10.4)') "  Final gradient (sum/vol):      ", sum_ux/vol, sum_uy/vol
        write(*,'(A,2F10.4)') "  Expected gradient:             ", 1.0d0, 0.0d0
        
    end subroutine manual_gradient_cell

    subroutine initialize_linear_x(U, ugrid, gamma)
        implicit none
        real(8), intent(out) :: U(:,:)
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in) :: gamma
        
        integer :: i
        real(8) :: x, rho, P, u_vel, v_vel, E
        
        rho = 1.0d0
        P = 1.0d0
        v_vel = 0.0d0
        
        do i = 1, ugrid%nc
            x = ugrid%xce(1, i)
            u_vel = x  ! f(x,y) = x
            
            U(1, i) = rho
            U(2, i) = rho * u_vel
            U(3, i) = rho * v_vel
            E = P / (gamma - 1.0d0) + 0.5d0 * rho * (u_vel**2 + v_vel**2)
            U(4, i) = E
        end do
        
    end subroutine initialize_linear_x

    ! Include grid creation and cleanup from test program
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
        
        x_min = 0.0d0
        x_max = 1.0d0
        y_min = 0.0d0
        y_max = 1.0d0
        
        dx = (x_max - x_min) / dble(nx)
        dy = (y_max - y_min) / dble(ny)
        
        ugrid%nc = nx * ny
        ugrid%nf = nx*(ny+1) + ny*(nx+1)
        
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
        
        cconn%faceL(:) = -1
        cconn%faceR(:) = -1
        cconn%faceB(:) = -1
        cconn%faceT(:) = -1
        
        iface = 0
        
        ! Horizontal faces
        do j = 1, ny
            do i = 0, nx
                iface = iface + 1
                face%fcx(iface) = x_min + dble(i) * dx
                face%fcy(iface) = y_min + (dble(j) - 0.5d0) * dy
                face%nx(iface) = 1.0d0
                face%ny(iface) = 0.0d0
                face%Sf(iface) = dy
                
                if (i == 0) then
                    face%ftype(iface) = 10
                    fconn%CL(iface) = (j-1)*nx + 1
                    fconn%CR(iface) = -1
                    cconn%faceL((j-1)*nx + 1) = iface
                else if (i == nx) then
                    face%ftype(iface) = 10
                    fconn%CL(iface) = (j-1)*nx + nx
                    fconn%CR(iface) = -1
                    cconn%faceR((j-1)*nx + nx) = iface
                else
                    face%ftype(iface) = 0
                    fconn%CL(iface) = (j-1)*nx + i
                    fconn%CR(iface) = (j-1)*nx + i + 1
                    cconn%faceR((j-1)*nx + i) = iface
                    cconn%faceL((j-1)*nx + i + 1) = iface
                end if
            end do
        end do
        
        ! Vertical faces
        do j = 0, ny
            do i = 1, nx
                iface = iface + 1
                face%fcx(iface) = x_min + (dble(i) - 0.5d0) * dx
                face%fcy(iface) = y_min + dble(j) * dy
                face%nx(iface) = 0.0d0
                face%ny(iface) = 1.0d0
                face%Sf(iface) = dx
                
                if (j == 0) then
                    face%ftype(iface) = 10
                    fconn%CL(iface) = i
                    fconn%CR(iface) = -1
                    cconn%faceB(i) = iface
                else if (j == ny) then
                    face%ftype(iface) = 10
                    fconn%CL(iface) = (j-1)*nx + i
                    fconn%CR(iface) = -1
                    cconn%faceT((j-1)*nx + i) = iface
                else
                    face%ftype(iface) = 0
                    fconn%CL(iface) = (j-1)*nx + i
                    fconn%CR(iface) = j*nx + i
                    cconn%faceT((j-1)*nx + i) = iface
                    cconn%faceB(j*nx + i) = iface
                end if
            end do
        end do
        
    end subroutine create_test_grid
    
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

end program debug_gradients