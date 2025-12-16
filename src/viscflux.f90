module visc_fluxes
    use makegrid
    implicit none
    
    ! Physical constants
    real(8), parameter :: Pr = 0.71d0           ! Prandtl number
    real(8), parameter :: cp = 1005.0d0         ! Specific heat at const pressure (J/kg·K)
    real(8), parameter :: R_gas = 287.0d0       ! Gas constant (J/kg·K)
    
contains

    !================================================================
    ! Main viscous flux computation routine
    ! Computes viscous fluxes at all faces using primitive variables
    !================================================================
    subroutine compute_viscous_fluxes(U, gamma, ugrid, face, fconn, cconn, Fv, M)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(CellConn), intent(in)  :: cconn
        real(8), intent(in)         :: U(4, ugrid%nc), gamma
        real(8), intent(out)        :: Fv(4, ugrid%nf)
        
        ! Local variables
        real(8), allocatable :: W(:,:)          ! Primitive viscous variables [rho, u, v, T]
        real(8) :: WL(4), WR(4), Wface(4), dW(4)
        real(8) :: Mprime(4,4), delta_n
        real(8) :: nx, ny, M
        integer :: i, CL, CR, nf
        
        nf = ugrid%nf
        allocate(W(4, ugrid%nc))
        
        ! Initialize
        Fv(:,:) = 0.0d0
        
        ! Convert conserved to viscous primitive variables for all cells
        call cons2visc_prim(U, gamma, ugrid, W)
        
        !===========================================================
        ! Loop over all faces
        !===========================================================
        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            
            !-------------------------------------------------------
            ! INTERIOR FACE: Both CL and CR exist
            !-------------------------------------------------------
            if (face%ftype(i) == 0) then
                WL(:) = W(:, CL)
                WR(:) = W(:, CR)
                
                ! Arithmetic average at face for coefficients
                Wface(:) = 0.5d0 * (WL(:) + WR(:))
                
                ! Gradient (forward differencing)
                dW(:) = WR(:) - WL(:)
                
                ! Distance between cell centers
                delta_n = sqrt((ugrid%xce(1,CR) - ugrid%xce(1,CL))**2 + &
                              (ugrid%xce(2,CR) - ugrid%xce(2,CL))**2)
                
                ! Form rotated viscous coefficient matrix
                call form_Mprime(Wface, gamma, nx, ny, Mprime)
                
                ! Compute viscous flux: Fv = M' * (dW/dn) * S
                Fv(:,i) = matmul(Mprime, dW(:)/delta_n) * face%Sf(i)
                
            !-------------------------------------------------------
            ! BOUNDARY FACE: Apply BCs
            !-------------------------------------------------------
            else
                WL(:) = W(:, CL)
                
                ! Get ghost cell state based on BC type
                call viscous_BC(WL, face%zn(i), WR, i, M, ugrid)
                
                ! Average for coefficients
                Wface(:) = 0.5d0 * (WL(:) + WR(:))
                
                ! Gradient
                dW(:) = WR(:) - WL(:)
                
                ! For boundary faces, use same distance as adjacent interior face
                ! Simple approximation: use characteristic cell size
                delta_n = sqrt(ugrid%vol(CL))
                
                ! Form M' and compute flux
                call form_Mprime(Wface, gamma, nx, ny, Mprime)
                Fv(:,i) = matmul(Mprime, dW(:)/delta_n) * face%Sf(i)
                
            end if
        end do
        
        deallocate(W)
        
    end subroutine compute_viscous_fluxes
    
    !================================================================
    ! Convert conserved to viscous primitive variables
    ! W = [rho, u, v, T]
    !================================================================
    subroutine cons2visc_prim(U, gamma, ugrid, W)
        implicit none
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in)  :: U(4, ugrid%nc), gamma
        real(8), intent(out) :: W(4, ugrid%nc)
        
        real(8) :: rho, uvel, vvel, E, P, T
        integer :: i, nc
        
        nc = ugrid%nc
        
        do i = 1, nc
            rho     = U(1,i)
            uvel    = U(2,i) / rho
            vvel    = U(3,i) / rho
            E       = U(4,i)
            
            ! Compute pressure
            P = (gamma - 1.0d0) * (E - 0.5d0 * rho * (uvel*uvel + vvel*vvel))
            
            ! Compute temperature from ideal gas law
            T = P / (rho * R_gas)
            
            ! Store primitive variables
            W(1,i) = rho
            W(2,i) = uvel
            W(3,i) = vvel
            W(4,i) = T
        end do
        
    end subroutine cons2visc_prim
    
    !================================================================
    ! Form rotated viscous coefficient matrix M'
    ! M' = Mxx*nx^2 + (Mxy + Myx)*nx*ny + Myy*ny^2
    !================================================================
    subroutine form_Mprime(W, gamma, nx, ny, Mprime)
        implicit none
        real(8), intent(in)  :: W(4), gamma, nx, ny
        real(8), intent(out) :: Mprime(4,4)
        
        real(8) :: Mxx(4,4), Mxy(4,4), Myx(4,4), Myy(4,4)
        real(8) :: rho, u, v, T
        real(8) :: mu, lambda, kappa
        
        ! Extract primitive variables
        rho = W(1)
        u = W(2)
        v = W(3)
        T = W(4)
        
        ! Compute transport properties
        call sutherland(T, mu)
        lambda = -2.0d0/3.0d0 * mu
        kappa = mu * cp / Pr
        
        ! Initialize matrices
        Mxx = 0.0d0
        Mxy = 0.0d0
        Myx = 0.0d0
        Myy = 0.0d0
        
        !===============================================================
        ! Mxx matrix (normal gradients in x-direction)
        !===============================================================
        Mxx(2,2) = lambda + 2.0d0*mu
        Mxx(3,3) = mu
        Mxx(4,2) = u*(lambda + 2.0d0*mu)
        Mxx(4,3) = v*mu
        Mxx(4,4) = kappa
        
        !===============================================================
        ! Mxy matrix (shear gradients, d/dy in x-momentum)
        !===============================================================
        Mxy(2,3) = lambda
        Mxy(3,2) = mu
        Mxy(4,2) = v*mu
        Mxy(4,3) = u*lambda
        
        !===============================================================
        ! Myx matrix (shear gradients, d/dx in y-momentum)
        !===============================================================
        Myx(2,3) = mu
        Myx(3,2) = lambda
        Myx(4,2) = v*lambda
        Myx(4,3) = u*mu
        
        !===============================================================
        ! Myy matrix (normal gradients in y-direction)
        !===============================================================
        Myy(2,2) = mu
        Myy(3,3) = lambda + 2.0d0*mu
        Myy(4,2) = u*mu
        Myy(4,3) = v*(lambda + 2.0d0*mu)
        Myy(4,4) = kappa
        
        !===============================================================
        ! Form rotated matrix
        !===============================================================
        Mprime = Mxx*nx*nx + (Mxy + Myx)*nx*ny + Myy*ny*ny
        
    end subroutine form_Mprime
    
    !================================================================
    ! Sutherland's law for dynamic viscosity
    !================================================================
    subroutine sutherland(T, mu)
        implicit none
        real(8), intent(in)  :: T
        real(8), intent(out) :: mu
        
        real(8), parameter :: mu_ref = 1.458d-6  ! kg/(m·s·K^0.5)
        real(8), parameter :: S = 110.4d0        ! Sutherland constant (K)
        
        ! Sutherland's formula
        mu = mu_ref * T**1.5d0 / (T + S)
        
    end subroutine sutherland
    
    !================================================================
    ! Viscous boundary conditions
    ! Sets ghost cell state based on BC type
    !================================================================
    subroutine viscous_BC(WL, zone, WG, faceID, M, ugrid) 
        implicit none
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in)  :: WL(4)      ! Left cell primitive variables
        integer, intent(in)  :: zone       ! BC type (1=inflow, 2=outflow, 3=no-slip wall, 4=slip wall)
        real(8), intent(out) :: WG(4)      ! Ghost cell primitive variables
        integer, intent(in) :: faceID
        real(8), intent(in) :: M

        !========================
        ! Added declarations
        !========================
        real(8) :: rho_L, u_L, v_L, T_L
        real(8) :: T_wall, r0, P0
        real(8) :: u_in, UVG(4)
        real(8) :: nx, ny, un, ut, un_g, ut_g, u_g, v_g, rho_g
        real(8), parameter :: gamma = 1.4
        !========================

        ! Extract left cell values
        rho_L = WL(1)
        u_L = WL(2)
        v_L = WL(3)
        T_L = WL(4)

        r0      = 0.1d0
        P0      = 1.0d5

        if (zone == 1) then
            ! INFLOW
            u_in = M * sqrt(gamma * P0 / r0)
            UVG(1) = r0
            UVG(2) = r0 * u_in
            UVG(3) = 0.0d0
            UVG(4) = P0 / (gamma - 1) + 0.5d0 * r0 * u_in*u_in

            call cons2visc_prim(UVG(:), gamma, ugrid, WG)

        elseif (zone == 2) then
            ! OUTFLOW: Zero gradient
            WG(:) = WL(:)

        elseif (zone == 3) then
            ! ISOTHERMAL WALL
            T_wall = 300.0d0
            WG(1) = rho_L * (2.0d0 * T_L / T_wall - 1.0d0)
            WG(2) = -u_L
            WG(3) = -v_L
            WG(4) = 2.0d0 * T_wall - T_L

        elseif (zone == 4) then
            ! Slip Wall
            nx = 0.0d0
            ny = 1.0d0
            un = u_L*nx + v_L*ny
            ut = -u_L*ny + v_L*nx
            un_g = -un
            ut_g = ut
            u_g = un_g*nx - ut_g*ny
            v_g = un_g*ny + ut_g*nx
            rho_g = rho_L
            WG(1) = rho_g
            WG(2) = u_g
            WG(3) = v_g
            WG(4) = T_L

        else
            WG(:) = WL(:)
        end if

    end subroutine viscous_BC

    !================================================================
    ! Implicit viscous flux update
    ! Computes delta_Fv = M'/dn * N * (delta_U_R - delta_U_L)
    !================================================================
    subroutine implicit_viscous_update(ugrid, face, fconn, cconn, U, gamma, &
                                       deltaU, delta_Fv)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(CellConn), intent(in)  :: cconn
        real(8), intent(in)         :: U(4, ugrid%nc), gamma
        real(8), intent(in)         :: deltaU(4, ugrid%nc)
        real(8), intent(out)        :: delta_Fv(4, ugrid%nf)
        
        real(8), allocatable :: W(:,:)
        real(8) :: WL(4), WR(4), Wface(4)
        real(8) :: Mprime(4,4), N(4,4), E(4,4), MN(4,4)
        real(8) :: delta_n, nx, ny
        integer :: i, CL, CR, nf
        
        nf = ugrid%nf
        allocate(W(4, ugrid%nc))
        
        delta_Fv(:,:) = 0.0d0
        
        ! Convert to viscous primitive variables
        call cons2visc_prim(U, gamma, ugrid, W)
        
        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            
            !-------------------------------------------------------
            ! INTERIOR FACE
            !-------------------------------------------------------
            if (face%ftype(i) == 0) then
                WL(:) = W(:, CL)
                WR(:) = W(:, CR)
                Wface(:) = 0.5d0 * (WL(:) + WR(:))
                
                delta_n = sqrt((ugrid%xce(1,CR) - ugrid%xce(1,CL))**2 + &
                              (ugrid%xce(2,CR) - ugrid%xce(2,CL))**2)
                
                call form_Mprime(Wface, gamma, nx, ny, Mprime)
                call form_N_matrix(Wface, gamma, N)
                
                ! delta_Fv = (M'/dn) * N * (deltaU_R - deltaU_L)
                MN = matmul(Mprime, N) / delta_n
                delta_Fv(:,i) = matmul(MN, deltaU(:,CR) - deltaU(:,CL)) * face%Sf(i)
                
            !-------------------------------------------------------
            ! BOUNDARY FACE
            !-------------------------------------------------------
            else
                WL(:) = W(:, CL)
                Wface(:) = WL(:)  ! Use left cell for coefficients
                
                delta_n = sqrt(ugrid%vol(CL))
                
                call form_Mprime(Wface, gamma, nx, ny, Mprime)
                call form_N_matrix(Wface, gamma, N)
                call form_E_matrix(face%ftype(i), Wface, E)
                
                ! delta_Fv = (M'/dn) * (I - E) * N * deltaU_L
                ! Note: For top/right boundaries, use (E - I) instead
                MN = matmul(Mprime, matmul(E - identity_4x4(), N)) / delta_n
                delta_Fv(:,i) = matmul(MN, deltaU(:,CL)) * face%Sf(i)
                
            end if
        end do
        
        deallocate(W)
        
    end subroutine implicit_viscous_update
    
    !================================================================
    ! Form N Jacobian matrix: dW/dU
    ! Maps conserved variable updates to primitive variable updates
    !================================================================
    subroutine form_N_matrix(W, gamma, N)
        implicit none
        real(8), intent(in)  :: W(4), gamma
        real(8), intent(out) :: N(4,4)
        
        real(8) :: rho, u, v, T, cv
        
        rho = W(1)
        u = W(2)
        v = W(3)
        T = W(4)
        
        cv = R_gas / (gamma - 1.0d0)
        
        N = 0.0d0
        
        ! Row 1: d(rho)/dU
        N(1,1) = 1.0d0
        
        ! Row 2: d(u)/dU
        N(2,1) = -u / rho
        N(2,2) = 1.0d0 / rho
        
        ! Row 3: d(v)/dU
        N(3,1) = -v / rho
        N(3,3) = 1.0d0 / rho
        
        ! Row 4: d(T)/dU
        N(4,1) = (u*u + v*v) / (2.0d0 * cv * rho) - T / rho
        N(4,2) = -u / (cv * rho)
        N(4,3) = -v / (cv * rho)
        N(4,4) = 1.0d0 / (cv * rho)
        
    end subroutine form_N_matrix
    
    !================================================================
    ! Form E matrix for implicit boundary conditions
    !================================================================
    subroutine form_E_matrix(bc_type, W, E)
        implicit none
        integer, intent(in)  :: bc_type
        real(8), intent(in)  :: W(4)
        real(8), intent(out) :: E(4,4)
        
        real(8) :: rho, u, v, T, T_wall
        
        rho = W(1)
        u = W(2)
        v = W(3)
        T = W(4)
        
        E = 0.0d0
        
        if (bc_type == 1) then
            !===========================================================
            ! ADIABATIC WALL
            !===========================================================
            E(1,1) = 1.0d0
            E(1,4) = 2.0d0 * rho / T
            E(2,2) = -1.0d0
            E(3,3) = -1.0d0
            E(4,4) = 1.0d0
            
        else if (bc_type == 1001) then
            !===========================================================
            ! ISOTHERMAL WALL
            !===========================================================
            T_wall = 300.0d0
            
            E(1,1) = 2.0d0 * T / T_wall - 1.0d0
            E(1,4) = 2.0d0 * rho / T_wall
            E(2,2) = -1.0d0
            E(3,3) = -1.0d0
            E(4,4) = -1.0d0
            
        else
            ! Default: identity (zero gradient)
            E = identity_4x4()
        end if
        
    end subroutine form_E_matrix
    
    !================================================================
    ! Helper function: 4x4 identity matrix
    !================================================================
    function identity_4x4() result(I)
        real(8) :: I(4,4)
        integer :: k
        
        I = 0.0d0
        do k = 1, 4
            I(k,k) = 1.0d0
        end do
        
    end function identity_4x4

end module visc_fluxes