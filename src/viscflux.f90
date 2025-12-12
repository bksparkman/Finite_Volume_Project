!================================================================
! COMPLETE TLNS IMPLEMENTATION MODULE
! Thin-Layer Navier-Stokes with viscous flux calculation
!================================================================
module visc_fluxes
    use makegrid
    implicit none
    
contains

    !================================================================
    ! Subroutine to compute the M matrices for Viscous Explicit Fluxes
    !================================================================
    subroutine viscFlux(U, ugrid, face, fconn, gamma, Ug, Fv)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, Ug(4, ugrid%nf)
        real(8), intent(out)        :: Fv(4, ugrid%nf)

        integer                     :: i, nc, nf, CL, CR
        ! Parameters for viscous flow
        real(8)                     :: Prandtl, cp, lambda_v, kappa
        real(8)                     :: nx, ny
        real(8), allocatable        :: Mxx(:,:,:), Mxy(:,:,:), Myx(:,:,:), Myy(:,:,:)
        real(8), allocatable        :: Mdash(:,:,:), dn(:)
        real(8)                     :: muface, Tface, uface, vface
        real(8)                     :: Ucl(4), Ucr(4)
        real(8)                     :: rL, uvelL, vvelL, velmagL, EL, PL, TL
        real(8)                     :: rR, uvelR, vvelR, velmagR, ER, PR, TR
        real(8)                     :: dWv(4), dWv_dn(4)
        real(8)                     :: xloc(ugrid%nc), yloc(ugrid%nc)
        real(8)                     :: gxc(2)
        real(8), parameter          :: R_gas = 287.0d0

        nc = ugrid%nc
        nf = ugrid%nf

        ! Allocate arrays
        allocate(Mxx(nf,4,4), Mxy(nf,4,4), Myx(nf,4,4), Myy(nf,4,4))
        allocate(Mdash(nf,4,4), dn(nf))

        ! Initialize
        Mxx = 0.0d0
        Mxy = 0.0d0
        Myx = 0.0d0
        Myy = 0.0d0
        Mdash = 0.0d0
        Fv = 0.0d0

        Prandtl = 0.71d0
        cp      = 1005.0d0

        Mxx(:, :, :) = 0.0d0
        Mxy(:, :, :) = 0.0d0
        Myx(:, :, :) = 0.0d0
        Myy(:, :, :) = 0.0d0

        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)

            xloc(:) = ugrid%xce(1,:)
            yloc(:) = ugrid%xce(2,:)

            ! Two conditions. Either boundary face or interior face
            CL = fconn%CL(i)
            CR = fconn%CR(i)
           
            ! Get left states to ultimately compute gradients
            Ucl(:) = U(:, CL)
            
            rL = Ucl(1)
            uvelL = Ucl(2) / rL
            vvelL = Ucl(3) / rL
            velmagL = sqrt(uvelL**2 + vvelL**2)
            EL = Ucl(4)
            PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * velmagL**2)
            TL = PL / (287.0d0 * rL)

            ! Now get right states
            if (face%ftype(i) .eq. 0) then
                ! Interior Face
                Ucr(:) = U(:, CR)
                dn(i)  = sqrt((xloc(CR) - xloc(CL))**2 + (yloc(CR) - yloc(CL))**2)
            elseif (face%ftype(i) .ne. 0) then
                ! Boundary Face - Need Ghost State
                Ucr(:) = Ug(:, i)
                gxc(1) = 2 * face%fcx(i) - ugrid%xce(1, CL)
                gxc(2) = 2 * face%fcy(i) - ugrid%xce(2, CL)
                dn(i)  = sqrt((gxc(1) - xloc(CL))**2 + (gxc(2) - yloc(CL))**2)
            end if

            rR      = Ucr(1)
            uvelR   = Ucr(2) / rR
            vvelR   = Ucr(3) / rR
            velmagR = sqrt(uvelR**2 + vvelR**2)
            ER      = Ucr(4)
            PR      = (gamma - 1.0d0) * (ER - 0.5d0 * rR * velmagR**2)
            TR      = PR / (287.0d0 * rR)

            uface = 0.5d0 * (uvelL + uvelR)
            vface = 0.5d0 * (vvelL + vvelR)
            Tface = 0.5d0 * (TL + TR)

            call sutherland(Tface, muface)
            lambda_v= -2.0d0 / 3.0d0 * muface
            kappa   = muface * cp / Prandtl


            ! Mxx, Mxy, Myx, and Myy are independent of whether
            ! face is interior or boundary. Just reconstruct them
            ! based on the face state, either from left and right state
            ! or left and ghost state.

            Mxx(i, 2, 2) = lambda_v + 2.0d0 * muface
            Mxx(i, 3, 3) = muface
            Mxx(i, 4, 2) = uface * (lambda_v + 2.0d0 * muface)
            Mxx(i, 4, 3) = vface * muface
            Mxx(i, 4, 4) = kappa

            Mxy(i, 2, 3) = lambda_v
            Mxy(i, 3, 2) = muface
            Mxy(i, 4, 2) = vface * muface
            Mxy(i, 4, 3) = uface * lambda_v

            Myx(i, 2, 3) = muface
            Myx(i, 3, 2) = lambda_v
            Myx(i, 4, 2) = vface * lambda_v
            Myx(i, 4, 3) = uface * muface

            Myy(i, 2, 2) = muface
            Myy(i, 3, 3) = lambda_v + 2.0d0 * muface
            Myy(i, 4, 2) = uface * muface
            Myy(i, 4, 3) = vface * (lambda_v + 2.0d0 * muface)
            Myy(i, 4, 4) = kappa

            Mdash(i, :, :) = Mxx(i,:,:) * nx ** 2 + (Mxy(i,:,:) + Myx(i,:,:))*nx*ny + Myy(i,:,:) * ny**2

            dWv(1) = rR - rL
            dWv(2) = uvelR - uvelL
            dWv(3) = vvelR - vvelL
            dWv(4) = TR - TL

            dWv_dn(:) = dWv(:) / dn(i)

            ! Need dW/dn
            Fv(:, i) = matmul(Mdash(i, :, :), dWv_dn(:)) * face%Sf(i)
        end do
    end subroutine viscFlux

    ! Sutherland's Law for Viscosity
    subroutine sutherland(T, mu)
        implicit none
        real(8), intent(in)     :: T
        real(8), intent(out)    :: mu
        real(8)                 :: mu_ref, T_ref, S

        mu_ref  = 1.716E-5
        T_ref   = 273.15
        S       = 110.4

        mu = mu_ref * (T / T_ref)**1.5d0 * (T_ref + S) / (T + S)
    end subroutine

    !================================================================
    ! MAIN VISCOUS FLUX ROUTINE - COMPLETE IMPLEMENTATION
    !================================================================
    ! subroutine viscflux(U, ugrid, face, fconn, cconn, gamma, &
    !                       Re, Prandtl, T_inf, mu_inf, Fv, include_viscous)
    !     implicit none
    !     type(UGridType), intent(in) :: ugrid
    !     type(FaceType), intent(in)  :: face
    !     type(FaceConn), intent(in)  :: fconn
    !     type(CellConn), intent(in)  :: cconn
    !     real(8), intent(in)  :: U(4, ugrid%nc)
    !     real(8), intent(in)  :: gamma, Re, Prandtl, T_inf, mu_inf
    !     logical, intent(in)  :: include_viscous
    !     real(8), intent(out) :: Fv(4, ugrid%nf)
        
    !     integer :: i, nf, CL, CR
    !     real(8) :: nx, ny, Sf
    !     real(8) :: rL, uL, vL, TL, PL, muL, EL
    !     real(8) :: rR, uR, vR, TR, PR, muR, ER
    !     real(8) :: r_face, u_face, v_face, T_face, mu_face
    !     real(8) :: dudx, dudy, dvdx, dvdy, dTdx, dTdy
    !     real(8) :: du_dn, dv_dn, dT_dn
    !     real(8) :: tau_xx, tau_yy, tau_xy, q_n
    !     real(8) :: cp, cv, k_thermal
    !     real(8) :: dx, dy, dn, R_air
        
    !     ! Gas properties
    !     cv = 1.0d0 / (gamma * (gamma - 1.0d0))
    !     cp = gamma * cv
    !     R_air = 287.051d0
        
    !     nf = ugrid%nf
    !     Fv(:,:) = 0.0d0
        
    !     if (.not. include_viscous) return
        
    !     do i = 1, nf
    !         CL = fconn%CL(i)
    !         CR = fconn%CR(i)
            
    !         nx = face%nx(i)
    !         ny = face%ny(i)
    !         Sf = face%Sf(i)

    !         ! Get left state
    !         rL = U(1,CL)
    !         uL = U(2,CL) / rL
    !         vL = U(3,CL) / rL
    !         EL = U(4,CL)
    !         PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * (uL**2 + vL**2))
    !         TL = PL / (R_air * rL)
    !         muL = sutherland_law(TL, T_inf, mu_inf)

    !         ! Now want to look at right side of faces
    !         ! Interior vs. Boundary
    !         if (face%ftype(i) .eq. 0) then
    !             ! Interior Faces
    !             rR = U(1,CR)
    !             uR = U(2,CR) / rR
    !             vR = U(3,CR) / rR
    !             ER = U(4,CR)
    !             PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * (uR**2 + vR**2))
    !             TR = PR / (R_air * rR)
    !             muR = sutherland_law(TR, T_inf, mu_inf)

    !             ! Average properties at face
    !             r_face = 0.5d0 * (rL + rR)
    !             u_face = 0.5d0 * (uL + uR)
    !             v_face = 0.5d0 * (vL + vR)
    !             T_face = 0.5d0 * (TL + TR)
    !             mu_face = 0.5d0 * (muL + muR)

    !             dx = ugrid%xce(1, CR) - ugrid%xce(1, CL)
    !             dy = ugrid%xce(2, CR) - ugrid%xce(2, CL)
    !             dn = sqrt(dx**2 + dy**2)

    !         elseif (face%ftype(i) .eq. 10) then
    !             ! CHECK FACE TYPE FROM DEFINITION
    !             ! Boundary Faces
    !             ! No-slip adiabatic wall
    !             r_face = rL
    !             u_face = 0.0d0
    !             v_face = 0.0d0
    !             T_face = TL  ! Adiabatic
    !             mu_face = muL

    !             ! Approximate distance to wall
    !             dn = sqrt((face%fcx(i) - ugrid%xce(1,CL))**2 + &
    !                         (face%fcy(i) - ugrid%xce(2,CL))**2)
                
    !             ! Velocity gradient at wall
    !             du_dn = (0.0d0 - uL) / dn
    !             dv_dn = (0.0d0 - vL) / dn
    !             dT_dn = 0.0d0  ! Adiabatic wall

    !         else
    !             ! Farfield or other - zero viscous flux
    !             cycle
    !         endif

    !         !========================================================
    !         ! STEP 3: Compute stress tensor components
    !         !========================================================
    !         ! Convert normal gradient to Cartesian gradients
    !         ! This is simplified - for full accuracy, need tangential gradients too
    !         dudx = du_dn * nx
    !         dudy = du_dn * ny
    !         dvdx = dv_dn * nx
    !         dvdy = dv_dn * ny
    !         dTdx = dT_dn * nx
    !         dTdy = dT_dn * ny
            
    !         ! Stress tensor (with bulk viscosity = -2/3 * mu)
    !         tau_xx = mu_face * (2.0d0 * dudx - (2.0d0/3.0d0) * (dudx + dvdy))
    !         tau_yy = mu_face * (2.0d0 * dvdy - (2.0d0/3.0d0) * (dudx + dvdy))
    !         tau_xy = mu_face * (dudy + dvdx)
            
    !         ! Thermal conductivity from Prandtl number
    !         k_thermal = mu_face * cp / Prandtl
            
    !         ! Heat flux (negative because it's in direction of decreasing T)
    !         q_n = -k_thermal * dT_dn

    !         ! Finally construct Viscous Fluxes
    !         Fv(i, 1) = 0.0d0
    !         Fv(i, 2) = tau_xx * nx + tau_xy * ny
    !         Fv(i, 3) = tau_xy * nx + tau_yy * ny
    !         Fv(i, 4) = (tau_xx * nx + tau_xy * ny) * u_face + (tau_xy * nx + tau_yy * ny) * v_face + &
    !                     (-k_thermal * (dTdx * nx + dTdy * ny))
            
    !         ! Multiply by face area to make consistent with inviscid flux
    !         Fv(i, :) = Fv(i, :) * face%Sf(i)
    !     end do
        
!     ! end subroutine viscflux

!     subroutine greengauss(U, ugrid, face, fconn, cconn, gamma, &
!                                   grad_u, grad_v, grad_T)
!         implicit none
!         type(UGridType), intent(in):: ugrid
!         type(FaceType), intent(in) :: face
!         type(FaceConn), intent(in) :: fconn
!         type(CellConn), intent(in) :: cconn
!         real(8), intent(in) :: U(4, ugrid%nc), gamma
!         real(8), intent(out) :: grad_u(2, ugrid%nc)  ! (du/dx, du/dy)
!         real(8), intent(out) :: grad_v(2, ugrid%nc)  ! (dv/dx, dv/dy)
!         real(8), intent(out) :: grad_T(2, ugrid%nc)  ! (dT/dx, dT/dy)
        
!         integer :: ic, nf, nc, fL, fR, fT, fB, CL, CR
!         real(8) :: uL, vL, TL, uR, vR, TR, u_face, v_face, T_face
!         real(8) :: rL, rR, PL, PR, EL, ER
!         real(8) :: sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty
!         real(8) :: nx, ny, Sf, vol

!         nf = ugrid%nf
!         nc = ugrid%nc

!         ! Want grad_u, grad_v, grad_T
!         grad_u(:, :) = 0.0d0
!         grad_v(:, :) = 0.0d0
!         grad_T(:, :) = 0.0d0

!         ! Want to loop over cells, get face center values, multiply by area and normal vector of face
!         ! Thne add the contribution from each face on a cell, then divide by the cell volume

!         do ic = 1, nc
!             ! Get cell neighbors and volumes
!             fL = cconn%faceL(ic)
!             fR = cconn%faceR(ic)
!             fB = cconn%faceB(ic)
!             fT = cconn%faceT(ic)
!             vol = ugrid%vol(ic)

!             ! Initialize Gradients for each cell
!             sum_ux = 0.0d0
!             sum_uy = 0.0d0
!             sum_vx = 0.0d0
!             sum_vy = 0.0d0
!             sum_Tx = 0.0d0
!             sum_Ty = 0.0d0

!             call add_face_contribution(fL, ic, U, ugrid, face, fconn, gamma, &
!                                     sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty)
!             call add_face_contribution(fR, ic, U, ugrid, face, fconn, gamma, &
!                                     sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty)
!             call add_face_contribution(fB, ic, U, ugrid, face, fconn, gamma, &
!                                     sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty)
!             call add_face_contribution(fT, ic, U, ugrid, face, fconn, gamma, &
!                                     sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty)

!             ! Divide by volume
!             grad_u(1, ic) = sum_ux / vol
!             grad_u(2, ic) = sum_uy / vol
!             grad_v(1, ic) = sum_vx / vol
!             grad_v(2, ic) = sum_vy / vol
!             grad_T(1, ic) = sum_Tx / vol
!             grad_T(2, ic) = sum_Ty / vol
!         end do

!     end subroutine greengauss
    
!     ! !================================================================
!     ! ! HELPER: Add face contribution to gradient
!     ! !================================================================
!     subroutine add_face_contribution(iface, ic, U, ugrid, face, fconn, gamma, &
!                                     sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty)
!         implicit none
!         type(UGridType), intent(in) :: ugrid
!         type(FaceType), intent(in) :: face
!         type(FaceConn), intent(in) :: fconn
!         integer, intent(in) :: iface, ic
!         real(8), intent(in) :: U(4, ugrid%nc), gamma
!         real(8), intent(inout) :: sum_ux, sum_uy, sum_vx, sum_vy, sum_Tx, sum_Ty
        
!         integer :: CL, CR
!         real(8) :: nx, ny, Sf, u_face, v_face, T_face
!         real(8) :: rL, uL, vL, TL, PL, EL
!         real(8) :: rR, uR, vR, TR, PR, ER
        
!         CL = fconn%CL(iface)
!         CR = fconn%CR(iface)
!         nx = face%nx(iface)
!         ny = face%ny(iface)
!         Sf = face%Sf(iface)
        
!         ! Get left state
!         rL = U(1, CL)
!         uL = U(2, CL) / rL
!         vL = U(3, CL) / rL
!         EL = U(4, CL)
!         PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * (uL**2 + vL**2))
!         TL = PL / (287.0d0 * rL)
        
!         if (CR > 0 .and. face%ftype(iface) == 0) then
!             ! Interior face - average
!             rR = U(1, CR)
!             uR = U(2, CR) / rR
!             vR = U(3, CR) / rR
!             ER = U(4, CR)
!             PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * (uR**2 + vR**2))
!             TR = PR / (287.0d0 * rR)
            
!             u_face = 0.5d0 * (uL + uR)
!             v_face = 0.5d0 * (vL + vR)
!             T_face = 0.5d0 * (TL + TR)
!         else
!             rR = Ug(1, iface)
!             uR = Ug(2, iface) / rR
!             vR = Ug(3, iface) / rR
!             ER = Ug(4, iface)
!             PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * (uR**2 + vR**2))
!             TR = PR / (287.0d0 * rR)
            
!             u_face = 0.5d0 * (uL + uR)
!             v_face = 0.5d0 * (vL + vR)
!             T_face = 0.5d0 * (TL + TR)
!             ! ! Boundary face
!             ! if (face%ftype(iface) == 10) then
!             !     ! Wall: u=v=0
!             !     u_face = 0.0d0
!             !     v_face = 0.0d0
!             !     T_face = TL
!             ! else
!             !     ! Other boundaries
!             !     u_face = uL
!             !     v_face = vL
!             !     T_face = TL
!             ! end if
!         end if
        
!         ! Determine sign based on which cell we are
!         if (CL == ic) then
!             ! This is an outward-pointing face for cell ic
!             sum_ux = sum_ux + u_face * nx * Sf
!             sum_uy = sum_uy + u_face * ny * Sf
!             sum_vx = sum_vx + v_face * nx * Sf
!             sum_vy = sum_vy + v_face * ny * Sf
!             sum_Tx = sum_Tx + T_face * nx * Sf
!             sum_Ty = sum_Ty + T_face * ny * Sf
!         else
!             ! This is an inward-pointing face for cell ic
!             sum_ux = sum_ux - u_face * nx * Sf
!             sum_uy = sum_uy - u_face * ny * Sf
!             sum_vx = sum_vx - v_face * nx * Sf
!             sum_vy = sum_vy - v_face * ny * Sf
!             sum_Tx = sum_Tx - T_face * nx * Sf
!             sum_Ty = sum_Ty - T_face * ny * Sf
!         end if
        
!     end subroutine add_face_contribution

!     !================================================================
!     ! IMPROVED VISCOUS FLUX WITH FULL GRADIENT CALCULATION
!     !================================================================
!     subroutine visc_fluxes_improved(U, ugrid, face, fconn, cconn, gamma, &
!                                    Re, Prandtl, T_inf, mu_inf, Fv, grad_u, grad_v, grad_T)
!         implicit none
!         type(UGridType), intent(in) :: ugrid
!         type(FaceType), intent(in)  :: face
!         type(FaceConn), intent(in)  :: fconn
!         type(CellConn), intent(in)  :: cconn
!         real(8), intent(in)  :: U(4, ugrid%nc)
!         real(8), intent(in)  :: gamma, Re, Prandtl, T_inf, mu_inf
!         real(8), intent(in)  :: grad_u(2, ugrid%nc)
!         real(8), intent(in)  :: grad_v(2, ugrid%nc)
!         real(8), intent(in)  :: grad_T(2, ugrid%nc)
!         real(8), intent(out) :: Fv(4, ugrid%nf)
        
!         integer :: i, nf, CL, CR
!         real(8) :: nx, ny, Sf
!         real(8) :: dudx, dudy, dvdx, dvdy, dTdx, dTdy
!         real(8) :: tau_xx, tau_yy, tau_xy, q_x, q_y
!         real(8) :: cp, cv, k_thermal, mu_face, T_face, u_face, v_face
!         real(8) :: rL, uL, vL, TL, PL, EL, muL
!         real(8) :: rR, uR, vR, TR, PR, ER, muR
        
!         cv = 1.0d0 / (gamma * (gamma - 1.0d0))
!         cp = gamma * cv
        
!         nf = ugrid%nf
!         Fv(:,:) = 0.0d0
        
!         do i = 1, nf
!             CL = fconn%CL(i)
!             CR = fconn%CR(i)
            
!             nx = face%nx(i)
!             ny = face%ny(i)
!             Sf = face%Sf(i)
            
!             ! Get cell-centered gradients
!             if (CR > 0 .and. face%ftype(i) == 0) then
!                 ! Average gradients at face
!                 dudx = 0.5d0 * (grad_u(1, CL) + grad_u(1, CR))
!                 dudy = 0.5d0 * (grad_u(2, CL) + grad_u(2, CR))
!                 dvdx = 0.5d0 * (grad_v(1, CL) + grad_v(1, CR))
!                 dvdy = 0.5d0 * (grad_v(2, CL) + grad_v(2, CR))
!                 dTdx = 0.5d0 * (grad_T(1, CL) + grad_T(1, CR))
!                 dTdy = 0.5d0 * (grad_T(2, CL) + grad_T(2, CR))
                
!                 ! Average properties
!                 rL = U(1, CL)
!                 uL = U(2, CL) / rL
!                 vL = U(3, CL) / rL
!                 EL = U(4, CL)
!                 PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * (uL**2 + vL**2))
!                 TL = PL / rL
!                 muL = sutherland_law(TL, T_inf, mu_inf)
                
!                 rR = U(1, CR)
!                 uR = U(2, CR) / rR
!                 vR = U(3, CR) / rR
!                 ER = U(4, CR)
!                 PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * (uR**2 + vR**2))
!                 TR = PR / rR
!                 muR = sutherland_law(TR, T_inf, mu_inf)
                
!                 u_face = 0.5d0 * (uL + uR)
!                 v_face = 0.5d0 * (vL + vR)
!                 T_face = 0.5d0 * (TL + TR)
!                 mu_face = 0.5d0 * (muL + muR)
                
!             else if (face%ftype(i) == 10) then
!                 ! Wall boundary
!                 dudx = grad_u(1, CL)
!                 dudy = grad_u(2, CL)
!                 dvdx = grad_v(1, CL)
!                 dvdy = grad_v(2, CL)
!                 dTdx = grad_T(1, CL)
!                 dTdy = grad_T(2, CL)
                
!                 rL = U(1, CL)
!                 uL = U(2, CL) / rL
!                 vL = U(3, CL) / rL
!                 EL = U(4, CL)
!                 PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * (uL**2 + vL**2))
!                 TL = PL / rL
                
!                 u_face = 0.0d0
!                 v_face = 0.0d0
!                 T_face = TL
!                 mu_face = sutherland_law(TL, T_inf, mu_inf)
!             else
!                 cycle
!             end if
            
!             ! Stress tensor
!             tau_xx = mu_face * (2.0d0 * dudx - (2.0d0/3.0d0) * (dudx + dvdy))
!             tau_yy = mu_face * (2.0d0 * dvdy - (2.0d0/3.0d0) * (dudx + dvdy))
!             tau_xy = mu_face * (dudy + dvdx)
            
!             ! Heat flux
!             k_thermal = mu_face * cp / Prandtl
!             q_x = -k_thermal * dTdx
!             q_y = -k_thermal * dTdy
            
!             ! Viscous flux
!             Fv(1, i) = 0.0d0
!             Fv(2, i) = (tau_xx * nx + tau_xy * ny) * Sf / Re
!             Fv(3, i) = (tau_xy * nx + tau_yy * ny) * Sf / Re
!             Fv(4, i) = (u_face * tau_xx + v_face * tau_xy + q_x) * nx * Sf / Re + &
!                       (u_face * tau_xy + v_face * tau_yy + q_y) * ny * Sf / Re
!         end do
        
!     end subroutine visc_fluxes_improved

end module visc_fluxes