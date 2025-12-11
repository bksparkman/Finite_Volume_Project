module MUSCL_reconstruction
    use makegrid
    implicit none
    
contains

    !===============================================================
    ! MUSCL reconstruction for all faces
    ! Computes left and right states at each face using slopes
    !===============================================================
    subroutine MUSCL_reconstruct(U, Ug, ugrid, face, fconn, fneigh, UL, UR, limiter_type, muscl_order)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(FaceNeighbors), intent(in) :: fneigh
        real(8), intent(in)  :: U(4, ugrid%nc), Ug(4, ugrid%nf)
        real(8), intent(out) :: UL(4, ugrid%nf), UR(4, ugrid%nf)
        integer, intent(in)  :: limiter_type  ! 0=none, 1=minmod, 2=vanLeer, 3=superbee
        integer, intent(in)  :: muscl_order   ! 1=first-order, 2=second-order
        
        integer :: i, k, CL, CR, CLL, CRR
        real(8) :: deltaL(4), deltaR(4), delta_face(4)
        real(8) :: phi(4), r_ratio(4)
        real(8) :: kappa, eps
        real(8) :: rho_min, P_min

        ! Compute primitive variables for all neighbors
        real(8) :: rL, uL, vL, velmagL, eL, PL
        real(8) :: rR, uR, vR, velmagR, eR, PR
        real(8) :: rLL, uLL, vLL, velmagLL, eLL, PLL
        real(8) :: rRR, uRR, vRR, velmagRR, eRR, PRR
        real(8) :: gamma
        
        ! MUSCL parameter: kappa = 1/3 gives 3rd order on uniform grids
        !kappa = 1.0d0/3.0d0
        eps = 1.0d-14
        
        ! Loop over all faces
        do i = 1, ugrid%nf
            CL = fneigh%CL(i)
            CR = fneigh%CR(i)
            CLL = fneigh%CLL(i)
            CRR = fneigh%CRR(i)

            r_ratio(:) = 0.0d0

            !===========================================================
            ! FIRST-ORDER: Just use cell-centered values
            !===========================================================
            if (muscl_order == 1) then
                if (face%ftype(i) .eq. 0) then
                    UL(:,i) = U(:,CL)
                    UR(:,i) = U(:,CR)
                else
                    ! Boundary face - Use Ghost Cell States
                    UL(:,i) = U(:,CL)
                    UR(:,i) = Ug(:,CR)  ! Same as Ug(:,i)
                end if
                cycle
            end if
            
            !===========================================================
            ! SECOND-ORDER: MUSCL reconstruction
            !===========================================================
                        
            gamma = 1.4d0
            
            ! Left-Left cell (LL)
            rLL      = U(1, CLL)
            uLL      = U(2, CLL) / rLL
            vLL      = U(3, CLL) / rLL
            velmagLL = sqrt(uLL**2 + vLL**2)
            eLL      = U(4, CLL)
            PLL      = (gamma - 1.0d0) * (eLL - 0.5d0 * rLL * velmagLL**2)
            
            ! Left cell (L)
            rL       = U(1, CL)
            uL       = U(2, CL) / rL
            vL       = U(3, CL) / rL
            velmagL  = sqrt(uL**2 + vL**2)
            eL       = U(4, CL)
            
            ! Right cell (R)
            rR       = U(1, CR)
            uR       = U(2, CR) / rR
            vR       = U(3, CR) / rR
            velmagR  = sqrt(uR**2 + vR**2)
            eR       = U(4, CR)
            
            ! Right-Right cell (RR)
            rRR      = U(1, CRR)
            uRR      = U(2, CRR) / rRR
            vRR      = U(3, CRR) / rRR
            velmagRR = sqrt(uRR**2 + vRR**2)
            eRR      = U(4, CRR)
            PRR      = (gamma - 1.0d0) * (eRR - 0.5d0 * rRR * velmagRR**2)

            ! Initialize slopes
            deltaL = 0.0d0
            deltaR = 0.0d0
            phi = 1.0d0  ! Default limiter value
            
            ! Interior Face - All have 2 cell neighbors
            if (face%ftype(i) == 0) then
                ! Compute slopes for left cell (CL)
                if (CLL > 0) then
                    deltaL(:) = U(:,CL) - U(:,CLL)
                else
                    print *, "Check Cell connectivity. Second neighbor missing for interior face."
                end if
                
                ! Compute slopes for right cell (CR)
                if (CRR > 0) then
                    deltaR(:) = U(:,CRR) - U(:,CR)
                else
                    print *, "Check Cell connectivity. Second neighbor missing for interior face."
                end if
                
                ! Face-centered difference for limiting
                delta_face(:) = U(:,CR) - U(:,CL)
                
                ! Apply limiter to each variable
                if (limiter_type > 0) then
                    do k = 1, 4
                        if (abs(delta_face(k)) > eps) then
                            r_ratio(k) = (U(k,CL) - U(k, CLL)) / (U(k,CR) - U(k,CL))
                            call limiter(r_ratio(k), phi(k), limiter_type)
                        else
                            phi(k) = 0.0d0  ! No variation - use zero slope
                        end if
                    end do
                else
                    print *, "Warning: Calling MUSCL with no Limiter."
                    phi(:) = 1.0d0  ! No limiting
                end if
                
                ! Reconstruct left and right states at face
                UL(:,i) = U(:,CL) + 0.50d0*phi(:) * deltaL(:)
                UR(:,i) = U(:,CR) - 0.50d0*phi(:) * deltaR(:)
                
                ! CRITICAL: Ensure physical values (positive density and pressure)
                call enforce_physical_bounds(UL(:,i), U(:,CL), rho_min, P_min)
                call enforce_physical_bounds(UR(:,i), U(:,CR), rho_min, P_min)
                
            !-----------------------------------------------------------
            ! BOUNDARY FACE: Only CL exists (use first-order at boundaries)
            !-----------------------------------------------------------
            else
                ! For boundary faces, use first-order (safer and BC will be applied anyway)
                UL(:,i) = U(:,CL)
                UR(:,i) = U(:,CL)
            end if
        end do
        
    end subroutine MUSCL_reconstruct
    
    !===============================================================
    ! Enforce physical bounds on reconstructed states
    ! Prevents negative density or pressure that cause NaNs
    !===============================================================
    subroutine enforce_physical_bounds(U_recon, U_cell, rho_min, P_min)
        implicit none
        real(8), intent(inout) :: U_recon(4)
        real(8), intent(in)    :: U_cell(4)
        real(8), intent(out)   :: rho_min, P_min
        real(8) :: rho, u, v, E, P, gamma
        real(8) :: rho_threshold, P_threshold
        
        gamma = 1.4d0
        rho_threshold = 1.0d-10
        P_threshold = 1.0d-10
        
        ! Check density
        rho = U_recon(1)
        if (rho < rho_threshold) then
            ! Fallback to first-order (cell-centered value)
            U_recon(:) = U_cell(:)
            rho_min = rho
            return
        end if
        
        ! Check pressure
        u = U_recon(2) / rho
        v = U_recon(3) / rho
        E = U_recon(4)
        P = (gamma - 1.0d0) * (E - 0.5d0 * rho * (u*u + v*v))
        
        if (P < P_threshold) then
            ! Fallback to first-order
            U_recon(:) = U_cell(:)
            P_min = P
            return
        end if
        
        rho_min = rho
        P_min = P
        
    end subroutine enforce_physical_bounds
    
    !===============================================================
    ! Limiter function
    !===============================================================
    subroutine limiter(r, phi, limiter_type)
        implicit none
        real(8), intent(in)     :: r
        integer, intent(in)     :: limiter_type
        real(8), intent(out)    :: phi
        
        if (limiter_type .eq. 0) then
            ! No limiter
            phi = 1.0d0   
        elseif (limiter_type .eq. 1) then
            ! Minmod
            phi = max(0.0d0, min(1.0d0, r))    
        elseif (limiter_type .eq. 2) then
            ! Van Leer
            phi = (r + abs(r)) / (1.0d0 + abs(r))
        elseif (limiter_type .eq. 3) then
            ! Superbee
            phi = max(0.0d0, min(2.0d0*r, 1.0d0), min(r, 2.0d0))
        elseif (limiter_type .eq. 4) then
            ! Van Albada
            phi = (r*r + r) / (r*r + 1.0d0)
        end if
        
    end subroutine limiter

end module MUSCL_reconstruction