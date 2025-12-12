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
        
        integer :: i, k, CL, CR, CLL, CRR, nc
        real(8) :: Ucl(4), Ucll(4), Ucr(4), Ucrr(4)
        real(8) :: deltaL(4), deltaR(4), delta_face(4)
        real(8) :: phi_L(4), phi_R(4), r_ratio(4)
        real(8) :: kappa, eps
        real(8) :: rho_min, P_min
        real(8) :: pgrad(ugrid%nf), wt(ugrid%nf)

        ! Compute primitive variables for all neighbors
        real(8) :: rL, uvelL, vvelL, velmagL, eL, PL
        real(8) :: rR, uvelR, vvelR, velmagR, eR, PR
        real(8) :: rLL, uvelLL, vvelLL, velmagLL, eLL, PLL
        real(8) :: rRR, uvelRR, vvelRR, velmagRR, eRR, PRR
        real(8) :: gamma
        
        ! MUSCL parameter: kappa = 1/3 gives 3rd order on uniform grids
        !kappa = 1.0d0/3.0d0
        eps = 1.0d-14
        nc = ugrid%nc
        
        ! Loop over all faces
        do i = 1, ugrid%nf
            CL = fneigh%CL(i)
            CR = fneigh%CR(i)
            CLL = fneigh%CLL(i)
            CRR = fneigh%CRR(i)

            r_ratio(:)  = 0.0d0
            Ucl(:)      = 0.0d0
            Ucll(:)     = 0.0d0
            Ucr(:)      = 0.0d0
            Ucrr(:)     = 0.0d0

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
            if (CLL .gt. nc) then
                Ucll(:) = Ug(:,CLL)
            else
                Ucll(:) = U(:, CLL)
            endif
            rLL      = Ucll(1)
            uvelLL   = Ucll(2) / rLL
            vvelLL   = Ucll(3) / rLL
            velmagLL = sqrt(uvelLL**2 + vvelLL**2)
            eLL      = Ucll(4)
            PLL      = (gamma - 1.0d0) * (eLL - 0.5d0 * rLL * velmagLL**2)
            
            ! Left cell (L) - Always live
            Ucl(:)   = U(:,CL)
            rL       = Ucl(1)
            uvelL    = Ucl(2) / rL
            vvelL    = Ucl(3) / rL
            velmagL  = sqrt(uvelL**2 + vvelL**2)
            eL       = Ucl(4)
            PL       = (gamma - 1.0d0) * (eL - 0.5d0 * rL * velmagL**2)
            
            ! Right cell (R)
            if (Cr .lt. 1) then
                Ucr(:)  = Ug(:,i)
            else
                Ucr(:)  = U(:,CR)
            endif
            rR       = Ucr(1)
            uvelR    = Ucr(2) / rR
            vvelR    = Ucr(3) / rR
            velmagR  = sqrt(uvelR**2 + vvelR**2)
            eR       = Ucr(4)
            PR       = (gamma - 1.0d0) * (eR - 0.5d0 * rR * velmagR**2)
            
            ! Right-Right cell (RR)
            if (CRR .lt. 1) then
                Ucrr(:)  = Ug(:,i)     ! If R cell doesn't exist, RR won't. Set to ghost at R
            elseif (CRR .gt. nc) then
                Ucrr(:)  = Ug(:,CRR)   ! If RR is a ghost cell, set to ghost at RR
            else 
                Ucrr(:)  = U(:,CRR)
            endif
            rRR      = Ucrr(1)
            uvelRR   = Ucrr(2) / rRR
            vvelRR   = Ucrr(3) / rRR
            velmagRR = sqrt(uvelRR**2 + vvelRR**2)
            eRR      = Ucrr(4)
            PRR      = (gamma - 1.0d0) * (eRR - 0.5d0 * rRR * velmagRR**2)

            ! Initialize slopes
            deltaL = 0.0d0
            deltaR = 0.0d0
            
            ! Interior Face - All have 2 cell neighbors
            if (face%ftype(i) == 0) then

                ! Face-centered difference (always needed)
                delta_face(:) = U(:,CR) - U(:,CL)

                pgrad(i) = (PR - PL) / min(PR, PL)
                wt(i) = 1.0d0 / (1.0d0 + pgrad(i)**2)

                ! Compute slopes for left cell (CL)
                if (CLL > 0 .and. CLL <= ugrid%nc)then
                    deltaL(:) = Ucl(:) - Ucll(:)
                else
                    deltaL(:) = delta_face(:)
                    ! print *, "Check Cell connectivity. Second neighbor missing for interior face."
                end if
                
                ! Compute slopes for right cell (CR)
                if (CRR > 0 .and. CRR <= ugrid%nc) then
                    deltaR(:) = Ucrr(:) - Ucr(:)
                else
                    deltaR(:) = delta_face(:)
                    ! print *, "Check Cell connectivity. Second neighbor missing for interior face."
                end if
                
                ! Apply limiter to left state
                if (limiter_type > 0) then
                    do k = 1, 4
                        if (abs(delta_face(k)) > eps) then
                            r_ratio(k) = deltaL(k) / delta_face(k)
                            call limiter(r_ratio(k), phi_L(k), limiter_type)
                        else
                            phi_L(k) = 0.0d0
                        end if
                    end do
                end if
                
                ! Apply limiter to right state
                if (limiter_type > 0) then
                    do k = 1, 4
                        if (abs(delta_face(k)) > eps) then
                            r_ratio(k) = deltaR(k) / delta_face(k)
                            call limiter(r_ratio(k), phi_R(k), limiter_type)
                        else
                            phi_R(k) = 0.0d0
                        end if
                    end do
                end if
                
                ! Reconstruct left and right states at face
                UL(:,i) = U(:,CL) + 0.5d0 * phi_L(:) * delta_face(:)
                UR(:,i) = U(:,CR) - 0.5d0 * phi_R(:) * delta_face(:)
                
                ! ! CRITICAL: Ensure physical values (positive density and pressure)
                ! call enforce_physical_bounds(UL(:,i), U(:,CL), rho_min, P_min)
                ! call enforce_physical_bounds(UR(:,i), U(:,CR), rho_min, P_min)
                
            !-----------------------------------------------------------
            ! BOUNDARY FACE: Only CL exists (use first-order at boundaries)
            !-----------------------------------------------------------
            else
                ! For boundary faces, use first-order (safer and BC will be applied anyway)
                UL(:,i) = U(:,CL)
                UR(:,i) = Ug(:,i)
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