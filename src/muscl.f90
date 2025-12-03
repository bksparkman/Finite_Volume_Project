module MUSCL_reconstruction
    use makegrid
    implicit none
    
contains

    !===============================================================
    ! MUSCL reconstruction for all faces
    ! Computes left and right states at each face using slopes
    !===============================================================
    subroutine MUSCL_reconstruct(U, ugrid, face, fconn, fneigh, UL, UR, limiter_type, muscl_order)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(FaceNeighbors), intent(in) :: fneigh
        real(8), intent(in)  :: U(4, ugrid%nc)
        real(8), intent(out) :: UL(4, ugrid%nf), UR(4, ugrid%nf)
        integer, intent(in)  :: limiter_type  ! 0=none, 1=minmod, 2=vanLeer, 3=superbee
        integer, intent(in)  :: muscl_order   ! 1=first-order, 2=second-order
        
        integer :: i, k, CL, CR, CLL, CRR
        real(8) :: deltaL(4), deltaR(4), delta_face(4)
        real(8) :: phi(4), r_ratio(4)
        real(8) :: kappa, eps
        real(8) :: rho_min, P_min
        
        ! MUSCL parameter: kappa = 1/3 gives 3rd order on uniform grids
        kappa = 1.0d0/3.0d0
        eps = 1.0d-14
        
        ! Loop over all faces
        do i = 1, ugrid%nf
            CL = fneigh%CL(i)
            CR = fneigh%CR(i)
            CLL = fneigh%CLL(i)
            CRR = fneigh%CRR(i)
            
            !===========================================================
            ! FIRST-ORDER: Just use cell-centered values
            !===========================================================
            if (muscl_order == 1) then
                if (CR > 0) then
                    UL(:,i) = U(:,CL)
                    UR(:,i) = U(:,CR)
                else
                    ! Boundary face - extrapolate from CL
                    UL(:,i) = U(:,CL)
                    UR(:,i) = U(:,CL)
                end if
                cycle
            end if
            
            !===========================================================
            ! SECOND-ORDER: MUSCL reconstruction
            !===========================================================
            
            ! Initialize slopes
            deltaL = 0.0d0
            deltaR = 0.0d0
            phi = 1.0d0  ! Default limiter value
            
            !-----------------------------------------------------------
            ! INTERIOR FACE: Both CL and CR exist
            !-----------------------------------------------------------
            if (CR > 0 .and. face%ftype(i) == 0) then
                ! Compute slopes for left cell (CL)
                if (CLL > 0) then
                    deltaL(:) = U(:,CL) - U(:,CLL)
                else
                    deltaL(:) = 0.0d0  ! No left neighbor - use zero slope
                end if
                
                ! Compute slopes for right cell (CR)
                if (CRR > 0) then
                    deltaR(:) = U(:,CRR) - U(:,CR)
                else
                    deltaR(:) = 0.0d0  ! No right neighbor
                end if
                
                ! Face-centered difference for limiting
                delta_face(:) = U(:,CR) - U(:,CL)
                
                ! Apply limiter to each variable
                if (limiter_type > 0) then
                    do k = 1, 4
                        if (abs(delta_face(k)) > eps) then
                            r_ratio(k) = deltaL(k) / delta_face(k)
                            phi(k) = limiter_function(r_ratio(k), limiter_type)
                        else
                            phi(k) = 0.0d0  ! No variation - use zero slope
                        end if
                    end do
                else
                    phi(:) = 1.0d0  ! No limiting
                end if
                
                ! Reconstruct left and right states at face
                UL(:,i) = U(:,CL) + 0.25d0*phi(:)*((1.0d0-kappa)*deltaL(:) + (1.0d0+kappa)*delta_face(:))
                UR(:,i) = U(:,CR) - 0.25d0*phi(:)*((1.0d0+kappa)*delta_face(:) + (1.0d0-kappa)*deltaR(:))
                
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
    function limiter_function(r, limiter_type) result(phi)
        implicit none
        real(8), intent(in) :: r
        integer, intent(in) :: limiter_type
        real(8) :: phi
        
        select case(limiter_type)
            case(0)  ! No limiter
                phi = 1.0d0
                
            case(1)  ! Minmod
                phi = max(0.0d0, min(1.0d0, r))
                
            case(2)  ! Van Leer
                phi = (r + abs(r)) / (1.0d0 + abs(r))
                
            case(3)  ! Superbee
                phi = max(0.0d0, min(2.0d0*r, 1.0d0), min(r, 2.0d0))
                
            case(4)  ! Van Albada
                phi = (r*r + r) / (r*r + 1.0d0)
                
            case default
                phi = 1.0d0
        end select
        
    end function limiter_function

end module MUSCL_reconstruction