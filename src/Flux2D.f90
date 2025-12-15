module TwoD_SS
    use makegrid          ! <-- gives UGridType, FaceType, FaceConn
    use MUSCL_reconstruction
    use initial_cond
    implicit none

    contains

    subroutine makeghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0, Tw)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: U(4, ugrid%nc), gamma, M
        real(8), intent(out)        :: Ug(4, ugrid%nf)
        integer                     :: i, nif, nf, ng, CL, CR
        real(8)                     :: nx, ny, Ucl(4), r, uvel, vvel, E, P, c, un, uR, vR, u_in
        real(8)                     :: r0, P0, T0, Tw, T, TR, rg, PR, R_gas=287.0d0

            nf  = ugrid%nf
            nif = ugrid%nif
            ng  = ugrid%ng

            Ug(:,:) = 0.0d0
            
            ! Loop through all boundary faces
            do i = nif+1, nf
                nx = face%nx(i)
                ny = face%ny(i)
                CL = fconn%CL(i)
                CR = fconn%CR(i)
                Ucl(:) = U(:, CL)

                r = Ucl(1)
                uvel = Ucl(2)/r
                vvel = Ucl(3)/r
                E = Ucl(4)
                P = (gamma-1.0d0)*(E - 0.5d0*r*(uvel*uvel + vvel*vvel))
                c = sqrt(gamma*P / r)
                T = P / (R_gas * r)
                un = uvel*nx + vvel*ny

                if (face%ftype(i) == 1) then
                    !============================================================
                    ! SLIP WALL (for inviscid or top boundary)
                    !============================================================
                    uR = uvel - 2.0d0*un*nx
                    vR = vvel - 2.0d0*un*ny
                    P = (gamma-1.0d0)*(E - 0.5d0*r*(uR*uR + vR*vR))

                    Ug(1, i) = r
                    Ug(2, i) = r*uR
                    Ug(3, i) = r*vR
                    Ug(4, i) = P/(gamma-1.0d0) + 0.5d0*r*(uR*uR + vR*vR)

                elseif (face%ftype(i) == 2) then
                    !============================================================
                    ! INFLOW
                    !============================================================
                    u_in = M * sqrt(gamma * P0 / r0)
                    Ug(1, i) = r0
                    Ug(2, i) = r0 * u_in
                    Ug(3, i) = 0.0d0
                    Ug(4, i) = P0 / (gamma - 1) + 0.5d0 * r0 * u_in*u_in

                elseif (face%ftype(i) == 3) then
                    !============================================================
                    ! OUTFLOW (supersonic)
                    !============================================================
                    Ug(:,i) = Ucl(:)
                    
                elseif (face%ftype(i) == 10) then
                    !============================================================
                    ! NO-SLIP WALL (viscous wall)
                    !============================================================
                    ! For NO-SLIP: Ghost velocities are NEGATIVE of interior
                    ! This ensures arithmetic average at face = 0
                    uR = -uvel
                    vR = -vvel
                    
                    ! Temperature: Adiabatic wall (no heat flux)
                    ! Ghost temperature = interior temperature
                    TR = T
                    
                    ! Pressure: Extrapolate (zero normal gradient)
                    PR = P
                    
                    ! Density from ideal gas law
                    rg = PR / (R_gas * TR)
                    
                    ! Conserved variables
                    Ug(1, i) = rg
                    Ug(2, i) = rg * uR
                    Ug(3, i) = rg * vR
                    Ug(4, i) = PR/(gamma-1.0d0) + 0.5d0*rg*(uR*uR + vR*vR)
                    
                end if
        end do
    end subroutine

    ! subroutine viscghosts(ugrid, face, fconn, U, gamma, Ug, M, r0, P0, T0, Tw)
    !     type(UGridType), intent(in) :: ugrid
    !     type(FaceType), intent(in)  :: face
    !     type(FaceConn), intent(in)  :: fconn
    !     real(8), intent(in)         :: U(4, ugrid%nc), gamma, M
    !     real(8), intent(out)        :: Ug(4, ugrid%nf)
    !     integer                     :: i, nif, nf, ng, CL, CR
    !     real(8)                     :: nx, ny, Ucl(4), r, uvel, vvel, E, P, c, un, uR, vR, u_in
    !     real(8)                     :: r0, P0, T0, Tw, T, TR, rg, PR, R_gas=287.0d0


    ! end subroutine

    subroutine implicit_BC(ugrid, face, fconn, cconn, E_mat)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(CellConn), intent(in)  :: cconn
        ! E_mat stores one 4x4 matrix per boundary face, indexed from nif+1 to nf
        real(8), intent(inout)      :: E_mat(4, 4, (ugrid%nif+1):ugrid%nf)
        integer                     :: i, nif, nf, nc, CL, CR, CLL, CRR
        integer                     :: fL, fR, fB, fT, fLL, fRR, fBB, fTT
        integer                     :: j
        real(8)                     :: nx, ny

        nf  = ugrid%nf
        nif = ugrid%nif
        nc  = ugrid%nc

        ! Loop through all boundary faces
        do i = nif+1, nf
            nx = face%nx(i)
            ny = face%ny(i)

            ! Now modify E_mat based on BC type
            if (face%ftype(i) == 1) then
                ! Slip Wall BCs: zero normal fluxes -- modify rows corresponding to face i
                E_mat(1,1,i) = 1.0d0
                E_mat(2,2,i) = 1.0d0 - 2.0d0 * nx * nx
                E_mat(2,3,i) = -2.0d0 * nx * ny
                E_mat(3,3,i) = 1.0d0 - 2.0d0 * ny * ny
                E_mat(3,2,i) = -2.0d0 * ny * nx
                E_mat(4,4,i) = 1.0d0
            elseif (face%ftype(i) == 2) then
                ! Inlet BCs: prescribe values -- zero the local matrix
                E_mat(:,:,i) = 0.0d0
            elseif (face%ftype(i) == 3) then
                ! Outlet BCs: zero gradient -- set local matrix to identity
                do j = 1, 4
                    E_mat(j,j,i) = 1.0d0
                end do
            end if
        end do

    end subroutine

    
    !----------------------------------------------------------------
    ! MSW1: compute face fluxes for all faces and return F(:,f) for f = 1..nf
    ! This is the routine you can call from the main program.
    ! Inputs:
    !   U(4,nc)   - conserved variables per cell (nc = ugrid%nc)
    !   gamma     - gas constant
    !   ugrid     - contains vol, xce etc (used for sizes)
    !   face      - face geometry (Sf, nx, ny, ftype)
    !   fconn     - face connectivity (CL, CR)
    ! Output:
    !   F(4,nf)   - face flux vector (already multiplied by face%Sf(f))
    subroutine MSW1(U, gamma, ugrid, face, fconn, F, M, Ug, Ap, Am)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(inout)      :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, M, Ug(4, ugrid%nf)
        real(8), intent(out)        :: F(4, ugrid%nf), Ap(4,4,ugrid%nf), Am(4,4,ugrid%nf)

        real(8) ::  Ubl(4, ugrid%nf), Ubr(4,ugrid%nf), r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8) ::  E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc), pgrad(ugrid%nf)
        real(8), allocatable :: wt(:)

        ! Important for matrix construction
        real(8) :: lam, lp, lm, lt, lh, eps, unL, unR, nx, ny, Ucl(4), Ucr(4)
        real(8) :: rL, uvelL, vvelL, velmagL, EL, PL, c_soundL, hoL
        real(8) :: rR, uvelR, vvelR, velmagR, ER, PR, c_soundR, hoR

        ! Ghost cell values 
        real(8) :: rg, uvelg, vvelg, velmagg, Eg, Pg, cg, hog
        ! Integers
        integer :: i, nc, nf, CL, CR
        
        eps = 0.3d0

        nc = ugrid%nc
        nf = ugrid%nf

        allocate(wt(ugrid%nf))

        F(:,:) = 0.0d0
        Ap(:,:,:) = 0.0d0
        Am(:,:,:) = 0.0d0

        ! Unwrap Primitives for blending
        do i = 1, nc
            r(i) = U(1,i)
            uvel(i) = U(2,i) / r(i)
            vvel(i) = U(3,i) / r(i)
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = U(4,i)
            P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma*P(i) / r(i))
            ho(i) = (E(i) + P(i)) / r(i)
        end do

        wt(:) = 0.0d0

        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            ! Need to conditionally loop through faces to see if right cell exists
            ! Pressure Gradient for Weighting
            if (face%ftype(i) .eq. 0) then
                pgrad(i) = (P(CR) - P(CL)) / min(P(CR), P(CL))
            elseif (face%ftype(i) .ne. 0) then
                Ucr(:) = Ug(:,i)
                ! print *, 'Density at face', i, 'is' , Ucr(1)

                rg = Ucr(1)
                uvelg = Ucr(2) / rg
                vvelg = Ucr(3) / rg
                velmagg = sqrt(uvelg**2 + vvelg**2)
                Eg = Ucr(4)
                Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
                cg = sqrt(gamma*Pg / rg)
                hog = (Eg + Pg) / rg
                pgrad(i) = (Pg - P(CL)) / min(Pg, P(CL))
            end if

            ! Get weight for every face
            wt(i) = 1.0d0 / (1.0d0 + pgrad(i)**2)
            !wt(i) = 1.0d0 - 0.5d0 * (1.0d0 / ((5.0d0 * pgrad(i))**2 + 1.0d0))            

            ! Blend Variables for Jacobians
            ! ----- blended left state for Jacobian A+ -----
            if (face%ftype(i) .eq. 0) then
                ! CR valid
                Ubl(:,i) = wt(i) * (U(:,CR) + U(:,CL)) / 2.0d0 + (1.0d0 - wt(i)) * U(:,CL)
            else
                ! use ghost for the right state in averaging
                Ubl(:,i) = wt(i) * (Ug(:,i) + U(:,CL)) / 2.0d0 + (1.0d0 - wt(i)) * U(:,CL)
            end if
            
            ! Unpack again with blended values
            rL = Ubl(1,i)
            uvelL = Ubl(2,i) / rL
            vvelL = Ubl(3,i) / rL
            velmagL = sqrt(uvelL**2 + vvelL**2)
            EL = Ubl(4,i)
            PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * velmagL**2)
            c_soundL = sqrt(gamma * PL / rL)
            hoL = (EL + PL) / rL

            unL = uvelL * nx + vvelL * ny

            ! ===============================
            !   Compute eigenvalues (+ branch)
            ! ===============================
            lam = 0.5d0 * (unL            + sqrt(unL**2        + eps**2))
            lp  = 0.5d0 * (unL + c_soundL + sqrt((unL+c_soundL)**2 + eps**2))
            lm  = 0.5d0 * (unL - c_soundL + sqrt((unL-c_soundL)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            call SWJacobians(lam, lh, lt, uvelL, vvelL, c_soundL, hoL, gamma, Ap(:,:,i), nx, ny)

            ! Conditionally get right state.
            if (face%ftype(i) .eq. 0) then
                Ucr(:) = U(:,CR)
            elseif (face%ftype(i) .ne. 0) then
                Ucr(:) = Ug(:,i)
            end if

            ! Need different blended variables for A_ * Ui+1 = F+
            Ubr(:,i) = wt(i) * (Ucr(:) + U(:,CL)) / 2 + (1 - wt(i)) * Ucr(:)
            
            ! Unpack again with blended values
            rR = Ubr(1,i)
            uvelR = Ubr(2,i) / rR
            vvelR = Ubr(3,i) / rR
            velmagR = sqrt(uvelR**2 + vvelR**2)
            ER = Ubr(4,i)
            PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * velmagR**2)
            c_soundR = sqrt(gamma * PR / rR)
            hoR = (ER + PR) / rR

            unR = uvelR * nx + vvelR * ny
            
            ! Now need to do right cells
            ! ===============================
            !   Compute eigenvalues (− branch)
            ! ===============================
            lam = 0.5d0 * (unR            - sqrt(unR**2         + eps**2))
            lp  = 0.5d0 * (unR + c_soundR - sqrt((unR+c_soundR)**2 + eps**2))
            lm  = 0.5d0 * (unR - c_soundR - sqrt((unR-c_soundR)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

            call SWJacobians(lam, lh, lt, uvelR, vvelR, c_soundR, hoR, gamma, Am(:,:,i), nx, ny)

            F(:,i) = (matmul(Ap(:,:,i), U(:,CL)) + matmul(Am(:,:,i), Ucr(:))) * Face%Sf(i)

            ! Strongly impose boundary conditions at slip walls
            if (face%ftype(i) == 1 .or. face%ftype(i) == 10) then
                F(1,i) = 0.0d0
                F(2,i) = PL*nx*Face%Sf(i)
                F(3,i) = PL*ny*Face%Sf(i)
                F(4,i) = 0.0d0
            end if
            ! !write(99, *) 'Face ', i, ': F=', F(:,i), 'ftype =', face%ftype(i), 'zone', face%zn(i)
            ! write(99, *) 'Face ', i, 'Magnitude of Unit Normal =', sqrt(nx**2 + ny**2), nx, ny
            ! !write(99, *) 'Face ', i, ': ftype =', face%ftype(i), 'zone', face%zn(i)
            
        end do
        !close(99)

        deallocate(wt)

    end subroutine

    ! Add to TwoD_SS module - Modified MSW1 subroutine
    subroutine MSW1_MUSCL(U, gamma, ugrid, face, fconn, fneigh, F, M, Ug, Ap, Am, &
                          limiter_type, muscl_order)
        use MUSCL_reconstruction
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        type(FaceNeighbors), intent(in) :: fneigh
        real(8), intent(inout)      :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, M, Ug(4, ugrid%nf)
        real(8), intent(out)        :: F(4, ugrid%nf), Ap(4,4,ugrid%nf), Am(4,4,ugrid%nf)
        integer, intent(in)         :: limiter_type, muscl_order
        
        ! Reconstructed states at faces
        real(8), allocatable :: UL(:,:), UR(:,:)
        
        ! Primitive variables for Jacobian computation
        real(8) :: rL, uvelL, vvelL, velmagL, EL, PL, c_soundL, hoL, unL
        real(8) :: rR, uvelR, vvelR, velmagR, ER, PR, c_soundR, hoR, unR
        real(8) :: eps, lam, lp, lm, lt, lh
        real(8) :: nx, ny
        
        integer :: i, nf, CL, CR
        
        nf = ugrid%nf
        eps = 1.0d-8
        
        allocate(UL(4, nf), UR(4, nf))
        
        F(:,:) = 0.0d0
        Ap(:,:,:) = 0.0d0
        Am(:,:,:) = 0.0d0
        
        !===============================================================
        ! Step 1: Perform MUSCL reconstruction to get UL and UR at faces
        !===============================================================
        call MUSCL_reconstruct(U, ugrid, face, fconn, fneigh, UL, UR, &
                               limiter_type, muscl_order)
        
        !===============================================================
        ! Step 2: Apply boundary conditions to UR for boundary faces
        !===============================================================
        do i = ugrid%nif+1, nf
            ! For boundary faces, UR is set by BC (already in Ug)
            UR(:,i) = Ug(:,i)
        end do
        
        !===============================================================
        ! Step 3: Compute fluxes using reconstructed states
        !===============================================================
        do i = 1, nf
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)
            
            !-----------------------------------------------------------
            ! Compute left state primitives for A+
            !-----------------------------------------------------------
            rL = UL(1,i)
            uvelL = UL(2,i) / rL
            vvelL = UL(3,i) / rL
            velmagL = sqrt(uvelL**2 + vvelL**2)
            EL = UL(4,i)
            PL = (gamma - 1.0d0) * (EL - 0.5d0 * rL * velmagL**2)
            c_soundL = sqrt(gamma * PL / rL)
            hoL = (EL + PL) / rL
            unL = uvelL * nx + vvelL * ny
            
            ! Compute A+ eigenvalues and matrix
            lam = 0.5d0 * (unL + sqrt(unL**2 + eps**2))
            lp  = 0.5d0 * (unL + c_soundL + sqrt((unL+c_soundL)**2 + eps**2))
            lm  = 0.5d0 * (unL - c_soundL + sqrt((unL-c_soundL)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            call SWJacobians(lam, lh, lt, uvelL, vvelL, c_soundL, hoL, gamma, Ap(:,:,i), nx, ny)
            
            !-----------------------------------------------------------
            ! Compute right state primitives for A-
            !-----------------------------------------------------------
            rR = UR(1,i)
            uvelR = UR(2,i) / rR
            vvelR = UR(3,i) / rR
            velmagR = sqrt(uvelR**2 + vvelR**2)
            ER = UR(4,i)
            PR = (gamma - 1.0d0) * (ER - 0.5d0 * rR * velmagR**2)
            c_soundR = sqrt(gamma * PR / rR)
            hoR = (ER + PR) / rR
            unR = uvelR * nx + vvelR * ny
            
            ! Compute A- eigenvalues and matrix
            lam = 0.5d0 * (unR - sqrt(unR**2 + eps**2))
            lp  = 0.5d0 * (unR + c_soundR - sqrt((unR+c_soundR)**2 + eps**2))
            lm  = 0.5d0 * (unR - c_soundR - sqrt((unR-c_soundR)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            call SWJacobians(lam, lh, lt, uvelR, vvelR, c_soundR, hoR, gamma, Am(:,:,i), nx, ny)
            
            !-----------------------------------------------------------
            ! Compute flux using reconstructed states
            !-----------------------------------------------------------
            F(:,i) = (matmul(Ap(:,:,i), UL(:,i)) + matmul(Am(:,:,i), UR(:,i))) * face%Sf(i)
            
            !-----------------------------------------------------------
            ! Override for wall boundaries
            !-----------------------------------------------------------
            if (face%ftype(i) == 1) then
                F(1,i) = 0.0d0
                F(2,i) = PL*nx*face%Sf(i)
                F(3,i) = PL*ny*face%Sf(i)
                F(4,i) = 0.0d0
            end if
        end do
        
        deallocate(UL, UR)
        
    end subroutine MSW1_MUSCL

    subroutine SWJacobians(lam, lh, lt, uvel, vvel, c, ho, gamma, A, nx, ny)
        implicit none
        real(8), intent(in)  :: lam, lh, lt, uvel, vvel, c, ho, gamma
        real(8), intent(in)  :: nx, ny          ! FACE NORMALS, NOT NUMBERS OF CELLS
        real(8), intent(out) :: A(4,4)
        real(8) :: un
        real(8) :: term1l(4,1), term1r(1,4)
        real(8) :: term2l(4,1), term2r(1,4), id(4,4)
        integer :: i

        ! MAKE SURE NX AND NY CALLED HERE REFER TO FACE NORMALS

        un = uvel*nx + vvel*ny   ! normal velocity
        !print *, c
        
        ! Construct Matrices
        term1l(1,1) = (lh) / (c**2)
        term1l(2,1) = (uvel * lh + c * nx * lt) / (c**2)       ! Extend this to get to 3-D
        term1l(3,1) = (vvel * lh + c * ny * lt) / (c**2)       ! Extend this to get to 3-D
        term1l(4,1) = (ho * lh   + un * c * lt) / (c**2)

        ! First term, second matrix for multiplication.
        ! NOT CONFIDENT HERE
        term1r(1,1) = (gamma - 1.0d0) * (0.5d0 * (uvel**2+vvel**2))
        term1r(1,2) = -uvel * (gamma - 1.0d0)
        term1r(1,3) = -vvel * (gamma - 1.0d0)
        term1r(1,4) = (gamma - 1.0d0)

        ! Second term, first matrix
        term2l(1,1) = lt / c
        term2l(2,1) = uvel * lt / c + nx * lh
        term2l(3,1) = vvel * lt / c + ny * lh
        term2l(4,1) = ho * lt / c   + un * lh

        ! Second term, second matrix
        term2r(1,1) = -un
        term2r(1,2) = nx
        term2r(1,3) = ny
        term2r(1,4) = 0.0d0

        id = 0.0d0
        do i = 1,4
            id(i,i) = 1.0d0
        end do

        A(:,:) = matmul(term1l, term1r) + matmul(term2l, term2r) + lam * id(:,:)
        
    end subroutine

    subroutine cons2prim(U, gamma, ugrid, face, r, uvel, vvel, velmag, E, P, c, ho)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        real(8), intent(in)  :: U(4,ugrid%nc), gamma
        real(8), intent(out) :: r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8), intent(out) :: E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc)
        integer :: i, nc

        nc = ugrid%nc

        do i = 1, nc
            r(i) = U(1,i)
            uvel(i) = U(2,i) / r(i)
            vvel(i) = U(3,i) / r(i)
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
            E(i) = U(4,i)
            P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            c(i) = sqrt(gamma * P(i) / r(i))
            ho(i) = (E(i) + P(i)) / r(i)
        end do

    end subroutine

    subroutine Limiter(ugrid, U, Ug, phi, limflag)
        implicit none
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in) :: U(4, ugrid%nc), Ug(4, ugrid%ng)
        real(8), intent(out) :: phi(ugrid%nf)
        real(8) :: rlim, r(ugrid%nc), uvel(ugrid%nc)
        integer, intent(in) :: limflag
        integer :: i, nc, nf

        nc = ugrid%nc
        nf = ugrid%nf

        do i = 1, nc
            r(i) = U(1,i)
            uvel(i) = U(2,i) / r(i)
        end do

        ! NEED TO ADD SOME MAPPING FOR GHOST STATES AND THINGS?
        phi(:) = 0.0d0
        do i = 2, ugrid%nf
            rlim = (uvel(i) - uvel(i-1)) / (uvel(i+1) - uvel(i))
            if (limflag == 1) then
                ! minmod
                phi(i) = max(0.0d0, min(1.0d0,rlim))
            elseif (limflag == 2) then
                ! van Leer
                phi(i) = (rlim + abs(rlim)) / (1 + abs(rlim))
            elseif (limflag == 3) then
                ! SuperBee
                phi(i) = max(0.0d0, min(2*rlim, 1.0d0), min(rlim, 2.0d0))
            end if
        end do

    end subroutine

end module TwoD_SS
