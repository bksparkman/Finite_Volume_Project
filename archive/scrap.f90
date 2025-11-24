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
    subroutine MSWnew(U, gamma, ugrid, face, fconn, F, M)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(inout)      :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, M
        real(8), intent(out)        :: F(4, ugrid%nf)

        real(8) ::  Ubl(4, ugrid%nf), Ubr(4,ugrid%nf), r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8) ::  E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc)
        real(8), allocatable :: Ap(:,:), Am(:,:)

        ! Important for matrix construction
        real(8) :: lam, lp, lm, lt, lh, eps, unL, unR, unf, nx, ny
        ! Ghost cell values 
        real(8) :: rf, uvelf, vvelf, velmagf, Ef, Pf, cf, hof, Ug(4), Uf(4)
        ! Integers
        integer :: i, nc, nf, CL, CR
        
        eps = 1.0d-8

        nc = ugrid%nc
        nf = ugrid%nf

        allocate(Ap(4,4), Am(4,4))

        F(:,:) = 0.0d0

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

        ! Let's first just do original Steger-Warming in 2D to avoid having to blend
        do i = 1, nf
            ! faceconn%CL(i) represents the cell on the left.
            ! faceconn%CR(i) represents the cell on the right.
            ! if face%ftype(numface) .ne. 0, need to manually set flux or cell on the right
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            if (face%ftype(i) .eq. 0) then
                Uf(:)  = (U(:,CL) + U(:,CR)) / 2
            elseif (face%ftype(i) .ne. 0) then
                Ug(:) = 0.0d0
                call applyBC(face%ftype(i), U(:, CL), nx, ny, gamma, Ug, M)
                Uf(:)  = (U(:,CL) + Ug(:)) / 2
            end if

                rf = Uf(1)
                uvelf = Uf(2) / rf
                vvelf = Uf(3) / rf
                velmagf = sqrt(uvelf**2 + vvelf**2)
                Ef = Uf(4)
                Pf = (gamma - 1.0d0) * (Ef - 0.5d0 * rf * velmagf**2)
                cf = sqrt(gamma*Pf / rf)
                hof = (Ef + Pf) / rf

                unf = uvelf * nx + vvelf * ny

                ! ===============================
                !   Compute eigenvalues (+ branch)
                ! ===============================
                lam = 0.5d0 * (unf         + sqrt( unf**2     + eps**2))
                lp  = 0.5d0 * (unf + cf    + sqrt((unf+cf)**2 + eps**2))
                lm  = 0.5d0 * (unf - cf    + sqrt((unf-cf)**2 + eps**2))
                lt  = 0.5d0 * (lp - lm)
                lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
                
                call SWJacobians(lam, lh, lt, uvelf, vvelf, cf, hof, gamma, Ap(:,:), nx, ny)

                ! Now need to do right cells
                ! ===============================
                !   Compute eigenvalues (− branch)
                ! ===============================
                lam = 0.5d0 * (unf         - sqrt( unf**2     + eps**2))
                lp  = 0.5d0 * (unf + cf    - sqrt((unf+cf)**2 + eps**2))
                lm  = 0.5d0 * (unf - cf    - sqrt((unf-cf)**2 + eps**2))
                lt  = 0.5d0 * (lp - lm)
                lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

                call SWJacobians(lam, lh, lt, uvelf, vvelf, cf, hof, gamma, Am(:,:), nx, ny)

                if (face%ftype(i) .eq. 0) then
                    F(:,i) = matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), U(:,CR))
                elseif (face%ftype(i) .ne. 0) then
                    F(:,i) = matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), Ug(:))
                end if

            ! elseif (face%ftype(i) .ne. 0) then
            !     call applyBC(face%ftype(i), U(:, CL), nx, ny, gamma, Ug, M)

            !     unL = uvel(CL) * nx + vvel(CL) * ny
            !     unR = Ug(2) * nx + Ug(3) * ny
                
            !     ! ===============================
            !     !   Compute eigenvalues (+ branch)
            !     ! ===============================
            !     lam = 0.5d0 * (unL         + sqrt(unL**2         + eps**2))
            !     lp  = 0.5d0 * (unL + c(CL) + sqrt((unL+c(CL))**2 + eps**2))
            !     lm  = 0.5d0 * (unL - c(CL) + sqrt((unL-c(CL))**2 + eps**2))
            !     lt  = 0.5d0 * (lp - lm)
            !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
                
            !     call SWJacobians(lam, lh, lt, uvel(CL), vvel(CL), c(CL), ho(CL), gamma, Ap(:,:), nx, ny)

            !     ! Now want to explicitly unwrap primitives for the ghost cell
            !     rg = Ug(1)
            !     uvelg = Ug(2) / rg
            !     vvelg = Ug(3) / rg 
            !     velmagg = sqrt(uvelg**2 + vvelg**2)
                
            !     Eg = Ug(4)
            !     Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
            !     cg = sqrt(gamma*Pg / rg)
            !     hog = (Eg + Pg) / rg

            !     ! Now need to do ghost cells
            !     ! ===============================
            !     !   Compute eigenvalues (− branch)
            !     ! ===============================
            !     lam = 0.5d0 * (unR            - sqrt(unR**2      + eps**2))
            !     lp  = 0.5d0 * (unR + cg       - sqrt((unR+cg)**2 + eps**2))
            !     lm  = 0.5d0 * (unR - cg       - sqrt((unR-cg)**2 + eps**2))
            !     lt  = 0.5d0 * (lp - lm)
            !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

            !     call SWJacobians(lam, lh, lt, uvelg, vvelg, cg, hog, gamma, Am(:,:), nx, ny)

            !     F(:,i) = matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), Ug(:))
            !end if

        end do

        ! do i = 1, nf
        !     ! Pressure Gradient for Weighting
        !     pg(i) = (P(i+1) - P(i)) / min(P(i+1), P(i))
        !     wt(i) = 1.0d0 / (1.0d0 + pg(i)**2)
            
        !     print *, 'wt(i) = ', wt(i), 'for i = ', i

        !     ! Blend Variables for Jacobians
        !     Ubl(:,i) = wt(i) * (U(:,i+1) + U(:,i)) / 2 + (1 - wt(i)) * U(:,i)
            
        !     ! Unpack again with blended values
        !     r(i) = Ubl(1,i)
        !     uvel(i) = Ubl(2,i) / r(i)
        !     vvel(i) = Ubl(3,i) / r(i)
        !     E(i) = Ubl(4,i)
        !     P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * uvel(i)**2)
        !     c(i) = sqrt(gamma * P(i) / r(i))
        !     ho(i) = (E(i) + P(i)) / r(i)

        !     ! ===============================
        !     !   Compute eigenvalues (+ branch)
        !     ! ===============================
        !     lam = 0.5d0 * (uvel(i)        + sqrt(uvel(i)**2        + eps**2))
        !     lp  = 0.5d0 * (uvel(i) + c(i) + sqrt((uvel(i)+c(i))**2 + eps**2))
        !     lm  = 0.5d0 * (uvel(i) - c(i) + sqrt((uvel(i)-c(i))**2 + eps**2))
        !     lt  = 0.5d0 * (lp - lm)
        !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
        !     call SWJacobians(lam, lh, lt, uvel(i), c(i), ho(i), gamma, Ap(:,:,i))

        !     ! Need different blended variables for A_ * Ui+1 = F+
        !     Ubr(:,i) = wt(i) * (U(:,i+1) + U(:,i)) / 2 + (1 - wt(i)) * U(:,i+1)
            
        !     ! Unpack again with blended values
        !     r(i) = Ubr(1,i)
        !     uvel(i) = Ubr(2,i) / r(i)
        !     E(i) = Ubr(3,i)
        !     P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * uvel(i)**2)
        !     c(i) = sqrt(gamma * P(i) / r(i))
        !     ho(i) = (E(i) + P(i)) / r(i)

        !     ! ===============================
        !     !   Compute eigenvalues (− branch)
        !     ! ===============================
        !     lam = 0.5d0 * (uvel(i)        - sqrt(uvel(i)**2        + eps**2))
        !     lp  = 0.5d0 * (uvel(i) + c(i) - sqrt((uvel(i)+c(i))**2 + eps**2))
        !     lm  = 0.5d0 * (uvel(i) - c(i) - sqrt((uvel(i)-c(i))**2 + eps**2))
        !     lt  = 0.5d0 * (lp - lm)
        !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

        !     call SWJacobians(lam, lh, lt, uvel(i), c(i), ho(i), gamma, Am(:,:,i+1))

        !     F(:,i) = (matmul(Ap(:,:,i), U(:,i)) + matmul(Am(:,:,i+1), U(:,i+1)))
        ! end do

        deallocate(Ap, Am)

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
    subroutine MSW1(U, gamma, ugrid, face, fconn, F, M)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(inout)      :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, M
        real(8), intent(out)        :: F(4, ugrid%nf)

        real(8) ::  Ubl(4, ugrid%nf), Ubr(4,ugrid%nf), r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8) ::  E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc)
        real(8), allocatable :: Ap(:,:), Am(:,:)

        ! Important for matrix construction
        real(8) :: lam, lp, lm, lt, lh, eps, unL, unR, nx, ny
        ! Ghost cell values 
        real(8) :: rg, uvelg, vvelg, velmagg, Eg, Pg, cg, hog, Ug(4)
        ! Integers
        integer :: i, nc, nf, CL, CR
        
        eps = 1.0d-8

        nc = ugrid%nc
        nf = ugrid%nf

        allocate(Ap(4,4), Am(4,4))

        F(:,:) = 0.0d0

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

        ! Let's first just do original Steger-Warming in 2D to avoid having to blend
        do i = 1, nf
            ! faceconn%CL(i) represents the cell on the left.
            ! faceconn%CR(i) represents the cell on the right.
            ! if face%ftype(numface) .ne. 0, need to manually set flux or cell on the right
            nx = face%nx(i)
            ny = face%ny(i)
            CL = fconn%CL(i)
            CR = fconn%CR(i)

            if (face%ftype(i) .eq. 0) then
                unL = uvel(CL) * nx + vvel(CL) * ny
                unR = uvel(CR) * nx + vvel(CR) * ny

                ! ===============================
                !   Compute eigenvalues (+ branch)
                ! ===============================
                lam = 0.5d0 * (unL         + sqrt(unL**2         + eps**2))
                lp  = 0.5d0 * (unL + c(CL) + sqrt((unL+c(CL))**2 + eps**2))
                lm  = 0.5d0 * (unL - c(CL) + sqrt((unL-c(CL))**2 + eps**2))
                lt  = 0.5d0 * (lp - lm)
                lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
                
                call SWJacobians(lam, lh, lt, uvel(CL), vvel(CL), c(CL), ho(CL), gamma, Ap(:,:), nx, ny)

                ! Now need to do right cells
                ! ===============================
                !   Compute eigenvalues (− branch)
                ! ===============================
                lam = 0.5d0 * (unR         - sqrt(unR**2         + eps**2))
                lp  = 0.5d0 * (unR + c(CR) - sqrt((unR+c(CR))**2 + eps**2))
                lm  = 0.5d0 * (unR - c(CR) - sqrt((unR-c(CR))**2 + eps**2))
                lt  = 0.5d0 * (lp - lm)
                lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

                call SWJacobians(lam, lh, lt, uvel(CR), vvel(CR), c(CR), ho(CR), gamma, Am(:,:), nx, ny)

                F(:,i) = matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), U(:,CR))
            elseif (face%ftype(i) .ne. 0) then
                call applyBC(face%ftype(i), U(:, CL), nx, ny, gamma, Ug, M)

                unL = uvel(CL) * nx + vvel(CL) * ny
                unR = Ug(2) * nx + Ug(3) * ny
                
                ! ===============================
                !   Compute eigenvalues (+ branch)
                ! ===============================
                lam = 0.5d0 * (unL         + sqrt(unL**2         + eps**2))
                lp  = 0.5d0 * (unL + c(CL) + sqrt((unL+c(CL))**2 + eps**2))
                lm  = 0.5d0 * (unL - c(CL) + sqrt((unL-c(CL))**2 + eps**2))
                lt  = 0.5d0 * (lp - lm)
                lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
                
                call SWJacobians(lam, lh, lt, uvel(CL), vvel(CL), c(CL), ho(CL), gamma, Ap(:,:), nx, ny)

                ! Now want to explicitly unwrap primitives for the ghost cell
                rg = Ug(1)
                uvelg = Ug(2) / rg
                vvelg = Ug(3) / rg 
                velmagg = sqrt(uvelg**2 + vvelg**2)
                
                Eg = Ug(4)
                Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
                cg = sqrt(gamma*Pg / rg)
                hog = (Eg + Pg) / rg

                ! Now need to do ghost cells
                ! ===============================
                !   Compute eigenvalues (− branch)
                ! ===============================
                lam = 0.5d0 * (unR            - sqrt(unR**2      + eps**2))
                lp  = 0.5d0 * (unR + cg       - sqrt((unR+cg)**2 + eps**2))
                lm  = 0.5d0 * (unR - cg       - sqrt((unR-cg)**2 + eps**2))
                lt  = 0.5d0 * (lp - lm)
                lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

                call SWJacobians(lam, lh, lt, uvelg, vvelg, cg, hog, gamma, Am(:,:), nx, ny)

                 F(:,i) = matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), Ug(:))
            end if

        end do

        ! do i = 1, nf
        !     ! Pressure Gradient for Weighting
        !     pg(i) = (P(i+1) - P(i)) / min(P(i+1), P(i))
        !     wt(i) = 1.0d0 / (1.0d0 + pg(i)**2)
            
        !     print *, 'wt(i) = ', wt(i), 'for i = ', i

        !     ! Blend Variables for Jacobians
        !     Ubl(:,i) = wt(i) * (U(:,i+1) + U(:,i)) / 2 + (1 - wt(i)) * U(:,i)
            
        !     ! Unpack again with blended values
        !     r(i) = Ubl(1,i)
        !     uvel(i) = Ubl(2,i) / r(i)
        !     vvel(i) = Ubl(3,i) / r(i)
        !     E(i) = Ubl(4,i)
        !     P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * uvel(i)**2)
        !     c(i) = sqrt(gamma * P(i) / r(i))
        !     ho(i) = (E(i) + P(i)) / r(i)

        !     ! ===============================
        !     !   Compute eigenvalues (+ branch)
        !     ! ===============================
        !     lam = 0.5d0 * (uvel(i)        + sqrt(uvel(i)**2        + eps**2))
        !     lp  = 0.5d0 * (uvel(i) + c(i) + sqrt((uvel(i)+c(i))**2 + eps**2))
        !     lm  = 0.5d0 * (uvel(i) - c(i) + sqrt((uvel(i)-c(i))**2 + eps**2))
        !     lt  = 0.5d0 * (lp - lm)
        !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
        !     call SWJacobians(lam, lh, lt, uvel(i), c(i), ho(i), gamma, Ap(:,:,i))

        !     ! Need different blended variables for A_ * Ui+1 = F+
        !     Ubr(:,i) = wt(i) * (U(:,i+1) + U(:,i)) / 2 + (1 - wt(i)) * U(:,i+1)
            
        !     ! Unpack again with blended values
        !     r(i) = Ubr(1,i)
        !     uvel(i) = Ubr(2,i) / r(i)
        !     E(i) = Ubr(3,i)
        !     P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * uvel(i)**2)
        !     c(i) = sqrt(gamma * P(i) / r(i))
        !     ho(i) = (E(i) + P(i)) / r(i)

        !     ! ===============================
        !     !   Compute eigenvalues (− branch)
        !     ! ===============================
        !     lam = 0.5d0 * (uvel(i)        - sqrt(uvel(i)**2        + eps**2))
        !     lp  = 0.5d0 * (uvel(i) + c(i) - sqrt((uvel(i)+c(i))**2 + eps**2))
        !     lm  = 0.5d0 * (uvel(i) - c(i) - sqrt((uvel(i)-c(i))**2 + eps**2))
        !     lt  = 0.5d0 * (lp - lm)
        !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

        !     call SWJacobians(lam, lh, lt, uvel(i), c(i), ho(i), gamma, Am(:,:,i+1))

        !     F(:,i) = (matmul(Ap(:,:,i), U(:,i)) + matmul(Am(:,:,i+1), U(:,i+1)))
        ! end do

        deallocate(Ap, Am)

    end subroutine

    subroutine MSW1(U, gamma, ugrid, face, fconn, F, M, Ug)
        implicit none
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(inout)      :: U(4, ugrid%nc)
        real(8), intent(in)         :: gamma, M, Ug(4, ugrid%nf)
        real(8), intent(out)        :: F(4, ugrid%nf)

        real(8) ::  Ubl(4, ugrid%nf), Ubr(4,ugrid%nf), r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8) ::  E(ugrid%nc), P(ugrid%nc), c(ugrid%nc), ho(ugrid%nc), pgrad(ugrid%nf)
        real(8), allocatable :: Ap(:,:), Am(:,:), wt(:)

        ! Important for matrix construction
        real(8) :: lam, lp, lm, lt, lh, eps, unL, unR, nx, ny, Ucl(4), Ucr(4)
        real(8) :: rL, uvelL, vvelL, velmagL, EL, PL, c_soundL, hoL
        real(8) :: rR, uvelR, vvelR, velmagR, ER, PR, c_soundR, hoR

        ! Ghost cell values 
        real(8) :: rg, uvelg, vvelg, velmagg, Eg, Pg, cg, hog
        ! Integers
        integer :: i, nc, nf, CL, CR
        
        eps = 1.0d-8

        nc = ugrid%nc
        nf = ugrid%nf

        allocate(Ap(4,4), Am(4,4), wt(ugrid%nf))

        F(:,:) = 0.0d0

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

        ! ! Let's first just do original Steger-Warming in 2D to avoid having to blend
        ! do i = 1, nf
        !     ! faceconn%CL(i) represents the cell on the left.
        !     ! faceconn%CR(i) represents the cell on the right.
        !     ! if face%ftype(numface) .ne. 0, need to manually set flux or cell on the right
        !     nx = face%nx(i)
        !     ny = face%ny(i)
        !     CL = fconn%CL(i)
        !     CR = fconn%CR(i)

        !     Ucl(:) = U(:,CL)
        !     unL = uvel(CL) * nx + vvel(CL) * ny

        !     ! ===============================
        !     !   Compute eigenvalues (+ branch)
        !     ! ===============================
        !     lam = 0.5d0 * (unL         + sqrt(unL**2         + eps**2))
        !     lp  = 0.5d0 * (unL + c(CL) + sqrt((unL+c(CL))**2 + eps**2))
        !     lm  = 0.5d0 * (unL - c(CL) + sqrt((unL-c(CL))**2 + eps**2))
        !     lt  = 0.5d0 * (lp - lm)
        !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
        !     call SWJacobians(lam, lh, lt, uvel(CL), vvel(CL), c(CL), ho(CL), gamma, Ap(:,:), nx, ny)

        !     if (face%ftype(i) .eq. 0) then
        !         Ucr(:) = U(:,CR)
        !         unR = uvel(CR) * nx + vvel(CR) * ny
                
        !         ! Now need to do right cells
        !         ! ===============================
        !         !   Compute eigenvalues (− branch)
        !         ! ===============================
        !         lam = 0.5d0 * (unR         - sqrt(unR**2         + eps**2))
        !         lp  = 0.5d0 * (unR + c(CR) - sqrt((unR+c(CR))**2 + eps**2))
        !         lm  = 0.5d0 * (unR - c(CR) - sqrt((unR-c(CR))**2 + eps**2))
        !         lt  = 0.5d0 * (lp - lm)
        !         lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

        !         call SWJacobians(lam, lh, lt, uvel(CR), vvel(CR), c(CR), ho(CR), gamma, Am(:,:), nx, ny)
        !     elseif (face%ftype(i) .ne. 0) then
        !         Ucr(:) = Ug(:,i)
        !         unR = Ucr(2) / Ucr(1) * nx + Ucr(3) / Ucr(1) * ny
                
        !         rg = Ucr(1)
        !         uvelg = Ucr(2) / rg
        !         vvelg = Ucr(3) / rg
        !         velmagg = sqrt(uvelg**2 + vvelg**2)
        !         Eg = Ucr(4)
        !         Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
        !         cg = sqrt(gamma*Pg / rg)
        !         hog = (Eg + Pg) / rg
                
        !         ! Now need to do right cells
        !         ! ===============================
        !         !   Compute eigenvalues (− branch)
        !         ! ===============================
        !         lam = 0.5d0 * (unR         - sqrt(unR**2         + eps**2))
        !         lp  = 0.5d0 * (unR + cg - sqrt((unR+cg)**2 + eps**2))
        !         lm  = 0.5d0 * (unR - cg - sqrt((unR-cg)**2 + eps**2))
        !         lt  = 0.5d0 * (lp - lm)
        !         lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

        !         call SWJacobians(lam, lh, lt, uvelg, vvelg, cg, hog, gamma, Am(:,:), nx, ny)
        !     end if

        !     F(:,i) = matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), Ucr(:))
            
        ! end do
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

            ! if (Pg /= Pg) then
            ! print *, 'NaN Pg at face', i, 'Ug = ', Ug(:,i)
            ! end if
            ! if (P(CL) /= P(CL)) then
            ! print *, 'NaN internal P at CL', CL, 'face', i
            ! end if


            ! Get weight for every face
            wt(i) = 1.0d0 / (1.0d0 + pgrad(i)**2)
            
            !print *, 'wt(i) = ', wt(i), 'for i = ', i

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
            lam = 0.5d0 * (unL        + sqrt(unL**2        + eps**2))
            lp  = 0.5d0 * (unL + c_soundL + sqrt((unL+c_soundL)**2 + eps**2))
            lm  = 0.5d0 * (unL - c_soundL + sqrt((unL-c_soundL)**2 + eps**2))
            lt  = 0.5d0 * (lp - lm)
            lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)
            
            call SWJacobians(lam, lh, lt, uvelL, vvelL, c_soundL, hoL, gamma, Ap(:,:), nx, ny)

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

            call SWJacobians(lam, lh, lt, uvelR, vvelR, c_soundR, hoR, gamma, Am(:,:), nx, ny)

            ! elseif (face%ftype(i) .ne. 0) then
            !     Ucr(:) = Ug(:,i)

            !     ! Need different blended variables for A_ * Ui+1 = F+
            !     Ubr(:,i) = wt(i) * (Ucr(:) + U(:,CL)) / 2 + (1 - wt(i)) * Ucr(:)

            !     unR = Ucr(2) / Ucr(1) * nx + Ucr(3) / Ucr(1) * ny
                
            !     rg = Ucr(1)
            !     uvelg = Ucr(2) / rg
            !     vvelg = Ucr(3) / rg
            !     velmagg = sqrt(uvelg**2 + vvelg**2)
            !     Eg = Ucr(4)
            !     Pg = (gamma - 1.0d0) * (Eg - 0.5d0 * rg * velmagg**2)
            !     cg = sqrt(gamma*Pg / rg)
            !     hog = (Eg + Pg) / rg
                
            !     ! Now need to do right cells
            !     ! ===============================
            !     !   Compute eigenvalues (− branch)
            !     ! ===============================
            !     lam = 0.5d0 * (unR         - sqrt(unR**2         + eps**2))
            !     lp  = 0.5d0 * (unR + cg - sqrt((unR+cg)**2 + eps**2))
            !     lm  = 0.5d0 * (unR - cg - sqrt((unR-cg)**2 + eps**2))
            !     lt  = 0.5d0 * (lp - lm)
            !     lh  = 0.5d0 * (lp + lm - 2.0d0 * lam)

            !     call SWJacobians(lam, lh, lt, uvelg, vvelg, cg, hog, gamma, Am(:,:), nx, ny)
            ! end if

            F(:,i) = (matmul(Ap(:,:), U(:,CL)) + matmul(Am(:,:), Ucr(:)))
        end do

        deallocate(Ap, Am, wt)

    end subroutine

        ! Take a state (from a left cell of a face) and return quantities at the ghost cell to give the desired flux
    subroutine applyBC(ftype, UCl, nx, ny, gamma, Ug, M)
        implicit none
        integer, intent(in) :: ftype
        real(8), intent(in) :: Ucl(4)
        real(8), intent(in) :: nx, ny, gamma, M
        real(8), intent(out) :: Ug(4)
        real(8) :: r_inf, u_inf, v_inf, P_inf
        real(8) :: r, u, v, E, P, un,c
        real(8) :: uR, vR

        ! --- Unpack CL state ---
        r = Ucl(1)
        u = Ucl(2)/r
        v = Ucl(3)/r
        E = Ucl(4)
        P = (gamma-1d0)*(E - 0.5d0*r*(u*u + v*v))
        c = sqrt(gamma*P / r)

        un = u*nx + v*ny   ! normal velocity
        if (ftype == 1) then
            !print *, un
        end if
        
        ! Conditional for walls
        if (ftype == 1) then
            ! Inflow
            ! r = 1.0d0 
            ! u = 0.0d0
            ! v = 0.0d0
            ! P = 1.0d0

            ! Ug(1) = r
            ! Ug(2) = r*u
            ! Ug(3) = r*v
            ! Ug(4) = P/(gamma-1d0) + 0.5d0*r*(u*u + v*v)
            ! Wall
            ! Slip, no-penetration
            uR = u - 2d0*un*nx
            vR = v - 2d0*un*ny
            
            Ug(1) = r
            Ug(2) = r*uR
            Ug(3) = r*vR
            Ug(4) = E
        elseif (ftype == 2) then
            ! Outflow
            ! Copy interior cell for supersonic outflow
            ! Ug(:) = Ucl(:)
            ! Wall
            ! Slip, no-penetration
            uR = u - 2d0*un*nx
            vR = v - 2d0*un*ny
            
            Ug(1) = r
            Ug(2) = r*uR
            Ug(3) = r*vR
            Ug(4) = E
        elseif (ftype == 3) then
            ! Wall
            ! Slip, no-penetration
            uR = u - 2d0*un*nx
            vR = v - 2d0*un*ny

            Ug(1) = r
            Ug(2) = r*uR
            Ug(3) = r*vR
            Ug(4) = E
        elseif (ftype == 4) then
            ! Wall
            ! Slip, no-penetration
            uR = u - 2d0*un*nx
            vR = v - 2d0*un*ny

            Ug(1) = r
            Ug(2) = r*uR
            Ug(3) = r*vR
            Ug(4) = E
            
        end if

    end subroutine
