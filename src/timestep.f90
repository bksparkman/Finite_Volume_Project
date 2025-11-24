module timestep
    use makegrid
    use TwoD_SS
    implicit none

    contains

    subroutine compute_timestep(dx, CFL, gamma, U, dt, ugrid)
        type(UGridType), intent(in) :: ugrid
        real(8), intent(in)         :: dx, CFL, gamma, U(4,ugrid%nc)
        real(8), intent(out)        :: dt
        real(8)                     :: my_denom
        real(8)                     :: r(ugrid%nc), uvel(ugrid%nc), vvel(ugrid%nc), velmag(ugrid%nc)
        real(8)                     :: denom(ugrid%nc), E(ugrid%nc), P(ugrid%nc), c(ugrid%nc)
        integer                     :: i

        my_denom = 0.0d0
        do i = 1, ugrid%nc
            r(i) = U(1,i)
            if (r(i) <= 0.0d0) then
                print *, 'ERROR: nonpositive density in cell', i, 'rho=', r(i)
                stop
            end if
            uvel(i) = U(2,i) / r(i)
            vvel(i) = U(3,i) / r(i)
            velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)

            E(i) = U(4,i)                ! <-- CORRECT index
            P(i) = (gamma - 1.0d0) * (E(i) - 0.5d0 * r(i) * velmag(i)**2)
            if (P(i) <= 0.0d0) then
                print *, 'ERROR: nonpositive pressure in cell', i, 'P=', P(i)
                stop
            end if
            c(i) = sqrt(gamma * P(i) / r(i))
            denom(i) = abs(velmag(i)) + c(i)
            my_denom = max(my_denom, denom(i))
        end do

        if (my_denom <= 0.0d0) then
            print *, 'ERROR: my_denom <= 0, aborting'
            stop
        end if

        dt = CFL * dx / my_denom
    end subroutine

    ! Returns Flux*Area
    subroutine update_solution(U, F, ugrid, face, fconn, deltaU)
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in)  :: face
        type(FaceConn), intent(in)  :: fconn
        real(8), intent(in)         :: U(4, ugrid%nc), F(4, ugrid%nf)
        real(8), intent(out)        :: deltaU(4, ugrid%nc)
        integer                     :: i, nc, nf, CL, CR            ! For Looping over faces

        nc = ugrid%nc
        nf = ugrid%nf
        
        deltaU(:,:) = 0.0d0

        do i = 1,nf
            CL = fconn%CL(i)
            !print *, 'For face i',i, 'CL is ', CL
            CR = fconn%CR(i)

            ! All faces have a left cell. Not all faces have a right cell.
            ! ADD TO LEFT AND SUBTRACT FROM RIGHT
            if (face%zn(i) == 0 .or. face%zn(i) == 2 .or. face%zn(i) == 4) then
                deltaU(:,CL) = deltaU(:,CL) - F(:,i) * face%Sf(i)
            else
                deltaU(:,CL) = deltaU(:,CL) + F(:,i) * face%Sf(i)
            end if
            if (CR .gt. 0) then
                deltaU(:,CR) = deltaU(:,CR) + F(:,i) * face%Sf(i)
            end if
        end do

            ! do i = 1, min(10, nc)
            !     print '(A,I4,A,4(1X,E12.4))','deltaU cell=', i, ' =', deltaU(1,i), deltaU(2,i), deltaU(3,i), deltaU(4,i)
            ! end do
    end subroutine

end module