program SW_unittest
    use TwoD_SS
    implicit none

    ! Local variables
    integer, parameter :: N = 2
    real(8), parameter :: gamma = 1.4d0
    real(8) :: r(N), uvel(N), vvel(N), velmag(N), P(N), E(N)
    real(8) :: U(4, N), F(4, N-1)
    real*8, dimension(:,:), allocatable :: Fplus,Fminus
    integer :: i

    r(1) = 0.15d0
    uvel(1) = 1.0d0
    vvel(1) = 0.00d0
    P(1) = 0.30d0

    r(2) = 0.02d0
    uvel(2) = 0.30d0
    vvel(2) = 0.00d0
    P(2) = 0.1d0

    do i = 1,N
        velmag(i) = sqrt(uvel(i)**2 + vvel(i)**2)
        E(i)      = P(i)/(gamma-1.0d0) + 0.5d0*r(i)*velmag(i)**2
        U(1,i)    = r(i)
        U(2,i)    = r(i)*uvel(i)
        U(3,i)    = r(i)*vvel(i)
        U(4,i)    = E(i)
    end do
    print *, 'U = ', U(:, 1)

    call MSW1(U, gamma, N, F)

    ! allocate(Fplus(3,N),Fminus(3,N))

    ! do i = 1,N
    !     call swSplitFlux(U,gamma,fplus,fminus,i) 
    ! end do
    ! do i = 1, N - 1
    !         F(:,i) = Fplus(:,i) + Fminus(:,i+1)
    ! end do 

    !print *, 'F(:,i)   = ', F(:,i)

end program SW_unittest