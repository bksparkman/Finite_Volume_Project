module makegrid
    implicit none
    public :: GridType, square_grid, ramp_grid

    !====================
    ! Derived type for grid data
    !====================
    type :: GridType
        integer :: Nx, Ny
        real(8), allocatable :: x(:,:), y(:,:)      ! Nodal coordinates
        real(8), allocatable :: xc(:,:), yc(:,:)    ! Cell centers
        real(8), allocatable :: vol(:,:)            ! Cell volumes
        ! integer, allocatable :: zn(:,:)             ! Zone (optional, per boundary)
        ! integer, allocatable :: ftype(:,:)
    end type GridType

    type :: UGridType
        integer :: nn, nf, nc, nif, ng
        real(8), allocatable :: xce(:,:)
        real(8), allocatable :: vol(:)     ! (nc): cell volumes
        integer, allocatable :: ic(:), jc(:) ! (nc): i,j indices of cells
    end type UGridType

    type :: FaceType
        real(8), allocatable :: Sf(:)        ! face length
        real(8), allocatable :: nx(:), ny(:)        ! face normal components
        real(8), allocatable :: fcx(:), fcy(:)      ! face centroid
        integer, allocatable :: zn(:)         ! Which zone the boundary is on
        integer, allocatable :: ftype(:)         ! What type of boundary condition should be applied to faces at this zone
        integer, allocatable :: orig_id(:)
    end type FaceType

    type :: CellConn
        integer, allocatable :: global_index(:), faceL(:), faceR(:), faceB(:), faceT(:)
    end type CellConn

    type :: FaceConn
        integer, allocatable :: face_index(:), CL(:), CR(:)
    end type FaceConn

contains

    !====================
    ! Uniform square grid
    !====================
    subroutine square_grid(grid, Nx, Ny, Lx, Ly, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: Lx, Ly
        real(8) :: dx, dy
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2
        integer :: i, j
        integer, allocatable, intent(out ):: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        dx = Lx / Nx
        dy = Ly / Ny

        allocate(grid%x(Nx+1, Ny+1))
        allocate(grid%y(Nx+1, Ny+1))
        allocate(grid%xc(Nx, Ny))
        allocate(grid%yc(Nx, Ny))
        allocate(grid%vol(Nx,Ny))
        ! allocate(grid%zn(Nx+1, Ny+1))
        ! allocate(grid%ftype(Nx+1, Ny+1))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))

        grid%Nx = Nx
        grid%Ny = Ny

        ! Node coordinates
        do j = 1, Ny+1
            do i = 1, Nx+1
                grid%x(i,j) = (i-1)*dx
                grid%y(i,j) = (j-1)*dy
            end do
        end do

        ! Cell centers
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.5d0*(grid%x(i,j) + grid%x(i+1,j+1))
                grid%yc(i,j) = 0.5d0*(grid%y(i,j) + grid%y(i+1,j+1))

                ! Work on Volumes
                a1 = sqrt((grid%x(i+1,j) - grid%x(i,j))**2 + (grid%y(i+1,j) - grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1) - grid%x(i,j))**2 + (grid%y(i+1,j+1) - grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1) - grid%x(i+1,j))**2 + (grid%y(i+1,j+1) - grid%y(i+1,j))**2)
                s1 = (a1 + b1 + c1) / 2
                V1 = sqrt(s1*(s1-a1)*(s1-b1)*(s1-c1))
                
                a2 = sqrt((grid%x(i,j+1) - grid%x(i,j))**2 + (grid%y(i,j+1) - grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1) - grid%x(i,j+1))**2 + (grid%y(i+1,j+1) - grid%y(i,j+1))**2)
                s2 = (a2 + b2 + c2) / 2
                V2 = sqrt(s2*(s2-a2)*(s2-b2)*(s2-c2))

                grid%vol(i, j) = V1 + V2
            end do
        end do

        ! Set up zones and facetypes for square
        do j = 1, Ny
            do i = 1, Nx+1
                if (i == 1) then
                    zn_i(i,j)    = 1      ! left boundary
                    ftype_i(i,j) = 1
                else if (i == Nx+1) then
                    zn_i(i,j)    = 2      ! right boundary
                    ftype_i(i,j) = 1
                else
                    zn_i(i,j)    = 0
                    ftype_i(i,j) = 0
                end if
            end do
        end do

        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j)    = 3      ! bottom boundary
                    ftype_j(i,j) = 1
                else if (j == Ny+1) then
                    zn_j(i,j)    = 4      ! top boundary
                    ftype_j(i,j) = 1
                else
                    zn_j(i,j)    = 0
                    ftype_j(i,j) = 0
                end if
            end do
        end do

        ! ! Face zones
        ! grid%zn = 0
        ! grid%zn(1,:)     = 1  ! Left boundary = wall
        ! grid%zn(Nx+1,:)  = 2  ! Right boundary = outflow
        ! grid%zn(:,1)     = 3  ! Bottom boundary = wall
        ! grid%zn(:,Ny+1)  = 4  ! Top boundary = symmetry

        ! ! Face types
        ! grid%ftype = 0
        ! grid%ftype(1,:)     = 1  ! All are no penetration slip walls
        ! grid%ftype(Nx+1,:)  = 1  ! 
        ! grid%ftype(:,1)     = 1  ! 
        ! grid%ftype(:,Ny+1)  = 1  ! 

        !-------------------------------------
        ! Write face types to file
        !-------------------------------------
        ! open(20, file='facezones.dat', status='replace', action='write')
        ! do j = 1, Ny+1
        !     do i = 1, Nx+1
        !         write(20, '(I4)', advance='no') grid%ftype(i,j)
        !     end do
        !     write(20,*)
        ! end do
        ! close(20)

        ! print *, 'Face types written to facetypes.dat'

        print *, 'Square grid generated: ', Nx, ' x ', Ny
    end subroutine square_grid

    !====================
    ! Ramp grid (bottom wall with a ramp)
    !====================
    subroutine ramp_grid(grid, face, Nx, Ny, Lx, Ly, ramp_angle, ftype_i, ftype_j, zn_i, zn_j)
        type(GridType), intent(out) :: grid
        type(FaceType), intent(out) :: face
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: Lx, Ly, ramp_angle
        real(8) :: dx, dy, rs, re, rampslope, rampmaxh
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2
        integer :: i, j
        integer, allocatable, intent(out) :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        dx = Lx / Nx
        dy = Ly / Ny
        rs = Lx/3.0d0
        re = 2.0d0*Lx/3.0d0
        rampslope = tan(ramp_angle * atan(1.0d0)/45.0d0)  ! degrees to radians
        rampmaxh = rampslope * (re - rs)

        allocate(grid%x(Nx+1, Ny+1))
        allocate(grid%y(Nx+1, Ny+1))
        allocate(grid%xc(Nx, Ny))
        allocate(grid%yc(Nx, Ny))
        allocate(grid%vol(Nx,Ny))
        ! allocate(grid%zn(Nx+1, Ny+1))
        ! allocate(grid%ftype(Nx+1, Ny+1))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))

        grid%Nx = Nx
        grid%Ny = Ny

        ! Node x positions
        do j = 1, Ny+1
            do i = 1, Nx+1
                grid%x(i,j) = (i-1)*dx
            end do
        end do

        ! Bottom wall ramp profile
        do i = 1, Nx+1
            if (grid%x(i,1) < rs) then
                grid%y(i,1) = 0.0d0
            elseif (grid%x(i,1) <= re) then
                grid%y(i,1) = rampslope*(grid%x(i,1)-rs)
            else
                grid%y(i,1) = rampmaxh
            end if
        end do

        ! Top boundary (flat)
        grid%y(:,Ny+1) = Ly

        ! Interior points (linear in y)
        do j = 2, Ny
            do i = 1, Nx+1
                grid%y(i,j) = (1.0d0 - (j-1.0d0)/Ny)*grid%y(i,1) + ((j-1.0d0)/Ny)*Ly
            end do
        end do

        ! Cell centers
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.25d0*(grid%x(i,j)+grid%x(i+1,j)+grid%x(i,j+1)+grid%x(i+1,j+1))
                grid%yc(i,j) = 0.25d0*(grid%y(i,j)+grid%y(i+1,j)+grid%y(i,j+1)+grid%y(i+1,j+1))

                ! Work on Volumes
                a1 = sqrt((grid%x(i+1,j) - grid%x(i,j))**2 + (grid%y(i+1,j) - grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1) - grid%x(i,j))**2 + (grid%y(i+1,j+1) - grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1) - grid%x(i+1,j))**2 + (grid%y(i+1,j+1) - grid%y(i+1,j))**2)
                s1 = (a1 + b1 + c1) / 2
                V1 = sqrt(s1*(s1-a1)*(s1-b1)*(s1-c1))
                
                a2 = sqrt((grid%x(i,j+1) - grid%x(i,j))**2 + (grid%y(i,j+1) - grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1) - grid%x(i,j+1))**2 + (grid%y(i+1,j+1) - grid%y(i,j+1))**2)
                s2 = (a2 + b2 + c2) / 2
                V2 = sqrt(s2*(s2-a2)*(s2-b2)*(s2-c2))

                grid%vol(i, j) = V1 + V2
            end do
        end do

        ! Set up zones and facetypes for square
        do j = 1, Ny
            do i = 1, Nx+1
                if (i == 1) then
                    zn_i(i,j)    = 1      ! left boundary
                    ftype_i(i,j) = 2      ! Inflow
                else if (i == Nx+1) then
                    zn_i(i,j)    = 2      ! right boundary
                    ftype_i(i,j) = 3      ! Supersonic outflow
                else
                    zn_i(i,j)    = 0
                    ftype_i(i,j) = 0
                end if
            end do
        end do

        do j = 1, Ny+1
            do i = 1, Nx
                if (j == 1) then
                    zn_j(i,j)    = 3      ! bottom boundary
                    ftype_j(i,j) = 1
                else if (j == Ny+1) then
                    zn_j(i,j)    = 4      ! top boundary
                    ftype_j(i,j) = 1
                else
                    zn_j(i,j)    = 0
                    ftype_j(i,j) = 0
                end if
            end do
        end do

        ! ! Face zones
        ! grid%zn = 0
        ! grid%zn(1,:)     = 1  ! Left boundary = wall
        ! grid%zn(Nx+1,:)  = 2  ! Right boundary = outflow
        ! grid%zn(:,1)     = 3  ! Bottom boundary = wall
        ! grid%zn(:,Ny+1)  = 4  ! Top boundary = symmetry

        ! ! Face types
        ! grid%ftype = 0
        ! grid%ftype(1,:)     = 2  ! Inflow
        ! grid%ftype(Nx+1,:)  = 3  ! 
        ! grid%ftype(:,1)     = 1  ! 
        ! grid%ftype(:,Ny+1)  = 1  ! 
        !     !-------------------------------------
        ! ! Write face types to file
        ! !-------------------------------------
        ! open(20, file='facetypes.dat', status='replace', action='write')
        ! do j = 1, Ny+1
        !     do i = 1, Nx+1
        !         write(20, '(I4)', advance='no') grid%ftype(i,j)
        !     end do
        !     write(20,*)
        ! end do
        ! close(20)

        ! print *, 'Face types written to facetypes.dat'

        print *, 'Ramp grid generated: ', Nx, ' x ', Ny, ' ramp angle =', ramp_angle
    end subroutine ramp_grid

        !------------------------------------------------------------------
    ! Cylinder/elliptical-outer grid (fan of angle theta_deg, elliptical outer)
    !------------------------------------------------------------------
    subroutine cylinder_grid(grid, Nx, Ny, R, Rout_x, Rout_y, theta_deg, stretchFactor, ftype_i, ftype_j, zn_i, zn_j)
        implicit none
        type(GridType), intent(out) :: grid
        integer, intent(in) :: Nx, Ny                 ! number of cells (i: angular, j: radial)
        real(8), intent(in) :: R                      ! inner radius (m) - e.g., 0.10 for 10 cm
        real(8), intent(in) :: Rout_x, Rout_y         ! outer ellipse semi-axes (m)
        real(8), intent(in) :: theta_deg              ! angular span in degrees (e.g. 160.0d0)
        real(8), intent(in), optional :: stretchFactor ! radial stretching factor (>0), default 1.0 (linear)
        integer, allocatable, intent(out) :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)

        real(8) :: sf
        integer :: i, j
        real(8) :: dtheta, theta_half, theta
        real(8) :: rx_j, ry_j, R_ij
        real(8) :: rfrac_num, rfrac_den
        real(8) :: router_x_j, router_y_j
        real(8) :: a1, b1, c1, s1, V1
        real(8) :: a2, b2, c2, s2, V2
        real(8) :: eps
        real(8), allocatable :: radialR_x(:), radialR_y(:)

        ! local node coordinates
        allocate(grid%x(Nx+1, Ny+1))
        allocate(grid%y(Nx+1, Ny+1))

        ! cell arrays
        allocate(grid%xc(Nx, Ny))
        allocate(grid%yc(Nx, Ny))
        allocate(grid%vol(Nx,Ny))
        ! allocate(grid%zn(Nx+1, Ny+1))
        ! allocate(grid%ftype(Nx+1, Ny+1))
        allocate(zn_i(Nx+1,Ny), ftype_i(Nx+1,Ny))
        allocate(zn_j(Nx,Ny+1), ftype_j(Nx,Ny+1))

        grid%Nx = Nx
        grid%Ny = Ny

        eps = 1.0d-14

        ! stretchFactor default
        if (present(stretchFactor)) then
            sf = stretchFactor
        else
            sf = 1.0d0
        end if

        ! convert theta to radians and half-span
        theta_half = 0.5d0 * theta_deg * atan(1.0d0) * 4.0d0 / 180.0d0  ! theta_deg * pi/180 / 2
        ! angular node spacing: i = 1 .. Nx+1
        dtheta = (2.0d0 * theta_half) / real(Nx, kind=8)

        ! Precompute radial elliptical semi-axes at each radial node (j = 1 .. Ny+1)
        allocate(radialR_x(Ny+1), radialR_y(Ny+1))

        if (abs(sf - 1.0d0) < 1.0d-12) then
            ! linear interpolation from R to Rout_x / Rout_y
            do j = 1, Ny+1
                radialR_x(j) = R + (Rout_x - R) * real(j-1,kind=8) / real(Ny,kind=8)
                radialR_y(j) = R + (Rout_y - R) * real(j-1,kind=8) / real(Ny,kind=8)
            end do
        else
            ! exponential/geometric-like stretching (similar to C++ mapping)
            ! we use formula: R_xj = R + (Rout_x - R)*(1 - sf**(Ny+1 - j)) / (1 - sf**(Ny))
            ! so that j=1 -> near R, j=Ny+1 -> ~Rout_x
            rfrac_den = 1.0d0 - sf**real(Ny, kind=8)
            if (abs(rfrac_den) < eps) then
                ! fallback to linear if denominator too small
                do j = 1, Ny+1
                    radialR_x(j) = R + (Rout_x - R) * real(j-1,kind=8) / real(Ny,kind=8)
                    radialR_y(j) = R + (Rout_y - R) * real(j-1,kind=8) / real(Ny,kind=8)
                end do
            else
                do j = 1, Ny+1
                    ! distance outward index: (Ny+1 - j) gives larger exponent near inner wall
                    rfrac_num = 1.0d0 - sf**real(Ny+1 - j, kind=8)
                    radialR_x(j) = R + (Rout_x - R) * rfrac_num / rfrac_den
                    radialR_y(j) = R + (Rout_y - R) * rfrac_num / rfrac_den
                end do
            end if
        end if

        ! Build nodal coordinates: i -> angular nodes, j -> radial nodes
        ! theta(i) = -theta_half + (i-1)*dtheta
        do i = 1, Nx+1
            theta = -theta_half + dtheta * real(i-1, kind=8)
            do j = 1, Ny+1
                router_x_j = radialR_x(j)
                router_y_j = radialR_y(j)
                ! elliptical radial mapping formula (C++): R_ij = (Rx*Ry) / sqrt(Rx^2*sin^2(theta) + Ry^2*cos^2(theta))
                ! This yields a smooth elliptical outer contour when j = Ny+1.
                R_ij = (router_x_j * router_y_j) / sqrt( (router_x_j*router_x_j)*(sin(theta)**2) + (router_y_j*router_y_j)*(cos(theta)**2) )
                ! map to Cartesian (stagnation at theta=0 -> x positive)
                grid%x(i,j) = -R_ij * cos(theta)
                grid%y(i,j) = R_ij * sin(theta)
            end do
        end do

        ! Compute cell centers and volumes (same triangle-split approach used elsewhere)
        do j = 1, Ny
            do i = 1, Nx
                grid%xc(i,j) = 0.25d0*(grid%x(i,j) + grid%x(i+1,j) + grid%x(i,j+1) + grid%x(i+1,j+1))
                grid%yc(i,j) = 0.25d0*(grid%y(i,j) + grid%y(i+1,j) + grid%y(i,j+1) + grid%y(i+1,j+1))

                ! Triangulate the quad into two triangles and compute areas
                a1 = sqrt((grid%x(i+1,j) - grid%x(i,j))**2 + (grid%y(i+1,j) - grid%y(i,j))**2)
                b1 = sqrt((grid%x(i+1,j+1) - grid%x(i,j))**2 + (grid%y(i+1,j+1) - grid%y(i,j))**2)
                c1 = sqrt((grid%x(i+1,j+1) - grid%x(i+1,j))**2 + (grid%y(i+1,j+1) - grid%y(i+1,j))**2)
                s1 = (a1 + b1 + c1) / 2.0d0
                V1 = sqrt(max(0.0d0, s1*(s1-a1)*(s1-b1)*(s1-c1)))

                a2 = sqrt((grid%x(i,j+1) - grid%x(i,j))**2 + (grid%y(i,j+1) - grid%y(i,j))**2)
                b2 = b1
                c2 = sqrt((grid%x(i+1,j+1) - grid%x(i,j+1))**2 + (grid%y(i+1,j+1) - grid%y(i,j+1))**2)
                s2 = (a2 + b2 + c2) / 2.0d0
                V2 = sqrt(max(0.0d0, s2*(s2-a2)*(s2-b2)*(s2-c2)))

                grid%vol(i, j) = V1 + V2
            end do
        end do

        ! ! Face types: keep the same layout as square_grid/ramp_grid
        ! grid%zn = 0
        ! grid%zn(1,:)     = 1  ! left boundary (theta = -theta_half)
        ! grid%zn(Nx+1,:)  = 2  ! right boundary (theta = +theta_half)
        ! grid%zn(:,1)     = 3  ! bottom = inner wall (cylinder)
        ! grid%zn(:,Ny+1)  = 4  ! top = outer farfield

        ! ! Face types
        ! grid%ftype = 0
        ! grid%ftype(1,:)     = 1  ! All are no penetration slip walls
        ! grid%ftype(Nx+1,:)  = 1  ! 
        ! grid%ftype(:,1)     = 1  ! 
        ! grid%ftype(:,Ny+1)  = 2  ! Inflow



        ! !-------------------------------------
        ! ! Write face types to file (same behavior as other generators)
        ! !-------------------------------------
        ! open(20, file='facetypes.dat', status='replace', action='write')
        ! do j = 1, Ny+1
        !     do i = 1, Nx+1
        !         write(20, '(I4)', advance='no') grid%ftype(i,j)
        !     end do
        !     write(20,*)
        ! end do
        ! close(20)

        ! print *, 'Face types written to facetypes.dat'
        print *, 'Cylinder/elliptical grid generated: ', Nx, ' x ', Ny, ' inner R =', R, &
                 ' outer (Rout_x,Rout_y)=', Rout_x, Rout_y, ' theta_deg=', theta_deg

        deallocate(radialR_x, radialR_y)

    end subroutine cylinder_grid

    subroutine unwrapgrid(grid, ugrid)
        implicit none
        type(GridType), intent(in)   :: grid
        type(UGridType), intent(out) :: ugrid
        integer                      :: nn, nf, nc 
        real(8), allocatable         :: xce(:,:)
        integer :: i, j, global_index, Nx, Ny

        Nx = grid%Nx
        Ny = grid%Ny

        allocate(ugrid%xce(2,Nx*Ny))
        allocate(ugrid%vol(Nx*Ny))
        allocate(ugrid%ic(Nx*Ny))
        allocate(ugrid%jc(Nx*Ny))

        ugrid%nn = (Nx+1) * (Ny+1)
        ugrid%nf = (Nx) * (Ny+1) + (Nx+1) * (Ny)
        ugrid%nc = Nx * Ny


        ! Create array of cell centroids
        do j = 1, Ny
            do i = 1, Nx
                global_index = i+(j-1)*Nx
                ugrid%xce(1, global_index) = grid%xc(i,j)
                ugrid%xce(2, global_index) = grid%yc(i,j)
                ugrid%vol(global_index)    = grid%vol(i,j)
                ugrid%ic(global_index)     = i
                ugrid%jc(global_index)     = j
            end do
        end do

        open(22, file='cell_indices.dat', status='replace', action='write')
        write(22, '(A)') 'Global_Index    i    j    xc         yc        vol'
        do global_index = 1, Nx*Ny
            write(22,'(I6,3X,I3,3X,I3,3X,F10.5,3X,F10.5,3X,E12.4)') global_index, &
                ugrid%ic(global_index), ugrid%jc(global_index), &
                ugrid%xce(1,global_index), ugrid%xce(2,global_index), ugrid%vol(global_index)
        end do
        close(22)

    end subroutine unwrapgrid

    subroutine faceinfo(grid, ugrid, face, zn_i, zn_j, ftype_i, ftype_j)
        implicit none
        type(GridType), intent(in)      :: grid
        type(UGridType), intent(inout)  :: ugrid
        type(FaceType), intent(out)     :: face

        integer :: Nx, Ny, nf
        integer :: i, j, numface, k
        real(8), allocatable :: dx_i(:,:), dy_i(:,:), S_i(:,:), nx_i(:,:), ny_i(:,:), fcx_i(:,:), fcy_i(:,:)
        real(8), allocatable :: dx_j(:,:), dy_j(:,:), S_j(:,:), nx_j(:,:), ny_j(:,:), fcx_j(:,:), fcy_j(:,:)
        integer, intent(in)  :: ftype_i(:,:), ftype_j(:,:), zn_i(:,:), zn_j(:,:)
        integer :: idx(ugrid%nf), p, q, tmpi
        real(8) :: tmpr
        ! Now create sorted copies
        real(8), allocatable :: Sf2(:), nx2(:), ny2(:), fcx2(:), fcy2(:)
        integer, allocatable :: zn2(:), ftype2(:), orig2(:)


        Nx = grid%Nx
        Ny = grid%Ny
        nf = ugrid%nf

        ! allocate face-storage sized to face counts:
        allocate(dx_i(Nx+1,Ny), dy_i(Nx+1,Ny), S_i(Nx+1,Ny))
        allocate(nx_i(Nx+1,Ny), ny_i(Nx+1,Ny), fcx_i(Nx+1,Ny), fcy_i(Nx+1,Ny))

        allocate(dx_j(Nx,Ny+1), dy_j(Nx,Ny+1), S_j(Nx,Ny+1))
        allocate(nx_j(Nx,Ny+1), ny_j(Nx,Ny+1), fcx_j(Nx,Ny+1), fcy_j(Nx,Ny+1))

        allocate(face%Sf(nf), face%nx(nf), face%ny(nf), face%fcx(nf), face%fcy(nf), face%zn(nf), face%ftype(nf), face%orig_id(nf))

        !--- Compute i-faces (vertical) (i = 1..Nx+1, j = 1..Ny)
        do j = 1, Ny
            do i = 1, Nx+1
                dx_i(i,j) = grid%x(i,j+1) - grid%x(i,j)
                dy_i(i,j) = grid%y(i,j+1) - grid%y(i,j)
                S_i(i,j)  = sqrt(dx_i(i,j)**2 + dy_i(i,j)**2)

                nx_i(i,j) =  dy_i(i,j)/S_i(i,j)
                ny_i(i,j) = -dx_i(i,j)/S_i(i,j)

                fcx_i(i,j) = 0.5d0*(grid%x(i,j) + grid%x(i,j+1))
                fcy_i(i,j) = 0.5d0*(grid%y(i,j) + grid%y(i,j+1))
            end do
        end do

        !--- Compute j-faces (horizontal) (i = 1..Nx, j = 1..Ny+1)
        do j = 1, Ny+1
            do i = 1, Nx
                dx_j(i,j) = grid%x(i+1,j) - grid%x(i,j)
                dy_j(i,j) = grid%y(i+1,j) - grid%y(i,j)
                S_j(i,j)  = sqrt(dx_j(i,j)**2 + dy_j(i,j)**2)

                nx_j(i,j) = -dy_j(i,j)/S_j(i,j)
                ny_j(i,j) =  dx_j(i,j)/S_j(i,j)

                fcx_j(i,j) = 0.5d0*(grid%x(i,j) + grid%x(i+1,j))
                fcy_j(i,j) = 0.5d0*(grid%y(i,j) + grid%y(i+1,j))
            end do
        end do

        !--- Unwrap into 1D face list (i-faces then j-faces)
        numface = 0

        ! i-faces first
        do j = 1, Ny
            do i = 1, Nx+1
                numface = numface + 1
                face%Sf(numface)    = S_i(i,j)
                face%nx(numface)    = nx_i(i,j)
                face%ny(numface)    = ny_i(i,j)
                face%fcx(numface)   = fcx_i(i,j)
                face%fcy(numface)   = fcy_i(i,j)
                face%zn(numface)    = zn_i(i,j)
                face%ftype(numface) = ftype_i(i,j)
                face%orig_id(numface) = numface
            end do
        end do

        ! j-faces next
        do j = 1, Ny+1
            do i = 1, Nx
                numface = numface + 1
                face%Sf(numface)    = S_j(i,j)
                face%nx(numface)    = nx_j(i,j)
                face%ny(numface)    = ny_j(i,j)
                face%fcx(numface)   = fcx_j(i,j)
                face%fcy(numface)   = fcy_j(i,j)
                face%zn(numface)    = zn_j(i,j)
                face%ftype(numface) = ftype_j(i,j)
                face%orig_id(numface) = numface
            end do
        end do

        !--- Now compute nif reliably as count of interior faces (zn==0)
        k = 0
        do i = 1, numface
            if (face%zn(i) == 0) k = k + 1
        end do
        ugrid%nif = k
        ugrid%ng  = numface - k

        !--- Flip normals for left/bottom boundaries so they are outward pointing
        do i = 1, numface
            if (face%zn(i) == 1 .or. face%zn(i) == 3) then
                face%nx(i) = face%nx(i)
                face%ny(i) = face%ny(i)
            end if
        end do

        !==============================================================
        ! Sort faces: interior (zn=0) first, then by ascending zn
        !==============================================================
        ! Create index list
        do p = 1, nf
            idx(p) = p
        end do

        ! Sort index list by (zn, original_index) using simple stable bubble-sort
        do p = 1, nf-1
            do q = p+1, nf
                if ( (face%zn(idx(p)) > face%zn(idx(q))) ) then
                    tmpi    = idx(p)
                    idx(p)  = idx(q)
                    idx(q)  = tmpi
                end if
            end do
        end do

        allocate(Sf2(nf), nx2(nf), ny2(nf), fcx2(nf), fcy2(nf), zn2(nf), ftype2(nf), orig2(nf))

        do p = 1, nf
            Sf2(p)    = face%Sf(   idx(p) )
            nx2(p)    = face%nx(   idx(p) )
            ny2(p)    = face%ny(   idx(p) )
            fcx2(p)   = face%fcx(  idx(p) )
            fcy2(p)   = face%fcy(  idx(p) )
            zn2(p)    = face%zn(   idx(p) )
            ftype2(p) = face%ftype(idx(p) )
            orig2(p) = face%orig_id(idx(p))
        end do

        ! Copy back to main arrays
        face%Sf    = Sf2
        face%nx    = nx2
        face%ny    = ny2
        face%fcx   = fcx2
        face%fcy   = fcy2
        face%zn    = zn2
        face%ftype = ftype2
        face%orig_id = orig2

        !--- Debugging output
        open(33, file='faces.dat', status='replace', action='write')
        do i = 1, numface
            write(33, *) i, face%Sf(i), face%fcx(i), face%fcy(i), face%nx(i), face%ny(i), face%zn(i), face%ftype(i)
        end do
        close(33)

    end subroutine faceinfo


    subroutine gridconn(grid, ugrid, cconn)
        implicit none
        type(GridType), intent(in)  :: grid
        type(UGridType), intent(in) :: ugrid
        type(CellConn), intent(out) :: cconn
        integer :: Nx, Ny, nc, i

        Nx = grid%Nx
        Ny = grid%Ny
        nc = ugrid%nc

        allocate(cconn%global_index(nc), cconn%faceL(nc), cconn%faceR(nc), cconn%faceB(nc), cconn%faceT(nc))

        ! Loop over all cells and store the global face id of all 4 faces. In order, L-R-B-T
        do i = 1, nc
            cconn%global_index(i) = i
            cconn%faceL(i) = (Nx+1) * (ugrid%jc(i) - 1) + ugrid%ic(i)
            cconn%faceR(i) = cconn%faceL(i) + 1
            cconn%faceB(i) = (Nx+1) * Ny + (ugrid%jc(i)-1)*Nx + ugrid%ic(i)
            cconn%faceT(i) = (Nx+1) * Ny + (ugrid%jc(i))*Nx + ugrid%ic(i)
        end do

        open(22, file='gridconn.dat', status='replace', action='write')
        do i = 1, nc
            write(22, *) i, cconn%global_index(i), &
                cconn%faceL(i), cconn%faceR(i), &
                cconn%faceB(i), cconn%faceT(i)
        end do
        close(22)

    end subroutine gridconn

    subroutine faceconncart(grid, ugrid, face, fconn)
        implicit none
        type(GridType), intent(in) :: grid
        type(UGridType), intent(in) :: ugrid
        type(FaceType), intent(in) :: face
        type(FaceConn), intent(out):: fconn

        integer :: Nx, Ny, nf
        integer :: i, j, nat_id, sorted_id, nat2

        Nx = grid%Nx
        Ny = grid%Ny
        nf = ugrid%nf

        allocate(fconn%CL(nf), fconn%CR(nf))

        do sorted_id = 1, nf
            nat_id = face%orig_id(sorted_id)

            if (nat_id <= (Nx+1)*Ny) then
                ! i-face
                j = (nat_id-1)/(Nx+1) + 1
                i = nat_id - (j-1)*(Nx+1)

                if (i == 1) then
                    fconn%CL(sorted_id) = (j-1)*Nx + 1
                    fconn%CR(sorted_id) = -1
                elseif (i == Nx+1) then
                    fconn%CL(sorted_id) = j*Nx
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = (j-1)*Nx + (i-1)
                    fconn%CR(sorted_id) = (j-1)*Nx + i
                end if

            else
                ! j-face
                nat2 = nat_id - (Nx+1)*Ny
                j = (nat2-1)/Nx + 1
                i = nat2 - (j-1)*Nx

                if (j == 1) then
                    fconn%CL(sorted_id) = i
                    fconn%CR(sorted_id) = -1
                elseif (j == Ny+1) then
                    fconn%CL(sorted_id) = (Ny-1)*Nx + i
                    fconn%CR(sorted_id) = -1
                else
                    fconn%CL(sorted_id) = (j-2)*Nx + i
                    fconn%CR(sorted_id) = (j-1)*Nx + i
                end if
            end if
        end do

        open(23, file='faceconn.dat', status='replace', action='write') 
        do i = 1, nf
            write(23, *) i, face%orig_id(i), fconn%CL(i), fconn%CR(i)
        end do 
        close(23)
    end subroutine

    

end module makegrid