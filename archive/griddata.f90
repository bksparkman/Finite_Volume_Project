module griddata
    implicit none
contains

! Module written to read the data of each of the grids for the FVM Final Project.
! Designed to be robust enough to read in a structured 2-D grid, and capable of handling
! variable cell sizes. First checked for a small uniform grid.

    subroutine read_grid(filename, Nx, Ny, x, y)
        character(len=*), intent(in) :: filename                ! Will be set by flag
        integer, intent(in) :: Nx, Ny                           ! Number of Cells
        real(8), intent(out), dimension(1:Nx+1,1:Ny+1) :: x, y  ! x and y locations of the nodes, making up the ends of the faces
        integer :: i, j, unit, ios                              ! Used to loop or write files
        real(8) :: xval, yval                                   

        unit = 11

        open(unit=unit, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            print *, 'Error opening file.'
            stop
        end if

        print *, 'Expecting ', (Nx+1)*(Ny+1), ' lines of x-y data.'

        do j = 1, Ny+1
            do i = 1, Nx+1
                read(unit, *, iostat=ios) xval, yval
                if (ios /= 0) then
                    print *, 'Error reading data at i=', i, ' j=', j
                    stop
                end if
                x(i,j) = xval       ! Read the x-value for each grid point
                y(i,j) = yval       ! Read the y-value for each node
            end do
        end do
        close(unit)
    end subroutine

    subroutine compute_face_data(x, y, Nx, Ny, iface_filename, jface_filename)
        real(8), intent(in), dimension(1:Nx+1,1:Ny+1) :: x, y
        integer, intent(in) :: Nx, Ny
        real(8), dimension(1:Nx+1,1:Ny) :: dx_i, dy_i, S_i, nx_i, ny_i, fcx_i, fcy_i
        real(8), dimension(1:Nx,1:Ny+1) :: dx_j, dy_j, S_j, nx_j, ny_j, fcx_j, fcy_j
        integer :: i, j
        character(len=30) :: iface_filename, jface_filename

        ! Compute i-face information
        do j = 1, Ny
            do i = 1, Nx+1
                ! Calculate the distance between 2 adjacent nodes on an i-face
                dx_i(i, j) = x(i, j) - x(i, j+1)
                dy_i(i, j) = y(i, j) - y(i, j+1)
                S_i(i,j) = sqrt(dx_i(i,j)**2 + dy_i(i,j)**2)

                ! Find normal vector: ([-dy, dx] / magnitude)
                nx_i(i, j) = -dy_i(i,j) / S_i(i,j)
                ny_i(i, j) = dx_i(i,j) / S_i(i,j)

                ! Compute face centroids of i-faces
                fcx_i(i, j) = (x(i,j) + x(i, j+1)) / 2
                fcy_i(i, j) = (y(i,j) + y(i, j+1)) / 2
            end do
        end do

        ! Compute j-face information
        do j = 1, Ny+1
            do i = 1, Nx
                dx_j(i, j) = x(i, j) - x(i+1, j)
                dy_j(i, j) = y(i, j) - y(i+1, j)
                S_j(i,j) = sqrt(dx_j(i,j)**2 + dy_j(i,j)**2)

                ! Find normal vector: ([-dy, dx] / magnitude)
                nx_j(i, j) = dy_j(i,j) / S_j(i,j)
                ny_j(i, j) = -dx_j(i,j) / S_j(i,j)

                ! Find face centroids
                fcx_j(i, j) = (x(i,j) + x(i+1,j)) / 2
                fcy_j(i, j) = (y(i,j) + y(i+1,j)) / 2
            end do
        end do

        call write_face_data(Nx, Ny, &
            fcx_i, fcy_i, S_i, nx_i, ny_i, &
            fcx_j, fcy_j, S_j, nx_j, ny_j, &
            iface_filename, jface_filename)
        
    end subroutine compute_face_data

    subroutine compute_cell_data(Nx, Ny, x, y, xc, yc, cell_vol, filename)
        integer, intent(in) :: Nx, Ny
        real(8), intent(in), dimension(1:Nx+1,1:Ny+1) :: x, y
        real(8), intent(out), dimension(1:Nx, 1:Ny) :: xc, yc, cell_vol
        real(8), dimension(1:Nx,1:Ny) :: a1, b1, c1, s1, V1, a2, b2, c2, s2, V2
        integer :: i, j
        character(len=30) :: filename

        ! Now work on cell centers and volumes
        do j = 1, Ny
            do i = 1, Nx
                ! Cell centers are easy
                xc(i, j) = 0.25 * (x(i,j) + x(i+1,j) + x(i,j+1) + x(i+1, j+1))
                yc(i, j) = 0.25 * (y(i,j) + y(i+1,j) + y(i,j+1) + y(i+1, j+1))

                ! Work on Volumes
                a1(i,j) = sqrt((x(i+1,j) - x(i,j))**2 + (y(i+1,j) - y(i,j))**2)
                b1(i,j) = sqrt((x(i+1,j+1) - x(i,j))**2 + (y(i+1,j+1) - y(i,j))**2)
                c1(i,j) = sqrt((x(i+1,j+1) - x(i+1,j))**2 + (y(i+1,j+1) - y(i+1,j))**2)
                s1(i,j) = (a1(i,j) + b1(i,j) + c1(i,j)) / 2
                V1(i,j) = sqrt(s1(i,j)*(s1(i,j)-a1(i,j))*(s1(i,j)-b1(i,j))*(s1(i,j)-c1(i,j)))
                
                a2(i,j) = sqrt((x(i,j+1) - x(i,j))**2 + (y(i,j+1) - y(i,j))**2)
                b2(i,j) = b1(i,j)
                c2(i,j) = sqrt((x(i+1,j+1) - x(i,j+1))**2 + (y(i+1,j+1) - y(i,j+1))**2)
                s2(i,j) = (a2(i,j) + b2(i,j) + c2(i,j)) / 2
                V2(i,j) = sqrt(s2(i,j)*(s2(i,j)-a2(i,j))*(s2(i,j)-b2(i,j))*(s2(i,j)-c2(i,j)))

                cell_vol(i, j) = V1(i,j) + V2(i,j)
            end do
        end do

        call write_cell_data(Nx, Ny, xc, yc, cell_vol, filename)
    end subroutine compute_cell_data

    subroutine write_face_data(Nx, Ny, &
            fcx_i, fcy_i, S_i, nx_i, ny_i, &
            fcx_j, fcy_j, S_j, nx_j, ny_j, &
            iface_filename, jface_filename)
        integer, intent(in) :: Nx, Ny
        real(8), intent(in), dimension(1:Nx+1,1:Ny) :: fcx_i, fcy_i, S_i, nx_i, ny_i
        real(8), intent(in), dimension(1:Nx,1:Ny+1) :: fcx_j, fcy_j, S_j, nx_j, ny_j
        character(len=*), intent(in) :: iface_filename, jface_filename

        integer :: i, j, ios, unit_iface, unit_jface

        unit_iface = 21
        unit_jface = 22

        ! Write i-face information 
        open(unit=unit_iface, file=iface_filename, status='replace', action='write', iostat=ios)
        if (ios /= 0) then
            print *, 'Error opening output file.'
            stop
        end if

        ! Write header for i-face
        write(unit_iface, '(A)') '!    i      j           fcx           fcy           S_i          nx_i          ny_i'
        
        do j = 1, Ny
            do i = 1, Nx+1
                write(unit_iface, '(I6,X,I6,1X,ES13.5,1X,ES13.5,1X,ES13.5,1X,ES13.5,1X,ES13.5)') &
                i, j, fcx_i(i,j), fcy_i(i,j), S_i(i,j), nx_i(i,j), ny_i(i,j)
            end do
        end do


        ! Write j-face information to file
        open(unit=unit_jface, file=jface_filename, status='replace', action='write', iostat=ios)
        if (ios /= 0) then
            print *, 'Error opening output file.'
            stop
        end if

        ! Write header
        write(unit_jface, '(A)') '!    i      j           fcx           fcy           S_j          nx_j          ny_j'

        do j = 1, Ny+1
            do i = 1, Nx
                write(unit_jface, '(I6,X,I6,1X,ES13.5,1X,ES13.5,1X,ES13.5,1X,ES13.5,1X,ES13.5)') &
                i, j, fcx_j(i,j), fcy_j(i,j), S_j(i,j), nx_j(i,j), ny_j(i,j)
            end do
        end do

        close(unit_iface)
        close(unit_jface)
    end subroutine write_face_data

    subroutine write_cell_data(Nx, Ny, xc, yc, cell_vol, filename)
        integer, intent(in) :: Nx, Ny
        real(8), intent(in), dimension(1:Nx, 1:Ny) :: xc, yc, cell_vol
        character(len=*), intent(in) :: filename
        integer :: i, j, unit

        unit = 13
        open(unit=unit, file=filename, status='replace')

        write(unit, '(a)') '# Cell data: i j xc yc volume'
        do j = 1, Ny
            do i = 1, Nx
                write(unit, '(2i5, 3es16.8)') i, j, xc(i,j), yc(i,j), cell_vol(i,j)
            end do
        end do

        close(unit)
    end subroutine write_cell_data

end module griddata