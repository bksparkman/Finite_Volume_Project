module postpar
    use makegrid
    use TwoD_SS
    implicit none

    contains

    !===============================================================
    subroutine write_U(ugrid, U, filename)
        use makegrid
        implicit none

        type(UGridType), intent(in) :: ugrid
        real(8), intent(in)         :: U(4, ugrid%nc)
        character(*), intent(in)    :: filename

        integer :: i, var, nc

        nc = ugrid%nc

        open(33, file=filename, status='replace', action='write')

        ! Header (optional)
        write(33, '(A)') '# var_index   cell_index     U_value'

        do i = 1, nc
            write(33,*) var, i, U(1,i), U(2,i), U(3,i), U(4,i)
        end do


        close(33)
    end subroutine write_U
    !===============================================================

    subroutine write_tecplot(ugrid, xc, yc, U, Nx, Ny, filename)
        implicit none
        type(UGridType), intent(in) :: ugrid
        integer, intent(in) :: Nx, Ny
        real(8), intent(in) :: xc(:), yc(:), U(4,ugrid%nc)
        character(len=*), intent(in) :: filename
        integer :: i, j, k
        integer :: nc
        integer :: ios
        nc = ugrid%nc
        open(unit=20, file=filename, status='replace', action='write', iostat=ios)
        if (ios /= 0) stop 'Cannot open file'

        write(20,'(A)') 'TITLE = "Solution"'
        write(20,'(A)') 'VARIABLES = "X","Y","Density","U","V","P"'
        write(20,'(A,I0,A,I0,A)') 'ZONE T="IC", I=', Nx, ', J=', Ny, ', F=POINT'

        ! Tecplot expects points in row-wise order (j-fastest)
        k = 1
        do j = 1, Ny
            do i = 1, Nx
                write(20,'(6E20.12)') xc(k), yc(k), U(1,k), U(2,k), U(3,k), U(4,k)
                k = k + 1
            end do
        end do

        close(20)
    end subroutine write_tecplot


end module