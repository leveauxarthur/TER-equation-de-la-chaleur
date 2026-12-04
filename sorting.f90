module sorting
    use precision
    use types_geometry
    implicit none

contains

    subroutine sort_points(points, nb_points, order)
        type(Point), intent(in) :: points(:)
        integer, intent(in) :: nb_points
        integer, intent(out) :: order(nb_points)
        integer :: i

        do i = 1, nb_points
            order(i) = i
        end do
    end subroutine sort_points

end module sorting
