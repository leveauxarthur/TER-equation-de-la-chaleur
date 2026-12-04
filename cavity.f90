module cavity
    use precision
    use types_geometry
    use predicates
    implicit none

    private
    public :: construire_cavite

contains

    subroutine construire_cavite(maillage, p_new, tri_start, cavity_tris, &
                                 n_cavity, boundary_edges, n_boundary)
        type(Mesh), intent(in)      :: maillage
        type(Point), intent(in)     :: p_new
        integer, intent(in)         :: tri_start
        integer, intent(out)        :: cavity_tris(:)
        integer, intent(out)        :: n_cavity
        type(Edge), intent(out)     :: boundary_edges(:)
        integer, intent(out)        :: n_boundary

        integer, allocatable :: queue(:), state(:)
        integer :: head, tail, current_tri, neighbor_tri, i, s1, s2
        type(Triangle) :: tri_v

        allocate(queue(maillage%nb_triangles))
        allocate(state(maillage%nb_triangles))
        state = 0 ! 0 = non testé, 1 = dans cavité, -1 = hors cavité

        n_cavity = 0
        n_boundary = 0
        head = 1
        tail = 1

        queue(tail) = tri_start
        state(tri_start) = 1
        tail = tail + 1

        do while (head < tail)
            current_tri = queue(head)
            head = head + 1

            n_cavity = n_cavity + 1
            cavity_tris(n_cavity) = current_tri

            do i = 1, 3
                neighbor_tri = maillage%triangles(current_tri)%neighbor(i)

                ! Sommets de l'arête locale i orientés dans le sens direct (CCW)
                select case (i)
                case (1)
                    s1 = maillage%triangles(current_tri)%vertex(2)
                    s2 = maillage%triangles(current_tri)%vertex(3)
                case (2)
                    s1 = maillage%triangles(current_tri)%vertex(3)
                    s2 = maillage%triangles(current_tri)%vertex(1)
                case default
                    s1 = maillage%triangles(current_tri)%vertex(1)
                    s2 = maillage%triangles(current_tri)%vertex(2)
                end select

                if (neighbor_tri == 0) then
                    ! Bord extérieur du maillage : arête frontière directe
                    n_boundary = n_boundary + 1
                    boundary_edges(n_boundary)%vertex = (/ s1, s2 /)
                    boundary_edges(n_boundary)%outside_triangle = 0
                else
                    if (state(neighbor_tri) == 0) then
                        tri_v = maillage%triangles(neighbor_tri)
                        if (incircle(maillage%points(tri_v%vertex(1)), &
                                     maillage%points(tri_v%vertex(2)), &
                                     maillage%points(tri_v%vertex(3)), p_new) > 0.0_pr) then
                            state(neighbor_tri) = 1
                            queue(tail) = neighbor_tri
                            tail = tail + 1
                        else
                            state(neighbor_tri) = -1
                        end if
                    end if

                    if (state(neighbor_tri) == -1) then
                        n_boundary = n_boundary + 1
                        boundary_edges(n_boundary)%vertex = (/ s1, s2 /)
                        boundary_edges(n_boundary)%outside_triangle = neighbor_tri
                    end if
                end if
            end do
        end do

        deallocate(queue, state)

    end subroutine construire_cavite

end module cavity
