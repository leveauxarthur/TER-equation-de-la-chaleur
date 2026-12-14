module boundary_conditions
    use precision
    use types_geometry
    implicit none

contains

    subroutine tagger_frontieres(nb_aretes, maille_arete, cl_arete)
        integer, intent(in)  :: nb_aretes
        integer, intent(in)  :: maille_arete(:,:)
        integer, intent(out) :: cl_arete(:)
        integer :: k

        ! 0 = arête interne, 30 = bord extérieur avec convection (Robin)
        cl_arete = 0

        do k = 1, nb_aretes
            if (maille_arete(k, 2) == 0) then
                cl_arete(k) = 30
            end if
        end do

    end subroutine tagger_frontieres

end module boundary_conditions
