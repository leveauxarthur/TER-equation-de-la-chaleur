module boundary_conditions

    use precision
    use geometry_types
    implicit none

    ! Codes d'identification des conditions aux limites (accessibles depuis main.f90)
    integer, parameter, public :: CL_INTERNE = 0   ! Arête interne (conduction pure)
    integer, parameter, public :: CL_ROBIN   = 30  ! Bord convectif (loi de Newton)

contains

    ! =========================================================================
    ! 1. IDENTIFICATION TOPOLOGIQUE DES BORDS DU DOMAINE
    ! Fonctionne pour n'importe quelle géométrie (carré, hexagone, octogone...)
    ! =========================================================================
    subroutine tagger_frontieres(nb_aretes, maille_arete, cl_arete)
        integer, intent(in)  :: nb_aretes
        integer, intent(in)  :: maille_arete(:,:)
        integer, intent(out) :: cl_arete(:)

        integer :: k

        ! Initialisation par défaut : toutes les arêtes sont internes
        cl_arete = CL_INTERNE

        do k = 1, nb_aretes
            ! Filtre topologique : un voisin manquant (0) signifie arête de bord
            if (maille_arete(k, 2) == 0) then
                cl_arete(k) = CL_ROBIN
            end if
        end do

    end subroutine tagger_frontieres


    ! =========================================================================
    ! 2. CONVECTION SUR UN BORD DU DOMAINE (Condition de Robin)
    ! Calcule la contribution d'une arête frontière à la diagonale de A et à b
    ! Loi de Newton couplée à la conduction sur la demi-maille :
    !   h_eff = (lambda * h) / (lambda + h * d_k)
    ! =========================================================================
    subroutine contribution_convection_bord(lambda, h_conv, epaisseur, l_k, d_k, T_env, &
                                            coef_diag, rhs_bord)
        real(pr), intent(in)  :: lambda, h_conv, epaisseur
        real(pr), intent(in)  :: l_k, d_k, T_env
        real(pr), intent(out) :: coef_diag, rhs_bord

        real(pr) :: h_eff

        h_eff     = (lambda * h_conv) / (lambda + h_conv * d_k)
        coef_diag = epaisseur * l_k * h_eff
        rhs_bord  = coef_diag * T_env

    end subroutine contribution_convection_bord


    ! =========================================================================
    ! 3. CONVECTION SUR LES DEUX FACES DE LA PLAQUE (Haut + Bas)
    ! Issu du passage 3D -> 2D (terme de puits surfacique : 2 * h * A_i * (T - T_env))
    ! =========================================================================
    subroutine contribution_convection_faces(h_conv, aire_i, T_env, coef_diag, rhs_face)
        real(pr), intent(in)  :: h_conv, aire_i, T_env
        real(pr), intent(out) :: coef_diag, rhs_face

        coef_diag = 2.0_pr * h_conv * aire_i
        rhs_face  = coef_diag * T_env

    end subroutine contribution_convection_faces

end module boundary_conditions
