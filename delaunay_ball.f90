module delaunay_ball
    use precision
    use types_geometry
    use predicates
    implicit none

    private
    public :: construire_boule_delaunay

contains

    !> Reconstruit la triangulation en reliant le nouveau sommet idx_point_nouveau
    !> aux arêtes frontières de la cavité, puis met à jour toutes les adjacences.
    subroutine construire_boule_delaunay(maillage, idx_point_nouveau, cavity_tris, &
                                         n_cavity, boundary_edges, n_boundary, tri_dernier)
        type(Mesh), intent(inout)      :: maillage
        integer, intent(in)            :: idx_point_nouveau
        integer, intent(in)            :: cavity_tris(:)
        integer, intent(in)            :: n_cavity
        type(Edge), intent(in)         :: boundary_edges(:)
        integer, intent(in)            :: n_boundary
        integer, intent(out)           :: tri_dernier

        integer, allocatable :: nouveaux_tris(:)
        integer, allocatable :: tri_depart_sommet(:)
        integer :: k, idx_tri, s1, s2, tmp, tri_ext, arete_ext
        integer :: nb_tris_requis, tri_voisin_suivant
        type(Point) :: p_new, p1, p2

        if (n_boundary <= 0) then
            tri_dernier = 0
            return
        end if

        allocate(nouveaux_tris(n_boundary))
        allocate(tri_depart_sommet(maillage%nb_points))
        tri_depart_sommet = 0

        ! 1. Désactivation des anciens triangles de la cavité
        do k = 1, n_cavity
            idx_tri = cavity_tris(k)
            maillage%triangles(idx_tri)%active = .false.
            maillage%triangles(idx_tri)%neighbor = 0
        end do

        ! 2. Vérification de la capacité du tableau maillage%triangles
        nb_tris_requis = maillage%nb_triangles + max(0, n_boundary - n_cavity)
        call assurer_capacite_triangles(maillage, nb_tris_requis)

        p_new = maillage%points(idx_point_nouveau)

        ! 3. Création des nouveaux triangles et reconnexion externe
        do k = 1, n_boundary
            ! Recyclage des emplacements libérés par la cavité, puis ajout en fin de tableau
            if (k <= n_cavity) then
                idx_tri = cavity_tris(k)
            else
                maillage%nb_triangles = maillage%nb_triangles + 1
                idx_tri = maillage%nb_triangles
            end if
            nouveaux_tris(k) = idx_tri

            s1 = boundary_edges(k)%vertex(1)
            s2 = boundary_edges(k)%vertex(2)
            tri_ext = boundary_edges(k)%outside_triangle

            ! Garantie de l'orientation trigonométrique directe (orient2d > 0)
            p1 = maillage%points(s1)
            p2 = maillage%points(s2)
            if (orient2d(p_new, p1, p2) < 0.0_pr) then
                tmp = s1
                s1 = s2
                s2 = tmp
            end if

            ! Convention : vertex(1) = p_new -> arête locale 1 = (s1, s2) = bord de cavité
            maillage%triangles(idx_tri)%vertex(1) = idx_point_nouveau
            maillage%triangles(idx_tri)%vertex(2) = s1
            maillage%triangles(idx_tri)%vertex(3) = s2
            maillage%triangles(idx_tri)%neighbor   = 0
            maillage%triangles(idx_tri)%active     = .true.

            ! Reconnexion avec le triangle survivant à l'extérieur de la cavité
            maillage%triangles(idx_tri)%neighbor(1) = tri_ext
            if (tri_ext > 0) then
                arete_ext = trouver_arete_partagee(maillage%triangles(tri_ext), s1, s2)
                if (arete_ext > 0) then
                    maillage%triangles(tri_ext)%neighbor(arete_ext) = idx_tri
                end if
            end if

            ! Mémorise que ce triangle quitte le sommet s1 (arête sortante p_new -> s1)
            tri_depart_sommet(s1) = idx_tri
        end do

        ! 4. Reconnexion interne en O(n_boundary) entre les triangles de la boule
        do k = 1, n_boundary
            idx_tri = nouveaux_tris(k)
            s2 = maillage%triangles(idx_tri)%vertex(3)

            ! L'arête locale 2 (opposée à s1) relie s2 à p_new :
            ! elle est partagée avec le triangle dont le vertex(2) vaut s2
            tri_voisin_suivant = tri_depart_sommet(s2)
            if (tri_voisin_suivant > 0) then
                maillage%triangles(idx_tri)%neighbor(2) = tri_voisin_suivant
                maillage%triangles(tri_voisin_suivant)%neighbor(3) = idx_tri
            end if
        end do

        ! Renvoie un triangle de la boule comme point de départ du prochain Walk
        tri_dernier = nouveaux_tris(n_boundary)

        deallocate(nouveaux_tris)
        deallocate(tri_depart_sommet)

    end subroutine construire_boule_delaunay


    !> Retourne l'indice local (1..3) de l'arête d'un triangle reliant les sommets sa et sb,
    !> ou 0 si l'arête n'appartient pas au triangle.
    pure function trouver_arete_partagee(tri, sa, sb) result(num_arete)
        type(Triangle), intent(in) :: tri
        integer, intent(in)        :: sa, sb
        integer                    :: num_arete

        ! Arête 1 opposée au sommet 1 -> sommets (2, 3)
        if ((tri%vertex(2) == sa .and. tri%vertex(3) == sb) .or. &
            (tri%vertex(2) == sb .and. tri%vertex(3) == sa)) then
            num_arete = 1
        ! Arête 2 opposée au sommet 2 -> sommets (3, 1)
        else if ((tri%vertex(3) == sa .and. tri%vertex(1) == sb) .or. &
                 (tri%vertex(3) == sb .and. tri%vertex(1) == sa)) then
            num_arete = 2
        ! Arête 3 opposée au sommet 3 -> sommets (1, 2)
        else if ((tri%vertex(1) == sa .and. tri%vertex(2) == sb) .or. &
                 (tri%vertex(1) == sb .and. tri%vertex(2) == sa)) then
            num_arete = 3
        else
            num_arete = 0
        end if
    end function trouver_arete_partagee


    !> Agrandit dynamiquement le tableau maillage%triangles si besoin (facteur 2).
    subroutine assurer_capacite_triangles(maillage, capacite_min)
        type(Mesh), intent(inout) :: maillage
        integer, intent(in)       :: capacite_min
        type(Triangle), allocatable :: temp(:)
        integer :: taille_actuelle, nouvelle_taille

        if (.not. allocated(maillage%triangles)) then
            allocate(maillage%triangles(max(16, capacite_min)))
            return
        end if

        taille_actuelle = size(maillage%triangles)
        if (taille_actuelle < capacite_min) then
            nouvelle_taille = max(capacite_min, 2 * taille_actuelle)
            allocate(temp(nouvelle_taille))
            temp(1:taille_actuelle) = maillage%triangles(1:taille_actuelle)
            call move_alloc(temp, maillage%triangles)
        end if
    end subroutine assurer_capacite_triangles

end module delaunay_ball
