module delaunay
    use precision
    use types_geometry
    use predicates
    use sorting
    use walk
    use cavity
    use delaunay_ball
    implicit none

    private
    public :: generer_triangulation_delaunay

contains

    !> Construit la triangulation de Delaunay 2D d'un nuage de points stocké dans maillage%points.
    !> Entrée  : maillage%points(1:nb_points) et maillage%nb_points renseignés.
    !> Sortie  : maillage%triangles(1:nb_triangles) contenant la triangulation active propre.
    subroutine generer_triangulation_delaunay(maillage)
        type(Mesh), intent(inout) :: maillage

        integer :: nb_points_reels, idx_super(3)
        integer :: k, idx_pt, tri_courant, tri_cible
        integer :: n_cavity, n_boundary
        integer, allocatable :: order(:)
        integer, allocatable :: cavity_tris(:)
        type(Edge), allocatable :: boundary_edges(:)

        nb_points_reels = maillage%nb_points
        if (nb_points_reels < 3) then
            print *, "Erreur (delaunay) : au moins 3 points sont requis."
            maillage%nb_triangles = 0
            return
        end if

        ! 1. Création du super-triangle englobant tous les points
        call initialiser_super_triangle(maillage, nb_points_reels, idx_super)
        tri_courant = 1

        ! 2. Tri des indices des points à insérer
        allocate(order(nb_points_reels))
        call sort_points(maillage%points(1:nb_points_reels), nb_points_reels, order)

        ! Allocation des tableaux de travail de taille confortable
        allocate(cavity_tris(2 * nb_points_reels + 10))
        allocate(boundary_edges(2 * nb_points_reels + 10))

        ! 3. Boucle d'insertion incrémentale (Bowyer-Watson)
        do k = 1, nb_points_reels
            idx_pt = order(k)

            ! Étape A : Localisation par marche (Walk)
            tri_cible = localiser_triangle(maillage, maillage%points(idx_pt), tri_courant)
            if (tri_cible == 0) then
                print *, "Erreur (delaunay) : echec de localisation pour le point ", idx_pt
                exit
            end if

            ! Étape B : Creusement de la cavité (Cavity)
            call construire_cavite(maillage, maillage%points(idx_pt), tri_cible, &
                                   cavity_tris, n_cavity, boundary_edges, n_boundary)

            ! Étape C : Reconnexion de la boule de Delaunay (DelaunayBall)
            call construire_boule_delaunay(maillage, idx_pt, cavity_tris, n_cavity, &
                                           boundary_edges, n_boundary, tri_courant)
        end do

        ! 4. Suppression des 3 sommets virtuels et des triangles incidents au super-triangle
        call nettoyer_super_triangle(maillage, nb_points_reels, idx_super)

        deallocate(order, cavity_tris, boundary_edges)

    end subroutine generer_triangulation_delaunay


    !> Ajoute 3 sommets virtuels formant un triangle géant autour du nuage de points
    !> et initialise le premier triangle actif (orienté dans le sens direct CCW).
    subroutine initialiser_super_triangle(maillage, nb_points_reels, idx_super)
        type(Mesh), intent(inout) :: maillage
        integer, intent(in)       :: nb_points_reels
        integer, intent(out)      :: idx_super(3)

        real(pr) :: xmin, xmax, ymin, ymax, dx, dy, dmax, xmid, ymid
        type(Point), allocatable :: pts_temp(:)
        integer :: i

        xmin = maillage%points(1)%x
        xmax = xmin
        ymin = maillage%points(1)%y
        ymax = ymin

        do i = 2, nb_points_reels
            xmin = min(xmin, maillage%points(i)%x)
            xmax = max(xmax, maillage%points(i)%x)
            ymin = min(ymin, maillage%points(i)%y)
            ymax = max(ymax, maillage%points(i)%y)
        end do

        dx = xmax - xmin
        dy = ymax - ymin
        dmax = max(dx, dy)
        if (dmax <= 0.0_pr) dmax = 1.0_pr

        xmid = 0.5_pr * (xmin + xmax)
        ymid = 0.5_pr * (ymin + ymax)

        ! Agrandissement du tableau de points pour loger les 3 sommets du super-triangle
        allocate(pts_temp(nb_points_reels + 3))
        pts_temp(1:nb_points_reels) = maillage%points(1:nb_points_reels)
        call move_alloc(pts_temp, maillage%points)

        idx_super = (/ nb_points_reels + 1, nb_points_reels + 2, nb_points_reels + 3 /)
        maillage%nb_points = nb_points_reels + 3

        ! Coordonnées très larges (facteur 50) pour éviter tout effet de bord sur incircle
        maillage%points(idx_super(1)) = Point(xmid - 50.0_pr * dmax, ymid - 20.0_pr * dmax)
        maillage%points(idx_super(2)) = Point(xmid + 50.0_pr * dmax, ymid - 20.0_pr * dmax)
        maillage%points(idx_super(3)) = Point(xmid,                  ymid + 50.0_pr * dmax)

        ! Allocation initiale du tableau de triangles (environ 2*N + 5 en 2D)
        if (allocated(maillage%triangles)) deallocate(maillage%triangles)
        allocate(maillage%triangles(2 * nb_points_reels + 16))

        maillage%nb_triangles = 1
        maillage%triangles(1)%vertex   = idx_super
        maillage%triangles(1)%neighbor = 0
        maillage%triangles(1)%active   = .true.

    end subroutine initialiser_super_triangle


    !> Désactive les triangles touchant le super-triangle, met à jour les voisins de bord (= 0)
    !> et compacte le tableau maillage%triangles pour ne garder que les triangles actifs.
    subroutine nettoyer_super_triangle(maillage, nb_points_reels, idx_super)
        type(Mesh), intent(inout) :: maillage
        integer, intent(in)       :: nb_points_reels
        integer, intent(in)       :: idx_super(3)

        integer, allocatable :: nouvel_indice(:)
        type(Triangle), allocatable :: tris_propres(:)
        type(Point), allocatable :: pts_propres(:)
        integer :: t, j, v, nb_actifs, voisin

        allocate(nouvel_indice(maillage%nb_triangles))
        nouvel_indice = 0
        nb_actifs = 0

        ! 1. Identification des triangles strictement intérieurs au domaine réel
        do t = 1, maillage%nb_triangles
            if (.not. maillage%triangles(t)%active) cycle

            if (any(maillage%triangles(t)%vertex == idx_super(1)) .or. &
                any(maillage%triangles(t)%vertex == idx_super(2)) .or. &
                any(maillage%triangles(t)%vertex == idx_super(3))) then
                maillage%triangles(t)%active = .false.
            else
                nb_actifs = nb_actifs + 1
                nouvel_indice(t) = nb_actifs
            end if
        end do

        ! 2. Compactage des triangles actifs et renumérotation des voisins
        allocate(tris_propres(max(1, nb_actifs)))
        do t = 1, maillage%nb_triangles
            if (nouvel_indice(t) > 0) then
                tris_propres(nouvel_indice(t)) = maillage%triangles(t)
                do j = 1, 3
                    voisin = tris_propres(nouvel_indice(t))%neighbor(j)
                    if (voisin > 0) then
                        tris_propres(nouvel_indice(t))%neighbor(j) = nouvel_indice(voisin)
                    end if
                end do
            end if
        end do

        call move_alloc(tris_propres, maillage%triangles)
        maillage%nb_triangles = nb_actifs

        ! 3. Retrait des 3 sommets virtuels du tableau maillage%points
        allocate(pts_propres(nb_points_reels))
        pts_propres(1:nb_points_reels) = maillage%points(1:nb_points_reels)
        call move_alloc(pts_propres, maillage%points)
        maillage%nb_points = nb_points_reels

        deallocate(nouvel_indice)

    end subroutine nettoyer_super_triangle




    test test
end module delaunay
