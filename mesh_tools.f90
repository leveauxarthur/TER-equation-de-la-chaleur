module mesh_tools
    use precision
    use types_geometry
    use predicates
    use delaunay
    implicit none

contains

    !> Génère un nuage de points dans un hexagone régulier centré en (0,0) de rayon R_hex.
    !> n_sub : nombre de subdivisions par côté de l'hexagone (ex: 10 à 30).
    subroutine generer_nuage_hexagone(maillage, R_hex, n_sub)
        type(Mesh), intent(inout) :: maillage
        real(pr), intent(in)      :: R_hex
        integer, intent(in)       :: n_sub

        type(Point), allocatable :: pts_temp(:)
        real(pr) :: sommets_hex(6, 2), alpha, x, y, dx, dy, marge, bruit_x, bruit_y
        integer  :: k, j, ix, iy, nx_grille, ny_grille, nb_pts, cap

        if (allocated(maillage%points)) deallocate(maillage%points)
        if (allocated(maillage%triangles)) deallocate(maillage%triangles)

        cap = 6 * n_sub + 4 * n_sub * n_sub + 32
        allocate(pts_temp(cap))
        nb_pts = 0

        ! 1. Les 6 sommets de l'hexagone régulier
        do k = 1, 6
            alpha = real(k - 1, pr) * PI / 3.0_pr
            sommets_hex(k, 1) = R_hex * cos(alpha)
            sommets_hex(k, 2) = R_hex * sin(alpha)
        end do

        ! 2. Discrétisation du contour extérieur (6 côtés)
        do k = 1, 6
            j = mod(k, 6) + 1
            do ix = 0, n_sub - 1
                alpha = real(ix, pr) / real(n_sub, pr)
                nb_pts = nb_pts + 1
                pts_temp(nb_pts)%x = (1.0_pr - alpha) * sommets_hex(k, 1) + alpha * sommets_hex(j, 1)
                pts_temp(nb_pts)%y = (1.0_pr - alpha) * sommets_hex(k, 2) + alpha * sommets_hex(j, 2)
            end do
        end do

        ! 3. Remplissage intérieur par grille triangulaire/cartésienne filtrée
        dx = R_hex / real(n_sub, pr)
        dy = dx * sqrt(3.0_pr) * 0.5_pr
        marge = 0.45_pr * dx

        nx_grille = int(R_hex / dx) + 1
        ny_grille = int(R_hex / dy) + 1

        do iy = -ny_grille, ny_grille
            y = real(iy, pr) * dy
            do ix = -nx_grille, nx_grille
                x = real(ix, pr) * dx
                ! Décalage d'un demi-pas une ligne sur deux (pavé quasi équilatéral)
                if (mod(abs(iy), 2) == 1) x = x + 0.5_pr * dx

                ! Légère perturbation déterministe (1%) pour éviter les cas cocirculaires dégénérés
                bruit_x = 0.01_pr * dx * sin(12.9898_pr * real(ix, pr) + 78.233_pr * real(iy, pr))
                bruit_y = 0.01_pr * dy * cos(45.1640_pr * real(ix, pr) + 94.673_pr * real(iy, pr))
                x = x + bruit_x
                y = y + bruit_y

                if (est_dans_hexagone(x, y, R_hex, marge)) then
                    nb_pts = nb_pts + 1
                    if (nb_pts > size(pts_temp)) call agrandir_points(pts_temp, 2 * size(pts_temp))
                    pts_temp(nb_pts) = Point(x, y)
                end if
            end do
        end do

        allocate(maillage%points(nb_pts))
        maillage%points(1:nb_pts) = pts_temp(1:nb_pts)
        maillage%nb_points = nb_pts
        maillage%nb_triangles = 0

        deallocate(pts_temp)

    end subroutine generer_nuage_hexagone


    !> Teste si le point (x, y) est strictement à l'intérieur de l'hexagone régulier
    !> à une distance au moins égale à 'marge' des 6 bords.
    pure logical function est_dans_hexagone(x, y, R_hex, marge)
        real(pr), intent(in) :: x, y, R_hex, marge
        real(pr) :: apotheme, s3_2

        ! Apothème de l'hexagone régulier = R_hex * sqrt(3)/2
        s3_2 = sqrt(3.0_pr) * 0.5_pr
        apotheme = R_hex * s3_2 - marge

        est_dans_hexagone = (abs(y) < apotheme) .and. &
                            (abs(s3_2 * x + 0.5_pr * y) < apotheme) .and. &
                            (abs(s3_2 * x - 0.5_pr * y) < apotheme)
    end function est_dans_hexagone


    !> Repère les mailles de Voronoï (sommets de Delaunay) situées dans la résistance carrée
    !> centrée en (0, 0) de côté L_res.
    subroutine tagger_resistance(maillage, L_res, dans_resistance)
        type(Mesh), intent(in) :: maillage
        real(pr), intent(in)   :: L_res
        logical, allocatable, intent(out) :: dans_resistance(:)
        real(pr) :: demi_cote
        integer  :: i

        demi_cote = 0.5_pr * L_res
        if (allocated(dans_resistance)) deallocate(dans_resistance)
        allocate(dans_resistance(maillage%nb_points))

        do i = 1, maillage%nb_points
            dans_resistance(i) = (abs(maillage%points(i)%x) <= demi_cote) .and. &
                                 (abs(maillage%points(i)%y) <= demi_cote)
        end do
    end subroutine tagger_resistance


    !> Calcule le centre du cercle circonscrit d'un triangle (a, b, c).
    pure function calculer_circoncentre(a, b, c) result(cc)
        type(Point), intent(in) :: a, b, c
        type(Point) :: cc
        real(pr) :: d, a2, b2, c2

        d = 2.0_pr * (a%x * (b%y - c%y) + b%x * (c%y - a%y) + c%x * (a%y - b%y))
        if (abs(d) < 1.0e-14_pr) then
            cc%x = (a%x + b%x + c%x) / 3.0_pr
            cc%y = (a%y + b%y + c%y) / 3.0_pr
            return
        end if

        a2 = a%x * a%x + a%y * a%y
        b2 = b%x * b%x + b%y * b%y
        c2 = c%x * c%x + c%y * c%y

        cc%x = (a2 * (b%y - c%y) + b2 * (c%y - a%y) + c2 * (a%y - b%y)) / d
        cc%y = (a2 * (c%x - b%x) + b2 * (a%x - c%x) + c2 * (b%x - a%x)) / d
    end function calculer_circoncentre


    !> Construit le maillage dual de Voronoï à partir de la triangulation de Delaunay.
    !> Remplit tous les tableaux nécessaires au solveur VF (main.f90) et à la sortie VTK (output.f90).
    subroutine construire_voronoi(maillage, nb_mailles, nb_aretes, l_arete, d_arete, &
                                  aire_maille, maille_arete, coord_noeud, noeud_maille)
        type(Mesh), intent(in)             :: maillage
        integer, intent(out)               :: nb_mailles, nb_aretes
        real(pr), allocatable, intent(out) :: l_arete(:), d_arete(:), aire_maille(:)
        integer, allocatable, intent(out)  :: maille_arete(:,:)
        real(pr), allocatable, intent(out) :: coord_noeud(:,:)
        integer, allocatable, intent(out)  :: noeud_maille(:,:)

        integer :: n_pts, n_tris, t, e, i, k, s1, s2, voisin
        integer :: nb_noeuds_voro, max_sommets_poly, n_poly
        integer :: tri_depart, tri_curr, tri_next, idx_local, s_opp
        integer, allocatable :: id_noeud_milieu(:,:), tri_incident_point(:), poly_temp(:)
        logical, allocatable :: est_point_bord(:)
        type(Point) :: cc, p1, p2

        n_pts  = maillage%nb_points
        n_tris = maillage%nb_triangles
        nb_mailles = n_pts

        ! 1. Comptage des arêtes de Voronoï et des nœuds de Voronoï
        ! - Chaque triangle t fournit 1 circoncentre (indices 1 .. n_tris)
        ! - Chaque arête de bord de Delaunay fournit 1 point milieu (indices n_tris+1 ..)
        ! - Chaque sommet de bord de Delaunay est aussi un sommet du polygone tronqué
        allocate(id_noeud_milieu(3, n_tris))
        allocate(est_point_bord(n_pts))
        allocate(tri_incident_point(n_pts))
        id_noeud_milieu = 0
        est_point_bord = .false.
        tri_incident_point = 0

        nb_noeuds_voro = n_tris
        nb_aretes = 0

        do t = 1, n_tris
            do e = 1, 3
                tri_incident_point(maillage%triangles(t)%vertex(e)) = t
                voisin = maillage%triangles(t)%neighbor(e)
                call arete_locale_ccw(maillage%triangles(t), e, s1, s2)

                if (voisin == 0) then
                    ! Arête frontière de Delaunay -> génère 1 nœud milieu et 2 demi-arêtes de bord VF
                    nb_noeuds_voro = nb_noeuds_voro + 1
                    id_noeud_milieu(e, t) = nb_noeuds_voro
                    est_point_bord(s1) = .true.
                    est_point_bord(s2) = .true.
                    nb_aretes = nb_aretes + 2
                else if (voisin > t) then
                    ! Arête interne de Delaunay (comptée une seule fois) -> 1 arête interne VF
                    nb_aretes = nb_aretes + 1
                end if
            end do
        end do

        ! Réservation des nœuds correspondant aux sommets de bord de la plaque
        allocate(coord_noeud(nb_noeuds_voro + count(est_point_bord), 2))
        coord_noeud = 0.0_pr

        ! 2. Calcul des coordonnées des circoncentres (nœuds 1 .. n_tris)
        do t = 1, n_tris
            cc = calculer_circoncentre(maillage%points(maillage%triangles(t)%vertex(1)), &
                                       maillage%points(maillage%triangles(t)%vertex(2)), &
                                       maillage%points(maillage%triangles(t)%vertex(3)))
            coord_noeud(t, 1) = cc%x
            coord_noeud(t, 2) = cc%y
        end do

        ! 3. Construction des arêtes de Voronoï (maille_arete, l_arete, d_arete)
        allocate(maille_arete(nb_aretes, 2), l_arete(nb_aretes), d_arete(nb_aretes))
        k = 0
        do t = 1, n_tris
            do e = 1, 3
                voisin = maillage%triangles(t)%neighbor(e)
                call arete_locale_ccw(maillage%triangles(t), e, s1, s2)
                p1 = maillage%points(s1)
                p2 = maillage%points(s2)

                if (voisin == 0) then
                    ! Coordonnées du milieu de l'arête frontière
                    cc%x = 0.5_pr * (p1%x + p2%x)
                    cc%y = 0.5_pr * (p1%y + p2%y)
                    coord_noeud(id_noeud_milieu(e, t), 1) = cc%x
                    coord_noeud(id_noeud_milieu(e, t), 2) = cc%y

                    ! Demi-arête de bord associée à la cellule s1
                    k = k + 1
                    maille_arete(k, :) = (/ s1, 0 /)
                    l_arete(k) = 0.5_pr * hypot(p2%x - p1%x, p2%y - p1%y)
                    d_arete(k) = l_arete(k)

                    ! Demi-arête de bord associée à la cellule s2
                    k = k + 1
                    maille_arete(k, :) = (/ s2, 0 /)
                    l_arete(k) = 0.5_pr * hypot(p2%x - p1%x, p2%y - p1%y)
                    d_arete(k) = l_arete(k)

                else if (voisin > t) then
                    k = k + 1
                    maille_arete(k, :) = (/ s1, s2 /)
                    l_arete(k) = hypot(coord_noeud(voisin, 1) - coord_noeud(t, 1), &
                                       coord_noeud(voisin, 2) - coord_noeud(t, 2))
                    d_arete(k) = hypot(p2%x - p1%x, p2%y - p1%y)
                end if
            end do
        end do

        ! 4. Reconstruction des polygones de Voronoï (ordre CCW) et calcul des aires
        max_sommets_poly = 24
        allocate(noeud_maille(nb_mailles, max_sommets_poly))
        allocate(aire_maille(nb_mailles))
        allocate(poly_temp(max_sommets_poly))
        noeud_maille = 0
        aire_maille = 0.0_pr

        do i = 1, n_pts
            n_poly = 0
            poly_temp = 0

            if (est_point_bord(i)) then
                ! Sommet de bord : on ajoute le point P_i lui-même, le milieu sortant,
                ! tous les circoncentres autour de P_i dans le sens direct, puis le milieu entrant.
                nb_noeuds_voro = nb_noeuds_voro + 1
                coord_noeud(nb_noeuds_voro, 1) = maillage%points(i)%x
                coord_noeud(nb_noeuds_voro, 2) = maillage%points(i)%y

                n_poly = n_poly + 1
                poly_temp(n_poly) = nb_noeuds_voro

                ! Recherche du triangle portant l'arête de bord sortante (i -> s2)
                tri_depart = trouver_tri_bord_sortant(maillage, i, e)
                n_poly = n_poly + 1
                poly_temp(n_poly) = id_noeud_milieu(e, tri_depart)

                tri_curr = tri_depart
                do
                    n_poly = n_poly + 1
                    if (n_poly > max_sommets_poly) exit
                    poly_temp(n_poly) = tri_curr

                    ! On tourne autour de i en traversant l'arête incidente suivante dans le sens direct
                    idx_local = indice_local_sommet(maillage%triangles(tri_curr), i)
                    e = mod(idx_local, 3) + 1 ! Arête opposée au sommet suivant de i
                    tri_next = maillage%triangles(tri_curr)%neighbor(e)

                    if (tri_next == 0) then
                        ! On a atteint l'arête de bord entrante (s1 -> i)
                        n_poly = n_poly + 1
                        if (n_poly <= max_sommets_poly) poly_temp(n_poly) = id_noeud_milieu(e, tri_curr)
                        exit
                    end if
                    tri_curr = tri_next
                end do
            else
                ! Sommet intérieur : boucle fermée sur les circoncentres des triangles incidents
                tri_depart = tri_incident_point(i)
                tri_curr = tri_depart
                do
                    n_poly = n_poly + 1
                    if (n_poly > max_sommets_poly) exit
                    poly_temp(n_poly) = tri_curr

                    idx_local = indice_local_sommet(maillage%triangles(tri_curr), i)
                    e = mod(idx_local, 3) + 1
                    tri_curr = maillage%triangles(tri_curr)%neighbor(e)
                    if (tri_curr == tri_depart .or. tri_curr == 0) exit
                end do
            end if

            s_opp = min(n_poly, max_sommets_poly)
            noeud_maille(i, 1:s_opp) = poly_temp(1:s_opp)
            aire_maille(i) = calculer_aire_polygone(coord_noeud, poly_temp(1:s_opp), s_opp)
        end do

        deallocate(id_noeud_milieu, est_point_bord, tri_incident_point, poly_temp)

    end subroutine construire_voronoi


    !> Régularisation de Lloyd : déplace les points intérieurs vers le centre de gravité
    !> de leur cellule de Voronoï et reconstruit la triangulation de Delaunay.
    subroutine regulariser_lloyd(maillage, nb_iter)
        type(Mesh), intent(inout) :: maillage
        integer, intent(in)       :: nb_iter

        integer :: iter, i, k, n_som, idx_n
        integer :: nb_mailles, nb_aretes
        real(pr), allocatable :: l_arete(:), d_arete(:), aire_maille(:)
        real(pr), allocatable :: coord_noeud(:,:)
        integer, allocatable  :: maille_arete(:,:), noeud_maille(:,:)
        logical, allocatable  :: point_fixe(:)
        real(pr) :: cx, cy, aire_loc, cross

        allocate(point_fixe(maillage%nb_points))

        do iter = 1, nb_iter
            call construire_voronoi(maillage, nb_mailles, nb_aretes, l_arete, d_arete, &
                                    aire_maille, maille_arete, coord_noeud, noeud_maille)

            ! Les points du contour de l'hexagone (ceux ayant une arête de bord) restent fixes
            point_fixe = .false.
            do k = 1, nb_aretes
                if (maille_arete(k, 2) == 0) point_fixe(maille_arete(k, 1)) = .true.
            end do

            do i = 1, maillage%nb_points
                if (point_fixe(i)) cycle
                n_som = count(noeud_maille(i, :) /= 0)
                if (n_som < 3) cycle

                cx = 0.0_pr
                cy = 0.0_pr
                aire_loc = 0.0_pr
                do k = 1, n_som
                    idx_n = noeud_maille(i, k)
                    s_next: block
                        integer :: idx_n2
                        idx_n2 = noeud_maille(i, mod(k, n_som) + 1)
                        cross = coord_noeud(idx_n, 1) * coord_noeud(idx_n2, 2) - &
                                coord_noeud(idx_n2, 1) * coord_noeud(idx_n, 2)
                        aire_loc = aire_loc + cross
                        cx = cx + (coord_noeud(idx_n, 1) + coord_noeud(idx_n2, 1)) * cross
                        cy = cy + (coord_noeud(idx_n, 2) + coord_noeud(idx_n2, 2)) * cross
                    end block s_next
                end do

                if (abs(aire_loc) > 1.0e-14_pr) then
                    maillage%points(i)%x = cx / (3.0_pr * aire_loc)
                    maillage%points(i)%y = cy / (3.0_pr * aire_loc)
                end if
            end do

            deallocate(l_arete, d_arete, aire_maille, maille_arete, coord_noeud, noeud_maille)
            call generer_triangulation_delaunay(maillage)
        end do

        deallocate(point_fixe)

    end subroutine regulariser_lloyd


    ! ======================== ROUTINES AUXILIAIRES ========================

    pure subroutine arete_locale_ccw(tri, num_arete, s1, s2)
        type(Triangle), intent(in) :: tri
        integer, intent(in)        :: num_arete
        integer, intent(out)       :: s1, s2

        select case (num_arete)
        case (1)
            s1 = tri%vertex(2) ; s2 = tri%vertex(3)
        case (2)
            s1 = tri%vertex(3) ; s2 = tri%vertex(1)
        case default
            s1 = tri%vertex(1) ; s2 = tri%vertex(2)
        end select
    end subroutine arete_locale_ccw


    pure integer function indice_local_sommet(tri, sommet_global)
        type(Triangle), intent(in) :: tri
        integer, intent(in)        :: sommet_global
        integer :: j
        indice_local_sommet = 0
        do j = 1, 3
            if (tri%vertex(j) == sommet_global) then
                indice_local_sommet = j
                return
            end if
        end do
    end function indice_local_sommet


    integer function trouver_tri_bord_sortant(maillage, sommet_i, arete_out)
        type(Mesh), intent(in) :: maillage
        integer, intent(in)    :: sommet_i
        integer, intent(out)   :: arete_out
        integer :: t, e, s1, s2

        trouver_tri_bord_sortant = 0
        arete_out = 0
        do t = 1, maillage%nb_triangles
            do e = 1, 3
                if (maillage%triangles(t)%neighbor(e) == 0) then
                    call arete_locale_ccw(maillage%triangles(t), e, s1, s2)
                    if (s1 == sommet_i) then
                        trouver_tri_bord_sortant = t
                        arete_out = e
                        return
                    end if
                end if
            end do
        end do
    end function trouver_tri_bord_sortant


    pure real(pr) function calculer_aire_polygone(coord_noeud, liste_noeuds, n)
        real(pr), intent(in) :: coord_noeud(:,:)
        integer, intent(in)  :: liste_noeuds(:)
        integer, intent(in)  :: n
        integer :: k, i1, i2
        real(pr) :: somme

        somme = 0.0_pr
        do k = 1, n
            i1 = liste_noeuds(k)
            i2 = liste_noeuds(mod(k, n) + 1)
            somme = somme + (coord_noeud(i1, 1) * coord_noeud(i2, 2) - &
                             coord_noeud(i2, 1) * coord_noeud(i1, 2))
        end do
        calculer_aire_polygone = 0.5_pr * abs(somme)
    end function calculer_aire_polygone


    subroutine agrandir_points(tab, nouvelle_taille)
        type(Point), allocatable, intent(inout) :: tab(:)
        integer, intent(in) :: nouvelle_taille
        type(Point), allocatable :: tmp(:)
        integer :: n

        n = size(tab)
        allocate(tmp(nouvelle_taille))
        tmp(1:n) = tab(1:n)
        call move_alloc(tmp, tab)
    end subroutine agrandir_points

end module mesh_tools
