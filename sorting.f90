module sorting
    use precision
    use types_geometry
    implicit none

    integer, parameter :: i64 = selected_int_kind(18)

contains

    !> Ordonne les indices des points selon une courbe spatiale en Z (code de Morton 2D)
    !> afin que deux points successifs soient proches dans l'espace (accélère Walk).
    subroutine sort_points(points, nb_points, order)
        type(Point), intent(in) :: points(:)
        integer, intent(in)     :: nb_points
        integer, intent(out)    :: order(nb_points)

        integer(i64), allocatable :: cles(:), tmp_cles(:)
        integer, allocatable      :: tmp_order(:)
        real(pr) :: xmin, xmax, ymin, ymax, dx, dy
        integer  :: i, ix, iy
        integer, parameter :: N_GRILLE = 65535 ! 2^16 - 1 niveaux par axe

        if (nb_points <= 0) return

        do i = 1, nb_points
            order(i) = i
        end do
        if (nb_points == 1) return

        ! 1. Boîte englobante du nuage de points
        xmin = points(1)%x
        xmax = xmin
        ymin = points(1)%y
        ymax = ymin
        do i = 2, nb_points
            xmin = min(xmin, points(i)%x)
            xmax = max(xmax, points(i)%x)
            ymin = min(ymin, points(i)%y)
            ymax = max(ymax, points(i)%y)
        end do

        dx = xmax - xmin
        dy = ymax - ymin
        if (dx <= 0.0_pr) dx = 1.0_pr
        if (dy <= 0.0_pr) dy = 1.0_pr

        ! 2. Calcul de la clé spatiale de Morton (entrelacement des bits de ix et iy)
        allocate(cles(nb_points), tmp_cles(nb_points), tmp_order(nb_points))
        do i = 1, nb_points
            ix = int(((points(i)%x - xmin) / dx) * real(N_GRILLE, pr))
            iy = int(((points(i)%y - ymin) / dy) * real(N_GRILLE, pr))
            ix = max(0, min(N_GRILLE, ix))
            iy = max(0, min(N_GRILLE, iy))
            cles(i) = morton2d(ix, iy)
        end do

        ! 3. Tri fusion stable en O(N log N) selon la clé spatiale
        call tri_fusion(1, nb_points, order, cles, tmp_order, tmp_cles)

        deallocate(cles, tmp_cles, tmp_order)

    end subroutine sort_points


    !> Calcule l'indice de Morton 2D (Z-order) par entrelacement des 16 bits de ix et iy.
    pure function morton2d(ix, iy) result(code)
        integer, intent(in) :: ix, iy
        integer(i64) :: code, x, y
        integer :: b

        x = int(ix, i64)
        y = int(iy, i64)
        code = 0_i64
        do b = 0, 15
            code = ior(code, ishft(iand(x, 1_i64), 2 * b))
            code = ior(code, ishft(iand(y, 1_i64), 2 * b + 1))
            x = ishft(x, -1)
            y = ishft(y, -1)
        end do
    end function morton2d


    !> Tri fusion récursif sur le tableau d'indices order(:) guidé par cles(:).
    recursive subroutine tri_fusion(gauche, droite, order, cles, tmp_order, tmp_cles)
        integer, intent(in)         :: gauche, droite
        integer, intent(inout)      :: order(:)
        integer(i64), intent(inout) :: cles(:)
        integer, intent(inout)      :: tmp_order(:)
        integer(i64), intent(inout) :: tmp_cles(:)

        integer :: milieu, i, j, k

        if (gauche >= droite) return

        milieu = (gauche + droite) / 2
        call tri_fusion(gauche, milieu, order, cles, tmp_order, tmp_cles)
        call tri_fusion(milieu + 1, droite, order, cles, tmp_order, tmp_cles)

        i = gauche
        j = milieu + 1
        k = gauche

        do while (i <= milieu .and. j <= droite)
            if (cles(i) <= cles(j)) then
                tmp_cles(k)  = cles(i)
                tmp_order(k) = order(i)
                i = i + 1
            else
                tmp_cles(k)  = cles(j)
                tmp_order(k) = order(j)
                j = j + 1
            end if
            k = k + 1
        end do

        do while (i <= milieu)
            tmp_cles(k)  = cles(i)
            tmp_order(k) = order(i)
            i = i + 1
            k = k + 1
        end do

        do while (j <= droite)
            tmp_cles(k)  = cles(j)
            tmp_order(k) = order(j)
            j = j + 1
            k = k + 1
        end do

        cles(gauche:droite)  = tmp_cles(gauche:droite)
        order(gauche:droite) = tmp_order(gauche:droite)

    end subroutine tri_fusion

end module sorting
