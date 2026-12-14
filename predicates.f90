module predicates
    use precision
    use types_geometry
    implicit none

    private
    public :: orient2d, incircle

contains

    !> Prédicat d'orientation 2D :
    !>   > 0 si c est à gauche de l'arête orientée (a -> b) (sens direct CCW),
    !>   < 0 si c est à droite,
    !>   = 0 si a, b et c sont alignés.
    pure function orient2d(a, b, c) result(det)
        type(Point), intent(in) :: a, b, c
        real(pr)                :: det

        det = (b%x - a%x) * (c%y - a%y) - (b%y - a%y) * (c%x - a%x)
    end function orient2d


    !> Prédicat dans le cercle circonscrit en 2D (déterminant 3x3 translaté en d).
    !> Pour un triangle (a, b, c) orienté dans le sens direct (orient2d > 0) :
    !>   > 0 si d est strictement à l'intérieur du cercle circonscrit,
    !>   < 0 s'il est à l'extérieur,
    !>   = 0 si les quatre points sont cocycliques.
    pure function incircle(a, b, c, d) result(det)
        type(Point), intent(in) :: a, b, c, d
        real(pr)                :: det
        real(pr)                :: ax, ay, bx, by, cx, cy

        ax = a%x - d%x
        ay = a%y - d%y
        bx = b%x - d%x
        by = b%y - d%y
        cx = c%x - d%x
        cy = c%y - d%y

        det = (ax * ax + ay * ay) * (bx * cy - by * cx) &
            - (bx * bx + by * by) * (ax * cy - ay * cx) &
            + (cx * cx + cy * cy) * (ax * by - ay * bx)
    end function incircle

end module predicates
