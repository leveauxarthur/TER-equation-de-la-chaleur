module thermal_solver
    use precision
    implicit none

contains

    !> Résout le système linéaire symétrique défini positif A * x = b au format CSR
    !> par la méthode du Gradient Conjugué Préconditionné (Jacobi diagonal).
    !> Convention CSR : la diagonale de la ligne i est stockée en val(row_ptr(i)).
    subroutine solveur_gradient_conjugue(nnz, nb_mailles, val, col_ind, row_ptr, b, x, &
                                         tol_opt, max_iter_opt, nb_iter_out)
        integer, intent(in)     :: nnz, nb_mailles
        real(pr), intent(in)    :: val(nnz)
        integer, intent(in)     :: col_ind(nnz)
        integer, intent(in)     :: row_ptr(nb_mailles + 1)
        real(pr), intent(in)    :: b(nb_mailles)
        real(pr), intent(inout) :: x(nb_mailles)
        real(pr), intent(in), optional :: tol_opt
        integer, intent(in), optional  :: max_iter_opt
        integer, intent(out), optional :: nb_iter_out

        real(pr), allocatable :: r(:), z(:), p(:), Ap(:)
        real(pr) :: tol, norme_b, norme_r, rz_old, rz_new, pAp, alpha, beta, diag
        integer  :: max_iter, iter, i

        tol = 1.0e-10_pr
        if (present(tol_opt)) tol = tol_opt

        max_iter = max(1000, 2 * nb_mailles)
        if (present(max_iter_opt)) max_iter = max_iter_opt

        allocate(r(nb_mailles), z(nb_mailles), p(nb_mailles), Ap(nb_mailles))

        ! 1. Calcul du résidu initial r = b - A * x
        call produit_matvec_csr(nnz, nb_mailles, val, col_ind, row_ptr, x, Ap)
        r = b - Ap

        norme_b = sqrt(dot_product(b, b))
        if (norme_b < 1.0e-15_pr) norme_b = 1.0_pr

        norme_r = sqrt(dot_product(r, r))
        if (norme_r / norme_b <= tol) then
            if (present(nb_iter_out)) nb_iter_out = 0
            deallocate(r, z, p, Ap)
            return
        end if

        ! 2. Préconditionnement diagonal initial : z = M^(-1) * r
        do i = 1, nb_mailles
            diag = val(row_ptr(i))
            if (abs(diag) > 1.0e-15_pr) then
                z(i) = r(i) / diag
            else
                z(i) = r(i)
            end if
        end do

        p = z
        rz_old = dot_product(r, z)

        ! 3. Boucle principale du Gradient Conjugué
        do iter = 1, max_iter
            call produit_matvec_csr(nnz, nb_mailles, val, col_ind, row_ptr, p, Ap)

            pAp = dot_product(p, Ap)
            if (pAp <= 0.0_pr) then
                print *, "Attention (thermal_solver) : matrice non definie positive (pAp <= 0)."
                exit
            end if

            alpha = rz_old / pAp
            x = x + alpha * p
            r = r - alpha * Ap

            norme_r = sqrt(dot_product(r, r))
            if (norme_r / norme_b <= tol) then
                if (present(nb_iter_out)) nb_iter_out = iter
                deallocate(r, z, p, Ap)
                return
            end if

            ! Application du préconditionneur diagonal
            do i = 1, nb_mailles
                diag = val(row_ptr(i))
                if (abs(diag) > 1.0e-15_pr) then
                    z(i) = r(i) / diag
                else
                    z(i) = r(i)
                end if
            end do

            rz_new = dot_product(r, z)
            beta = rz_new / rz_old
            p = z + beta * p
            rz_old = rz_new
        end do

        print *, "Attention (thermal_solver) : non-convergence apres ", max_iter, &
                 " iterations (residu relatif = ", norme_r / norme_b, ")"
        if (present(nb_iter_out)) nb_iter_out = max_iter

        deallocate(r, z, p, Ap)

    end subroutine solveur_gradient_conjugue


    !> Produit matrice-vecteur creux y = A * x au format CSR
    subroutine produit_matvec_csr(nnz, nb_mailles, val, col_ind, row_ptr, x, y)
        integer, intent(in)   :: nnz, nb_mailles
        real(pr), intent(in)  :: val(nnz)
        integer, intent(in)   :: col_ind(nnz)
        integer, intent(in)   :: row_ptr(nb_mailles + 1)
        real(pr), intent(in)  :: x(nb_mailles)
        real(pr), intent(out) :: y(nb_mailles)

        integer  :: i, idx
        real(pr) :: somme

        do i = 1, nb_mailles
            somme = 0.0_pr
            do idx = row_ptr(i), row_ptr(i + 1) - 1
                somme = somme + val(idx) * x(col_ind(idx))
            end do
            y(i) = somme
        end do

    end subroutine produit_matvec_csr

end module thermal_solver
