program main

    use precision
    use types_geometry
    use delaunay
    use mesh_tools
    use boundary_conditions
    use thermal_solver
    use output
    use post_traitement

    implicit none

    ! ==========================================================================
    ! 1. DECLARATIONS
    ! ==========================================================================
    ! Paramètres géométriques et de maillage
    real(pr) :: R_hex, L_res, epaisseur
    integer  :: n_sub, nb_iter_lloyd

    ! Propriétés physiques (inox) et conditions thermiques
    real(pr) :: lambda, rho, cp, h_conv, P_res, t_chauffe
    real(pr) :: T_init, T_amb, dt, t_max
    real(pr) :: D, alpha_surf, beta_bord

    ! Boucle temporelle et chronométrage
    integer  :: N_pas, j, nb_iter_cg, nb_iter_cg_total
    real(pr) :: temps_debut, temps_fin, temps_maillage

    ! Structures du maillage primal (Delaunay) et dual (Voronoï)
    type(Mesh) :: maillage
    integer :: nb_mailles, nb_aretes
    real(pr), allocatable :: l_arete(:), d_arete(:), aire_maille(:)
    integer, allocatable  :: maille_arete(:,:), cl_arete(:)
    real(pr), allocatable :: coord_noeud(:,:)
    integer, allocatable  :: noeud_maille(:,:)
    logical, allocatable  :: dans_resistance(:)
    real(pr), allocatable :: source_maille(:)

    ! Système linéaire creux au format CSR (Compressed Sparse Row)
    integer :: nnz, i, k, m1, m2
    real(pr) :: coef
    real(pr), allocatable :: val(:), b(:), b_imp(:), T(:), Tnp1(:)
    integer, allocatable  :: col_ind(:), row_ptr(:), ptr_temp(:)

    ! Grandeurs de contrôle géométrique et énergétique
    real(pr) :: aire_tot_num, aire_tot_exacte, aire_res_num
    real(pr) :: E_injectee, E_dissipee, E_stockee, P_inst_conv


    ! ==========================================================================
    ! 2. LECTURE DES PARAMETRES (parametres.dat)
    ! ==========================================================================
    open(unit=10, file='parametres.dat', status='old', action='read')
    read(10, *) R_hex           ! Rayon de l'hexagone régulier [m]
    read(10, *) L_res           ! Côté de la résistance carrée centrale [m]
    read(10, *) epaisseur       ! Épaisseur de la plaque [m]
    read(10, *) n_sub           ! Nombre de subdivisions par côté de l'hexagone [-]
    read(10, *) nb_iter_lloyd   ! Nombre d'itérations de régularisation de Lloyd [-]
    read(10, *) lambda          ! Conductivité thermique de l'inox [W/(m.K)]
    read(10, *) rho             ! Masse volumique de l'inox [kg/m^3]
    read(10, *) cp              ! Capacité thermique massique [J/(kg.K)]
    read(10, *) h_conv          ! Coefficient d'échange convectif [W/(m^2.K)]
    read(10, *) P_res           ! Puissance thermique de la résistance [W]
    read(10, *) t_chauffe       ! Durée d'allumage de la résistance [s]
    read(10, *) T_init          ! Température initiale uniforme [K ou °C]
    read(10, *) T_amb           ! Température ambiante extérieure [K ou °C]
    read(10, *) dt              ! Pas de temps [s]
    read(10, *) t_max           ! Temps final de simulation [s]
    close(10)

    N_pas = max(1, nint(t_max / dt))


    ! ==========================================================================
    ! 3. GENERATION DU MAILLAGE (DELAUNAY -> LLOYD -> VORONOI)
    ! ==========================================================================
    call cpu_time(temps_debut)

    call generer_nuage_hexagone(maillage, R_hex, n_sub)
    call generer_triangulation_delaunay(maillage)

    if (nb_iter_lloyd > 0) then
        call regulariser_lloyd(maillage, nb_iter_lloyd)
    end if

    call construire_voronoi(maillage, nb_mailles, nb_aretes, l_arete, d_arete, &
                            aire_maille, maille_arete, coord_noeud, noeud_maille)

    allocate(cl_arete(nb_aretes))
    call tagger_frontieres(nb_aretes, maille_arete, cl_arete)
    call tagger_resistance(maillage, L_res, dans_resistance)

    call cpu_time(temps_fin)
    temps_maillage = temps_fin - temps_debut

    ! Vérification géométrique des aires
    aire_tot_num    = sum(aire_maille)
    aire_tot_exacte = 1.5_pr * sqrt(3.0_pr) * R_hex * R_hex
    aire_res_num    = sum(aire_maille, mask=dans_resistance)

    print *, "=========================================================="
    print *, "MAILLAGE VORONOI GENERE EN : ", temps_maillage, " sec"
    print *, "Nombre de mailles (cellules) : ", nb_mailles
    print *, "Nombre d'aretes duales       : ", nb_aretes
    print *, "Aire totale numerique / exacte : ", aire_tot_num, " / ", aire_tot_exacte
    print *, "Mailles dans la resistance   : ", count(dans_resistance), " (Aire = ", aire_res_num, ")"
    print *, "=========================================================="


    ! ==========================================================================
    ! 4. PREPARATION DU TERME SOURCE ET DU SQUELETTE CSR
    ! ==========================================================================
    allocate(source_maille(nb_mailles))
    source_maille = 0.0_pr

    if (aire_res_num > 0.0_pr) then
        where (dans_resistance)
            source_maille = P_res / (rho * cp * epaisseur * aire_res_num)
        end where
    else
        print *, "Attention : aucune maille dans la resistance (augmenter n_sub ou L_res)."
    end if

    ! Comptage des éléments non nuls par ligne (diagonale incluse)
    allocate(ptr_temp(nb_mailles))
    ptr_temp = 1
    do k = 1, nb_aretes
        m1 = maille_arete(k, 1)
        m2 = maille_arete(k, 2)
        if (m2 /= 0) then
            ptr_temp(m1) = ptr_temp(m1) + 1
            ptr_temp(m2) = ptr_temp(m2) + 1
        end if
    end do

    allocate(row_ptr(nb_mailles + 1))
    row_ptr(1) = 1
    do i = 1, nb_mailles
        row_ptr(i + 1) = row_ptr(i) + ptr_temp(i)
    end do
    nnz = row_ptr(nb_mailles + 1) - 1

    allocate(val(nnz), col_ind(nnz), b(nb_mailles), b_imp(nb_mailles))
    allocate(T(nb_mailles), Tnp1(nb_mailles))

    ptr_temp = row_ptr(1:nb_mailles)

    ! Placement garanti de la diagonale en première position de chaque ligne
    do i = 1, nb_mailles
        col_ind(ptr_temp(i)) = i
        ptr_temp(i) = ptr_temp(i) + 1
    end do

    ! Remplissage des indices de colonnes extra-diagonaux
    do k = 1, nb_aretes
        m1 = maille_arete(k, 1)
        m2 = maille_arete(k, 2)
        if (m2 /= 0) then
            col_ind(ptr_temp(m1)) = m2 ; ptr_temp(m1) = ptr_temp(m1) + 1
            col_ind(ptr_temp(m2)) = m1 ; ptr_temp(m2) = ptr_temp(m2) + 1
        end if
    end do


    ! ==========================================================================
    ! 5. ASSEMBLAGE DE LA MATRICE IMPLICITE ET DU SECOND MEMBRE PERMANENT
    ! ==========================================================================
    ! Plaque posée à plat à l'horizontale : convection sur la face supérieure uniquement
    D          = lambda / (rho * cp)
    alpha_surf = h_conv / (rho * cp * epaisseur)
    beta_bord  = h_conv / (rho * cp)

    val = 0.0_pr
    b   = 0.0_pr
    T   = T_init

    ! A. Flux d'arêtes (diffusion interne + convection sur les 6 bords)
    do k = 1, nb_aretes
        m1 = maille_arete(k, 1)
        m2 = maille_arete(k, 2)

        if (m2 /= 0) then
            coef = D * (l_arete(k) / d_arete(k))
            call add_to_csr(m1, m1, coef)
            call add_to_csr(m2, m2, coef)
            call add_to_csr(m1, m2, -coef)
            call add_to_csr(m2, m1, -coef)
        else if (cl_arete(k) == 30) then
            coef = beta_bord * l_arete(k)
            call add_to_csr(m1, m1, coef)
            b(m1) = b(m1) + coef * T_amb
        end if
    end do

    ! B. Termes volumiques permanents : inertie (Aire/dt) et convection face supérieure
    do i = 1, nb_mailles
        val(row_ptr(i)) = val(row_ptr(i)) + aire_maille(i) * (1.0_pr / dt + alpha_surf)
        b(i)            = b(i) + aire_maille(i) * alpha_surf * T_amb
    end do


    ! ==========================================================================
    ! 6. RESOLUTION TEMPORELLE (EULER IMPLICITE + GRADIENT CONJUGUE)
    ! ==========================================================================
    ! Export de l'état initial (t = 0) pour VisIt / ParaView
    call sortie(0, T, coord_noeud, noeud_maille)

    call cpu_time(temps_debut)
    Tnp1 = T
    nb_iter_cg_total = 0
    E_injectee = 0.0_pr
    E_dissipee = 0.0_pr

    do j = 1, N_pas
        ! Actualisation du second membre avec inertie et source active si t <= t_chauffe
        do i = 1, nb_mailles
            b_imp(i) = b(i) + (aire_maille(i) / dt) * T(i)
            if (real(j, pr) * dt <= t_chauffe + 1.0e-12_pr) then
                b_imp(i) = b_imp(i) + aire_maille(i) * source_maille(i)
            end if
        end do

        ! Résolution du système linéaire A * Tnp1 = b_imp
        call solveur_gradient_conjugue(nnz, nb_mailles, val, col_ind, row_ptr, &
                                       b_imp, Tnp1, nb_iter_out=nb_iter_cg)
        nb_iter_cg_total = nb_iter_cg_total + nb_iter_cg

        ! Avancement en temps
        T = Tnp1

        ! Comptabilisation de l'énergie injectée et dissipée sur ce pas de temps
        if (real(j, pr) * dt <= t_chauffe + 1.0e-12_pr) then
            E_injectee = E_injectee + P_res * dt
        end if
        P_inst_conv = sum(h_conv * aire_maille * (T - T_amb))
        do k = 1, nb_aretes
            if (cl_arete(k) == 30) then
                m1 = maille_arete(k, 1)
                P_inst_conv = P_inst_conv + h_conv * epaisseur * l_arete(k) * (T(m1) - T_amb)
            end if
        end do
        E_dissipee = E_dissipee + P_inst_conv * dt

        ! Extraction périodique vers VisIt / ParaView (100 images réparties sur la simulation)
        if (mod(j, max(1, N_pas / 100)) == 0 .or. j == N_pas) then
            call sortie(j, T, coord_noeud, noeud_maille)
        end if
    end do

    call cpu_time(temps_fin)


    ! ==========================================================================
    ! 7. BILAN ENERGETIQUE TRANSITOIRE ET LIBERATION DE LA MEMOIRE
    ! ==========================================================================
    E_stockee = sum(rho * cp * epaisseur * aire_maille * (T - T_init))

    print *, "=========================================================="
    print *, "SIMULATION TERMINEE EN        : ", temps_fin - temps_debut, " sec"
    print *, "Iterations CG moyennes / pas   : ", real(nb_iter_cg_total, pr) / real(N_pas, pr)
    print *, "Temperature min / max finale   : ", minval(T), " / ", maxval(T)
    print *, "Energie injectee (J)           : ", E_injectee
    print *, "Energie stockee + dissipee (J) : ", E_stockee + E_dissipee
    print *, "  dont stockee dans inox (J)   : ", E_stockee
    print *, "  dont dissipee par air (J)    : ", E_dissipee
    print *, "=========================================================="

    deallocate(val, col_ind, row_ptr, b, b_imp, T, Tnp1, ptr_temp)
    deallocate(l_arete, d_arete, aire_maille, maille_arete, cl_arete)
    deallocate(coord_noeud, noeud_maille, dans_resistance, source_maille)
    if (allocated(maillage%points)) deallocate(maillage%points)
    if (allocated(maillage%triangles)) deallocate(maillage%triangles)

contains

    subroutine add_to_csr(row, col, v)
        integer, intent(in)  :: row, col
        real(pr), intent(in) :: v
        integer :: idx

        do idx = row_ptr(row), row_ptr(row + 1) - 1
            if (col_ind(idx) == col) then
                val(idx) = val(idx) + v
                return
            end if
        end do
    end subroutine add_to_csr

end program main
