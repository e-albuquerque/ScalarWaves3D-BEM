! ==============================================================================
! PROGRAMA: QUADTHSH (Versão em Fortran Moderno com OpenMP)
!
! PROPÓSITO DIDÁTICO:
!   Solução da propagação tridimensional de ondas escalares harmônicas no tempo
!   (Equação de Helmholtz 3D: acústica, ondas SH/antiplano, potencial dinâmico)
!   pelo Método dos Elementos de Contorno (MEC / BEM), utilizando elementos
!   isoparamétricos quadráticos:
!     - Quadriláteros Lagrangeanos de 9 nós (quad9)
!     - Triângulos quadráticos de 6 nós (tri6)
!
! REFERÊNCIA TEÓRICA ORIGINAL:
!   Dominguez, J. (1993). "Boundary Elements in Dynamics", Computational
!   Mechanics Publications / Elsevier, Seção 3.2 e Programa 6 (QUADTHSH).
!
! RECURSOS DE FORTRAN MODERNO (Fortran 2008 + OpenMP):
!   1. Módulos e tipos derivados (eliminação completa de COMMON blocks e GOTOs).
!   2. Precisão dupla padronizada via módulo intrínseco iso_fortran_env (real64).
!   3. Alocação dinâmica de memória (allocatable) dimensionada exatamente para
!      a malha lida do arquivo de entrada (sem limites fixos arbitrários).
!   4. Separação explícita e didática entre:
!        (a) Montagem paralela (OpenMP) das matrizes de influência [H] e [G];
!        (b) Aplicação das condições de contorno para formar [A]{x} = {b};
!        (c) Resolução do sistema linear complexo via biblioteca LAPACK (ZGESV);
!        (d) Pós-processamento no contorno, nos pontos internos e no nó
!            monitorado (tracked_node -> disp_trac.dat).
! ==============================================================================

module bem_constants
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    public

    ! Constantes matemáticas e números complexos básicos em precisão dupla
    real(dp), parameter :: PI      = 4.0_dp * atan(1.0_dp)
    real(dp), parameter :: FOUR_PI = 4.0_dp * PI
    complex(dp), parameter :: C_ZERO = cmplx(0.0_dp, 0.0_dp, kind=dp)
    complex(dp), parameter :: C_ONE  = cmplx(1.0_dp, 0.0_dp, kind=dp)
    complex(dp), parameter :: C_IMAG = cmplx(0.0_dp, 1.0_dp, kind=dp)

    ! Número máximo de nós por elemento quadrático (9 para quad9, 6 para tri6)
    integer, parameter :: MAX_ELEM_NODES = 9
    ! Número máximo de pontos de Gauss por elemento (6x6 = 36 para quad9)
    integer, parameter :: MAX_GAUSS_PTS  = 36

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre 1D com 6 pontos no intervalo [-1, 1]
    ! Usada nos elementos quadriláteros (6x6 = 36 pontos) e na integração
    ! singular em subtriângulos colapsados.
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_QUAD_PTS(6) = [ &
         0.238619186083197_dp, -0.238619186083197_dp, &
         0.661209386466265_dp, -0.661209386466265_dp, &
         0.932469514203152_dp, -0.932469514203152_dp  ]

    real(dp), parameter :: GAUSS_QUAD_WTS(6) = [ &
         0.467913934572691_dp,  0.467913934572691_dp, &
         0.360761573048139_dp,  0.360761573048139_dp, &
         0.171324492379170_dp,  0.171324492379170_dp  ]

    ! --------------------------------------------------------------------------
    ! Pontos e pesos de Gauss para elementos triangulares regulares (4x4 = 16)
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_TRI_RR(4) = [ &
        0.0694318422_dp, 0.3300094782_dp, 0.6699905218_dp, 0.9305681558_dp ]
    real(dp), parameter :: GAUSS_TRI_SS(4) = [ &
        0.0571041961_dp, 0.2768430136_dp, 0.5835904324_dp, 0.8602401357_dp ]
    real(dp), parameter :: GAUSS_TRI_WTS_I(4) = [ &
        0.1739274226_dp, 0.3260725774_dp, 0.3260725774_dp, 0.1739274226_dp ]
    real(dp), parameter :: GAUSS_TRI_WTS_J(4) = [ &
        0.1355069134_dp, 0.2034645680_dp, 0.1298475476_dp, 0.0311809709_dp ]

end module bem_constants


! ==============================================================================
! MÓDULO: bem_types
!   Define as estruturas de dados (tipos derivados) que substituem todos os
!   antigos COMMON blocks do Fortran 77. Todos os vetores e matrizes da malha
!   usam alocação dinâmica (allocatable).
! ==============================================================================
module bem_types
    use bem_constants, only: dp, MAX_ELEM_NODES, MAX_GAUSS_PTS
    implicit none
    public

    ! Estrutura completa do modelo de Elementos de Contorno
    type :: bem_model_t
        character(len=120) :: title = ""
        integer  :: n_nodes      = 0     ! Número de nós de contorno (N)
        integer  :: n_elem       = 0     ! Número de elementos de contorno (NE)
        integer  :: n_internal   = 0     ! Número de pontos internos (L)
        integer  :: n_freq       = 0     ! Número de frequências analisadas (NFR)
        integer  :: tracked_node = 1     ! Nó monitorado para escrita em disp_trac.dat
        real(dp) :: wave_velocity = 0.0_dp ! Velocidade de propagação da onda (c)

        ! Coordenadas cartesianas dos nós de contorno: shape (3, n_nodes)
        real(dp), allocatable :: node_coords(:,:)

        ! Conectividade da malha de contorno:
        ! elem_num_nodes(ie) = 6 (tri6) ou 9 (quad9)
        ! elem_conn(k, ie)   = índice global do k-ésimo nó local do elemento ie
        integer, allocatable :: elem_num_nodes(:)
        integer, allocatable :: elem_conn(:,:)

        ! Condições de contorno prescritas por elemento:
        ! bc_type(ie) = 0 -> potencial/deslocamento u prescrito no elemento ie
        ! bc_type(ie) = 1 -> fluxo/força de superfície (traction) q prescrito
        ! bc_val(k, ie)   -> valor complexo prescrito no nó local k do elemento ie
        integer, allocatable     :: bc_type(:)
        complex(dp), allocatable :: bc_val(:,:)

        ! Frequências angulares omega a analisar: shape (n_freq)
        real(dp), allocatable :: frequencies(:)

        ! Coordenadas dos pontos internos no domínio: shape (3, n_internal)
        real(dp), allocatable :: internal_coords(:,:)

        ! Tabela de adjacência nó -> elementos (substitui NESIM e KE sem limite fixo):
        ! node_elem_count(in)   = quantos elementos compartilham o nó global 'in'
        ! node_elements(j, in)  = índice do j-ésimo elemento ao qual o nó 'in' pertence
        integer, allocatable :: node_elem_count(:)
        integer, allocatable :: node_elements(:,:)
    end type bem_model_t

    ! Dados geométricos pré-calculados nos pontos de Gauss de um elemento.
    ! Pré-calcular esses dados evita recalcular funções de forma, normais e
    ! Jacobianos repetidamente para cada ponto de colocação.
    type :: elem_gauss_data_t
        integer  :: n_gp = 0
        real(dp) :: xg(3, MAX_GAUSS_PTS)               = 0.0_dp
        real(dp) :: normal(3, MAX_GAUSS_PTS)           = 0.0_dp
        real(dp) :: weight_jac(MAX_GAUSS_PTS)          = 0.0_dp
        real(dp) :: shape_fn(MAX_ELEM_NODES, MAX_GAUSS_PTS) = 0.0_dp
    end type elem_gauss_data_t

contains

    ! Libera explicitamente toda a memória alocada dinamicamente no modelo
    subroutine free_bem_model(model)
        type(bem_model_t), intent(inout) :: model

        if (allocated(model%node_coords))     deallocate(model%node_coords)
        if (allocated(model%elem_num_nodes))  deallocate(model%elem_num_nodes)
        if (allocated(model%elem_conn))       deallocate(model%elem_conn)
        if (allocated(model%bc_type))         deallocate(model%bc_type)
        if (allocated(model%bc_val))          deallocate(model%bc_val)
        if (allocated(model%frequencies))     deallocate(model%frequencies)
        if (allocated(model%internal_coords)) deallocate(model%internal_coords)
        if (allocated(model%node_elem_count)) deallocate(model%node_elem_count)
        if (allocated(model%node_elements))   deallocate(model%node_elements)
    end subroutine free_bem_model

end module bem_types


! ==============================================================================
! MÓDULO: bem_geometry
!   Funções de interpolação isoparamétrica quadrática (funções de forma e suas
!   derivadas), cálculo do vetor normal externo e Jacobiano superficial, e
!   pré-processamento paralelo dos pontos de Gauss da malha.
! ==============================================================================
module bem_geometry
    use bem_constants, only: dp, MAX_ELEM_NODES, &
                             GAUSS_QUAD_PTS, GAUSS_QUAD_WTS, &
                             GAUSS_TRI_RR, GAUSS_TRI_SS, &
                             GAUSS_TRI_WTS_I, GAUSS_TRI_WTS_J
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Avalia as funções de forma N_k(xi1, xi2) e suas derivadas parciais em
    ! relação às coordenadas naturais (xi1, xi2) para:
    !   - ncone = 9: Quadrilátero Lagrangeano biquadrático (xi1, xi2 em [-1, 1])
    !   - ncone = 6: Triângulo quadrático (coordenadas de área xi1, xi2, xi3)
    ! Numeração local dos nós segue Dominguez (1993), Figura 3.2:
    !   quad9: 1,3,5,7 nos vértices; 2,4,6,8 nos meios das arestas; 9 no centro.
    !   tri6 : 1,2,3 nos vértices; 4,5,6 nos meios das arestas.
    ! --------------------------------------------------------------------------
    pure subroutine eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: xi1, xi2
        real(dp), intent(out) :: N_val(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi2(MAX_ELEM_NODES)

        real(dp) :: xi3

        N_val   = 0.0_dp
        dN_dxi1 = 0.0_dp
        dN_dxi2 = 0.0_dp

        if (ncone == 9) then
            ! Funções de forma do elemento quadrilátero de 9 nós
            N_val(1) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 - 1.0_dp)
            N_val(2) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 - 1.0_dp)
            N_val(3) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 - 1.0_dp)
            N_val(4) = 0.50_dp * xi1 * (xi1 + 1.0_dp) * (1.0_dp - xi2**2)
            N_val(5) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 + 1.0_dp)
            N_val(6) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 + 1.0_dp)
            N_val(7) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 + 1.0_dp)
            N_val(8) = 0.50_dp * xi1 * (xi1 - 1.0_dp) * (1.0_dp - xi2**2)
            N_val(9) = (1.0_dp - xi1**2) * (1.0_dp - xi2**2)

            ! Derivadas parciais dN/d(xi1)
            dN_dxi1(1) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(2) = -xi1 * xi2 * (xi2 - 1.0_dp)
            dN_dxi1(3) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(4) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(5) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(6) = -xi1 * xi2 * (xi2 + 1.0_dp)
            dN_dxi1(7) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(8) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(9) = -2.0_dp * xi1 * (1.0_dp - xi2**2)

            ! Derivadas parciais dN/d(xi2)
            dN_dxi2(1) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(2) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(3) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(4) = -xi1 * xi2 * (xi1 + 1.0_dp)
            dN_dxi2(5) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(6) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(7) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(8) = -xi1 * xi2 * (xi1 - 1.0_dp)
            dN_dxi2(9) = -2.0_dp * xi2 * (1.0_dp - xi1**2)
        else
            ! Funções de forma do elemento triangular de 6 nós (xi3 = 1 - xi1 - xi2)
            xi3 = 1.0_dp - xi1 - xi2
            N_val(1) = xi1 * (2.0_dp * xi1 - 1.0_dp)
            N_val(2) = xi2 * (2.0_dp * xi2 - 1.0_dp)
            N_val(3) = xi3 * (2.0_dp * xi3 - 1.0_dp)
            N_val(4) = 4.0_dp * xi1 * xi2
            N_val(5) = 4.0_dp * xi2 * xi3
            N_val(6) = 4.0_dp * xi3 * xi1

            ! Derivadas parciais dN/d(xi1) (aplicando regra da cadeia d(xi3)/d(xi1) = -1)
            dN_dxi1(1) =  4.0_dp * xi1 - 1.0_dp
            dN_dxi1(2) =  0.0_dp
            dN_dxi1(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi1(4) =  4.0_dp * xi2
            dN_dxi1(5) = -4.0_dp * xi2
            dN_dxi1(6) =  4.0_dp * (xi3 - xi1)

            ! Derivadas parciais dN/d(xi2) (aplicando regra da cadeia d(xi3)/d(xi2) = -1)
            dN_dxi2(1) =  0.0_dp
            dN_dxi2(2) =  4.0_dp * xi2 - 1.0_dp
            dN_dxi2(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi2(4) =  4.0_dp * xi1
            dN_dxi2(5) =  4.0_dp * (xi3 - xi2)
            dN_dxi2(6) = -4.0_dp * xi1
        end if
    end subroutine eval_shape_functions


    ! --------------------------------------------------------------------------
    ! Calcula a posição cartesiana x(xi1, xi2), o Jacobiano superficial J e o
    ! vetor normal unitário externo n = (t1 x t2) / |t1 x t2| em um ponto do
    ! elemento isoparamétrico:
    !   dGamma = |dx/d(xi1) x dx/d(xi2)| d(xi1) d(xi2) = J d(xi1) d(xi2)
    ! --------------------------------------------------------------------------
    pure subroutine surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                             x_gp, normal, jacobian)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp), intent(in)  :: N_val(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi2(MAX_ELEM_NODES)
        real(dp), intent(out) :: x_gp(3)
        real(dp), intent(out) :: normal(3)
        real(dp), intent(out) :: jacobian

        real(dp) :: t1(3), t2(3), cross_vec(3)
        integer  :: d

        ! Interpolação isoparamétrica da geometria e dos vetores tangentes t1, t2
        do d = 1, 3
            x_gp(d) = sum(N_val(1:ncone)   * elem_xyz(d, 1:ncone))
            t1(d)   = sum(dN_dxi1(1:ncone) * elem_xyz(d, 1:ncone))
            t2(d)   = sum(dN_dxi2(1:ncone) * elem_xyz(d, 1:ncone))
        end do

        ! Produto vetorial t1 x t2 fornece direção normal externa (regra da mão direita)
        cross_vec(1) = t1(2) * t2(3) - t1(3) * t2(2)
        cross_vec(2) = t1(3) * t2(1) - t1(1) * t2(3)
        cross_vec(3) = t1(1) * t2(2) - t1(2) * t2(1)

        jacobian = norm2(cross_vec)
        normal   = cross_vec / jacobian
    end subroutine surface_point_and_normal


    ! --------------------------------------------------------------------------
    ! Pré-calcula em paralelo (OpenMP) as coordenadas, funções de forma,
    ! normais e pesos*Jacobiano de todos os pontos de Gauss de cada elemento.
    ! --------------------------------------------------------------------------
    subroutine precompute_elements_gauss(model, elem_gauss)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(out) :: elem_gauss(:)

        integer  :: ie, m, global_node, ncone, npg, i, j, gp
        real(dp) :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp) :: xi1, xi2, jacobian, w_ij
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)

        !$omp parallel do default(none) &
        !$omp shared(model, elem_gauss) &
        !$omp private(ie, m, global_node, ncone, npg, i, j, gp, elem_xyz, &
        !$omp         xi1, xi2, jacobian, w_ij, N_val, dN_dxi1, dN_dxi2) &
        !$omp schedule(static)
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            elem_xyz = 0.0_dp

            ! Extrai coordenadas cartesianas dos nós do elemento ie
            do m = 1, ncone
                global_node = model%elem_conn(m, ie)
                elem_xyz(:, m) = model%node_coords(:, global_node)
            end do

            if (ncone == 9) then
                npg = 6
            else
                npg = 4
            end if
            elem_gauss(ie)%n_gp = npg * npg

            do i = 1, npg
                do j = 1, npg
                    gp = npg * (i - 1) + j

                    if (ncone == 9) then
                        xi1  = GAUSS_QUAD_PTS(i)
                        xi2  = GAUSS_QUAD_PTS(j)
                        w_ij = GAUSS_QUAD_WTS(i) * GAUSS_QUAD_WTS(j)
                    else
                        xi1  = GAUSS_TRI_SS(j)
                        xi2  = GAUSS_TRI_RR(i) * (1.0_dp - GAUSS_TRI_SS(j))
                        w_ij = GAUSS_TRI_WTS_I(i) * GAUSS_TRI_WTS_J(j)
                    end if

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  elem_gauss(ie)%xg(:, gp), &
                                                  elem_gauss(ie)%normal(:, gp), &
                                                  jacobian)

                    elem_gauss(ie)%shape_fn(:, gp) = N_val
                    elem_gauss(ie)%weight_jac(gp)  = jacobian * w_ij
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine precompute_elements_gauss

end module bem_geometry


! ==============================================================================
! MÓDULO: bem_kernels
!   Contém a solução fundamental 3D da equação de Helmholtz e as rotinas de
!   integração numérica sobre um elemento de contorno:
!     - Integração regular (quando o nó de colocação NÃO pertence ao elemento);
!     - Integração singular por subdivisão em subtriângulos e transformação
!       polar/quadrilátero colapsado (quando o nó de colocação pertence ao
!       elemento, cancelando analiticamente a singularidade 1/r).
! ==============================================================================
module bem_kernels
    use bem_constants, only: dp, FOUR_PI, C_ZERO, C_ONE, &
                             MAX_ELEM_NODES, GAUSS_QUAD_PTS, GAUSS_QUAD_WTS
    use bem_types,     only: elem_gauss_data_t
    use bem_geometry,  only: eval_shape_functions, surface_point_and_normal
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Solução fundamental 3D harmônica no tempo (Helmholtz) e estática (Laplace):
    !   r      = |x - xi|
    !   dr/dn  = ((x - xi) . n) / r
    !   u*(r)  = exp(-i * k * r) / (4 * pi * r)
    !   q*(r)  = du*/dn = ((-i * k * r - 1) / r) * u*(r) * (dr/dn)
    !   qs*(r) = du*_estatico/dn = -(dr/dn) / (4 * pi * r^2)
    !
    ! NOTA DIDÁTICA:
    !   qs* é o núcleo estático da equação de Laplace (frequência zero, k = 0).
    !   Ele possui exatamente a mesma singularidade 1/r^2 de q* quando r -> 0,
    !   permitindo calcular os termos diagonais H_ii de forma indireta e precisa
    !   pela condição de potencial constante (sem precisar calcular ângulos
    !   sólidos c_i em vértices e arestas!).
    ! --------------------------------------------------------------------------
    pure subroutine fundamental_solution_3d(xi, xg, normal, wavenumber, &
                                            u_star, q_star, qs_star)
        real(dp),    intent(in)  :: xi(3)         ! Ponto fonte / colocação
        real(dp),    intent(in)  :: xg(3)         ! Ponto campo (Gauss)
        real(dp),    intent(in)  :: normal(3)     ! Normal unitária externa em xg
        real(dp),    intent(in)  :: wavenumber    ! Número de onda k = omega / c
        complex(dp), intent(out) :: u_star        ! Potencial fundamental u*
        complex(dp), intent(out) :: q_star        ! Fluxo fundamental q* = du*/dn
        real(dp),    intent(out) :: qs_star       ! Fluxo fundamental estático qs*

        real(dp)    :: r_vec(3), r, dr_dn
        complex(dp) :: ikr_neg

        r_vec = xg - xi
        r     = norm2(r_vec)
        dr_dn = dot_product(r_vec, normal) / r

        ikr_neg = cmplx(0.0_dp, -wavenumber * r, kind=dp)
        u_star  = exp(ikr_neg) / (FOUR_PI * r)
        q_star  = ((ikr_neg - C_ONE) * u_star * dr_dn) / r
        qs_star = -dr_dn / (FOUR_PI * r * r)
    end subroutine fundamental_solution_3d


    ! --------------------------------------------------------------------------
    ! Integração de Gauss padrão (não-singular) sobre um elemento ao qual o
    ! ponto de colocação 'xi' NÃO pertence (r > 0 em todo o elemento).
    ! --------------------------------------------------------------------------
    pure subroutine integrate_regular_element(xi, ncone, eg, wavenumber, hw, gw, hs)
        real(dp),                intent(in)  :: xi(3)
        integer,                 intent(in)  :: ncone
        type(elem_gauss_data_t), intent(in)  :: eg
        real(dp),                intent(in)  :: wavenumber
        complex(dp),             intent(out) :: hw(MAX_ELEM_NODES)
        complex(dp),             intent(out) :: gw(MAX_ELEM_NODES)
        real(dp),                intent(out) :: hs(MAX_ELEM_NODES)

        integer     :: gp, k
        real(dp)    :: qs_star, n_wjac
        complex(dp) :: u_star, q_star

        hw = C_ZERO
        gw = C_ZERO
        hs = 0.0_dp

        do gp = 1, eg%n_gp
            call fundamental_solution_3d(xi, eg%xg(:, gp), eg%normal(:, gp), &
                                         wavenumber, u_star, q_star, qs_star)

            do k = 1, ncone
                n_wjac = eg%shape_fn(k, gp) * eg%weight_jac(gp)
                gw(k)  = gw(k) + u_star  * n_wjac
                hw(k)  = hw(k) + q_star  * n_wjac
                hs(k)  = hs(k) + qs_star * n_wjac
            end do
        end do
    end subroutine integrate_regular_element


    ! --------------------------------------------------------------------------
    ! Integração sobre um subtriângulo no espaço natural (xi1, xi2) cujo
    ! primeiro vértice (v1(1), v2(1)) coincide com o ponto singular 'xi'.
    !
    ! TÉCNICA DE REGULARIZAÇÃO (Transformação de Lachat-Watson / Coordenadas Polares):
    !   Mapeia-se um quadrado [-1, 1]^2 (coordenadas t1, t2) sobre o subtriângulo
    !   colapsando o lado s1 = 0 no vértice singular (v1(1), v2(1)):
    !     s1 = (t1 + 1)/2,   s2 = (t2 + 1)/2
    !     xi = (1 - s1)*V^(1) + s1*(1 - s2)*V^(2) + s1*s2*V^(3)
    !   O Jacobiano dessa transformação do quadrado para o subtriângulo é:
    !     d(xi1) d(xi2) = 0.25 * (t1 + 1) * Area_subtri * dt1 dt2
    !   Como a distância física r é proporcional a s1 = (t1 + 1)/2 perto do nó
    !   singular, o fator (t1 + 1) no numerador CANCELA analiticamente a
    !   singularidade 1/r de u* e a singularidade regularizada (q* - qs*)!
    ! --------------------------------------------------------------------------
    pure subroutine integrate_polar_subtriangle(xi, ncone, elem_xyz, area_xi, &
                                                v1, v2, wavenumber, hw, gw, hs)
        real(dp),    intent(in)    :: xi(3)
        integer,     intent(in)    :: ncone
        real(dp),    intent(in)    :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp),    intent(in)    :: area_xi
        real(dp),    intent(in)    :: v1(3), v2(3)
        real(dp),    intent(in)    :: wavenumber
        complex(dp), intent(inout) :: hw(MAX_ELEM_NODES)
        complex(dp), intent(inout) :: gw(MAX_ELEM_NODES)
        real(dp),    intent(inout) :: hs(MAX_ELEM_NODES)

        integer     :: i, j, k
        real(dp)    :: s1, s2, xi1, xi2, jacobian, polar_weight, qs_star, weight_k
        real(dp)    :: x_gp(3), normal(3)
        real(dp)    :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)
        complex(dp) :: u_star, q_star

        do i = 1, 6
            s1 = 0.5_dp * (GAUSS_QUAD_PTS(i) + 1.0_dp)
            do j = 1, 6
                s2 = 0.5_dp * (GAUSS_QUAD_PTS(j) + 1.0_dp)

                ! Coordenadas naturais no elemento original
                xi1 = (1.0_dp - s1) * v1(1) + s1 * (1.0_dp - s2) * v1(2) + s1 * s2 * v1(3)
                xi2 = (1.0_dp - s1) * v2(1) + s1 * (1.0_dp - s2) * v2(2) + s1 * s2 * v2(3)

                call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                              x_gp, normal, jacobian)

                call fundamental_solution_3d(xi, x_gp, normal, wavenumber, &
                                             u_star, q_star, qs_star)

                ! Peso efetivo incluindo o Jacobiano superficial e o Jacobiano polar
                polar_weight = jacobian * (GAUSS_QUAD_PTS(i) + 1.0_dp) * area_xi &
                             * 0.25_dp * GAUSS_QUAD_WTS(i) * GAUSS_QUAD_WTS(j)

                do k = 1, ncone
                    weight_k = N_val(k) * polar_weight
                    gw(k) = gw(k) + u_star  * weight_k
                    hw(k) = hw(k) + q_star  * weight_k
                    hs(k) = hs(k) + qs_star * weight_k
                end do
            end do
        end do
    end subroutine integrate_polar_subtriangle


    ! --------------------------------------------------------------------------
    ! Integração singular quando o ponto de colocação coincide com o nó local
    ! 'local_node' (1..ncone) do elemento analisado.
    ! Subdivide o elemento em subtriângulos irradiando a partir de 'local_node':
    !   - Quadrilátero (quad9):
    !       * Nó de canto (1,3,5,7)     -> 2 subtriângulos (área natural = 2.0)
    !       * Nó de meio de lado (2,4,6,8) -> 3 subtriângulos
    !       * Nó central (9)            -> 4 subtriângulos (área natural = 1.0)
    !   - Triângulo (tri6):
    !       * Nó de canto (1,2,3)       -> 1 triângulo (área natural = 0.5)
    !       * Nó de meio de lado (4,5,6)-> 2 subtriângulos (área natural = 0.25)
    ! --------------------------------------------------------------------------
    pure subroutine integrate_singular_element(local_node, ncone, elem_xyz, &
                                               wavenumber, hw, gw, hs)
        integer,     intent(in)  :: local_node
        integer,     intent(in)  :: ncone
        real(dp),    intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp),    intent(in)  :: wavenumber
        complex(dp), intent(out) :: hw(MAX_ELEM_NODES)
        complex(dp), intent(out) :: gw(MAX_ELEM_NODES)
        real(dp),    intent(out) :: hs(MAX_ELEM_NODES)

        ! Coordenadas naturais dos nós do quadrilátero (quad9)
        real(dp), parameter :: QUAD_XI1(9) = [ &
            -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp, -1.0_dp, -1.0_dp,  0.0_dp ]
        real(dp), parameter :: QUAD_XI2(9) = [ &
            -1.0_dp, -1.0_dp, -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp,  0.0_dp ]

        ! Coordenadas naturais dos nós do triângulo (tri6)
        real(dp), parameter :: TRI_XI1(6) = [ 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp ]
        real(dp), parameter :: TRI_XI2(6) = [ 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp ]

        real(dp) :: cyc_xi1(15), cyc_xi2(15)
        real(dp) :: xi_colloc(3), v1(3), v2(3), area_xi
        integer  :: k, m

        hw = C_ZERO
        gw = C_ZERO
        hs = 0.0_dp

        xi_colloc = elem_xyz(:, local_node)

        if (ncone == 9) then
            ! Lista cíclica dos 8 nós de borda (1..8 repetindo 1..7 nas posições 9..15)
            cyc_xi1(1:8)  = QUAD_XI1(1:8)
            cyc_xi1(9:15) = QUAD_XI1(1:7)
            cyc_xi2(1:8)  = QUAD_XI2(1:8)
            cyc_xi2(9:15) = QUAD_XI2(1:7)

            v1(1) = QUAD_XI1(local_node)
            v2(1) = QUAD_XI2(local_node)

            select case (local_node)
            case (1, 3, 5, 7)
                ! Nó de vértice do quadrilátero -> 2 subtriângulos
                area_xi = 2.0_dp
                do k = 1, 2
                    m = 2 * k
                    v1(2) = cyc_xi1(local_node + m)
                    v2(2) = cyc_xi2(local_node + m)
                    v1(3) = cyc_xi1(local_node + m + 2)
                    v2(3) = cyc_xi2(local_node + m + 2)
                    call integrate_polar_subtriangle(xi_colloc, 9, elem_xyz, area_xi, &
                                                     v1, v2, wavenumber, hw, gw, hs)
                end do

            case (2, 4, 6, 8)
                ! Nó intermediário de aresta do quadrilátero -> 3 subtriângulos
                do k = 1, 3
                    m = 2 * k - 1
                    v1(2) = cyc_xi1(local_node + m)
                    v2(2) = cyc_xi2(local_node + m)
                    v1(3) = cyc_xi1(local_node + m + 2)
                    v2(3) = cyc_xi2(local_node + m + 2)
                    area_xi = 0.5_dp * ( v1(2)*v2(3) + v1(1)*v2(2) + v1(3)*v2(1) &
                                       - v1(2)*v2(1) - v1(3)*v2(2) - v1(1)*v2(3) )
                    call integrate_polar_subtriangle(xi_colloc, 9, elem_xyz, area_xi, &
                                                     v1, v2, wavenumber, hw, gw, hs)
                end do

            case (9)
                ! Nó central do quadrilátero -> 4 subtriângulos
                area_xi = 1.0_dp
                do k = 1, 4
                    m = 2 * k - 1
                    v1(2) = cyc_xi1(m)
                    v2(2) = cyc_xi2(m)
                    v1(3) = cyc_xi1(m + 2)
                    v2(3) = cyc_xi2(m + 2)
                    call integrate_polar_subtriangle(xi_colloc, 9, elem_xyz, area_xi, &
                                                     v1, v2, wavenumber, hw, gw, hs)
                end do
            end select

        else
            ! Elemento triangular de 6 nós
            v1(1) = TRI_XI1(local_node)
            v2(1) = TRI_XI2(local_node)

            select case (local_node)
            case (1)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
            case (2)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
            case (3)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
            case (4)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
            case (5)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
            case (6)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, 6, elem_xyz, area_xi, &
                                                 v1, v2, wavenumber, hw, gw, hs)
            end select
        end if
    end subroutine integrate_singular_element

end module bem_kernels


! ==============================================================================
! MÓDULO: bem_assembly
!   Montagem paralela (OpenMP) das matrizes de influência [H] e [G] e aplicação
!   das condições de contorno para construir o sistema algébrico [A]{x} = {b}.
! ==============================================================================
module bem_assembly
    use bem_constants, only: dp, C_ZERO, C_ONE, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_kernels,   only: integrate_regular_element, integrate_singular_element
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Monta as matrizes globais de influência [H] e [G] da equação matricial
    ! discretizada do MEC:
    !
    !     [H] {u} = [G] {q}
    !
    ! POR QUE [H] E [G] TÊM FORMATOS DIFERENTES?
    !   - O potencial/deslocamento {u} é contínuo em todo o contorno: cada nó
    !     global j possui um único valor u_j. Portanto, H_mat tem dimensão
    !     (n_nodes, n_nodes).
    !   - O fluxo normal / força de superfície {q} = du/dn depende da normal n
    !     do elemento: em arestas e cantos do cubo, elementos adjacentes têm
    !     normais diferentes, logo o mesmo nó pode ter fluxos distintos em cada
    !     elemento! Por isso, G_mat armazena os coeficientes por nó local k de
    !     cada elemento ie: dimensão (n_nodes, MAX_ELEM_NODES, n_elem).
    !
    ! ESTRATÉGIA DE PARALELIZAÇÃO COM OPENMP:
    !   - Paralelizamos o laço externo sobre os nós de colocação 'in_node'.
    !   - Cada thread calcula exclusivamente a linha 'in_node' de H_mat e G_mat:
    !     NÃO HÁ CONDIÇÃO DE CORRIDA (race condition) e não são necessários
    !     locks, seções críticas ou operações atômicas!
    !   - Cada thread acumula a linha de H em um vetor privado local 'h_row(:)'
    !     e grava em H_mat(in_node, :) uma única vez ao final, evitando "false
    !     sharing" entre linhas adjacentes na memória column-major do Fortran.
    !   - O escalonamento 'schedule(dynamic)' equilibra automaticamente a carga
    !     entre as threads caso alguns nós pertençam a mais elementos singulares.
    ! --------------------------------------------------------------------------
    subroutine assemble_hg_matrices(model, elem_gauss, frequency, H_mat, G_mat)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(in)  :: frequency
        complex(dp),             intent(out) :: H_mat(:,:)
        complex(dp),             intent(out) :: G_mat(:,:,:)

        real(dp)    :: wavenumber, hs11, d1_diag
        integer     :: in_node, ie, k, m, ncone, local_node, global_node
        real(dp)    :: xi(3), elem_xyz(3, MAX_ELEM_NODES), hs(MAX_ELEM_NODES)
        complex(dp) :: hw(MAX_ELEM_NODES), gw(MAX_ELEM_NODES), d2_diag
        complex(dp), allocatable :: h_row(:)

        wavenumber = frequency / model%wave_velocity
        H_mat = C_ZERO
        G_mat = C_ZERO
        hs11  = 0.0_dp

        !$omp parallel default(none) &
        !$omp shared(model, elem_gauss, wavenumber, H_mat, G_mat) &
        !$omp private(in_node, ie, k, m, ncone, local_node, global_node, &
        !$omp         xi, elem_xyz, hs, hw, gw, d1_diag, d2_diag, h_row) &
        !$omp reduction(+:hs11)
        allocate(h_row(model%n_nodes))

        !$omp do schedule(dynamic)
        do in_node = 1, model%n_nodes
            xi    = model%node_coords(:, in_node)
            h_row = C_ZERO

            do ie = 1, model%n_elem
                ncone = model%elem_num_nodes(ie)

                ! Verifica se o nó de colocação 'in_node' pertence ao elemento 'ie'
                local_node = 0
                do k = 1, ncone
                    if (model%elem_conn(k, ie) == in_node) then
                        local_node = k
                        exit
                    end if
                end do

                if (local_node > 0) then
                    ! Elemento singular: extrai geometria e usa subtriângulos polares
                    elem_xyz = 0.0_dp
                    do m = 1, ncone
                        global_node = model%elem_conn(m, ie)
                        elem_xyz(:, m) = model%node_coords(:, global_node)
                    end do
                    call integrate_singular_element(local_node, ncone, elem_xyz, &
                                                    wavenumber, hw, gw, hs)
                else
                    ! Elemento regular: usa os pontos de Gauss pré-calculados
                    call integrate_regular_element(xi, ncone, elem_gauss(ie), &
                                                   wavenumber, hw, gw, hs)
                end if

                ! Armazena os coeficientes de influência G_{in_node, k, ie}
                G_mat(in_node, 1:ncone, ie) = gw(1:ncone)

                ! Acumula os coeficientes H_{in_node, j} aplicando a regularização
                ! diagonal indireta (subtração da integral estática de Laplace hs)
                if (local_node == 0) then
                    ! Nó fora do elemento: contribuições fora da diagonal + termo D1 na diagonal
                    d1_diag = -sum(hs(1:ncone))
                    if (in_node == 1) hs11 = hs11 + d1_diag

                    do k = 1, ncone
                        global_node = model%elem_conn(k, ie)
                        h_row(global_node) = h_row(global_node) + hw(k)
                    end do
                    h_row(in_node) = h_row(in_node) + cmplx(d1_diag, 0.0_dp, kind=dp)
                else
                    ! Nó pertence ao elemento na posição 'local_node':
                    ! d2_diag = (hw(local_node) - hs(local_node)) - sum_{k /= local_node} hs(k)
                    d2_diag = hw(local_node) - cmplx(sum(hs(1:ncone)), 0.0_dp, kind=dp)
                    if (in_node == 1) then
                        do k = 1, ncone
                            if (k /= local_node) hs11 = hs11 - hs(k)
                        end do
                    end if

                    do k = 1, ncone
                        global_node = model%elem_conn(k, ie)
                        if (k == local_node) then
                            h_row(in_node) = h_row(in_node) + d2_diag
                        else
                            h_row(global_node) = h_row(global_node) + hw(k)
                        end if
                    end do
                end if
            end do

            ! Copia a linha completa calculada pela thread para a matriz global H
            H_mat(in_node, :) = h_row
        end do
        !$omp end do

        deallocate(h_row)
        !$omp end parallel

        ! Correção azimutal (+1 na diagonal de H) caso o problema seja EXTERNO
        ! (domínio infinito: as normais apontam para dentro da cavidade, logo hs11 < 0)
        if (hs11 < 0.0_dp) then
            do in_node = 1, model%n_nodes
                H_mat(in_node, in_node) = H_mat(in_node, in_node) + C_ONE
            end do
        end if
    end subroutine assemble_hg_matrices


    ! --------------------------------------------------------------------------
    ! Aplica as condições de contorno ao sistema [H]{u} = [G]{q} para montar o
    ! sistema linear final [A]{x} = {b}, onde {x} contém as incógnitas nodais:
    !
    !   1. Se o nó j pertence a algum elemento com potencial prescrito (bc_type = 0),
    !      então u_j é CONHECIDO:
    !        - O termo +H(:, j) * u_j passa para o lado direito como -H(:, j) * u_j.
    !        - Nos elementos com bc_type = 0 que contêm j, o fluxo q é INCÓGNITA x_j,
    !          logo +G(:, k, ie) * x_j passa para o lado esquerdo como -G(:, k, ie).
    !   2. Caso contrário (todos os elementos que contêm j têm fluxo prescrito,
    !      bc_type = 1), então u_j é a INCÓGNITA x_j:
    !        - A coluna H(:, j) permanece na matriz A(:, j).
    !   3. Em qualquer elemento com fluxo prescrito (bc_type = 1), q_{k,ie} é
    !      CONHECIDO, logo +G(:, k, ie) * q_{k,ie} permanece no vetor {b} (rhs).
    ! --------------------------------------------------------------------------
    subroutine apply_boundary_conditions(model, H_mat, G_mat, A_mat, rhs)
        type(bem_model_t), intent(in)  :: model
        complex(dp),       intent(in)  :: H_mat(:,:)
        complex(dp),       intent(in)  :: G_mat(:,:,:)
        complex(dp),       intent(out) :: A_mat(:,:)
        complex(dp),       intent(out) :: rhs(:)

        logical,     allocatable :: is_u_prescribed(:)
        complex(dp), allocatable :: u_prescribed(:)
        integer :: ie, k, j, ncone

        allocate(is_u_prescribed(model%n_nodes))
        allocate(u_prescribed(model%n_nodes))

        is_u_prescribed = .false.
        u_prescribed    = C_ZERO
        A_mat           = C_ZERO
        rhs             = C_ZERO

        ! Passo 1: Identifica todos os nós que possuem potencial/deslocamento prescrito
        do ie = 1, model%n_elem
            if (model%bc_type(ie) < 0) then
                error stop "ERRO: Codigo de condicao de contorno (KODE) negativo encontrado!"
            else if (model%bc_type(ie) == 0) then
                ncone = model%elem_num_nodes(ie)
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    is_u_prescribed(j) = .true.
                    u_prescribed(j)    = model%bc_val(k, ie)
                end do
            end if
        end do

        ! Passo 2: Distribui as contribuições de [H]{u} entre [A] (incógnitas) e {b} (conhecidos)
        do j = 1, model%n_nodes
            if (is_u_prescribed(j)) then
                rhs(:) = rhs(:) - H_mat(:, j) * u_prescribed(j)
            else
                A_mat(:, j) = A_mat(:, j) + H_mat(:, j)
            end if
        end do

        ! Passo 3: Distribui as contribuições de [G]{q} entre [A] (incógnitas) e {b} (conhecidos)
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            if (model%bc_type(ie) == 0) then
                ! Potencial prescrito no elemento -> fluxo normal é incógnita
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    A_mat(:, j) = A_mat(:, j) - G_mat(:, k, ie)
                end do
            else
                ! Fluxo normal prescrito no elemento -> vai direto para o lado direito {b}
                do k = 1, ncone
                    rhs(:) = rhs(:) + G_mat(:, k, ie) * model%bc_val(k, ie)
                end do
            end if
        end do

        deallocate(is_u_prescribed, u_prescribed)
    end subroutine apply_boundary_conditions

end module bem_assembly


! ==============================================================================
! MÓDULO: bem_solver
!   Resolução do sistema linear denso e complexo [A]{x} = {b} (característico
!   do Método dos Elementos de Contorno) utilizando a rotina ZGESV da biblioteca
!   padrão de álgebra linear numérica LAPACK.
! ==============================================================================
module bem_solver
    use, intrinsic :: iso_fortran_env, only: error_unit
    use bem_constants, only: dp
    implicit none
    public :: solve_complex_system_lapack

    ! --------------------------------------------------------------------------
    ! Interface explícita em Fortran Moderno para a sub-rotina ZGESV do LAPACK.
    !
    ! NOMENCLATURA DIDÁTICA DO LAPACK (Z - GE - SV):
    !   - Z  : Precisão dupla complexa (complex(real64) / COMPLEX*16)
    !   - GE : Matriz Geral densa e não-simétrica (estrutura típica do MEC!)
    !   - SV : Driver Solver para sistemas lineares [A]{X} = {B}, que executa
    !          fatoração LU com pivoteamento parcial (P*A = L*U via ZGETRF)
    !          seguida de substituição direta e retroativa (via ZGETRS) usando
    !          operações matriciais blocadas de alto desempenho (BLAS Nível 3).
    !
    ! Declarar o bloco 'interface' permite ao compilador verificar tipos,
    ! precisão (dp = real64) e dimensões dos argumentos em tempo de compilação.
    ! --------------------------------------------------------------------------
    interface
        subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            use, intrinsic :: iso_fortran_env, only: real64
            implicit none
            integer,         intent(in)    :: n       ! Ordem da matriz quadrada A (n x n)
            integer,         intent(in)    :: nrhs    ! Número de colunas do lado direito B
            integer,         intent(in)    :: lda     ! Leading dimension (linhas alocadas) de A
            integer,         intent(out)   :: ipiv(n) ! Vetor de permutações do pivoteamento parcial
            integer,         intent(in)    :: ldb     ! Leading dimension (linhas alocadas) de B
            integer,         intent(out)   :: info    ! Código de retorno (0 = sucesso)
            complex(real64), intent(inout) :: a(lda, *)
            complex(real64), intent(inout) :: b(ldb, *)
        end subroutine zgesv
    end interface

contains

    ! --------------------------------------------------------------------------
    ! Invoca o solver ZGESV do LAPACK para resolver [A]{x} = {b} in-place:
    !   - Na entrada: 'A' contém a matriz do sistema e 'b' o lado direito.
    !   - Na saída  : 'A' contém os fatores L e U e 'b' contém a solução {x}.
    ! --------------------------------------------------------------------------
    subroutine solve_complex_system_lapack(A, b, n)
        integer,     intent(in)    :: n
        complex(dp), intent(inout) :: A(n, n)
        complex(dp), intent(inout) :: b(n)

        integer, allocatable :: ipiv(:)
        integer              :: info

        allocate(ipiv(n))

        ! nrhs = 1 pois resolvemos para um único vetor de lado direito {b}
        call zgesv(n, 1, A, n, ipiv, b, n, info)

        deallocate(ipiv)

        ! Tratamento didático dos códigos de diagnóstico retornados pelo LAPACK
        if (info < 0) then
            write(error_unit, '(A, I0, A)') &
                "ERRO LAPACK ZGESV: O argumento na posicao ", -info, " possui valor invalido!"
            error stop 1
        else if (info > 0) then
            write(error_unit, '(A, I0, A, I0, A)') &
                "ERRO LAPACK ZGESV: Matriz singular! U(", info, ",", info, ") = 0."
            error stop 1
        end if
    end subroutine solve_complex_system_lapack

end module bem_solver


! ==============================================================================
! MÓDULO: bem_io_and_postproc
!   Rotinas de leitura do arquivo de dados (com alocação dinâmica), cálculo do
!   potencial nos pontos internos (identidade integral discretizada), e escrita
!   dos arquivos de saída (cube6b.out e disp_trac.dat).
! ==============================================================================
module bem_io_and_postproc
    use bem_constants, only: dp, C_ZERO, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_kernels,   only: integrate_regular_element
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Lê o arquivo de entrada (gerado por preproc.py), aloca dinamicamente todos
    ! os vetores/matrizes do modelo com o tamanho exato do problema e registra
    ! um resumo formatado no arquivo principal de saída.
    ! --------------------------------------------------------------------------
    subroutine read_input_file(unit_in, unit_out, model)
        integer,           intent(in)  :: unit_in, unit_out
        type(bem_model_t), intent(out) :: model

        integer :: i, ie, j, node_id, elem_id, max_adj, io_stat

        write(unit_out, '(1X, 79("*"))')

        ! 1. Título do problema
        read(unit_in, '(A)') model%title
        write(unit_out, '(A)') trim(model%title)

        ! 2. Parâmetros gerais: N, NE, L, NFR, velocidade da onda c
        read(unit_in, *) model%n_nodes, model%n_elem, model%n_internal, &
                         model%n_freq, model%wave_velocity

        write(unit_out, 300) model%n_nodes, model%n_elem, model%n_internal, &
                             model%n_freq, model%wave_velocity
    300 format(//' DATA'//2X, &
               'NUMBER OF BOUNDARY NODES    =', I5/2X, &
               'NUMBER OF BOUNDARY ELEMENTS =', I5/2X, &
               'NUMBER OF INTERNAL POINTS   =', I5/2X, &
               'NUMBER OF FREQUENCIES       =', I5/2X, &
               'WAVE VELOCITY               =', G14.7/)

        ! Alocação dinâmica sob medida para a malha e frequências lidas
        allocate(model%frequencies(model%n_freq))
        allocate(model%node_coords(3, model%n_nodes))
        allocate(model%elem_num_nodes(model%n_elem))
        allocate(model%elem_conn(MAX_ELEM_NODES, model%n_elem))
        allocate(model%bc_type(model%n_elem))
        allocate(model%bc_val(MAX_ELEM_NODES, model%n_elem))
        allocate(model%node_elem_count(model%n_nodes))
        if (model%n_internal > 0) then
            allocate(model%internal_coords(3, model%n_internal))
        else
            allocate(model%internal_coords(3, 0))
        end if

        model%elem_conn = 0
        model%bc_val    = C_ZERO

        ! 3. Frequências a analisar
        read(unit_in, *) (model%frequencies(i), i = 1, model%n_freq)
        write(unit_out, '(/2X, "FREQUENCIES"/5(2X, G14.7))') &
            (model%frequencies(i), i = 1, model%n_freq)

        ! 4. Coordenadas dos nós de contorno
        write(unit_out, '(//2X, "BOUNDARY NODES COORDINATES"///4X, &
                         &"NODE", 10X, "X", 18X, "Y", 17X, "Z"/)')
        do i = 1, model%n_nodes
            read(unit_in, *) node_id, model%node_coords(1, node_id), &
                                      model%node_coords(2, node_id), &
                                      model%node_coords(3, node_id)
        end do
        do i = 1, model%n_nodes
            write(unit_out, '(5X, I5, 3G19.7)') i, model%node_coords(:, i)
        end do

        ! 5. Conectividades dos elementos (6 ou 9 nós por elemento)
        write(unit_out, '(//2X, "ELEMENT CONNECTIVITIES"///2X, &
                         &"ELEMENT", 1X, "NO.CON.", 24X, "NODES"/)')
        do i = 1, model%n_elem
            read(unit_in, *) elem_id, model%elem_num_nodes(elem_id), &
                             (model%elem_conn(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
            write(unit_out, '(4X, I4, 4X, I2, 2X, 9(2X, I4))') &
                elem_id, model%elem_num_nodes(elem_id), &
                (model%elem_conn(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
        end do

        ! 6. Condições de contorno por elemento
        write(unit_out, '(//2X, "BOUNDARY CONDITIONS"//1X, &
                         &"ELEMT.", 1X, "CODE", 22X, "PRESCRIBED VALUES"/)')
        do i = 1, model%n_elem
            read(unit_in, *) elem_id, model%bc_type(elem_id), &
                             (model%bc_val(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
            write(unit_out, 950) elem_id, model%bc_type(elem_id), &
                                 (model%bc_val(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
        end do
    950 format(1X, I4, 4X, I2, 2X, 3(1X, G10.3, ",", G10.3)/ &
               (13X, G10.3, ",", G10.3, 1X, G10.3, ",", G10.3, 1X, G10.3, ",", G10.3))

        ! 7. Coordenadas dos pontos internos (se L > 0)
        if (model%n_internal > 0) then
            read(unit_in, *) ((model%internal_coords(j, i), j = 1, 3), i = 1, model%n_internal)
        end if

        ! 8. Nó monitorado (tracked_node) na última linha do arquivo de entrada
        model%tracked_node = 1
        read(unit_in, *, iostat=io_stat) model%tracked_node
        if (io_stat /= 0 .or. model%tracked_node < 1 .or. model%tracked_node > model%n_nodes) then
            model%tracked_node = 1
        end if
        write(unit_out, '(//2X, "TRACKED NODE                =", I5/)') model%tracked_node

        ! 9. Constrói dinamicamente o mapeamento nó -> elementos (sem limite fixo de 5!)
        model%node_elem_count = 0
        do ie = 1, model%n_elem
            do j = 1, model%elem_num_nodes(ie)
                node_id = model%elem_conn(j, ie)
                model%node_elem_count(node_id) = model%node_elem_count(node_id) + 1
            end do
        end do

        max_adj = max(1, maxval(model%node_elem_count))
        allocate(model%node_elements(max_adj, model%n_nodes))
        model%node_elements   = 0
        model%node_elem_count = 0

        do ie = 1, model%n_elem
            do j = 1, model%elem_num_nodes(ie)
                node_id = model%elem_conn(j, ie)
                model%node_elem_count(node_id) = model%node_elem_count(node_id) + 1
                model%node_elements(model%node_elem_count(node_id), node_id) = ie
            end do
        end do
    end subroutine read_input_file


    ! --------------------------------------------------------------------------
    ! Reconstrói os campos completos de contorno {u} (potencial/deslocamento) e
    ! {q} (fluxo/força de superfície) a partir do vetor solução {x} do sistema
    ! linear, e avalia o potencial nos pontos internos (c_p = 1 no interior):
    !
    !   u(x_p) = sum_{ie} sum_{m} [ G_int(p, m, ie)*q(m, ie) - H_int(p, m, ie)*u(j) ]
    ! --------------------------------------------------------------------------
    subroutine recover_fields_and_internal_points(model, elem_gauss, frequency, &
                                                  sol_vec, potential, flux, internal_potential)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(in)  :: frequency
        complex(dp),             intent(in)  :: sol_vec(:)
        complex(dp),             intent(out) :: potential(:)
        complex(dp),             intent(out) :: flux(:,:)
        complex(dp),             intent(out) :: internal_potential(:)

        integer     :: ie, k, j, m, p, ncone, elem_j
        real(dp)    :: wavenumber, hs_dummy(MAX_ELEM_NODES)
        complex(dp) :: hw(MAX_ELEM_NODES), gw(MAX_ELEM_NODES), u_sum

        potential = sol_vec
        flux      = C_ZERO

        ! 1. Recupera o fluxo normal / tração em cada elemento
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            if (model%bc_type(ie) == 0) then
                ! Potencial era prescrito -> a incógnita resolvida em sol_vec era o fluxo!
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    flux(k, ie) = sol_vec(j)
                end do
            else
                ! Fluxo era prescrito -> vem diretamente das condições de contorno
                flux(1:ncone, ie) = model%bc_val(1:ncone, ie)
            end if
        end do

        ! 2. Restaura o potencial prescrito nos nós pertencentes a elementos bc_type = 0
        do j = 1, model%n_nodes
            elem_loop: do k = 1, model%node_elem_count(j)
                elem_j = model%node_elements(k, j)
                if (model%bc_type(elem_j) == 0) then
                    do m = 1, model%elem_num_nodes(elem_j)
                        if (model%elem_conn(m, elem_j) == j) then
                            potential(j) = model%bc_val(m, elem_j)
                            exit elem_loop
                        end if
                    end do
                end if
            end do elem_loop
        end do

        ! 3. Calcula o potencial nos pontos internos (paralelizado com OpenMP)
        if (model%n_internal <= 0) return

        wavenumber = frequency / model%wave_velocity

        !$omp parallel do default(none) &
        !$omp shared(model, elem_gauss, wavenumber, potential, flux, internal_potential) &
        !$omp private(p, ie, ncone, m, j, hw, gw, hs_dummy, u_sum) &
        !$omp schedule(static)
        do p = 1, model%n_internal
            u_sum = C_ZERO
            do ie = 1, model%n_elem
                ncone = model%elem_num_nodes(ie)
                call integrate_regular_element(model%internal_coords(:, p), ncone, &
                                               elem_gauss(ie), wavenumber, hw, gw, hs_dummy)
                do m = 1, ncone
                    j = model%elem_conn(m, ie)
                    u_sum = u_sum + gw(m) * flux(m, ie) - hw(m) * potential(j)
                end do
            end do
            internal_potential(p) = u_sum
        end do
        !$omp end parallel do
    end subroutine recover_fields_and_internal_points


    ! --------------------------------------------------------------------------
    ! Imprime os resultados completos da frequência atual no arquivo principal
    ! de saída (unit_out) e grava a linha correspondente do tracked_node no
    ! arquivo disp_trac.dat (unit_dt).
    ! --------------------------------------------------------------------------
    subroutine write_frequency_results(unit_out, unit_dt, model, frequency, &
                                       potential, flux, internal_potential)
        integer,           intent(in) :: unit_out, unit_dt
        type(bem_model_t), intent(in) :: model
        real(dp),          intent(in) :: frequency
        complex(dp),       intent(in) :: potential(:)
        complex(dp),       intent(in) :: flux(:,:)
        complex(dp),       intent(in) :: internal_potential(:)

        integer     :: i, ie, k, j, ntrack, n_adj
        complex(dp) :: disp_track, trac_track

        ! --- 1. Escrita detalhada no arquivo principal (.out) ---
        write(unit_out, '(/1X, 79("*")/)')
        write(unit_out, '(30X, "FREQUENCY = ", G14.7/)') frequency
        write(unit_out, '(1X, 79("*")//1X, "RESULTS"//2X, "BOUNDARY NODES"// &
                         &10X, " NODE ", 10X, "  POTENTIAL "/)')

        do i = 1, model%n_nodes
            write(unit_out, '(9X, I5, 9X, G11.4, ",", G11.4)') &
                i, real(potential(i), dp), aimag(potential(i))
        end do

        write(unit_out, '(//2X, "BOUNDARY ELEMENTS"//15X, "ELEMENT ", 27X, "FLUX"/)')
        do ie = 1, model%n_elem
            write(unit_out, '(/15X, I4, 5X, "  NODES "/)') ie
            do k = 1, model%elem_num_nodes(ie)
                j = model%elem_conn(k, ie)
                write(unit_out, '(27X, I4, 8X, G11.4, ",", G11.4)') &
                    j, real(flux(k, ie), dp), aimag(flux(k, ie))
            end do
        end do

        if (model%n_internal > 0) then
            write(unit_out, '(//2X, "INTERNAL POINTS"//5X, "X", 12X, "Y", 12X, "Z", &
                             &18X, "POTENTIAL"/)')
            do i = 1, model%n_internal
                write(unit_out, '(3(2X, G11.4), 3X, G11.4, ",", G11.4)') &
                    model%internal_coords(:, i), &
                    real(internal_potential(i), dp), aimag(internal_potential(i))
            end do
        end if

        write(unit_out, '(/1X, 79("*"))')

        ! --- 2. Escrita do nó monitorado (tracked_node) em disp_trac.dat ---
        ntrack     = model%tracked_node
        disp_track = potential(ntrack)
        trac_track = C_ZERO
        n_adj      = model%node_elem_count(ntrack)

        ! Caso o nó monitorado seja compartilhado por múltiplos elementos
        ! (ex.: centro da face superior em uma malha refinada), calcula a média
        ! das forças de superfície/fluxos nos elementos adjacentes.
        if (n_adj > 0) then
            do j = 1, n_adj
                ie = model%node_elements(j, ntrack)
                do k = 1, model%elem_num_nodes(ie)
                    if (model%elem_conn(k, ie) == ntrack) then
                        trac_track = trac_track + flux(k, ie)
                    end if
                end do
            end do
            trac_track = trac_track / real(n_adj, kind=dp)
        end if

        write(unit_dt, '(7(1X, ES16.7E3))') &
            frequency, &
            real(disp_track, dp), aimag(disp_track), abs(disp_track), &
            real(trac_track, dp), aimag(trac_track), abs(trac_track)
    end subroutine write_frequency_results

end module bem_io_and_postproc


! ==============================================================================
! PROGRAMA PRINCIPAL: quadthsh
!   Orquestra o fluxo clássico de um código de Elementos de Contorno no domínio
!   da frequência (conforme ilustrado em flowchart.py):
!     BEGIN -> INPUT -> [Loop de Frequências: GHMAT -> SOLVER -> INTER -> OUTPUT] -> END
! ==============================================================================
program quadthsh
    use bem_constants,       only: dp, MAX_ELEM_NODES
    use bem_types,           only: bem_model_t, elem_gauss_data_t, free_bem_model
    use bem_geometry,        only: precompute_elements_gauss
    use bem_assembly,        only: assemble_hg_matrices, apply_boundary_conditions
    use bem_solver,          only: solve_complex_system_lapack
    use bem_io_and_postproc, only: read_input_file, recover_fields_and_internal_points, &
                                   write_frequency_results
    !$ use omp_lib,          only: omp_get_max_threads, omp_get_wtime
    implicit none

    character(len=256) :: file_in, file_out, file_dt
    integer            :: unit_in, unit_out, unit_dt, n_args
    integer            :: i_freq, n_threads
    real(dp)           :: freq, t_start, t_end
    integer            :: clock_start, clock_end, clock_rate

    type(bem_model_t)                    :: model
    type(elem_gauss_data_t), allocatable :: elem_gauss(:)

    ! Matrizes globais de influência, sistema linear e campos de resposta
    complex(dp), allocatable :: H_mat(:,:)
    complex(dp), allocatable :: G_mat(:,:,:)
    complex(dp), allocatable :: A_mat(:,:)
    complex(dp), allocatable :: rhs_sol(:)
    complex(dp), allocatable :: potential(:)
    complex(dp), allocatable :: flux(:,:)
    complex(dp), allocatable :: internal_potential(:)

    ! Nomes padrão dos arquivos (podem ser sobrescritos via linha de comando:
    !   ./quadthsh [arquivo_entrada] [arquivo_saida] [arquivo_disp_trac])
    file_in  = "cube6b.dat"
    file_out = "cube6b.out"
    file_dt  = "disp_trac.dat"

    n_args = command_argument_count()
    if (n_args >= 1) call get_command_argument(1, file_in)
    if (n_args >= 2) call get_command_argument(2, file_out)
    if (n_args >= 3) call get_command_argument(3, file_dt)

    n_threads = 1
    !$ n_threads = omp_get_max_threads()

    call system_clock(clock_start, clock_rate)
    t_start = 0.0_dp
    !$ t_start = omp_get_wtime()

    write(*, '(A)')        " ============================================================"
    write(*, '(A)')        "  QUADTHSH - 3D Scalar Wave BEM (Modern Fortran + OpenMP)"
    write(*, '(A, A)')     "  Arquivo de entrada   : ", trim(file_in)
    write(*, '(A, A)')     "  Arquivo de saida     : ", trim(file_out)
    write(*, '(A, A)')     "  Arquivo nó rastreado : ", trim(file_dt)
    write(*, '(A, I0)')    "  Threads OpenMP ativas: ", n_threads
    write(*, '(A)')        " ============================================================"

    ! Abertura dos arquivos utilizando 'newunit' (recurso do Fortran 2008 que
    ! escolhe automaticamente unidades livres sem risco de conflito com 5 ou 6)
    open(newunit=unit_in,  file=trim(file_in),  status="old",     action="read")
    open(newunit=unit_out, file=trim(file_out), status="replace", action="write")
    open(newunit=unit_dt,  file=trim(file_dt),  status="replace", action="write")

    ! 1. Leitura dos dados de entrada e alocação dinâmica do modelo
    call read_input_file(unit_in, unit_out, model)

    ! Escreve o cabeçalho de disp_trac.dat (comentado com '#' para numpy.loadtxt)
    write(unit_dt, 45) model%tracked_node, model%node_coords(:, model%tracked_node)
45  format("# TRACKED NODE =", I5, 2X, "COORDINATES =", 3(1X, G13.6)/ &
           "#", 7X, "FREQUENCY", 10X, "RE_DISP", 10X, "IM_DISP", 9X, "ABS_DISP", &
           10X, "RE_TRAC", 10X, "IM_TRAC", 9X, "ABS_TRAC")

    ! 2. Alocação dinâmica das estruturas geométricas e matrizes do sistema MEC
    allocate(elem_gauss(model%n_elem))
    allocate(H_mat(model%n_nodes, model%n_nodes))
    allocate(G_mat(model%n_nodes, MAX_ELEM_NODES, model%n_elem))
    allocate(A_mat(model%n_nodes, model%n_nodes))
    allocate(rhs_sol(model%n_nodes))
    allocate(potential(model%n_nodes))
    allocate(flux(MAX_ELEM_NODES, model%n_elem))
    allocate(internal_potential(max(1, model%n_internal)))

    ! 3. Pré-cálculo paralelo da geometria nos pontos de Gauss (independe da frequência!)
    call precompute_elements_gauss(model, elem_gauss)

    ! 4. Laço sobre todas as frequências solicitadas
    do i_freq = 1, model%n_freq
        freq = model%frequencies(i_freq)
        write(*, '(A, I0, A, I0, A, G12.5)') &
            "  -> Analisando frequencia ", i_freq, "/", model%n_freq, ": omega = ", freq

        ! (a) Montagem paralela (OpenMP) das matrizes de influência [H] e [G]
        call assemble_hg_matrices(model, elem_gauss, freq, H_mat, G_mat)

        ! (b) Aplicação das condições de contorno: [H]{u} = [G]{q}  ==>  [A]{x} = {b}
        call apply_boundary_conditions(model, H_mat, G_mat, A_mat, rhs_sol)

        ! (c) Resolução do sistema linear complexo [A]{x} = {b} via LAPACK (ZGESV)
        call solve_complex_system_lapack(A_mat, rhs_sol, model%n_nodes)

        ! (d) Recuperação de {u} e {q} no contorno e cálculo nos pontos internos
        call recover_fields_and_internal_points(model, elem_gauss, freq, rhs_sol, &
                                                potential, flux, internal_potential)

        ! (e) Impressão dos resultados em cube6b.out e disp_trac.dat
        call write_frequency_results(unit_out, unit_dt, model, freq, &
                                     potential, flux, internal_potential)
    end do

    ! 5. Fechamento dos arquivos e desalocação limpa de toda a memória dinâmica
    close(unit_in)
    close(unit_out)
    close(unit_dt)

    deallocate(elem_gauss, H_mat, G_mat, A_mat, rhs_sol, potential, flux, internal_potential)
    call free_bem_model(model)

    call system_clock(clock_end)
    t_end = real(clock_end - clock_start, dp) / real(max(1, clock_rate), dp)
    !$ t_end = omp_get_wtime() - t_start

    write(*, '(A, F10.4, A)') "  Concluido com sucesso em ", t_end, " s."

end program quadthsh
