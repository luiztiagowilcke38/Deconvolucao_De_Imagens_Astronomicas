!============================================================================
! Módulo: mod_drizzle
! Arquivo: mod_drizzle.f90
! Propósito: Combinação de múltiplas exposições astronômicas com dithering
!   usando o algoritmo Drizzle (Variable-Pixel Linear Reconstruction)
! Autor: Luiz Tiago Wilcke
! Capítulo: Métodos Numéricos para Imageamento Astronômico de Alta Resolução
! Referência: Fruchter & Hook (2002), PASP 114:144; Gonzaga et al. (2012) STScI
!
! Teoria:
!   Cada pixel de entrada é mapeado na grade de saída via transformação
!   geométrica T (rotação + translação). O peso de contribuição é a área
!   de sobreposição entre o pixel mapeado (de tamanho drop_frac) e o
!   pixel de saída (de tamanho 1). A imagem final é a média ponderada:
!     I_out(u,v) = sum_exp[w(u,v,exp) * I_in(i,j,exp)] / sum_exp[w(u,v,exp)]
!============================================================================
module mod_drizzle
  implicit none
  private
  public :: tipo_exposicao, drizzle_combinar, alocar_exposicao

  integer, parameter :: dp = kind(1.0d0)

  !--------------------------------------------------------------------------
  ! Tipo derivado: tipo_exposicao
  ! Encapsula dados de uma única exposição para o algoritmo Drizzle
  !--------------------------------------------------------------------------
  type :: tipo_exposicao
    real(dp), allocatable :: imagem(:,:)     ! Dados calibrados (e-/s)
    real(dp), allocatable :: peso_mapa(:,:)  ! Mapa de qualidade [0,1]
    real(dp) :: dx                           ! Offset de dither em x (pixels)
    real(dp) :: dy                           ! Offset de dither em y (pixels)
    real(dp) :: theta                        ! Rotação em radianos
    real(dp) :: escala                       ! Fator de escala (1.0 = nominal)
  end type tipo_exposicao

contains

  !--------------------------------------------------------------------------
  ! Subrotina: alocar_exposicao
  ! Propósito: Aloca e inicializa uma exposição com parâmetros de dither
  !--------------------------------------------------------------------------
  subroutine alocar_exposicao(exp, N, M, dx, dy, theta)
    type(tipo_exposicao), intent(out) :: exp
    integer,  intent(in) :: N, M
    real(dp), intent(in) :: dx, dy, theta
    allocate(exp%imagem(N,M), exp%peso_mapa(N,M))
    exp%imagem    = 0.0_dp
    exp%peso_mapa = 1.0_dp  ! Todos os pixels com peso máximo por padrão
    exp%dx    = dx
    exp%dy    = dy
    exp%theta = theta
    exp%escala = 1.0_dp
  end subroutine alocar_exposicao

  !--------------------------------------------------------------------------
  ! Função pura: sobreposicao_1d
  ! Propósito: Comprimento da sobreposição entre dois intervalos [a,a+da] e [b,b+db]
  !--------------------------------------------------------------------------
  pure function sobreposicao_1d(centro_in, meia_drop, centro_out) result(ov)
    real(dp), intent(in) :: centro_in, meia_drop, centro_out
    real(dp) :: ov
    ov = min(centro_in + meia_drop, centro_out + 0.5_dp) - &
         max(centro_in - meia_drop, centro_out - 0.5_dp)
    ov = max(ov, 0.0_dp)
  end function sobreposicao_1d

  !--------------------------------------------------------------------------
  ! Subrotina: drizzle_combinar
  ! Propósito: Implementa o algoritmo Drizzle para combinar N exposições
  !
  ! Entrada:
  !   exposicoes(:) -- vetor de type(tipo_exposicao) com cada exposição
  !   N_out, M_out  -- dimensões da imagem de saída
  !   escala_out    -- fator de escala: pixel_out = pixel_in * escala_out
  !                    ex: escala_out=0.5 => pixel de saída 2x menor (maior rez)
  !   drop_frac     -- "dropsize": fração do pixel de entrada que contribui
  !                    (0.8 típico; 1.0 = interlacing simples)
  ! Saída:
  !   img_out(N_out,M_out)  -- imagem mosaicada de alta resolução
  !   peso_out(N_out,M_out) -- mapa de pesos acumulados (cobertura)
  !--------------------------------------------------------------------------
  subroutine drizzle_combinar(exposicoes, N_out, M_out, escala_out, &
                               drop_frac, img_out, peso_out)
    type(tipo_exposicao), intent(in)  :: exposicoes(:)
    integer,  intent(in)  :: N_out, M_out
    real(dp), intent(in)  :: escala_out, drop_frac
    real(dp), intent(out) :: img_out(N_out, M_out)
    real(dp), intent(out) :: peso_out(N_out, M_out)

    integer  :: n_exp, iexp, N_in, M_in
    integer  :: i_in, j_in, i_out, j_out
    integer  :: i_min, i_max, j_min, j_max
    real(dp) :: xm, ym           ! Posição mapeada do pixel de entrada
    real(dp) :: cos_t, sin_t
    real(dp) :: x_c, y_c, xr, yr
    real(dp) :: ov_x, ov_y, overlap, meia_drop
    real(dp) :: peso_pixel

    img_out  = 0.0_dp
    peso_out = 0.0_dp

    n_exp     = size(exposicoes)
    meia_drop = drop_frac / (2.0_dp * escala_out)

    do iexp = 1, n_exp
      N_in = size(exposicoes(iexp)%imagem, 1)
      M_in = size(exposicoes(iexp)%imagem, 2)

      cos_t = cos(exposicoes(iexp)%theta)
      sin_t = sin(exposicoes(iexp)%theta)
      x_c   = real(N_in, dp) * 0.5_dp
      y_c   = real(M_in, dp) * 0.5_dp

      do j_in = 1, M_in
        do i_in = 1, N_in
          peso_pixel = exposicoes(iexp)%peso_mapa(i_in, j_in)
          if (peso_pixel <= 0.0_dp) cycle

          ! Mapeamento geométrico: rotação em torno do centro + offset de dither
          xr = real(i_in, dp) - x_c
          yr = real(j_in, dp) - y_c
          xm = (cos_t*xr - sin_t*yr + x_c + exposicoes(iexp)%dx) / escala_out &
               + real(N_out,dp)*0.5_dp
          ym = (sin_t*xr + cos_t*yr + y_c + exposicoes(iexp)%dy) / escala_out &
               + real(M_out,dp)*0.5_dp

          ! Pixels de saída candidatos (região de suporte da gota)
          i_min = max(1,     floor(xm - meia_drop - 1.0_dp))
          i_max = min(N_out, ceiling(xm + meia_drop + 1.0_dp))
          j_min = max(1,     floor(ym - meia_drop - 1.0_dp))
          j_max = min(M_out, ceiling(ym + meia_drop + 1.0_dp))

          do j_out = j_min, j_max
            do i_out = i_min, i_max
              ! Área de sobreposição da gota com o pixel de saída
              ov_x = sobreposicao_1d(xm, meia_drop, real(i_out,dp))
              ov_y = sobreposicao_1d(ym, meia_drop, real(j_out,dp))
              overlap = ov_x * ov_y
              if (overlap <= 0.0_dp) cycle

              img_out(i_out, j_out)  = img_out(i_out, j_out) + &
                                       overlap * peso_pixel * &
                                       exposicoes(iexp)%imagem(i_in, j_in)
              peso_out(i_out, j_out) = peso_out(i_out, j_out) + &
                                       overlap * peso_pixel
            end do
          end do

        end do
      end do
      write(*,'(A,I3,A,I3)') '  Drizzle: exposição ', iexp, ' de ', n_exp
    end do

    ! Normaliza pela soma de pesos (média ponderada)
    where (peso_out > 1.0e-15_dp)
      img_out = img_out / peso_out
    elsewhere
      img_out = 0.0_dp
    end where

  end subroutine drizzle_combinar

end module mod_drizzle
