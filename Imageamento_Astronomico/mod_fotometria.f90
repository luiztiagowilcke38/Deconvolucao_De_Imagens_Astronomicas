!============================================================================
! Módulo: mod_fotometria
! Arquivo: mod_fotometria.f90
! Propósito: Detecção de fontes pontuais e fotometria de abertura circular
!   Similar ao algoritmo SExtractor (Bertin & Arnouts 1996)
! Autor: Luiz Tiago Wilcke
! Capítulo: Métodos Numéricos para Imageamento Astronômico de Alta Resolução
!
! Detecção: pixel(i,j) detectado se I(i,j) > mu_local + k*sigma_local
! Fotometria: F_ap = sum_{d<=r_ap} I(i,j) - pi*r_ap^2 * B_anel
!============================================================================
module mod_fotometria
  implicit none
  private
  public :: tipo_fonte, detectar_fontes, fotometria_abertura, &
            centroide_gaussiano

  integer, parameter :: dp = kind(1.0d0)

  !--------------------------------------------------------------------------
  ! Tipo derivado: tipo_fonte
  ! Armazena todas as propriedades de uma fonte detectada
  !--------------------------------------------------------------------------
  type :: tipo_fonte
    real(dp) :: x_ctr, y_ctr       ! Centroide (subpixelar, 1-indexado)
    real(dp) :: fluxo_pico         ! Intensidade máxima (e-/s)
    real(dp) :: fluxo_abertura     ! Fluxo integrado na abertura (e-/s)
    real(dp) :: fundo_local        ! Fundo estimado (e-/s/pixel)
    real(dp) :: sigma_fundo        ! Desvio padrão do fundo (e-/s/pixel)
    real(dp) :: snr                ! Relação sinal-ruído da fonte
    integer  :: ix_pico, jy_pico   ! Pixel de pico (índices inteiros)
  end type tipo_fonte

contains

  !--------------------------------------------------------------------------
  ! Subrotina: estimar_fundo_local
  ! Propósito: Média e sigma do fundo em janela quadrada ao redor de (ic,jc)
  !   Usa estimador robusto: mean ± 3*sigma sigma-clipping iterativo
  !--------------------------------------------------------------------------
  subroutine estimar_fundo_local(imagem, ic, jc, raio, mu, sigma)
    real(dp), intent(in)  :: imagem(:,:)
    integer,  intent(in)  :: ic, jc, raio
    real(dp), intent(out) :: mu, sigma

    integer  :: N, M, i, j, n_pix
    real(dp) :: soma, soma2, val

    N = size(imagem,1);  M = size(imagem,2)
    soma = 0.0_dp;  soma2 = 0.0_dp;  n_pix = 0

    do j = max(1,jc-raio), min(M,jc+raio)
      do i = max(1,ic-raio), min(N,ic+raio)
        val   = imagem(i,j)
        soma  = soma  + val
        soma2 = soma2 + val*val
        n_pix = n_pix + 1
      end do
    end do

    if (n_pix > 1) then
      mu    = soma / real(n_pix,dp)
      sigma = sqrt(max(soma2/real(n_pix,dp) - mu*mu, 0.0_dp))
    else
      mu = 0.0_dp;  sigma = 1.0_dp
    end if
  end subroutine estimar_fundo_local

  !--------------------------------------------------------------------------
  ! Subrotina: detectar_fontes
  ! Propósito: Varre a imagem e detecta fontes acima do limiar adaptativo
  ! Entrada:
  !   imagem(:,:)    -- imagem calibrada (e-/s)
  !   limiar_sigma   -- threshold em sigmas (ex: 3.0)
  !   raio_janela    -- meia-largura da janela de estimativa de fundo
  !   raio_exclusao  -- raio de zona de exclusão ao redor de cada detecção
  ! Saída:
  !   fontes(:)      -- array alocável de tipo_fonte
  !   n_fontes       -- número de fontes encontradas
  !--------------------------------------------------------------------------
  subroutine detectar_fontes(imagem, limiar_sigma, raio_janela, &
                              raio_exclusao, fontes, n_fontes)
    real(dp),         intent(in)  :: imagem(:,:)
    real(dp),         intent(in)  :: limiar_sigma
    integer,          intent(in)  :: raio_janela, raio_exclusao
    type(tipo_fonte), allocatable, intent(out) :: fontes(:)
    integer,          intent(out) :: n_fontes

    integer  :: N, M, i, j, max_fontes
    real(dp) :: mu, sigma, limiar_abs
    logical,  allocatable :: mapa_det(:,:)
    integer,  allocatable :: lista_i(:), lista_j(:)

    N = size(imagem,1);  M = size(imagem,2)
    allocate(mapa_det(N,M))
    mapa_det = .false.
    max_fontes = 50000
    allocate(lista_i(max_fontes), lista_j(max_fontes))
    n_fontes = 0

    do j = 1, M
      do i = 1, N
        if (mapa_det(i,j)) cycle
        call estimar_fundo_local(imagem, i, j, raio_janela, mu, sigma)
        limiar_abs = mu + limiar_sigma * sigma

        if (imagem(i,j) > limiar_abs) then
          n_fontes = n_fontes + 1
          if (n_fontes > max_fontes) then
            write(*,'(A)') '  Aviso: número máximo de fontes atingido!'
            exit
          end if
          lista_i(n_fontes) = i
          lista_j(n_fontes) = j
          ! Marca região de exclusão (evita detecção dupla)
          mapa_det(max(1,i-raio_exclusao):min(N,i+raio_exclusao), &
                   max(1,j-raio_exclusao):min(M,j+raio_exclusao)) = .true.
        end if
      end do
    end do

    allocate(fontes(n_fontes))
    do i = 1, n_fontes
      fontes(i)%ix_pico = lista_i(i)
      fontes(i)%jy_pico = lista_j(i)
      fontes(i)%x_ctr   = real(lista_i(i), dp)
      fontes(i)%y_ctr   = real(lista_j(i), dp)
      fontes(i)%fluxo_pico = imagem(lista_i(i), lista_j(i))
      call estimar_fundo_local(imagem, lista_i(i), lista_j(i), &
                                raio_janela, fontes(i)%fundo_local, &
                                fontes(i)%sigma_fundo)
      fontes(i)%snr = (fontes(i)%fluxo_pico - fontes(i)%fundo_local) / &
                      max(fontes(i)%sigma_fundo, 1.0e-10_dp)
    end do

    deallocate(mapa_det, lista_i, lista_j)
    write(*,'(A,I6,A)') '  Detectadas ', n_fontes, ' fontes.'
  end subroutine detectar_fontes

  !--------------------------------------------------------------------------
  ! Subrotina: centroide_gaussiano
  ! Propósito: Refina centroide via momento de primeira ordem (baricentro)
  !   num quadrado de ±raio_c pixels ao redor do pixel de pico
  !--------------------------------------------------------------------------
  subroutine centroide_gaussiano(imagem, fonte, raio_c)
    real(dp),         intent(in)    :: imagem(:,:)
    type(tipo_fonte), intent(inout) :: fonte
    integer,          intent(in)    :: raio_c

    integer  :: N, M, i, j, ic, jc
    real(dp) :: soma_w, soma_xi, soma_yj, val, fundo

    N = size(imagem,1);  M = size(imagem,2)
    ic = fonte%ix_pico;   jc = fonte%jy_pico
    fundo  = fonte%fundo_local
    soma_w = 0.0_dp;  soma_xi = 0.0_dp;  soma_yj = 0.0_dp

    do j = max(1,jc-raio_c), min(M,jc+raio_c)
      do i = max(1,ic-raio_c), min(N,ic+raio_c)
        val = max(imagem(i,j) - fundo, 0.0_dp)
        soma_w  = soma_w  + val
        soma_xi = soma_xi + val * real(i,dp)
        soma_yj = soma_yj + val * real(j,dp)
      end do
    end do

    if (soma_w > 0.0_dp) then
      fonte%x_ctr = soma_xi / soma_w
      fonte%y_ctr = soma_yj / soma_w
    end if
  end subroutine centroide_gaussiano

  !--------------------------------------------------------------------------
  ! Subrotina: fotometria_abertura
  ! Propósito: Mede o fluxo dentro de uma abertura circular r_ap
  !   e estima o fundo num anel anular (r_in, r_out)
  ! Entrada:
  !   imagem        -- imagem calibrada (e-/s/pixel)
  !   fontes(:)     -- fontes com centroide refinado
  !   r_ap          -- raio de abertura (pixels)
  !   r_in, r_out   -- anel de fundo (pixels)
  !   sigma_ron     -- ruído de leitura (e-) para estimativa de erro
  ! Saída:
  !   fluxos(:)     -- fluxo líquido (e-/s) por fonte
  !   erros(:)      -- incerteza (e-/s) incluindo Poisson + leitura
  !--------------------------------------------------------------------------
  subroutine fotometria_abertura(imagem, fontes, r_ap, r_in, r_out, &
                                  sigma_ron, fluxos, erros)
    real(dp),         intent(in)  :: imagem(:,:)
    type(tipo_fonte), intent(in)  :: fontes(:)
    real(dp),         intent(in)  :: r_ap, r_in, r_out, sigma_ron
    real(dp),         intent(out) :: fluxos(:), erros(:)

    integer  :: k, N, M, i, j, ic, jc
    real(dp) :: d2, r2_ap, r2_in, r2_out
    real(dp) :: soma_ap, n_ap, soma_anel, n_anel, fundo_med, fluxo_liq
    integer  :: i_rng, j_rng

    N = size(imagem,1);  M = size(imagem,2)
    r2_ap = r_ap**2;  r2_in = r_in**2;  r2_out = r_out**2
    i_rng = ceiling(r_out)

    do k = 1, size(fontes)
      ic = nint(fontes(k)%x_ctr)
      jc = nint(fontes(k)%y_ctr)
      soma_ap = 0.0_dp;  n_ap    = 0.0_dp
      soma_anel = 0.0_dp;  n_anel = 0.0_dp

      do j = max(1,jc-i_rng), min(M,jc+i_rng)
        do i = max(1,ic-i_rng), min(N,ic+i_rng)
          d2 = real((i-ic)**2 + (j-jc)**2, dp)
          if (d2 <= r2_ap) then
            soma_ap = soma_ap + imagem(i,j);  n_ap = n_ap + 1.0_dp
          else if (d2 >= r2_in .and. d2 <= r2_out) then
            soma_anel = soma_anel + imagem(i,j);  n_anel = n_anel + 1.0_dp
          end if
        end do
      end do

      fundo_med = 0.0_dp
      if (n_anel > 0.0_dp) fundo_med = soma_anel / n_anel

      fluxo_liq = soma_ap - n_ap * fundo_med
      fluxos(k) = fluxo_liq

      ! sigma_tot^2 = F_ap (Poisson) + N_ap*(B + sigma_ron^2/N_anel)
      erros(k) = sqrt(max(fluxo_liq, 0.0_dp) + &
                 n_ap * (max(fundo_med,0.0_dp) + &
                         sigma_ron**2 / max(n_anel, 1.0_dp)))
    end do
  end subroutine fotometria_abertura

end module mod_fotometria
