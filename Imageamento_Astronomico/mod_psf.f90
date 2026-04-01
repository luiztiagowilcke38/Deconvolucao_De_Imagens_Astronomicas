!============================================================================
! Módulo: mod_psf
! Arquivo: mod_psf.f90
! Propósito: Geração de PSF gaussiana 2D e modelos de ruído astronômico
!   (Poisson + leitura), representativos dos detectores HgCdTe do JWST.
! Autor: Luiz Tiago Wilcke
! Capítulo: Métodos Numéricos para Imageamento Astronômico de Alta Resolução
!============================================================================
module mod_psf
  implicit none
  private
  public :: gerar_psf_gaussiana, gerar_psf_moffat, &
            adicionar_ruido_poisson, adicionar_ruido_leitura

  integer,  parameter :: dp = kind(1.0d0)
  real(dp), parameter :: PI = 3.14159265358979323846_dp

contains

  !--------------------------------------------------------------------------
  ! Subrotina: gerar_psf_gaussiana
  ! Propósito: Gera PSF gaussiana 2D isótropa normalizada
  !   PSF(x,y) = exp(-(x^2+y^2)/(2*sigma^2)) / (2*pi*sigma^2)
  ! Entrada:
  !   raio   -- meia-largura da janela em pixels
  !   sigma  -- desvio padrão em pixels  (FWHM = 2.3548 * sigma)
  ! Saída:
  !   psf(:,:) -- array alocável (2*raio+1 x 2*raio+1), soma = 1
  !--------------------------------------------------------------------------
  subroutine gerar_psf_gaussiana(raio, sigma, psf)
    integer,  intent(in)  :: raio
    real(dp), intent(in)  :: sigma
    real(dp), allocatable, intent(out) :: psf(:,:)

    integer  :: n, i, j, ci, cj
    real(dp) :: dx, dy

    n  = 2*raio + 1
    ci = raio + 1
    cj = raio + 1
    allocate(psf(n,n))

    do j = 1, n
      do i = 1, n
        dx = real(i - ci, dp)
        dy = real(j - cj, dp)
        psf(i,j) = exp(-(dx**2 + dy**2) / (2.0_dp * sigma**2))
      end do
    end do

    ! Normaliza para conservação de fluxo (soma = 1)
    psf = psf / sum(psf)
  end subroutine gerar_psf_gaussiana

  !--------------------------------------------------------------------------
  ! Subrotina: gerar_psf_moffat
  ! Propósito: Gera PSF de Moffat 2D — modelo mais realista do seeing
  !   PSF_Moffat(r) = (beta-1)/(pi*alpha^2) * (1 + r^2/alpha^2)^(-beta)
  !   FWHM = 2*alpha*sqrt(2^(1/beta) - 1)
  ! Entrada:
  !   raio   -- meia-largura da janela em pixels
  !   alpha  -- parâmetro de escala (pixels)
  !   beta   -- índice de decaimento (>1; valores típicos: 2-5)
  ! Saída:
  !   psf(:,:) -- array alocável normalizado
  !--------------------------------------------------------------------------
  subroutine gerar_psf_moffat(raio, alpha, beta, psf)
    integer,  intent(in)  :: raio
    real(dp), intent(in)  :: alpha, beta
    real(dp), allocatable, intent(out) :: psf(:,:)

    integer  :: n, i, j, ci, cj
    real(dp) :: dx, dy, r2, alpha2

    n  = 2*raio + 1
    ci = raio + 1;  cj = raio + 1
    alpha2 = alpha**2
    allocate(psf(n,n))

    do j = 1, n
      do i = 1, n
        dx = real(i - ci, dp)
        dy = real(j - cj, dp)
        r2 = dx**2 + dy**2
        psf(i,j) = (1.0_dp + r2/alpha2)**(-beta)
      end do
    end do

    psf = psf / sum(psf)
  end subroutine gerar_psf_moffat

  !--------------------------------------------------------------------------
  ! Subrotina: adicionar_ruido_poisson
  ! Propósito: Adiciona ruído de Poisson via aproximação gaussiana N(0,sqrt(I))
  !   Válida para n_fótons >> 1 (n > 20 e-).
  !   Modelo: sigma_Poisson(i,j) = sqrt(I(i,j))  [unidades: e-]
  ! Entrada/Saída:
  !   imagem(:,:) -- imagem em elétrons (modificada in-place)
  !--------------------------------------------------------------------------
  subroutine adicionar_ruido_poisson(imagem)
    real(dp), intent(inout) :: imagem(:,:)

    integer  :: i, j, N, M
    real(dp) :: sigma_local, u1, u2, z

    N = size(imagem, 1)
    M = size(imagem, 2)

    do j = 1, M
      do i = 1, N
        if (imagem(i,j) > 0.0_dp) then
          sigma_local = sqrt(imagem(i,j))
          ! Transformação de Box-Muller: gera z ~ N(0,1)
          call random_number(u1)
          call random_number(u2)
          u1 = max(u1, 1.0e-15_dp)
          z = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * PI * u2)
          imagem(i,j) = imagem(i,j) + sigma_local * z
          ! Detector não registra carga negativa
          imagem(i,j) = max(imagem(i,j), 0.0_dp)
        end if
      end do
    end do
  end subroutine adicionar_ruido_poisson

  !--------------------------------------------------------------------------
  ! Subrotina: adicionar_ruido_leitura
  ! Propósito: Adiciona ruído de leitura gaussiano (sigma_ron e- rms)
  !   JWST NIRCam modo CDS: sigma_ron ~ 6 e-
  !   JWST NIRISS  modo fowler-16: sigma_ron ~ 3.5 e-
  ! Entrada/Saída:
  !   imagem(:,:) -- imagem em elétrons (modificada in-place)
  ! Entrada:
  !   sigma_ron   -- ruído de leitura em elétrons rms
  !--------------------------------------------------------------------------
  subroutine adicionar_ruido_leitura(imagem, sigma_ron)
    real(dp), intent(inout) :: imagem(:,:)
    real(dp), intent(in)    :: sigma_ron

    integer  :: i, j, N, M
    real(dp) :: u1, u2, z

    N = size(imagem, 1)
    M = size(imagem, 2)

    do j = 1, M
      do i = 1, N
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-15_dp)
        z = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * PI * u2)
        imagem(i,j) = imagem(i,j) + sigma_ron * z
      end do
    end do
  end subroutine adicionar_ruido_leitura

end module mod_psf
