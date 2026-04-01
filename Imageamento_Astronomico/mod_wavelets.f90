!============================================================================
! Módulo: mod_wavelets
! Arquivo: mod_wavelets.f90
! Propósito: Remoção de ruído por ondeletas Haar 2D com limiarização suave
!   (soft thresholding Donoho-Johnstone)
! Autor: Luiz Tiago Wilcke
! Capítulo: Métodos Numéricos para Imageamento Astronômico de Alta Resolução
! Referência: Donoho & Johnstone (1994), Biometrika 81(3):425-455
!
! Teoria:
!   - Decompõe imagem em sub-bandas (LL, LH, HL, HH) via ondeletas Haar 2D
!   - Ruído concentra-se em coeficientes de detalhe de pequena amplitude
!   - Limiar universal: lambda = sigma_n * sqrt(2 * ln(N))
!   - Soft threshold: S_lambda(w) = sign(w)*max(|w|-lambda, 0)
!   - Sigma estimado pela MAD dos coeficientes HH: sigma = MAD/0.6745
!============================================================================
module mod_wavelets
  implicit none
  private
  public :: dwt2d_haar, idwt2d_haar, denoise_wavelet

  integer, parameter :: dp = kind(1.0d0)

contains

  !--------------------------------------------------------------------------
  ! Subrotina: dwt2d_haar
  ! Propósito: Transformada Discreta de Ondeleta Haar 2D — 1 nível
  ! Filtros de Haar: h = [1,1]/sqrt(2) (escala), g = [1,-1]/sqrt(2) (detalhe)
  ! Saída in-place (4 sub-bandas no array original):
  !   [LL | LH]   (colunas: 1:M/2 = baixa freq, M/2+1:M = alta freq)
  !   [HL | HH]   (linhas:  1:N/2 = baixa freq, N/2+1:N = alta freq)
  !--------------------------------------------------------------------------
  subroutine dwt2d_haar(img)
    real(dp), intent(inout) :: img(:,:)

    integer :: N, M, N2, M2, i, j
    real(dp), allocatable :: tmp(:,:)
    real(dp) :: s, d
    real(dp), parameter :: inv_sqrt2 = 0.70710678118654752_dp

    N = size(img,1);  M = size(img,2)
    N2 = N/2;          M2 = M/2
    allocate(tmp(N,M))
    tmp = img

    ! --- Passo 1: filtro ao longo das linhas (dimensão j) ---
    do i = 1, N
      do j = 1, M2
        s = (tmp(i, 2*j-1) + tmp(i, 2*j)) * inv_sqrt2
        d = (tmp(i, 2*j-1) - tmp(i, 2*j)) * inv_sqrt2
        img(i, j)    = s   ! coef. de escala (baixa frequência)
        img(i, j+M2) = d   ! coef. de detalhe (alta frequência)
      end do
    end do

    tmp = img

    ! --- Passo 2: filtro ao longo das colunas (dimensão i) ---
    do j = 1, M
      do i = 1, N2
        s = (tmp(2*i-1, j) + tmp(2*i, j)) * inv_sqrt2
        d = (tmp(2*i-1, j) - tmp(2*i, j)) * inv_sqrt2
        img(i,    j) = s
        img(i+N2, j) = d
      end do
    end do

    deallocate(tmp)
  end subroutine dwt2d_haar

  !--------------------------------------------------------------------------
  ! Subrotina: idwt2d_haar
  ! Propósito: Transformada Discreta de Ondeleta Haar 2D Inversa — 1 nível
  !--------------------------------------------------------------------------
  subroutine idwt2d_haar(img)
    real(dp), intent(inout) :: img(:,:)

    integer :: N, M, N2, M2, i, j
    real(dp), allocatable :: tmp(:,:)
    real(dp) :: s, d
    real(dp), parameter :: inv_sqrt2 = 0.70710678118654752_dp

    N = size(img,1);  M = size(img,2)
    N2 = N/2;          M2 = M/2
    allocate(tmp(N,M))
    tmp = img

    ! --- Reconstrução ao longo das colunas ---
    do j = 1, M
      do i = 1, N2
        s = tmp(i,    j)
        d = tmp(i+N2, j)
        img(2*i-1, j) = (s + d) * inv_sqrt2
        img(2*i,   j) = (s - d) * inv_sqrt2
      end do
    end do

    tmp = img

    ! --- Reconstrução ao longo das linhas ---
    do i = 1, N
      do j = 1, M2
        s = tmp(i, j)
        d = tmp(i, j+M2)
        img(i, 2*j-1) = (s + d) * inv_sqrt2
        img(i, 2*j)   = (s - d) * inv_sqrt2
      end do
    end do

    deallocate(tmp)
  end subroutine idwt2d_haar

  !--------------------------------------------------------------------------
  ! Subrotina: denoise_wavelet
  ! Propósito: Denoising por limiarização suave de ondeletas Haar 2D
  ! Entrada/Saída:
  !   img(:,:)      -- imagem ruidosa (modificada in-place)
  ! Entrada:
  !   fator_limiar  -- multiplicador do limiar universal (padrão: 1.0)
  !                    valores > 1: mais suavização; < 1: menos suavização
  !--------------------------------------------------------------------------
  subroutine denoise_wavelet(img, fator_limiar)
    real(dp), intent(inout) :: img(:,:)
    real(dp), intent(in)    :: fator_limiar

    integer :: N, M, N2, M2, i, j, n_hh, k
    real(dp) :: sigma_mad, limiar, mediana
    real(dp), allocatable :: coef_hh(:)

    N = size(img,1);  M = size(img,2)
    N2 = N/2;          M2 = M/2

    ! Decomposição Haar 2D (1 nível)
    call dwt2d_haar(img)

    ! --- Estimativa do ruído via MAD dos coeficientes HH (diagonal) ---
    n_hh = N2 * M2
    allocate(coef_hh(n_hh))
    k = 0
    do j = M2+1, M
      do i = N2+1, N
        k = k + 1
        coef_hh(k) = abs(img(i,j))
      end do
    end do

    ! Ordena para calcular mediana
    call ordenar_real(coef_hh, n_hh)
    mediana = coef_hh(n_hh/2 + 1)

    ! Relação MAD -> sigma Gaussiano: sigma = MAD / 0.6745
    sigma_mad = mediana / 0.6745_dp

    ! Limiar universal de Donoho-Johnstone: lambda = sigma * sqrt(2*ln(N))
    limiar = fator_limiar * sigma_mad * sqrt(2.0_dp * log(real(N*M, dp)))

    write(*,'(A,F8.4,A,ES12.5)') '  [Wavelet] sigma_MAD = ', sigma_mad, &
                                  '   limiar = ', limiar

    ! --- Soft thresholding em todos os coeficientes de detalhe ---
    do j = 1, M
      do i = 1, N
        ! Preserva sub-banda LL (aproximação grosseira)
        if (i <= N2 .and. j <= M2) cycle
        ! S_lambda(w) = sign(w) * max(|w| - lambda, 0)
        if (abs(img(i,j)) < limiar) then
          img(i,j) = 0.0_dp
        else
          img(i,j) = img(i,j) - sign(limiar, img(i,j))
        end if
      end do
    end do

    ! Reconstrução (DWT Haar inversa)
    call idwt2d_haar(img)

    deallocate(coef_hh)

  contains
    ! Insertion sort para arrays pequenos (coef. HH)
    subroutine ordenar_real(a, na)
      real(dp), intent(inout) :: a(:)
      integer,  intent(in)    :: na
      integer  :: ii, jj
      real(dp) :: tmp
      do ii = 2, na
        tmp = a(ii);  jj = ii - 1
        do while (jj >= 1 .and. a(jj) > tmp)
          a(jj+1) = a(jj);  jj = jj - 1
        end do
        a(jj+1) = tmp
      end do
    end subroutine ordenar_real

  end subroutine denoise_wavelet

end module mod_wavelets
