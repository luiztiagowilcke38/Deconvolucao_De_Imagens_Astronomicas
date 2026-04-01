!============================================================================
! Módulo: mod_fft
! Arquivo: mod_fft.f90
! Propósito: Transformada Rápida de Fourier (FFT) 1D e 2D
!   Algoritmo: Cooley-Tukey radix-2 DIT (Decimation In Time)
!   A DFT 2D é separável: aplica-se FFT1D em linhas e depois em colunas.
! Autor: Luiz Tiago Wilcke
! Complexidade: O(N*log2(N)) por dimensão
! Pré-condição: tamanho N deve ser potência de 2
!============================================================================
module mod_fft
  implicit none
  private
  public :: fft1d, fft2d, ifft2d, convolver_via_fft

  integer,  parameter :: dp = kind(1.0d0)
  real(dp), parameter :: PI = 3.14159265358979323846_dp

contains

  !--------------------------------------------------------------------------
  ! Subrotina: fft1d
  ! Propósito: FFT 1D in-place de Cooley-Tukey (radix-2 DIT)
  ! Entrada/Saída:
  !   x(:)  -- array complexo de comprimento N = 2^m (modificado in-place)
  !   inver -- se .true., calcula a IFFT (divide por N ao final)
  ! Derivação:
  !   X[k] = X_par[k] + W_N^k * X_impar[k],  W_N = exp(-2pi*i/N)
  !   Reordenamento bit-reversal seguido de N/2 estágios butterfly
  !--------------------------------------------------------------------------
  subroutine fft1d(x, inver)
    complex(dp), intent(inout) :: x(:)
    logical,     intent(in)    :: inver

    integer     :: N, i, j, k, m, mmax, istep
    complex(dp) :: temp, w, wp
    real(dp)    :: theta

    N = size(x)

    ! --- Permutação bit-reversal ---
    j = 1
    do i = 1, N-1
      if (i < j) then
        temp = x(j);  x(j) = x(i);  x(i) = temp
      end if
      m = N / 2
      do while (m >= 2 .and. j > m)
        j = j - m;  m = m / 2
      end do
      j = j + m
    end do

    ! --- Estágios butterfly ---
    mmax = 1
    do while (mmax < N)
      istep = 2 * mmax
      ! Fator de giro: W = exp(-i*pi/mmax) para FFT direta
      if (inver) then
        theta =  PI / real(mmax, dp)
      else
        theta = -PI / real(mmax, dp)
      end if
      wp = cmplx(cos(theta), sin(theta), kind=dp)
      w  = cmplx(1.0_dp,     0.0_dp,    kind=dp)

      do m = 1, mmax
        do i = m, N, istep
          k    = i + mmax
          temp = w * x(k)
          x(k) = x(i) - temp
          x(i) = x(i) + temp
        end do
        w = w * wp
      end do
      mmax = istep
    end do

    ! Divisão por N para IFFT (convenção de Parseval)
    if (inver) x = x / real(N, dp)
  end subroutine fft1d

  !--------------------------------------------------------------------------
  ! Subrotina: fft2d
  ! Propósito: FFT 2D pela separabilidade: FFT1D em linhas + colunas
  ! Entrada/Saída:
  !   dados(N,M) -- array complexo 2D (in-place)
  !   inver      -- se .true., calcula IFFT2D
  ! Complexidade: O(N*M*(log2 N + log2 M))
  !--------------------------------------------------------------------------
  subroutine fft2d(dados, inver)
    complex(dp), intent(inout) :: dados(:,:)
    logical,     intent(in)    :: inver

    integer :: N, M, i, j
    complex(dp), allocatable :: linha(:), col(:)

    N = size(dados, 1);  M = size(dados, 2)
    allocate(linha(M), col(N))

    ! FFT ao longo das linhas (dimensão 2 — colunas do array, contíguas)
    do i = 1, N
      linha = dados(i,:)
      call fft1d(linha, inver)
      dados(i,:) = linha
    end do

    ! FFT ao longo das colunas (dimensão 1)
    do j = 1, M
      col = dados(:,j)
      call fft1d(col, inver)
      dados(:,j) = col
    end do

    deallocate(linha, col)
  end subroutine fft2d

  !--------------------------------------------------------------------------
  ! Subrotina: ifft2d — atalho para FFT2D inversa
  !--------------------------------------------------------------------------
  subroutine ifft2d(dados)
    complex(dp), intent(inout) :: dados(:,:)
    call fft2d(dados, inver=.true.)
  end subroutine ifft2d

  !--------------------------------------------------------------------------
  ! Subrotina: convolver_via_fft
  ! Propósito: Convolução 2D eficiente via multiplicação no espaço de Fourier
  !   Teorema da Convolução: I_obs = PSF * I_true  <=>  F(I_obs) = F(PSF)*F(I_true)
  ! Entrada:
  !   imagem(N,M)    -- imagem de entrada (real, dp)
  !   psf_pad(N,M)   -- PSF com zero-padding até o tamanho da imagem
  ! Saída:
  !   resultado(N,M) -- imagem convoluída
  ! Nota: N e M devem ser potências de 2 para FFT radix-2
  ! Complexidade: O(N*M*log(N*M)) vs O(N^2*M^2) força bruta
  !--------------------------------------------------------------------------
  subroutine convolver_via_fft(imagem, psf_pad, resultado)
    real(dp), intent(in)  :: imagem(:,:), psf_pad(:,:)
    real(dp), intent(out) :: resultado(:,:)

    integer :: N, M
    complex(dp), allocatable :: F_img(:,:), F_psf(:,:)

    N = size(imagem, 1);  M = size(imagem, 2)
    allocate(F_img(N,M), F_psf(N,M))

    ! Converte para complexo
    F_img = cmplx(imagem,   0.0_dp, kind=dp)
    F_psf = cmplx(psf_pad,  0.0_dp, kind=dp)

    ! FFT 2D dos dois operandos
    call fft2d(F_img, inver=.false.)
    call fft2d(F_psf, inver=.false.)

    ! Multiplicação elemento a elemento no domínio da frequência
    F_img = F_img * F_psf

    ! FFT2D inversa retorna ao domínio espacial
    call ifft2d(F_img)

    ! Parte real (imaginária deve ser ~epsilon de máquina)
    resultado = real(F_img, kind=dp)

    deallocate(F_img, F_psf)
  end subroutine convolver_via_fft

end module mod_fft
