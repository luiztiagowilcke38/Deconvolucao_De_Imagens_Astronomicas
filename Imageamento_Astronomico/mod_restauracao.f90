!============================================================================
! Módulo: mod_restauracao
! Arquivo: mod_restauracao.f90
! Propósito: Deconvolução de imagens astronômicas
!   Métodos implementados:
!     1) Filtro de Wiener   — estimador linear ótimo (MSE)
!     2) Richardson-Lucy    — máxima verossimilhança de Poisson (iterativo)
! Autor: Luiz Tiago Wilcke
! Capítulo: Métodos Numéricos para Imageamento Astronômico de Alta Resolução
! Referências:
!   Richardson (1972) JOSA 62:55; Lucy (1974) AJ 79:745
!   Wiener (1949) Extrapolation, Interpolation, and Smoothing of Stationary Time Series
!============================================================================
module mod_restauracao
  use mod_fft,        only: fft2d, ifft2d
  use mod_convolucao, only: convolver_2d
  implicit none
  private
  public :: filtro_wiener, richardson_lucy

  integer,  parameter :: dp = kind(1.0d0)

contains

  !--------------------------------------------------------------------------
  ! Subrotina: filtro_wiener
  ! Propósito: Deconvolução pelo Filtro de Wiener no espaço de Fourier
  !
  ! Teoria: minimiza E[|I_true - I_est|^2] => estimador ótimo linear:
  !   I_est(k) = H*(k) / (|H(k)|^2 + K) * I_obs(k)
  !   onde K = S_n(k)/S_I(k) ~~ 1/SNR^2 (constante global)
  !
  ! Entrada:
  !   I_obs(N,M)   -- imagem observada calibrada (e-/s)
  !   psf_pad(N,M) -- PSF com zero-padding até tamanho da imagem
  !   K_wiener     -- parâmetro de regularização (~1/SNR^2)
  ! Saída:
  !   I_rest(N,M)  -- imagem restaurada
  !--------------------------------------------------------------------------
  subroutine filtro_wiener(I_obs, psf_pad, K_wiener, I_rest)
    real(dp), intent(in)  :: I_obs(:,:), psf_pad(:,:)
    real(dp), intent(in)  :: K_wiener
    real(dp), intent(out) :: I_rest(:,:)

    integer :: N, M
    complex(dp), allocatable :: F_obs(:,:), F_psf(:,:), H_conj(:,:)
    real(dp),    allocatable :: modH2(:,:)

    N = size(I_obs, 1);  M = size(I_obs, 2)
    allocate(F_obs(N,M), F_psf(N,M), H_conj(N,M), modH2(N,M))

    F_obs = cmplx(I_obs,   0.0_dp, kind=dp)
    F_psf = cmplx(psf_pad, 0.0_dp, kind=dp)

    call fft2d(F_obs, .false.)
    call fft2d(F_psf, .false.)

    ! |H(k)|^2 = H(k) * H*(k)
    modH2  = real(F_psf * conjg(F_psf), kind=dp)
    H_conj = conjg(F_psf)

    ! Filtro de Wiener: W(k) = H*(k) / (|H(k)|^2 + K)
    F_obs = (H_conj / (modH2 + K_wiener)) * F_obs

    call ifft2d(F_obs)
    I_rest = real(F_obs, kind=dp)

    deallocate(F_obs, F_psf, H_conj, modH2)
  end subroutine filtro_wiener

  !--------------------------------------------------------------------------
  ! Subrotina: richardson_lucy
  ! Propósito: Deconvolução iterativa Richardson-Lucy (algoritmo EM)
  !
  ! Teoria: maximiza log-verossimilhança de Poisson L(I) = sum[I_obs*log(H*I) - H*I]
  !   Iteração RL (algoritmo EM para Poisson):
  !     I^(t+1) = I^(t) * [ H^T * (I_obs / (H * I^(t))) ]
  !   onde H^T é a PSF transposta (adjunta) e * é convolução.
  !
  ! Entrada:
  !   I_obs(N,M)  -- imagem observada (sem negativos)
  !   psf(nk,nl)  -- PSF (não normalizada para o tamanho da imagem)
  !   n_iter      -- número máximo de iterações (tipicamente 20–100)
  !   tol         -- tolerância: para se ||I_new - I_cur||_1/||I_cur||_1 < tol
  ! Saída:
  !   I_rest(N,M) -- imagem restaurada (estimativa de máxima verossimilhança)
  ! Complexidade: O(n_iter * N * M * nk * nl)
  !--------------------------------------------------------------------------
  subroutine richardson_lucy(I_obs, psf, n_iter, tol, I_rest)
    real(dp), intent(in)  :: I_obs(:,:), psf(:,:)
    integer,  intent(in)  :: n_iter
    real(dp), intent(in)  :: tol
    real(dp), intent(out) :: I_rest(:,:)

    integer  :: N, M, iter
    real(dp), allocatable :: I_cur(:,:), I_new(:,:)
    real(dp), allocatable :: conv_fwd(:,:), razao(:,:), conv_bwd(:,:)
    real(dp), allocatable :: psf_t(:,:)
    real(dp) :: delta, soma_abs

    N = size(I_obs, 1);  M = size(I_obs, 2)
    allocate(I_cur(N,M), I_new(N,M), conv_fwd(N,M), razao(N,M), conv_bwd(N,M))
    allocate(psf_t(size(psf,2), size(psf,1)))

    ! Estimativa inicial: imagem observada (garantindo positividade)
    I_cur = max(I_obs, 1.0e-10_dp)

    ! PSF transposta (adjunta) usada no passo de retroprojeção
    psf_t = transpose(psf)

    write(*,'(A)') '  Richardson-Lucy: iniciando iterações...'

    do iter = 1, n_iter
      ! Passo 1: Projeção direta — convolução com a PSF
      call convolver_2d(I_cur, psf, conv_fwd)
      conv_fwd = max(conv_fwd, 1.0e-15_dp)   ! evita divisão por zero

      ! Passo 2: Razão dados/modelo
      razao = I_obs / conv_fwd

      ! Passo 3: Retroprojeção — convolução com PSF transposta
      call convolver_2d(razao, psf_t, conv_bwd)

      ! Passo 4: Atualização multiplicativa (garante positividade)
      I_new = I_cur * conv_bwd
      I_new = max(I_new, 0.0_dp)

      ! Critério de convergência L1 relativo
      soma_abs = sum(abs(I_cur))
      if (soma_abs > 0.0_dp) then
        delta = sum(abs(I_new - I_cur)) / soma_abs
      else
        delta = 0.0_dp
      end if

      I_cur = I_new

      if (mod(iter, 10) == 0 .or. iter == 1) then
        write(*,'(A,I4,A,ES11.4)') '    Iter ', iter, '  delta_rel = ', delta
      end if

      if (delta < tol) then
        write(*,'(A,I4,A,ES11.4)') '  Convergiu na iteração ', iter, &
                                    ', delta_rel = ', delta
        exit
      end if
    end do

    I_rest = I_cur
    deallocate(I_cur, I_new, conv_fwd, razao, conv_bwd, psf_t)
  end subroutine richardson_lucy

end module mod_restauracao
