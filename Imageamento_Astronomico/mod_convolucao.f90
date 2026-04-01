!============================================================================
! Módulo: mod_convolucao
! Arquivo: mod_convolucao.f90
! Propósito: Convolução 2D discreta de uma imagem astronômica com uma PSF
! Autor: Luiz Tiago Wilcke
! Capítulo: Métodos Numéricos para Imageamento Astronômico de Alta Resolução
! Referência: Eq. I_obs = PSF * I_true + noise
!============================================================================
module mod_convolucao
  implicit none
  private
  public :: convolver_2d, normalizar_psf

  integer, parameter :: dp = kind(1.0d0)

contains

  !--------------------------------------------------------------------------
  ! Subrotina: convolver_2d
  ! Propósito: Calcula I_obs = PSF * I_true (convolução 2D discreta)
  ! Entrada:
  !   imagem(N,M)       -- imagem verdadeira (intensidade em elétrons/s/pixel)
  !   psf(2K+1, 2L+1)   -- PSF normalizada (soma = 1)
  ! Saída:
  !   resultado(N,M)    -- imagem convoluída (observada sem ruído)
  ! Complexidade: O(N*M*nk*nl) onde nk,nl são dimensões da PSF
  !--------------------------------------------------------------------------
  subroutine convolver_2d(imagem, psf, resultado)
    real(dp), intent(in)  :: imagem(:,:)
    real(dp), intent(in)  :: psf(:,:)
    real(dp), intent(out) :: resultado(:,:)

    integer :: N, M, nk, nl, i, j, ki, li
    integer :: ii, jj, ki0, li0

    N  = size(imagem, 1)
    M  = size(imagem, 2)
    nk = size(psf, 1)
    nl = size(psf, 2)

    ! Centro da PSF (indexado em 1)
    ki0 = (nk + 1) / 2
    li0 = (nl + 1) / 2

    resultado = 0.0_dp

    ! Laço duplo sobre todos os pixels da imagem
    do j = 1, M
      do i = 1, N
        ! Laço sobre todos os elementos da PSF
        do li = 1, nl
          do ki = 1, nk
            ! Coordenadas na imagem de entrada (com zero-padding implícito)
            ii = i - (ki - ki0)
            jj = j - (li - li0)
            ! Verifica limites (condição de borda: zero fora da imagem)
            if (ii >= 1 .and. ii <= N .and. jj >= 1 .and. jj <= M) then
              resultado(i,j) = resultado(i,j) + psf(ki,li) * imagem(ii,jj)
            end if
          end do
        end do
      end do
    end do
  end subroutine convolver_2d

  !--------------------------------------------------------------------------
  ! Subrotina: normalizar_psf
  ! Propósito: Garante que a PSF some 1 (conservação de energia)
  ! Entrada/Saída:
  !   psf(:,:) -- PSF a ser normalizada in-place
  !--------------------------------------------------------------------------
  subroutine normalizar_psf(psf)
    real(dp), intent(inout) :: psf(:,:)
    real(dp) :: soma
    soma = sum(psf)
    if (abs(soma) > 1.0e-15_dp) psf = psf / soma
  end subroutine normalizar_psf

end module mod_convolucao
