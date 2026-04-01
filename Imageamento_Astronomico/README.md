# Imageamento Astronômico de Alta Resolução

Este diretório contém os códigos Fortran 90/95/2003 desenvolvidos para o capítulo "Métodos Numéricos para Imageamento Astronômico de Alta Resolução" do livro texto.

**Autor:** Luiz Tiago Wilcke
**Data:** 2026

## Conteúdo

Os módulos implementam os principais métodos numéricos utilizados em astrofísica observacional moderna, focando em missões como o James Webb Space Telescope (JWST).

### Módulos Principais:

1.  **mod_convolucao.f90**: Implementação de convolução 2D discreta direta.
2.  **mod_psf.f90**: Geração de Point Spread Functions (Gaussiana e Moffat) e modelagem de ruído (Poisson e Leitura).
3.  **mod_fft.f90**: Transformada Rápida de Fourier (FFT) 2D usando o algoritmo Cooley-Tukey radix-2.
4.  **mod_restauracao.f90**: Algoritmos de deconvolução: Filtro de Wiener e Richardson-Lucy (iterativo).
5.  **mod_wavelets.f90**: Remoção de ruído via ondeletas Haar 2D e limiarização de Donoho.
6.  **mod_drizzle.f90**: Algoritmo de mosaicagem Drizzle (Variable-Pixel Linear Reconstruction) para combinação de exposições com dithering.
7.  **mod_fotometria.f90**: Detecção de fontes astronômicas com limiar adaptativo e fotometria de abertura circular.
8.  **mod_algebra_linear.f90**: Solucionadores de álgebra linear (LU com pivotamento e Mínimos Quadrados QR).
9.  **mod_validacao.f90**: Cálculo de métricas de qualidade como FWHM, SNR e SSIM.

### Programa Demonstrativo:

*   **programa_principal_imageamento.f90**: Um pipeline completo que gera uma imagem sintética, aplica PSF e ruído, e então restaura a imagem e detecta as fontes.

## Requisitos

*   Compilador Fortran (gfortran 9.0+ ou ifort recomendado).
*   Suporte a Fortran 2003 (para tipos derivados e alocação dinâmica).

## Compilação Sugerida

```bash
gfortran -O3 mod_psf.f90 mod_convolucao.f90 mod_fft.f90 mod_restauracao.f90 mod_wavelets.f90 mod_drizzle.f90 mod_fotometria.f90 mod_algebra_linear.f90 mod_validacao.f90 programa_principal_imageamento.f90 -o pipeline_astro
```
