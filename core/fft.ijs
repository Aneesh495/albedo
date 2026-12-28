NB. ==============================================================================
NB. Albedo - Spectral Signal Processing & Fourier Analysis
NB.
NB. Implements Cooley-Tukey Radix-2 FFT, 2D Spatial FFT, power spectral density,
NB. spectral windowing (Hann, Hamming, Blackman), and Savitzky-Golay polynomial
NB. smoothing and derivative filters for reflectance spectroscopy.
NB. ==============================================================================

cocurrent 'base'

NB. Load linear algebra dependencies
load 'core/linalg.ijs'

NB. Complex imaginary unit constant
PI=: 3.14159265358979323846
TWO_PI=: 2.0 * PI

NB. ------------------------------------------------------------------------------
NB. 1D Radix-2 Cooley-Tukey Fast Fourier Transform
NB. ------------------------------------------------------------------------------

NB. Forward Discrete Fourier Transform (DFT) matrix or recursive radix-2
NB. Computes FFT of complex vector y of length N (where N is power of 2)
fft1d=: 3 : 0
  N=. # y
  if. N <: 1 do. y return. end.
  assert. 0 = 2 | N [ 'FFT length must be even (power of 2)'

  NB. W_N^k for the complete root transform. Descendants use
  NB. W_(N/2)^k = W_N^(2k), so sibling transforms share the same table.
  k=. i. -: N
  angles=. (_1.0 * TWO_PI * k) % N
  twiddles=. (2&o. angles) + (0j1 * 1&o. angles)
  twiddles fft1d_shared y
)

NB. Dyadic worker: x is the root table strided to this subproblem.
fft1d_shared=: 4 : 0
  N=. # y
  if. N <: 1 do. y return. end.
  assert. 0 = 2 | N [ 'FFT length must be even (power of 2)'

  child=. (0 = 2 | i. # x) # x
  even=. child fft1d_shared (0 = 2 | i. N) # y
  odd=. child fft1d_shared (1 = 2 | i. N) # y

  t=. x * odd
  (even + t) , (even - t)
)

NB. Inverse 1D FFT: IFFT(X) = (1/N) * conj(FFT(conj(X)))
ifft1d=: 3 : 0
  X=. y
  N=. # X
  conj_X=. + X
  transformed=. fft1d conj_X
  NB. Complex conjugate and scale by 1/N
  (+ transformed) % N
)

NB. Power Spectral Density (PSD): |FFT(x)|^2 / N
psd1d=: 3 : 0
  x=. y
  N=. # x
  fx=. fft1d x
  (*: | fx) % N
)

NB. ------------------------------------------------------------------------------
NB. 2D Spatial FFT & IFFT
NB. ------------------------------------------------------------------------------

NB. 2D FFT on 2D matrix (separable row-wise then column-wise)
fft2d=: 3 : 0
  M=. y
  'H W'=. $ M
  NB. Row-wise 1D FFT
  M_rows=. fft1d "1 M
  NB. Column-wise 1D FFT (transpose -> row FFT -> transpose)
  |: fft1d "1 |: M_rows
)

NB. 2D Inverse FFT
ifft2d=: 3 : 0
  M=. y
  'H W'=. $ M
  M_rows=. ifft1d "1 M
  |: ifft1d "1 |: M_rows
)

NB. ------------------------------------------------------------------------------
NB. Spectral Windows
NB. ------------------------------------------------------------------------------

NB. Hann window of length N: 0.5 * (1 - cos(2 pi n / (N - 1)))
hann_window=: 3 : 0
  N=. y
  if. N <: 1 do. 1 $ 1.0 return. end.
  n=. i. N
  0.5 * 1.0 - 2&o. (TWO_PI * n) % (N - 1)
)

NB. Hamming window of length N: 0.54 - 0.46 * cos(2 pi n / (N - 1))
hamming_window=: 3 : 0
  N=. y
  if. N <: 1 do. 1 $ 1.0 return. end.
  n=. i. N
  0.54 - 0.46 * 2&o. (TWO_PI * n) % (N - 1)
)

NB. Blackman window of length N
blackman_window=: 3 : 0
  N=. y
  if. N <: 1 do. 1 $ 1.0 return. end.
  n=. i. N
  a0=. 0.42
  a1=. 0.5
  a2=. 0.08
  (a0 - a1 * 2&o. (TWO_PI * n) % (N - 1)) + (a2 * 2&o. (4.0 * PI * n) % (N - 1))
)

NB. ------------------------------------------------------------------------------
NB. Savitzky-Golay Polynomial Smoothing & Derivative Filter
NB. ------------------------------------------------------------------------------

NB. Computes Savitzky-Golay convolution coefficients
NB. window_size must be odd. poly_order is degree of polynomial (typically 2, 3, or 4).
NB. deriv_order is 0 for smoothing, 1 for first derivative, 2 for second derivative.
NB. Dyadic: (window_size; poly_order; deriv_order) savitzky_golay_coeffs ''
savitzky_golay_coeffs=: 3 : 0
  'window_size poly_order deriv_order'=. y
  assert. 1 = 2 | window_size [ 'Savitzky-Golay window size must be odd'
  assert. window_size > poly_order [ 'Window size must exceed polynomial order'

  half_w=. <. window_size % 2
  z=. (- half_w) + i. window_size

  (z; poly_order; deriv_order) sg_local_coeffs ''
)

NB. Fit a local polynomial in offsets relative to the evaluation sample.
sg_local_coeffs=: 4 : 0
  'z poly_order deriv_order'=. x
  J=. z ^/ i. poly_order + 1
  C=. %. J
  (! deriv_order) * deriv_order { C
)

NB. Apply Savitzky-Golay with shifted, full-size polynomial windows at boundaries.
NB. This preserves polynomials of order <= poly_order at the endpoints too.
sg_filter=: 4 : 0
  'window_size poly_order deriv_order'=. x
  curve=. y
  n=. # curve
  assert. 1 = 2 | window_size
  assert. window_size > poly_order
  assert. (0 <: deriv_order) *. deriv_order <: poly_order
  assert. window_size <: n
  half_w=. <. window_size % 2
  coeffs=. savitzky_golay_coeffs (window_size; poly_order; deriv_order)
  res=. n $ 0.0
  for_i. i. n do.
    start=. 0 >. (n - window_size) <. i - half_w
    offsets=. (start - i) + i. window_size
    c=. coeffs
    if. start ~: i - half_w do.
      c=. (offsets; poly_order; deriv_order) sg_local_coeffs ''
    end.
    sub=. (start + i. window_size) { curve
    res=. (+/ sub * c) (<i)} res
  end.
  res
)


albedo_fft_fft1d =: fft1d
albedo_fft_ifft1d =: ifft1d
albedo_fft_fft2d =: fft2d
albedo_fft_ifft2d =: ifft2d
albedo_fft_hann_window =: hann_window
albedo_fft_hamming_window =: hamming_window
albedo_fft_sg_filter =: sg_filter
