NB. Numerical regression for the low-cost HySime kernels.
load 'tests/test_framework.ijs'
load 'subspace/hysime.ijs'
cocurrent 'base'
suite_begin 'HySime numerical kernels'

NB. Compare the precision-matrix residual with independent per-band ridge fits.
reference_noise=: 3 : 0
  X=. y
  'B N'=. $ X
  Noise=. (B, N) $ 0.0

  for_b. i. B do.
    y_b=. b { X
    NB. Design matrix Z containing all bands except b
    other_bands=. (i. B) -. b
    Z=. other_bands { X

    NB. Regularized regression: beta = (Z Z^T + lambda I)^(-1) Z y_b
    Zt=. albedo_linalg_tr Z
    ZZt=. Z albedo_linalg_matmul Zt
    reg_ZZt=. ZZt + (1e_5 * albedo_linalg_eye (B - 1))
    beta=. (Z albedo_linalg_matmul y_b) %. reg_ZZt

    NB. Residual noise: e = y_b - Z^T beta
    e_b=. y_b - (Zt albedo_linalg_matmul beta)
    Noise=. e_b (<b)} Noise
  end.
  Noise
)

X_rank_deficient=: 5 3 $ 1 2 0 1 2 0 1 0 2 0 2 1 1 0 2
'Precision residual matches independent ridge fits on rank-deficient data' assert_near (estimate_noise_mlr X_rank_deficient); (reference_noise X_rank_deficient); 1e_8
X_zero=: 4 6 $ 0
'Zero signal has zero estimated noise' assert_near (estimate_noise_mlr X_zero); X_zero; 1e_8

NB. Check the residual of the eigensystem, not the sign of its eigenvectors.
A=: X_rank_deficient albedo_linalg_matmul albedo_linalg_tr X_rank_deficient
'D V'=: albedo_linalg_eigen_sym A
'Jacobi eigenvectors solve the symmetric eigensystem' assert_near (A albedo_linalg_matmul V); (V *"1 D); 1e_8
'Jacobi eigenvectors are orthonormal' assert_near (V albedo_linalg_matmul albedo_linalg_tr V); (albedo_linalg_eye #D); 1e_8
suite_end ''
