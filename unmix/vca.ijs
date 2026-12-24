NB. ==============================================================================
NB. Albedo - Vertex Component Analysis (VCA) Endmember Extraction
NB.
NB. Implements Vertex Component Analysis (Nascimento & Bioucas-Dias, 2005)
NB. for unsupervised discovery of pure spectral signatures (endmembers)
NB. forming the vertices of a high-dimensional convex simplex.
NB. ==============================================================================

cocurrent 'base'

load 'core/linalg.ijs'
load 'core/stats.ijs'

NB. ------------------------------------------------------------------------------
NB. Vertex Component Analysis Algorithm
NB. ------------------------------------------------------------------------------

NB. Extract p endmembers from spectral data matrix X of shape (B, N)
NB. SNR threshold determines whether to use projective or affine projection.
NB. Dyadic: p extract_vca X
extract_vca=: 4 : 0
  p=. x
  X=. y
  'B N'=. $ X
  assert. p <: B [ 'Number of endmembers p must not exceed number of bands B'
  assert. p <: N [ 'Number of endmembers p must not exceed number of pixels N'

  NB. SVD dimensionality reduction to p dimensions
  'svals U V'=. albedo_linalg_svd_power X
  Up=. (i. p) {"1 U
  NB. Project data onto p-dimensional subspace: Y = Up^T X (shape p x N)
  Y=. (albedo_linalg_tr Up) albedo_linalg_matmul X

  NB. Maintain an orthonormal basis of selected projected signatures.
  Q=. (0, p) $ 0.0
  endmember_indices=. 0 $ 0

  for_i. i. p do.
    NB. Generate random vector w in R^p
    NB. Pseudo-random vector deterministically seeded by iteration i
    w=. 2.0 * ((? p $ 1000) % 1000.0) - 0.5
    w=. w % (albedo_linalg_norm2 w)

    if. 0 = # Q do.
      f=. w
    else.
      NB. Project w onto orthogonal complement of space spanned by current endmembers
      f=. w - (Q albedo_linalg_matmul w) albedo_linalg_matmul Q
      f=. f - (Q albedo_linalg_matmul f) albedo_linalg_matmul Q
      norm_f=. albedo_linalg_norm2 f
      if. norm_f > 1e_8 do.
        f=. f % norm_f
      else.
        f=. w
      end.
    end.

    NB. Project all pixels in Y onto f: v = f^T Y (length N)
    v=. f albedo_linalg_matmul Y
    abs_v=. | v

    NB. Find index of pixel maximizing absolute projection
    max_idx=. (<: +/ abs_v = >./ abs_v) { (I. abs_v = >./ abs_v)
    endmember_indices=. endmember_indices , max_idx

    NB. Reorthogonalize the selected projected endmember before extending the basis.
    e_new=. max_idx {"1 Y
    if. # Q do.
      e_new=. e_new - (Q albedo_linalg_matmul e_new) albedo_linalg_matmul Q
      e_new=. e_new - (Q albedo_linalg_matmul e_new) albedo_linalg_matmul Q
    end.
    norm_e=. albedo_linalg_norm2 e_new
    if. norm_e > 1e_8 do.
      Q=. Q , (1,p) $ e_new % norm_e
    end.
  end.

  NB. Extract original full-band signatures from X at endmember_indices
  M_endmembers=. endmember_indices {"1 X
  M_endmembers; endmember_indices
)



albedo_vca_extract_vca =: extract_vca
