/-
  AxiomsCheck.lean

  Prints the exact kernel axioms of ALL 48 public theorem declarations in
  AbelianHiggsWall (24 OrderedRing algebraic helpers + 24 domain theorems)
  to prove zero custom axioms and zero sorryAx.
-/
import AbelianHiggsWall

-- OrderedRing foundation helpers (24 theorems in TaubesBarriers.lean)
#print axioms AbelianHiggsWall.OrderedRing.add_zero
#print axioms AbelianHiggsWall.OrderedRing.neg_add
#print axioms AbelianHiggsWall.OrderedRing.mul_one
#print axioms AbelianHiggsWall.OrderedRing.right_distrib
#print axioms AbelianHiggsWall.OrderedRing.mul_zero
#print axioms AbelianHiggsWall.OrderedRing.zero_mul
#print axioms AbelianHiggsWall.OrderedRing.mul_neg
#print axioms AbelianHiggsWall.OrderedRing.neg_mul
#print axioms AbelianHiggsWall.OrderedRing.neg_neg
#print axioms AbelianHiggsWall.OrderedRing.neg_add_eq
#print axioms AbelianHiggsWall.OrderedRing.sub_self
#print axioms AbelianHiggsWall.OrderedRing.add_le_add_right
#print axioms AbelianHiggsWall.OrderedRing.add_lt_add_right
#print axioms AbelianHiggsWall.OrderedRing.add_le_add
#print axioms AbelianHiggsWall.OrderedRing.add_nonneg
#print axioms AbelianHiggsWall.OrderedRing.add_pos
#print axioms AbelianHiggsWall.OrderedRing.add_pos_of_nonneg_of_pos
#print axioms AbelianHiggsWall.OrderedRing.lt_trans
#print axioms AbelianHiggsWall.OrderedRing.sub_nonneg_of_le
#print axioms AbelianHiggsWall.OrderedRing.le_of_sub_nonneg
#print axioms AbelianHiggsWall.OrderedRing.neg_nonneg_of_nonpos
#print axioms AbelianHiggsWall.OrderedRing.sq_nonneg
#print axioms AbelianHiggsWall.OrderedRing.ofNat_pos
#print axioms AbelianHiggsWall.OrderedRing.ofNat_nonneg

-- Core domain and structural assembly theorems (24 theorems)
#print axioms AbelianHiggsWall.taubes_subsolution_margin_identity
#print axioms AbelianHiggsWall.taubes_subsolution_margin_pos
#print axioms AbelianHiggsWall.poly_barrier_laplacian_bound
#print axioms AbelianHiggsWall.affine_min_endpoints
#print axioms AbelianHiggsWall.cayley_radial_identity
#print axioms AbelianHiggsWall.cayley_inverse_jacobian_identity
#print axioms AbelianHiggsWall.ladyzhenskaya_conformal_weight_bound
#print axioms AbelianHiggsWall.cayley_reflection_symmetry
#print axioms AbelianHiggsWall.schur_completion_of_square
#print axioms AbelianHiggsWall.schur_complement_positivity
#print axioms AbelianHiggsWall.rank1_deflation_vanishes_on_orth
#print axioms AbelianHiggsWall.weyl_enclosure
#print axioms AbelianHiggsWall.spectral_gap_implies_simple
#print axioms AbelianHiggsWall.davis_kahan_negative_slope
#print axioms AbelianHiggsWall.threshold_bracket_in_window
#print axioms AbelianHiggsWall.rational_cover_32_contiguous
#print axioms AbelianHiggsWall.rational_cover_64_contiguous
#print axioms AbelianHiggsWall.piecewise_strictly_decreasing
#print axioms AbelianHiggsWall.unique_crossing_of_strictly_decreasing
#print axioms AbelianHiggsWall.crossing_localization_and_sign
#print axioms AbelianHiggsWall.reflection_pair_cancels
#print axioms AbelianHiggsWall.vertical_dipole_quadrant_sum
#print axioms AbelianHiggsWall.vertical_dipole_pos
#print axioms AbelianHiggsWall.main_two_vortex_spectral_wall_structure
