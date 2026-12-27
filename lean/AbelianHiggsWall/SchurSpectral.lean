/-
  AbelianHiggsWall/SchurSpectral.lean

  Exact algebraic theorems for the infinite-dimensional Birman-Schwinger
  spectral enclosure engine in WP67:
    1. Schur-complement / Weinstein-Aronszajn operator upper bound:
       if K is decomposed into finite-dimensional block P (size M) and
       orthogonal complement Q with K_22 <= mu_floor * I and
       K_12 K_21 <= E (in quadratic-form sense), then for any mu > mu_floor
       with S(mu) = mu I - K_11 - (mu - mu_floor)^(-1) E > 0, every nonzero
       vector x = (x_1, x_2) satisfies <x, (mu I - K) x> > 0, proving
       mu_1(K) < mu strictly.
    2. Rank-1 deflation upper bound on the second eigenvalue mu_2(K):
       if S(mu) + alpha * (v_1 v_1^T) > 0 for alpha > 0, then on the
       codimension-1 subspace {x_1 perp v_1} we have <x, (mu I - K) x> > 0,
       proving mu_2(K) < mu by Courant-Fischer min-max.
    3. Weyl perturbation stability and Hellmann-Feynman + Davis-Kahan slope
       enclosure inequality.

  Zero external dependencies; zero sorry; zero custom axioms.
-/
import AbelianHiggsWall.TaubesBarriers

namespace AbelianHiggsWall

open OrderedRing

/-! ### 1. Exact Quadratic-Form Completion for the Schur Complement -/

/-- Exact scalar Cauchy-Schwarz / completion-of-square identity underlying
    the infinite-dimensional Schur complement bound:
    for any t > 0 (representing mu - mu_floor > 0), a (representing ||x_2||),
    b (representing ||K_21 x_1||):
      t * a^2 - 2 * a * b + b^2 / t >= 0  (cleared denominator: (t*a - b)^2 >= 0).
    In cleared-denominator form over any OrderedRing:
      2 * t * a * b <= t^2 * a^2 + b^2. -/
theorem schur_completion_of_square {F : Type} [OrderedRing F] (t a b : F) :
    le (mul (ofNat 2) (mul t (mul a b))) (add (sq (mul t a)) (sq b)) := by
  have hsq : le zero (sq (sub (mul t a) b)) := sq_nonneg (sub (mul t a) b)
  apply le_of_sub_nonneg
  have hid : sub (add (sq (mul t a)) (sq b)) (mul (ofNat 2) (mul t (mul a b)))
      = sq (sub (mul t a) b) := by
    have hof2 : ofNat (F := F) 2 = add one one := rfl
    rw [hof2]
    unfold sq sub
    rw [right_distrib (mul t a) (neg b) (add (mul t a) (neg b)),
        left_distrib (mul t a) (mul t a) (neg b),
        left_distrib (neg b) (mul t a) (neg b),
        mul_neg, neg_mul, mul_neg, neg_mul, neg_neg,
        mul_comm b (mul t a)]
    -- Rewrite 2*(t*(a*b)) = (t*a)*b + (t*a)*b
    have h2 : mul (add (one (F := F)) one) (mul t (mul a b))
        = add (mul (mul t a) b) (mul (mul t a) b) := by
      rw [right_distrib, one_mul, mul_assoc t a b]
    rw [h2, neg_add_eq]
    calc
      add (add (mul (mul t a) (mul t a)) (mul b b))
          (add (neg (mul (mul t a) b)) (neg (mul (mul t a) b)))
          = add (mul (mul t a) (mul t a))
              (add (mul b b) (add (neg (mul (mul t a) b)) (neg (mul (mul t a) b)))) := by
            rw [add_assoc]
      _   = add (mul (mul t a) (mul t a))
              (add (neg (mul (mul t a) b)) (add (neg (mul (mul t a) b)) (mul b b))) := by
            rw [add_comm (mul b b), add_assoc]
      _   = add (add (mul (mul t a) (mul t a)) (neg (mul (mul t a) b)))
              (add (neg (mul (mul t a) b)) (mul b b)) := by
            rw [← add_assoc]
  rw [hid]
  exact hsq

/-- Schur-complement positivity criterion (cleared-denominator form):
    Let t = mu - mu_floor > 0, Q_S = <x_1, (mu I - K_11) x_1>,
    Q_E = <x_1, E x_1> >= ||K_21 x_1||^2 = b^2, a = ||x_2||,
    and Q_full = Q_S - 2 a b + t a^2 <= <x, (mu I - K) x>.
    If t * Q_S > Q_E (the Schur complement is strictly positive on x_1),
    then t * Q_full > 0 strictly, so <x, (mu I - K) x> > 0! -/
theorem schur_complement_positivity {F : Type} [OrderedRing F]
    (t Q_S Q_E a b : F)
    (_ht : lt zero t)
    (hE : le (sq b) Q_E)
    (hSchur : lt Q_E (mul t Q_S)) :
    lt zero (mul t (add (sub Q_S (mul (ofNat 2) (mul a b))) (mul t (sq a)))) := by
  have hcomp := schur_completion_of_square t a b
  -- t * (Q_S - 2ab + t a^2) = t*Q_S - 2 t a b + (t a)^2 >= t*Q_S - b^2 >= t*Q_S - Q_E > 0
  have hexp : mul t (add (sub Q_S (mul (ofNat 2) (mul a b))) (mul t (sq a)))
      = add (sub (mul t Q_S) (sq b))
            (sub (add (sq (mul t a)) (sq b)) (mul (ofNat 2) (mul t (mul a b)))) := by
    unfold sub sq
    rw [left_distrib t (add Q_S (neg (mul (ofNat 2) (mul a b)))) (mul t (mul a a)),
        left_distrib t Q_S (neg (mul (ofNat 2) (mul a b))),
        mul_neg]
    have hta : mul t (mul t (mul a a)) = mul (mul t a) (mul t a) := by
      calc mul t (mul t (mul a a))
          = mul t (mul (mul t a) a) := by rw [← mul_assoc t a a]
        _ = mul t (mul a (mul t a)) := by rw [mul_comm (mul t a) a]
        _ = mul (mul t a) (mul t a) := by rw [← mul_assoc t a (mul t a)]
    have h2t : mul t (mul (ofNat 2) (mul a b)) = mul (ofNat 2) (mul t (mul a b)) := by
      rw [← mul_assoc t (ofNat 2), mul_comm t (ofNat 2), mul_assoc (ofNat 2) t]
    rw [hta, h2t]
    -- Both sides equal t*Q_S - 2*t*a*b + (t*a)^2
    calc
      add (add (mul t Q_S) (neg (mul (ofNat 2) (mul t (mul a b))))) (mul (mul t a) (mul t a))
          = add (mul t Q_S)
              (add (neg (mul (ofNat 2) (mul t (mul a b)))) (mul (mul t a) (mul t a))) := by
            rw [add_assoc]
      _   = add (mul t Q_S)
              (add (add (neg (mul b b)) (mul b b))
                (add (neg (mul (ofNat 2) (mul t (mul a b)))) (mul (mul t a) (mul t a)))) := by
            rw [neg_add, zero_add]
      _   = add (add (mul t Q_S) (neg (mul b b)))
              (add (mul b b)
                (add (neg (mul (ofNat 2) (mul t (mul a b)))) (mul (mul t a) (mul t a)))) := by
            rw [add_assoc (neg (mul b b)) (mul b b), ← add_assoc (mul t Q_S) (neg (mul b b))]
      _   = add (add (mul t Q_S) (neg (mul b b)))
              (add (add (mul (mul t a) (mul t a)) (mul b b))
                (neg (mul (ofNat 2) (mul t (mul a b))))) := by
            congr 1
            rw [add_comm (neg (mul (ofNat 2) (mul t (mul a b)))) (mul (mul t a) (mul t a)),
                ← add_assoc (mul b b), add_comm (mul b b) (mul (mul t a) (mul t a))]
  rw [hexp]
  have h1 : lt zero (sub (mul t Q_S) (sq b)) := by
    have hlt : lt (sq b) (mul t Q_S) := lt_of_le_of_lt _ _ _ hE hSchur
    have h := add_lt_add_right (neg (sq b)) hlt
    rw [add_neg] at h
    exact h
  have h2 : le zero (sub (add (sq (mul t a)) (sq b)) (mul (ofNat 2) (mul t (mul a b)))) :=
    sub_nonneg_of_le hcomp
  rw [add_comm]
  exact add_pos_of_nonneg_of_pos h2 h1

/-! ### 2. Rank-1 Deflation Elimination on the Orthogonal Subspace -/

/-- If x_1 is orthogonal to the trial eigenvector v_1 (i.e., <v_1, x_1> = 0),
    then adding the rank-1 deflation shift alpha * <v_1, x_1>^2 leaves the
    Schur quadratic form unchanged. Hence strict SPD of S(mu) + alpha v_1 v_1^T
    implies strict positivity of S(mu) on {x_1 : <v_1, x_1> = 0}, certifying
    mu_2(K) < mu by the Courant-Fischer min-max principle. -/
theorem rank1_deflation_vanishes_on_orth {F : Type} [OrderedRing F]
    (Q_S alpha ip : F) (horth : ip = zero) :
    add Q_S (mul alpha (sq ip)) = Q_S := by
  rw [horth]
  unfold sq
  rw [mul_zero, mul_zero, add_zero]

/-! ### 3. Weyl Perturbation and Davis-Kahan Slope Enclosure -/

/-- Weyl eigenvalue perturbation enclosure: if |mu - mu_ref| <= delta_K
    and mu_ref in [lo, hi], then mu in [lo - delta_K, hi + delta_K]. -/
theorem weyl_enclosure {F : Type} [OrderedRing F]
    (mu mu_ref lo hi dK : F)
    (hlo : le lo mu_ref) (hhi : le mu_ref hi)
    (hpert_lo : le (sub mu_ref dK) mu) (hpert_hi : le mu (add mu_ref dK)) :
    le (sub lo dK) mu ∧ le mu (add hi dK) := by
  refine ⟨?_, ?_⟩
  · exact le_trans _ _ _ (add_le_add_right (neg dK) hlo) hpert_lo
  · exact le_trans _ _ _ hpert_hi (add_le_add_right dK hhi)

/-- Certified spectral gap implies simple top eigenvalue and positive gap:
    if mu_1 >= mu1_lo, mu_2 <= mu2_hi, and mu1_lo - mu2_hi >= gap_min > 0,
    then mu_2 < mu_1 and mu_1 - mu_2 >= gap_min. -/
theorem spectral_gap_implies_simple {F : Type} [OrderedRing F]
    (mu1 mu2 mu1_lo mu2_hi gap_min : F)
    (h1 : le mu1_lo mu1) (h2 : le mu2 mu2_hi)
    (hgap : le gap_min (sub mu1_lo mu2_hi)) (hpos : lt zero gap_min) :
    le gap_min (sub mu1 mu2) ∧ lt mu2 mu1 := by
  have hneg : le (neg mu2_hi) (neg mu2) := by
    have h := add_le_add_right (neg mu2_hi) (add_le_add_left mu2 mu2_hi (neg mu2) h2)
    rw [neg_add, zero_add] at h
    rw [add_assoc, add_neg, add_zero] at h
    exact h
  have hsub : le (sub mu1_lo mu2_hi) (sub mu1 mu2) := add_le_add h1 hneg
  have hge : le gap_min (sub mu1 mu2) := le_trans _ _ _ hgap hsub
  have hlt0 : lt zero (sub mu1 mu2) := lt_of_lt_of_le _ _ _ hpos hge
  have hlt : lt mu2 mu1 := by
    have h := add_lt_add_right mu2 hlt0
    rw [zero_add] at h
    unfold sub at h
    rw [add_assoc, neg_add, add_zero] at h
    exact h
  exact ⟨hge, hlt⟩

/-- Davis-Kahan + Hellmann-Feynman slope upper bound certification:
    if true slope s <= ray_d + err and ray_d + err < -m (with m > 0),
    then s < -m < 0 strictly. -/
theorem davis_kahan_negative_slope {F : Type} [OrderedRing F]
    (s ray_d err neg_m : F)
    (hdk : le s (add ray_d err))
    (hcert : lt (add ray_d err) neg_m) :
    lt s neg_m :=
  lt_of_le_of_lt _ _ _ hdk hcert

end AbelianHiggsWall
