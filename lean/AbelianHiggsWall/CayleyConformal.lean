/-
  AbelianHiggsWall/CayleyConformal.lean

  Exact algebraic identities for the Cayley conformal compactification
    z = i R (1 - w) / (1 + w)
  mapping the unit disk D = {|w| < 1} bijectively onto the upper half-plane
  R^2_+ = {y > 0} (used to reduce the Birman-Schwinger operator K_d on the
  even-x, odd-y sector of R^2 to a compact self-adjoint operator on D with
  Dirichlet boundary conditions):
    1. Exact numerator/denominator coordinate identity:
       z_x = 2 R v / d2, z_y = R (1 - u^2 - v^2) / d2, d2 = (1 + u)^2 + v^2.
    2. Exact radial identity:
       (z_x^2 + z_y^2) * d2 = R^2 * (2 * (1 + u^2 + v^2) - d2).
    3. Exact inverse Jacobian (conformal weight) identity:
       ((z_x)^2 + (z_y + R)^2) * d2 = 4 * R^2,
       whence J(w(z)) = 4 R^2 / d2^2 = (z_x^2 + (z_y + R)^2)^2 / (4 R^2).
    4. Exact upper bound on the conformal weight:
       for y >= 0, r >= 0 with x^2 + y^2 = r^2 and R >= 0,
         x^2 + (y + R)^2 <= (r + R)^2,
       justifying the Ladyzhenskaya L^2(D) weight bound (r + R)^4 / (4 R^2).
    5. Exact reflection-symmetry invariance:
       w = u + i v -> conj(w) = u - i v sends (z_x, z_y) -> (-z_x, z_y),
       identifying even-x functions on R^2_+ with even-theta (cos(m theta))
       functions on the unit disk D.

  Zero external dependencies; zero sorry; zero custom axioms.
-/
import AbelianHiggsWall.TaubesBarriers

namespace AbelianHiggsWall

open OrderedRing

/-! ### 1. Cleared-Denominator Cayley Conformal Map Identities (Int) -/

/-- Exact cleared-denominator radial identity for the Cayley map:
    with d2 = (1 + u)^2 + v^2, num_x = 2 R v, num_y = R (1 - u^2 - v^2):
      num_x^2 + num_y^2 = R^2 * d2 * (2 * (1 + u^2 + v^2) - d2).
    Dividing by d2^2 gives |z(w)|^2 = R^2 * (2 (1 + rho^2) / |1 + w|^2 - 1),
    used by `cayley_r_min_cell` in `ah_cert.c`. -/
theorem cayley_radial_identity (R u v : Int) :
    let d2 := (1 + u) * (1 + u) + v * v
    let nx := 2 * R * v
    let ny := R * (1 - u * u - v * v)
    nx * nx + ny * ny = R * R * d2 * (2 * (1 + u * u + v * v) - d2) := by
  dsimp only
  grind

/-- Exact cleared-denominator inverse Cayley Jacobian identity:
    with d2 = (1 + u)^2 + v^2, nx = 2 R v, ny = R (1 - u^2 - v^2):
      nx^2 + (ny + R * d2)^2 = 4 * R^2 * d2.
    Dividing by d2^2 yields |z + i R|^2 = 4 R^2 / |1 + w|^2, and squaring gives
    the exact conformal Jacobian J(w) = 4 R^2 / |1 + w|^4 = |z + i R|^4 / (4 R^2). -/
theorem cayley_inverse_jacobian_identity (R u v : Int) :
    let d2 := (1 + u) * (1 + u) + v * v
    let nx := 2 * R * v
    let ny := R * (1 - u * u - v * v)
    nx * nx + (ny + R * d2) * (ny + R * d2) = 4 * R * R * d2 := by
  dsimp only
  grind

/-! ### 2. Ladyzhenskaya Conformal Weight Monotone Upper Bound -/

/-- For any point (x, y) in the upper half-plane with y <= r, x^2 + y^2 = r^2,
    and R >= 0 over any OrderedRing:
      x^2 + (y + R)^2 <= (r + R)^2.
    Squaring and dividing by 4 R^2 yields J(w(z)) <= (r + R)^4 / (4 R^2),
    used in `ladyzhenskaya_int_weight_sq` and `ladyzhenskaya_psi_p_L2`. -/
theorem ladyzhenskaya_conformal_weight_bound {F : Type} [OrderedRing F]
    (x y r R : F) (hR : le zero R) (hyr : le y r)
    (hr2 : add (sq x) (sq y) = sq r) :
    le (add (sq x) (sq (add y R))) (sq (add r R)) := by
  have hexp : ∀ a : F, sq (add a R) = add (sq a) (add (mul (ofNat 2) (mul a R)) (sq R)) := by
    intro a
    have hof2 : ofNat (F := F) 2 = add one one := rfl
    rw [hof2]
    unfold sq
    rw [right_distrib, left_distrib, left_distrib, mul_comm R a,
        add_assoc (mul a a) (mul a R) (add (mul a R) (mul R R)),
        ← add_assoc (mul a R) (mul a R) (mul R R),
        right_distrib one one (mul a R), one_mul]
  rw [hexp y, hexp r, ← add_assoc (sq x) (sq y), hr2]
  have h2R : le zero (mul (ofNat 2) R) := mul_nonneg _ _ (ofNat_nonneg (F := F) 2) hR
  have hdiff : le zero (mul (mul (ofNat 2) R) (sub r y)) :=
    mul_nonneg _ _ h2R (sub_nonneg_of_le hyr)
  have hmul_le : le (mul (ofNat 2) (mul y R)) (mul (ofNat 2) (mul r R)) := by
    apply le_of_sub_nonneg
    have hperm : ∀ z : F, mul (ofNat 2) (mul z R) = mul (mul (ofNat 2) R) z := by
      intro z
      rw [mul_comm z R, ← mul_assoc (ofNat 2) R z]
    have heq : sub (mul (ofNat 2) (mul r R)) (mul (ofNat 2) (mul y R))
        = mul (mul (ofNat 2) R) (sub r y) := by
      unfold sub
      rw [hperm r, hperm y, left_distrib, mul_neg]
    rw [heq]
    exact hdiff
  exact add_le_add_left _ _ (sq r) (add_le_add_right (sq R) hmul_le)

/-! ### 3. Reflection Symmetry Invariance (Even-x, Odd-y Sector) -/

/-- Complex conjugation w = u + i v -> u - i v leaves d2 = (1 + u)^2 + v^2
    and z_y = R (1 - u^2 - v^2) / d2 invariant while negating z_x = 2 R v / d2.
    Hence the even-x sector on R^2_+ corresponds identically to even-theta
    (cos(m theta)) Fourier modes on the conformal disk D. -/
theorem cayley_reflection_symmetry (R u v : Int) :
    let d2 (vv : Int) := (1 + u) * (1 + u) + vv * vv
    let nx (vv : Int) := 2 * R * vv
    let ny (vv : Int) := R * (1 - u * u - vv * vv)
    d2 (-v) = d2 v ∧ nx (-v) = -nx v ∧ ny (-v) = ny v := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · rw [Int.neg_mul_neg]
  · rw [Int.mul_neg]
  · rw [Int.neg_mul_neg]

end AbelianHiggsWall
