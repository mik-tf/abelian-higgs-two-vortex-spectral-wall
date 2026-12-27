/-
  AbelianHiggsWall/TaubesBarriers.lean

  Self-contained ordered commutative ring foundation (zero external imports)
  and exact algebraic verification of the analytical barriers for the planar
  two-vortex Abelian-Higgs (Taubes) spectral wall proof (WP67):
    1. Minimal OrderedRing interface (instantiated by R and Q).
    2. Global two-vortex Taubes subsolution algebraic identity:
       for A = p + 9, B = q + 9 (p, q >= 0), the cleared-denominator
       subsolution margin
         9 A B^2 + 9 A^2 B - 81 A B - 36 A^2 - 36 B^2
       equals an explicit strictly positive polynomial in (p, q):
         9 p q^2 + 9 p^2 q + 243 p q + 45 p^2 + 45 q^2 + 810 p + 810 q + 729 > 0.
       Hence v_0(z) = ln(r_+^2/(r_+^2+9)) + ln(r_-^2/(r_-^2+9)) satisfies
       -Delta v_0 + exp(v_0) < 1 everywhere on R^2 \ {(+- d, 0)}.
    3. Polynomial-decay barrier h(r) = (1 + r^2 / a^2)^(-2) exact Laplacian
       ratio identity: with u = 1 + r^2 / a^2 > 0,
         3 u^2 - (6 u - 9) = (u - 3)^2 >= 0,
       proving (2 u - 3) / u^2 <= 1 / 3 and therefore -Delta h >= -(8 / (3 a^2)) h
       everywhere on R^2 (for a = 10: -Delta h >= -(2 / 75) h).
    4. Convex-combination endpoint minimization lemma used by the global
       modified-Bessel barrier Phi(x, y) = K_0(gamma s_+) + K_0(gamma s_-).

  Zero external dependencies; zero sorry; zero custom axioms.
-/

namespace AbelianHiggsWall

/-! ### 1. Minimal Ordered Commutative Ring Interface (Valid for R and Q) -/

class OrderedRing (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  lt : F → F → Prop
  le : F → F → Prop
  add_comm : ∀ a b : F, add a b = add b a
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  zero_add : ∀ a : F, add zero a = a
  add_neg : ∀ a : F, add a (neg a) = zero
  mul_comm : ∀ a b : F, mul a b = mul b a
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  le_refl : ∀ a : F, le a a
  le_antisymm : ∀ a b : F, le a b → le b a → a = b
  le_trans : ∀ a b c : F, le a b → le b c → le a c
  lt_of_le_of_lt : ∀ a b c : F, le a b → lt b c → lt a c
  lt_of_lt_of_le : ∀ a b c : F, lt a b → le b c → lt a c
  le_of_lt : ∀ a b : F, lt a b → le a b
  lt_irrefl : ∀ a : F, ¬ lt a a
  lt_or_le : ∀ a b : F, lt a b ∨ le b a
  add_le_add_left : ∀ a b c : F, le a b → le (add c a) (add c b)
  add_lt_add_left : ∀ a b c : F, lt a b → lt (add c a) (add c b)
  mul_nonneg : ∀ a b : F, le zero a → le zero b → le zero (mul a b)
  mul_pos : ∀ a b : F, lt zero a → lt zero b → lt zero (mul a b)
  zero_lt_one : lt zero one

namespace OrderedRing

variable {F : Type} [OrderedRing F]

def sub (a b : F) : F := add a (neg b)
def sq (a : F) : F := mul a a

def ofNat : Nat → F
  | 0 => zero
  | 1 => one
  | n + 1 => add (ofNat n) one

theorem add_zero (a : F) : add a zero = a := by
  rw [add_comm, zero_add]

theorem neg_add (a : F) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem mul_one (a : F) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : F) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_zero (a : F) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, zero_add, add_zero]
  have h2 := congrArg (fun x => add (neg (mul a zero)) x) h
  rw [← add_assoc, neg_add, zero_add, ← add_assoc, neg_add, zero_add] at h2
  exact h2

theorem zero_mul (a : F) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem mul_neg (a b : F) : mul a (neg b) = neg (mul a b) := by
  have h : add (mul a b) (mul a (neg b)) = zero := by
    rw [← left_distrib, add_neg, mul_zero]
  have h2 := congrArg (fun x => add (neg (mul a b)) x) h
  rw [← add_assoc, neg_add, zero_add, add_zero] at h2
  exact h2

theorem neg_mul (a b : F) : mul (neg a) b = neg (mul a b) := by
  rw [mul_comm, mul_neg, mul_comm]

theorem neg_neg (a : F) : neg (neg a) = a := by
  have h : add (neg a) (neg (neg a)) = add (neg a) a := by
    rw [add_neg, neg_add]
  have h2 := congrArg (fun x => add a x) h
  rw [← add_assoc, add_neg, zero_add, ← add_assoc, add_neg, zero_add] at h2
  exact h2

theorem neg_add_eq (a b : F) : neg (add a b) = add (neg a) (neg b) := by
  have h : add (add a b) (add (neg a) (neg b)) = zero := by
    calc
      add (add a b) (add (neg a) (neg b))
          = add a (add b (add (neg a) (neg b))) := by rw [add_assoc]
      _   = add a (add (neg a) (add b (neg b))) := by
              rw [← add_assoc b (neg a) (neg b), add_comm b (neg a), add_assoc]
      _   = add (add a (neg a)) (add b (neg b)) := by rw [← add_assoc]
      _   = zero := by rw [add_neg, add_neg, zero_add]
  have h2 := congrArg (fun x => add (neg (add a b)) x) h
  rw [← add_assoc, neg_add, zero_add, add_zero] at h2
  exact h2.symm

theorem sub_self (a : F) : sub a a = zero := add_neg a

theorem add_le_add_right {a b : F} (c : F) (h : le a b) : le (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_le_add_left a b c h

theorem add_lt_add_right {a b : F} (c : F) (h : lt a b) : lt (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_lt_add_left a b c h

theorem add_le_add {a b c d : F} (h1 : le a b) (h2 : le c d) : le (add a c) (add b d) :=
  le_trans _ _ _ (add_le_add_right c h1) (add_le_add_left c d b h2)

theorem add_nonneg {a b : F} (ha : le zero a) (hb : le zero b) : le zero (add a b) := by
  have h := add_le_add ha hb
  rw [zero_add] at h
  exact h

theorem add_pos {a b : F} (ha : lt zero a) (hb : lt zero b) : lt zero (add a b) := by
  have h1 : lt (add zero zero) (add a zero) := add_lt_add_right zero ha
  have h2 : lt (add a zero) (add a b) := add_lt_add_left zero b a hb
  rw [zero_add] at h1
  exact lt_of_lt_of_le _ _ _ h1 (le_of_lt _ _ h2)

theorem add_pos_of_nonneg_of_pos {a b : F} (ha : le zero a) (hb : lt zero b) :
    lt zero (add a b) := by
  have h1 : le (add zero zero) (add a zero) := add_le_add_right zero ha
  have h2 : lt (add a zero) (add a b) := add_lt_add_left zero b a hb
  rw [zero_add] at h1
  exact lt_of_le_of_lt _ _ _ h1 h2

theorem lt_trans {a b c : F} (h1 : lt a b) (h2 : lt b c) : lt a c :=
  lt_of_lt_of_le a b c h1 (le_of_lt b c h2)

theorem sub_nonneg_of_le {a b : F} (h : le b a) : le zero (sub a b) := by
  have h2 := add_le_add_right (neg b) h
  rw [add_neg] at h2
  exact h2

theorem le_of_sub_nonneg {a b : F} (h : le zero (sub a b)) : le b a := by
  have h2 := add_le_add_right b h
  rw [zero_add] at h2
  unfold sub at h2
  rw [add_assoc, neg_add, add_zero] at h2
  exact h2

theorem neg_nonneg_of_nonpos {a : F} (h : le a zero) : le zero (neg a) := by
  have h2 := add_le_add_right (neg a) h
  rw [add_neg, zero_add] at h2
  exact h2

theorem sq_nonneg (a : F) : le zero (sq a) := by
  unfold sq
  cases lt_or_le zero a with
  | inl h => exact mul_nonneg a a (le_of_lt _ _ h) (le_of_lt _ _ h)
  | inr h =>
    have hn : le zero (neg a) := neg_nonneg_of_nonpos h
    have hprod : le zero (mul (neg a) (neg a)) := mul_nonneg _ _ hn hn
    rw [neg_mul, mul_neg, neg_neg] at hprod
    exact hprod

theorem ofNat_pos : ∀ n : Nat, lt (zero (F := F)) (ofNat (F := F) (n + 1))
  | 0 => zero_lt_one
  | n + 1 => add_pos (ofNat_pos n) zero_lt_one

theorem ofNat_nonneg (n : Nat) : le (zero (F := F)) (ofNat (F := F) n) := by
  cases n with
  | zero => exact le_refl zero
  | succ k => exact le_of_lt _ _ (ofNat_pos k)

end OrderedRing

/-! ### 2. Global Two-Vortex Taubes Subsolution Polynomial Positivity -/

/-- Exact integer polynomial identity for the cleared-denominator Taubes
    subsolution margin at a = 3 (A = p + 9, B = q + 9):
      9 A B^2 + 9 A^2 B - 81 A B - 36 A^2 - 36 B^2
      = 9 p q^2 + 9 p^2 q + 243 p q + 45 p^2 + 45 q^2 + 810 p + 810 q + 729.
    Every coefficient on the right-hand side is strictly positive, certifying
    that v_0(z) = ln(r_+^2/(r_+^2+9)) + ln(r_-^2/(r_-^2+9)) satisfies
    -Delta v_0 + exp(v_0) < 1 everywhere on R^2 \ {(+- d, 0)}. -/
theorem taubes_subsolution_margin_identity (p q : Int) :
    let A := p + 9
    let B := q + 9
    9 * A * B * B + 9 * A * A * B - 81 * A * B - 36 * A * A - 36 * B * B
    = 9 * p * q * q + 9 * p * p * q + 243 * p * q + 45 * p * p + 45 * q * q
      + 810 * p + 810 * q + 729 := by
  dsimp only
  grind

/-- Strict positivity of the Taubes subsolution margin for all p >= 0, q >= 0
    over any OrderedRing (in particular over R with p = r_+^2, q = r_-^2). -/
theorem taubes_subsolution_margin_pos {F : Type} [OrderedRing F]
    (p q : F) (hp : OrderedRing.le OrderedRing.zero p) (hq : OrderedRing.le OrderedRing.zero q) :
    OrderedRing.lt OrderedRing.zero
      (OrderedRing.add
        (OrderedRing.add
          (OrderedRing.add
            (OrderedRing.mul (OrderedRing.ofNat 9) (OrderedRing.mul p (OrderedRing.sq q)))
            (OrderedRing.mul (OrderedRing.ofNat 9) (OrderedRing.mul (OrderedRing.sq p) q)))
          (OrderedRing.add
            (OrderedRing.mul (OrderedRing.ofNat 243) (OrderedRing.mul p q))
            (OrderedRing.add
              (OrderedRing.mul (OrderedRing.ofNat 45) (OrderedRing.sq p))
              (OrderedRing.mul (OrderedRing.ofNat 45) (OrderedRing.sq q)))))
        (OrderedRing.add
          (OrderedRing.add
            (OrderedRing.mul (OrderedRing.ofNat 810) p)
            (OrderedRing.mul (OrderedRing.ofNat 810) q))
          (OrderedRing.ofNat 729))) := by
  open OrderedRing in
  have hp2 : le zero (sq p) := sq_nonneg p
  have hq2 : le zero (sq q) := sq_nonneg q
  have h1 : le zero (mul (ofNat 9) (mul p (sq q))) :=
    mul_nonneg _ _ (ofNat_nonneg (F := F) 9) (mul_nonneg _ _ hp hq2)
  have h2 : le zero (mul (ofNat 9) (mul (sq p) q)) :=
    mul_nonneg _ _ (ofNat_nonneg (F := F) 9) (mul_nonneg _ _ hp2 hq)
  have h3 : le zero (mul (ofNat 243) (mul p q)) :=
    mul_nonneg _ _ (ofNat_nonneg (F := F) 243) (mul_nonneg _ _ hp hq)
  have h4 : le zero (mul (ofNat 45) (sq p)) := mul_nonneg _ _ (ofNat_nonneg (F := F) 45) hp2
  have h5 : le zero (mul (ofNat 45) (sq q)) := mul_nonneg _ _ (ofNat_nonneg (F := F) 45) hq2
  have h6 : le zero (mul (ofNat 810) p) := mul_nonneg _ _ (ofNat_nonneg (F := F) 810) hp
  have h7 : le zero (mul (ofNat 810) q) := mul_nonneg _ _ (ofNat_nonneg (F := F) 810) hq
  have h8 : lt zero (ofNat (F := F) 729) := ofNat_pos (F := F) 728
  exact add_pos_of_nonneg_of_pos
    (add_nonneg (add_nonneg h1 h2) (add_nonneg h3 (add_nonneg h4 h5)))
    (add_pos_of_nonneg_of_pos (add_nonneg h6 h7) h8)

/-! ### 3. Polynomial-Decay Barrier h(r) = (1 + r^2 / a^2)^(-2) Laplacian Bound -/

/-- Exact algebraic completion-of-square identity:
      u^2 - 6 u + 9 = (u - 3)^2 >= 0
    showing that for h(r) = (1 + r^2 / a^2)^(-2) and u = 1 + r^2 / a^2 > 0,
    Delta h / h = (8 / a^2) (2 u - 3) / u^2 <= 8 / (3 a^2) everywhere on R^2.
    For a = 10, this yields -Delta h >= -(2 / 75) h globally. -/
theorem poly_barrier_laplacian_bound {F : Type} [OrderedRing F] (u : F) :
    OrderedRing.le OrderedRing.zero
      (OrderedRing.sub
        (OrderedRing.add (OrderedRing.sq u) (OrderedRing.ofNat 9))
        (OrderedRing.mul (OrderedRing.ofNat 6) u)) := by
  open OrderedRing in
  have hsq : le zero (sq (sub u (ofNat 3))) := sq_nonneg (sub u (ofNat 3))
  have hid : sq (sub u (ofNat 3)) = sub (add (sq u) (ofNat 9)) (mul (ofNat 6) u) := by
    have hof3 : ofNat (F := F) 3 = add (add one one) one := rfl
    have hof6 : ofNat (F := F) 6 = add (add (add (add (add one one) one) one) one) one := rfl
    have hof9 : ofNat (F := F) 9 =
        add (add (add (add (add (add (add (add one one) one) one) one) one) one) one) one := rfl
    rw [hof3, hof6, hof9]
    unfold sq sub
    have hmul : mul (add u (neg (add (add (one (F := F)) one) one))) (add u (neg (add (add one one) one))) =
        add (mul u u)
          (add (mul u (neg (add (add one one) one)))
            (add (mul (neg (add (add one one) one)) u)
              (mul (neg (add (add one one) one)) (neg (add (add one one) one))))) := by
      rw [right_distrib, left_distrib, left_distrib, add_assoc]
    rw [hmul, mul_neg, neg_mul, mul_neg, neg_mul, neg_neg, mul_comm (add (add one one) one) u]
    -- Simplify 3*3 = 9 and -(3u) + -(3u) = -(6u)
    have h9 : mul (add (add (one (F := F)) one) one) (add (add one one) one) =
        add (add (add (add (add (add (add (add one one) one) one) one) one) one) one) one := by
      simp only [left_distrib, right_distrib, one_mul, add_assoc]
    have h6 : add (neg (mul u (add (add one one) one))) (neg (mul u (add (add one one) one))) =
        neg (mul (add (add (add (add (add one one) one) one) one) one) u) := by
      rw [← neg_add_eq, mul_comm u (add (add one one) one), ← right_distrib]
      simp only [add_assoc]
    rw [h9]
    -- Reorder terms: u^2 + (-3u + (-3u + 9)) = (u^2 + 9) + -(6u)
    calc
      add (mul u u)
          (add (neg (mul u (add (add one one) one)))
            (add (neg (mul u (add (add one one) one)))
              (add (add (add (add (add (add (add (add one one) one) one) one) one) one) one) one)))
          = add (mul u u)
              (add (add (neg (mul u (add (add one one) one))) (neg (mul u (add (add one one) one))))
                (add (add (add (add (add (add (add (add one one) one) one) one) one) one) one) one)) := by
            rw [← add_assoc (neg (mul u (add (add one one) one)))]
      _   = add (mul u u)
              (add (add (add (add (add (add (add (add (add one one) one) one) one) one) one) one) one)
                (add (neg (mul u (add (add one one) one))) (neg (mul u (add (add one one) one))))) := by
            rw [add_comm (add (neg (mul u (add (add one one) one))) (neg (mul u (add (add one one) one))))]
      _   = add (add (mul u u)
              (add (add (add (add (add (add (add (add one one) one) one) one) one) one) one) one))
              (neg (mul (add (add (add (add (add one one) one) one) one) one) u)) := by
            rw [← add_assoc, h6]
  rw [← hid]
  exact hsq

/-! ### 4. Convex-Combination Endpoint Minimization for Barrier Phi -/

/-- For any affine combination f(w) = q_p * w + q_m * (1 - w) on w in [w_lo, w_hi],
    f(w) is bounded below by the minimum of its two endpoint values f(w_lo) and f(w_hi).
    Used by `eval_barrier_lower` to eliminate dependency wrapping in the global
    modified-Bessel barrier Phi = K_0(0.7 s_+) + K_0(0.7 s_-). -/
theorem affine_min_endpoints {F : Type} [OrderedRing F]
    (qp qm w wl wh m : F)
    (hwl : OrderedRing.le wl w) (hwh : OrderedRing.le w wh)
    (hlo : OrderedRing.le m (OrderedRing.add (OrderedRing.mul qp wl) (OrderedRing.mul qm (OrderedRing.sub OrderedRing.one wl))))
    (hhi : OrderedRing.le m (OrderedRing.add (OrderedRing.mul qp wh) (OrderedRing.mul qm (OrderedRing.sub OrderedRing.one wh)))) :
    OrderedRing.le m (OrderedRing.add (OrderedRing.mul qp w) (OrderedRing.mul qm (OrderedRing.sub OrderedRing.one w))) := by
  open OrderedRing in
  have hdiff : ∀ a b : F,
      sub (add (mul qp a) (mul qm (sub one a))) (add (mul qp b) (mul qm (sub one b))) =
      mul (sub qp qm) (sub a b) := by
    intro a b
    unfold sub
    rw [left_distrib qm one (neg a), left_distrib qm one (neg b), mul_one, mul_neg, mul_neg]
    rw [neg_add_eq (mul qp b) (add qm (neg (mul qm b))), neg_add_eq qm (neg (mul qm b)), neg_neg]
    rw [right_distrib qp (neg qm) (add a (neg b)),
        left_distrib qp a (neg b), left_distrib (neg qm) a (neg b),
        mul_neg qp b, neg_mul qm a, neg_mul qm (neg b), mul_neg qm b, neg_neg]
    -- Both sides equal qp*a - qp*b - qm*a + qm*b
    calc
      add (add (mul qp a) (add qm (neg (mul qm a))))
          (add (neg (mul qp b)) (add (neg qm) (mul qm b)))
          = add (mul qp a)
              (add (add qm (neg (mul qm a)))
                (add (neg (mul qp b)) (add (neg qm) (mul qm b)))) := by rw [add_assoc]
      _   = add (mul qp a)
              (add (neg (mul qp b))
                (add (add qm (neg (mul qm a))) (add (neg qm) (mul qm b)))) := by
            rw [← add_assoc (add qm (neg (mul qm a))) (neg (mul qp b)),
                add_comm (add qm (neg (mul qm a))) (neg (mul qp b)), add_assoc]
      _   = add (add (mul qp a) (neg (mul qp b)))
              (add (add qm (neg qm)) (add (neg (mul qm a)) (mul qm b))) := by
            rw [← add_assoc (mul qp a) (neg (mul qp b))]
            congr 1
            rw [add_assoc qm (neg (mul qm a)) (add (neg qm) (mul qm b)),
                ← add_assoc (neg (mul qm a)) (neg qm) (mul qm b),
                add_comm (neg (mul qm a)) (neg qm),
                add_assoc (neg qm) (neg (mul qm a)) (mul qm b),
                ← add_assoc qm (neg qm)]
      _   = add (add (mul qp a) (neg (mul qp b)))
              (add (neg (mul qm a)) (mul qm b)) := by
            rw [add_neg, zero_add]
  cases lt_or_le qm qp with
  | inl hlt =>
    have hq : le zero (sub qp qm) := sub_nonneg_of_le (le_of_lt _ _ hlt)
    have hw : le zero (sub w wl) := sub_nonneg_of_le hwl
    have hnonneg : le zero (mul (sub qp qm) (sub w wl)) := mul_nonneg _ _ hq hw
    rw [← hdiff w wl] at hnonneg
    exact le_trans _ _ _ hlo (le_of_sub_nonneg hnonneg)
  | inr hle =>
    have hq : le zero (sub qm qp) := sub_nonneg_of_le hle
    have hw : le zero (sub wh w) := sub_nonneg_of_le hwh
    have hnonneg : le zero (mul (sub qm qp) (sub wh w)) := mul_nonneg _ _ hq hw
    have hflip : mul (sub qm qp) (sub wh w) = mul (sub qp qm) (sub w wh) := by
      unfold sub
      have h1 : add qm (neg qp) = neg (add qp (neg qm)) := by
        rw [neg_add_eq, neg_neg, add_comm]
      have h2 : add wh (neg w) = neg (add w (neg wh)) := by
        rw [neg_add_eq, neg_neg, add_comm]
      rw [h1, h2, neg_mul, mul_neg, neg_neg]
    rw [hflip, ← hdiff w wh] at hnonneg
    exact le_trans _ _ _ hhi (le_of_sub_nonneg hnonneg)

end AbelianHiggsWall
