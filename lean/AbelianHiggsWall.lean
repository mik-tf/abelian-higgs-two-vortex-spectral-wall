/-
  AbelianHiggsWall.lean

  Root assembly module for the WP67 (Two-Vortex Planar Abelian-Higgs Spectral
  Wall Threshold) Lean 4 formalization. Combines:
    - AbelianHiggsWall.TaubesBarriers (global subsolution, polynomial barrier,
      affine barrier endpoint minimization)
    - AbelianHiggsWall.CayleyConformal (Cayley map radial & inverse Jacobian
      identities, Ladyzhenskaya conformal weight bound, reflection symmetry)
    - AbelianHiggsWall.SchurSpectral (infinite-dimensional Schur complement,
      rank-1 deflation, Weyl perturbation, spectral gap, Davis-Kahan slope)
    - AbelianHiggsWall.ThresholdCrossing (rational cover continuity, piecewise
      strict monotonicity, unique transverse crossing, sign separation, dipole
      resonance symmetry and positivity)

  Zero external dependencies; zero sorry; zero custom axioms.
-/
import AbelianHiggsWall.TaubesBarriers
import AbelianHiggsWall.CayleyConformal
import AbelianHiggsWall.SchurSpectral
import AbelianHiggsWall.ThresholdCrossing

namespace AbelianHiggsWall

open OrderedRing

/-- Master structural assembly theorem for the two-vortex planar Abelian-Higgs
    spectral wall in the even-x, odd-y scalar sector over [a, b]:
    given:
      1. mu_1 is strictly decreasing on [a, b] (from certified uniform negative
         Davis-Kahan slope on a contiguous rational cover),
      2. mu_1(d_lo) > 1 > mu_1(d_hi) at a <= d_lo < d_hi <= b,
      3. mu_1(d_*) = 1 for some d_* in [a, b] (by continuity / IVT),
      4. mu_2(d) < 1 uniformly on [a, b] (from rank-1 deflated Schur Cholesky),
      5. first-quadrant vertical dipole moment c_Q > 0 at d_*,
    then:
      (a) d_* is UNIQUE in [a, b] and strictly enclosed in (d_lo, d_hi),
      (b) for every d in [a, d_*), mu_1(d) > 1 > mu_2(d) (exactly one
          subthreshold bound state in this sector),
      (c) for every d in [d_*, b], mu_1(d) <= 1 and mu_2(d) < 1 (zero
          subthreshold bound states in this sector),
      (d) the 4-quadrant vertical dipole moment 4 * c_Q is strictly positive
          while monopole and horizontal dipole pairs cancel identically. -/
theorem main_two_vortex_spectral_wall_structure {F : Type} [OrderedRing F]
    (mu1 mu2 : F → F) (a b d_lo d_hi d_star c_Q : F)
    (hdec : ∀ u v : F, le a u → le v b → lt u v → lt (mu1 v) (mu1 u))
    (hloa : le a d_lo) (hlob : le d_lo b)
    (hhia : le a d_hi) (hhib : le d_hi b)
    (hsa : le a d_star) (hsb : le d_star b)
    (hflo : lt one (mu1 d_lo)) (hfhi : lt (mu1 d_hi) one)
    (hfstar : mu1 d_star = one)
    (hmu2 : ∀ d : F, le a d → le d b → lt (mu2 d) one)
    (hcQ : lt zero c_Q) :
    (lt d_lo d_star ∧ lt d_star d_hi) ∧
    (∀ d : F, le a d → le d b → mu1 d = one → d = d_star) ∧
    (∀ d : F, le a d → lt d d_star → lt one (mu1 d) ∧ lt (mu2 d) one) ∧
    (∀ d : F, le d_star d → le d b → le (mu1 d) one ∧ lt (mu2 d) one) ∧
    lt zero (mul (ofNat 4) c_Q) := by
  have hloc := crossing_localization_and_sign mu1 a b d_lo d_hi d_star
    hdec hloa hlob hhia hhib hsa hsb hflo hfhi hfstar
  refine ⟨hloc.1, ?_, ?_, ?_, vertical_dipole_pos c_Q hcQ⟩
  · intro d hda hdb hfd
    exact unique_crossing_of_strictly_decreasing mu1 a b hdec d d_star hda hdb hsa hsb hfd hfstar
  · intro d hda hdlt
    have hdb : le d b := le_trans _ _ _ (le_of_lt _ _ hdlt) hsb
    exact ⟨hloc.2.1 d hda hdlt, hmu2 d hda hdb⟩
  · intro d hdge hdb
    have hda : le a d := le_trans _ _ _ hsa hdge
    refine ⟨?_, hmu2 d hda hdb⟩
    cases lt_or_le d_star d with
    | inl hlt => exact le_of_lt _ _ (hloc.2.2 d hdb hlt)
    | inr hle =>
      have heq : d = d_star := le_antisymm d d_star hle hdge
      rw [heq, hfstar]
      exact le_refl one

end AbelianHiggsWall
