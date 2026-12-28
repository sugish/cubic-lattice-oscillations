import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Algebra.Monoid

/-!
# Scales in the short-window reconstruction

See §1 and §3 of `paper/equivalence/local-window-v01.md`.
The contour bound is a hypothesis. The scale argument uses only the eventual
lower bound on the squared logarithm, so it works with other losses as well.
-/

open Filter
open scoped Topology

namespace LocalWindow

variable {ι : Type*} {F : Filter ι} {T W X L E : ι → ℝ}

/-- Invert a positive ratio tending to zero. -/
private theorem large_ratio {a b : ι → ℝ}
    (ha : ∀ᶠ i in F, 0 < a i) (hb : ∀ᶠ i in F, 0 < b i)
    (h : Tendsto (fun i => a i / b i) F (𝓝 0)) :
    Tendsto (fun i => b i / a i) F atTop := by
  refine tendsto_atTop.2 fun M => ?_
  have hm : (0 : ℝ) < max 1 M := zero_lt_one.trans_le (le_max_left _ _)
  filter_upwards [ha, hb, h.eventually (gt_mem_nhds (one_div_pos.mpr hm))] with i ai bi hi
  have hlt := (div_lt_div_iff₀ bi hm).mp hi
  rw [one_mul, mul_comm] at hlt
  exact (le_max_right 1 M).trans ((le_div_iff₀ ai).mpr hlt.le)

/-- The hypotheses of (1) transfer the contour bound to the window estimator. The conclusion includes growth of the prime cutoff even after
division by the full logarithmic loss. -/
theorem window_scales {C : ℝ} (hC : 0 ≤ C)
    (hT : ∀ᶠ i in F, 0 < T i) (hW : ∀ᶠ i in F, 0 < W i)
    (hX : ∀ᶠ i in F, Real.sqrt (T i) ≤ X i)
    (hL : ∀ᶠ i in F, 1 ≤ L i ^ 2)
    (hshort : Tendsto (fun i => W i / T i) F (𝓝 0))
    (hsmall : Tendsto (fun i => X i * L i ^ 2 / W i) F (𝓝 0))
    (hE : ∀ᶠ i in F, 0 ≤ E i ∧ E i ≤ C * (Real.sqrt (T i) + X i) * L i ^ 2) :
    (∀ᶠ i in F, 0 < W i ∧ W i ≤ T i) ∧
    Tendsto (fun i => T i / W i) F atTop ∧
    Tendsto (fun i => E i / W i) F (𝓝 0) ∧
    Tendsto (fun i => X i * W i / T i / L i ^ 2) F atTop ∧
    Tendsto (fun i => X i * W i / T i) F atTop := by
  have hx : ∀ᶠ i in F, 0 < X i := by
    filter_upwards [hT, hX] with i ti xi
    exact (Real.sqrt_pos.2 ti).trans_le xi
  have hl : ∀ᶠ i in F, 0 < L i ^ 2 := hL.mono fun _ hi => zero_lt_one.trans_le hi
  have hratio := large_ratio (hx.and hl |>.mono fun _ h => mul_pos h.1 h.2) hW hsmall
  have hp : Tendsto (fun i => X i * W i / T i / L i ^ 2) F atTop := by
    refine tendsto_atTop.2 fun M => ?_
    filter_upwards [hratio.eventually (eventually_ge_atTop M), hT, hW, hX, hx, hl]
      with i hi ti wi xi xi' li
    refine hi.trans ?_
    rw [le_div_iff₀ li, div_mul_eq_mul_div, div_le_div_iff₀ (mul_pos xi' li) ti]
    have ht : T i ≤ X i * X i := by
      simpa only [Real.mul_self_sqrt ti.le] using mul_self_le_mul_self (Real.sqrt_nonneg _) xi
    calc
      _ ≤ W i * L i ^ 2 * (X i * X i) :=
        mul_le_mul_of_nonneg_left ht (mul_nonneg wi.le li.le)
      _ = _ := by ac_rfl
  refine ⟨?_, large_ratio hW hT hshort, ?_, hp, ?_⟩
  · filter_upwards [hW, hT, hshort.eventually (gt_mem_nhds zero_lt_one)] with i wi ti hi
    exact ⟨wi, ((div_lt_one ti).mp hi).le⟩
  · have hu : Tendsto (fun i => C * 2 * (X i * L i ^ 2 / W i)) F (𝓝 0) := by
      simpa only [mul_zero] using hsmall.const_mul (C * 2)
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hu ?_ ?_
    · filter_upwards [hW, hE] with i wi ei
      exact div_nonneg ei.1 wi.le
    · filter_upwards [hX, hW, hE] with i xi wi ei
      rw [← mul_div_assoc, ← mul_assoc, mul_assoc C 2, two_mul]
      exact div_le_div_of_nonneg_right (ei.2.trans (mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left (add_le_add xi le_rfl) hC) (sq_nonneg _))) wi.le
  · refine tendsto_atTop.2 fun M => ?_
    filter_upwards [hp.eventually (eventually_ge_atTop M), hT, hW, hx, hL]
      with i hi ti wi xi li
    exact hi.trans (div_le_self (div_nonneg (mul_nonneg xi.le wi.le) ti.le) li)

#print axioms window_scales

end LocalWindow
