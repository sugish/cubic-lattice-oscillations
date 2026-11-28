import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Algebra.Monoid

/-!
# テータ重みの極限と一様平方根上界

正整数上の重みが各点で 1 における点質量に近づく場合を扱う。
格子由来の素数和への適用で用いる解析的な入力は、任意の定数倍の
平方根を越える値が任意に大きな整数に現れること（下の excursions）
である。各有限和の収束と、一様上界の不可能性はここで証明する。
-/

open Filter
open scoped BigOperators Topology

namespace WeightObstruction

/-- 各打切りで正整数 1 ≤ d ≤ n にわたって取る和。 -/
noncomputable def weightedSum (P w : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ d ∈ Finset.Icc 1 n, w d * P (n / d)

variable {ι : Type*} {l : Filter ι} (P : ℕ → ℝ) (w : ι → ℕ → ℝ)

/-- 係数の各点収束を有限和に適用し、極限の d = 1 の項を評価する。 -/
theorem tendsto_weightedSum
    (hw : ∀ d : ℕ, 1 ≤ d → Tendsto (fun j => w j d) l (𝓝 (if d = 1 then 1 else 0)))
    {n : ℕ} (hn : 1 ≤ n) :
    Tendsto (fun j => weightedSum P (w j) n) l (𝓝 (P n)) := by
  have hsum := tendsto_finsetSum (Finset.Icc 1 n) fun d hd =>
    (hw d (Finset.mem_Icc.mp hd).1).mul_const (P (n / d))
  simpa [weightedSum, ite_mul, hn] using hsum

/-- 任意の定数・開始点に対し、ある一つの打切りで最終的に全重みが上限を超える。 -/
theorem eventually_exceeds_sqrt
    (hw : ∀ d : ℕ, 1 ≤ d → Tendsto (fun j => w j d) l (𝓝 (if d = 1 then 1 else 0)))
    (excursions : ∀ (C : ℝ) (N : ℕ), ∃ n ≥ N, C * Real.sqrt n < |P n|)
    (C : ℝ) (N : ℕ) :
    ∃ n ≥ max 1 N, ∀ᶠ j in l, C * Real.sqrt n < |weightedSum P (w j) n| := by
  obtain ⟨n, hn, hP⟩ := excursions C (max 1 N)
  have hlim := (tendsto_weightedSum P w hw ((le_max_left 1 N).trans hn)).abs
  exact ⟨n, hn, (tendsto_order.mp hlim).1 _ hP⟩

/-- 共通の C,N による平方根上界は、重みの添字を十分先に限っても成立しない。 -/
theorem no_uniform_sqrt_bound [l.NeBot]
    (hw : ∀ d : ℕ, 1 ≤ d → Tendsto (fun j => w j d) l (𝓝 (if d = 1 then 1 else 0)))
    (excursions : ∀ (C : ℝ) (N : ℕ), ∃ n ≥ N, C * Real.sqrt n < |P n|) :
    ¬ ∃ (C : ℝ) (N : ℕ), ∀ᶠ j in l, ∀ n ≥ N,
      |weightedSum P (w j) n| ≤ C * Real.sqrt n := by
  rintro ⟨C, N, hbound⟩
  obtain ⟨n, hn, hlarge⟩ := eventually_exceeds_sqrt P w hw excursions C N
  obtain ⟨j, hj, hj'⟩ := (hbound.and hlarge).exists
  exact (not_lt_of_ge (hj n ((le_max_right 1 N).trans hn))) hj'

end WeightObstruction
