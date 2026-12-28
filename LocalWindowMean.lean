import LocalWindow

/-!
# Reading the degree-one term from the same window

Subtract the measured defect at 1 + v_p(n) before averaging.  This works
also at ramified primes and needs no tail estimate for a limiting law of
valuations.  The mean estimate for the corrected factorial increments
is stated separately as an input.
-/

noncomputable section
namespace LocalWindow

variable {p n N h i : ℕ} {T W logp E c d : ℝ} {U : ℕ} {B D : ℕ → ℝ}
    {g : ℕ → ℕ} {S : ℝ → ℝ} {M A : Moment}

def avg (N : ℕ) (f : ℕ → ℝ) :=
  (∑ i ∈ Finset.range N, f i) / N

def block (C : ℕ → ℝ) (N : ℕ) := avg N (fun i => C (N+i))

theorem avg_neg (N : ℕ) (f : ℕ → ℝ) :
    avg N (fun i => - f i) = - avg N f := by
  unfold avg
  rw [Finset.sum_neg_distrib, neg_div]

theorem avg_add (N : ℕ) (f g : ℕ → ℝ) :
    avg N (fun i => f i + g i) = avg N f + avg N g := by
  unfold avg
  rw [Finset.sum_add_distrib, add_div]

theorem avg_sub (N : ℕ) (f g : ℕ → ℝ) :
    avg N (fun i => f i - g i) = avg N f - avg N g := by
  unfold avg
  rw [Finset.sum_sub_distrib, sub_div]

theorem avg_const (hn : 0 < N) (x : ℝ) : avg N (fun _ => x) = x := by
  unfold avg
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_div_cancel_left₀]
  positivity

theorem avg_congr {f g : ℕ → ℝ} (h : ∀ i < N, f i = g i) : avg N f = avg N g := by
  unfold avg
  congr 1
  exact Finset.sum_congr rfl fun i hi => h i (Finset.mem_range.mp hi)

theorem avg_error (hn : 0 < N) {f g : ℕ → ℝ}
    (h : ∀ i < N, |f i - g i| ≤ E) : |avg N f - avg N g| ≤ E := by
  rw [← avg_sub]
  have hp : (0:ℝ) < N := by exact_mod_cast hn
  unfold avg
  rw [abs_div, abs_of_pos hp, div_le_iff₀ hp]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply (Finset.sum_le_sum (fun i hi => h i (Finset.mem_range.mp hi))).trans_eq
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_comm]

theorem sum_blocks (C : ℕ → ℝ) (p N : ℕ) :
    ∑ i ∈ Finset.range N, ∑ h ∈ Finset.range p, C (p*i+h) =
      ∑ i ∈ Finset.range (p*N), C i := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, ih, Nat.mul_succ, Finset.sum_range_add]

theorem block_grid (C : ℕ → ℝ) (p N : ℕ) :
    avg N (fun i => avg p (fun h => C (p*(N+i)+h))) = block C (p*N) := by
  unfold block avg
  have h := sum_blocks (fun j => C (p*N+j)) p N
  simp only [Nat.mul_add, Nat.add_assoc, div_eq_mul_inv, Nat.cast_mul]
  rw [← Finset.sum_mul, h, mul_inv_rev]
  ring

/-- A bounded computation of v_p(n). The prime hypothesis can be
weakened to p ≥ 2 throughout these arithmetic identities. -/
def orderAt (p n : ℕ) := Nat.findGreatest (fun e => p^e ∣ n) n

theorem order_dvd (p n : ℕ) : p ^ orderAt p n ∣ n :=
  Nat.findGreatest_spec (P := fun e => p^e ∣ n) (Nat.zero_le n) (by simp)

theorem order_factor (hp : 2 ≤ p) (hn : 0 < n) :
    ∃ m, ¬ p ∣ m ∧ n = p ^ orderAt p n * m := by
  obtain ⟨m, hm⟩ := order_dvd p n
  refine ⟨m, ?_, hm⟩
  intro hd
  have hdiv : p^(orderAt p n+1) ∣ n := by
    rw [pow_succ]
    exact (mul_dvd_mul_left _ hd).trans (dvd_of_eq hm.symm)
  have hlt : orderAt p n + 1 < p^(orderAt p n+1) := Nat.lt_pow_self hp
  have hb := hlt.le.trans (Nat.le_of_dvd hn hdiv)
  exact Nat.findGreatest_is_greatest (P := fun e => p^e ∣ n)
    (Nat.lt_succ_self (orderAt p n)) hb hdiv

theorem LocalData.next (h : LocalData (corrected B D) p logp c g) (hn : 0 < n) :
    corrected B D (p*n) - corrected B D n = c + logp * defect g (orderAt p n+1) := by
  obtain ⟨m, hm, hnm⟩ := order_factor h.size hn
  have h' := h.increment (orderAt p n) m hm
  rwa [← hnm] at h'

theorem grid_fits (ht : 0 < T) (hw : 0 < W) (hp : 2 ≤ p) (hpN : 0 < N)
    (hN : 2 * T ≤ W * N) (hu : 6*p*N ≤ U) (hi : i < N) (hh : h < p) :
    Fits T W U (p*(N+i)) (p*(N+i)+h) := by
  have hle : p ≤ p*(N+i) := by
    simpa only [Nat.mul_one] using Nat.mul_le_mul_left p (show 1 ≤ N+i by omega)
  have hu' : p*(N+i)+h ≤ U := by
    have hm := Nat.mul_le_mul_left p (show N+i+1 ≤ 2*N by omega)
    rw [Nat.mul_add] at hm
    nlinarith
  refine ⟨ht, hw, by omega, by omega, by omega, hu', ?_⟩
  push_cast
  have h1 : (h : ℝ) ≤ p := by exact_mod_cast hh.le
  have h2 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 2*T by positivity)
  have h3 := mul_le_mul_of_nonneg_right hN (Nat.cast_nonneg (α := ℝ) p)
  nlinarith [show 0 ≤ W * p * i by positivity]

def defectAt (A : Moment) (T W logp : ℝ) (N p n : ℕ) : ℕ :=
  if orderAt p n = 0 then 0 else observations A T W logp N p (orderAt p n + 1)

/-- Every valuation encountered in the first block is within the
four-twist range, including the largest power of p dividing a sample. -/
theorem Estimate.defectAt_exact (est : Estimate M B D S T W E U)
    (loc : LocalData (corrected B D) p logp c g)
    (ht : 0 < T) (hw : 0 < W) (hN : 2 * T ≤ W * N)
    (hu : 6*p*N ≤ U) (hgap : 128 * E < W * logp)
    (data : Increments M A T W U) (hi : i < N) :
    defectAt A T W logp N p (N+i) = defect g (orderAt p (N+i)+1) := by
  unfold defectAt
  split
  next h => simp [h, defect_one]
  next h =>
    apply est.read_defect loc ht hw hN hgap data (by omega)
    have hle := Nat.le_of_dvd (show 0 < N+i by omega) (order_dvd p (N+i))
    have hc := Nat.mul_le_mul_left p (show N+1+2*p^orderAt p (N+i) ≤ 6*N by omega)
    rw [pow_succ]
    nlinarith

/-- Average the near-twist comparisons, then remove the exact defect. -/
def row (A : Moment) (T W logp : ℝ) (N p n : ℕ) : ℝ :=
  avg p (fun h => estimator A T W (p*n) (p*n+h)) -
    logp * defectAt A T W logp N p n

def profile (A : Moment) (T W logp : ℝ) (N p : ℕ) : ℝ :=
  avg N (fun i => row A T W logp N p (N+i))

def firstDegree (A : Moment) (T W logp : ℝ) (N p : ℕ) : ℕ :=
  ⌊1 + profile A T W logp N p / logp + 1/2⌋.toNat

theorem Estimate.row_error (est : Estimate M B D S T W E U)
    (loc : LocalData (corrected B D) p logp c g)
    (ht : 0 < T) (hw : 0 < W) (hpN : 0 < N) (hN : 2 * T ≤ W * N)
    (hu : 6*p*N ≤ U) (hgap : 128 * E < W * logp)
    (data : Increments M A T W U) (hi : i < N) :
    |row A T W logp N p (N+i) -
      (corrected B D (N+i) + c - avg p (fun h => corrected B D (p*(N+i)+h)))|
       ≤ 32 * E / W := by
  have hp : 0 < p := by have := loc.size; omega
  have hpair : |avg p (fun a => estimator A T W (p*(N+i)) (p*(N+i)+a)) -
      avg p (fun a => corrected B D (p*(N+i)) - corrected B D (p*(N+i)+a))|
        ≤ 32 * E / W := by
    apply avg_error hp
    intro a ha
    have f := grid_fits ht hw loc.size hpN hN hu hi ha
    rw [← f.locality data]
    exact est.error f
  rw [avg_sub p (fun _ => corrected B D (p*(N+i))), avg_const hp] at hpair
  have hnext := loc.next (show 0 < N+i by omega)
  rw [row, est.defectAt_exact loc ht hw hN hu hgap data hi]
  apply (abs_le.mpr ?_)
  obtain ⟨hl, hr⟩ := abs_le.mp hpair
  constructor <;> linarith

/-- The exact defect subtraction leaves only an ordinary block-mean
difference. No approximation to a p-adic valuation frequency is needed. -/
theorem Estimate.profile_error (est : Estimate M B D S T W E U)
    (loc : LocalData (corrected B D) p logp c g)
    (ht : 0 < T) (hw : 0 < W) (hpN : 0 < N) (hN : 2 * T ≤ W * N)
    (hu : 6*p*N ≤ U) (hgap : 128 * E < W * logp)
    (data : Increments M A T W U) :
    |profile A T W logp N p -
      (block (corrected B D) N + c - block (corrected B D) (p*N))| ≤ 32 * E / W := by
  have herr := avg_error hpN (f := fun i => row A T W logp N p (N+i))
    (g := fun i => corrected B D (N+i) + c -
      avg p (fun h => corrected B D (p*(N+i)+h)))
    (fun i hi => est.row_error loc ht hw hpN hN hu hgap data hi)
  rw [avg_sub N (fun i => corrected B D (N+i)+c), avg_add N (fun i => corrected B D (N+i))
    (fun _ => c), avg_const hpN, block_grid] at herr
  exact herr

/-- Recovery of g₁ also at ramified primes. The degree d only occurs
in the hypotheses; the algorithm sees just p, log p and the window. -/
theorem Estimate.recover_first (est : Estimate M B D S T W E U)
    (loc : LocalData (corrected B D) p logp ((g 1 - d)*logp) g)
    (ht : 0 < T) (hw : 0 < W) (hpN : 0 < N) (hN : 2 * T ≤ W * N)
    (hu : 6*p*N ≤ U) (hgap : 128 * E < W * logp)
    (data : Increments M A T W U)
    (hmean : |block (corrected B D) N - block (corrected B D) (p*N) -
      (d-1)*logp| ≤ logp/4) :
    firstDegree A T W logp N p = g 1 := by
  have hl := loc.positive
  have h₁ := abs_le.mp (est.profile_error loc ht hw hpN hN hu hgap data)
  have h₂ := abs_le.mp hmean
  have hs : 32 * E / W < logp/4 := (div_lt_iff₀ hw).mpr (by linarith)
  have hf : ⌊1 + profile A T W logp N p / logp + 1/2⌋ = (g 1 : ℤ) := by
    rw [Int.floor_eq_iff]
    push_cast
    constructor <;> field_simp <;> linarith
  unfold firstDegree
  rw [hf, Int.toNat_natCast]

/-- A single finite-window algorithm for all required residue degrees. -/
def recoverAll (A : Moment) (T W logp : ℝ) (N p J f : ℕ) : ℕ :=
  if f = 1 then firstDegree A T W logp N p
  else solve (observations A T W logp N p) J f

theorem Estimate.recover_all (est : Estimate M B D S T W E U)
    (loc : LocalData (corrected B D) p logp ((g 1 - d)*logp) g)
    (ht : 0 < T) (hw : 0 < W) (hpN : 0 < N) (hN : 2 * T ≤ W * N)
    {J : ℕ} (hu : 6*p*N ≤ U) (hu' : p*(N+1)+2*p^J ≤ U)
    (hgap : 128 * E < W * logp) (data : Increments M A T W U)
    (hmean : |block (corrected B D) N - block (corrected B D) (p*N) -
      (d-1)*logp| ≤ logp/4) :
    ∀ f : ℕ, 1 ≤ f → f ≤ J → recoverAll A T W logp N p J f = g f := by
  intro f hf hj
  unfold recoverAll
  split
  next h =>
    subst f
    exact est.recover_first loc ht hw hpN hN hu hgap data hmean
  next h =>
    exact est.recover loc ht hw hN hgap data hu' f (by omega) hj

/-- Remainder in the first-order summatory asymptotic. L is the logarithm
on positive integers. The convention at zero only affects the remainder. -/
def remainder (C L : ℕ → ℝ) (d b : ℝ) (n : ℕ) :=
  avg n C - ((1-d)*L n + b)

theorem block_prefix (C : ℕ → ℝ) (hn : 0 < N) :
    block C N = 2 * avg (2*N) C - avg N C := by
  unfold block avg
  rw [two_mul N, Finset.sum_range_add]
  push_cast
  have hp : (0:ℝ) < N := by exact_mod_cast hn
  field_simp
  ring

theorem mean_gap {C L : ℕ → ℝ} {b : ℝ} (hp : 2 ≤ p) (hn : 0 < N)
    (hl : ∀ n, 0 < n → L (p*n) = L n + L p)
    (hr : ∀ n, N ≤ n → |remainder C L d b n| ≤ L p / 24) :
    |block C N - block C (p*N) - (d-1)*L p| ≤ L p / 4 := by
  have hn' : N ≤ p*N := Nat.le_mul_of_pos_left N (by omega)
  have h₁ := abs_le.mp (hr N le_rfl)
  have h₂ := abs_le.mp (hr (p*N) hn')
  have h₃ := abs_le.mp (hr (2*N) (by omega))
  have h₄ := abs_le.mp (hr (2*(p*N)) (by omega))
  unfold remainder at h₁ h₂ h₃ h₄
  rw [hl N hn] at h₂
  rw [show L (2*(p*N)) = L (2*N) + L p by
    rw [show 2*(p*N) = p*(2*N) by ring, hl (2*N) (by omega)]] at h₄
  rw [block_prefix C hn, block_prefix C (hn.trans_le hn')]
  apply abs_le.mpr
  constructor <;> linarith

open Filter
open scoped Topology

theorem eventual_mean_gap {C L : ℕ → ℝ} {b r : ℝ} (hr : 0 < r)
    (h : Tendsto (remainder C L d b) atTop (𝓝 0)) :
    ∀ᶠ N in atTop, ∀ p : ℕ, 2 ≤ p → r ≤ L p →
      (∀ n, 0 < n → L (p*n) = L n + L p) →
      |block C N - block C (p*N) - (d-1)*L p| ≤ L p / 4 := by
  have hpos : 0 < r/24 := by positivity
  obtain ⟨n₀, hn₀⟩ := eventually_atTop.1 (((tendsto_order.mp h).1 _ (neg_lt_zero.mpr hpos)).and
    ((tendsto_order.mp h).2 _ hpos))
  filter_upwards [eventually_ge_atTop n₀, eventually_gt_atTop 0] with n hn hn'
  intro a ha hra hlog
  apply mean_gap (b := b) ha hn' hlog
  intro k hk
  obtain ⟨h₀, h₁⟩ := hn₀ k (hn.trans hk)
  apply abs_le.mpr
  constructor <;> linarith

variable {ι : Type*}

/-- Every sufficiently high window determines the local factors
simultaneously throughout the indicated range. The two asymptotic
inputs are a uniform contour error o(W) and a summatory remainder o(1).
Only points of the half-open window enter the reconstruction. -/
theorem eventual_recovery (Z : ℝ → Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ)
    (width err : ℝ → ℝ) (start cap : ℝ → ℕ) (L : ℕ → ℝ) (b r : ℝ)
    (hr : 0 < r)
    (havg : Tendsto (remainder (corrected B D) L d b) atTop (𝓝 0))
    (hn : Tendsto start atTop atTop)
    (hw : ∀ᶠ t in atTop, 0 < width t ∧ 2*t ≤ width t * start t)
    (he : Tendsto (fun t => err t / width t) atTop (𝓝 0))
    (hest : ∀ᶠ t in atTop,
      Estimate (measured (Z t) height weight) B D S t (width t) (err t) (cap t)) :
    ∀ᶠ t in atTop, ∀ (p J : ℕ) (g : ℕ → ℕ),
      LocalData (corrected B D) p (L p) ((g 1 - d)*L p) g →
      r ≤ L p → (∀ n, 0 < n → L (p*n) = L n + L p) →
      6*p*start t ≤ cap t → p*(start t+1)+2*p^J ≤ cap t →
      ∀ f, 1 ≤ f → f ≤ J →
        recoverAll (measured ((Z t).filter fun i => t < height i ∧ height i ≤ t + width t)
          height weight) t (width t) (L p) (start t) p J f = g f := by
  filter_upwards [eventually_gt_atTop (0:ℝ), hw, hest,
    hn.eventually (eventually_gt_atTop 0), hn.eventually (eventual_mean_gap hr havg),
    (tendsto_order.mp he).2 _ (show 0 < r / 128 by positivity)]
    with t ht hwidth est hN hav hsmall
  intro a J g loc hl hlog hu hu'
  have hgap : 128 * err t < width t * L a := by
    have hh := (div_lt_iff₀ hwidth.1).mp hsmall
    linarith [mul_le_mul_of_nonneg_left hl hwidth.1.le]
  exact est.recover_all loc ht hwidth.1 hN hwidth.2 hu hu' hgap
    (restrict_window (Z t) height weight) (hav a loc.size hl hlog)

/-- A mismatch at any residue degree above one forces a nonzero
four-twist defect at some index no larger than that degree. -/
theorem defect_mismatch {g' : ℕ → ℕ} {f : ℕ} (hf : 2 ≤ f) (hne : g f ≠ g' f) :
    ∃ j, 2 ≤ j ∧ j ≤ f ∧ defect g j ≠ defect g' j := by
  by_contra hc
  apply hne
  have hs := solve_correct (observed := defect g) (g := g) f (fun _ _ _ => rfl) f hf le_rfl
  rw [← hs]
  apply solve_correct f _ f hf le_rfl
  intro j hj hj'
  by_contra h
  exact hc ⟨j, hj, hj', h⟩

/-- Equality outside the Riemann zeros forces equality of the entire
restricted data, regardless of multiplicities at Riemann zeros. -/
theorem same_window (Z : Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (zetaNonzero : ι → Prop) (w : ℕ → ι → ℝ)
    (hz : ∀ i ∈ Z, ¬ zetaNonzero i → ∀ a : ℕ, w a i = 0)
    (hn : ¬∃ i ∈ Z, T < height i ∧ height i ≤ T + W ∧ m i ≠ m' i ∧ zetaNonzero i) :
    measured (Z.filter fun i => T < height i ∧ height i ≤ T+W) height (weighted m w) =
    measured (Z.filter fun i => T < height i ∧ height i ≤ T+W) height (weighted m' w) := by
  funext a x
  unfold measured weighted
  apply Finset.sum_congr rfl
  intro i hi
  obtain ⟨hi, ht, hw⟩ := Finset.mem_filter.mp hi
  by_cases hm : m i = m' i
  · rw [hm]
  · have h : ¬ zetaNonzero i := fun hz' => hn ⟨i, hi, ht, hw, hm, hz'⟩
    rw [hz i hi h a, mul_zero, mul_zero]

/-- A difference at just one prime and one residue degree suffices,
even when that degree is one and even at ramified primes. Here the
summatory asymptotic is assumed for each field. The four-twist result
in LocalWindow.separation does not need those asymptotics. -/
theorem eventual_separation {B' D' : ℕ → ℝ} {S' : ℝ → ℝ} {d' : ℝ} {g' : ℕ → ℕ}
    (Z : ℝ → Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (zetaNonzero : ι → Prop) (w : ℕ → ι → ℝ)
    (hz : ∀ t, ∀ i ∈ Z t, ¬ zetaNonzero i → ∀ a : ℕ, w a i = 0)
    (width err err' : ℝ → ℝ) (start cap : ℝ → ℕ) (L : ℕ → ℝ) (b b' : ℝ)
    (havg : Tendsto (remainder (corrected B D) L d b) atTop (𝓝 0))
    (havg' : Tendsto (remainder (corrected B' D') L d' b') atTop (𝓝 0))
    (hn : Tendsto start atTop atTop)
    (hw : ∀ᶠ t in atTop, 0 < width t ∧ 2*t ≤ width t * start t)
    (he : Tendsto (fun t => err t / width t) atTop (𝓝 0))
    (he' : Tendsto (fun t => err' t / width t) atTop (𝓝 0))
    (hest : ∀ᶠ t in atTop, Estimate (measured (Z t) height (weighted m w))
      B D S t (width t) (err t) (cap t))
    (hest' : ∀ᶠ t in atTop, Estimate (measured (Z t) height (weighted m' w))
      B' D' S' t (width t) (err' t) (cap t))
    (hloc : LocalData (corrected B D) p (L p) ((g 1 - d)*L p) g)
    (hloc' : LocalData (corrected B' D') p (L p) ((g' 1 - d')*L p) g')
    (hl : ∀ n, 0 < n → L (p*n) = L n + L p)
    (hc : ∀ᶠ t in atTop, 6*p*start t ≤ cap t)
    {f : ℕ} (hf : 1 ≤ f) (hne : g f ≠ g' f) :
    ∀ᶠ t in atTop, ∃ i ∈ Z t,
      t < height i ∧ height i ≤ t + width t ∧ m i ≠ m' i ∧ zetaNonzero i := by
  have hr := eventual_recovery Z height (weighted m w) width err start cap L b (L p)
    hloc.positive havg hn hw he hest
  have hr' := eventual_recovery Z height (weighted m' w) width err' start cap L b' (L p)
    hloc.positive havg' hn hw he' hest'
  filter_upwards [hr, hr', hc, tendsto_atTop.mp hn (p^f)]
    with t ht ht' hu hpow
  have hcap : p*(start t+1)+2*p^f ≤ cap t := by
    have hp := hloc.size
    have h₁ : 0 < start t := lt_of_lt_of_le (by positivity) hpow
    nlinarith [Nat.mul_le_mul_left p h₁, Nat.mul_le_mul_right (start t) hp]
  by_contra hnone
  have x := ht p f g hloc le_rfl hl hu hcap f hf le_rfl
  have y := ht' p f g' hloc' le_rfl hl hu hcap f hf le_rfl
  rw [same_window (Z t) height m m' zetaNonzero w (hz t) hnone] at x
  exact hne (x.symm.trans y)

/-- The explicit scales of Theorem 1, including integer roundoff.
Time scaling cancels from T/W. -/
theorem scales {X : ℝ} {J : ℕ} (ht : 0 < T) (hw : 0 < W) (hwt : W ≤ T)
    (hp : (p : ℝ) ≤ X*W/T) (hj : (p : ℝ)^J ≤ X) :
    let n := ⌈4*T/W⌉₊
    let u := ⌊40*X⌋₊
    0 < n ∧ 2*T ≤ W*n ∧ 6*p*n ≤ u ∧ p*(n+1)+2*p^J ≤ u := by
  let n := ⌈4*T/W⌉₊
  have hn : 0 < n := Nat.ceil_pos.mpr (by positivity)
  have h₁ : 4*T ≤ (n:ℝ)*W := (div_le_iff₀ hw).mp (Nat.le_ceil _)
  have h₂ : ((n:ℝ)-1)*W < 4*T := (lt_div_iff₀ hw).mp (by
    linarith [show (n:ℝ) < 4*T/W + 1 from Nat.ceil_lt_add_one (by positivity)])
  have hp' := (le_div_iff₀ ht).mp hp
  have hxp : (p : ℝ) ≤ X :=
    le_of_mul_le_mul_right ((mul_le_mul_of_nonneg_left hwt (Nat.cast_nonneg p)).trans hp') hw
  have hx : 0 ≤ X := (Nat.cast_nonneg p).trans hxp
  have h₃ : (p : ℝ)*n ≤ 5*X := by
    apply le_of_mul_le_mul_right _ hw
    linarith [mul_le_mul_of_nonneg_left h₂.le (Nat.cast_nonneg (α := ℝ) p),
      mul_le_mul_of_nonneg_right hxp hw.le]
  refine ⟨hn, by linarith, Nat.le_floor ?_, Nat.le_floor ?_⟩
  · push_cast
    linarith
  · push_cast
    linarith

/-- The data may omit every common zero, including every copy at that
point. No equality of multiplicities there is required. -/
def surviving (Z : Finset ι) (height : ι → ℝ) (zetaNonzero : ι → Prop)
    [DecidablePred zetaNonzero] (T W : ℝ) :=
  Z.filter fun i => T < height i ∧ height i ≤ T+W ∧ zetaNonzero i

theorem surviving_eq (Z : Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ)
    (zetaNonzero : ι → Prop) [DecidablePred zetaNonzero]
    (hz : ∀ i ∈ Z, ¬ zetaNonzero i → ∀ a : ℕ, weight a i = 0) :
    measured (surviving Z height zetaNonzero T W) height weight =
      measured (Z.filter fun i => T < height i ∧ height i ≤ T+W) height weight := by
  funext a x
  unfold measured surviving
  rw [Finset.sum_filter, Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro i hi
  by_cases h : zetaNonzero i
  · simp [h]
  · simp [h, hz i hi h a]

/-- Direct specialization to the scales in the paper. The code for
recoverAll has no input for the field degree or its discriminant. -/
theorem window_recovery (Z : ℝ → Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ)
    (zetaNonzero : ι → Prop) [DecidablePred zetaNonzero]
    (hz : ∀ t, ∀ i ∈ Z t, ¬ zetaNonzero i → ∀ a : ℕ, weight a i = 0)
    (width err X : ℝ → ℝ) (L : ℕ → ℝ) (b r : ℝ)
    (hr : 0 < r)
    (havg : Tendsto (remainder (corrected B D) L d b) atTop (𝓝 0))
    (hn : Tendsto (fun t => t / width t) atTop atTop)
    (hw : ∀ᶠ t in atTop, 0 < width t ∧ width t ≤ t)
    (he : Tendsto (fun t => err t / width t) atTop (𝓝 0))
    (hest : ∀ᶠ t in atTop,
      Estimate (measured (Z t) height weight) B D S t (width t) (err t) ⌊40*X t⌋₊) :
    ∀ᶠ t in atTop, ∀ (p J : ℕ) (g : ℕ → ℕ),
      LocalData (corrected B D) p (L p) ((g 1 - d)*L p) g →
      r ≤ L p → (∀ n, 0 < n → L (p*n) = L n + L p) →
      (p : ℝ) ≤ X t * width t / t → (p : ℝ)^J ≤ X t →
      ∀ f, 1 ≤ f → f ≤ J →
        recoverAll (measured (surviving (Z t) height zetaNonzero t (width t)) height weight)
          t (width t) (L p) ⌈4*t/width t⌉₊ p J f = g f := by
  let start := fun t => ⌈4*t/width t⌉₊
  have hstart : Tendsto start atTop atTop := by
    apply tendsto_atTop.2
    intro n
    filter_upwards [tendsto_atTop.mp hn (n:ℝ)] with t h
    have hn' : (n:ℝ) ≤ start t := by
      have h₁ : 4*(t/width t) ≤ start t := by
        rw [← mul_div_assoc]
        exact Nat.le_ceil _
      linarith [Nat.cast_nonneg (α := ℝ) n]
    exact_mod_cast hn'
  have hwidth : ∀ᶠ t in atTop, 0 < width t ∧ 2*t ≤ width t * start t := by
    filter_upwards [hw] with t h
    have h₁ : 4*t ≤ (start t:ℝ) * width t := (div_le_iff₀ h.1).mp (Nat.le_ceil _)
    exact ⟨h.1, by linarith [h.1, h.2]⟩
  have h := eventual_recovery Z height weight width err start (fun t => ⌊40*X t⌋₊)
    L b r hr havg hstart hwidth he hest
  filter_upwards [hw, h] with t ht ht'
  intro a J g loc hlog hmul ha hj f hf hf'
  have sc := scales (ht.1.trans_le ht.2) ht.1 ht.2 ha hj
  rw [surviving_eq (Z t) height weight zetaNonzero (hz t)]
  exact ht' a J g loc hlog hmul sc.2.2.1 sc.2.2.2 f hf hf'

/-- Sum of the recovered degrees, truncated at Y. -/
def mass (g : ℕ → ℕ) (Y : ℕ) := ∑ i ∈ Finset.range Y, (i+1) * g (i+1)

def readDegree (primes : Finset ℕ) (Y : ℕ) (counts : ℕ → ℕ → ℕ) :=
  primes.sup (fun a => mass (counts a) Y)

/-- The arithmetic input is the fundamental identity with multiplicities.
Here ecount is the sum of ramification indices at each residue degree,
which need not be constant among prime ideals of that degree. Y must
already include all degrees. One unramified prime gives equality. -/
theorem degree_recovery (primes : Finset ℕ) (Y degree : ℕ)
    (counts actual ecount : ℕ → ℕ → ℕ)
    (hread : ∀ a ∈ primes, ∀ f, 1 ≤ f → f ≤ Y → counts a f = actual a f)
    (hindex : ∀ a ∈ primes, ∀ f, 1 ≤ f → f ≤ Y → actual a f ≤ ecount a f)
    (hid : ∀ a ∈ primes, mass (ecount a) Y = degree)
    (hun : ∃ a ∈ primes, ∀ f, 1 ≤ f → f ≤ Y → actual a f = ecount a f) :
    readDegree primes Y counts = degree := by
  apply le_antisymm
  · apply Finset.sup_le
    intro a ha
    rw [← hid a ha]
    apply Finset.sum_le_sum
    intro i hi
    have h := Finset.mem_range.mp hi
    rw [hread a ha _ (by omega) (by omega)]
    exact Nat.mul_le_mul_left _ (hindex a ha _ (by omega) (by omega))
  · obtain ⟨a, ha, hun'⟩ := hun
    rw [← hid a ha]
    refine le_trans ?_ (Finset.le_sup (f := fun a => mass (counts a) Y) ha)
    apply Finset.sum_le_sum
    intro i hi
    have h := Finset.mem_range.mp hi
    rw [hread a ha _ (by omega) (by omega), hun' _ (by omega) (by omega)]

end LocalWindow
