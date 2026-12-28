import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Algebra.Monoid

/-!
# A local inverse formula from nearby twists

Heights (including T and W) are measured in units of 2π.  The observable
M is the real part of a cumulative twisted moment.  No zeta-function
estimate is proved here.  The input is the pre-subtraction contour bound
in the proof of Proposition 4.1 of the arithmetic equivalence draft.
-/

noncomputable section
namespace LocalWindow

abbrev Moment := ℕ → ℝ → ℝ

/-- The left-edge sum is split into a function S of the common cutoff
and the term floor(x) D(k). Here D(k) is the degree times log(k).
Enlarge the uniform envelope E to include k |D(k)|. -/
structure Estimate (M : Moment) (B D : ℕ → ℝ) (S : ℝ → ℝ) (T W E : ℝ) (U : ℕ) : Prop where
  nonneg : 0 ≤ E
  degree : ∀ k : ℕ, 1 ≤ k → k ≤ U → k * |D k| ≤ E
  contour : ∀ k : ℕ, 1 ≤ k → k ≤ U → ∀ x : ℝ, T ≤ k * x → k * x ≤ T + W →
    |M k (k * x) - k * (S x + (⌊x⌋ : ℝ) * D k - x * B k)| ≤ E

/-- The two intervals may have different endpoints but both lie inside the
original window. These conditions do not involve either field. -/
structure Fits (T W : ℝ) (U k l : ℕ) : Prop where
  positive : 0 < T
  width : 0 < W
  one : 1 ≤ k
  order : k ≤ l
  twice : l ≤ 2 * k
  bound : l ≤ U
  gap : 2 * T * ((l : ℝ) - k) ≤ W * k

def left (T : ℝ) (k : ℕ) := T / k

def right (T W : ℝ) (l : ℕ) := (T + W) / l

def span (T W : ℝ) (k l : ℕ) := right T W l - left T k

variable {T W E : ℝ} {U k l : ℕ} {M : Moment} {B D : ℕ → ℝ} {S : ℝ → ℝ}

theorem Fits.kpos (f : Fits T W U k l) : (0 : ℝ) < k := by
  exact_mod_cast f.one

theorem Fits.lpos (f : Fits T W U k l) : (0 : ℝ) < l := by
  exact_mod_cast (f.one.trans f.order)

theorem Fits.length (f : Fits T W U k l) : W ≤ 4 * (k : ℝ) * span T W k l := by
  have hk := f.kpos
  have hl := f.lpos
  have h2 : (l : ℝ) ≤ 2 * k := by exact_mod_cast f.twice
  have h : (l : ℝ) * (k : ℝ) * span T W k l =
      W * k - T * ((l : ℝ) - k) := by
    unfold span right left
    field_simp
    ring
  apply le_of_mul_le_mul_left _ hl
  nlinarith [f.gap, mul_le_mul_of_nonneg_right h2 f.width.le]

theorem Fits.span_pos (f : Fits T W U k l) : 0 < span T W k l :=
  pos_of_mul_pos_right (f.width.trans_le f.length) (by have := f.kpos; positivity)

theorem Fits.inside (f : Fits T W U k l) {a : ℕ} (ha : k ≤ a) (hb : a ≤ l)
    {x : ℝ} (hx : left T k ≤ x) (hy : x ≤ right T W l) :
    T ≤ a * x ∧ a * x ≤ T + W := by
  have h0 := (div_pos f.positive f.kpos).le.trans hx
  constructor
  · exact (div_le_iff₀' f.kpos |>.mp hx).trans
      (mul_le_mul_of_nonneg_right (by exact_mod_cast ha) h0)
  · exact (mul_le_mul_of_nonneg_right (by exact_mod_cast hb) h0).trans
      (le_div_iff₀' f.lpos |>.mp hy)

theorem Estimate.scaled (est : Estimate M B D S T W E U)
    (hk : 1 ≤ k) (hu : k ≤ U) {x : ℝ} (hx : T ≤ k * x) (hy : k * x ≤ T + W) :
    |M k (k * x) / k - (S x - x * (B k - D k))| ≤ 2 * E / k := by
  have hp : (0 : ℝ) < k := by exact_mod_cast hk
  have hf : |(⌊x⌋ : ℝ) - x| ≤ 1 := by
    rw [abs_le]
    constructor <;> linarith [Int.floor_le x, Int.lt_floor_add_one x]
  have hcorr : |(k : ℝ) * (((⌊x⌋ : ℝ) - x) * D k)| ≤ E := by
    rw [abs_mul, abs_of_pos hp, abs_mul]
    exact (mul_le_mul_of_nonneg_left
      ((mul_le_mul_of_nonneg_right hf (abs_nonneg (D k))).trans_eq (one_mul _))
      hp.le).trans (est.degree k hk hu)
  rw [div_sub' hp.ne', abs_div, abs_of_pos hp]
  apply div_le_div_of_nonneg_right _ hp.le
  convert (abs_add_le _ _).trans (add_le_add (est.contour k hk hu x hx hy) hcorr) using 1
  · congr 1
    ring
  · ring

def change (M : Moment) (k : ℕ) (u v : ℝ) : ℝ :=
  (M k (k * u) - M k (k * v)) / k

def estimator (M : Moment) (T W : ℝ) (k l : ℕ) : ℝ :=
  (change M k (left T k) (right T W l) - change M l (left T k) (right T W l)) /
    span T W k l

theorem Estimate.change_bound (est : Estimate M B D S T W E U)
    (f : Fits T W U k l) {a : ℕ} (ha : k ≤ a) (hb : a ≤ l) :
    |change M a (left T k) (right T W l) -
      (S (left T k) - S (right T W l) + span T W k l * (B a - D a))| ≤ 4 * E / k := by
  have hw : left T k ≤ right T W l := (sub_pos.mp f.span_pos).le
  obtain ⟨hu₁, hu₂⟩ := f.inside ha hb le_rfl hw
  obtain ⟨hv₁, hv₂⟩ := f.inside ha hb hw le_rfl
  have hu := est.scaled (f.one.trans ha) (hb.trans f.bound) hu₁ hu₂
  have hv := est.scaled (f.one.trans ha) (hb.trans f.bound) hv₁ hv₂
  have hpair := (abs_sub _ _).trans (add_le_add hu hv)
  have hdiv : 4 * E / (a : ℝ) ≤ 4 * E / k :=
    div_le_div_of_nonneg_left (by have := est.nonneg; positivity)
      f.kpos (by exact_mod_cast ha)
  refine le_trans ?_ hdiv
  convert hpair using 1
  · congr 1
    unfold change span
    ring
  · ring

/-- A finite error bound usable even when the twist grows. No comparison
with a cumulative untwisted moment at a distant height is used. -/
theorem Estimate.error (est : Estimate M B D S T W E U) (f : Fits T W U k l) :
    |estimator M T W k l - ((B k - D k) - (B l - D l))| ≤ 32 * E / W := by
  have h := (abs_sub _ _).trans (add_le_add (est.change_bound f le_rfl f.order)
    (est.change_bound f f.order le_rfl))
  unfold estimator
  rw [div_sub' f.span_pos.ne', abs_div, abs_of_pos f.span_pos]
  apply (div_le_iff₀ f.span_pos).mpr
  have hh : 8 * E / (k : ℝ) ≤ 32 * E / W * span T W k l := by
    have hk := f.kpos
    have hw := f.width
    field_simp
    nlinarith [mul_le_mul_of_nonneg_left f.length est.nonneg]
  refine le_trans ?_ hh
  convert h using 1
  · congr 1
    ring
  · ring

theorem Fits.change_eq {N : Moment} (f : Fits T W U k l) {a : ℕ} (ha : k ≤ a)
    (hb : a ≤ l)
    (hs : ∀ j : ℕ, 1 ≤ j → j ≤ U → ∀ u v : ℝ, T ≤ u → u ≤ v → v ≤ T + W →
      M j v - M j u = N j v - N j u) :
    change M a (left T k) (right T W l) = change N a (left T k) (right T W l) := by
  have hw : left T k ≤ right T W l := (sub_pos.mp f.span_pos).le
  have h := hs a (f.one.trans ha) (hb.trans f.bound) _ _
    (f.inside ha hb le_rfl hw).1 (mul_le_mul_of_nonneg_left hw (Nat.cast_nonneg a))
    (f.inside ha hb hw le_rfl).2
  unfold change
  rw [← neg_sub (M a _), h, neg_sub]

/-- Knowing only increments on (T,T+W] suffices. -/
theorem Fits.locality {N : Moment} (f : Fits T W U k l)
    (hs : ∀ j : ℕ, 1 ≤ j → j ≤ U → ∀ u v : ℝ, T ≤ u → u ≤ v → v ≤ T + W →
      M j v - M j u = N j v - N j u) :
    estimator M T W k l = estimator N T W k l := by
  unfold estimator
  rw [f.change_eq le_rfl f.order hs, f.change_eq f.order le_rfl hs]

/-- Sum over residue degrees strictly greater than one. -/
def lowerSum (g : ℕ → ℕ) (j m : ℕ) : ℕ :=
  ∑ f ∈ Finset.Ico 2 m, if f ∣ j then f * g f else 0

def defect (g : ℕ → ℕ) (j : ℕ) : ℕ := lowerSum g j (j + 1)

theorem defect_one (g : ℕ → ℕ) : defect g 1 = 0 := by
  simp [defect, lowerSum]

theorem defect_step (g : ℕ → ℕ) (j : ℕ) (hj : 2 ≤ j) :
    defect g j = lowerSum g j j + j * g j := by
  unfold defect lowerSum
  rw [Finset.sum_Ico_succ_top hj, if_pos (dvd_refl j)]

/-- Triangular inversion uses exact division on integral observations. -/
def solve (observed : ℕ → ℕ) : ℕ → ℕ → ℕ
  | 0 => fun _ => 0
  | j + 1 => fun f =>
    if f = j + 1 then (observed f - lowerSum (solve observed j) f f) / f
    else solve observed j f

theorem solve_correct {g observed : ℕ → ℕ} (J : ℕ)
    (ho : ∀ j : ℕ, 2 ≤ j → j ≤ J → observed j = defect g j) :
    ∀ f : ℕ, 2 ≤ f → f ≤ J → solve observed J f = g f := by
  induction J with
  | zero => omega
  | succ j ih =>
    have ih' := ih (fun f hf hfj => ho f hf (Nat.le_succ_of_le hfj))
    intro f hf hfj
    simp only [solve]
    split
    · have hpart : lowerSum (solve observed j) f f = lowerSum g f f := by
        apply Finset.sum_congr rfl
        intro i hi
        obtain ⟨hi₂, hif⟩ := Finset.mem_Ico.mp hi
        rw [ih' i hi₂ (by omega)]
      rw [hpart, ho f hf hfj, defect_step g f hf, Nat.add_sub_cancel_left,
        Nat.mul_div_cancel_left _ (by omega)]
    · exact ih' _ hf (by omega)

variable {p j n N : ℕ}

theorem no_next (hp : 2 ≤ p) (h : p ∣ n) : ¬p ∣ n + 1 := by
  intro hv
  have h1 := (Nat.dvd_add_iff_right h).mpr hv
  have := Nat.dvd_one.mp h1
  omega

def cofactor (p N e : ℕ) : ℕ :=
  if p ∣ N / p^e + 1 then N / p^e + 1 + 1 else N / p^e + 1

/-- A witness with exact valuation j in a short interval of integers. -/
theorem choose_index (hp : 2 ≤ p) (N j : ℕ) :
    ¬p ∣ cofactor p N j ∧ N < p^j * cofactor p N j ∧
      p^j * cofactor p N j ≤ N + 2 * p^j := by
  have hpj : 0 < p^j := pow_pos (by omega) _
  have hlt := Nat.lt_mul_div_succ N hpj
  have hle := Nat.div_mul_le_self N (p^j)
  rw [Nat.mul_comm] at hle
  unfold cofactor
  split
  next h => exact ⟨no_next hp h, by rw [Nat.mul_add]; omega,
      by rw [Nat.mul_add, Nat.mul_add]; omega⟩
  next h => exact ⟨h, hlt, by rw [Nat.mul_add]; omega⟩

/-- Both nearby comparisons share the same outer window. -/
theorem fits_scaled (ht : 0 < T) (hw : 0 < W) (hn : 1 ≤ n)
    (hnw : 2 * T ≤ W * n) {a : ℕ} (ha : 1 ≤ a) (hu : a * (n+1) ≤ U) :
    Fits T W U (a*n) (a*(n+1)) := by
  refine ⟨ht, hw, Nat.mul_pos ha hn, Nat.mul_le_mul_left _ (by omega), ?_, hu, ?_⟩
  · rw [← Nat.mul_assoc, Nat.mul_comm 2 a, Nat.mul_assoc]
    exact Nat.mul_le_mul_left a (by omega)
  · push_cast
    nlinarith [mul_le_mul_of_nonneg_left hnw (Nat.cast_nonneg (α := ℝ) a)]

def corrected (B D : ℕ → ℝ) (k : ℕ) : ℝ := B k - D k

/-- Arithmetic inputs at a single prime p. The constants λ and c are
log p and (g₁(p)−degree) log p. Ramification is allowed. -/
structure LocalData (C : ℕ → ℝ) (p : ℕ) (logp c : ℝ) (g : ℕ → ℕ) : Prop where
  size : 2 ≤ p
  positive : 0 < logp
  additive : ∀ e m : ℕ, ¬ p ∣ m → C (p^e*m) = C (p^e) + C m
  power : ∀ e : ℕ, C (p^(e+1)) - C (p^e) = c + logp * defect g (e+1)

variable {C : ℕ → ℝ} {logp c : ℝ} {g : ℕ → ℕ}

theorem LocalData.increment (h : LocalData C p logp c g) (e m : ℕ) (hm : ¬ p ∣ m) :
    C (p*(p^e*m)) - C (p^e*m) = c + logp * defect g (e+1) := by
  rw [← Nat.mul_assoc, ← pow_succ', h.additive _ m hm, h.additive e m hm,
    add_sub_add_right_eq_sub, h.power]

theorem LocalData.contrast (h : LocalData C p logp c g) (e m : ℕ) (he : 1 ≤ e)
    (hm : ¬ p ∣ m) (hn : n = p^e*m) :
    (C (p*n) - C (p*(n+1))) - (C n - C (n+1)) = logp * defect g (e+1) := by
  have hdiv : p ∣ n := by
    rw [hn]
    have hpow : p ∣ p^e := by simpa using Nat.pow_dvd_pow p he
    exact dvd_mul_of_dvd_left hpow _
  have a := h.increment e m hm
  rw [← hn] at a
  have b := h.increment 0 (n+1) (no_next h.size hdiv)
  rw [defect_one] at b
  simp only [pow_zero, one_mul, Nat.cast_zero, mul_zero, add_zero] at b
  linarith

/-- Find a pair of integers with prescribed local valuation, keeping all
four indices in range. This also controls the common interval length. -/
theorem admissible (ht : 0 < T) (hw : 0 < W) (hp : 2 ≤ p) (hN : 2 * T ≤ W * N)
    (e : ℕ) (hu : p * (N + 1) + 2 * p^(e+1) ≤ U) :
    let m := cofactor p N e
    ¬ p ∣ m ∧ Fits T W U (p^e*m) (p^e*m+1) ∧ Fits T W U (p*(p^e*m)) (p*(p^e*m+1)) := by
  let m := cofactor p N e
  obtain ⟨hm, hmn, hmu⟩ := choose_index hp N e
  have hu' : p * (p^e*m+1) ≤ U := by
    refine le_trans (Nat.mul_le_mul_left p (Nat.add_le_add_right hmu 1)) ?_
    rw [show p * (N + 2 * p^e + 1) = p * (N + 1) + 2 * p^(e+1) by ring]
    exact hu
  have hn : 1 ≤ p^e*m := lt_of_le_of_lt (Nat.zero_le N) hmn
  have hnw : 2 * T ≤ W * (p^e*m : ℕ) :=
    hN.trans (mul_le_mul_of_nonneg_left (by exact_mod_cast hmn.le) hw.le)
  refine ⟨hm, ?_, fits_scaled ht hw hn hnw (by omega) hu'⟩
  have hb : 1 * (p^e*m+1) ≤ U :=
    (Nat.mul_le_mul_right _ (show 1 ≤ p by omega)).trans hu'
  simpa only [one_mul] using fits_scaled ht hw hn hnw (by omega) hb

def probe (M : Moment) (T W : ℝ) (p n : ℕ) : ℝ :=
  estimator M T W (p*n) (p*(n+1)) - estimator M T W n (n+1)

def rounded (M : Moment) (T W logp : ℝ) (p n : ℕ) : ℕ :=
  ⌊probe M T W p n / logp + 1/2⌋.toNat

theorem Estimate.probe_error (est : Estimate M B D S T W E U)
    (h : LocalData (corrected B D) p logp c g) {e m : ℕ} (he : 1 ≤ e)
    (hm : ¬ p ∣ m) (hn : n = p^e*m) (f : Fits T W U n (n+1))
    (fp : Fits T W U (p*n) (p*(n+1))) :
    |probe M T W p n - logp * defect g (e+1)| ≤ 64 * E / W := by
  have hpair := (abs_sub _ _).trans (add_le_add (est.error fp) (est.error f))
  rw [← h.contrast e m he hm hn]
  unfold probe corrected
  rw [sub_sub_sub_comm]
  exact hpair.trans_eq (by ring)

theorem Estimate.round (est : Estimate M B D S T W E U)
    (h : LocalData (corrected B D) p logp c g) {e m : ℕ} (he : 1 ≤ e)
    (hm : ¬ p ∣ m) (hn : n = p^e*m) (f : Fits T W U n (n+1))
    (fp : Fits T W U (p*n) (p*(n+1))) (hgap : 128 * E < W * logp) :
    rounded M T W logp p n = defect g (e+1) := by
  have hl := h.positive
  have hw := f.width
  have herr := est.probe_error h he hm hn f fp
  have herr' := abs_lt.mp (lt_of_le_of_lt herr
    (show 64 * E / W < logp / 2 from (div_lt_iff₀ hw).mpr (by linarith)))
  have hfloor : ⌊probe M T W p n / logp + 1/2⌋ = (defect g (e+1) : ℤ) := by
    rw [Int.floor_eq_iff]
    push_cast
    constructor <;> field_simp <;> linarith
  unfold rounded
  rw [hfloor, Int.toNat_natCast]

/-- The other input may be computed from the data in the window alone. -/
def Increments (M A : Moment) (T W : ℝ) (U : ℕ) : Prop :=
  ∀ j : ℕ, 1 ≤ j → j ≤ U → ∀ u v : ℝ, T ≤ u → u ≤ v → v ≤ T + W →
    M j v - M j u = A j v - A j u

/-- Only arithmetic parameters and observed moments enter this algorithm. -/
def observations (A : Moment) (T W logp : ℝ) (N p : ℕ) (j : ℕ) : ℕ :=
  rounded A T W logp p (p^(j-1) * cofactor p N (j-1))

variable {A : Moment}

theorem Estimate.read_defect (est : Estimate M B D S T W E U)
    (h : LocalData (corrected B D) p logp c g)
    (ht : 0 < T) (hw : 0 < W) (hN : 2 * T ≤ W * N)
    (hgap : 128 * E < W * logp) (data : Increments M A T W U)
    (hj : 2 ≤ j) (hu : p * (N + 1) + 2 * p^j ≤ U) :
    observations A T W logp N p j = defect g j := by
  obtain _ | e := j
  · omega
  obtain ⟨hm, f, fp⟩ := admissible ht hw h.size hN e hu
  have hp : probe M T W p (p^e * cofactor p N e) =
      probe A T W p (p^e * cofactor p N e) := by
    unfold probe
    rw [f.locality data, fp.locality data]
  change rounded A T W logp p (p^e * cofactor p N e) = defect g (e+1)
  unfold rounded
  rw [← hp]
  exact est.round h (by omega) hm rfl f fp hgap

/-- All residue degrees from 2 through J are obtained in the same window.
The range, the required precision and the input hypotheses are explicit. -/
theorem Estimate.recover (est : Estimate M B D S T W E U)
    (h : LocalData (corrected B D) p logp c g)
    (ht : 0 < T) (hw : 0 < W) (hN : 2 * T ≤ W * N)
    (hgap : 128 * E < W * logp) (data : Increments M A T W U)
    {J : ℕ} (hu : p * (N + 1) + 2 * p^J ≤ U) :
    ∀ f : ℕ, 2 ≤ f → f ≤ J → solve (observations A T W logp N p) J f = g f := by
  apply solve_correct
  intro j hj hjJ
  have hpow : p^j ≤ p^J := Nat.pow_le_pow_right (by have := h.size; omega) hjJ
  exact est.read_defect h ht hw hN hgap data hj (by omega)

/-- An abstract list of measured zeros. Give a zero the weight
m(ρ) Re(ζ(ρ) k^ρ); the list may omit every zero of ζ. -/
def measured {ι : Type*} (Z : Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ) :
    Moment := fun j t => ∑ i ∈ Z, if height i ≤ t then weight j i else 0

/-- Cutting the list to exactly the required half-open interval leaves
every measured increment unchanged. -/
theorem restrict_window {ι : Type*} (Z : Finset ι) (height : ι → ℝ)
    (weight : ℕ → ι → ℝ) :
    Increments (measured Z height weight)
      (measured (Z.filter fun i => T < height i ∧ height i ≤ T+W) height weight) T W U := by
  intro a _ _ u v hu huv hv
  unfold measured
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro i _
  by_cases hi : height i ≤ u
  · simp [hi, hi.trans huv]
  by_cases hj : height i ≤ v
  · simp [hi, hj, lt_of_le_of_lt hu (lt_of_not_ge hi), hj.trans hv]
  · simp [hi, hj]

variable {ι : Type*} {Z : Finset ι} {height : ι → ℝ} {weight : ℕ → ι → ℝ}
    {R : ℝ}

/-- The list may already be grouped by distinct height, with the weight
bound including all multiplicity. Only four values of a are needed. -/
theorem measured_change (Z : Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ)
    {a : ℕ} (ha : (0 : ℝ) < a) {u v : ℝ} (huv : u ≤ v)
    (hw : ∀ i ∈ Z, |weight a i| ≤ a * R) :
    |change (measured Z height weight) a u v| ≤ (Z.card : ℝ) * R := by
  rw [change, abs_div, abs_of_pos ha, div_le_iff₀ ha, measured, measured,
    ← Finset.sum_sub_distrib]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  rw [mul_assoc, mul_comm R, ← nsmul_eq_mul Z.card (a * R : ℝ), ← Finset.sum_const]
  apply Finset.sum_le_sum
  intro i hi
  have hh := hw i hi
  have h0 := (abs_nonneg _).trans hh
  by_cases h : height i ≤ a * u
  · simp only [if_pos h, if_pos (h.trans (mul_le_mul_of_nonneg_left huv ha.le)), sub_self,
      abs_zero]
    exact h0
  · rw [if_neg h, zero_sub, abs_neg]
    split
    · exact hh
    · rwa [abs_zero]

theorem Fits.measured_bound (f : Fits T W U k l)
    (hN : N < k) (hw : ∀ a : ℕ, N < a → a ≤ U → ∀ i ∈ Z, |weight a i| ≤ (a : ℝ) * R)
    (hr : 0 ≤ R) :
    |estimator (measured Z height weight) T W k l| ≤ 8 * U * Z.card * R / W := by
  have huv : left T k ≤ right T W l := (sub_pos.mp f.span_pos).le
  have ha := measured_change Z height weight f.kpos huv
    (hw _ hN (f.order.trans f.bound))
  have hb := measured_change Z height weight f.lpos huv
    (hw _ (hN.trans_le f.order) f.bound)
  rw [estimator, abs_div, abs_of_pos f.span_pos]
  refine le_trans (div_le_div_of_nonneg_right ((abs_sub _ _).trans
    (add_le_add ha hb)) f.span_pos.le) ?_
  apply (div_le_div_iff₀ f.span_pos f.width).mpr
  have hu : (k : ℝ) ≤ U := by exact_mod_cast f.order.trans f.bound
  have hlen := f.length.trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left hu (by norm_num : (0:ℝ) ≤ 4)) f.span_pos.le)
  convert mul_le_mul_of_nonneg_left hlen
    (show 0 ≤ 2 * (Z.card : ℝ) * R by positivity) using 1 <;> ring

def diff (M A : Moment) : Moment := fun a t => M a t - A a t

theorem estimator_sub (M A : Moment) (T W : ℝ) (k l : ℕ) :
    estimator (diff M A) T W k l = estimator M T W k l - estimator A T W k l := by
  unfold estimator change diff
  ring

theorem probe_difference_bound (f : Fits T W U n (n+1))
    (fp : Fits T W U (p*n) (p*(n+1)))
    (data : Increments (diff M A) (measured Z height weight) T W U)
    (hn : N < n) (hnp : N < p*n)
    (hw : ∀ a : ℕ, N < a → a ≤ U → ∀ i ∈ Z, |weight a i| ≤ (a : ℝ) * R)
    (hr : 0 ≤ R) :
    |probe M T W p n - probe A T W p n| ≤ 16 * U * Z.card * R / W := by
  unfold probe
  rw [sub_sub_sub_comm, ← estimator_sub, ← estimator_sub, fp.locality data, f.locality data]
  exact ((abs_sub _ _).trans (add_le_add (fp.measured_bound hnp hw hr)
    (f.measured_bound hn hw hr))).trans_eq (by ring)

variable {B' D' : ℕ → ℝ} {S' : ℝ → ℝ} {E' c' : ℝ} {g' : ℕ → ℕ}

/-- If a single defect differs, a list supporting the difference of the
two fields' zero sums must have substantial size. The bound R is an input,
for instance from convexity and the number of zeros per ordinate. -/
theorem card_bound (est : Estimate M B D S T W E U)
    (est' : Estimate A B' D' S' T W E' U)
    (h : LocalData (corrected B D) p logp c g)
    (h' : LocalData (corrected B' D') p logp c' g')
    (ht : 0 < T) (hw : 0 < W) (hN : 2 * T ≤ W * N)
    (hj : 2 ≤ j) (hu : p * (N + 1) + 2 * p^j ≤ U) (hne : defect g j ≠ defect g' j)
    (data : Increments (diff M A) (measured Z height weight) T W U)
    (hwgt : ∀ a : ℕ, N < a → a ≤ U → ∀ i ∈ Z, |weight a i| ≤ (a : ℝ) * R)
    (hr : 0 ≤ R) :
    W * logp ≤ 64 * (E + E') + 16 * U * Z.card * R := by
  obtain _ | e := j
  · omega
  obtain ⟨hm, f, fp⟩ := admissible ht hw h.size hN e hu
  have h₁ := abs_le.mp (est.probe_error h (by omega) hm rfl f fp)
  have h₂ := abs_le.mp (est'.probe_error h' (by omega) hm rfl f fp)
  have hn := (choose_index h.size N e).2.1
  have hp := h.size
  have hnp := hn.trans_le (Nat.le_mul_of_pos_left _ (show 0 < p by omega))
  have h₃ := abs_le.mp (probe_difference_bound f fp data hn hnp hwgt hr)
  have key : logp ≤ 64 * E / W + 64 * E' / W + 16 * U * Z.card * R / W := by
    rcases lt_or_gt_of_ne hne with hlt|hgt
    · have hi : (defect g (e+1) : ℝ) + 1 ≤ defect g' (e+1) := by exact_mod_cast hlt
      linarith [mul_le_mul_of_nonneg_left hi h.positive.le]
    · have hi : (defect g' (e+1) : ℝ) + 1 ≤ defect g (e+1) := by exact_mod_cast hgt
      linarith [mul_le_mul_of_nonneg_left hi h.positive.le]
  rw [← add_div, ← add_div] at key
  linarith [(le_div_iff₀ hw).mp key]

/-- A difference of multiplicities at a common Riemann zero never counts. -/
def relevant (Z : Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (zetaNonzero : ι → Prop) [DecidablePred zetaNonzero] (T W : ℝ) : Finset ι :=
  Z.filter fun i => T < height i ∧ height i ≤ T + W ∧ m i ≠ m' i ∧ zetaNonzero i

def weighted (m : ι → ℕ) (w : ℕ → ι → ℝ) : ℕ → ι → ℝ :=
  fun a i => (m i : ℝ) * w a i

def signed (m m' : ι → ℕ) (w : ℕ → ι → ℝ) : ℕ → ι → ℝ :=
  fun a i => ((m i : ℝ) - m' i) * w a i

theorem relevant_data (Z : Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (zetaNonzero : ι → Prop) [DecidablePred zetaNonzero] (w : ℕ → ι → ℝ)
    (hz : ∀ i ∈ Z, ¬ zetaNonzero i → ∀ a : ℕ, w a i = 0) :
    Increments (diff (measured Z height (weighted m w)) (measured Z height (weighted m' w)))
      (measured (relevant Z height m m' zetaNonzero T W) height (signed m m' w)) T W U := by
  intro a ha hb u v hu huv hv
  have hsum (x : ℝ) :
      diff (measured Z height (weighted m w)) (measured Z height (weighted m' w)) a x =
        measured Z height (signed m m' w) a x := by
    unfold diff measured weighted signed
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    split <;> ring
  rw [hsum, hsum, restrict_window Z height (signed m m' w) a ha hb u v hu huv hv]
  have hcut (x : ℝ) :
      measured (Z.filter fun i => T < height i ∧ height i ≤ T+W) height (signed m m' w) a x =
        measured (relevant Z height m m' zetaNonzero T W) height (signed m m' w) a x := by
    unfold measured signed relevant
    rw [Finset.sum_filter, Finset.sum_filter]
    apply Finset.sum_congr rfl
    intro i hi
    by_cases he : m i = m' i
    · simp [he]
    by_cases hn : zetaNonzero i
    · simp [he, hn]
    · simp [hn, hz i hi hn]
  rw [hcut, hcut]

/-- A direct separation theorem from two finite lists. Here Z is a common
index set for the two zero lists, recording multiplicity zero when a point
is absent. A Riemann zero is never a witness, even if multiplicities differ. -/
theorem separation (Z : Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (zetaNonzero : ι → Prop) [DecidablePred zetaNonzero] (w : ℕ → ι → ℝ)
    (hz : ∀ i ∈ Z, ¬ zetaNonzero i → ∀ a : ℕ, w a i = 0)
    (est : Estimate (measured Z height (weighted m w)) B D S T W E U)
    (est' : Estimate (measured Z height (weighted m' w)) B' D' S' T W E' U)
    (h : LocalData (corrected B D) p logp c g)
    (h' : LocalData (corrected B' D') p logp c' g')
    (ht : 0 < T) (hw : 0 < W) (hN : 2 * T ≤ W * N)
    (hj : 2 ≤ j) (hu : p * (N + 1) + 2 * p^j ≤ U) (hne : defect g j ≠ defect g' j)
    (hgap : 64 * (E + E') < W * logp) :
    ∃ i ∈ Z, T < height i ∧ height i ≤ T + W ∧ m i ≠ m' i ∧ zetaNonzero i := by
  by_contra hnone
  have hempty : relevant Z height m m' zetaNonzero T W = ∅ := by
    apply Finset.eq_empty_of_forall_notMem
    intro i hi
    obtain ⟨hi, hs⟩ := Finset.mem_filter.mp hi
    exact hnone ⟨i, hi, hs⟩
  have hd := relevant_data (U := U) (T := T) (W := W) Z height m m' zetaNonzero w hz
  rw [hempty] at hd
  have hc := card_bound est est' h h' ht hw hN hj hu hne hd
    (R := 0) (by simp) le_rfl
  exact hgap.not_ge (by simpa using hc)

/-- Collapse every fiber to a single ordinate, summing the *signed*
weights before taking absolute values. -/
def atHeight (Z : Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ) (a : ℕ) (y : ℝ) :=
  ∑ i ∈ Z with height i = y, weight a i

theorem grouped (Z : Finset ι) (height : ι → ℝ) (weight : ℕ → ι → ℝ) :
    measured Z height weight = measured (Z.image height) id (atHeight Z height weight) := by
  funext a x
  unfold measured atHeight
  symm
  apply Finset.sum_image' (fun i => if height i ≤ x then weight a i else 0)
  intro i _
  simp only [id_eq]
  by_cases h : height i ≤ x
  · rw [if_pos h]
    apply Finset.sum_congr rfl
    intro j hj
    rw [if_pos ((Finset.mem_filter.mp hj).2.trans_le h)]
  · rw [if_neg h]
    symm
    apply Finset.sum_eq_zero
    intro j hj
    exact if_neg (fun hy => h ((Finset.mem_filter.mp hj).2.ge.trans hy))

theorem atHeight_bound (Z : Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (w : ℕ → ι → ℝ) (a : ℕ) (y : ℝ) {H : ℝ} (hr : 0 ≤ R)
    (hw : ∀ i ∈ Z, |w a i| ≤ a * R)
    (hm : (∑ i ∈ Z with height i = y, |(m i:ℝ) - m' i|) ≤ H) :
    |atHeight Z height (signed m m' w) a y| ≤ a * (R*H) := by
  unfold atHeight signed
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  rw [← mul_assoc, mul_comm]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right hm (by positivity))
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (hw i (Finset.mem_filter.mp hi).1) (abs_nonneg _)

/-- Count distinct ordinates, with no assumption of simple zeros or
separation of their imaginary parts. H bounds the total absolute
multiplicity difference at one ordinate. -/
theorem ordinate_bound (Z : Finset ι) (height : ι → ℝ) (m m' : ι → ℕ)
    (zetaNonzero : ι → Prop) [DecidablePred zetaNonzero] (w : ℕ → ι → ℝ)
    (hz : ∀ i ∈ Z, ¬ zetaNonzero i → ∀ a : ℕ, w a i = 0)
    (est : Estimate (measured Z height (weighted m w)) B D S T W E U)
    (est' : Estimate (measured Z height (weighted m' w)) B' D' S' T W E' U)
    (h : LocalData (corrected B D) p logp c g)
    (h' : LocalData (corrected B' D') p logp c' g')
    (ht : 0 < T) (hw : 0 < W) (hN : 2 * T ≤ W * N)
    (hj : 2 ≤ j) (hu : p * (N + 1) + 2 * p^j ≤ U) (hne : defect g j ≠ defect g' j)
    (hgap : 128 * (E + E') ≤ W * logp)
    {H : ℝ} (hr : 0 ≤ R) (hh : 0 ≤ H)
    (hwgt : ∀ a : ℕ, N < a → a ≤ U →
      ∀ i ∈ relevant Z height m m' zetaNonzero T W, |w a i| ≤ a * R)
    (hm : ∀ y ∈ (relevant Z height m m' zetaNonzero T W).image height,
      (∑ i ∈ relevant Z height m m' zetaNonzero T W with height i = y,
        |(m i:ℝ) - m' i|) ≤ H) :
    W * logp ≤ 32 * U *
      ((relevant Z height m m' zetaNonzero T W).image height).card * (R*H) := by
  have hd := relevant_data (U := U) (T := T) (W := W) Z height m m' zetaNonzero w hz
  rw [grouped (relevant Z height m m' zetaNonzero T W) height (signed m m' w)] at hd
  have hc := card_bound est est' h h' ht hw hN hj hu hne hd (R := R*H)
    (fun a hna hau y hy => atHeight_bound _ height m m' w a y hr (hwgt a hna hau) (hm y hy))
    (mul_nonneg hr hh)
  linarith

end LocalWindow
