import Mathlib

/-!
The time step of boltzmannFoam (`sweepBin`, `conserveTimeStep`, `positiveTimeStep`), implicit Euler,
first-order upwind fluxes, exact real arithmetic, finite sets of nodes `K` and cells `C`.

* `f0 fs`  : distribution at the start of the step and after the implicit sweep
* `G ν M`  : gain, loss frequency, Maxwellian;  `dt` : time step
* `β = dt ν`, `lam = dt/V * (volume that leaves the cell per time)` : the two numbers of a node
* `ψ j k`  : the invariants

Part 1: when the restoring step makes `f` negative (`addConserved`).
Part 2: when nothing done at the end of the step can avoid it, and when the step amplifies a ripple.
Part 3: `g exp(L.ψ)`, the form of gain and `f` that `positiveTimeStep` uses (`rescale`).
Part 4: the repeated step: nonnegative for every mesh and step, and conservative.
Not covered: rounding, the fluxes of the jumps at walls, that `L` exists and Newton finds it, and that the
passes end; `passes_contract` is about one node and passes without the extra change of the gain.

Checked with Lean 4.37.1 and Mathlib v4.37.1: `lake env lean TimeStep.lean`. No `sorry`.
-/

open Finset

namespace TimeStep

variable {K J C : Type*} [Fintype K] [Fintype J] [Fintype C]

/-- `g = f > 0 ? f : 0` -/
noncomputable def pos (f : ℝ) : ℝ := if 0 < f then f else 0
/-- `W = M g/(g + M)` (the 1e-36 of the code is left out) -/
noncomputable def wt (f M : ℝ) : ℝ := M * (pos f / (pos f + M))
/-- `addConserved`: `f += W p` -/
noncomputable def restore (f M p : ℝ) : ℝ := f + wt f M * p

/-! ### Part 1: the sign after the restoring step -/

theorem restore_neg_iff {f M p : ℝ} (hf : 0 < f) (hM : 0 < M) :
    restore f M p < 0 ↔ p < -(1 + f / M) := by
  have hs : 0 < f + M := by linarith
  have e : restore f M p = f / (f + M) * (f + M + M * p) := by
    unfold restore wt pos; rw [ite_eq_left hf]; field_simp
  have e2 : -(1 + f / M) = -(f + M) / M := by field_simp; ring
  rw [e, e2, lt_div_iff₀ hM]
  constructor
  · intro h
    by_contra hc
    have : 0 ≤ f / (f + M) * (f + M + M * p) :=
      mul_nonneg (by positivity) (by nlinarith)
    linarith
  · intro h
    exact mul_neg_of_pos_of_neg (by positivity) (by nlinarith)

theorem restore_empty {f M p : ℝ} (hf : f ≤ 0) : restore f M p = f := by
  simp [restore, wt, pos, not_lt.2 hf]

omit [Fintype K] in
/-- The exact condition for a cell: every node that holds molecules has `p ≥ -(1 + f/M)`. -/
theorem restore_nonneg_iff {f M p : K → ℝ} (hf : ∀ k, 0 ≤ f k) (hM : ∀ k, 0 < M k) :
    (∀ k, 0 ≤ restore (f k) (M k) (p k)) ↔ ∀ k, 0 < f k → -(1 + f k / M k) ≤ p k := by
  constructor
  · intro h k hk
    by_contra hc
    exact absurd (h k) (not_le.2 ((restore_neg_iff hk (hM k)).2 (not_le.1 hc)))
  · intro h k
    rcases (hf k).eq_or_lt with h0 | h0
    · rw [restore_empty h0.symm.le]; exact hf k
    · by_contra hc
      exact absurd (h k h0) (not_le.2 ((restore_neg_iff h0 (hM k)).1 (not_le.1 hc)))

/-- Where energy is taken out (`L4 < 0`) the correction falls below every bound in the tail. -/
theorem tail_below (L0 L1 L2 L3 L4 B : ℝ) (h4 : L4 < 0) :
    ∃ R : ℝ, ∀ a b c : ℝ, R ≤ a ^ 2 + b ^ 2 + c ^ 2 →
      L0 + L1 * a + L2 * b + L3 * c + L4 * (0.5 * (a * a + b * b + c * c) - 1.5) < -B := by
  set q := -L4 with hq
  have hq0 : 0 < q := by linarith
  refine ⟨4 / q * (B + L0 + 1.5 * q + (L1 ^ 2 + L2 ^ 2 + L3 ^ 2) / q + 1), fun a b c h => ?_⟩
  have h' : B + L0 + 1.5 * q + (L1 ^ 2 + L2 ^ 2 + L3 ^ 2) / q + 1
      ≤ q / 4 * (a ^ 2 + b ^ 2 + c ^ 2) := by
    have := mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ q / 4)
    calc _ = q / 4 * (4 / q * (B + L0 + 1.5 * q + (L1 ^ 2 + L2 ^ 2 + L3 ^ 2) / q + 1)) := by
          field_simp
      _ ≤ _ := this
  have young : ∀ l x : ℝ, l * x ≤ l ^ 2 / q + q / 4 * x ^ 2 := fun l x => by
    have : l ^ 2 / q + q / 4 * x ^ 2 - l * x = (l - q / 2 * x) ^ 2 / q := by field_simp; ring
    have h2 : 0 ≤ (l - q / 2 * x) ^ 2 / q := by positivity
    linarith
  have e : (L1 ^ 2 + L2 ^ 2 + L3 ^ 2) / q = L1 ^ 2 / q + L2 ^ 2 / q + L3 ^ 2 / q := by ring
  rw [e] at h'
  have hL : L4 = -q := by rw [hq]; ring
  rw [hL]
  nlinarith [young L1 a, young L2 b, young L3 c]

/-- So on a ball of velocities that is large enough some node becomes negative, if `f/M` stays bounded there. -/
theorem tail_negative (L0 L1 L2 L3 L4 κ : ℝ) (h4 : L4 < 0) :
    ∃ R : ℝ, ∀ a b c f M : ℝ, R ≤ a ^ 2 + b ^ 2 + c ^ 2 → 0 < f → 0 < M → f / M ≤ κ →
      restore f M (L0 + L1 * a + L2 * b + L3 * c + L4 * (0.5 * (a * a + b * b + c * c) - 1.5)) < 0 := by
  obtain ⟨R, hR⟩ := tail_below L0 L1 L2 L3 L4 (1 + κ) h4
  refine ⟨R, fun a b c f M h hf hM hκ => (restore_neg_iff hf hM).2 ?_⟩
  have := hR a b c h
  linarith

/-! ### Part 2: the moments that are asked for -/

/-- `f̃`: the state that the fluxes of the sweep leave, without collisions. -/
def target (dt : ℝ) (fs ν G : K → ℝ) (k : K) : ℝ := (1 + dt * ν k) * fs k - dt * G k

/-- The restored `f` has the five moments of `target`, if the collisions balance for `f0`. -/
theorem restored_moments {dt : ℝ} {f0 fs ν G W p : K → ℝ} {φ : K → ℝ}
    (bal : ∑ k, (G k - ν k * f0 k) * φ k = 0)
    (sys : ∑ k, W k * p k * φ k = dt * ∑ k, ν k * (fs k - f0 k) * φ k) :
    ∑ k, (fs k + W k * p k) * φ k = ∑ k, target dt fs ν G k * φ k := by
  have h1 : ∑ k, (fs k + W k * p k) * φ k = ∑ k, fs k * φ k + ∑ k, W k * p k * φ k := by
    rw [← sum_add_distrib]; exact sum_congr rfl fun k _ => by ring
  have h2 : ∑ k, target dt fs ν G k * φ k
      = ∑ k, fs k * φ k + dt * ∑ k, ν k * (fs k - f0 k) * φ k
        - dt * ∑ k, (G k - ν k * f0 k) * φ k := by
    rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun k _ => by unfold target; ring
  rw [h1, h2, sys, bal]; ring

/-- Enough for a nonnegative `f` with these moments to exist. -/
theorem realizable {dt : ℝ} {fs ν G : K → ℝ} (h : ∀ k, dt * G k ≤ (1 + dt * ν k) * fs k) :
    ∃ g : K → ℝ, (∀ k, 0 ≤ g k) ∧
      ∀ φ : K → ℝ, ∑ k, g k * φ k = ∑ k, target dt fs ν G k * φ k :=
  ⟨target dt fs ν G, fun k => sub_nonneg.2 (h k), fun _ => rfl⟩

/-- A cell in one step: `i` arrives, `lam` is the Courant number of what leaves. -/
noncomputable def sweep (β lam f0 g i : ℝ) : ℝ := (f0 + g + i) / (1 + β + lam)

theorem target_cell {β lam f0 g i : ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam) :
    (1 + β) * sweep β lam f0 g i - g
      = ((1 + β) * (f0 + i) - lam * g) / (1 + β + lam) := by
  have : 1 + β + lam ≠ 0 := by positivity
  unfold sweep; field_simp; ring

/-- Node by node: `f̃ ≥ 0` if and only if `lam * dt G ≤ (1 + β) (f0 + i)`. -/
theorem target_nonneg_iff {β lam f0 g i : ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam) :
    0 ≤ (1 + β) * sweep β lam f0 g i - g ↔ lam * g ≤ (1 + β) * (f0 + i) := by
  have h : 0 < 1 + β + lam := by positivity
  rw [target_cell hβ hl, le_div_iff₀ h, zero_mul, sub_nonneg]

/-- An emptying cell: nothing arrives, the gas starts with gain = loss. The density that the fluxes
leave is `(1 + β - lam β)/(1 + β + lam)` of the old one. -/
theorem emptying_density {β lam : ℝ} {f0 : K → ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam) :
    ∑ k, ((1 + β) * sweep β lam (f0 k) (β * f0 k) 0 - β * f0 k)
      = (1 + β - lam * β) / (1 + β + lam) * ∑ k, f0 k := by
  rw [mul_sum]
  refine sum_congr rfl fun k _ => ?_
  rw [target_cell hβ hl]; ring

/-- The threshold. Beyond `lam β = 1 + β` no nonnegative `f` has the density that is asked for:
no correction of the restoring step can keep both the mass and the sign. -/
theorem emptying_iff {β lam : ℝ} {f0 : K → ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam)
    (hf : ∀ k, 0 ≤ f0 k) (hρ : 0 < ∑ k, f0 k) :
    (∃ g : K → ℝ, (∀ k, 0 ≤ g k) ∧
        ∑ k, g k = ∑ k, ((1 + β) * sweep β lam (f0 k) (β * f0 k) 0 - β * f0 k))
      ↔ lam * β ≤ 1 + β := by
  have h : 0 < 1 + β + lam := by positivity
  constructor
  · rintro ⟨g, hg, hs⟩
    rw [emptying_density hβ hl] at hs
    have h0 : 0 ≤ (1 + β - lam * β) / (1 + β + lam) * ∑ k, f0 k := hs ▸ sum_nonneg fun k _ => hg k
    have h1 := nonneg_of_mul_nonneg_left h0 hρ
    rw [le_div_iff₀ h, zero_mul] at h1
    linarith
  · intro hle
    refine ⟨_, fun k => ?_, rfl⟩
    rw [target_nonneg_iff hβ hl]
    nlinarith [hf k]

/-- With Courant number at most one the threshold is never reached. -/
theorem courant_one {β lam : ℝ} (hβ : 0 ≤ β) (hl : lam ≤ 1) : lam * β ≤ 1 + β := by nlinarith

/-- A centred step has no such guarantee even for one decaying number: negative beyond `z = 2`. -/
theorem centred_neg_iff {z f : ℝ} (hz : 0 ≤ z) (hf : 0 < f) :
    (1 - z / 2) / (1 + z / 2) * f < 0 ↔ 2 < z := by
  have h : 0 < 1 + z / 2 := by positivity
  constructor
  · intro hn
    by_contra hc
    have : 0 ≤ (1 - z / 2) / (1 + z / 2) * f :=
      mul_nonneg (div_nonneg (by linarith) h.le) hf.le
    linarith
  · intro hn
    exact mul_neg_of_neg_of_pos (div_neg_of_neg_of_pos (by linarith) h) hf

/-- In a dense gas the threshold is the bound of an explicit scheme, `lam ≤ 1 + 1/β`. -/
theorem dense_iff {β lam : ℝ} (hβ : 0 < β) : lam * β ≤ 1 + β ↔ lam ≤ 1 + 1 / β := by
  rw [← mul_le_mul_iff_left₀ hβ]
  constructor <;> intro h <;> [skip; skip] <;> field_simp at * <;> linarith

/-- A disturbance `e` that changes its sign from cell to cell: the upwind neighbour has `-fs`. -/
theorem alternating_sweep {β lam e fs : ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam)
    (eq : (1 + β + lam) * fs = e + β * e + lam * -fs) :
    (1 + β) * fs - β * e = ((1 + β) ^ 2 / (1 + β + 2 * lam) - β) * e := by
  have h : 0 < 1 + β + 2 * lam := by positivity
  have h1 : fs = (1 + β) * e / (1 + β + 2 * lam) := by rw [eq_div_iff h.ne']; linarith
  rw [h1]; field_simp

/-- The step with one restoration damps it if and only if `lam (β - 1) ≤ 1 + β`. -/
theorem alternating_iff {β lam : ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam) :
    |(1 + β) ^ 2 / (1 + β + 2 * lam) - β| ≤ 1 ↔ lam * (β - 1) ≤ 1 + β := by
  have h : 0 < 1 + β + 2 * lam := by positivity
  rw [abs_le]
  constructor
  · rintro ⟨h1, -⟩
    have h2 : β - 1 ≤ (1 + β) ^ 2 / (1 + β + 2 * lam) := by linarith
    rw [le_div_iff₀ h] at h2
    nlinarith
  · intro h1
    constructor
    · have h2 : β - 1 ≤ (1 + β) ^ 2 / (1 + β + 2 * lam) := by rw [le_div_iff₀ h]; nlinarith
      linarith
    · have h2 : (1 + β) ^ 2 / (1 + β + 2 * lam) ≤ 1 + β := by rw [div_le_iff₀ h]; nlinarith
      linarith

/-- Below the threshold of `emptying_iff` the step is also stable in this sense. -/
theorem stable_of_threshold {β lam : ℝ} (hβ : 0 ≤ β) (hl : 0 ≤ lam) (h : lam * β ≤ 1 + β) :
    |(1 + β) ^ 2 / (1 + β + 2 * lam) - β| ≤ 1 :=
  (alternating_iff hβ hl).2 (by nlinarith)

/-! ### Part 3: `rescale`, `g exp(L.ψ)` with given moments -/

/-- `g exp(L.ψ)` with the invariants `ψ j`. -/
noncomputable def rescale (ψ : J → K → ℝ) (g : K → ℝ) (L : J → ℝ) (k : K) : ℝ :=
  g k * Real.exp (∑ j, L j * ψ j k)

omit [Fintype K] in
theorem rescale_nonneg {ψ : J → K → ℝ} {g : K → ℝ} (hg : ∀ k, 0 ≤ g k) (L : J → ℝ) (k : K) :
    0 ≤ rescale ψ g L k := mul_nonneg (hg k) (Real.exp_pos _).le

omit [Fintype K] in
/-- The way there does not matter: the passes may change the gain in place. -/
theorem rescale_rescale (ψ : J → K → ℝ) (g : K → ℝ) (L L' : J → ℝ) :
    rescale ψ (rescale ψ g L) L' = rescale ψ g (fun j => L j + L' j) := by
  funext k
  unfold rescale
  rw [mul_assoc, ← Real.exp_add, ← sum_add_distrib]
  congr 2
  exact sum_congr rfl fun j _ => by ring

/-- There is at most one such function with the given moments. -/
theorem rescale_unique {ψ : J → K → ℝ} {g : K → ℝ} (hg : ∀ k, 0 ≤ g k) {L L' : J → ℝ}
    (h : ∀ j, ∑ k, rescale ψ g L k * ψ j k = ∑ k, rescale ψ g L' k * ψ j k) :
    rescale ψ g L = rescale ψ g L' := by
  set a : K → ℝ := fun k => ∑ j, L j * ψ j k with ha
  set b : K → ℝ := fun k => ∑ j, L' j * ψ j k with hb
  have lin : ∀ (M : J → ℝ) (u : K → ℝ),
      ∑ k, u k * ∑ j, M j * ψ j k = ∑ j, M j * ∑ k, u k * ψ j k := by
    intro M u
    simp_rw [mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun j _ => sum_congr rfl fun k _ => by ring
  have zero : ∑ k, g k * ((Real.exp (a k) - Real.exp (b k)) * (a k - b k)) = 0 := by
    have e : ∀ k, g k * ((Real.exp (a k) - Real.exp (b k)) * (a k - b k))
        = (rescale ψ g L k * a k - rescale ψ g L' k * a k)
          - (rescale ψ g L k * b k - rescale ψ g L' k * b k) := by
      intro k; simp only [rescale, ha, hb]; ring
    rw [sum_congr rfl fun k _ => e k, sum_sub_distrib, sum_sub_distrib, sum_sub_distrib]
    simp only [ha, hb]
    rw [lin, lin, lin, lin]
    simp only [h, sub_self]
  have mono : ∀ x y : ℝ, 0 ≤ (Real.exp x - Real.exp y) * (x - y) := by
    intro x y
    rcases le_total x y with hxy | hxy
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.2 (Real.exp_le_exp.2 hxy)) (sub_nonpos.2 hxy)
    · exact mul_nonneg (sub_nonneg.2 (Real.exp_le_exp.2 hxy)) (sub_nonneg.2 hxy)
  have each := (sum_eq_zero_iff_of_nonneg fun k _ => mul_nonneg (hg k) (mono _ _)).1 zero
  funext k
  have hk := each k (mem_univ k)
  unfold rescale
  rcases mul_eq_zero.1 hk with h0 | h0
  · simp [h0]
  · rcases mul_eq_zero.1 h0 with h1 | h1
    · change g k * Real.exp (a k) = g k * Real.exp (b k)
      rw [sub_eq_zero.1 h1]
    · change g k * Real.exp (a k) = g k * Real.exp (b k)
      rw [sub_eq_zero.1 h1]

/-- Of all `f ≥ 0` with these moments it is the closest to `g > 0` in relative entropy. -/
theorem rescale_entropy {ψ : J → K → ℝ} {g f : K → ℝ} (hg : ∀ k, 0 < g k) (hf : ∀ k, 0 ≤ f k)
    {L : J → ℝ} (h : ∀ j, ∑ k, f k * ψ j k = ∑ k, rescale ψ g L k * ψ j k)
    (mass : ∑ k, f k = ∑ k, rescale ψ g L k) :
    ∑ k, rescale ψ g L k * Real.log (rescale ψ g L k / g k) ≤ ∑ k, f k * Real.log (f k / g k) := by
  set a : K → ℝ := fun k => ∑ j, L j * ψ j k with ha
  have lin : ∀ u : K → ℝ, ∑ k, u k * a k = ∑ j, L j * ∑ k, u k * ψ j k := by
    intro u
    simp only [ha, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun j _ => sum_congr rfl fun k _ => by ring
  have hr : ∀ k, Real.log (rescale ψ g L k / g k) = a k := by
    intro k
    unfold rescale
    rw [mul_div_cancel_left₀ _ (hg k).ne', Real.log_exp]
  have same : ∑ k, rescale ψ g L k * Real.log (rescale ψ g L k / g k) = ∑ k, f k * a k := by
    rw [sum_congr rfl fun k _ => by rw [hr k], lin, lin]
    exact sum_congr rfl fun j _ => by rw [h j]
  have node : ∀ k, f k - rescale ψ g L k ≤ f k * Real.log (f k / g k) - f k * a k := by
    intro k
    have hp : 0 < rescale ψ g L k := mul_pos (hg k) (Real.exp_pos _)
    rcases (hf k).eq_or_lt with h0 | h0
    · rw [← h0]; simp; exact hp.le
    · have h1 := Real.one_sub_inv_le_log_of_pos (div_pos h0 hp)
      have h2 : Real.log (f k / rescale ψ g L k) = Real.log (f k / g k) - a k := by
        rw [← hr k, Real.log_div h0.ne' hp.ne', Real.log_div h0.ne' (hg k).ne',
          Real.log_div hp.ne' (hg k).ne']
        ring
      rw [h2, inv_div] at h1
      have h3 := mul_le_mul_of_nonneg_left h1 h0.le
      have h4 : f k * (1 - rescale ψ g L k / f k) = f k - rescale ψ g L k := by field_simp
      rw [h4] at h3
      linarith
  have total := sum_le_sum fun k (_ : k ∈ univ) => node k
  rw [sum_sub_distrib, sum_sub_distrib, mass, sub_self] at total
  rw [same]; linarith

/-! ### Part 4: the repeated step -/

/-- **Every mesh, every time step.** For one node: `a c c'` is the volume that comes from cell `c'`, `b c`
that from the boundary, `out c` all that leaves. A cell is closed, so as much volume leaves as arrives.
With `rhs ≥ 0` (old content, gain, inflow through the boundary) the implicit sweep is nonnegative. -/
theorem sweep_nonneg {f rhs d b out : C → ℝ} {a : C → C → ℝ}
    (ha : ∀ c c', 0 ≤ a c c') (hb : ∀ c, 0 ≤ b c) (hd : ∀ c, 0 < d c) (hr : ∀ c, 0 ≤ rhs c)
    (closed : ∀ c, out c = ∑ c', a c c' + b c)
    (eq : ∀ c, (d c + out c) * f c = rhs c + ∑ c', a c c' * f c') (c : C) : 0 ≤ f c := by
  have : Nonempty C := ⟨c⟩
  obtain ⟨m, hm⟩ := Finite.exists_min f
  suffices h : 0 ≤ f m from h.trans (hm c)
  by_contra hn
  push Not at hn
  have h1 : (∑ c', a m c') * f m ≤ ∑ c', a m c' * f c' := by
    rw [sum_mul]; exact sum_le_sum fun c' _ => mul_le_mul_of_nonneg_left (hm c') (ha m c')
  have h2 := eq m
  rw [closed m] at h2
  nlinarith [hr m, mul_nonneg (hb m) (neg_nonneg.2 hn.le), mul_pos (hd m) (neg_pos.2 hn)]

/-- The sweep stays above every `low` that it would raise: what the limiter of the second-order fluxes
counts on when it takes the inflow of `low` as given. -/
theorem sweep_ge {f low rhs d b out : C → ℝ} {a : C → C → ℝ}
    (ha : ∀ c c', 0 ≤ a c c') (hb : ∀ c, 0 ≤ b c) (hd : ∀ c, 0 < d c)
    (closed : ∀ c, out c = ∑ c', a c c' + b c)
    (hlow : ∀ c, (d c + out c) * low c ≤ rhs c + ∑ c', a c c' * low c')
    (eq : ∀ c, (d c + out c) * f c = rhs c + ∑ c', a c c' * f c') (c : C) : low c ≤ f c := by
  refine sub_nonneg.1 (sweep_nonneg (f := fun c => f c - low c)
    (rhs := fun c => rhs c + ∑ c', a c c' * low c' - (d c + out c) * low c) ha hb hd
    (fun c => sub_nonneg.2 (hlow c)) closed (fun c => ?_) c)
  simp only [mul_sub, sum_sub_distrib]
  rw [eq c]; ring

/-- Two passes that start from the same `f0` differ by less than the two gains did: one node, the same
loss `ν ≤ N` in every cell. The factor is `dt N/(1 + dt N) < 1`, whatever the Courant number. -/
theorem passes_contract {e e' ν b out : C → ℝ} {a : C → C → ℝ} {dt N δ : ℝ} (hdt : 0 < dt)
    (ha : ∀ c c', 0 ≤ a c c') (hb : ∀ c, 0 ≤ b c) (hν : ∀ c, 0 ≤ ν c) (hN : ∀ c, ν c ≤ N)
    (closed : ∀ c, out c = ∑ c', a c c' + b c) (hδ : ∀ c, |e' c| ≤ δ)
    (eq : ∀ c, (1 / dt + ν c + out c) * e c = ν c * e' c + ∑ c', a c c' * e c') (c : C) :
    |e c| ≤ dt * N / (1 + dt * N) * δ := by
  have : Nonempty C := ⟨c⟩
  obtain ⟨m, hm⟩ := Finite.exists_max fun c => |e c|
  refine (hm c).trans ?_
  have hδ0 : 0 ≤ δ := (abs_nonneg _).trans (hδ m)
  have hN0 : 0 ≤ N := (hν m).trans (hN m)
  have ho : 0 ≤ out m := by rw [closed]; exact add_nonneg (sum_nonneg fun c' _ => ha m c') (hb m)
  have hD : 0 < 1 / dt + ν m + out m := by have := hν m; positivity
  have h1 : (1 / dt + ν m + out m) * |e m| ≤ ν m * δ + (∑ c', a m c') * |e m| := by
    have e0 : (1 / dt + ν m + out m) * |e m| = |(1 / dt + ν m + out m) * e m| := by
      rw [abs_mul, abs_of_pos hD]
    rw [e0, eq m]
    refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
    · rw [abs_mul, abs_of_nonneg (hν m)]; exact mul_le_mul_of_nonneg_left (hδ m) (hν m)
    · refine (abs_sum_le_sum_abs _ _).trans ?_
      rw [sum_mul]
      refine sum_le_sum fun c' _ => ?_
      rw [abs_mul, abs_of_nonneg (ha m c')]
      exact mul_le_mul_of_nonneg_left (hm c') (ha m c')
  rw [closed m] at h1
  have h2 : (1 / dt + ν m) * |e m| ≤ ν m * δ := by
    nlinarith [mul_nonneg (hb m) (abs_nonneg (e m))]
  have h3 : (1 + dt * ν m) * |e m| ≤ dt * ν m * δ := by
    have := mul_le_mul_of_nonneg_left h2 hdt.le
    calc _ = dt * ((1 / dt + ν m) * |e m|) := by field_simp
      _ ≤ _ := this
      _ = _ := by ring
  have hβ : 0 ≤ dt * ν m := mul_nonneg hdt.le (hν m)
  have hβN : dt * ν m ≤ dt * N := mul_le_mul_of_nonneg_left (hN m) hdt.le
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
  have h4 : |e m| ≤ δ := by nlinarith [abs_nonneg (e m)]
  nlinarith [mul_nonneg (sub_nonneg.2 hβN) (sub_nonneg.2 h4)]

/-- **Conservation of the whole step.** `flux` is what arrives minus what leaves, with the `fs` of the sweep.
Whatever gain and loss the passes have ended with, the restored `f` changes by the fluxes alone. -/
theorem step_conserves {dt : ℝ} {f0 fs ν G W p flux φ : K → ℝ}
    (eq : ∀ k, fs k = f0 k + dt * (G k - ν k * fs k) + flux k)
    (sys : ∑ k, W k * p k * φ k = dt * ∑ k, (ν k * fs k - G k) * φ k) :
    ∑ k, (fs k + W k * p k) * φ k = ∑ k, f0 k * φ k + ∑ k, flux k * φ k := by
  have h1 : ∑ k, (fs k + W k * p k) * φ k = ∑ k, fs k * φ k + ∑ k, W k * p k * φ k := by
    rw [← sum_add_distrib]; exact sum_congr rfl fun k _ => by ring
  have h2 : ∑ k, fs k * φ k
      = ∑ k, f0 k * φ k + ∑ k, flux k * φ k - dt * ∑ k, (ν k * fs k - G k) * φ k := by
    rw [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    refine sum_congr rfl fun k _ => ?_
    linear_combination φ k * eq k
  rw [h1, h2, sys]; ring

/-- When the sweep returns the `f` that the collisions were balanced for, nothing is left to restore. -/
theorem nothing_left {ν G fs f' φ : K → ℝ} (bal : ∑ k, (G k - ν k * f' k) * φ k = 0) (h : fs = f') :
    ∑ k, (ν k * fs k - G k) * φ k = 0 := by
  subst h; rw [← neg_eq_zero, ← sum_neg_distrib, ← bal]; exact sum_congr rfl fun k _ => by ring

/-- Second-order parts of the fluxes, limited as in flux-corrected transport: with the share
`s = min 1 (B/T)` of what they ask for, the right-hand side of the sweep stays nonnegative. -/
theorem fct_nonneg {B T R : ℝ} (hB : 0 ≤ B) (hT : 0 ≤ T) (hR : 0 ≤ R) :
    0 ≤ B - min 1 (B / T) * T + R := by
  rcases hT.eq_or_lt with h | h
  · subst h; simp; linarith
  · have : min 1 (B / T) * T ≤ B := by
      calc _ ≤ B / T * T := mul_le_mul_of_nonneg_right (min_le_right _ _) hT
        _ = B := by field_simp
    linarith

end TimeStep

#print axioms TimeStep.restore_nonneg_iff
#print axioms TimeStep.tail_negative
#print axioms TimeStep.restored_moments
#print axioms TimeStep.realizable
#print axioms TimeStep.emptying_iff
#print axioms TimeStep.centred_neg_iff
#print axioms TimeStep.alternating_iff
#print axioms TimeStep.rescale_unique
#print axioms TimeStep.rescale_entropy
#print axioms TimeStep.sweep_ge
#print axioms TimeStep.sweep_nonneg
#print axioms TimeStep.passes_contract
#print axioms TimeStep.step_conserves
#print axioms TimeStep.fct_nonneg
