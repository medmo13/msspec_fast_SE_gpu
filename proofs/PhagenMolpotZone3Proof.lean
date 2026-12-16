/-!
# Evo-AutoMath Hunt #8 — Lean 4 Verification of Closed-Form Analytic Zone-3,
Extended Chebyshev-12 Transition Band & Difference-Array Prefix Sums for `molpot` (`IDEA-077`)

What this file proves in pure Lean 4 (zero `sorryAx`, zero Mathlib, zero extra axioms):
1. `zone3_affine_tail_exact`:
   For any tail function that is affine `F_R - c * (R - x)` on `x ≤ R` and clamped
   constant `F_top` for `x > R`, every outer neighbor with `d - r ≥ r_z1` satisfies
   an exact 3-branch piecewise-linear formula in `r`:
   - `d + r ≤ R`            : `F(d+r) - F(d-r) = 2 * c * r`
   - `d + r > R ∧ d - r ≤ R`: `F(d+r) - F(d-r) = (F_top - F_R + c * (R - d)) + c * r`
   - `d - r > R`            : `F(d+r) - F(d-r) = 0`
2. `diff_array_prefix_sum_exact`:
   Depositing `delta` at threshold index `js` into a difference array and taking
   its prefix sum reconstructs `if js ≤ j then delta else 0` at every grid point `j`,
   with `prefixSum_add` proving linear superposition across all neighbors.
3. `zone3_work_reduction` & `zone3_work_reduction_two`:
   Replacing `N3` Zone-3 neighbors of `M`-point loops with `O(1)` difference updates
   plus 1 prefix sum satisfies `2 * N3 + M < N3 * M` for `N3 ≥ 3, M ≥ 4`
   (and for `N3 ≥ 2, M ≥ 5`).
4. `cheb_trans_band_work_reduction`:
   Extending 12-node Chebyshev compression to `Ntr` transition-band neighbors
   satisfies `12 * Ntr + M < Ntr * M` for `Ntr ≥ 2, M ≥ 25`.
-/

namespace PhagenMolpotZone3

/-- Piecewise-linear Zone-3 radial tail model:
    affine `F_R - c * (R - x)` for `x ≤ R`, constant `F_top` for `x > R`. -/
def tailVal (F_R c R F_top x : Int) : Int :=
  if x ≤ R then F_R - c * (R - x) else F_top

/-- Löwdin spherical-average numerator `tailVal(d + r) - tailVal(d - r)`. -/
def tailDiff (F_R c R F_top d r : Int) : Int :=
  tailVal F_R c R F_top (d + r) - tailVal F_R c R F_top (d - r)

/-- Theorem 1a: Interior Zone-3 branch (`d + r ≤ R` and `d - r ≤ R`):
    Löwdin numerator collapses to pure linear slope `2 * c * r`. -/
theorem zone3_affine_tail_interior
    (F_R c R F_top d r : Int)
    (hp : d + r ≤ R) (hm : d - r ≤ R) :
    tailDiff F_R c R F_top d r = 2 * c * r := by
  dsimp [tailDiff, tailVal]
  simp only [hp, hm, ↓reduceIte]
  have hdiff : (R - (d - r)) - (R - (d + r)) = 2 * r := by omega
  have hdist : c * (R - (d - r)) - c * (R - (d + r)) = c * ((R - (d - r)) - (R - (d + r))) :=
    (Int.mul_sub c (R - (d - r)) (R - (d + r))).symm
  have h1 : (F_R - c * (R - (d + r))) - (F_R - c * (R - (d - r))) =
            c * (R - (d - r)) - c * (R - (d + r)) := by omega
  rw [h1, hdist, hdiff]
  calc
    c * (2 * r) = 2 * r * c := Int.mul_comm c (2 * r)
    _ = 2 * (r * c) := Int.mul_assoc 2 r c
    _ = 2 * (c * r) := by rw [Int.mul_comm r c]
    _ = 2 * c * r := (Int.mul_assoc 2 c r).symm

/-- Theorem 1b: Boundary-straddling Zone-3 branch (`d + r > R` and `d - r ≤ R`):
    Löwdin numerator equals half slope `c * r` plus constant offset `(F_top - F_R + c * (R - d))`. -/
theorem zone3_affine_tail_straddle
    (F_R c R F_top d r : Int)
    (hp : ¬ (d + r ≤ R)) (hm : d - r ≤ R) :
    tailDiff F_R c R F_top d r = (F_top - F_R + c * (R - d)) + c * r := by
  dsimp [tailDiff, tailVal]
  simp only [hp, hm, ↓reduceIte]
  have hsplit : R - (d - r) = (R - d) + r := by omega
  rw [hsplit, Int.mul_add]
  omega

/-- Theorem 1c: Above-cutoff Zone-3 branch (`d + r > R` and `d - r > R`):
    both endpoints saturate at `F_top` so the difference vanishes identically. -/
theorem zone3_affine_tail_above
    (F_R c R F_top d r : Int)
    (hp : ¬ (d + r ≤ R)) (hm : ¬ (d - r ≤ R)) :
    tailDiff F_R c R F_top d r = 0 := by
  dsimp [tailDiff, tailVal]
  simp only [hp, hm, ↓reduceIte]
  omega

/-- Combined 3-branch Zone-3 theorem. -/
theorem zone3_affine_tail_exact
    (F_R c R F_top d r : Int) (hr : 0 ≤ r) :
    (d + r ≤ R → tailDiff F_R c R F_top d r = 2 * c * r) ∧
    (¬ (d + r ≤ R) ∧ d - r ≤ R → tailDiff F_R c R F_top d r = (F_top - F_R + c * (R - d)) + c * r) ∧
    (¬ (d - r ≤ R) → tailDiff F_R c R F_top d r = 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro hp
    exact zone3_affine_tail_interior F_R c R F_top d r hp (by omega)
  · intro ⟨hp, hm⟩
    exact zone3_affine_tail_straddle F_R c R F_top d r hp hm
  · intro hm
    exact zone3_affine_tail_above F_R c R F_top d r (by omega) hm

/-- Finite integer prefix sum `∑_{i=0}^{j} a(i)`. -/
def prefixSum (a : Nat → Int) : Nat → Int
  | 0     => a 0
  | j + 1 => prefixSum a j + a (j + 1)

/-- Single-threshold impulse function for a difference array. -/
def stepDelta (js : Nat) (delta : Int) (i : Nat) : Int :=
  if i == js then delta else 0

/-- Theorem 2a: Prefix sum of a single difference-array update `stepDelta js delta`
    at grid index `j` equals `if js ≤ j then delta else 0`. -/
theorem diff_array_prefix_sum_exact (js : Nat) (delta : Int) (j : Nat) :
    prefixSum (stepDelta js delta) j = (if js ≤ j then delta else 0) := by
  induction j with
  | zero =>
    dsimp [prefixSum, stepDelta]
    by_cases h : js = 0
    · subst h; simp
    · have hlt : ¬ (js ≤ 0) := by omega
      have hne : (0 == js) = false := beq_false_of_ne (Ne.symm h)
      simp [hne, hlt]
  | succ k ih =>
    dsimp [prefixSum]
    rw [ih]
    dsimp [stepDelta]
    by_cases hk : js = k + 1
    · have h1 : ¬ (js ≤ k) := by omega
      have h2 : js ≤ k + 1 := by omega
      have heq : ((k + 1) == js) = true := beq_iff_eq.mpr hk.symm
      simp [h1, h2, heq]
    · have hne : ((k + 1) == js) = false := beq_false_of_ne (Ne.symm hk)
      by_cases hle : js ≤ k
      · have hle2 : js ≤ k + 1 := by omega
        simp [hne, hle, hle2]
      · have hle2 : ¬ (js ≤ k + 1) := by omega
        simp [hne, hle, hle2]

/-- Theorem 2b: Prefix sum is linear under superposition of multiple neighbor updates. -/
theorem prefixSum_add (a b : Nat → Int) (j : Nat) :
    prefixSum (fun i => a i + b i) j = prefixSum a j + prefixSum b j := by
  induction j with
  | zero => dsimp [prefixSum]
  | succ k ih =>
    dsimp [prefixSum]
    rw [ih]
    omega

/-- Helper lemma: product monotonicity bound `a0 * b + a * b0 ≤ a * b + a0 * b0`. -/
private theorem nat_prod_ge (a a0 b b0 : Nat) (ha : a0 ≤ a) (hb : b0 ≤ b) :
    a0 * b + a * b0 ≤ a * b + a0 * b0 := by
  have ha' : (a - a0) + a0 = a := Nat.sub_add_cancel ha
  have hb' : (b - b0) + b0 = b := Nat.sub_add_cancel hb
  have h1 : (a - a0) * (b - b0) + a0 * b + a * b0 = a * b + a0 * b0 := by
    calc
      (a - a0) * (b - b0) + a0 * b + a * b0
          = (a - a0) * (b - b0) + a0 * ((b - b0) + b0) + ((a - a0) + a0) * b0 := by
              rw [hb', ha']
      _   = (a - a0) * (b - b0) + a0 * (b - b0) + (a - a0) * b0 + a0 * b0 + a0 * b0 := by
              simp only [Nat.mul_add, Nat.add_mul]; omega
      _   = ((a - a0) + a0) * ((b - b0) + b0) + a0 * b0 := by
              simp only [Nat.mul_add, Nat.add_mul]; omega
      _   = a * b + a0 * b0 := by rw [ha', hb']
  omega

/-- Theorem 3a: Zone-3 closed-form prefix-sum work strictly beats `N3` direct `M`-point loops
    whenever `N3 ≥ 3` and `M ≥ 4` (`Cu 5,377`: `N3≈44`; `Cu 10,111`: `N3≈214`, `M≈150..295`). -/
theorem zone3_work_reduction (N3 M : Nat) (hN : 3 ≤ N3) (hM : 4 ≤ M) :
    2 * N3 + M < N3 * M := by
  have h := nat_prod_ge N3 3 M 4 hN hM
  omega

/-- Theorem 3b: Zone-3 work strictly beats direct loops even for `N3 ≥ 2` when `M ≥ 5`. -/
theorem zone3_work_reduction_two (N3 M : Nat) (hN : 2 ≤ N3) (hM : 5 ≤ M) :
    2 * N3 + M < N3 * M := by
  have h := nat_prod_ge N3 2 M 5 hN hM
  omega

/-- Theorem 4: Extending 12-node Chebyshev evaluation to `Ntr` Zone-1 transition neighbors
    strictly reduces point evaluations whenever `Ntr ≥ 2` and `M ≥ 25`. -/
theorem cheb_trans_band_work_reduction (Ntr M : Nat) (hN : 2 ≤ Ntr) (hM : 25 ≤ M) :
    12 * Ntr + M < Ntr * M := by
  have h := nat_prod_ge Ntr 2 M 25 hN hM
  omega

#print axioms zone3_affine_tail_exact
#print axioms diff_array_prefix_sum_exact
#print axioms prefixSum_add
#print axioms zone3_work_reduction
#print axioms zone3_work_reduction_two
#print axioms cheb_trans_band_work_reduction

end PhagenMolpotZone3
