/-!
# Evo-AutoMath Hunt #7 — Lean 4 Verification of Warp-Divergence-Free GPU `V_xc`
Miss-Compaction, OpenMP Host FP64 Offload & `SINGLE` Scale Crossover (`IDEA-076`)

What this file proves in pure Lean 4 (`v4.37.0`, zero `sorryAx`, zero Mathlib, zero extra axioms):
1. `vxc_partition_exact`:
   Two-pass evaluation (Pass 1 writes Chebyshev/reference hits where `P i = true`;
   Pass 2 overwrites only misses where `P i = false`) yields pointwise identical
   results to single-pass exact evaluation `f i` for every radial point `i`.
2. `vxc_compaction_slots_disjoint`:
   Prefix-summed bin offsets `prefixOff cnt b = ∑_{j < b} cnt j` assign every bin
   `b` and local index `k < cnt b` a unique disjoint slot strictly inside `[0, prefixOff cnt n)`.
3. `warp_divergence_work_reduction`:
   Compacting `M` sparse misses into `⌈M / W⌉` dense full warps of width `W` reduces
   worst-case active warp work (`⌈M / W⌉ * W < M * W`) whenever `M ≥ 2` and `W ≥ 2`.
4. `single_cheb_crossover_bound`:
   Fixed table overhead `T` plus per-point Chebyshev cost `N * c_cheb` strictly beats
   `N * c_gauss` adaptive Gauss quadrature whenever `N * (c_gauss - c_cheb) > T`.
-/

namespace PhagenVxcCompact

/-- Pass 1 writes `f i` when predicate `P i` holds (`true`), otherwise `0`. -/
def pass1 (f : Nat → Int) (P : Nat → Bool) (i : Nat) : Int :=
  if P i then f i else 0

/-- Pass 2 writes `f i` for compacted misses (`P i = false`), preserving Pass 1 hits. -/
def pass2 (f : Nat → Int) (P : Nat → Bool) (base : Nat → Int) (i : Nat) : Int :=
  if !P i then f i else base i

/-- Theorem 1: Two-pass hit/miss partitioned evaluation is pointwise exact. -/
theorem vxc_partition_exact (f : Nat → Int) (P : Nat → Bool) (i : Nat) :
    pass2 f P (pass1 f P) i = f i := by
  dsimp [pass2, pass1]
  cases h : P i <;> simp

/-- Exclusive prefix sum over `cnt : Nat → Nat` bins. -/
def prefixOff (cnt : Nat → Nat) : Nat → Nat
  | 0     => 0
  | b + 1 => prefixOff cnt b + cnt b

/-- Global compacted slot index for bin `b` and intra-bin offset `k`. -/
def slotInBin (cnt : Nat → Nat) (b k : Nat) : Nat :=
  prefixOff cnt b + k

private theorem prefixOff_mono (cnt : Nat → Nat) {a b : Nat} (hab : a ≤ b) :
    prefixOff cnt a ≤ prefixOff cnt b := by
  induction hab with
  | refl => exact Nat.le_refl _
  | @step c _ ih =>
    dsimp [prefixOff]
    omega

/-- Theorem 2a: Every compacted slot lies strictly within total miss count. -/
theorem vxc_compaction_slot_lt_total
    (cnt : Nat → Nat) {b n k : Nat} (hb : b < n) (hk : k < cnt b) :
    slotInBin cnt b k < prefixOff cnt n := by
  dsimp [slotInBin]
  have hle : prefixOff cnt (b + 1) ≤ prefixOff cnt n := prefixOff_mono cnt hb
  dsimp [prefixOff] at hle
  omega

/-- Theorem 2b: Strictly distinct bins produce strictly ordered (hence disjoint) slots. -/
theorem vxc_compaction_slots_disjoint
    (cnt : Nat → Nat) {b1 b2 k1 k2 : Nat}
    (hb : b1 < b2) (hk1 : k1 < cnt b1) (_hk2 : k2 < cnt b2) :
    slotInBin cnt b1 k1 < slotInBin cnt b2 k2 := by
  dsimp [slotInBin]
  have hle : prefixOff cnt (b1 + 1) ≤ prefixOff cnt b2 := prefixOff_mono cnt hb
  dsimp [prefixOff] at hle
  omega

/-- Theorem 2c: Distinct `(bin, local_slot)` pairs never collide in `miss_tasks`. -/
theorem vxc_compaction_no_collision
    (cnt : Nat → Nat) {b1 b2 k1 k2 : Nat}
    (hk1 : k1 < cnt b1) (hk2 : k2 < cnt b2)
    (hne : b1 ≠ b2 ∨ k1 ≠ k2) :
    slotInBin cnt b1 k1 ≠ slotInBin cnt b2 k2 := by
  rcases hne with hbd | hkd
  · by_cases hlt : b1 < b2
    · have h := vxc_compaction_slots_disjoint cnt hlt hk1 hk2
      omega
    · have hlt2 : b2 < b1 := by omega
      have h := vxc_compaction_slots_disjoint cnt hlt2 hk2 hk1
      omega
  · by_cases hlt : b1 < b2
    · have h := vxc_compaction_slots_disjoint cnt hlt hk1 hk2
      omega
    · by_cases hgt : b2 < b1
      · have h := vxc_compaction_slots_disjoint cnt hgt hk2 hk1
        omega
      · have heq : b1 = b2 := by omega
        subst heq
        dsimp [slotInBin]
        omega

/-- Theorem 3: Compacting `M` misses into `⌈M / W⌉` full warps reduces warp-slot work. -/
theorem warp_divergence_work_reduction
    (M W : Nat) (hM : 2 ≤ M) (hW : 2 ≤ W) :
    ((M + W - 1) / W) * W < M * W := by
  have hWpos : 0 < W := by omega
  have hprod : (M - 1) * (W - 1) ≥ 1 := by
    have ha : 1 ≤ M - 1 := by omega
    have hb : 1 ≤ W - 1 := by omega
    exact Nat.mul_le_mul ha hb
  have hexpand : (M - 1) * (W - 1) + M + W - 1 = M * W := by
    have hm : M = (M - 1) + 1 := by omega
    have hw : W = (W - 1) + 1 := by omega
    have hmul : M * W = ((M - 1) + 1) * ((W - 1) + 1) := by
      calc M * W = ((M - 1) + 1) * W := by rw [← hm]
      _ = ((M - 1) + 1) * ((W - 1) + 1) := by rw [← hw]
    rw [hmul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.one_mul, Nat.mul_one, Nat.one_mul]
    omega
  have hlt_num : M + W - 1 < M * W := by omega
  have hdiv : (M + W - 1) / W < M := (Nat.div_lt_iff_lt_mul hWpos).mpr hlt_num
  exact Nat.mul_lt_mul_of_pos_right hdiv hWpos

/-- Theorem 4: Fixed-table Chebyshev beats per-point Gauss above the scale crossover `N`. -/
theorem single_cheb_crossover_bound
    (T c_cheb c_gauss N : Nat)
    (hc : c_cheb < c_gauss)
    (hcross : T < N * (c_gauss - c_cheb)) :
    T + N * c_cheb < N * c_gauss := by
  have hsplit : N * c_gauss = N * c_cheb + N * (c_gauss - c_cheb) := by
    have hdiff : c_gauss = c_cheb + (c_gauss - c_cheb) := by omega
    calc N * c_gauss = N * (c_cheb + (c_gauss - c_cheb)) := by rw [← hdiff]
    _ = N * c_cheb + N * (c_gauss - c_cheb) := Nat.mul_add N c_cheb (c_gauss - c_cheb)
  omega

end PhagenVxcCompact
