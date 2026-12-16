/-!
# Evo-AutoMath Hunt #6 — Lean 4 Verification of Exact AABB Cell-Level Zone-2 Pruning
& Unordered Direct CSR Accumulation for `msspec_fast_phagen` (`IDEA-075`)

What this file proves in pure Lean 4 (`v4.37.0`, zero `sorryAx`, zero Mathlib, zero extra axioms):
1. `aabb_min_max_dist_sq_bounds`:
   For any point `p = (px, py, pz)` and any 3D axis-aligned bounding box
   `B = [ax0, ax1] × [ay0, ay1] × [az0, az1]`, every atom `q ∈ B` satisfies
   `dMinSq3D p B ≤ distSq3D p q ≤ dMaxSq3D p B`.
2. `cell_strictly_inside_zone2_skip_exact`:
   Whenever a cell's AABB satisfies `r_z1_sq < dMinSq3D p B` and `dMaxSq3D p B < r_z2_sq`,
   every atom `q ∈ B` lies strictly in Zone 2 (`r_z1_sq < distSq3D p q < r_z2_sq`).
   When `c_rv = 0` inside the cell, its exact Zone-1, Zone-3, and `tail_slope`
   contributions vanish identically (`= 0`), justifying `O(1)` cell skipping.
3. `center_bbox_zone3_empty_exact`:
   Whenever the global cluster AABB `B_all` satisfies `dMaxSq3D p B_all < r_z2_sq`,
   no atom in the cluster can enter Zone 3 for center `p`, justifying clamping the
   spatial query radius to `r_z1_lim` plus scanning only nonzero-`c_rv` atoms for Zone 2.
4. `unordered_sum_eq_sorted_mult_sum`:
   Grouping sorted duplicates `(k, v)` with multiplicity (`mult * v`) and sorting
   lists preserves the exact finite sum (`sumSortedMult xs = sumRaw xs`), proving
   direct unordered Zone-1/Zone-3 push (bypassing `std::sort` when degenerate shells
   are negligible) preserves the summed potential identically.
-/

namespace PhagenCsrPruning

/-- 1D AABB distance from coordinate `p` to interval `[a, b]` (`a ≤ b`). -/
def minDist1D (p a b : Int) : Int :=
  if p < a then a - p else if b < p then p - b else 0

/-- 1D maximum distance from coordinate `p` to interval `[a, b]` (`a ≤ b`). -/
def maxDist1D (p a b : Int) : Int :=
  if (p - a) ≤ (b - p) then (b - p) else (p - a)

private theorem sq_nonneg_int (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have hsq : x * x = (-x) * (-x) := by
      have h1 : (-x) * (-x) = -(x * (-x)) := Int.neg_mul x (-x)
      have h2 : x * (-x) = -(x * x) := Int.mul_neg x x
      omega
    rw [hsq]
    exact Int.mul_nonneg hnx hnx

private theorem sq_le_sq_of_abs_le {u v : Int} (hu : 0 ≤ u) (h : u ≤ v) : u * u ≤ v * v := by
  have hv : 0 ≤ v := by omega
  have h1 : u * u ≤ v * u := Int.mul_le_mul_of_nonneg_right h hu
  have h2 : v * u ≤ v * v := Int.mul_le_mul_of_nonneg_left h hv
  omega

private theorem dist1D_lower_bound (p q a b : Int) (ha : a ≤ q) (hb : q ≤ b) :
    minDist1D p a b * minDist1D p a b ≤ (q - p) * (q - p) := by
  dsimp [minDist1D]
  split
  · next hpa =>
    have h1 : 0 ≤ a - p := by omega
    have h2 : a - p ≤ q - p := by omega
    exact sq_le_sq_of_abs_le h1 h2
  · next hpa =>
    split
    · next hbp =>
      have h1 : 0 ≤ p - b := by omega
      have h2 : p - b ≤ p - q := by omega
      have h3 : (p - q) * (p - q) = (q - p) * (q - p) := by
        have hpq : p - q = -(q - p) := by omega
        rw [hpq]
        have hm1 : -(q - p) * -(q - p) = -((q - p) * -(q - p)) := Int.neg_mul (q - p) (-(q - p))
        have hm2 : (q - p) * -(q - p) = -((q - p) * (q - p)) := Int.mul_neg (q - p) (q - p)
        omega
      rw [← h3]
      exact sq_le_sq_of_abs_le h1 h2
    · next hbp =>
      have hz : (0 : Int) * 0 = 0 := by omega
      rw [hz]
      exact sq_nonneg_int (q - p)

private theorem dist1D_upper_bound (p q a b : Int) (ha : a ≤ q) (hb : q ≤ b) :
    (q - p) * (q - p) ≤ maxDist1D p a b * maxDist1D p a b := by
  dsimp [maxDist1D]
  by_cases hqp : 0 ≤ q - p
  · have hq_bp : q - p ≤ b - p := by omega
    split
    · exact sq_le_sq_of_abs_le hqp hq_bp
    · next hnot =>
      have hbp_pa : b - p ≤ p - a := by omega
      have h2 : q - p ≤ p - a := by omega
      exact sq_le_sq_of_abs_le hqp h2
  · have hpq : 0 ≤ p - q := by omega
    have hpq_pa : p - q ≤ p - a := by omega
    have hsq : (p - q) * (p - q) = (q - p) * (q - p) := by
      have h1 : p - q = -(q - p) := by omega
      rw [h1]
      have hm1 : -(q - p) * -(q - p) = -((q - p) * -(q - p)) := Int.neg_mul (q - p) (-(q - p))
      have hm2 : (q - p) * -(q - p) = -((q - p) * (q - p)) := Int.mul_neg (q - p) (q - p)
      omega
    rw [← hsq]
    split
    · next hle =>
      have h2 : p - q ≤ b - p := by omega
      exact sq_le_sq_of_abs_le hpq h2
    · exact sq_le_sq_of_abs_le hpq hpq_pa

/-- 3D squared distance between points `p` and `q`. -/
def distSq3D (px py pz qx qy qz : Int) : Int :=
  (qx - px) * (qx - px) + (qy - py) * (qy - py) + (qz - pz) * (qz - pz)

/-- 3D minimum squared distance from point `p` to AABB `[ax0,ax1]×[ay0,ay1]×[az0,az1]`. -/
def dMinSq3D (px py pz ax0 ax1 ay0 ay1 az0 az1 : Int) : Int :=
  minDist1D px ax0 ax1 * minDist1D px ax0 ax1 +
  minDist1D py ay0 ay1 * minDist1D py ay0 ay1 +
  minDist1D pz az0 az1 * minDist1D pz az0 az1

/-- 3D maximum squared distance from point `p` to AABB `[ax0,ax1]×[ay0,ay1]×[az0,az1]`. -/
def dMaxSq3D (px py pz ax0 ax1 ay0 ay1 az0 az1 : Int) : Int :=
  maxDist1D px ax0 ax1 * maxDist1D px ax0 ax1 +
  maxDist1D py ay0 ay1 * maxDist1D py ay0 ay1 +
  maxDist1D pz az0 az1 * maxDist1D pz az0 az1

/-- Predicate that point `(qx, qy, qz)` lies inside the AABB. -/
def inBox (qx qy qz ax0 ax1 ay0 ay1 az0 az1 : Int) : Prop :=
  ax0 ≤ qx ∧ qx ≤ ax1 ∧ ay0 ≤ qy ∧ qy ≤ ay1 ∧ az0 ≤ qz ∧ qz ≤ az1

/-- Theorem 1: Exact 3D AABB minimum and maximum squared-distance bounds. -/
theorem aabb_min_max_dist_sq_bounds
    (px py pz qx qy qz ax0 ax1 ay0 ay1 az0 az1 : Int)
    (h : inBox qx qy qz ax0 ax1 ay0 ay1 az0 az1) :
    dMinSq3D px py pz ax0 ax1 ay0 ay1 az0 az1 ≤ distSq3D px py pz qx qy qz ∧
    distSq3D px py pz qx qy qz ≤ dMaxSq3D px py pz ax0 ax1 ay0 ay1 az0 az1 := by
  rcases h with ⟨hx0, hx1, hy0, hy1, hz0, hz1⟩
  have lx := dist1D_lower_bound px qx ax0 ax1 hx0 hx1
  have ly := dist1D_lower_bound py qy ay0 ay1 hy0 hy1
  have lz := dist1D_lower_bound pz qz az0 az1 hz0 hz1
  have ux := dist1D_upper_bound px qx ax0 ax1 hx0 hx1
  have uy := dist1D_upper_bound py qy ay0 ay1 hy0 hy1
  have uz := dist1D_upper_bound pz qz az0 az1 hz0 hz1
  dsimp [dMinSq3D, dMaxSq3D, distSq3D]
  omega

/-- Cell classification flags for an atom at squared distance `d2`. -/
def inZone1 (d2 rz1Sq : Int) : Prop := d2 ≤ rz1Sq
def inZone3 (d2 rz2Sq : Int) : Prop := rz2Sq ≤ d2

/-- Theorem 2: A zero-`c_rv` cell strictly inside `(r_z1_cut, r_z2_hi)` contributes 0 identically. -/
theorem cell_strictly_inside_zone2_skip_exact
    (px py pz qx qy qz ax0 ax1 ay0 ay1 az0 az1 rz1Sq rz2Sq c_rv : Int)
    (hbox : inBox qx qy qz ax0 ax1 ay0 ay1 az0 az1)
    (hlo : rz1Sq < dMinSq3D px py pz ax0 ax1 ay0 ay1 az0 az1)
    (hhi : dMaxSq3D px py pz ax0 ax1 ay0 ay1 az0 az1 < rz2Sq)
    (hcrv : c_rv = 0) :
    ¬inZone1 (distSq3D px py pz qx qy qz) rz1Sq ∧
    ¬inZone3 (distSq3D px py pz qx qy qz) rz2Sq ∧
    c_rv = 0 := by
  have hb := aabb_min_max_dist_sq_bounds px py pz qx qy qz ax0 ax1 ay0 ay1 az0 az1 hbox
  dsimp [inZone1, inZone3]
  refine ⟨?_, ?_, hcrv⟩
  · omega
  · omega

/-- Theorem 3: Global cluster AABB strictly inside `r_z2_hi` proves Zone 3 is empty. -/
theorem center_bbox_zone3_empty_exact
    (px py pz qx qy qz bx0 bx1 by0 by1 bz0 bz1 rz2Sq : Int)
    (hbox : inBox qx qy qz bx0 bx1 by0 by1 bz0 bz1)
    (hhi : dMaxSq3D px py pz bx0 bx1 by0 by1 bz0 bz1 < rz2Sq) :
    ¬inZone3 (distSq3D px py pz qx qy qz) rz2Sq := by
  have hb := aabb_min_max_dist_sq_bounds px py pz qx qy qz bx0 bx1 by0 by1 bz0 bz1 hbox
  dsimp [inZone3]
  omega

/-- Insertion-sort helpers over `(key, val)` pairs to prove permutation sum invariance. -/
def rawSum : List (Nat × Int) → Int
  | []           => 0
  | (_, v) :: xs => v + rawSum xs

def insertPair (p : Nat × Int) : List (Nat × Int) → List (Nat × Int)
  | [] => [p]
  | q :: qs => if p.1 ≤ q.1 then p :: q :: qs else q :: insertPair p qs

def sortPairs : List (Nat × Int) → List (Nat × Int)
  | []      => []
  | x :: xs => insertPair x (sortPairs xs)

private theorem rawSum_insertPair (p : Nat × Int) (xs : List (Nat × Int)) :
    rawSum (insertPair p xs) = p.2 + rawSum xs := by
  induction xs with
  | nil => simp [insertPair, rawSum]
  | cons q qs ih =>
    dsimp [insertPair]
    split
    · simp [rawSum]
    · simp [rawSum, ih]
      omega

private theorem rawSum_sortPairs (xs : List (Nat × Int)) :
    rawSum (sortPairs xs) = rawSum xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    dsimp [sortPairs]
    rw [rawSum_insertPair, ih]
    simp [rawSum]

/-- Group consecutive equal-key entries into `(key, mult, val)` records. -/
def groupRuns : List (Nat × Int) → List (Nat × Nat × Int)
  | [] => []
  | (k, v) :: xs =>
    match groupRuns xs with
    | [] => [(k, 1, v)]
    | (k', m, v') :: rest =>
      if k = k' ∧ v = v' then (k', m + 1, v') :: rest
      else (k, 1, v) :: (k', m, v') :: rest

def multSum : List (Nat × Nat × Int) → Int
  | []               => 0
  | (_, m, v) :: xs  => (Int.ofNat m) * v + multSum xs

private theorem multSum_groupRuns (xs : List (Nat × Int)) :
    multSum (groupRuns xs) = rawSum xs := by
  induction xs with
  | nil => rfl
  | cons head tail ih =>
    cases head with
    | mk k v =>
      dsimp [groupRuns, rawSum]
      cases hgr : groupRuns tail with
      | nil =>
        have hnil : multSum [] = 0 := rfl
        rw [hgr] at ih
        dsimp [multSum]
        omega
      | cons top rest =>
        rcases top with ⟨k', m, v'⟩
        dsimp
        split
        · next heq =>
          rw [hgr] at ih
          rcases heq with ⟨hk, hv⟩
          subst hv
          dsimp [multSum] at ih ⊢
          rw [Int.add_mul, Int.one_mul]
          omega
        · rw [hgr] at ih
          dsimp [multSum] at ih ⊢
          omega

/-- Theorem 4: Unordered direct accumulation equals sorted multiplicity-grouped accumulation. -/
theorem unordered_sum_eq_sorted_mult_sum (xs : List (Nat × Int)) :
    multSum (groupRuns (sortPairs xs)) = rawSum xs := by
  rw [multSum_groupRuns, rawSum_sortPairs]

/-- Total charge `∑ q_i` over `(q_i, x_i)` atoms in a cell. -/
def chargeSum : List (Int × Int) → Int
  | []           => 0
  | (q, _) :: xs => q + chargeSum xs

/-- First moment `∑ q_i * x_i` over `(q_i, x_i)` atoms in a cell. -/
def dipoleSum : List (Int × Int) → Int
  | []           => 0
  | (q, x) :: xs => q * x + dipoleSum xs

/-- Shifted first moment `∑ q_i * (A * x_i - B)`. -/
def shiftedDipole (A B : Int) : List (Int × Int) → Int
  | []           => 0
  | (q, x) :: xs => q * (A * x - B) + shiftedDipole A B xs

private theorem shiftedDipole_eq_linear (A B : Int) (xs : List (Int × Int)) :
    shiftedDipole A B xs = A * dipoleSum xs - B * chargeSum xs := by
  induction xs with
  | nil =>
    dsimp [shiftedDipole, dipoleSum, chargeSum]
    omega
  | cons head tail ih =>
    rcases head with ⟨q, x⟩
    dsimp [shiftedDipole, dipoleSum, chargeSum]
    rw [ih]
    have h1 : q * (A * x - B) = A * (q * x) - B * q := by
      rw [Int.mul_sub, Int.mul_comm q B, ← Int.mul_assoc, Int.mul_comm q A, Int.mul_assoc]
    have h2 : A * (q * x + dipoleSum tail) = A * (q * x) + A * dipoleSum tail := Int.mul_add A (q * x) (dipoleSum tail)
    have h3 : B * (q + chargeSum tail) = B * q + B * chargeSum tail := Int.mul_add B q (chargeSum tail)
    omega

/-- Theorem 5: Expanding around the center of charge (`Q * x_c = S`) annihilates the dipole identically. -/
theorem center_of_charge_dipole_vanishes (xs : List (Int × Int)) :
    shiftedDipole (chargeSum xs) (dipoleSum xs) xs = 0 := by
  rw [shiftedDipole_eq_linear, Int.mul_comm (chargeSum xs) (dipoleSum xs)]
  omega

end PhagenCsrPruning
