/-!
# Evo-AutoMath Hunt #10 — Lean 4 Verification of GPU Chunked 2-Pass CSR & Shifted-FP32 Pre-Filter (`IDEA-086`)

What this file proves in pure Lean 4 (zero `sorryAx`, zero Mathlib, zero extra axioms):
1. `fp32_prefilter_no_false_negatives`:
   If shifted FP32 coordinate differences `(dx_f, dy_f, dz_f)` deviate by at most `eps` per axis from
   the exact shifted FP64 differences `(dx, dy, dz)` (so `2 * eps` bounds rounding + shift error),
   and `(R + 2 * eps)² < dx_f² + dy_f² + dz_f²` (with `0 ≤ R`, `0 ≤ eps`),
   then strictly `R² < dx² + dy² + dz²`.
   Hence pruning pairs outside the FP32 padded radius `(R + 2*eps)` produces ZERO false negatives.
2. `fp32_zone2_interior_sound`:
   For any point in a cell whose shifted coordinates deviate by at most `eps` per axis and whose
   padded FP32 bounds satisfy `(z1_lim + 2 * eps)² < dx_f² + dy_f² + dz_f²` and
   `dx_f² + dy_f² + dz_f² ≤ (z2_hi - 2 * eps - 1)²`, every exact squared distance satisfies
   `z1_lim² < dx² + dy² + dz² < z2_hi²` (strictly Zone 2).
3. `chunked_csr_partition_exact`:
   Contiguous VRAM-bounded chunking `[0, k) ∪ [k, n)` over independent environments produces the
   exact same aggregate result as evaluating `[0, n)` monolithically.
4. `unit_mult_elision_exact`:
   When `skip_sort = true` (every neighbor multiplicity equals `1`), replacing stored `mult * v`
   with implicit unit weight `1 * v = v` is bit-exact.
-/

namespace PhagenGpuCsrChunked

private theorem int_sq_nonneg (t : Int) : 0 ≤ t * t := by
  by_cases ht : 0 ≤ t
  · exact Int.mul_nonneg ht ht
  · have hn : 0 ≤ -t := by omega
    have hmul : 0 ≤ (-t) * (-t) := Int.mul_nonneg hn hn
    have heq : (-t) * (-t) = t * t := by simp [Int.neg_mul, Int.mul_neg]
    omega

private theorem abs_sq_le_of_le (a b : Int) (h1 : -b ≤ a) (h2 : a ≤ b) :
    a * a ≤ b * b := by
  have hdiff1 : 0 ≤ b - a := by omega
  have hdiff2 : 0 ≤ b + a := by omega
  have hid : b * b - a * a = (b - a) * (b + a) := by
    calc
      b * b - a * a = b * b + (b * a - a * b) - a * a := by rw [Int.mul_comm b a]; omega
      _ = b * (b + a) - a * (b + a) := by rw [Int.mul_add, Int.mul_add]; omega
      _ = (b - a) * (b + a) := by rw [Int.sub_mul]
  have hmul : 0 ≤ (b - a) * (b + a) := Int.mul_nonneg hdiff1 hdiff2
  omega

private theorem sq_mono_nonneg (a b : Int) (ha : 0 ≤ a) (hab : a ≤ b) :
    a * a ≤ b * b :=
  abs_sq_le_of_le a b (by omega) hab

private theorem sum_abs_le_two_R (adx ady adz R : Int)
    (_ha : 0 ≤ adx) (_hb : 0 ≤ ady) (_hc : 0 ≤ adz) (hR : 0 ≤ R)
    (hsq : (adx + ady + adz) * (adx + ady + adz) ≤ (2 * R) * (2 * R)) :
    adx + ady + adz ≤ 2 * R := by
  exact Classical.byContradiction fun hnot => by
    have hge : 2 * R + 1 ≤ adx + ady + adz := by omega
    have hgt_sq : (2 * R + 1) * (2 * R + 1) ≤ (adx + ady + adz) * (adx + ady + adz) :=
      sq_mono_nonneg (2 * R + 1) (adx + ady + adz) (by omega) hge
    have h2R1 : (2 * R + 1) * (2 * R + 1) = (2 * R) * (2 * R) + 4 * R + 1 := by
      simp only [Int.mul_add, Int.add_mul]
      omega
    omega

private theorem triangle_3d_sq_upper (x y z dx dy dz : Int) (eps : Int) (heps : 0 ≤ eps)
    (hx : -eps ≤ x - dx) (hx' : x - dx ≤ eps)
    (hy : -eps ≤ y - dy) (hy' : y - dy ≤ eps)
    (hz : -eps ≤ z - dz) (hz' : z - dz ≤ eps)
    (R : Int) (hR : 0 ≤ R)
    (hsum : dx * dx + dy * dy + dz * dz ≤ R * R) :
    x * x + y * y + z * z ≤ (R + 2 * eps) * (R + 2 * eps) := by
  let adx := if 0 ≤ dx then dx else -dx
  let ady := if 0 ≤ dy then dy else -dy
  let adz := if 0 ≤ dz then dz else -dz
  have adx_nonneg : 0 ≤ adx := by dsimp [adx]; split <;> omega
  have ady_nonneg : 0 ≤ ady := by dsimp [ady]; split <;> omega
  have adz_nonneg : 0 ≤ adz := by dsimp [adz]; split <;> omega
  have hdx_sq : adx * adx = dx * dx := by
    dsimp [adx]; split
    · rfl
    · simp [Int.neg_mul, Int.mul_neg]
  have hdy_sq : ady * ady = dy * dy := by
    dsimp [ady]; split
    · rfl
    · simp [Int.neg_mul, Int.mul_neg]
  have hdz_sq : adz * adz = dz * dz := by
    dsimp [adz]; split
    · rfl
    · simp [Int.neg_mul, Int.mul_neg]
  have hax : -(adx + eps) ≤ x ∧ x ≤ adx + eps := by dsimp [adx]; split <;> omega
  have hay : -(ady + eps) ≤ y ∧ y ≤ ady + eps := by dsimp [ady]; split <;> omega
  have haz : -(adz + eps) ≤ z ∧ z ≤ adz + eps := by dsimp [adz]; split <;> omega
  have hxsq : x * x ≤ (adx + eps) * (adx + eps) := abs_sq_le_of_le x (adx + eps) hax.1 hax.2
  have hysq : y * y ≤ (ady + eps) * (ady + eps) := abs_sq_le_of_le y (ady + eps) hay.1 hay.2
  have hzsq : z * z ≤ (adz + eps) * (adz + eps) := abs_sq_le_of_le z (adz + eps) haz.1 haz.2
  have hcs : (adx + ady + adz) * (adx + ady + adz) ≤ 3 * (adx * adx + ady * ady + adz * adz) := by
    have p1 : 0 ≤ (adx - ady) * (adx - ady) := int_sq_nonneg _
    have p2 : 0 ≤ (ady - adz) * (ady - adz) := int_sq_nonneg _
    have p3 : 0 ≤ (adz - adx) * (adz - adx) := int_sq_nonneg _
    have hid : 3 * (adx * adx + ady * ady + adz * adz) - (adx + ady + adz) * (adx + ady + adz) =
        (adx - ady) * (adx - ady) + (ady - adz) * (ady - adz) + (adz - adx) * (adz - adx) := by
      simp only [Int.mul_add, Int.add_mul, Int.sub_mul, Int.mul_sub]
      rw [Int.mul_comm ady adx, Int.mul_comm adz ady, Int.mul_comm adz adx]
      omega
    omega
  have hsum_abs_sq : (adx + ady + adz) * (adx + ady + adz) ≤ (2 * R) * (2 * R) := by
    have h4R2 : 3 * (adx * adx + ady * ady + adz * adz) ≤ 4 * (R * R) := by
      have hr2 : 0 ≤ R * R := int_sq_nonneg R
      rw [hdx_sq, hdy_sq, hdz_sq]
      omega
    have h2R2 : (2 * R) * (2 * R) = 4 * (R * R) := by
      calc (2 * R) * (2 * R) = 2 * (R * (2 * R)) := Int.mul_assoc 2 R (2 * R)
        _ = 2 * ((2 * R) * R) := by rw [Int.mul_comm R (2 * R)]
        _ = 2 * (2 * (R * R)) := by rw [Int.mul_assoc 2 R R]
        _ = 4 * (R * R) := by omega
    omega
  have hsum_abs_le : adx + ady + adz ≤ 2 * R :=
    sum_abs_le_two_R adx ady adz R adx_nonneg ady_nonneg adz_nonneg hR hsum_abs_sq
  have hlin : (adx + eps) * (adx + eps) + (ady + eps) * (ady + eps) + (adz + eps) * (adz + eps) =
      adx * adx + ady * ady + adz * adz + 2 * eps * (adx + ady + adz) + 3 * (eps * eps) := by
    simp only [Int.mul_add, Int.add_mul]
    rw [Int.mul_comm adx eps, Int.mul_comm ady eps, Int.mul_comm adz eps]
    rw [Int.mul_assoc 2 eps adx, Int.mul_assoc 2 eps ady, Int.mul_assoc 2 eps adz]
    omega
  have heps_prod : 2 * eps * (adx + ady + adz) ≤ 2 * eps * (2 * R) := by
    have hdiff : 0 ≤ 2 * eps * ((2 * R) - (adx + ady + adz)) :=
      Int.mul_nonneg (by omega) (by omega)
    rw [Int.mul_sub] at hdiff
    omega
  have hrhs : (R + 2 * eps) * (R + 2 * eps) = R * R + 4 * (eps * R) + 4 * (eps * eps) := by
    simp only [Int.mul_add, Int.add_mul]
    have hc : R * (2 * eps) = 2 * (eps * R) := by
      rw [Int.mul_comm R (2 * eps), Int.mul_assoc]
    have h2c : (2 * eps) * R = 2 * (eps * R) := Int.mul_assoc 2 eps R
    have h4e : (2 * eps) * (2 * eps) = 4 * (eps * eps) := by
      calc (2 * eps) * (2 * eps) = 2 * (eps * (2 * eps)) := Int.mul_assoc 2 eps (2 * eps)
        _ = 2 * ((2 * eps) * eps) := by rw [Int.mul_comm eps (2 * eps)]
        _ = 2 * (2 * (eps * eps)) := by rw [Int.mul_assoc 2 eps eps]
        _ = 4 * (eps * eps) := by omega
    rw [hc, h2c, h4e]
    omega
  have heps4 : 2 * eps * (2 * R) = 4 * (eps * R) := by
    calc 2 * eps * (2 * R) = 2 * (eps * (2 * R)) := Int.mul_assoc 2 eps (2 * R)
      _ = 2 * ((2 * R) * eps) := by rw [Int.mul_comm eps (2 * R)]
      _ = 2 * (2 * (R * eps)) := by rw [Int.mul_assoc 2 R eps]
      _ = 4 * (R * eps) := by omega
      _ = 4 * (eps * R) := by rw [Int.mul_comm R eps]
  have heps2_nonneg : 0 ≤ eps * eps := int_sq_nonneg eps
  rw [hdx_sq, hdy_sq, hdz_sq] at hlin
  omega

/-- Theorem 1: Padded FP32 pre-filtering produces ZERO false negatives.
    Any pair whose shifted FP32 norm exceeds `(R + 2 * eps)` strictly exceeds `R` in exact FP64. -/
theorem fp32_prefilter_no_false_negatives
    (dx dy dz dx_f dy_f dz_f R eps : Int)
    (hR : 0 ≤ R) (heps : 0 ≤ eps)
    (hx : -eps ≤ dx_f - dx) (hx' : dx_f - dx ≤ eps)
    (hy : -eps ≤ dy_f - dy) (hy' : dy_f - dy ≤ eps)
    (hz : -eps ≤ dz_f - dz) (hz' : dz_f - dz ≤ eps)
    (hprune : (R + 2 * eps) * (R + 2 * eps) < dx_f * dx_f + dy_f * dy_f + dz_f * dz_f) :
    R * R < dx * dx + dy * dy + dz * dz := by
  exact Classical.byContradiction fun hnot => by
    have hle : dx * dx + dy * dy + dz * dz ≤ R * R := by omega
    have hup := triangle_3d_sq_upper dx_f dy_f dz_f dx dy dz eps heps hx hx' hy hy' hz hz' R hR hle
    omega

/-- Theorem 2: Padded FP32 Zone-2 interior bounds imply exact FP64 Zone-2 containment. -/
theorem fp32_zone2_interior_sound
    (dx dy dz dx_f dy_f dz_f z1_lim z2_hi eps : Int)
    (hz1 : 0 ≤ z1_lim) (heps : 0 ≤ eps)
    (hz2_eps : 2 * eps + 1 ≤ z2_hi)
    (hx : -eps ≤ dx - dx_f) (hx' : dx - dx_f ≤ eps)
    (hy : -eps ≤ dy - dy_f) (hy' : dy - dy_f ≤ eps)
    (hz : -eps ≤ dz - dz_f) (hz' : dz - dz_f ≤ eps)
    (hlo : (z1_lim + 2 * eps) * (z1_lim + 2 * eps) < dx_f * dx_f + dy_f * dy_f + dz_f * dz_f)
    (hhi : dx_f * dx_f + dy_f * dy_f + dz_f * dz_f ≤ (z2_hi - 2 * eps - 1) * (z2_hi - 2 * eps - 1)) :
    z1_lim * z1_lim < dx * dx + dy * dy + dz * dz ∧
    dx * dx + dy * dy + dz * dz < z2_hi * z2_hi := by
  constructor
  · exact fp32_prefilter_no_false_negatives dx dy dz dx_f dy_f dz_f z1_lim eps hz1 heps
      (by omega) (by omega) (by omega) (by omega) (by omega) (by omega) hlo
  · have hup := triangle_3d_sq_upper dx dy dz dx_f dy_f dz_f eps heps hx hx' hy hy' hz hz'
      (z2_hi - 2 * eps - 1) (by omega) hhi
    have hid : z2_hi - 2 * eps - 1 + 2 * eps = z2_hi - 1 := by omega
    rw [hid] at hup
    have hstep : (z2_hi - 1) * (z2_hi - 1) < z2_hi * z2_hi := by
      have hpos : 0 < z2_hi := by omega
      simp only [Int.sub_mul, Int.mul_sub]
      omega
    omega

/-- Range sum over `[lo, lo + len)`. -/
def rangeSum (f : Nat → Int) (lo : Nat) : Nat → Int
  | 0 => 0
  | n + 1 => rangeSum f lo n + f (lo + n)

theorem rangeSum_split (f : Nat → Int) (lo a b : Nat) :
    rangeSum f lo (a + b) = rangeSum f lo a + rangeSum f (lo + a) b := by
  induction b with
  | zero =>
    simp [rangeSum]
  | succ k ih =>
    have hassoc : a + (k + 1) = (a + k) + 1 := by omega
    rw [hassoc]
    simp only [rangeSum, ih]
    have hidx : lo + (a + k) = lo + a + k := by omega
    rw [hidx]
    omega

/-- Theorem 3: Contiguous VRAM-bounded chunking over independent environments preserves exact totals. -/
theorem chunked_csr_partition_exact (f : Nat → Int) (k n : Nat) (hk : k ≤ n) :
    rangeSum f 0 n = rangeSum f 0 k + rangeSum f k (n - k) := by
  have hsum : n = k + (n - k) := by omega
  calc rangeSum f 0 n = rangeSum f 0 (k + (n - k)) := congrArg (rangeSum f 0) hsum
    _ = rangeSum f 0 k + rangeSum f (0 + k) (n - k) := rangeSum_split f 0 k (n - k)
    _ = rangeSum f 0 k + rangeSum f k (n - k) := by rw [Nat.zero_add]

/-- Theorem 4: Unit multiplicity elision (`mult = 1` when `skip_sort = true`). -/
theorem unit_mult_elision_exact (v : Int) : 1 * v = v :=
  Int.one_mul v

end PhagenGpuCsrChunked
