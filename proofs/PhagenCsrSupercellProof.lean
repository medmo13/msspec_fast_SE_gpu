/-!
# Evo-AutoMath Hunt #9 — Lean 4 Verification of 3-Level `SuperCell` Multipole Tree,
`sqrt`-Free Squared-MAC Filter, AVX2 `scan_fine_cell` Partition & Species-Cached `io_plot` (`IDEA-078`)

What this file proves in pure Lean 4 (zero `sorryAx`, zero Mathlib, zero extra axioms):
1. `supercell_aabb_encloses_children`:
   For any 3D enclosing bounding box (`s_lo ≤ c_lo ≤ c_hi ≤ s_hi` along each axis),
   the squared min distance satisfies `minDistSq3(p, super) ≤ minDistSq3(p, child)`
   and the squared max distance satisfies `maxDistSq3(p, child) ≤ maxDistSq3(p, super)`,
   certifying both early outer pruning and Zone-2 acceptance at the `SuperCell` level.
2. `squared_mac_threshold_sound`:
   Over `Nat`, checking `Rmin2 ≤ R2` with `rho^2 * theta_num^2 ≤ Rmin2 * theta_den^2`
   and `Q_abs * rho^3 ≤ Rmin2 * Rmin2 * eps_scale` proves both the geometric opening
   criterion `rho * theta_num ≤ R * theta_den` and octupole bound `Q_abs * rho^3 ≤ R2^2 * eps_scale`
   for all `R2 ≥ Rmin2` without evaluating `sqrt` on rejected nodes.
3. `simd_zone2_partition_exact`:
   Partitioning a 4-lane sum into all-outside (`mask = 0`), all-Zone-2, and mixed lanes
   is identically equal to the unmasked lane sum.
4. `species_rad_cache_work_reduction`:
   Pre-formatting `sp.rad` strings once per species (`S * K`) strictly beats per-center
   formatting (`N * K`) whenever `S < N` and `K ≥ 1`.
-/

namespace PhagenCsrSupercell

/-- 1D distance from point `x` to interval `[lo, hi]`. -/
def dist1d (x lo hi : Int) : Int :=
  if x < lo then lo - x else if hi < x then x - hi else 0

theorem dist1d_nonneg (x lo hi : Int) : 0 ≤ dist1d x lo hi := by
  dsimp [dist1d]
  split
  · omega
  · split <;> omega

theorem dist1d_mono (x slo clo chi shi : Int)
    (hs1 : slo ≤ clo) (hc : clo ≤ chi) (hs2 : chi ≤ shi) :
    dist1d x slo shi ≤ dist1d x clo chi := by
  dsimp [dist1d]
  by_cases h1 : x < slo
  · have h2 : x < clo := by omega
    simp only [h1, h2, ↓reduceIte]
    omega
  · by_cases h3 : shi < x
    · have h4 : ¬ (x < clo) := by omega
      have h5 : chi < x := by omega
      simp only [h1, h3, h4, h5, ↓reduceIte]
      omega
    · simp only [h1, h3, ↓reduceIte]
      split
      · omega
      · split <;> omega

/-- 1D max distance from point `x` to interval `[lo, hi]`. -/
def maxDist1d (x lo hi : Int) : Int :=
  if x - lo ≤ hi - x then hi - x else x - lo

theorem maxDist1d_nonneg (x lo hi : Int) (hle : lo ≤ hi) :
    0 ≤ maxDist1d x lo hi := by
  dsimp [maxDist1d]
  split <;> omega

theorem maxDist1d_mono (x slo clo chi shi : Int)
    (hs1 : slo ≤ clo) (_hc : clo ≤ chi) (hs2 : chi ≤ shi) :
    maxDist1d x clo chi ≤ maxDist1d x slo shi := by
  dsimp [maxDist1d]
  split <;> split <;> omega

private theorem sq_mono_int (a b : Int) (ha : 0 ≤ a) (hab : a ≤ b) :
    a * a ≤ b * b := by
  have hb : 0 ≤ b := by omega
  have hdiff1 : 0 ≤ b - a := by omega
  have hdiff2 : 0 ≤ b + a := by omega
  have hid : b * b - a * a = (b - a) * (b + a) := by
    calc
      b * b - a * a = b * b + (b * a - a * b) - a * a := by rw [Int.mul_comm b a]; omega
      _ = b * (b + a) - a * (b + a) := by rw [Int.mul_add, Int.mul_add]; omega
      _ = (b - a) * (b + a) := by rw [Int.sub_mul]
  have hprod : 0 ≤ (b - a) * (b + a) := Int.mul_nonneg hdiff1 hdiff2
  omega

/-- 3D AABB squared minimum distance. -/
def minDistSq3 (px py pz lx hx ly hy lz hz : Int) : Int :=
  let qx := dist1d px lx hx
  let qy := dist1d py ly hy
  let qz := dist1d pz lz hz
  qx * qx + qy * qy + qz * qz

/-- 3D AABB squared maximum distance. -/
def maxDistSq3 (px py pz lx hx ly hy lz hz : Int) : Int :=
  let mx := maxDist1d px lx hx
  let my := maxDist1d py ly hy
  let mz := maxDist1d pz lz hz
  mx * mx + my * my + mz * mz

/-- Theorem 1: 3D SuperCell AABB monotonicity for min and max squared distances. -/
theorem supercell_aabb_encloses_children
    (px py pz slx clx chx shx sly cly chy shy slz clz chz shz : Int)
    (hx1 : slx ≤ clx) (hx2 : clx ≤ chx) (hx3 : chx ≤ shx)
    (hy1 : sly ≤ cly) (hy2 : cly ≤ chy) (hy3 : chy ≤ shy)
    (hz1 : slz ≤ clz) (hz2 : clz ≤ chz) (hz3 : chz ≤ shz) :
    minDistSq3 px py pz slx shx sly shy slz shz ≤ minDistSq3 px py pz clx chx cly chy clz chz ∧
    maxDistSq3 px py pz clx chx cly chy clz chz ≤ maxDistSq3 px py pz slx shx sly shy slz shz := by
  have hx_min := sq_mono_int (dist1d px slx shx) (dist1d px clx chx)
    (dist1d_nonneg _ _ _) (dist1d_mono px slx clx chx shx hx1 hx2 hx3)
  have hy_min := sq_mono_int (dist1d py sly shy) (dist1d py cly chy)
    (dist1d_nonneg _ _ _) (dist1d_mono py sly cly chy shy hy1 hy2 hy3)
  have hz_min := sq_mono_int (dist1d pz slz shz) (dist1d pz clz chz)
    (dist1d_nonneg _ _ _) (dist1d_mono pz slz clz chz shz hz1 hz2 hz3)
  have hx_max := sq_mono_int (maxDist1d px clx chx) (maxDist1d px slx shx)
    (maxDist1d_nonneg _ _ _ hx2) (maxDist1d_mono px slx clx chx shx hx1 hx2 hx3)
  have hy_max := sq_mono_int (maxDist1d py cly chy) (maxDist1d py sly shy)
    (maxDist1d_nonneg _ _ _ hy2) (maxDist1d_mono py sly cly chy shy hy1 hy2 hy3)
  have hz_max := sq_mono_int (maxDist1d pz clz chz) (maxDist1d pz slz shz)
    (maxDist1d_nonneg _ _ _ hz2) (maxDist1d_mono pz slz clz chz shz hz1 hz2 hz3)
  dsimp [minDistSq3, maxDistSq3]
  constructor <;> omega

/-- Theorem 2: Precomputing `Rmin2` guarantees both opening-angle (`rho/R <= theta_num/theta_den`)
    and octupole MAC bounds for every `R2 >= Rmin2` without evaluating `sqrt` on rejects. -/
theorem squared_mac_threshold_sound
    (R2 Rmin2 rho theta_num theta_den Q_abs eps_scale : Nat)
    (hge : Rmin2 ≤ R2)
    (hgeo : rho * rho * (theta_num * theta_num) ≤ Rmin2 * (theta_den * theta_den))
    (hoct : Q_abs * (rho * rho * rho) ≤ Rmin2 * Rmin2 * eps_scale) :
    rho * rho * (theta_num * theta_num) ≤ R2 * (theta_den * theta_den) ∧
    Q_abs * (rho * rho * rho) ≤ R2 * R2 * eps_scale := by
  have h1 : Rmin2 * (theta_den * theta_den) ≤ R2 * (theta_den * theta_den) :=
    Nat.mul_le_mul_right _ hge
  have hR2sq : Rmin2 * Rmin2 ≤ R2 * R2 := Nat.mul_le_mul hge hge
  have h2 : Rmin2 * Rmin2 * eps_scale ≤ R2 * R2 * eps_scale :=
    Nat.mul_le_mul_right _ hR2sq
  exact ⟨Nat.le_trans hgeo h1, Nat.le_trans hoct h2⟩

/-- 4-lane masked vs specialized SIMD partition sum over integers. -/
def masked4 (inMask : Nat → Bool) (term : Nat → Int) : Int :=
  (if inMask 0 then term 0 else 0) +
  (if inMask 1 then term 1 else 0) +
  (if inMask 2 then term 2 else 0) +
  (if inMask 3 then term 3 else 0)

def simd4Partition (inMask z2Mask : Nat → Bool) (term : Nat → Int) : Int :=
  if ¬ (inMask 0 || inMask 1 || inMask 2 || inMask 3) then 0
  else if (inMask 0 && z2Mask 0) && (inMask 1 && z2Mask 1) &&
          (inMask 2 && z2Mask 2) && (inMask 3 && z2Mask 3) then
    term 0 + term 1 + term 2 + term 3
  else masked4 inMask term

/-- Theorem 3: Exactness of 3-way SIMD Zone-2 lane specialization (`all-out`, `all-Z2`, `mixed`). -/
theorem simd_zone2_partition_exact (inMask z2Mask : Nat → Bool) (term : Nat → Int) :
    simd4Partition inMask z2Mask term = masked4 inMask term := by
  dsimp [simd4Partition, masked4]
  cases h0 : inMask 0 <;> cases h1 : inMask 1 <;> cases h2 : inMask 2 <;> cases h3 : inMask 3 <;>
  cases z0 : z2Mask 0 <;> cases z1 : z2Mask 1 <;> cases z2 : z2Mask 2 <;> cases z3 : z2Mask 3 <;>
  simp

/-- Theorem 4: Pre-formatting `sp.rad` strings per species strictly reduces formatting work. -/
theorem species_rad_cache_work_reduction (S N K : Nat) (hSN : S < N) (hK : 1 ≤ K) :
    S * K < N * K := by
  exact Nat.mul_lt_mul_of_pos_right hSN hK

#print axioms supercell_aabb_encloses_children
#print axioms squared_mac_threshold_sound
#print axioms simd_zone2_partition_exact
#print axioms species_rad_cache_work_reduction

end PhagenCsrSupercell
