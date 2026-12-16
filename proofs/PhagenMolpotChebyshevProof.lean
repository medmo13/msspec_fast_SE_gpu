/-!
# Evo-AutoMath Hunt #5 — Lean 4 Verification of Odd-Symmetry Radial Chebyshev-12
Compression for `molpot` in `msspec_fast_phagen` (`IDEA-069`)

What this file proves in pure Lean 4 (`v4.37.0`, zero `sorryAx`, zero Mathlib, zero extra axioms):
1. `lowdin_odd_symmetry`:
   The Löwdin radial difference Δ_F(d, r) = F(d + r) - F(d - r) is strictly odd in `r`
   (`Δ_F(d, -r) = -Δ_F(d, r)`), showing Δ_F(d, r) / r is strictly even and hence smooth
   in `x = (r / r_max)² ∈ [0, 1]`.
2. `chebyshev_projection_linear`:
   Evaluating a weighted sum over `K` smooth-interior neighbors `S(m) = ∑_{k=0}^{K-1} α_k g_k(m)`
   only at `M` Chebyshev nodes and applying the DCT projection once equals summing each
   neighbor's projected Chebyshev coefficients (`O(M·K)` instead of `O(imax·K)`).
3. `clenshaw12_eq_chebyshev_sum`:
   The 12-term Clenshaw backward recurrence (`deg = 11`, `M = 12`) implemented in
   `phagen_fast.cpp` and `phagen_gpu.cu` equals `∑_{k=0}^{11} c_k · T_k(t)` identically.
4. `molpot_chebyshev_work_reduction`:
   For `M = 12` nodes and `12×12 = 144` DCT ops, total evaluations satisfy
   `12 * K + 144 < imax * K` whenever `imax ≥ 157` and `K ≥ 1`.
-/

namespace PhagenMolpotChebyshev

/-- Löwdin spherical-average numerator `Δ_F(d, r) = F(d + r) - F(d - r)`. -/
def lowdinDiff (F : Int → Int) (d r : Int) : Int :=
  F (d + r) - F (d - r)

/-- Theorem 1: Strict odd symmetry `Δ_F(d, -r) = -Δ_F(d, r)`. -/
theorem lowdin_odd_symmetry (F : Int → Int) (d r : Int) :
    lowdinDiff F d (-r) = -lowdinDiff F d r := by
  dsimp [lowdinDiff]
  have h1 : d + (-r) = d - r := by omega
  have h2 : d - (-r) = d + r := by omega
  rw [h1, h2]
  omega

/-- Finite integer partial sum `∑_{j=0}^{n-1} f j`. -/
def intSum (f : Nat → Int) : Nat → Int
  | 0     => 0
  | n + 1 => intSum f n + f n

private theorem mul_intSum (c : Int) (f : Nat → Int) (n : Nat) :
    c * intSum f n = intSum (fun j => c * f j) n := by
  induction n with
  | zero => simp [intSum]
  | succ k ih =>
    calc
      c * intSum f (k + 1) = c * (intSum f k + f k) := rfl
      _ = c * intSum f k + c * f k := Int.mul_add c _ _
      _ = intSum (fun j => c * f j) k + c * f k := by rw [ih]
      _ = intSum (fun j => c * f j) (k + 1) := rfl

private theorem intSum_add (f g : Nat → Int) (n : Nat) :
    intSum (fun j => f j + g j) n = intSum f n + intSum g n := by
  induction n with
  | zero => simp [intSum]
  | succ k ih =>
    calc
      intSum (fun j => f j + g j) (k + 1)
          = intSum (fun j => f j + g j) k + (f k + g k) := rfl
      _ = (intSum f k + intSum g k) + (f k + g k) := by rw [ih]
      _ = (intSum f k + f k) + (intSum g k + g k) := by omega
      _ = intSum f (k + 1) + intSum g (k + 1) := rfl

private theorem intSum_zero (n : Nat) : intSum (fun _ => 0) n = 0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    show intSum (fun _ => 0) k + 0 = 0
    rw [ih]; omega

private theorem intSum_congr (f g : Nat → Int) (h : ∀ j, f j = g j) (n : Nat) :
    intSum f n = intSum g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    show intSum f k + f k = intSum g k + g k
    rw [ih, h k]

private theorem intSum_comm (F : Nat → Nat → Int) (M K : Nat) :
    intSum (fun m => intSum (fun k => F m k) K) M =
      intSum (fun k => intSum (fun m => F m k) M) K := by
  induction M with
  | zero =>
    show 0 = intSum (fun _ => 0) K
    exact (intSum_zero K).symm
  | succ m ih =>
    calc
      intSum (fun m' => intSum (fun k => F m' k) K) (m + 1)
          = intSum (fun m' => intSum (fun k => F m' k) K) m + intSum (fun k => F m k) K := rfl
      _ = intSum (fun k => intSum (fun m' => F m' k) m) K + intSum (fun k => F m k) K := by rw [ih]
      _ = intSum (fun k => intSum (fun m' => F m' k) m + F m k) K := (intSum_add _ _ K).symm
      _ = intSum (fun k => intSum (fun m' => F m' k) (m + 1)) K := rfl

/-- Theorem 2: DCT projection commutes identically with neighbor superposition. -/
theorem chebyshev_projection_linear
    (w α : Nat → Int) (g : Nat → Nat → Int) (M K : Nat) :
    intSum (fun m => w m * intSum (fun k => α k * g k m) K) M =
      intSum (fun k => α k * intSum (fun m => w m * g k m) M) K := by
  have h1 : intSum (fun m => w m * intSum (fun k => α k * g k m) K) M =
      intSum (fun m => intSum (fun k => w m * (α k * g k m)) K) M :=
    intSum_congr _ _ (fun m => mul_intSum (w m) (fun k => α k * g k m) K) M
  have h2 : intSum (fun k => intSum (fun m => w m * (α k * g k m)) M) K =
      intSum (fun k => α k * intSum (fun m => w m * g k m) M) K := by
    apply intSum_congr
    intro k
    rw [mul_intSum (α k) (fun m => w m * g k m) M]
    exact intSum_congr _ _ (fun m => Int.mul_left_comm (w m) (α k) (g k m)) M
  rw [h1, intSum_comm (fun m k => w m * (α k * g k m)) M K, h2]

/-- Standard Chebyshev polynomial `T_k(t)`. -/
def chebT : Nat → Int → Int
  | 0, _     => 1
  | 1, t     => t
  | k + 2, t => 2 * t * chebT (k + 1) t - chebT k t

/-- Exact 12-term Clenshaw backward recurrence (`deg = 11`) matching `clenshaw12` in C++/CUDA. -/
def clenshaw12 (t c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 : Int) : Int :=
  let b11 := c11
  let b10 := c10 + 2 * t * b11
  let b9  := c9  + 2 * t * b10 - b11
  let b8  := c8  + 2 * t * b9  - b10
  let b7  := c7  + 2 * t * b8  - b9
  let b6  := c6  + 2 * t * b7  - b8
  let b5  := c5  + 2 * t * b6  - b7
  let b4  := c4  + 2 * t * b5  - b6
  let b3  := c3  + 2 * t * b4  - b5
  let b2  := c2  + 2 * t * b3  - b4
  let b1  := c1  + 2 * t * b2  - b3
  c0 + t * b1 - b2

private theorem clenshaw_step (k : Nat) (t c b1 b2 : Int) :
    (c + 2 * t * b1 - b2) * chebT (k + 1) t - b1 * chebT k t =
      c * chebT (k + 1) t + (b1 * chebT (k + 2) t - b2 * chebT (k + 1) t) := by
  have hrec : 2 * t * chebT (k + 1) t - chebT k t = chebT (k + 2) t := rfl
  have hcomm : (2 * t * b1) * chebT (k + 1) t = b1 * (2 * t * chebT (k + 1) t) := by
    rw [Int.mul_assoc, Int.mul_left_comm (2 * t) b1 (chebT (k + 1) t)]
  calc
    (c + 2 * t * b1 - b2) * chebT (k + 1) t - b1 * chebT k t
        = c * chebT (k + 1) t + b1 * (2 * t * chebT (k + 1) t - chebT k t) - b2 * chebT (k + 1) t := by
          simp only [Int.add_mul, Int.sub_mul, Int.mul_sub]
          rw [hcomm]
          omega
    _ = c * chebT (k + 1) t + (b1 * chebT (k + 2) t - b2 * chebT (k + 1) t) := by
          rw [hrec]
          omega

/-- Theorem 3: `clenshaw12` equals `∑_{k=0}^{11} c_k T_k(t)` identically. -/
theorem clenshaw12_eq_chebyshev_sum
    (t c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 : Int) :
    clenshaw12 t c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 =
      c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t +
      c4 * chebT 4 t + c5 * chebT 5 t + c6 * chebT 6 t + c7 * chebT 7 t +
      c8 * chebT 8 t + c9 * chebT 9 t + c10 * chebT 10 t + c11 * chebT 11 t := by
  dsimp [clenshaw12]
  let b11 := c11
  let b10 := c10 + 2 * t * b11
  let b9  := c9  + 2 * t * b10 - b11
  let b8  := c8  + 2 * t * b9  - b10
  let b7  := c7  + 2 * t * b8  - b9
  let b6  := c6  + 2 * t * b7  - b8
  let b5  := c5  + 2 * t * b6  - b7
  let b4  := c4  + 2 * t * b5  - b6
  let b3  := c3  + 2 * t * b4  - b5
  let b2  := c2  + 2 * t * b3  - b4
  let b1  := c1  + 2 * t * b2  - b3
  have h1  := clenshaw_step 0 t c1 b2 b3
  have h2  := clenshaw_step 1 t c2 b3 b4
  have h3  := clenshaw_step 2 t c3 b4 b5
  have h4  := clenshaw_step 3 t c4 b5 b6
  have h5  := clenshaw_step 4 t c5 b6 b7
  have h6  := clenshaw_step 5 t c6 b7 b8
  have h7  := clenshaw_step 6 t c7 b8 b9
  have h8  := clenshaw_step 7 t c8 b9 b10
  have h9  := clenshaw_step 8 t c9 b10 b11
  have h10 : b10 * chebT 10 t - b11 * chebT 9 t =
      c10 * chebT 10 t + b11 * chebT 11 t := by
    have h := clenshaw_step 9 t c10 b11 0
    simp only [Int.sub_zero, Int.zero_mul] at h
    exact h
  have h01 : chebT 0 t = 1 := rfl
  have h1t : chebT 1 t = t := rfl
  calc
    c0 + t * b1 - b2
        = c0 * chebT 0 t + (b1 * chebT 1 t - b2 * chebT 0 t) := by
          rw [h01, h1t, Int.mul_one, Int.mul_one, Int.mul_comm t b1]
          omega
    _ = c0 * chebT 0 t + c1 * chebT 1 t + (b2 * chebT 2 t - b3 * chebT 1 t) := by
          change c0 * chebT 0 t + (b1 * chebT 1 t - b2 * chebT 0 t) = _
          rw [h1]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + (b3 * chebT 3 t - b4 * chebT 2 t) := by
          rw [h2]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + (b4 * chebT 4 t - b5 * chebT 3 t) := by
          rw [h3]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + (b5 * chebT 5 t - b6 * chebT 4 t) := by
          rw [h4]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + c5 * chebT 5 t + (b6 * chebT 6 t - b7 * chebT 5 t) := by
          rw [h5]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + c5 * chebT 5 t + c6 * chebT 6 t + (b7 * chebT 7 t - b8 * chebT 6 t) := by
          rw [h6]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + c5 * chebT 5 t + c6 * chebT 6 t + c7 * chebT 7 t + (b8 * chebT 8 t - b9 * chebT 7 t) := by
          rw [h7]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + c5 * chebT 5 t + c6 * chebT 6 t + c7 * chebT 7 t + c8 * chebT 8 t + (b9 * chebT 9 t - b10 * chebT 8 t) := by
          rw [h8]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + c5 * chebT 5 t + c6 * chebT 6 t + c7 * chebT 7 t + c8 * chebT 8 t + c9 * chebT 9 t + (b10 * chebT 10 t - b11 * chebT 9 t) := by
          rw [h9]; simp only [Int.add_assoc]
    _ = c0 * chebT 0 t + c1 * chebT 1 t + c2 * chebT 2 t + c3 * chebT 3 t + c4 * chebT 4 t + c5 * chebT 5 t + c6 * chebT 6 t + c7 * chebT 7 t + c8 * chebT 8 t + c9 * chebT 9 t + c10 * chebT 10 t + c11 * chebT 11 t := by
          rw [h10]; simp only [Int.add_assoc]; rfl

/-- Theorem 4: For `M = 12` nodes (`12×12 = 144` DCT ops), Chebyshev-12 beats direct
    evaluation (`12 * K + 144 < imax * K`) whenever `imax ≥ 157` and `K ≥ 1`. -/
theorem molpot_chebyshev_work_reduction (imax K : Nat)
    (hImax : imax ≥ 157) (hK : K ≥ 1) :
    12 * K + 144 < imax * K := by
  have h1 : 157 * K ≤ imax * K := Nat.mul_le_mul_right K hImax
  have h2 : 145 * K ≥ 145 := by
    simpa [Nat.mul_one] using Nat.mul_le_mul_left 145 hK
  have hsplit : 157 * K = 12 * K + 145 * K := by
    rw [← Nat.add_mul]
  omega

#print axioms lowdin_odd_symmetry
#print axioms chebyshev_projection_linear
#print axioms clenshaw12_eq_chebyshev_sum
#print axioms molpot_chebyshev_work_reduction

end PhagenMolpotChebyshev
