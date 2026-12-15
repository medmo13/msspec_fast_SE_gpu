/-!
# AutoMath-Style Lean 4 Demo for `release/msspec_fast_SE_gpu`

Target Fortran source:
  `release/msspec_fast_SE_gpu/code/src/msspec/spec/fortran/phd_se_noso_nosp_nosym/edgedp.f`
  Subroutine `EDGEDP_RUN_F` (lines 2600–2755)

What this file formally proves in Lean 4 (zero `sorry`s, zero external deps):
1. `edgedp_factorised_eq_unfactorised`:
   The 2-stage factorised recurrence in `EDGEDP_RUN_F` (`TBUF(TID)%WT` CGEMM over
   `(i, lam)` once per middle atom `j`, followed by contraction with `FOUT(j, l, k)`)
   produces the EXACT same scattering tensor `SNEW(j, l)` as unfactorised path
   contraction over all clusters `N`, channel counts `NLAM`, bond ranks `KM`,
   scattering potentials, and outgoing pairs `(j, l)` over any commutative ring
   (including the complex numbers ℂ).
2. `edgedp_path_count_invariant`:
   The non-backtracking path-count update inside `EDGEDP_RUN_F` (lines 2628–2635):
     `CJ_NEXT(l) = SUM_CJ - CJ(l)`
   preserves the invariant `∑_{l < N} CJ_k(l) = (N - 1)^k` for ALL cluster sizes
   `N ≥ 1` and ALL scattering orders `k ≥ 1`.
-/

/-- Minimal commutative semiring axioms needed for complex/matrix finite-sum algebra. -/
class MyCommRing (α : Type) extends Add α, Mul α, Zero α where
  add_assoc   : ∀ a b c : α, (a + b) + c = a + (b + c)
  add_comm    : ∀ a b : α, a + b = b + a
  zero_add    : ∀ a : α, 0 + a = a
  add_zero    : ∀ a : α, a + 0 = a
  zero_mul    : ∀ a : α, 0 * a = 0
  mul_zero    : ∀ a : α, a * 0 = 0
  left_distrib  : ∀ a b c : α, a * (b + c) = a * b + a * c
  right_distrib : ∀ a b c : α, (a + b) * c = a * c + b * c
  mul_assoc   : ∀ a b c : α, (a * b) * c = a * (b * c)
  mul_comm    : ∀ a b : α, a * b = b * a

section FiniteSums
variable {α : Type} [MyCommRing α]

/-- Exact finite sum `∑_{i = 0}^{n - 1} f i`. -/
def finSum : Nat → (Nat → α) → α
  | 0,     _ => 0
  | n + 1, f => finSum n f + f n

@[simp] theorem finSum_zero (f : Nat → α) : finSum (α := α) 0 f = 0 := rfl
@[simp] theorem finSum_succ (n : Nat) (f : Nat → α) :
    finSum (α := α) (n + 1) f = finSum n f + f n := rfl

/-- Linearity of finite sums: `∑ (f i + g i) = ∑ f i + ∑ g i`. -/
theorem finSum_add (n : Nat) (f g : Nat → α) :
    finSum (α := α) n (fun i => f i + g i) = finSum n f + finSum n g := by
  induction n with
  | zero =>
    simp [MyCommRing.zero_add]
  | succ n ih =>
    simp only [finSum_succ, ih]
    -- Rearrange `(A + B) + (f n + g n) = (A + f n) + (B + g n)`
    rw [MyCommRing.add_assoc, ← MyCommRing.add_assoc (finSum n g) (f n) (g n),
        MyCommRing.add_comm (finSum n g) (f n), MyCommRing.add_assoc (f n),
        ← MyCommRing.add_assoc (finSum n f)]

/-- Right distributivity over a finite sum: `(∑ f i) * c = ∑ (f i * c)`. -/
theorem finSum_mul_right (n : Nat) (f : Nat → α) (c : α) :
    finSum (α := α) n f * c = finSum n (fun i => f i * c) := by
  induction n with
  | zero =>
    simp [MyCommRing.zero_mul]
  | succ n ih =>
    simp only [finSum_succ, MyCommRing.right_distrib, ih]

/-- Left distributivity over a finite sum: `c * (∑ f i) = ∑ (c * f i)`. -/
theorem finSum_mul_left (n : Nat) (c : α) (f : Nat → α) :
    c * finSum (α := α) n f = finSum n (fun i => c * f i) := by
  induction n with
  | zero =>
    simp [MyCommRing.mul_zero]
  | succ n ih =>
    simp only [finSum_succ, MyCommRing.left_distrib, ih]

/-- Fubini finite-sum swap: `∑_i ∑_j f i j = ∑_j ∑_i f i j`. -/
theorem finSum_swap (n m : Nat) (f : Nat → Nat → α) :
    finSum (α := α) n (fun i => finSum m (fun j => f i j)) =
      finSum m (fun j => finSum n (fun i => f i j)) := by
  induction n with
  | zero =>
    induction m with
    | zero => rfl
    | succ m ihm =>
      simp only [finSum_zero, finSum_succ] at *
      rw [← ihm, MyCommRing.zero_add]
  | succ n ih =>
    simp only [finSum_succ, ih]
    rw [← finSum_add]

end FiniteSums

section EdgedpEquivalence
variable {α : Type} [MyCommRing α]

/-- Non-backtracking self-exclusion mask (`edgedp.f:2711-2723`, `IF (IA .NE. KATL)`). -/
def finMasked (FIN : Nat → Nat → Nat → Nat → α) (i j lam k : Nat) : α :=
  if i == j then 0 else FIN i j lam k

/--
Unfactorised Edge-DP path contraction at edge `(j → l)` for a fixed order:
contracts `SOLD(i, j, lam) * FIN(i, j, lam, k) * FOUT(j, l, k)` per `(j, l)`.
(Notice `SOLD * FIN` depends ONLY on `(i, j, lam, k)` — yet an unfactorised
loop over `(j, l)` recomputes that contraction `N` times per `j`!)
-/
def snewUnfactorised
    (N NLAM KM : Nat)
    (SOLD : Nat → Nat → Nat → α)
    (FIN  : Nat → Nat → Nat → Nat → α)
    (FOUT : Nat → Nat → Nat → α)
    (j l : Nat) : α :=
  if l == j then 0
  else
    finSum N (fun i =>
      finSum KM (fun k =>
        (finSum NLAM (fun lam => SOLD i j lam * finMasked FIN i j lam k)) * FOUT j l k))

/--
Factorised Stage 1 (`EDGEDP_RUN_F` line 2733 `CGEMM` into `TBUF(TID)%WT`):
pre-contracts incoming atoms `i` and channels `lam` ONCE per middle atom `j` and rank `k`.
Complexity drops from `O(N^3 * KM * NLAM)` to `O(N^2 * KM * NLAM)`.
-/
def wtStage1
    (N NLAM : Nat)
    (SOLD : Nat → Nat → Nat → α)
    (FIN  : Nat → Nat → Nat → Nat → α)
    (j k : Nat) : α :=
  finSum N (fun i =>
    finSum NLAM (fun lam => SOLD i j lam * finMasked FIN i j lam k))

/--
Factorised Stage 2 (`EDGEDP_RUN_F` line 2664 `EDGEDP_STEPJ` contraction with `FOUT`):
applies cached `wtStage1 j k` across all outgoing pairs `l ≠ j` in `O(N^2 * KM)`.
-/
def snewFactorised
    (N NLAM KM : Nat)
    (SOLD : Nat → Nat → Nat → α)
    (FIN  : Nat → Nat → Nat → Nat → α)
    (FOUT : Nat → Nat → Nat → α)
    (j l : Nat) : α :=
  if l == j then 0
  else
    finSum KM (fun k => wtStage1 N NLAM SOLD FIN j k * FOUT j l k)

/--
**THEOREM 1 (Exact Equivalence of Factorised `EDGEDP_RUN_F` and Unfactorised Triple Contraction):**
For EVERY cluster size `N`, EVERY angular channel count `NLAM`, EVERY Rehr–Albers rank `KM`,
ALL scattering tensors `SOLD, FIN, FOUT`, and ALL atom pairs `(j, l)`:
  `snewFactorised = snewUnfactorised`.
-/
theorem edgedp_factorised_eq_unfactorised
    (N NLAM KM : Nat)
    (SOLD : Nat → Nat → Nat → α)
    (FIN  : Nat → Nat → Nat → Nat → α)
    (FOUT : Nat → Nat → Nat → α)
    (j l : Nat) :
    snewFactorised N NLAM KM SOLD FIN FOUT j l =
      snewUnfactorised N NLAM KM SOLD FIN FOUT j l := by
  unfold snewFactorised snewUnfactorised wtStage1
  split
  · rfl
  · -- First distribute `* FOUT j l k` into `finSum N (...)`, then swap `∑_k` and `∑_i`
    have h1 :
        finSum KM (fun k =>
          finSum N (fun i => finSum NLAM (fun lam => SOLD i j lam * finMasked FIN i j lam k)) *
            FOUT j l k) =
        finSum KM (fun k =>
          finSum N (fun i =>
            finSum NLAM (fun lam => SOLD i j lam * finMasked FIN i j lam k) * FOUT j l k)) := by
      congr 1
      funext k
      exact finSum_mul_right N _ (FOUT j l k)
    rw [h1, finSum_swap KM N]

end EdgedpEquivalence

section PathCountInvariant

/-- Exact natural-number sum `∑_{i = 0}^{n - 1} f i`. -/
def finSumNat : Nat → (Nat → Nat) → Nat
  | 0,     _ => 0
  | n + 1, f => finSumNat n f + f n

@[simp] theorem finSumNat_zero (f : Nat → Nat) : finSumNat 0 f = 0 := rfl
@[simp] theorem finSumNat_succ (n : Nat) (f : Nat → Nat) :
    finSumNat (n + 1) f = finSumNat n f + f n := rfl

/-- Order-1 path counts from emitter `emit` (`edgedp.f:2599-2600`): 1 at `l ≠ emit`, 0 at `l == emit`. -/
def cjInit (emit l : Nat) : Nat :=
  if l == emit then 0 else 1

/--
`EDGEDP_RUN_F` path-counting recurrence (`edgedp.f:2628-2633`):
  `SUM_CJ = SUM(CJ(1:NL))`
  `CJ_NEXT(LB) = SUM_CJ - CJ(LB)`
-/
def cjStep (N : Nat) (cj : Nat → Nat) (l : Nat) : Nat :=
  finSumNat N cj - cj l

def cjAt (N emit : Nat) : Nat → (Nat → Nat)
  | 0 => fun _ => 0
  | 1 => cjInit emit
  | k + 1 => cjStep N (cjAt N emit k)

/-- Bound: if `m < n`, every term `f m` is at most the total sum `finSumNat n f`. -/
theorem term_le_finSumNat (n m : Nat) (f : Nat → Nat) (hm : m < n) :
    f m ≤ finSumNat n f := by
  induction n with
  | zero => exact absurd hm (Nat.not_lt_zero m)
  | succ n ih =>
    simp only [finSumNat_succ]
    cases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hm) with
    | inl heq => subst heq; exact Nat.le_add_left _ _
    | inr hlt => exact Nat.le_trans (ih hlt) (Nat.le_add_right _ _)

/-- Helper identity over `Nat`: `∑_{i < k} (S - cj i) = k * S - ∑_{i < k} cj i` when each `cj i ≤ S`. -/
theorem sum_sub_const (k S : Nat) (cj : Nat → Nat)
    (hbound : ∀ i, i < k → cj i ≤ S) :
    finSumNat k (fun i => S - cj i) = k * S - finSumNat k cj := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hb_k : ∀ i, i < k → cj i ≤ S := fun i hi => hbound i (Nat.lt_succ_of_lt hi)
    have hlast : cj k ≤ S := hbound k (Nat.lt_succ_self k)
    have hsum_le : finSumNat k cj ≤ k * S := by
      clear hbound hlast ih
      induction k with
      | zero => simp
      | succ j ihj =>
        have h1 : finSumNat j cj ≤ j * S := ihj (fun i hi => hb_k i (Nat.lt_succ_of_lt hi))
        have h2 : cj j ≤ S := hb_k j (Nat.lt_succ_self j)
        simp only [finSumNat_succ, Nat.succ_mul]
        exact Nat.add_le_add h1 h2
    simp only [finSumNat_succ, ih hb_k, Nat.succ_mul]
    omega

/-- Generalized count: `∑_{l < m} cjInit emit l = if emit < m then m - 1 else m`. -/
theorem sum_cjInit_aux (m emit : Nat) :
    finSumNat m (cjInit emit) = if emit < m then m - 1 else m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [finSumNat_succ, ih]
    unfold cjInit
    by_cases h1 : m = emit
    · subst h1
      have hlt : ¬ (m < m) := Nat.lt_irrefl m
      simp [hlt]
    · have hbeq : (m == emit) = false := beq_false_of_ne h1
      simp only [hbeq]
      by_cases h2 : emit < m
      · have h3 : emit < m + 1 := Nat.lt_succ_of_lt h2
        simp [h2, h3]
        omega
      · have h3 : ¬ (emit < m + 1) := by omega
        simp [h2, h3]

/-- Initial order-1 sum: `∑_{l < N} cjInit emit l = N - 1` whenever `emit < N`. -/
theorem sum_cjInit (N emit : Nat) (h : emit < N) :
    finSumNat N (cjInit emit) = N - 1 := by
  rw [sum_cjInit_aux]; simp [h]

/--
**THEOREM 2 (Exact Non-Backtracking Path-Count Invariant of `EDGEDP_RUN_F`):**
For EVERY cluster size `N ≥ 1`, EVERY emitter atom `emit < N`, and EVERY scattering
order `k ≥ 1`, the `EDGEDP_RUN_F` recurrence counts strictly `(N - 1)^k` paths.
-/
theorem edgedp_path_count_invariant (N emit k : Nat) (hk : 1 ≤ k) (hEmit : emit < N) :
    finSumNat N (cjAt N emit k) = (N - 1) ^ k := by
  obtain ⟨m, rfl⟩ : ∃ m, k = m + 1 := ⟨k - 1, by omega⟩
  induction m with
  | zero =>
    simpa [cjAt, Nat.pow_one] using sum_cjInit N emit hEmit
  | succ m ihm =>
    have ih := ihm (by omega)
    have hstep : cjAt N emit (m + 1 + 1) = cjStep N (cjAt N emit (m + 1)) := by
      cases m <;> rfl
    rw [hstep]
    unfold cjStep
    have hsum := sum_sub_const N (finSumNat N (cjAt N emit (m + 1))) (cjAt N emit (m + 1))
      (fun l hl => term_le_finSumNat N l _ hl)
    rw [hsum, ih]
    have hpos : 1 ≤ N := Nat.lt_of_le_of_lt (Nat.zero_le _) hEmit
    calc
      N * (N - 1) ^ (m + 1) - (N - 1) ^ (m + 1)
          = (N - 1) * (N - 1) ^ (m + 1) := by
              rw [Nat.sub_mul, Nat.one_mul]
      _   = (N - 1) ^ (m + 1) * (N - 1) := Nat.mul_comm _ _
      _   = (N - 1) ^ (m + 1 + 1)       := rfl

end PathCountInvariant

-- Formal axiom audit: confirms ZERO `sorryAx` or unverified axioms!
#print axioms edgedp_factorised_eq_unfactorised
#print axioms edgedp_path_count_invariant
