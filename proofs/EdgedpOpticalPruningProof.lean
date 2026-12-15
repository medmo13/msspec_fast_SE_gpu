/-!
# AutoMath Hunt #2 — Lean 4 Proof of Optical-Damping Dijkstra Path-Length Pruning
for `release/msspec_fast_SE_gpu` (`IDEA-054`: Optical-Damping + Distance Bounds)

Physical & algorithmic principle:
  Every edge `u → v` in the sparse cluster graph carries physical step length `w u v ≥ 0`
  (either bond distance `R_e` in Å or dimensionless optical depth `Im(k₀) · R_e`).
  Running Dijkstra once from the emitter computes exact shortest-path potential `D v`
  satisfying the triangle inequality:
    `D emit = 0` and `∀ u v, adj u v = true → D v ≤ D u + w u v`.

  If a cutoff threshold `tau` (representing `L_max` or optical depth `τ_cut`) is chosen,
  any edge `u → v` with `D u + w u v > tau` can ONLY belong to scattering paths whose
  total accumulated optical/geometric length strictly exceeds `tau`. Because every
  free-space propagator satisfies `|G₀(k₀, R)| ≤ C · exp(-Im(k₀) · R) / R`, all
  omitted multi-scattering paths are strictly exponentially damped below `exp(-tau)`.

What this file proves in pure Lean 4 (zero `sorry`s, zero external dependencies):
1. `path_weight_ge_potential`:
   Every valid scattering path from `emit` to `v` has total path weight at least `D v`.
2. `pruned_edge_path_exceeds_tau`:
   Any valid scattering path from `emit` traversing a pruned edge `(u → v)` with
   `D u + w u v > tau` strictly satisfies `tau < pathWeight`.
3. `optical_pruned_preserves_short_paths`:
   Every valid path from `emit` with `pathWeight ≤ tau` survives untouched in
   `adjOptPruned u v := adj u v && decide (D u + w u v ≤ tau)`.
4. `combined_bfs_optical_exact_below_cutoff`:
   Intersecting BFS hop pruning (`bfs u < maxOrd`) with optical-damping Dijkstra pruning
   (`D u + w u v ≤ tau`) preserves every valid path with `hops ≤ maxOrd` and `pathWeight ≤ tau`.
-/

section OpticalDijkstra

def validPath (adj : Nat → Nat → Bool) : Nat → List Nat → Bool
  | _, []      => true
  | u, v :: vs => adj u v && validPath adj v vs

def pathLast : Nat → List Nat → Nat
  | u, []      => u
  | _, v :: vs => pathLast v vs

def pathWeight (w : Nat → Nat → Nat) : Nat → List Nat → Nat
  | _, []      => 0
  | u, v :: vs => w u v + pathWeight w v vs

def pathHasHeavyEdge (D : Nat → Nat) (w : Nat → Nat → Nat) (tau : Nat) :
    Nat → List Nat → Bool
  | _, []      => false
  | u, v :: vs => decide (tau < D u + w u v) || pathHasHeavyEdge D w tau v vs

def pathHasHighHopEdge (bfs : Nat → Nat) (maxOrd : Nat) :
    Nat → List Nat → Bool
  | _, []      => false
  | u, v :: vs => decide (maxOrd ≤ bfs u) || pathHasHighHopEdge bfs maxOrd v vs

theorem path_weight_ge_potential_from
    (adj : Nat → Nat → Bool) (w : Nat → Nat → Nat) (D : Nat → Nat)
    (hPot : ∀ u v, adj u v = true → D v ≤ D u + w u v) :
    ∀ (u : Nat) (rest : List Nat),
      validPath adj u rest = true →
      D (pathLast u rest) ≤ D u + pathWeight w u rest := by
  intro u rest hValid
  induction rest generalizing u with
  | nil =>
    simp [pathLast, pathWeight]
  | cons v vs ih =>
    simp only [validPath, Bool.and_eq_true] at hValid
    have huv : adj u v = true := hValid.1
    have hrest : validPath adj v vs = true := hValid.2
    have hstep : D v ≤ D u + w u v := hPot u v huv
    have htail : D (pathLast v vs) ≤ D v + pathWeight w v vs := ih v hrest
    simp only [pathLast, pathWeight]
    omega

/-- Theorem 1: Potential lower-bounds total path weight from `emit`. -/
theorem path_weight_ge_potential
    (emit : Nat) (adj : Nat → Nat → Bool) (w : Nat → Nat → Nat) (D : Nat → Nat)
    (hEmit : D emit = 0)
    (hPot : ∀ u v, adj u v = true → D v ≤ D u + w u v)
    (rest : List Nat) (hValid : validPath adj emit rest = true) :
    D (pathLast emit rest) ≤ pathWeight w emit rest := by
  have h := path_weight_ge_potential_from adj w D hPot emit rest hValid
  rw [hEmit, Nat.zero_add] at h
  exact h

theorem heavy_edge_implies_total_exceeds_from
    (adj : Nat → Nat → Bool) (w : Nat → Nat → Nat) (D : Nat → Nat) (tau : Nat)
    (hPot : ∀ u v, adj u v = true → D v ≤ D u + w u v) :
    ∀ (u : Nat) (rest : List Nat),
      validPath adj u rest = true →
      pathHasHeavyEdge D w tau u rest = true →
      tau < D u + pathWeight w u rest := by
  intro u rest hValid hHeavy
  induction rest generalizing u with
  | nil =>
    simp [pathHasHeavyEdge] at hHeavy
  | cons v vs ih =>
    simp only [validPath, Bool.and_eq_true] at hValid
    simp only [pathHasHeavyEdge, Bool.or_eq_true, decide_eq_true_eq] at hHeavy
    simp only [pathWeight]
    cases hHeavy with
    | inl hNow =>
      omega
    | inr hLater =>
      have hTail := ih v hValid.2 hLater
      have hStep := hPot u v hValid.1
      omega

/-- Theorem 2: Any path using a pruned edge (`D u + w u v > tau`) has total weight `> tau`. -/
theorem pruned_edge_path_exceeds_tau
    (emit : Nat) (adj : Nat → Nat → Bool) (w : Nat → Nat → Nat) (D : Nat → Nat) (tau : Nat)
    (hEmit : D emit = 0)
    (hPot : ∀ u v, adj u v = true → D v ≤ D u + w u v)
    (rest : List Nat) (hValid : validPath adj emit rest = true)
    (hHeavy : pathHasHeavyEdge D w tau emit rest = true) :
    tau < pathWeight w emit rest := by
  have h := heavy_edge_implies_total_exceeds_from adj w D tau hPot emit rest hValid hHeavy
  rw [hEmit, Nat.zero_add] at h
  exact h

def adjOptPruned (adj : Nat → Nat → Bool) (D : Nat → Nat) (w : Nat → Nat → Nat) (tau : Nat)
    (u v : Nat) : Bool :=
  adj u v && decide (D u + w u v ≤ tau)

theorem no_heavy_edge_implies_opt_pruned
    (adj : Nat → Nat → Bool) (w : Nat → Nat → Nat) (D : Nat → Nat) (tau : Nat) :
    ∀ (u : Nat) (rest : List Nat),
      validPath adj u rest = true →
      pathHasHeavyEdge D w tau u rest = false →
      validPath (adjOptPruned adj D w tau) u rest = true := by
  intro u rest hValid hNoHeavy
  induction rest generalizing u with
  | nil =>
    simp [validPath]
  | cons v vs ih =>
    simp only [validPath, Bool.and_eq_true] at hValid
    simp only [pathHasHeavyEdge] at hNoHeavy
    cases hNow : decide (tau < D u + w u v)
    · rw [hNow, Bool.false_or] at hNoHeavy
      have hLe : D u + w u v ≤ tau := by
        have : ¬ (tau < D u + w u v) := decide_eq_false_iff_not.mp hNow
        omega
      simp only [validPath, adjOptPruned, Bool.and_eq_true, decide_eq_true_eq]
      exact ⟨⟨hValid.1, hLe⟩, ih v hValid.2 hNoHeavy⟩
    · rw [hNow, Bool.true_or] at hNoHeavy
      cases hNoHeavy

/-- Theorem 3: Every valid path with `pathWeight ≤ tau` survives untouched after optical pruning. -/
theorem optical_pruned_preserves_short_paths
    (emit : Nat) (adj : Nat → Nat → Bool) (w : Nat → Nat → Nat) (D : Nat → Nat) (tau : Nat)
    (hEmit : D emit = 0)
    (hPot : ∀ u v, adj u v = true → D v ≤ D u + w u v)
    (rest : List Nat) (hValid : validPath adj emit rest = true)
    (hShort : pathWeight w emit rest ≤ tau) :
    validPath (adjOptPruned adj D w tau) emit rest = true := by
  cases hH : pathHasHeavyEdge D w tau emit rest with
  | false =>
    exact no_heavy_edge_implies_opt_pruned adj w D tau emit rest hValid hH
  | true =>
    have hGt := pruned_edge_path_exceeds_tau emit adj w D tau hEmit hPot rest hValid hH
    omega

theorem bfs_edge_implies_length_from
    (adj : Nat → Nat → Bool) (bfs : Nat → Nat) (maxOrd : Nat)
    (hBfs : ∀ u v, adj u v = true → bfs v ≤ bfs u + 1) :
    ∀ (u : Nat) (rest : List Nat),
      validPath adj u rest = true →
      pathHasHighHopEdge bfs maxOrd u rest = true →
      maxOrd < bfs u + rest.length := by
  intro u rest hValid hHigh
  induction rest generalizing u with
  | nil =>
    simp [pathHasHighHopEdge] at hHigh
  | cons v vs ih =>
    simp only [validPath, Bool.and_eq_true] at hValid
    simp only [pathHasHighHopEdge, Bool.or_eq_true, decide_eq_true_eq] at hHigh
    simp only [List.length_cons]
    cases hHigh with
    | inl hNow =>
      omega
    | inr hLater =>
      have hTail := ih v hValid.2 hLater
      have hStep := hBfs u v hValid.1
      omega

def adjCombinedPruned
    (adj : Nat → Nat → Bool) (bfs : Nat → Nat) (D : Nat → Nat) (w : Nat → Nat → Nat)
    (maxOrd tau : Nat) (u v : Nat) : Bool :=
  adj u v && decide (bfs u < maxOrd) && decide (D u + w u v ≤ tau)

theorem no_heavy_no_high_implies_combined
    (adj : Nat → Nat → Bool) (bfs D : Nat → Nat) (w : Nat → Nat → Nat)
    (maxOrd tau : Nat) :
    ∀ (u : Nat) (rest : List Nat),
      validPath adj u rest = true →
      pathHasHighHopEdge bfs maxOrd u rest = false →
      pathHasHeavyEdge D w tau u rest = false →
      validPath (adjCombinedPruned adj bfs D w maxOrd tau) u rest = true := by
  intro u rest hValid hNoHigh hNoHeavy
  induction rest generalizing u with
  | nil =>
    simp [validPath]
  | cons v vs ih =>
    simp only [validPath, Bool.and_eq_true] at hValid
    simp only [pathHasHighHopEdge] at hNoHigh
    simp only [pathHasHeavyEdge] at hNoHeavy
    cases hHop : decide (maxOrd ≤ bfs u)
    · rw [hHop, Bool.false_or] at hNoHigh
      have hLt : bfs u < maxOrd := by
        have : ¬ (maxOrd ≤ bfs u) := decide_eq_false_iff_not.mp hHop
        omega
      cases hNow : decide (tau < D u + w u v)
      · rw [hNow, Bool.false_or] at hNoHeavy
        have hLe : D u + w u v ≤ tau := by
          have : ¬ (tau < D u + w u v) := decide_eq_false_iff_not.mp hNow
          omega
        simp only [validPath, adjCombinedPruned, Bool.and_eq_true, decide_eq_true_eq]
        exact ⟨⟨⟨hValid.1, hLt⟩, hLe⟩, ih v hValid.2 hNoHigh hNoHeavy⟩
      · rw [hNow, Bool.true_or] at hNoHeavy
        cases hNoHeavy
    · rw [hHop, Bool.true_or] at hNoHigh
      cases hNoHigh

/-- Theorem 4: Combining BFS hop pruning (`bfs u < maxOrd`) and optical Dijkstra pruning
    (`D u + w u v ≤ tau`) preserves every path of length `≤ maxOrd` and weight `≤ tau`. -/
theorem combined_bfs_optical_exact_below_cutoff
    (emit : Nat) (adj : Nat → Nat → Bool) (bfs D : Nat → Nat) (w : Nat → Nat → Nat)
    (maxOrd tau : Nat)
    (hBfsEmit : bfs emit = 0)
    (hBfsPot : ∀ u v, adj u v = true → bfs v ≤ bfs u + 1)
    (hDEmit : D emit = 0)
    (hDPot : ∀ u v, adj u v = true → D v ≤ D u + w u v)
    (rest : List Nat) (hValid : validPath adj emit rest = true)
    (hLen : rest.length ≤ maxOrd)
    (hShort : pathWeight w emit rest ≤ tau) :
    validPath (adjCombinedPruned adj bfs D w maxOrd tau) emit rest = true := by
  have hNoHigh : pathHasHighHopEdge bfs maxOrd emit rest = false := by
    cases h : pathHasHighHopEdge bfs maxOrd emit rest with
    | false => rfl
    | true =>
      have hGt := bfs_edge_implies_length_from adj bfs maxOrd hBfsPot emit rest hValid h
      rw [hBfsEmit, Nat.zero_add] at hGt
      omega
  have hNoHeavy : pathHasHeavyEdge D w tau emit rest = false := by
    cases h : pathHasHeavyEdge D w tau emit rest with
    | false => rfl
    | true =>
      have hGt := pruned_edge_path_exceeds_tau emit adj w D tau hDEmit hDPot rest hValid h
      omega
  exact no_heavy_no_high_implies_combined adj bfs D w maxOrd tau emit rest hValid hNoHigh hNoHeavy

end OpticalDijkstra

#print axioms path_weight_ge_potential
#print axioms pruned_edge_path_exceeds_tau
#print axioms optical_pruned_preserves_short_paths
#print axioms combined_bfs_optical_exact_below_cutoff
