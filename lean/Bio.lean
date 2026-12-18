/-
  Bio.lean — Machine-checked real-arithmetic mathematical contracts for bpath-bio.

  Proves 16 foundational properties over `ℝ` connecting Network Medicine
  (log-probability maximum-likelihood signaling, confidence-bounded sparse
  pruning, exact Guney et al. (2016) & affinity-weighted multi-source proximity,
  minimum-path knockout monotonicity, Brandes shortest-path DAG acyclicity,
  Goldberg-Harrelson ALT landmark admissibility, Menche/Cheng module separation
  symmetry, and FIFO circadian / temporal arrival monotonicity) to bpath's
  exact solver contracts.

  Scope note: these theorems formalize the underlying real-number mathematical
  model (`ℝ`); they do not formally verify the C99 implementation or IEEE-754
  floating-point rounding.
-/

import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Basic
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

namespace BpathBio

/-- Edge weight transform from interaction probability `p ∈ (0, 1]` to additive cost `-ln p`. -/
noncomputable def negLog (p : ℝ) : ℝ := -Real.log p

/-- Additive weight of a signaling pathway with edge probabilities `ps`. -/
noncomputable def pathWeight (ps : List ℝ) : ℝ := (ps.map negLog).sum

/-- Joint multiplicative confidence of a signaling pathway with edge probabilities `ps`. -/
noncomputable def pathProb (ps : List ℝ) : ℝ := ps.prod

/-- Every interaction probability in `(0, 1]` yields a non-negative edge weight for `bpath`. -/
theorem negLog_nonneg {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) : 0 ≤ negLog p := by
  unfold negLog
  have hlog : Real.log p ≤ 0 := Real.log_nonpos hp0.le hp1
  linarith

/-- Multiplicative confidence maps to additive edge cost under `negLog`. -/
theorem negLog_mul_eq_add {p₁ p₂ : ℝ} (h₁ : 0 < p₁) (h₂ : 0 < p₂) :
    negLog (p₁ * p₂) = negLog p₁ + negLog p₂ := by
  unfold negLog
  rw [Real.log_mul h₁.ne' h₂.ne']
  ring

/-- Higher interaction probability produces lower or equal additive edge cost. -/
theorem negLog_antitone {p₁ p₂ : ℝ} (h₁ : 0 < p₁) (hle : p₁ ≤ p₂) :
    negLog p₂ ≤ negLog p₁ := by
  unfold negLog
  have hlog : Real.log p₁ ≤ Real.log p₂ := Real.log_le_log h₁ hle
  linarith

/-- Joint pathway confidence is strictly positive whenever every edge probability is positive. -/
theorem pathProb_pos : ∀ {ps : List ℝ}, (∀ p ∈ ps, 0 < p) → 0 < pathProb ps
  | [], _ => by simp [pathProb]
  | p :: rest, h => by
    have hp : 0 < p := h p (by simp)
    have hr : 0 < pathProb rest := pathProb_pos (fun q hq ↦ h q (by simp [hq]))
    simpa [pathProb] using mul_pos hp hr

/-- Maximum-likelihood equivalence: additive path weight equals `-ln(∏ p_i)`. -/
theorem pathWeight_eq_negLog_pathProb :
    ∀ {ps : List ℝ}, (∀ p ∈ ps, 0 < p) → pathWeight ps = negLog (pathProb ps)
  | [], _ => by simp [pathWeight, pathProb, negLog]
  | p :: rest, h => by
    have hp : 0 < p := h p (by simp)
    have hr : 0 < pathProb rest := pathProb_pos (fun q hq ↦ h q (by simp [hq]))
    have ih : pathWeight rest = negLog (pathProb rest) :=
      pathWeight_eq_negLog_pathProb (fun q hq ↦ h q (by simp [hq]))
    calc
      pathWeight (p :: rest) = negLog p + pathWeight rest := by simp [pathWeight]
      _ = negLog p + negLog (pathProb rest) := by rw [ih]
      _ = negLog (p * pathProb rest) := (negLog_mul_eq_add hp hr).symm
      _ = negLog (pathProb (p :: rest)) := by simp [pathProb]

/-- Confidence-cutoff soundness: budget `B = -ln τ` retains all and only pathways with
    joint probability `∏ p_i ≥ τ`. -/
theorem confidence_cutoff_iff {ps : List ℝ} {τ : ℝ}
    (hps : ∀ p ∈ ps, 0 < p) (hτ : 0 < τ) :
    pathWeight ps ≤ negLog τ ↔ τ ≤ pathProb ps := by
  rw [pathWeight_eq_negLog_pathProb hps]
  have hprob : 0 < pathProb ps := pathProb_pos hps
  unfold negLog
  constructor
  · intro h
    have hlog : Real.log τ ≤ Real.log (pathProb ps) := by linarith
    exact (Real.log_le_log_iff hτ hprob).mp hlog
  · intro h
    have hlog : Real.log τ ≤ Real.log (pathProb ps) := Real.log_le_log hτ h
    linarith

/-- In-silico knockout monotonicity for a single pathway: raising edge weights (blocking
    a protein) never reduces the cost of any pathway. -/
theorem knockout_pathWeight_mono {E : Type*} {w w' : E → ℝ}
    (hle : ∀ e, w e ≤ w' e) :
    ∀ (P : List E), (P.map w).sum ≤ (P.map w').sum
  | [] => by simp
  | e :: rest => by
    simp only [List.map_cons, List.sum_cons]
    exact add_le_add (hle e) (knockout_pathWeight_mono hle rest)

/-- In-silico knockout monotonicity for optimal (minimum-cost) signaling distance:
    over any nonempty finite family of candidate pathways `paths`, raising edge weights
    never decreases the minimum signaling cost (`Δ(u) ≥ 0`). -/
theorem knockout_minWeight_mono {E : Type*} {w w' : E → ℝ}
    (hle : ∀ e, w e ≤ w' e) (paths : Finset (List E)) (hpaths : paths.Nonempty) :
    paths.inf' hpaths (fun P ↦ (P.map w).sum) ≤ paths.inf' hpaths (fun P ↦ (P.map w').sum) := by
  refine Finset.le_inf' hpaths _ (fun P hP ↦ ?_)
  exact le_trans (Finset.inf'_le (fun Q ↦ (Q.map w).sum) hP) (knockout_pathWeight_mono hle P)

/-- Exact Guney et al. (2016) closest proximity via a single multi-source call:
    when `M(t) = min_{s ∈ D} dist(t, s)` is computed from a single multi-source solve
    seeded from `D` (on `G` when undirected or `G^R` when directed), averaging
    `d₀(t) + M(t)` over drug targets `T` equals exact affinity-weighted Guney `d_c(D, T)`. -/
theorem guney_proximity_exact {V : Type*} (T D : Finset V) (hD : D.Nonempty)
    (dist : V → V → ℝ) (d0 : V → ℝ) (M : V → ℝ)
    (hsolve : ∀ t ∈ T, M t = D.inf' hD (fun s ↦ dist t s)) :
    (∑ t ∈ T, (d0 t + M t)) / (T.card : ℝ) =
      (∑ t ∈ T, (d0 t + D.inf' hD (fun s ↦ dist t s))) / (T.card : ℝ) := by
  congr 1
  refine Finset.sum_congr rfl (fun t ht ↦ ?_)
  rw [hsolve t ht]

/-- Undirected symmetry of Guney multi-source seeding: when `dist` is symmetric,
    seeding from `D` on `G` directly yields `min_{s ∈ D} dist(t, s)` without reversing edges. -/
theorem guney_undirected_symm {V : Type*} (D : Finset V) (hD : D.Nonempty)
    (dist : V → V → ℝ) (hsym : ∀ u v, dist u v = dist v u) (t : V) :
    D.inf' hD (fun s ↦ dist s t) = D.inf' hD (fun s ↦ dist t s) := by
  exact Finset.inf'_congr hD rfl (fun s _ ↦ hsym s t)

/-- Disease-centric affinity-weighted proximity: evaluating `d_c'(T, D)` from a single
    multi-source `bpath_solve_ws` vector `D_ms(v) = min_{t ∈ T} (d₀(t) + dist(t, v))`
    is exact. -/
theorem affinity_proximity_exact {V : Type*} (T D : Finset V) (hT : T.Nonempty)
    (dist : V → V → ℝ) (d0 : V → ℝ) (D_ms : V → ℝ)
    (hsolve : ∀ v ∈ D, D_ms v = T.inf' hT (fun t ↦ d0 t + dist t v)) :
    (∑ v ∈ D, D_ms v) / (D.card : ℝ) =
      (∑ v ∈ D, T.inf' hT (fun t ↦ d0 t + dist t v)) / (D.card : ℝ) := by
  congr 1
  exact Finset.sum_congr rfl hsolve

/-- Brandes shortest-path DAG strict ordering: any tight edge `(u, w)` with interaction
    probability `p < 1` (so `-ln p > 0`, as in STRING v12 where `p ≤ 0.999`) satisfies
    `d(u) < d(w)`. -/
theorem brandes_dag_strict_order {du dw p : ℝ} (hp0 : 0 < p) (hp1 : p < 1)
    (htight : du + negLog p = dw) : du < dw := by
  unfold negLog at htight
  have hlog : Real.log p < 0 := Real.log_neg hp0 hp1
  linarith

/-- Brandes shortest-path DAG acyclicity: no nonempty cycle of tight edges can exist
    whenever every edge has interaction probability `p ∈ (0, 1)`. -/
theorem brandes_dag_acyclic {V : Type*} (d : V → ℝ)
    (tight : V → V → Prop)
    (hstrict : ∀ u v, tight u v → d u < d v) :
    ∀ {u v : V} {walk : List V},
      walk ≠ [] → List.IsChain tight (u :: walk) → walk.getLast? = some v → d u < d v := by
  intro u v walk hne hchain hlast
  induction walk generalizing u with
  | nil => contradiction
  | cons w rest ih =>
    cases rest with
    | nil =>
      simp only [List.getLast?_singleton, Option.some.injEq] at hlast
      subst hlast
      exact hstrict u w (List.IsChain.rel hchain)
    | cons x xs =>
      have huw : d u < d w := hstrict u w (List.IsChain.rel hchain)
      have htail : List.IsChain tight (w :: x :: xs) := List.IsChain.tail hchain
      have hlast' : (x :: xs).getLast? = some v := by simpa using hlast
      exact lt_trans huw (ih (List.cons_ne_nil x xs) htail hlast')

/-- Goldberg-Harrelson ALT landmark heuristic admissibility: under directed triangle
    inequalities `dist L t ≤ dist L u + dist u t` and `dist u L ≤ dist u t + dist t L`,
    the bidirectional landmark lower bound never overestimates `dist u t`. -/
theorem alt_landmark_admissible {V : Type*} (dist : V → V → ℝ) (L u t : V)
    (htri₁ : dist L t ≤ dist L u + dist u t)
    (htri₂ : dist u L ≤ dist u t + dist t L) :
    max (dist L t - dist L u) (dist u L - dist t L) ≤ dist u t := by
  exact max_le (by linarith) (by linarith)

/-- Menche et al. (2015) / Cheng et al. (2019) network separation symmetry:
    `s_AB = ⟨d_AB⟩ - (⟨d_AA⟩ + ⟨d_BB⟩) / 2` satisfies `s_AB = s_BA`. -/
theorem menche_separation_symm (sum_ab sum_ba card_a card_b d_aa d_bb : ℝ) :
    (sum_ab + sum_ba) / (card_a + card_b) - (d_aa + d_bb) / 2 =
      (sum_ba + sum_ab) / (card_b + card_a) - (d_bb + d_aa) / 2 := by
  ring

/-- FIFO non-overtaking arrival monotonicity for temporal / circadian signaling:
    when time-dependent traversal weight `w` satisfies the FIFO bound
    `-(t₂ - t₁) ≤ w t₂ - w t₁` (slope `≥ -1` for `t₁ < t₂`), departing at `t₁`
    arrives no later than departing at `t₂` (`t₁ + w t₁ ≤ t₂ + w t₂`). -/
theorem fifo_arrival_mono (w : ℝ → ℝ) {t₁ t₂ : ℝ}
    (hfifo : -(t₂ - t₁) ≤ w t₂ - w t₁) :
    t₁ + w t₁ ≤ t₂ + w t₂ := by
  linarith

end BpathBio
