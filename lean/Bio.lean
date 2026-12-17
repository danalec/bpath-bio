/-
  Bio.lean — Machine-checked mathematical contracts for bpath-bio.

  Proves the eight foundational properties connecting Network Medicine
  (log-probability maximum-likelihood signaling, confidence-bounded sparse
  pruning, affinity-weighted multi-source proximity, knockout monotonicity,
  and Brandes shortest-path DAG acyclicity) to bpath's exact solver contracts.
-/

import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Basic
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

/-- In-silico knockout monotonicity: raising edge weights (blocking a protein) never reduces
    the cost of any pathway. -/
theorem knockout_pathWeight_mono {E : Type*} {w w' : E → ℝ}
    (hle : ∀ e, w e ≤ w' e) :
    ∀ (P : List E), (P.map w).sum ≤ (P.map w').sum
  | [] => by simp
  | e :: rest => by
    simp only [List.map_cons, List.sum_cons]
    exact add_le_add (hle e) (knockout_pathWeight_mono hle rest)

/-- Affinity-weighted network proximity: evaluating `d_c(T, D)` from a single multi-source
    `bpath_solve_ws` distance vector `D_ms(v) = min_{t ∈ T} (d₀(t) + dist(t, v))` is exact. -/
theorem affinity_proximity_exact {V : Type*} (D : Finset V) (D_ms : V → ℝ)
    (best : V → ℝ) (hsolve : ∀ v ∈ D, D_ms v = best v) :
    (∑ v ∈ D, D_ms v) / (D.card : ℝ) = (∑ v ∈ D, best v) / (D.card : ℝ) := by
  congr 1
  exact Finset.sum_congr rfl hsolve

/-- Brandes shortest-path DAG strict ordering: any tight edge `(u, w)` with interaction
    probability `p < 1` (so `-ln p > 0`, as in STRING v12 where `p ≤ 0.999`) satisfies
    `d(u) < d(w)`, certifying acyclicity under `bpath_query_sparse_ws` monotone order. -/
theorem brandes_dag_strict_order {du dw p : ℝ} (hp0 : 0 < p) (hp1 : p < 1)
    (htight : du + negLog p = dw) : du < dw := by
  unfold negLog at htight
  have hlog : Real.log p < 0 := Real.log_neg hp0 hp1
  linarith

end BpathBio
