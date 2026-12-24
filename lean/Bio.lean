/-
  SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-Commercial
  Bio.lean — Real-arithmetic (`ℝ`) mathematical contracts for bpath-bio.
  Formalizes the continuous real-number model (not IEEE-754 floating-point rounding).
-/
module

public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Data.Finset.Basic
public import Mathlib.Data.Finset.Lattice.Fold

/-!
# Real-Arithmetic Mathematical Contracts for `bpath-bio`

Continuous real-number (`ℝ`) proofs for log-probability pathway costs, drug-target
network proximity, knockout monotonicity, Brandes shortest-path DAG acyclicity,
bidirectional ALT landmark admissibility, Menche/Cheng separation symmetry, and
FIFO arrival monotonicity.
-/

@[expose] public section

namespace BpathBio

/-- Maps interaction probability `p ∈ (0, 1]` to additive edge cost `-ln p`. -/
noncomputable def negLog (p : ℝ) : ℝ := -Real.log p

/-- Additive weight of a pathway with edge probabilities `ps`. -/
noncomputable def pathWeight (ps : List ℝ) : ℝ := (ps.map negLog).sum

/-- Joint multiplicative confidence of a pathway with edge probabilities `ps`. -/
noncomputable def pathProb (ps : List ℝ) : ℝ := ps.prod

/-- Interaction probabilities in `(0, 1]` produce non-negative edge weights. -/
theorem negLog_nonneg {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) : 0 ≤ negLog p := by
  unfold negLog
  have hlog : Real.log p ≤ 0 := Real.log_nonpos hp0.le hp1
  linarith

/-- Multiplicative confidence maps to additive cost under `negLog`. -/
theorem negLog_mul_eq_add {p₁ p₂ : ℝ} (h₁ : 0 < p₁) (h₂ : 0 < p₂) :
    negLog (p₁ * p₂) = negLog p₁ + negLog p₂ := by
  unfold negLog
  rw [Real.log_mul h₁.ne' h₂.ne']
  ring

/-- Higher interaction probability yields lower or equal edge cost. -/
theorem negLog_antitone {p₁ p₂ : ℝ} (h₁ : 0 < p₁) (hle : p₁ ≤ p₂) :
    negLog p₂ ≤ negLog p₁ := by
  unfold negLog
  have hlog : Real.log p₁ ≤ Real.log p₂ := Real.log_le_log h₁ hle
  linarith

/-- Joint pathway confidence is strictly positive when all edge probabilities are positive. -/
theorem pathProb_pos : ∀ {ps : List ℝ}, (∀ p ∈ ps, 0 < p) → 0 < pathProb ps
  | [], _ => by simp [pathProb]
  | p :: rest, h => by
    have hp : 0 < p := h p (by simp)
    have hr : 0 < pathProb rest := pathProb_pos (fun q hq ↦ h q (by simp [hq]))
    simpa [pathProb] using mul_pos hp hr

/-- Additive path weight equals `-ln(∏ p_i)`. -/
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

/-- Budget `B = -ln τ` retains iff joint pathway probability satisfies `∏ p_i ≥ τ`. -/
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

/-- Raising edge weights never lowers any single pathway's cost. -/
theorem knockout_pathWeight_mono {E : Type*} {w w' : E → ℝ}
    (hle : ∀ e, w e ≤ w' e) :
    ∀ (P : List E), (P.map w).sum ≤ (P.map w').sum
  | [] => by simp
  | e :: rest => by
    simp only [List.map_cons, List.sum_cons]
    exact add_le_add (hle e) (knockout_pathWeight_mono hle rest)

/-- Raising edge weights never lowers minimum cost across a nonempty finite path family. -/
theorem knockout_minWeight_mono {E : Type*} {w w' : E → ℝ}
    (hle : ∀ e, w e ≤ w' e) (paths : Finset (List E)) (hpaths : paths.Nonempty) :
    paths.inf' hpaths (fun P ↦ (P.map w).sum) ≤ paths.inf' hpaths (fun P ↦ (P.map w').sum) := by
  refine Finset.le_inf' hpaths _ (fun P hP ↦ ?_)
  exact le_trans (Finset.inf'_le (fun Q ↦ (Q.map w).sum) hP) (knockout_pathWeight_mono hle P)

/-- Single multi-source solve seeded from `D` yields exact Guney target-averaged `d_c(D, T)`. -/
theorem guney_proximity_exact {V : Type*} (T D : Finset V) (hD : D.Nonempty)
    (dist : V → V → ℝ) (d0 : V → ℝ) (M : V → ℝ)
    (hsolve : ∀ t ∈ T, M t = D.inf' hD (fun s ↦ dist t s)) :
    (∑ t ∈ T, (d0 t + M t)) / (T.card : ℝ) =
      (∑ t ∈ T, (d0 t + D.inf' hD (fun s ↦ dist t s))) / (T.card : ℝ) := by
  congr 1
  refine Finset.sum_congr rfl (fun t ht ↦ ?_)
  rw [hsolve t ht]

/-- Under symmetric `dist`, forward seeding from `D` equals `min_{s ∈ D} dist(t, s)`. -/
theorem guney_undirected_symm {V : Type*} (D : Finset V) (hD : D.Nonempty)
    (dist : V → V → ℝ) (hsym : ∀ u v, dist u v = dist v u) (t : V) :
    D.inf' hD (fun s ↦ dist s t) = D.inf' hD (fun s ↦ dist t s) := by
  exact Finset.inf'_congr hD rfl (fun s _ ↦ hsym s t)

/-- Single multi-source solve seeded from `T` with potentials `d0` yields exact `d_c'(T, D)`. -/
theorem affinity_proximity_exact {V : Type*} (T D : Finset V) (hT : T.Nonempty)
    (dist : V → V → ℝ) (d0 : V → ℝ) (D_ms : V → ℝ)
    (hsolve : ∀ v ∈ D, D_ms v = T.inf' hT (fun t ↦ d0 t + dist t v)) :
    (∑ v ∈ D, D_ms v) / (D.card : ℝ) =
      (∑ v ∈ D, T.inf' hT (fun t ↦ d0 t + dist t v)) / (D.card : ℝ) := by
  congr 1
  exact Finset.sum_congr rfl hsolve

/-- Tight shortest-path edges with `p ∈ (0, 1)` strictly increase distance labels. -/
theorem brandes_dag_strict_order {du dw p : ℝ} (hp0 : 0 < p) (hp1 : p < 1)
    (htight : du + negLog p = dw) : du < dw := by
  unfold negLog at htight
  have hlog : Real.log p < 0 := Real.log_neg hp0 hp1
  linarith

/-- Nonempty walks of strictly increasing tight edges satisfy `d u < d v` (no cycles). -/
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

/-- Bidirectional ALT landmark lower bound is admissible under directed triangle inequalities. -/
theorem alt_landmark_admissible {V : Type*} (dist : V → V → ℝ) (L u t : V)
    (htri₁ : dist L t ≤ dist L u + dist u t)
    (htri₂ : dist u L ≤ dist u t + dist t L) :
    max (dist L t - dist L u) (dist u L - dist t L) ≤ dist u t := by
  exact max_le (by linarith) (by linarith)

/-- Menche/Cheng module separation `s_AB` is symmetric (`s_AB = s_BA`). -/
theorem menche_separation_symm (sum_ab sum_ba card_a card_b d_aa d_bb : ℝ) :
    (sum_ab + sum_ba) / (card_a + card_b) - (d_aa + d_bb) / 2 =
      (sum_ba + sum_ab) / (card_b + card_a) - (d_bb + d_aa) / 2 := by
  ring

/-- FIFO slope bound `-(t₂ - t₁) ≤ w t₂ - w t₁` implies arrival monotonicity. -/
theorem fifo_arrival_mono (w : ℝ → ℝ) {t₁ t₂ : ℝ}
    (hfifo : -(t₂ - t₁) ≤ w t₂ - w t₁) :
    t₁ + w t₁ ≤ t₂ + w t₂ := by
  linarith

end BpathBio
