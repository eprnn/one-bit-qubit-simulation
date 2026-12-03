import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith

/- The roster is run-length encoded. One run represents precisely count original
   boxes with equal angle widths and the same original state endpoints. -/
namespace FixedQ630

structure Run where
  clo : Nat
  chi : Nat
  start : Nat
  step : Nat
  count : Nat
  deriving Repr, DecidableEq

structure Slab where
  lo : Nat
  hi : Nat
  runs : List Run
  deriving Repr, DecidableEq

def Run.stop (r : Run) := r.start + r.count * r.step

def runOK (cl ch cap : Nat) : Nat → List Run → Bool
  | prev, [] => decide (prev = cap)
  | prev, r :: rs => decide (r.clo ≤ cl ∧ ch ≤ r.chi ∧ prev = r.start ∧
      0 < r.step ∧ 0 < r.count) && runOK cl ch cap r.stop rs

def meshOK (upper cap : Nat) : Nat → List Slab → Bool
  | prev, [] => decide (prev = upper)
  | prev, s :: ss => decide (prev = s.lo ∧ s.lo < s.hi ∧ s.runs ≠ []) &&
      runOK s.lo s.hi cap 0 s.runs && meshOK upper cap s.hi ss

abbrev HoldsOn (P : ℝ → ℝ → Prop) (r : Run) : Prop :=
  ∀ i < r.count, ∀ x y : ℝ, (r.clo : ℝ) ≤ x → x ≤ (r.chi : ℝ) →
    ((r.start + i * r.step : Nat) : ℝ) ≤ y →
    y ≤ ((r.start + (i + 1) * r.step : Nat) : ℝ) → P x y

private theorem fine_cover {a d n : Nat} (hn : 0 < n) {y : ℝ}
    (hlo : (a : ℝ) ≤ y) (hhi : y ≤ ((a + n*d : Nat) : ℝ)) :
    ∃ i < n, ((a + i*d : Nat) : ℝ) ≤ y ∧
      y ≤ ((a + (i+1)*d : Nat) : ℝ) := by
  induction n with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 0
    · subst k
      exact ⟨0, by decide, by simpa using hlo, by simpa using hhi⟩
    · by_cases h : y ≤ ((a + k*d : Nat) : ℝ)
      · obtain ⟨i, hi, h1, h2⟩ := ih (by omega) h
        exact ⟨i, by omega, h1, h2⟩
      · exact ⟨k, Nat.lt_succ_self k, le_of_not_ge h, hhi⟩

private theorem runs_cover {cl ch cap prev : Nat} {rs : List Run} {x y : ℝ}
    (valid : runOK cl ch cap prev rs = true) (ne : rs ≠ [])
    (xlo : (cl : ℝ) ≤ x) (xhi : x ≤ (ch : ℝ))
    (ylo : (prev : ℝ) ≤ y) (yhi : y ≤ (cap : ℝ))
    {P : ℝ → ℝ → Prop} (localProof : ∀ r ∈ rs, HoldsOn P r) : P x y := by
  induction rs generalizing prev with
  | nil => exact False.elim (ne rfl)
  | cons r rs ih =>
    simp only [runOK, Bool.and_eq_true, decide_eq_true_eq] at valid
    obtain ⟨⟨hc, hd, he, _, hn⟩, tailOK⟩ := valid
    subst prev
    by_cases hy : y ≤ (r.stop : ℝ)
    · obtain ⟨i, hi, h1, h2⟩ := fine_cover hn ylo hy
      exact localProof r List.mem_cons_self i hi x y
        (le_trans (by exact_mod_cast hc) xlo) (le_trans xhi (by exact_mod_cast hd)) h1 h2
    · have hne : rs ≠ [] := by
        intro h
        subst rs
        simp only [runOK, decide_eq_true_eq] at tailOK
        exact hy (tailOK.symm ▸ yhi)
      exact ih tailOK hne (le_of_not_ge hy) (fun r' hr => localProof r' (List.mem_cons_of_mem _ hr))

theorem mesh_cover {upper cap prev : Nat} {ss : List Slab} {x y : ℝ}
    (valid : meshOK upper cap prev ss = true) (ne : ss ≠ [])
    (xlo : (prev : ℝ) ≤ x) (xhi : x ≤ (upper : ℝ))
    (ylo : 0 ≤ y) (yhi : y ≤ (cap : ℝ))
    {P : ℝ → ℝ → Prop} (localProof : ∀ s ∈ ss, ∀ r ∈ s.runs, HoldsOn P r) : P x y := by
  induction ss generalizing prev with
  | nil => exact False.elim (ne rfl)
  | cons s ss ih =>
    simp only [meshOK, Bool.and_eq_true, decide_eq_true_eq] at valid
    obtain ⟨⟨⟨he, _, hr⟩, rv⟩, tailOK⟩ := valid
    subst prev
    by_cases hx : x ≤ (s.hi : ℝ)
    · exact runs_cover rv hr xlo hx (by simpa using ylo) yhi (localProof s List.mem_cons_self)
    · have hne : ss ≠ [] := by
        intro h
        subst ss
        simp only [meshOK, decide_eq_true_eq] at tailOK
        exact hx (tailOK.symm ▸ xhi)
      exact ih tailOK hne (le_of_not_ge hx) (fun s' hs => localProof s' (List.mem_cons_of_mem _ hs))

end FixedQ630
