import Roster

namespace FixedQ630

-- Kernel reduction of the entire frozen roster. No native_decide.
set_option maxRecDepth 8192 in
set_option maxHeartbeats 2000000 in
theorem actual_mesh : meshOK 560 15707963267949 520 roster = true := by decide

-- A compressed run can include both sectors only when their seam is an
-- original leaf endpoint, an integral number of angle steps from its start.
def seamAligned (r : Run) : Bool :=
  decide (5000000000000 ≤ r.start ∨ r.stop ≤ 5000000000000 ∨
    (5000000000000 - r.start) % r.step = 0)

set_option maxRecDepth 8192 in
set_option maxHeartbeats 2000000 in
theorem actual_angle_seam : roster.all (fun s => s.runs.all seamAligned) = true := by decide

theorem physical_cap : Real.pi / 2 ≤ (15707963267949 : ℝ) / 10000000000000 := by
  linarith [Real.pi_lt_d20]

-- The hypotheses quantify over the actual, unsliced leaf endpoints. A leaf
-- appearing in more than one refined state slab needs the same local result.
def LocalBoxes (P : ℝ → ℝ → Prop) : Prop :=
  ∀ s ∈ roster, ∀ r ∈ s.runs, ∀ i < r.count, ∀ p θ : ℝ,
    (r.clo : ℝ) ≤ (2*p - 1)*2000 → (2*p - 1)*2000 ≤ (r.chi : ℝ) →
    ((r.start + i*r.step : Nat) : ℝ) ≤ θ*10000000000000 →
    θ*10000000000000 ≤ ((r.start + (i+1)*r.step : Nat) : ℝ) →
    θ ≤ Real.pi / 2 → P p θ

theorem q630_fixed {P : ℝ → ℝ → Prop} (localProof : LocalBoxes P)
    {p θ : ℝ} (hp : 63/100 ≤ p) (hq : p ≤ 16/25)
    (ht : 0 ≤ θ) (hu : θ ≤ Real.pi / 2) : P p θ := by
  let Q : ℝ → ℝ → Prop := fun x y => x = (2*p-1)*2000 → y = θ*10000000000000 → P p θ
  have point : Q ((2*p-1)*2000) (θ*10000000000000) := by
    apply mesh_cover actual_mesh (by decide)
    · norm_num
      linarith
    · norm_num
      linarith
    · linarith
    · norm_num
      linarith [physical_cap]
    · intro s hs r hr i hi x y xlo xhi ylo yhi ex ey
      subst x
      subst y
      exact localProof s hs r hr i hi p θ xlo xhi ylo yhi hu
  exact point rfl rfl

theorem bandI_seam : (2*(16/25) - 1 : ℝ) = bandIStart := by
  norm_num [bandIStart]

theorem lower_endpoint : (2*(63/100) - 1 : ℝ) = 13/50 := by norm_num

-- The upper construction supplies its existing all-settings result separately.
theorem join_upper {P : ℝ → ℝ → Prop} (localProof : LocalBoxes P)
    (upper : ∀ p θ : ℝ, bandIStart ≤ 2*p-1 → p ≤ 1 → 0 ≤ θ → θ ≤ Real.pi/2 → P p θ)
    {p θ : ℝ} (hp : 63/100 ≤ p) (hq : p ≤ 1) (ht : 0 ≤ θ) (hu : θ ≤ Real.pi/2) :
    P p θ := by
  by_cases split : p ≤ 16/25
  · exact q630_fixed localProof hp split ht hu
  · exact upper p θ (by linarith [bandI_seam]) hq ht hu

-- Structural rejection using the very same checker and actual source roster.
example : meshOK 560 15707963267949 520 roster.tail = false := by decide

def loseFirstRun : List Slab → List Slab
  | [] => []
  | s :: ss => { s with runs := s.runs.tail } :: ss

example : meshOK 560 15707963267949 520 (loseFirstRun roster) = false := by decide

#print axioms actual_mesh
#print axioms actual_angle_seam
#print axioms q630_fixed
#print axioms bandI_seam
#print axioms join_upper

end FixedQ630
