import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Exact rational cut certificates on a finite node type. -/

namespace PC283.Network

open scoped BigOperators

def bit (z : Bool) : ℚ := if z then 1 else 0

def crossing (x y : Bool) (a : ℚ) : ℚ := if x && !y then a else 0

theorem arc_flow_le_cut (x y : Bool) {f c : ℚ} (hf : 0 ≤ f) (hc : f ≤ c) :
    (bit x - bit y) * f ≤ crossing x y c := by
  cases x <;> cases y <;> simp [bit, crossing] <;> linarith

variable {V : Type*} [Fintype V]

/-- Every separating cut bounds a feasible flow's net source value. -/
theorem flow_le_cut [DecidableEq V] (s t : V) (x : V → Bool) (hs : x s = true) (ht : x t = false)
    (f c : V → V → ℚ) (v : ℚ)
    (hn : ∀ i j, 0 ≤ f i j) (hc : ∀ i j, f i j ≤ c i j)
    (balance : ∀ i, (∑ j, f i j) - (∑ j, f j i) =
      (if i = s then v else 0) - (if i = t then v else 0)) :
    v ≤ ∑ i, ∑ j, crossing (x i) (x j) (c i j) := by
  classical
  have source : (∑ i, bit (x i) * (if i = s then v else 0)) = v := by
    simp [mul_ite, hs, bit]
  have sink : (∑ i, bit (x i) * (if i = t then v else 0)) = 0 := by
    simp [mul_ite, ht, bit]
  calc
    v = ∑ i, bit (x i) * ((∑ j, f i j) - (∑ j, f j i)) := by
      simp only [balance, mul_sub, Finset.sum_sub_distrib, source, sink, sub_zero]
    _ = ∑ i, ∑ j, (bit (x i) - bit (x j)) * f i j := by
      simp only [mul_sub, sub_mul, Finset.mul_sum, Finset.sum_sub_distrib]
      rw [Finset.sum_comm (f := fun i j => bit (x i) * f j i)]
    _ ≤ _ := Finset.sum_le_sum fun i _ =>
      Finset.sum_le_sum fun j _ => arc_flow_le_cut (x i) (x j) (hn i j) (hc i j)

def unaryCut (b : ℚ) (z : Bool) : ℚ :=
  if z then max b 0 else max (-b) 0

theorem signed_unary (b : ℚ) (z : Bool) :
    unaryCut b z = max (-b) 0 + b * bit z := by
  cases z <;> by_cases h : 0 ≤ b <;>
    simp [unaryCut, bit, max_def] <;> split_ifs <;> linarith

theorem oriented_pair (x y : Bool) (a : ℚ) :
    crossing x y a = a * bit x - a * bit x * bit y := by
  cases x <;> cases y <;> simp [bit, crossing]

/-- One oriented matrix entry per original pair. Absent arcs have weight zero.
The source offset is the sum of all capacities from the negative unaries. -/
theorem polynomial_encoding (x : V → Bool) (α : V → ℚ) (a : V → V → ℚ) :
    (∑ i, unaryCut (α i - ∑ j, a i j) (x i)) +
      (∑ i, ∑ j, crossing (x i) (x j) (a i j)) =
    (∑ i, max (-(α i - ∑ j, a i j)) 0) +
      (∑ i, α i * bit (x i)) - ∑ i, ∑ j, a i j * bit (x i) * bit (x j) := by
  simp only [signed_unary, oriented_pair, sub_mul, Finset.sum_mul, Finset.sum_add_distrib,
    Finset.sum_sub_distrib]
  ring

/-- A hard directed arc crossing the assignment already costs more than the budget. -/
theorem hard_implication (x y : Bool) (h budget : ℚ)
    (large : budget < h) (affordable : crossing x y h ≤ budget) :
    x = true → y = true := by
  cases x <;> cases y <;> simp_all [crossing]
  linarith

#print axioms flow_le_cut
#print axioms polynomial_encoding
#print axioms hard_implication

end PC283.Network
