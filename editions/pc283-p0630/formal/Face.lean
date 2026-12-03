import Mathlib.Tactic

namespace PrefixFace

/-- All indices below the pivot are full, one pivot has value u, and later
indices are empty. Initial and terminal profiles are included. -/
def cell (pivot j : ℕ) (u : ℝ) : ℝ :=
  if j < pivot then 1 else if j = pivot then u else 0

/-- The same face covers the fractional point and all its Bernoulli roundings.
This also gives the reverse face since a full cell has zero complement. -/
theorem prefix_face (pivot l h : ℕ) (hlt : l < h) :
    (∀ u, cell pivot h u = 0) ∨ (∀ u, 1 - cell pivot l u = 0) := by
  by_cases hp : pivot < h
  · exact Or.inl (fun u => by simp [cell, Nat.not_lt_of_ge hp.le, Nat.ne_of_gt hp])
  · exact Or.inr (fun u => by simp [cell, show l < pivot by omega])

def bit (b : Bool) : ℝ := if b then 1 else 0

theorem rounded_binary (pivot j : ℕ) (b : Bool) :
    cell pivot j (bit b) = 0 ∨ cell pivot j (bit b) = 1 := by
  by_cases a : j < pivot <;> by_cases e : j = pivot <;> cases b <;> simp [cell, bit, a, e]

def coin (p : ℝ) (b : Bool) : ℝ := if b then p else 1-p

def mean (p : ℝ) (f : Bool → ℝ) : ℝ := ∑ b, coin p b * f b

theorem mean_prefix (pivot j : ℕ) (p : ℝ) :
    mean p (fun b => cell pivot j (bit b)) = cell pivot j p ∧
    mean p (fun b => 1-cell pivot j (bit b)) = 1-cell pivot j p := by
  simp [mean, coin, cell, bit]
  split_ifs <;> simp

variable {B : Type*} [Fintype B] [DecidableEq B]

/-- Weighted finite sum over one independent Bernoulli choice per band. -/
def expect (p : B → ℝ) (f : (B → Bool) → ℝ) : ℝ :=
  ∑ w : B → Bool, (∏ i, coin (p i) (w i)) * f w

theorem product_mean (p : B → ℝ) (f : B → Bool → ℝ) :
    expect p (fun w => ∏ i, f i (w i)) = ∏ i, mean (p i) (f i) := by
  unfold expect mean
  rw [Fintype.prod_sum]
  simp only [Finset.prod_mul_distrib]

theorem normalized (p : B → ℝ) : expect p (fun _ => 1) = 1 := by
  simpa [mean, Fintype.sum_bool, coin] using product_mean p (fun _ _ => 1)

theorem vertex_nonnegative (p : B → ℝ) (hp : ∀ i, p i ∈ Set.Icc (0:ℝ) 1)
    (f : (B → Bool) → ℝ) (hf : ∀ w, 0 ≤ f w) : 0 ≤ expect p f := by
  apply Finset.sum_nonneg
  intro w _
  apply mul_nonneg _ (hf w)
  apply Finset.prod_nonneg
  intro i _
  cases h : w i <;> simp [coin] <;> linarith [(hp i).1, (hp i).2]

private def single (i : B) (f : Bool → ℝ) (j : B) (b : Bool) : ℝ :=
  if j=i then f b else 1

private theorem local_prod (i : B) (f : Bool → ℝ) (w : B → Bool) :
    (∏ j, single i f j (w j)) = f (w i) := by simp [single]

private theorem mean_single (p : B → ℝ) (i : B) (f : Bool → ℝ) :
    (∏ j, mean (p j) (single i f j)) = mean (p i) f := by
  calc
    _ = mean (p i) (single i f i) := by
      apply Finset.prod_eq_single i
      · intro j _ hj
        simp [single, hj, mean, coin]
      · simp
    _ = _ := by
      have eq : single i f i = f := by funext b; simp [single]
      rw [eq]

theorem unary_mean (p : B → ℝ) (i : B) (f : Bool → ℝ) :
    expect p (fun w => f (w i)) = mean (p i) f := by
  simpa only [local_prod, mean_single] using product_mean p (single i f)

theorem cross_mean (p : B → ℝ) (i j : B) (hij : i ≠ j) (f g : Bool → ℝ) :
    expect p (fun w => f (w i) * g (w j)) = mean (p i) f * mean (p j) g := by
  have point (k : B) :
      mean (p k) (fun b => single i f k b * single j g k b) =
      mean (p k) (single i f k) * mean (p k) (single j g k) := by
    by_cases hi : k=i <;> by_cases hj : k=j <;>
      simp_all [single, mean, coin]
  simpa only [Finset.prod_mul_distrib, local_prod, point, mean_single] using
    product_mean p (fun k b => single i f k b * single j g k b)

private theorem expect_sum {I : Type*} (p : B → ℝ) (s : Finset I)
    (f : I → (B → Bool) → ℝ) :
    expect p (fun w => ∑ i ∈ s, f i w) = ∑ i ∈ s, expect p (f i) := by
  unfold expect
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]

private theorem expect_scale (p : B → ℝ) (a : ℝ) (f : (B → Bool) → ℝ) :
    expect p (fun w => a * f w) = a * expect p f := by
  unfold expect
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro w _
  ring

private theorem expect_sub (p : B → ℝ) (f g : (B → Bool) → ℝ) :
    expect p (fun w => f w - g w) = expect p f - expect p g := by
  simp only [expect, mul_sub, Finset.sum_sub_distrib]

/-- Every finite unary-minus-cross-band quadratic equals its exact product-law
average over the binary assignments. Each node uses its own function of the
one coin shared across its band, and the endpoints of every edge lie in
distinct bands. This permits either the prefix or the reverse-prefix encoding. -/
theorem hall_expectation {N E : Type*} (nodes : Finset N) (edges : Finset E)
    (band : N → B) (left right : E → N) (off : ∀ e ∈ edges, band (left e) ≠ band (right e))
    (p : B → ℝ) (v : N → Bool → ℝ) (a : N → ℝ) (q : E → ℝ) :
    expect p (fun w => (∑ i ∈ nodes, a i * v i (w (band i))) -
      ∑ e ∈ edges, q e * (v (left e) (w (band (left e))) * v (right e) (w (band (right e))))) =
    (∑ i ∈ nodes, a i * mean (p (band i)) (v i)) -
      ∑ e ∈ edges, q e * (mean (p (band (left e))) (v (left e)) *
        mean (p (band (right e))) (v (right e))) := by
  rw [expect_sub, expect_sum, expect_sum]
  congr 1
  · apply Finset.sum_congr rfl
    intro i _
    rw [expect_scale, unary_mean]
  · apply Finset.sum_congr rfl
    intro e he
    rw [expect_scale, cross_mean _ _ _ (off e he)]

def polynomial {N E : Type*} (nodes : Finset N) (edges : Finset E)
    (left right : E → N) (a : N → ℝ) (q : E → ℝ) (z : N → ℝ) : ℝ :=
  (∑ i ∈ nodes, a i * z i) - ∑ e ∈ edges, q e * (z (left e) * z (right e))

def profile {N : Type*} (band : N → B) (pivot : B → ℕ) (idx : N → ℕ)
    (p : B → ℝ) (i : N) : ℝ := cell (pivot (band i)) (idx i) (p (band i))

/-- The two binary certificates imply a nonnegative common gap at each
fractional prefix point. The analytic cut estimates are exactly the last
two hypotheses, expressed as upper bounds on their finite polynomials. -/
theorem two_faces_suffice {N E : Type*} (nodes : Finset N) (edges : Finset E)
    (band : N → B) (left right : E → N) (off : ∀ e ∈ edges, band (left e) ≠ band (right e))
    (pivot : B → ℕ) (idx : N → ℕ) (l h : N) (hb : band l = band h) (hh : idx l < idx h)
    (p : B → ℝ) (hp : ∀ b, p b ∈ Set.Icc (0:ℝ) 1) (a d : N → ℝ) (q : E → ℝ)
    (gap : ℝ) :
    let z := profile band pivot idx
    let P := polynomial nodes edges left right a q
    let R := polynomial nodes edges left right d q
    (∀ w : B → Bool, z (bit ∘ w) h = 0 → 0 ≤ P (z (bit ∘ w))) →
    (∀ w : B → Bool, 1 - z (bit ∘ w) l = 0 → 0 ≤ R (fun i => 1-z (bit ∘ w) i)) →
    P (z p) ≤ gap → R (fun i => 1-z p i) ≤ gap → 0 ≤ gap := by
  dsimp only
  intro lower upper lowerBound upperBound
  rcases prefix_face (pivot (band h)) (idx l) (idx h) hh with lo | hi
  · apply le_trans _ lowerBound
    have nonneg := vertex_nonnegative p hp _ (fun w => lower w (lo _))
    have ev := hall_expectation nodes edges band left right off p
      (fun i b => cell (pivot (band i)) (idx i) (bit b)) a q
    have m (i : N) := (mean_prefix (pivot (band i)) (idx i) (p (band i))).1
    simp only [m] at ev
    exact nonneg.trans ev.le
  · apply le_trans _ upperBound
    have nonneg := vertex_nonnegative p hp _ (fun w => upper w (by
      simp only [profile, hb, Function.comp_apply]; exact hi _))
    have ev := hall_expectation nodes edges band left right off p
      (fun i b => 1-cell (pivot (band i)) (idx i) (bit b)) d q
    have m (i : N) := (mean_prefix (pivot (band i)) (idx i) (p (band i))).2
    simp only [m] at ev
    exact nonneg.trans ev.le

#print axioms prefix_face
#print axioms rounded_binary
#print axioms mean_prefix
#print axioms product_mean
#print axioms normalized
#print axioms vertex_nonnegative
#print axioms unary_mean
#print axioms cross_mean
#print axioms hall_expectation
#print axioms two_faces_suffice
end PrefixFace
