import Mathlib

/-!
# Exact cutoff arithmetic, parameter joins and finite Hall reductions for PC-283

Mathematical notation and equations follow the public proof, §§2–4.
-/

namespace PC283

open Finset
open scoped BigOperators

/-- Rational cutoff in the coordinate `c = 2p - 1`. -/
def cutoff : ℚ := 63 / 100

/-- The first 48 odd Taylor terms, followed by the geometric tail bound of §4. -/
def atanhUpper : ℚ :=
  ((List.range 48).map fun j => cutoff ^ (2 * j + 1) / (2 * j + 1 : ℕ)).sum +
    cutoff ^ (97 : ℕ) / (97 * (1 - cutoff ^ (2 : ℕ)))

def surplusUpper : ℚ :=
  -cutoff + (1 - cutoff ^ (2 : ℕ)) * atanhUpper / cutoff

set_option maxRecDepth 20000 in
set_option maxHeartbeats 1000000 in
/-- Exact rational Hall margin at the analytic cutoff. -/
theorem cutoff_margin :
    (1 - cutoff ^ (2 : ℕ)) * (1 - cutoff) ^ (2 : ℕ) - surplusUpper > 28055 / 10000000 := by
  decide +kernel

set_option maxRecDepth 20000 in
set_option maxHeartbeats 1000000 in
/-- Exact rational positivity of the north density bound at the cutoff. -/
theorem cutoff_density : 0 < 2 * (1 - cutoff) - 4 * surplusUpper := by
  decide +kernel

/-- Real inverse hyperbolic tangent for the domain used in the proof. -/
noncomputable def realAtanh (c : ℝ) : ℝ :=
  (Real.log (1+c) - Real.log (1-c)) / 2

noncomputable def realSurplus (c : ℝ) : ℝ :=
  -c + (1-c^2) * realAtanh c / c

private noncomputable def atanhTerm (c : ℝ) (n : ℕ) : ℝ :=
  c ^ (2*n+1) / ((2*n+1 : ℕ) : ℝ)

private theorem atanh_hasSum (c : ℝ) (hc : |c| < 1) :
    HasSum (atanhTerm c) (realAtanh c) := by
  convert (Real.hasSum_log_sub_log_of_abs_lt_one hc).mul_left (1/2 : ℝ) using 1
  · ext n
    simp only [atanhTerm, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_one]
    ring
  · unfold realAtanh
    ring

set_option maxRecDepth 20000 in
/-- The Taylor series plus geometric tail used in the exact cutoff calculation
    bounds the real inverse hyperbolic tangent. -/
theorem atanh_le_rational_cutoff : realAtanh (cutoff : ℝ) ≤ (atanhUpper : ℝ) := by
  let c : ℝ := cutoff
  have hc₀ : 0 ≤ c := by norm_num [c, cutoff]
  have hc₁ : c < 1 := by norm_num [c, cutoff]
  have hc₂ : c ^ 2 < 1 := by nlinarith
  have hsum := atanh_hasSum c (by rwa [abs_of_nonneg hc₀])
  have hgeom : HasSum (fun n : ℕ => (c^97/97) * (c^2)^n) (c^97/(97*(1-c^2))) := by
    convert (hasSum_geometric_of_lt_one (sq_nonneg c) hc₂).mul_left (c^97/97) using 1
    simp only [div_eq_mul_inv, mul_inv_rev]
    ring
  have hterm (n : ℕ) : atanhTerm c (n+48) ≤ (c^97/97) * (c^2)^n := by
    have hexp : 2*(n+48)+1 = 97+2*n := by omega
    calc
      atanhTerm c (n+48) ≤ c^(2*(n+48)+1) / 97 := by
        unfold atanhTerm
        apply div_le_div_of_nonneg_left (pow_nonneg hc₀ _) (by norm_num)
        exact_mod_cast (show 97 ≤ 2*(n+48)+1 by omega)
      _ = (c^97/97) * (c^2)^n := by
        rw [hexp, pow_add, pow_mul]
        ring
  have htailSum : Summable (fun n => atanhTerm c (n+48)) :=
    (summable_nat_add_iff 48).2 hsum.summable
  have htail : (∑' n, atanhTerm c (n+48)) ≤ c^97/(97*(1-c^2)) := by
    rw [← hgeom.tsum_eq]
    exact htailSum.tsum_le_tsum hterm hgeom.summable
  change realAtanh c ≤ (atanhUpper : ℝ)
  rw [← (hsum.summable.sum_add_tsum_nat_add 48).trans hsum.tsum_eq]
  have hcast : (atanhUpper : ℝ) =
      (∑ n ∈ range 48, atanhTerm c n) + c^97/(97*(1-c^2)) := by
    unfold atanhUpper
    rw [Rat.cast_add, Rat.cast_list_sum, List.map_map]
    push_cast
    rw [← List.toFinset_range, List.sum_toFinset _ List.nodup_range]
    congr 2
    exact List.map_congr_left (by simp [atanhTerm, c])
  rw [hcast]
  exact add_le_add_left htail _

/-- Bounds at the real analytic cutoff, with the series bound discharged. -/
theorem real_cutoff_bounds :
    let c : ℝ := cutoff
    (28055/10000000 < (1-c^2)*(1-c)^2 - realSurplus c) ∧
      (0 < 2*(1-c) - 4*realSurplus c) := by
  dsimp only
  let c : ℝ := cutoff
  have hc₀ : 0 < c := by norm_num [c, cutoff]
  have hscale : 0 ≤ 1 - c^2 := by norm_num [c, cutoff]
  have heb : realSurplus c ≤ (surplusUpper : ℝ) := by
    unfold realSurplus surplusUpper
    push_cast
    exact add_le_add_left
      (div_le_div_of_nonneg_right
        (mul_le_mul_of_nonneg_left atanh_le_rational_cutoff hscale) hc₀.le) _
  have hm : (28055/10000000 : ℝ) < (1-c^2)*(1-c)^2 - (surplusUpper : ℝ) := by
    have h := Rat.cast_lt (K := ℝ) |>.2 cutoff_margin
    push_cast at h
    exact h
  have hd : (0 : ℝ) < 2*(1-c) - 4*(surplusUpper : ℝ) := by
    have h := Rat.cast_lt (K := ℝ) |>.2 cutoff_density
    push_cast at h
    exact h
  constructor <;> linarith

private theorem atanh_ge_self (c : ℝ) (hc₀ : 0 ≤ c) (hc₁ : c < 1) :
    c ≤ realAtanh c := by
  have hh := atanh_hasSum c (by rwa [abs_of_nonneg hc₀])
  have h := hh.summable.le_tsum 0 fun n _ => div_nonneg (pow_nonneg hc₀ _) (by positivity)
  rw [hh.tsum_eq] at h
  simpa [atanhTerm] using h

private theorem atanh_deriv (c : ℝ) (hc₀ : 0 ≤ c) (hc₁ : c < 1) :
    HasDerivAt realAtanh (1/(1-c^2)) c := by
  have ha := (hasDerivAt_const c (1 : ℝ)).add (hasDerivAt_id c)
  have hb := (hasDerivAt_const c (1 : ℝ)).sub (hasDerivAt_id c)
  have hplus := (Real.hasDerivAt_log (x := 1+c) (by linarith)).comp c ha
  have hminus := (Real.hasDerivAt_log (x := 1-c) (by linarith)).comp c hb
  convert (hplus.sub hminus).div_const 2 using 1
  simp only [zero_add, zero_sub, mul_one]
  have ha' : 1+c ≠ 0 := by linarith
  have hb' : 1-c ≠ 0 := by linarith
  have hc' : 1-c^2 ≠ 0 := by nlinarith
  field_simp
  ring

private theorem surplus_deriv (c : ℝ) (hc₀ : 0 < c) (hc₁ : c < 1) :
    HasDerivAt realSurplus (-(1+(c^2)⁻¹)*realAtanh c+c⁻¹-1) c := by
  have hrewrite : realSurplus = fun t => (t⁻¹-t)*realAtanh t-t := by
    funext t
    by_cases ht : t = 0
    · simp [ht, realSurplus]
    · unfold realSurplus
      field_simp
      ring
  rw [hrewrite]
  have hcoeff := (hasDerivAt_inv hc₀.ne').sub (hasDerivAt_id c)
  convert (hcoeff.mul (atanh_deriv c hc₀.le hc₁)).sub (hasDerivAt_id c) using 1
  have hc' : 1-c^2 ≠ 0 := by nlinarith
  simp only [Pi.sub_apply, id_eq]
  field_simp
  ring

/-- The derivative upper bound used for both analytic scalar inequalities. -/
theorem surplus_deriv_bound (c : ℝ) (hc₀ : 0 < c) (hc₁ : c < 1) :
    -(1+(c^2)⁻¹)*realAtanh c+c⁻¹-1 ≤ -1-c := by
  have hcoef : 0 ≤ 1+(c^2)⁻¹ := by positivity
  have hmul := mul_le_mul_of_nonneg_left (atanh_ge_self c hc₀.le hc₁) hcoef
  have hid : (1+(c^2)⁻¹)*c = c+c⁻¹ := by
    field_simp
  rw [hid] at hmul
  linarith

private theorem triangle_deriv (c : ℝ) :
    HasDerivAt (fun t : ℝ => (1-t^2)*(1-t)^2) (-2*(1-c)^2*(1+2*c)) c := by
  have h₁ := (hasDerivAt_const c (1 : ℝ)).sub (hasDerivAt_pow 2 c)
  have h₂ := ((hasDerivAt_const c (1 : ℝ)).sub (hasDerivAt_id c)).pow 2
  convert h₁.mul h₂ using 1
  simp only [Pi.sub_apply, Pi.pow_apply, id_eq, Nat.cast_ofNat, Nat.reduceSub, pow_one]
  ring

/-- The two scalar analytic bounds increase on the continuation interval. -/
theorem analytic_scalar_monotonicity :
    StrictMonoOn (fun c : ℝ => (1-c^2)*(1-c)^2 - realSurplus c) (Set.Ico (cutoff : ℝ) 1) ∧
    StrictMonoOn (fun c : ℝ => 2*(1-c) - 4*realSurplus c) (Set.Ico (cutoff : ℝ) 1) := by
  have hcut : (cutoff : ℝ) = 63/100 := by norm_num [cutoff]
  have hdomain (c : ℝ) (hc : c ∈ Set.Ico (cutoff : ℝ) 1) :
      0 < c ∧ c < 1 := ⟨by linarith [hc.1], hc.2⟩
  have hm (c : ℝ) (hc : c ∈ Set.Ico (cutoff : ℝ) 1) :=
    (triangle_deriv c).sub (surplus_deriv c (hdomain c hc).1 hc.2)
  have hn (c : ℝ) (hc : c ∈ Set.Ico (cutoff : ℝ) 1) :=
    (((hasDerivAt_const c (1 : ℝ)).sub (hasDerivAt_id c)).const_mul 2).sub
      ((surplus_deriv c (hdomain c hc).1 hc.2).const_mul 4)
  constructor
  · apply strictMonoOn_of_deriv_pos (convex_Ico _ _)
    · exact fun c hc => (hm c hc).continuousAt.continuousWithinAt
    · intro c hc
      have h := interior_subset hc
      have h₁ : c < 1 := h.2
      have h₀ : 0 < c := (hdomain c h).1
      have hsq : (1-c)^2 ≤ ((37 : ℝ)/100)^2 :=
        pow_le_pow_left₀ (by linarith) (by linarith [h.1]) 2
      have hmul : (1-c)^2*(1+2*c) ≤ ((37 : ℝ)/100)^2*3 :=
        mul_le_mul hsq (by linarith) (by positivity) (by positivity)
      have heq := (hm c h).deriv
      change deriv (fun t : ℝ => (1-t^2)*(1-t)^2 - realSurplus t) c = _ at heq
      rw [heq]
      linarith [surplus_deriv_bound c h₀ h₁]
  · apply strictMonoOn_of_deriv_pos (convex_Ico _ _)
    · exact fun c hc => (hn c hc).continuousAt.continuousWithinAt
    · intro c hc
      have h := interior_subset hc
      have h₁ : c < 1 := h.2
      have h₀ : 0 < c := (hdomain c h).1
      have heq := (hn c h).deriv
      change deriv (fun t : ℝ => 2*(1-t) - 4*realSurplus t) c = _ at heq
      rw [heq]
      linarith [surplus_deriv_bound c h₀ h₁]

/-- §4's scalar Hall margin and proposal density bounds throughout the analytic range. -/
theorem analytic_scalar_bounds (c : ℝ) (hc : (cutoff : ℝ) ≤ c) (h₁ : c < 1) :
    (28055/10000000 < (1-c^2)*(1-c)^2 - realSurplus c) ∧
      (0 < 2*(1-c) - 4*realSurplus c) := by
  have hcut : (cutoff : ℝ) ∈ Set.Ico (cutoff : ℝ) 1 := ⟨le_rfl, hc.trans_lt h₁⟩
  have hmem : c ∈ Set.Ico (cutoff : ℝ) 1 := ⟨hc, h₁⟩
  exact ⟨real_cutoff_bounds.1.trans_le
      (analytic_scalar_monotonicity.1.monotoneOn hcut hmem hc),
    real_cutoff_bounds.2.trans_le (analytic_scalar_monotonicity.2.monotoneOn hcut hmem hc)⟩

set_option maxHeartbeats 1000000 in
/-- Exact rational endpoints transcribed from the seven certificate stdout files. -/
def certificateRows : List (ℚ × ℚ) := [
  -- extensions/ramp_gap_main.txt
  (2/5, 401/1000), (401/1000, 201/500), (201/500, 403/1000),
  (403/1000, 101/250), (101/250, 81/200), (81/200, 813/2000),
  (813/2000, 51/125), (51/125, 819/2000), (819/2000, 411/1000),
  (411/1000, 1653/4000), (1653/4000, 831/2000), (831/2000, 1671/4000),
  (1671/4000, 21/50),
  -- extensions/ramp_join.txt
  (21/50, 421/1000), (421/1000, 211/500), (211/500, 423/1000),
  (423/1000, 53/125), (53/125, 17/40), (17/40, 213/500),
  (213/500, 427/1000), (427/1000, 107/250), (107/250, 429/1000),
  (429/1000, 43/100),
  -- extensions/ramp_bridge.txt
  (43/100, 54/125), (54/125, 217/500), (217/500, 109/250),
  (109/250, 219/500), (219/500, 11/25), (11/25, 221/500),
  (221/500, 111/250), (111/250, 89/200),
  -- extensions/ramp_upper.txt
  (89/200, 9/20), (9/20, 91/200), (91/200, 23/50),
  -- extensions/positivepart_full.txt
  (23/50, 231/500), (231/500, 58/125), (58/125, 233/500),
  (233/500, 117/250), (117/250, 47/100), (47/100, 59/125),
  (59/125, 237/500), (237/500, 119/250), (119/250, 239/500),
  (239/500, 12/25), (12/25, 241/500), (241/500, 121/250),
  (121/250, 243/500), (243/500, 61/125), (61/125, 49/100),
  (49/100, 123/250), (123/250, 247/500), (247/500, 62/125),
  (62/125, 249/500), (249/500, 1/2), (1/2, 251/500),
  (251/500, 63/125), (63/125, 253/500), (253/500, 127/250),
  (127/250, 51/100), (51/100, 64/125), (64/125, 257/500),
  (257/500, 129/250), (129/250, 259/500), (259/500, 13/25),
  -- extensions/clipped_main.txt
  (13/25, 261/500), (261/500, 131/250), (131/250, 263/500),
  (263/500, 66/125), (66/125, 53/100), (53/100, 133/250),
  (133/250, 267/500), (267/500, 67/125), (67/125, 269/500),
  (269/500, 27/50), (27/50, 271/500), (271/500, 68/125),
  (68/125, 273/500), (273/500, 137/250), (137/250, 11/20),
  (11/20, 69/125), (69/125, 277/500), (277/500, 139/250),
  (139/250, 279/500), (279/500, 14/25),
  -- original/weighted_range-full.txt
  (14/25, 141/250), (141/250, 71/125), (71/125, 143/250),
  (143/250, 72/125), (72/125, 29/50), (29/50, 73/125),
  (73/125, 147/250), (147/250, 74/125), (74/125, 149/250),
  (149/250, 3/5), (3/5, 151/250), (151/250, 76/125),
  (76/125, 153/250), (153/250, 77/125), (77/125, 31/50),
  (31/50, 78/125), (78/125, 157/250), (157/250, 79/125),
  (79/125, 159/250), (159/250, 16/25), (16/25, 161/250),
  (161/250, 81/125), (81/125, 163/250)
]

/-- Check each next lower endpoint and positive width, including the final endpoint. -/
def rowsJoin (lo hi : ℚ) : List (ℚ × ℚ) → Bool
  | [] => lo == hi
  | (a,b) :: remaining => (lo == a) && decide (a < b) && rowsJoin b hi remaining

set_option maxRecDepth 20000 in
set_option maxHeartbeats 1000000 in
/-- All 107 rows make one exact chain covering the numerical interval. -/
theorem certificate_adjacency :
    certificateRows.length = 107 ∧ rowsJoin (2/5) (163/250) certificateRows = true := by
  decide +kernel

set_option maxHeartbeats 1000000 in
/-- The six new ramp runs in order from the lower endpoint. -/
def lowerCertificateRows : List (ℚ × ℚ) := [
  -- E2.txt
  (8/25, 1281/4000), (1281/4000, 641/2000), (641/2000, 1283/4000),
  (1283/4000, 321/1000), (321/1000, 257/800), (257/800, 643/2000),
  (643/2000, 1287/4000), (1287/4000, 161/500), (161/500, 1289/4000),
  (1289/4000, 129/400), (129/400, 1291/4000), (1291/4000, 323/1000),
  (323/1000, 1293/4000), (1293/4000, 647/2000), (647/2000, 259/800),
  (259/800, 81/250), (81/250, 1297/4000), (1297/4000, 649/2000),
  (649/2000, 1299/4000), (1299/4000, 13/40),
  -- E1.txt
  (13/40, 1301/4000), (1301/4000, 651/2000), (651/2000, 1303/4000),
  (1303/4000, 163/500), (163/500, 261/800), (261/800, 653/2000),
  (653/2000, 1307/4000), (1307/4000, 327/1000), (327/1000, 1309/4000),
  (1309/4000, 131/400), (131/400, 1311/4000), (1311/4000, 41/125),
  (41/125, 1313/4000), (1313/4000, 657/2000), (657/2000, 263/800),
  (263/800, 329/1000), (329/1000, 1317/4000), (1317/4000, 659/2000),
  (659/2000, 1319/4000), (1319/4000, 33/100),
  -- D.txt
  (33/100, 661/2000), (661/2000, 331/1000), (331/1000, 663/2000),
  (663/2000, 83/250), (83/250, 133/400), (133/400, 333/1000),
  (333/1000, 667/2000), (667/2000, 167/500), (167/500, 669/2000),
  (669/2000, 67/200), (67/200, 671/2000), (671/2000, 42/125),
  (42/125, 673/2000), (673/2000, 337/1000), (337/1000, 27/80),
  (27/80, 169/500), (169/500, 677/2000), (677/2000, 339/1000),
  (339/1000, 679/2000), (679/2000, 17/50),
  -- C.txt
  (17/50, 341/1000), (341/1000, 171/500), (171/500, 343/1000),
  (343/1000, 43/125), (43/125, 69/200), (69/200, 173/500),
  (173/500, 347/1000), (347/1000, 87/250), (87/250, 349/1000),
  (349/1000, 7/20), (7/20, 351/1000), (351/1000, 44/125),
  (44/125, 353/1000), (353/1000, 177/500), (177/500, 71/200),
  (71/200, 89/250), (89/250, 357/1000), (357/1000, 179/500),
  (179/500, 359/1000), (359/1000, 9/25),
  -- B.txt
  (9/25, 181/500), (181/500, 91/250), (91/250, 183/500),
  (183/500, 46/125), (46/125, 37/100), (37/100, 93/250),
  (93/250, 187/500), (187/500, 47/125), (47/125, 189/500),
  (189/500, 19/50),
  -- A.txt
  (19/50, 191/500), (191/500, 48/125), (48/125, 193/500),
  (193/500, 97/250), (97/250, 39/100), (39/100, 49/125),
  (49/125, 197/500), (197/500, 99/250), (99/250, 199/500),
  (199/500, 2/5)
]

set_option maxRecDepth 20000 in
set_option maxHeartbeats 1000000 in
/-- The 100 added rows join exactly at the original numerical lower endpoint. -/
theorem lower_certificate_adjacency :
    lowerCertificateRows.length = 100 ∧ rowsJoin (8/25) (2/5) lowerCertificateRows = true := by
  decide +kernel

set_option maxRecDepth 20000 in
set_option maxHeartbeats 1000000 in
/-- The combined numerical interval is one chain of 207 rational rows. -/
theorem combined_certificate_adjacency :
    (lowerCertificateRows ++ certificateRows).length = 207 ∧
      rowsJoin (8/25) (163/250) (lowerCertificateRows ++ certificateRows) = true := by
  decide +kernel

/-- The seven interval-certificate ranges in the coordinate `c`, in replay order. -/
noncomputable def numericBands : List (ℝ × ℝ) :=
  [(2/5, 21/50), (21/50, 43/100), (43/100, 89/200), (89/200, 23/50),
   (23/50, 13/25), (13/25, 14/25), (14/25, 163/250)]

/-- Every covered parameter is in one of the seven bands or in the analytic range. -/
theorem parameter_joins (p : ℝ) (hp : 7/10 ≤ p) (hp' : p ≤ 1) :
    let c := 2 * p - 1
    (∃ endpoints ∈ numericBands, endpoints.1 ≤ c ∧ c ≤ endpoints.2) ∨
      ((cutoff : ℝ) ≤ c ∧ c ≤ 1) := by
  dsimp only
  have hc : (2 : ℝ)/5 ≤ 2*p-1 := by linarith
  by_cases h : 2*p-1 ≤ (21 : ℝ)/50
  · exact Or.inl ⟨(2/5,21/50), by simp [numericBands], hc, h⟩
  by_cases h₂ : 2*p-1 ≤ (43 : ℝ)/100
  · exact Or.inl ⟨(21/50,43/100), by simp [numericBands], le_of_not_ge h, h₂⟩
  by_cases h₃ : 2*p-1 ≤ (89 : ℝ)/200
  · exact Or.inl ⟨(43/100,89/200), by simp [numericBands], le_of_not_ge h₂, h₃⟩
  by_cases h₄ : 2*p-1 ≤ (23 : ℝ)/50
  · exact Or.inl ⟨(89/200,23/50), by simp [numericBands], le_of_not_ge h₃, h₄⟩
  by_cases h₅ : 2*p-1 ≤ (13 : ℝ)/25
  · exact Or.inl ⟨(23/50,13/25), by simp [numericBands], le_of_not_ge h₄, h₅⟩
  by_cases h₆ : 2*p-1 ≤ (14 : ℝ)/25
  · exact Or.inl ⟨(13/25,14/25), by simp [numericBands], le_of_not_ge h₅, h₆⟩
  by_cases h₇ : 2*p-1 ≤ (163 : ℝ)/250
  · exact Or.inl ⟨(14/25,163/250), by simp [numericBands], le_of_not_ge h₆, h₇⟩
  · right
    norm_num [cutoff]
    constructor <;> linarith

/-- Numerical intervals, in the order of the 13 certificate runs. -/
noncomputable def combinedNumericBands : List (ℝ × ℝ) :=
  [(8/25, 13/40), (13/40, 33/100), (33/100, 17/50),
    (17/50, 9/25), (9/25, 19/50), (19/50, 2/5)] ++ numericBands

/-- Each parameter from `p=33/50` is in the extended numerical range
    or the analytic range. -/
theorem combined_parameter_joins (p : ℝ) (hp : 33/50 ≤ p) (hp' : p ≤ 1) :
    let c := 2*p-1
    (∃ endpoints ∈ combinedNumericBands, endpoints.1 ≤ c ∧ c ≤ endpoints.2) ∨
      ((cutoff : ℝ) ≤ c ∧ c ≤ 1) := by
  dsimp only
  by_cases hp70 : 7/10 ≤ p
  · rcases parameter_joins p hp70 hp' with ⟨pair, hpair, hlo, hhi⟩ | han
    · exact Or.inl ⟨pair, List.mem_append_right _ hpair, hlo, hhi⟩
    · exact Or.inr han
  have hc : (8 : ℝ)/25 ≤ 2*p-1 := by linarith
  by_cases h : 2*p-1 ≤ (13 : ℝ)/40
  · exact Or.inl ⟨(8/25,13/40), by simp [combinedNumericBands], hc, h⟩
  by_cases h₂ : 2*p-1 ≤ (33 : ℝ)/100
  · exact Or.inl ⟨(13/40,33/100), by simp [combinedNumericBands], le_of_not_ge h, h₂⟩
  by_cases h₃ : 2*p-1 ≤ (17 : ℝ)/50
  · exact Or.inl ⟨(33/100,17/50), by simp [combinedNumericBands], le_of_not_ge h₂, h₃⟩
  by_cases h₄ : 2*p-1 ≤ (9 : ℝ)/25
  · exact Or.inl ⟨(17/50,9/25), by simp [combinedNumericBands], le_of_not_ge h₃, h₄⟩
  by_cases h₅ : 2*p-1 ≤ (19 : ℝ)/50
  · exact Or.inl ⟨(9/25,19/50), by simp [combinedNumericBands], le_of_not_ge h₄, h₅⟩
  exact Or.inl ⟨(19/50,2/5), by simp [combinedNumericBands], le_of_not_ge h₅, by linarith⟩

/-- The weighted band and the analytic range share the closed interval
    `p ∈ [163/200, 413/500]`. -/
theorem analytic_overlap (p : ℝ) :
    (163/200 ≤ p ∧ p ≤ 413/500) ↔
      ((14/25 ≤ 2*p-1 ∧ 2*p-1 ≤ 163/250) ∧ ((cutoff : ℝ) ≤ 2*p-1 ∧ 2*p-1 ≤ 1)) := by
  norm_num [cutoff]
  constructor
  · rintro ⟨hlo, hhi⟩
    exact ⟨⟨by linarith, by linarith⟩, by linarith, by linarith⟩
  · rintro ⟨⟨_, hhi⟩, hlo, _⟩
    exact ⟨by linarith, by linarith⟩

/-- §2 cut identity. `rA` and `dA` are the residual and difference masses on a cut;
    `dAc` is the difference mass on its complement. -/
theorem hall_slack (c ε v rA dA dAc : ℝ) (hd : dA + dAc = c + ε) :
    (c * v + rA) - (rA + dA - ε * v) * v =
      (1-v) * rA + v * dAc - ε * v * (1-v) := by
  rw [show dAc = c + ε - dA by linarith]
  ring

private theorem normalized_slack_nonneg (v rA dAc ε : ℝ)
    (hv₀ : 0 ≤ v) (hv₁ : v ≤ 1) (hr : 0 ≤ rA) (hdc : 0 ≤ dAc)
    (h : 0 < v → v < 1 → ε ≤ rA / v + dAc / (1-v)) :
    0 ≤ (1-v)*rA + v*dAc - ε*v*(1-v) := by
  rcases hv₀.eq_or_lt with hv | hv
  · simpa [← hv] using hr
  rcases hv₁.eq_or_lt with hv' | hv'
  · simpa [hv'] using hdc
  have hpos : 0 < 1-v := sub_pos.mpr hv'
  have scaled := mul_le_mul_of_nonneg_right (h hv hv') (mul_nonneg hv.le hpos.le)
  calc
    0 ≤ (rA/v + dAc/(1-v)) * (v*(1-v)) - ε * (v*(1-v)) := sub_nonneg.mpr scaled
    _ = (1-v)*rA + v*dAc - ε*v*(1-v) := by
      field_simp [hv.ne', hpos.ne']

/-- At the endpoints, nonnegative residual and difference masses suffice.
    On an interior cut, the normalized inequality implies the lower Hall bound. -/
theorem hall_lower_of_normalized (c ε v rA dA dAc : ℝ) (hd : dA + dAc = c + ε)
    (hv₀ : 0 ≤ v) (hv₁ : v ≤ 1) (hr : 0 ≤ rA) (hdc : 0 ≤ dAc)
    (h : 0 < v → v < 1 → ε ≤ rA / v + dAc / (1-v)) :
    (rA + dA - ε*v)*v ≤ c*v + rA := by
  apply sub_nonneg.mp
  rw [hall_slack _ _ _ _ _ _ hd]
  exact normalized_slack_nonneg v rA dAc ε hv₀ hv₁ hr hdc h

/-- Pointwise finite analogue of the minimum-integral lower bound in §4. -/
theorem finite_min_bound {α : Type*} [Fintype α] [DecidableEq α]
    (A : Finset α) (r d : α → ℝ) (v : ℝ) :
    (∑ i, min (r i / v) (d i / (1-v))) ≤
      (∑ i ∈ A, r i/v) + ∑ i ∈ univ \ A, d i/(1-v) := by
  rw [← sum_sdiff (subset_univ A) (f := fun i => min (r i/v) (d i/(1-v)))]
  exact add_le_add
    (sum_le_sum fun i _ => min_le_right _ _)
    (sum_le_sum fun i _ => min_le_left _ _) |>.trans_eq (add_comm _ _)

/-- Uniform finite Hall-tent estimate for a residual and its complement. -/
theorem finite_weighted_hall {α : Type*} [Fintype α] [DecidableEq α]
    (A : Finset α) (r d : α → ℝ) (c ε v : ℝ)
    (hD : ∑ i, d i = c+ε) (hr : ∀ i, 0 ≤ r i) (hd : ∀ i, 0 ≤ d i)
    (h₀ : 0 ≤ v) (h₁ : v ≤ 1)
    (htent : 0 < v → v < 1 → ε ≤ ∑ i, min (r i / v) (d i / (1-v))) :
    ((∑ i ∈ A, r i) + (∑ i ∈ A, d i) - ε*v)*v ≤ c*v + ∑ i ∈ A, r i := by
  apply hall_lower_of_normalized c ε v
    (∑ i ∈ A, r i) (∑ i ∈ A, d i) (∑ i ∈ univ \ A, d i)
  · rw [add_comm, sum_sdiff (subset_univ A), hD]
  · exact h₀
  · exact h₁
  · exact sum_nonneg fun i _ => hr i
  · exact sum_nonneg fun i _ => hd i
  · intro hv₀ hv₁
    have h := (htent hv₀ hv₁).trans (finite_min_bound A r d v)
    rwa [← sum_div, ← sum_div] at h

/-- Positive-part first law on a finite space, with baseline coefficient `k`.
    `r` is the residual and `E` its envelope. The first-law normalization
    forces the total corrected complement mass to be `a+k`. -/
theorem finite_positive_part_with_baseline {α : Type*} [Fintype α] [DecidableEq α]
    (A : Finset α) (r E ν : α → ℝ) (a k : ℝ)
    (hr : ∀ i, 0 ≤ r i) (henv : ∀ i, r i ≤ E i) (hν : ∀ i, 0 ≤ ν i)
    (hn : ∑ i, ν i = 1) (hR : ∑ i, r i = 1-k)
    (hμ : ∑ i, max (E i-a*ν i) 0 = 1)
    (htent : let v := ∑ i ∈ A, ν i
      0 < v → v < 1 → a ≤ ∑ i, min (r i / v)
        ((E i - r i + max (a*ν i - E i) 0) / (1-v))) :
    (∑ i ∈ A, max (E i-a*ν i) 0) * (∑ i ∈ A, ν i) ≤
      k*(∑ i ∈ A, ν i) + ∑ i ∈ A, r i := by
  let d : α → ℝ := fun i => E i - r i + max (a*ν i - E i) 0
  have hpoint (i : α) : max (E i - a*ν i) 0 = r i + d i - a*ν i := by
    dsimp [d]
    rcases le_total (a*ν i) (E i) with h | h
    · rw [max_eq_left (sub_nonneg.mpr h), max_eq_right (sub_nonpos.mpr h)]
      ring
    · rw [max_eq_right (sub_nonpos.mpr h), max_eq_left (sub_nonneg.mpr h)]
      ring
  have hD : ∑ i, d i = k+a := by
    simp_rw [hpoint] at hμ
    rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, hn, hR] at hμ
    linarith
  have hv : ∑ i ∈ A, ν i ≤ 1 := by
    rw [← hn]
    exact sum_le_sum_of_subset_of_nonneg (subset_univ A) fun i _ _ => hν i
  have hcut := finite_weighted_hall A r d k a (∑ i ∈ A, ν i)
    hD hr (fun i => add_nonneg (sub_nonneg.mpr (henv i)) (le_max_right _ _))
    (sum_nonneg fun i _ => hν i) hv htent
  simpa only [hpoint, sum_sub_distrib, sum_add_distrib, ← mul_sum] using hcut

/-- Positive-part cosine family, with baseline `k=c`. -/
theorem finite_positive_part_hall {α : Type*} [Fintype α] [DecidableEq α]
    (A : Finset α) (r G ν : α → ℝ) (a c : ℝ)
    (hr : ∀ i, 0 ≤ r i) (henv : ∀ i, r i ≤ G i) (hν : ∀ i, 0 ≤ ν i)
    (hn : ∑ i, ν i = 1) (hR : ∑ i, r i = 1-c)
    (hμ : ∑ i, max (G i-a*ν i) 0 = 1)
    (htent : let v := ∑ i ∈ A, ν i
      0 < v → v < 1 → a ≤ ∑ i, min (r i / v)
        ((G i - r i + max (a*ν i - G i) 0) / (1-v))) :
    (∑ i ∈ A, max (G i-a*ν i) 0) * (∑ i ∈ A, ν i) ≤
      c*(∑ i ∈ A, ν i) + ∑ i ∈ A, r i :=
  finite_positive_part_with_baseline A r G ν a c hr henv hν hn hR hμ htent

/-- Ramp-and-plateau family, with baseline `k=4c/g`, residual
    `r₀+b`, envelope `G+b`, and the normalized plateau backup `ν`. -/
theorem finite_ramp_hall {α : Type*} [Fintype α] [DecidableEq α]
    (A : Finset α) (r₀ G b ν : α → ℝ) (a c g : ℝ)
    (hr : ∀ i, 0 ≤ r₀ i + b i) (henv : ∀ i, r₀ i ≤ G i) (hν : ∀ i, 0 ≤ ν i)
    (hn : ∑ i, ν i = 1) (hR : ∑ i, (r₀ i+b i) = 1-4*c/g)
    (hμ : ∑ i, max (G i+b i-a*ν i) 0 = 1)
    (htent : let v := ∑ i ∈ A, ν i
      0 < v → v < 1 → a ≤ ∑ i, min ((r₀ i+b i) / v)
        ((G i+b i-(r₀ i+b i)+max (a*ν i-(G i+b i)) 0) / (1-v))) :
    (∑ i ∈ A, max (G i+b i-a*ν i) 0) * (∑ i ∈ A, ν i) ≤
      (4*c/g)*(∑ i ∈ A, ν i) + ∑ i ∈ A, (r₀ i+b i) :=
  finite_positive_part_with_baseline A (fun i => r₀ i+b i) (fun i => G i+b i) ν
    a (4*c/g) hr (fun i => add_le_add_right (henv i) (b i)) hν hn hR hμ htent

/-- The ramp switch gives unit backup mass under the north radial weight `dt/2`. -/
theorem ramp_normalization (g : ℝ) (hg : 4 ≤ g) :
    let T := 1 - Real.sqrt (1-4/g)
    g*(T-T^2/2)/2 = 1 := by
  dsimp only
  have hpos : 0 < g := by linarith
  have harg : 0 ≤ 1-4/g := sub_nonneg.mpr ((div_le_iff₀ hpos).mpr (by simpa using hg))
  have hs : g*(Real.sqrt (1-4/g))^2 = g-4 := by
    rw [Real.sq_sqrt harg]
    field_simp
  nlinarith only [hs]

/-- Clipped first law `μ = G - ε κ`. The pointwise bound
    `κ ≤ (α₀/M)ν` controls the subtraction penalty on every finite cut. -/
theorem finite_clipped_hall {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Finset ι) (r G κ ν : ι → ℝ) (c ε α₀ M : ℝ)
    (he : 0 ≤ ε) (hr : ∀ i, 0 ≤ r i) (hd : ∀ i, r i ≤ G i)
    (hκ : ∀ i, κ i ≤ (α₀/M)*ν i) (hν : ∀ i, 0 ≤ ν i)
    (hN : ∑ i, ν i = 1) (hR : ∑ i, r i = 1-c)
    (htent : let v := ∑ i ∈ A, ν i
      0 < v → v < 1 → ε*(α₀/M) ≤ ∑ i, min (r i / (1-v)) ((G i-r i) / v)) :
    let v := ∑ i ∈ A, ν i
    c*v + (∑ i ∈ A, r i) ≤ v+(1-v)*(∑ i ∈ A, (G i-ε*κ i)) := by
  let v := ∑ i ∈ A, ν i
  change c*v + (∑ i ∈ A, r i) ≤ v+(1-v)*(∑ i ∈ A, (G i-ε*κ i))
  have hv₀ : 0 ≤ v := sum_nonneg fun i _ => hν i
  have hv₁ : v ≤ 1 := by
    rw [← hN]
    exact sum_le_sum_of_subset_of_nonneg (subset_univ A) fun i _ _ => hν i
  have hK : ∑ i ∈ A, κ i ≤ (α₀/M)*v := by
    rw [mul_sum]
    exact sum_le_sum fun i _ => hκ i
  have hRsplit : (∑ i ∈ A, r i) + (∑ i ∈ univ \ A, r i) = 1-c := by
    rw [add_comm, sum_sdiff (subset_univ A), hR]
  have hbound :
      0 ≤ v*(∑ i ∈ univ \ A, r i) + (1-v)*(∑ i ∈ A, (G i-r i)) -
        (ε*(α₀/M))*(1-v)*(1-(1-v)) := by
    convert normalized_slack_nonneg (1-v) (∑ i ∈ univ \ A, r i)
      (∑ i ∈ A, (G i-r i)) (ε*(α₀/M))
      (sub_nonneg.mpr hv₁) (by linarith)
      (sum_nonneg fun i _ => hr i) (sum_nonneg fun i _ => sub_nonneg.mpr (hd i)) ?_ using 1
    · ring
    · intro hw₀ hw₁
      have h := finite_min_bound (univ \ A) r (fun i => G i-r i) (1-v)
      rw [sdiff_sdiff_eq_self (subset_univ A), ← sum_div, ← sum_div] at h
      simpa only [sub_sub_cancel] using (htent (by linarith) (by linarith)).trans
        (by simpa only [sub_sub_cancel] using h)
  have hp := mul_le_mul_of_nonneg_left hK (mul_nonneg (sub_nonneg.mpr hv₁) he)
  rw [sum_sub_distrib, ← mul_sum]
  rw [sum_sub_distrib] at hbound
  have hRsplit_scaled := congrArg (fun x => v*x) hRsplit
  dsimp only at hRsplit_scaled
  nlinarith only [hRsplit_scaled, hbound, hp]

/-- The cosine backup has density \(4t_+\). -/
theorem cosine_backup_density_nonnegative (t : ℝ) : 0 ≤ 4 * max t 0 :=
  mul_nonneg (by norm_num) (le_max_right _ _)

/-- The ramp switch \(T=1-\sqrt{1-4/g}\) is nonnegative. -/
theorem ramp_switch_nonnegative (g : ℝ) (hg : 4 ≤ g) :
    0 ≤ 1 - Real.sqrt (1-4/g) := by
  have hdiv : 0 ≤ 4/g := div_nonneg (by norm_num) (by linarith)
  have hsqrt := Real.sqrt_le_sqrt (sub_le_self (1 : ℝ) hdiv)
  rw [Real.sqrt_one] at hsqrt
  exact sub_nonneg.mpr hsqrt

/-- The ramp-and-plateau backup has density \(g\min(t_+,T)\). -/
theorem ramp_backup_density_nonnegative (g t : ℝ) (hg : 4 ≤ g) :
    let T := 1 - Real.sqrt (1-4/g)
    0 ≤ g * min (max t 0) T := by
  exact mul_nonneg (by linarith) (le_min (le_max_right _ _) (ramp_switch_nonnegative g hg))

/-- The positive-part cosine first density stays nonnegative at the
    normalization root, since the sign holds for every root coefficient. -/
theorem positive_part_first_density_nonnegative (G a t : ℝ) :
    0 ≤ max (G-a*(4*max t 0)) 0 :=
  le_max_right _ _

/-- The positive-part ramp first density has the same pointwise sign, using
    the shifted envelope \(G+4c(t-T)_+\) and the actual ramp backup. -/
theorem ramp_first_density_nonnegative (G a c g t : ℝ) :
    let T := 1 - Real.sqrt (1-4/g)
    0 ≤ max (G+4*c*max (t-T) 0 - a*(g*min (max t 0) T)) 0 :=
  le_max_right _ _

/-- The clipped first density is nonnegative when its cap mass \(M\)
    is at least one, as certified by the outward mass calculation. -/
theorem clipped_first_density_nonnegative (G ν α ε M : ℝ)
    (hG : 0 ≤ G) (hε : 0 < ε) (hM : 1 ≤ M) :
    0 ≤ G - ε*(min (α*ν) (G/ε)/M) := by
  have hMpos : 0 < M := by linarith
  apply sub_nonneg.mpr
  calc
    ε*(min (α*ν) (G/ε)/M) ≤ ε*((G/ε)/M) :=
      mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right (min_le_right _ _) hMpos.le) hε.le
    _ = G/M := by field_simp
    _ ≤ G := (div_le_iff₀ hMpos).mpr (by nlinarith only [mul_nonneg hG (sub_nonneg.mpr hM)])

/-- The radial envelope attains its lower bound \(2(1-c)\) at the poles. -/
theorem radial_envelope_lower (c t : ℝ) (hc₀ : 0 ≤ c) (hc₁ : c ≤ 1) (ht : |t| ≤ 1) :
    2*(1-c) ≤ 2*(Real.sqrt (1-c^2+c^2*t^2) - c*|t|) := by
  have hprod : 0 ≤ c*(1-c)*(1-|t|) :=
    mul_nonneg (mul_nonneg hc₀ (sub_nonneg.mpr hc₁)) (sub_nonneg.mpr ht)
  have hsq : (1-c+c*|t|)^2 ≤ 1-c^2+c^2*t^2 := by
    calc
      _ ≤ 1-c^2+c^2*|t|^2 := by nlinarith only [hprod]
      _ = _ := by rw [sq_abs]
  linarith only [Real.le_sqrt_of_sq_le hsq]

/-- §2 weighted first density \(E-\epsilon \nu\) is nonnegative
    given the scalar pole bound. In the numerical interval, the pole-bound
    input comes from the outward weighted certificate. -/
theorem weighted_first_density_nonnegative (c ε t : ℝ)
    (hc₀ : 0 ≤ c) (hc₁ : c ≤ 1) (ht : |t| ≤ 1) (hε : 0 ≤ ε)
    (hpole : 0 ≤ 2*(1-c)-4*ε) :
    0 ≤ 2*(Real.sqrt (1-c^2+c^2*t^2)-c*|t|) - ε*(4*max t 0) := by
  have htmax : max t 0 ≤ 1 := max_le ((le_abs_self t).trans ht) zero_le_one
  have hsub : ε*(4*max t 0) ≤ 4*ε := by
    nlinarith only [mul_le_mul_of_nonneg_left htmax hε]
  exact hpole.trans (sub_le_sub (radial_envelope_lower c t hc₀ hc₁ ht) hsub)

/-- The same weighted first-law sign follows in the analytic range
    from the proved scalar density bound. -/
theorem analytic_weighted_first_density_nonnegative (c t : ℝ)
    (hc : (cutoff : ℝ) ≤ c) (hc₁ : c < 1) (ht : |t| ≤ 1)
    (hε : 0 ≤ realSurplus c) :
    0 ≤ 2*(Real.sqrt (1-c^2+c^2*t^2)-c*|t|) - realSurplus c*(4*max t 0) := by
  have hc₀ : 0 ≤ c := le_trans (by norm_num [cutoff]) hc
  exact weighted_first_density_nonnegative c (realSurplus c) t hc₀ hc₁.le ht hε
    (analytic_scalar_bounds c hc hc₁).2.le

/-- When the rejection branch is used, its first density is the normalized
    envelope \(E/(1+\epsilon)\). The sign follows from the actual surplus
    formula throughout \(0<c<1\). -/
theorem rejection_first_density_nonnegative (c t : ℝ)
    (hc₀ : 0 < c) (hc₁ : c < 1) (ht : |t| ≤ 1) :
    0 ≤ 2*(Real.sqrt (1-c^2+c^2*t^2)-c*|t|)/(1+realSurplus c) := by
  have hpart : 0 ≤ (1-c^2)*realAtanh c/c :=
    div_nonneg (mul_nonneg (by nlinarith) (hc₀.le.trans (atanh_ge_self c hc₀.le hc₁))) hc₀.le
  have hnorm : 0 ≤ 1+realSurplus c := by unfold realSurplus; linarith
  exact div_nonneg (by linarith only [radial_envelope_lower c t hc₀.le hc₁.le ht, hc₁]) hnorm

/-- Finite product-law capacity of a cut. A pair can supply the cut exactly when
    at least one of its coordinates is in the cut. The omitted rectangle is
    the product of the complementary cut with itself. -/
theorem finite_incident_capacity {α : Type*} [Fintype α] [DecidableEq α]
    (A : Finset α) (μ ν : α → ℝ) (hμ : ∑ i, μ i = 1) (hν : ∑ i, ν i = 1) :
    (∑ q ∈ (univ : Finset (α × α)) \ ((univ \ A) ×ˢ (univ \ A)), μ q.1 * ν q.2) =
      1 - (∑ i ∈ univ \ A, μ i) * (∑ i ∈ univ \ A, ν i) := by
  rw [sum_sdiff_eq_sub (subset_univ _)]
  rw [← univ_product_univ, sum_product, sum_product]
  simp_rw [← mul_sum]
  rw [← sum_mul, ← sum_mul, hμ, hν, one_mul]

/-- §3 equivalence between the lower Hall bound and the finite routing cut bound.
    The latter is the demand on each set of cells bounded by the mass of pairs
    incident to it. -/
theorem finite_cut_equivalence {α : Type*} [Fintype α] [DecidableEq α]
    (μ ν F : α → ℝ) (hμ : ∑ i, μ i = 1) (hν : ∑ i, ν i = 1) (hF : ∑ i, F i = 1) :
    (∀ A : Finset α, (∑ i ∈ A, μ i) * (∑ i ∈ A, ν i) ≤ ∑ i ∈ A, F i) ↔
    (∀ A : Finset α, (∑ i ∈ A, F i) ≤
      ∑ q ∈ (univ : Finset (α × α)) \ ((univ \ A) ×ˢ (univ \ A)), μ q.1 * ν q.2) := by
  constructor
  · intro h A
    rw [finite_incident_capacity A μ ν hμ hν]
    have hc := h (univ \ A)
    rw [sum_sdiff_eq_sub (f := F) (subset_univ A), hF] at hc
    linarith
  · intro h A
    have hc := h (univ \ A)
    rw [finite_incident_capacity _ μ ν hμ hν, sdiff_sdiff_eq_self (subset_univ A),
      sum_sdiff_eq_sub (f := F) (subset_univ A), hF] at hc
    linarith

#print axioms cutoff_margin
#print axioms cutoff_density
#print axioms atanh_le_rational_cutoff
#print axioms real_cutoff_bounds
#print axioms surplus_deriv_bound
#print axioms analytic_scalar_monotonicity
#print axioms analytic_scalar_bounds
#print axioms certificate_adjacency
#print axioms lower_certificate_adjacency
#print axioms combined_certificate_adjacency
#print axioms parameter_joins
#print axioms combined_parameter_joins
#print axioms analytic_overlap
#print axioms hall_slack
#print axioms hall_lower_of_normalized
#print axioms finite_min_bound
#print axioms finite_weighted_hall
#print axioms finite_positive_part_with_baseline
#print axioms finite_positive_part_hall
#print axioms finite_ramp_hall
#print axioms ramp_normalization
#print axioms finite_clipped_hall
#print axioms cosine_backup_density_nonnegative
#print axioms ramp_switch_nonnegative
#print axioms ramp_backup_density_nonnegative
#print axioms positive_part_first_density_nonnegative
#print axioms ramp_first_density_nonnegative
#print axioms clipped_first_density_nonnegative
#print axioms radial_envelope_lower
#print axioms weighted_first_density_nonnegative
#print axioms analytic_weighted_first_density_nonnegative
#print axioms rejection_first_density_nonnegative
#print axioms finite_incident_capacity
#print axioms finite_cut_equivalence

end PC283
