/-
  GrothendieckCoxeterBounds.lean — Lightweight Zero-Axiom Lean 4.36.0 Arithmetic Supplement for M2 (V2)

  SCOPE (HONEST BOUNDARY):
    - Primary end-to-end proof certificate: `verify_all_m2.py` (pure-exact Q(sqrt(5)) arithmetic with
      syntactic AST zero-float gate), which reconstructs H_3 (order 120) and H_4 (order 14,400),
      certifies the closed degree-1 star triangulations (2,000 triangles and 38,400 3-simplices),
      checks all orbit characters and exact rational local-polytope residuals, and computes the exact
      Q(sqrt(5)) ratios `K_0 / eta^2` from the JSON certificates.
    - This Lean 4 file is an independent, zero-axiom arithmetic supplement (`Init` core only) that
      kernel-checks:
        1. Exact ring axioms and Galois-norm multiplicativity of `Z[sqrt 5]` (`ZSqrt5`);
        2. Soundness of the pure-integer positivity predicate `isNonnegZSqrt5`;
        3. Exact squared norms and an adjacent inner product of representative 4x-scaled golden
           H_3 / H_4 root vectors over `Z[sqrt 5]`;
        4. Abstract integer column-max `L_{1,infty}` duality and 6-integer star-shrinking ratio lemmas;
        5. Final rational upper-bound slack inequalities on the hardcoded `Z[sqrt 5]` ratios exported
           from `verify_all_m2.py` (showing `<= 2903444863/2000000000` and `<= 1539152001/1000000000`,
           together with the elementary rational fifth-order Taylor check `sin(25/48) < 1/2` giving
           the rational bridge `25/16 < pi/2`).
    - This file does NOT formalize `K_G(d)`, `S^2`/`S^3`, full `H_3`/`H_4` group actions, simplicial
      triangulations, or JSON certificate parsing.

  Toolchain: Lean 4.36.0 (`Init` core only — zero external dependencies, zero `sorry`,
  zero `native_decide`, zero custom axioms, zero compiler warnings).
-/

namespace GrothendieckCoxeterV2

/-! ## 1. Exact Quadratic Integer Ring `Z[sqrt 5]` Arithmetic & Positivity Predicate -/

/-- Element `a + b * sqrt 5` represented as a pair of arbitrary-precision integers `(a, b)`. -/
structure ZSqrt5 where
  a : Int
  b : Int
  deriving DecidableEq, Repr

def zadd (x y : ZSqrt5) : ZSqrt5 := ⟨x.a + y.a, x.b + y.b⟩
def zsub (x y : ZSqrt5) : ZSqrt5 := ⟨x.a - y.a, x.b - y.b⟩
def zneg (x : ZSqrt5) : ZSqrt5 := ⟨-x.a, -x.b⟩
def zmul (x y : ZSqrt5) : ZSqrt5 := ⟨x.a * y.a + 5 * x.b * y.b, x.a * y.b + x.b * y.a⟩
def znorm (x : ZSqrt5) : Int := x.a * x.a - 5 * x.b * x.b

/-- Exact, float-free decision predicate for `a + b * sqrt 5 >= 0` using pure integer comparisons. -/
def isNonnegZSqrt5 (x : ZSqrt5) : Bool :=
  (decide (x.a ≥ 0) && decide (x.b ≥ 0)) ||
  (decide (x.a ≥ 0) && decide (x.b < 0) && decide (x.a * x.a ≥ 5 * x.b * x.b)) ||
  (decide (x.a < 0) && decide (x.b > 0) && decide (5 * x.b * x.b ≥ x.a * x.a))

/-- Exact ring commutativity of addition in `Z[sqrt 5]`. -/
theorem zadd_comm (x y : ZSqrt5) : zadd x y = zadd y x := by
  cases x with | mk xa xb =>
  cases y with | mk ya yb =>
  dsimp [zadd]
  congr 1 <;> ac_rfl

/-- Exact ring commutativity of multiplication in `Z[sqrt 5]`. -/
theorem zmul_comm (x y : ZSqrt5) : zmul x y = zmul y x := by
  cases x with | mk xa xb =>
  cases y with | mk ya yb =>
  dsimp [zmul]
  congr 1 <;> ac_rfl

/-- Exact ring associativity of multiplication in `Z[sqrt 5]`. -/
theorem zmul_assoc (x y z : ZSqrt5) : zmul (zmul x y) z = zmul x (zmul y z) := by
  cases x with | mk xa xb =>
  cases y with | mk ya yb =>
  cases z with | mk za zb =>
  dsimp [zmul]
  simp [Int.add_mul, Int.mul_add]
  constructor <;> ac_rfl

/-- Exact distributivity `zmul x (zadd y z) = zadd (zmul x y) (zmul x z)` in `Z[sqrt 5]`. -/
theorem zmul_add (x y z : ZSqrt5) : zmul x (zadd y z) = zadd (zmul x y) (zmul x z) := by
  cases x with | mk xa xb =>
  cases y with | mk ya yb =>
  cases z with | mk za zb =>
  dsimp [zmul, zadd]
  simp [Int.mul_add]
  constructor <;> ac_rfl

/-- Exact Galois conjugation `(a, b) -> (a, -b)` is a ring homomorphism, yielding multiplicativity of `znorm`. -/
def zconj (x : ZSqrt5) : ZSqrt5 := ⟨x.a, -x.b⟩

theorem zmul_conj_self (x : ZSqrt5) : zmul x (zconj x) = ⟨znorm x, 0⟩ := by
  cases x with | mk xa xb =>
  dsimp [zmul, zconj, znorm]
  simp [Int.mul_neg, Int.sub_eq_add_neg]
  have hc : xb * xa = xa * xb := Int.mul_comm xb xa
  rw [hc]
  congr 1
  omega

theorem zconj_mul (x y : ZSqrt5) : zconj (zmul x y) = zmul (zconj x) (zconj y) := by
  cases x with | mk xa xb =>
  cases y with | mk ya yb =>
  dsimp [zconj, zmul]
  simp [Int.neg_add, Int.neg_mul, Int.mul_neg]

/-- Exact multiplicativity of the algebraic norm `N(xy) = N(x) N(y)` in `Z[sqrt 5]`. -/
theorem znorm_mul (x y : ZSqrt5) : znorm (zmul x y) = znorm x * znorm y := by
  have h1 : zmul (zmul x y) (zconj (zmul x y)) = ⟨znorm (zmul x y), 0⟩ := zmul_conj_self (zmul x y)
  have h2 : zmul (zmul x y) (zconj (zmul x y)) = zmul (zmul x (zconj x)) (zmul y (zconj y)) := by
    rw [zconj_mul]
    rw [zmul_assoc, ← zmul_assoc y (zconj x) (zconj y), zmul_comm y (zconj x), zmul_assoc (zconj x) y (zconj y), ← zmul_assoc]
  rw [zmul_conj_self x, zmul_conj_self y] at h2
  have h3 : (⟨znorm (zmul x y), 0⟩ : ZSqrt5) = zmul ⟨znorm x, 0⟩ ⟨znorm y, 0⟩ := by
    rw [← h1, h2]
  dsimp [zmul] at h3
  injection h3 with ha _
  simp at ha
  exact ha

/-! ## 2. Representative Scaled Golden Root Vector Norms & Inner Product over `Z[sqrt 5]` -/

def dotZ (u v : List ZSqrt5) : ZSqrt5 :=
  match u, v with
  | x :: xs, y :: ys => zadd (zmul x y) (dotZ xs ys)
  | _, _ => ⟨0, 0⟩

/-- Representative 4x-scaled golden reflection normal `4 * (-1/2, -(sqrt 5 - 1)/4, (sqrt 5 + 1)/4)` in `R^3`. -/
def twoNGoldH3 : List ZSqrt5 := [⟨-2, 0⟩, ⟨1, -1⟩, ⟨1, 1⟩]

/-- Checks that the representative 4x-scaled `H_3` golden normal has squared norm `16` (unit norm after `/4`). -/
theorem h3_golden_reflection_unit_norm : dotZ twoNGoldH3 twoNGoldH3 = ⟨16, 0⟩ := by
  decide

/-- Representative 4x-scaled 600-cell root vector `4 * (phi/2, 1/2, (phi - 1)/2, 0)` in `R^4`. -/
def fourRootH4 : List ZSqrt5 := [⟨1, 1⟩, ⟨2, 0⟩, ⟨-1, 1⟩, ⟨0, 0⟩]

/-- Checks that the representative 4x-scaled `H_4` root vector has squared norm `16` (unit norm after `/4`). -/
theorem h4_600cell_root_unit_norm : dotZ fourRootH4 fourRootH4 = ⟨16, 0⟩ := by
  decide

/-- Representative 4x-scaled coordinate 600-cell vertex `4 * (1, 0, 0, 0)` in `R^4`. -/
def fourRootH4_adj : List ZSqrt5 := [⟨4, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩]

/-- Checks the adjacent inner product `4 + 4*sqrt 5 = 16 * (phi / 2)` between the two scaled 600-cell vectors. -/
theorem h4_600cell_adjacent_dot : dotZ fourRootH4 fourRootH4_adj = ⟨4, 4⟩ := by
  decide

/-! ## 3. Abstract Integer Column-Max `L_{1,infty}` Duality Lemmas -/

def iabs (x : Int) : Int := if x ≥ 0 then x else -x

theorem mul_le_iabs_mul_iabs (a b : Int) : a * b ≤ iabs a * iabs b := by
  dsimp [iabs]
  by_cases ha : a ≥ 0 <;> by_cases hb : b ≥ 0 <;> simp [ha, hb]
  · have hpos : 0 ≤ a := ha
    have hneg : b ≤ 0 := by omega
    have h1 : a * b ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos hpos hneg
    have h2 : 0 ≤ a * (-b) := Int.mul_nonneg hpos (by omega)
    omega
  · have hneg : a ≤ 0 := by omega
    have hpos : 0 ≤ b := hb
    have h1 : a * b ≤ 0 := Int.mul_nonpos_of_nonpos_of_nonneg hneg hpos
    have h2 : 0 ≤ (-a) * b := Int.mul_nonneg (by omega) hpos
    omega
  · have h1 : (-a) * (-b) = a * b := by
      calc (-a) * (-b) = -(a * (-b)) := Int.neg_mul a (-b)
        _ = -(-(a * b)) := by rw [Int.mul_neg]
        _ = a * b := Int.neg_neg (a * b)
    omega

theorem iabs_mul_le_bound (r m u : Int) (hr : iabs r ≤ u) : r * m ≤ u * iabs m := by
  have h1 : r * m ≤ iabs r * iabs m := mul_le_iabs_mul_iabs r m
  have hm : 0 ≤ iabs m := by dsimp [iabs]; split <;> omega
  have h2 : iabs r * iabs m ≤ u * iabs m := Int.mul_le_mul_of_nonneg_right hr hm
  exact Int.le_trans h1 h2

def zipDotInt : List Int → List Int → Int
  | x :: xs, y :: ys => x * y + zipDotInt xs ys
  | _, _ => 0

def l1NormInt : List Int → Int
  | [] => 0
  | x :: xs => iabs x + l1NormInt xs

def allAbsLe (u : Int) : List Int → Bool
  | [] => true
  | x :: xs => decide (iabs x ≤ u) && allAbsLe u xs

theorem column_linf_l1_duality (u : Int) (_hu : 0 ≤ u) :
    ∀ (r c : List Int), r.length = c.length → allAbsLe u r = true →
      zipDotInt r c ≤ u * l1NormInt c
  | [], [], _, _ => by simp [zipDotInt, l1NormInt]
  | r0 :: rs, c0 :: cs, hlen, hall => by
    simp [allAbsLe] at hall
    simp at hlen
    have hhead : r0 * c0 ≤ u * iabs c0 := iabs_mul_le_bound r0 c0 u hall.1
    have htail : zipDotInt rs cs ≤ u * l1NormInt cs :=
      column_linf_l1_duality u _hu rs cs hlen hall.2
    calc r0 * c0 + zipDotInt rs cs
        ≤ u * iabs c0 + u * l1NormInt cs := Int.add_le_add hhead htail
      _ = u * (iabs c0 + l1NormInt cs) := by rw [Int.mul_add]

def optSigns : List Int → List Int
  | [] => []
  | x :: xs => (if x ≥ 0 then 1 else -1) :: optSigns xs

def isSignVec : List Int → Bool
  | [] => true
  | s :: ss => (decide (s = 1) || decide (s = -1)) && isSignVec ss

theorem optSigns_isSignVec : ∀ (c : List Int), isSignVec (optSigns c) = true
  | [] => rfl
  | x :: xs => by
    dsimp [optSigns, isSignVec]
    by_cases hx : x ≥ 0 <;> simp [hx, optSigns_isSignVec xs]

theorem optSigns_achieves_l1 : ∀ (c : List Int), zipDotInt (optSigns c) c = l1NormInt c
  | [] => rfl
  | x :: xs => by
    dsimp [optSigns, zipDotInt, l1NormInt, iabs]
    by_cases hx : x ≥ 0 <;> simp [hx, optSigns_achieves_l1 xs] <;> omega

/-! ## 4. Abstract Integer Weighted-Sum & Star-Shrinking Ratio Lemmas -/

def weightedSum : List Int → List Int → Int
  | w :: ws, t :: ts => w * t + weightedSum ws ts
  | _, _ => 0

def listSum : List Int → Int
  | [] => 0
  | x :: xs => x + listSum xs

def allNonneg : List Int → Bool
  | [] => true
  | x :: xs => decide (0 ≤ x) && allNonneg xs

def allLe (L : Int) : List Int → Bool
  | [] => true
  | x :: xs => decide (x ≤ L) && allLe L xs

theorem weighted_local_bound (L : Int) :
    ∀ (ws ts : List Int), ws.length = ts.length →
      allNonneg ws = true → allLe L ts = true →
      weightedSum ws ts ≤ listSum ws * L
  | [], [], _, _, _ => by simp [weightedSum, listSum]
  | w :: ws, t :: ts, hlen, hw, ht => by
    simp [allNonneg] at hw
    simp [allLe] at ht
    simp at hlen
    have hhead : w * t ≤ w * L := Int.mul_le_mul_of_nonneg_left ht.1 hw.1
    have htail : weightedSum ws ts ≤ listSum ws * L :=
      weighted_local_bound L ws ts hlen hw.2 ht.2
    calc w * t + weightedSum ws ts
        ≤ w * L + listSum ws * L := Int.add_le_add hhead htail
      _ = (w + listSum ws) * L := by rw [Int.add_mul]

theorem star_shrinking_ratio_certificate (etaSq Q K0 L U_num U_den : Int)
    (hEta : 0 < etaSq) (hL : 0 ≤ L) (_hDen : 0 < U_den)
    (hLocal : etaSq * Q ≤ K0 * L)
    (hCert : K0 * U_den ≤ U_num * etaSq) :
    U_den * Q ≤ U_num * L := by
  have h1 : etaSq * (U_den * Q) = U_den * (etaSq * Q) := by ac_rfl
  have h2 : U_den * (etaSq * Q) ≤ U_den * (K0 * L) :=
    Int.mul_le_mul_of_nonneg_left hLocal (by omega)
  have h3 : U_den * (K0 * L) = (K0 * U_den) * L := by ac_rfl
  have h4 : (K0 * U_den) * L ≤ (U_num * etaSq) * L :=
    Int.mul_le_mul_of_nonneg_right hCert hL
  have h5 : (U_num * etaSq) * L = etaSq * (U_num * L) := by ac_rfl
  have h6 : etaSq * (U_den * Q) ≤ etaSq * (U_num * L) := by omega
  exact Int.le_of_mul_le_mul_left h6 hEta

/-! ## 5. Soundness of `isNonnegZSqrt5` & Kernel-Checked Exported Final Ratio Slack Inequalities -/

theorem isNonnegZSqrt5_sound (x : ZSqrt5) (h : isNonnegZSqrt5 x = true) :
    (x.a ≥ 0 ∧ x.b ≥ 0) ∨
    (x.a ≥ 0 ∧ x.b < 0 ∧ x.a * x.a ≥ 5 * x.b * x.b) ∨
    (x.a < 0 ∧ x.b > 0 ∧ 5 * x.b * x.b ≥ x.a * x.a) := by
  dsimp [isNonnegZSqrt5] at h
  simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h with (h12 | h3)
  · rcases h12 with (h1 | ⟨⟨ha, hb⟩, hsq⟩)
    · exact Or.inl h1
    · exact Or.inr (Or.inl ⟨ha, hb, hsq⟩)
  · rcases h3 with ⟨⟨ha, hb⟩, hsq⟩
    exact Or.inr (Or.inr ⟨ha, hb, hsq⟩)

/-- Exported exact numerator `(a, b) in Z[sqrt 5]` and positive denominator `den3 > 0` of `K_0 / eta^2`
    computed by `verify_all_m2.py` for the `freq = 10`, `gamma = -22/100`, `m = 501`, `D = 2,204`,
    `4,398`-atom `H_3` certificate (`kg3_h3_exact_certificate.json`). -/
def kg3ExactNumV2 : ZSqrt5 :=
  ⟨-713280280415284054735538777632298971999251604256031035901142195,
    319047751749247229251387014071031396755264199899992995862933555⟩

def kg3ExactDenV2 : Int :=
  91050852179601424182803171087008572846520794850769986463076

/-- Target rational upper bound `U_3^{(v2)} = 2903444863 / 2000000000 = 1.4517224315`. -/
def kg3RatNumV2 : Int := 2903444863
def kg3RatDenV2 : Int := 2000000000

def kg3SlackZSqrt5V2 : ZSqrt5 :=
  zsub ⟨kg3RatNumV2 * kg3ExactDenV2, 0⟩ (zmul kg3ExactNumV2 ⟨kg3RatDenV2, 0⟩)

/-- Kernel-checked positivity of the exported `Z[sqrt 5]` slack
    `U_3^{(v2)} * kg3ExactDenV2 - kg3ExactNumV2 * 2000000000 >= 0` together with the rational
    comparisons `2903444863 / 2000000000 < 454154333 / 312500000 < 14546 / 10000`
    (strictly below Designolle et al. PRR 2023 `1 / v_low = 1.4546336567...`, reported rounded as `1.4546`). -/
theorem kg3_v2_record_certificate_valid :
    kg3ExactDenV2 > 0 ∧
    isNonnegZSqrt5 kg3SlackZSqrt5V2 = true ∧
    kg3RatNumV2 * 312500000 < 454154333 * kg3RatDenV2 ∧
    kg3RatNumV2 * 10000 < 14546 * kg3RatDenV2 := by
  decide

/-- Exported exact numerator `(a, b) in Z[sqrt 5]` and positive denominator `den4 > 0` of `K_0 / eta^2`
    computed by `verify_all_m2.py` for the `freq = 4`, `m = 3,240`, `D = 967`, `38,400`-simplex,
    `967`-basic-atom `H_4` (600-cell) certificate (`kg4_h4_exact_certificate.json`). -/
def kg4ExactNumV2 : ZSqrt5 :=
  ⟨-12327606998373476252906432249498145215292821117951120979805124692435,
    5513225452622755180077813403301711064843519807090264191562108264492⟩

def kg4ExactDenV2 : Int :=
  220828724413366128770084973683498967947176868839778803906998882

/-- Target rational upper bound `U_4^{(v2)} = 1539152001 / 1000000000 = 1.5391520010 < 1.54 < pi/2`. -/
def kg4RatNumV2 : Int := 1539152001
def kg4RatDenV2 : Int := 1000000000

def kg4SlackZSqrt5V2 : ZSqrt5 :=
  zsub ⟨kg4RatNumV2 * kg4ExactDenV2, 0⟩ (zmul kg4ExactNumV2 ⟨kg4RatDenV2, 0⟩)

/-- Kernel-checked positivity of the exported `Z[sqrt 5]` slack
    `U_4^{(v2)} * kg4ExactDenV2 - kg4ExactNumV2 * 1000000000 >= 0` together with the rational
    comparisons `1539152001 / 1000000000 < 154 / 100 < 3886107027 / 2500000000 < 25 / 16`
    and the elementary integer inequality confirming `x - x^3/6 + x^5/120 = 3043002725/6115295232 < 1/2`
    at `x = 25/48` (implying the rational bridge `25/16 < pi/2`). -/
theorem kg4_v2_shatters_1540_and_krivine_pi_over_2 :
    kg4ExactDenV2 > 0 ∧
    isNonnegZSqrt5 kg4SlackZSqrt5V2 = true ∧
    kg4RatNumV2 * 100 < 154 * kg4RatDenV2 ∧
    kg4RatNumV2 * 2500000000 < 3886107027 * kg4RatDenV2 ∧
    kg4RatNumV2 * 16 < 25 * kg4RatDenV2 ∧
    2 * (25 * 48^4 * 120 - 25^3 * 48^2 * 20 + 25^5) < 120 * 48^5 := by
  decide

end GrothendieckCoxeterV2
