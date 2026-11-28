/-
  GrothendieckCoxeterBounds.lean — Lightweight Lean 4.36.0 Arithmetic Supplement (No Custom Axioms)

  SCOPE (HONEST BOUNDARY):
    - Primary end-to-end proof certificate: `verify_all_m2.py` (pure-exact Q(sqrt(5)) arithmetic with
      syntactic AST zero-float gate), which reconstructs H_3 (order 120) and H_4 (order 14,400),
      certifies the closed degree-1 star triangulations (2,000 triangles and 38,400 3-simplices),
      checks all orbit characters and exact rational local-polytope residuals, and computes both the
      plain star-shrinking ratios `K_fin / eta^2` and the unit-norm transfer + common-rotation
      averaging ratios `K_fin / (L_min^2 * lam)` over Q(sqrt(5)) from the JSON certificates.
    - This Lean 4 file is an independent arithmetic supplement (`Init` core only, no custom axioms)
      that kernel-checks:
        1. Exact ring axioms and Galois-norm multiplicativity of `Z[sqrt 5]` (`ZSqrt5`);
        2. Soundness of the pure-integer positivity predicate `isNonnegZSqrt5`;
        3. Exact squared norms and an adjacent inner product of representative 4x-scaled golden
           H_3 / H_4 root vectors over `Z[sqrt 5]`;
        4. Abstract integer column-max `L_{1,infty}` duality and 6-integer star-shrinking ratio lemmas;
        5. Final rational upper-bound slack inequalities on the hardcoded `Z[sqrt 5]` ratios exported
           from `verify_all_m2.py` for both plain star-shrinking (`<= 2903444863/2000000000` and
           `<= 1539152001/1000000000`) and unit-norm common-rotation averaging (`<= 1449093979/1000000000`
           and `<= 38336363/25000000`), together with the cleared-denominator rotation-parameter side
           conditions (`S^2 >= 1 - 2*a*h0 + a^2`, `lam > 0`) and the elementary fifth-order Taylor check
           `sin(25/48) < 1/2` giving the rational bridge `25/16 < pi/2`.
    - This file does NOT formalize `K_G(d)`, `S^2`/`S^3`, full `H_3`/`H_4` group actions, simplicial
      triangulations, common-rotation spherical integrals, or JSON certificate parsing.

  Toolchain: Lean 4.36.0 (`Init` core only — no external dependencies, no `sorry`,
  no `native_decide`, no custom axioms, no compiler warnings).
-/

namespace GrothendieckCoxeter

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

/-! ### 5a. Plain Star-Shrinking Rational Bound Checks (`H_3` freq = 10 & `H_4` freq = 4) -/

/-- Exported exact numerator `(a, b) in Z[sqrt 5]` and positive denominator `den3 > 0` of `K_fin / eta^2`
    computed by `verify_all_m2.py` for the `freq = 10`, `gamma = -22/100`, `m = 501`, `D = 2,204`,
    `4,398`-atom `H_3` certificate (`kg3_h3_exact_certificate.json`). -/
def kg3ExactNumV2 : ZSqrt5 :=
  ⟨-713280280415284054735538777632298971999251604256031035901142195,
    319047751749247229251387014071031396755264199899992995862933555⟩

def kg3ExactDenV2 : Int :=
  91050852179601424182803171087008572846520794850769986463076

/-- Target plain star-shrinking rational upper bound `U_3^{(plain)} = 2903444863 / 2000000000 = 1.4517224315`. -/
def kg3RatNumV2 : Int := 2903444863
def kg3RatDenV2 : Int := 2000000000

def kg3SlackZSqrt5V2 : ZSqrt5 :=
  zsub ⟨kg3RatNumV2 * kg3ExactDenV2, 0⟩ (zmul kg3ExactNumV2 ⟨kg3RatDenV2, 0⟩)

/-- Kernel-checked positivity of the exported `Z[sqrt 5]` plain star-shrinking slack for `K_G(3)`
    together with the rational comparisons `2903444863/2000000000 < 454154333/312500000 < 14546/10000`. -/
theorem kg3_v2_rational_bound_check :
    kg3ExactDenV2 > 0 ∧
    isNonnegZSqrt5 kg3SlackZSqrt5V2 = true ∧
    kg3RatNumV2 * 312500000 < 454154333 * kg3RatDenV2 ∧
    kg3RatNumV2 * 10000 < 14546 * kg3RatDenV2 := by
  decide

/-- Exported exact numerator `(a, b) in Z[sqrt 5]` and positive denominator `den4 > 0` of `K_fin / eta^2`
    computed by `verify_all_m2.py` for the `freq = 4`, `m = 3,240`, `D = 967`, `38,400`-simplex,
    `967`-atom `H_4` (600-cell) certificate (`kg4_h4_exact_certificate.json`). -/
def kg4ExactNumV2 : ZSqrt5 :=
  ⟨-12327606998373476252906432249498145215292821117951120979805124692435,
    5513225452622755180077813403301711064843519807090264191562108264492⟩

def kg4ExactDenV2 : Int :=
  220828724413366128770084973683498967947176868839778803906998882

/-- Target plain star-shrinking rational upper bound `U_4^{(plain)} = 1539152001 / 1000000000 = 1.5391520010`. -/
def kg4RatNumV2 : Int := 1539152001
def kg4RatDenV2 : Int := 1000000000

def kg4SlackZSqrt5V2 : ZSqrt5 :=
  zsub ⟨kg4RatNumV2 * kg4ExactDenV2, 0⟩ (zmul kg4ExactNumV2 ⟨kg4RatDenV2, 0⟩)

/-- Kernel-checked positivity of the exported `Z[sqrt 5]` plain star-shrinking slack for `K_G(4)`
    together with the rational comparisons `1539152001/1000000000 < 154/100 < 3886107027/2500000000 < 25/16`. -/
theorem kg4_v2_rational_bound_check :
    kg4ExactDenV2 > 0 ∧
    isNonnegZSqrt5 kg4SlackZSqrt5V2 = true ∧
    kg4RatNumV2 * 100 < 154 * kg4RatDenV2 ∧
    kg4RatNumV2 * 2500000000 < 3886107027 * kg4RatDenV2 ∧
    kg4RatNumV2 * 16 < 25 * kg4RatDenV2 := by
  decide

/-! ### 5b. Unit-Norm Transfer & Common-Rotation Averaging Rational Bound Checks (`S^2` & `S^3`) -/

/-- Common decimal scale `10^12` used for rational rotation-averaging parameters `h0`, `a`, and `S`. -/
def rotScale : Int := 1000000000000

/-- Exact `S^2` (`d = 3`, `H_3` freq = 10) rotation-averaging rational parameters at scale `10^12`:
    `h0 = 997480191165 / 10^12`, `a = 956 / 1000`, `S = 82181959654 / 10^12`. -/
def rot3H0Num : Int := 997480191165
def rot3ANum : Int := 956000000000
def rot3SNum : Int := 82181959654

/-- Cleared-denominator integer numerator `4 * rotScale^5 * lam_3` of the `S^2` rotation-averaging factor
    `lam_3 = b * alpha_lb + a * r - a * b - S * delta` with `b = alpha_lb = (1 + h0)/2`,
    `delta = (1 - h0)/2`, and `r = h0 + h0^3 * (1 - h0) / 4`. -/
def rot3LamNum : Int :=
  rotScale * rotScale * rotScale * (rotScale + rot3H0Num) * (rotScale + rot3H0Num)
  + rot3ANum * (4 * rotScale * rotScale * rotScale * rot3H0Num
      + rot3H0Num * rot3H0Num * rot3H0Num * (rotScale - rot3H0Num))
  - 2 * rotScale * rotScale * rotScale * rot3ANum * (rotScale + rot3H0Num)
  - 2 * rotScale * rotScale * rotScale * rot3SNum * (rotScale - rot3H0Num)

/-- Exported exact numerator `(a, b) in Z[sqrt 5]` and positive denominator `den3_rot > 0` of
    `K_fin / (L_min_sq * lam_3)` for `H_3` (`freq = 10`) from `verify_all_m2.py`. -/
def kg3RotExactNum : ZSqrt5 :=
  ⟨-28534445050116231685228433901221207353446000000000000000000000000000000000000000000000000,
    12773658058533768802716978769288248844986000000000000000000000000000000000000000000000000⟩

def kg3RotExactDen : Int :=
  19545102336261980579509299313179948827096256806711690136283465891069308508912347209369

/-- Target `S^2` rotation-averaging rational upper bound `U_3^{(rot)} = 1449093979 / 1000000000 = 1.449093979`. -/
def kg3RotRatNum : Int := 1449093979
def kg3RotRatDen : Int := 1000000000

def kg3RotSlackZSqrt5 : ZSqrt5 :=
  zsub ⟨kg3RotRatNum * kg3RotExactDen, 0⟩ (zmul kg3RotExactNum ⟨kg3RotRatDen, 0⟩)

/-- Kernel-checked `S^2` rotation-averaging parameter side conditions (`S^2 >= 1 - 2*a*h0 + a^2`,
    `lam_3 > 0`), `Z[sqrt 5]` ratio slack positivity (`<= 1449093979/1000000000`), and rational
    comparisons (`< 1.449100`, strictly below plain shrinking `1.4517224315`, and reciprocal `> 0.69`). -/
theorem kg3_v3_rational_bound_check :
    0 < rot3H0Num ∧ rot3H0Num < rotScale ∧
    0 < rot3ANum ∧ rot3ANum < rotScale ∧
    0 < rot3SNum ∧
    rot3SNum * rot3SNum ≥ rotScale * rotScale - 2 * rot3ANum * rot3H0Num + rot3ANum * rot3ANum ∧
    0 < rot3LamNum ∧
    kg3RotExactDen > 0 ∧
    isNonnegZSqrt5 kg3RotSlackZSqrt5 = true ∧
    kg3RotRatNum * 1000000 < 1449100 * kg3RotRatDen ∧
    kg3RotRatNum * kg3RatDenV2 < kg3RatNumV2 * kg3RotRatDen ∧
    kg3RotRatNum * 69 < 100 * kg3RotRatDen := by
  decide

/-- Exact `S^3` (`d = 4`, `H_4` freq = 4) rotation-averaging rational parameters at scale `10^12`:
    `h0 = 993289123145 / 10^12`, `a = 904 / 1000`, `S = 146113878033 / 10^12`. -/
def rot4H0Num : Int := 993289123145
def rot4ANum : Int := 904000000000
def rot4SNum : Int := 146113878033

/-- Cleared-denominator integer numerator `10 * rotScale^6 * lam_4` of the `S^3` rotation-averaging factor
    `lam_4 = b * alpha_lb + a * r - a * b - S * delta` with `b = (1 + h0)/2`, `delta = (1 - h0)/2`,
    `alpha_lb = (2 + 3*h0)/5`, and `r = h0 + h0^4 * (1 - h0) / 5`. -/
def rot4LamNum : Int :=
  rotScale * rotScale * rotScale * rotScale * (rotScale + rot4H0Num) * (2 * rotScale + 3 * rot4H0Num)
  + 2 * rot4ANum * (5 * rotScale * rotScale * rotScale * rotScale * rot4H0Num
      + rot4H0Num * rot4H0Num * rot4H0Num * rot4H0Num * (rotScale - rot4H0Num))
  - 5 * rotScale * rotScale * rotScale * rotScale * rot4ANum * (rotScale + rot4H0Num)
  - 5 * rotScale * rotScale * rotScale * rotScale * rot4SNum * (rotScale - rot4H0Num)

/-- Exported exact numerator `(a, b) in Z[sqrt 5]` and positive denominator `den4_rot > 0` of
    `K_fin / (L_min_sq * lam_4)` for `H_4` (`freq = 4`) from `verify_all_m2.py`. -/
def kg4RotExactNum : ZSqrt5 :=
  ⟨-237499223221493746919207800000000000000000000000000000000000000,
    106348705966969274636823720000000000000000000000000000000000000⟩

def kg4RotExactDen : Int :=
  198057807350160631424718741198759099068799266148685105421163

/-- Target `S^3` rotation-averaging rational upper bound `U_4^{(rot)} = 38336363 / 25000000 = 1.53345452`. -/
def kg4RotRatNum : Int := 38336363
def kg4RotRatDen : Int := 25000000

def kg4RotSlackZSqrt5 : ZSqrt5 :=
  zsub ⟨kg4RotRatNum * kg4RotExactDen, 0⟩ (zmul kg4RotExactNum ⟨kg4RotRatDen, 0⟩)

/-- Kernel-checked `S^3` rotation-averaging parameter side conditions (`S^2 >= 1 - 2*a*h0 + a^2`,
    `lam_4 > 0`), `Z[sqrt 5]` ratio slack positivity (`<= 38336363/25000000`), rational comparisons
    (`1.53345452 < 1.533456 < 1.539152001 < 1.54 < 25/16`), and the elementary fifth-order Taylor
    integer check confirming `x - x^3/6 + x^5/120 = 3043002725/6115295232 < 1/2` at `x = 25/48`
    (implying the rational bridge `25/16 < pi/2`). -/
theorem kg4_v3_rational_bound_check :
    0 < rot4H0Num ∧ rot4H0Num < rotScale ∧
    0 < rot4ANum ∧ rot4ANum < rotScale ∧
    0 < rot4SNum ∧
    rot4SNum * rot4SNum ≥ rotScale * rotScale - 2 * rot4ANum * rot4H0Num + rot4ANum * rot4ANum ∧
    0 < rot4LamNum ∧
    kg4RotExactDen > 0 ∧
    isNonnegZSqrt5 kg4RotSlackZSqrt5 = true ∧
    kg4RotRatNum * 1000000 < 1533456 * kg4RotRatDen ∧
    kg4RotRatNum * kg4RatDenV2 < kg4RatNumV2 * kg4RotRatDen ∧
    kg4RotRatNum * 100 < 154 * kg4RotRatDen ∧
    kg4RotRatNum * 16 < 25 * kg4RotRatDen ∧
    2 * (25 * 48^4 * 120 - 25^3 * 48^2 * 20 + 25^5) < 120 * 48^5 := by
  decide

end GrothendieckCoxeter
