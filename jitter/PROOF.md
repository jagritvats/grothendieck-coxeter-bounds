# Proof of the band-limited jitter bound for K_G(3)

This document proves the theorem that `verify.py` checks. It also says which facts are taken from the
literature and which software facts the computer check relies on. Steps that are not fully justified here are
marked **[TRUSTED]**: they rest on a cited theorem or on the correctness of a library routine.

## 0. Notation and definition

S² is the unit sphere in R³ and μ the rotation-invariant probability measure on it, so
`dμ = dz dφ / (4π)` in the coordinates `x = (√(1−z²) cos φ, √(1−z²) sin φ, z)`. P_l is the Legendre
polynomial with P_l(1) = 1.

**Definition.** K_G(3) is the smallest constant K such that for all m, n, every real m×n matrix M, and all
unit vectors x_i, y_j ∈ R³,

    Σ_ij M_ij ⟨x_i, y_j⟩  ≤  K · max_{s ∈ {±1}^m, t ∈ {±1}^n} Σ_ij M_ij s_i t_j .

## 1. Local models give upper bounds

**Lemma 1.** Let (Ω, ν) be a probability space. Let α, β : S² × Ω → [−1, 1] be measurable, and suppose
`∫ α(a,ω) β(b,ω) dν(ω) = η ⟨a,b⟩` for all a, b ∈ S², with η > 0. Then K_G(3) ≤ 1/η.

*Proof.* For a matrix M and unit vectors x_i, y_j:

    η Σ M_ij ⟨x_i,y_j⟩ = ∫ Σ M_ij α(x_i,ω) β(y_j,ω) dν(ω) ≤ sup_ω Σ M_ij α(x_i,ω) β(y_j,ω).

The function `(s,t) ↦ Σ M_ij s_i t_j` is multilinear on [−1,1]^m × [−1,1]^n, so its maximum is attained at
a vertex, i.e. at signs. ∎

Local randomness of either party can be averaged into α or β, which keeps the values in [−1, 1]. So below we
describe the models as randomised strategies.

## 2. Harmonic analysis facts used

**(H1)** For each l there is an orthonormal basis {Y_lm}, m = 1..2l+1, of the degree-l spherical harmonics in
L²(μ), consisting of the real functions

    Y_l0 = N_l0 P_l(z),   Y^c_lm = N_lm U_lm(z) cos(mφ),   Y^s_lm = N_lm U_lm(z) sin(mφ)   (1 ≤ m ≤ l),

with `U_lm(z) = (1−z²)^{m/2} P_l^{(m)}(z)` and `N_lm² = (2l+1)(2−δ_m0)(l−m)!/(l+m)!`.

*Proof.* Use `∫_{−1}^{1} U_lm² dz = (2/(2l+1))·(l+m)!/(l−m)!`, the standard associated Legendre
normalisation, together with `(1/2π)∫cos² = (1/2π)∫sin² = 1/2` for m ≥ 1 and `dμ = dz dφ/(4π)`.
Orthogonality across different (l, m) is standard. Completeness gives L²(μ) = ⊕_l H_l. **[TRUSTED: standard,
e.g. C. Müller, *Spherical Harmonics*, LNM 17 (1966).]** The verifier only needs these explicit formulas.

**(H2) Addition theorem.** `Σ_m Y_lm(x) Y_lm(y) = (2l+1) P_l(x·y)`. The left side is the reproducing kernel
of H_l in L²(μ), so it does not depend on the choice of orthonormal basis. **[TRUSTED: Müller, Thm 2.]**
In particular `Σ_m Y_lm(x)² = 2l+1`.

**(H3) Parity.** `Y_lm(−x) = (−1)^l Y_lm(x)`. This is immediate from (H1), since x → −x maps (z, φ) to
(−z, φ+π).

**(H4) Funk–Hecke.** For κ ∈ L¹([−1,1]) and Y ∈ H_l,

    ∫ κ(b·b') Y(b') dμ(b') = κ_l Y(b),     κ_l = (1/2) ∫_{−1}^{1} κ(t) P_l(t) dt.

**[TRUSTED: Müller, §5 (Funk–Hecke formula).]**

**(H5) Rotation average.** Let R be Haar-distributed on SO(3) and f, g ∈ L^∞(S²), with coefficients
f_lm = ∫ f Y_lm dμ (similarly g_lm). For all a, b ∈ S²,

    E_R[ f(Ra) g(Rb) ] = Σ_l c_l P_l(a·b),     c_l = Σ_m f_lm g_lm,

and the series converges absolutely and uniformly.

*Proof.*
1. SO(3) acts on each H_l by real orthogonal matrices D^l(R): `Y_lm(Ra) = Σ_k D^l_mk(R) Y_lk(a)`.
2. This representation is irreducible and of real type, i.e. absolutely irreducible. Schur orthogonality
   then gives `∫ D^l_mk D^{l'}_{m'k'} dR = δ_ll' δ_mm' δ_kk' /(2l+1)`.
3. Fix a. The map R ↦ Ra pushes Haar measure forward to μ. Hence the partial sums of `f(R·a) = Σ f_lm Y_lm(Ra)`
   converge in L²(dR), and likewise for g(R·b).
4. So E_R[f(Ra)g(Rb)] is the limit of the inner products of the partial sums. By step 2 that limit is
   `Σ_l Σ_m f_lm g_lm (1/(2l+1)) Σ_k Y_lk(a)Y_lk(b)`, which equals `Σ_l c_l P_l(a·b)` by (H2).
5. Convergence: |c_l| ≤ ‖f_l‖‖g_l‖, and Σ_l ‖f_l‖‖g_l‖ ≤ ‖f‖‖g‖ by Cauchy–Schwarz. With |P_l| ≤ 1 this
   gives absolute and uniform convergence.

**[TRUSTED: the representation theory in steps 1–2, which is standard.]** ∎

Equivalently, `c_l = ∫∫ f(x) (2l+1) P_l(x·y) g(y) dμ dμ`.

## 3. The strategies and their overlaps

The certificate fixes:
- a partition of the upper hemisphere into cells `C_ij = {zb[i+1] ≤ z ≤ zb[i]} × {2πj/nφ ≤ φ ≤ 2π(j+1)/nφ}`;
- sign patterns A_k, B_k on these cells, extended to S² by A(−x) = −A(x).

The extension is defined μ-almost everywhere: cell boundaries and the equator are null sets. Then:
- By (H3), f_lm = 0 for even l whenever f is odd. Hence c_l = 0 for even l.
- For odd l, A·Y_lm is even, so `a_lm = 2 Σ_ij A_ij ∫_{C_ij} Y_lm dμ`.
- Each cell integral factors as
  `∫_{C_ij} Y^c_lm dμ = (1/4π) · [N_lm ∫_{zb[i+1]}^{zb[i]} U_lm(z) dz] · [∫_{2πj/nφ}^{2π(j+1)/nφ} cos(mφ) dφ]`,
  and similarly for sin, and for m = 0 with constant φ-factor.

These are the quantities the verifier encloses (Section 7).

## 4. The jitter density

q = Σ_{odd l ≤ L} β_l P_l is an odd polynomial. Set `I = ∫_0^1 |q|` and assume I > 0. Define
`κ(t) = (|q(t)| + q(t)) / I`. Since q is odd, |q| is even, and:
- κ ≥ 0 and `(1/2)∫_{−1}^1 κ = (1/I)∫_0^1 |q| = 1`. So κ(b·b') dμ(b') is a probability measure in b', for
  each b. (In the polar angle around b, `dμ = (1/2) dt · dψ/2π` with t = b·b'.)
- For odd l, |q|·P_l is odd, so `κ_l = (1/(2I)) ∫ q P_l = Q_l / I`, where `Q_l = ∫_0^1 q P_l = β_l/(2l+1)`.
  This uses `(1/2)∫ P_k P_l = δ_kl/(2l+1)`.
- In particular `κ_1 = X/I`, with `X = ∫_0^1 t q`.
- `κ_l = 0` for odd l > L, by orthogonality, since deg q ≤ L.
- The even κ_l are irrelevant, because they multiply c_l = 0.

## 5. The models

**Model M_k.**
- Shared randomness: R Haar on SO(3).
- Alice outputs `A_k(R a)`.
- Bob draws b' with density κ(b·b') with respect to μ, independently of everything else, and outputs
  `B_k(R b')`.

Averaging Bob's draw, Bob's response is `β_R(b) = ∫ κ(b·b') B_k(Rb') dμ(b')`, which lies in [−1, 1]. By
Fubini, then (H5) applied to (A_k, B_k), then (H4) term by term (allowed by the uniform convergence in (H5)):

    E[α β] = ∫ κ(b·b') Σ_l c_l^k P_l(a·b') dμ(b') = Σ_{odd l ≤ L} (Q_l / I) c_l^k P_l(a·b).

**Model N (residuals).**
1. Write `s_l = Q_l r_l` with `r_l = Σ_k w_k c_l^k`, and `S = Σ_{odd 3≤l≤L} |s_l|`. Assume S > 0;
   otherwise skip this model.
2. Let `U(a) = ⊕_l √(|s_l|/S) · u_l(a)` and `V(b) = ⊕_l sign(s_l) √(|s_l|/S) · u_l(b)`, where
   `u_l(a) = (Y_lm(a)/√(2l+1))_m`. These are unit vectors by (H2), and by (H2) again
   `⟨U(a),V(b)⟩ = (1/S) Σ_l s_l P_l(a·b)`.
3. Krivine's construction (Section 6) gives ±1 strategies with correlation exactly `⟨U(a),V(b)⟩ / K_Kr`.
4. Mix it with independent uniformly random outputs, using weight K_Kr/K_R. This gives correlation
   `⟨U,V⟩/K_R` for any K_R ≥ K_Kr.
5. Negate Bob's output. The result is a local model with correlation `−(1/(S K_R)) Σ_l s_l P_l(a·b)`.

**Mixture.** Let `W = I Σ_k |w_k| + K_R S`.
- With probability `I|w_k|/W`, run M_k, with Bob's output negated when w_k < 0.
- With probability `K_R S / W`, run N.

The probabilities sum to 1. The correlation is

    (1/W) [ Σ_k w_k Σ_l Q_l c_l^k P_l(a·b)  −  Σ_{l≥3} s_l P_l(a·b) ]
      = (1/W) [ Σ_l Q_l r_l P_l(a·b) − Σ_{l≥3} Q_l r_l P_l(a·b) ]
      = (Q_1 r_1 / W) (a·b)
      = (X v / W) (a·b),

using P_1(t) = t, Q_1 = X and r_1 = v.

By Lemma 1, if v > 0 and X > 0 then **K_G(3) ≤ W/(X v)**. ∎

## 6. How Krivine's constant enters

**Krivine's lemma.** Let `c = arcsinh(1) = ln(1+√2)` and `K_Kr = π/(2c) = 1.78221397…`. For unit vectors
u, v in any real Hilbert space, there are ±1-valued strategies with correlation exactly ⟨u,v⟩/K_Kr.

*Proof.*
1. Define `E(u) = ⊕_{k≥0} √(c^{2k+1}/(2k+1)!) u^{⊗(2k+1)}` and
   `F(v) = ⊕_{k≥0} (−1)^k √(c^{2k+1}/(2k+1)!) v^{⊗(2k+1)}`.
2. Then `‖E(u)‖² = ‖F(v)‖² = sinh c = 1` and `⟨E(u),F(v)⟩ = sin(c⟨u,v⟩)`.
3. Take a standard Gaussian vector g, an isonormal process on the separable Hilbert space. Alice outputs
   `sign⟨E(u),g⟩` and Bob outputs `sign⟨F(v),g⟩`.
4. Grothendieck's identity gives `E = (2/π) arcsin⟨E(u),F(v)⟩ = (2/π) arcsin sin(c⟨u,v⟩) = (2c/π)⟨u,v⟩`.
   The last step uses `|c⟨u,v⟩| ≤ c < π/2`.

**[TRUSTED: J.-L. Krivine, "Constantes de Grothendieck et fonctions de type positif sur les sphères",
Adv. Math. 31 (1979) 16–30; see also Braverman–Makarychev–Makarychev–Naor, Forum Math. Pi 1 (2013) e4,
Section 2.]** ∎

**Where it enters.** K_R multiplies only the residual term S = Σ|Q_l r_l|. For the two certificates:

| | L = 61 | L = 101 |
|---|---|---|
| S | ≈ 2.1e-9 | ≈ 5.0e-7 |
| K_R · S/(Xv) | 3.7e-9 / 0.69 | 9.0e-7 / 0.69 |

**What a smaller admissible constant would change.** Any K' that admits a model with correlation ⟨u,v⟩/K'
for unit vectors (of the dimensions used) can replace K_R. The bound changes by `(K' − K_R)·S/(Xv)`.
- Even Grothendieck's original constant sinh(π/2) ≈ 2.301 would raise the L = 101 bound by only about
  3.8e-7, from 1.4466334771 to about 1.4466339. That is still below the claim 1.446635.
- The result therefore does not depend on Krivine's sharper value, beyond needing *some* valid constant.
- A smaller constant (e.g. the Braverman–Makarychev–Makarychev–Naor improvement) would lower the bound by
  less than 1e-6.

**The constant in the certificate.** It uses `K_R = 1782214/1000000`. The verifier checks
`K_R ≥ π/(2 ln(1+√2))` in interval arithmetic.

## 7. What the computer check establishes, and what it trusts

The verifier `verify.py` proves, for the specific data in the certificate, the inequalities needed in
Section 5.

**a. Cell integrals.**
- z-part: `N_lm ∫ U_lm dz` is computed from the exact antiderivative.
  - Even m: U_lm is a polynomial with rational coefficients.
  - Odd m: U_lm is √(1−z²) times a rational polynomial. The verifier uses
    `∫_0^z t^k √(1−t²) dt = [(k−1) I_{k−2} − z^{k−1}(1−z²)^{3/2}]/(k+2)`, with
    `I_0 = (z√(1−z²) + arcsin z)/2` and `I_1 = (1 − (1−z²)^{3/2})/3`.
  - Evaluation is in 320-bit interval arithmetic at the dyadic band ends.
  - arcsin(z) is enclosed by a bracket [θ_lo, θ_hi] with sin θ_lo < z < sin θ_hi certified by interval sin,
    and θ_hi < π/2.
- φ-part: closed-form sin/cos differences in interval arithmetic.
- All enclosures are rounded outward to integers × 2^−50.
- **[TRUSTED: mpmath's interval sqrt, sin, cos, log, π are rigorous enclosures.]**

**b. Overlaps.**
- `F_m(i) = Σ_j A_ij Φ_m(j)` is computed in exact int64 arithmetic. The verifier checks there is no
  overflow: |Φ| · nφ < 2^62.
- `a_lm = Σ_i Z_lm(i) F_m(i)` and `c_l = Σ_m a_lm b_lm` use exact integer interval products (Python big
  integers).
- Then v and r_l are formed in exact rationals from the rational weights.

**c. Jitter.**
- X and Q_l are exact rationals, and the identity `Q_l = ∫_0^1 q P_l` is spot-checked exactly.
- I is bounded above as follows:
  1. Isolate all real roots of q in [0, 1] in disjoint rational intervals of width ≤ 1e-30.
     **[TRUSTED: sympy's `Poly.intervals`, an exact real-root isolation algorithm, returns all roots.]**
  2. Between isolating intervals q has constant sign, so `∫|q| = |Q(b) − Q(a)|` exactly.
  3. On each isolating interval, use `|q| ≤ |q(mid)| + Lip·halfwidth`, where `Lip = Σ|β_l| l(l+1)/2`.
     This is Markov's inequality for Legendre series: `max_{[−1,1]} |P_l'| = P_l'(1) = l(l+1)/2`.
- Since W/(X v) increases with I, an upper bound on I suffices.

**d. Final check.** `W_upper / (X · v_lower) ≤ claim` is checked in exact rationals, together with v_lower > 0
and X > 0.

**Other software trusted:** numpy int64 matmul is exact when there is no overflow; Python's fractions and
integers are exact.

**Independent check (done 2026-11-30).** A second verifier, `verifier2/verify2.py`, was written
from STATEMENT.md and FORMAT.md alone, without access to `verify.py`. It uses a different arithmetic stack:
python-flint (exact `fmpq_poly` antiderivatives, Arb balls at 256–2000 bits, FLINT certified root isolation
cross-checked by a Sturm count). Its odd-m z-integrals use a different construction, an exact
`acos`/`√(1−z²)` antiderivative solved from an ODE.

| Certificate | `verify.py` bound | `verify2.py` bound | Verdicts |
|---|---|---|---|
| L = 61 | 1.4490104567 | 1.449010456658 | both accept 362253/250000 |
| L = 101 | 1.4466334771 | 1.446633477075 | both accept 289327/200000 |
| L = 151 | 1.4458258839 | 1.4458258838623 | both accept 1445827/1000000 |
| tampered t01–t10 | | | identical verdicts on all ten, and identical bounds to the printed digits |

No disagreement was found at any printed digit.

## 7b. Two remarks raised by the independent audit

1. **Pointwise identity in (H5).** A and B are discontinuous, so their harmonic expansions converge only in
   L²(μ). The identity `E_R[A(Ra)B(Rb')] = Σ c_l P_l(a·b')` nevertheless holds for *every* pair (a, b'). For
   fixed a, the map R ↦ A(Ra) lies in L²(dR), and its partial sums converge there, by step 3 of (H5). The
   expectation is an L²(dR) inner product, so it is the limit of the partial-sum inner products. An
   alternative route avoids the issue entirely: average Bob's draw first.
   `E_{b'}[B(Rb')] = (T_κ B)(Rb)`, where `T_κ B = Σ_l κ_l B_l` is a finite sum of harmonics (odd l ≤ L) and
   therefore continuous. (H5) is then only needed for the L² pairing of A with a polynomial.
2. **The Gaussian in Krivine's lemma.** E(u), F(v) live in an infinite-dimensional Hilbert space, so "g" is
   an isonormal Gaussian process. For Lemma 1 only finitely many inputs x_i, y_j are ever used. Their images
   span a finite-dimensional subspace, on which g can be an ordinary finite-dimensional standard Gaussian.

## 8. Steps not fully justified here

- (H1)–(H5) and Krivine's lemma are cited, not reproved. They are classical.
- Correctness of the libraries listed in Section 7 is assumed. Two verifiers on disjoint stacks (mpmath + sympy +
  Fractions; python-flint/Arb/FLINT) agree, so this risk is reduced.
- Neither the theorem nor the code has had external human review.
- Lemma 1 uses the definition of K_G(3) with real unit vectors in R³. This is the standard definition and
  matches arXiv:2302.04721.
