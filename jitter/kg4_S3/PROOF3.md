# Proof of the band-limited jitter bound for K_G(4) (S^3 version)

This is the S^3 analogue of `cert/PROOF.md`. Every step is written out with its S^3-specific facts.
Steps marked **[TRUSTED]** rest on a cited classical theorem or on library correctness.

## 0. Notation and definition
- μ is the uniform probability measure on S^3 ⊂ R^4.
- U_l is the Chebyshev polynomial of the second kind, and G_l = U_l/(l+1) (so G_l(1) = 1).
- w(t) = (2/π)√(1−t²) is the density of t = a·x for x uniform on S^3 and fixed a.

K_G(4) is the least K such that, for all real matrices M and unit vectors x_i, y_j ∈ R^4,

    Σ M_ij⟨x_i, y_j⟩ ≤ K max_{s,t∈{±1}} Σ M_ij s_i t_j.

## 1. Local models give upper bounds
Lemma 1 of PROOF.md holds verbatim with S^3 in place of S^2. If measurable α, β : S^3 × Ω → [−1, 1]
satisfy ∫αβ dν = η⟨a,b⟩ for all a, b ∈ S^3 with η > 0, then K_G(4) ≤ 1/η. The proof is the same:
multilinearity puts the maximum at sign vertices.

## 2. Harmonic analysis on S^3
**(H1) Basis.** H_l, the degree-l harmonics restricted to S^3, has dimension (l+1)².
- In Hopf coordinates `x = (cos η cos ξ1, cos η sin ξ1, sin η cos ξ2, sin η sin ξ2)`, with u = cos 2η, the
  uniform measure is `dμ = (du/2)(dξ1/2π)(dξ2/2π)`.
- An orthonormal basis of H_l in L²(μ) is `Y = N cos^|m1|η sin^|m2|η P_k^{(|m2|,|m1|)}(u) e^{i(m1ξ1+m2ξ2)}`.
  Here l = |m1|+|m2|+2k with k ≥ 0, and N is fixed by the Jacobi norm.
- Both verifiers check orthonormality numerically, and the exact normalisation through the addition
  theorem and the hemisphere test.

**[TRUSTED: standard; e.g. Vilenkin, *Special Functions and the Theory of Group Representations*, Ch. IX;
Avery, *Hyperspherical Harmonics*.]**

**(H2) Addition theorem.** `Σ_m Y_lm(x) conj Y_lm(y) = (l+1)² G_l(x·y) = (l+1) U_l(x·y)`.
- The left side is the reproducing kernel of H_l in L²(μ), so it does not depend on the orthonormal basis.
- In particular `Σ_m |Y_lm(x)|² = (l+1)²`.

**[TRUSTED: Müller, *Spherical Harmonics*, with Gegenbauer index (d−2)/2 = 1, i.e. C_l^{(1)} = U_l.]**

**(H3) Parity.** `Y_lm(−x) = (−1)^l Y_lm(x)`, by homogeneity.

**(H4) Funk–Hecke on S^3.** For κ ∈ L¹(w) and Y ∈ H_l,

    ∫ κ(b·b') Y(b') dμ(b') = κ_l Y(b),     κ_l = ∫_{−1}^{1} κ(t) G_l(t) w(t) dt.

**[TRUSTED: Müller, §5.]**

**(H5) Rotation average.** Let R be Haar-distributed on SO(4) and f, g ∈ L^∞(S^3) real-valued (as the ±1 strategies are; for complex-valued g put a conjugate on g(Rb)). Then

    E_R[f(Ra) g(Rb)] = Σ_l c_l G_l(a·b),     c_l = Σ_m f_lm conj(g_lm),

and the convergence is absolute and uniform.

*Proof.* As (H5) of PROOF.md, with three inputs:
- SO(4) acts on each H_l by an absolutely irreducible real orthogonal representation. H_l is the real form of
  the SO(4)-irreducible (l/2, l/2) ⊗ ℂ.
- Schur orthogonality then gives a factor 1/dim H_l = 1/(l+1)².
- (H2) turns the sum into (l+1)² G_l / (l+1)² = G_l.

The pointwise and L² remarks of PROOF.md §7b apply unchanged. **[TRUSTED: representation theory of SO(4).]** ∎

**Chebyshev orthogonality.** `∫_{−1}^{1} U_k U_l w dt = δ_kl`, from `(2/π)∫_0^π sin((k+1)θ) sin((l+1)θ) dθ = δ_kl`.

## 3. Strategies
The certificate cells are products of u-bands and ξ-intervals on the half ξ1 ∈ [0, π), extended by oddness
`A(−x) = −A(x)`; here x → −x is (ξ1, ξ2) → (ξ1+π, ξ2+π). Cell boundaries are μ-null.
- By (H3), odd A has a_lm = 0 for even l, so c_l = 0 for even l.
- For odd l, `a_lm = 2 Σ_{stored cells} A_cell ∫_cell conj(Y_lm) dμ`.
- Each cell integral factors as (u-band integral) × (ξ1-interval integral) × (ξ2-interval integral).

## 4. Jitter density
Take q = Σ_{odd l≤L} β_l U_l. It is odd, because U_l(−t) = (−1)^l U_l(t).

Set `I = ∫_{−1}^1 |q| w = (4/π)∫_0^1 |q|√(1−t²)` and `κ = (|q|+q)/I ≥ 0`. Then:
- `∫ κ w = 1`, so κ(b·b') dμ(b') is a probability measure.
- For odd l, `κ_l = (1/I)∫ q G_l w = Q_l/I` with `Q_l = β_l/(l+1)`, by Chebyshev orthogonality and
  G_l = U_l/(l+1).
- In particular κ_1 = X/I with `X = β_1/2`, since G_1(t) = t.
- κ_l = 0 for odd l > L.
- The even κ_l multiply c_l = 0.

## 5. Models and mixture
1. **Model M_k.** Take a shared Haar rotation R ∈ SO(4). Alice outputs A_k(Ra). Bob draws b' with density
   κ(b·b') and outputs B_k(Rb'). By Fubini, (H5) and (H4), the correlation is
   `Σ_{odd l≤L} (Q_l/I) c_l^k G_l(a·b)`.
2. **Residual model N.** Set `s_l = Q_l r_l` and `S = Σ_{l≥3} |s_l|`. Let `u_l(a) = Y_l(a)/(l+1)`, a unit
   vector by (H2) (real parts and imaginary parts if a complex basis is used). Then
   `⟨u_l(a), u_l(b)⟩ = G_l(a·b)`. If S = 0, omit N (it gets probability 0 below). If S > 0, form U, V as in PROOF.md §5: apply sgn(s_l) within each direct-sum block, and negate Bob's final output once. Krivine (§6 of PROOF.md, dimension-free)
   gives correlation `−(1/(S K_R)) Σ s_l G_l(a·b)`.
3. **Mixture.** With probabilities `I|w_k|/W` and `K_R S/W`, where `W = I Σ|w_k| + K_R S`, the correlation is
   `(Q_1 r_1/W) G_1(a·b) = (X v/W)(a·b)`.

Bob's output is negated in M_k when w_k < 0, and in N according to the sign of s_l; the probabilities above are for q *not* rescaled (with q rescaled to I = 1 they read |w_k|/W). The bound W/(Xv) is invariant under rescaling q.

By Lemma 1, **K_G(4) ≤ W/(X v)**. ∎

## 6. Krivine's constant
This is identical to PROOF.md §6:
- `K_R = 1782214/1000000 ≥ π/(2 ln(1+√2))`.
- The constant multiplies only the residual term S.
- A different admissible constant changes the bound by `(K' − K_R)·S/(Xv)`.

## 7. Sanity case
Take the hemisphere {x1 > 0} for both players, w = 1 and q = U_1.

| Quantity | Value | Reason |
|---|---|---|
| c_1 | (8/(3π))² = 64/(9π²) | E\|x1\| = 4/(3π), and the degree-1 harmonic is 2x1 |
| I | 8/(3π) | |
| X | 1/2 | |
| Bound | 3π/4 | |

This is the S^3 counterpart of Werner's visibility 1/2 on S^2. Both verifiers must reproduce it.

## 8. Computer checks
Two independent verifiers check each certificate:
- `kg4_S3/verifier1/verify3.py`: mpmath intervals, sympy, Fractions.
- `kg4_S3/verifier2/verify2s3.py`: python-flint/Arb.

Each was written from STATEMENT3.md and FORMAT3.md only, using its own S^2 verifier as a template.

**Result (2026-11-30).** For the L = 61 certificate `kg4_S3/certificates/L61` (25 strategy pairs, 64 x 64 x 128 stored cells), both verifiers accept the claim **K_G(4) ≤ 762907/500000 = 1.525814**. verify3.py computes 1.5258123691379 and verify2s3.py computes 1.5258123691374785. On the 11-certificate test set, including the exact Werner analogue 3π/4, the two verifiers give identical verdicts. Trusted software: the elementary-function interval routines and the exact root
isolation of each stack.
