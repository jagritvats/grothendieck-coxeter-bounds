# Band-limited jitter bound for K_G(4): statement

Notation:
- μ is the uniform probability measure on S^3 ⊂ R^4.
- U_l is the Chebyshev polynomial of the second kind, and G_l(t) = U_l(t)/(l+1), so G_l(1) = 1.
- H_l is the space of degree-l spherical harmonics on S^3, of dimension (l+1)^2.
- For an orthonormal basis {Y_lm} of H_l in L^2(μ), the addition theorem reads
  `Σ_m Y_lm(x) Y_lm(y) = (l+1)^2 G_l(x·y) = (l+1) U_l(x·y)`.
  It holds equally for a complex orthonormal basis, with Y_lm(y) replaced by its conjugate.

## Theorem (checked for a given certificate, see FORMAT3.md)
The certificate data are:
- odd ±1 functions A_k, B_k on S^3, constant on the cells;
- rational weights w_k;
- an odd polynomial `q = Σ_{odd l≤L} β_l U_l` with rational β_l;
- a rational K_R ≥ π/(2 ln(1+√2)).

Define

    c_l^k = ∫∫ A_k(x) (l+1)^2 G_l(x·y) B_k(y) dμ dμ = Σ_m a_lm conj(b_lm),     a_lm = ∫ A_k conj(Y_lm) dμ,
    v = Σ_k w_k c_1^k,      r_l = Σ_k w_k c_l^k,
    I = (4/π) ∫_0^1 |q(t)| √(1−t²) dt,
    X = (2/π) ∫_{−1}^1 q(t) G_1(t) √(1−t²) dt = β_1/2,
    Q_l = (2/π) ∫_{−1}^1 q(t) G_l(t) √(1−t²) dt = β_l/(l+1)   (odd l).

The closed forms for X and Q_l follow from `(2/π) ∫_{−1}^1 U_k U_l √(1−t²) dt = δ_kl`.

**Claim.** If v > 0 and X > 0, then

    K_G(4) ≤ W / (X v),     W = I · Σ_k |w_k| + K_R · Σ_{odd 3 ≤ l ≤ L} |Q_l r_l|.

## Model (proof sketch; it is the S^2 proof with the substitutions above)
1. **Jitter density.** Normalise q so that I = 1, and put κ = |q| + q ≥ 0. The density of t = b·b' for b'
   uniform on S^3 is (2/π)√(1−t²), so κ(b·b') dμ(b') is a probability measure. Its Funk–Hecke coefficients
   `κ_l = (2/π)∫ κ G_l √(1−t²)` equal Q_l for odd l, vanish for odd l > L, and are irrelevant for even l
   (the strategies are odd, so c_l = 0 there).
2. **Model M_k.** Take a shared Haar rotation R ∈ SO(4). Alice outputs A_k(Ra). Bob jitters b → b' with
   density κ and outputs B_k(Rb'). The correlation is `Σ_{odd l≤L} Q_l c_l^k G_l(a·b)`. This uses
   Schur orthogonality, since SO(4) acts irreducibly on each H_l, and Funk–Hecke on S^3.
3. **Residual models.** `G_l(a·b) = ⟨u_l(a), u_l(b)⟩` with `u_l = Y_l/(l+1)` a unit vector. Krivine's
   construction simulates ⟨u,v⟩/K_R locally.
4. **Mixture.** Mixing with weights `|w_k|/W` and `K_R|Q_l r_l|/W` gives correlation `(X v/W) (a·b)` for all
   unit a, b ∈ R^4. Hence `K_G(4) ≤ W/(X v)`.

## Sanity case (Werner analogue)
Take a single pair A = B = the hemisphere {x1 > 0}, w = 1 and q = U_1. Then:
- `c_1 = 64/(9π²)`;
- `I = (4/π)·(2/3) = 8/(3π)` and `X = 1/2`;
- the bound is `W/(X v) = (8/(3π)) / ((1/2)·64/(9π²)) = 3π/4 ≈ 2.35619`.

The hemisphere boundary {x1 = 0} is {ξ1 = π/2 or 3π/2}. It lies on cell boundaries when n1 ≡ 0 (mod 4).
