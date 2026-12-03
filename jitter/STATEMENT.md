# Band-limited jitter bound for K_G(3): statement, proof sketch, constants

## Theorem (checked by `verify.py` for a given certificate)

Data in the certificate:
- a partition of the upper hemisphere into cells
  `{ zb[i+1] <= z <= zb[i] } x { 2*pi*j/nphi <= phi <= 2*pi*(j+1)/nphi }`, where `zb` are exact dyadic rationals
  with `1 = zb[0] > ... > zb[nzh] = 0`, extended to the whole sphere by antipodal reflection;
- K pairs of sign patterns `A_k, B_k`, one sign per upper cell, extended to odd functions on S^2
  (`A(-x) = -A(x)`);
- rational weights `w_k`;
- rational `beta_l` for odd l <= L, defining `q = sum beta_l P_l` (an odd polynomial of degree <= L);
- a rational `K_R >= pi / (2 ln(1+sqrt 2))`;
- a rational claim `p/q`.

Define, with mu the uniform probability measure on S^2:
- `c_l^k = int int A_k(x) (2l+1) P_l(x.y) B_k(y) dmu(x) dmu(y) = sum_m a_lm b_lm`;
- `v = sum_k w_k c_1^k`;
- `r_l = sum_k w_k c_l^k`;
- `X = int_0^1 t q(t) dt`;
- `Q_l = int_0^1 q P_l dt = beta_l/(2l+1)`;
- `I = int_0^1 |q(t)| dt`.

**Claim.** If v > 0 and X > 0, then

    K_G(3) <= W / (X v),    W = I * sum_k |w_k| + K_R * sum_{odd 3<=l<=L} |Q_l r_l|.

The verifier encloses every quantity above rigorously, as described in the next section. It then checks the
inequality `W_upper / (X * v_lower) <= p/q` exactly in rational arithmetic.

## Proof

Without loss of generality I = 1, since the bound is invariant under q -> q/I. Put `kappa(t) = |q(t)| + q(t) >= 0`.
Because q is odd and |q| is even, `(1/2) int_{-1}^1 kappa = int_0^1 |q| = 1`, so kappa(b.b') is a probability
density in b' with respect to mu. Its Funk-Hecke coefficients are

    kappa_l = (1/2) int_{-1}^1 kappa P_l.

For odd l, only the odd part q contributes, so `kappa_l = int_0^1 q P_l = Q_l`, with `kappa_1 = X`. Also
`kappa_l = 0` for odd l > L, by orthogonality, since deg q <= L.

**Local model M_k.** Shared randomness: a uniformly random rotation R. Alice outputs `A_k(R a)`. Bob draws b'
with density kappa(b.b') and outputs `B_k(R b')`. Let A have harmonic coefficients a_lm. By Schur
orthogonality, `E_R[Y_lm(Ra) Y_l'm'(Rb')] = delta_ll' delta_mm' P_l(a.b')`. Hence
`E_R[A(Ra) B(Rb')] = sum_l c_l P_l(a.b')`. By Funk-Hecke, `E_b'[P_l(a.b')] = kappa_l P_l(a.b)`. Even l drop
out because odd strategies have `c_l = 0` there. So

    E[A B] = sum_{odd l<=L} kappa_l c_l^k P_l(a.b).

**Residual model N_l.** Let `u_l(a) = Y_l(a)/sqrt(2l+1)`, a unit vector in R^(2l+1). Then
`P_l(a.b) = <u_l(a), u_l(b)>` by the addition theorem. Krivine's construction gives a local model with
correlation exactly `<u,v> / K_Kr` for unit vectors, with `K_Kr = pi/(2 ln(1+sqrt 2))`. Its steps:
- map u, v to unit vectors u', v' with `<u',v'> = sin(c <u,v>)`, where `c = ln(1+sqrt 2)`;
- output `sign<u',g>` and `sign<v',g>` for a shared Gaussian g;
- then `E = (2/pi) arcsin sin(c<u,v>) = (2c/pi)<u,v>`, which is exact because `|c<u,v>| <= c < pi/2`.

Using K_R >= K_Kr and mixing in a uniformly random output with the right probability gives correlation
exactly `<u,v>/K_R`.

**Mixture.** Write `s_l = Q_l r_l`. Run M_k with probability `|w_k|/W`, with Bob's output negated when
`w_k < 0`. Run N_l with probability `K_R |s_l| / W`, with Bob's output negated when `s_l > 0`. The total
correlation is

    (1/W) [ sum_l Q_l r_l P_l(a.b) - sum_{l>=3} s_l P_l(a.b) ] = (X v / W) (a.b).

So the correlation `eta (a.b)` with `eta = X v / W` has a local hidden variable model, uniformly for all unit
a, b in R^3.

**Conclusion.** For any real matrix M and unit vectors `x_i, y_j` in R^3, average the local model over its
hidden variable:

    eta * sum M_ij <x_i,y_j> = E sum M_ij alpha_i beta_j <= max_{s,t in {+-1}} sum M_ij s_i t_j.

Hence `K_G(3) <= 1/eta = W/(X v)`. QED.

## Constants and where they come from

- `K_R = 1782214/1000000`, a rational upper bound for Krivine's constant
  `pi/(2 ln(1+sqrt 2)) = 1.78221397...` (J.-L. Krivine, 1979). The verifier encloses
  `pi/(2 ln(1+sqrt 2))` with mpmath interval arithmetic and checks `K_R` against it.
- The Legendre polynomials P_l, the normalisation `N_lm^2 = (2l+1)(2-delta_m0)(l-m)!/(l+m)!` and the cell
  integrals are all computed by the verifier from first principles:
  - z-integrals of `(1-z^2)^(m/2) P_l^(m)(z)` use exact antiderivatives; the `sqrt(1-z^2)` and `arcsin`
    terms are enclosed in 320-bit interval arithmetic, and arcsin is enclosed by a sin-certified bracket;
  - phi-integrals are closed-form sines and cosines in interval arithmetic;
  - the sums over cells use exact integer fixed-point intervals (scale 2^50);
  - the final inequality is checked in exact rationals.
- `I` is bounded above by exact real-root isolation of q on [0,1] (rational isolating intervals of width
  <= 1e-30): between isolating intervals q has constant sign and `int |q| = |Q(b) - Q(a)|` exactly; on each
  isolating interval `|q| <= |q(mid)| + Lip*halfwidth` with `Lip = sum |beta_l| l(l+1)/2` (Markov). See PROOF.md 7c.

## What this does not use

- No floating-point result from the generator: the certificate contains only sign patterns and rationals.
- No optimality claims: any admissible certificate gives a valid bound. The pricing and LP that produced the
  certificate are heuristic, and that does not matter for validity.
