# S^3 certificate format (K_G(4) jitter bound)

A certificate is a directory with two files.

## Coordinates and cells
Hopf coordinates on S^3 ⊂ R^4:

    x = (cos η cos ξ1, cos η sin ξ1, sin η cos ξ2, sin η sin ξ2),   η ∈ [0, π/2],  ξ1, ξ2 ∈ [0, 2π).

Put u = cos 2η ∈ [−1, 1]. The uniform probability measure is `dμ = (du/2) · (dξ1/2π) · (dξ2/2π)`.

A cell is a product

    { ub[i+1] ≤ u ≤ ub[i] } × { 2π j1/n1 ≤ ξ1 ≤ 2π (j1+1)/n1 } × { 2π j2/n2 ≤ ξ2 ≤ 2π (j2+1)/n2 }.

Only the cells with 0 ≤ j1 < n1/2, i.e. ξ1 ∈ [0, π), are stored. The antipodal map x → −x is
(η, ξ1, ξ2) → (η, ξ1+π, ξ2+π). Every strategy is odd, A(−x) = −A(x), so the value on the cell
(i, j1 + n1/2, (j2 + n2/2) mod n2) is minus the value on (i, j1, j2). n1 and n2 must be even; n1 is a
multiple of 4 in practice.

## `certificate.json`
| Key | Meaning |
|---|---|
| `L` | maximal degree; only odd l ≤ L matter |
| `nu`, `n1`, `n2` | number of u-bands, of ξ1-intervals on the full circle, and of ξ2-intervals |
| `ub_hex` | nu+1 floats in Python `float.hex()` form (exact dyadic rationals), `ub[0] = 1.0 > ub[1] > … > ub[nu] = −1.0` |
| `weights` | K exact rationals as strings `"p/q"`, one per strategy pair |
| `beta` | `{ "l": "p/q" }` for odd l ≤ L; `q(t) = Σ_l β_l U_l(t)`, with U_l the Chebyshev polynomial of the second kind (U_l(1) = l+1) |
| `krivine_upper` | a rational claimed to be ≥ π / (2 ln(1+√2)) |
| `claim` | rational p/q; the certificate claims `K_G(4) ≤ p/q` |

## `signs.npz`
A NumPy archive with int8 arrays `A` and `B`, each of shape `(K, nu, n1/2, n2)` and with values in {+1, −1}.
`A[k, i, j1, j2]` is the value of A_k on the stored cell (i, j1, j2).

## What a verifier must check
Accept if and only if all of the following hold:
- every quantity in STATEMENT3.md is enclosed rigorously;
- v > 0 and X > 0;
- `W / (X v) ≤ claim`.

Reject malformed input. That includes:
- signs that are not ±1;
- ub not strictly decreasing from 1 to −1;
- beta entries on even l or on l > L;
- a Krivine constant below the true one;
- shape mismatches;
- odd n1 or n2.
