# Certificate format

A certificate is a directory with two files.

## `certificate.json`
| key | meaning |
|---|---|
| `L` | maximal degree; only odd l <= L matter |
| `nzh`, `nphi` | number of z-bands and phi-intervals on the upper hemisphere |
| `zb_hex` | list of nzh+1 floats written with Python `float.hex()` (exact dyadic rationals): `zb[0] = 1.0 > zb[1] > ... > zb[nzh] = 0.0`. Band i is `zb[i+1] <= z <= zb[i]`. |
| `weights` | list of K exact rationals as strings `"p/q"` (or integers), one per strategy pair |
| `beta` | dict `{ "l": "p/q" }` for odd l <= L: `q(t) = sum_l beta_l P_l(t)` (Legendre polynomials, P_l(1)=1); missing l mean 0 |
| `krivine_upper` | rational string, claimed `>= pi / (2 ln(1 + sqrt 2))` |
| `claim` | rational string p/q: the certificate claims `K_G(3) <= p/q` |
| `I_subdivisions` | an unused hint, which you may ignore |
| `note` | free text |

## `signs.npz`
This is a NumPy `.npz` archive with two int8 arrays, `A` and `B`, each of shape `(K, nzh, nphi)` with values in {+1, -1}.

`A[k, i, j]` is the value of strategy A_k on the upper-hemisphere cell
`{ zb[i+1] <= z <= zb[i] } x { 2 pi j / nphi <= phi <= 2 pi (j+1) / nphi }`. Spherical coordinates are
x = (sqrt(1-z^2) cos phi, sqrt(1-z^2) sin phi, z).

On the lower hemisphere the strategy is defined by oddness: A(-x) = -A(x). B is defined the same way.

## What a verifier must check
It must accept if and only if every quantity in `STATEMENT.md` can be enclosed rigorously and the inequality
`W / (X v) <= claim` holds, with v > 0 and X > 0. It must also reject malformed input: signs not equal to ±1,
band boundaries that are not strictly decreasing from 1 to 0, beta entries on even l or on l > L, a Krivine
constant below the true one, or array shapes that don't match.
