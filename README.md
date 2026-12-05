# Upper Bounds on Four- and Three-Dimensional Real Grothendieck Constants via Coxeter Symmetry and Common-Rotation Averaging

**Author:** Jagrit Vats (Independent Researcher, Bengaluru, India · [ORCID 0009-0007-6256-031X](https://orcid.org/0009-0007-6256-031X) · [github.com/jagritvats](https://github.com/jagritvats))  
**Repository:** [github.com/jagritvats/grothendieck-coxeter-bounds](https://github.com/jagritvats/grothendieck-coxeter-bounds) · **Version:** `2.0.1`

This repository contains the self-contained verification artifacts and manuscript accompanying *"Upper Bounds on Four- and Three-Dimensional Real Grothendieck Constants via Coxeter Symmetry and Common-Rotation Averaging."*

---

## v2.0.1 (verifier hardening; no bound or certificate changed)

- `jitter/kg4_S3/verifier1/verify3.py`: the upper bound on the jitter integral I now uses the exact upper endpoint of the 1000-bit interval (it was re-rounded to nearest at 320 bits), and root brackets are enclosed by an outward-rounded hull.
- `jitter/verifier2/verify2.py`: exact roots at t = 1 are divided out before root isolation, so no interior root can be skipped.
- `verify2.py` and `kg4_S3/verifier2/verify2s3.py` now exit with status 1 if any certificate is rejected (they previously always exited 0).
- `jitter/verifier1/verify.py`: signs are validated as exactly +-1 before the integer cast; the int64 overflow guard also covers the sine table.
- `jitter/kg4_S3/PROOF3.md`: (H5) states real-valued strategies; the residual model is omitted when S = 0, and its sign handling is spelled out.

All shipped certificates are accepted by all four verifiers, and all 46 tamper-suite runs give their expected verdicts.

## New in v2.0.0: band-limited jitter bounds (`jitter/`)

Version 2.0.0 adds a second, independent method: band-limited jitter local models. Each bound is checked by two independently written verifiers on different arithmetic stacks (mpmath/sympy/Fractions and python-flint/Arb).

| Quantity | Certified bound | Previous best |
| :--- | :--- | :--- |
| $K_G(3)$ | $\le 1445827/1000000 = 1.445827$ | $1.4546$ published (Designolle et al., PRR 2023); $1.451263576$ posted (ZIB-IOL lemmata, Nov 2026); $1.44705$ reported as unpublished (Porto et al.); $1.449093979$ (v1.1.0 of this work) |
| Werner visibility $v_c^{\mathrm{proj}} = 1/K_G(3)$ | $\ge 0.691645$ | $0.690086$ (v1.1.0) |
| $K_G(4)$ | $\le 762907/500000 = 1.525814$ | $1.53345452$ (v1.1.0 of this work); $\pi/2$ (Krivine 1979) |

The statements, proofs, certificates, verifiers and tamper tests are in [`jitter/`](jitter/README.md). The manuscript `paper.tex` still describes the v1.1.0 Coxeter method only; a manuscript for the jitter bounds is in preparation. Neither the theorems nor the code have had external human review.

---

## Summary of Certified Bounds

| Quantity | Certified Bound (Exact Rational) | Decimal | Literature Context | Certificate & Symmetry |
| :--- | :--- | :--- | :--- | :--- |
| **$K_G(4)$ ($S^3$ rot.\ avg.)** | $\le \dfrac{38{,}336{,}363}{25{,}000{,}000}$ | $\mathbf{1.53345452}$ | Improves Krivine 1979 ($\le \pi/2 \approx 1.57079633$) by $2.38\%$; closes $43.93\%$ of $[1.48579, \pi/2]$; lower bounds $\ge 1.4821$ (Diviánszky et al. 2017, Sec. III.B) and $\ge 1.48579$ (Designolle et al., PRA 2026) | $H_4$ ($|H_4| = 14{,}400$), $600$-cell $f = 4$ ($m = 3{,}240$, $D = 967$, $K = 967$ basic atoms); rational bridge $< 1.54 < 25/16 < \pi/2$; plain star-shrinking gives $\le \frac{1{,}539{,}152{,}001}{1{,}000{,}000{,}000} = 1.5391520010$ |
| **$v_c^{\mathrm{proj}}(S^3)$** | $\ge \dfrac{25{,}000{,}000}{38{,}336{,}363}$ | $\mathbf{0.6521223726\dots}$ | Improves $2/\pi \approx 0.63661977$ (Krivine 1979); upper bound $\le 0.67305$ (`arXiv:2409.03739`) | Exact reciprocal $1 / K_G(4)$ (plain: $\ge 0.6497084104$) |
| **$K_G(3)$ ($S^2$ rot.\ avg.)** | $\le \dfrac{1{,}449{,}093{,}979}{1{,}000{,}000{,}000}$ | $\mathbf{1.449093979}$ | Improves Designolle et al., PRR 2023 ($\le 1.4546336567\dots$, reported $1.4546$) and ZIB-IOL Nov 2026 ($< 1.451263576$); unpublished $1.44705$ attributed to Porto et al.; lower bounds $1.43670$ (PRA 2026), $1.438746$ (`arXiv:2611.22893`), $1.43971$ (ZIB-IOL Nov 2026) | $H_3 = I_h$ ($|H_3| = 120$), warped $f = 10$ ($\gamma = -22/100$, $m = 501$, $D = 2{,}204$, $K = 4{,}398$); plain star-shrinking gives $\le \frac{2{,}903{,}444{,}863}{2{,}000{,}000{,}000} = 1.4517224315$ |
| **$v_c^{\mathrm{proj}}(\rho_v^W)$ (OQP N11)** | $\ge \dfrac{1{,}000{,}000{,}000}{1{,}449{,}093{,}979}$ | $\mathbf{0.6900863674\dots}$ | Strictly $> 0.69$; improves $0.6874583132\dots$ (PRR 2023) and $0.6890547$ (ZIB-IOL Nov 2026); upper bounds $0.69604$ (PRA 2026), $0.69505$ (`arXiv:2611.22893`), $0.69458$ (ZIB-IOL) | Exact reciprocal $1 / K_G(3)$ (plain: $\ge 0.6888369142$; [openquantumproblems.com/p/N11](https://openquantumproblems.com/p/N11)) |
| **$K_G^{\mathrm{SG}}(4)$** | $= \pi / 2$ (exact) | $\mathbf{1.5707963268\dots}$ | $\Phi_4(v) = \pi v / 2$ on $(0, 1]$ (Krivine 1977, Prop. 12) | Concise Jacobi–Anger derivation (Remark 2.3) + 100-digit `mpmath.iv` |

*Note on $d = 3$ column generation:* For $f = 10$ ($D = 2{,}204$), the heuristic 4-tier Max-2-XOR pricing search observed a maximum reduced-cost score of `1.003788` (a lower bound on the global pricing maximum that does not certify dual optimality); our rigorous upper bounds are proved independently by the explicit non-negative decomposition, exact $\ell_{1,\infty}$ residual, unit-norm transfer, and common-rotation averaging (Lemma 3.1, Corollary 3.2, Theorem 3.3).

---

## Independent Verification

### 1. Primary End-to-End Proof Certificate: AST-Audited Zero-Float Python Suite (`verify_all_m2.py`)
```bash
pip install -r requirements.txt
python -B -W error verify_all_m2.py
```
`verify_all_m2.py` is the **primary end-to-end exact $\mathbb{Q}(\sqrt{5})$ proof certificate**. It runs in **~201 seconds** on a standard workstation CPU (including `archive_v1/`) and executes five gates:
- **Gate 0 (Syntactic AST Zero-Float Audit):** Parses the AST of `QSqrt5`, `int_floor_root`, `qsqrt5_rat_ceil`, `certify_unit_norm_rotation_exact`, `verify_kg3_pure_exact`, and `verify_kg4_pure_exact` and rejects any `float` literal or floating-point / convex-hull / linear-algebra identifier.
- **Gate 1 (100-Digit `mpmath.iv` Sonine–Gegenbauer–Bessel Enclosure):** Certifies outward-rounded enclosures of $K_G^{\mathrm{SG}}(3)$ and $K_G^{\mathrm{SG}}(4)$ (verifying $\pi/2 \in K_G^{\mathrm{SG}}(4)$ and $\sum_{k=1}^{35} 8k^2 J_{2k}(1) = 1$ within $10^{-75}$) via `certify_bessel_gegenbauer_iv.py`, using exact arbitrary-precision Python integers (`math.factorial`, `math.comb`) and a startup outward-rounding check on the exact 242-digit integer `140!`.
- **Gate 2 (Exact $\mathbb{Q}(\sqrt{5})^3$ Verification of $K_G(3)$, $H_3$ $f = 10$):** Independently generates all $120$ exact orthogonal matrices of $H_3$, verifies axis non-degeneracy and antipodal distinctness, checks $\partial \mathcal{T} = 0$, positive orientation determinants, and exact ray winding $= 1$ across all $2{,}000$ triangles to certify $\eta_3^2 \in \mathbb{Q}(\sqrt{5})$, reconstructs all $2{,}204$ signed $(H_3 \times \mathbb{Z}_{AB})$ orbits, verifies the $4{,}398$-strategy decomposition and exact $\ell_{1,\infty}$ residual (`kg3_h3_exact_certificate.json`), and certifies both plain star-shrinking ($K_G(3) \le 1.4517224315$) and exact unit-norm transfer + $S^2$ common-rotation averaging ($K_G(3) \le 1.449093979$, $v_c^{\mathrm{proj}} \ge 0.6900863674 > 0.69$).
- **Gate 3 (Exact $\mathbb{Q}(\sqrt{5})^4$ Verification of $K_G(4)$, $H_4$ $f = 4$):** Independently generates all $14{,}400$ elements of $H_4$ from exact $\mathbb{Q}(\sqrt{5})^4$ unit-norm roots and confirms strict $H_4$-invariance of the vertex set $V$. Because the $38{,}400$-simplex boundary triangulation from `ConvexHull` triangulates coplanar $4\mathrm{D}$ faces asymmetrically and is not assumed $H_4$-equivariant, Gate 3 certifies $\partial \mathcal{T} = 0$ and exact ray winding $= 1$ directly across all $38{,}400$ oriented $3$-simplices, verifies $\det_4 > 0$ and $\|\vec{h}_f\|_2^2$ on every simplex either via an explicitly matched orientation-preserving $H_4$ image present in the triangulation or by direct evaluation, and asserts full coverage via `np.all(visited_tet)` to certify $\eta_4^2 \in \mathbb{Q}(\sqrt{5})$. It then reconstructs all $967$ signed $(H_4 \times \mathbb{Z}_{AB})$ orbits, verifies the $967$-strategy decomposition and exact $\ell_{1,\infty}$ residual (`kg4_h4_exact_certificate.json`), and certifies both plain star-shrinking ($K_G(4) \le 1.5391520010$) and exact unit-norm transfer + $S^3$ common-rotation averaging ($K_G(4) \le 38{,}336{,}363 / 25{,}000{,}000 = 1.53345452 < 1.54 < 25/16 < \pi/2$ via $\sin(25/48) < 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$).
- **Gate 4 (Archive v1 Table-2 Certificates, `archive_v1/`):** Runs the full exact plain star-shrinking and common-rotation verification on the archived intermediate certificates $H_4$ ($f = 3$: plain $1.5544428108$, rot. $1.544566942$) and $H_3$ ($f = 9$: plain $1.4532938656$, rot. $1.450059838$), verifying all four rows of Table 2.

### 2. Lightweight Lean 4.36.0 Arithmetic Supplement (`GrothendieckCoxeterBounds.lean`)
```bash
lean GrothendieckCoxeterBounds.lean
```
`GrothendieckCoxeterBounds.lean` is a standalone **444-line** lightweight arithmetic supplement (`Init` core only — no Mathlib dependencies, **22 theorems**, standard Lean axioms only, no custom axioms, no `sorry`, no `native_decide`).

**Exact verification boundaries:**
- **Kernel-checked in `GrothendieckCoxeterBounds.lean`:**
  - Exact ring laws, Galois conjugation, and algebraic norm multiplicativity (`znorm_mul`) in $\mathbb{Z}[\sqrt{5}]$, plus soundness of the integer positivity decision procedure (`isNonnegZSqrt5_sound`).
  - Exact squared norms and an adjacent inner product of representative $4\times$-scaled golden $H_3$ and $H_4$ root vectors (`h3_golden_reflection_unit_norm`, `h4_600cell_root_unit_norm`, `h4_600cell_adjacent_dot`).
  - Abstract integer $\ell_{1,\infty}$ column-max duality (`column_linf_l1_duality`, `optSigns_isSignVec`, `optSigns_achieves_l1`), weighted local bound (`weighted_local_bound`), and 6-integer star-shrinking ratio reduction (`star_shrinking_ratio_certificate`).
  - Kernel positivity of the hardcoded $\mathbb{Z}[\sqrt{5}]$ final ratio slack inequalities exported from `verify_all_m2.py` for both plain star-shrinking (`kg3_v2_rational_bound_check`, `kg4_v2_rational_bound_check`) and common-rotation averaging (`kg3_v3_rational_bound_check`, `kg4_v3_rational_bound_check`, including the cleared-denominator rotation side conditions $S^2 \ge 1 - 2 a h_0 + a^2$, $\lambda_d > 0$, and the fifth-order Taylor check confirming $x - x^3/6 + x^5/120 = 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$ at $x = 25/48$ for the rational bridge $25/16 < \pi/2$).
- **Outside Lean 4 scope (verified end-to-end by `verify_all_m2.py` and proved in `paper.tex`):**
  - `GrothendieckCoxeterBounds.lean` does **not** formalize $K_G(d)$, $S^2/S^3$, full $H_3/H_4$ group actions, simplicial triangulations, orbits, common-rotation spherical integrals, JSON certificate parsing, or LP sums. All finite algebraic and combinatorial checks are verified from scratch by `verify_all_m2.py`, the analytical proofs of Lemma 3.1, Corollary 3.2, Theorem 3.3, Propositions 3.4–3.5, and Remark 2.3 are given in `paper.tex`, and the $100$-digit Bessel enclosures are verified in `certify_bessel_gegenbauer_iv.py`.

---

## Contents

- `paper.tex` — Complete LaTeX manuscript
- `verify_all_m2.py` — Primary end-to-end AST-audited zero-float $\mathbb{Q}(\sqrt{5})$ proof certificate (Gates 0–4)
- `certify_bessel_gegenbauer_iv.py` — 100-digit outward-rounded `mpmath.iv` Sonine–Gegenbauer–Bessel certifier (exact `math.factorial`/`math.comb` + `140!` check)
- `kg4_h4_exact_certificate.json` — Bundled exact $\mathbb{Q}(\sqrt{5})^4$ $H_4$ ($f = 4$) certificate
- `kg3_h3_exact_certificate.json` — Bundled exact $\mathbb{Q}(\sqrt{5})^3$ $H_3$ ($f = 10$) certificate
- `GrothendieckCoxeterBounds.lean` — Lightweight Lean 4.36.0 arithmetic supplement (444 lines, 22 theorems, no custom axioms)
- `archive_v1/` — Archived intermediate exact $\mathbb{Q}(\sqrt{5})$ certificates for Table 2 ($H_4$ $f = 3$ and $H_3$ $f = 9$, verified by Gate 4)
- `push_v2/` — Self-contained C++20 OpenMP orbit-builder and 4-tier Orbit-BPCG search engines (`bpcg_v2.cpp`, `orb_tools_v2.cpp`)
- `colab_coxeter_grothendieck_gpu.ipynb` — Accompanying CUDA/Colab GPU accelerator notebook for higher-frequency exploration
- `.github/workflows/verify.yml` — Automated CI running `python -B -W error verify_all_m2.py` and Lean 4.36.0 kernel + axiom auditing
- `jitter/` — v2.0.0 band-limited jitter bounds: statements, proofs, certificates, two independent verifiers, tamper tests
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `requirements.txt` — Citation, archival, and dependency metadata

## Acknowledgments

Claude Opus 5.5 (Anthropic) was used throughout this work: to search for the constructions, to write the proofs, the certificate generators and the verifiers, and to draft the manuscript. The bounds rest on the exact certificates and the independent verifiers in the accompanying repository.
