# Improved Upper Bounds on $K_G(3)$ and $K_G(4)$ via Non-Crystallographic Coxeter Reduction over $\mathbb{Q}(\sqrt{5})$

**Author:** Jagrit Vats (Independent Researcher, Bengaluru, India · [ORCID 0009-0007-6256-031X](https://orcid.org/0009-0007-6256-031X) · [github.com/jagritvats](https://github.com/jagritvats))  
**Repository:** [github.com/jagritvats/grothendieck-coxeter-bounds](https://github.com/jagritvats/grothendieck-coxeter-bounds)

This repository contains the self-contained verification artifacts and manuscript accompanying *"Improved Upper Bounds on the Three- and Four-Dimensional Real Grothendieck Constants and Two-Qubit Werner Bell Locality via Non-Crystallographic Coxeter Reduction over $\mathbb{Q}(\sqrt{5})$."*

---

## Summary of Certified Bounds

| Quantity | Certified Bound (Exact Rational) | Decimal | Prior Bound Improved / Opposite Bound | Certificate & Symmetry |
| :--- | :--- | :--- | :--- | :--- |
| **$K_G(3)$** | $\le \dfrac{2{,}903{,}444{,}863}{2{,}000{,}000{,}000}$ | $\mathbf{1.4517224315}$ | $\le 1.4546336567\dots$ (reported rounded as $1.4546$; Designolle, Iommazzo, Besançon, Knebel, Gelß, Pokutta, PRR 2023, `arXiv:2302.04721`); lower bound $\ge 1.43670$ (`arXiv:2409.03739`) | $H_3 = I_h$ ($|H_3| = 120$), warped $f = 10$ ($m = 501$, $D = 2{,}204$, $K = 4{,}398$); closes **16.23%** of $[1.43670, 1.4546336567\dots]$ (**16.1%** against $1.4546$) |
| **$v_c^{\mathrm{proj}}(\rho_v^W)$ (IQOQI OQP N11)** | $\ge \dfrac{2{,}000{,}000{,}000}{2{,}903{,}444{,}863}$ | $\mathbf{0.6888369142\dots}$ | $\ge v_{\mathrm{low}} = 0.6874583132\dots$ (reported as $0.6875$; `arXiv:2302.04721`); upper bound $\le 0.69604$ (`arXiv:2409.03739`) | Exact reciprocal $1 / K_G(3)$ |
| **$K_G(4)$** | $\le \dfrac{1{,}539{,}152{,}001}{1{,}000{,}000{,}000}$ | $\mathbf{1.5391520010}$ | $\le \pi/2 \approx 1.57079633$ (Krivine 1979); lower bounds $\ge 1.4821$ (Diviánszky, Bene, Vértesi 2017, Sec. III.B) and $\ge 1.48579$ (`arXiv:2409.03739`) | $H_4$ ($|H_4| = 14{,}400$), $600$-cell $f = 4$ ($m = 3{,}240$, $D = 967$, $K = 967$ basic atoms); rational bridge $1.5391520010 < 1.54 < 25/16 < \pi/2$ via $\sin(25/48) < 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$ |
| **$v_c^{\mathrm{proj}}(S^3)$** | $\ge \dfrac{1{,}000{,}000{,}000}{1{,}539{,}152{,}001}$ | $\mathbf{0.6497084104\dots}$ | $\ge 2/\pi \approx 0.63661977$ (Krivine 1979); upper bound $\le 0.67305$ (`arXiv:2409.03739`) | Exact reciprocal $1 / K_G(4)$ |
| **$K_G^{\mathrm{SG}}(4)$** | $= \pi / 2$ (exact) | $\mathbf{1.5707963268\dots}$ | $\Phi_4(v) = \pi v / 2$ on $(0, 1]$ (Krivine 1977, Prop. 12) | Concise Jacobi–Anger re-derivation (Proposition 2.3) + 100-digit `mpmath.iv` |

*Note on $d = 3$ column generation:* For $f = 10$ ($D = 2{,}204$), the heuristic 4-tier Max-2-XOR pricing search observed a maximum reduced-cost score of `1.003788` (a lower bound on the global pricing maximum that does not certify dual proximity to the exact LP optimum); our rigorous upper bound $K_G(3) \le 1.4517224315$ is proved independently by the explicit non-negative decomposition and exact $\ell_{1,\infty}$ residual via Lemma 3.1.

---

## Independent Verification

### 1. Primary End-to-End Proof Certificate: AST-Audited Zero-Float Python Suite (`verify_all_m2.py`)
```bash
pip install -r requirements.txt
python -B -W error verify_all_m2.py
```
`verify_all_m2.py` is the **primary end-to-end exact $\mathbb{Q}(\sqrt{5})$ proof certificate**. It runs in **under four minutes** on a standard workstation CPU and executes four gates:
- **Gate 0 (Syntactic AST Zero-Float Audit):** Parses the AST of `QSqrt5`, `verify_kg3_pure_exact`, and `verify_kg4_pure_exact` and rejects any `float` literal or floating-point / convex-hull / linear-algebra identifier.
- **Gate 1 (100-Digit `mpmath.iv` Sonine–Gegenbauer–Bessel Enclosure):** Certifies outward-rounded enclosures of $K_G^{\mathrm{SG}}(3)$ and $K_G^{\mathrm{SG}}(4)$ (verifying $\pi/2 \in K_G^{\mathrm{SG}}(4)$ and $\sum_{k=1}^{35} 8k^2 J_{2k}(1) = 1$ within $10^{-75}$) via `certify_bessel_gegenbauer_iv.py`, using exact arbitrary-precision Python integers (`math.factorial`, `math.comb`) and a startup outward-rounding check on the exact 242-digit integer `140!`.
- **Gate 2 (Exact $\mathbb{Q}(\sqrt{5})^3$ Verification of $K_G(3)$):** Independently generates all $120$ exact orthogonal matrices of $H_3$, verifies axis non-degeneracy and antipodal distinctness, checks $\partial \mathcal{T} = 0$, positive orientation determinants, and exact ray winding $= 1$ across all $2{,}000$ triangles to certify $\eta_3^2 \in \mathbb{Q}(\sqrt{5})$, reconstructs all $2{,}204$ signed $(H_3 \times \mathbb{Z}_{AB})$ orbits, and verifies the $4{,}398$-strategy decomposition and exact $\ell_{1,\infty}$ residual in pure integer/rational arithmetic (`kg3_h3_exact_certificate.json`).
- **Gate 3 (Exact $\mathbb{Q}(\sqrt{5})^4$ Verification of $K_G(4)$):** Independently generates all $14{,}400$ elements of $H_4$ from exact $\mathbb{Q}(\sqrt{5})^4$ unit-norm roots and confirms strict $H_4$-invariance of the vertex set $V$. Because the $38{,}400$-simplex boundary triangulation from `ConvexHull` triangulates coplanar $4\mathrm{D}$ faces asymmetrically and is not assumed $H_4$-equivariant, Gate 3 certifies $\partial \mathcal{T} = 0$ and exact ray winding $= 1$ directly across all $38{,}400$ oriented $3$-simplices, verifies $\det_4 > 0$ and $\|\vec{h}_f\|_2^2$ on every simplex either via an explicitly matched orientation-preserving $H_4$ image present in the triangulation or by direct evaluation, and asserts full coverage via `np.all(visited_tet)` to certify $\eta_4^2 \in \mathbb{Q}(\sqrt{5})$. It then reconstructs all $967$ signed $(H_4 \times \mathbb{Z}_{AB})$ orbits, verifies the $967$-strategy decomposition and exact $\ell_{1,\infty}$ residual (`kg4_h4_exact_certificate.json`), and proves $K_G(4) \le 1.5391520010 < 1.54 < 25/16 < \pi/2$ purely rationally using $\sin(25/48) < 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$.

### 2. Lightweight Zero-Axiom Lean 4.36.0 Arithmetic Supplement (`GrothendieckCoxeterBounds.lean`)
```bash
lean GrothendieckCoxeterBounds.lean
```
`GrothendieckCoxeterBounds.lean` is a standalone **340-line** lightweight zero-axiom arithmetic supplement (`Init` core only — zero Mathlib dependencies, **20 theorems**, zero `sorry`, zero `native_decide`, zero custom axioms).

**Exact verification boundaries (honest scope):**
- **Kernel-checked in `GrothendieckCoxeterBounds.lean`:**
  - Exact ring laws, Galois conjugation, and algebraic norm multiplicativity (`znorm_mul`) in $\mathbb{Z}[\sqrt{5}]$, plus soundness of the integer positivity decision procedure (`isNonnegZSqrt5_sound`).
  - Exact squared norms and an adjacent inner product of representative $4\times$-scaled golden $H_3$ and $H_4$ root vectors (`h3_golden_reflection_unit_norm`, `h4_600cell_root_unit_norm`, `h4_600cell_adjacent_dot`).
  - Abstract integer $\ell_{1,\infty}$ column-max duality (`column_linf_l1_duality`, `optSigns_isSignVec`, `optSigns_achieves_l1`), weighted local bound (`weighted_local_bound`), and 6-integer star-shrinking ratio reduction (`star_shrinking_ratio_certificate`).
  - Kernel positivity of the hardcoded $\mathbb{Z}[\sqrt{5}]$ final ratio slack inequalities exported from `verify_all_m2.py` (`kg3_v2_record_certificate_valid` and `kg4_v2_shatters_1540_and_krivine_pi_over_2`, including the elementary fifth-order Taylor inequality confirming $x - x^3/6 + x^5/120 = 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$ at $x = 25/48$ for the rational bridge $25/16 < \pi/2$).
- **Outside Lean 4 scope (verified end-to-end by `verify_all_m2.py` and proved in `paper.tex`):**
  - `GrothendieckCoxeterBounds.lean` does **not** formalize $K_G(d)$, $S^2/S^3$, full $H_3/H_4$ group actions, simplicial triangulations ($2{,}000$ triangles / $38{,}400$ $3$-simplices), JSON certificate parsing, or the $4{,}398$-strategy / $967$-strategy integer matrix sums. All finite algebraic and combinatorial checks are verified from scratch by the primary certificate `verify_all_m2.py`, the analytical proofs of Lemma 3.1, Propositions 3.2–3.3, and Proposition 2.3 (Jacobi–Anger re-derivation of Krivine 1977, Prop. 12) are given in `paper.tex`, and the $100$-digit Bessel enclosures are verified in `certify_bessel_gegenbauer_iv.py`.

---

## Contents

- `paper.tex` — Complete LaTeX manuscript
- `verify_all_m2.py` — Primary end-to-end AST-audited zero-float $\mathbb{Q}(\sqrt{5})$ proof certificate
- `certify_bessel_gegenbauer_iv.py` — 100-digit outward-rounded `mpmath.iv` Sonine–Gegenbauer–Bessel certifier (exact `math.factorial`/`math.comb` + `140!` check)
- `kg3_h3_exact_certificate.json` — Bundled exact $\mathbb{Q}(\sqrt{5})^3$ $H_3$ ($f = 10$) certificate
- `kg4_h4_exact_certificate.json` — Bundled exact $\mathbb{Q}(\sqrt{5})^4$ $H_4$ ($f = 4$) certificate
- `GrothendieckCoxeterBounds.lean` — Lightweight zero-axiom Lean 4.36.0 arithmetic supplement (340 lines, 20 theorems)
- `archive_v1/` — Archived intermediate exact $\mathbb{Q}(\sqrt{5})$ certificates for Table 2 ($H_3$ $f = 9$ and $H_4$ $f = 3$)
- `push_v2/` — Self-contained C++20 OpenMP orbit-builder and 4-tier Orbit-BPCG search engines (`bpcg_v2.cpp`, `orb_tools_v2.cpp`)
- `colab_coxeter_grothendieck_gpu.ipynb` — Accompanying CUDA/Colab GPU accelerator notebook for higher-frequency exploration
- `.github/workflows/verify.yml` — Automated CI running `python -B -W error verify_all_m2.py` and Lean 4.36.0 kernel + axiom auditing
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `requirements.txt` — Citation, archival, and dependency metadata

## Acknowledgments and Use of AI-Assisted Tools

Large language models assisted during this project with exploratory search, verification-script scaffolding, and LaTeX drafting. Every proof, algebraic derivation, numerical claim, and bibliographic citation was checked by the author, and all main bounds are verified deterministically by exact $\mathbb{Q}(\sqrt{5})$ arithmetic in `verify_all_m2.py`, 100-digit outward-rounded `mpmath.iv` enclosures in `certify_bessel_gegenbauer_iv.py`, and lightweight zero-axiom arithmetic cross-checks in `GrothendieckCoxeterBounds.lean`.
