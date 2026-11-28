# Improved Upper Bounds on $K_G(3)$ and $K_G(4)$ via Non-Crystallographic Coxeter Reduction over $\mathbb{Q}(\sqrt{5})$

**Author:** Jagrit Vats (Independent Researcher, Bengaluru, India · [ORCID 0009-0007-6256-031X](https://orcid.org/0009-0007-6256-031X) · [github.com/jagritvats](https://github.com/jagritvats))  
**Repository:** [github.com/jagritvats/grothendieck-coxeter-bounds](https://github.com/jagritvats/grothendieck-coxeter-bounds)

This repository contains the self-contained verification artifacts and manuscript accompanying *"Improved Upper Bounds on the Three- and Four-Dimensional Real Grothendieck Constants and Two-Qubit Werner Bell Locality via Non-Crystallographic Coxeter Reduction over $\mathbb{Q}(\sqrt{5})$."*

---

## Summary of Certified Bounds

| Quantity | Certified Bound (Exact Rational) | Decimal | Prior Upper / Lower Bound | Certificate & Symmetry |
| :--- | :--- | :--- | :--- | :--- |
| **$K_G(3)$** | $\le \dfrac{2{,}903{,}444{,}863}{2{,}000{,}000{,}000}$ | $\mathbf{1.4517224315}$ | $\le 16/11 \approx 1.45455$ (reported as $1.4546$; Designolle, Iommazzo, Besançon, Knebel, Gelß, Pokutta, PRR 2023, `arXiv:2302.04721`) | $H_3 = I_h$ ($|H_3| = 120$), warped $f = 10$ ($m = 501$, $D = 2{,}204$, $K = 4{,}398$); closes **15.8%** of $[1.43670, 16/11]$ (**16.1%** of $[1.43670, 1.4546]$) |
| **$v_c^{\mathrm{proj}}(\rho_v^W)$ (IQOQI OQP N11)** | $\ge \dfrac{2{,}000{,}000{,}000}{2{,}903{,}444{,}863}$ | $\mathbf{0.6888369142\dots}$ | $\ge 11/16 = 0.6875$ (`arXiv:2302.04721`) | Exact reciprocal $1 / K_G(3)$ |
| **$K_G(4)$** | $\le \dfrac{1{,}539{,}152{,}001}{1{,}000{,}000{,}000}$ | $\mathbf{1.5391520010}$ | $\le \pi/2 \approx 1.57079633$ (Krivine 1979) | $H_4$ ($|H_4| = 14{,}400$), $600$-cell $f = 4$ ($m = 3{,}240$, $D = 967$, $K = 967$ basic atoms); rational bridge $1.5391520010 < 1.54 < 25/16 < \pi/2$ via $\sin(25/48) < 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$ |
| **$v_c^{\mathrm{proj}}(S^3)$** | $\ge \dfrac{1{,}000{,}000{,}000}{1{,}539{,}152{,}001}$ | $\mathbf{0.6497084104\dots}$ | $\ge 2/\pi \approx 0.63661977$ (Krivine 1979) | Exact reciprocal $1 / K_G(4)$ |
| **$K_G^{\mathrm{SG}}(4)$** | $= \pi / 2$ (exact) | $\mathbf{1.5707963268\dots}$ | $\pi / 2$ | Jacobi–Anger identity $\sum_{k=1}^\infty 8k^2 J_{2k}(1) = 1$ + 100-digit `mpmath.iv` |

---

## Independent Verification

### 1. Primary End-to-End Proof Certificate: AST-Audited Zero-Float Python Suite (`verify_all_m2.py`)
```bash
pip install -r requirements.txt
python -B -W error verify_all_m2.py
```
`verify_all_m2.py` is the **primary end-to-end exact $\mathbb{Q}(\sqrt{5})$ proof certificate**. It runs in **under four minutes** on a standard workstation CPU and executes four gates:
- **Gate 0 (Syntactic AST Zero-Float Audit):** Parses the AST of `QSqrt5`, `verify_kg3_pure_exact`, and `verify_kg4_pure_exact` and rejects any `float` literal or floating-point / convex-hull / linear-algebra identifier.
- **Gate 1 (100-Digit `mpmath.iv` Sonine–Gegenbauer–Bessel Enclosure):** Certifies outward-rounded enclosures of $K_G^{\mathrm{SG}}(3)$ and $K_G^{\mathrm{SG}}(4)$ (verifying $\pi/2 \in K_G^{\mathrm{SG}}(4)$ and $\sum_{k=1}^{35} 8k^2 J_{2k}(1) = 1$ within $10^{-75}$) via `certify_bessel_gegenbauer_iv.py`.
- **Gate 2 (Exact $\mathbb{Q}(\sqrt{5})^3$ Verification of $K_G(3)$):** Independently generates all $120$ exact orthogonal matrices of $H_3$, verifies axis non-degeneracy and antipodal distinctness, checks $\partial \mathcal{T} = 0$, positive orientation determinants, and exact ray winding $= 1$ across all $2{,}000$ triangles to certify $\eta_3^2 \in \mathbb{Q}(\sqrt{5})$, reconstructs all $2{,}204$ signed $(H_3 \times \mathbb{Z}_{AB})$ orbits, and verifies the $4{,}398$-strategy decomposition and exact $\ell_{1,\infty}$ residual in pure integer/rational arithmetic (`kg3_h3_exact_certificate.json`).
- **Gate 3 (Exact $\mathbb{Q}(\sqrt{5})^4$ Verification of $K_G(4)$):** Independently generates all $14{,}400$ elements of $H_4$ from exact $\mathbb{Q}(\sqrt{5})^4$ unit-norm roots, checks $\partial \mathcal{T} = 0$, positive 4D determinants, $H_4$-equivariance, and exact ray winding $= 1$ across all $38{,}400$ oriented $3$-simplices to certify $\eta_4^2 \in \mathbb{Q}(\sqrt{5})$, reconstructs all $967$ signed $(H_4 \times \mathbb{Z}_{AB})$ orbits, verifies the $967$-strategy decomposition and exact $\ell_{1,\infty}$ residual (`kg4_h4_exact_certificate.json`), and proves $K_G(4) \le 1.5391520010 < 1.54 < 25/16 < \pi/2$ purely rationally using $\sin(25/48) < 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$.

### 2. Lightweight Zero-Axiom Lean 4.36.0 Arithmetic Supplement (`GrothendieckCoxeterBounds.lean`)
```bash
lean GrothendieckCoxeterBounds.lean
```
`GrothendieckCoxeterBounds.lean` is a standalone **339-line** lightweight zero-axiom arithmetic supplement (`Init` core only — zero Mathlib dependencies, **20 theorems**, zero `sorry`, zero `native_decide`, zero custom axioms).

**Exact verification boundaries (honest scope):**
- **Kernel-checked in `GrothendieckCoxeterBounds.lean`:**
  - Exact ring laws, Galois conjugation, and algebraic norm multiplicativity (`znorm_mul`) in $\mathbb{Z}[\sqrt{5}]$, plus soundness of the integer positivity decision procedure (`isNonnegZSqrt5_sound`).
  - Exact squared norms and an adjacent inner product of representative $4\times$-scaled golden $H_3$ and $H_4$ root vectors (`h3_golden_reflection_unit_norm`, `h4_600cell_root_unit_norm`, `h4_600cell_adjacent_dot`).
  - Abstract integer $\ell_{1,\infty}$ column-max duality (`column_linf_l1_duality`, `optSigns_isSignVec`, `optSigns_achieves_l1`), weighted local bound (`weighted_local_bound`), and 6-integer star-shrinking ratio reduction (`star_shrinking_ratio_certificate`).
  - Kernel positivity of the hardcoded $\mathbb{Z}[\sqrt{5}]$ final ratio slack inequalities exported from `verify_all_m2.py` (`kg3_v2_record_certificate_valid` and `kg4_v2_shatters_1540_and_krivine_pi_over_2`, including the elementary fifth-order Taylor inequality confirming $x - x^3/6 + x^5/120 = 3{,}043{,}002{,}725 / 6{,}115{,}295{,}232 < 1/2$ at $x = 25/48$ for the rational bridge $25/16 < \pi/2$).
- **Outside Lean 4 scope (verified end-to-end by `verify_all_m2.py` and proved in `paper.tex`):**
  - `GrothendieckCoxeterBounds.lean` does **not** formalize $K_G(d)$, $S^2/S^3$, full $H_3/H_4$ group actions, simplicial triangulations ($2{,}000$ triangles / $38{,}400$ $3$-simplices), JSON certificate parsing, or the $4{,}398$-strategy / $967$-strategy integer matrix sums. All finite algebraic and combinatorial checks are verified from scratch by the primary certificate `verify_all_m2.py`, the analytical proofs of Lemma 3.1, Propositions 3.2–3.3, and Theorem 2.3 (Jacobi–Anger) are given in `paper.tex`, and the $100$-digit Bessel enclosures are verified in `certify_bessel_gegenbauer_iv.py`.

---

## Contents

- `paper.tex` — Complete LaTeX manuscript
- `verify_all_m2.py` — Primary end-to-end AST-audited zero-float $\mathbb{Q}(\sqrt{5})$ proof certificate
- `certify_bessel_gegenbauer_iv.py` — 100-digit outward-rounded `mpmath.iv` Sonine–Gegenbauer–Bessel certifier
- `kg3_h3_exact_certificate.json` — Bundled exact $\mathbb{Q}(\sqrt{5})^3$ $H_3$ ($f = 10$) certificate
- `kg4_h4_exact_certificate.json` — Bundled exact $\mathbb{Q}(\sqrt{5})^4$ $H_4$ ($f = 4$) certificate
- `GrothendieckCoxeterBounds.lean` — Lightweight zero-axiom Lean 4.36.0 arithmetic supplement (339 lines, 20 theorems)
- `colab_coxeter_grothendieck_gpu.ipynb` — Accompanying CUDA/Colab GPU accelerator notebook for higher-frequency exploration
- `.github/workflows/verify.yml` — Automated CI running `python -B -W error verify_all_m2.py` and Lean 4.36.0 kernel + axiom auditing
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `requirements.txt` — Citation, archival, and dependency metadata

## Acknowledgments and Use of AI-Assisted Tools

Large language models assisted during this project with exploratory search, verification-script scaffolding, and LaTeX drafting. Every proof, algebraic derivation, numerical claim, and bibliographic citation was checked by the author, and all main bounds are verified deterministically by exact $\mathbb{Q}(\sqrt{5})$ arithmetic in `verify_all_m2.py`, 100-digit outward-rounded `mpmath.iv` enclosures in `certify_bessel_gegenbauer_iv.py`, and lightweight zero-axiom arithmetic cross-checks in `GrothendieckCoxeterBounds.lean`.
