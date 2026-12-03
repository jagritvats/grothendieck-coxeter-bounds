# Prior art check: K_G(3) bounds

Checked 2026-11-29 by fetching each source directly. Our new bound for comparison: K_G(3) <= 1.446635.

## 1. arXiv:2302.04721 — CONFIRMED

- **Title:** Improved local models and new Bell inequalities via Frank-Wolfe algorithms
- **Authors:** Sébastien Designolle, Gabriele Iommazzo, Mathieu Besançon, Sebastian Knebel, Patrick Gelß, Sebastian Pokutta
- **Dates:** v1 9 Feb 2023; v2 14 Mar 2023; v3 18 Oct 2023; v4 5 Oct 2026 (erratum on the multipartite results and Lemma 2)
- **Published:** Phys. Rev. Research 5, 043059 (2023), DOI 10.1103/PhysRevResearch.5.043059
- **Covers:** Frank-Wolfe construction of local models and Bell inequalities for two-outcome Bell scenarios. It improves both bounds on the critical visibility of two-qubit Werner states under projective measurements. The bounds are "fully analytical", giving **1.4367 <= K_G(3) <= 1.4546**. The upper bound comes from a finite local model (406 directions, per lemmata PR #63) extended to all measurements. The code is in the Julia package BellPolytopes.jl.
- **Does not cover:** It has no random-rotation or jitter extension beyond its own finite-model argument. Its multipartite results were corrected in the v4 erratum.
- **Later refinement:** arXiv:2409.03739 (Designolle, Vértesi, Pokutta, "Better bounds on finite-order Grothendieck constants", Phys. Rev. A 113, 022401 (2026)) raises the lower bound to **K_G(3) >= 1.43670**, compared with a state of the art of 1.43665. It uses a Lasserre-refined quantum point on the 97x97 matrix from 2302.04721. It does not improve the upper bound; it cites "K_G(3) <= 1.455 from [14]".
- **Sources:** https://arxiv.org/abs/2302.04721 , https://arxiv.org/html/2409.03739v4

## 2. ZIB-IOL/lemmata PR #63 — CONFIRMED (one number does not match)

- **Title:** "Tighten both bounds on the real Grothendieck constant of order three"
- **Author:** pokutta (Sebastian Pokutta), who also merged it
- **Date and state:** 27 Nov 2026, merged into main (commit 3f774f2, merged as d7f902a). It updates lemmata entry 2611.00009. This is a posted repository entry, not a peer-reviewed publication.
- **States:** **1.4396139030752404 < K_G(3) < 1.451263576**
  - Lower bound: a 141x321 integer matrix with rational vectors gives the ratio 1.43961390307524045025...; its classical maximum is 641951276514383746. The certificate combines an exhaustive search over 4,309 near-optimal signings (up to symmetry) with an integer bound on the complement.
  - Upper bound: a shared random rotation extends the published 406-direction local model of Designolle et al. to arbitrary measurement directions. The spherical proof controls mean support, mean radial distance and pointwise rounding errors.
  - Lean: `order_three_split` checks the lower-bound witness. `order_three_rotation_upper` derives Q3(M)/C(M) <= 1.4512635753.
  - Cross-checks: the upper-bound checker matched the original Julia supplement. A separate C++ run reproduced the lower-bound maximum.
  - Literature note in the PR: "Márton et al. report a stronger upper bound of 1.44705, from unpublished work by L. E. Porto et al., communicated by Sébastien Designolle"; this entry uses the published 406-direction model instead.
- **Mismatch:** the figure **1.4397 does not appear**. The lower bound is 1.43961... (it rounds to 1.4396).
- **Does not cover:** its upper bound, 1.45126, is weaker than both 1.44705 (unpublished) and our 1.446635.
- **Source:** https://github.com/ZIB-IOL/lemmata/pull/63

## 3. arXiv:2611.22893 — CONFIRMED

- **Title:** Exact classical bounds of bipartite correlation Bell inequalities using improved branch-and-bound
- **Authors:** István Márton, Erika Bene, Péter Diviánszky, Tamás Vértesi
- **Dates:** v1 17 Nov 2026 only; no journal reference
- **Covers:** an improved branch-and-bound algorithm for exact local bounds of correlation Bell inequalities. It uses see-saw warm starts, greedy row reordering and OpenMP, and handles square matrices up to 130x130 and rectangular ones up to 81x321. It gives new lower bounds on K_G(d) for d = 3, 4, 5 and 7, including **K_G(3) >= 1.438746**. The reference lower bounds it compares against are 1.43670, 1.48579, 1.49339 and 1.49339 for d = 3, 4, 5, 7.
- **Exact sentences (from the Introduction):** "For d=3, the best published rigorous bounds are 1.43670≤K_G(3)≤1.45463" and "A more recent, unpublished result improves the upper bound to K_G(3)≤1.44705". The attribution to L. E. Porto et al., via S. Designolle, comes from the lemmata PR #63 description. I did not find the attribution in the part of the paper I read (the first ~100k of 144k characters); it may be in the citation or acknowledgements. The rectangular instances were "supplied by S. Designolle".
- **Does not cover:** it gives lower bounds only; the upper bound is cited, not proved. Its lower bound, 1.438746, is below the PR #63 lower bound of 1.43961.
- **Source:** https://arxiv.org/abs/2611.22893 , https://arxiv.org/html/2611.22893

## 4. arXiv:2610.10477 — CONFIRMED

- **Title:** Primal/Dual Method for the Grothendieck Constant
- **Authors:** Steven Heilman, Chris Jones, Giulio Malavolta
- **Dates:** v1 7 Oct 2026; v2 14 Nov 2026; cs.CC; no journal reference
- **Covers:** the **unbounded-dimension** constant K_G, with **1.773 <= K_G <= 1.7799** ("We determine the hundredths digit of the real Grothendieck constant") and a heuristic estimate K_G ≈ 1.779. It uses Gaussian duality theory (Hermite projection games, Krivine rounding schemes) and a heuristic primal/dual search followed by rigorous certification. The certificates reduce to thousands of numerical inequalities, and AI tools were used for the search and certification.
- **Repository:** github.com/christophsjones/RealGrothendieck exists and is public. The README is titled "Grothendieck constant: numerical certificates" and cites arXiv:2610.10477. It states a lower bound of 1773000000000/999999998227 (> 1.773) and an upper bound of 1779893/1000000 = 1.779893, and says the repository was generated by "GPT-6 Astra". The arXiv page itself does not link to the repository.
- **Does not cover:** finite dimension or K_G(3); the README does not mention K_G(3).
- **Sources:** https://arxiv.org/abs/2610.10477 , https://github.com/christophsjones/RealGrothendieck

## 5. arXiv:2609.35399 — CONFIRMED

- **Title:** Heuristic lower bounds on real Grothendieck constants of finite and infinite order
- **Authors:** Erika Bene, Tamás Vértesi
- **Dates:** v1 28 Sep 2026; quant-ph; no journal reference
- **Covers:** rotationally invariant **cubic kernels** used to build candidate lower bounds. If their Conjecture 1 (hemispherical strategies are optimal) holds, K_G >= 9π/16 ≈ 1.767146, improving on the rigorous 6π/11 ≈ 1.713596. It builds finite matrices in dimensions up to 24 and uses see-saw optimization to suggest improved K_G(d) lower bounds for d = 4 to 24. It also gives candidate dimension witnesses.
- **On d = 3:** K_G^cub(3) = 64/45 ≈ 1.422222, "below the rigorous lower bound 1.43670", and "Exactness is already ruled out in dimension three." It quotes the rigorous bounds 1.43670 <= K_G(3) <= 1.4546. It also cites a machine-learning estimate by von Selzam and Marquardt, p_c ≈ 0.691, giving K_G(3) ≈ 1.447, which it says "does not provide a rigorous bound".
- **Does not cover:** rigorous bounds (its results are conditional or heuristic), upper bounds, or any improvement for d = 3.
- **Source:** https://arxiv.org/abs/2609.35399

## 6. arXiv:2608.11158 — CONFIRMED (with a caveat)

- **Title:** New Lower and Upper Bounds for the Grothendieck Constant
- **Authors:** Rahul Saha, Alan Li, Anton Xue, Swarat Chaudhuri, Adam Klivans, Pravesh K. Kothari, Raghu Meka
- **Dates:** v1 11 Aug 2026; v2 12 Aug 2026; cs.CC
- **Covers:** the unbounded-dimension K_G, with **6π/11 <= K_G <= π/(2 log(1+√2)) − 1e-4**, which determines the tenths digit as 7.
  - Upper bound: the first asymptotic construction of rounding schemes. The cubic-quintic scheme uses sgn(w + ϑ He3(x)) with the degree-3 Hermite polynomial He3(s) = (s^3 − 3s)/√6. It is verified by interval arithmetic.
  - Lower bound: limitations on asymptotically optimal Krivine schemes; the key fiber inequality (Theorem 9.3) is labelled "Proof sketch" in the main text, with the full proof in Appendix D, which I did not read.
  - Found with a long-horizon AI research system.
- **Caveat:** "degree-3 Hermite kernel bound" is a fair description only if it means the He3 perturbation in the upper-bound rounding scheme.
- **Does not cover:** finite-dimensional K_G(d) or K_G(3). Finite-dimensional schemes appear only as approximations.
- **Source:** https://arxiv.org/abs/2608.11158

## 7. Heinävaara research statement — CONFIRMED

- **Document:** "Research Statement", Otte Heinävaara, dated November 22, 2023 (Princeton)
- **URL:** https://web.math.princeton.edu/~oeh/research_statement_Otte.pdf
- **Quote (Introduction):** "One of my projects has been investigating, with Vijay Bhattiprolu, Grothendieck's inequality, introduced in the seminal work [Gro53]. In our ongoing work, we make the conjecture that the 3-dimensional Grothendieck constant K_G(3) = 1/log(2) ≈ 1.4427. This is based on a careful analysis and modification of the argument of Braverman–Makarychev–Makarychev–Naor [BMMN13]."
- **Quote (§3.15):** "We observe that the natural analogue of this perturbation argument fails for d = 3, and a variant of König's conjecture then suggests that K_G(3) = 1/log(2). We have convincing evidence for the conjecture based on numerical analysis of discretizations."
- **Covers:** a conjecture backed by numerical evidence, with no proof, credited jointly to Heinävaara and Bhattiprolu.
- **Note:** 1/ln 2 ≈ 1.442695 is below our 1.446635, so our bound is consistent with the conjecture.

## Extra: other upper bounds on K_G(3) from local models (6 searches)

- **Acín, Gisin, Toner**, quant-ph/0606138, Phys. Rev. A 73, 062105 (2006): a two-qubit Werner state has a local model for projective measurements iff p <= 1/K_G(3).
- **Hirsch, Quintino, Vértesi, Navascués, Brunner**, arXiv:1609.06114, Quantum (2017), "Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant K_G(3)": v ≈ 0.6829, so K_G(3) <= 1.4644. It also gives a POVM model up to v ≈ 0.4553.
- **Designolle et al. 2302.04721:** K_G(3) <= 1.4546 (item 1).
- **PR #63** (rotation extension of the 406-direction model): K_G(3) < 1.451263576 (item 2).
- **L. E. Porto et al.:** unpublished, K_G(3) <= 1.44705 (via 2611.22893 and PR #63). I found no preprint by Porto.
- **von Selzam and Marquardt**, likely arXiv:2407.04673, "Discovering Local Hidden-Variable Models for Arbitrary Multipartite Entangled States and Arbitrary Measurements": a numerical machine-learning estimate v_c ≈ 0.691, i.e. K_G(3) ≈ 1.447, not rigorous (as cited in 2609.35399). The author attribution for 2407.04673 was not checked on its own page.
- **No paper found** using band-limited jitter, noisy-measurement simulation, or Krivine-type absorption of residuals to bound K_G(3). The nearest is PR #63's shared random rotation with rounding-error control, which is a different mechanism.
