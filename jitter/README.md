# Band-limited jitter upper bounds on K_G(3) and K_G(4)

## Claims (each certificate checked by two independent verifiers and one double-precision recomputation)

| L | Certificate | Claim | Bound verifier 1 computed | Bound verifier 2 computed | Label |
|---|---|---|---|---|---|
| 61 | `certificates/L61` | K_G(3) <= 362253/250000 = 1.449012 | 1.4490104567 | 1.449010456658 | proven |
| 101 | `certificates/L101` | K_G(3) <= 289327/200000 = 1.446635 | 1.4466334771 | 1.446633477075 | proven |
| 151 | `certificates/L151` | K_G(3) <= 1445827/1000000 = 1.445827 | 1.4458258839 | 1.4458258838623 | proven |

"Proven" here means: conditional on the theorem in `STATEMENT.md` and `PROOF.md`, and on the correctness of
the verifier software stacks listed below. Neither the theorem nor the code has had external human review.

Context: 1/ln 2 = 1.442695 (conjectured value). Published bound: 1.4546. Posted bound: 1.451263576.
An unpublished bound of 1.44705 has also been reported. See `PRIOR_ART.md` for sources.

## Contents
| Path | What it is |
|---|---|
| `STATEMENT.md` | the theorem |
| `PROOF.md` | full proof, constants, and what is trusted |
| `FORMAT.md` | certificate format |
| `certificates/L61`, `L101`, `L151` | `certificate.json` (rationals) and `signs.npz` (cell sign patterns) |
| `verifier1/verify.py` | mpmath interval arithmetic, sympy root isolation, exact integers and fractions |
| `verifier1/tamper_v1.py` | tamper suite driver |
| `verifier2/verify2.py` | python-flint/Arb. Written independently from STATEMENT.md and FORMAT.md only, without seeing verifier 1 |
| `tamper/certs/` | 2 original and 10 tampered certificates |
| `tamper/expected_verdicts.json` | expected verdicts for `tamper/certs/` |
| `third_check/` | a third, double-precision recomputation, and a Monte Carlo simulation of the local model itself, with its log |
| `PRIOR_ART.md` | confirmed references |

## Environments
- **Verifier 1:** Python 3.12 with numpy 2.5.5, mpmath 1.3.0 and sympy 1.14.0.
- **Verifier 2:** Python 3.12 with python-flint 0.9.0, numpy 2.5.5 and sympy 1.14.0. sympy is used only for
  a cross-check root count.

Example setup:
```
uv venv -p 3.12 v1env && uv pip install -p v1env numpy mpmath sympy
uv venv -p 3.12 v2env && uv pip install -p v2env numpy python-flint sympy
```

## Commands and expected output (run from this folder)
```
v1env/Scripts/python verifier1/verify.py certificates/L61
#   ... certified: K_G(3) <= 1.4490104567 ...   ACCEPT: K_G(3) <= 362253/250000          (~75 s)
v1env/Scripts/python verifier1/verify.py certificates/L101
#   ... certified: K_G(3) <= 1.4466334771 ...   ACCEPT: K_G(3) <= 289327/200000          (~3.5 min)
v1env/Scripts/python verifier1/verify.py certificates/L151
#   ... certified: K_G(3) <= 1.4458258839 ...   ACCEPT: K_G(3) <= 1445827/1000000        (~12 min)
v2env/Scripts/python verifier2/verify2.py certificates/L61 certificates/L101 certificates/L151
#   == certificates/L61: ACCEPT ... ratio upper = [1.44901045665800... +/- ...]
#   == certificates/L101: ACCEPT ... ratio upper = [1.44663347707527... +/- ...]
#   == certificates/L151: ACCEPT ... ratio upper = [1.44582588386232... +/- ...]
v2env/Scripts/python verifier2/verify2.py tamper/certs/*      # compare with tamper/expected_verdicts.json
v1env/Scripts/python verifier1/tamper_v1.py certificates/L61 14490104567/10000000000
#   expect: "UNEXPECTED: none"
cd third_check && ../v1env/Scripts/python kg3_jitter_third_check.py ../certificates/L61 && ../v1env/Scripts/python kg3_jitter_model_simulation.py ../certificates/L61
```

Note: `tamper_v1.py` writes a scratch copy next to the certificate (`<cert>_tamper`) and deletes it afterwards.

## Note on STATEMENT.md
An earlier draft of `STATEMENT.md` said the bound on int|q| used "adaptive subdivision". Both verifiers
actually use exact root isolation, and the current text says so. Nothing else changed.

## K_G(4) (S^3 version): `kg4_S3/`

| L | Certificate | Claim | Bound verifier 1 computed (`verify3.py`) | Bound verifier 2 computed (`verify2s3.py`) | Label |
|---|---|---|---|---|---|
| 61 | `kg4_S3/certificates/L61` | K_G(4) <= 762907/500000 = 1.525814 | 1.5258123691379 | 1.5258123691374785 | proven |

Compared against the previous K_G(4) upper bounds:
- rotation-average bound 1.529659227 (H4 certificate, Task E): ours is lower by 3.8e-3;
- public v1.1.0 bound 1.53345452: ours is lower by 7.6e-3.

Contents of `kg4_S3/`:
- the theorem, proof and format: `STATEMENT3.md`, `PROOF3.md`, `FORMAT3.md`;
- the two verifiers, written independently from STATEMENT3.md and FORMAT3.md;
- the test and tamper set with its expected verdicts, including the exact Werner analogue 3π/4.

```
v1env/Scripts/python kg4_S3/verifier1/verify3.py kg4_S3/certificates/L61      # ACCEPT, ~75 s
v2env/Scripts/python kg4_S3/verifier2/verify2s3.py kg4_S3/certificates/L61    # ACCEPT, ~2 min
```

Caveat: the certificate comes from a column-generation checkpoint at round 27, with pricing gap about 1e-5.
A fully converged run could lower the claim by about 1e-5 at most.
