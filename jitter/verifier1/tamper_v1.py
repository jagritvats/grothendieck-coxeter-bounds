"""A2: break-it tests for the certificate/verifier.  usage: tamper.py cert_dir"""
import sys, os, json, shutil, subprocess, copy
import numpy as np
from fractions import Fraction as Fr

PY = sys.executable; VER = os.path.join(os.path.dirname(__file__), "verify.py")
src = sys.argv[1]; work = src.rstrip("/\\") + "_tamper"


def run(meta=None, A=None, B=None, tag=""):
    shutil.rmtree(work, ignore_errors=True); shutil.copytree(src, work)
    m = json.load(open(f"{src}/certificate.json")) if meta is None else meta
    json.dump(m, open(f"{work}/certificate.json", "w"))
    d = np.load(f"{src}/signs.npz")
    np.savez_compressed(f"{work}/signs.npz", A=d["A"] if A is None else A, B=d["B"] if B is None else B)
    r = subprocess.run([PY, VER, work], capture_output=True, text=True)
    last = [l for l in r.stdout.splitlines() if l.startswith(("ACCEPT", "REJECT", "  certified"))]
    print(f"{tag:55s} exit={r.returncode}  " + " | ".join(last)[-160:])
    return r.returncode


m0 = json.load(open(f"{src}/certificate.json")); d = np.load(f"{src}/signs.npz"); A0, B0 = d["A"], d["B"]
res = {}
res["original"] = run(tag="original (expect ACCEPT)")
m = copy.deepcopy(m0); m["claim"] = str(Fr(sys.argv[2]) - Fr(1, 10 ** 9)) if len(sys.argv) > 2 else m["claim"]; res["claim-below"] = run(m, tag="claim 1e-9 below computed bound (expect REJECT)")
m = copy.deepcopy(m0); m["krivine_upper"] = "1782213/1000000"; res["kriv"] = run(m, tag="Krivine constant 1.782213 (< true; expect REJECT)")
m = copy.deepcopy(m0); m["weights"][1] = str(Fr(m["weights"][1]) * Fr(101, 100)); res["w"] = run(m, tag="weight 1 scaled by 1.01, others fixed (expect REJECT)")
A = A0.copy(); A[0, 0, 0] = 0; res["zero"] = run(A=A, tag="a sign set to 0 (expect REJECT)")
A = A0.copy(); A[0] = -A[0]; res["negA"] = run(A=A, tag="A_0 negated: v changes sign (expect REJECT)")
A = A0.copy(); idx = np.argwhere(A[0] == A[0]); A[0, A.shape[1] // 2, :A.shape[2] // 8] *= -1; res["flip"] = run(A=A, tag="flip 1/8 of one band of A_0 (expect REJECT)")
m = copy.deepcopy(m0); zb = m["zb_hex"]; zb[1], zb[2] = zb[2], zb[1]; res["zb"] = run(m, tag="band boundaries swapped (expect REJECT)")
m = copy.deepcopy(m0); k = sorted(m["beta"], key=int)[-1]; m["beta"][k] = str(Fr(m["beta"][k]) * Fr(11, 10)); res["beta"] = run(m, tag="top beta scaled by 1.1 (valid q but worse; expect REJECT)")
m = copy.deepcopy(m0); m["beta"]["2"] = "1/10"; res["even"] = run(m, tag="even-degree term in q (expect REJECT)")
bad = [k for k, v in res.items() if (v == 0) != (k == "original")]
print("UNEXPECTED:", bad if bad else "none")
shutil.rmtree(work, ignore_errors=True)
