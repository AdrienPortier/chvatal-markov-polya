"""Generator of the two certificates of Section 6 (n >= 201, all theta >= 1).

Runs the derivation (derivation/*.py), which builds in exact rational
arithmetic the polynomials F_L, F_R of the proposition "Certificates" from the bounds of
the lemmas of Section 6 and its parametrization, and writes
G(u, e, t) = F(nu, eta, t)/nu^2 with u = 201 nu in [0, 1], e = eta, t in [0, 1]
to certificates/large_n_left.jsonl.gz and large_n_right.jsonl.gz.
Usage: python3 generate.py   (about 10 minutes)"""
import os, sys, subprocess, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "derivation"))
import certlib
from io_json import load_json, load_byj

HERE = os.path.dirname(os.path.abspath(__file__))
DER = os.path.join(HERE, "derivation")
STEPS = ["leftcert.py", "leftsub.py", "leftK.py", "rightcert.py", "exact_consts.py",
         "leftfinal2.py", "rightfinal2.py"]
NU0 = 201


def export(byj, side, path):
    from fractions import Fraction
    out = certlib.Writer(
        path, certificate=f"large_n_{side}",
        paper=f"Section 6, Proposition 'Certificates', {side} inequality (hypergeometric case, n >= 201, all theta >= 1)",
        claim=f"The polynomial G_{side[0].upper()}(u, e, t) is positive on [0,1]^3: all its Bernstein "
              "coefficients on [0,1]^3 are > 0. Here u = 201/n, e = eta = 1/theta, t = position of k "
              "in its critical window, and G = F/nu^2 with F as in Proposition 'Certificates' of Section 6.",
        record="i, j, k, c: the exact rational coefficient c of u^i e^j t^k.",
        variables=["u", "e", "t"])
    for jn in sorted(byj, key=int):
        f = Fraction(1, NU0) ** (int(jn) - 2)
        for (k, l), c in sorted(byj[jn].items(), key=lambda kv: (int(kv[0][0]), int(kv[0][1]))):
            jn_, k, l = int(jn), int(k), int(l)
            c = Fraction(int(c.p), int(c.q)) * f
            if c:
                out.write({"i": jn_ - 2, "j": k, "k": l, "c": certlib.q2s(c)})
    out.close()
    return out.n


def main():
    t0 = time.time()
    for s in ([] if "--export-only" in sys.argv else STEPS):
        print(f"[{time.time()-t0:5.0f}s] {s}", flush=True)
        r = subprocess.run([sys.executable, s], cwd=DER, capture_output=True, text=True)
        print(r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "", flush=True)
        if r.returncode:
            print(r.stderr); sys.exit(1)
    cert = os.path.join(HERE, "..", "certificates")
    nl = export(load_byj(load_json(os.path.join(DER, "leftNum_final.json"))["byj"]), "left",
                os.path.join(cert, "large_n_left.jsonl.gz"))
    nr = export(load_byj(load_json(os.path.join(DER, "rightNum.json"))["byj"]), "right",
                os.path.join(cert, "large_n_right.jsonl.gz"))
    print(f"terms: left={nl} right={nr}  time={time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
