"""Check all the certificates of the paper.

Runs the checker of each certificate on the files of certificates/ and
writes one result per certificate in results/.  A certificate is VALID when
its checker found no error; any FAILED line means that the corresponding
step of the proof is not established by the published data.
Usage: python3 verify_all.py          (about 15 minutes on 4 cores)
       python3 verify_all.py --regenerate   (rebuild the certificates first)"""
import json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [  # (folder, certificates checked, statement of the paper)
    ("small_n", ["small_n"], "Appendix A: hypergeometric case, 3 <= n <= 200"),
    ("large_n", ["large_n_left", "large_n_right"], "Section 6: hypergeometric case, n >= 201"),
    ("beta_binomial", ["beta_binomial"], "Section 8: beta-binomial case, 0 < rho < 1, all n >= 3"),
]


def main():
    t0 = time.time()
    if "--regenerate" in sys.argv:
        for folder, _, _ in STEPS:
            print(f"== generating {folder}", flush=True)
            subprocess.run([sys.executable, os.path.join(HERE, folder, "generate.py")], check=True)
    results = {}
    for folder, names, stmt in STEPS:
        print(f"== checking {folder}: {stmt}", flush=True)
        process = subprocess.run([sys.executable, os.path.join(HERE, folder, "check.py")])
        for name in names:
            path = os.path.join(HERE, "results", name + ".json")
            valid = False
            if process.returncode == 0 and os.path.exists(path):
                with open(path) as result_file:
                    valid = json.load(result_file)["valid"]
            results[name] = valid
    print()
    print("Summary (VALID = the checker found no error; FAILED = the step is not established)")
    for _, names, stmt in STEPS:
        for name in names:
            print(f"  {name:15s} {'VALID ' if results[name] else 'FAILED'}  {stmt}")
    print(f"total time {time.time() - t0:.0f}s")
    sys.exit(0 if all(results.values()) else 1)


if __name__ == "__main__":
    main()
