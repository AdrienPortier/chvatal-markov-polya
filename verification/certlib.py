"""Common certificate format for the three computer-assisted steps of the paper.

A certificate is a gzip-compressed JSON Lines file:
  * line 1  : a header (dict) with keys
              format      = "chvatal-certificate/1"
              certificate = short name ("small_n", "large_n_left", ...)
              paper       = the statement of the paper it proves
              claim       = the inequality that the records certify
              record      = description of one record
  * then    : one record (dict) per line
  * last    : {"end": true, "records": <number of records>}

Rational numbers are written as strings "p/q" (or "p"), so that every
number is exact.  Each certificate has a generator (generate.py), which
searches for the records, and a checker (check.py), which re-verifies the
records in exact arithmetic and checks that they cover the whole domain,
without redoing the search.
"""
import gzip, json, hashlib
from fractions import Fraction

FORMAT = "chvatal-certificate/1"

def q2s(x):
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"

def s2q(s):
    return Fraction(s)

class Writer:
    def __init__(self, path, **header):
        self.f = gzip.open(path, "wt", encoding="ascii", compresslevel=9)
        header = {"format": FORMAT, **header}
        self.f.write(json.dumps(header) + "\n")
        self.n = 0
    def write(self, record):
        self.f.write(json.dumps(record, separators=(",", ":")) + "\n")
        self.n += 1
    def close(self):
        self.f.write(json.dumps({"end": True, "records": self.n}) + "\n")
        self.f.close()

def read(path):
    """Yield the header, then each record; check the end marker."""
    with gzip.open(path, "rt", encoding="ascii") as f:
        header = json.loads(f.readline())
        if header.get("format") != FORMAT:
            raise ValueError(f"{path}: unknown format")
        yield header
        n = 0
        for line in f:
            rec = json.loads(line)
            if rec.get("end"):
                if rec["records"] != n:
                    raise ValueError(f"{path}: truncated ({n} records, {rec['records']} announced)")
                return
            n += 1
            yield rec
    raise ValueError(f"{path}: missing end marker")

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def write_result(path, **result):
    with open(path, "w") as f:
        json.dump(result, f, indent=2, ensure_ascii=False)
        f.write("\n")
