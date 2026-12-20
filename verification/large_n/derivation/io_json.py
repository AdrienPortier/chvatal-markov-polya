"""Plain-text JSON serialization for exact rational polynomials and constants.

Replaces binary pickle files so every intermediate artifact in the n >= 201
derivation is human-readable and auditable text.
"""
import json
from fractions import Fraction
from flint import fmpq


def q_to_str(val):
    if isinstance(val, fmpq):
        return f"{int(val.p)}/{int(val.q)}" if int(val.q) != 1 else str(int(val.p))
    if isinstance(val, Fraction):
        return f"{val.numerator}/{val.denominator}" if val.denominator != 1 else str(val.numerator)
    return str(val)


def str_to_fmpq(s):
    return fmpq(s)


def str_to_fraction(s):
    return Fraction(s)


def save_json(path, obj):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"))


def load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def dump_mpoly_dict(d):
    return [[int(k[0]), int(k[1]), int(k[2]), q_to_str(v)] for k, v in d.items()]


def load_mpoly_dict(rows):
    return {(r[0], r[1], r[2]): str_to_fmpq(r[3]) for r in rows}


def dump_byj(byj):
    return {
        str(int(i)): [[int(k), int(l), q_to_str(v)] for (k, l), v in inner.items()]
        for i, inner in byj.items()
    }


def load_byj(data):
    return {
        int(i): {(r[0], r[1]): str_to_fmpq(r[2]) for r in rows}
        for i, rows in data.items()
    }


def dump_C(C):
    return {
        str(int(j)): [[int(k[0]), int(k[1]), int(k[2]), int(k[3]), str(v)] for k, v in dd.items()]
        for j, dd in C.items()
    }


def load_C(data):
    return {
        int(j): {(r[0], r[1], r[2], r[3]): r[4] for r in rows}
        for j, rows in data.items()
    }
