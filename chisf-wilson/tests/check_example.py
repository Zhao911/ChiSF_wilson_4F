import argparse
import math
from pathlib import Path


def coefficients(path):
    rows = {}
    for line in path.read_text().splitlines():
        name, sep, values = line.partition("=")
        if not sep or name in {"latt_size", "x0", "m_c", "z_f", "d_s", "theta", "k_dir"}:
            continue
        parts = values.split()
        if name in rows or len(parts) != 2:
            raise ValueError(f"{path}: malformed or duplicate coefficient {name}")
        rows[name] = tuple(map(float, parts))
    return rows


def main():
    parser = argparse.ArgumentParser(description="Compare complex Wilson coefficients by label.")
    parser.add_argument("reference", type=Path)
    parser.add_argument("actual", type=Path)
    args = parser.parse_args()
    expected, actual = coefficients(args.reference), coefficients(args.actual)
    if not expected or expected.keys() != actual.keys():
        raise SystemExit(f"Different coefficient sets: {sorted(expected.keys() ^ actual.keys())}")
    for key in expected:
        for ref, got in zip(expected[key], actual[key]):
            if not math.isfinite(got) or not math.isclose(ref, got, rel_tol=5e-11, abs_tol=5e-11):
                raise SystemExit(f"{key}: expected {expected[key]}, found {actual[key]}")
    print(f"Matched {len(expected)} complex coefficients.")


if __name__ == "__main__":
    main()
