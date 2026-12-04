import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

HEADERS = ("latt_size", "x0", "theta", "m_c", "z_f", "d_s", "k_dir")
FIELDS = ("tree", "gluon", "m0", "zf", "ds")
DEFAULTS = (-0.2025565 * 4 / 3, 0.16759 * 4 / 3, -0.0008)
PAIRS = (
    "S_P", "P_S", "V0_A0", "V1_A1", "V2_A2", "V3_A3",
    "A0_V0", "A1_V1", "A2_V2", "A3_V3", "T01_Tt01", "T02_Tt02",
    "T03_Tt03", "T12_Tt12", "T13_Tt13", "T23_Tt23",
)
BILINEAR = re.compile(r"(g1|l1|gVt|lVt|gA_0|gV_0|gS|gP)_([ud]{2})")
FOUR = re.compile(r"(Gk?)([AB])_(.+)_([ud]{4})")
MIXING = {
    "plus": ((4, 0, 0, 0, 0), (0, 2, 12, 0, 0), (0, 0, -16, 0, 0),
             (0, 0, 0, -10, 1/6), (0, 0, 0, -40, 34/3)),
    "minus": ((-8, 0, 0, 0, 0), (0, 2, -12, 0, 0), (0, 0, -16, 0, 0),
              (0, 0, 0, -22, -5/6), (0, 0, 0, 8, -2/3)),
}


def finite(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError(f"non-finite number: {value}")
    return x


def total(values):
    values = list(values)
    return complex(math.fsum(x.real for x in values), math.fsum(x.imag for x in values))


def diagram_names(name):
    four = FOUR.fullmatch(name)
    if four and four[3] in PAIRS:
        terms = "1abcd 2ab 3abcd 4abcd 5abcd 6abcd 7ab"
        if four[2] == "B":
            terms += " 8ab 9ab 10abcd 11abcd 12ab 13ab"
        return terms.split()
    if not BILINEAR.fullmatch(name):
        raise ValueError(f"unknown correlator {name}")
    terms = "1ab 2 3ab 4ab 5ab 6ab 7"
    if name.startswith(("g1_", "l1_")):
        terms += " 8ab 9 10ab 11ab 12ab 13ab"
    elif name.startswith(("gVt_", "lVt_")):
        terms += " 8 9ab 10ab" if name.startswith("lVt_") else " 8ab 9ab 10ab"
    return terms.split()


def decode(block):
    header = tuple((int if key in ("latt_size", "x0", "k_dir") else finite)(block.pop(key))
                   for key in HEADERS)
    if header[0] < 4 or header[-1] not in (1, 2, 3):
        raise ValueError("invalid lattice size or direction")
    name, = {key.rsplit("_", 1)[0] for key in block}
    terms = diagram_names(name)
    expected = {"tree", "m0", "zf", "ds", "1loop", *terms}
    values = {}
    for key, value in block.items():
        re_part, im_part = value.split()
        values[key.rsplit("_", 1)[1]] = complex(finite(re_part), finite(im_part))
    if values.keys() != expected:
        raise ValueError(f"{name}: missing or unexpected fields {sorted(expected ^ values.keys())}")
    gluon = total(values[key] for key in terms)
    if abs(gluon - values["1loop"]) > 5e-12 * max(1, abs(gluon)):
        raise ValueError(f"{name}: diagram sum disagrees with _1loop")
    values["gluon"] = gluon
    return header, name, values


def read(path):
    block = {}
    start = 1
    try:
        for line_no, line in enumerate(path.read_text().splitlines(), 1):
            if not line.strip():
                continue
            key, value = map(str.strip, line.split("=", 1))
            if key == "latt_size" and block:
                yield decode(block)
                block = {}
                start = line_no
            if key in block:
                raise ValueError(f"duplicate {key}")
            block[key] = value
        if not block:
            raise ValueError("empty file")
        yield decode(block)
    except (KeyError, ValueError) as error:
        raise ValueError(f"{path}, block starting at line {start}: {error}") from error


def project(v):
    va = total(v[2:6])
    av = total(v[6:10])
    return va + av, va - av, v[1] - v[0], v[0] + v[1], 4 * total(v[10:])


def operators(key, blocks, single_k):
    header, family, flavour = key
    directions = sorted({k for k, _, _ in blocks})
    spatial = family == "L"
    valid = len(directions) == 1 if single_k else directions == [1, 2, 3]
    if spatial and not valid:
        expected = "one common direction" if single_k else "directions 1, 2 and 3"
        raise ValueError(f"{key}: expected {expected}, found {directions}")
    for k in directions:
        for side in "AB":
            for pair in PAIRS:
                if (k, side, pair) not in blocks:
                    raise ValueError(f"{key}: missing k={k}, {side}, {pair}")
    factor = 3 if spatial and single_k else 1
    mode = ""
    if spatial:
        mode = f"3x{directions[0]}" if single_k else "1+2+3"
    for sign, label in ((1, "plus"), (-1, "minus")):
        projected = {}
        for field in FIELDS:
            by_direction = []
            for k in directions:
                pairs = [(blocks[k, "A", p][field] + sign * blocks[k, "B", p][field]) / 2
                         for p in PAIRS]
                by_direction.append(project(pairs))
            projected[field] = [factor * total(parts) for parts in zip(*by_direction)]
        tree = projected["tree"]
        for i, row in enumerate(MIXING[label]):
            name = f"{family}{i+1}_{label}_{flavour}"
            values = {field: projected[field][i] for field in FIELDS}
            log_weight = 16 * tree[i] + total(a*b for a, b in zip(row, tree))
            yield (*header, mode), name, values, log_weight


def bilinear_weight(name, tree):
    stem, flavour = BILINEAR.fullmatch(name).groups()
    same = flavour[0] == flavour[1]
    if stem in ("g1", "l1"):
        return 16 * tree
    if stem in (("gA_0", "lVt") if same else ("gV_0", "gVt")):
        return 8 * tree
    if stem == ("gS" if same else "gP"):
        return 0j
    return None


def collect(paths, assemble, single_k):
    groups = defaultdict(dict)
    for path in paths:
        for header, name, values in read(path):
            four = FOUR.fullmatch(name)
            if not four:
                yield header, name, values, bilinear_weight(name, values["tree"])
            elif not assemble:
                yield header, name, values, None
            else:
                source, side, pair, flavour = four.groups()
                if side == "B":
                    a, d, c, b = flavour
                    flavour = a + b + c + d
                family = "L" if source == "Gk" else "G"
                key = header[:-1], family, flavour
                part = (header[-1] if family == "L" else 0, side, pair)
                if part in groups[key]:
                    raise ValueError(f"{path}: duplicate {key}, {part}")
                groups[key][part] = values
    if assemble and not groups:
        raise ValueError("--operators requires four-fermion blocks")
    for key, blocks in sorted(groups.items()):
        yield from operators(key, blocks, single_k)


def result(header, name, values, weight, coefficients, subtract, diagrams):
    row = dict(zip(HEADERS, header))
    row["observable"] = name
    row.update(zip(("mc1", "zf1", "ds1"), coefficients))
    loop = total([values["gluon"]] + [a * values[f] for a, f in zip(coefficients, FIELDS[2:])])
    numbers = {f: values[f] for f in FIELDS}
    numbers["loop"] = loop
    if subtract and weight is not None:
        numbers["log_subtracted"] = loop + weight * math.log(header[0]) / (4 * math.pi)**2
    if diagrams:
        numbers.update((term, values[term]) for term in diagram_names(name))
    for field, z in numbers.items():
        row[field + "_re"] = finite(z.real)
        row[field + "_im"] = finite(z.imag)
    return row


def main():
    parser = argparse.ArgumentParser(description="Read Wilson correlators and write complex CSV data.")
    parser.add_argument("inputs", nargs="+", type=Path, help="files or directories of *.out files")
    parser.add_argument("-o", "--output", type=Path, help="new CSV file (default: stdout)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--operators", action="store_true", help="assemble the five operators in both sectors")
    mode.add_argument("--diagrams", action="store_true", help="also export each individual diagram group")
    parser.add_argument("--single-k", action="store_true", help="use cyclic symmetry after projection")
    parser.add_argument("--subtract-log", action="store_true", help="add log-subtracted physical coefficients")
    for flag, default in zip(("mc1", "zf1", "ds1"), DEFAULTS):
        parser.add_argument("--" + flag, type=finite, default=default,
                            help=f"one-loop coefficient including colour (default: {default:.12g})")
    args = parser.parse_args()
    if args.single_k and not args.operators:
        parser.error("--single-k requires --operators")
    try:
        paths = []
        for path in args.inputs:
            files = sorted(path.glob("*.out")) if path.is_dir() else [path]
            if not files:
                raise ValueError(f"no *.out files in {path}")
            paths.extend(files)
        coefficients = args.mc1, args.zf1, args.ds1
        rows = [result(*block, coefficients, args.subtract_log, args.diagrams)
                for block in collect(paths, args.operators, args.single_k)]
        columns = list(dict.fromkeys(k for row in rows for k in row))
        if args.subtract_log and "log_subtracted_re" not in columns:
            raise ValueError("no physical channels for log subtraction (use --operators for four fermions)")
        stream = args.output.open("x", newline="") if args.output else sys.stdout
        try:
            writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        finally:
            if args.output:
                stream.close()
    except (OSError, ValueError, OverflowError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
