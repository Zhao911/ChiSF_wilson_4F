import csv
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import read_correlators as reader


REFERENCE = Path(__file__).with_name("all.reference")
HEADER = (4, 2, 0.5, 0, 1, 0.5)


def spatial(directions):
    blocks = {}
    for k in directions:
        for side in "AB":
            for i, pair in enumerate(reader.PAIRS, 1):
                value = 1j * i * (2 if side == "A" else 1) / 3
                blocks[k, side, pair] = dict.fromkeys(reader.FIELDS, value)
    return blocks


class ReaderTests(unittest.TestCase):
    def test_crossed_flavours_and_csv(self):
        lines = []
        for side, flavour, value in (("A", "uuud", 2), ("B", "uduu", 1)):
            for pair in reader.PAIRS:
                name = f"G{side}_{pair}_{flavour}"
                lines.extend(f"{k}={v}" for k, v in zip(reader.HEADERS, (*HEADER, 1)))
                lines.append(f"{name}_tree=0 {value}")
                for field in reader.diagram_names(name) + ["m0", "zf", "ds", "1loop"]:
                    lines.append(f"{name}_{field}=0 0")
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sample.out"
            path.write_text("\n".join(lines))
            command = [sys.executable, reader.__file__, "--operators", "--subtract-log", folder]
            output = subprocess.check_output(command, text=True)
        rows = {row["observable"]: row for row in csv.DictReader(output.splitlines())}
        self.assertEqual(len(rows), 10)
        self.assertEqual(float(rows["G1_plus_uuud"]["tree_im"]), 12)
        self.assertEqual(float(rows["G1_minus_uuud"]["tree_im"]), 4)
        self.assertAlmostEqual(float(rows["G1_plus_uuud"]["log_subtracted_im"]),
                               20 * 12 * math.log(4) / (4 * math.pi)**2)

    def test_example(self):
        blocks = list(reader.read(REFERENCE))
        self.assertEqual(len(blocks), 9)
        header, name, values = blocks[0]
        row = reader.result(header, name, values, 16 * values["tree"], (2, 3, 4), True, True)
        expected = values["1loop"] + 2*values["m0"] + 3*values["zf"] + 4*values["ds"]
        self.assertAlmostEqual(row["loop_re"], expected.real)
        self.assertAlmostEqual(row["1ab_re"], -0.389204627803691)
        self.assertAlmostEqual(row["log_subtracted_re"],
                               expected.real + row["tree_re"] * math.log(4) / math.pi**2)

    def test_operators(self):
        key = HEADER, "L", "uuud"
        full = list(reader.operators(key, spatial([1, 2, 3]), False))
        short = list(reader.operators(key, spatial([1]), True))
        self.assertEqual(len(full), 10)
        for a, b in zip(full, short):
            self.assertAlmostEqual(a[2]["tree"], b[2]["tree"])
        tree = {name: v["tree"] for _, name, v, _ in full}
        for sector, factor in (("plus", 1.5), ("minus", 0.5)):
            for i, value in enumerate((52, -16, 1, 3, 324), 1):
                self.assertAlmostEqual(tree[f"L{i}_{sector}_uuud"], 1j * factor * value)
        self.assertAlmostEqual(full[3][3], 1.5j * (6 * 3 + 324 / 6))
        self.assertAlmostEqual(full[9][3], 0.5j * (8 * 3 + (16 - 2/3) * 324))

    def test_incomplete(self):
        key = HEADER, "L", "uuud"
        blocks = spatial([1])
        with self.assertRaisesRegex(ValueError, "directions"):
            list(reader.operators(key, blocks, False))
        del blocks[1, "B", "S_P"]
        with self.assertRaisesRegex(ValueError, "missing"):
            list(reader.operators(key, blocks, True))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            list(reader.collect([REFERENCE, REFERENCE], True, False))

    def test_corrupt(self):
        text = REFERENCE.read_text()
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "bad.out"
            for bad in ("", text.rsplit("_1loop=", 1)[0],
                        text.replace("-1.448128106245641", "nan"),
                        text.replace("-1.448128106245641", "99")):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    list(reader.read(path))


if __name__ == "__main__":
    unittest.main()
