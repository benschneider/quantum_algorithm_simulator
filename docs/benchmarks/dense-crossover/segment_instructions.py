"""Count static instructions in the two segment loops in an ARM macOS worker."""

from collections import Counter
import csv
import re
import subprocess
import sys


def instructions(binary, symbol, end):
    with subprocess.Popen(
        ["otool", "-tvV", "-p", symbol, binary], stdout=subprocess.PIPE, text=True
    ) as proc:
        for line in proc.stdout:
            if re.match(r"^[0-9a-f]{16}\s", line):
                if int(line[:16], 16) >= end:
                    proc.stdout.close()
                    break
                yield line.split()


def loops(binary):
    symbols = subprocess.check_output(["nm", "-n", binary], text=True).splitlines()
    functions = [s.split() for s in symbols if re.match(r"^[0-9a-f]{16} [tT] ", s)]
    found = set()
    for (_, _, name), (end, _, _) in zip(functions, functions[1:]):
        if "ordered_norm" not in name or "Tile7predict" not in name:
            continue
        complex_values = "num_complex" in name
        kind = "complex" if complex_values else "real"
        code = list(instructions(binary, name, int(end, 16)))
        positions = {int(r[0], 16): i for i, r in enumerate(code)}
        for i, r in enumerate(code):
            if r[1] != "b.ne" or not r[2].startswith("0x"):
                continue
            j = positions.get(int(r[2], 16), i)
            body = code[j:i + 1]
            loads = [x for x in body if x[1] == "ldr"]
            if len(loads) != 8:
                continue
            # The eight equally spaced loads span one input from each
            # segment. A different compiler may produce different loops.
            offsets = sorted(int(x[-1][1:-1], 16) if x[-1].startswith("#0x") else 0 for x in loads)
            if not offsets[1] or offsets != [k * offsets[1] for k in range(8)]:
                continue
            width = 16 if complex_values else 8
            n = 8 * offsets[1] // width
            key = (kind, n)
            if key in found:
                raise ValueError(f"ambiguous segment loop for {key}")
            found.add(key)
            counts = Counter(x[1] for x in body)
            sizes = Counter(x[2][0] for x in loads)
            yield (kind, n, sizes["d"], sizes["q"], counts["fmul"], counts["fadd"],
                   counts["fmul.2d"], counts["fadd.2d"], counts["faddp.2d"], len(body))
    if found != {(k, n) for k in ("complex", "real") for n in (512, 1024)}:
        raise ValueError(f"inspect the loop layout manually, recognized {found}")


if __name__ == "__main__":
    before, after = sys.argv[1:]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("build", "representation", "tile", "loads_8", "loads_16", "scalar_mul",
                     "scalar_add", "vector_mul", "vector_add", "vector_pairwise_add", "instructions"))
    for label, binary in (("before", before), ("after", after)):
        for row in loops(binary):
            writer.writerow((label, *row))
