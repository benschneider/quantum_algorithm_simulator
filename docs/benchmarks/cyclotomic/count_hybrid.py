"""Measure Python symmetry certification followed by the public Rust amplitude query."""
import argparse
import json
from pathlib import Path
import random
import statistics
import sys
import tempfile
import time

from count_sweep import HERE, ROOT, fixture, timed_worker


def inputs(n, layout, batch):
    if n == 20:
        file = "count-sweep.json" if batch == "mixed" else "count-sweep-supported.json"
        row = next(c for c in json.loads((HERE / file).read_text())["cases"]
                   if c["wires"] == n and c["layout"] == layout)
        return row["addresses"], row["reference"], "stored dense complex128"
    if batch == "mixed":
        file = "count-wide.json" if layout == "ladder" else "count-wide-shuffled.json"
        record = json.loads((HERE / file).read_text())
        row = next(c for c in record["cases"] if c["width"] == n)
        return row["words"], row["reference"], record["reference"]
    # Sample uniformly from the even-parity subspace. The high wire is fixed by
    # the parity of the other 127. Enforce the distinct queries used in all runs.
    rng = random.Random(311 + n)
    words = []
    while len(words) < 16:
        lo = rng.getrandbits(n-1)
        word = lo | ((lo.bit_count() % 2) << (n-1))
        if word not in words:
            words.append(word)
    return words, None, None


def checked(values, reference, words):
    if len(values) != len(reference) or len(values) != len(words):
        raise ValueError("missing amplitude")
    abs_errors = [abs(complex(*v)-complex(*r)) for v,r in zip(values, reference)]
    rel_errors = [e / abs(complex(*r)) for e,r,y in zip(abs_errors, reference, words)
                  if y.bit_count() % 2 == 0 and abs(complex(*r)) > 1e-56]
    zero_errors = [abs(complex(*v)) for v,y in zip(values, words) if y.bit_count() % 2]
    if not all(e < 2e-12 for e in abs_errors) or not all(e < 2e-6 for e in rel_errors):
        raise ValueError((abs_errors, rel_errors))
    return {"max_abs_error": max(abs_errors), "max_relative_nonzero": max(rel_errors, default=0),
            "max_odd_residual": max(zero_errors, default=0)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--public", type=Path, default=ROOT / "target/release/examples/phase_count_lookup")
    cli.add_argument("--trials", type=int, default=5)
    cli.add_argument("--output", required=True, type=Path)
    args = cli.parse_args()
    report = {"trials": args.trials,
              "time": "modeled compute = certificate + subset extraction/reconstruction + Rust lookup; wall = actual serial processes including interpreter start, imports, JSON and launch",
              "rss": "separate fresh processes for certificate and public lookup; no combined process RSS estimate",
              "limits": {"seconds_per_worker": 15, "rss_mib_per_worker": 1024},
              "cases": []}
    with tempfile.TemporaryDirectory() as tmp:
        cp, wp, fp = [Path(tmp) / name for name in ("circuit.json", "words.json", "filtered.json")]
        for n in (20, 128):
            for layout in ("ladder", "shuffled"):
                circ = fixture(n, layout, 311)
                cp.write_text(json.dumps(circ))
                for batch in ("mixed", "allowed"):
                    words, ref, source = inputs(n, layout, batch)
                    wp.write_text(json.dumps(words))
                    if ref is None and layout == "ladder":
                        from count_wide import reference
                        ref = [[z.real, z.imag] for z in reference(n, words)]
                        source = "70-decimal rung transfer"
                    elif ref is None:
                        oracle = timed_worker([sys.executable, HERE / "count_wide.py", "reference", cp, wp],
                                              limit_mib=1024, timeout=15)
                        ref = oracle["amplitudes"]
                        source = "opt_einsum spin contraction"
                    case = {"width": n, "layout": layout, "batch": batch, "words": words,
                            "reference": ref, "source": source, "runs": []}
                    report["cases"].append(case)
                    for trial in range(args.trials):
                        routes = ["public", "filtered"] if trial % 2 == 0 else ["filtered", "public"]
                        for route in routes:
                            start = time.perf_counter()
                            cert_seconds = cert_rss = mapping = 0
                            keep = list(range(len(words)))
                            if route == "filtered":
                                cert = timed_worker([sys.executable, __file__, "certify", cp, wp],
                                                    limit_mib=1024, timeout=15)
                                cert_seconds, cert_rss = cert["seconds"], cert["peak_mib"]
                                t = time.perf_counter()
                                keep = [i for i, permitted in enumerate(cert["keep"]) if permitted]
                                survivors = [words[i] for i in keep]
                                mapping = time.perf_counter() - t
                                # Both connected even-parity models have this symmetry.
                                assert cert["keep"] == [y.bit_count() % 2 == 0 for y in words]
                                fp.write_text(json.dumps(survivors))
                            native = timed_worker([args.public, cp, wp if route=="public" else fp],
                                                  limit_mib=1024, timeout=15)
                            t = time.perf_counter()
                            values = native["amplitudes"]
                            if route == "filtered":
                                assert len(keep) == len(values)
                                rebuilt = [[0.0, 0.0]] * len(words)
                                for i, v in zip(keep, values):
                                    rebuilt[i] = v
                                values = rebuilt
                                mapping += time.perf_counter() - t
                            wall = time.perf_counter() - start
                            case["runs"].append({"route": route, "trial": trial, "kept": len(keep),
                                "method": native["method"], "native_seconds": native["seconds"],
                                "native_peak_mib": native["peak_mib"], "certificate_seconds": cert_seconds,
                                "certificate_peak_mib": cert_rss, "mapping_seconds": mapping,
                                "compute_seconds": native["seconds"] + cert_seconds + mapping,
                                "wall_seconds": wall, **checked(values, ref, words)})
                    args.output.write_text(json.dumps(report, indent=2) + "\n")
                    pub, hybrid = [[r for r in case["runs"] if r["route"] == route] for route in ["public","filtered"]]
                    ms = lambda runs,key: round(statistics.median(r[key] for r in runs)*1000, 3)
                    print(n, layout, batch, hybrid[0]["kept"], ms(pub,"compute_seconds"),
                          ms(hybrid,"compute_seconds"), ms(hybrid,"certificate_seconds"),
                          ms(pub,"wall_seconds"),ms(hybrid,"wall_seconds"), flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["certify"]:
        from phase_count import certify
        circuit, words = [json.loads(Path(p).read_text()) for p in sys.argv[2:]]
        start = time.perf_counter()
        keep = certify(circuit, words)
        print(json.dumps({"keep": keep, "seconds": time.perf_counter()-start}))
    else:
        main()
