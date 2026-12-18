"""Run an isolated end-to-end software test using generated numbers only.

Every numeric observation in this test is synthetic. Gene labels and dimensions
exercise the fixed input schema. The test deletes its temporary workspace on exit.
It neither estimates biological effects nor tests agreement with the study.
"""
from pathlib import Path
import json
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd

from importlib import import_module

builder = import_module("10_prepare_reference")
ref = import_module("04_audit_reference")
ROOT, TERMS, assemble = builder.ROOT, builder.TERMS, builder.assemble
prepare = builder.prepare_reference
LINES, STUDIES = ref.LINES, ref.STUDIES


def mock_summary(genes, n, rng):
    # Make paired contrasts before summarising over artificial donors.
    per = rng.uniform(.1, 8, (n, len(LINES), len(genes)))
    med = np.median(per, axis=0)
    delta = per - per[:, :1, :]
    bias = np.median(delta, axis=0)
    gap = np.diff(np.sort(med, axis=0)[-2:], axis=0)[0]
    labels = np.array(LINES)[np.argmax(med, axis=0)]
    data = dict(gene=genes, L=bias[1], positive=(delta[:, 1] > 0).sum(axis=0),
                n_donors=n, dominant=np.where(gap >= 1, labels, "Multi"),
                top_gap=gap, n_counts=rng.integers(1, 3000, len(genes)))
    for i, key in enumerate(LINES):
        data[key] = med[i]
        data[key + "_bias"] = bias[i]
        data[key + "_n"] = n
    return pd.DataFrame(data)


def simulate(base):
    features = pd.read_csv(ROOT / "gene_registry.csv", encoding="utf-8-sig")
    symbols = features.gene_name.tolist() + [f"MOCKG{i:04d}" for i in range(600)]
    samples = [f"SIM{i:04d}" for i in range(349)]
    rng = np.random.default_rng(314159)
    x = np.round(rng.gamma(1.6, 2, (len(symbols), len(samples))), 2)
    x[rng.random(x.shape) < .13] = 0
    panel = pd.DataFrame(x, columns=samples)
    panel.insert(0, "gene_type", "protein_coding")
    panel.insert(0, "gene", symbols)
    chosen = rng.choice(len(samples), 310, replace=False)
    covariates = np.column_stack([rng.uniform(2, 8, 310), rng.integers(0, 2, (310, 2)),
                                  rng.uniform(.01, .98, (310, 2))])
    clinical = pd.DataFrame(covariates, index=np.array(samples)[chosen], columns=TERMS)
    summaries = {study: mock_summary(symbols, n, rng) for study, n in STUDIES.items()}
    tables = base / "synthetic_tables"
    assemble(panel, clinical, summaries, tables)
    prepare(base / "synthetic_reference", tables)


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    env = dict(os.environ, PYTHONUTF8="1")
    env.pop("SIG_AUDIT_REFERENCE", None)
    print("SYNTHETIC SMOKE TEST. No patient records. No biological estimates.", flush=True)
    with TemporaryDirectory(prefix="signature_demo_") as name:
        base = Path(name)
        simulate(base)
        for panel, count in [("Full27", 27), ("PANoptosis_B", 2)]:
            inp = base / ("SIMULATED_" + panel + ".txt")
            inp.write_bytes((ROOT / (panel + ".txt")).read_bytes())
            out = base / ("test_" + panel)
            job = subprocess.run(
                [sys.executable, "-B", str(ROOT / "01_audit_signature.py"), "--genes", str(inp), "--reference",
                 str(base / "synthetic_reference"), "--outdir", str(out)],
                check=False, cwd=base, capture_output=True, env=env, encoding="utf8")
            if job.returncode:
                raise RuntimeError(job.stderr)
            run = json.loads((out / "run.json").read_text(encoding="utf8"))
            assert run["status"] == "PASS" and run["n_genes"] == count
            assert run["reference_origin"] == "local-compatible"
            sums = pd.read_csv(out / "fwl_additivity.csv")
            assert len(sums) == 18 and sums.passed.all() and sums.abs_error.max() < 1e-10
            draws = pd.read_csv(out / "null_draws.csv")
            assert len(draws) == 4000 and draws.groupby("null").size().eq(1000).all()
            assert (out / "diagnostic.pdf").read_bytes().startswith(b"%PDF-")
            print(f"PASS  simulated {count}-gene input, 18 FWL checks and 4,000 null summaries", flush=True)
    print("PASS  both CLI paths verified. Temporary test data and reports removed.")


if __name__ == "__main__":
    main()
