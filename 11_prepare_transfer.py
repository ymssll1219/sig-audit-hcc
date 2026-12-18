"""Align locally obtained expression and clinical inputs for the six-cohort audit."""
from argparse import ArgumentParser
from importlib import import_module
from pathlib import Path
import json
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
CONFIG = json.loads((ROOT / "frozen_panels.json").read_text(encoding="utf-8"))
GENE_ORDER = pd.read_csv(ROOT / "gene_registry.csv", encoding="utf-8-sig").gene_name.tolist()
CLINICAL = ["age10", "male", "stage_advanced"]
PROXIES = ["absolute_purity", "methyl_leuk"]
EXPECTED = {"LIHC": 310, "LUAD": 444, "LUSC": 432, "BRCA": 966, "COAD": 364, "KIRC": 322}


def ordered_keys(frame, label):
    if "sample_key" not in frame or not frame.columns.is_unique:
        raise ValueError(f"{label} requires unique columns and a sample_key column")
    keys = frame["sample_key"]
    if keys.isna().any() or keys.duplicated().any() or not keys.str.strip().ne("").all():
        raise ValueError(f"{label} requires distinct non-empty local sample keys")
    return pd.Index(keys)


def align(tpm, log, matched, cancer):
    samples = ordered_keys(tpm, "TPM")
    if list(tpm.columns) != ["sample_key", *GENE_ORDER]:
        raise ValueError("TPM columns must follow the frozen 564-gene registry")
    match_keys = ordered_keys(matched, "Matched diagnosis and proxy table")
    if len(matched) != EXPECTED[cancer]:
        raise ValueError(f"{cancer} requires {EXPECTED[cancer]} matched rows")
    indices = samples.get_indexer(match_keys)
    if (indices < 0).any():
        raise ValueError(f"{cancer} has a matched row missing from the expression matrices")
    x = tpm[GENE_ORDER].to_numpy(dtype=np.float64)
    if log is None:
        logged = np.log2(1 + x)
    else:
        log_keys = ordered_keys(log, "Log TPM")
        if list(log.columns) != ["sample_key", *GENE_ORDER] or set(log_keys) != set(samples):
            raise ValueError("Log TPM must have the same identifiers and frozen gene columns as TPM")
        logged = log.set_index("sample_key").loc[samples, GENE_ORDER].to_numpy(dtype=np.float64)
    clinical = matched[CLINICAL].to_numpy(dtype=np.float64)
    proxies = matched[PROXIES].to_numpy(dtype=np.float64)
    if not all(np.isfinite(a).all() for a in (x, logged, clinical, proxies)):
        raise ValueError("Expected complete finite expression and covariates")
    if np.any(x < 0) or not np.allclose(np.log2(1+x), logged, atol=2e-6, rtol=0):
        raise ValueError("Inconsistent expression scales")
    if not np.isin(clinical[:,1:], [0,1]).all() or (clinical[:,0] < 1.8).any():
        raise ValueError("Invalid clinical encoding")
    if np.any((proxies < 0)|(proxies > 1)):
        raise ValueError("Composition proxies must lie between zero and one")
    return dict(tpm=x, log=logged, matched=indices, clinical=clinical, proxy=proxies,
                sex_in_model=np.asarray(cancer!="BRCA"), gene_order=np.asarray(GENE_ORDER,dtype="U"))


def read_table(path):
    return pd.read_parquet(path).astype({"sample_key":"string"})


def build(source, out):
    if out.exists():
        raise FileExistsError("Use a new directory for the local cohort arrays")
    if out.is_relative_to(ROOT):
        raise ValueError("Put local input arrays outside the public source directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="transfer_inputs_",dir=out.parent) as d:
        stage=Path(d)/"cohorts"
        stage.mkdir()
        for cancer in CONFIG["cohorts"]:
            folder=source/cancer
            tpm=read_table(folder/"tpm.parquet")
            logs=read_table(folder/"log_tpm.parquet") if (folder/"log_tpm.parquet").is_file() else None
            matched=pd.read_csv(folder/"matched.csv",dtype={"sample_key":"string"},float_precision="round_trip")
            np.savez_compressed(stage/(cancer+".npz"), **align(tpm,logs,matched,cancer))
        stage.rename(out)
    print("Verified six local cohort inputs")


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("--inputs",required=True,type=Path)
    cli.add_argument("--outdir",required=True,type=Path)
    args=cli.parse_args()
    build(args.inputs.resolve(),args.outdir.resolve())


if __name__ == "__main__":
    main()
