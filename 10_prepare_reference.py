"""Prepare the HCC audit from privately aligned expression and clinical files."""
from argparse import ArgumentParser
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import shutil

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
engine = import_module("03_audit_engine")
ref = import_module("04_audit_reference")
CP, standard = engine.CP, engine.standard
FIELDS, STUDIES, need, validate = ref.FIELDS, ref.STUDIES, ref.need, ref.validate
TERMS = ["age10", "male", "stage_advanced", "absolute_purity", "methyl_leuk"]


def assemble(tpm, clinical, summaries, dest):
    """tpm contains one gene per row. Index clinical by ordered matched sample keys."""
    cfg = json.loads((ROOT / "frozen_panels.json").read_text(encoding="utf8"))
    targets = cfg["panels"]["Full27"]["genes"]
    background = cfg["background"]
    need(list(tpm.columns[:2]) == ["gene", "gene_type"], "Expected leading gene and gene_type")
    need(tpm.columns.is_unique and len(tpm.columns) == 351, "Expected 349 unique eligible columns")
    need(tpm.gene.is_unique and tpm.gene_type.notna().all(), "Check gene symbols and biotypes")
    symbols = pd.Index(tpm.gene)
    samples = pd.Index(tpm.columns[2:])
    need(samples.map(lambda s: isinstance(s, str) and bool(s.strip())).all(), "Invalid sample key")
    need(clinical.index.notna().all() and clinical.index.is_unique and len(clinical) == 310,
         "Expected 310 distinct matched keys")
    matched = samples.get_indexer(clinical.index)
    need((matched >= 0).all(), "Unmatched clinical rows")
    need(set(TERMS) <= set(clinical), "Missing clinical or proxy columns")
    need(set(background + targets + CP) <= set(symbols), "Missing frozen input symbols")
    need(cfg["endpoints"] == CP and len(background) == len(set(background)) == 512,
         "Invalid frozen roster")
    values = tpm.iloc[:, 2:].to_numpy(dtype=np.float64)
    need(np.isfinite(values).all() and (values >= 0).all(), "TPM must be complete and nonnegative")
    prof = np.log2(1 + values)
    codes = np.empty_like(values, dtype=np.uint16)
    bg = np.sort(values[symbols.get_indexer(background)], axis=0)
    for j, row in enumerate(values.T):
        codes[:, j] = (np.searchsorted(bg[:, j], row, side="left")
                       + np.searchsorted(bg[:, j], row, side="right"))
    y = prof[symbols.get_indexer(CP)][:, matched].T
    clinical = clinical[TERMS].to_numpy(dtype=np.float64)
    need(np.isfinite(clinical).all(), "Missing clinical or molecular measurement")
    need(((0 <= clinical[:, 3:]) & (clinical[:, 3:] <= 1)).all(), "Expected proxy fractions")
    arrays = dict(genes=symbols.to_numpy(dtype="U"), codes=codes, matched=matched,
                  clinical=clinical[:, :3], proxy=clinical[:, 3:], outcomes=standard(y))
    reg = tpm[["gene", "gene_type"]].copy().reset_index(drop=True)
    reg["median_log"] = np.median(prof, axis=1)
    reg["sd_log"] = prof.std(axis=1, ddof=1)
    reg["rank_sd"] = codes.std(axis=1, ddof=1) / 1024
    reg["is_bg"] = reg.gene.isin(background)
    reg["is_target"] = reg.gene.isin(targets)
    reg["is_endpoint"] = reg.gene.isin(CP)
    reg["pool123"] = (reg.gene_type.eq("protein_coding") & reg.sd_log.gt(0)
                      & reg.rank_sd.gt(0) & ~(reg.is_target | reg.is_bg | reg.is_endpoint))
    for dataset in STUDIES:
        frame = summaries[dataset]
        need(frame.gene.is_unique, f"Duplicate symbol in {dataset} summary")
        fields = [s[len(dataset)+1:] for s in FIELDS if s.startswith(dataset + "_")]
        need(set(fields) <= set(frame), f"Missing fields for {dataset}")
        aligned = frame.set_index("gene")[fields].reindex(symbols).reset_index(drop=True)
        reg = pd.concat([reg, aligned.add_prefix(dataset + "_")], axis=1)
    reg["pool4"] = reg.pool123 & reg.GSE149614_L.notna()
    reg = reg[FIELDS]
    validate(arrays, reg, targets)
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(dest / "tcga_local.npz", **arrays)
    reg.to_parquet(dest / "gene_registry.parquet", index=False, compression="zstd")
    (dest / "targets.json").write_text(json.dumps(targets) + "\n", encoding="utf8")


def prepare_reference(out, tables):
    """Build and verify four null banks using the study's deterministic seeds."""
    from threadpoolctl import threadpool_limits
    tables, out = Path(tables), Path(out).resolve()
    at = ref.read_json(tables / "targets.json")
    reg = pd.read_parquet(tables / "gene_registry.parquet", columns=FIELDS).reset_index(drop=True)
    tc = ref.load_tcga(tables / "tcga_local.npz")
    validate(tc, reg, at)
    ranks = tc["codes"].std(axis=1, ddof=1) / 1024
    need(np.allclose(ranks, reg.rank_sd, atol=1e-12, rtol=0), "Inconsistent rank scale")
    ind = engine.get_codes(tc, at)
    banks, matching = [], {}
    with threadpool_limits(limits=2):
        for j, kind in enumerate(ref.NULLS, 1):
            ids, info = engine.draw_sets(reg, ind, kind, ref.B, 111103+j)
            block = engine.calc_batch(tc, ids)
            block["null"] = kind
            block["run_id"] = [f"{kind}_{i:04d}" for i in range(1, len(block) + 1)]
            banks.append(block[ref.NULCOLS])
            matching[kind] = info
    need(not out.exists() and not out.is_relative_to(ROOT), "Use a new reference directory outside the source package")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="audit_reference_", dir=out.parent) as d:
        stage = Path(d) / "reference"
        stage.mkdir()
        shutil.copyfile(tables / "tcga_local.npz", stage / "tcga_local.npz")
        reg.to_parquet(stage / "features.parquet", index=False, compression="zstd")
        pd.concat(banks, ignore_index=True).to_parquet(stage / "null27.parquet", index=False, compression="zstd")
        ref.write_json(stage / "matching.json", matching)
        ref.write_json(stage / "reference.json", dict(schema="hcc-rank-1", origin="local-compatible",
                       endpoints=CP, studies=STUDIES, targets=at, calibration=349,
                       matched=310, background=512, n_genes=len(reg),
                       sha256={name: ref.sha(stage / name) for name in ref.REF_FILES}))
        ref.load_reference(stage)
        stage.rename(out)


def build(inputs, out):
    tpm = pd.read_parquet(inputs / "tpm.parquet")
    matched = pd.read_csv(inputs / "matched.csv", dtype={"sample_key":str},
                          float_precision="round_trip", keep_default_na=False).set_index("sample_key")
    atlas = pd.read_csv(ROOT / "hcc_lineage_aggregates.csv", float_precision="round_trip")
    need(list(tpm.columns[:2]) == ["gene", "gene_type"], "Expected leading gene and gene_type fields")
    need(tpm.gene.is_unique and set(atlas.gene) <= set(tpm.gene), "Incomplete or duplicated frozen gene registry")
    tpm = tpm.set_index("gene").loc[atlas.gene].reset_index()
    need(tpm.gene_type.tolist() == atlas.gene_type.tolist(), "Biotypes differ from the frozen annotation")
    summaries = {}
    for study in STUDIES:
        names = [x for x in atlas if x.startswith(study+"_")]
        summaries[study] = atlas[["gene", *names]].rename(
            columns={n:n.removeprefix(study+"_") for n in names})
    with TemporaryDirectory(prefix="audit_tables_") as temp:
        tables = Path(temp) / "tables"
        assemble(tpm, matched, summaries, tables)
        prepare_reference(out, tables)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, required=True)
    cli.add_argument("--outdir", type=Path, required=True)
    args = cli.parse_args()
    build(args.inputs.resolve(), args.outdir.resolve())
    print("Built a verified local HCC analysis reference")


if __name__=="__main__":
    main()
