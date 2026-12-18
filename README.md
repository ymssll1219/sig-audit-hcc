# audit-signature 1.0.0

Source code and aggregate numerical results for the HCC signature audit and six-cohort Rank analysis accompanying *Tissue composition and opposing cellular-lineage contributions shape immune checkpoint associations of cell-death expression scores across hepatocellular carcinoma and solid tumours*.

This release contains analysis scripts, frozen gene definitions, gene-level lineage summaries, derived statistical tables and a synthetic smoke test. The release files contain no case-level or cell-level matrices, specimen or donor identifiers, or patient crosswalks. The software creates runtime arrays locally from the user's prepared inputs.

## Run the software test

Extract the archive and use a terminal in the extracted directory. The tested environment is CPython 3.13.9.

```sh
python -m pip install numpy==2.3.5 pandas==2.3.3 pyarrow==21.0.0 scipy==1.16.3 matplotlib==3.10.6 threadpoolctl==3.5.0 Pillow==12.0.0 statsmodels==0.14.5
python -B 12_smoke_test.py
```

The smoke test generates labeled synthetic observations in a temporary directory, exercises the 27-gene and 2-gene HCC paths, and checks the calculation outputs. Those synthetic records are only for testing software and do not contribute to any study result. The CSV tables in the release are the frozen aggregate study results.

## Run with locally prepared research inputs

Use new output directories outside the source tree. The scripts process local inputs after dependencies are installed.

| Script | Role |
| --- | --- |
| `01_audit_signature.py` | Calculate the prespecified HCC composition audit for a gene list. |
| `02_run_transfer.py` | Calculate the six-cohort Rank transfer. |
| `03_audit_engine.py` to `09_audit_plot.py` | Calculation and presentation modules loaded by the two entry points. |
| `10_prepare_reference.py` | Build the local HCC reference from ordered bulk expression and verified clinical/proxy matches, using the released aggregate donor-lineage features. |
| `11_prepare_transfer.py` | Align the ordered expression and verified matched records of the six cohorts and write local inputs for the Rank transfer. |
| `12_smoke_test.py` | Run the generated-input test described above. |

### Acquire and align the upstream inputs

The human source data are accessed from the original providers under their respective terms. Before running the adapters, select primary tumour samples (TCGA type 01), retain one eligible aliquot per patient, and link clinical and composition data to the same tumour at the 16-character sample barcode. Apply the inclusion and exclusion rules in the study. For LIHC, retain conventional HCC, exclude flagged samples and known patients under 18, and preserve the frozen 349-case eligible and 310-case matched designs. Match the four published panels and 512 background genes by unambiguous stable identifiers and canonical symbols. Preserve measured zeros and maintain the recorded cohort order and value precision. These adapters check and align the local tables. Cohort eligibility and the original crosswalk must be established before preparation.

- Use the [GDC portal](https://portal.gdc.cancer.gov/) for STAR unstranded TPM and clinical records, and the [UCSC Xena GDC hub](https://xenabrowser.net/datapages/?hub=https%3A%2F%2Fgdc.xenahubs.net) for the expression snapshots used in cross-cohort transfer. The study used Xena log₂(1 + TPM) and resolved multi-aliquot or missing records using GDC STAR files.
- Link [ABSOLUTE DNA tumour purity](https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5), [methylation-derived leukocyte fraction](https://api.gdc.cancer.gov/data/6f75c9d7-5134-4ed1-b8f3-72856c98a4e8) and [quality annotations](https://api.gdc.cancer.gov/data/1a7d7be8-675d-4e60-a105-19d4121bdebf). Use samples with valid, uniquely matched proxy values. Follow the [GDC data-use policy](https://gdc.cancer.gov/analyze-data/data-analysis-policies).
- The shipped HCC lineage summary has one row per gene, with pooled CPM medians, donor counts and within-donor contrast summaries from [GSE149614](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149614) and [GSE189903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189903). The study retained cells with at least 500 counts and 200 genes, at most 20% mitochondrial counts, and at least 10 cells per donor–lineage stratum. The summaries use donor strata in the six prespecified lineages and retain missing measurements as missing.
- The manuscript identifies the original data providers for other study analyses, including GEO spatial data and the Zenodo same-mask RNA–protein resource. This toolkit targets the HCC Rank audit and six-cohort Rank transfer.

### HCC local reference

Prepare `../hcc_input/tpm.parquet`, with `gene`, `gene_type` and 349 distinct sample columns in eligible-case order. Store nonnegative linear TPM values. Include the 19,908 genes in `hcc_lineage_aggregates.csv`, which also defines the ordered gene registry. Prepare `../hcc_input/matched.csv` with 310 rows in the intended regression order and columns `sample_key,age10,male,stage_advanced,absolute_purity,methyl_leuk`. Use temporary sample keys that match the TPM columns and store any identity crosswalk separately. Age is expressed in decades. Male sex and stage III/IV are binary indicators. Each proxy is a fraction between zero and one.

```sh
python -B 10_prepare_reference.py --inputs ../hcc_input --outdir ../local_reference
python -B 01_audit_signature.py --reference ../local_reference --genes Full27.txt --outdir ../audit_Full27
```

Use the other four provided gene-list files for the other equal-weight audits. Model 2 fits clinical covariates. Model 3 adds both composition proxies. The HCC reports preserve endpoint-specific paired resampling and a shared-draw variant. The signed change β₃ − β₂ and the change in absolute strength |β₃| − |β₂| answer different questions.

### Six-cohort transfer

Create an input folder for each of LIHC, LUAD, LUSC, BRCA, COAD and KIRC. Within each folder supply `tpm.parquet` with one row per eligible sample, a `sample_key` column first and the 564 gene columns ordered by `gene_registry.csv`. Supply `matched.csv` with the same covariate schema as above and the matched cases in the intended regression order. The expected complete-case counts are 310, 444, 432, 966, 364 and 322 in that order. When using archived Xena precision, supply `log_tpm.parquet` with the same key and gene columns. The tool aligns its keys to the TPM order. Without this file it derives log₂(1 + TPM). The BRCA primary design omits sex from its fitted covariates.

```sh
python -B 11_prepare_transfer.py --inputs ../transfer_input --outdir ../local_cohorts
python -B 02_run_transfer.py --inputs ../local_cohorts --outdir ../audit_transfer
```

The transfer uses the scale of each matched cohort and shared resampling within cohort. Source snapshot, precision, selection and sample order can affect equality with the frozen tables even when the computation is the same. The local adapters perform the transformation to executable inputs after clinical linkage and upstream curation.

## Aggregate files and frozen settings

- `hcc_rank_checkpoint_audit.csv`, `hcc_FWL_gene_contributions.csv` and `hcc_matched_null_summary.csv` record HCC slopes, statistical contributions and matched-null summaries.
- `hcc_lineage_aggregates.csv` carries across-donor gene-level summaries and the ordered HCC gene registry.
- `Table_S_pancancer_*.csv` contain the six-cohort Rank checkpoint, proxy, FWL, multiplicity and summary outputs.
- `frozen_panels.json`, `gene_registry.csv` and the gene-list text files set the panel definitions, order, HCC-derived subsets and resampling parameters. The published panels are represented by their canonical gene lists for the uniform Rank rule.

The original gene lists are from [Zhu et al., PANoptosis](https://doi.org/10.3389/fimmu.2023.1218661), [Liang et al., ferroptosis](https://doi.org/10.7150/ijbs.45050), [Liu et al., pyroptosis](https://doi.org/10.3389/fcell.2021.742994) and [Zhang et al., cuproptosis and TCA](https://doi.org/10.3389/fonc.2022.1040736). Cite the software version, accompanying study and original data providers. Keep all locally generated case-level arrays and linkage tables outside the public repository.

## Source-code license

MIT License

Copyright (c) 2026 sig-audit contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

## SHA-256 file checks

| File | SHA-256 |
| --- | --- |
| 01_audit_signature.py | 4084652fb0b39f0a3729ad272adc15587bd617c495a28bf8872acb4571e3837b |
| 02_run_transfer.py | 060fda32e4a5d977f96fe533fa59b79f9b2d51f1a51186d912feea2712ed8109 |
| 03_audit_engine.py | 3c5e1185acd6b883632d426384eaba55a38b981a3540cae2a3c18fac45f6ffbe |
| 04_audit_reference.py | f879e78dc0d9793c4af97748d1afd6c35e9f4fe6d942bc6b76dfc7a72f3b04f1 |
| 05_audit_inference.py | 5c71e10f2556708656073c02bb2d9281ece39fd4b93b7cdfee41ad18e82c9a5f |
| 06_audit_decomposition.py | 5695dac267b5f4a9fe7c835e2e73ed553d38756f37c5dfa65a26d0a6c5cad498 |
| 07_audit_pipeline.py | 6be5c08f4fbcc37fc2f411b5d477e39482d2d96c2ab06f859b036c40645e97bb |
| 08_audit_report.py | 608fe1504a0b9ca9e79f374ae364695a363a7a32be5fa5b55c4c793973a68504 |
| 09_audit_plot.py | 90b82a12b07a0051f59d77374586d1a82f118a2c4c9d3793d6dc83f42a402315 |
| 10_prepare_reference.py | e7b11ab29f922d1ecb0c3edf5b01dbdc857694031e3a087c7be34c44c55dd5ee |
| 11_prepare_transfer.py | adc85e5378e919e1a84a23b22f34a55b7a1ab14fe216fdc33c1473a2ecef9e0c |
| 12_smoke_test.py | d960ab9e26a60a754913ea742a5bd04459056fbeff116af2244a808017fec14e |
| Cuproptosis_B.txt | 716dd3ab813c9264910be7a05317d0c5082ad1e7a27d4a922fabc45066a81c87 |
| Ferroptosis_B.txt | e2885a6f122981bcb3d55c4f1d4d2a15e19b6062d87a3f8da8dc6b23b161b8a0 |
| Full27.txt | 02f4a66257ba913262daf7a2d81532c9936be1b95da04ab1fa63ab62d7ab1c96 |
| PANoptosis_B.txt | d5e9dba7e29a136f970f9cb12636e8e87cc2513c3001c4feb6285ff7d1e34a25 |
| Pyroptosis_B.txt | da2593cec7e82492574fbb9a921ff29405913851ba640523bd2575cb03314a9b |
| Table_S_pancancer_BH_tests.csv | b60e0dfbd72b74aa6f2f976e75aa4f84b45dd5adfa01a1032204444ecc5f4fa9 |
| Table_S_pancancer_checkpoint_audit.csv | 9ec6b59faaf88b06ffbcbc6ea44e579f2af2bf0c4f1dba255fa411300f656745 |
| Table_S_pancancer_fwl_decomposition.csv | 397bb58957d8429b912ccf989492127d690e723cf6ba827afbb3a491487820f3 |
| Table_S_pancancer_fwl_groups.csv | e3a5c108a1986b7195d52db6a69ccd9d6aebbf591eedd5807f0cb80a6767ac29 |
| Table_S_pancancer_proxy_associations.csv | 12377187b54bd8a24876ffd4851fdc263751dc8422fcea2a525430667ab13353 |
| Table_S_pancancer_rank_summary.csv | b02bd52d7c22b30a30824f7b454e9aeef303c77950006b09e6650336106dc3d9 |
| Table_S_pancancer_transfer_counts.csv | f12b39c41fc8db80745d5a39326fc25e402ac1c66e816fb429b6b2df42d87b72 |
| frozen_panels.json | da5fb52726e1ee91f0677708972df86e2c40432dcfebbafe886d35874ba74df6 |
| gene_registry.csv | b9d3df050e1a89a3080a9c74500387e09f6949719c081a1808ca320e522bc68f |
| hcc_FWL_gene_contributions.csv | e554ecef0a27200ff94755c309f0df5e867367e43d477ee9cc7379d1cb8e1814 |
| hcc_lineage_aggregates.csv | 99499e8905b4ce4bea2aecdab03400658490db393323a80dbbb1c1033ec1b2d7 |
| hcc_matched_null_summary.csv | 31599ed8ef2ebc02924cfa7ede3e013f9911be04d638da55fb9d5096d2e14942 |
| hcc_rank_checkpoint_audit.csv | 310b12a2cf9283823e859bba98c43225ef4f73ce988bbb09e963107d68108549 |
