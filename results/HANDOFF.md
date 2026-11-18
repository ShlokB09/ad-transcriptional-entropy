# SEA-AD transcriptional entropy project: handoff

Written 2026-11-17. This file is enough to continue the project without the original chat.

## Research question

As Alzheimer's disease progresses, which brain cell types lose their transcriptional identity (gain gene-expression entropy) first, and does that match the cell types known to be lost earliest (Sst interneurons, some L2/3 IT neurons)?

Data: SEA-AD single-nucleus RNA-seq, middle temporal gyrus (MTG), 84 donors, one `.h5ad` per cell type on CELLxGENE (collection `1ca90a2d-2943-483d-b678-b809bf464c30`).

## Rules the analysis must follow (set by the project owner)

- Raw integer counts only (they are in `raw/X` in these files; `X` is normalized).
- Drop cells below the target depth, then downsample every remaining cell to exactly that depth before computing entropy.
- One fixed target depth for every cell type: `TARGET_DEPTH = 2000`.
- The donor is the unit of analysis, never the cell.
- Remove the young "reference" donors (5 donors; `Neurotypical reference == True` / `ADNC == Reference`).
- Ask the owner before changing the method. Explain fixes in plain language (the owner is learning scanpy).
- ROSMAP data stays out of the repo. All ROSMAP data, and every output computed from it (donor tables, executed notebooks, figures with donor-level points), must live in `C:\Users\shloc\Downloads\rosmap_controlled`, outside the Gene Entropy folder. Only aggregate results (coefficients, p-values, summary tables with no donor IDs) may be copied into the repo. Note: `.gitignore` excludes any file whose name contains "rosmap" (any capitalization), so an aggregate file copied into the repo either needs a name without "rosmap" or an explicit exception line in `.gitignore` (e.g. `!results/replication_rosmap_summary.csv`).

## Decisions the owner has made

- Keep only cells with assay `10x 3' v3` (multiome cells dropped).
- Microglia file: keep supertypes `Micro-PVM_2`, `Micro-PVM_2_1-SEAAD`, `Micro-PVM_2_3-SEAAD`, `Micro-PVM_3-SEAAD`, `Micro-PVM_4-SEAAD`. Dropped: `Micro-PVM_1` (PVM), `Micro-PVM_1_1-SEAAD` (monocyte-like), `Micro-PVM_2_2-SEAAD` (T-cell-like).
- Donor H21.33.001 (lowest CPS, very low glial entropy) is kept; models are reported with and without it.
- Step 4 model: `mean_entropy ~ CPS + sex + Age at death (categorical)`, one per cell type, Benjamini-Hochberg across cell types.
- DLPFC replication uses each donor's MTG CPS joined by donor ID (the DLPFC files have no CPS column).
- Gene-length / donor-quality phase (2026-11-17):
  - Gene length = genomic span from GENCODE v48 (the annotation of the CELLxGENE schema 7.1 files), not the files' `feature_length` (summed exon length).
  - Long genes = the longest 10% of all genes in the count matrix (3,549 genes, at least 140 kb). Long-gene read share is measured only for Sst, Pvalb, L2/3 IT and Oligodendrocyte (`LONG_GENE_TYPES`), from each cell's original reads.
  - Entropy within gene-length quartiles: each quartile's reads are downsampled to their own fixed depth (genes outside the quartile removed first, then the usual drop-and-downsample). One depth for all four quartiles, the deepest multiple of 50 that keeps at least 85% of Sst cells in every quartile. The owner's reasoning: computing entropy on a quartile's genes inside the depth-2000 downsample would bring back the depth confound, so this follows the depth rule rather than changing it.
  - Exact age and exact PMI from the SEA-AD donor table replace the binned versions. Age is not capped in the table (max 102), so the planned "90+ coded as 90, plus an old-age-bins sensitivity model" was not needed.
  - BH: all new Sst tests in the phase are one family; the comparison cell types are corrected separately.

## Where everything is

| What | Location |
|---|---|
| Notebook | `alzheimers_entropy_starter.ipynb`; last seen in `C:\Users\shloc\Downloads\Gene Entropy\`. The owner moves it, so search by name. |
| Notebook generator | `C:\Users\shloc\Downloads\Gene Entropy\scripts\build_notebook.py` (in the git repo). Edit this, then rebuild; do not hand-edit the `.ipynb`. This is the only copy that is edited and run. Until 2026-11-17 it lived in `sea_ad_work\scripts\`; that copy (identical at the move) was renamed `build_notebook_OLD_do_not_edit.py` and is not used. The data and venv stay in `sea_ad_work`. |
| Git repo | `C:\Users\shloc\Downloads\Gene Entropy\` is a git repo (created 2026-11-17), meant to be published to GitHub as a private repo via GitHub Desktop (Publish repository, "Keep this code private"). It holds the notebook, `scripts\` and `results\`. Data, the venv, `scratchpad\` and `results\Iypnb-1.ipynb` are excluded by `.gitignore`. git is not on PATH; GitHub Desktop's copy is at `%LOCALAPPDATA%\GitHubDesktop\app-<version>\resources\app\git\cmd\git.exe`. |
| Data (about 22 GB) | `C:\Users\shloc\Downloads\sea_ad_work\data\` (8 MTG files plus `sea_ad_Sst_DLPFC.h5ad`) |
| Python environment | `C:\Users\shloc\Downloads\sea_ad_work\venv\` (Python 3.12, scanpy 1.12, anndata 0.13, statsmodels 0.15) |
| Reference files | In the data folder: `gencode.v48.primary_assembly.annotation.gtf.gz` and `sea-ad_cohort_donor_metadata.xlsx` (SEA-AD donor table, file dated 072524, from the Allen Institute SEA-AD download page). The notebook downloads both if they are missing (URLs in the settings cell). Original downloads are in `C:\Users\shloc\Downloads\sea_ad_work\external\`. |
| Earlier notebook versions | `C:\Users\shloc\Downloads\sea_ad_work\backup\` (includes `build_notebook_before_length_quality_phase.py` and `alzheimers_entropy_starter_phase4_quality.ipynb`) |
| Results comparison script | `scripts\compare_results.py <old_dir> <new_dir>` (in the repo): checks that a rerun reproduces every CSV |
| Results | this folder (`C:\Users\shloc\Downloads\Gene Entropy\results\`), including `alzheimers_entropy_executed.ipynb` with all outputs. Moved here 2026-11-17 from `C:\Users\shloc\Downloads\Drug\dgi-app\results\`; the old copy was renamed `results_OLD` there and the owner will delete it. |

## How to rerun

The notebook is written for a Colab kernel, but so far every run has been local, because the assistant had no tool to drive Colab. Local run (PowerShell, about 13 minutes):

```powershell
$w = "C:\Users\shloc\Downloads\sea_ad_work"
$repo = "C:\Users\shloc\Downloads\Gene Entropy"
& "$w\venv\Scripts\python.exe" -I "$repo\scripts\build_notebook.py" "$w\run\full.ipynb"
$env:PATH = "$w\venv\Scripts;" + $env:PATH
$env:SEA_AD_DATA_DIR = "$w\data"
$env:SEA_AD_RESULTS_DIR = "C:\Users\shloc\Downloads\Gene Entropy\results"
Set-Location "$w\run"
& "$w\venv\Scripts\python.exe" -m jupyter nbconvert --to notebook --execute --ExecutePreprocessor.kernel_name=python3 --ExecutePreprocessor.timeout=-1 --output full_executed.ipynb full.ipynb
```

A test build limited to some cell types: add a third argument, for example `"['Sst', 'Oligodendrocyte']"`, to the `build_notebook.py` call.

On Colab, Run All works without the environment variables: data goes to `sea_ad_data/` and results to `results/` on the Colab machine (about 22 GB of downloads).

## How the pipeline works

- Files are never loaded whole: metadata is read in full, counts are read 2,000 cells at a time (`CHUNK_SIZE`), and each chunk gets seed `SEED + chunk number`. Results are reproducible for fixed `SEED` and `CHUNK_SIZE`.
- Per cell: Shannon entropy in bits of the downsampled counts. Per donor: mean over cells; donors with fewer than 20 usable cells of a type are dropped for that type.
- Metadata columns found in the files: `donor_id`, `Continuous Pseudo-progression Score`, `ADNC`, `Braak stage`, `sex`, `Age at death` (3 bins in the cohort), `development_stage`, `assay`, `Supertype`, `Neurotypical reference`, `PMI` (3 bins), `Fraction mitochrondrial UMIs` (spelled that way). There is no RIN column and no doublet score in the `.h5ad` files. RIN, brain pH, exact PMI (hours) and exact age come from the SEA-AD donor table (all 84 donors have all four).
- A full local run now takes about 13 minutes (the gene-length phase adds 5 passes over the Sst file). The 2026-11-17 rerun reproduced every earlier CSV exactly (checked with `compare_results.py`).

## Results so far

All eight cell types keep at least 93% of cells at depth 2000.

### Step 4: CPS coefficient (bits per unit CPS), all donors

| Cell type | Donors | Coef (95% CI) | p | BH p | Coef in between-donor SDs |
|---|---|---|---|---|---|
| Microglia | 83 | +0.092 (-0.020, +0.205) | 0.107 | 0.214 | +0.73 |
| Astrocyte | 83 | +0.047 (-0.078, +0.171) | 0.456 | 0.573 | +0.33 |
| Oligodendrocyte | 83 | +0.033 (-0.030, +0.095) | 0.303 | 0.485 | +0.48 |
| OPC | 83 | -0.018 (-0.081, +0.046) | 0.585 | 0.585 | -0.25 |
| Sst | 82 | -0.114 (-0.182, -0.046) | 0.001 | 0.010 | -1.42 |
| Pvalb | 82 | -0.084 (-0.149, -0.018) | 0.013 | 0.052 | -1.13 |
| Vip | 83 | -0.055 (-0.111, +0.000) | 0.051 | 0.136 | -0.89 |
| L2/3 IT | 84 | -0.018 (-0.070, +0.035) | 0.501 | 0.573 | -0.31 |

The direction is the opposite of the starting hypothesis: Sst entropy falls with disease progression. The microglia trend disappears without donor H21.33.001 (+0.020, p = 0.63).

### Sst: composition or cell state

- Within supertypes (mixed model, donor random effect): -0.115, p = 0.001. Composition-standardized donor mean: -0.123, p = 0.001.
- Entropy falls with CPS inside all 15 testable Sst supertypes (13 of 13 for Pvalb).
- Supertype entropy is unrelated to which supertypes shrink (rho = -0.14, p = 0.60).
- Conclusion: cell state, not composition.

### Sst: biology or quality artifact

| Sst analysis | CPS coef | p |
|---|---|---|
| MTG main | -0.114 | 0.001 |
| MTG + donor mean original UMIs | -0.070 | 0.032 |
| MTG + PMI | -0.110 | 0.003 |
| MTG, seed 1 | -0.114 | 0.001 |
| MTG, depth 5000 | -0.148 | 0.001 |
| MTG, excluding MALAT1 / MT- / ribosomal genes | -0.130 | 0.001 |
| MTG, same exclusion + donor mean UMIs | -0.077 | 0.036 |
| MTG, cell-level model (+ log10 UMIs per cell, donor random effect) | -0.128 | 0.0004 |
| MTG, cell-level + fraction mitochondrial | -0.155 | 0.0001 |
| DLPFC main (80 donors) | -0.113 | 0.001 |
| DLPFC + donor mean original UMIs | -0.078 | 0.023 |
| DLPFC cell-level | -0.128 | 0.0003 |

- The sign is negative in every version; the size ranges from -0.07 to -0.15 depending on how depth is handled.
- Quality signals that do change with CPS in Sst: mitochondrial share of reads rises (+1.19 points of reads per unit CPS, p = 0.00001, from a mean of 0.67%); donor mean original UMIs fall (rho = -0.30, p = 0.007); donors with more UMIs have higher entropy (rho = +0.52).
- Within a donor, deeper cells have slightly *lower* entropy at equal depth; between donors, deeper donors have *higher* entropy. So donor-average depth is acting as a marker of something about the donor (tissue quality or biology), not as a mechanical depth effect.
- Negative controls: Oligodendrocyte stays null in both models. L2/3 IT is null in the donor-level depth-adjusted model (+0.020, p = 0.49) but not cleanly null in the cell-level model (-0.065, p = 0.032, BH p = 0.051). The cell-level model therefore seems to push estimates negative, and its Sst result should not be read as independent confirmation.
- DLPFC replicates the effect, but in the same donors. It shows the result is not specific to one tissue block or library; it cannot rule out a donor-level quality cause shared by both regions.
- Gene drivers (9,681 genes tested): 1,198 lose share and 436 gain share with CPS (BH < 0.05 across genes). Top gainers are long neuronal genes (CNTNAP2, CSMD1, KCNIP4, NPAS3, CADM2) and mitochondrial genes. Full table: `gene_drivers_Sst.csv`.
- Pvalb: not composition, robust to seed and depth, but disappears with the donor mean UMIs covariate (-0.018, p = 0.60).

### Sst: gene length and donor quality (2026-11-17)

**Donor quality does not explain the effect.** None of the four donor-table measures tracks CPS among the 82 Sst donors (Spearman rho with CPS: exact age -0.13, PMI +0.12, RIN -0.18, brain pH -0.03; all p > 0.1). Adding each one to the main model moves the Sst coefficient by at most 8%:

| Sst model (82 donors) | CPS coef (95% CI) | p | BH p | Change vs main |
|---|---|---|---|---|
| Main | -0.114 (-0.182, -0.046) | 0.001 | | |
| Exact age instead of age groups | -0.115 (-0.182, -0.049) | 0.0009 | 0.003 | +1% |
| + exact PMI (hours) | -0.112 (-0.181, -0.043) | 0.002 | 0.004 | -1% |
| + RIN | -0.105 (-0.173, -0.036) | 0.003 | 0.005 | -8% |
| + brain pH | -0.110 (-0.177, -0.042) | 0.002 | 0.004 | -4% |
| + long-gene read share | -0.051 (-0.094, -0.008) | 0.021 | 0.026 | -55% |
| All together (exact age, PMI, RIN, pH, long-gene share) | -0.041 (-0.086, +0.003) | 0.067 | 0.073 | -64% |

**Gene length partly tracks the effect, but the long-gene covariate is hard to read.**

- Long genes (top 10%, at least 140 kb) carry 62% of Sst reads. Their share rises with CPS (+2.3 points per unit CPS, p = 0.022, BH p = 0.026), and donors with a higher long-gene share have lower entropy (rho = -0.85).
- Adding the long-gene share halves the Sst coefficient. With all covariates together, the coefficient is no longer significant (BH p = 0.073).
- Caveat: the long-gene share is not an outside measurement. It is part of the same read distribution that entropy summarizes: when more reads pile into a few long, highly expressed genes, entropy falls almost by definition. Adjusting for it therefore partly adjusts for the outcome itself, and it would also remove a real disease-driven shift towards long neuronal genes. The attenuation fits a length artifact, but does not prove one.
- The same covariate is strongly related to entropy in L2/3 IT (rho = -0.56, and significant as a covariate), which has no CPS effect. So a long-gene/entropy link exists even where there is no disease effect. In Oligodendrocytes it is weak (rho = -0.13).

**Within gene-length quartiles, Sst entropy still falls.**

- The quartiles have equal numbers of screen-tested genes; cut-offs are 27.7, 59.2 and 133.7 kb. All four use one depth, 450 reads per cell, chosen by the 85% rule; Q2 was the limiting quartile.

| Quartile (gene length) | Cells kept | CPS coef | p | BH p | Coef in between-donor SDs |
|---|---|---|---|---|---|
| Q1, under 27.7 kb | 36,913 of 40,311 (92%) | -0.032 | 0.75 | 0.75 | -0.15 |
| Q2, 27.7 to 59.2 kb | 35,948 (89%) | -0.017 | 0.015 | 0.022 | -0.81 |
| Q3, 59.2 to 133.7 kb | 40,058 (99%) | -0.029 | 0.002 | 0.004 | -1.41 |
| Q4, 133.7 kb and over | 40,311 (100%) | -0.075 | 0.0008 | 0.003 | -1.45 |

- Entropy falls with CPS *among genes of similar length* in Q2, Q3 and Q4. In Q3 and Q4 the effect is as large as the main result (-1.42 SDs). So the effect is not only a shift of reads from short to long genes.
- Q1 is null but very noisy: its between-donor SD is 0.21 bits, against 0.02 to 0.05 in the other quartiles. Q1 gets only 11% of reads. About a quarter of those (2.6 of the 10.9 points) are MALAT1 and the mitochondrial genes, the classic quality-signal genes. Q1 also holds most of the matrix's genes (21,216), because the cut-offs come from the expressed genes.
- This does not rule out a nuclear-capture effect acting *within* long genes.

**Gene-level slope vs length** (9,681 screened genes, all with a GENCODE length):

- The relative change in share correlates only weakly with log gene length (rho = +0.06, p = 4e-10, BH p = 3e-9). That p-value is optimistic, because genes share donors.
- The pattern is U-shaped. The median gene loses about 10% of its share per unit CPS in the middle length deciles, about 5% in the shortest decile, and nothing in the longest decile (median 439 kb), which also has the most significant gainers (16%).
- Significant gainers are longer than significant losers (median 151 vs 82 kb).

**Pvalb** behaves like Sst:
- Donor-quality covariates move its coefficient by at most 7% (it stays at about -0.08, p ≤ 0.023).
- With the long-gene share it drops to -0.046 (p = 0.060), and to -0.041 (p = 0.10) with everything.
- Its long-gene share does not rise significantly with CPS (+1.9 points, p = 0.10).

The negative controls stay null under every model (L2/3 IT: p ≥ 0.50; Oligodendrocyte: p ≥ 0.21).

Overall:
- Tissue quality, as measured by RIN, pH, PMI and age, is ruled out as the explanation.
- Gene length is not ruled out. The disease-related decrease in entropy is about half "more reads in long genes", which could be technical or biological. The other half persists within genes of similar length.

### Donor H21.33.001

Lowest CPS (0.150). Microglia entropy 9.17 against a cohort median of 10.04; also low in astrocytes and OPCs; normal in neurons. Normal depth and cell count; lowest genes detected at equal depth; 27% of its microglia are `Micro-PVM_4-SEAAD` (cohort median 0.2%). Clinically: dementia with Low ADNC, Braak III, Thal 2, CERAD absent, no LATE, no Lewy bodies identified, 0 to 3 microinfarcts, APOE4 negative, longest PMI group. The files have no cause-of-death field.

## Open questions

- Whether the Sst effect reflects disease biology or a technical cause is still not settled. Donor tissue quality (RIN, brain pH, PMI, age) is now ruled out as the explanation (2026-11-17).
- The top Sst gainers are long neuronal genes (CNTNAP2, CSMD1, KCNIP4, NPAS3, CADM2). In single-nucleus data, long genes can mark a technical axis (how much nuclear, intron-rich RNA is captured), so a gene-length artifact has not been ruled out. Update 2026-11-17: the long-gene read share rises with CPS and explains about half of the Sst coefficient, but the effect persists within gene-length quartiles Q2 to Q4 (see results). Possible next checks:
  - intronic vs exonic reads per donor (needs the SEA-AD BAM/count files from the Allen Institute; CELLxGENE counts do not separate them);
  - a regression of entropy on CPS within gene-length strata finer than quartiles;
  - whether long-gene share tracks CPS in an independent snRNA-seq cohort.
- Step 5 (does the timing of entropy change match the cell types lost earliest) has not been started. A single slope across CPS does not say when a change begins.
- An independent cohort would be a stronger replication than a second region from the same donors.
- Results have never been run on the Colab kernel.

## Result files in this folder

- `entropy_by_donor_<cell type>.csv`: one row per donor (eight files).
- `run_summary.csv`, `depth_check.png`: cells kept and the depth check per cell type.
- `step4_regression.csv`, `entropy_vs_cps_by_cell_type.png`: main regression and figure.
- `outlier_donor_check_Microglia.csv`, `donor_profile_H21.33.001.csv`: the outlier donor.
- `composition_vs_state.csv`, `supertypes_Sst.csv`, `supertypes_Pvalb.csv`, `supertype_entropy_vs_abundance_change.png`.
- `covariate_check.csv`, `robustness.csv`, `robustness\`.
- `gene_drivers_Sst.csv`, `quality_gene_groups_Sst.csv`, `entropy_excluding_quality_genes.csv`, `excluding_MALAT1_MT_ribosomal\`.
- `cell_level_models.csv`, `replication_DLPFC.csv`, `replication_DLPFC\`.
- `quality_checks_all_tests.csv`: every test of the quality phase with BH correction.
- Gene-length / donor-quality phase:
  - `gene_length_vs_cps_Sst.csv`: the gene screen with gene ID and GENCODE length.
  - `gene_length_deciles_Sst.csv`: the screen summarized by length decile.
  - `long_gene_share_vs_cps.csv`.
  - `donor_quality_and_long_gene_models.csv`: every covariate model for Sst, Pvalb, L2/3 IT and Oligodendrocyte.
  - `gene_length_quartiles_Sst.csv` and `gene_length_quartiles\`.
  - `length_and_quality_tests_Sst.csv`: the BH family.
  - `length_and_quality_tests_controls.csv`.
  - `gene_length_and_donor_quality_Sst.png`.
  - The `entropy_by_donor_*.csv` files for those four cell types gain a `mean_share_long_genes` column.
- `alzheimers_entropy_executed.ipynb`: the notebook with all outputs (rerun 2026-11-17).
- `Iypnb-1.ipynb`: not part of the pipeline. It is a one-cell copy of the very first single-cell-type starter notebook, pasted as markdown and code into one code cell, which fails on its first line with a SyntaxError (Python 3.13 kernel). The owner asked that it be left in place.
