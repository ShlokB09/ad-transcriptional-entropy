"""Builds alzheimers_entropy_starter.ipynb (phase 2). Usage: python build_notebook.py <output.ipynb>"""
import sys
import nbformat as nbf

cells = []
def md(s): cells.append(nbf.v4.new_markdown_cell(s.strip("\n")))
def code(s): cells.append(nbf.v4.new_code_cell(s.strip("\n")))

md(r"""
# Transcriptional entropy in Alzheimer's disease

**Question:** as Alzheimer's progresses, which brain cell types lose their transcriptional identity (gain entropy) first, and does that match the cell types known to be lost earliest?

**What this notebook does, for every cell type in `CELL_TYPES`:**

1. Downloads that cell type's file from the SEA-AD atlas (middle temporal gyrus, 84 donors)
2. Computes Shannon entropy for every cell, after equalizing sequencing depth
3. Averages to one number per donor and saves a table in `results/`
4. Fits one regression per cell type: entropy against disease progression (CPS), controlling for sex and age

**Rules built into the code:** raw integer counts only; every cell downsampled to exactly `TARGET_DEPTH`; the same depth for every cell type; reference donors removed; the donor (not the cell) is the unit of analysis.

**To run in Google Colab:** Runtime → Run all. The eight default cell types need about 20 GB of downloads.
""")

code("%pip install -q scanpy statsmodels openpyxl")

md("## Settings")

code(r"""
import os

# ---- Things you may want to change ----
CELL_TYPES = ["Microglia", "Astrocyte", "Oligodendrocyte", "OPC", "Sst", "Pvalb", "Vip", "L2/3 IT"]
REGION_KEYWORD = "MTG"            # middle temporal gyrus
TARGET_DEPTH   = 2000             # UMIs kept per cell. FIXED for every cell type so entropy is comparable.
KEEP_ASSAY     = "10x 3' v3"      # only cells from this lab method are used (multiome cells are dropped)

# Supertypes to keep, per cell type. Cell types not listed here keep all their supertypes.
# The "Microglia-PVM" file also contains perivascular macrophages (Micro-PVM_1), monocyte-like cells
# (Micro-PVM_1_1-SEAAD) and T-cell-like cells (Micro-PVM_2_2-SEAAD); those three are dropped.
SUPERTYPE_KEEP = {
    "Microglia": ["Micro-PVM_2", "Micro-PVM_2_1-SEAAD", "Micro-PVM_2_3-SEAAD",
                  "Micro-PVM_3-SEAAD", "Micro-PVM_4-SEAAD"],
}

MIN_CELLS_PER_DONOR = 20          # donors with fewer usable cells of a type are dropped for that type
MIN_FRACTION_KEPT   = 0.70        # warn if a cell type keeps less than this share of its cells at TARGET_DEPTH
CHUNK_SIZE = 2000                 # cells read from disk at a time (smaller = less memory, slower)
GENE_SHARE_TYPES = ["Sst"]        # cell types for which per-gene read shares are also collected (gene-driver analysis)
SEED = 0

# Gene-length and donor-quality phase
LONG_GENE_TYPES    = ["Sst", "Pvalb", "L2/3 IT", "Oligodendrocyte"]   # cell types for which the long-gene read share is measured
LONG_GENE_FRACTION = 0.10         # "long genes" = this longest fraction of all genes in the count matrix (by genomic span)
QUARTILE_MIN_KEPT  = 0.85         # the one depth used for every gene-length quartile must keep at least this share of cells
GENCODE_GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/gencode.v48.primary_assembly.annotation.gtf.gz"
DONOR_METADATA_URL = ("https://cdn.prod.website-files.com/689cfbd308fa7373b604d290/"
                      "68debdfdd1b8e9f8fd64dab0_sea-ad_cohort_donor_metadata_072524.xlsx")   # SEA-AD donor table (Allen Institute)

DATA_DIR    = os.environ.get("SEA_AD_DATA_DIR", "sea_ad_data")     # where the .h5ad files are stored
RESULTS_DIR = os.environ.get("SEA_AD_RESULTS_DIR", "results")      # where CSVs and figures are written

# If the automatic dataset search fails for a cell type, paste a direct .h5ad link here,
# e.g. DATASET_URLS = {"Sst": "https://datasets.cellxgene.cziscience.com/....h5ad"}
DATASET_URLS = {}

os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)
""")

md(r"""
## Step 1 — Find and download the data

SEA-AD is hosted on CELLxGENE, split into one file per cell type. These functions ask CELLxGENE for the list of files and pick the one whose name matches a keyword. Nothing is downloaded until the run cell further down.
""")

code(r"""
import re, requests

API = "https://api.cellxgene.cziscience.com/curation/v1"
SEA_AD_COLLECTION = "1ca90a2d-2943-483d-b678-b809bf464c30"
_collection = None


def get_sea_ad_collection():
    # Return the SEA-AD collection record (fetched once), looking it up by name if the ID has changed.
    global _collection
    if _collection is not None:
        return _collection
    r = requests.get(f"{API}/collections/{SEA_AD_COLLECTION}", timeout=120)
    if r.ok and "SEA-AD" in r.json().get("name", ""):
        _collection = r.json()
        return _collection
    print("Collection ID not found; searching all collections by name (slow)...")
    all_cols = requests.get(f"{API}/collections", timeout=600).json()
    hits = [c for c in all_cols if "SEA-AD" in c.get("name", "")]
    if not hits:
        raise RuntimeError("Could not find SEA-AD on CELLxGENE. Set DATASET_URLS by hand (see the settings cell).")
    _collection = requests.get(f"{API}/collections/{hits[0]['collection_id']}", timeout=120).json()
    return _collection


def h5ad_asset(dataset):
    for a in dataset.get("assets", []):
        if a.get("filetype", "").upper() == "H5AD":
            return a
    return None


def cell_type_of(title):
    # Titles look like "Sst Chodl - MTG: Seattle Alzheimer's Disease Atlas (SEA-AD)".
    # The cell type is the part before the first " - ".
    return title.split(" - ")[0].strip()


def find_dataset(keyword, region):
    # Return (title, url, file size) of the one dataset matching the keyword and region.
    col = get_sea_ad_collection()
    matches = []
    for d in col.get("datasets", []):
        title = d.get("title", "")
        if keyword.lower() in title.lower() and f"- {region.lower()}:" in title.lower():
            a = h5ad_asset(d)
            if a:
                matches.append((title, a["url"], a.get("filesize", 0)))
    if not matches:
        titles = sorted(d.get("title", "") for d in col.get("datasets", []))
        raise RuntimeError(f"No dataset matched '{keyword}'. Available titles:\n  " + "\n  ".join(titles))
    # Some keywords match two datasets ("Sst" matches both "Sst" and "Sst Chodl").
    # Use the one whose cell type name is exactly the keyword; never guess.
    exact = [m for m in matches if cell_type_of(m[0]).lower() == keyword.lower()]
    if exact:
        matches = exact
    if len(matches) > 1:
        names = [cell_type_of(m[0]) for m in matches]
        raise RuntimeError(f"'{keyword}' matches several datasets: {names}. Use one of these names exactly.")
    return matches[0]


def download_cell_type(keyword, region=None):
    # Download the file for one cell type (skipped if it is already on disk) and return its path.
    region = REGION_KEYWORD if region is None else region
    safe = re.sub(r"[^A-Za-z0-9]+", "_", f"{keyword}_{region}").strip("_")
    path = os.path.join(DATA_DIR, f"sea_ad_{safe}.h5ad")
    if region == REGION_KEYWORD and keyword in DATASET_URLS:
        title, url, expected_size = "(manual link)", DATASET_URLS[keyword], None
    else:
        title, url, expected_size = find_dataset(keyword, region)
    print("Dataset:", title)
    if not os.path.exists(path):
        # Download to a temporary name first, so an interrupted download is never mistaken for a finished one.
        with requests.get(url, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(path + ".part", "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 22):
                    f.write(chunk)
        if expected_size and os.path.getsize(path + ".part") != expected_size:
            raise RuntimeError("Download is incomplete (file size does not match). Rerun this cell.")
        os.replace(path + ".part", path)
    print("File:", path, "|", round(os.path.getsize(path) / 1e9, 2), "GB")
    return path
""")

md(r"""
## Reading big files without filling memory

Some files are large (L2/3 IT is about 10 GB on disk and far more once unpacked), so the count matrix is **never loaded whole**. Instead:

- the cell metadata table (`obs`) is read in full, because it is small;
- the count matrix stays on disk and is read `CHUNK_SIZE` cells at a time. Each chunk is filtered, downsampled, turned into entropy values, and then thrown away.

Only one small row of numbers per cell is kept in memory.

Entropy must be computed on **raw read counts** (whole numbers). Different releases store these in different places, so the code looks in `raw/X`, then count-like layers, then `X`, and uses the first one that contains whole numbers.
""")

code(r"""
import numpy as np, pandas as pd, scipy.sparse as sp
import h5py
import scanpy as sc
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

try:
    from anndata.io import read_elem, sparse_dataset            # anndata 0.11 and newer
except ImportError:
    from anndata.experimental import read_elem, sparse_dataset  # older anndata


def open_matrix(f, key):
    # Open a matrix inside the .h5ad file WITHOUT loading it. Rows are read later, a chunk at a time.
    node = f[key]
    if isinstance(node, h5py.Group):          # stored as a sparse matrix
        enc = node.attrs.get("encoding-type", "")
        enc = enc.decode() if isinstance(enc, bytes) else str(enc)
        if "csc" in enc:
            raise RuntimeError(f"{key} is stored column-wise (CSC), which cannot be read efficiently in chunks of cells.")
        return sparse_dataset(node)
    return node                               # stored as a plain (dense) array


def read_rows(M, start, stop):
    # Read cells start..stop from disk as a sparse matrix.
    return sp.csr_matrix(M[start:stop])


def all_whole_numbers(block):
    return bool(np.array_equal(block.data, np.round(block.data)))


def locate_raw_counts(f, n_cells):
    # Return (matrix handle, where it was found) for the raw integer counts.
    keys = []
    if "raw" in f and "X" in f["raw"]:
        keys.append("raw/X")
    if "layers" in f:
        for name in f["layers"]:
            if name.lower() in ("umis", "counts", "raw", "raw_counts"):
                keys.append(f"layers/{name}")
    keys.append("X")
    for key in keys:
        M = open_matrix(f, key)
        if M.shape[0] != n_cells:
            continue
        sample = read_rows(M, 0, min(n_cells, 2000))
        if sample.nnz and all_whole_numbers(sample):
            return M, key
    raise RuntimeError("No integer count matrix found. Checked: " + ", ".join(keys))


def find_col(obs, keywords, required=True):
    # Find a metadata column by name (case-insensitive).
    # A column whose name IS the keyword wins over one that merely contains it,
    # so "sex" picks the column 'sex' rather than 'sex_ontology_term_id'.
    by_lower = {c.lower(): c for c in obs.columns}
    for kw in keywords:
        if kw.lower() in by_lower:
            return by_lower[kw.lower()]
    for kw in keywords:
        for c in obs.columns:
            if kw.lower() in c.lower():
                return c
    if required:
        raise RuntimeError(f"No column matching {keywords}. Columns are:\n{list(obs.columns)}")
    return None


def detect_columns(obs):
    return {
        "donor":     find_col(obs, ["donor_id", "donor id"]),
        "cps":       find_col(obs, ["pseudo-progression", "pseudoprogression", "pseudo", "cps"], required=False),
        "adnc":      find_col(obs, ["adnc", "neuropathological change"], required=False),
        "braak":     find_col(obs, ["braak"], required=False),
        "sex":       find_col(obs, ["sex"], required=False),
        "age":       find_col(obs, ["age at death", "development_stage", "age"], required=False),
        # 'Age at death' is only broad bins; 'development_stage' has age in years (capped at 80+). Carried along, not used.
        "age_fine":  find_col(obs, ["development_stage"], required=False),
        "assay":     find_col(obs, ["assay"]),
        "supertype": find_col(obs, ["supertype"], required=False),
        "reference": find_col(obs, ["neurotypical reference"], required=False),
        # Tissue-quality measures, used only in the covariate check. Either may be absent from a release.
        "pmi":       find_col(obs, ["pmi", "post-mortem interval", "postmortem interval"], required=False),
        "rin":       next((c for c in obs.columns if re.search(r"\brin\b|rna integrity", c.lower())), None),
        # Per-cell quality measures, used only as covariates in the cell-level model. Either may be absent.
        "mito":      next((c for c in obs.columns if re.search(r"mito", c.lower())), None),
        "doublet":   next((c for c in obs.columns if re.search(r"doublet|scrublet", c.lower())), None),
    }
""")

md(r"""
## Step 2 — Entropy per cell

**Shannon entropy** of a cell: turn its gene counts into proportions $p_g$ (what fraction of the cell's reads came from gene $g$), then

$$H = -\sum_g p_g \log_2 p_g$$

A cell that spends its reads on a few genes has low entropy; a cell that spreads them across many genes has high entropy.

**The depth trap:** a cell sequenced more deeply detects more genes and so looks higher-entropy, for purely technical reasons. The fix is to randomly throw away reads until every cell has exactly `TARGET_DEPTH`, and to drop cells that have fewer than that.

**Which cells are used.** In order: reference donors are removed, then cells from any assay other than `KEEP_ASSAY`, then supertypes not listed in `SUPERTYPE_KEEP` (microglia only, by default), then cells below `TARGET_DEPTH`.
""")

code(r"""
def shannon_entropy(M):
    # Shannon entropy (bits) of each row of a sparse count matrix.
    M = sp.csr_matrix(M, dtype=np.float64)
    totals = np.asarray(M.sum(axis=1)).ravel()
    P = sp.diags(1.0 / np.maximum(totals, 1)) @ M      # each row now sums to 1
    P.data = -P.data * np.log2(P.data)                 # only non-zero entries are stored
    return np.asarray(P.sum(axis=1)).ravel()


def process_cell_type(keyword, show_columns=False, target_depth=None, seed=None, out_dir=None, verbose=True,
                      region=None, exclude_genes=None, collect_genes=False, cps_by_donor=None,
                      count_gene_sets=None, save=True):
    # Steps 1-3 for one cell type. Returns the per-cell table, the per-donor table and a summary.
    # The optional arguments are used only by the later checks:
    #   target_depth / seed / out_dir  override the settings (robustness reruns)
    #   region          a different brain region's file (replication)
    #   exclude_genes   True/False per gene; True genes are removed BEFORE the depth filter and downsampling
    #   collect_genes   also add up each donor's downsampled reads per gene (gene-driver analysis)
    #   cps_by_donor    disease score per donor, for files that do not carry the CPS column themselves
    #   count_gene_sets {name: set of Ensembl gene IDs}. For each set, every cell's ORIGINAL reads (all genes, before
    #                   any exclusion or downsampling) that fall in the set are counted (column umis_<name>), and each
    #                   donor gets mean_share_<name>: the average over its used cells of umis_<name> / total_umis.
    #   save            False = do not write the per-donor CSV (helper passes)
    TARGET_DEPTH = globals()["TARGET_DEPTH"] if target_depth is None else target_depth
    SEED = globals()["SEED"] if seed is None else seed
    out_dir = RESULTS_DIR if out_dir is None else out_dir
    os.makedirs(out_dir, exist_ok=True)
    path = download_cell_type(keyword, region)
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])                       # metadata only; small
        n_file = len(obs)
        M, where = locate_raw_counts(f, n_file)
        print("Raw counts found in", where)
        var = read_elem(f["var"])
        gene_names = (var["feature_name"] if "feature_name" in var else var.index.to_series()).astype(str).values
        assert len(gene_names) == M.shape[1], "gene table does not match the count matrix"
        gene_ids = var.index.astype(str).str.split(".").str[0].values          # Ensembl IDs without version
        set_cols = {}
        for name, ids in (count_gene_sets or {}).items():
            set_cols[name] = np.flatnonzero(np.isin(gene_ids, list(ids)))
        keep_genes = None if exclude_genes is None else np.flatnonzero(~np.asarray(exclude_genes, dtype=bool))
        cols = detect_columns(obs)
        if cols["cps"] is None and cps_by_donor is not None:
            # This file has no disease score of its own: attach each donor's score from the table supplied.
            obs[cps_by_donor.name] = obs[cols["donor"]].astype(str).map(cps_by_donor.astype(float)).values
            cols["cps"] = cps_by_donor.name
            print(f"CPS attached by donor ID for {obs[cps_by_donor.name].notna().mean():.0%} of cells (reference donors have none)")
        if show_columns:
            print("\nAll metadata (obs) columns in this file:")
            for c in obs.columns:
                print("  -", c)
            print()
        if verbose:
            for label, c in cols.items():
                print(f"{label:>12}: {c}")

        # ---- which cells to use ----
        keep = np.ones(n_file, dtype=bool)
        if cols["adnc"] is not None:
            keep &= ~obs[cols["adnc"]].astype(str).str.lower().str.contains("reference").values
        if cols["reference"] is not None:
            keep &= ~obs[cols["reference"]].astype(str).str.lower().isin(["true", "1", "yes"]).values
        n_nonref = int(keep.sum())
        nonref = keep.copy()

        assay = obs[cols["assay"]].astype(str).values
        if not (assay[keep] == KEEP_ASSAY).any():
            raise RuntimeError(f"No cells with assay '{KEEP_ASSAY}'. Assays present: {sorted(set(assay))}")
        keep &= assay == KEEP_ASSAY
        n_assay = int(keep.sum())

        wanted = SUPERTYPE_KEEP.get(keyword)
        if wanted is not None:
            if cols["supertype"] is None:
                raise RuntimeError("SUPERTYPE_KEEP is set for this cell type but the file has no Supertype column.")
            st = obs[cols["supertype"]].astype(str).values
            missing = sorted(set(wanted) - set(st))
            if missing:
                raise RuntimeError(f"Supertypes not in the file: {missing}. Present: {sorted(set(st))}")
            keep &= np.isin(st, wanted)
        n_supertype = int(keep.sum())

        # ---- read the counts a chunk of cells at a time ----
        donor_ids = obs[cols["donor"]].astype(str).values
        donor_levels = np.array(sorted(set(donor_ids[keep])))
        n_genes_used = len(gene_names) if keep_genes is None else len(keep_genes)
        gene_sums = np.zeros((len(donor_levels), n_genes_used)) if collect_genes else None
        parts = []
        for i, start in enumerate(range(0, n_file, CHUNK_SIZE)):
            stop = min(start + CHUNK_SIZE, n_file)
            k = keep[start:stop]
            if not k.any():
                continue
            block = read_rows(M, start, stop)[k]
            block.eliminate_zeros()
            if not all_whole_numbers(block):
                raise RuntimeError(f"Non-integer values found in {where}; these are not raw counts.")
            original_totals = np.asarray(block.sum(axis=1)).ravel()      # all genes: the cell's sequencing depth
            set_counts = {f"umis_{name}": np.asarray(block[:, idx].sum(axis=1)).ravel() for name, idx in set_cols.items()}
            if keep_genes is not None:
                block = sp.csr_matrix(block[:, keep_genes])              # drop the excluded genes first
            totals = np.asarray(block.sum(axis=1)).ravel()               # reads available for the entropy calculation
            n = block.shape[0]
            ent_raw, ent, genes_ds = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)

            deep = totals >= TARGET_DEPTH              # cells below the target depth are dropped
            if deep.any():
                sub = block[deep]
                ent_raw[deep] = shannon_entropy(sub)   # BEFORE equalizing depth (kept only to show the problem)
                # Downsample every remaining cell to exactly TARGET_DEPTH reads, then recompute.
                # Each chunk gets its own seed so chunks do not reuse the same random numbers.
                tmp = sc.AnnData(sp.csr_matrix(sub, dtype=np.int64))
                sc.pp.downsample_counts(tmp, counts_per_cell=TARGET_DEPTH, random_state=SEED + i)
                ds = sp.csr_matrix(tmp.X)
                ds.eliminate_zeros()
                assert (np.asarray(ds.sum(axis=1)).ravel() == TARGET_DEPTH).all(), "downsampling did not hit the target depth"
                ent[deep] = shannon_entropy(ds)
                genes_ds[deep] = np.diff(ds.indptr)
                if collect_genes:
                    # Add this chunk's downsampled reads to each donor's per-gene totals.
                    codes = np.searchsorted(donor_levels, donor_ids[start:stop][k][deep])
                    to_donor = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(donor_levels), len(codes)))
                    gene_sums += (to_donor @ ds).toarray()

            parts.append(pd.DataFrame({
                "total_umis": original_totals,
                "umis_used": totals,                         # equals total_umis unless genes were excluded
                "genes_detected": np.diff(block.indptr),     # at original depth
                "entropy_raw_depth": ent_raw,
                "entropy": ent,                              # NaN = cell was below TARGET_DEPTH
                "genes_detected_ds": genes_ds,               # at TARGET_DEPTH
                **set_counts,                                # original reads in each counted gene set
            }, index=obs.index[start:stop][k]))

    cells = pd.concat(parts)
    meta_cols = [cols[k] for k in ["donor", "cps", "adnc", "braak", "sex", "age", "age_fine", "pmi", "rin", "supertype", "mito", "doublet"] if cols[k] is not None]
    meta_cols = list(dict.fromkeys(meta_cols))
    cells = cells.join(obs[meta_cols])
    used = cells[cells["entropy"].notna()]
    frac = len(used) / len(cells)
    print(f"\nCells: {n_file} in file -> {n_nonref} after removing reference donors -> {n_assay} with assay {KEEP_ASSAY}"
          f" -> {n_supertype} after supertype filter -> {len(used)} at depth >= {TARGET_DEPTH} ({frac:.0%} kept)")

    # ---- Step 3: one row per donor ----
    donor_meta = [c for c in meta_cols if c not in (cols["donor"], cols["supertype"], cols["mito"], cols["doublet"])]
    g = used.groupby(cols["donor"], observed=True)
    donor = pd.DataFrame({
        "n_cells": g.size(),
        "mean_entropy": g["entropy"].mean(),
        "median_entropy": g["entropy"].median(),
        "sd_entropy": g["entropy"].std(),
        "mean_genes_detected": g["genes_detected_ds"].mean(),
        "mean_total_umis": g["total_umis"].mean(),
    })
    for name in set_cols:
        donor[f"mean_share_{name}"] = (used[f"umis_{name}"] / used["total_umis"]).groupby(used[cols["donor"]], observed=True).mean()
    donor["n_cells_before_depth_filter"] = cells.groupby(cols["donor"], observed=True).size()
    donor = donor.join(g[donor_meta].first())
    n_donors = len(donor)
    donor = donor[donor["n_cells"] >= MIN_CELLS_PER_DONOR].copy()
    print(f"Donors kept: {len(donor)} of {n_donors} (need at least {MIN_CELLS_PER_DONOR} cells each)")
    donor.insert(0, "cell_type", keyword)
    donor.insert(1, "target_depth", TARGET_DEPTH)
    if save:
        out_name = os.path.join(out_dir, f"entropy_by_donor_{keyword.replace('/', '-').replace(' ', '_')}.csv")
        donor.to_csv(out_name)
        print("Saved", out_name)

    summary = {
        "cell_type": keyword,
        "cells_in_file": n_file,
        "after_reference_removed": n_nonref,
        "after_assay_filter": n_assay,
        "after_supertype_filter": n_supertype,
        "cells_at_target_depth": len(used),
        "fraction_kept_at_depth": round(frac, 3),
        "median_umis_before_depth_filter": float(np.median(cells["total_umis"])),
        "donors_with_cells": n_donors,
        "donors_kept": len(donor),
        "depth_vs_entropy_rho_before": round(spearmanr(used["total_umis"], used["entropy_raw_depth"])[0], 3),
        "depth_vs_entropy_rho_after": round(spearmanr(used["total_umis"], used["entropy"])[0], 3),
    }
    # Small table of ALL non-reference cells (any assay, any supertype), used later to describe donors.
    pre_cols = [c for c in [cols["donor"], cols["assay"], cols["supertype"]] if c is not None]
    # Every metadata column that has a single value per donor (clinical and pathology fields), one row per donor.
    by_donor = obs.loc[nonref].groupby(cols["donor"], observed=True)
    n_values = by_donor.nunique(dropna=False)
    donor_info = by_donor[[c for c in n_values.columns if (n_values[c] <= 1).all()]].first()
    out = {"cells": cells, "donor": donor, "summary": summary, "cols": cols,
           "all_cells": obs.loc[nonref, pre_cols].copy(), "donor_info": donor_info, "gene_names": gene_names,
           "gene_ids": gene_ids, "gene_set_sizes": {name: len(idx) for name, idx in set_cols.items()}}
    if collect_genes:
        # Share of each donor's (downsampled) reads that came from each gene. Every cell has the same depth,
        # so this is also the average of the per-cell shares.
        n_used = used.groupby(used[cols["donor"]].astype(str)).size().reindex(donor_levels).fillna(0).values
        share = pd.DataFrame(gene_sums / np.maximum(n_used * TARGET_DEPTH, 1)[:, None], index=donor_levels)
        share.columns = np.arange(len(gene_names)) if keep_genes is None else keep_genes     # column = gene position
        out["gene_share"] = share.loc[[d for d in donor_levels if d in set(donor.index.astype(str))]]
    return out
""")

md(r"""
## Gene lengths

Used by the gene-length checks near the end. **Gene length** here is the gene's genomic span (start to end on the chromosome, introns included) from GENCODE v48, the annotation the CELLxGENE files are built on. The files' own `feature_length` column is a different thing (the summed length of the gene's exons), and intron length is what matters for the question asked later, so it is not used.

The **long genes** are the longest `LONG_GENE_FRACTION` (10%) of all genes in the count matrix that have a GENCODE length. While the main run below reads each file, it also counts, for every cell in `LONG_GENE_TYPES`, how many of the cell's original reads came from those genes.
""")

code(r"""
import gzip


def download_file(url, name):
    # Download a reference file into DATA_DIR once; later runs reuse it.
    path = os.path.join(DATA_DIR, name)
    if not os.path.exists(path):
        with requests.get(url, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(path + ".part", "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 22):
                    f.write(chunk)
        os.replace(path + ".part", path)
    return path


def gencode_gene_lengths(path):
    # Genomic span (bp) of every gene in a GENCODE GTF, keyed by Ensembl ID without version.
    lengths = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[2] != "gene":
                continue
            gid = p[8].split('gene_id "', 1)[1].split('"', 1)[0]
            if "_PAR_Y" in gid:                          # second copy of X/Y pseudo-autosomal genes
                continue
            lengths[gid.split(".")[0]] = int(p[4]) - int(p[3]) + 1
    return pd.Series(lengths, name="gene_length_bp")


GENE_LENGTH = gencode_gene_lengths(download_file(GENCODE_GTF_URL, os.path.basename(GENCODE_GTF_URL)))

# The long-gene set, defined once from the genes in the count matrix (the same genes in every SEA-AD file)
with h5py.File(download_cell_type(LONG_GENE_TYPES[0]), "r") as f:
    _ids = read_elem(f["var"]).index.astype(str).str.split(".").str[0]
matrix_lengths = GENE_LENGTH.reindex(_ids)
print(f"GENCODE v48 genes: {len(GENE_LENGTH):,} | genes in the count matrix: {len(_ids):,} | "
      f"with a GENCODE length: {matrix_lengths.notna().sum():,} ({matrix_lengths.notna().mean():.1%})")
matrix_lengths = matrix_lengths.dropna()
LONG_GENE_CUTOFF = matrix_lengths.quantile(1 - LONG_GENE_FRACTION)
LONG_GENE_IDS = set(matrix_lengths.index[matrix_lengths >= LONG_GENE_CUTOFF])
print(f"Long genes: the {len(LONG_GENE_IDS):,} longest ({LONG_GENE_FRACTION:.0%}), at least {LONG_GENE_CUTOFF / 1000:,.0f} kb "
      f"(median gene in the matrix: {matrix_lengths.median() / 1000:,.1f} kb)")
""")

md("## Run every cell type\n\nThis is the slow cell: it downloads each file (if not already present) and processes it.")

code(r"""
results = {}
for ct in CELL_TYPES:
    print("=" * 100)
    print(ct)
    results[ct] = process_cell_type(ct, show_columns=(ct == CELL_TYPES[0]), collect_genes=(ct in GENE_SHARE_TYPES),
                                    count_gene_sets=({"long_genes": LONG_GENE_IDS} if ct in LONG_GENE_TYPES else None))

summary = pd.DataFrame([r["summary"] for r in results.values()]).set_index("cell_type")
summary.to_csv(os.path.join(RESULTS_DIR, "run_summary.csv"))

COLS = results[CELL_TYPES[0]]["cols"]          # metadata column names (the same in every SEA-AD file)
for ct in CELL_TYPES:
    assert results[ct]["cols"] == COLS, f"{ct} uses different metadata column names"

low = summary[summary["fraction_kept_at_depth"] < MIN_FRACTION_KEPT]
print()
if len(low):
    print(f"WARNING: these cell types keep under {MIN_FRACTION_KEPT:.0%} of their cells at depth {TARGET_DEPTH}:")
    for ct, row in low.iterrows():
        print(f"  - {ct}: {row['fraction_kept_at_depth']:.0%}")
else:
    print(f"Every cell type keeps at least {MIN_FRACTION_KEPT:.0%} of its cells at depth {TARGET_DEPTH}.")
summary.T
""")

md(r"""
### Check that the depth trap is handled

For each cell type, left: before downsampling, entropy climbs with sequencing depth. Right: after downsampling, that relationship should be much weaker. Some correlation can remain for real biological reasons (larger, more active cells contain more RNA), so it will not be exactly zero. The correlation in each title uses every cell; at most 15,000 cells per panel are drawn.
""")

code(r"""
from matplotlib.ticker import NullFormatter

INK, MUTED, GRID, BLUE, ORANGE ="#1f2328", "#59636e", "#e4e7eb", "#2a6fbb", "#c2410c"

def style(a):
    a.grid(True, color=GRID, linewidth=0.6)
    a.set_axisbelow(True)
    for side in ("top", "right"):
        a.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        a.spines[side].set_color(MUTED)
    a.tick_params(colors=MUTED, labelsize=8)

n_ct = len(CELL_TYPES)
pairs_per_row = 2
n_rows = int(np.ceil(n_ct / pairs_per_row))
fig, axes = plt.subplots(n_rows, 2 * pairs_per_row, figsize=(14, 2.9 * n_rows), squeeze=False)
rng = np.random.default_rng(SEED)
for j, ct in enumerate(CELL_TYPES):
    used = results[ct]["cells"].dropna(subset=["entropy"])
    show = used.iloc[rng.choice(len(used), size=min(len(used), 15000), replace=False)]
    r, c = divmod(j, pairs_per_row)
    lo = min(used["entropy_raw_depth"].min(), used["entropy"].min())
    hi = max(used["entropy_raw_depth"].max(), used["entropy"].max())
    for a, col, name, key in [(axes[r, 2 * c], "entropy_raw_depth", "before", "depth_vs_entropy_rho_before"),
                              (axes[r, 2 * c + 1], "entropy", "after", "depth_vs_entropy_rho_after")]:
        a.scatter(show["total_umis"], show[col], s=2, alpha=0.2, color=BLUE, linewidths=0)
        a.set_xscale("log")
        a.xaxis.set_minor_formatter(NullFormatter())   # label only 10^3, 10^4, ... so tick labels cannot overlap
        a.set_ylim(lo - 0.1, hi + 0.1)
        a.set_title(f"{ct}: {name} (rho = {summary.loc[ct, key]:.2f})", fontsize=9, color=INK)
        a.set_xlabel("UMIs per cell (original)", fontsize=8, color=MUTED)
        a.set_ylabel("Entropy (bits)", fontsize=8, color=MUTED)
        style(a)
for a in axes.ravel()[2 * n_ct:]:
    a.axis("off")
plt.tight_layout()
fig.savefig(os.path.join(RESULTS_DIR, "depth_check.png"), dpi=150)
plt.show()
""")

md(r"""
### A closer look at the lowest-CPS donor

In the first microglia run, the donor with the lowest disease score had unusually low entropy. This cell compares that donor with the rest of the cohort on things that could explain it technically: number of cells, sequencing depth, genes detected, mix of lab methods, and mix of supertypes. **The donor is not removed.** The regression below is simply run both with and without it.
""")

code(r"""
CHECK_TYPE = "Microglia" if "Microglia" in results else CELL_TYPES[0]
r = results[CHECK_TYPE]
D, ST = COLS["donor"], COLS["supertype"]
OUTLIER_DONOR = r["donor"][COLS["cps"]].astype(float).idxmin()
print(f"Lowest-CPS donor: {OUTLIER_DONOR} (CPS = {r['donor'].loc[OUTLIER_DONOR, COLS['cps']]:.3f}); cell type checked: {CHECK_TYPE}")

allc, cells = r["all_cells"], r["cells"]
used = cells.dropna(subset=["entropy"])
per = pd.DataFrame({
    "cells in file (all assays, all supertypes)": allc.groupby(D, observed=True).size(),
    f"% of those cells that are NOT {KEEP_ASSAY}": (allc[COLS["assay"]].astype(str) != KEEP_ASSAY).groupby(allc[D], observed=True).mean() * 100,
    "cells after assay + supertype filters": cells.groupby(D, observed=True).size(),
    "mean UMIs per cell (before depth filter)": cells.groupby(D, observed=True)["total_umis"].mean(),
    "mean genes detected per cell (original depth)": cells.groupby(D, observed=True)["genes_detected"].mean(),
    f"% of cells at depth >= {TARGET_DEPTH}": cells["entropy"].notna().groupby(cells[D], observed=True).mean() * 100,
    "cells used for entropy": used.groupby(D, observed=True).size(),
    f"mean genes detected at depth {TARGET_DEPTH}": used.groupby(D, observed=True)["genes_detected_ds"].mean(),
    "mean entropy (bits)": used.groupby(D, observed=True)["entropy"].mean(),
})
if ST is not None:
    mix = pd.crosstab(used[D], used[ST].astype(str), normalize="index") * 100
    mix = mix.loc[:, (mix > 0).any()]
    mix.columns = [f"% of used cells that are {c}" for c in mix.columns]
    per = per.join(mix)

others = per.drop(index=OUTLIER_DONOR)
outlier_report = pd.DataFrame({
    OUTLIER_DONOR: per.loc[OUTLIER_DONOR],
    "median of other donors": others.median(),
    "lowest other donor": others.min(),
    "highest other donor": others.max(),
    f"rank among {len(per)} donors (1 = lowest)": per.rank(method="min").loc[OUTLIER_DONOR].astype(int),
}).round(2)
outlier_report.to_csv(os.path.join(RESULTS_DIR, f"outlier_donor_check_{CHECK_TYPE}.csv"))

# Entropy of this donor's cells split by supertype, against everyone else's cells of the same supertype
if ST is not None:
    is_out = used[D] == OUTLIER_DONOR
    by_st = pd.DataFrame({
        f"{OUTLIER_DONOR}: cells": used[is_out].groupby(used[ST].astype(str)).size(),
        f"{OUTLIER_DONOR}: mean entropy": used[is_out].groupby(used[ST].astype(str))["entropy"].mean(),
        "other donors: cells": used[~is_out].groupby(used[ST].astype(str)).size(),
        "other donors: mean entropy": used[~is_out].groupby(used[ST].astype(str))["entropy"].mean(),
    }).round(2)
    print("\nEntropy by supertype:")
    print(by_st.to_string())

# The same donor in every cell type
rows = []
for ct in CELL_TYPES:
    d = results[ct]["donor"]
    if OUTLIER_DONOR in d.index:
        z = (d.loc[OUTLIER_DONOR, "mean_entropy"] - d["mean_entropy"].drop(OUTLIER_DONOR).mean()) / d["mean_entropy"].drop(OUTLIER_DONOR).std()
        rows.append({"cell_type": ct, "n_cells": int(d.loc[OUTLIER_DONOR, "n_cells"]),
                     "mean_entropy": round(d.loc[OUTLIER_DONOR, "mean_entropy"], 3),
                     "cohort mean (others)": round(d["mean_entropy"].drop(OUTLIER_DONOR).mean(), 3),
                     "SDs from cohort mean": round(z, 1),
                     "rank (1 = lowest)": int(d["mean_entropy"].rank().loc[OUTLIER_DONOR])})
print(f"\n{OUTLIER_DONOR} in every cell type:")
print(pd.DataFrame(rows).set_index("cell_type").to_string())
outlier_report
""")

md(r"""
## Step 4 — Does entropy change with disease progression?

One ordinary least-squares regression per cell type, with **one row per donor**:

`mean_entropy ~ CPS + sex + Age at death (as categories)`

The number of interest is the **CPS coefficient**: how many bits mean entropy changes going from CPS 0 (least affected) to CPS 1 (most affected), after accounting for sex and age group. Because one model is fitted per cell type, the p-values are corrected with the Benjamini-Hochberg method (`p_BH`), which controls the share of false discoveries across the cell types tested.

Everything is fitted twice: with all donors, and without the lowest-CPS donor examined above.

`CPS_coef_in_SDs` is a standardized effect size: the CPS coefficient divided by the standard deviation of mean entropy between donors. A value of -1 means that going from CPS 0 to CPS 1 lowers entropy by one "typical donor-to-donor difference".
""")

code(r"""
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


BASE_MODEL = "mean_entropy ~ CPS + C(sex) + C(age_group)"


def donor_frame(d, y="mean_entropy"):
    # One row per donor with plainly named columns for the model formulas.
    out = pd.DataFrame({
        "mean_entropy": d[y].astype(float),
        "CPS": pd.to_numeric(d[COLS["cps"]], errors="coerce"),
        "sex": d[COLS["sex"]].astype(str),
        "age_group": d[COLS["age"]].astype(str),
    })
    if "mean_total_umis" in d:
        out["mean_umis_thousands"] = d["mean_total_umis"].astype(float) / 1000
    if COLS["pmi"] is not None and COLS["pmi"] in d:
        out["pmi_group"] = d[COLS["pmi"]].astype(str)
    if COLS["rin"] is not None and COLS["rin"] in d:
        out["rin"] = pd.to_numeric(d[COLS["rin"]], errors="coerce")
    return out


def fit_cps(frame, formula=BASE_MODEL, exclude=None):
    # Fit one donor-level model and return the CPS coefficient with its uncertainty.
    frame = frame.dropna()
    if exclude is not None:
        frame = frame.drop(index=exclude, errors="ignore")
    m = smf.ols(formula, data=frame).fit()
    lo, hi = m.conf_int().loc["CPS"]
    sd = frame["mean_entropy"].std()                 # spread of entropy between donors
    return {"n_donors": int(m.nobs), "CPS_coef": m.params["CPS"], "CI95_low": lo, "CI95_high": hi,
            "p": m.pvalues["CPS"], "SD_between_donors": sd, "CPS_coef_in_SDs": m.params["CPS"] / sd}


def fit_models(exclude=None, formula=BASE_MODEL):
    rows = [{"cell_type": ct, **fit_cps(donor_frame(results[ct]["donor"]), formula, exclude)} for ct in CELL_TYPES]
    out = pd.DataFrame(rows).set_index("cell_type")
    out["p_BH"] = multipletests(out["p"], method="fdr_bh")[1]     # corrected across cell types
    return out


reg_all = fit_models()
reg_no_outlier = fit_models(exclude=OUTLIER_DONOR)
regression = pd.concat({"all donors": reg_all, f"without {OUTLIER_DONOR}": reg_no_outlier}, names=["donors"]).reset_index()
regression.to_csv(os.path.join(RESULTS_DIR, "step4_regression.csv"), index=False)

pd.set_option("display.width", 200)
for label, t in [("ALL DONORS", reg_all), (f"WITHOUT {OUTLIER_DONOR}", reg_no_outlier)]:
    print(label)
    print(t.to_string(float_format=lambda v: f"{v:.4f}"))
    print()
""")

md(r"""
## Entropy against disease progression, one panel per cell type

Each dot is one donor. The lowest-CPS donor is drawn as an orange diamond so it can be seen in every panel. Each title gives the adjusted CPS coefficient from the all-donor model and its corrected p-value. The y-axis is the same in every panel, which is meaningful only because every cell type was downsampled to the same depth.
""")

code(r"""
n_cols = 4
n_rows = int(np.ceil(len(CELL_TYPES) / n_cols))
fig, axes = plt.subplots(n_rows, n_cols, figsize=(3.6 * n_cols, 3.3 * n_rows), sharex=True, sharey=True, squeeze=False)
for a, ct in zip(axes.ravel(), CELL_TYPES):
    d = results[ct]["donor"]
    x, y = d[COLS["cps"]].astype(float), d["mean_entropy"]
    rest = d.index != OUTLIER_DONOR
    a.scatter(x[rest], y[rest], s=22, color=BLUE, edgecolors="white", linewidths=0.6, label="donor")
    if OUTLIER_DONOR in d.index:
        a.scatter(x[~rest], y[~rest], s=46, marker="D", color=ORANGE, edgecolors="white", linewidths=0.6,
                  label=f"lowest-CPS donor ({OUTLIER_DONOR})")
    b, p = reg_all.loc[ct, "CPS_coef"], reg_all.loc[ct, "p_BH"]
    a.set_title(f"{ct}\nCPS coef = {b:+.3f} bits, BH p = {p:.3f}", fontsize=10, color=INK)
    style(a)
for a in axes.ravel()[len(CELL_TYPES):]:
    a.axis("off")
for a in axes[-1, :]:
    a.set_xlabel("Disease progression score (CPS)", fontsize=9, color=MUTED)
for a in axes[:, 0]:
    a.set_ylabel(f"Mean entropy per donor (bits)\nat {TARGET_DEPTH} UMIs per cell", fontsize=9, color=MUTED)
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, fontsize=9)
plt.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(os.path.join(RESULTS_DIR, "entropy_vs_cps_by_cell_type.png"), dpi=150)
plt.show()
""")

md(r"""
## Composition or cell state?

A donor's mean entropy for a cell type can fall for two different reasons:

- **Composition:** the donor has lost some supertypes (sub-kinds of the cell type) that happen to have high entropy, so the average falls even though no individual cell changed.
- **Cell state:** cells of the *same* supertype have lower entropy in more affected donors.

Three checks separate these, for each cell type in `FOCUS_TYPES`:

1. **Within-supertype model.** Mean entropy is computed per donor *per supertype* (at least `MIN_CELLS_PER_SUPERTYPE` cells), then one model is fitted with supertype as a term and donor as a random effect (so a donor's several supertypes are not counted as independent people). If the CPS coefficient stays negative here, the effect is not just composition.
2. **Composition-standardized mean.** Each donor's supertype means are re-averaged using the *same* weights for everyone (the cohort-average supertype mix), then the usual donor-level regression is rerun. If a donor lacks a supertype (under the minimum cells), the weights of the supertypes it does have are rescaled to sum to 1.
3. **Supertype table.** Each supertype's entropy next to how its share of the cell type changes with CPS.

"Share" here means the fraction of a donor's cells *of this cell type* that belong to the supertype. It is a relative measure: one supertype shrinking makes the others' shares grow.
""")

code(r"""
FOCUS_TYPES = [ct for ct in ["Sst", "Pvalb"] if ct in results]
MIN_CELLS_PER_SUPERTYPE = 10


def supertype_tables(res):
    # Returns (one row per donor x supertype, donors x supertypes table of cell shares).
    used = res["cells"].dropna(subset=["entropy"])
    used = used[used[D].isin(res["donor"].index)]                  # same donors as the main analysis
    st = used[ST].astype(str)
    g = used.groupby([used[D].astype(str), st])["entropy"].agg(["mean", "size"]).reset_index()
    g.columns = ["donor", "supertype", "mean_entropy", "n_cells"]
    shares = pd.crosstab(used[D].astype(str), st, normalize="index")
    info = donor_frame(res["donor"]).drop(columns="mean_entropy")
    info.index = info.index.astype(str)
    long = g[g["n_cells"] >= MIN_CELLS_PER_SUPERTYPE].join(info, on="donor")
    return long, shares, info


def composition_checks(ct, res):
    long, shares, info = supertype_tables(res)
    out = {}

    # 1. Within-supertype model, donor as a random effect
    mm = smf.mixedlm("mean_entropy ~ CPS + C(sex) + C(age_group) + C(supertype)", data=long, groups=long["donor"]).fit(reml=True)
    lo, hi = mm.conf_int().loc["CPS"]
    out["within"] = {"n_donors": long["donor"].nunique(), "n_rows": len(long), "CPS_coef": mm.params["CPS"],
                     "CI95_low": lo, "CI95_high": hi, "p": mm.pvalues["CPS"], "converged": bool(mm.converged),
                     "donor_sd": float(np.sqrt(mm.cov_re.iloc[0, 0])), "residual_sd": float(np.sqrt(mm.scale))}

    # 2. Composition-standardized donor mean: same supertype weights for every donor
    weights = shares.mean()                                        # cohort-average supertype mix
    wide = long.pivot(index="donor", columns="supertype", values="mean_entropy").reindex(columns=weights.index)
    have = wide.notna()
    covered = have.mul(weights, axis=1).sum(axis=1)                # share of the weight this donor has data for
    standardized = wide.fillna(0).mul(weights, axis=1).sum(axis=1) / covered
    frame = info.loc[standardized.index].assign(mean_entropy=standardized)
    out["standardized"] = fit_cps(frame)
    out["coverage"] = covered
    out["standardized_values"] = standardized

    # 3. One row per supertype
    rows = []
    for s in weights.index:
        ent = long[long["supertype"] == s]
        row = {"supertype": s, "mean_share_%": weights[s] * 100,
               "mean_entropy": ent["mean_entropy"].mean(), "donors_with_enough_cells": len(ent)}
        m = smf.ols("share ~ CPS + C(sex) + C(age_group)", data=info.assign(share=shares[s] * 100).dropna()).fit()
        row["share_change_per_CPS_(points)"] = m.params["CPS"]
        row["share_change_relative_%"] = m.params["CPS"] / (weights[s] * 100) * 100
        row["share_change_p"] = m.pvalues["CPS"]
        if len(ent) >= 20:
            e = smf.ols(BASE_MODEL, data=ent).fit()
            row["entropy_CPS_coef_within"] = e.params["CPS"]
            row["entropy_CPS_p_within"] = e.pvalues["CPS"]
        rows.append(row)
    out["supertypes"] = pd.DataFrame(rows).set_index("supertype").sort_values("mean_entropy", ascending=False)
    return out


composition = {ct: composition_checks(ct, results[ct]) for ct in FOCUS_TYPES}

rows = []
for ct in FOCUS_TYPES:
    c = composition[ct]
    main = reg_all.loc[ct]
    rows.append({"cell_type": ct, "model": "main (donor mean, as in step 4)", "n_donors": int(main["n_donors"]),
                 "CPS_coef": main["CPS_coef"], "CI95_low": main["CI95_low"], "CI95_high": main["CI95_high"], "p": main["p"]})
    rows.append({"cell_type": ct, "model": "within supertypes (donor random effect)", **{k: c["within"][k] for k in ["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p"]}})
    rows.append({"cell_type": ct, "model": "composition-standardized donor mean", **{k: c["standardized"][k] for k in ["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p"]}})
composition_table = pd.DataFrame(rows).set_index(["cell_type", "model"])
composition_table.to_csv(os.path.join(RESULTS_DIR, "composition_vs_state.csv"))
print(composition_table.to_string(float_format=lambda v: f"{v:.4f}"))

for ct in FOCUS_TYPES:
    c = composition[ct]
    t = c["supertypes"]
    t.to_csv(os.path.join(RESULTS_DIR, f"supertypes_{ct}.csv"))
    rho, p = spearmanr(t["mean_entropy"], t["share_change_relative_%"])
    neg = t["entropy_CPS_coef_within"].dropna()
    print(f"\n{'=' * 100}\n{ct}: supertypes, highest entropy first"
          f"\n  mixed model converged: {c['within']['converged']} | rows (donor x supertype): {c['within']['n_rows']}"
          f" | donor-to-donor SD {c['within']['donor_sd']:.3f} bits, leftover SD {c['within']['residual_sd']:.3f} bits"
          f"\n  standardization: each donor has data for {c['coverage'].median():.0%} of the supertype weight (median); lowest donor {c['coverage'].min():.0%}"
          f"\n  supertypes whose own entropy falls with CPS: {(neg < 0).sum()} of {len(neg)} that have at least 20 donors"
          f"\n  across supertypes, entropy vs relative change in share: Spearman rho = {rho:.2f} (p = {p:.3f}); "
          f"a NEGATIVE rho would mean the high-entropy supertypes are the ones being lost\n")
    print(t.to_string(float_format=lambda v: f"{v:.3f}"))
""")

code(r"""
fig, axes = plt.subplots(1, len(FOCUS_TYPES), figsize=(6.2 * len(FOCUS_TYPES), 4.6), squeeze=False)
for a, ct in zip(axes[0], FOCUS_TYPES):
    t = composition[ct]["supertypes"]
    a.axhline(0, color=MUTED, linewidth=0.8)
    a.scatter(t["mean_entropy"], t["share_change_relative_%"], s=20 + 12 * t["mean_share_%"], color=BLUE,
              edgecolors="white", linewidths=0.8)
    for s, row in t.iterrows():
        a.annotate(s, (row["mean_entropy"], row["share_change_relative_%"]), xytext=(5, 4), textcoords="offset points",
                   fontsize=7.5, color=INK)
    a.set_title(f"{ct}: are the supertypes that shrink the high-entropy ones?", fontsize=10, color=INK)
    a.set_xlabel(f"Supertype mean entropy (bits, at {TARGET_DEPTH} UMIs)", fontsize=9, color=MUTED)
    a.set_ylabel("Change in share of the cell type from CPS 0 to 1\n(% of the supertype's average share)", fontsize=9, color=MUTED)
    style(a)
fig.text(0.5, 0.005, "Each dot is one supertype; larger dots are more abundant supertypes. Below the line = shrinking with disease progression.",
         ha="center", fontsize=8.5, color=MUTED)
plt.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(os.path.join(RESULTS_DIR, "supertype_entropy_vs_abundance_change.png"), dpi=150)
plt.show()
""")

md(r"""
## Covariate check

The main regression is refitted with extra donor-level covariates that could explain an entropy difference for technical reasons:

- **mean original UMIs per cell** for that donor and cell type (depth before downsampling);
- **PMI** (post-mortem interval, hours between death and tissue preservation), if the file has it;
- **RIN** (RNA integrity number, a tissue-quality score), if the file has it.

If the CPS coefficient barely moves when these are added, they are not what drives the result.
""")

code(r"""
print("PMI column:", COLS["pmi"], "| RIN column:", COLS["rin"] if COLS["rin"] is not None else "not present in these files")
if COLS["pmi"] is not None:
    print("PMI is recorded as groups:", sorted(results[CELL_TYPES[0]]["donor"][COLS["pmi"]].astype(str).unique()))

extra = {"+ mean original UMIs": " + mean_umis_thousands"}
both = " + mean_umis_thousands"
if COLS["pmi"] is not None:
    extra["+ PMI"] = " + C(pmi_group)"
    both += " + C(pmi_group)"
if COLS["rin"] is not None:
    extra["+ RIN"] = " + rin"
    both += " + rin"
if len(extra) > 1:
    extra["+ all of these"] = both

rows = []
for ct in CELL_TYPES:
    frame = donor_frame(results[ct]["donor"])
    for label, terms in {"main model": "", **extra}.items():
        rows.append({"cell_type": ct, "model": label, **fit_cps(frame, BASE_MODEL + terms)})
covariate_table = pd.DataFrame(rows).set_index(["cell_type", "model"])[["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p"]]
covariate_table.to_csv(os.path.join(RESULTS_DIR, "covariate_check.csv"))
print()
print(covariate_table.to_string(float_format=lambda v: f"{v:.4f}"))
""")

md(r"""
## Robustness: a different random seed and a different depth

Downsampling is random, and the target depth is a choice. A real effect should survive changing both. The cell types in `FOCUS_TYPES` are rerun from the raw counts with a different `SEED`, and at a deeper `TARGET_DEPTH` (which drops more cells). These reruns are saved under `results/robustness/` and do not replace the main tables.
""")

code(r"""
ROBUSTNESS_RUNS = [
    (f"seed {SEED + 1}, depth {TARGET_DEPTH}", {"seed": SEED + 1, "target_depth": TARGET_DEPTH}),
    (f"seed {SEED}, depth 5000",               {"seed": SEED,     "target_depth": 5000}),
]

rows = []
for ct in FOCUS_TYPES:
    main = results[ct]
    rows.append({"cell_type": ct, "run": f"main: seed {SEED}, depth {TARGET_DEPTH}",
                 "fraction_cells_kept": main["summary"]["fraction_kept_at_depth"], **fit_cps(donor_frame(main["donor"])),
                 "donor_means_r_vs_main": 1.0})
    for label, kw in ROBUSTNESS_RUNS:
        print("-" * 100)
        print(ct, "|", label)
        sub = f"seed{kw['seed']}_depth{kw['target_depth']}"
        r = process_cell_type(ct, verbose=False, out_dir=os.path.join(RESULTS_DIR, "robustness", sub), **kw)
        common = r["donor"].index.intersection(main["donor"].index)
        rows.append({"cell_type": ct, "run": label, "fraction_cells_kept": r["summary"]["fraction_kept_at_depth"],
                     **fit_cps(donor_frame(r["donor"])),
                     "donor_means_r_vs_main": np.corrcoef(r["donor"].loc[common, "mean_entropy"], main["donor"].loc[common, "mean_entropy"])[0, 1]})
        del r
robustness_table = pd.DataFrame(rows).set_index(["cell_type", "run"])
robustness_table.to_csv(os.path.join(RESULTS_DIR, "robustness.csv"))
print()
print(robustness_table.to_string(float_format=lambda v: f"{v:.4f}"))
""")

md(r"""
## Donor pathology profile

Every clinical and pathology field the file holds for the lowest-CPS donor, next to how the other donors are distributed. Only fields that differ between donors are listed. These files carry a limited set of fields; details such as cause of death are not included in them.
""")

code(r"""
info = results[CHECK_TYPE]["donor_info"]
info = info.loc[:, info.nunique(dropna=False) > 1]                 # fields that differ between donors
skip = [c for c in info.columns if "ontology" in c.lower() or c == "observation_joinid"]
info = info.drop(columns=skip)
others = info.drop(index=OUTLIER_DONOR)

rows = []
for c in info.columns:
    v = info.loc[OUTLIER_DONOR, c]
    if pd.api.types.is_numeric_dtype(info[c]) and info[c].nunique() > 10:
        cohort = f"median {others[c].median():.3g}, range {others[c].min():.3g} to {others[c].max():.3g}"
        same = f"rank {int(info[c].rank(method='min').loc[OUTLIER_DONOR])} of {len(info)} (1 = lowest)"
        v = f"{v:.3g}"
    else:
        counts = others[c].astype(str).value_counts()
        cohort = "; ".join(f"{k}: {n}" for k, n in counts.items())
        same = f"{int(counts.get(str(v), 0))} of {len(others)} other donors share this value"
    rows.append({"field": c, OUTLIER_DONOR: v, "how this donor compares": same, "other donors": cohort})
profile = pd.DataFrame(rows).set_index("field")
profile.to_csv(os.path.join(RESULTS_DIR, f"donor_profile_{OUTLIER_DONOR}.csv"))
with pd.option_context("display.max_colwidth", None, "display.width", 250):
    print(profile.to_string())
""")

md(r"""
## Biology or quality artifact?

The Sst entropy decrease could be real biology, or it could come from tissue or library quality differing with disease stage. This section runs five checks. Every test in it is collected into one table at the end and corrected together with Benjamini-Hochberg.

### Which genes gain or lose share of reads?

Entropy falls when reads become concentrated in fewer genes. For each donor, this computes the share of the donor's downsampled Sst reads that came from each gene, then runs the usual donor-level regression (`share ~ CPS + sex + age`) for every gene with enough reads to measure. Shares are shown as **reads per 10,000**.

Three groups of genes are reported separately because they are classic quality signals: **MALAT1** (a nuclear RNA that dominates low-quality nuclei), **mitochondrial genes** (`MT-`, a sign of damaged cells or contaminating RNA) and **ribosomal protein genes** (`RPL`/`RPS`).
""")

code(r"""
from scipy import stats
import patsy

MIN_GENE_SHARE = 1e-5        # genes below this average share (0.1 reads per 10,000) are too sparse to test
phase_tests = []             # every test in this section, for the joint correction at the end


def record(test, estimate, p, units, n_donors):
    phase_tests.append({"test": test, "estimate": estimate, "units": units, "n_donors": n_donors, "p": p})


def gene_groups(names):
    names = pd.Series(names)
    return {
        "MALAT1": (names == "MALAT1").values,
        "mitochondrial (MT-)": names.str.startswith("MT-").values,
        "ribosomal (RPL/RPS)": names.str.fullmatch(r"RP[LS]\d+(A|X|Y\d|L\d?|AL)?|RPLP[0-2]|RPSA").values,
    }


def str_index(frame):
    frame = frame.copy()
    frame.index = frame.index.astype(str)
    return frame


def gene_screen(share, frame):
    # The same regression for every gene at once: share ~ CPS + sex + age. Returns the CPS coefficient and p per gene.
    X = patsy.dmatrix("CPS + C(sex) + C(age_group)", frame, return_type="dataframe")
    j = list(X.columns).index("CPS")
    Xv, Y = X.values, share.values
    n, k = Xv.shape
    XtX_inv = np.linalg.inv(Xv.T @ Xv)
    B = XtX_inv @ Xv.T @ Y
    resid = Y - Xv @ B
    se = np.sqrt((resid ** 2).sum(axis=0) / (n - k) * XtX_inv[j, j])
    t = B[j] / se
    return B[j], 2 * stats.t.sf(np.abs(t), n - k)


GENE_TYPE = GENE_SHARE_TYPES[0]
g_res = results[GENE_TYPE]
g_names = g_res["gene_names"]
g_frame = str_index(donor_frame(g_res["donor"])).dropna()
g_share = g_res["gene_share"].loc[g_frame.index] * 1e4              # reads per 10,000, donors x genes

tested = g_share.columns[(g_share.mean() >= MIN_GENE_SHARE * 1e4).values]
coef, p = gene_screen(g_share[tested], g_frame)
genes = pd.DataFrame({
    "gene": g_names[tested],
    "mean_reads_per_10k": g_share[tested].mean().values,
    "change_per_CPS": coef,                                         # reads per 10,000, going from CPS 0 to 1
    "relative_change_%": coef / g_share[tested].mean().values * 100,
    "p": p,
})
genes["p_BH_across_genes"] = multipletests(genes["p"], method="fdr_bh")[1]
genes = genes.sort_values("change_per_CPS")
genes.to_csv(os.path.join(RESULTS_DIR, f"gene_drivers_{GENE_TYPE}.csv"), index=False)
sig = genes["p_BH_across_genes"] < 0.05
print(f"{GENE_TYPE}: {len(genes)} genes tested across {len(g_frame)} donors; "
      f"{int((sig & (genes['change_per_CPS'] < 0)).sum())} lose share and {int((sig & (genes['change_per_CPS'] > 0)).sum())} gain share with CPS (BH < 0.05 across genes)")
print(f"Net share moved by the significant genes: losers {genes.loc[sig & (genes['change_per_CPS'] < 0), 'change_per_CPS'].sum():.0f}, "
      f"gainers {genes.loc[sig & (genes['change_per_CPS'] > 0), 'change_per_CPS'].sum():+.0f} reads per 10,000")
fmt = {"mean_reads_per_10k": "{:.2f}".format, "change_per_CPS": "{:+.2f}".format, "relative_change_%": "{:+.0f}".format,
       "p": "{:.1e}".format, "p_BH_across_genes": "{:.1e}".format}
print(f"\nTop 30 genes GAINING share of reads with CPS (largest change first):")
print(genes.iloc[::-1].head(30).to_string(index=False, formatters=fmt))
print(f"\nTop 30 genes LOSING share of reads with CPS (largest change first):")
print(genes.head(30).to_string(index=False, formatters=fmt))

# The three quality-signal gene groups
groups = gene_groups(g_names)
rows = []
for label, mask in groups.items():
    y = g_res["gene_share"].loc[g_frame.index, np.flatnonzero(mask)].sum(axis=1) * 100      # % of reads
    for model, terms in [("main", ""), ("depth-adjusted", " + mean_umis_thousands")]:
        fit = fit_cps(g_frame.assign(mean_entropy=y), BASE_MODEL + terms)
        rows.append({"gene group": label, "genes": int(mask.sum()), "mean % of reads": y.mean(), "model": model,
                     "change in % of reads per CPS": fit["CPS_coef"], "CI95_low": fit["CI95_low"], "CI95_high": fit["CI95_high"], "p": fit["p"]})
        record(f"{GENE_TYPE} MTG: {label} share of reads vs CPS ({model})", fit["CPS_coef"], fit["p"], "% of reads per CPS", fit["n_donors"])
group_table = pd.DataFrame(rows).set_index(["gene group", "model"])
group_table.to_csv(os.path.join(RESULTS_DIR, f"quality_gene_groups_{GENE_TYPE}.csv"))
print("\nQuality-signal gene groups (share of downsampled reads):")
print(group_table.to_string(float_format=lambda v: f"{v:.4f}"))
""")

md(r"""
### Does the effect survive without those genes?

Entropy is recomputed with MALAT1, mitochondrial and ribosomal genes removed. To keep the equal-depth rule, the genes are removed **first**; a cell then needs at least `TARGET_DEPTH` reads among the remaining genes and is downsampled to exactly that number. The "depth-adjusted" model adds each donor's mean original UMIs per cell (counted over all genes).
""")

code(r"""
def main_and_depth_adjusted(res, label, rows):
    frame = donor_frame(res["donor"])
    for model, terms in [("main", ""), ("depth-adjusted", " + mean_umis_thousands")]:
        fit = fit_cps(frame, BASE_MODEL + terms)
        rows.append({"analysis": label, "model": model, **fit})
        yield model, fit


excluded = np.any(list(groups.values()), axis=0)
print(f"Excluding {int(excluded.sum())} genes: " + ", ".join(f"{k} ({int(v.sum())})" for k, v in groups.items()))
res_excl = process_cell_type(GENE_TYPE, verbose=False, exclude_genes=excluded,
                             out_dir=os.path.join(RESULTS_DIR, "excluding_MALAT1_MT_ribosomal"))

rows = []
for model, fit in main_and_depth_adjusted(g_res, f"{GENE_TYPE} MTG, all genes (as before)", rows):
    pass
for model, fit in main_and_depth_adjusted(res_excl, f"{GENE_TYPE} MTG, excluding MALAT1 / MT- / ribosomal", rows):
    record(f"{GENE_TYPE} MTG: entropy excluding MALAT1/MT/ribosomal vs CPS ({model})", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])
exclusion_table = pd.DataFrame(rows).set_index(["analysis", "model"])
exclusion_table.to_csv(os.path.join(RESULTS_DIR, "entropy_excluding_quality_genes.csv"))
print()
print(exclusion_table.to_string(float_format=lambda v: f"{v:.4f}"))
""")

md(r"""
### Depth, handled within donors

Two things are reported:

1. **Donor-level correlations** between mean original UMIs per cell, CPS and entropy. If depth falls with CPS and entropy falls with depth, depth could be carrying the effect.
2. **A cell-level model.** Every cell is a row: `entropy ~ CPS + sex + age + log10(that cell's original UMIs)`, with donor as a random effect. The depth term is now estimated from cells *within* the same donor, where disease stage is constant, so it cannot absorb a real between-donor disease effect the way the donor-average depth covariate can. The donor random effect keeps the donor as the unit for judging CPS: cells from one person are not treated as independent evidence.

The fraction of mitochondrial reads and a doublet score are added as extra per-cell covariates when the file has them. **Negative controls:** the same models are fitted to cell types that showed no effect, to confirm the adjustment does not create one.
""")

code(r"""
def cell_level_model(res, extra_terms=""):
    # Mixed model with one row per cell and a random intercept per donor.
    cols = res["cols"]
    used = res["cells"].dropna(subset=["entropy"])
    used = used[used[cols["donor"]].isin(res["donor"].index)]
    df = pd.DataFrame({
        "entropy": used["entropy"].values,
        "donor": used[cols["donor"]].astype(str).values,
        "CPS": pd.to_numeric(used[cols["cps"]], errors="coerce").values,
        "sex": used[cols["sex"]].astype(str).values,
        "age_group": used[cols["age"]].astype(str).values,
        "log10_umis": np.log10(used["total_umis"].values),
    })
    if cols["mito"] is not None:
        df["fraction_mito"] = used[cols["mito"]].astype(float).values
    if cols["doublet"] is not None:
        df["doublet_score"] = used[cols["doublet"]].astype(float).values
    df = df.dropna()
    mm = smf.mixedlm("entropy ~ CPS + C(sex) + C(age_group) + log10_umis" + extra_terms, data=df, groups=df["donor"]).fit(reml=True)
    lo, hi = mm.conf_int().loc["CPS"]
    return {"n_donors": df["donor"].nunique(), "n_cells": len(df), "CPS_coef": mm.params["CPS"], "CI95_low": lo, "CI95_high": hi,
            "p": mm.pvalues["CPS"], "log10_umis_coef": mm.params["log10_umis"], "converged": bool(mm.converged)}


# 1. Donor-level correlations
d = donor_frame(g_res["donor"]).dropna()
print(f"{GENE_TYPE} MTG, donor level ({len(d)} donors):")
for a, b, label in [("mean_umis_thousands", "CPS", "mean original UMIs vs CPS"),
                    ("mean_umis_thousands", "mean_entropy", "mean original UMIs vs mean entropy")]:
    rho, p_s = spearmanr(d[a], d[b])
    r, p_r = stats.pearsonr(d[a], d[b])
    print(f"  {label}: Spearman rho = {rho:+.2f} (p = {p_s:.2g}); Pearson r = {r:+.2f} (p = {p_r:.2g})")
    record(f"{GENE_TYPE} MTG: donor-level correlation, {label}", rho, p_s, "Spearman rho", len(d))

# 2. Cell-level models
CELL_QC_TERMS = "".join(f" + {name}" for name, key in [("fraction_mito", "mito"), ("doublet_score", "doublet")] if COLS[key] is not None)
print("\nPer-cell quality columns: mitochondrial fraction =", COLS["mito"], "| doublet score =",
      COLS["doublet"] if COLS["doublet"] is not None else "not present in these files")

rows = []
fit = cell_level_model(g_res)
rows.append({"cell_type": f"{GENE_TYPE} MTG", "model": "cell-level: + log10 UMIs of the cell", **fit})
record(f"{GENE_TYPE} MTG: cell-level model, entropy vs CPS (depth within donors)", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])
if CELL_QC_TERMS:
    fit = cell_level_model(g_res, CELL_QC_TERMS)
    rows.append({"cell_type": f"{GENE_TYPE} MTG", "model": "cell-level: + log10 UMIs" + CELL_QC_TERMS.replace("_", " "), **fit})
    record(f"{GENE_TYPE} MTG: cell-level model with per-cell quality covariates, entropy vs CPS", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])

# Negative controls: cell types with no effect in the main analysis
NEGATIVE_CONTROLS = [ct for ct in ["L2/3 IT", "Oligodendrocyte"] if ct in results]
control_rows = []
for ct in NEGATIVE_CONTROLS:
    fit_d = fit_cps(donor_frame(results[ct]["donor"]), BASE_MODEL + " + mean_umis_thousands")
    control_rows.append({"cell_type": f"{ct} MTG", "model": "donor-level: depth-adjusted", **fit_d})
    record(f"{ct} MTG (negative control): donor-level depth-adjusted, entropy vs CPS", fit_d["CPS_coef"], fit_d["p"], "bits per CPS", fit_d["n_donors"])
    fit_c = cell_level_model(results[ct])
    rows.append({"cell_type": f"{ct} MTG", "model": "cell-level: + log10 UMIs of the cell", **fit_c})
    record(f"{ct} MTG (negative control): cell-level model, entropy vs CPS", fit_c["CPS_coef"], fit_c["p"], "bits per CPS", fit_c["n_donors"])

cell_table = pd.DataFrame(rows).set_index(["cell_type", "model"])
cell_table.to_csv(os.path.join(RESULTS_DIR, "cell_level_models.csv"))
print("\nCell-level mixed models (donor random effect):")
print(cell_table.to_string(float_format=lambda v: f"{v:.4f}"))
print("\nNegative controls, donor-level depth-adjusted model:")
print(pd.DataFrame(control_rows).set_index(["cell_type", "model"])[["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p"]].to_string(float_format=lambda v: f"{v:.4f}"))
""")

md(r"""
### Replication in a second brain region

SEA-AD also profiled the dorsolateral prefrontal cortex (DLPFC, area A9) from the same donors. The whole pipeline is run on the DLPFC file for the same cell type, with the same filters and depth.

The DLPFC files do not carry the CPS column, so **each donor's CPS from the MTG files is attached by donor ID**. CPS therefore still measures disease stage as seen in MTG; the question asked is whether the same donors' cells in a second region show the same change.
""")

code(r"""
REPLICATION_REGION = "DLPFC"
cps_by_donor = results[GENE_TYPE]["donor_info"][COLS["cps"]].astype(float)
cps_by_donor.index = cps_by_donor.index.astype(str)

res_rep = process_cell_type(GENE_TYPE, verbose=False, region=REPLICATION_REGION, cps_by_donor=cps_by_donor,
                            out_dir=os.path.join(RESULTS_DIR, f"replication_{REPLICATION_REGION}"))
print()
print(pd.Series(res_rep["summary"]).to_string())

rows = []
for model, fit in main_and_depth_adjusted(g_res, f"{GENE_TYPE} MTG", rows):
    pass
fit = cell_level_model(g_res)
rows.append({"analysis": f"{GENE_TYPE} MTG", "model": "cell-level", **{k: fit[k] for k in ["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p"]}})
for model, fit in main_and_depth_adjusted(res_rep, f"{GENE_TYPE} {REPLICATION_REGION}", rows):
    record(f"{GENE_TYPE} {REPLICATION_REGION} (replication): donor-level {model}, entropy vs CPS", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])
fit = cell_level_model(res_rep)
rows.append({"analysis": f"{GENE_TYPE} {REPLICATION_REGION}", "model": "cell-level", **{k: fit[k] for k in ["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p"]}})
record(f"{GENE_TYPE} {REPLICATION_REGION} (replication): cell-level model, entropy vs CPS", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])

replication_table = pd.DataFrame(rows).set_index(["analysis", "model"])
replication_table.to_csv(os.path.join(RESULTS_DIR, f"replication_{REPLICATION_REGION}.csv"))
print()
print(replication_table.to_string(float_format=lambda v: f"{v:.4f}"))

both = pd.concat([str_index(g_res["donor"])["mean_entropy"].rename("MTG"),
                  str_index(res_rep["donor"])["mean_entropy"].rename(REPLICATION_REGION)], axis=1).dropna()
print(f"\nSame donors, two regions: correlation of donor mean {GENE_TYPE} entropy = {both.corr().iloc[0, 1]:.2f} across {len(both)} donors")
""")

md(r"""
### All tests in this section, corrected together

`p_BH` corrects across every named test above. The per-gene screen has thousands of tests and is corrected among genes in its own table; `p_BH_with_gene_screen` shows what each named test's corrected p-value would be if the gene tests were pooled into the same correction.
""")

code(r"""
tests = pd.DataFrame(phase_tests)
tests["p_BH"] = multipletests(tests["p"], method="fdr_bh")[1]
pooled = multipletests(np.concatenate([tests["p"].values, genes["p"].values]), method="fdr_bh")[1]
tests["p_BH_with_gene_screen"] = pooled[:len(tests)]
tests.to_csv(os.path.join(RESULTS_DIR, "quality_checks_all_tests.csv"), index=False)
with pd.option_context("display.max_colwidth", None, "display.width", 250):
    print(tests.to_string(index=False, formatters={"estimate": "{:+.4f}".format, "p": "{:.2g}".format,
                                                   "p_BH": "{:.2g}".format, "p_BH_with_gene_screen": "{:.2g}".format}))
""")

md(r"""
## Gene length and donor quality

The genes that gain the most share of Sst reads with CPS are long neuronal genes (CNTNAP2, CSMD1, KCNIP4, NPAS3, CADM2). In single-nucleus data that can be a technical axis rather than biology: nuclei hold a lot of unspliced, intron-rich RNA, and long genes have the most intron, so how much nuclear RNA a sample captures shows up as a shift towards long genes. This section asks whether gene length, or donor-level tissue quality, explains the Sst result.

**a. Gene length**

1. **Slope vs length.** Across the Sst genes tested in the gene-driver screen, is a gene's change in read share with CPS related to its length? (Spearman correlation of the relative change with log10 gene length.) Genes are not independent of each other (they share the same donors), so this p-value is optimistic; the decile table matters more than the p-value.
2. **Long-gene read share.** For each donor: the average share of a cell's original reads that come from the longest 10% of genes. Tested for a change with CPS, then added as a covariate to the main model.
3. **Entropy within gene-length quartiles.** The Sst genes are split into four length quartiles (cut-offs set so each quartile holds a quarter of the genes tested in the screen; every other gene is placed by the same cut-offs). Entropy is recomputed using only one quartile's genes at a time, with the equal-depth rule kept: genes outside the quartile are removed first, a cell needs at least `Q_DEPTH` reads in the quartile, and is downsampled to exactly `Q_DEPTH`. **One depth is used for all four quartiles**: the deepest multiple of 50 that keeps at least `QUARTILE_MIN_KEPT` (85%) of Sst cells in every quartile. If the effect were a long-gene artifact, it should sit in the longest quartile and fade in the shorter ones.

**b. Donor quality**, from the Allen Institute's SEA-AD donor table, joined by donor ID: exact age at death, exact PMI (hours), RIN (RNA integrity number) and brain pH. Exact age *replaces* the age groups (it is not added next to them); exact PMI replaces the PMI groups used in the earlier covariate check. Each is added to the main model on its own, then all together with the long-gene share.

Every Sst test in this section is corrected together with Benjamini-Hochberg. Pvalb, L2/3 IT and Oligodendrocyte get the same long-gene and donor-quality models, corrected separately among themselves; L2/3 IT and Oligodendrocyte are negative controls (no effect in the main analysis).
""")

code(r"""
# ---- Donor quality table (Allen Institute SEA-AD donor metadata) ----
meta_path = download_file(DONOR_METADATA_URL, "sea-ad_cohort_donor_metadata.xlsx")
donor_meta = pd.read_excel(meta_path)
donor_meta.index = donor_meta["Donor ID"].astype(str).str.strip()


def find_meta(keyword):
    # Column whose name is exactly the keyword, else the first that contains it (case-insensitive)
    exact = [c for c in donor_meta.columns if c.strip().lower() == keyword]
    return exact[0] if exact else next((c for c in donor_meta.columns if keyword in c.lower()), None)


META_COLS = {"age_years": find_meta("age at death"), "pmi_hours": find_meta("pmi"), "rin": find_meta("rin"), "brain_ph": find_meta("brain ph")}
print("Columns used from the donor table:", META_COLS)

quality = pd.DataFrame(index=donor_meta.index)
age_raw = donor_meta[META_COLS["age_years"]].astype(str).str.strip()
AGE_CAPPED = bool(age_raw.str.contains(r"\+").any())
quality["age_years"] = pd.to_numeric(age_raw.str.replace("+", "", regex=False), errors="coerce")   # "90+" would become 90
for k in ["pmi_hours", "rin", "brain_ph"]:
    quality[k] = pd.to_numeric(donor_meta[META_COLS[k]], errors="coerce") if META_COLS[k] is not None else np.nan
QUALITY_VARS = [k for k in quality.columns if quality[k].notna().any()]
print("Age capped at 90+ in the table:", AGE_CAPPED)

sst_donors = str_index(results[GENE_TYPE]["donor"])
in_both = sst_donors.index.intersection(quality.index)
print(f"{GENE_TYPE} donors in the analysis: {len(sst_donors)} | found in the donor table: {len(in_both)}")
print()
summary_rows = []
for k in QUALITY_VARS:
    v = quality.loc[in_both, k]
    rho, p = spearmanr(v, sst_donors.loc[in_both, COLS["cps"]].astype(float), nan_policy="omit")
    summary_rows.append({"variable": k, "donors with a value": int(v.notna().sum()), "median": v.median(), "min": v.min(), "max": v.max(),
                         "Spearman rho with CPS": rho, "p": p})
quality_summary = pd.DataFrame(summary_rows).set_index("variable")
print(quality_summary.to_string(float_format=lambda v: f"{v:.3g}"))

# Sanity check: the exact ages should sit inside the age groups carried by the files
age_check = pd.crosstab(sst_donors.loc[in_both, COLS["age"]].astype(str), pd.cut(quality.loc[in_both, "age_years"], [0, 77, 80, 85, 90, 95, 200]))
print("\nAge group in the files (rows) against exact age from the donor table (columns):")
print(age_check.to_string())
""")

code(r"""
# ---- a1. Gene CPS slope vs gene length ----
LENGTH_TESTS = []        # every Sst test in this section (one BH family)
CONTROL_TESTS = []       # the same tests in the comparison cell types (corrected separately)


def record_phase(family, test, estimate, p, units, n):
    family.append({"test": test, "estimate": estimate, "units": units, "n": n, "p": p})


gene_pos = np.asarray(tested)[genes.index.values]              # each gene's column position in the count matrix
glen = genes.assign(gene_id=g_res["gene_ids"][gene_pos])
glen["gene_length_bp"] = GENE_LENGTH.reindex(glen["gene_id"]).values
print(f"Genes in the screen: {len(glen):,}; with a GENCODE length: {glen['gene_length_bp'].notna().sum():,}")
glen = glen.dropna(subset=["gene_length_bp"]).copy()
glen["log10_length"] = np.log10(glen["gene_length_bp"])

rho_rel, p_rel = spearmanr(glen["log10_length"], glen["relative_change_%"])
rho_abs, p_abs = spearmanr(glen["log10_length"], glen["change_per_CPS"])
print(f"Relative change in share per CPS vs log10 length: Spearman rho = {rho_rel:+.3f} (p = {p_rel:.2g}, {len(glen):,} genes)")
print(f"Absolute change in share per CPS vs log10 length: Spearman rho = {rho_abs:+.3f} (p = {p_abs:.2g})")
record_phase(LENGTH_TESTS, f"{GENE_TYPE}: gene relative CPS slope vs log10 gene length (genes as units)", rho_rel, p_rel, "Spearman rho", len(glen))
record_phase(LENGTH_TESTS, f"{GENE_TYPE}: gene absolute CPS slope vs log10 gene length (genes as units)", rho_abs, p_abs, "Spearman rho", len(glen))

sig = glen["p_BH_across_genes"] < 0.05
glen["length_decile"] = pd.qcut(glen["log10_length"], 10, labels=False) + 1
by_decile = glen.groupby("length_decile").agg(
    genes=("gene", "size"),
    median_length_kb=("gene_length_bp", lambda x: x.median() / 1000),
    median_relative_change_pct=("relative_change_%", "median"),
    q25_relative_change_pct=("relative_change_%", lambda x: x.quantile(0.25)),
    q75_relative_change_pct=("relative_change_%", lambda x: x.quantile(0.75)),
    pct_significant_gainers=("p_BH_across_genes", lambda x: 100 * ((x < 0.05) & (glen.loc[x.index, "change_per_CPS"] > 0)).mean()),
    pct_significant_losers=("p_BH_across_genes", lambda x: 100 * ((x < 0.05) & (glen.loc[x.index, "change_per_CPS"] < 0)).mean()),
)
print("\nBy gene-length decile (1 = shortest):")
print(by_decile.to_string(float_format=lambda v: f"{v:.1f}"))
print(f"\nMedian length of significant gainers: {glen.loc[sig & (glen['change_per_CPS'] > 0), 'gene_length_bp'].median() / 1000:.0f} kb; "
      f"significant losers: {glen.loc[sig & (glen['change_per_CPS'] < 0), 'gene_length_bp'].median() / 1000:.0f} kb; "
      f"all tested genes: {glen['gene_length_bp'].median() / 1000:.0f} kb")
glen.to_csv(os.path.join(RESULTS_DIR, f"gene_length_vs_cps_{GENE_TYPE}.csv"), index=False)
by_decile.to_csv(os.path.join(RESULTS_DIR, f"gene_length_deciles_{GENE_TYPE}.csv"))
""")

code(r"""
# ---- a2 + b. Long-gene read share and donor quality as covariates ----
def fit_full(frame, formula, term=None):
    # OLS on the donors that have every variable the formula uses; returns the CPS coefficient (and one covariate's).
    y = formula.split("~")[0].strip()
    used_cols = [c for c in frame.columns if re.search(rf"(?<![A-Za-z0-9_]){re.escape(c)}(?![A-Za-z0-9_])", formula)]
    data = frame[used_cols].dropna()
    m = smf.ols(formula, data=data).fit()
    lo, hi = m.conf_int().loc["CPS"]
    sd = data[y].std()
    out = {"n_donors": int(m.nobs), "CPS_coef": m.params["CPS"], "CI95_low": lo, "CI95_high": hi, "p": m.pvalues["CPS"],
           "SD_between_donors": sd, "CPS_coef_in_SDs": m.params["CPS"] / sd}
    if term is not None:
        out["covariate_coef"], out["covariate_p"] = m.params[term], m.pvalues[term]
    return out, data.index


def phase_frame(ct):
    d = str_index(results[ct]["donor"])
    f = str_index(donor_frame(results[ct]["donor"]))
    f["long_share_pct"] = d["mean_share_long_genes"] * 100            # % of a cell's original reads from long genes
    return f.join(quality, how="left")


EXACT_AGE_MODEL = "mean_entropy ~ CPS + C(sex) + age_years"
ALL_TERMS = " + ".join([k for k in ["pmi_hours", "rin", "brain_ph"] if k in QUALITY_VARS] + ["long_share_pct"])
PHASE_MODELS = [
    ("main (as in step 4)", BASE_MODEL, None),
    ("+ long-gene read share", BASE_MODEL + " + long_share_pct", "long_share_pct"),
    ("exact age instead of age groups", EXACT_AGE_MODEL, "age_years"),
    ("+ exact PMI (hours)", BASE_MODEL + " + pmi_hours", "pmi_hours"),
    ("+ RIN", BASE_MODEL + " + rin", "rin"),
    ("+ brain pH", BASE_MODEL + " + brain_ph", "brain_ph"),
    ("all together (exact age)", EXACT_AGE_MODEL + " + " + ALL_TERMS, None),
]
if AGE_CAPPED:
    PHASE_MODELS.append(("all together, age groups instead of exact age (sensitivity)", BASE_MODEL + " + " + ALL_TERMS, None))
PHASE_MODELS = [m for m in PHASE_MODELS if m[2] is None or m[2] == "long_share_pct" or m[2] in QUALITY_VARS]

LONG_TYPES = [ct for ct in LONG_GENE_TYPES if ct in results]
rows, share_rows = [], []
for ct in LONG_TYPES:
    frame = phase_frame(ct)
    family = LENGTH_TESTS if ct == GENE_TYPE else CONTROL_TESTS
    # Does the long-gene share itself change with CPS?
    fit, _ = fit_full(frame, "long_share_pct ~ CPS + C(sex) + C(age_group)")
    share_rows.append({"cell_type": ct, "mean long-gene share (%)": frame["long_share_pct"].mean(),
                       "change per CPS (points)": fit["CPS_coef"], "CI95_low": fit["CI95_low"], "CI95_high": fit["CI95_high"], "p": fit["p"],
                       "Spearman rho with mean entropy": spearmanr(frame["long_share_pct"], frame["mean_entropy"])[0]})
    record_phase(family, f"{ct}: long-gene read share vs CPS", fit["CPS_coef"], fit["p"], "% of reads per CPS", fit["n_donors"])
    main_coef = None
    for label, formula, term in PHASE_MODELS:
        fit, idx = fit_full(frame, formula, term)
        same, _ = fit_full(frame.loc[idx], BASE_MODEL)
        if main_coef is None:
            main_coef = fit["CPS_coef"]
        rows.append({"cell_type": ct, "model": label, **fit, "main_model_same_donors_CPS_coef": same["CPS_coef"],
                     "change_vs_main_%": (fit["CPS_coef"] / main_coef - 1) * 100})
        if label != "main (as in step 4)":
            record_phase(family, f"{ct}: entropy vs CPS, {label}", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])

long_share_table = pd.DataFrame(share_rows).set_index("cell_type")
covariate_phase_table = pd.DataFrame(rows).set_index(["cell_type", "model"])
long_share_table.to_csv(os.path.join(RESULTS_DIR, "long_gene_share_vs_cps.csv"))
covariate_phase_table.to_csv(os.path.join(RESULTS_DIR, "donor_quality_and_long_gene_models.csv"))
print(f"Long-gene share of reads (longest {LONG_GENE_FRACTION:.0%} of genes):")
print(long_share_table.to_string(float_format=lambda v: f"{v:.4f}"))
show = ["n_donors", "CPS_coef", "CI95_low", "CI95_high", "p", "change_vs_main_%", "covariate_coef", "covariate_p", "main_model_same_donors_CPS_coef"]
with pd.option_context("display.width", 250):
    print("\nCPS coefficient with each covariate (covariate_coef = the added covariate's own coefficient):")
    print(covariate_phase_table[show].to_string(float_format=lambda v: f"{v:.4f}"))
""")

code(r"""
# ---- a3. Entropy within gene-length quartiles (Sst) ----
Q_NAMES = ["Q1_shortest", "Q2", "Q3", "Q4_longest"]
cuts = glen["gene_length_bp"].quantile([0.25, 0.5, 0.75]).values         # quartiles of the genes tested in the screen
all_len = GENE_LENGTH.reindex(g_res["gene_ids"]).values
q_of_gene = np.full(len(all_len), -1)
has_len = ~np.isnan(all_len)
q_of_gene[has_len] = np.searchsorted(cuts, all_len[has_len], side="right")
q_sets = {q: set(g_res["gene_ids"][q_of_gene == i]) for i, q in enumerate(Q_NAMES)}
print("Length cut-offs (kb):", ", ".join(f"{c / 1000:.1f}" for c in cuts))
print("Genes per quartile, all genes with a length:", {q: int((q_of_gene == i).sum()) for i, q in enumerate(Q_NAMES)},
      "| genes without a length (not used):", int((~has_len).sum()))

# One pass to count every cell's original reads in each quartile, then choose one depth for all four
tot = process_cell_type(GENE_TYPE, verbose=False, count_gene_sets=q_sets, save=False)
tc = tot["cells"]
quantiles = {q: tc[f"umis_{q}"].quantile(1 - QUARTILE_MIN_KEPT) for q in Q_NAMES}
Q_DEPTH = int(np.floor(min(quantiles.values()) / 50) * 50)
print(f"\nCells (after reference, assay and supertype filters): {len(tc):,}")
for q in Q_NAMES:
    print(f"  {q}: median {tc[f'umis_{q}'].median():,.0f} reads per cell ({(tc[f'umis_{q}'] / tc['total_umis']).mean():.1%} of reads); "
          f"{1 - QUARTILE_MIN_KEPT:.0%} of cells have fewer than {quantiles[q]:,.0f}")
print(f"Q_DEPTH = {Q_DEPTH} reads per cell in every quartile")
del tot

rows = []
q_results = {}
for i, q in enumerate(Q_NAMES):
    print("-" * 100)
    print(q)
    r = process_cell_type(GENE_TYPE, verbose=False, exclude_genes=(q_of_gene != i), target_depth=Q_DEPTH,
                          out_dir=os.path.join(RESULTS_DIR, "gene_length_quartiles", q))
    q_results[q] = r
    kept = int(r["cells"]["entropy"].notna().sum())
    assert kept / len(r["cells"]) >= QUARTILE_MIN_KEPT, f"{q} keeps under {QUARTILE_MIN_KEPT:.0%} of cells"
    fit = fit_cps(donor_frame(r["donor"]))
    rows.append({"quartile": q, "length_range_kb": (f"< {cuts[0] / 1000:.1f}" if i == 0 else f">= {cuts[-1] / 1000:.1f}" if i == 3
                                                    else f"{cuts[i - 1] / 1000:.1f} to {cuts[i] / 1000:.1f}"),
                 "depth": Q_DEPTH, "cells": len(r["cells"]), "cells_kept": kept, "pct_cells_kept": 100 * kept / len(r["cells"]),
                 "mean_entropy": r["donor"]["mean_entropy"].mean(), **fit})
    record_phase(LENGTH_TESTS, f"{GENE_TYPE}: entropy within gene-length quartile {q} (depth {Q_DEPTH}) vs CPS", fit["CPS_coef"], fit["p"], "bits per CPS", fit["n_donors"])
quartile_table = pd.DataFrame(rows).set_index("quartile")
quartile_table.to_csv(os.path.join(RESULTS_DIR, f"gene_length_quartiles_{GENE_TYPE}.csv"))
print()
print(quartile_table.to_string(float_format=lambda v: f"{v:.4f}"))
""")

md(r"""
### All tests in this section, corrected together

`p_BH` for Sst corrects across every Sst test in this section. The comparison cell types are corrected among themselves (`p_BH_within_controls`).
""")

code(r"""
length_tests = pd.DataFrame(LENGTH_TESTS)
length_tests["p_BH"] = multipletests(length_tests["p"], method="fdr_bh")[1]
length_tests.to_csv(os.path.join(RESULTS_DIR, "length_and_quality_tests_Sst.csv"), index=False)
control_tests = pd.DataFrame(CONTROL_TESTS)
if len(control_tests):
    control_tests["p_BH_within_controls"] = multipletests(control_tests["p"], method="fdr_bh")[1]
    control_tests.to_csv(os.path.join(RESULTS_DIR, "length_and_quality_tests_controls.csv"), index=False)
fmt = {"estimate": "{:+.4f}".format, "p": "{:.2g}".format, "p_BH": "{:.2g}".format, "p_BH_within_controls": "{:.2g}".format}
with pd.option_context("display.max_colwidth", None, "display.width", 250):
    print(f"{GENE_TYPE} ({len(length_tests)} tests, one BH family):")
    print(length_tests.to_string(index=False, formatters=fmt))
    if len(control_tests):
        print(f"\nComparison cell types ({len(control_tests)} tests):")
        print(control_tests.to_string(index=False, formatters=fmt))
""")

code(r"""
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1, 1.25]})

# Left: change in read share with CPS, by gene-length decile
x = by_decile["median_length_kb"]
a1.axhline(0, color=MUTED, linewidth=0.8)
a1.fill_between(x, by_decile["q25_relative_change_pct"], by_decile["q75_relative_change_pct"], color=BLUE, alpha=0.15, linewidth=0)
a1.plot(x, by_decile["median_relative_change_pct"], color=BLUE, linewidth=2, marker="o", markersize=6, markeredgecolor="white")
a1.set_xscale("log")
a1.set_xlabel("Gene length (kb, median of each decile; log scale)", fontsize=9, color=MUTED)
a1.set_ylabel("Change in the gene's share of reads, CPS 0 to 1\n(% of its average share)", fontsize=9, color=MUTED)
a1.set_title(f"{GENE_TYPE}: longer genes gain share with CPS? (rho = {rho_rel:+.2f})\nline = median, band = middle 50% of genes",
             fontsize=10, color=INK)
style(a1)

# Right: the Sst CPS coefficient under every model in this section, in between-donor SDs
sst_rows = covariate_phase_table.loc[GENE_TYPE]
labels = list(sst_rows.index) + [f"entropy within {q} only" for q in Q_NAMES]
est = list(sst_rows["CPS_coef_in_SDs"]) + list(quartile_table["CPS_coef_in_SDs"])
lo = list(sst_rows["CI95_low"] / sst_rows["SD_between_donors"]) + list(quartile_table["CI95_low"] / quartile_table["SD_between_donors"])
hi = list(sst_rows["CI95_high"] / sst_rows["SD_between_donors"]) + list(quartile_table["CI95_high"] / quartile_table["SD_between_donors"])
yy = np.arange(len(labels))[::-1]
a2.axvline(0, color=MUTED, linewidth=0.8)
a2.axvline(est[0], color=MUTED, linewidth=0.8, linestyle="--")
a2.hlines(yy, lo, hi, color=BLUE, linewidth=2)
a2.scatter(est, yy, s=46, color=BLUE, edgecolors="white", linewidths=1, zorder=3)
a2.set_yticks(yy)
a2.set_yticklabels(labels, fontsize=8.5, color=INK)
a2.set_xlabel("CPS coefficient in between-donor SDs (95% CI); dashed = main model", fontsize=9, color=MUTED)
a2.set_title(f"{GENE_TYPE}: does the entropy decrease survive?", fontsize=10, color=INK)
style(a2)
plt.tight_layout()
fig.savefig(os.path.join(RESULTS_DIR, "gene_length_and_donor_quality_Sst.png"), dpi=150)
plt.show()
""")

md(r"""
## What comes next

- **Step 5: vulnerability.** Compare which cell types show the earliest entropy change with the ones SEA-AD reported as lost earliest (Sst interneurons and certain L2/3 IT neurons). A single slope across the whole CPS range does not say *when* a change starts; that needs a model that looks at early and late CPS separately.

**Citing the data:** Gabitto, Travaglini et al., *Nature Neuroscience* 2024, "Integrated multimodal cell atlas of Alzheimer's disease", plus the SEA-AD dataset itself (see the Allen Institute citation policy).
""")

if len(sys.argv) > 2:   # test builds only: restrict the cell types
    full = 'CELL_TYPES = ["Microglia", "Astrocyte", "Oligodendrocyte", "OPC", "Sst", "Pvalb", "Vip", "L2/3 IT"]'
    for c in cells:
        if full in c.source:
            c.source = c.source.replace(full, "CELL_TYPES = " + sys.argv[2])

nb = nbf.v4.new_notebook(cells=cells)
nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
nbf.write(nb, sys.argv[1])
print("wrote", sys.argv[1], "with", len(cells), "cells")
