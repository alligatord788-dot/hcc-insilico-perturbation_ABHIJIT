"""
CellOracle Phase 3b — NCL KO (T/NK), NDRG1 KO (hepatocyte), SDC1+SDC4 KO (stellate).
Completes roadmap T12, T13 (T7 CO portion).

Note: NDRG1, NCL, SDC1, SDC4 are non-TF genes. They will be silently skipped by
simulate_shift if not present as TF regulators in the hg19 base GRN (expected for
all four — this run formally documents the negative result).

docker run \
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \
  -v c:/KSBS/Geneformer/results/celloracle:/work/results \
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \
  celloracle:local python /work/scripts/run_celloracle_phase3b.py
"""

import os, logging, pickle
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("co_phase3b")

DATA = "/work/data"
OUT  = "/work/results"
os.makedirs(OUT, exist_ok=True)

CLUSTER_COL = "seurat_clusters"
EMBED_COL   = "X_umap_harmony"

REQUIRED_GENES = [
    "HIF1A", "CEBPA", "RELA", "CD44", "PLAUR", "SPP1", "PLAU",
    "MDK", "NDRG1", "NCL", "RFXAP", "NFKB1", "SDC1", "SDC4", "RELB",
]


def load_base_grn():
    log.info("Loading human promoter base GRN (hg19)...")
    return co.data.load_human_promoter_base_GRN()


def back_convert_to_raw(adata):
    import scipy.sparse as splib
    n_counts = adata.obs["nCount_RNA"].values.astype(float)
    X = adata.X.toarray() if splib.issparse(adata.X) else np.array(adata.X, dtype=float)
    raw = np.round(np.expm1(X) * (n_counts[:, None] / 10_000)).astype(np.float32)
    adata.X = splib.csr_matrix(raw)


def prepare_adata(fname, subsample=None, n_top_genes=2000):
    path = f"{DATA}/{fname}"
    log.info(f"Loading {fname} ...")
    adata = sc.read_h5ad(path)

    if subsample and adata.n_obs > subsample:
        log.info(f"  Subsampling {adata.n_obs} → {subsample} cells...")
        sc.pp.subsample(adata, n_obs=subsample, random_state=42)

    log.info(f"  Selecting {n_top_genes} HVGs ...")
    sc.pp.highly_variable_genes(
        adata, n_top_genes=n_top_genes, flavor="seurat",
        batch_key="condition" if "condition" in adata.obs.columns else None,
    )
    forced = [g for g in REQUIRED_GENES if g in adata.var_names]
    adata.var.loc[forced, "highly_variable"] = True
    adata = adata[:, adata.var["highly_variable"]].copy()
    log.info(f"  HVG subset: {adata.shape[1]} genes (incl. {len(forced)} forced)")

    back_convert_to_raw(adata)

    if "X_harmony" in adata.obsm:
        log.info(f"  Computing neighbors on X_harmony ...")
        sc.pp.neighbors(adata, use_rep="X_harmony", n_neighbors=15, random_state=42)
    else:
        log.warning("  X_harmony not found — running PCA and using X_pca for neighbors")
        import scipy.sparse as sp_tmp
        X_log = adata.X.toarray() if sp_tmp.issparse(adata.X) else np.array(adata.X)
        row_sums = X_log.sum(axis=1, keepdims=True)
        row_sums[row_sums == 0] = 1
        X_norm = np.log1p(X_log / row_sums * 1e4)
        adata.obsm["X_for_pca"] = X_norm
        sc.tl.pca(adata, n_comps=50, use_highly_variable=False)
        sc.pp.neighbors(adata, use_rep="X_pca", n_neighbors=15, random_state=42)
        adata.obsm["X_umap_harmony"] = adata.obsm["X_pca"][:, :2]
    return adata


def build_oracle(adata, base_grn):
    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(
        adata,
        cluster_column_name=CLUSTER_COL,
        embedding_name=EMBED_COL,
    )
    oracle.import_TF_data(TF_info_matrix=base_grn)
    log.info("  Performing PCA ...")
    oracle.perform_PCA()
    log.info("  kNN imputation ...")
    oracle.knn_imputation(n_pca_dims=50, k=50, balanced=True, b_sight=100, b_maxl=50, n_jobs=4)
    log.info("  Fitting GRN ...")
    oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=False)
    return oracle


def run_single(oracle, gene, expr_val, out_dir):
    done_flag = f"{out_dir}/{gene}.done"
    if os.path.exists(done_flag):
        log.info(f"  Already done: {gene}")
        return
    log.info(f"  Simulating {gene} → {expr_val} ...")
    try:
        oracle.simulate_shift(perturb_condition={gene: expr_val},
                              n_propagation=3, ignore_warning=True)
        oracle.estimate_transition_prob(n_neighbors=40, knn_random=True,
                                        sampled_fraction=0.5)
        oracle.calculate_embedding_shift(sigma_corr=0.05)
        save_results(oracle, gene, out_dir)
        open(done_flag, "w").close()
    except (ValueError, KeyError) as e:
        log.warning(f"  Skipping {gene}: {e}")


def save_results(oracle, tag, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    obs_cols = [CLUSTER_COL]
    if "condition" in oracle.adata.obs.columns:
        obs_cols.append("condition")
    df = oracle.adata.obs[obs_cols].copy()

    if hasattr(oracle, "delta_embedding") and oracle.delta_embedding is not None:
        shifts = np.linalg.norm(oracle.delta_embedding, axis=1)
        df["shift_magnitude"] = shifts
        np.save(f"{out_dir}/{tag}_delta_embedding.npy", oracle.delta_embedding)

    if "shift_magnitude" in df.columns:
        summary = (df.groupby(CLUSTER_COL)["shift_magnitude"]
                     .agg(["mean", "median", "std"]).reset_index())
        summary.to_csv(f"{out_dir}/{tag}_cluster_summary.csv", index=False)
    df.to_csv(f"{out_dir}/{tag}_per_cell.csv", index=False)

    if hasattr(oracle, "transition_prob") and oracle.transition_prob is not None:
        with open(f"{out_dir}/{tag}_oracle.pickle", "wb") as fh:
            pickle.dump({
                "transition_prob": oracle.transition_prob,
                "delta_embedding": oracle.delta_embedding if hasattr(oracle, "delta_embedding") else None,
                "embedding":       oracle.embedding,
            }, fh)
    try:
        fig, ax = plt.subplots(figsize=(6, 5))
        oracle.plot_simulation_flow_on_grid(scale=20, ax=ax, show_background=False)
        ax.set_title(tag)
        fig.savefig(f"{out_dir}/{tag}_flow.png", dpi=100, bbox_inches="tight")
        plt.close(fig)
    except Exception as e:
        log.warning(f"  Plot failed for {tag}: {e}")
    log.info(f"  Saved results for {tag} → {out_dir}")


# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════
base_grn = load_base_grn()


# ── T/NK — NCL KO (T12) ───────────────────────────────────────────────────────
log.info("\n=== T/NK (Phase 3b — NCL KO) ===")
tnk_out = f"{OUT}/tcell_nk"
os.makedirs(tnk_out, exist_ok=True)

tnk = prepare_adata("celloracle_tcell_nk.h5ad", subsample=15000)
tnk_oracle = build_oracle(tnk, base_grn)
run_single(tnk_oracle, "NCL", 0, tnk_out)
del tnk, tnk_oracle


# ── HEPATOCYTE — NDRG1 KO (T7 CO portion) ────────────────────────────────────
log.info("\n=== HEPATOCYTE (Phase 3b — NDRG1 KO) ===")
hepa_out = f"{OUT}/hepatocyte"
os.makedirs(hepa_out, exist_ok=True)

hepa = prepare_adata("celloracle_hepatocyte.h5ad", subsample=15000)
hepa_oracle = build_oracle(hepa, base_grn)
run_single(hepa_oracle, "NDRG1", 0, hepa_out)
del hepa, hepa_oracle


# ── STELLATE — SDC1 + SDC4 KO (T13) ──────────────────────────────────────────
log.info("\n=== STELLATE (Phase 3b — SDC1 + SDC4 KO) ===")
stellate_out = f"{OUT}/stellate"
os.makedirs(stellate_out, exist_ok=True)

stellate = prepare_adata("celloracle_stellate.h5ad", subsample=None)
stellate_oracle = build_oracle(stellate, base_grn)
for gene in ["SDC1", "SDC4"]:
    run_single(stellate_oracle, gene, 0, stellate_out)
del stellate, stellate_oracle


log.info("\n=== CellOracle Phase 3b pipeline complete ===")
