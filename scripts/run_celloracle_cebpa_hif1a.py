"""
CellOracle — CEBPA OE + HIF1A KO combo on hepatocytes.

GF V2 cannot combine OE+KO in a single perturbation call, so this job
is CO-only. Rebuilds the hepatocyte oracle from the same h5ad used in
the HIGH-priority run, then runs the new combo.

Output: results/celloracle/hepatocyte/CEBPA_OE_HIF1A_KO_*

docker run \\
  -v c:/KSBS/Geneformer/data/scRNA\ data/h5ad_exports:/work/data:ro \\
  -v c:/KSBS/Geneformer/results/celloracle:/work/results \\
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \\
  celloracle:local python /work/scripts/run_celloracle_cebpa_hif1a.py
"""

import os, pickle, logging
import numpy as np
import scanpy as sc
import celloracle as co
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("co_cebpa_hif1a")

DATA        = "/work/data"
OUT         = "/work/results"
HEPA_OUT    = f"{OUT}/hepatocyte"
CLUSTER_COL = "seurat_clusters"
EMBED_COL   = "X_umap_harmony"
COMBO_NAME  = "CEBPA_OE_HIF1A_KO"

os.makedirs(HEPA_OUT, exist_ok=True)

done_flag = f"{HEPA_OUT}/{COMBO_NAME}.done"
if os.path.exists(done_flag):
    log.info(f"Already done: {COMBO_NAME}")
    raise SystemExit(0)


def back_convert_to_raw(adata):
    import scipy.sparse as sp_mod
    n_counts = adata.obs["nCount_RNA"].values.astype(float)
    X = adata.X.toarray() if sp_mod.issparse(adata.X) else np.array(adata.X, dtype=float)
    raw = np.round(np.expm1(X) * (n_counts[:, None] / 10_000)).astype(np.float32)
    import scipy.sparse as sp2
    adata.X = sp2.csr_matrix(raw)


def prepare_adata(fname, subsample=15000, n_top_genes=2000):
    REQUIRED_GENES = ["HIF1A", "CEBPA", "RELA", "CD44", "PLAUR", "SPP1", "PLAU",
                      "MDK", "NDRG1", "NCL", "RFXAP", "NFKB1", "SDC1", "SDC4", "RELB"]
    log.info(f"Loading {fname} ...")
    adata = sc.read_h5ad(f"{DATA}/{fname}")
    if subsample and adata.n_obs > subsample:
        log.info(f"  Subsampling {adata.n_obs} → {subsample} cells ...")
        sc.pp.subsample(adata, n_obs=subsample, random_state=42)
    log.info(f"  Selecting {n_top_genes} HVGs ...")
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat",
                                 batch_key="condition" if "condition" in adata.obs.columns else None)
    forced = [g for g in REQUIRED_GENES if g in adata.var_names]
    adata.var.loc[forced, "highly_variable"] = True
    adata = adata[:, adata.var["highly_variable"]].copy()
    back_convert_to_raw(adata)
    sc.pp.neighbors(adata, use_rep="X_harmony", n_neighbors=15, random_state=42)
    return adata


def build_oracle(adata, base_grn):
    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(
        adata,
        cluster_column_name=CLUSTER_COL,
        embedding_name=EMBED_COL,
    )
    oracle.import_TF_data(TF_info_matrix=base_grn)
    log.info("  PCA ...")
    oracle.perform_PCA()
    log.info("  kNN imputation ...")
    oracle.knn_imputation(n_pca_dims=50, k=50, balanced=True, b_sight=100, b_maxl=50, n_jobs=4)
    log.info("  Fitting GRN ...")
    oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=False)
    return oracle


def oe_value(adata, gene):
    if gene not in adata.var_names:
        return 1.5
    import scipy.sparse as sp_mod
    col = adata[:, gene].X
    if sp_mod.issparse(col):
        col = col.toarray().flatten()
    else:
        col = np.asarray(col).flatten()
    vals = col[col > 0]
    return float(np.percentile(vals, 90)) if len(vals) > 0 else 1.5


def save_results(oracle, tag, out_dir):
    obs_cols = [CLUSTER_COL]
    if "condition" in oracle.adata.obs.columns:
        obs_cols.append("condition")
    df = oracle.adata.obs[obs_cols].copy()
    if hasattr(oracle, "delta_embedding") and oracle.delta_embedding is not None:
        shifts = np.linalg.norm(oracle.delta_embedding, axis=1)
        df["shift_magnitude"] = shifts
        np.save(f"{out_dir}/{tag}_delta_embedding.npy", oracle.delta_embedding)
    if "shift_magnitude" in df.columns:
        summary = df.groupby(CLUSTER_COL)["shift_magnitude"].agg(["mean","median","std"]).reset_index()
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
        log.warning(f"  Plot failed: {e}")
    log.info(f"  Saved results: {tag}")


# ── Main ──────────────────────────────────────────────────────────────────────
log.info("Loading base GRN ...")
base_grn = co.data.load_human_promoter_base_GRN()

log.info("Building hepatocyte oracle ...")
hepa = prepare_adata("celloracle_hepatocyte.h5ad", subsample=15000)
oracle = build_oracle(hepa, base_grn)

cebpa_val = oe_value(hepa, "CEBPA")
log.info(f"CEBPA OE target expression: {cebpa_val:.3f}")
log.info(f"HIF1A KO: 0")

perturb_dict = {"CEBPA": cebpa_val, "HIF1A": 0}
log.info(f"Running combo {COMBO_NAME}: {perturb_dict} ...")

try:
    oracle.simulate_shift(
        perturb_condition=perturb_dict,
        n_propagation=3,
        ignore_warning=True,
    )
    oracle.estimate_transition_prob(
        n_neighbors=40,
        knn_random=True,
        sampled_fraction=0.5,
    )
    oracle.calculate_embedding_shift(sigma_corr=0.05)
    save_results(oracle, COMBO_NAME, HEPA_OUT)
    open(done_flag, "w").close()
    log.info(f"Done: {COMBO_NAME}")
except (ValueError, KeyError) as e:
    log.error(f"FAILED {COMBO_NAME}: {e}", exc_info=True)

log.info("=== CO CEBPA OE + HIF1A KO complete ===")
