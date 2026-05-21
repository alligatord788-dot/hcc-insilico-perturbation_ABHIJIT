"""
CellOracle HIGH-priority in silico perturbation pipeline.
Runs inside celloracle:local Docker container.
  docker run \
    -v c:/KSBS/Geneformer/data/scRNA\ data/h5ad_exports:/work/data:ro \
    -v c:/KSBS/Geneformer/results/celloracle:/work/results \
    celloracle:local python /work/scripts/run_celloracle_high.py
"""

import os, logging, pickle, numpy as np, pandas as pd
import scanpy as sc
import celloracle as co
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("co_high")

DATA = "/work/data"
OUT  = "/work/results"
os.makedirs(OUT, exist_ok=True)

CLUSTER_COL = "seurat_clusters"
EMBED_COL   = "X_umap_harmony"

# ── HIGH-priority genes and perturbation type ────────────────────────────────
# KO = {gene: 0}, OE = {gene: <high_expr>}
KO_GENES = ["HIF1A", "RELA", "CD44", "PLAUR", "SPP1"]
OE_GENES = ["CEBPA"]

# All genes that MUST survive HVG filtering
REQUIRED_GENES = ["HIF1A", "CEBPA", "RELA", "CD44", "PLAUR", "SPP1", "PLAU",
                  "MDK", "NDRG1", "NCL", "RFXAP", "NFKB1", "SDC1", "SDC4", "RELB"]

# Combos: list of (prefix_suffix, perturb_dict)
# Within-cell-type combos only (cross-cell-type combos handled post-hoc)
HEPA_COMBOS = [
    ("HIF1A_RELA_KO",    {"HIF1A": 0, "RELA": 0}),
    ("PLAUR_PLAU_KO",    {"PLAUR": 0, "PLAU": 0}),
    ("SPP1_CD44_KO",     {"SPP1": 0, "CD44": 0}),
    ("CEBPA_OE_RELA_KO", None),        # filled in after OE value computed
]
MAC_COMBOS = [
    ("SPP1_CD44_KO",     {"SPP1": 0, "CD44": 0}),
]
TNK_COMBOS = []


# ══════════════════════════════════════════════════════════════════════════════
def load_base_grn():
    log.info("Loading human promoter base GRN (hg19)...")
    return co.data.load_human_promoter_base_GRN()


def back_convert_to_raw(adata):
    """Back-convert log1p-normalised .X to approximate integer raw counts.
    Assumes normalise_total(target_sum=1e4) + log1p was applied in Seurat."""
    import scipy.sparse as sp
    n_counts = adata.obs["nCount_RNA"].values.astype(float)
    X = adata.X.toarray() if sp.issparse(adata.X) else np.array(adata.X, dtype=float)
    raw = np.round(np.expm1(X) * (n_counts[:, None] / 10_000)).astype(np.float32)
    adata.X = sp.csr_matrix(raw)


def prepare_adata(fname, subsample=None, n_top_genes=2000):
    """Load h5ad, select HVGs, back-convert to raw counts, compute neighbors."""
    path = f"{DATA}/{fname}"
    log.info(f"Loading {fname} ...")
    adata = sc.read_h5ad(path)

    if subsample and adata.n_obs > subsample:
        log.info(f"  Subsampling {adata.n_obs} → {subsample} cells...")
        sc.pp.subsample(adata, n_obs=subsample, random_state=42)

    # HVG selection on log-normalised .X (don't modify .X yet)
    log.info(f"  Selecting {n_top_genes} HVGs ...")
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat",
                                 batch_key="condition" if "condition" in adata.obs.columns else None)
    # force-include all target genes regardless of HVG status
    forced = [g for g in REQUIRED_GENES if g in adata.var_names]
    adata.var.loc[forced, "highly_variable"] = True
    adata = adata[:, adata.var["highly_variable"]].copy()
    log.info(f"  HVG subset: {adata.shape[1]} genes (incl. {len(forced)} forced target genes)")

    # Back-convert to approximate raw counts for CellOracle import
    back_convert_to_raw(adata)

    log.info(f"  Computing neighbors on {EMBED_COL} ...")
    sc.pp.neighbors(adata, use_rep="X_harmony", n_neighbors=15, random_state=42)
    return adata


def build_oracle(adata, base_grn):
    oracle = co.Oracle()
    # import_anndata_as_raw_count: expects raw counts in .X, normalises internally
    oracle.import_anndata_as_raw_count(
        adata,
        cluster_column_name=CLUSTER_COL,
        embedding_name=EMBED_COL,
    )
    oracle.import_TF_data(TF_info_matrix=base_grn)
    log.info("  Performing PCA on oracle ...")
    oracle.perform_PCA()
    log.info("  kNN imputation ...")
    oracle.knn_imputation(n_pca_dims=50, k=50, balanced=True, b_sight=100, b_maxl=50, n_jobs=4)
    log.info("  Fitting GRN ...")
    oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=False)
    return oracle


def oe_value(adata, gene):
    """90th percentile of non-zero expression for OE target."""
    if gene not in adata.var_names:
        return 1.5
    import scipy.sparse as sp
    col = adata[:, gene].X
    if sp.issparse(col):
        col = col.toarray().flatten()
    else:
        col = np.asarray(col).flatten()
    vals = col[col > 0]
    if len(vals) == 0:
        return 1.5
    return float(np.percentile(vals, 90))


def run_single(oracle, gene, expr_val, cell_tag, out_dir):
    done_flag = f"{out_dir}/{gene}.done"
    if os.path.exists(done_flag):
        log.info(f"  Already done: {gene}")
        return
    log.info(f"  Simulating {gene} → {expr_val} ...")
    try:
        oracle.simulate_shift(
            perturb_condition={gene: expr_val},
            n_propagation=3,
            ignore_warning=True,
        )
        oracle.estimate_transition_prob(
            n_neighbors=40,
            knn_random=True,
            sampled_fraction=0.5,
        )
        oracle.calculate_embedding_shift(sigma_corr=0.05)
        save_results(oracle, gene, out_dir)
        open(done_flag, "w").close()
    except (ValueError, KeyError) as e:
        log.warning(f"  Skipping {gene}: {e}")


def run_combo(oracle, combo_name, perturb_dict, out_dir):
    done_flag = f"{out_dir}/{combo_name}.done"
    if os.path.exists(done_flag):
        log.info(f"  Already done: {combo_name}")
        return
    log.info(f"  Simulating combo {combo_name}: {perturb_dict} ...")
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
        save_results(oracle, combo_name, out_dir)
        open(done_flag, "w").close()
    except (ValueError, KeyError) as e:
        log.warning(f"  Skipping combo {combo_name}: {e}")


def save_results(oracle, tag, out_dir):
    """Save per-cell embedding shift magnitudes and a cluster-level summary."""
    os.makedirs(out_dir, exist_ok=True)
    obs_cols = [CLUSTER_COL]
    if "condition" in oracle.adata.obs.columns:
        obs_cols.append("condition")
    df = oracle.adata.obs[obs_cols].copy()

    # delta_embedding: per-cell velocity in 2-D UMAP space (set by calculate_embedding_shift)
    if hasattr(oracle, "delta_embedding") and oracle.delta_embedding is not None:
        shifts = np.linalg.norm(oracle.delta_embedding, axis=1)
        df["shift_magnitude"] = shifts
        np.save(f"{out_dir}/{tag}_delta_embedding.npy", oracle.delta_embedding)

    # per-cluster summary
    if "shift_magnitude" in df.columns:
        summary = df.groupby(CLUSTER_COL)["shift_magnitude"].agg(["mean","median","std"]).reset_index()
        summary.to_csv(f"{out_dir}/{tag}_cluster_summary.csv", index=False)
    df.to_csv(f"{out_dir}/{tag}_per_cell.csv", index=False)

    # transition probability matrix (key result for Markov analysis)
    if hasattr(oracle, "transition_prob") and oracle.transition_prob is not None:
        with open(f"{out_dir}/{tag}_oracle.pickle", "wb") as fh:
            pickle.dump({
                "transition_prob":  oracle.transition_prob,
                "delta_embedding":  oracle.delta_embedding if hasattr(oracle, "delta_embedding") else None,
                "embedding":        oracle.embedding,
            }, fh)
    # embedding shift plot
    try:
        fig, ax = plt.subplots(figsize=(6, 5))
        oracle.plot_simulation_flow_on_grid(
            scale=20,
            ax=ax,
            show_background=False,
        )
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


# ── HEPATOCYTE ──────────────────────────────────────────────────────────────
log.info("\n=== HEPATOCYTE ===")
hepa_out = f"{OUT}/hepatocyte"
os.makedirs(hepa_out, exist_ok=True)

hepa = prepare_adata("celloracle_hepatocyte.h5ad", subsample=15000)
hepa_oracle = build_oracle(hepa, base_grn)

cebpa_oe_val = oe_value(hepa, "CEBPA")
log.info(f"  CEBPA OE target expression: {cebpa_oe_val:.3f}")

# singles
for gene in KO_GENES:
    if gene in ["SPP1"]:   # SPP1 is macrophage target; skip on hepa
        continue
    run_single(hepa_oracle, gene, 0, "hepa", hepa_out)

run_single(hepa_oracle, "CEBPA", cebpa_oe_val, "hepa", hepa_out)

# combos — patch CEBPA+RELA combo now that we have the OE value
HEPA_COMBOS[3] = ("CEBPA_OE_RELA_KO", {"CEBPA": cebpa_oe_val, "RELA": 0})

for combo_name, perturb_dict in HEPA_COMBOS:
    # check all genes in combo are in var
    if not all(g in hepa.var_names for g in perturb_dict):
        log.warning(f"  Skipping {combo_name}: missing genes")
        continue
    run_combo(hepa_oracle, combo_name, perturb_dict, hepa_out)

del hepa, hepa_oracle


# ── MACROPHAGE / KUPFFER ────────────────────────────────────────────────────
log.info("\n=== MACROPHAGE / KUPFFER ===")
mac_out = f"{OUT}/macrophage"
os.makedirs(mac_out, exist_ok=True)

mac = prepare_adata("celloracle_macrophage_kupffer.h5ad", subsample=15000)
mac_oracle = build_oracle(mac, base_grn)

for gene in ["SPP1", "RELA"]:
    run_single(mac_oracle, gene, 0, "mac", mac_out)

for combo_name, perturb_dict in MAC_COMBOS:
    if not all(g in mac.var_names for g in perturb_dict):
        log.warning(f"  Skipping {combo_name}: missing genes")
        continue
    run_combo(mac_oracle, combo_name, perturb_dict, mac_out)

del mac, mac_oracle


# ── T CELL / NK (subsample 10 000; RELA KO only) ────────────────────────────
log.info("\n=== T CELL / NK ===")
tnk_out = f"{OUT}/tcell_nk"
os.makedirs(tnk_out, exist_ok=True)

tnk = prepare_adata("celloracle_tcell_nk.h5ad", subsample=10000)
tnk_oracle = build_oracle(tnk, base_grn)

run_single(tnk_oracle, "RELA", 0, "tnk", tnk_out)

del tnk, tnk_oracle

log.info("\n=== CellOracle HIGH-priority pipeline complete ===")
