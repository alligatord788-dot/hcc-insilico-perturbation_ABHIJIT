"""
V2 — Markov trajectory (directional analysis).

Uses CellOracle delta_embedding.npy (per-cell 2D UMAP velocity vectors) and
per_cell.csv (cluster/condition labels) together with the full h5ad UMAP
coordinates to compute a signed directional score per cluster per perturbation.

Signed directional score:
  For each HCC cluster k:
    - cluster_velocity  = mean delta_embedding of HCC cells in k
    - direction_to_normal = unit vector from HCC cluster k centroid → Normal centroid
    - directional_score[k] = dot(cluster_velocity, direction_to_normal)
      Positive = cells moving toward Normal state in UMAP space.

Weighted overall score = sum(score[k] * n_hcc[k]) / sum(n_hcc)

Run locally: python scripts/v2_trajectory.py
"""

import os, glob, warnings
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

warnings.filterwarnings("ignore", category=FutureWarning)

CO_DIR  = "c:/KSBS/Geneformer/results/celloracle"
H5AD    = {
    "hepatocyte": "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports/celloracle_hepatocyte.h5ad",
    "macrophage": "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports/celloracle_macrophage_kupffer.h5ad",
    "tcell_nk":   "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports/celloracle_tcell_nk.h5ad",
}
UMAP_KEY = {
    "hepatocyte": "X_umap_hepa",
    "macrophage": "X_umap_harmony",
    "tcell_nk":   "X_umap_harmony",
}
OUT     = "c:/KSBS/Geneformer/results/validation/V2_trajectory"
os.makedirs(OUT, exist_ok=True)

PERTURB_LABELS = {
    "CEBPA":           "CEBPA OE",
    "HIF1A":           "HIF1A KO",
    "RELA":            "RELA KO",
    "RELB":            "RELB KO",
    "NFKB1":           "NFKB1 KO",
    "HIF1A_RELA_KO":   "HIF1A+RELA KO",
    "CEBPA_OE_RELA_KO":"CEBPA+RELA KO",
    "RELA_RELB_KO":    "RELA+RELB KO",
}


def load_umap_centroids(adata, umap_key, condition_col="condition", cluster_col="seurat_clusters"):
    """
    Returns:
      hcc_centroids: dict {cluster_id: np.array([x, y])} — mean UMAP of HCC cells per cluster
      normal_centroid: np.array([x, y]) — mean UMAP of all Normal cells
    """
    umap = adata.obsm[umap_key]
    cond = adata.obs[condition_col].values
    clust = adata.obs[cluster_col].astype(int).values

    normal_mask = cond == "Normal"
    normal_centroid = umap[normal_mask].mean(axis=0)

    hcc_mask = cond == "HCC"
    hcc_centroids = {}
    for k in np.unique(clust[hcc_mask]):
        mask = hcc_mask & (clust == k)
        if mask.sum() >= 5:
            hcc_centroids[k] = umap[mask].mean(axis=0)

    return hcc_centroids, normal_centroid


def directional_score_per_cluster(per_cell_csv, delta_npy, hcc_centroids, normal_centroid):
    """
    Returns:
      cluster_scores: dict {cluster_id: float} — signed directional score
      n_hcc: dict {cluster_id: int}
    """
    pc = pd.read_csv(per_cell_csv)
    delta = np.load(delta_npy)
    assert len(pc) == len(delta), f"Row mismatch: {len(pc)} vs {len(delta)}"

    cluster_scores = {}
    n_hcc = {}

    hcc_rows = pc["condition"] == "HCC"
    clusters_in_data = pc.loc[hcc_rows, "seurat_clusters"].astype(int).unique()

    for k in clusters_in_data:
        if k not in hcc_centroids:
            continue
        mask = hcc_rows & (pc["seurat_clusters"].astype(int) == k)
        if mask.sum() < 3:
            continue

        mean_velocity = delta[mask.values].mean(axis=0)          # (2,)
        direction = normal_centroid - hcc_centroids[k]           # (2,)
        norm = np.linalg.norm(direction)
        if norm < 1e-8:
            continue
        unit_direction = direction / norm

        score = float(np.dot(mean_velocity, unit_direction))
        cluster_scores[k] = score
        n_hcc[k] = int(mask.sum())

    return cluster_scores, n_hcc


def weighted_overall_score(cluster_scores, n_hcc):
    """Weighted mean of per-cluster scores."""
    total_n = sum(n_hcc[k] for k in cluster_scores)
    if total_n == 0:
        return float("nan")
    return sum(cluster_scores[k] * n_hcc[k] for k in cluster_scores) / total_n


all_results = []

for ct_name, h5ad_path in H5AD.items():
    ct_dir = f"{CO_DIR}/{ct_name}"
    delta_files = sorted(glob.glob(f"{ct_dir}/*_delta_embedding.npy"))
    if not delta_files:
        continue

    print(f"\nLoading {ct_name} h5ad ...")
    adata = ad.read_h5ad(h5ad_path)
    umap_key = UMAP_KEY[ct_name]
    hcc_centroids, normal_centroid = load_umap_centroids(adata, umap_key)
    print(f"  {len(hcc_centroids)} HCC clusters, Normal centroid={normal_centroid.round(2)}")

    ct_scores = {}  # perturb_stem → {cluster: score}
    ct_n_hcc  = {}

    for delta_path in delta_files:
        stem = os.path.basename(delta_path).replace("_delta_embedding.npy", "")
        pc_path = delta_path.replace("_delta_embedding.npy", "_per_cell.csv")
        if not os.path.exists(pc_path):
            print(f"  SKIP (no per_cell.csv): {stem}")
            continue

        print(f"  {stem} ...")
        scores, n_hcc = directional_score_per_cluster(pc_path, delta_path, hcc_centroids, normal_centroid)
        if not scores:
            print(f"    No valid clusters")
            continue

        overall = weighted_overall_score(scores, n_hcc)
        label = PERTURB_LABELS.get(stem, stem)
        print(f"    Overall directional score: {overall:+.6f}  (n_clusters={len(scores)})")
        ct_scores[stem] = scores
        ct_n_hcc[stem] = n_hcc

        all_results.append({
            "cell_type": ct_name,
            "perturbation": stem,
            "label": label,
            "overall_score": overall,
            "n_clusters": len(scores),
        })

    if not ct_scores:
        continue

    # ── Heatmap: perturbation × cluster ──────────────────────────────────────
    all_clusters = sorted(set(k for s in ct_scores.values() for k in s.keys()))
    perturbs = list(ct_scores.keys())
    mat = np.full((len(perturbs), len(all_clusters)), np.nan)
    for i, p in enumerate(perturbs):
        for j, k in enumerate(all_clusters):
            if k in ct_scores[p]:
                mat[i, j] = ct_scores[p][k]

    # Symmetric color scale
    vmax = np.nanquantile(np.abs(mat), 0.95) or 1e-6

    fig, ax = plt.subplots(figsize=(max(10, len(all_clusters) * 0.3 + 2), len(perturbs) * 0.6 + 2))
    im = ax.imshow(mat, cmap="RdYlGn", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(all_clusters)))
    ax.set_xticklabels([str(k) for k in all_clusters], fontsize=7, rotation=90)
    ax.set_yticks(range(len(perturbs)))
    ax.set_yticklabels([PERTURB_LABELS.get(p, p) for p in perturbs], fontsize=9)
    ax.set_xlabel("Seurat Cluster", fontsize=10)
    ax.set_title(f"V2 Directional Score per Cluster — {ct_name.replace('_', ' ').title()}\n"
                 f"Green = toward Normal, Red = away from Normal", fontsize=11)
    cbar = plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("Signed directional score", fontsize=9)

    # Annotate cells with values
    for i in range(len(perturbs)):
        for j in range(len(all_clusters)):
            v = mat[i, j]
            if not np.isnan(v):
                ax.text(j, i, f"{v:.2e}", ha="center", va="center", fontsize=5.5,
                        color="black" if abs(v) < vmax * 0.6 else "white")

    plt.tight_layout()
    fig.savefig(f"{OUT}/v2_{ct_name}_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: v2_{ct_name}_heatmap.png")


# ── Bar chart: overall directional score per perturbation × cell type ─────────
df_res = pd.DataFrame(all_results)
df_res.to_csv(f"{OUT}/v2_directional_scores.csv", index=False)
print(f"\nSaved: v2_directional_scores.csv  ({len(df_res)} rows)")

if not df_res.empty:
    ct_order = [c for c in ["hepatocyte", "macrophage", "tcell_nk"] if c in df_res["cell_type"].values]
    n_ct = len(ct_order)
    fig, axes = plt.subplots(1, n_ct, figsize=(5 * n_ct + 1, 6), sharey=False)
    if n_ct == 1:
        axes = [axes]

    for ax, ct in zip(axes, ct_order):
        sub = df_res[df_res["cell_type"] == ct].sort_values("overall_score", ascending=True)
        colors = ["#2a9d8f" if v >= 0 else "#e63946" for v in sub["overall_score"]]
        ax.barh(sub["label"], sub["overall_score"], color=colors, edgecolor="white", lw=0.5)
        ax.axvline(0, color="black", lw=0.8)
        for i, (_, row) in enumerate(sub.iterrows()):
            ha = "left" if row["overall_score"] >= 0 else "right"
            offset = abs(sub["overall_score"].max() - sub["overall_score"].min()) * 0.02
            ax.text(row["overall_score"] + (offset if row["overall_score"] >= 0 else -offset),
                    i, f"{row['overall_score']:+.3e}", va="center", ha=ha, fontsize=8)
        ax.set_xlabel("Weighted directional score\n(positive = toward Normal)", fontsize=9)
        ax.set_title(ct.replace("_", " ").title(), fontsize=11)

    plt.suptitle("V2: CellOracle Directional Shift Toward Normal State\n"
                 "(Markov-equivalent: per-cluster velocity projected onto UMAP direction-to-Normal)",
                 fontsize=11, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(f"{OUT}/v2_overall_directional_score.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved: v2_overall_directional_score.png")

# ── Summary ────────────────────────────────────────────────────────────────────
print("\n=== V2 TRAJECTORY SUMMARY ===")
for _, row in df_res.sort_values(["cell_type", "overall_score"], ascending=[True, False]).iterrows():
    direction = "toward Normal" if row["overall_score"] > 0 else "away from Normal"
    print(f"  {row['cell_type']:15s}  {row['label']:25s}  score={row['overall_score']:+.4e}  {direction}")

print(f"\nAll outputs: {OUT}")
