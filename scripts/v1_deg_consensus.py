"""
V1 — DEG consensus: target gene expression in HCC vs Normal.

For each top perturbation target (CEBPA, NFKB1, MDK, SPP1, RELA, PLAUR, HIF1A, RELB, NCL, NDRG1),
compute log2 fold-change in HCC vs Normal from scRNA-seq h5ad files.

Cross-validate against Geneformer shift direction:
  - Gene UP in HCC + KO shift positive = normalising (consistent)
  - Gene DOWN in HCC + OE shift positive = normalising (consistent)
  - Otherwise = discordant

Run locally: python scripts/v1_deg_consensus.py
"""

import os, warnings
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import scipy.sparse as sp

warnings.filterwarnings("ignore", category=FutureWarning)

H5AD_HEPA = "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports/celloracle_hepatocyte.h5ad"
H5AD_MAC  = "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports/celloracle_macrophage_kupffer.h5ad"
H5AD_TNK  = "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports/celloracle_tcell_nk.h5ad"
OUT       = "c:/KSBS/Geneformer/results/validation/V1_deg_consensus"
os.makedirs(OUT, exist_ok=True)

# ── GF shifts from existing stats (Phase 1-3b combined) ──────────────────────
GF_SHIFTS = {
    ("hepa", "CEBPA",  "OE"):  +6.41e-5,
    ("hepa", "PLAUR",  "KO"):  +2.20e-5,
    ("hepa", "MDK",    "KO"):  +1.68e-5,
    ("hepa", "HIF1A",  "KO"):  +2.38e-6,
    ("hepa", "NDRG1",  "KO"):  -4.20e-6,
    ("hepa", "RELB",   "KO"):  -1.16e-5,
    ("hepa", "RELA",   "KO"):  -1.36e-5,
    ("hepa", "NFKB1",  "KO"):  -4.88e-6,
    ("hepa", "CD44",   "KO"):  -1.53e-5,
    ("mac",  "NFKB1",  "KO"):  +9.66e-6,
    ("mac",  "SPP1",   "KO"):  +3.72e-5,
    ("mac",  "RELA",   "KO"):  -9.86e-6,
    ("mac",  "RELB",   "KO"):  -1.77e-6,
    ("tnk",  "NCL",    "KO"):  +2.27e-5,
}

COLORS = {
    "consistent_positive": "#2a9d8f",   # normalising, concordant
    "consistent_negative": "#e63946",   # drives away, concordant
    "discordant":          "#f4a261",   # GF + HCC expression disagree
    "oe":                  "#457b9d",   # OE perturbation
}


def mean_expr_by_condition(adata, genes, condition_col="condition"):
    """Return DataFrame[gene × condition] with mean expression."""
    conds = adata.obs[condition_col].unique()
    rows = {}
    X = adata.X
    for gene in genes:
        if gene not in adata.var_names:
            continue
        idx = adata.var_names.get_loc(gene)
        gene_vec = np.asarray(X[:, idx].todense()).ravel() if sp.issparse(X) else X[:, idx]
        row = {}
        for cond in conds:
            mask = adata.obs[condition_col] == cond
            row[cond] = float(np.mean(gene_vec[mask]))
        rows[gene] = row
    return pd.DataFrame(rows).T  # gene × condition


def log2fc(mean_df, numerator="HCC", denominator="Normal", pseudo=1e-4):
    """log2( (HCC_mean + pseudo) / (Normal_mean + pseudo) )."""
    return np.log2((mean_df[numerator] + pseudo) / (mean_df[denominator] + pseudo))


# ── Load h5ads and compute per-gene mean expression ──────────────────────────
print("Loading hepatocyte h5ad ...")
hepa = ad.read_h5ad(H5AD_HEPA)
print(f"  {hepa.shape[0]} cells, {hepa.shape[1]} genes")

print("Loading macrophage h5ad ...")
mac = ad.read_h5ad(H5AD_MAC)
print(f"  {mac.shape[0]} cells, {mac.shape[1]} genes")

print("Loading T/NK h5ad ...")
tnk = ad.read_h5ad(H5AD_TNK)
print(f"  {tnk.shape[0]} cells, {tnk.shape[1]} genes")

ALL_TARGETS = list({gene for (_, gene, _) in GF_SHIFTS.keys()})
print("Computing mean expression per condition ...")
hepa_mean = mean_expr_by_condition(hepa, ALL_TARGETS)
mac_mean  = mean_expr_by_condition(mac,  ALL_TARGETS)
tnk_mean  = mean_expr_by_condition(tnk,  ALL_TARGETS)

hepa_lfc = log2fc(hepa_mean[["HCC", "Normal"]])
mac_lfc  = log2fc(mac_mean[["HCC",  "Normal"]])
tnk_lfc  = log2fc(tnk_mean[["HCC",  "Normal"]])

# ── Build consensus table ─────────────────────────────────────────────────────
rows = []
for (ct, gene, ptype), gf_shift in GF_SHIFTS.items():
    if ct == "tnk":
        lfc = float(tnk_lfc.get(gene, float("nan")))
    elif ct == "hepa":
        lfc = float(hepa_lfc.get(gene, float("nan")))
    else:
        lfc = float(mac_lfc.get(gene, float("nan")))

    # Directionality logic
    if ptype == "OE":
        # OE: shift positive AND gene is DOWN in HCC → normalising
        consistent = (gf_shift > 0) and (lfc < 0)
        direction = "consistent_positive" if consistent else ("discordant" if gf_shift > 0 else "consistent_negative")
        direction = "oe"  # colour OE separately
    else:
        # KO: shift positive AND gene is UP in HCC → normalising
        consistent_norm  = (gf_shift > 0) and (lfc > 0)
        consistent_away  = (gf_shift < 0) and (lfc < 0)
        if consistent_norm:
            direction = "consistent_positive"
        elif consistent_away:
            direction = "consistent_negative"
        else:
            direction = "discordant"

    rows.append({
        "cell_type":  ct,
        "gene":       gene,
        "perturb":    ptype,
        "gf_shift":   gf_shift,
        "hcc_lfc":    lfc,
        "direction":  direction,
        "label":      f"{ct}_{gene}_{ptype}",
    })

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/v1_deg_consensus.csv", index=False)
print(f"Table written: {len(df)} rows")
print(df[["label","gf_shift","hcc_lfc","direction"]].to_string(index=False))


# ── Figure 1: HCC log2FC bar chart per gene per cell type ────────────────────
fig, axes = plt.subplots(1, 3, figsize=(16, 5), sharey=False)

for ax, ct, mean_df, lfc_series in [
    (axes[0], "Hepatocyte", hepa_mean, hepa_lfc),
    (axes[1], "Macrophage", mac_mean,  mac_lfc),
    (axes[2], "T/NK",       tnk_mean,  tnk_lfc),
]:
    ct_key = {"Hepatocyte": "hepa", "Macrophage": "mac", "T/NK": "tnk"}[ct]
    sub = df[df["cell_type"] == ct_key].copy()
    if sub.empty:
        ax.set_visible(False)
        continue
    sub = sub.sort_values("hcc_lfc", ascending=False)
    colors = [COLORS.get(d, "#888") for d in sub["direction"]]
    bars = ax.barh(sub["gene"] + " " + sub["perturb"], sub["hcc_lfc"],
                   color=colors, edgecolor="white", lw=0.5)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("log₂FC (HCC / Normal)", fontsize=10)
    ax.set_title(f"{ct} — Target Gene HCC Expression", fontsize=11)
    for bar, v in zip(bars, sub["hcc_lfc"]):
        if not np.isnan(v):
            ha = "left" if v >= 0 else "right"
            ax.text(v + (0.02 if v >= 0 else -0.02), bar.get_y() + bar.get_height() / 2,
                    f"{v:.2f}", va="center", ha=ha, fontsize=8)

patches = [
    mpatches.Patch(color=COLORS["consistent_positive"], label="KO target UP in HCC → normalising"),
    mpatches.Patch(color=COLORS["consistent_negative"], label="KO target DOWN/negative GF → away"),
    mpatches.Patch(color=COLORS["discordant"],          label="GF direction vs HCC LFC: discordant"),
    mpatches.Patch(color=COLORS["oe"],                  label="OE perturbation"),
]
fig.legend(handles=patches, loc="lower center", ncol=2, fontsize=8.5,
           framealpha=0.9, bbox_to_anchor=(0.5, -0.08))
plt.suptitle("V1: Target Gene HCC Over/Under-Expression (scRNA pseudo-bulk)",
             fontsize=12, fontweight="bold")
plt.tight_layout(rect=[0, 0.06, 1, 1])
fig.savefig(f"{OUT}/v1_hcc_lfc_bars.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: v1_hcc_lfc_bars.png")


# ── Figure 2: GF shift vs HCC LFC scatter ────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 6))
ax.axhline(0, color="grey", lw=0.7, ls="--")
ax.axvline(0, color="grey", lw=0.7, ls="--")

for _, row in df.iterrows():
    if np.isnan(row["hcc_lfc"]):
        continue
    color = COLORS.get(row["direction"], "#888")
    ax.scatter(row["hcc_lfc"], row["gf_shift"], color=color, s=80, zorder=5,
               edgecolors="white", lw=0.5)
    ax.annotate(row["label"], (row["hcc_lfc"], row["gf_shift"]),
                xytext=(6, 3), textcoords="offset points", fontsize=7.5)

# Annotate quadrants
ax.text(ax.get_xlim()[1] * 0.02 if ax.get_xlim()[1] > 0 else 0.02,
        ax.get_ylim()[1] * 0.95 if ax.get_ylim()[1] > 0 else 0.95,
        "Gene UP in HCC\nGF shift positive\n→ Normalising KO ✓",
        fontsize=8, color="#2a9d8f", ha="left", va="top",
        transform=ax.transData)

ax.set_xlabel("log₂FC (HCC / Normal) of target gene", fontsize=10)
ax.set_ylabel("Geneformer Shift-to-Goal (HCC→Normal)", fontsize=10)
ax.set_title("V1: Cross-validation — Target Gene HCC LFC vs GF Perturbation Shift\n"
             "(Top-right quadrant = gene UP in HCC + KO normalises → consistent)", fontsize=11)

patches = [
    mpatches.Patch(color=COLORS["consistent_positive"], label="Normalising KO"),
    mpatches.Patch(color=COLORS["consistent_negative"], label="Away-from-normal KO"),
    mpatches.Patch(color=COLORS["discordant"],          label="Discordant"),
    mpatches.Patch(color=COLORS["oe"],                  label="OE perturbation"),
]
ax.legend(handles=patches, fontsize=9, framealpha=0.85)
plt.tight_layout()
fig.savefig(f"{OUT}/v1_gf_shift_vs_lfc_scatter.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: v1_gf_shift_vs_lfc_scatter.png")


# ── Summary ───────────────────────────────────────────────────────────────────
print("\n=== V1 DEG CONSENSUS SUMMARY ===")
for direction, label in [
    ("consistent_positive", "NORMALISING (gene UP in HCC + positive GF KO shift)"),
    ("oe",                  "OE perturbation"),
    ("discordant",          "DISCORDANT"),
    ("consistent_negative", "AWAY-FROM-NORMAL"),
]:
    sub = df[df["direction"] == direction]
    if not sub.empty:
        print(f"\n{label}:")
        for _, r in sub.iterrows():
            print(f"  {r['label']:30s} HCC LFC={r['hcc_lfc']:+.3f}  GF={r['gf_shift']:+.3e}")

print(f"\nAll outputs: {OUT}")
