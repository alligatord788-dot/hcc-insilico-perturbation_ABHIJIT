"""
V3 — Tool Agreement: Geneformer vs CellOracle single-gene perturbation comparison.

Note on UMAP: Per-cell GF embeddings are NOT available on disk (state_embs pickles
store single 768-dim centroids; perturb pickles store scalar shift values per cell,
not embedding vectors). A true GF UMAP overlay would require re-running EmbExtractor
in per-cell mode (~90 min GPU). This script instead produces equivalent diagnostic
figures using the available shift-value data.

Figures:
  1. tool_agreement_scatter.png  — GF shift (signed) vs CO magnitude (unsigned)
  2. gf_ranked_shifts.png        — all GF perturbations ranked by shift magnitude
  3. co_ranked_shifts.png        — all CO perturbations ranked by grand mean
  4. tool_overlap_comparison.png — side-by-side bar chart for overlapping pairs

Run locally: python scripts/v3_tool_agreement.py
"""

import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

GF_STATS  = "c:/KSBS/Geneformer/results/geneformer/stats"
CO_ROOT   = "c:/KSBS/Geneformer/results/celloracle"
OUT       = "c:/KSBS/Geneformer/results/validation/V3_tool_agreement"
os.makedirs(OUT, exist_ok=True)

# ── Cell-type label mapping ────────────────────────────────────────────────────
GF_PREFIX_MAP = {
    "hepa": "hepatocyte",
    "mac":  "macrophage",
    "tnk":  "T/NK",
    "chol": "cholangiocyte",
}

CO_DIR_MAP = {
    "hepatocyte":   "hepatocyte",
    "macrophage":   "macrophage",
    "tcell_nk":     "T/NK",
    "stellate":     "stellate",
    "cholangiocyte":"cholangiocyte",
}

CELL_TYPE_COLORS = {
    "hepatocyte":   "#e07b39",
    "macrophage":   "#4a90d9",
    "T/NK":         "#6db87a",
    "cholangiocyte":"#a97bc9",
    "stellate":     "#d4b44a",
}

# ── 1. Load GF single-gene stats ──────────────────────────────────────────────
gf_rows = []
for csv_path in sorted(glob.glob(f"{GF_STATS}/*/*.csv")):
    df = pd.read_csv(csv_path)
    # Each file has one data row
    if df.empty:
        continue
    prefix = os.path.basename(os.path.dirname(csv_path))   # e.g. hepa_CEBPA_OE
    parts  = prefix.split("_")
    ct_key = parts[0]                                        # hepa / mac / tnk / chol
    cell_type = GF_PREFIX_MAP.get(ct_key, ct_key)

    gene = df["Gene_name"].iloc[0]
    # Determine perturbation type from prefix suffix
    if prefix.endswith("_OE"):
        perturb = "OE"
    elif prefix.endswith("_KO"):
        perturb = "KO"
    else:
        perturb = "KO"  # default

    shift = float(df["Shift_to_goal_end"].iloc[0])
    n     = int(df["N_Detections"].iloc[0])
    gf_rows.append({
        "prefix": prefix,
        "cell_type": cell_type,
        "gene": gene,
        "perturb": perturb,
        "gf_shift": shift,
        "gf_n": n,
        "label": f"{gene} {'OE' if perturb=='OE' else 'KO'}",
    })

gf_df = pd.DataFrame(gf_rows)
print(f"GF rows loaded: {len(gf_df)}")

# ── 2. Load CO single-gene cluster summaries ──────────────────────────────────
co_rows = []
for dir_name, ct_label in CO_DIR_MAP.items():
    dir_path = os.path.join(CO_ROOT, dir_name)
    if not os.path.isdir(dir_path):
        continue
    for csv_path in sorted(glob.glob(f"{dir_path}/*_cluster_summary.csv")):
        stem = os.path.basename(csv_path).replace("_cluster_summary.csv", "")
        # Skip combos: any stem containing _KO or _OE (with underscore before it)
        if "_KO" in stem or "_OE" in stem:
            continue
        gene = stem  # e.g. "CEBPA", "RELA"
        df = pd.read_csv(csv_path)
        if df.empty:
            continue
        grand_mean = df["mean"].mean()
        co_rows.append({
            "cell_type": ct_label,
            "gene": gene,
            "co_magnitude": grand_mean,
            "co_n_clusters": len(df),
        })

co_df = pd.DataFrame(co_rows)
print(f"CO rows loaded: {len(co_df)}")

# ── 3. Merge for overlap analysis ─────────────────────────────────────────────
merged = pd.merge(
    gf_df[["cell_type", "gene", "perturb", "gf_shift", "gf_n", "label"]],
    co_df[["cell_type", "gene", "co_magnitude"]],
    on=["cell_type", "gene"],
    how="outer",
    indicator=True,
)
merged["source"] = merged["_merge"].map({
    "both":       "Both GF+CO",
    "left_only":  "GF only",
    "right_only": "CO only",
})
merged.drop(columns="_merge", inplace=True)
merged.to_csv(f"{OUT}/tool_agreement_data.csv", index=False)
print(f"Overlap summary:\n{merged['source'].value_counts()}")

both = merged[merged["source"] == "Both GF+CO"].copy()

# ── Figure 1: Tool-agreement scatter ─────────────────────────────────────────
fig, ax = plt.subplots(figsize=(9, 6))
ax.axvline(0, color="grey", lw=0.8, ls="--", alpha=0.6)

for _, row in merged.iterrows():
    color = CELL_TYPE_COLORS.get(row["cell_type"], "#888888")
    marker = "o" if row["source"] == "Both GF+CO" else ("^" if row["source"] == "GF only" else "s")
    alpha  = 1.0 if row["source"] == "Both GF+CO" else 0.45

    if pd.notna(row["gf_shift"]) and pd.notna(row["co_magnitude"]):
        ax.scatter(row["gf_shift"], row["co_magnitude"],
                   color=color, marker=marker, s=90, alpha=alpha, edgecolors="white", lw=0.4)
        ax.annotate(row["label"], (row["gf_shift"], row["co_magnitude"]),
                    fontsize=7, ha="left", va="bottom",
                    xytext=(3, 3), textcoords="offset points")
    elif pd.notna(row["gf_shift"]):
        # GF only — plot on a dummy CO axis at y=0.01
        ax.scatter(row["gf_shift"], 0.01,
                   color=color, marker=marker, s=60, alpha=alpha, edgecolors="white", lw=0.4)
        ax.annotate(row["label"], (row["gf_shift"], 0.01),
                    fontsize=6, ha="left", va="bottom", color="grey",
                    xytext=(3, 1), textcoords="offset points")

# Legend — cell types
ct_handles = [mpatches.Patch(color=c, label=t) for t, c in CELL_TYPE_COLORS.items()
              if t in merged["cell_type"].values]
src_handles = [
    plt.scatter([], [], marker="o", color="grey", label="Both GF+CO", s=60),
    plt.scatter([], [], marker="^", color="grey", label="GF only", s=60, alpha=0.5),
    plt.scatter([], [], marker="s", color="grey", label="CO only", s=60, alpha=0.5),
]
leg1 = ax.legend(handles=ct_handles, loc="upper left", fontsize=8, title="Cell type", framealpha=0.8)
ax.add_artist(leg1)
ax.legend(handles=src_handles, loc="upper right", fontsize=8, title="Coverage", framealpha=0.8)

ax.set_xlabel("Geneformer Shift-to-Goal (signed)", fontsize=11)
ax.set_ylabel("CellOracle Grand-Mean Shift Magnitude", fontsize=11)
ax.set_title("Tool Agreement: Geneformer vs CellOracle\nSingle-gene perturbations", fontsize=12)
ax.text(0.02, 0.02, "x > 0: GF towards Normal (beneficial)", transform=ax.transAxes,
        fontsize=8, color="darkgreen", alpha=0.7)
ax.text(0.55, 0.02, "x < 0: GF away from Normal (detrimental)", transform=ax.transAxes,
        fontsize=8, color="darkred", alpha=0.7)
plt.tight_layout()
fig.savefig(f"{OUT}/tool_agreement_scatter.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: tool_agreement_scatter.png")

# ── Figure 2: GF ranked bar chart ─────────────────────────────────────────────
gf_sorted = gf_df.sort_values("gf_shift", ascending=False).reset_index(drop=True)
colors = [CELL_TYPE_COLORS.get(r["cell_type"], "#888") for _, r in gf_sorted.iterrows()]
bar_colors = ["#2ca02c" if v >= 0 else "#d62728" for v in gf_sorted["gf_shift"]]

fig, ax = plt.subplots(figsize=(11, 5))
bars = ax.bar(range(len(gf_sorted)), gf_sorted["gf_shift"],
              color=bar_colors, edgecolor="white", linewidth=0.5)
ax.axhline(0, color="black", lw=0.8)

for i, row in gf_sorted.iterrows():
    ct_color = CELL_TYPE_COLORS.get(row["cell_type"], "#888")
    ax.scatter(i, row["gf_shift"] + (5e-7 if row["gf_shift"] >= 0 else -5e-7),
               color=ct_color, s=30, zorder=5, edgecolors="white", lw=0.3)

ax.set_xticks(range(len(gf_sorted)))
ax.set_xticklabels(
    [f"{r['label']}\n({r['cell_type'][:4]})" for _, r in gf_sorted.iterrows()],
    fontsize=7.5, rotation=45, ha="right"
)
ax.set_ylabel("GF Shift-to-Goal (signed)", fontsize=11)
ax.set_title("Geneformer: All Single-Gene Perturbations Ranked\n(positive = moves HCC cells toward Normal)", fontsize=11)

pos_patch = mpatches.Patch(color="#2ca02c", label="Beneficial (toward Normal)")
neg_patch = mpatches.Patch(color="#d62728", label="Detrimental (away from Normal)")
ct_handles2 = [mpatches.Patch(color=c, label=t) for t, c in CELL_TYPE_COLORS.items()
               if t in gf_sorted["cell_type"].values]
ax.legend(handles=[pos_patch, neg_patch] + ct_handles2, loc="upper right",
          fontsize=7.5, ncol=2, framealpha=0.8)
plt.tight_layout()
fig.savefig(f"{OUT}/gf_ranked_shifts.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: gf_ranked_shifts.png")

# ── Figure 3: CO ranked bar chart ─────────────────────────────────────────────
co_sorted = co_df.sort_values("co_magnitude", ascending=False).reset_index(drop=True)
co_colors = [CELL_TYPE_COLORS.get(r["cell_type"], "#888") for _, r in co_sorted.iterrows()]

fig, ax = plt.subplots(figsize=(11, 5))
ax.bar(range(len(co_sorted)), co_sorted["co_magnitude"],
       color=co_colors, edgecolor="white", linewidth=0.5)
ax.set_xticks(range(len(co_sorted)))
ax.set_xticklabels(
    [f"{r['gene']}\n({r['cell_type'][:4]})" for _, r in co_sorted.iterrows()],
    fontsize=7.5, rotation=45, ha="right"
)
ax.set_ylabel("CO Grand Mean Shift Magnitude", fontsize=11)
ax.set_title("CellOracle: All Single-Gene Perturbations Ranked\n(magnitude only — direction from GF)", fontsize=11)
ct_handles3 = [mpatches.Patch(color=c, label=t) for t, c in CELL_TYPE_COLORS.items()
               if t in co_sorted["cell_type"].values]
ax.legend(handles=ct_handles3, fontsize=8, framealpha=0.8)
plt.tight_layout()
fig.savefig(f"{OUT}/co_ranked_shifts.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: co_ranked_shifts.png")

# ── Figure 4: Side-by-side for overlapping pairs ──────────────────────────────
if not both.empty:
    both_s = both.sort_values("gf_shift", ascending=False).reset_index(drop=True)
    n = len(both_s)
    x = np.arange(n)
    width = 0.38

    # Normalize CO for dual-axis comparison
    gf_max = both_s["gf_shift"].abs().max()
    co_max = both_s["co_magnitude"].abs().max()

    fig, ax1 = plt.subplots(figsize=(10, 5))
    ax2 = ax1.twinx()

    gf_colors = ["#2ca02c" if v >= 0 else "#d62728" for v in both_s["gf_shift"]]
    ax1.bar(x - width/2, both_s["gf_shift"], width, color=gf_colors, alpha=0.85,
            label="GF Shift (signed)", edgecolor="white", lw=0.5)
    ax2.bar(x + width/2, both_s["co_magnitude"], width, color="#999999", alpha=0.65,
            label="CO Magnitude", edgecolor="white", lw=0.5)

    ax1.axhline(0, color="black", lw=0.7)
    ax1.set_xticks(x)
    ax1.set_xticklabels(
        [f"{r['label']}\n({r['cell_type'][:4]})" for _, r in both_s.iterrows()],
        fontsize=8, rotation=40, ha="right"
    )
    ax1.set_ylabel("GF Shift-to-Goal (signed)", fontsize=10, color="#333")
    ax2.set_ylabel("CO Grand Mean Magnitude", fontsize=10, color="#666")

    ax1.set_title("Overlapping Perturbations: GF vs CO\n(both tools tested same gene in same cell type)", fontsize=11)

    handles1 = [mpatches.Patch(color="#2ca02c", label="GF beneficial"),
                mpatches.Patch(color="#d62728", label="GF detrimental"),
                mpatches.Patch(color="#999999", alpha=0.65, label="CO magnitude")]
    ax1.legend(handles=handles1, fontsize=8, loc="upper right")
    plt.tight_layout()
    fig.savefig(f"{OUT}/tool_overlap_comparison.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved: tool_overlap_comparison.png")

# ── Summary table ──────────────────────────────────────────────────────────────
print("\n=== TOOL AGREEMENT SUMMARY ===")
print(f"Total GF perturbations:  {len(gf_df)}")
print(f"Total CO perturbations:  {len(co_df)}")
print(f"Overlapping pairs:       {len(both)}")
if not both.empty:
    agree = both[both["gf_shift"] > 0].shape[0]
    print(f"Directional agreement:   {agree}/{len(both)} GF positive (towards Normal)")
    print("\nOverlapping pairs:")
    print(both[["cell_type","gene","perturb","gf_shift","co_magnitude"]]
          .sort_values("gf_shift", ascending=False).to_string(index=False))

print(f"\nAll outputs saved to: {OUT}")
