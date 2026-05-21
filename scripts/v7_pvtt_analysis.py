"""
V7 analysis — compare GF shifts across disease conditions.

Reads stats CSVs from the V7 Docker run and the existing HCC results.
Produces cross-condition comparison figures.

Run locally: python scripts/v7_pvtt_analysis.py
"""

import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

STATS = "c:/KSBS/Geneformer/results/geneformer/stats"
OUT   = "c:/KSBS/Geneformer/results/validation/V7_pvtt"
os.makedirs(OUT, exist_ok=True)

# ── Reference HCC shifts (from existing Phase 3 runs) ─────────────────────────
HCC_SHIFTS = {
    "NFKB1": {"condition": "HCC", "shift": 9.66e-06,  "n": 2000, "prefix": "mac_NFKB1_KO"},
    "RELA":  {"condition": "HCC", "shift": -1.04e-05, "n": 2000, "prefix": "mac_RELA_KO"},
}

CONDITION_COLORS = {
    "HCC":       "#e63946",
    "Cirrhosis": "#f4a261",
    "NAFLD":     "#2a9d8f",
    "NASH":      "#457b9d",
    "Normal":    "#6db87a",
}

# ── Load V7 stats ──────────────────────────────────────────────────────────────
rows = []

# Add HCC baseline
for gene, info in HCC_SHIFTS.items():
    rows.append({"gene": gene, "condition": "HCC", "shift": info["shift"], "n": info["n"]})

# Load V7 new results
for prefix_pattern in ["mac_NFKB1_KO_*", "mac_RELA_KO_*"]:
    for stats_dir in sorted(glob.glob(f"{STATS}/{prefix_pattern}")):
        prefix = os.path.basename(stats_dir)
        csv_path = f"{stats_dir}/{prefix}.csv"
        if not os.path.exists(csv_path):
            print(f"WARNING: Missing {csv_path}")
            continue
        df = pd.read_csv(csv_path)
        if df.empty:
            print(f"WARNING: Empty {csv_path}")
            continue
        # Parse gene and condition from prefix e.g. mac_NFKB1_KO_cirrhosis
        parts = prefix.split("_")   # ['mac', 'NFKB1', 'KO', 'cirrhosis']
        gene = parts[1]
        condition_raw = parts[3]
        # Normalize condition label: Cirrhosis, NAFLD, NASH
        upper = condition_raw.upper()
        if upper in ("NAFLD", "NASH"):
            condition = upper
        else:
            condition = condition_raw.capitalize()

        shift = float(df["Shift_to_goal_end"].iloc[0])
        n     = int(df["N_Detections"].iloc[0])
        rows.append({"gene": gene, "condition": condition, "shift": shift, "n": n, "prefix": prefix})

df_all = pd.DataFrame(rows)
df_all.to_csv(f"{OUT}/v7_cross_condition_shifts.csv", index=False)
print(f"Loaded {len(df_all)} entries:\n{df_all.to_string(index=False)}")

if len(df_all) <= 2:
    print("\nNo V7 results found yet — Docker job may still be running.")
    print("Re-run this script after the Docker container finishes.")
    exit(0)

# ── Figure 1: Grouped bar chart — shift per gene x condition ──────────────────
genes = df_all["gene"].unique()
conditions = ["HCC", "Cirrhosis", "NAFLD", "NASH"]
conditions = [c for c in conditions if c in df_all["condition"].values]

n_genes = len(genes)
n_conds = len(conditions)
x = np.arange(n_genes)
width = 0.8 / n_conds

fig, ax = plt.subplots(figsize=(9, 5))
ax.axhline(0, color="black", lw=0.8)

for i, cond in enumerate(conditions):
    vals = []
    for gene in genes:
        sub = df_all[(df_all["gene"] == gene) & (df_all["condition"] == cond)]
        vals.append(float(sub["shift"].iloc[0]) if not sub.empty else np.nan)
    offset = (i - n_conds / 2 + 0.5) * width
    color  = CONDITION_COLORS.get(cond, "#888")
    bars   = ax.bar(x + offset, vals, width * 0.92, color=color, label=cond,
                    edgecolor="white", lw=0.4)
    for bar, v in zip(bars, vals):
        if not np.isnan(v):
            va = "bottom" if v >= 0 else "top"
            ax.text(bar.get_x() + bar.get_width()/2, v,
                    f"{v:.1e}", ha="center", va=va, fontsize=6.5, rotation=90)

ax.set_xticks(x)
ax.set_xticklabels([f"{g} KO" for g in genes], fontsize=11)
ax.set_ylabel("GF Shift-to-Goal (HCC->Normal reference)", fontsize=10)
ax.set_title("V7 Cross-Condition Validation: Macrophage Perturbations\n"
             "Positive = toward Normal, Negative = away from Normal", fontsize=11)
ax.legend(fontsize=9, title="Condition", framealpha=0.8)
plt.tight_layout()
fig.savefig(f"{OUT}/v7_grouped_bar.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: v7_grouped_bar.png")

# ── Figure 2: Line plot — shift across disease progression ────────────────────
# Order: Normal < NAFLD < NASH < Cirrhosis < HCC (approximate disease severity)
severity_order = ["NAFLD", "NASH", "Cirrhosis", "HCC"]
severity_order = [c for c in severity_order if c in df_all["condition"].values]

fig, ax = plt.subplots(figsize=(8, 5))
ax.axhline(0, color="grey", lw=0.8, ls="--")

gene_markers = {"NFKB1": "o", "RELA": "s"}
gene_colors  = {"NFKB1": "#e63946", "RELA": "#457b9d"}

for gene in genes:
    xs, ys = [], []
    for cond in severity_order:
        sub = df_all[(df_all["gene"] == gene) & (df_all["condition"] == cond)]
        if not sub.empty:
            xs.append(cond)
            ys.append(float(sub["shift"].iloc[0]))
    if xs:
        ax.plot(xs, ys, marker=gene_markers.get(gene, "o"),
                color=gene_colors.get(gene, "#888"),
                lw=2, ms=8, label=f"{gene} KO", zorder=5)
        for x_val, y_val in zip(xs, ys):
            ax.annotate(f"{y_val:.1e}", (x_val, y_val),
                        xytext=(5, 5), textcoords="offset points", fontsize=7)

ax.set_xlabel("Disease Condition (approximate severity)", fontsize=10)
ax.set_ylabel("GF Shift-to-Goal (HCC->Normal reference)", fontsize=10)
ax.set_title("V7 Shift Across Disease Progression\n(macrophage perturbations)", fontsize=11)
ax.legend(fontsize=9, framealpha=0.8)
plt.tight_layout()
fig.savefig(f"{OUT}/v7_disease_progression.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("Saved: v7_disease_progression.png")

# ── Summary ────────────────────────────────────────────────────────────────────
print("\n=== V7 CROSS-CONDITION SUMMARY ===")
print("Note: PVTT absent from dataset; Cirrhosis used as advanced liver disease proxy")
print()
for gene in genes:
    hcc_row = df_all[(df_all["gene"] == gene) & (df_all["condition"] == "HCC")]
    hcc_val = float(hcc_row["shift"].iloc[0]) if not hcc_row.empty else np.nan
    print(f"{gene} KO:")
    for cond in severity_order:
        sub = df_all[(df_all["gene"] == gene) & (df_all["condition"] == cond)]
        if not sub.empty:
            v = float(sub["shift"].iloc[0])
            consistent = ("SAME DIR" if (v > 0) == (hcc_val > 0) else "OPPOSITE")
            print(f"  {cond:12s}: {v:+.3e}  [{consistent} vs HCC]")

print(f"\nAll outputs: {OUT}")
