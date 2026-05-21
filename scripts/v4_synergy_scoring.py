"""
V4 — Combinatorial synergy scoring.

For each combo perturbation, computes:
  GF synergy ratio  = combo_shift / best_single_shift  (best = closest to goal)
  CO synergy ratio  = combo_grand_mean / max(single_A_grand_mean, single_B_grand_mean)
  Additive expected = single_A + single_B  (GF; sign-aware)
  Synergy deviation = combo - additive_expected  (GF)

V2-limited combos (where anchor_gene was silently dropped) are flagged — their
GF combo value equals one single-gene run, so GF synergy is undefined.

True GF double-KO combos (both in genes_to_perturb, anchor=None):
  PLAUR+PLAU KO, HIF1A+RELA KO, SPP1+CD44 KO (×2)
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

OUT = "c:/KSBS/Geneformer/results/validation/V4_synergy"
os.makedirs(OUT, exist_ok=True)

# ── GF single-gene shifts ──────────────────────────────────────────────────────
GF_SINGLE = {
    ("hepatocyte", "HIF1A"):  2.38e-06,
    ("hepatocyte", "CEBPA"):  6.41e-05,
    ("hepatocyte", "RELA"):  -1.36e-05,
    ("hepatocyte", "CD44"):  -1.53e-05,
    ("hepatocyte", "PLAUR"):  2.20e-05,
    ("hepatocyte", "MDK"):    1.68e-05,
    ("hepatocyte", "NDRG1"): -4.20e-06,
    ("hepatocyte", "NFKB1"): -4.88e-06,
    ("hepatocyte", "RELB"):  -1.16e-05,
    ("hepatocyte", "RFXAP"):  5.90e-06,
    ("macrophage", "RELA"):  -9.86e-06,
    ("macrophage", "SPP1"):   3.72e-05,
    ("macrophage", "RELB"):  -1.77e-06,
    ("macrophage", "RFXAP"): -9.92e-06,
    ("macrophage", "NFKB1"):  9.66e-06,
    ("t_nk",       "RELA"):  -1.31e-05,
    ("t_nk",       "NCL"):    2.27e-05,
    ("cholangiocyte", "MDK"):  1.23e-07,
}

# ── CO single-gene grand means ─────────────────────────────────────────────────
CO_SINGLE = {
    ("hepatocyte", "CEBPA"):  0.2082,
    ("hepatocyte", "HIF1A"):  0.2244,
    ("hepatocyte", "RELA"):   0.3465,
    ("hepatocyte", "RELB"):   0.1113,
    ("hepatocyte", "NFKB1"):  0.2494,
    ("macrophage", "RELA"):   0.1480,
    ("macrophage", "RELB"):   0.0806,
    ("macrophage", "NFKB1"):  0.2580,
    ("stellate",   "RELA"):   0.0833,
    ("stellate",   "RELB"):   0.0355,
    ("stellate",   "NFKB1"):  0.1384,
    ("stellate",   "HIF1A"):  0.0481,
    ("stellate",   "CEBPA"):  0.0180,
    ("cholangiocyte", "RELA"):   0.0976,
    ("cholangiocyte", "RELB"):   0.0344,
    ("cholangiocyte", "NFKB1"):  0.1539,
    ("cholangiocyte", "HIF1A"):  0.0683,
    ("cholangiocyte", "CEBPA"):  0.0509,
    ("t_nk",       "RELA"):   0.1589,
}

# ── Combo definitions ──────────────────────────────────────────────────────────
# (prefix, label, cell_type, gene_A, gene_B, gf_true_combo, co_available)
COMBOS = [
    # ── TRUE GF double-KO (both genes in genes_to_perturb) ──
    ("hepa_PLAUR_PLAU_KO",   "PLAUR+PLAU KO",    "hepatocyte", "PLAUR", "PLAU",  True,  False),
    ("hepa_HIF1A_RELA_KO",   "HIF1A+RELA KO",    "hepatocyte", "HIF1A", "RELA",  True,  True),
    ("mac_SPP1_CD44_KO",     "SPP1+CD44 KO",     "macrophage", "SPP1",  "CD44",  True,  False),
    ("hepa_SPP1_CD44_KO",    "SPP1+CD44 KO",     "hepatocyte", "SPP1",  "CD44",  True,  False),
    # ── V2-limited GF (anchor dropped — combo = one gene only) ──
    ("hepa_CEBPA_OE_RELA_KO", "CEBPA OE+RELA KO", "hepatocyte", "CEBPA", "RELA", False, True),
    ("hepa_CEBPA_OE_SPP1_KO", "CEBPA OE+SPP1 KO", "hepatocyte", "CEBPA", "SPP1", False, False),
    ("mac_CEBPA_OE_SPP1_KO",  "CEBPA OE+SPP1 KO", "macrophage", "CEBPA", "SPP1", False, False),
    ("hepa_HIF1A_NDRG1_KO",  "HIF1A+NDRG1 KO",   "hepatocyte", "HIF1A", "NDRG1",False, False),
    ("hepa_RELA_RELB_KO",    "RELA+RELB KO",     "hepatocyte", "RELA",  "RELB",  False, True),
    ("mac_RELA_RELB_KO",     "RELA+RELB KO",     "macrophage", "RELA",  "RELB",  False, True),
    ("hepa_HIF1A_PLAUR_KO",  "HIF1A+PLAUR KO",   "hepatocyte", "HIF1A", "PLAUR", False, False),
    ("hepa_RFXAP_SPP1_KO",   "RFXAP+SPP1 KO",    "hepatocyte", "RFXAP", "SPP1",  False, False),
]

# GF combo shifts
GF_COMBO = {
    "hepa_CEBPA_OE_RELA_KO":  6.413e-05,
    "hepa_CEBPA_OE_SPP1_KO":  6.413e-05,
    "mac_CEBPA_OE_SPP1_KO":   6.298e-05,
    "hepa_PLAUR_PLAU_KO":      2.171e-05,
    "hepa_HIF1A_RELA_KO":     -1.360e-05,
    "mac_SPP1_CD44_KO":       -1.450e-05,
    "hepa_SPP1_CD44_KO":      -1.526e-05,
    "hepa_HIF1A_NDRG1_KO":   -4.199e-06,
    "hepa_RELA_RELB_KO":      -1.163e-05,
    "mac_RELA_RELB_KO":       -1.768e-06,
    "hepa_HIF1A_PLAUR_KO":     2.196e-05,
    "hepa_RFXAP_SPP1_KO":      5.897e-06,
}

# CO combo grand means
CO_COMBO = {
    "hepa_CEBPA_OE_RELA_KO": 0.2088,
    "hepa_HIF1A_RELA_KO":    0.3852,
    "hepa_RELA_RELB_KO":     0.3587,
    "mac_RELA_RELB_KO":      0.1518,
}


def gf_synergy(prefix, cell, gene_a, gene_b, is_true_combo):
    combo = GF_COMBO.get(prefix)
    sa    = GF_SINGLE.get((cell, gene_a))
    sb    = GF_SINGLE.get((cell, gene_b))
    if combo is None:
        return None, None, None, None, "no combo data"
    if not is_true_combo:
        return combo, sa, sb, None, "V2_limited"
    if sa is None and sb is None:
        return combo, None, None, None, "missing both singles"
    # Additive baseline
    additive = (sa or 0) + (sb or 0)
    deviation = combo - additive
    # Synergy ratio: combo vs the single that is most beneficial
    best = max((sa or -np.inf), (sb or -np.inf))
    ratio = (combo / best) if best != 0 else None
    note = "true_combo" if (sa is not None and sb is not None) else "partial_singles"
    return combo, sa, sb, ratio, note


def co_synergy(prefix, cell, gene_a, gene_b, co_avail):
    combo = CO_COMBO.get(prefix)
    sa    = CO_SINGLE.get((cell, gene_a))
    sb    = CO_SINGLE.get((cell, gene_b))
    if not co_avail or combo is None:
        return None, None, None, None, "CO_not_available"
    best = max(sa or 0, sb or 0)
    ratio = (combo / best) if best > 0 else None
    note = "CO_true" if (sa is not None and sb is not None) else "partial_singles"
    return combo, sa, sb, ratio, note


rows = []
for prefix, label, cell, gene_a, gene_b, gf_true, co_avail in COMBOS:
    gf_combo, gf_sa, gf_sb, gf_ratio, gf_note = gf_synergy(prefix, cell, gene_a, gene_b, gf_true)
    co_combo, co_sa, co_sb, co_ratio, co_note  = co_synergy(prefix, cell, gene_a, gene_b, co_avail)

    # Additive GF (only when both singles known and true combo)
    if gf_true and gf_sa is not None and gf_sb is not None:
        gf_additive = gf_sa + gf_sb
        gf_deviation = gf_combo - gf_additive
    else:
        gf_additive = gf_deviation = None

    rows.append({
        "Combo":            label,
        "Cell_type":        cell,
        "Genes":            f"{gene_a}+{gene_b}",
        "GF_true_combo":    gf_true,
        "GF_combo":         gf_combo,
        "GF_single_A":      gf_sa,
        "GF_single_B":      gf_sb,
        "GF_additive_pred": gf_additive,
        "GF_deviation":     gf_deviation,
        "GF_synergy_ratio": gf_ratio,
        "GF_note":          gf_note,
        "CO_combo":         co_combo,
        "CO_single_A":      co_sa,
        "CO_single_B":      co_sb,
        "CO_synergy_ratio": co_ratio,
        "CO_note":          co_note,
    })

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/synergy_scores.csv", index=False)
print("\n=== SYNERGY SCORES ===")
print(df[["Combo","Cell_type","GF_note","GF_synergy_ratio","GF_deviation","CO_synergy_ratio"]].to_string())


# ── Figure 1: True GF combos — waterfall of combo vs additive vs best single ──
true_combos = df[df["GF_true_combo"] & df["GF_synergy_ratio"].notna()].copy()

if not true_combos.empty:
    fig, axes = plt.subplots(1, len(true_combos), figsize=(4 * len(true_combos), 5))
    if len(true_combos) == 1:
        axes = [axes]
    scale = 1e5

    for ax, (_, row) in zip(axes, true_combos.iterrows()):
        labels = [f"{row['Genes'].split('+')[0]}\nsingle", f"{row['Genes'].split('+')[1]}\nsingle",
                  "Additive\nexpected", "Observed\ncombo"]
        values = [row["GF_single_A"] * scale if row["GF_single_A"] is not None else 0,
                  row["GF_single_B"] * scale if row["GF_single_B"] is not None else 0,
                  row["GF_additive_pred"] * scale if row["GF_additive_pred"] is not None else 0,
                  row["GF_combo"] * scale]
        colors = ["#4ade80" if v > 0 else "#f87171" for v in values]
        bars = ax.bar(labels, values, color=colors, edgecolor="white", linewidth=1.2, width=0.6)
        ax.axhline(0, color="white", lw=0.8, alpha=0.5)
        ax.set_title(f"{row['Combo']}\n{row['Cell_type']}", fontsize=10, fontweight="bold", color="white")
        ax.set_ylabel("GF Shift_to_goal_end (×10⁻⁵)", color="white")
        ax.tick_params(colors="white")
        for spine in ax.spines.values():
            spine.set_edgecolor("#252840")
        ax.set_facecolor("#13151f")
        if row["GF_synergy_ratio"] is not None:
            ax.annotate(f"Ratio={row['GF_synergy_ratio']:.2f}", xy=(0.5, 0.02),
                        xycoords="axes fraction", ha="center", fontsize=9, color="#a78bfa")
    fig.patch.set_facecolor("#0c0e16")
    fig.suptitle("V4 — GF True Double-KO: Observed vs Additive", color="white", fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(f"{OUT}/gf_true_combo_synergy.png", dpi=150, bbox_inches="tight", facecolor="#0c0e16")
    plt.close()
    print(f"\nSaved: gf_true_combo_synergy.png")


# ── Figure 2: CO synergy ratios — bar chart ────────────────────────────────────
co_rows = df[df["CO_synergy_ratio"].notna()].copy()

if not co_rows.empty:
    fig, ax = plt.subplots(figsize=(8, 4))
    colors = ["#4ade80" if r >= 1.0 else "#f87171" for r in co_rows["CO_synergy_ratio"]]
    bars = ax.barh(
        co_rows.apply(lambda r: f"{r['Combo']}\n({r['Cell_type']})", axis=1),
        co_rows["CO_synergy_ratio"],
        color=colors, edgecolor="white", linewidth=0.8
    )
    ax.axvline(1.0, color="#a78bfa", lw=1.5, ls="--", label="Additivity (ratio=1.0)")
    ax.set_xlabel("CO Synergy Ratio (combo / best single)", color="white")
    ax.set_title("V4 — CellOracle Combo Synergy Ratios", color="white", fontweight="bold")
    ax.tick_params(colors="white")
    ax.set_facecolor("#13151f")
    fig.patch.set_facecolor("#0c0e16")
    for spine in ax.spines.values():
        spine.set_edgecolor("#252840")
    ax.legend(facecolor="#13151f", labelcolor="white", framealpha=0.8)
    plt.tight_layout()
    fig.savefig(f"{OUT}/co_synergy_ratios.png", dpi=150, bbox_inches="tight", facecolor="#0c0e16")
    plt.close()
    print(f"Saved: co_synergy_ratios.png")


# ── Figure 3: Summary table heatmap ───────────────────────────────────────────
summary_rows = []
for _, row in df.iterrows():
    gf_val = row["GF_synergy_ratio"] if row["GF_note"] == "true_combo" else None
    co_val = row["CO_synergy_ratio"]
    if gf_val is not None or co_val is not None:
        summary_rows.append({
            "Combo": f"{row['Combo']} ({row['Cell_type'][:4]})",
            "GF synergy": gf_val,
            "CO synergy": co_val,
        })

if summary_rows:
    sm = pd.DataFrame(summary_rows).set_index("Combo")
    fig, ax = plt.subplots(figsize=(5, max(3, len(sm) * 0.55)))
    cmap = sns.diverging_palette(10, 130, as_cmap=True)
    sm_vals = sm.astype(float)
    mask = sm_vals.isna()
    sns.heatmap(sm_vals, annot=True, fmt=".2f", cmap=cmap, center=1.0, vmin=0.3, vmax=1.7,
                linewidths=0.5, ax=ax, mask=mask,
                annot_kws={"size": 9}, cbar_kws={"label": "Synergy ratio (>1=synergy)"})
    ax.set_title("V4 — Synergy Ratio Heatmap\n(ratio > 1 = synergy, = 1 = additive, < 1 = antagonism)",
                 fontsize=10, pad=12)
    plt.tight_layout()
    fig.savefig(f"{OUT}/synergy_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: synergy_heatmap.png")


# ── Print biological interpretation ───────────────────────────────────────────
print("\n=== BIOLOGICAL INTERPRETATION ===")
for _, row in df.iterrows():
    if row["GF_note"] == "V2_limited":
        print(f"[V2 limited] {row['Combo']} ({row['Cell_type']}): GF synergy undefined (anchor dropped)")
    elif row["GF_note"] == "true_combo" and row["GF_synergy_ratio"] is not None:
        r = row["GF_synergy_ratio"]
        if r > 1.1:
            verdict = "SYNERGISTIC"
        elif r > 0.9:
            verdict = "ADDITIVE"
        else:
            verdict = "ANTAGONISTIC"
        print(f"[GF true] {row['Combo']} ({row['Cell_type']}): ratio={r:.3f} -> {verdict}")
    if row["CO_synergy_ratio"] is not None:
        r = row["CO_synergy_ratio"]
        verdict = "SYNERGISTIC" if r > 1.1 else ("ADDITIVE" if r > 0.9 else "ANTAGONISTIC")
        print(f"[CO]       {row['Combo']} ({row['Cell_type']}): ratio={r:.3f} -> {verdict}")

print(f"\nV4 complete. Outputs in {OUT}")
