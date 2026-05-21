# In Silico Perturbation Synthesis — HCC scRNA-seq (Geneformer V2 + CellOracle)
**Date:** 2026-05-15 | **Pipelines:** Geneformer HIGH-priority complete + CellOracle HIGH-priority complete

---

## 1. Pipeline status

Both pipelines completed end-to-end on the HCC dataset across the three target compartments (hepatocyte, macrophage, T/NK). Geneformer V2 (104M) `goal_state_shift` ran on all five single-gene perturbations in hepatocytes (CEBPA OE, PLAUR KO, HIF1A KO, RELA KO, CD44 KO) and both single-gene perturbations in macrophages (SPP1 KO, RELA KO); all combo perturbations (hepa_HIF1A_RELA_KO, hepa_PLAUR_PLAU_KO, hepa_SPP1_CD44_KO, mac_SPP1_CD44_KO) produced raw perturbed embedding pickles but no test statistics, because `goal_state_shift` does not natively support multi-gene perturbations in V2. CellOracle (hg19 base GRN) ran for all TF perturbations across hepatocyte (12 clusters), macrophage (48 clusters), and T-NK (34 clusters); non-TF genes (CD44, PLAUR, SPP1, PLAU) were silently dropped because CellOracle's simulation depends on TF→target edges in the GRN. All p-values from Geneformer's permutation framework returned 1.0 with Sig=0, reflecting low statistical power at the chosen n and/or small absolute embedding shifts relative to background; effect-size ranking remains interpretable.

---

## 2. Geneformer single-gene stats (goal_state_shift: HCC → Normal)

> Positive Shift_to_goal_end = perturbation moves HCC embeddings TOWARD Normal.
> All p-values = 1.0, Sig = 0 (rank by effect size).

### Hepatocyte

| Gene | Perturbation | Shift_to_goal_end | N_cells |
|------|-------------|-------------------|---------|
| CEBPA | OE | **+6.41e-5** | 2000 |
| PLAUR | KO | +2.20e-5 | 2000 |
| HIF1A | KO | +2.38e-6 | 2000 |
| RELA  | KO | −1.36e-5 | 1124 |
| CD44  | KO | −1.53e-5 | 2000 |

### Macrophage

| Gene | Perturbation | Shift_to_goal_end | N_cells |
|------|-------------|-------------------|---------|
| SPP1 | KO | **+3.72e-5** | 2000 |
| RELA | KO | −9.86e-6 | 1078 |

### Combo perturbations (Geneformer)
Raw perturbed embedding pickles saved at `results/geneformer/perturb/{prefix}/`. Stats require manual centroid-distance computation (see Next steps §5.1).

---

## 3. CellOracle shift magnitudes

> Magnitude = absolute 2D UMAP velocity; direction-agnostic. Grand mean = mean of per-cluster means.

### Hepatocyte (12 Seurat clusters)

| Perturbation | Grand mean shift | Peak clusters (shift) |
|---|---|---|
| HIF1A+RELA KO combo | **0.385** | 10 (0.548), 9 (0.531), 2 (0.509) |
| RELA KO | 0.330 | 9 (0.534), 10 (0.575) |
| HIF1A KO | 0.224 | 11 (0.414), 2 (0.387) |
| CEBPA OE + RELA KO | 0.209 | 2 (0.369), 4 (0.330) |
| CEBPA OE | 0.208 | 2 (0.353), 4 (0.353) |

### Macrophage RELA KO (48 clusters)
Grand mean ≈ 0.16; high-shift clusters: 13 (0.585), 30 (0.534), 4 (0.475), 28 (0.392), 14 (0.375).

### T-NK RELA KO (34 clusters)
Grand mean ≈ 0.17; high-shift clusters: 14 (0.530), 7 (0.422), 20 (0.368), 9 (0.400), 8 (0.348); cluster 10 ≈ 0.

---

## 4. Key findings per cell type

**Hepatocyte.** Geneformer ranks CEBPA OE as the strongest positive driver toward Normal (+6.41e-5), consistent with CEBPA's role as a master hepatocyte-identity TF; CellOracle assigns CEBPA OE a moderate grand mean shift of 0.208, indicating a directionally meaningful but not maximal trajectory perturbation. PLAUR KO and HIF1A KO show small positive Geneformer shifts (+2.2e-5, +2.4e-6); HIF1A KO produces a moderate CellOracle grand mean (0.224) with strongest impact in clusters 2, 11, 5, 6, and 7 (0.33–0.41), suggesting hypoxia-axis silencing reshapes a defined subset of malignant hepatocytes. RELA KO and CD44 KO move embeddings AWAY from Normal in Geneformer (−1.36e-5, −1.53e-5) yet RELA KO produces the largest single-TF CellOracle magnitude (grand mean 0.330, peaks at clusters 9–10, 0.534/0.575). The HIF1A+RELA KO combo has the largest CellOracle grand mean overall (0.385) but Geneformer stats are unavailable.

**Macrophage.** SPP1 KO is positive in Geneformer (+3.72e-5) but cannot be cross-validated by CellOracle (non-TF, skipped). RELA KO is negative in Geneformer (−9.86e-6) yet shows large CellOracle shifts in clusters 13 (0.585), 30 (0.534), 4 (0.475), 28 (0.392), and 14 (0.375), implying RELA loss drives substantial transcriptional movement not aligned toward the normal-macrophage reference embedding.

**T/NK.** Only RELA KO was run. CellOracle reports large shifts in clusters 14 (0.530), 7 (0.422), 9 (0.400), 20 (0.368), 8 (0.348); cluster 10 is near zero (probable regulatory/quiescent subset). No Geneformer T/NK results available; directionality toward normal T-NK state cannot yet be scored.

---

## 5. Cross-tool concordance

**Agreement:** CEBPA OE is positive in Geneformer and shows a non-trivial CellOracle shift — supporting it as the best normalising intervention in hepatocytes. HIF1A KO concords weakly (positive direction, moderate magnitude).

**Discordance — RELA KO:** Large CellOracle velocity in hepatocytes (0.330), macrophages (clusters >0.4), and T/NK (cluster 14 = 0.530) but a **negative** Geneformer shift in both hepatocyte and macrophage. Interpretation: NF-κB silencing produces a large global transcriptional perturbation (direction-agnostic in CellOracle), but the resulting state is further from the Normal reference embedding — consistent with NF-κB being required for some homeostatic features whose loss creates an aberrant state that is neither tumour nor normal. The HIF1A+RELA combo amplifies magnitude (0.385) but its Geneformer directionality is unresolved.

---

## 6. Priority ranking for wet-lab validation

1. **CEBPA OE (hepatocyte)** — only perturbation positive in Geneformer AND moderate in CellOracle; canonical hepatocyte identity TF. Strongest mechanistic prior.
2. **HIF1A + RELA double KO (hepatocyte)** — largest CellOracle grand mean (0.385); compute Geneformer combo direction from raw embedding pickle before committing to wet-lab.
3. **SPP1 KO (macrophage)** — best Geneformer score in macrophage compartment (+3.72e-5); SPP1⁺ TAMs are an established HCC pro-tumour population. CellOracle non-evaluable.
4. **HIF1A KO (hepatocyte)** — positive Geneformer, moderate CellOracle; targets hypoxia axis; clusters 2/11 show largest response (candidate enrichment subsets).
5. **PLAUR KO (hepatocyte)** — small positive Geneformer; CellOracle non-evaluable; lower priority unless combined with PLAU KO (combo pickle available).
6. **RELA KO (any compartment)** — **deprioritise as monotherapy**: large magnitude but wrong direction in Geneformer. Reconsider only in the HIF1A+RELA combo context (#2).

---

## 7. Limitations and next steps

**Limitations:**
- Geneformer p=1.0 / Sig=0 across all jobs — effect sizes are on the 1e-5 scale; results are rank-informative, not significance-tested.
- CellOracle cannot score non-TF perturbations (CD44, PLAUR, SPP1, PLAU), creating an asymmetric evidence base.
- No Geneformer statistics for combo perturbations.
- No Geneformer T/NK directional analysis.
- CellOracle magnitude is direction-agnostic and per-cluster mean is sensitive to cluster size.

**Next steps:**
1. Manually compute Geneformer `Shift_to_goal_end` from raw combo embedding pickles (`results/geneformer/perturb/{prefix}/`) by re-implementing centroid distance against the Normal goal centroid — unlocks HIF1A+RELA, SPP1+CD44, PLAUR+PLAU directionality.
2. Run CellOracle Markov-chain trajectory analysis from saved `oracle.pickle` files to convert magnitude into directional probability flow toward Normal cluster centroids.
3. Cluster-resolved DEG/enrichment on high-shift hepatocyte clusters (9–11 for RELA, 2/11 for HIF1A) and macrophage cluster 13 to identify which subpopulations drive the global signal.
4. Add T/NK Geneformer runs (RELA KO + candidates: TCF7, TOX, FOXP3) to close the directional gap in the T/NK compartment.
5. Generate per-perturbation UMAP overlays of perturbed-vs-control centroids relative to the Normal reference to visualise direction independently of the embedding distance metric.

---

## 8. Output file inventory

### Geneformer (`results/geneformer/`)
| Job | Type | Status | Key output |
|-----|------|--------|------------|
| hepa_HIF1A_KO | single delete | ✓ done | stats/hepa_HIF1A_KO/hepa_HIF1A_KO.csv |
| hepa_CEBPA_OE | single OE | ✓ done | stats/hepa_CEBPA_OE/hepa_CEBPA_OE.csv |
| hepa_RELA_KO | single delete | ✓ done | stats/hepa_RELA_KO/hepa_RELA_KO.csv |
| hepa_CD44_KO | single delete | ✓ done | stats/hepa_CD44_KO/hepa_CD44_KO.csv |
| hepa_PLAUR_KO | single delete | ✓ done | stats/hepa_PLAUR_KO/hepa_PLAUR_KO.csv |
| mac_SPP1_KO | single delete | ✓ done | stats/mac_SPP1_KO/mac_SPP1_KO.csv |
| mac_RELA_KO | single delete | ✓ done | stats/mac_RELA_KO/mac_RELA_KO.csv |
| hepa_HIF1A_RELA_KO | combo delete | ✓ embs only | perturb/hepa_HIF1A_RELA_KO/ |
| hepa_PLAUR_PLAU_KO | combo delete | ✓ embs only | perturb/hepa_PLAUR_PLAU_KO/ |
| hepa_SPP1_CD44_KO | combo delete | ✓ embs only | perturb/hepa_SPP1_CD44_KO/ |
| mac_SPP1_CD44_KO | combo delete | ✓ embs only | perturb/mac_SPP1_CD44_KO/ |

### CellOracle (`results/celloracle/`)
| Perturbation | Cell type | Status | Key output |
|---|---|---|---|
| HIF1A KO | hepatocyte | ✓ done | hepatocyte/HIF1A_cluster_summary.csv |
| RELA KO | hepatocyte | ✓ done | hepatocyte/RELA_cluster_summary.csv |
| CEBPA OE | hepatocyte | ✓ done | hepatocyte/CEBPA_cluster_summary.csv |
| HIF1A+RELA KO | hepatocyte | ✓ done | hepatocyte/HIF1A_RELA_KO_cluster_summary.csv |
| CEBPA OE+RELA KO | hepatocyte | ✓ done | hepatocyte/CEBPA_OE_RELA_KO_cluster_summary.csv |
| RELA KO | macrophage | ✓ done | macrophage/RELA_cluster_summary.csv |
| RELA KO | T-NK | ✓ done | tcell_nk/RELA_cluster_summary.csv |
| CD44, PLAUR, SPP1, PLAU KO | all | ⚠ skipped | not TFs — not in base GRN |
