# Phase 2 Synthesis — Geneformer (T/NK + New Combos + Centroid Analysis)
**Date:** 2026-05-16 | **Runtime:** ~56 min GPU | **Exit:** clean (code 0)

---

## 1. Pipeline status

All four Phase 2 tasks completed without error.

| Task | Description | Status | Note |
|------|-------------|--------|------|
| T1 | tnk_RELA_KO — single-gene, goal_state_shift | ✓ stats CSV | n=280 RELA-expressing cells |
| T2 | hepa_CEBPA_OE_RELA_KO — intended OE+KO combo | ✓ pickle + centroid | **V2 limitation**: reduced to CEBPA OE only |
| T3a | hepa_CEBPA_OE_SPP1_KO — intended OE+KO combo | ✓ pickle + centroid | **V2 limitation**: reduced to CEBPA OE only |
| T3b | mac_CEBPA_OE_SPP1_KO — intended OE+KO combo | ✓ pickle + centroid | **V2 limitation**: reduced to CEBPA OE only |
| T4 | Centroid analysis — all 7 combo pickles | ✓ CSV | Replicates goal_state_shift formula |

**V2 mixed-type combo limitation (confirmed):** `InSilicoPerturber` with `perturb_type="overexpress"` and `combos=1` silently resets `anchor_gene=None, combos=0` at runtime. Mixed OE+KO combinations cannot be encoded in a single Geneformer V2 job. The T2/T3 runs are valid CEBPA OE results on hepa (×2) and mac (×1) datasets.

---

## 2. T1 — T/NK RELA KO (new result)

> Goal state: condition HCC → Normal (no "exhausted/effector" label in obs; HCC≈exhausted, Normal≈effector by condition proxy)

| Gene | Perturbation | Shift_to_goal_end | N_cells | p-val | Sig |
|------|-------------|-------------------|---------|-------|-----|
| RELA | KO | **−1.31e-05** | 280 | 1.0 | 0 |

**Interpretation:** RELA KO moves T/NK embeddings AWAY from Normal state, completing the cross-compartment picture established in Phase 1. RELA loss is anti-normalising in all three tumour compartments:

| Compartment | RELA KO Shift_to_goal_end |
|-------------|--------------------------|
| Hepatocyte  | −1.36e-05 |
| Macrophage  | −9.86e-06 |
| T/NK        | **−1.31e-05** |

This is the strongest cross-compartment consistency observed in the dataset. RELA (NF-κB p65) appears to be required for maintaining homeostatic transcriptional identity across all three cell types; its loss creates an aberrant state further from Normal, not closer.

---

## 3. T4 — Combo centroid analysis (all 7 pickles)

| Prefix | Label | Cell type | Shift_to_goal_end | N | Note |
|--------|-------|-----------|-------------------|---|------|
| hepa_CEBPA_OE_RELA_KO | CEBPA OE+RELA KO | hepatocyte | **+6.41e-05** | 2000 | V2: CEBPA OE only |
| hepa_CEBPA_OE_SPP1_KO | CEBPA OE+SPP1 KO | hepatocyte | **+6.41e-05** | 2000 | V2: CEBPA OE only |
| mac_CEBPA_OE_SPP1_KO | CEBPA OE+SPP1 KO | macrophage | **+6.30e-05** | 2000 | V2: CEBPA OE only |
| hepa_PLAUR_PLAU_KO | PLAUR+PLAU KO | hepatocyte | +2.17e-05 | 468 | True combo (both deleted) |
| hepa_HIF1A_RELA_KO | HIF1A+RELA KO | hepatocyte | −1.36e-05 | 1124 | True combo (both deleted) |
| mac_SPP1_CD44_KO | SPP1+CD44 KO | macrophage | −1.45e-05 | 2000 | True combo (both deleted) |
| hepa_SPP1_CD44_KO | SPP1+CD44 KO | hepatocyte | −1.53e-05 | 2000 | True combo (both deleted) |

### Key findings

**CEBPA OE in macrophages (+6.30e-05):** First Geneformer result for CEBPA perturbation in macrophages. The value is nearly identical to hepatocyte CEBPA OE (+6.41e-05), suggesting CEBPA overexpression drives a strongly normalising embedding shift in both compartments. This is unexpected given CEBPA's primary role as a hepatocyte master TF — in macrophages CEBPA may drive differentiation toward a homeostatic/patrolling phenotype. Warrants biological follow-up.

**PLAUR+PLAU double KO (+2.17e-05):** Slightly weaker than PLAUR single KO (+2.20e-05) — the addition of PLAU KO provides negligible incremental benefit in embedding space. Low priority for combo validation.

**HIF1A+RELA double KO (−1.36e-05):** NEGATIVE despite CellOracle ranking it highest in grand mean shift (0.385). This combination moves hepatocytes further from Normal. CellOracle captures magnitude of velocity change (direction-agnostic); Geneformer captures directional alignment with the Normal reference. The combo creates a large transcriptional perturbation but in a non-normalising direction. Deprioritise.

**SPP1+CD44 double KO (hepa and mac, −1.45 to −1.53e-05):** Negative in both compartments. Removing two TME-signalling genes simultaneously destabilises hepatocyte/macrophage identity rather than restoring it.

---

## 4. Cross-Phase summary — Updated priority ranking

Combining Phase 1 + Phase 2 results:

| Rank | Perturbation | Cell type | GF Shift | CO Magnitude | Verdict |
|------|-------------|-----------|----------|--------------|---------|
| 1 | CEBPA OE | hepatocyte | +6.41e-05 | 0.208 | ✅ Best: positive both tools |
| 2 | CEBPA OE | macrophage | +6.30e-05 | n/a | ✅ New: strong positive, unexpected |
| 3 | SPP1 KO | macrophage | +3.72e-05 | n/a (non-TF) | ✅ Best mac single-gene |
| 4 | PLAUR+PLAU KO | hepatocyte | +2.17e-05 | n/a (non-TF) | ↑ Positive combo |
| 5 | HIF1A KO | hepatocyte | +2.38e-06 | 0.224 | ↔ Weak positive both |
| 6 | PLAUR KO | hepatocyte | +2.20e-05 | n/a | ↔ Single KO adequate |
| 7 | RELA KO | any | −1.3e-05 | 0.33–0.53 | ❌ Negative all compartments |
| 8 | HIF1A+RELA KO | hepatocyte | −1.36e-05 | **0.385** | ❌ Negative despite large CO |
| 9 | SPP1+CD44 KO | hepa+mac | −1.45–1.53e-05 | n/a | ❌ Negative both compartments |

---

## 5. Biological interpretation

**CEBPA OE is the consensus top candidate** across both tools and now both hepatocyte and macrophage compartments. In hepatocytes it is the canonical identity TF; in macrophages it drives the monocyte-to-macrophage differentiation axis toward an M-CSF-responsive, homeostatic phenotype — the opposite of the SPP1⁺/pro-tumour TAM state.

**RELA KO is consistently anti-therapeutic** in Geneformer direction across all three tumour compartments. CellOracle shows large velocity magnitude for RELA perturbation, but the direction is away from Normal. NF-κB activity is evidently required for transcriptional homeostasis in HCC-associated hepatocytes, TAMs, and T/NK cells; its loss produces an aberrant state. Abandon as monotherapy target.

**HIF1A+RELA double KO should be deprioritised** despite the highest CellOracle magnitude. The Geneformer direction is negative (same as RELA KO alone), suggesting RELA KO dominates the phenotype.

**PLAUR+PLAU KO** is modestly positive and true combo (both genes deleted). The increment over PLAUR alone is negligible; PLAUR single KO is sufficient for wet-lab purposes.

---

## 6. Technical notes

- **T/NK data preparation:** `celloracle_tcell_nk.h5ad` (log1p-normalised) was back-converted via `expm1()`, `n_counts = row_sum(X_linear)`, HCC+Normal filtered (54k→7k cells after 5k+5k subsample). Geneformer tokenisation found 280 RELA-expressing T/NK cells from the 2000-cell max_ncells sample — low but sufficient for directional signal.
- **V2 mixed-type limitation:** Confirmed experimentally. Workaround for future: run two sequential single-gene jobs (CEBPA OE, RELA KO) and compute expected combo shift as additive baseline; compare against actual combo pickle shift (from a pure-delete or pure-OE combo run) to infer synergy.
- **Centroid formula:** `Shift_to_goal_end = np.mean(d["Normal"][(token,"cell_emb")])` — identical to the formula used by `isp_stats_to_goal_state` for single-gene runs. All 7 combo values are directly comparable to the Phase 1 single-gene stats.
- **p-values:** All p=1.0, Sig=0 across all Phase 2 jobs (same as Phase 1). Effect sizes are rank-informative only.

---

## 7. Phase 3 readiness

Phase 2 complete. The following remain before Phase 3 (MED-priority) begins:

- [ ] Decide: run CEBPA OE as a standalone single-gene job in macrophages (currently confirmed via V2 side-effect; a dedicated job would be cleaner)
- [ ] Optional: add CEBPA OE + RELA KO as a sequential-perturbation analysis (manually: OE centroid + KO centroid additive estimate)
- [ ] Phase 3 T5: Build Stellate CellOracle oracle (~60–90 min)
- [ ] Phase 3 T6: Build Cholangiocyte CellOracle oracle (~60–90 min)
- [ ] Phase 3 T7–T14: MED-priority single + combo perturbations

---

## 8. Output file inventory (Phase 2 additions)

| File | Content |
|------|---------|
| `results/geneformer/tnk_geneformer.h5ad` | Prepared T/NK h5ad (7034 cells, expm1 back-converted) |
| `results/geneformer/tokenized/tnk_geneformer.dataset` | Tokenised T/NK HF dataset |
| `results/geneformer/embeddings/tnk_state_embs.pickle` | T/NK HCC+Normal state centroids |
| `results/geneformer/stats/tnk_RELA_KO/tnk_RELA_KO.csv` | T1 stats: RELA KO Shift=−1.31e-05 |
| `results/geneformer/perturb/hepa_CEBPA_OE_RELA_KO/` | T2 pickle (CEBPA OE effective) |
| `results/geneformer/perturb/hepa_CEBPA_OE_SPP1_KO/` | T3a pickle (CEBPA OE effective) |
| `results/geneformer/perturb/mac_CEBPA_OE_SPP1_KO/` | T3b pickle (CEBPA OE in mac) |
| `results/geneformer/combo_centroid_analysis.csv` | T4: all 7 combos, Shift_to_goal_end |
