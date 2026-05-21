"""
Geneformer Phase 3 — MED-priority in silico perturbation.
Runs inside geneformer:local Docker container.

Tasks:
  T5  - New single-gene KOs: hepa_NDRG1, hepa_RELB, mac_RELB,
                              hepa_MDK, hepa_RFXAP, mac_RFXAP
  T6  - Cholangiocyte prep + tokenize + state embs + chol_MDK_KO
  T7  - Combo KO+KO jobs (delete+delete, combos=1):
          hepa_HIF1A_NDRG1_KO, hepa_RELA_RELB_KO, mac_RELA_RELB_KO,
          hepa_HIF1A_PLAUR_KO, hepa_RFXAP_SPP1_KO
  T8  - Extended centroid analysis (all Phase 2 combos + all Phase 3 combos)

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \\
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \\
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \\
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \\
  geneformer:local python /work/scripts/run_geneformer_phase3.py
"""

import os, shutil, pickle, logging, random
import anndata as ad
import numpy as np
import scipy.sparse as sp
import pandas as pd
from geneformer import (
    TranscriptomeTokenizer,
    EmbExtractor,
    InSilicoPerturber,
    InSilicoPerturberStats,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_phase3")

# ── paths ──────────────────────────────────────────────────────────────────────
DATA        = "/work/data"
OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
TMP         = "/tmp/gf_phase3"

TOK_DIR     = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [TOK_DIR, PERTURB_DIR, STATS_DIR, EMBS_DIR, TMP]:
    os.makedirs(d, exist_ok=True)

random.seed(42)
np.random.seed(42)

# ── Ensembl IDs ────────────────────────────────────────────────────────────────
ENSEMBL = {
    "HIF1A":  "ENSG00000100644",
    "CEBPA":  "ENSG00000245848",
    "RELA":   "ENSG00000173039",
    "SPP1":   "ENSG00000118785",
    "CD44":   "ENSG00000026508",
    "PLAUR":  "ENSG00000011422",
    "PLAU":   "ENSG00000122861",
    # Phase 3 additions
    "MDK":    "ENSG00000110492",
    "NDRG1":  "ENSG00000104419",
    "RFXAP":  "ENSG00000133111",
    "RELB":   "ENSG00000104856",
    "NFKB1":  "ENSG00000109320",
}

# ── helpers ────────────────────────────────────────────────────────────────────
def _stage(h5ad_path, tag):
    d = f"{TMP}/{tag}"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    shutil.copy(h5ad_path, f"{d}/{tag}.h5ad")
    return d


def tokenize(h5ad_path, prefix):
    dataset_path = f"{TOK_DIR}/{prefix}.dataset"
    if os.path.exists(dataset_path):
        log.info(f"Tokenized dataset already exists: {dataset_path}")
        return dataset_path
    log.info(f"Tokenizing {prefix} ...")
    stage_dir = _stage(h5ad_path, prefix)
    tk = TranscriptomeTokenizer(
        {"condition": "condition"},
        nproc=4,
        special_token=True,
        model_version="V2",
    )
    tk.tokenize_data(stage_dir, TOK_DIR, prefix, file_format="h5ad")
    shutil.rmtree(stage_dir)
    log.info(f"Tokenized → {dataset_path}")
    return dataset_path


def get_state_embs(dataset_path, cell_states, prefix):
    out_prefix = f"{prefix}_state_embs"
    cached     = f"{EMBS_DIR}/{out_prefix}.pickle"
    if os.path.exists(cached):
        log.info(f"Loading cached state embs: {cached}")
        with open(cached, "rb") as f:
            return pickle.load(f)
    log.info(f"Extracting state embeddings for {prefix} ...")
    embex = EmbExtractor(
        model_type="Pretrained",
        num_classes=0,
        emb_mode="cls",
        cell_emb_style="mean_pool",
        summary_stat="exact_mean",
        max_ncells=2000,
        forward_batch_size=8,
        nproc=4,
        model_version="V2",
    )
    state_embs = embex.get_state_embs(
        cell_states_to_model=cell_states,
        model_directory=MODEL,
        input_data_file=dataset_path,
        output_directory=EMBS_DIR,
        output_prefix=out_prefix,
        output_torch_embs=True,
    )
    with open(cached, "wb") as f:
        pickle.dump(state_embs, f)
    return state_embs


def run_perturb(dataset_path, prefix, perturb_type, genes, combos,
                anchor, cell_states, state_embs, filter_cond):
    perturb_out = f"{PERTURB_DIR}/{prefix}"
    stats_out   = f"{STATS_DIR}/{prefix}"
    done_flag   = f"{stats_out}/.done"
    if os.path.exists(done_flag):
        log.info(f"Already done: {prefix}")
        return

    os.makedirs(perturb_out, exist_ok=True)
    os.makedirs(stats_out,   exist_ok=True)

    log.info(f"Perturbing: {prefix}  type={perturb_type}  combos={combos}")
    isp = InSilicoPerturber(
        perturb_type=perturb_type,
        genes_to_perturb=genes,
        combos=combos,
        anchor_gene=anchor,
        model_type="Pretrained",
        num_classes=0,
        emb_mode="cls",
        cell_emb_style="mean_pool",
        filter_data={"condition": [filter_cond]},
        cell_states_to_model=cell_states,
        state_embs_dict=state_embs,
        max_ncells=2000,
        forward_batch_size=8,
        nproc=1,
        model_version="V2",
    )
    isp.perturb_data(
        model_directory=MODEL,
        input_data_file=dataset_path,
        output_directory=perturb_out,
        output_prefix=prefix,
    )

    # Stats only for single-gene (combos==0)
    if combos == 0:
        log.info(f"Stats: {prefix}")
        ispstats = InSilicoPerturberStats(
            mode="goal_state_shift",
            genes_perturbed="all",
            combos=0,
            anchor_gene=None,
            cell_states_to_model=cell_states,
            model_version="V2",
        )
        ispstats.get_stats(perturb_out, None, stats_out, prefix)

    open(done_flag, "w").close()
    log.info(f"Done: {prefix}")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Prepare Cholangiocyte h5ad for Geneformer
# ═══════════════════════════════════════════════════════════════════════════════
chol_gf_path = f"{OUT}/chol_geneformer.h5ad"
if not os.path.exists(chol_gf_path):
    log.info("Preparing Cholangiocyte h5ad for Geneformer ...")
    chol = ad.read_h5ad(f"{DATA}/geneformer_cholangiocyte.h5ad")

    # Filter to HCC + Normal only
    mask = chol.obs["condition"].isin(["HCC", "Normal"])
    chol = chol[mask].copy()
    log.info(f"Cholangiocyte after HCC/Normal filter: {chol.shape[0]} cells x {chol.shape[1]} genes")

    # Subsample up to 5000 HCC + 5000 Normal
    hcc_idx    = chol.obs.index[chol.obs["condition"] == "HCC"].tolist()
    normal_idx = chol.obs.index[chol.obs["condition"] == "Normal"].tolist()
    n_hcc      = min(5000, len(hcc_idx))
    n_normal   = min(5000, len(normal_idx))
    keep = random.sample(hcc_idx, n_hcc) + random.sample(normal_idx, n_normal)
    chol = chol[keep].copy()
    log.info(f"Cholangiocyte after subsample: {chol.shape[0]} cells "
             f"({n_hcc} HCC + {n_normal} Normal)")

    # Back-convert log1p → linear scale
    X_arr    = chol.X.toarray() if sp.issparse(chol.X) else np.array(chol.X)
    X_linear = np.expm1(X_arr)
    chol.X   = sp.csr_matrix(X_linear)

    # Recompute n_counts from linear-scale row sums
    chol.obs["n_counts"] = np.array(X_linear.sum(axis=1)).flatten()

    # Keep only required obs columns
    keep_cols = [c for c in ["condition", "n_counts"] if c in chol.obs.columns]
    chol.obs  = chol.obs[keep_cols].copy()

    chol.write_h5ad(chol_gf_path)
    del chol, X_arr, X_linear
    log.info(f"Saved Cholangiocyte Geneformer file: {chol_gf_path}")
else:
    log.info(f"Cholangiocyte Geneformer file already exists: {chol_gf_path}")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 2 — Tokenize (reuse Phase 1/2 cached datasets where possible)
# ═══════════════════════════════════════════════════════════════════════════════
hepa_dataset = tokenize(f"{OUT}/hepa_combined.h5ad",                  "hepatocyte_combined")
mac_dataset  = tokenize(f"{DATA}/geneformer_macrophage_kupffer.h5ad", "macrophage_kupffer")
chol_dataset = tokenize(chol_gf_path,                                 "chol_geneformer")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 3 — State embeddings (load from cache; chol is new)
# ═══════════════════════════════════════════════════════════════════════════════
HEPA_STATES = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}
MAC_STATES  = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}
CHOL_STATES = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}

hepa_embs = get_state_embs(hepa_dataset, HEPA_STATES, "hepatocyte")
mac_embs  = get_state_embs(mac_dataset,  MAC_STATES,  "macrophage")
chol_embs = get_state_embs(chol_dataset, CHOL_STATES, "chol")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 4 — T5: New single-gene KOs
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== T5: Phase 3 single-gene KOs ===")

SINGLE_JOBS = [
    # (dataset,      prefix,           gene,    states,      filter_cond)
    (hepa_dataset, "hepa_NDRG1_KO",   "NDRG1", HEPA_STATES, "HCC"),
    (hepa_dataset, "hepa_RELB_KO",    "RELB",  HEPA_STATES, "HCC"),
    (mac_dataset,  "mac_RELB_KO",     "RELB",  MAC_STATES,  "HCC"),
    (hepa_dataset, "hepa_MDK_KO",     "MDK",   HEPA_STATES, "HCC"),
    (hepa_dataset, "hepa_RFXAP_KO",   "RFXAP", HEPA_STATES, "HCC"),
    (mac_dataset,  "mac_RFXAP_KO",    "RFXAP", MAC_STATES,  "HCC"),
]

for dataset, prefix, gene, states, cond in SINGLE_JOBS:
    try:
        run_perturb(dataset, prefix, "delete",
                    [ENSEMBL[gene]], 0, None,
                    states, hepa_embs if "hepa" in prefix else mac_embs,
                    cond)
    except Exception as e:
        log.error(f"FAILED {prefix}: {e}", exc_info=True)


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 5 — T6: Cholangiocyte MDK KO
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== T6: Cholangiocyte MDK KO ===")
try:
    run_perturb(chol_dataset, "chol_MDK_KO", "delete",
                [ENSEMBL["MDK"]], 0, None,
                CHOL_STATES, chol_embs, "HCC")
except Exception as e:
    log.error(f"FAILED chol_MDK_KO: {e}", exc_info=True)


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 6 — T7: Combo KO+KO jobs (delete+delete, combos=1)
# Note: for delete+delete combos, anchor_gene is paired with each gene in
#       genes_to_perturb.  Both are deleted simultaneously by GF V2.
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== T7: Phase 3 combo KO+KO jobs ===")

COMBO_JOBS = [
    # (dataset,     prefix,                  pair_gene, anchor_gene, states,      embs,      cond)
    (hepa_dataset, "hepa_HIF1A_NDRG1_KO",  "NDRG1",   "HIF1A",    HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_RELA_RELB_KO",    "RELB",    "RELA",     HEPA_STATES, hepa_embs, "HCC"),
    (mac_dataset,  "mac_RELA_RELB_KO",     "RELB",    "RELA",     MAC_STATES,  mac_embs,  "HCC"),
    (hepa_dataset, "hepa_HIF1A_PLAUR_KO",  "PLAUR",   "HIF1A",    HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_RFXAP_SPP1_KO",   "RFXAP",   "SPP1",     HEPA_STATES, hepa_embs, "HCC"),
]

for dataset, prefix, pair_gene, anchor_gene, states, embs, cond in COMBO_JOBS:
    try:
        run_perturb(dataset, prefix, "delete",
                    [ENSEMBL[pair_gene]], 1, ENSEMBL[anchor_gene],
                    states, embs, cond)
    except Exception as e:
        log.error(f"FAILED {prefix}: {e}", exc_info=True)


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 7 — T8: Extended centroid analysis — all combos (Phase 2 + Phase 3)
# Replicates isp_stats_to_goal_state formula on combo pickles.
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== T8: Extended centroid analysis (all combos) ===")

ALL_COMBO_META = [
    # Phase 2 combos
    ("hepa_CEBPA_OE_RELA_KO",  "CEBPA OE+RELA KO",   "hepatocyte", HEPA_STATES),
    ("hepa_CEBPA_OE_SPP1_KO",  "CEBPA OE+SPP1 KO",   "hepatocyte", HEPA_STATES),
    ("mac_CEBPA_OE_SPP1_KO",   "CEBPA OE+SPP1 KO",   "macrophage", MAC_STATES),
    ("hepa_PLAUR_PLAU_KO",     "PLAUR+PLAU KO",       "hepatocyte", HEPA_STATES),
    ("hepa_HIF1A_RELA_KO",     "HIF1A+RELA KO",       "hepatocyte", HEPA_STATES),
    ("mac_SPP1_CD44_KO",       "SPP1+CD44 KO",        "macrophage", MAC_STATES),
    ("hepa_SPP1_CD44_KO",      "SPP1+CD44 KO",        "hepatocyte", HEPA_STATES),
    # Phase 3 combos
    ("hepa_HIF1A_NDRG1_KO",    "HIF1A+NDRG1 KO",      "hepatocyte", HEPA_STATES),
    ("hepa_RELA_RELB_KO",      "RELA+RELB KO",        "hepatocyte", HEPA_STATES),
    ("mac_RELA_RELB_KO",       "RELA+RELB KO",        "macrophage", MAC_STATES),
    ("hepa_HIF1A_PLAUR_KO",    "HIF1A+PLAUR KO",      "hepatocyte", HEPA_STATES),
    ("hepa_RFXAP_SPP1_KO",     "RFXAP+SPP1 KO",       "hepatocyte", HEPA_STATES),
]

results = []
for prefix, label, cell_type, states in ALL_COMBO_META:
    perturb_out = f"{PERTURB_DIR}/{prefix}"
    if not os.path.isdir(perturb_out):
        log.warning(f"[T8] No perturb dir for {prefix} — skipping")
        continue

    pkl_files = [f for f in os.listdir(perturb_out) if f.endswith(".pickle")]
    if not pkl_files:
        log.warning(f"[T8] No pickle in {perturb_out} — skipping")
        continue

    pkl_path = os.path.join(perturb_out, pkl_files[0])
    try:
        with open(pkl_path, "rb") as f:
            d = pickle.load(f)

        goal_key  = states["goal_state"]
        goal_dict = d.get(goal_key, {})

        all_vals = []
        for k, v in goal_dict.items():
            if isinstance(k, tuple) and len(k) == 2 and k[1] == "cell_emb":
                all_vals.extend(v)

        if not all_vals:
            log.warning(f"[T8] No cell_emb values for {prefix}")
            continue

        shift = float(np.mean(all_vals))
        results.append({
            "Prefix":            prefix,
            "Label":             label,
            "Cell_type":         cell_type,
            "Shift_to_goal_end": shift,
            "N_values":          len(all_vals),
            "Goal_state":        goal_key,
        })
        log.info(f"[T8] {prefix}: Shift={shift:.4e}  N={len(all_vals)}")

    except Exception as e:
        log.warning(f"[T8] Error loading {prefix}: {e}")

if results:
    df = pd.DataFrame(results)
    out_csv = f"{OUT}/combo_centroid_analysis_phase3.csv"
    df.to_csv(out_csv, index=False)
    log.info(f"[T8] Saved extended combo centroid analysis → {out_csv}")
    log.info(df.to_string(index=False))
else:
    log.warning("[T8] No combo results to save.")

log.info("\n=== Geneformer Phase 3 pipeline complete ===")
