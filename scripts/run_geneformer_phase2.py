"""
Geneformer Phase 2 pipeline.
Runs inside geneformer:local Docker container.

Tasks:
  T1 - T/NK RELA KO (goal_state_shift HCC→Normal, single-gene stats)
  T2 - hepa_CEBPA_OE_RELA_KO  combo (anchor=RELA deleted, CEBPA OE)
  T3a- hepa_CEBPA_OE_SPP1_KO  combo (anchor=SPP1 deleted, CEBPA OE)
  T3b- mac_CEBPA_OE_SPP1_KO   combo (anchor=SPP1 deleted, CEBPA OE)
  T4 - Centroid analysis of ALL combo pickles → combo_centroid_analysis.csv

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \
  geneformer:local python /work/scripts/run_geneformer_phase2.py
"""

import os, shutil, pickle, logging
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
log = logging.getLogger("gf_phase2")

# ── paths ──────────────────────────────────────────────────────────────────
DATA        = "/work/data"
OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
TMP         = "/tmp/gf_phase2"

TOK_DIR     = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [TOK_DIR, PERTURB_DIR, STATS_DIR, EMBS_DIR, TMP]:
    os.makedirs(d, exist_ok=True)

# ── Ensembl IDs ─────────────────────────────────────────────────────────────
ENSEMBL = {
    "HIF1A":  "ENSG00000100644",
    "CEBPA":  "ENSG00000245848",
    "RELA":   "ENSG00000173039",
    "SPP1":   "ENSG00000118785",
    "CD44":   "ENSG00000026508",
    "PLAUR":  "ENSG00000011422",
    "PLAU":   "ENSG00000122861",
}

# ── helpers ──────────────────────────────────────────────────────────────────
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


# ════════════════════════════════════════════════════════════════════════════
# STEP 1 – Prepare T/NK h5ad for Geneformer
# ════════════════════════════════════════════════════════════════════════════
tnk_gf_path = f"{OUT}/tnk_geneformer.h5ad"
if not os.path.exists(tnk_gf_path):
    log.info("Preparing T/NK h5ad for Geneformer ...")
    tnk = ad.read_h5ad(f"{DATA}/celloracle_tcell_nk.h5ad")

    # Filter to HCC + Normal (goal state shift only needs these two conditions)
    mask = tnk.obs["condition"].isin(["HCC", "Normal"])
    tnk  = tnk[mask].copy()
    log.info(f"T/NK after HCC/Normal filter: {tnk.shape[0]} cells x {tnk.shape[1]} genes")

    # Subsample to 5 000 HCC + 5 000 Normal (max_ncells=2000 anyway; keeps memory sane)
    import random
    random.seed(42)
    np.random.seed(42)
    hcc_idx    = tnk.obs.index[tnk.obs["condition"] == "HCC"].tolist()
    normal_idx = tnk.obs.index[tnk.obs["condition"] == "Normal"].tolist()
    n_hcc    = min(5000, len(hcc_idx))
    n_normal = min(5000, len(normal_idx))
    keep = random.sample(hcc_idx, n_hcc) + random.sample(normal_idx, n_normal)
    tnk  = tnk[keep].copy()
    log.info(f"T/NK after subsample: {tnk.shape[0]} cells")

    # Back-convert log1p → linear scale
    X_arr    = tnk.X.toarray() if sp.issparse(tnk.X) else np.array(tnk.X)
    X_linear = np.expm1(X_arr)
    tnk.X    = sp.csr_matrix(X_linear)

    # Add n_counts = row sum of linear-scale expression
    tnk.obs["n_counts"] = np.array(X_linear.sum(axis=1)).flatten()

    # Keep only required obs columns
    keep_cols = [c for c in ["condition", "n_counts", "nCount_RNA"] if c in tnk.obs.columns]
    tnk.obs   = tnk.obs[keep_cols].copy()

    tnk.write_h5ad(tnk_gf_path)
    del tnk, X_arr, X_linear
    log.info(f"Saved T/NK Geneformer file: {tnk_gf_path}")
else:
    log.info(f"T/NK Geneformer file already exists: {tnk_gf_path}")

# ════════════════════════════════════════════════════════════════════════════
# STEP 2 – Tokenize
# ════════════════════════════════════════════════════════════════════════════
hepa_dataset = tokenize(f"{OUT}/hepa_combined.h5ad",              "hepatocyte_combined")
mac_dataset  = tokenize(f"{DATA}/geneformer_macrophage_kupffer.h5ad", "macrophage_kupffer")
tnk_dataset  = tokenize(tnk_gf_path,                              "tnk_geneformer")

# ════════════════════════════════════════════════════════════════════════════
# STEP 3 – State embeddings
# ════════════════════════════════════════════════════════════════════════════
HEPA_STATES = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}
MAC_STATES  = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}
TNK_STATES  = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}

hepa_embs = get_state_embs(hepa_dataset, HEPA_STATES, "hepatocyte")
mac_embs  = get_state_embs(mac_dataset,  MAC_STATES,  "macrophage")
tnk_embs  = get_state_embs(tnk_dataset,  TNK_STATES,  "tnk")

# ════════════════════════════════════════════════════════════════════════════
# STEP 4 – T1: T/NK RELA KO
# ════════════════════════════════════════════════════════════════════════════
try:
    run_perturb(tnk_dataset, "tnk_RELA_KO", "delete",
                [ENSEMBL["RELA"]], 0, None,
                TNK_STATES, tnk_embs, "HCC")
except Exception as e:
    log.error(f"FAILED tnk_RELA_KO: {e}", exc_info=True)

# ════════════════════════════════════════════════════════════════════════════
# STEP 5 – T2: hepa CEBPA OE + RELA KO combo
#   anchor = RELA (deleted by GF anchor mechanism)
#   pair   = CEBPA (overexpressed via perturb_type)
# ════════════════════════════════════════════════════════════════════════════
try:
    run_perturb(hepa_dataset, "hepa_CEBPA_OE_RELA_KO", "overexpress",
                [ENSEMBL["CEBPA"]], 1, ENSEMBL["RELA"],
                HEPA_STATES, hepa_embs, "HCC")
except Exception as e:
    log.error(f"FAILED hepa_CEBPA_OE_RELA_KO: {e}", exc_info=True)

# ════════════════════════════════════════════════════════════════════════════
# STEP 6 – T3: CEBPA OE + SPP1 KO combos (hepa + mac)
#   anchor = SPP1 (deleted), pair = CEBPA (overexpressed)
# ════════════════════════════════════════════════════════════════════════════
try:
    run_perturb(hepa_dataset, "hepa_CEBPA_OE_SPP1_KO", "overexpress",
                [ENSEMBL["CEBPA"]], 1, ENSEMBL["SPP1"],
                HEPA_STATES, hepa_embs, "HCC")
except Exception as e:
    log.error(f"FAILED hepa_CEBPA_OE_SPP1_KO: {e}", exc_info=True)

try:
    run_perturb(mac_dataset, "mac_CEBPA_OE_SPP1_KO", "overexpress",
                [ENSEMBL["CEBPA"]], 1, ENSEMBL["SPP1"],
                MAC_STATES, mac_embs, "HCC")
except Exception as e:
    log.error(f"FAILED mac_CEBPA_OE_SPP1_KO: {e}", exc_info=True)

# ════════════════════════════════════════════════════════════════════════════
# STEP 7 – T4: Centroid analysis — Shift_to_goal_end for ALL combos
#
# The combo pickle format: {goal_state: defaultdict{(token,"cell_emb"): [floats]}}
# Shift_to_goal_end = np.mean(d[goal_state][(token,"cell_emb")])
# This is identical to the single-gene stats formula; GF just can't call it
# automatically for combos.  We replicate it here.
# ════════════════════════════════════════════════════════════════════════════
log.info("=== T4: Centroid analysis of all combo pickles ===")

COMBO_META = [
    # (prefix,                   anchor_label,      cell_type,   states)
    ("hepa_HIF1A_RELA_KO",       "HIF1A+RELA KO",  "hepatocyte", HEPA_STATES),
    ("hepa_PLAUR_PLAU_KO",       "PLAUR+PLAU KO",  "hepatocyte", HEPA_STATES),
    ("hepa_SPP1_CD44_KO",        "SPP1+CD44 KO",   "hepatocyte", HEPA_STATES),
    ("mac_SPP1_CD44_KO",         "SPP1+CD44 KO",   "macrophage", MAC_STATES),
    ("hepa_CEBPA_OE_RELA_KO",    "CEBPA OE+RELA KO","hepatocyte",HEPA_STATES),
    ("hepa_CEBPA_OE_SPP1_KO",    "CEBPA OE+SPP1 KO","hepatocyte",HEPA_STATES),
    ("mac_CEBPA_OE_SPP1_KO",     "CEBPA OE+SPP1 KO","macrophage",MAC_STATES),
]

results = []
for prefix, label, cell_type, states in COMBO_META:
    perturb_out = f"{PERTURB_DIR}/{prefix}"
    if not os.path.isdir(perturb_out):
        log.warning(f"[T4] No perturb dir for {prefix} — skipping")
        continue

    pkl_files = [f for f in os.listdir(perturb_out) if f.endswith(".pickle")]
    if not pkl_files:
        log.warning(f"[T4] No pickle in {perturb_out} — skipping")
        continue

    pkl_path = os.path.join(perturb_out, pkl_files[0])
    try:
        with open(pkl_path, "rb") as f:
            d = pickle.load(f)

        goal_key  = states["goal_state"]
        goal_dict = d.get(goal_key, {})

        # Extract all (token, 'cell_emb') entries and pool them
        all_vals = []
        tokens_found = []
        for k, v in goal_dict.items():
            if isinstance(k, tuple) and len(k) == 2 and k[1] == "cell_emb":
                all_vals.extend(v)
                tokens_found.append(k[0])

        if not all_vals:
            log.warning(f"[T4] {prefix}: no cell_emb values found in {goal_key}")
            continue

        shift = float(np.mean(all_vals))
        n_val = len(all_vals)
        log.info(f"[T4] {prefix}: Shift_to_goal_end = {shift:+.4e}  (n={n_val}, tokens={tokens_found})")
        results.append({
            "Prefix":            prefix,
            "Label":             label,
            "Cell_type":         cell_type,
            "Shift_to_goal_end": shift,
            "N_values":          n_val,
            "Goal_state":        goal_key,
        })

    except Exception as e:
        log.error(f"[T4] {prefix}: failed — {e}", exc_info=True)

if results:
    df = pd.DataFrame(results).sort_values("Shift_to_goal_end", ascending=False)
    out_csv = f"{OUT}/combo_centroid_analysis.csv"
    df.to_csv(out_csv, index=False)
    log.info(f"[T4] Saved: {out_csv}")
    print("\n=== COMBO Shift_to_goal_end (HCC → Normal) ===")
    print(df.to_string(index=False))
else:
    log.warning("[T4] No results produced — check pickle availability")

log.info("=== Geneformer Phase 2 complete ===")
