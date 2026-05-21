"""
SDC2 jobs:
  stell_SDC2_KO       — SDC2 single KO (stellate)
  hepa_MDK_SDC2_KO    — MDK + SDC2 double KO (hepatocyte)

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \
  geneformer:local python /work/scripts/run_geneformer_sdc2.py
"""

import os, pickle, logging
import numpy as np

from geneformer import (
    InSilicoPerturber,
    InSilicoPerturberStats,
    EmbExtractor,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_sdc2")

OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
TOK_DIR     = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [PERTURB_DIR, STATS_DIR, EMBS_DIR]:
    os.makedirs(d, exist_ok=True)

ENSEMBL = {
    "MDK":  "ENSG00000110492",
    "SDC2": "ENSG00000169439",
}

HEPA_DATASET  = f"{TOK_DIR}/hepatocyte_combined.dataset"
STELL_DATASET = f"{TOK_DIR}/stellate_geneformer.dataset"

HEPA_STATES  = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}
STELL_STATES = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}

assert os.path.exists(HEPA_DATASET),  f"Missing: {HEPA_DATASET}"
assert os.path.exists(STELL_DATASET), f"Missing: {STELL_DATASET}"

# Print SDC2 token ID for reference
tok_dict_path = "/opt/Geneformer/geneformer/token_dictionary_gc104M.pkl"
with open(tok_dict_path, "rb") as f:
    tok_dict = pickle.load(f)
sdc2_token = tok_dict.get(ENSEMBL["SDC2"], "NOT_FOUND")
mdk_token  = tok_dict.get(ENSEMBL["MDK"],  "NOT_FOUND")
log.info(f"SDC2 token ID: {sdc2_token}  (ENSG00000169439)")
log.info(f"MDK  token ID: {mdk_token}   (ENSG00000110492)")


def load_state_embs(prefix, dataset_path, cell_states, max_ncells=1000, forward_batch_size=4):
    cached = f"{EMBS_DIR}/{prefix}_state_embs.pickle"
    if os.path.exists(cached):
        log.info(f"Loading cached state embs: {cached}")
        with open(cached, "rb") as f:
            return pickle.load(f)
    log.info(f"Extracting state embeddings: {prefix} ...")
    embex = EmbExtractor(
        model_type="Pretrained", num_classes=0, emb_mode="cls",
        cell_emb_style="mean_pool", summary_stat="exact_mean",
        max_ncells=max_ncells, forward_batch_size=forward_batch_size,
        nproc=1, model_version="V2",
    )
    state_embs = embex.get_state_embs(
        cell_states_to_model=cell_states,
        model_directory=MODEL,
        input_data_file=dataset_path,
        output_directory=EMBS_DIR,
        output_prefix=f"{prefix}_state_embs",
        output_torch_embs=True,
    )
    with open(cached, "wb") as f:
        pickle.dump(state_embs, f)
    return state_embs


def run_perturb(dataset_path, prefix, genes, cell_states, state_embs,
                filter_cond, forward_batch_size=8, max_ncells=2000):
    stats_out = f"{STATS_DIR}/{prefix}"
    done_flag = f"{stats_out}/.done"
    if os.path.exists(done_flag):
        log.info(f"Already done: {prefix}")
        return

    perturb_out = f"{PERTURB_DIR}/{prefix}"
    os.makedirs(perturb_out, exist_ok=True)
    os.makedirs(stats_out, exist_ok=True)

    log.info(f"Perturbing: {prefix}  genes={genes}")
    isp = InSilicoPerturber(
        perturb_type="delete",
        genes_to_perturb=genes,
        combos=0,
        anchor_gene=None,
        model_type="Pretrained",
        num_classes=0,
        emb_mode="cls",
        cell_emb_style="mean_pool",
        filter_data={"condition": [filter_cond]},
        cell_states_to_model=cell_states,
        state_embs_dict=state_embs,
        max_ncells=max_ncells,
        forward_batch_size=forward_batch_size,
        nproc=1,
        model_version="V2",
    )
    isp.perturb_data(
        model_directory=MODEL,
        input_data_file=dataset_path,
        output_directory=perturb_out,
        output_prefix=prefix,
    )

    log.info(f"Stats: {prefix}")
    try:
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
    except Exception as e:
        log.warning(f"Stats failed (expected for multi-gene): {e}")
        log.warning("Use centroid_analysis script for this job.")

    log.info(f"Done: {prefix}")


# ── State embeddings (use cached) ─────────────────────────────────────────────
hepa_embs  = load_state_embs("hepatocyte",  HEPA_DATASET,  HEPA_STATES,
                              max_ncells=1000, forward_batch_size=4)
stell_embs = load_state_embs("stellate",    STELL_DATASET, STELL_STATES,
                              max_ncells=500,  forward_batch_size=4)

log.info(f"Hepa  embs keys: {list(hepa_embs.keys())}")
log.info(f"Stell embs keys: {list(stell_embs.keys())}")


# ── stell_SDC2_KO (single KO — stats should work) ─────────────────────────────
log.info("\n=== Stellate SDC2 single KO ===")
try:
    run_perturb(STELL_DATASET, "stell_SDC2_KO",
                [ENSEMBL["SDC2"]],
                STELL_STATES, stell_embs, "HCC",
                forward_batch_size=4, max_ncells=2000)
except Exception as e:
    log.error(f"FAILED stell_SDC2_KO: {e}", exc_info=True)


# ── hepa_MDK_SDC2_KO (double KO — stats will fail, centroid analysis needed) ──
log.info("\n=== Hepatocyte MDK+SDC2 double KO ===")
try:
    run_perturb(HEPA_DATASET, "hepa_MDK_SDC2_KO",
                [ENSEMBL["MDK"], ENSEMBL["SDC2"]],
                HEPA_STATES, hepa_embs, "HCC",
                forward_batch_size=8, max_ncells=2000)
except Exception as e:
    log.error(f"FAILED hepa_MDK_SDC2_KO: {e}", exc_info=True)


# ── Inline centroid analysis for hepa_MDK_SDC2_KO ─────────────────────────────
log.info("\n=== Centroid analysis: hepa_MDK_SDC2_KO ===")
import glob

for job in ["hepa_MDK_SDC2_KO"]:
    job_dir = f"{PERTURB_DIR}/{job}"
    pickles = glob.glob(f"{job_dir}/*.pickle")
    if not pickles:
        log.warning(f"No pickle found for {job}")
        continue

    all_vals = []
    for pkl_path in pickles:
        with open(pkl_path, "rb") as fh:
            d = pickle.load(fh)
        normal_dict = d.get("Normal", {})
        for k, v in normal_dict.items():
            if isinstance(k, tuple) and len(k) >= 2 and k[-1] == "cell_emb":
                if isinstance(v, (list, np.ndarray)):
                    all_vals.extend([float(x) for x in v])
                else:
                    all_vals.append(float(v))

    if all_vals:
        mean_shift = float(np.mean(all_vals))
        n = len(all_vals)
        log.info(f"CENTROID_RESULT  {job}  mean_cos_sim_shift={mean_shift:+.4e}  N={n}")
    else:
        log.warning(f"No cell_emb values found for {job}")


log.info("\n=== SDC2 jobs complete ===")
