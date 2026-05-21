"""
Remaining GF combos:
  hepa_MDK_SDC1_KO   — MDK + SDC1 double KO (hepatocyte)
  hepa_MDK_SDC4_KO   — MDK + SDC4 double KO (hepatocyte)
  stell_SDC1_SDC4_KO — SDC1 + SDC4 double KO (stellate)

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \
  geneformer:local python /work/scripts/run_geneformer_remaining_combos.py
"""

import os, pickle, logging
import numpy as np

from geneformer import (
    InSilicoPerturber,
    InSilicoPerturberStats,
    EmbExtractor,
    TranscriptomeTokenizer,
)
import shutil

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_remaining")

OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
TMP         = "/tmp/gf_remaining"
TOK_DIR     = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [TOK_DIR, PERTURB_DIR, STATS_DIR, EMBS_DIR, TMP]:
    os.makedirs(d, exist_ok=True)

ENSEMBL = {
    "MDK":  "ENSG00000110492",
    "SDC1": "ENSG00000115884",
    "SDC4": "ENSG00000124145",
}

HEPA_DATASET  = f"{TOK_DIR}/hepatocyte_combined.dataset"
STELL_DATASET = f"{TOK_DIR}/stellate_geneformer.dataset"

HEPA_STATES  = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}
STELL_STATES = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}

assert os.path.exists(HEPA_DATASET),  f"Missing: {HEPA_DATASET}"
assert os.path.exists(STELL_DATASET), f"Missing: {STELL_DATASET}"


def load_state_embs(prefix, cell_states, max_ncells=1000, forward_batch_size=4):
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
    dataset_path = HEPA_DATASET if prefix == "hepatocyte" else STELL_DATASET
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
                filter_cond, forward_batch_size=8):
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
        max_ncells=2000,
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


# ── Load state embeddings (cached from previous runs) ─────────────────────────
hepa_embs  = load_state_embs("hepatocyte", HEPA_STATES,  max_ncells=1000, forward_batch_size=4)
stell_embs = load_state_embs("stellate",   STELL_STATES, max_ncells=500,  forward_batch_size=4)

log.info(f"Hepa embs keys:  {list(hepa_embs.keys())}")
log.info(f"Stell embs keys: {list(stell_embs.keys())}")


# ── Hepatocyte MDK+SDC1 and MDK+SDC4 double KOs ───────────────────────────────
log.info("\n=== Hepatocyte MDK+SDC1, MDK+SDC4 double KOs ===")

HEPA_JOBS = [
    ("hepa_MDK_SDC1_KO", [ENSEMBL["MDK"], ENSEMBL["SDC1"]]),
    ("hepa_MDK_SDC4_KO", [ENSEMBL["MDK"], ENSEMBL["SDC4"]]),
]

for prefix, genes in HEPA_JOBS:
    try:
        run_perturb(HEPA_DATASET, prefix, genes, HEPA_STATES, hepa_embs, "HCC")
    except Exception as e:
        log.error(f"FAILED {prefix}: {e}", exc_info=True)


# ── Stellate SDC1+SDC4 double KO ──────────────────────────────────────────────
log.info("\n=== Stellate SDC1+SDC4 double KO ===")

try:
    run_perturb(STELL_DATASET, "stell_SDC1_SDC4_KO",
                [ENSEMBL["SDC1"], ENSEMBL["SDC4"]],
                STELL_STATES, stell_embs, "HCC",
                forward_batch_size=4)
except Exception as e:
    log.error(f"FAILED stell_SDC1_SDC4_KO: {e}", exc_info=True)


log.info("\n=== GF remaining combos complete ===")
