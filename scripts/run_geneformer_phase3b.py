"""
Geneformer Phase 3b — NFKB1 KO (hepa + mac) + NCL KO (T/NK).
Completes roadmap T9 (NFKB1 GF) and T12 (T/NK NCL KO).
All tokenized datasets and state embeddings are cached from Phase 1-3.

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \
  geneformer:local python /work/scripts/run_geneformer_phase3b.py
"""

import os, pickle, logging
import numpy as np
import pandas as pd
from geneformer import InSilicoPerturber, InSilicoPerturberStats

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_phase3b")

OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
TOK_DIR     = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [PERTURB_DIR, STATS_DIR]:
    os.makedirs(d, exist_ok=True)

ENSEMBL = {
    "NFKB1": "ENSG00000109320",
    "NCL":   "ENSG00000115053",
}

# ── Load cached datasets ───────────────────────────────────────────────────────
hepa_dataset = f"{TOK_DIR}/hepatocyte_combined.dataset"
mac_dataset  = f"{TOK_DIR}/macrophage_kupffer.dataset"
tnk_dataset  = f"{TOK_DIR}/tnk_geneformer.dataset"

for p in [hepa_dataset, mac_dataset, tnk_dataset]:
    assert os.path.exists(p), f"Missing dataset: {p}"


def load_embs(prefix):
    for ext in (".pickle", ".pkl"):
        p = f"{EMBS_DIR}/{prefix}_state_embs{ext}"
        if os.path.exists(p):
            with open(p, "rb") as f:
                return pickle.load(f)
    raise FileNotFoundError(f"State embs not found for {prefix}")


hepa_embs = load_embs("hepatocyte")
mac_embs  = load_embs("macrophage")
tnk_embs  = load_embs("tnk")

HEPA_STATES = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}
MAC_STATES  = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}
TNK_STATES  = {"state_key": "condition", "start_state": "HCC",
               "goal_state": "Normal", "alt_states": []}


def run_perturb(dataset_path, prefix, genes, states, state_embs, filter_cond):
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
        cell_states_to_model=states,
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

    log.info(f"Stats: {prefix}")
    ispstats = InSilicoPerturberStats(
        mode="goal_state_shift",
        genes_perturbed="all",
        combos=0,
        anchor_gene=None,
        cell_states_to_model=states,
        model_version="V2",
    )
    ispstats.get_stats(perturb_out, None, stats_out, prefix)

    open(done_flag, "w").close()
    log.info(f"Done: {prefix}")


# ══════════════════════════════════════════════════════════════════════════════
JOBS = [
    (hepa_dataset, "hepa_NFKB1_KO", [ENSEMBL["NFKB1"]], HEPA_STATES, hepa_embs, "HCC"),
    (mac_dataset,  "mac_NFKB1_KO",  [ENSEMBL["NFKB1"]], MAC_STATES,  mac_embs,  "HCC"),
    (tnk_dataset,  "tnk_NCL_KO",    [ENSEMBL["NCL"]],   TNK_STATES,  tnk_embs,  "HCC"),
]

for dataset, prefix, genes, states, embs, cond in JOBS:
    try:
        run_perturb(dataset, prefix, genes, states, embs, cond)
    except Exception as e:
        log.error(f"FAILED {prefix}: {e}", exc_info=True)

log.info("\n=== Geneformer Phase 3b complete ===")
