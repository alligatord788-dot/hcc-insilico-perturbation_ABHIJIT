"""
V7 — Cross-condition validation (PVTT surrogate).

PVTT is absent from the exported dataset.
Conditions available in macrophage_kupffer tokenized dataset:
  HCC, Cirrhosis, NAFLD, NASH, Normal

Fix: each condition needs its own start_state centroid in state_embs_dict.
EmbExtractor.get_state_embs() is used to compute per-condition centroids.
Targets: NFKB1 KO (top positive mac GF result) + RELA KO (top negative, control).

Hepatocyte tokenized dataset has only HCC + Normal — no cross-condition data available.

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \\
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \\
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \\
  geneformer:local python /work/scripts/run_geneformer_v7_pvtt.py
"""

import os, pickle, logging
import numpy as np
import pandas as pd
from geneformer import EmbExtractor, InSilicoPerturber, InSilicoPerturberStats

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_v7")

OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
MAC_DATASET = f"{OUT}/tokenized/macrophage_kupffer.dataset"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [PERTURB_DIR, STATS_DIR]:
    os.makedirs(d, exist_ok=True)

ENSEMBL = {
    "NFKB1": "ENSG00000109320",
    "RELA":  "ENSG00000173039",
}

assert os.path.exists(MAC_DATASET), f"Missing: {MAC_DATASET}"


def get_state_embs(dataset_path, cell_states, embs_prefix):
    cached = f"{EMBS_DIR}/{embs_prefix}_state_embs.pickle"
    if os.path.exists(cached):
        log.info(f"Loading cached state embs: {cached}")
        with open(cached, "rb") as f:
            return pickle.load(f)
    log.info(f"Extracting state embeddings: {embs_prefix} ...")
    embex = EmbExtractor(
        model_type="Pretrained",
        num_classes=0,
        emb_mode="cls",
        cell_emb_style="mean_pool",
        summary_stat="exact_mean",
        max_ncells=1000,
        forward_batch_size=4,
        nproc=1,
        model_version="V2",
    )
    state_embs = embex.get_state_embs(
        cell_states_to_model=cell_states,
        model_directory=MODEL,
        input_data_file=dataset_path,
        output_directory=EMBS_DIR,
        output_prefix=embs_prefix,
        output_torch_embs=True,
    )
    with open(cached, "wb") as f:
        pickle.dump(state_embs, f)
    return state_embs


def run_perturb(dataset_path, prefix, genes, states, state_embs, filter_cond):
    stats_out = f"{STATS_DIR}/{prefix}"
    done_flag = f"{stats_out}/.done"
    if os.path.exists(done_flag):
        log.info(f"Already done: {prefix}")
        return
    perturb_out = f"{PERTURB_DIR}/{prefix}"
    os.makedirs(perturb_out, exist_ok=True)
    os.makedirs(stats_out, exist_ok=True)

    log.info(f"Perturbing: {prefix}  genes={genes}  filter={filter_cond}")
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


# ── Extract per-condition state embeddings (each needs its own centroid) ──────
CONDITIONS = ["Cirrhosis", "NAFLD", "NASH"]
condition_embs = {}

for cond in CONDITIONS:
    cond_tag = cond.lower()
    states = {
        "state_key":   "condition",
        "start_state": cond,
        "goal_state":  "Normal",
        "alt_states":  [],
    }
    embs = get_state_embs(MAC_DATASET, states, f"mac_v7_{cond_tag}")
    condition_embs[cond] = (states, embs)
    log.info(f"State embs ready for {cond}: {list(embs.keys())}")


# ── Jobs: NFKB1 KO + RELA KO per condition ───────────────────────────────────
for cond, (states, embs) in condition_embs.items():
    cond_tag = cond.lower()
    for gene, ensembl_id in ENSEMBL.items():
        prefix = f"mac_{gene}_KO_{cond_tag}"
        try:
            run_perturb(MAC_DATASET, prefix, [ensembl_id], states, embs, cond)
        except Exception as e:
            log.error(f"FAILED {prefix}: {e}", exc_info=True)

log.info("\n=== Geneformer V7 pipeline complete ===")
