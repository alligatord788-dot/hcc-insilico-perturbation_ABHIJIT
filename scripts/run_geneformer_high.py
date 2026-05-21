"""
Geneformer HIGH-priority in silico perturbation pipeline.
Runs inside geneformer:local Docker container.
  docker run --gpus all \
    -v c:/KSBS/Geneformer/data/scRNA\ data/h5ad_exports:/work/data:ro \
    -v c:/KSBS/Geneformer/results/geneformer:/work/results \
    geneformer:local python /work/scripts/run_geneformer_high.py

Goal states
  hepatocyte : HCC cells  → Normal cells (normal_ref file)
  macrophage : condition HCC → condition Normal
"""

import os, shutil, pickle, logging
import anndata as ad
from geneformer import (
    TranscriptomeTokenizer,
    EmbExtractor,
    InSilicoPerturber,
    InSilicoPerturberStats,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_high")

# ── paths ──────────────────────────────────────────────────────────────────
DATA   = "/work/data"
OUT    = "/work/results"
MODEL  = "/opt/Geneformer/Geneformer-V2-104M"
TMP    = "/tmp/gf_input"

TOK_DIR    = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR  = f"{OUT}/stats"
EMBS_DIR   = f"{OUT}/embeddings"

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

# ── helpers ─────────────────────────────────────────────────────────────────
def _stage(h5ad_path, tag):
    """Copy one h5ad into a fresh temp directory for tokenizer input."""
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
        {"condition": "condition"},   # key=obs col name, value=HF Dataset attr name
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
    cached = f"{EMBS_DIR}/{out_prefix}.pickle"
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
        summary_stat="exact_mean",   # required for get_state_embs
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
    os.makedirs(stats_out, exist_ok=True)

    log.info(f"Perturbing: {prefix}  type={perturb_type}  combos={combos}  anchor={anchor}")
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

    log.info(f"Stats: {prefix}")
    ispstats = InSilicoPerturberStats(
        mode="goal_state_shift",
        genes_perturbed="all",
        combos=combos,
        anchor_gene=anchor,
        cell_states_to_model=cell_states,
        model_version="V2",
    )
    ispstats.get_stats(perturb_out, None, stats_out, prefix)
    open(done_flag, "w").close()
    log.info(f"Done: {prefix}")


# ════════════════════════════════════════════════════════════════════════════
# STEP 1 – prepare combined hepatocyte file (HCC + Normal)
# ════════════════════════════════════════════════════════════════════════════
combined_path = f"{OUT}/hepa_combined.h5ad"
if not os.path.exists(combined_path):
    log.info("Building combined hepatocyte file ...")
    hcc    = ad.read_h5ad(f"{DATA}/geneformer_hepatocyte_HCC.h5ad")
    normal = ad.read_h5ad(f"{DATA}/geneformer_hepatocyte_normal_ref.h5ad")
    # keep only the Normal cells from normal_ref (drop NAFLD / Cirrhosis rows)
    normal = normal[normal.obs["condition"] == "Normal"].copy()
    combined = ad.concat([hcc, normal], axis=0, join="inner", merge="same")
    combined.write_h5ad(combined_path)
    del hcc, normal, combined
    log.info(f"Saved {combined_path}")

# ════════════════════════════════════════════════════════════════════════════
# STEP 2 – tokenize
# ════════════════════════════════════════════════════════════════════════════
hepa_dataset = tokenize(combined_path,                                    "hepatocyte_combined")
mac_dataset  = tokenize(f"{DATA}/geneformer_macrophage_kupffer.h5ad",     "macrophage_kupffer")

# ════════════════════════════════════════════════════════════════════════════
# STEP 3 – state embeddings
# ════════════════════════════════════════════════════════════════════════════
HEPA_STATES = {
    "state_key":   "condition",
    "start_state": "HCC",
    "goal_state":  "Normal",
    "alt_states":  [],
}
MAC_STATES = {
    "state_key":   "condition",
    "start_state": "HCC",
    "goal_state":  "Normal",
    "alt_states":  [],
}

hepa_embs = get_state_embs(hepa_dataset, HEPA_STATES, "hepatocyte")
mac_embs  = get_state_embs(mac_dataset,  MAC_STATES,  "macrophage")

# ════════════════════════════════════════════════════════════════════════════
# STEP 4 – HIGH-priority perturbations
# ════════════════════════════════════════════════════════════════════════════
# (dataset, prefix, perturb_type, genes, combos, anchor, cell_states, state_embs, filter_cond)
JOBS = [
    # ── Single-gene hepatocyte ──────────────────────────────────────────────
    (hepa_dataset, "hepa_HIF1A_KO",  "delete",      [ENSEMBL["HIF1A"]], 0, None,            HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_CEBPA_OE",  "overexpress", [ENSEMBL["CEBPA"]], 0, None,            HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_RELA_KO",   "delete",      [ENSEMBL["RELA"]],  0, None,            HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_CD44_KO",   "delete",      [ENSEMBL["CD44"]],  0, None,            HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_PLAUR_KO",  "delete",      [ENSEMBL["PLAUR"]], 0, None,            HEPA_STATES, hepa_embs, "HCC"),
    # ── Single-gene macrophage ──────────────────────────────────────────────
    (mac_dataset,  "mac_SPP1_KO",    "delete",      [ENSEMBL["SPP1"]],  0, None,            MAC_STATES,  mac_embs,  "HCC"),
    (mac_dataset,  "mac_RELA_KO",    "delete",      [ENSEMBL["RELA"]],  0, None,            MAC_STATES,  mac_embs,  "HCC"),
    # ── Combos hepatocyte (anchor + single gene, both deleted) ─────────────
    (hepa_dataset, "hepa_HIF1A_RELA_KO",  "delete", [ENSEMBL["RELA"]],  1, ENSEMBL["HIF1A"], HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_PLAUR_PLAU_KO",  "delete", [ENSEMBL["PLAU"]],  1, ENSEMBL["PLAUR"], HEPA_STATES, hepa_embs, "HCC"),
    (hepa_dataset, "hepa_SPP1_CD44_KO",   "delete", [ENSEMBL["CD44"]],  1, ENSEMBL["SPP1"],  HEPA_STATES, hepa_embs, "HCC"),
    # CEBPA OE + RELA KO: CEBPA overexpressed as anchor; RELA deleted as pair gene
    # Note: anchor uses same perturb_type; both get OE here. Post-hoc: compare
    # hepa_CEBPA_OE x hepa_RELA_KO for intersection (mixed-type combo).
    # ── Combos macrophage ───────────────────────────────────────────────────
    (mac_dataset,  "mac_SPP1_CD44_KO",    "delete", [ENSEMBL["CD44"]],  1, ENSEMBL["SPP1"],  MAC_STATES,  mac_embs,  "HCC"),
]

for job in JOBS:
    try:
        run_perturb(*job)
    except Exception as e:
        log.error(f"FAILED {job[1]}: {e}", exc_info=True)

log.info("=== Geneformer HIGH-priority pipeline complete ===")
