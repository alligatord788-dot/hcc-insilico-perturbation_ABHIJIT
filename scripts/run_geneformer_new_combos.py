"""
New GF combos + stellate KOs.

Jobs:
  hepa  — true double-KO combos (combos=0, anchor=None, genes=[A,B]):
            hepa_PLAUR_PLAU_KO  (re-run as true double KO)
            hepa_MDK_NCL_KO     (new)
            hepa_MDK_PLAUR_KO   (new)
            hepa_MDK_SPP1_KO    (new)

  stell — stellate prep + tokenize + state embs + single KOs:
            stell_PLAU_KO, stell_SDC1_KO, stell_SDC4_KO

  mac   — mac_PLAU_KO (single KO)

Note: PLAU, SDC1, SDC4 are non-TF genes — CellOracle cannot run them.
      GF can delete them from token sequences regardless.

docker run --gpus all -e TOKENIZERS_PARALLELISM=false \\
  -v "c:/KSBS/Geneformer/data/scRNA data/h5ad_exports":/work/data:ro \\
  -v c:/KSBS/Geneformer/results/geneformer:/work/results \\
  -v c:/KSBS/Geneformer/scripts:/work/scripts:ro \\
  geneformer:local python /work/scripts/run_geneformer_new_combos.py
"""

import os, shutil, pickle, logging
import anndata as ad
import numpy as np
import scipy.sparse as sp
from geneformer import (
    TranscriptomeTokenizer,
    EmbExtractor,
    InSilicoPerturber,
    InSilicoPerturberStats,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("gf_new_combos")

DATA        = "/work/data"
OUT         = "/work/results"
MODEL       = "/opt/Geneformer/Geneformer-V2-104M"
TMP         = "/tmp/gf_combos"
TOK_DIR     = f"{OUT}/tokenized"
PERTURB_DIR = f"{OUT}/perturb"
STATS_DIR   = f"{OUT}/stats"
EMBS_DIR    = f"{OUT}/embeddings"

for d in [TOK_DIR, PERTURB_DIR, STATS_DIR, EMBS_DIR, TMP]:
    os.makedirs(d, exist_ok=True)

ENSEMBL = {
    "HIF1A":  "ENSG00000100644",
    "CEBPA":  "ENSG00000245848",
    "RELA":   "ENSG00000173039",
    "SPP1":   "ENSG00000118785",
    "PLAUR":  "ENSG00000011422",
    "PLAU":   "ENSG00000122861",
    "MDK":    "ENSG00000110492",
    "NCL":    "ENSG00000115053",
    "NFKB1":  "ENSG00000109320",
    "SDC1":   "ENSG00000115884",
    "SDC4":   "ENSG00000124145",
}

HEPA_DATASET = f"{TOK_DIR}/hepatocyte_combined.dataset"
MAC_DATASET  = f"{TOK_DIR}/macrophage_kupffer.dataset"
HEPA_STATES  = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}
MAC_STATES   = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}
STELL_STATES = {"state_key": "condition", "start_state": "HCC",
                "goal_state": "Normal", "alt_states": []}

assert os.path.exists(HEPA_DATASET), f"Missing: {HEPA_DATASET}"
assert os.path.exists(MAC_DATASET),  f"Missing: {MAC_DATASET}"


# ── helpers ────────────────────────────────────────────────────────────────────
def tokenize(h5ad_path, prefix):
    dataset_path = f"{TOK_DIR}/{prefix}.dataset"
    if os.path.exists(dataset_path):
        log.info(f"Already tokenized: {dataset_path}")
        return dataset_path
    log.info(f"Tokenizing {prefix} ...")
    stage_dir = f"{TMP}/{prefix}"
    shutil.rmtree(stage_dir, ignore_errors=True)
    os.makedirs(stage_dir)
    shutil.copy(h5ad_path, f"{stage_dir}/{prefix}.h5ad")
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


def get_state_embs(dataset_path, cell_states, prefix,
                   max_ncells=1000, forward_batch_size=4):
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


def run_perturb(dataset_path, prefix, perturb_type, genes,
                cell_states, state_embs, filter_cond,
                forward_batch_size=8):
    stats_out = f"{STATS_DIR}/{prefix}"
    done_flag = f"{stats_out}/.done"
    if os.path.exists(done_flag):
        log.info(f"Already done: {prefix}")
        return
    perturb_out = f"{PERTURB_DIR}/{prefix}"
    os.makedirs(perturb_out, exist_ok=True)
    os.makedirs(stats_out, exist_ok=True)

    log.info(f"Perturbing: {prefix}  type={perturb_type}  genes={genes}")
    isp = InSilicoPerturber(
        perturb_type=perturb_type,
        genes_to_perturb=genes,
        combos=0,           # true simultaneous multi-gene KO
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


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Prepare Stellate h5ad for Geneformer
# ═══════════════════════════════════════════════════════════════════════════════
stell_gf_path = f"{OUT}/stellate_geneformer.h5ad"
if not os.path.exists(stell_gf_path):
    log.info("Preparing Stellate h5ad for Geneformer ...")
    stell = ad.read_h5ad(f"{DATA}/celloracle_stellate.h5ad")

    # Filter to HCC + Normal
    mask = stell.obs["condition"].isin(["HCC", "Normal"])
    stell = stell[mask].copy()
    log.info(f"  Stellate HCC+Normal: {stell.shape[0]} cells "
             f"({(stell.obs.condition=='HCC').sum()} HCC, "
             f"{(stell.obs.condition=='Normal').sum()} Normal)")

    # Back-convert log1p → linear scale
    X_arr    = stell.X.toarray() if sp.issparse(stell.X) else np.array(stell.X)
    X_linear = np.expm1(X_arr)
    stell.X  = sp.csr_matrix(X_linear.astype(np.float32))

    # n_counts from linear-scale row sums
    stell.obs["n_counts"] = np.array(X_linear.sum(axis=1)).flatten()

    # Keep minimal obs
    stell.obs = stell.obs[["condition", "n_counts"]].copy()

    stell.write_h5ad(stell_gf_path)
    del stell, X_arr, X_linear
    log.info(f"  Saved: {stell_gf_path}")
else:
    log.info(f"Stellate GF file already exists: {stell_gf_path}")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 2 — Tokenize stellate
# ═══════════════════════════════════════════════════════════════════════════════
stell_dataset = tokenize(stell_gf_path, "stellate_geneformer")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 3 — State embeddings
# stellate Normal cells = only 67 → reduced max_ncells to avoid empty state
# ═══════════════════════════════════════════════════════════════════════════════
hepa_embs  = get_state_embs(HEPA_DATASET, HEPA_STATES, "hepatocyte")
mac_embs   = get_state_embs(MAC_DATASET,  MAC_STATES,  "macrophage")
stell_embs = get_state_embs(stell_dataset, STELL_STATES, "stellate",
                             max_ncells=500, forward_batch_size=4)

log.info(f"Hepa embs keys:  {list(hepa_embs.keys())}")
log.info(f"Mac embs keys:   {list(mac_embs.keys())}")
log.info(f"Stell embs keys: {list(stell_embs.keys())}")


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 4 — Hepatocyte true double-KO combos
# combos=0 + genes=[A,B] → both deleted simultaneously; stats computed
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== Hepatocyte double-KO combos ===")

HEPA_COMBOS = [
    ("hepa_PLAUR_PLAU_KO",  [ENSEMBL["PLAUR"], ENSEMBL["PLAU"]]),   # re-run true double KO
    ("hepa_MDK_NCL_KO",     [ENSEMBL["MDK"],   ENSEMBL["NCL"]]),
    ("hepa_MDK_PLAUR_KO",   [ENSEMBL["MDK"],   ENSEMBL["PLAUR"]]),
    ("hepa_MDK_SPP1_KO",    [ENSEMBL["MDK"],   ENSEMBL["SPP1"]]),
]

for prefix, genes in HEPA_COMBOS:
    try:
        run_perturb(HEPA_DATASET, prefix, "delete", genes,
                    HEPA_STATES, hepa_embs, "HCC")
    except Exception as e:
        log.error(f"FAILED {prefix}: {e}", exc_info=True)


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 5 — Stellate single-gene KOs
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== Stellate single-gene KOs ===")

STELL_JOBS = [
    ("stell_PLAU_KO",  ENSEMBL["PLAU"]),
    ("stell_SDC1_KO",  ENSEMBL["SDC1"]),
    ("stell_SDC4_KO",  ENSEMBL["SDC4"]),
]

for prefix, ensembl_id in STELL_JOBS:
    try:
        run_perturb(stell_dataset, prefix, "delete", [ensembl_id],
                    STELL_STATES, stell_embs, "HCC",
                    forward_batch_size=4)
    except Exception as e:
        log.error(f"FAILED {prefix}: {e}", exc_info=True)


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 6 — Macrophage PLAU KO
# ═══════════════════════════════════════════════════════════════════════════════
log.info("\n=== Macrophage PLAU KO ===")

try:
    run_perturb(MAC_DATASET, "mac_PLAU_KO", "delete", [ENSEMBL["PLAU"]],
                MAC_STATES, mac_embs, "HCC")
except Exception as e:
    log.error(f"FAILED mac_PLAU_KO: {e}", exc_info=True)

log.info("\n=== GF new combos pipeline complete ===")
