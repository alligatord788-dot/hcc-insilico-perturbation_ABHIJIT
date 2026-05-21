"""
Centroid analysis for remaining combos (stats step fails for multi-gene combos).
Reads raw perturb pickles and computes mean cosine-similarity shift toward Normal.

Run locally: python scripts/centroid_analysis_remaining.py
"""

import os, glob, pickle
import numpy as np

PERTURB_DIR = "c:/KSBS/Geneformer/results/geneformer/perturb"

JOBS = [
    "hepa_MDK_SDC1_KO",
    "hepa_MDK_SDC4_KO",
    "stell_SDC1_SDC4_KO",
]

results = []

for job in JOBS:
    job_dir = f"{PERTURB_DIR}/{job}"
    pickles = glob.glob(f"{job_dir}/*.pickle")
    if not pickles:
        print(f"[SKIP] No pickle found: {job}")
        continue

    all_vals = []
    for pkl_path in pickles:
        with open(pkl_path, "rb") as fh:
            d = pickle.load(fh)

        normal_dict = d.get("Normal", {})
        if not normal_dict:
            print(f"  [WARN] No 'Normal' key in {os.path.basename(pkl_path)}")
            continue

        for k, v in normal_dict.items():
            if isinstance(k, tuple) and len(k) >= 2 and k[-1] == "cell_emb":
                if isinstance(v, (list, np.ndarray)):
                    all_vals.extend([float(x) for x in v])
                else:
                    all_vals.append(float(v))

    if all_vals:
        mean_shift = float(np.mean(all_vals))
        n = len(all_vals)
        print(f"{job:30s}  mean_cos_sim_shift={mean_shift:+.4e}  N={n}")
        results.append((job, mean_shift, n))
    else:
        print(f"[WARN] No cell_emb values found for {job}")

print("\n--- Summary ---")
for job, mean_shift, n in results:
    print(f"{job}: {mean_shift:+.4e}  (N={n})")
