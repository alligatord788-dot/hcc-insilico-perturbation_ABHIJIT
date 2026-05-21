import pickle, glob, numpy as np

for job in ["hepa_MDK_SDC1_KO", "hepa_MDK_SDC4_KO", "stell_SDC1_SDC4_KO"]:
    pkls = glob.glob(f"c:/KSBS/Geneformer/results/geneformer/perturb/{job}/*.pickle")
    print(f"\n=== {job} ===")
    for p in pkls:
        print(f"  File: {p}")
        with open(p, "rb") as f:
            d = pickle.load(f)
        print(f"  Top-level keys ({len(d)}): {list(d.keys())[:8]}")
        for tk, tv in list(d.items())[:3]:
            if isinstance(tv, dict):
                print(f"    [{tk!r}] dict len={len(tv)}")
                for kk, vv in list(tv.items())[:5]:
                    print(f"      {kk!r}: {type(vv).__name__} = {repr(vv)[:80]}")
            elif isinstance(tv, np.ndarray):
                print(f"    [{tk!r}] ndarray shape={tv.shape}")
            else:
                print(f"    [{tk!r}] {type(tv).__name__} = {repr(tv)[:80]}")
