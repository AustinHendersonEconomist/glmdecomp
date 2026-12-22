"""Compare replicates recomputed with the current glmdecomp (verify_version.do)
with the stored ones. The first chunk of 100 replicates is the last 100 rows of
each results file, because later chunks are prepended as they are saved."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parent / "results"
out = {}
for f in sorted(R.glob("verify_*_*.dta")):
    sc, n = f.stem.split("_")[1:]
    new = pd.read_stata(f)
    old = pd.read_stata(R / f"sim2_{sc}_{n}.dta").iloc[-100:].reset_index(drop=True).iloc[: len(new)]
    cols = [c for c in new.columns if c in old.columns]
    d = (new[cols] - old[cols]).abs().max()
    out[f"{sc}_{n}"] = dict(reps=len(new), max_abs_diff=float(d.max()), worst=d.idxmax())
    print(f"{sc:9s} {n:>5s}  reps {len(new)}  max |diff| {d.max():.2e}  ({d.idxmax()})")
(R / "verify_version.json").write_text(json.dumps(out, indent=1))
print("overall max", max(v["max_abs_diff"] for v in out.values()))
