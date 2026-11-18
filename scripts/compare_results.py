"""Compare every CSV that exists in both result folders. Usage: python compare_results.py <old_dir> <new_dir>
Columns present in both files are compared numerically (tolerance 1e-9); extra columns in the new file are listed."""
import os, sys
import numpy as np, pandas as pd

old_dir, new_dir = sys.argv[1], sys.argv[2]
for root, _, files in os.walk(old_dir):
    for name in sorted(files):
        if not name.endswith(".csv"):
            continue
        rel = os.path.relpath(os.path.join(root, name), old_dir)
        new_path = os.path.join(new_dir, rel)
        if not os.path.exists(new_path):
            print(f"MISSING in new: {rel}")
            continue
        a, b = pd.read_csv(os.path.join(root, name)), pd.read_csv(new_path)
        common = [c for c in a.columns if c in b.columns]
        extra = [c for c in b.columns if c not in a.columns]
        if len(a) != len(b):
            print(f"DIFF rows {rel}: {len(a)} vs {len(b)}")
            continue
        bad = []
        for c in common:
            x, y = a[c], b[c]
            if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
                if not np.allclose(x.values, y.values, rtol=1e-9, atol=1e-12, equal_nan=True):
                    bad.append(c)
            elif not (x.astype(str).values == y.astype(str).values).all():
                bad.append(c)
        status = "SAME" if not bad else f"DIFF in {bad}"
        print(f"{status}: {rel}" + (f" (new columns: {extra})" if extra else ""))
