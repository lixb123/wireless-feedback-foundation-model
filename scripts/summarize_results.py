from pathlib import Path
import pandas as pd

root=Path(__file__).resolve().parents[1]
for name in ["round1_full.csv", "round2_full.csv"]:
    p=root/"data"/"results"/name
    d=pd.read_csv(p)
    print(name, "rows=", len(d), "groups=", d.g.nunique())
    print(d.groupby("mode")[["request", "success", "timely"]].sum().to_string())
