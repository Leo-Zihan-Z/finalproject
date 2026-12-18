"""Reproduce the state-only AR baseline and training-window sensitivity check.

Inputs: CDC WONDER Compressed Mortality, 1994–1998 (ICD-9 homicide intent),
and Underlying Cause of Death, 1999–2020 (ICD-10 homicide intent).
Group each export by State and Year. Select all ages, both sexes, all
race/ethnicity groups, and homicide by all methods. Export Deaths,
Population, and Age Adjusted Rate (2000 U.S. standard) as tab-delimited text.

Requires numpy and pandas. From the repository root:
    python vignettes/project-code/gunleg_ar_baseline.py cdc_1994_1998.tsv cdc_1999_2020.tsv > ar_results.csv

The input exports are not included.
"""

import argparse
from pathlib import Path
from io import StringIO
import numpy as np
import pandas as pd

def read(p):
    s=Path(p).read_text(encoding='utf-8-sig')
    s=s.split('\n---')[0]
    z=pd.read_csv(StringIO(s),sep='\t',dtype=str,on_bad_lines='skip')
    z=z[pd.to_numeric(z.Year,errors='coerce').notna()].copy()
    z.State=z.State.ffill().str.replace(r' \(\d{2}\)$','',regex=True).str.strip()
    for k in ['Year','Deaths','Population','Age Adjusted Rate']:
        z[k]=pd.to_numeric(z[k].str.replace(',',''),errors='coerce')
    return z[['State','Year','Deaths','Population','Age Adjusted Rate']].drop_duplicates()

def adjacent_mask(years, omit=()):
    years=np.asarray(years)
    included=~np.isin(years, omit)
    return (np.diff(years)==1) & included[:-1] & included[1:]

def arfit(y, keep):
    a,b=np.linalg.lstsq(np.column_stack([np.ones(keep.sum()),y[:-1][keep]]),y[1:][keep],rcond=None)[0]
    p1=a+b*y[-1]
    return np.array([p1,a+b*p1]), b

def run(z):
    """Compare the two training windows on the same held-out outcomes."""
    print("State,start,pred2019,pred2020,actual2019,actual2020,MAE_100k")
    for loc in ("California", "Ohio", "Arkansas"):
        for begin in (2014, 1994):
            years = np.arange(begin, 2021)
            series = z.loc[z.State.eq(loc)].set_index("Year").reindex(years)
            y = series["Age Adjusted Rate"].to_numpy()
            if not np.isfinite(y).all():
                raise ValueError(f"Missing age-adjusted rates for {loc}: {years[~np.isfinite(y)].tolist()}")
            pred, _ = arfit(y[:-2], adjacent_mask(years[:-2]))
            actual = y[-2:]
            mae = np.abs(actual - pred).mean()
            print(f"{loc},{begin}," + ",".join(f"{v:.4f}" for v in [*pred, *actual, mae]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("icd9")
    parser.add_argument("icd10")
    args = parser.parse_args()
    data = pd.concat([read(args.icd9), read(args.icd10)], ignore_index=True)
    if data.duplicated(["State", "Year"]).any():
        raise ValueError("The input exports contain duplicate state-year rows.")
    run(data)
