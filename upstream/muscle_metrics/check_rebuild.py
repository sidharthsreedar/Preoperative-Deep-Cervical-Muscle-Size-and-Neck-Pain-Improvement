import pandas as pd, numpy as np, sys
rb=sys.argv[1]; orig=sys.argv[2]
V=pd.concat([pd.read_csv(f"{rb}/v_a.csv"),pd.read_csv(f"{rb}/v_b.csv")]).sort_values("ID").reset_index(drop=True)
I=pd.concat([pd.read_csv(f"{rb}/i_a.csv"),pd.read_csv(f"{rb}/i_b.csv")]).sort_values("ID").reset_index(drop=True)
V.to_csv(f"{rb}/MUSCLEMAP_VOL_CSA_rebuilt.csv",index=False); I.to_csv(f"{rb}/MUSCLEMAP_IMF_rebuilt.csv",index=False)
for name,R in [("VOL_CSA",V),("IMF",I)]:
    O=pd.read_csv(f"{orig}/MUSCLEMAP_{name}.csv").sort_values("ID").reset_index(drop=True)
    assert list(O.ID)==list(R.ID), "ID mismatch"
    cols=[c for c in O.columns if c!="ID"]; assert set(cols)==set(R.columns)-{"ID"}, set(cols)^set(R.columns)
    diff=(R[cols]-O[cols]).abs(); rel=diff/O[cols].abs().replace(0,np.nan)
    exact=np.isclose(R[cols],O[cols],rtol=1e-9,atol=1e-12)
    print(f"== {name}: {len(O)} patients x {len(cols)} columns; exact matches {exact.mean()*100:.2f}%")
    print("   max abs diff:", diff.max().max(), " max rel diff:", rel.max().max())
    if name=="IMF":
        side=[c for c in cols if c.endswith(("_L","_R"))]
        d=(R[side]-O[side]); print("   per-muscle IMF diffs: exact", np.isclose(R[side],O[side],atol=1e-12).mean().round(4),
              " |diff| median",float(d.abs().stack().median()), " 95th pct",float(d.abs().stack().quantile(.95)), " max",float(d.abs().max().max()))
        print("   correlation per column (min):", min(np.corrcoef(R[c],O[c])[0,1] for c in cols))
    else:
        bad=[c for c in cols if not np.allclose(R[c],O[c],rtol=1e-9)]; print("   columns not exact:",bad)
