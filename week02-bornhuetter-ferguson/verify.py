"""직접 구현한 CL·BF·Cape Cod 결과가 오픈소스 chainladder 패키지와 같은지 검증한다.

1) CL 최종손해       vs  cl.Chainladder
2) BF 최종손해       vs  cl.BornhuetterFerguson(apriori=ELR), sample_weight=경과보험료
   + 요율 변화 반영(사고연도별 ELR) BF도 같은 방식으로 비교
3) Cape Cod 최종손해 vs  cl.CapeCod(trend=0, decay=1)
4) 데이터 추출 확인: CSV의 값이 패키지에 내장된 CAS 원자료(clrd2025)와 같은지

실행: python verify.py   (chainladder 패키지 필요: pip install chainladder)
"""
import os

import numpy as np
import pandas as pd

from bf_vs_cl import DEFAULT_COMPANY, read_data, run

try:
    import chainladder as cl
except ImportError:
    raise SystemExit("SKIP chainladder 패키지가 없어 검증을 건너뜀 (pip install chainladder)")

COMPANIES = [DEFAULT_COMPANY, "State Farm Mut Grp", "Canal Ins Co Grp"]


def to_cl_triangle(company):
    """CSV에서 2007년 말까지 관측된 부분만 골라 chainladder Triangle로 만든다."""
    d = read_data()
    g = d[d["company"] == company].copy()
    g["dev_year"] = g["accident_year"] + g["lag"] - 1
    g = g[g["dev_year"] <= 2007]
    tri = cl.Triangle(g, origin="accident_year", development="dev_year",
                      columns=["paid", "premium"], cumulative=True)
    paid = tri["paid"]
    prem = tri["premium"].latest_diagonal
    return paid, prem


for company in COMPANIES:
    df, _, info = run(company)
    paid, prem = to_cl_triangle(company)

    ult_cl = cl.Chainladder().fit(paid).ultimate_.to_frame(origin_as_datetime=False).iloc[:, 0].to_numpy()
    assert np.allclose(df["Ult_CL"], ult_cl, rtol=1e-9), f"{company}: CL 불일치"

    bf = cl.BornhuetterFerguson(apriori=info["base_elr"]).fit(paid, sample_weight=prem)
    ult_bf = bf.ultimate_.to_frame(origin_as_datetime=False).iloc[:, 0].to_numpy()
    assert np.allclose(df["Ult_BF"], ult_bf, rtol=1e-9), f"{company}: BF 불일치"

    cc = cl.CapeCod(trend=0, decay=1).fit(paid, sample_weight=prem)
    ult_cc = cc.ultimate_.to_frame(origin_as_datetime=False).iloc[:, 0].to_numpy()
    assert np.allclose(df["Ult_CapeCod"], ult_cc, rtol=1e-9), f"{company}: Cape Cod 불일치"
    cc_elr = float(np.unique(np.round(cc.apriori_.values, 12))[0])
    assert abs(cc_elr - info["cape_cod_elr"]) < 1e-9, f"{company}: Cape Cod ELR 불일치"
    print(f"OK  {company}: CL·BF·Cape Cod 최종손해가 chainladder 패키지와 일치 "
          f"(BF ELR {info['base_elr']:.3f}, Cape Cod ELR {cc_elr:.3f})")

# 2-1) 요율 변화를 반영한 BF(사고연도마다 ELR이 다름): sample_weight에 '보험료 × ELR_i'를 넣고 apriori=1
df, _, _ = run(DEFAULT_COMPANY, rate_change=0.08)
paid, prem = to_cl_triangle(DEFAULT_COMPANY)
expected = prem * df["ELR_BF"].to_numpy()[:, None]
ult = cl.BornhuetterFerguson(apriori=1.0).fit(paid, sample_weight=expected).ultimate_
assert np.allclose(df["Ult_BF"], ult.to_frame(origin_as_datetime=False).iloc[:, 0].to_numpy(), rtol=1e-9), "on-level BF 불일치"
print("OK  요율 변화 반영 BF(--rate-change 0.08)도 chainladder 패키지와 일치")

# 4) CSV가 패키지 내장 CAS 원자료와 같은지 (추출 과정 확인)
raw = pd.read_csv(os.path.join(os.path.dirname(cl.__file__), "utils", "data", "clrd2025.csv"))
raw = raw[raw["LOB"] == "comauto"].rename(columns={
    "GRNAME": "company", "AccidentYear": "accident_year", "DevelopmentLag": "lag",
    "CumPaidLoss": "paid", "EarnedPremNet": "premium"})
key = ["company", "accident_year", "lag"]
m = read_data().merge(raw[key + ["paid", "premium"]], on=key, suffixes=("", "_src"), how="left")
assert m["paid_src"].notna().all() and (m["paid"] == m["paid_src"]).all() and (m["premium"] == m["premium_src"]).all(), \
    "CSV 추출값 불일치"
print(f"OK  CSV 데이터({m['company'].nunique()}개 회사)가 chainladder 내장 CAS 원자료(clrd2025)와 일치")
