"""
상업용 자동차 회사 전체로 CL vs BF 백테스트

한 회사 결과만 보면 우연일 수 있다. 데이터에 있는 모든 회사(사고연도 평균 순경과보험료 1천만 달러 이상,
10×10 정사각형이 온전한 27개사)에 대해
2007년 말 기준으로 CL·BF·Cape Cod 최종손해를 계산하고, 최근 3개 사고연도(2005~2007)의
실제 10년차 지급액 대비 오차를 비교한다.

실행:
    python backtest_all.py
    python backtest_all.py --min-premium 50000     # 더 큰 회사만 (사고연도 평균 순경과보험료, 천 달러)
"""

import argparse

import numpy as np
import pandas as pd

from bf_vs_cl import OUT, read_data, run

RECENT = 3


def backtest(min_premium: float) -> pd.DataFrame:
    d = read_data()
    rows = []
    for company, g in d.groupby("company"):
        prem = g.groupby("accident_year")["premium"].first()
        first_lag = g[g["lag"] == 1].set_index("accident_year")["paid"]
        # 보험료가 0이거나 1년차 지급이 0인 회사는 개발계수를 만들 수 없어 제외
        if (prem <= 0).any() or (first_lag <= 0).any() or prem.mean() < min_premium:
            continue
        df, _, info = run(company)
        r = df.iloc[-RECENT:]
        act = r["Actual"].sum()
        # 참고용: 실제 손해율을 미리 알았다면(현실에서는 불가능) BF는 얼마나 맞았을까
        oracle = (r["Latest"] + r["Actual_LR"] * r["Premium"] * (1 - 1 / r["CDF"])).sum()
        rows.append({
            "company": company,
            "premium_avg": prem.mean(),
            "elr_mature": info["base_elr"],
            "actual_lr_recent": act / r["Premium"].sum(),
            "err_CL": r["Ult_CL"].sum() / act - 1,
            "err_BF": r["Ult_BF"].sum() / act - 1,
            "err_CapeCod": r["Ult_CapeCod"].sum() / act - 1,
            "err_BF_oracle": oracle / act - 1,
        })
    res = pd.DataFrame(rows).set_index("company")
    # 예상손해율이 실제 손해율과 얼마나 달랐나 (BF의 '사전 판단'이 얼마나 빗나갔나)
    res["elr_gap"] = res["elr_mature"] / res["actual_lr_recent"] - 1
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--min-premium", type=float, default=10000)
    args = p.parse_args()

    res = backtest(args.min_premium)
    OUT.mkdir(exist_ok=True)
    res.to_csv(OUT / "backtest_all.csv")

    methods = ["CL", "BF", "CapeCod", "BF_oracle"]
    print(f"\n대상 회사: {len(res)}개 (상업용 자동차, 최근 {RECENT}개 사고연도 합계 기준)")
    print("\n[오차 요약]  |오차| = |추정 최종손해 / 실제 10년차 지급 - 1|")
    summ = pd.DataFrame({
        "|오차| 중앙값": [res[f"err_{m}"].abs().median() for m in methods],
        "평균 오차(편향)": [res[f"err_{m}"].mean() for m in methods],
        "CL보다 나은 비율": [np.nan] + [(res[f"err_{m}"].abs() < res["err_CL"].abs()).mean() for m in methods[1:]],
    }, index=["CL", "BF(과거 경험 ELR)", "Cape Cod", "BF(실제 손해율, 참고용)"])
    print(summ.to_string(float_format=lambda x: f"{x:+.1%}" if x < 0 else f"{x:.1%}", na_rep="-"))

    print("\n[예상손해율이 얼마나 맞았는지에 따라 나눠 보기]")
    bins = [-np.inf, -0.10, 0.10, np.inf]
    labels = ["ELR이 10% 넘게 낮음", "ELR 오차 ±10% 이내", "ELR이 10% 넘게 높음"]
    res["gap_group"] = pd.cut(res["elr_gap"], bins=bins, labels=labels)
    grp = res.groupby("gap_group", observed=False).agg(
        회사수=("err_CL", "size"),
        CL_중앙값=("err_CL", lambda s: s.abs().median()),
        BF_중앙값=("err_BF", lambda s: s.abs().median()),
        BF가_나은_비율=("err_BF", lambda s: (s.abs() < res.loc[s.index, "err_CL"].abs()).mean()),
    )
    print(grp.to_string(float_format=lambda x: f"{x:.1%}"))
    print(f"\n결과 저장: {OUT}/backtest_all.csv")


if __name__ == "__main__":
    main()
