"""
Week 02 - Bornhuetter-Ferguson(BF)과 Chain Ladder(CL) 비교

같은 지급손해 삼각형으로 CL과 BF 최종손해를 계산하고, 10년 뒤 실제로 지급된 금액과 맞춰본다.
BF는 "예상손해율(a priori ELR)"을 쓰기 때문에, 그 손해율을 어떻게 정하느냐가 결과를 좌우한다.

데이터: CAS Loss Reserving Database (NAIC Schedule P, 상업용 자동차 comauto, 사고연도 1998~2007)
        2007년 말 시점의 삼각형만 보고 추정한 뒤, 2016년까지의 실제 지급액(10년차)과 비교한다.

실행:
    python bf_vs_cl.py                                   # 기본: Erie Ins Exchange Grp
    python bf_vs_cl.py --elr 0.60                        # 예상손해율을 직접 지정
    python bf_vs_cl.py --rate-change 0.08                # 2003년 이후 매년 요율 8% 인상을 반영해 ELR 조정
    python bf_vs_cl.py --company "State Farm Mut Grp"    # 다른 회사
    python bf_vs_cl.py --shock-latest 0.3                # 최근 사고연도 1년차 지급이 30% 많았다면?
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "comauto_paid_1998_2007.csv"
OUT = HERE / "output"
DEFAULT_COMPANY = "Erie Ins Exchange Grp"
MATURE_AGE = 6  # 경과 6년 이상인 사고연도(1998~2002)를 '과거 경험'으로 본다


# ---------------------------------------------------------------------------
# 1. 데이터: 전체 정사각형(10×10) 중 2007년 말까지 관측된 위쪽 삼각형만 잘라낸다
# ---------------------------------------------------------------------------
def read_data(path: Path = DATA) -> pd.DataFrame:
    """CSV(회사·사고연도별 한 줄, paid_1~paid_10 = 경과 1~10년차 누적지급)를 긴 형태로 바꾼다."""
    w = pd.read_csv(path)
    d = w.melt(id_vars=["company", "accident_year", "premium"], var_name="lag", value_name="paid")
    d["lag"] = d["lag"].str.replace("paid_", "").astype(int)
    return d.sort_values(["company", "accident_year", "lag"]).reset_index(drop=True)


def load_company(company: str, path: Path = DATA):
    """회사 하나의 (누적 지급 정사각형, 위쪽 삼각형, 경과보험료)를 돌려준다."""
    d = read_data(path)
    g = d[d["company"] == company]
    if g.empty:
        raise SystemExit(f"회사를 찾을 수 없음: {company}")
    square = g.pivot(index="accident_year", columns="lag", values="paid").astype(float)
    premium = g.groupby("accident_year")["premium"].first().astype(float)
    n = square.shape[1]
    tri = square.copy()
    for i, ay in enumerate(tri.index):
        tri.loc[ay, tri.columns > n - i] = np.nan  # 2007년 말 이후 칸은 아직 모르는 값
    return square, tri, premium


# ---------------------------------------------------------------------------
# 2. Chain Ladder: 개발계수 -> 누적개발계수(CDF) -> 최종손해
# ---------------------------------------------------------------------------
def development_factors(tri: pd.DataFrame) -> np.ndarray:
    """가중평균 개발계수 f_j = sum C_{i,j+1} / sum C_{i,j} (Week 01과 동일)."""
    C = tri.to_numpy(dtype=float)
    n = C.shape[1]
    f = np.ones(n - 1)
    for j in range(n - 1):
        idx = np.where(~np.isnan(C[:, j + 1]))[0]
        f[j] = C[idx, j + 1].sum() / C[idx, j].sum()
    return f


def latest_and_cdf(tri: pd.DataFrame, f: np.ndarray):
    """사고연도별 현재 누적손해, 경과연수, 최종까지의 CDF."""
    C = tri.to_numpy(dtype=float)
    n = C.shape[1]
    cdf_by_age = np.append(np.cumprod(f[::-1])[::-1], 1.0)  # 경과 1년차 ... 10년차
    age = np.array([np.where(~np.isnan(r))[0][-1] + 1 for r in C])
    latest = np.array([r[~np.isnan(r)][-1] for r in C])
    return latest, age, cdf_by_age[age - 1]


# ---------------------------------------------------------------------------
# 3. 예상손해율(ELR)을 정하는 세 가지 방법
# ---------------------------------------------------------------------------
def elr_mature(latest, cdf, premium, age, mature_age=MATURE_AGE) -> float:
    """과거 경험: 충분히 경과한 사고연도의 CL 최종손해율(보험료 가중)."""
    m = age >= mature_age
    return (latest[m] * cdf[m]).sum() / premium[m].sum()


def elr_cape_cod(latest, cdf, premium) -> float:
    """Cape Cod(Stanard-Bühlmann): 모든 사고연도를 '지금까지 소진된 보험료'로 가중.

    ELR = sum(현재 누적손해) / sum(보험료 × 1/CDF)
    """
    return latest.sum() / (premium / cdf).sum()


def onlevel_elr(base_elr: float, years: np.ndarray, base_last_year: int, rate_change: float) -> np.ndarray:
    """요율 변경 반영(on-level): 기준기간 이후 매년 요율이 rate_change만큼 오르면
    같은 손해에 보험료가 더 걷히므로 손해율은 1/(1+r) 배씩 낮아진다."""
    k = np.clip(years - base_last_year, 0, None)
    return base_elr / (1.0 + rate_change) ** k


# ---------------------------------------------------------------------------
# 4. BF 최종손해 = 현재 누적손해 + (예상손해 × 아직 안 나온 비율)
# ---------------------------------------------------------------------------
def bornhuetter_ferguson(latest, cdf, premium, elr):
    pct_unreported = 1.0 - 1.0 / cdf
    ibnr = np.asarray(elr) * premium * pct_unreported
    return latest + ibnr


def run(company, elr=None, rate_change=0.0, shock_latest=0.0):
    square, tri, premium = load_company(company)
    if shock_latest:
        # 가장 최근 사고연도(1년차) 관측값에 충격을 준다: 큰 사고 1건이 일찍 지급된 상황 등
        tri.iloc[-1, 0] *= 1.0 + shock_latest
    P = premium.to_numpy()
    years = tri.index.to_numpy()
    f = development_factors(tri)
    latest, age, cdf = latest_and_cdf(tri, f)

    ult_cl = latest * cdf
    base = elr if elr is not None else elr_mature(latest, cdf, P, age)
    base_last_year = int(years[age >= MATURE_AGE].max())
    elr_i = onlevel_elr(base, years, base_last_year, rate_change)
    ult_bf = bornhuetter_ferguson(latest, cdf, P, elr_i)
    cc = elr_cape_cod(latest, cdf, P)
    ult_cc = bornhuetter_ferguson(latest, cdf, P, cc)

    actual = square[square.columns.max()].to_numpy()  # 10년차 실제 누적지급
    df = pd.DataFrame({
        "Premium": P, "Latest": latest, "Age": age, "CDF": cdf,
        "Pct_Developed": 1 / cdf, "ELR_BF": elr_i,
        "Ult_CL": ult_cl, "Ult_BF": ult_bf, "Ult_CapeCod": ult_cc, "Actual": actual,
    }, index=tri.index)
    for m in ["CL", "BF", "CapeCod"]:
        df[f"Err_{m}"] = df[f"Ult_{m}"] / df["Actual"] - 1
    df["Actual_LR"] = df["Actual"] / df["Premium"]
    return df, f, {"base_elr": base, "cape_cod_elr": cc}


# ---------------------------------------------------------------------------
# 5. 출력
# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--company", default=DEFAULT_COMPANY)
    p.add_argument("--elr", type=float, default=None, help="BF 예상손해율 직접 지정 (기본: 과거 경험)")
    p.add_argument("--rate-change", type=float, default=0.0,
                   help="기준기간 이후 연간 요율 변화율 (예: 0.08 = 매년 8%% 인상, -0.10 = 10%% 인하)")
    p.add_argument("--shock-latest", type=float, default=0.0,
                   help="가장 최근 사고연도의 1년차 지급액에 주는 충격 (예: 0.3 = 30%% 증가)")
    args = p.parse_args()

    df, f, info = run(args.company, args.elr, args.rate_change, args.shock_latest)
    OUT.mkdir(exist_ok=True)

    print(f"\n회사: {args.company} (상업용 자동차, 지급손해, 2007년 말 기준)")
    print("\n[개발계수 age-to-age]")
    print(pd.Series(f, index=[f"{j}-{j+1}" for j in range(1, len(f) + 1)]).round(3).to_string())
    src = "직접 지정" if args.elr is not None else f"과거 경험(경과 {MATURE_AGE}년 이상 사고연도)"
    print(f"\nBF 예상손해율: {info['base_elr']:.3f}  ({src}"
          + (f", 이후 연 {args.rate_change:+.0%} 요율 변화 반영)" if args.rate_change else ")"))
    print(f"Cape Cod 예상손해율: {info['cape_cod_elr']:.3f}")

    show = df[["Latest", "Pct_Developed", "ELR_BF", "Ult_CL", "Ult_BF", "Ult_CapeCod", "Actual",
               "Err_CL", "Err_BF", "Err_CapeCod", "Actual_LR"]].copy()
    fmt = {c: "{:,.0f}".format for c in ["Latest", "Ult_CL", "Ult_BF", "Ult_CapeCod", "Actual"]}
    fmt.update({c: "{:+.1%}".format for c in ["Err_CL", "Err_BF", "Err_CapeCod"]})
    fmt.update({c: "{:.3f}".format for c in ["Pct_Developed", "ELR_BF", "Actual_LR"]})
    print("\n[사고연도별 최종손해 추정 vs 실제(10년차 지급)]")
    print(show.to_string(formatters=fmt))

    recent = df.index[-3:]
    print("\n[최근 3개 사고연도 합계 오차]  (가장 불확실한 구간)")
    for m in ["CL", "BF", "CapeCod"]:
        e = df.loc[recent, f"Ult_{m}"].sum() / df.loc[recent, "Actual"].sum() - 1
        print(f"  {m:8s} {e:+.1%}")
    reserve_actual = (df["Actual"] - df["Latest"]).sum()
    print("\n[전체 미지급 준비금(실제 10년차 - 현재)]")
    print(f"  실제     {reserve_actual:,.0f}")
    for m in ["CL", "BF", "CapeCod"]:
        r = (df[f"Ult_{m}"] - df["Latest"]).sum()
        print(f"  {m:8s} {r:,.0f}  ({r / reserve_actual - 1:+.1%})")

    df.to_csv(OUT / "summary.csv")
    _plot(df, args.company)
    print(f"\n결과 저장: {OUT}/summary.csv, loss_ratio_by_year.png")


def _plot(df, company):
    fig, ax = plt.subplots(figsize=(9, 4.5))
    x = df.index.astype(str)
    ax.plot(x, df["Actual_LR"], "o-", color="#222222", label="Actual (10-yr paid) / premium")
    ax.plot(x, df["Ult_CL"] / df["Premium"], "s--", color="#3b6ea5", label="Chain Ladder")
    ax.plot(x, df["Ult_BF"] / df["Premium"], "^--", color="#c0504d", label="Bornhuetter-Ferguson")
    ax.plot(x, df["ELR_BF"], ":", color="#c0504d", alpha=0.6, label="BF a priori ELR")
    ax.set_title(f"Ultimate loss ratio by accident year - {company} (comauto, as of 2007)")
    ax.set_xlabel("Accident year")
    ax.set_ylabel("Loss ratio")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "loss_ratio_by_year.png", dpi=150)


if __name__ == "__main__":
    main()
