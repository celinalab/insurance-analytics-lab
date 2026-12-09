"""
Week 01 - Chain Ladder 준비금(IBNR) 추정 + Mack 표준오차

손해율 삼각형(loss triangle)으로 아직 보고되지 않은 미래 보험금(IBNR)을 추정한다.
라이브러리 없이 numpy/pandas로 직접 구현하고, 결과를 chainladder 패키지와 비교해 검증한다.

실행:
    python chain_ladder.py
    python chain_ladder.py --tail 1.05            # 꼬리계수(tail factor) 적용
    python chain_ladder.py --exclude-latest 1     # 최근 대각선 N개를 개발계수 산출에서 제외
    python chain_ladder.py --latest 3             # 최근 대각선 N개만으로 개발계수 산출
    python chain_ladder.py --average simple       # 단순평균 개발계수 사용
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "genins_incremental.csv"
OUT = HERE / "output"


# ---------------------------------------------------------------------------
# 1. 데이터 불러오기: 증분(incremental) -> 누적(cumulative) 삼각형
# ---------------------------------------------------------------------------
def load_triangle(path: Path = DATA) -> pd.DataFrame:
    """증분 삼각형 CSV를 읽어 누적 삼각형으로 변환한다.

    행 = 사고연도(accident year), 열 = 경과연수(development year).
    아직 관측되지 않은 칸은 NaN.
    """
    inc = pd.read_csv(path, index_col=0)
    inc.columns = [int(c) for c in inc.columns]
    cum = inc.cumsum(axis=1, skipna=False)
    return cum


# ---------------------------------------------------------------------------
# 2. 개발계수(age-to-age factor) 계산
# ---------------------------------------------------------------------------
def development_factors(cum: pd.DataFrame, average: str = "volume",
                        exclude_latest: int = 0, latest: int = 0) -> np.ndarray:
    """경과연수 j -> j+1 개발계수 f_j 를 계산한다.

    average="volume": 가중평균  f_j = sum C_{i,j+1} / sum C_{i,j}  (Mack 모형의 기본)
    average="simple": 단순평균  f_j = mean(C_{i,j+1} / C_{i,j})
    exclude_latest: 각 열에서 가장 최근 대각선 N개를 제외 (최근 추세가 이상할 때 쓰는 실무 기법)
    latest: 각 열에서 가장 최근 대각선 N개만 사용 (0이면 전체). 최근 환경 변화를 반영하는 실무 기법
    """
    C = cum.to_numpy(dtype=float)
    n = C.shape[1]
    f = np.ones(n - 1)
    for j in range(n - 1):
        mask = ~np.isnan(C[:, j + 1])
        idx = np.where(mask)[0]
        if exclude_latest and len(idx) > exclude_latest:
            idx = idx[:-exclude_latest]
        if latest:
            idx = idx[-latest:]
        if average == "volume":
            f[j] = C[idx, j + 1].sum() / C[idx, j].sum()
        elif average == "simple":
            f[j] = np.mean(C[idx, j + 1] / C[idx, j])
        else:
            raise ValueError("average must be 'volume' or 'simple'")
    return f


# ---------------------------------------------------------------------------
# 3. 삼각형 채우기 -> 최종손해(ultimate), IBNR
# ---------------------------------------------------------------------------
def project(cum: pd.DataFrame, f: np.ndarray, tail: float = 1.0):
    C = cum.to_numpy(dtype=float)
    full = C.copy()
    n = C.shape[1]
    for i in range(C.shape[0]):
        for j in range(1, n):
            if np.isnan(full[i, j]):
                full[i, j] = full[i, j - 1] * f[j - 1]
    latest = np.array([row[~np.isnan(row)][-1] for row in C])
    ultimate = full[:, -1] * tail
    ibnr = ultimate - latest
    cdf = np.append(np.cumprod(f[::-1])[::-1], 1.0) * tail  # 누적개발계수 (to ultimate)
    summary = pd.DataFrame(
        {"Latest": latest, "Ultimate": ultimate, "IBNR": ibnr},
        index=cum.index,
    )
    return summary, pd.DataFrame(full, index=cum.index, columns=cum.columns), cdf


# ---------------------------------------------------------------------------
# 4. Mack(1993) 표준오차: "이 IBNR 추정이 얼마나 불확실한가"
# ---------------------------------------------------------------------------
def mack_std_err(cum: pd.DataFrame, f: np.ndarray, full: pd.DataFrame) -> np.ndarray:
    """사고연도별 Mack 표준오차(process + parameter error)를 계산한다.

    volume-weighted 개발계수, 꼬리계수 없음(tail=1)을 가정한 Mack(1993) 공식.
    마지막 sigma^2 는 Mack이 제안한 외삽식으로 추정한다.
    """
    C = cum.to_numpy(dtype=float)
    F = full.to_numpy(dtype=float)
    I, n = C.shape

    sigma2 = np.zeros(n - 1)
    for j in range(n - 1):
        idx = np.where(~np.isnan(C[:, j + 1]))[0]
        if len(idx) > 1:
            ratios = C[idx, j + 1] / C[idx, j]
            sigma2[j] = np.sum(C[idx, j] * (ratios - f[j]) ** 2) / (len(idx) - 1)
        else:  # 관측치가 1개뿐인 마지막 열: Mack 외삽
            sigma2[j] = min(sigma2[j - 1] ** 2 / sigma2[j - 2],
                            sigma2[j - 2], sigma2[j - 1])

    # 열별 관측치 합 (parameter error 계산용)
    col_sum = np.array([np.nansum(C[~np.isnan(C[:, j + 1]), j]) for j in range(n - 1)])

    se = np.zeros(I)
    for i in range(I):
        last_obs = np.where(~np.isnan(C[i]))[0][-1]
        if last_obs == n - 1:
            continue
        ult = F[i, -1]
        total = 0.0
        for k in range(last_obs, n - 1):
            total += (sigma2[k] / f[k] ** 2) * (1.0 / F[i, k] + 1.0 / col_sum[k])
        se[i] = np.sqrt(ult ** 2 * total)
    return se


# ---------------------------------------------------------------------------
# 5. 실행
# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--average", default="volume", choices=["volume", "simple"])
    p.add_argument("--tail", type=float, default=1.0)
    p.add_argument("--exclude-latest", type=int, default=0)
    p.add_argument("--latest", type=int, default=0)
    args = p.parse_args()

    OUT.mkdir(exist_ok=True)
    cum = load_triangle()
    f = development_factors(cum, args.average, args.exclude_latest, args.latest)
    summary, full, cdf = project(cum, f, args.tail)

    default_run = args.average == "volume" and args.tail == 1.0 and args.exclude_latest == 0 and args.latest == 0
    if default_run:
        summary["Mack_SE"] = mack_std_err(cum, f, full)
        summary["CV"] = summary["Mack_SE"] / summary["IBNR"].replace(0, np.nan)

    pd.set_option("display.float_format", lambda x: f"{x:,.0f}" if abs(x) >= 1000 or x == 0 else f"{x:.3f}")
    print("\n[개발계수 age-to-age]")
    print(pd.Series(f, index=[f"{j}-{j+1}" for j in cum.columns[:-1]]).round(4).to_string())
    print("\n[누적개발계수 CDF to ultimate]")
    print(pd.Series(cdf, index=cum.columns).round(4).to_string())
    print("\n[사고연도별 결과]")
    print(summary.to_string())
    print(f"\n총 IBNR: {summary['IBNR'].sum():,.0f}")
    if default_run:
        total_se = _total_mack_se(cum, f, full, summary["Mack_SE"].to_numpy())
        print(f"총 IBNR Mack 표준오차: {total_se:,.0f}  (CV {total_se / summary['IBNR'].sum():.1%})")

    summary.to_csv(OUT / "summary.csv")
    full.round(0).to_csv(OUT / "completed_triangle.csv")
    _plot(summary, default_run)
    print(f"\n결과 저장: {OUT}/summary.csv, completed_triangle.csv, ibnr_by_year.png")


def _total_mack_se(cum, f, full, se_i):
    """전체 IBNR의 Mack 표준오차 (연도 간 parameter error 상관 반영)."""
    C = cum.to_numpy(dtype=float)
    F = full.to_numpy(dtype=float)
    I, n = C.shape
    sigma2 = np.zeros(n - 1)
    for j in range(n - 1):
        idx = np.where(~np.isnan(C[:, j + 1]))[0]
        if len(idx) > 1:
            r = C[idx, j + 1] / C[idx, j]
            sigma2[j] = np.sum(C[idx, j] * (r - f[j]) ** 2) / (len(idx) - 1)
        else:
            sigma2[j] = min(sigma2[j - 1] ** 2 / sigma2[j - 2], sigma2[j - 2], sigma2[j - 1])
    col_sum = np.array([np.nansum(C[~np.isnan(C[:, j + 1]), j]) for j in range(n - 1)])
    last = [np.where(~np.isnan(C[i]))[0][-1] for i in range(I)]

    total = np.sum(se_i ** 2)
    for i in range(I):
        for k in range(i + 1, I):
            start = max(last[i], last[k])
            cov = sum(2 * sigma2[j] / f[j] ** 2 / col_sum[j] for j in range(start, n - 1))
            total += F[i, -1] * F[k, -1] * cov
    return np.sqrt(total)


def _plot(summary, with_se):
    fig, ax = plt.subplots(figsize=(9, 4.5))
    x = summary.index.astype(str)
    ax.bar(x, summary["IBNR"] / 1e6, color="#3b6ea5",
           yerr=(summary["Mack_SE"] / 1e6) if with_se else None, capsize=3)
    ax.set_title("IBNR by accident year (Chain Ladder, ±1 Mack s.e.)" if with_se
                 else "IBNR by accident year (Chain Ladder)")
    ax.set_xlabel("Accident year")
    ax.set_ylabel("IBNR (millions)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "ibnr_by_year.png", dpi=150)


if __name__ == "__main__":
    main()
