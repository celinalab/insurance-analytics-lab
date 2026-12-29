"""
Week 03 - ODP 부트스트랩으로 준비금 분포 만들기

Week 01에서는 Chain Ladder로 IBNR "한 숫자"와 Mack 표준오차를 구했다.
이번에는 같은 삼각형을 과대산포 포아송(ODP) 모형으로 보고, 잔차를 재표본추출(bootstrap)해서
준비금의 "분포" 전체를 만든다. 분포가 있으면 75%, 99.5% 같은 분위수를 바로 읽을 수 있다.

절차 (England & Verrall 1999, 2002):
    1) Chain Ladder 개발계수로 위쪽 삼각형의 기대 증분손해 m_ij 를 거꾸로 계산
    2) 피어슨 잔차 r_ij = (C_ij - m_ij) / sqrt(m_ij), 산포모수 phi = sum r^2 / (n - p)
    3) 잔차를 복원추출해 가짜 삼각형 C*_ij = m_ij + r* sqrt(m_ij) 생성
    4) 가짜 삼각형에 Chain Ladder를 다시 적용 -> 미래 증분손해의 기댓값 (모수 오차)
    5) 각 미래 칸을 평균 m, 분산 phi*m 인 감마분포에서 한 번 더 뽑음 (과정 오차)
    6) 3~5를 수천 번 반복 -> 준비금 분포

실행:
    python odp_bootstrap.py                      # 기본: 10,000회, 자유도 보정, 감마 과정오차
    python odp_bootstrap.py --n-sims 2000        # 반복 횟수 바꾸기
    python odp_bootstrap.py --adjust hat         # 잔차 보정을 hat matrix 방식으로
    python odp_bootstrap.py --no-process         # 과정 오차 없이 모수 오차만
    python odp_bootstrap.py --exclude 2004 4     # 특정 칸(사고연도, 경과연수)의 잔차를 재표본에서 제외
    python odp_bootstrap.py --seed 7             # 난수 시드 바꾸기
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
PCTS = [50, 75, 90, 95, 99, 99.5]


# ---------------------------------------------------------------------------
# 1. 데이터와 Chain Ladder (Week 01과 같은 계산)
# ---------------------------------------------------------------------------
def load_incremental(path: Path = DATA) -> pd.DataFrame:
    inc = pd.read_csv(path, index_col=0)
    inc.columns = [int(c) for c in inc.columns]
    return inc


def cl_factors(cum: np.ndarray) -> np.ndarray:
    """가중평균 개발계수 f_j = sum C_{i,j+1} / sum C_{i,j} (관측된 행만)."""
    n = cum.shape[1]
    f = np.ones(n - 1)
    for j in range(n - 1):
        rows = ~np.isnan(cum[:, j + 1])
        f[j] = cum[rows, j + 1].sum() / cum[rows, j].sum()
    return f


def fitted_incremental(cum: np.ndarray, f: np.ndarray) -> np.ndarray:
    """최근 대각선에서 출발해 개발계수로 '거꾸로' 나눠 위쪽 삼각형의 기대 누적손해를 만들고,
    차분해서 기대 증분손해 m_ij 를 얻는다. 이 값은 ODP GLM의 적합값과 정확히 같다."""
    I, n = cum.shape
    fit_cum = np.full_like(cum, np.nan)
    for i in range(I):
        last = np.where(~np.isnan(cum[i]))[0][-1]
        fit_cum[i, last] = cum[i, last]
        for j in range(last - 1, -1, -1):
            fit_cum[i, j] = fit_cum[i, j + 1] / f[j]
    m = fit_cum.copy()
    m[:, 1:] = fit_cum[:, 1:] - fit_cum[:, :-1]
    return m


def future_incremental(cum: np.ndarray, f: np.ndarray) -> np.ndarray:
    """아래쪽 삼각형(미래)의 기대 증분손해. 관측된 칸은 NaN."""
    I, n = cum.shape
    full = cum.copy()
    for i in range(I):
        for j in range(1, n):
            if np.isnan(full[i, j]):
                full[i, j] = full[i, j - 1] * f[j - 1]
    fut = np.full_like(cum, np.nan)
    for i in range(I):
        for j in range(1, n):
            if np.isnan(cum[i, j]):
                fut[i, j] = full[i, j] - full[i, j - 1]
    return fut


# ---------------------------------------------------------------------------
# 2. 피어슨 잔차와 산포모수
# ---------------------------------------------------------------------------
def design_matrix(mask: np.ndarray) -> np.ndarray:
    """ODP GLM: log m_ij = c + a_i + b_j. 관측된 칸만 행으로 쓴다 (hat matrix 계산용)."""
    I, n = mask.shape
    rows = []
    for i in range(I):
        for j in range(n):
            if mask[i, j]:
                x = np.zeros(1 + (I - 1) + (n - 1))
                x[0] = 1
                if i > 0:
                    x[i] = 1
                if j > 0:
                    x[I - 1 + j] = 1
                rows.append(x)
    return np.array(rows)


def pearson_residuals(inc: np.ndarray, m: np.ndarray, adjust: str = "dof"):
    """잔차와 산포모수 phi를 반환한다.

    adjust="dof": 모든 잔차에 sqrt(n/(n-p)) 를 곱한다 (England & Verrall 2002)
    adjust="hat": 칸마다 1/sqrt(1-h_ij) 를 곱한다 (h = hat matrix 대각원소, Pinheiro et al. 2003)
    """
    obs = ~np.isnan(inc)
    r = np.where(obs, (inc - m) / np.sqrt(m), np.nan)
    n_obs = int(obs.sum())
    p = inc.shape[0] + inc.shape[1] - 1
    phi = np.nansum(r ** 2) / (n_obs - p)

    if adjust == "dof":
        r_adj = r * np.sqrt(n_obs / (n_obs - p))
    elif adjust == "hat":
        X = design_matrix(obs)
        w = m[obs]
        Xw = X * np.sqrt(w)[:, None]
        H = Xw @ np.linalg.solve(X.T @ (X * w[:, None]), Xw.T)
        h = np.clip(np.diag(H), 0, 1 - 1e-12)
        r_adj = r.copy()
        r_adj[obs] = r[obs] / np.sqrt(1 - h)
        r_adj[obs] = np.where(h > 1 - 1e-8, 0.0, r_adj[obs])  # 모서리 칸(h=1)은 잔차 0
    else:
        raise ValueError("adjust must be 'dof' or 'hat'")
    return r, r_adj, phi


# ---------------------------------------------------------------------------
# 3. 부트스트랩
# ---------------------------------------------------------------------------
def bootstrap(inc_df: pd.DataFrame, n_sims: int = 10_000, adjust: str = "dof",
              process: bool = True, exclude=None, seed: int = 2026):
    """사고연도별 준비금 시뮬레이션 결과(n_sims x I)와 진단값을 반환한다."""
    rng = np.random.default_rng(seed)
    inc = inc_df.to_numpy(dtype=float)
    obs = ~np.isnan(inc)
    cum = np.cumsum(np.nan_to_num(inc), axis=1)
    cum[~obs] = np.nan

    f = cl_factors(cum)
    m = fitted_incremental(cum, f)
    r, r_adj, phi = pearson_residuals(inc, m, adjust)

    # 재표본에 쓸 잔차 풀: 관측된 칸 전부. 모서리 두 칸(잔차가 정확히 0)은 정보가 없으므로 뺀다.
    pool_mask = obs.copy()
    pool_mask[0, -1] = False
    pool_mask[-1, 0] = False
    if exclude:
        for ay, dev in exclude:
            i = list(inc_df.index).index(ay)
            j = list(inc_df.columns).index(dev)
            pool_mask[i, j] = False
    pool = r_adj[pool_mask]

    I, n = inc.shape
    obs_idx = np.where(obs)
    reserves = np.zeros((n_sims, I))
    for s in range(n_sims):
        r_star = rng.choice(pool, size=len(obs_idx[0]), replace=True)
        inc_star = np.full_like(inc, np.nan)
        inc_star[obs_idx] = m[obs_idx] + r_star * np.sqrt(m[obs_idx])
        cum_star = np.cumsum(np.nan_to_num(inc_star), axis=1)
        cum_star[~obs] = np.nan
        f_star = cl_factors(cum_star)
        fut = future_incremental(cum_star, f_star)
        if process:
            mu = np.nan_to_num(fut)
            pos = mu > 0
            draw = np.zeros_like(mu)
            # 감마(shape = mu/phi, scale = phi): 평균 mu, 분산 phi*mu
            draw[pos] = rng.gamma(mu[pos] / phi, phi)
            draw[~pos] = mu[~pos]  # 음수 기댓값이면 그대로 둔다 (드묾)
            fut = np.where(np.isnan(fut), np.nan, draw)
        reserves[s] = np.nansum(fut, axis=1)

    point = np.nansum(future_incremental(cum, f), axis=1)
    diag = {"f": f, "m": m, "residuals": r, "residuals_adj": r_adj, "phi": phi,
            "point": point, "n_obs": int(obs.sum()), "p": I + n - 1}
    return reserves, diag


def analytic_odp(inc_df: pd.DataFrame):
    """ODP GLM의 해석적 예측오차 (Renshaw 1994, England & Verrall 2002).
    MSEP = phi * R + g' Cov(beta) g,  g = sum_{미래 칸} m_ij x_ij"""
    inc = inc_df.to_numpy(dtype=float)
    obs = ~np.isnan(inc)
    cum = np.cumsum(np.nan_to_num(inc), axis=1)
    cum[~obs] = np.nan
    f = cl_factors(cum)
    m = fitted_incremental(cum, f)
    _, _, phi = pearson_residuals(inc, m, "dof")
    fut = future_incremental(cum, f)
    X_obs = design_matrix(obs)
    fut_mask = ~obs
    fut_mask[:, 0] = False
    X_fut = design_matrix(fut_mask)
    mu_fut = fut[fut_mask]
    cov = phi * np.linalg.inv(X_obs.T @ (X_obs * m[obs][:, None]))
    g = mu_fut @ X_fut
    R = mu_fut.sum()
    msep = phi * R + g @ cov @ g
    return R, np.sqrt(msep), phi


# ---------------------------------------------------------------------------
# 4. 요약과 그림
# ---------------------------------------------------------------------------
def summarize(reserves: np.ndarray, point: np.ndarray, index) -> pd.DataFrame:
    rows = {}
    for k, ay in enumerate(index):
        x = reserves[:, k]
        rows[ay] = [point[k], x.mean(), x.std(ddof=1)] + list(np.percentile(x, PCTS))
    tot = reserves.sum(axis=1)
    rows["Total"] = [point.sum(), tot.mean(), tot.std(ddof=1)] + list(np.percentile(tot, PCTS))
    cols = ["CL_point", "Mean", "SD"] + [f"P{p:g}" for p in PCTS]
    df = pd.DataFrame.from_dict(rows, orient="index", columns=cols)
    df["CV"] = df["SD"] / df["Mean"].where(df["Mean"].abs() > 1, np.nan)
    return df


def plot_distribution(total: np.ndarray, point: float, path: Path):
    p75, p995 = np.percentile(total, [75, 99.5])
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.hist(total / 1e6, bins=80, color="#3b6ea5", alpha=0.85)
    for v, lab, ls in [(point, "CL point", "-"), (total.mean(), "mean", "--"),
                       (p75, "75th pct", ":"), (p995, "99.5th pct", "-.")]:
        ax.axvline(v / 1e6, color="#c0392b" if "99.5" in lab else "#222",
                   ls=ls, lw=1.3, label=f"{lab}: {v / 1e6:,.2f}m")
    ax.set_title("Total reserve distribution (ODP bootstrap)")
    ax.set_xlabel("Total reserve (millions)")
    ax.set_ylabel("Simulations")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def plot_residuals(r_adj: np.ndarray, index, path: Path):
    I, n = r_adj.shape
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, by, lab in [(axes[0], "dev", "Development year"), (axes[1], "ay", "Accident year")]:
        for i in range(I):
            for j in range(n):
                if not np.isnan(r_adj[i, j]):
                    x = j + 1 if by == "dev" else index[i]
                    ax.scatter(x, r_adj[i, j], s=14, color="#3b6ea5")
        ax.axhline(0, color="#888", lw=0.8)
        ax.set_xlabel(lab)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Adjusted Pearson residual")
    fig.suptitle("Residuals should look like noise: no trend by development or accident year")
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-sims", type=int, default=10_000)
    ap.add_argument("--adjust", default="dof", choices=["dof", "hat"])
    ap.add_argument("--no-process", action="store_true", help="과정 오차(감마 추출) 없이 모수 오차만")
    ap.add_argument("--exclude", type=int, nargs=2, action="append", metavar=("AY", "DEV"),
                    help="재표본 잔차 풀에서 뺄 칸 (여러 번 쓸 수 있음)")
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    inc_df = load_incremental()
    reserves, d = bootstrap(inc_df, args.n_sims, args.adjust, not args.no_process,
                            args.exclude, args.seed)
    summary = summarize(reserves, d["point"], list(inc_df.index))
    R, se_analytic, phi = analytic_odp(inc_df)

    pd.set_option("display.width", 160)
    pd.set_option("display.float_format", lambda x: f"{x:,.0f}" if abs(x) >= 10 else f"{x:.3f}")
    print(f"\n설정: n_sims={args.n_sims:,}, adjust={args.adjust}, "
          f"process={'off' if args.no_process else 'gamma'}, seed={args.seed}"
          + (f", exclude={args.exclude}" if args.exclude else ""))
    print(f"관측 칸 n={d['n_obs']}, 모수 p={d['p']}, 산포모수 phi={d['phi']:,.0f}")
    print("\n[사고연도별 준비금 분포]")
    print(summary.to_string())

    t = summary.loc["Total"]
    print(f"\nCL 점추정 총 준비금        : {t['CL_point']:,.0f}")
    print(f"부트스트랩 평균 / 표준편차 : {t['Mean']:,.0f} / {t['SD']:,.0f} (CV {t['CV']:.1%})")
    print(f"ODP 해석적 예측오차        : {se_analytic:,.0f} (CV {se_analytic / R:.1%})")
    print(f"75% 분위수 - 평균          : {t['P75'] - t['Mean']:,.0f}  (IFRS17 위험조정을 신뢰수준 75%로 잡는다면)")
    print(f"99.5% 분위수 - 평균        : {t['P99.5'] - t['Mean']:,.0f}  (K-ICS 신뢰수준 99.5%, 단 1년이 아닌 전기간 기준)")

    summary.to_csv(OUT / "reserve_distribution.csv")
    pd.DataFrame(reserves, columns=inc_df.index).assign(Total=reserves.sum(axis=1)) \
        .round(0).to_csv(OUT / "simulations.csv", index=False)
    plot_distribution(reserves.sum(axis=1), t["CL_point"], OUT / "total_reserve_hist.png")
    plot_residuals(d["residuals_adj"], list(inc_df.index), OUT / "residuals.png")
    print(f"\n결과 저장: {OUT}/reserve_distribution.csv, simulations.csv, total_reserve_hist.png, residuals.png")


if __name__ == "__main__":
    main()
