"""직접 구현한 ODP 부트스트랩이 맞는지 네 가지로 검증한다.

1) 위쪽 삼각형 기대 증분손해 m_ij 가 statsmodels ODP GLM(준포아송) 적합값과 같은지,
   그리고 점추정 총 준비금이 Chain Ladder(Week 01) 값 18,680,856과 같은지
2) 해석적 ODP 예측오차가 statsmodels GLM의 공분산행렬로 따로 계산한 값과 같은지
   (England & Verrall 2002가 같은 데이터로 보고한 값: 약 2,946천, CV 16%)
3) 모수 오차만 뽑은 부트스트랩(hat 보정)이 오픈소스 chainladder 패키지의
   BootstrapODPSample(hat_adj=True) + Chainladder 결과와 같은 분포인지 (평균·표준편차 2% 이내)
4) 기본 설정(자유도 보정 + 감마 과정오차)의 부트스트랩 표준편차가 해석적 예측오차와 비슷한지 (6% 이내)

실행: python verify.py   (statsmodels, chainladder 필요)
"""
import warnings

import numpy as np
import pandas as pd

from odp_bootstrap import analytic_odp, bootstrap, cl_factors, fitted_incremental, future_incremental, load_incremental

warnings.filterwarnings("ignore")
CL_TOTAL = 18_680_856  # Week 01 결과 (chainladder 패키지와 일치)

inc_df = load_incremental()
inc = inc_df.to_numpy(dtype=float)
obs = ~np.isnan(inc)
cum = np.cumsum(np.nan_to_num(inc), axis=1)
cum[~obs] = np.nan
f = cl_factors(cum)
m = fitted_incremental(cum, f)

# 1) GLM 적합값 비교 ---------------------------------------------------------
import statsmodels.api as sm

rows = [(i, j, inc[i, j]) for i in range(inc.shape[0]) for j in range(inc.shape[1])]
long = pd.DataFrame(rows, columns=["i", "j", "y"])
X = sm.add_constant(pd.get_dummies(long[["i", "j"]].astype(str), drop_first=True).astype(float))
o = long["y"].notna().to_numpy()
glm = sm.GLM(long.loc[o, "y"], X[o], family=sm.families.Poisson()).fit(scale="X2")
assert np.allclose(glm.fittedvalues.to_numpy(), m[obs], rtol=1e-8), "GLM 적합값 불일치"
point = np.nansum(future_incremental(cum, f))
assert round(point) == CL_TOTAL, f"점추정 불일치: {point:,.0f}"
print(f"OK  기대 증분손해가 statsmodels ODP GLM과 일치, 점추정 총 준비금 {point:,.0f} = Chain Ladder")

# 2) 해석적 예측오차 비교 -----------------------------------------------------
R, se, phi = analytic_odp(inc_df)
mu_f = np.exp(X[~o].to_numpy() @ glm.params.to_numpy())
g = mu_f @ X[~o].to_numpy()
se_sm = np.sqrt(glm.scale * mu_f.sum() + g @ glm.cov_params().to_numpy() @ g)
assert abs(se - se_sm) < 1, f"해석적 예측오차 불일치: {se:,.0f} vs {se_sm:,.0f}"
assert abs(phi - glm.scale) < 1e-6
print(f"OK  해석적 ODP 예측오차 {se:,.0f} (CV {se / R:.1%}), 산포모수 {phi:,.0f} 가 statsmodels와 일치")

# 3) chainladder 패키지 부트스트랩과 비교 (모수 오차만) ------------------------
try:
    import chainladder as cl

    N = 10_000
    ours, _ = bootstrap(inc_df, N, adjust="hat", process=False, seed=2026)
    ours = ours.sum(axis=1)
    import inspect

    kw = dict(n_sims=N, hat_adj=True, random_state=2026)
    # 최신 버전에는 과정 오차 옵션(process_dist)이 있다. 모수 오차만 비교하려고 끈다.
    if "process_dist" in inspect.signature(cl.BootstrapODPSample).parameters:
        kw["process_dist"] = None
    boot = cl.BootstrapODPSample(**kw).fit(cl.load_sample("genins"))
    pkg = cl.Chainladder().fit(boot.resampled_triangles_).ibnr_.sum("origin").values.ravel()
    assert abs(float(boot.scale_) - phi) < 1e-6, "산포모수 불일치"
    d_mean = ours.mean() / pkg.mean() - 1
    d_sd = ours.std(ddof=1) / pkg.std(ddof=1) - 1
    assert abs(d_mean) < 0.02 and abs(d_sd) < 0.02, f"분포 불일치: 평균 {d_mean:+.2%}, SD {d_sd:+.2%}"
    print(f"OK  chainladder 패키지 부트스트랩과 일치: 평균 {ours.mean():,.0f} vs {pkg.mean():,.0f} ({d_mean:+.2%}), "
          f"SD {ours.std(ddof=1):,.0f} vs {pkg.std(ddof=1):,.0f} ({d_sd:+.2%})")
except ImportError:
    print("SKIP chainladder 패키지가 없어 비교를 건너뜀")

# 4) 기본 설정 부트스트랩 vs 해석적 예측오차 ----------------------------------
full, _ = bootstrap(inc_df, 10_000, adjust="dof", process=True, seed=2026)
sd = full.sum(axis=1).std(ddof=1)
assert abs(sd / se - 1) < 0.06, f"부트스트랩 SD {sd:,.0f} 가 해석적 값과 너무 다름"
print(f"OK  기본 부트스트랩 SD {sd:,.0f} 가 해석적 예측오차 {se:,.0f} 와 {sd / se - 1:+.1%} 차이")
