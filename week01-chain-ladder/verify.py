"""직접 구현한 결과가 맞는지 두 가지 기준으로 검증한다.

1) IBNR: 오픈소스 chainladder 패키지 결과와 비교
2) Mack 표준오차: Mack(1993) 논문에 실린 Taylor-Ashe 데이터 결과와 비교

실행: python verify.py   (chainladder 패키지 필요: pip install chainladder)
"""
import numpy as np

from chain_ladder import development_factors, load_triangle, mack_std_err, project, _total_mack_se

# Mack (1993), "Distribution-free calculation of the standard error of chain ladder
# reserve estimates", ASTIN Bulletin 23(2) - Taylor/Ashe 데이터 결과표
MACK_1993_SE = [75_535, 121_699, 133_549, 261_406, 411_010, 558_317, 875_328, 971_258, 1_363_155]
MACK_1993_TOTAL_SE = 2_447_095

cum = load_triangle()
f = development_factors(cum)
summary, full, _ = project(cum, f)
se = mack_std_err(cum, f, full)

# 1) chainladder 패키지와 IBNR 비교
try:
    import chainladder as cl
    pkg = cl.Chainladder().fit(cl.load_sample("genins")).ibnr_.to_frame().iloc[:, 0].fillna(0).to_numpy()
    assert np.allclose(summary["IBNR"].to_numpy(), pkg, rtol=1e-6), "IBNR 불일치"
    print("OK  IBNR가 chainladder 패키지 결과와 일치")
except ImportError:
    print("SKIP chainladder 패키지가 없어 IBNR 비교를 건너뜀")

# 2) Mack 논문 값과 표준오차 비교
assert np.allclose(se[1:], MACK_1993_SE, atol=1), f"Mack SE 불일치: {se[1:].round()}"
total = _total_mack_se(cum, f, full, se)
assert abs(total - MACK_1993_TOTAL_SE) <= 1, f"총 SE 불일치: {total:,.0f}"
print("OK  Mack 표준오차가 Mack(1993) 논문 값과 일치 (총 SE 2,447,095)")
