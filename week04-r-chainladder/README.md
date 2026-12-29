# Week 04 · R ChainLadder로 Week 01~03 재현하고 결과 비교하기

> Week 01~03에서 Python으로 직접 짠 Chain Ladder, Mack, BF, Cape Cod, ODP 부트스트랩을 R `ChainLadder` 패키지로 다시 계산한다.
> 18개 숫자 중 14개는 정확히 같고, 다른 4개(부트스트랩)는 **왜** 다른지 찾아낸다.
> 마지막으로 Week 03의 질문이었던 "1년 동안 드러나는 준비금 위험"을 `CDR()`(Merz & Wüthrich 2008)로 계산한다.

## 왜 이 프로젝트인가 (재보험 실무와의 연결)

재보험사가 출재사의 준비금이나 Loss Portfolio Transfer 가격을 볼 때, 출재사가 보내준 숫자를 그대로 믿지 않고 **다른 도구로 다시 계산**해본다.
같은 데이터와 같은 가정이면 같은 숫자가 나와야 하고, 다르면 그 차이가 "계산 실수"인지 "가정이 다른 것"인지 설명할 수 있어야 한다.
이렇게 독립적으로 다시 만든 모형을 **도전자 모형(challenger model)** 이라고 부르고, 계리 검증(validation)의 기본이다.

R `ChainLadder`는 계리 실무와 연구에서 가장 널리 쓰이는 준비금 패키지 중 하나다. 이번 주는 그 패키지를 도전자 모형으로 써서
지난 3주의 Python 결과를 검증하고, 패키지 함수 하나로 끝나는 일과 직접 짜야 하는 일(BF, Cape Cod)을 구분해본다.

## 📰 산업 맥락

- **국내에서는 계리가정 검증 결과를 매년 감독당국에 내야 한다.** 금융위원회는 11월 4일 보험업감독규정 개정안을 의결해, 보험사가 책임준비금과 지급여력기준금액에 쓰는 계리가정의 적정성을 검증한 보고서를 매년 금융감독원에 제출하도록 했다. 보고서에는 가정별 산출 근거와 방법, 주요 변경 사항과 검증 결과, 내부통제 현황이 들어간다. "같은 숫자를 다른 방법으로 다시 만들어보고 차이를 설명하는" 이번 주 작업이 그 검증의 가장 작은 단위다.
  - [SBS Biz (2026-11-04)](https://biz.sbs.co.kr/amp/article/20000344230)
- **K-ICS 내부모형도 "독립적 검증"을 요구한다.** 금융위원회가 6월 신설한 K-ICS 내부모형 승인기준에는 통계적 적정성과 함께, 내부모형 결과를 정기적·독립적으로 검증하는 체계와 설계·산출·검증 전체의 문서화가 들어 있다. K-ICS 요구자본은 1년 동안의 손실 기준이라서, 준비금 위험도 이번 주 `CDR()`처럼 1년 관점으로 따로 계산해야 한다.
  - [금융위원회 보도자료 (2026-06-29)](https://fsc.go.kr/no010101/87205)
- **해외 감독당국도 준비금 가정의 근거와 모형 검증을 더 꼼꼼히 본다.** 회계법인 PKF가 정리한 영국 PRA의 2026년 손해보험 감독 우선순위에 따르면, PRA는 준비금·프라이싱 가정에 탄탄한 근거를 요구하고 방어하지 못하는 모형에는 조치하겠다고 했다. 소프트 마켓에서 낙관적 가정이 늘어날 위험도 지적했다. PKF는 그 대응으로 내부모형 검증, 가정에 대한 문제 제기, 문서화를 강화하라고 권했다.
  - [PKF, PRA insurance supervision priorities 2026 (2026-02-03)](https://www.pkf-l.com/insights/pra-insurance-supervision-priorities-2026/)
- **연결되는 개념:** IFRS17의 위험조정과 Week 03의 부트스트랩 분포는 준비금이 **끝날 때까지 전체**(ultimate view)의 불확실성이다. K-ICS·Solvency II 요구자본은 **앞으로 1년** 동안 최선추정이 얼마나 바뀔 수 있는지(one-year view)를 본다. 1년 동안 실제로 드러나는 변화를 **CDR(claims development result, 손해전개결과)** 이라 하고, 이번 주는 이 둘의 크기를 같은 데이터로 비교한다.

## 데이터와 출처

- **Taylor & Ashe (1983)** 증분지급 삼각형 (W01, W03): `data/genins_incremental.csv`. Week 01과 같은 파일이고, R `ChainLadder`의 내장 데이터 `GenIns`와 같은지 `verify.R`에서 확인한다.
- **CAS Loss Reserving Database** 상업용 자동차 27개 회사 (W02): `data/comauto_paid_1998_2007.csv`. Week 02와 같은 파일 (NAIC Schedule P, 단위 천 달러, `paid_1`~`paid_10` = 경과 1~10년차 누적지급).
- **Python 결과값** `data/python_results.csv`: Week 01~03 README에 적힌 숫자 18개와 출처(어느 README의 어느 표인지). R 결과와 비교하는 기준이다.

## 실행 방법

R(4.1 이상)과 `ChainLadder` 패키지가 필요하다.

```bash
Rscript -e 'install.packages("ChainLadder")'   # 처음 한 번
Rscript reproduce.R                            # W01~W03 재현 + CDR + 비교표 (10초 안쪽)
Rscript verify.R                               # 논문 값, Python 값, 직접 짠 CDR 공식과 비교
```

결과는 `output/` 폴더에 저장된다: `comparison.csv`(Python vs R 18개 항목), `cdr_vs_mack.csv`, `cdr_vs_mack.png`, `boot_total_ibnr.csv`(부트스트랩 1만 개)

## 방법 요약

| 주차 | Python (Week 01~03) | R ChainLadder | 비고 |
|---|---|---|---|
| W01 Chain Ladder + Mack | numpy로 직접 구현 | `MackChainLadder(est.sigma = "Mack")` | 한 줄 |
| W01 최근 n개 대각선 | `--latest n` | `chainladder(weights = ...)` | 오래된 쌍의 가중치를 0으로 |
| W02 BF, Cape Cod | 직접 구현 | **없음** → `ata()`로 개발계수만 받고 공식은 직접 (`functions.R`) | |
| W03 해석적 ODP | statsmodels GLM | `glmReserve()` | |
| W03 ODP 부트스트랩 | 직접 구현 | `BootChainLadder(process.distr = "gamma")` | 세부 구현이 다름 (아래) |
| 1년 관점 CDR | – | `CDR(MackChainLadder(...))` | 이번 주 새로 추가 |

**CDR(1년 손해전개결과)**: 지금(I년 말) 추정한 최종손해와, 1년 뒤 새 대각선 하나가 들어온 다음(I+1년 말) 다시 추정한 최종손해의 차이. 평균은 0으로 예상하지만,
그 흔들림의 표준오차를 Merz & Wüthrich(2008)가 Mack 모형 안에서 공식으로 구했다. Mack 표준오차가 "끝날 때까지 전부"의 불확실성이라면, CDR 표준오차는 "이번 1년에 드러날 부분"이다.

## 결과와 해석 포인트

### Python vs R: 18개 중 14개가 정확히 같다

| 주차 | 항목 | Python | R | 결과 |
|---|---|---|---|---|
| W01 | 총 IBNR / Mack 표준오차 | 18,680,856 / 2,447,095 | 18,680,856 / 2,447,095 | 같음 |
| W01 | 최근 5개 / 3개 대각선 총 IBNR | 18,518,168 / 17,897,559 | 18,518,168 / 17,897,559 | 같음 |
| W02 | Erie 준비금 CL / BF / Cape Cod | 262,475 / 341,519 / 309,065 | 262,475 / 341,519 / 309,065 | 같음 |
| W02 | Erie BF + 요율 연 8% 반영 | 256,282 | 256,282 | 같음 |
| W02 | 예상손해율 (경험 / Cape Cod) | 0.777 / 0.703 | 0.777 / 0.703 | 같음 |
| W03 | ODP 해석적 예측오차 | 2,945,646 | 2,945,646 | 같음 (수렴기준 조정 시) |
| W03 | 부트스트랩 평균 / 표준편차 | 18,923,128 / 3,073,388 | 18,857,352 / 2,966,392 | 다름 (−0.35% / −3.48%) |
| W03 | 부트스트랩 75% / 99.5% 분위수 | 20,816,955 / 28,092,572 | 20,716,267 / 27,583,689 | 다름 (−0.48% / −1.81%) |

(전체 18개는 `output/comparison.csv`. R 부트스트랩은 1만 회, seed 2026)

- **결정론적 계산(CL, Mack, BF, Cape Cod)은 소수점까지 같다.** 두 도구가 같은 공식을 쓴다는 뜻이고, Week 01~02 코드에 계산 실수가 없다는 독립 검증이다.
- **해석적 ODP는 "거의" 같다.** `glmReserve()` 기본값은 2,945,661로 Python보다 15(0.0005%) 크다. R `glm()`의 반복 계산이 기본 허용오차(`epsilon = 1e-8`)에서 멈추기 때문이고, `glm.control(epsilon = 1e-14)`로 더 돌리면 2,945,646으로 똑같아진다. 이런 차이는 "모형이 다른 것"이 아니라 "숫자를 얼마나 끝까지 계산했나"의 차이다.

### 왜 부트스트랩만 다른가: 모서리 잔차 두 개

R `BootChainLadder()`의 소스를 열어보면, 재표본에 쓰는 잔차 풀에 **관측된 55칸 전부**를 넣는다. 그런데 2001년 10년차와 2010년 1년차, 두 모서리 칸은 모형이 그 칸을 정확히 맞추므로 잔차가 **항상 0**이다.
Week 03 Python 코드는 "정보가 없는 0"이라고 보고 이 두 칸을 뺐고, R은 넣었다. 0이 섞이면 뽑히는 잔차가 평균적으로 작아져서, 모수 오차 부분의 표준편차가 약 `√(53/55) = 0.982`배가 된다.

이것이 진짜 이유인지 확인하려고 Week 03 Python 코드에서 모서리를 빼는 두 줄(`pool_mask[0, -1] = False`, `pool_mask[-1, 0] = False`)만 지우고 다시 돌렸다. 시드 3개 평균, 1만 회 기준이다.

| 설정 | seed 2026 | seed 7 | seed 1 | 평균 |
|---|---|---|---|---|
| Python Week 03 (모서리 제외) | 3,073,388 | 3,059,970 | 3,061,868 | 3,065,075 |
| Python, 모서리 포함으로 두 줄 수정 | 2,991,884 | 3,004,267 | 3,018,310 | 3,004,820 (−2.0%) |
| R `BootChainLadder` | 2,966,392 | 2,996,629 | 3,008,283 | 2,990,435 (−2.4%) |

(총 준비금 표준편차. 괄호는 Python Week 03 대비)

- 모서리를 포함하면 Python도 −2.0% 줄어들어 R과 0.5% 안으로 붙는다. 남은 차이는 난수 생성 방식(numpy vs R)과 시드에서 오는 시뮬레이션 오차 수준이다 (같은 R에서도 시드만 바꾸면 2,966,392 ~ 3,008,283으로 1.4% 움직인다).
- 즉 **두 코드 모두 맞다.** England & Verrall의 방법을 구현하는 "세부 선택"이 달랐을 뿐이다. 이런 선택이 99.5% 분위수를 50만 정도(1.8%) 움직인다. 실무에서 패키지 결과를 보고할 때 "어떤 패키지, 어떤 옵션"까지 문서화해야 하는 이유다.

### 1년 관점: CDR은 전기간 불확실성의 73%

| 사고연도 | IBNR | 1년 CDR 표준오차 | 전기간 Mack 표준오차 | 비율 |
|---|---|---|---|---|
| 2002 | 94,634 | 75,535 | 75,535 | 100.0% |
| 2004 | 709,638 | 79,846 | 133,549 | 59.8% |
| 2008 | 3,920,301 | 629,681 | 875,328 | 71.9% |
| 2009 | 4,278,972 | 588,662 | 971,258 | 60.6% |
| 2010 | 4,625,811 | 1,029,925 | 1,363,155 | 75.6% |
| **전체** | **18,680,856** | **1,778,968** | **2,447,095** | **72.7%** |

(전체 사고연도는 `output/cdr_vs_mack.csv`, 그림은 `cdr_vs_mack.png`)

- **2002년은 100%다.** 남은 개발이 9→10년차 한 칸뿐이라 1년 뒤면 불확실성이 전부 드러난다. 반대로 개발이 많이 남은 연도일수록 불확실성의 일부만 이번 1년에 드러난다.
- **2010년(75.6%)이 2009년(60.6%)보다 높다.** 2010년은 다음 1년에 1→2년차 개발(계수 3.49)이 실제로 관측되는데, 이 한 번의 개발이 전체 불확실성의 대부분을 차지하기 때문이다.
- **요구자본 크기 차이.** 정규분포로 근사한 99.5% 여유분(2.576 × 표준오차)은 1년 기준 4,582,317, 전기간 기준 6,303,299다. Week 03 생각해볼 질문 2번에서 "전기간 분포의 99.5%를 K-ICS 요구자본으로 쓰면 과대평가"라고 했던 것의 크기가 이 정도다. 단, 실제 1년 99.5%는 분포의 꼬리 모양(Week 03에서 본 오른쪽 꼬리)에 따라 정규 근사보다 클 수 있다.

검증 (`verify.R`):
- CSV 삼각형이 R 내장 `GenIns`와 같고, `MackChainLadder` 표준오차가 Mack(1993) 논문 표와 같다.
- CL, 최근 n개 대각선, BF, Cape Cod, 요율 반영 BF가 Week 01~02 Python 값과 같다.
- `glmReserve()` 예측오차가 Python(= statsmodels) 값과 같다 (엄격한 수렴기준).
- `CDR()` 결과가 Merz & Wüthrich(2008) 공식을 `functions.R`에서 직접 계산한 값과 사고연도별·전체 모두 같다. 패키지는 논문의 1차 근사식을 쓰고, 근사 없는 식으로 계산하면 전체 1,779,242로 0.015% 크다.
- 미래 연도별 CDR 표준오차(1년차~9년차)를 제곱해서 더하면 전기간 Mack 분산과 같다 (제곱근 2,447,095). 전기간 불확실성은 1년씩 드러나는 불확실성의 합이다.
- `BootChainLadder` 잔차 55개 중 정확히 2개가 0이고(모서리 포함 확인), 시드 3개 모두 평균이 CL 점추정의 2% 안, 표준편차가 해석적 예측오차의 3% 안에 있다.

## 🧠 생각해볼 질문

1. 출재사가 "R ChainLadder로 계산한 99.5% 준비금"을 보내왔고, 재보험사 내부 Python 모형은 그보다 1.8% 높게 나왔다. 어느 쪽이 맞는지 따지기 전에 출재사에 무엇을 먼저 물어봐야 할까? (패키지 버전, 옵션, 잔차 처리, 시뮬레이션 횟수, 시드…)
2. CDR 비율이 2004년(59.8%)은 낮고 2005년(89.9%)은 높다. 남은 개발 연수만으로는 설명되지 않는다. 각 연도의 "다음 1년 개발계수"가 얼마나 흔들리는지(σ)와 연결해서 설명해보기.
3. 이번 데이터에서 1년 CDR 표준오차는 전기간의 73%였다. 개발 기간이 훨씬 긴 배상책임 보험(Week 03에서 본 미국 캐주얼티 사례)이라면 이 비율은 커질까 작아질까? 그렇다면 K-ICS 요구자본(1년)과 IFRS17 위험조정(전기간)의 차이는 어느 쪽에서 더 벌어질까?

## ✍️ 바꿔볼 부분

- `Rscript reproduce.R --seed 7` / `--seed 1` → R 부트스트랩이 시드에 따라 얼마나 움직이는지, 위 표 재현해보기
- `Rscript reproduce.R --nsims 1000` → 1천 회면 99.5% 분위수가 R에서도 Week 03처럼 크게 흔들리는지
- `Rscript reproduce.R --company "State Farm Mut Grp"` → Week 02의 반대 사례(BF가 더 나은 회사)를 R로 재현. CL −16.4%, BF −7.3%가 나오는지
- `Rscript reproduce.R --latest 4` → Week 01 민감도 표에 없는 "최근 4개 대각선"을 R로 계산
- `BootChainLadder(genins, R = 10000, process.distr = "od.pois")` → 과정 오차를 감마 대신 과대산포 포아송으로 바꾸면 꼬리가 어떻게 달라질까 (Week 03 도전 과제를 R로)
- (도전) `CDR(M, dev = "all")`로 1년차, 2년차, … 9년차 각각의 CDR 표준오차를 구해보기. 9개를 제곱해서 더한 뒤 제곱근을 취하면 어떤 숫자와 같아질까? 왜 그럴까?
- (도전) `functions.R`의 `mw_cdr_manual()`을 Python으로 옮겨서 Week 01 폴더에 1년 CDR 기능을 추가하기

## 참고문헌

- Gesmann, M., Murphy, D., Zhang, Y., Carrato, A., Wüthrich, M., Concina, F., & Dal Moro, E. *ChainLadder: Statistical Methods and Models for Claims Reserving in General Insurance*. R package version 0.2.21.
- Merz, M., & Wüthrich, M. V. (2008). Modelling the claims development result for solvency purposes. *CAS E-Forum*, Fall 2008.
- Mack, T. (1993). Distribution-free calculation of the standard error of chain ladder reserve estimates. *ASTIN Bulletin*, 23(2).
- England, P. D., & Verrall, R. J. (2002). Stochastic claims reserving in general insurance. *British Actuarial Journal*, 8(3).
- Taylor, G. C., & Ashe, F. R. (1983). Second moments of estimates of outstanding claims. *Journal of Econometrics*, 23(1).
- Meyers, G., & Shi, P. (2011). Loss Reserving Data Pulled from NAIC Schedule P. Casualty Actuarial Society.
