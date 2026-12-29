# R로 재현한 결과가 맞는지, 그리고 Python과 다른 부분이 "왜" 다른지 확인한다.
#
# 1) 데이터: CSV(Week 01과 같은 파일)가 ChainLadder 내장 GenIns와 같은지
# 2) W01: MackChainLadder 표준오차가 Mack(1993) 논문 표와 같은지
# 3) W01~W02: Chain Ladder, 최근 n개 대각선, BF, Cape Cod 결과가 Python README 값과 같은지
# 4) W03 해석적 ODP: glmReserve() 결과가 Python(=statsmodels) 값과 같은지 (수렴기준 차이 포함)
# 5) 1년 관점: ChainLadder::CDR() 결과가 Merz & Wüthrich(2008) 공식을 직접 계산한 값과 같은지,
#    그리고 미래 연도별 CDR을 모두 모으면 전기간 Mack 표준오차가 되는지
# 6) W03 부트스트랩: R과 Python이 다른 이유(모서리 잔차 0 두 개를 재표본에 넣는지)를 확인하고,
#    R 부트스트랩이 시드를 바꿔도 해석적 예측오차 근처에 있는지
#
# 실행: Rscript verify.R

# Rscript로 실행하면 스크립트 폴더에서, RStudio에서 source()하면 작업 폴더에서 functions.R을 찾는다
local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "."
  source(file.path(d, "functions.R"))
})
ok <- function(msg) cat("OK  ", msg, "\n", sep = "")
py <- read.csv(file.path(DATA_DIR, "python_results.csv"), encoding = "UTF-8")
pyv <- setNames(py$python_value, py$key)

# 1) 데이터 ----------------------------------------------------------------
genins <- load_genins()
stopifnot(isTRUE(all.equal(unclass(genins), unclass(GenIns), check.attributes = FALSE)))
ok("data/genins_incremental.csv 를 누적한 삼각형이 ChainLadder 내장 GenIns와 같음")

# 2) Mack(1993) 논문 값 ------------------------------------------------------
MACK_1993_SE <- c(75535, 121699, 133549, 261406, 411010, 558317, 875328, 971258, 1363155)
M <- MackChainLadder(genins, est.sigma = "Mack")
stopifnot(all(abs(M$Mack.S.E[-1, ncol(genins)] - MACK_1993_SE) <= 1))
stopifnot(abs(M$Total.Mack.S.E - 2447095) <= 1)
ok("MackChainLadder 사고연도별·총 표준오차가 Mack(1993) 논문 값과 같음 (총 2,447,095)")

# 3) W01~W02 Python 값 -------------------------------------------------------
ibnr <- function(cl) sum(getLatestCumulative(predict(cl))) - sum(getLatestCumulative(genins))
stopifnot(round(sum(M$FullTriangle[, 10] - getLatestCumulative(genins))) == pyv["w01_ibnr_total"])
stopifnot(round(ibnr(chainladder(genins, weights = latest_weights(genins, 5)))) == pyv["w01_ibnr_latest5"])
stopifnot(round(ibnr(chainladder(genins, weights = latest_weights(genins, 3)))) == pyv["w01_ibnr_latest3"])
ok("Chain Ladder 총 IBNR, 최근 5개·3개 대각선 IBNR이 Week 01 Python 값과 같음")

x <- bf_capecod("Erie Ins Exchange Grp")
x8 <- bf_capecod("Erie Ins Exchange Grp", rate_change = 0.08)
res <- function(d, col) round(sum(d[[col]] - d$latest))
stopifnot(res(x, "ult_cl") == pyv["w02_res_cl"], res(x, "ult_bf") == pyv["w02_res_bf"],
          res(x, "ult_cc") == pyv["w02_res_capecod"], res(x8, "ult_bf") == pyv["w02_res_bf_rate8"],
          round(attr(x, "base_elr"), 3) == pyv["w02_elr_mature"],
          round(attr(x, "cape_cod_elr"), 3) == pyv["w02_elr_capecod"])
ok("Erie의 CL·BF·Cape Cod·요율 반영 BF 준비금과 예상손해율이 Week 02 Python 값과 같음")

# 4) 해석적 ODP --------------------------------------------------------------
se_default <- glmReserve(genins)$summary["total", "S.E"]
se_tight <- glmReserve(genins, control = glm.control(epsilon = 1e-14, maxit = 100))$summary["total", "S.E"]
stopifnot(abs(se_tight - pyv["w03_odp_se"]) <= 1, abs(se_default / pyv["w03_odp_se"] - 1) < 1e-5)
ok(sprintf("glmReserve 예측오차 %s = Python %s (기본 수렴기준이면 %s, 차이 %.4f%%: glm 반복 계산의 허용오차)",
           fmt(se_tight), fmt(pyv["w03_odp_se"]), fmt(se_default), 100 * (se_default / se_tight - 1)))

# 5) CDR ---------------------------------------------------------------------
cdr <- CDR(M)
man <- mw_cdr_manual(genins, approx = TRUE)
man_exact <- mw_cdr_manual(genins, approx = FALSE)
stopifnot(all(abs(cdr[, "CDR(1)S.E."] - c(man$by_origin, man$total)) < 1))
stopifnot(abs(man_exact$total / man$total - 1) < 0.001)
ok(sprintf("CDR() 1년 표준오차가 Merz-Wuthrich 공식 직접 계산과 같음 (총 %s, 근사 없는 식으로는 %s, 차이 %.3f%%)",
           fmt(man$total), fmt(man_exact$total), 100 * (man_exact$total / man$total - 1)))

# 1년 CDR들을 모든 미래 연도에 대해 구해 제곱합하면 전기간 Mack MSEP와 같아야 한다 (1년씩 드러나는 불확실성의 합)
all_cdr <- CDR(M, dev = "all")
cols <- grep("^CDR\\(", colnames(all_cdr))
stopifnot(abs(sqrt(sum(all_cdr["Total", cols]^2)) - M$Total.Mack.S.E) < 1)
ok("연도별 CDR(1)~CDR(9) 표준오차의 제곱합 = 전기간 Mack 분산 (sqrt 결과 2,447,095)")

# 6) 부트스트랩 ---------------------------------------------------------------
B <- BootChainLadder(genins, R = 1000, process.distr = "gamma", seed = 2026)
res_r <- B$ChainLadder.Residuals
n_zero <- sum(abs(res_r) < 1e-8, na.rm = TRUE)
stopifnot(sum(!is.na(res_r)) == 55, n_zero == 2)
ok(sprintf("BootChainLadder 잔차 풀: 관측 55칸 중 %d칸(2001년 10년차, 2010년 1년차)이 0인데도 재표본에 포함됨 (Python Week 03은 이 2칸을 뺌)",
           n_zero))
# 0 두 개를 포함하면 잔차 분산이 53/55 배 -> 표준편차가 약 sqrt(53/55) = 0.982배 (모수 오차 부분에서)
ok(sprintf("모서리 잔차 효과의 크기: sqrt(53/55) = %.3f (표준편차 약 %.1f%% 감소 요인)", sqrt(53 / 55),
           100 * (1 - sqrt(53 / 55))))

R_SE <- se_tight
for (s in c(2026, 7, 1)) {
  t <- as.numeric(BootChainLadder(genins, R = 10000, process.distr = "gamma", seed = s)$IBNR.Totals)
  stopifnot(abs(mean(t) / pyv["w01_ibnr_total"] - 1) < 0.02, abs(sd(t) / R_SE - 1) < 0.03)
  ok(sprintf("seed %4d: 평균 %s, 표준편차 %s (해석적 예측오차 대비 %+.1f%%), 99.5%% %s", s,
             fmt(mean(t)), fmt(sd(t)), 100 * (sd(t) / R_SE - 1), fmt(quantile(t, 0.995))))
}
