# Week 04 - R ChainLadder 패키지로 Week 01~03 재현 + 결과 비교 리포트
#
# Week 01~03에서 Python(numpy)으로 직접 짠 결과를, 업계·학계에서 가장 많이 쓰는 R 패키지
# ChainLadder(Gesmann et al.)로 다시 계산해서 숫자가 같은지, 다르면 왜 다른지 확인한다.
# 마지막으로 Week 03의 질문이었던 "1년 관점 준비금 위험(CDR, Merz & Wüthrich 2008)"을 패키지로 계산한다.
#
# 실행:
#   Rscript reproduce.R                       # 기본: 부트스트랩 1만 회, seed 2026, Erie
#   Rscript reproduce.R --nsims 2000          # 부트스트랩 반복 횟수
#   Rscript reproduce.R --seed 7              # 부트스트랩 시드
#   Rscript reproduce.R --company "State Farm Mut Grp"   # Week 02 회사 바꾸기 (비교표는 Erie 기준)
#   Rscript reproduce.R --latest 3            # Week 01 민감도: 최근 n개 대각선으로 개발계수

# Rscript로 실행하면 스크립트 폴더에서, RStudio에서 source()하면 작업 폴더에서 functions.R을 찾는다
local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else "."
  source(file.path(d, "functions.R"))
})

n_sims <- get_arg("nsims", 10000)
seed <- get_arg("seed", 2026)
company <- get_arg("company", "Erie Ins Exchange Grp")
n_latest <- get_arg("latest", 5)
dir.create(OUT_DIR, showWarnings = FALSE)
r <- list()  # 비교표에 넣을 R 결과

genins <- load_genins()

# ---------------------------------------------------------------------------
# W01. Chain Ladder + Mack 표준오차: MackChainLadder() 한 줄
# ---------------------------------------------------------------------------
cat("\n==== W01 Chain Ladder + Mack 표준오차 (MackChainLadder) ====\n")
M <- MackChainLadder(genins, est.sigma = "Mack")
tot <- summary(M)$Totals
by_origin <- summary(M)$ByOrigin
print(transform(by_origin[, c("Latest", "Ultimate", "IBNR", "Mack.S.E")],
                Latest = fmt(Latest), Ultimate = fmt(Ultimate), IBNR = fmt(IBNR), Mack.S.E = fmt(Mack.S.E)))
r$w01_ibnr_total <- tot["IBNR:", 1]
r$w01_mack_se_total <- tot["Mack S.E.:", 1]
r$w01_ibnr_2010 <- by_origin["2010", "IBNR"]
cat(sprintf("총 IBNR %s, Mack S.E. %s (CV %.1f%%)\n",
            fmt(r$w01_ibnr_total), fmt(r$w01_mack_se_total), 100 * r$w01_mack_se_total / r$w01_ibnr_total))

# 개발계수 산출 기간 민감도: chainladder(weights = ...) 로 오래된 대각선의 가중치를 0으로
latest_ibnr <- function(n) {
  cl <- chainladder(genins, weights = latest_weights(genins, n))
  sum(getLatestCumulative(predict(cl))) - sum(getLatestCumulative(genins))
}
r$w01_ibnr_latest5 <- latest_ibnr(5)
r$w01_ibnr_latest3 <- latest_ibnr(3)
if (!n_latest %in% c(3, 5)) cat(sprintf("최근 %d개 대각선 총 IBNR: %s\n", n_latest, fmt(latest_ibnr(n_latest))))
cat(sprintf("최근 5개 대각선 총 IBNR %s / 최근 3개 %s\n", fmt(r$w01_ibnr_latest5), fmt(r$w01_ibnr_latest3)))

# ---------------------------------------------------------------------------
# W02. BF와 Cape Cod: ChainLadder에는 BF 함수가 없다 -> 개발계수만 ata()로 받고 공식은 직접
# ---------------------------------------------------------------------------
cat(sprintf("\n==== W02 BF / Cape Cod (%s, 2007년 말 기준) ====\n", company))
show_company <- function(cmp, rate_change = 0) {
  x <- bf_capecod(cmp, rate_change = rate_change)
  res <- colSums(x[, c("ult_cl", "ult_bf", "ult_cc", "actual")]) - sum(x$latest)
  list(x = x, res = res)
}
w2 <- show_company(company)
cat(sprintf("1->2년차 개발계수 %.3f, BF 예상손해율 %.3f, Cape Cod 예상손해율 %.3f\n",
            attr(w2$x, "f")[1], attr(w2$x, "base_elr"), attr(w2$x, "cape_cod_elr")))
cat(sprintf("전체 준비금  CL %s / BF %s / Cape Cod %s / 실제 %s\n",
            fmt(w2$res["ult_cl"]), fmt(w2$res["ult_bf"]), fmt(w2$res["ult_cc"]), fmt(w2$res["actual"])))
erie <- if (company == "Erie Ins Exchange Grp") w2 else show_company("Erie Ins Exchange Grp")
erie8 <- show_company("Erie Ins Exchange Grp", rate_change = 0.08)
r$w02_f12 <- attr(erie$x, "f")[1]
r$w02_elr_mature <- attr(erie$x, "base_elr")
r$w02_elr_capecod <- attr(erie$x, "cape_cod_elr")
r$w02_res_cl <- erie$res["ult_cl"]
r$w02_res_bf <- erie$res["ult_bf"]
r$w02_res_capecod <- erie$res["ult_cc"]
r$w02_res_bf_rate8 <- erie8$res["ult_bf"]
r$w02_res_actual <- erie$res["actual"]

# ---------------------------------------------------------------------------
# W03. ODP: glmReserve() 해석적 예측오차, BootChainLadder() 부트스트랩
# ---------------------------------------------------------------------------
cat("\n==== W03 ODP 모형 (glmReserve, BootChainLadder) ====\n")
g_default <- glmReserve(genins)
g_tight <- glmReserve(genins, control = glm.control(epsilon = 1e-14, maxit = 100))
se_default <- g_default$summary["total", "S.E"]
r$w03_odp_se <- g_tight$summary["total", "S.E"]
cat(sprintf("ODP 해석적 예측오차: 기본 수렴기준 %s / 엄격한 수렴기준(epsilon 1e-14) %s\n",
            fmt(se_default), fmt(r$w03_odp_se)))

B <- BootChainLadder(genins, R = n_sims, process.distr = "gamma", seed = seed)
tot_sim <- as.numeric(B$IBNR.Totals)
q <- quantile(tot_sim, c(0.5, 0.75, 0.9, 0.95, 0.99, 0.995))
r$w03_boot_mean <- mean(tot_sim)
r$w03_boot_sd <- sd(tot_sim)
r$w03_boot_p75 <- q[["75%"]]
r$w03_boot_p995 <- q[["99.5%"]]
cat(sprintf("부트스트랩 (%s회, seed %d, 감마 과정오차): 평균 %s, 표준편차 %s (CV %.1f%%)\n",
            fmt(n_sims), seed, fmt(r$w03_boot_mean), fmt(r$w03_boot_sd), 100 * r$w03_boot_sd / r$w03_boot_mean))
cat("분위수:", paste(names(q), fmt(q), collapse = " / "), "\n")

# ---------------------------------------------------------------------------
# NEW. 1년 관점 준비금 위험: CDR() (Merz & Wüthrich 2008)
# ---------------------------------------------------------------------------
cat("\n==== 1년 관점: CDR (Merz & Wüthrich 2008) vs 전기간 Mack ====\n")
cdr <- CDR(M)
cdr_tab <- data.frame(IBNR = cdr$IBNR, CDR_1yr_SE = cdr[, "CDR(1)S.E."], Mack_SE = cdr$Mack.S.E.,
                      row.names = rownames(cdr))
cdr_tab$ratio <- cdr_tab$CDR_1yr_SE / cdr_tab$Mack_SE
print(transform(cdr_tab, IBNR = fmt(IBNR), CDR_1yr_SE = fmt(CDR_1yr_SE), Mack_SE = fmt(Mack_SE),
                ratio = sprintf("%.1f%%", 100 * ratio)))
cdr_tot <- cdr_tab["Total", "CDR_1yr_SE"]
mack_tot <- cdr_tab["Total", "Mack_SE"]
z <- qnorm(0.995)
cat(sprintf("1년 CDR 표준오차는 전기간 Mack 표준오차의 %.1f%%\n", 100 * cdr_tot / mack_tot))
cat(sprintf("정규 근사 99.5%% 여유분: 1년 %s vs 전기간 %s (= 2.576 x 표준오차)\n",
            fmt(z * cdr_tot), fmt(z * mack_tot)))

# ---------------------------------------------------------------------------
# 비교 리포트: Python(Week 01~03 README) vs R(ChainLadder)
# ---------------------------------------------------------------------------
py <- read.csv(file.path(DATA_DIR, "python_results.csv"), check.names = FALSE, encoding = "UTF-8")
py$r_value <- unlist(r[py$key])
digits <- ifelse(abs(py$python_value) < 10, 3, 0)
py$diff_pct <- py$r_value / py$python_value - 1
# README의 소수점 3자리 값(개발계수·손해율)은 반올림해서 비교한다
same <- ifelse(digits == 3, round(py$r_value, 3) == py$python_value, round(py$r_value) == py$python_value)
py$match <- ifelse(same, "같음", "다름")
cat("\n==== Python vs R 비교 ====\n")
cat(sprintf("%-4s %12s %12s %8s  %-4s  %s\n", "주차", "Python", "R", "차이", "결과", "항목"))
for (k in seq_len(nrow(py))) {
  d <- round(py$diff_pct[k], 4)
  cat(sprintf("%-4s %12s %12s %8s  %-4s  %s\n", py$week[k], fmt(py$python_value[k], digits[k]),
              fmt(py$r_value[k], digits[k]), pct(ifelse(d == 0, 0, d), 2), py$match[k], py$item[k]))
}
cat(sprintf("\n%d개 항목 중 %d개 같음. 다른 항목은 모두 W03 부트스트랩 (README '왜 다른가' 참고)\n",
            nrow(py), sum(same)))

write.csv(py[, c("week", "key", "item", "python_value", "r_value", "diff_pct", "match")],
          file.path(OUT_DIR, "comparison.csv"), row.names = FALSE)
write.csv(cdr_tab, file.path(OUT_DIR, "cdr_vs_mack.csv"))
write.csv(data.frame(total_ibnr = round(tot_sim)), file.path(OUT_DIR, "boot_total_ibnr.csv"), row.names = FALSE)

png(file.path(OUT_DIR, "cdr_vs_mack.png"), width = 1350, height = 675, res = 150)
par(mar = c(4, 4.5, 3, 1))
mat <- t(as.matrix(cdr_tab[setdiff(rownames(cdr_tab), "Total"), c("Mack_SE", "CDR_1yr_SE")])) / 1e6
barplot(mat, beside = TRUE, col = c("#3b6ea5", "#e1812c"), border = NA, las = 1, ylim = c(0, max(mat) * 1.1),
        ylab = "Standard error (millions)", xlab = "Accident year",
        main = "Reserve risk: ultimate view (Mack) vs one-year view (CDR, Merz-Wuthrich)")
legend("topleft", c("Mack s.e. (to ultimate)", "CDR s.e. (next 12 months)"),
       fill = c("#3b6ea5", "#e1812c"), border = NA, bty = "n")
invisible(dev.off())
cat(sprintf("\n결과 저장: %s/comparison.csv, cdr_vs_mack.csv, boot_total_ibnr.csv, cdr_vs_mack.png\n", OUT_DIR))
