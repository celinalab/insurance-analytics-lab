# Week 04 - reproduce.R, verify.R 가 함께 쓰는 함수 모음
#
# 원칙: 계산은 가능한 한 R ChainLadder 패키지 함수(MackChainLadder, chainladder, ata,
# glmReserve, BootChainLadder, CDR)로 하고, 패키지에 없는 것(BF, Cape Cod)만 직접 짠다.

suppressPackageStartupMessages(library(ChainLadder))

# 한글 출력이 깨지지 않도록, UTF-8 로케일이 아닐 때만 UTF-8로 바꿔본다 (Mac/Linux 터미널 기본은 이미 UTF-8)
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
}

# 스크립트 위치 기준 경로 (Rscript reproduce.R 로 어디서 실행해도 data/ 를 찾도록)
script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) return(normalizePath("."))
  dirname(normalizePath(f[1]))
}
HERE <- script_dir()
DATA_DIR <- file.path(HERE, "data")
OUT_DIR <- file.path(HERE, "output")

# 명령줄 옵션: --name value 형태만 받는 아주 작은 파서
get_arg <- function(name, default) {
  a <- commandArgs(trailingOnly = TRUE)
  k <- match(paste0("--", name), a)
  if (is.na(k)) return(default)
  if (is.logical(default)) return(TRUE)
  v <- a[k + 1]
  if (is.numeric(default)) as.numeric(v) else v
}

# ---------------------------------------------------------------------------
# W01, W03 데이터: Taylor & Ashe 증분 삼각형 CSV -> ChainLadder 누적 triangle
# ---------------------------------------------------------------------------
load_genins <- function(path = file.path(DATA_DIR, "genins_incremental.csv")) {
  inc <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  dimnames(inc) <- list(origin = rownames(inc), dev = colnames(inc))
  incr2cum(as.triangle(inc))
}

# 각 개발 열에서 "가장 최근 n개 대각선"만 쓰도록 하는 가중치 행렬 (Week 01의 --latest n)
# chainladder()는 weights[i, j] 로 (i, j) -> (i, j+1) 쌍을 쓸지 정한다.
latest_weights <- function(tri, n_diag) {
  I <- nrow(tri)
  w <- matrix(1, nrow(tri), ncol(tri))
  for (i in seq_len(I)) for (j in seq_len(ncol(tri))) {
    if (i + j < I + 1 - n_diag) w[i, j] <- 0  # 다음 칸의 대각선 번호 i+j 가 오래된 쌍은 제외
  }
  w
}

# ---------------------------------------------------------------------------
# W02 데이터: CAS Schedule P 상업용 자동차, 회사 하나의 2007년 말 삼각형
# ---------------------------------------------------------------------------
load_company <- function(company, path = file.path(DATA_DIR, "comauto_paid_1998_2007.csv")) {
  w <- read.csv(path, check.names = FALSE)
  g <- w[w$company == company, ]
  if (nrow(g) == 0) stop("회사를 찾을 수 없음: ", company)
  g <- g[order(g$accident_year), ]
  square <- as.matrix(g[, paste0("paid_", 1:10)])
  dimnames(square) <- list(origin = g$accident_year, dev = 1:10)
  tri <- square
  n <- ncol(tri)
  for (i in seq_len(nrow(tri))) if (i > 1) tri[i, (n - i + 2):n] <- NA  # 2007년 말 이후는 미관측
  list(tri = as.triangle(tri), actual = square[, n], premium = setNames(g$premium, g$accident_year))
}

# ---------------------------------------------------------------------------
# W02: BF, Cape Cod (ChainLadder에 BF 함수가 없어서 개발계수만 패키지에서 받고 공식은 직접)
# ---------------------------------------------------------------------------
bf_capecod <- function(company, elr = NULL, rate_change = 0, mature_age = 6) {
  d <- load_company(company)
  tri <- d$tri
  P <- d$premium
  f <- attr(ata(tri), "vwtd")              # 가중평균 개발계수 (ChainLadder::ata)
  cdf_by_age <- rev(cumprod(rev(c(f, 1))))  # 경과 1년차 ... 10년차의 CDF
  age <- apply(tri, 1, function(r) max(which(!is.na(r))))
  latest <- getLatestCumulative(tri)
  cdf <- cdf_by_age[age]

  ult_cl <- latest * cdf
  m <- age >= mature_age
  base <- if (is.null(elr)) sum(ult_cl[m]) / sum(P[m]) else elr
  years <- as.numeric(names(P))
  k <- pmax(years - max(years[m]), 0)
  elr_i <- base / (1 + rate_change)^k       # 요율 변경 반영 (on-level)
  ult_bf <- latest + elr_i * P * (1 - 1 / cdf)
  cc <- sum(latest) / sum(P / cdf)          # Cape Cod ELR
  ult_cc <- latest + cc * P * (1 - 1 / cdf)
  data.frame(premium = P, latest = latest, cdf = cdf, elr_bf = elr_i,
             ult_cl = ult_cl, ult_bf = ult_bf, ult_cc = ult_cc, actual = d$actual,
             row.names = names(P)) |>
    structure(f = f, base_elr = base, cape_cod_elr = cc)
}

# ---------------------------------------------------------------------------
# 1년 관점: Merz & Wüthrich (2008) CDR 표준오차를 공식 그대로 직접 계산 (verify.R에서
# ChainLadder::CDR() 결과와 맞춰보는 용도). 기호는 논문과 같다 (0부터 세는 i, j).
# ---------------------------------------------------------------------------
mw_cdr_manual <- function(tri, approx = TRUE) {
  C <- unclass(tri)
  I <- nrow(C) - 1
  J <- ncol(C) - 1
  M <- MackChainLadder(tri, est.sigma = "Mack")
  f <- M$f[1:J]
  s2 <- (M$sigma[1:J])^2
  full <- M$FullTriangle
  ult <- full[, J + 1]
  cc <- function(i, j) C[i + 1, j + 1]
  S_I <- sapply(0:(J - 1), function(j) sum(C[1:(I - j), j + 1]))    # f_j 추정에 쓴 열 합
  S_I1 <- sapply(0:(J - 1), function(j) sum(C[1:(I - j + 1), j + 1])) # 대각선까지 포함한 열 합
  q <- function(j) s2[j + 1] / f[j + 1]^2

  gam <- dlt <- ups <- lam <- rep(0, I + 1)
  for (i in 1:I) {
    a <- I - i
    prod_term <- 1
    sum_term <- 0
    if (a + 1 <= J - 1) for (j in (a + 1):(J - 1)) {
      w <- cc(I - j, j) / S_I1[j + 1]
      x <- q(j) / S_I1[j + 1] * w
      prod_term <- if (approx) prod_term + x else prod_term * (1 + x)
      sum_term <- sum_term + w^2 * q(j) / S_I[j + 1]
    }
    # approx = TRUE: 논문 식 (3.17)의 1차 근사 (곱 (1+x)(1+y)... 를 1+x+y+... 로). ChainLadder::CDR가 쓰는 방식
    gam[i + 1] <- if (approx) q(a) / cc(i, a) + (prod_term - 1) else (1 + q(a) / cc(i, a)) * prod_term - 1
    dlt[i + 1] <- q(a) / S_I[a + 1] + sum_term
    ups[i + 1] <- if (approx) q(a) / S_I1[a + 1] + (prod_term - 1) else (1 + q(a) / S_I1[a + 1]) * prod_term - 1
    lam[i + 1] <- cc(i, a) / S_I1[a + 1] * q(a) / S_I[a + 1] + sum_term
  }
  msep_i <- ult^2 * (gam + dlt)
  total <- sum(msep_i)
  for (i in 1:I) for (k in seq_len(I)[seq_len(I) > i]) {
    total <- total + 2 * ult[i + 1] * ult[k + 1] * (ups[i + 1] + lam[i + 1])
  }
  list(by_origin = sqrt(msep_i), total = sqrt(total))
}

fmt <- function(x, d = 0) formatC(x, format = "f", big.mark = ",", digits = d)
pct <- function(x, d = 1) sprintf(paste0("%+.", d, "f%%"), 100 * x)
