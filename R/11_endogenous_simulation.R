# ================================================================
# 11 修订 M1：内生、症状驱动诊断（protopathic bias）模拟
# ----------------------------------------------------------------
# 回应审稿意见 M1：原 07 脚本只覆盖"外生诊断时间 + 幸存者选择"。
#   本脚本补"内生诊断"——由潜在症状/病情进展驱动诊断登记，
#   检验此情形下时变 Cox 是否仍无偏（预期：向上偏倚、覆盖率下降、
#   出现虚假危害），并同时检验 landmark 是否同样不能幸免。
#
# 内生机制（与正文 2.8.4 对应）：
#   每个个体有一个【分析模型不包含的潜在症状/脆弱项 w】（现实中不可观测）。
#     真实死亡 hazard：h_death(t)=h0(t)·exp(η + w + log(HR_ex)·ex(t))
#     诊断 hazard    ：h_dx(t)  =h0_dx(t)·exp(γ·(η + w))
#   其中 η=Xβ 为可观测协变量线性预测，w 为潜在症状，γ 越大表示症状
#   驱动诊断越强。因为分析时只调整 X、不调整 w，诊断状态成为 w 的代理，
#   而 w 同时抬高死亡风险，时变 Cox 便把 w 的效应错误归给诊断 → 向上偏。
#
# 诊断时间用累积风险反演生成；基线诊断 hazard h0_dx（常数）经二分
#   校准，使"在死亡前获得延迟诊断"的边际比例匹配观测到的 future 比例。
#
# 运行模式：先 smoke（少量重复看方向），确认后改 RUN_MODE="full"。
# 输出：output/endogenous_sim.csv（每场景每方法一行），供结果回填。
# ================================================================
suppressMessages(library(survival))

# 在 RStudio 里直接改下面这一行；也可用命令行 Rscript 11_endogenous_simulation.R --args full
RUN_MODE <- "smoke"            # "smoke"（快速冒烟，不保存）或 "full"（完整，保存 csv）
.user_args <- tolower(trimws(commandArgs(trailingOnly = TRUE)))
.user_args <- .user_args[.user_args != "--args"]
if (length(.user_args)) {
  if (.user_args[1] %in% c("full", "f")) RUN_MODE <- "full"
  if (.user_args[1] %in% c("smoke", "s")) RUN_MODE <- "smoke"
}
NREPS_SMOKE <- 100
NREPS_FULL  <- 1000
HORIZON     <- 90
SEED        <- 20261125
GAMMAS      <- c(0.5, 1, 2)   # 症状驱动强度
HRS         <- c(1.0, 1.5)    # 重点看无效应(1.0)下的虚假危害
SIGMA_W     <- 1              # 潜在症状项 w 的 SD（w~N(0,SIGMA_W^2)）
set.seed(SEED)
cat(">>> 运行模式 RUN_MODE =", RUN_MODE,
    if (RUN_MODE == "full") "｜结束后会保存 endogenous_sim.csv"
    else "｜冒烟模式只在屏幕显示、不会保存文件", "\n")

# ---- 自动定位项目根、数据文件与输出目录（不依赖当前工作目录）----
locate_paths <- function(fname="analysis_cohort.csv") {
  starts <- character(0)
  if (requireNamespace("rstudioapi", quietly=TRUE) && rstudioapi::isAvailable()) {
    sp <- tryCatch(rstudioapi::getSourceEditorContext()$path, error=function(e) NULL)
    if (!is.null(sp) && nzchar(sp)) starts <- c(starts, dirname(sp))
  }
  ca <- commandArgs(trailingOnly=FALSE)
  fp <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(fp)) starts <- c(starts, dirname(fp[1]))
  starts <- c(starts, getwd())
  for (base in starts) {
    dd <- base
    for (i in 1:6) {
      for (cand in c(file.path(dd, "data", fname), file.path(dd, fname)))
        if (file.exists(cand)) {
          data_file <- normalizePath(cand, mustWork=TRUE)
          up <- dirname(dirname(data_file))
          root <- if (basename(dirname(data_file)) %in% c("data","R")) up
                  else dirname(data_file)
          out_dir <- file.path(root, "output")
          fig_dir <- file.path(root, "figures")
          if (!dir.exists(out_dir)) dir.create(out_dir, recursive=TRUE)
          if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive=TRUE)
          return(list(data=data_file, root=root, out=out_dir, fig=fig_dir))
        }
      nd <- dirname(dd); if (identical(nd, dd)) break; dd <- nd
    }
  }
  stop("找不到 analysis_cohort.csv；请确认它在项目的 data 文件夹。")
}
PATHS <- locate_paths()
DATA_FILE <- PATHS$data; OUT_DIR <- PATHS$out
cat("数据文件：", DATA_FILE, "\n输出目录：", OUT_DIR, "\n")

# ---------------- 1. 读真实数据、构造协变量（与 06/07 一致）-------------
d <- read.csv(DATA_FILE, stringsAsFactors=FALSE, check.names=FALSE,
              na.strings=c("NA","NULL",""))
lev4 <- c("0_none","1_prior","2_index_only","3_future")
d$axgrp <- factor(d$axgrp, levels=lev4)
if ("adv_timed" %in% names(d)) {
  d <- d[d$adv_timed==1, ]; qlabel <- "时序一致队列（adv_timed=1）"
} else qlabel <- "全队列（1356）【未含 adv_timed，仅模拟骨架参考】"
cat("内生模拟骨架人群：", qlabel, " n =", nrow(d), "\n")

d$age10     <- d$age/10
d$male      <- as.integer(d$sex=="M")
d$raceBlack <- as.integer(d$race_cat=="Black")
d$raceOther <- as.integer(!d$race_cat %in% c("White","Black"))
d$emergency <- as.integer(d$admission_type %in% c("EW EMER.","DIRECT EMER.","URGENT"))
d$aps10     <- d$apsiii/10
d$cci3      <- d$charlson/3
d$mets_brain<- as.integer(d$mets_brain)
d$sepsis3   <- as.integer(d$sepsis3)

COVN <- c("age10","male","raceBlack","raceOther","emergency",
          "aps10","cci3","mets_brain","sepsis3")
d$T <- pmax(pmin(d$follow_days, HORIZON), 0.01)
d$e <- as.integer(d[[paste0("d", HORIZON)]])

p_future_obs <- mean(d$axgrp=="3_future")
cat("观测 future 比例（校准目标）= ", round(100*p_future_obs,2), "%\n", sep="")

# ---------------- 2. 基准 Cox（不含暴露、不含潜在 w）取 H0、β ----------
basefit <- coxph(as.formula(paste("Surv(T,e) ~", paste(COVN, collapse=" + "))),
                 data=d, ties="efron")
beta   <- coef(basefit)
bh     <- basehaz(basefit, centered=FALSE)
bht    <- bh$time
bhh    <- bh$hazard
X <- as.matrix(d[, COVN]); storage.mode(X) <- "double"
eta <- as.numeric(X %*% beta)
n <- nrow(d)

invH0 <- function(h) {
  out <- rep(NA_real_, length(h))
  ok  <- is.finite(h) & h <= max(bhh) & h > 0
  k   <- findInterval(h[ok], bhh, rightmost.closed=TRUE)
  k   <- pmin(k + 1, length(bht))
  out[ok] <- bht[k]
  out[h <= 0] <- 0
  out
}

# ---------------- 3. 校准基线诊断 hazard h0_dx（常数）-------------------
gen_death <- function(HR_ex, w) {
  u <- rexp(n, 1)
  is_prior <- runif(n) < 0.085
  scale_full <- exp(eta + w)
  H0_T <- numeric(n)
  H0_T[!is_prior] <- u[!is_prior] / scale_full[!is_prior]
  H0_T[is_prior]  <- u[is_prior]  / (scale_full[is_prior] * HR_ex)
  T_true <- invH0(H0_T)
  T_true[is.na(T_true)] <- HORIZON + 1
  list(T_true=T_true, is_prior=is_prior)
}

dx_prop <- function(h0_dx, gamma, w, T_true) {
  V <- rexp(n)
  rate <- h0_dx * exp(gamma*(eta + w))
  tdx <- V / rate
  got <- tdx < pmin(T_true, HORIZON)
  mean(got)
}

calibrate_h0dx <- function(gamma, w, T_true, target) {
  f <- function(h0) dx_prop(h0, gamma, w, T_true) - target
  lo <- 1e-6; hi <- 1
  for (i in 1:50) { if (f(hi) >= 0) break; hi <- hi * 4 }
  if (f(hi) < 0) warning("h0_dx 上界仍不足，请检查 target 是否过大")
  uniroot(f, lower=lo, upper=hi, extendInt="no", tol=1e-6)$root
}

# ---------------- 4. 生成一个内生模拟数据集 -----------------------------
gen_one <- function(HR_ex, gamma, h0_dx, w) {
  dd <- gen_death(HR_ex, w)
  T_true <- dd$T_true; is_prior <- dd$is_prior
  T_obs <- pmin(T_true, HORIZON); T_obs <- pmax(T_obs, 0.01)
  event <- as.integer(T_true <= HORIZON)

  V <- rexp(n)
  rate <- h0_dx * exp(gamma*(eta + w))
  tdx_star <- V / rate
  group <- rep("none", n)
  group[is_prior] <- "prior"
  obs_dx <- rep(NA_real_, n); obs_dx[is_prior] <- 0
  got <- !is_prior & tdx_star < pmin(T_true, HORIZON)
  group[got] <- "future"; obs_dx[got] <- tdx_star[got]

  wide <- data.frame(T_obs=T_obs, event=event,
                     future=as.integer(group=="future"),
                     ever=as.integer(group %in% c("prior","future")), X)
  long <- data.frame(t0=0, t1=T_obs, ex=as.integer(group=="prior"),
                     event=event, X)
  oi <- which(group=="future")
  if (length(oi)) {
    long$t1[oi] <- obs_dx[oi]; long$event[oi] <- 0
    seg2 <- long[oi, ]
    seg2$t0 <- obs_dx[oi]; seg2$t1 <- T_obs[oi]
    seg2$ex <- 1; seg2$event <- event[oi]
    long <- rbind(long, seg2)
  }
  list(wide=wide, long=long, group=group, T_true=T_true,
       obs_dx=obs_dx)
}

# ---------------- 5. 提取 logHR/CI（容错）-------------------------------
safe_extract <- function(expr) {
  tryCatch({
    fit <- eval(expr)
    s <- summary(fit)$conf.int
    k <- nrow(s)
    c(logHR=log(s[k,1]), loglo=log(s[k,3]), loghi=log(s[k,4]))
  }, error=function(e) c(logHR=NA, loglo=NA, loghi=NA))
}

run_methods <- function(dd) {
  w <- dd$wide; L <- dd$long; fcov <- paste(COVN, collapse=" + ")
  out <- list()
  wf <- w[w$future==1 | w$ever==0, ]
  out$future <- safe_extract(substitute(coxph(
    as.formula(paste("Surv(T_obs,event)~future+",fcov)), data=wf, ties="efron")))
  out$ever <- safe_extract(substitute(coxph(
    as.formula(paste("Surv(T_obs,event)~ever+",fcov)), data=w, ties="efron")))
  out$tv <- safe_extract(substitute(coxph(
    as.formula(paste("Surv(t0,t1,event)~ex+",fcov)), data=L, ties="efron")))
  wl <- w[w$T_obs >= 7, ]
  wl$lex <- 0
  wl$lT  <- wl$T_obs - 7
  out$lm7 <- safe_extract(substitute(coxph(
    as.formula(paste("Surv(lT,event)~lex+",fcov)), data=wl, ties="efron")))
  out
}

# ---------------- 6. 单场景重复并汇总 -----------------------------------
summ <- function(a, trueHR) {
  HR <- exp(a[,1]); lo <- exp(a[,2]); hi <- exp(a[,3])
  c(medianHR=median(HR, na.rm=TRUE),
    bias_pct=100*(median(HR, na.rm=TRUE)-trueHR)/trueHR,
    coverage=mean(lo<=trueHR & trueHR<=hi, na.rm=TRUE),
    sig_harm=mean(lo>1, na.rm=TRUE),
    sig_protect=mean(hi<1, na.rm=TRUE))
}

sim_scenario <- function(HR_ex, gamma, reps) {
  w <- rnorm(n, 0, SIGMA_W)
  death0 <- gen_death(HR_ex, w)
  h0_dx <- calibrate_h0dx(gamma, w, death0$T_true, p_future_obs)
  M <- c("future","ever","tv","lm7")
  acc <- setNames(lapply(M, function(z)
    matrix(NA_real_, reps, 3, dimnames=list(NULL,c("logHR","loglo","loghi")))), M)
  for (r in seq_len(reps)) {
    set.seed(SEED + gamma*1000 + HR_ex*100 + r)
    dd <- gen_one(HR_ex, gamma, h0_dx, w)
    rr <- run_methods(dd)
    for (m in M) acc[[m]][r,] <- rr[[m]]
  }
  tab <- as.data.frame(t(vapply(acc, summ, numeric(5), trueHR=HR_ex)))
  rownames(tab) <- c("future-fixed","ever-fixed","time-varying","landmark-d7")
  attr(tab, "h0_dx") <- h0_dx
  tab
}

# ---------------- 7. 运行 ------------------------------------------------
reps <- if (RUN_MODE=="smoke") NREPS_SMOKE else NREPS_FULL
rows <- list(); k <- 0
t0 <- proc.time()
for (h in HRS) for (g in GAMMAS) {
  cat(sprintf("\n===== 真实 HR=%.1f, gamma=%.1f, %d 重复 =====\n", h, g, reps))
  tab <- sim_scenario(h, g, reps)
  print(round(tab, 3))
  for (meth in rownames(tab)) {
    k <- k+1
    rows[[k]] <- data.frame(trueHR=h, gamma=g, sigma_w=SIGMA_W,
                            method=meth, as.list(tab[meth,]),
                            row.names=NULL, check.names=FALSE)
  }
}
res <- do.call(rbind, rows)
outname <- if (RUN_MODE=="smoke")
  file.path(OUT_DIR, "endogenous_sim_SMOKE.csv") else
  file.path(OUT_DIR, "endogenous_sim.csv")
outname <- normalizePath(outname, mustWork = FALSE)
write.csv(res, outname, row.names=FALSE, fileEncoding="UTF-8")
cat("\n已保存（", nrow(res), "行）到：\n  ", outname,
    "；耗时", round((proc.time()-t0)["elapsed"],1), "秒\n")

cat("\n判读（M1 判据）：\n",
    "  若 time-varying 的 coverage 明显低于 0.95 且 bias_pct 持续为正（随 gamma 增大），\n",
    "  即证明内生症状驱动下时变 Cox 向上偏、不再无偏；landmark-d7 应同向偏离。\n",
    "  smoke 方向确认后，把 RUN_MODE 改为 \"full\" 重跑，用正式结果回填正文 3.8。\n")
