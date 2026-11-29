# ================================================================
# 07 第二部分：plasmode 模拟（Shintani 双部分的 Part II / Monte Carlo）
# ----------------------------------------------------------------
# 目的：在【真实效应已知】的条件下，量化错误的时间固定分析与正确的时变
#       Cox 各自的偏倚、覆盖率与错误率，把第一部分真实病例的发现"锁死"。
#
# plasmode 做法（不是纯 Monte Carlo）：
#   直接拿真实时序一致队列的协变量矩阵（age/sex/race/emergency/aps/cci/
#   mets_brain/sepsis）作为骨架，先在真实数据上拟合一个【不含暴露】的
#   基准 Cox，得到基准累计风险 H0(t) 与协变量系数 gamma；然后只【重新
#   生成暴露诊断时间与死亡时间】。这样协变量的真实分布、相关结构、基准
#   死亡率都来自你的数据，比凭空设定参数更有说服力。
#
# 复刻永生时间偏倚的关键机制：
#   给一部分人随机生成"入科后延迟诊断时间 t_dx"，但只有【活过 t_dx】的
#   人才能真的被诊断（死得早的人没机会被诊断）。于是观察到的 future 组
#   天然都是幸存者——错误的时间固定法把他们从 t=0 就记成暴露，必产生
#   假保护；正确的时变 Cox 把诊断前人时记为未暴露，能还原已知真相。
#
# 每个模拟数据集分别跑（均调整同一套 8 个基线协变量）：
#   future-fixed : future 组 vs none（极端，时间倒置），从 t=0 即暴露
#   ever-fixed   : prior+future 合并为 ever，从 t=0 即暴露（时间固定）
#   time-varying : counting-process 长表，诊断前 ex=0、诊断后 ex=1
#
# 场景：真实 HR∈{1.0,1.5,2.0} × 诊断延迟中位{3,7,14}天 × 潜在延迟诊断
#       比例{10%,20%,30%}。主结局 90 天死亡。
# 指标：HR 中位数、相对偏倚%、95%CI 覆盖率；真实 HR=1 时报 I 类错误率
#       与【虚假保护比例】(CI 上限<1)；真实 HR>1 时报销能(CI 下限>1)。
# ================================================================
suppressMessages(library(survival))

# ---------------- 运行模式：先 smoke 验证方向，再 full 正式跑 -------------
# 在 RStudio 里直接改下面这一行；也可以不改脚本，用命令行运行：
#   Rscript 07_plasmode_simulation.R --args full
RUN_MODE <- "smoke"          # "smoke"（快速冒烟，不保存文件）或 "full"（完整，保存 grid）
.user_args <- tolower(trimws(commandArgs(trailingOnly = TRUE)))
.user_args <- .user_args[.user_args != "--args"]
if (length(.user_args)) {
  if (.user_args[1] %in% c("full", "f")) RUN_MODE <- "full"
  if (.user_args[1] %in% c("smoke", "s")) RUN_MODE <- "smoke"
}
NREPS_SMOKE <- 100
NREPS_FULL  <- 1000
HORIZON     <- 90
SEED        <- 20261024
set.seed(SEED)
cat(">>> 运行模式 RUN_MODE =", RUN_MODE,
    if (RUN_MODE == "full") "｜结束后会保存 sim_results_grid.csv"
    else "｜冒烟模式只在屏幕显示、不会保存文件", "\n")

# ---------------- 1. 读真实数据、构造协变量（与 06 完全一致）-------------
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
          root <- if (basename(dirname(data_file)) %in% c("data","R"))
                    dirname(dirname(data_file)) else dirname(data_file)
          out_dir <- file.path(root, "output")
          fig_dir <- file.path(root, "figures")
          if (!dir.exists(out_dir)) dir.create(out_dir, recursive=TRUE)
          if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive=TRUE)
          return(list(data=data_file, root=root, out=out_dir, fig=fig_dir))
        }
      nd <- dirname(dd); if (identical(nd, dd)) break; dd <- nd
    }
  }
  stop("找不到 analysis_cohort.csv；请确认它与脚本在同一文件夹，或在 data 子文件夹。")
}
PATHS <- locate_paths()
DATA_FILE <- PATHS$data; OUT_DIR <- PATHS$out; FIG_DIR <- PATHS$fig
d <- read.csv(DATA_FILE, stringsAsFactors=FALSE, check.names=FALSE,
              na.strings=c("NA","NULL",""))
lev4 <- c("0_none","1_prior","2_index_only","3_future")
d$axgrp <- factor(d$axgrp, levels=lev4)
if ("adv_timed" %in% names(d)) {
  d <- d[d$adv_timed==1, ]; qlabel <- "时序一致队列（adv_timed=1）"
} else qlabel <- "全队列（1356）【未含 adv_timed，仅模拟骨架参考】"
cat("plasmode 骨架人群：", qlabel, " n =", nrow(d), "\n")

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

# ---------------- 2. 拟合不含暴露的基准 Cox，取 H0 与 gamma --------------
fml_base <- as.formula(paste("Surv(T,e) ~", paste(COVN, collapse=" + ")))
basefit  <- coxph(fml_base, data=d, ties="efron")
gamma    <- coef(basefit)
bh       <- basehaz(basefit, centered=FALSE)   # 总体基准（eta=0）累计风险
bht      <- bh$time
bhh      <- bh$hazard
cat("基准 Cox 事件数 =", sum(d$e), "，基准累计风险最大点 H0 =", round(max(bhh),3),
    "，t =", round(max(bht),1), "天\n")

X <- as.matrix(d[, COVN])
storage.mode(X) <- "double"
eta <- as.numeric(X %*% gamma)
n   <- nrow(d)
scale <- exp(eta)

# H0(t) 的反函数：给定累计风险 h，返回达到它的时间（阶梯反解）；超过最大返回 NA
invH0 <- function(h) {
  out <- rep(NA_real_, length(h))
  ok  <- is.finite(h) & h <= max(bhh) & h > 0
  k   <- findInterval(h[ok], bhh, rightmost.closed=TRUE)
  k   <- pmin(k + 1, length(bht))
  out[ok] <- bht[k]
  out[h <= 0] <- 0
  out
}

# ---------------- 3. 生成一个模拟数据集 -----------------------------------
# 入参：HR_ex 真实暴露效应；med_dx 延迟诊断中位(天)；p_late 潜在延迟诊断
#       比例；p_prior 基线既往诊断比例；sigma 延迟对数标准差
gen_one <- function(HR_ex, med_dx, p_late, p_prior=0.085, sigma=0.8) {
  u  <- rexp(n, 1)                 # -log(U)，Exp(1)
  u0 <- runif(n)
  typ <- u0
  is_prior <- typ < p_prior
  is_late  <- typ >= p_prior & typ < (p_prior + p_late)
  tdx_star <- rep(NA_real_, n)
  tdx_star[is_late] <- exp(rnorm(sum(is_late), log(med_dx), sigma))

  # 目标基准累计风险 H0(T)
  H0_T <- numeric(n)
  # none：H0(T)=u/scale
  none_i <- !is_prior & !is_late
  H0_T[none_i] <- u[none_i] / scale[none_i]
  # prior：t0 起全程暴露，H0(T)=u/(scale*HR)
  H0_T[is_prior] <- u[is_prior] / (scale[is_prior] * HR_ex)
  # late：分段
  li <- which(is_late)
  H0_target <- numeric(length(li))
  # 用阶梯函数求 H0(t_dx)：诊断早于第一个事件时间时 H0=0（未暴露段无风险）
  kdx <- findInterval(tdx_star[li], bht, rightmost.closed=FALSE)
  H0_tdx <- numeric(length(li))
  hit <- kdx > 0
  H0_tdx[hit] <- bhh[pmin(kdx[hit], length(bhh))]
  Hpre <- scale[li] * H0_tdx
  die_pre <- u[li] <= Hpre
  # 在未暴露段死亡（诊断前）：H0(T)=u/scale
  H0_target[die_pre] <- u[li][die_pre] / scale[li][die_pre]
  # 进入暴露段（活过诊断）：
  # H0(T)=H0(tdx) + (u/scale - H0(tdx))/HR
  lp <- !die_pre
  H0_target[lp] <- H0_tdx[lp] + (u[li][lp]/scale[li][lp] - H0_tdx[lp]) / HR_ex
  H0_T[li] <- H0_target

  T_true <- invH0(H0_T)            # 超过观察窗为 NA（存活）
  T_true[is.na(T_true)] <- HORIZON + 1
  T_obs <- pmin(T_true, HORIZON)
  T_obs <- pmax(T_obs, 0.01)
  event <- as.integer(T_true <= HORIZON)

  # 观察到的诊断分组（关键：诊断必须发生在死亡/随访之前）
  group <- rep("none", n)
  group[is_prior] <- "prior"
  obs_dx <- rep(NA_real_, n)
  obs_dx[is_prior] <- 0
  observed <- is_late & tdx_star < T_obs      # 窗内、死前被诊断
  group[observed] <- "future"
  obs_dx[observed] <- tdx_star[observed]

  # 宽表（错误方法用）
  wide <- data.frame(T_obs=T_obs, event=event,
                     future=as.integer(group=="future"),
                     ever=as.integer(group %in% c("prior","future")),
                     X)
  # 长表（正确时变方法）：先每人一行，future 再拆成两行
  long <- data.frame(t0=0, t1=T_obs,
                     ex=as.integer(group=="prior"), event=event, X)
  oi <- which(group=="future")
  if (length(oi)) {
    long$t1[oi]    <- obs_dx[oi]
    long$event[oi] <- 0
    seg2 <- long[oi, ]
    seg2$t0    <- obs_dx[oi]
    seg2$t1    <- T_obs[oi]
    seg2$ex    <- 1
    seg2$event <- event[oi]
    long <- rbind(long, seg2)
  }
  attr(wide, "obs_future") <- sum(group=="future")
  attr(wide, "obs_prior")  <- sum(group=="prior")
  list(wide=wide, long=long)
}

# ---------------- 4. 三方法分析，提取 logHR / CI -------------------------
extract <- function(fit, var) {
  s <- summary(fit)$coefficients
  ci <- summary(fit)$conf.int
  k <- which(rownames(ci)==var)
  c(logHR=log(ci[k,1]), loglo=log(ci[k,3]), loghi=log(ci[k,4]))
}
run_methods <- function(dd) {
  w <- dd$wide; L <- dd$long
  fcov <- paste(COVN, collapse=" + ")
  out <- list()
  # future vs none（极端，时间倒置）
  wf <- w[w$future==1 | w$ever==0, ]
  out$future <- extract(coxph(as.formula(paste("Surv(T_obs,event)~future+",fcov)),
                             data=wf, ties="efron"), "future")
  # ever vs none（时间固定，调整）
  out$ever <- extract(coxph(as.formula(paste("Surv(T_obs,event)~ever+",fcov)),
                           data=w, ties="efron"), "ever")
  # 时变 Cox（长表，调整）
  out$tv <- extract(coxph(as.formula(paste("Surv(t0,t1,event)~ex+",fcov)),
                          data=L, ties="efron"), "ex")
  out
}

# ---------------- 5. 重复一个场景并汇总指标 ------------------------------
sim_scenario <- function(HR_ex, med_dx, p_late, reps) {
  M <- c("future","ever","tv")
  acc <- setNames(lapply(M, function(z) matrix(NA_real_, reps, 3,
                  dimnames=list(NULL,c("logHR","loglo","loghi")))), M)
  nf <- np <- 0
  for (r in seq_len(reps)) {
    dd <- gen_one(HR_ex, med_dx, p_late)
    nf <- nf + attr(dd$wide, "obs_future"); np <- np + attr(dd$wide, "obs_prior")
    rr <- run_methods(dd)
    for (m in M) acc[[m]][r,] <- rr[[m]]
  }
  summ <- function(a) {
    HR <- exp(a[,1]); lo <- exp(a[,2]); hi <- exp(a[,3])
    c(medianHR=median(HR),
      bias_pct=100*(median(HR)-HR_ex)/HR_ex,
      coverage=mean(lo<=HR_ex & HR_ex<=hi),
      sig_protect=mean(hi<1),        # 显著"保护"（HR<1）
      sig_harm=mean(lo>1),           # 显著"危害"（HR>1）
      sig_any=mean(hi<1 | lo>1))     # 任何显著
  }
  tab <- as.data.frame(t(vapply(acc, summ, numeric(6))))
  rownames(tab) <- c("future-fixed","ever-fixed","time-varying")
  attr(tab, "obs_future") <- nf/reps
  attr(tab, "obs_prior")  <- np/reps
  tab
}

pp <- function(tag, tab) {
  cat("\n=====", tag, "（每场景平均观察到 future",
      round(attr(tab,"obs_future"),1), "例、prior",
      round(attr(tab,"obs_prior"),1), "例）=====\n")
  print(round(tab, 3))
}

# ---------------- 6. 运行 -------------------------------------------------
if (RUN_MODE=="smoke") {
  cat("\n############ SMOKE TEST：延迟中位 7 天，潜在延迟诊断 20%，",
      NREPS_SMOKE, "次；三个真实 HR 都验 ############\n")
  t0 <- proc.time()
  for (h in c(1.0, 1.5, 2.0)) {
    set.seed(SEED + h*10)
    tab <- sim_scenario(HR_ex=h, med_dx=7, p_late=0.20, reps=NREPS_SMOKE)
    pp(sprintf("真实 HR=%.1f", h), tab)
  }
  cat("\n期望方向：错误 future/ever 中位 HR 明显偏低（HR=1 时 sig_protect 高）；\n",
      "          time-varying 三行中位 HR 都应≈真值、coverage≈0.95；\n",
      "          HR=1 时 tv sig_any≈0.05；HR>1 时 tv sig_harm（效能）高。\n")
  cat("耗时（秒）：", round((proc.time()-t0)["elapsed"],1), "\n")
  cat("\n[提示] 当前为 smoke，结果未保存。要生成 output/sim_results_grid.csv，\n",
      "       请把脚本顶部 RUN_MODE 改为 \"full\" 后重跑，或用 Rscript 加 --args full。\n")
} else {
  HRs  <- c(1.0, 1.5, 2.0)
  meds <- c(3, 7, 14)
  pls  <- c(0.10, 0.20, 0.30)
  rows <- list(); k <- 0
  for (h in HRs) for (mm in meds) for (pl in pls) {
    k <- k + 1
    set.seed(SEED + k)              # 每个场景独立固定种子，可单独复现
    tab <- sim_scenario(h, mm, pl, NREPS_FULL)
    for (meth in rownames(tab)) {
      k <- k+1
      rows[[k]] <- data.frame(trueHR=h, med_dx=mm, p_late=pl, method=meth,
                              as.list(tab[meth, ]), check.names=FALSE,
                              row.names=NULL)
    }
  }
  res <- do.call(rbind, rows)
  grid_path <- normalizePath(file.path(OUT_DIR, "sim_results_grid.csv"), mustWork = FALSE)
  write.csv(res, grid_path, row.names=FALSE, fileEncoding="UTF-8")
  cat("\n完整网格已保存（", nrow(res), "行 = 27 场景 × 3 方法）到：\n  ", grid_path, "\n")

  cat("\n【时变 Cox：在任意延迟/患病率下都应还原真值】\n")
  tv <- res[res$method=="time-varying", ]
  for (h in HRs) {
    z <- tv[tv$trueHR==h, ]
    cat(sprintf("  真实HR=%.1f：中位HR %.2f–%.2f、偏倚 %.1f%%–%.1f%%、覆盖率 %.2f–%.2f\n",
        h, min(z$medianHR), max(z$medianHR),
        min(z$bias_pct), max(z$bias_pct),
        min(z$coverage), max(z$coverage)))
  }
  cat("\n【HR=1（无效应）时错误方法制造虚假保护的比例 sig_protect】\n")
  for (meth in c("future-fixed","ever-fixed")) {
    z <- res[res$method==meth & res$trueHR==1, ]
    cat(sprintf("  %-13s：%.0f%% – %.0f%%（随诊断延迟、患病率在网格内变化）\n",
        meth, 100*min(z$sig_protect), 100*max(z$sig_protect)))
  }
  cat("\n【HR>1 时错误方法的检出效能 sig_harm（应明显低于时变方法）】\n")
  for (h in c(1.5, 2.0)) for (meth in c("future-fixed","ever-fixed","time-varying")) {
    z <- res[res$method==meth & res$trueHR==h, ]
    cat(sprintf("  真实HR=%.1f  %-13s：效能 %.0f%% – %.0f%%\n",
        h, meth, 100*min(z$sig_harm), 100*max(z$sig_harm)))
  }
}
