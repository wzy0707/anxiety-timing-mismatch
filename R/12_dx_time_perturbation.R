# ================================================================
# 12 修订 M2：诊断时间代理的定量敏感性（均匀扰动 + 最坏情形边界）
# ----------------------------------------------------------------
# 回应审稿意见 M2：正文用"首次含焦虑诊断住院的入院时间"作诊断时间
#   代理，存在测量误差。本脚本对该代理做两类定量敏感性：
#     (1) 均匀扰动：对窗内诊断时刻 t_dx 加 Uniform(-δ,δ)，δ=1/3/7 天，
#         每个 δ 重复 B 次重跑时变 Cox，给出调整 HR 的分布与范围；
#     (2) 最坏情形边界：把诊断推到最早（入院即暴露，偏向保护）与
#         最晚（终点前才暴露，偏向危害/中性），夹住 HR 的可行区间。
#
# 真实数据、时序一致队列（adv_timed=1）；28/90 天分别跑。
# 输出：output/dx_time_sensitivity.csv（一方法/场景一行）。
# ================================================================
suppressMessages(library(survival))

HORIZONS <- c(28, 90)
DELTAS   <- c(1, 3, 7)     # 均匀扰动半宽（天）
B        <- 200            # 每个 δ 的重复次数
SEED     <- 20261125
set.seed(SEED)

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
  stop("找不到 analysis_cohort.csv；请确认它与脚本在同一文件夹，或在 data 子文件夹。")
}
PATHS <- locate_paths()
DATA_FILE <- PATHS$data; OUT_DIR <- PATHS$out
cat("数据文件：", DATA_FILE, "\n输出目录：", OUT_DIR, "\n")

# ---------------- 1. 读数据、构造协变量（与 06 一致）-------------------
d <- read.csv(DATA_FILE, stringsAsFactors=FALSE, check.names=FALSE,
              na.strings=c("NA","NULL",""))
lev4 <- c("0_none","1_prior","2_index_only","3_future")
d$axgrp <- factor(d$axgrp, levels=lev4)
if (!"adv_timed" %in% names(d))
  stop("CSV 缺少 adv_timed，请先用更新后的脚本重新导出。")
d <- d[d$adv_timed==1, ]
cat("分析人群：时序一致队列 n =", nrow(d), "\n")

d$age10 <- d$age/10
d$male  <- as.integer(d$sex=="M")
d$race3 <- ifelse(d$race_cat=="White","White",
                  ifelse(d$race_cat=="Black","Black","Other"))
d$race3 <- relevel(factor(d$race3), ref="White")
d$emergency <- as.integer(d$admission_type %in% c("EW EMER.","DIRECT EMER.","URGENT"))
d$aps10      <- d$apsiii/10
d$cci3       <- d$charlson/3
d$mets_brain <- as.integer(d$mets_brain)
d$sepsis3    <- as.integer(d$sepsis3)
covs <- "age10 + male + race3 + emergency + aps10 + cci3 + mets_brain + sepsis3"

pt <- as.POSIXct(d$idx_intime, tz="UTC")
ax <- as.POSIXct(d$first_ax_admit, tz="UTC")
d$t_dx <- as.numeric(difftime(ax, pt, units="days"))

# 给定 horizon 与（可能扰动后的）t_dx 向量，构造长表并跑调整时变 Cox
fit_tv <- function(H, tdx_vec) {
  w <- d
  w$T <- pmax(pmin(w$follow_days, H), 0.01)
  w$event <- as.integer(w[[paste0("d", H)]])
  w$tdx <- tdx_vec
  rows <- vector("list", nrow(w))
  for (i in seq_len(nrow(w))) {
    r <- w[i,]; T <- r$T; ev <- r$event; td <- r$tdx
    base <- data.frame(age10=r$age10, male=r$male, race3=r$race3,
                       emergency=r$emergency, aps10=r$aps10, cci3=r$cci3,
                       mets_brain=r$mets_brain, sepsis3=r$sepsis3)
    if (!is.na(td) && td > 0 && td < T) {
      a <- cbind(data.frame(t0=0, t1=td, ex=0, event=0), base)
      b <- cbind(data.frame(t0=td, t1=T, ex=1, event=ev), base)
      rows[[i]] <- rbind(a,b)
    } else {
      ex <- as.integer(!is.na(td) && td <= 0)
      rows[[i]] <- cbind(data.frame(t0=0, t1=T, ex=ex, event=ev), base)
    }
  }
  L <- do.call(rbind, rows)
  fit <- coxph(as.formula(paste("Surv(t0,t1,event)~ex+",covs)),
               data=L, ties="efron")
  s <- summary(fit)$conf.int
  k <- which(rownames(s)=="ex")
  c(HR=s[k,1], lo=s[k,3], hi=s[k,4])
}

# ---------------- 2. 逐 horizon 跑基准、扰动、边界 ----------------------
rows <- list(); k <- 0
for (H in HORIZONS) {
  cat("\n================", H, "天 ================\n")
  base_tdx <- d$t_dx

  base <- fit_tv(H, base_tdx)
  cat(sprintf("基准时变 Cox：HR %.2f (%.2f–%.2f)\n", base[1], base[2], base[3]))
  k <- k+1; rows[[k]] <- data.frame(horizon=H, scenario="baseline",
    delta=NA, HR=base[1], lo=base[2], hi=base[3], hr_p05=NA, hr_p95=NA)

  for (delta in DELTAS) {
    hr_b <- numeric(B)
    for (b in seq_len(B)) {
      set.seed(SEED + H*1000 + delta*100 + b)
      tdx_p <- base_tdx + runif(length(base_tdx), -delta, delta)
      tdx_p <- pmax(tdx_p, 0)
      tdx_p[is.na(base_tdx)] <- NA
      hr_b[b] <- fit_tv(H, tdx_p)[1]
    }
    qs <- quantile(hr_b, c(.05,.5,.95), na.rm=TRUE)
    cat(sprintf("均匀扰动 ±%d 天：HR 中位 %.2f，90%% 范围 %.2f–%.2f\n",
                delta, qs[2], qs[1], qs[3]))
    k <- k+1; rows[[k]] <- data.frame(horizon=H,
      scenario=paste0("uniform_jitter_",delta), delta=delta,
      HR=qs[2], lo=NA, hi=NA, hr_p05=qs[1], hr_p95=qs[3])
  }

  tdx_early <- rep(0, length(base_tdx)); tdx_early[is.na(base_tdx)] <- NA
  early <- fit_tv(H, tdx_early)
  cat(sprintf("最坏·最早诊断（偏向保护）：HR %.2f (%.2f–%.2f)\n",
              early[1], early[2], early[3]))
  k <- k+1; rows[[k]] <- data.frame(horizon=H, scenario="worst_earliest",
    delta=NA, HR=early[1], lo=early[2], hi=early[3], hr_p05=NA, hr_p95=NA)

  Tobs <- pmax(pmin(d$follow_days, H), 0.01)
  tdx_late <- base_tdx
  ii <- which(!is.na(base_tdx) & base_tdx > 0)
  tdx_late[ii] <- Tobs[ii] - 0.001
  late <- fit_tv(H, tdx_late)
  cat(sprintf("最坏·最晚诊断（偏向危害）：HR %.2f (%.2f–%.2f)\n",
              late[1], late[2], late[3]))
  k <- k+1; rows[[k]] <- data.frame(horizon=H, scenario="worst_latest",
    delta=NA, HR=late[1], lo=late[2], hi=late[3], hr_p05=NA, hr_p95=NA)
}

res <- do.call(rbind, rows)
write.csv(res, file.path(OUT_DIR, "dx_time_sensitivity.csv"),
          row.names=FALSE, fileEncoding="UTF-8")
cat("\n已保存 dx_time_sensitivity.csv（", nrow(res), "行）\n",
    "判读：若各扰动 HR 与基准接近、且最坏边界仍同号（>1），说明结论对\n",
    "诊断时间代理误差稳健；回填 M2 敏感性段落与补充材料。\n", sep="")
