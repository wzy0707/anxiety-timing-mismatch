# ================================================================
# 13 修订 M4：删失原因与随访时间分布 + 零随访赋值敏感性
# ----------------------------------------------------------------
# 回应审稿意见 M4：
#   (1) 报告随访时间分布（总体及按四分类组），区分两类删失原因
#       （固定窗行政删失 vs 随访不足删失），并比较各组随访以评估
#       非信息性删失假设；
#   (2) 对 13 例当日死亡的零随访，分别用 0.001/0.01/0.1 天替代，
#       重跑时变 Cox，验证赋值不驱动结论。
#
# 时序一致队列（adv_timed=1）；28/90 天。
# 输出（output 目录）：
#   followup_censoring_distribution.csv（随访/删失汇总）
#   zero_followup_sensitivity.csv（三种赋值的 HR）
# ================================================================
suppressMessages(library(survival))

HORIZONS <- c(28, 90)
EPSILONS <- c(0.001, 0.01, 0.1)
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
if (is.null(d$follow_days)) stop("CSV 缺少 follow_days。")

# ---------------- 2. 随访时间分布（总体 + 按组）------------------------
dist_line <- function(x, label) {
  q <- quantile(x, c(.25,.5,.75), na.rm=TRUE)
  cat(sprintf("  %-12s n=%-4d 中位 %.2f  IQR %.2f–%.2f  范围 %.3f–%.2f\n",
              label, sum(!is.na(x)), q[2], q[1], q[3],
              min(x,na.rm=TRUE), max(x,na.rm=TRUE)))
}
cat("\n--- 随访时间（天）分布 ---\n")
dist_line(d$follow_days, "总体")
for (g in levels(d$axgrp))
  dist_line(d$follow_days[d$axgrp==g], g)

# ---------------- 3. 删失原因汇总（逐 horizon）-------------------------
crows <- list(); ck <- 0
for (H in HORIZONS) {
  event <- d[[paste0("d", H)]]
  died <- event==1
  admin <- !died & d$follow_days >= H
  short <- !died & d$follow_days < H
  stopifnot(sum(died)+sum(admin)+sum(short)==nrow(d))
  cat(sprintf("\n--- %d 天：事件 %d；行政删失 %d；随访不足删失 %d（合计删失 %d，%.1f%%）---\n",
              H, sum(died), sum(admin), sum(short),
              sum(admin)+sum(short),
              100*(sum(admin)+sum(short))/nrow(d)))
  ck <- ck+1
  crows[[ck]] <- data.frame(horizon=H, events=sum(died),
    administrative_censored=sum(admin), short_followup_censored=sum(short),
    total_censored=sum(admin)+sum(short),
    pct_censored=100*(sum(admin)+sum(short))/nrow(d))
}
cens_tab <- do.call(rbind, crows)

cat("\n--- 非信息性评估：各组随访中位（见上）；Kruskal-Wallis 检验 ---\n")
kw <- kruskal.test(follow_days ~ axgrp, data=d)
cat(sprintf("  Kruskal-Wallis p=%.3f（>0.05 提示各组随访分布无显著差异）\n",
            kw$p.value))

# ---------------- 4. 零随访赋值敏感性 -----------------------------------
fit_tv_eps <- function(H, eps) {
  w <- d
  w$T <- pmax(pmin(w$follow_days, H), eps)
  w$event <- as.integer(w[[paste0("d", H)]])
  rows <- vector("list", nrow(w))
  for (i in seq_len(nrow(w))) {
    r <- w[i,]; T <- r$T; ev <- r$event; td <- r$t_dx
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
  s <- summary(fit)$conf.int; k <- which(rownames(s)=="ex")
  c(HR=s[k,1], lo=s[k,3], hi=s[k,4])
}

erows <- list(); ek <- 0
cat("\n--- 零随访赋值敏感性（调整时变 Cox）---\n")
for (H in HORIZONS) for (eps in EPSILONS) {
  z <- fit_tv_eps(H, eps)
  cat(sprintf("  %d 天, epsilon=%.3f：HR %.2f (%.2f–%.2f)\n",
              H, eps, z[1], z[2], z[3]))
  ek <- ek+1
  erows[[ek]] <- data.frame(horizon=H, epsilon=eps,
                            HR=z[1], lo=z[2], hi=z[3])
}
eps_tab <- do.call(rbind, erows)

# ---------------- 5. 保存 -----------------------------------------------
write.csv(cens_tab, file.path(OUT_DIR, "followup_censoring_distribution.csv"),
          row.names=FALSE, fileEncoding="UTF-8")
write.csv(eps_tab, file.path(OUT_DIR, "zero_followup_sensitivity.csv"),
          row.names=FALSE, fileEncoding="UTF-8")
cat("\n已保存 followup_censoring_distribution.csv 与 zero_followup_sensitivity.csv\n",
    "判读：三种 epsilon 下 HR 接近且同号，即零随访赋值不驱动结论；\n",
    "用实际数值回填正文 3.6 随访/删失占位与 M4 补充材料。\n", sep="")
