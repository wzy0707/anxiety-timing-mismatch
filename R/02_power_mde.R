# ============================================================
# 02 把握度 / 最小可检测效应（MDE）
# 主对比：prior（入科前已确诊焦虑）vs none（无焦虑），28 天与 90 天死亡
# 目的：在动手拟合模型前，先看清这组数据"有多大把握"、"能排除多大效应"，
#       从而决定调整模型最多放几个变量、负结果该怎么措辞。
# ============================================================

# ---- 自动定位数据文件（不依赖工作目录）并读数据 ----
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

d_all <- d
if ("adv_timed" %in% names(d)) {
  d <- d[d$adv_timed == 1, ]
  qlabel <- "时序一致队列（adv_timed=1，应 1096 人）"
} else {
  qlabel <- "全队列（1356 人）【CSV 尚未含 adv_timed，仅参考；请先用更新后的 13 脚本重跑导出】"
}
cat("分析人群：", qlabel, " 实际 n =", nrow(d), "\n\n")

# ---- 两比例比较的把握度（正态近似；未调整，给直觉用）----
power_2prop <- function(p1, n1, p0, n0, alpha=0.05) {
  za <- qnorm(1 - alpha/2)
  pbar <- (n0*p0 + n1*p1)/(n0+n1)
  se0 <- sqrt(pbar*(1-pbar)*(1/n0 + 1/n1))
  se1 <- sqrt(p0*(1-p0)/n0 + p1*(1-p1)/n1)
  pnorm((abs(p1-p0) - za*se0)/se1)
}

# 给定两组样本量、对照组风险，二分找达到目标把握度所需的最小 OR（危害方向）
mde_or <- function(n1, n0, p0, target=0.8) {
  f <- function(lor) { p1 <- plogis(qlogis(p0)+lor); power_2prop(p1,n1,p0,n0) }
  lo <- 0; hi <- 2
  while (f(hi) < target) hi <- hi + 0.5
  for (k in 1:100) { mid <- (lo+hi)/2; if (f(mid) < target) lo <- mid else hi <- mid }
  lor <- hi; p1 <- plogis(qlogis(p0)+lor)
  list(or=exp(lor), p1=p1, rd=p1-p0)
}

run <- function(dat, outcome, title) {
  ss <- dat[dat$axgrp %in% c("0_none","1_prior"), ]
  is0 <- ss$axgrp=="0_none"; is1 <- ss$axgrp=="1_prior"
  n0 <- sum(is0); n1 <- sum(is1)
  e0 <- sum(ss[[outcome]][is0]); e1 <- sum(ss[[outcome]][is1])
  p0 <- e0/n0; p1 <- e1/n1
  or_obs <- (e1*(n0-e0)) / (e0*(n1-e1))
  m8 <- mde_or(n1,n0,p0,0.8); m9 <- mde_or(n1,n0,p0,0.9)
  cat("================", title, "================\n")
  cat(sprintf("  none  : %d 事件 / %d 人 = %.1f%%\n", e0, n0, 100*p0))
  cat(sprintf("  prior : %d 事件 / %d 人 = %.1f%%\n", e1, n1, 100*p1))
  cat(sprintf("  观测粗 OR = %.2f\n", or_obs))
  cat(sprintf("  总事件 %d；其中 prior 组事件 %d（这是估计暴露效应的瓶颈）\n", e0+e1, e1))
  cat("  按总事件数，模型可容纳的参数上限（含截距与暴露项）：EPV≥10 约",
      floor((e0+e1)/10), "个；EPV≥15 约", floor((e0+e1)/15),
      "个；EPV≥20 约", floor((e0+e1)/20), "个\n")
  cat(sprintf("  80%% 把握度可检出：OR ≥ %.2f（prior 风险 ≥ %.1f%%，即风险差 ≥ %.1f 个百分点）\n",
              m8$or, 100*m8$p1, 100*m8$rd))
  cat(sprintf("  90%% 把握度可检出：OR ≥ %.2f\n\n", m9$or))
}

run(d, "d28", "28 天死亡（时序一致，prior vs none）")
run(d, "d90", "90 天死亡（时序一致，prior vs none）")

if ("adv_timed" %in% names(d_all)) {
  cat("（对照，仅供参考）全队列 1356 人：\n")
  run(d_all, "d28", "28 天死亡（全队列）")
  run(d_all, "d90", "90 天死亡（全队列）")
}

cat("说明：上面是【未调整两比例】的可检测效应，用于判断数据的灵敏度上限；\n",
    "调整模型通常要更省参数（见 EPV 上限），所以真正的结论用调整后的 95% 置信区间表述。\n",
    "若观测 OR 落在可检出阈值之内、且调整后 CI 跨 1，应表述为『未发现稳健独立关联，CI 不排除轻至中度危害』。\n")
