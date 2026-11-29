# ============================================================
# 03 错误方法梯次（S1/S2）：同一批人、同一结局，只改变"焦虑如何按时间分组"，
# 看比值比（OR）如何从"假保护"被一步步移到接近真实。
# 这一步全部用【未调整】logistic（glm），只放暴露，不放协变量，
# 因此 OR 等于粗 OR；调整模型放到 04 之后。
# ============================================================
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
  d <- d[d$adv_timed==1, ]; qlabel <- "时序一致队列（adv_timed=1，应 1096）"
} else {
  qlabel <- "全队列（1356）【未含 adv_timed，仅参考】"
}
cat("分析人群：", qlabel, " 实际 n =", nrow(d), "\n\n")

# 四分类各组人数/事件/率
group_table <- function(dat, outcome) {
  cat("  分组            n     事件    率%\n")
  for (g in lev4) {
    n <- sum(dat$axgrp==g); e <- sum(dat[[outcome]][dat$axgrp==g])
    cat(sprintf("  %-14s %-5d %-5d  %5.1f\n", g, n, e, 100*e/n))
  }
}

# 固定以 none 为对照，exposed 为一组 axgrp 水平；未调整 logistic
naive_or <- function(dat, outcome, exposed, label) {
  sub <- dat[dat$axgrp=="0_none" | dat$axgrp %in% exposed, ]
  sub$y <- sub[[outcome]]
  sub$ex <- factor(ifelse(sub$axgrp=="0_none","none","exposed"),
                   levels=c("none","exposed"))
  n0 <- sum(sub$ex=="none");    n1 <- sum(sub$ex=="exposed")
  e0 <- sum(sub$y[sub$ex=="none"]); e1 <- sum(sub$y[sub$ex=="exposed"])
  fit <- glm(y ~ ex, data=sub, family=binomial())
  b  <- coef(fit)["exexposed"]
  ci <- confint.default(fit)["exexposed", ]
  cat(sprintf("  %-30s OR %.2f (95%%CI %.2f–%.2f)  [none %d/%d=%.1f%%; 暴露 %d/%d=%.1f%%]\n",
              label, exp(b), exp(ci[1]), exp(ci[2]),
              e0, n0, 100*e0/n0, e1, n1, 100*e1/n1))
}

for (oc in c("d28","d90")) {
  cat("==============================", oc, "==============================\n")
  group_table(d, oc); cat("\n")
  naive_or(d, oc, c("3_future"),
           "[错误] 仅 future（时间倒置）")
  naive_or(d, oc, c("1_prior","2_index_only","3_future"),
           "[错误] ever：只要有焦虑就算")
  naive_or(d, oc, c("1_prior","2_index_only"),
           "[错误] 排除 future，但住院码仍算基线")
  naive_or(d, oc, c("1_prior"),
           "[正确] 仅 prior（入科前已确诊）")
  cat("\n")
}

cat("读法：从上到下，逐步把'时间上不该在基线的'焦虑去掉，OR 会从极端假保护（<1）\n",
    "移向接近真实的弱关联。第一行 future 的极低死亡不是焦虑保护了人，而是时间倒置\n",
    "（这些人必须先活到被诊断、且诊断发生在 ICU 之后），属永生时间/反向因果。\n")
