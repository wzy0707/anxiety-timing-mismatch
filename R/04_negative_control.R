# ============================================================
# 04 阴性对照（P4）：把 3 个"不影响短期死亡"的良性诊断，放进与焦虑
# 完全相同的时间四分类 + 错误方法梯次。
#   逻辑：如果白内障/骨关节炎/良性前列腺增生的"入科后诊断(future)"组，
#         也和焦虑一样出现极低死亡甚至 0 死亡，那么这种"假保护"就不是
#         焦虑特有的，而是【诊断时间编码结构】本身制造出来的。
#   零事件处理：某组 0 事件属于结构性零（完全分离），本步只报事件数与
#         趋势，不用 Haldane 0.5 校正；正式精确 95%CI 放到 06 用 binom.test。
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

if ("adv_timed" %in% names(d)) {
  d <- d[d$adv_timed==1, ]; qlabel <- "时序一致队列（adv_timed=1，应 1096）"
} else {
  qlabel <- "全队列（1356）【未含 adv_timed，仅参考】"
}
cat("分析人群：", qlabel, " 实际 n =", nrow(d), "\n\n")

# 三个阴性对照诊断（cata 白内障 / oa 骨关节炎 / bph 良性前列腺增生）
diags <- list(
  cata = list(var="cata_grp", label="白内障（阴性对照）"),
  oa   = list(var="oa_grp",   label="骨关节炎（阴性对照）"),
  bph  = list(var="bph_grp",  label="良性前列腺增生（阴性对照）")
)

# ---- 四分组 × 三结局（院内/28天/90天）的人数、事件、率 ----
group_table3 <- function(dat, grpvar) {
  cat("  分组              n     院内死亡(率%)   28天死亡(率%)   90天死亡(率%)\n")
  for (g in lev4) {
    ix <- dat[[grpvar]]==g
    n  <- sum(ix)
    if (n==0) { cat(sprintf("  %-16s %-5d  （本组无样本）\n", g, n)); next }
    eh <- sum(dat$death_inhosp[ix]); e28 <- sum(dat$d28[ix]); e90 <- sum(dat$d90[ix])
    cat(sprintf("  %-16s %-5d  %3d (%5.1f)    %3d (%5.1f)    %3d (%5.1f)\n",
                g, n, eh, 100*eh/n, e28, 100*e28/n, e90, 100*e90/n))
  }
}

# ---- 与 03 完全相同的未调整梯次 OR；对零事件/小样本做安全处理 ----
naive_or <- function(dat, grpvar, outcome, exposed, label) {
  g  <- dat[[grpvar]]
  ix <- g=="0_none" | g %in% exposed
  ex <- factor(ifelse(g[ix]=="0_none","none","exposed"), levels=c("none","exposed"))
  y  <- dat[[outcome]][ix]
  n0 <- sum(ex=="none");     n1 <- sum(ex=="exposed")
  e0 <- sum(y[ex=="none"]);  e1 <- sum(y[ex=="exposed"])
  base <- sprintf("  %-28s", label)
  if (n0==0 || n1==0) {
    cat(base, "—（某组 n=0，无法估计；none n=", n0, " 暴露 n=", n1, "）\n", sep=""); return(invisible())
  }
  detail <- sprintf(" [none %d/%d=%.1f%%; 暴露 %d/%d=%.1f%%]",
                    e0,n0,100*e0/n0, e1,n1,100*e1/n1)
  if (e1==0 || e0==0) {
    or <- if (e1==0 && e0>0) 0 else if (e0==0 && e1>0) Inf else NA
    cat(sprintf("%s OR %s（完全分离/结构性零，精确CI留06）%s\n", base,
                ifelse(is.finite(or), sprintf("%.2f",or), as.character(or)), detail))
    return(invisible())
  }
  fit <- glm(y ~ ex, family=binomial())
  b  <- coef(fit)["exexposed"]; ci <- confint.default(fit)["exexposed", ]
  cat(sprintf("%s OR %.2f (95%%CI %.2f–%.2f)%s\n",
              base, exp(b), exp(ci[1]), exp(ci[2]), detail))
}

for (key in names(diags)) {
  var <- diags[[key]]$var
  d[[var]] <- factor(d[[var]], levels=lev4)
  cat("================== ", diags[[key]]$label, "（", var, "）==================\n", sep="")
  group_table3(d, var); cat("\n")
  for (oc in c("d28","d90")) {
    cat("  【", oc, "】\n", sep="")
    naive_or(d, var, oc, c("3_future"),                      "仅 future（时间倒置）")
    naive_or(d, var, oc, c("1_prior","2_index_only","3_future"), "ever（只要有诊断）")
    naive_or(d, var, oc, c("1_prior","2_index_only"),        "排除 future，留住院码")
    naive_or(d, var, oc, c("1_prior"),                       "仅 prior（入科前确诊）")
    cat("\n")
  }
}

# ============================================================
# 并排汇总：焦虑 + 3 个良性诊断，其 future 组是否都呈现极低死亡？
# 这是阴性对照最直观的证据——假保护随"入科后诊断"出现，与诊断内容无关。
# ============================================================
cat("================ 阴性对照汇总：future 组 vs none 组 ================\n")
d$axgrp <- factor(d$axgrp, levels=lev4)
allvars <- list(axgrp="焦虑（主暴露）", cata_grp="白内障", oa_grp="骨关节炎", bph_grp="良性前列腺增生")
cat("  诊断                future n  院内(率%)  28天(率%)  90天(率%)  | none 28天率  none 90天率\n")
for (v in names(allvars)) {
  g <- d[[v]]
  nf <- sum(g=="3_future")
  if (nf==0) { cat(sprintf("  %-18s  future 组无样本\n", allvars[[v]])); next }
  eh <- sum(d$death_inhosp[g=="3_future"]); f28 <- sum(d$d28[g=="3_future"]); f90 <- sum(d$d90[g=="3_future"])
  n28 <- 100*sum(d$d28[g=="0_none"])/sum(g=="0_none")
  n90 <- 100*sum(d$d90[g=="0_none"])/sum(g=="0_none")
  cat(sprintf("  %-18s  %5d     %2d(%4.1f)   %2d(%4.1f)   %2d(%4.1f)  | %6.1f%%    %6.1f%%\n",
              allvars[[v]], nf, eh,100*eh/nf, f28,100*f28/nf, f90,100*f90/nf, n28, n90))
}
cat("\n读法：若四个诊断的 future 组死亡都远低于 none（甚至为 0），说明'强保护'是时间倒置\n",
    "与编码结构的产物，不是焦虑的特异效应；据此把焦虑的 future 假保护定性为方法学假象。\n")
