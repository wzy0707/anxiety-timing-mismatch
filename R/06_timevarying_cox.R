# ================================================================
# 06 正确方法：时变 Cox（time-varying Cox）+ landmark + 零事件精确 CI
# ----------------------------------------------------------------
# 这是全篇"正确方法"的核心，对照 Shintani 双部分里的 Part I 真实病例：
#   把焦虑诊断当成【时变暴露】，正确分配人时——
#     诊断之前的人时计为"未暴露"，诊断之后才计为"暴露"。
#   这样 future（入科后才诊断）的幸存者不再被错误地从 t0 就记为暴露，
#   永生时间偏倚被自动消除。
#
# 诊断时间口径（重要，因 ICD 码是住院级、无具体日期）：
#   用"首次含焦虑诊断的那次住院的入院时间 first_ax_admit"作代理，
#   相对 ICU 入科 idx_intime 得到 t_dx（天）：
#     prior      : t_dx<0  （入院前已确诊）           -> t0 起即暴露
#     index_only : t_dx≈0 （诊断在 index 住院，入院   -> t0 起即暴露
#                           通常早于 ICU 入科数小时）
#     future     : t_dx>0 （未来住院才诊断）          -> [0,t_dx)未暴露、
#                                                          [t_dx,...]暴露
#     none       : 无诊断                            -> 全程未暴露
#   future 若在观察窗内根本没诊断（t_dx 超过窗），整窗都计未暴露。
#
# 本脚本同时给：
#   (1) 错误的时间固定 Cox（ever / future 从 t0 即暴露）——复现假保护；
#   (2) 正确的时变 Cox（长表，未调整 + 8 协变量调整）；
#   (3) landmark 分析（第 7 天，第 28 天）作稳健性，仅用当日可知信息；
#   (4) future 组院内零死亡的 Clopper–Pearson 精确二项 CI（不做 Haldane
#       0.5 校正；零事件属结构性零/完全分离）。
# ================================================================
suppressMessages(library(survival))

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
} else qlabel <- "全队列（1356）【未含 adv_timed，仅参考】"
cat("分析人群：", qlabel, " 实际 n =", nrow(d), "\n\n")

# ---- 0. 时间解析：诊断相对时间 t_dx、死亡相对时间 t_dod（天）----
pt   <- as.POSIXct(d$idx_intime, tz="UTC")
ax   <- as.POSIXct(d$first_ax_admit, tz="UTC")
dodp <- as.POSIXct(d$dod, tz="UTC")
d$t_dx  <- as.numeric(difftime(ax,   pt, units="days"))
d$t_dod <- as.numeric(difftime(dodp, pt, units="days"))

# ---- 协变量（与 05 完全一致，全部 t0 已知、零缺失）----
d$age10 <- d$age/10
d$male  <- as.integer(d$sex=="M")
d$race3 <- ifelse(d$race_cat=="White","White",
                  ifelse(d$race_cat=="Black","Black","Other"))
d$race3 <- relevel(factor(d$race3), ref="White")
em_set  <- c("EW EMER.","DIRECT EMER.","URGENT")
d$emergency <- as.integer(d$admission_type %in% em_set)
d$aps10      <- d$apsiii/10
d$cci3       <- d$charlson/3
d$mets_brain <- as.integer(d$mets_brain)
d$sepsis3    <- as.integer(d$sepsis3)
covs <- "age10 + male + race3 + emergency + aps10 + cci3 + mets_brain + sepsis3"

# 数据核查：follow_days=0（入科当天结束）的例数，给 0.01 天避免 Cox 零长度
cat("随访时间为 0 的例数（按 0.01 天处理）：", sum(d$follow_days<=0, na.rm=TRUE), "\n")

# ---- 宽表：每个 horizon 设生存时间 T 与事件 event ----
# 死亡者 T=死亡日（=follow_days）；存活者 T=min(follow_days, 窗)；
# 随访不足窗且未死者在 follow_days 处正确删失（比 logistic 一律当存活更准确）。
make_wide <- function(H) {
  w <- d
  w$T <- pmax(pmin(w$follow_days, H), 0.01)
  w$event <- as.integer(w[[paste0("d",H)]])
  w$ever <- as.integer(w$axgrp!="0_none")          # 错误：只要有诊断就算
  w
}

# ---- 长表：把 [0,T] 按诊断时间 t_dx 切成暴露/未暴露两段 ----
build_long <- function(w) {
  rows <- vector("list", nrow(w))
  for (i in seq_len(nrow(w))) {
    r <- w[i,]; T <- r$T; ev <- r$event; td <- r$t_dx
    base <- data.frame(subject_id=r$subject_id, age10=r$age10, male=r$male,
                       race3=r$race3, emergency=r$emergency, aps10=r$aps10,
                       cci3=r$cci3, mets_brain=r$mets_brain, sepsis3=r$sepsis3)
    if (!is.na(td) && td > 0 && td < T) {
      # 窗内由未暴露转暴露：两段；窗内死亡必在诊断后（td<t_dod），事件放第二段
      a <- cbind(data.frame(t0=0,    t1=td, ex=0, event=0), base)
      b <- cbind(data.frame(t0=td,   t1=T,  ex=1, event=ev), base)
      rows[[i]] <- rbind(a,b)
    } else {
      ex <- as.integer(!is.na(td) && td <= 0)        # prior/index：t0 即暴露
      rows[[i]] <- cbind(data.frame(t0=0, t1=T, ex=ex, event=ev), base)
    }
  }
  L <- do.call(rbind, rows)
  L$race3 <- factor(L$race3, levels=c("White","Black","Other"))
  L
}

# ---- 输出 HR 的小工具 ----
hr_line <- function(fit, var, label) {
  s <- summary(fit)$conf.int
  k <- which(rownames(s)==var)
  p <- summary(fit)$coefficients[k, "Pr(>|z|)"]
  cat(sprintf("  %-34s HR %.2f（95%%CI %.2f–%.2f） p=%.3f\n",
              label, s[k,1], s[k,3], s[k,4], p))
}

# ================= 逐结局：28 天 / 90 天 =================
for (H in c(28,90)) {
  w <- make_wide(H); L <- build_long(w)
  cat("\n================", H, "天死亡 ================\n")
  cat("总事件", sum(w$event), "；长表行数", nrow(L),
      "（额外", nrow(L)-nrow(w), "条由 future 窗内诊断产生）\n")

  # (1) 错误的时间固定 Cox
  cat("【错误·时间固定】\n")
  fxf <- coxph(Surv(T,event) ~ ever, data=w,
               subset=axgrp %in% c("0_none","3_future"), ties="efron")
  hr_line(fxf, "ever", "future vs none（极端，时间倒置）")
  fe1 <- coxph(Surv(T,event) ~ ever, data=w, ties="efron")
  hr_line(fe1, "ever", "ever vs none（时间固定，粗）")
  fe2 <- coxph(as.formula(paste("Surv(T,event) ~ ever +", covs)), data=w, ties="efron")
  hr_line(fe2, "ever", "ever vs none（时间固定，调整）")

  # (2) 正确的时变 Cox
  cat("【正确·时变 Cox】\n")
  tv1 <- coxph(Surv(t0,t1,event) ~ ex, data=L, ties="efron")
  hr_line(tv1, "ex", "时变暴露（粗）")
  tv2 <- coxph(as.formula(paste("Surv(t0,t1,event) ~ ex +", covs)),
               data=L, ties="efron")
  hr_line(tv2, "ex", "时变暴露（调整）")
  # 敏感性：排除 index_only（其诊断时间以入院时间代理、近似 t0），
  # 只保留 prior（t0 前确诊）、none（无诊断）与 future（窗内干净切换）。
  Ls <- build_long(w[w$axgrp!="2_index_only", ])
  tvs <- coxph(as.formula(paste("Surv(t0,t1,event) ~ ex +", covs)),
               data=Ls, ties="efron")
  hr_line(tvs, "ex", "时变（排除 index_only，敏感性）")

  # 比例风险假设检验（调整时变模型）
  zp <- cox.zph(tv2)
  gx <- zp$table["ex", "p"]
  cat(sprintf("  比例风险（PH）检验：ex 项 p=%.3f（>0.05 表示未见违反 PH）\n", gx))
}

# ================= landmark 分析（仅用当日可知信息）=================
# 第 7 天：future 最早诊断在第 8 天，故第 7 天时所有 future 仍为未暴露，
# 天然只由"当日已知"决定暴露状态；丢弃 7 天内死亡者。
landmark <- function(Lday, H) {
  w <- make_wide(H)
  wl <- w[w$follow_days >= Lday & !is.na(w$follow_days), ]
  wl$lex <- as.integer(!is.na(wl$t_dx) & wl$t_dx <= Lday)
  wl$lT  <- pmax(wl$T - Lday, 0.01)
  cat(sprintf("\n-- landmark 第 %d 天（看 %d 天死亡；纳入 %d 人，第 %d 天时 future 已诊断 %d 人）--\n",
              Lday, H, nrow(wl), Lday,
              sum(wl$axgrp=="3_future" & !is.na(wl$t_dx) & wl$t_dx<=Lday)))
  f1 <- coxph(Surv(lT,event) ~ lex, data=wl, ties="efron")
  hr_line(f1, "lex", sprintf("landmark 已诊断（粗）"))
  f2 <- coxph(as.formula(paste("Surv(lT,event) ~ lex +", covs)), data=wl, ties="efron")
  hr_line(f2, "lex", sprintf("landmark 已诊断（调整）"))
}
cat("\n================ landmark（稳健性）================")
landmark(7, 28)
landmark(7, 90)
landmark(28, 90)

# ================= 零事件 Clopper–Pearson 精确 CI =================
# 零事件是结构性零（future 必须先活过 index 住院/先活到诊断），不做 0.5 校正。
cp <- function(x, n, label) {
  if (n==0) { cat(sprintf("  %-30s n=0，无法估计\n", label)); return(invisible()) }
  bt <- binom.test(x, n)
  cat(sprintf("  %-30s %d/%d = %5.1f%%   95%%CI %.1f–%.1f%%\n",
              label, x, n, 100*x/n, 100*bt$conf[1], 100*bt$conf[2]))
}
cat("\n================ future 组死亡率的精确二项 95%CI（焦虑）================\n")
fu <- d[d$axgrp=="3_future",]
cat("future 组 n =", nrow(fu), "（必须先活过 index 住院、之后再入院诊断）\n")
cp(sum(fu$death_inhosp), nrow(fu), "院内死亡")
cp(sum(fu$d28), nrow(fu), "28 天死亡")
cp(sum(fu$d90), nrow(fu), "90 天死亡")
# 三个良性病 future 组院内零事件（04 留待此处给精确 CI）
for (v in c("cata_grp","oa_grp","bph_grp")) {
  if (v %in% names(d)) {
    g <- d[d[[v]]=="3_future",]
    nm <- switch(v, cata_grp="白内障", oa_grp="骨关节炎", bph_grp="良性前列腺增生")
    cp(sum(g$death_inhosp), nrow(g), paste0(nm," future 院内死亡"))
    cp(sum(g$d28), nrow(g), paste0(nm," future 28 天死亡"))
  }
}

cat("\n读法：\n",
    "  时间固定 Cox 把 future 从 t0 就算暴露，HR 远小于 1（假保护），调整协变量也修不掉；\n",
    "  时变 Cox 把诊断前人时计为未暴露，HR 回到中性至轻度危害（与 05 prior 调整 OR 方向一致），\n",
    "  证明假保护是错误人时分配的产物。landmark 只用当日信息、结论同向。\n",
    "  future 院内零死亡是结构性零（幸存者才能在未来被诊断），精确 CI 上限即为其人群死亡率上限。\n")
