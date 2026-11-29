# ================================================================
# 05 调整后的主分析：仅 prior vs none（基线 prognostic contrast）
# ---------------------------------------------------------------
# 这是全篇"干净的对比"：
#   prior = 入科前（t0 之前）已确诊焦虑，是 t0 时刻已存在的基线标记；
#   none  = 全程无焦虑。
#   future / index_only 受时间错配污染，本步一律不纳入。
#
# 估计目标：焦虑"既往确诊"这一 t0 基线标记与短期死亡的【调整关联】，
#   用于预后描述，不是治疗效应（焦虑诊断不可干预，故不写 ITT/PP）。
#
# 三个模型并列：
#   (1) 粗 logistic（glm，仅暴露）
#   (2) 调整 logistic（glm，暴露 + 8 个基线协变量）
#   (3) Firth 惩罚 logistic（logistf，同一套协变量）
#       —— 暴露组事件少（prior 组 d28 约 37 例），Firth 用 Jeffreys
#          先验减小小样本偏差、对（准）分离给出有限估计；与普通 glm
#          并列，看结论是否稳健。
#
# 协变量只放 t0 已知、且不是暴露下游的基线因素：
#   age / sex / race / emergency(入科急缓) / apsiii(急性严重度) /
#   charlson(慢性合并症) / mets_brain(脑转移) / sepsis3(脓毒症)
# 不放 inv_vent_24h、dnr_dni_24h、rrt_24h：这些是入科后治疗/医嘱，
#   可能是焦虑的下游或中介，调整会引入过度调整/collider 偏倚。
# ================================================================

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

# ---- 1. 分析子集：仅 none + prior ----
s <- droplevels(subset(d, axgrp %in% c("0_none","1_prior")))
s$prior <- as.integer(s$axgrp=="1_prior")

# ---- 2. 协变量整理（全部基线、零缺失）----
s$age10 <- s$age/10
s$male  <- as.integer(s$sex=="M")
s$race3 <- ifelse(s$race_cat=="White","White",
                  ifelse(s$race_cat=="Black","Black","Other"))
s$race3 <- relevel(factor(s$race3), ref="White")
em_set  <- c("EW EMER.","DIRECT EMER.","URGENT")
s$emergency <- as.integer(s$admission_type %in% em_set)
s$aps10   <- s$apsiii/10
s$cci3    <- s$charlson/3
s$mets_brain <- as.integer(s$mets_brain)
s$sepsis3    <- as.integer(s$sepsis3)

covs <- "age10 + male + race3 + emergency + aps10 + cci3 + mets_brain + sepsis3"

# ---- 3. 缺失与 EPV 自检 ----
cov_vars <- c("age10","male","race3","emergency","aps10","cci3","mets_brain","sepsis3")
cat("分析人群：", qlabel, "  prior+none n =", nrow(s),
    "（none", sum(s$prior==0), " prior", sum(s$prior==1), "）\n")
cat("协变量缺失数（应全为 0）：\n")
print(sapply(s[cov_vars], function(x) sum(is.na(x))))
# 模型参数数：截距+暴露+连续6个(age,male,emerg,aps,cci,mets,sepsis 实际7个)+race2
# 逐模型数自由度更准确，这里先粗估
cat("\n")

# ---- 4. 基线特征表（prior vs none，不做 p 值，符合 STROBE）----
cat("================ 基线特征（prior vs none）================\n")
pct <- function(x) sprintf("%.1f%%", 100*mean(x,na.rm=TRUE))
baseline <- function(v, nice, type){
  g0 <- s[[v]][s$prior==0]; g1 <- s[[v]][s$prior==1]
  if (type=="cont"){
    line <- sprintf("%-12s none %.0f[%.0f-%.0f] | prior %.0f[%.0f-%.0f]", nice,
      median(g0,na.rm=T),quantile(g0,.25,na.rm=T),quantile(g0,.75,na.rm=T),
      median(g1,na.rm=T),quantile(g1,.25,na.rm=T),quantile(g1,.75,na.rm=T))
  } else {
    line <- sprintf("%-12s none %d(%s) | prior %d(%s)", nice,
      sum(g0==1,na.rm=T), pct(g0), sum(g1==1,na.rm=T), pct(g1))
  }
  cat(line,"\n")
}
baseline("age","年龄(岁)","cont"); baseline("apsiii","APACHE III","cont")
baseline("charlson","Charlson","cont")
baseline("male","男性","bin"); baseline("emergency","急诊/紧急入科","bin")
baseline("mets_brain","脑转移","bin"); baseline("sepsis3","脓毒症","bin")
cat("种族：none ", paste(names(table(s$race3[s$prior==0])), as.integer(table(s$race3[s$prior==0])), collapse=" / "),
    " | prior ", paste(names(table(s$race3[s$prior==1])), as.integer(table(s$race3[s$prior==1])), collapse=" / "), "\n")

# ---- 5. 单结局建模函数 ----
or_line <- function(est, lo, hi) sprintf("%.2f（95%%CI %.2f–%.2f）", est, lo, hi)

run_one <- function(y, label){
  s$y <- s[[y]]
  f0 <- as.formula("y ~ prior")
  f1 <- as.formula(paste("y ~ prior +", covs))

  n_ev <- sum(s$y); n_ev1 <- sum(s$y[s$prior==1]); n_ev0 <- sum(s$y[s$prior==0])
  g0 <- glm(f0, family=binomial, data=s)
  g1 <- glm(f1, family=binomial, data=s)
  library(logistf); ff <- logistf(f1, data=s)

  npar <- length(coef(g1))
  cat("\n================", label, " ================\n")
  cat(sprintf("事件：总 %d，none %d，prior %d；模型参数 %d，总事件 EPV=%.1f（暴露组事件=%d）\n",
      n_ev, n_ev0, n_ev1, npar, n_ev/npar, n_ev1))

  # 粗 OR
  c0 <- coef(summary(g0))["prior",]
  ci0 <- exp(confint(g0)["prior",])
  cat("粗 OR（glm）        ：", or_line(exp(c0[1]), ci0[1], ci0[2]), "\n")
  # 调整 OR（glm，profile-likelihood CI）
  ci1 <- exp(confint(g1)["prior",])
  cat("调整 OR（glm）      ：", or_line(exp(coef(g1)["prior"]), ci1[1], ci1[2]), "\n")
  # Firth
  k <- which(names(coef(ff))=="prior")
  cat("调整 OR（Firth）    ：", or_line(exp(coef(ff)[k]), exp(ff$ci.lower[k]), exp(ff$ci.upper[k])), "\n")

  # 粗风险差（百分点）
  p1 <- mean(s$y[s$prior==1]); p0 <- mean(s$y[s$prior==0])
  cat(sprintf("粗风险差 RD         ：%+.1f 个百分点（prior %.1f%% - none %.1f%%）\n",
      100*(p1-p0), 100*p1, 100*p0))

  # 调整 RD（边际标准化：全员 prior=1 的预测均值 − 全员 prior=0 的预测均值）
  d1 <- s; d1$prior <- 1; d0 <- s; d0$prior <- 0
  mp1 <- mean(predict(g1, d1, type="response"))
  mp0 <- mean(predict(g1, d0, type="response"))
  rd_adj <- mp1 - mp0
  # bootstrap 给 RD 的 95%CI（只对 glm，B=500，设种子）
  set.seed(20261024); B <- 500
  rd_b <- replicate(B, {
    ix <- sample(seq_len(nrow(s)), nrow(s), replace=TRUE)
    bb <- tryCatch(suppressWarnings(glm(f1, family=binomial, data=s[ix,])),
                   error=function(e) NULL)
    if (is.null(bb)) return(NA_real_)
    mean(predict(bb, d1, type="response")) - mean(predict(bb, d0, type="response"))
  })
  rdq <- quantile(rd_b, c(.025,.975), na.rm=TRUE)
  cat(sprintf("调整 RD（边际标准化）：%+.1f 个百分点（bootstrap 95%%CI %+.1f ～ %+.1f）\n",
      100*rd_adj, 100*rdq[1], 100*rdq[2]))

  # 完整系数表（glm 与 Firth 并排，供论文填数）
  cat("\n-- 各协变量调整 OR（glm / Firth）--\n")
  nm <- names(coef(g1))
  for (vv in nm){
    a <- exp(coef(g1)[vv]); cia <- exp(confint(g1)[vv,])
    kk <- which(names(coef(ff))==vv)
    b <- exp(coef(ff)[kk]); cib <- exp(c(ff$ci.lower[kk], ff$ci.upper[kk]))
    cat(sprintf("  %-12s glm %.2f(%.2f-%.2f) | Firth %.2f(%.2f-%.2f)\n",
        vv, a, cia[1], cia[2], b, cib[1], cib[2]))
  }
  invisible(list(g0=g0,g1=g1,ff=ff,rd_adj=rd_adj,rdq=rdq))
}

r28 <- run_one("d28", "28 天死亡（prior vs none）")
r90 <- run_one("d90", "90 天死亡（prior vs none）")

cat("\n读法：若调整 OR 与 Firth OR 都在 1 附近、95%CI 跨 1，应表述为\n",
    "“未发现既往焦虑确诊与死亡的稳健独立关联；CI 不排除轻至中度危害”，\n",
    "并与 02 把握度（最小可检测 OR）对照，说明是“证据不足”而非“证明无害”。\n", sep="")
