# ============================================================
# 01 环境准备 + 读入数据 + 核对
# 课题：焦虑诊断时间错配对 IV 期肺癌 ICU 患者短期死亡关联（MIMIC-IV v3.0）
# ------------------------------------------------------------
# 使用前（只需做一次）：
#   在 RStudio 中 File > New Project > Existing Directory，
#   选择你存放 analysis_cohort.csv 的文件夹；把本脚本也放进该文件夹。
#   然后打开本脚本，点右上角 Source 运行（或逐行 Ctrl+Enter）。
# ============================================================

# ---- 1. 自动安装并加载需要的包（已装会自动跳过）----
# 核心包：本步读数据、核数字必需
core <- c("survival", "MASS")
inst <- function(p) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, repos = "https://cloud.r-project.org")
}
for (p in core) { inst(p); suppressPackageStartupMessages(library(p, character.only = TRUE)) }

# logistf（Firth 校正）要到后面调整模型才用；这一步若装不上也不影响读数据
if (!requireNamespace("logistf", quietly = TRUE)) {
  try(install.packages("logistf", repos = "https://cloud.r-project.org"), silent = TRUE)
}
if (requireNamespace("logistf", quietly = TRUE)) {
  suppressPackageStartupMessages(library(logistf))
  cat("logistf 已就绪（后续 Firth 校正会用到）。\n\n")
} else {
  cat("提示：logistf 暂未装好，不影响本步读数；到 Firth 校正那一步前我会带你单独装好。\n\n")
}

# ---- 2. 自动定位数据文件（不依赖工作目录）并读入 CSV ----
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
cat("数据文件：", DATA_FILE, "\n输出目录：", OUT_DIR, "\n\n")
# 注意：pgAdmin 导出 CSV 时会把数据库 NULL 写成字面字母 "NULL"。
# R 默认只把 "NA" 当缺失，若不声明，含 "NULL" 的数值列会被误读成文本，模型会出错。
# 因此这里显式把 "NULL"、空字符串都按缺失处理。
d <- read.csv(DATA_FILE, stringsAsFactors = FALSE, check.names = FALSE,
              na.strings = c("NA", "NULL", ""))
cat("读入完成：n =", nrow(d), " 列 =", ncol(d), "\n\n")

# ---- 3. 因子化，固定四分类顺序 ----
lev4 <- c("0_none", "1_prior", "2_index_only", "3_future")
for (cc in c("axgrp", "axgrp_narrow", "cata_grp", "oa_grp", "bph_grp"))
  d[[cc]] <- factor(d[[cc]], levels = lev4)

# ---- 4. 核对（与数据库结果逐项对照）----
cat("================ 核对开始 ================\n")
cat("维度（应为 1356 行；加时序标志后为 71 列）：", nrow(d), "x", ncol(d), "\n\n")

cat("--- 焦虑宽口径四分类（应 1020/113/136/87）---\n")
print(table(d$axgrp)); cat("\n")
cat("--- 焦虑窄口径（应 1023/111/134/88）---\n")
print(table(d$axgrp_narrow)); cat("\n")
cat("--- 白内障分组（none 应 1339）---\n")
print(table(d$cata_grp)); cat("\n")
cat("--- 骨关节炎分组（none 应 1223）---\n")
print(table(d$oa_grp)); cat("\n")
cat("--- 良性前列腺增生分组（none 应 1189）---\n")
print(table(d$bph_grp)); cat("\n")

cat("--- 结局合计（应 d28=376 d90=564 院内=253 完整90=1222）---\n")
print(c(d28 = sum(d$d28), d90 = sum(d$d90),
        death_inhosp = sum(d$death_inhosp),
        complete_follow90 = sum(d$complete_follow90)))
cat("\n")

cat("--- 时序一致标志（应 一致1096 / 排除260）---\n")
if ("adv_timed" %in% names(d)) {
  print(c(n_consistent = sum(d$adv_timed == 1, na.rm = TRUE),
          n_excluded   = sum(d$adv_timed == 0, na.rm = TRUE)))
} else {
  cat("（CSV 里还没有 adv_timed 列：请先用更新后的 13 脚本重跑并重新导出 CSV。）\n")
}
cat("\n")

cat("--- 关键变量缺失数（生命体征个位数，weight_clean 约 46）---\n")
miss <- c(gcs_min = sum(is.na(d$gcs_min)),
          heart_rate_mean = sum(is.na(d$heart_rate_mean)),
          mbp_mean = sum(is.na(d$mbp_mean)),
          resp_rate_mean = sum(is.na(d$resp_rate_mean)),
          temp_mean = sum(is.na(d$temp_mean)),
          spo2_mean = sum(is.na(d$spo2_mean)),
          weight_clean = sum(is.na(d$weight_clean)))
print(miss); cat("\n")

cat("================ 核对结束 ================\n")
cat("若以上数字与数据库一致，说明数据读对了，请把本窗口全部输出发我。\n")

# 保存清洗好的对象，供后续脚本直接读取
saveRDS(d, file.path(OUT_DIR, "cohort_clean.rds"))
cat("已保存 cohort_clean.rds\n")
