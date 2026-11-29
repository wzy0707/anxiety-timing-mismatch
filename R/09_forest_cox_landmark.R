# ============================================================
# 09_forest_cox_landmark.R
# 图 2：错误时间固定 Cox vs 正确时变 Cox / landmark 的 forest plot
# 数字与论文 表 5 完全一致（06_timevarying_cox.R 输出，时序一致队列 n=1096）。
# 颜色 + 形状双重编码（色盲友好）：
#   红/圆 = 时间固定（错误，偏倚）；蓝/方 = 时变 Cox（正确）；绿/三角 = landmark（正确·稳健）
# 仅依赖 ggplot2。输出 png（600 dpi）+ pdf 到项目根目录。
# 用法：打开 09_forest_cox_landmark.R 全部 Run；或 source(完整路径)。
# ============================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}
library(ggplot2)

# 投稿版默认无图内标题（图注放在正文）；需要带标题预览时把这里改成 TRUE
SHOW_TITLE <- FALSE

# ---- 自动定位项目根（不依赖工作目录）----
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

# ---- 1. 表 5 全部点估计（HR、95%CI）。ep = 结局；lab = 方法行 ----
d <- data.frame(
  lab = c(
    rep("Future-fixed (time-reversed)", 2),
    rep("Ever-fixed (crude)", 2),
    rep("Ever-fixed (adjusted)", 2),
    rep("Time-varying Cox (crude)", 2),
    rep("Time-varying Cox (adjusted)", 2),
    rep("Time-varying, excl. index_only", 2),
    rep("Landmark day 7 (adjusted)", 2),
    rep("Landmark day 28 (adjusted)", 2)
  ),
  ep = rep(c("90-day mortality", "28-day mortality"), 8),
  hr = c(
    0.17, 0.09,          # future-fixed
    0.87, 0.89,          # ever crude
    0.96, 1.00,          # ever adjusted
    1.22, 1.22,          # time-varying crude
    1.33, 1.35,          # time-varying adjusted
    1.37, 1.40,          # time-varying excluding index_only
    1.24, 1.22,          # landmark day 7 adjusted（90 天仅 606 人）
    1.33, NA_real_       # landmark day 28 仅 90 天
  ),
  lo = c(
    0.08, 0.02,
    0.71, 0.71,
    0.78, 0.78,
    1.00, 0.96,
    1.08, 1.05,
    1.04, 0.99,
    0.96, 0.86,
    0.92, NA_real_
  ),
  hi = c(
    0.38, 0.38,
    1.07, 1.14,
    1.18, 1.28,
    1.49, 1.56,
    1.63, 1.73,
    1.82, 1.98,
    1.60, 1.73,
    1.92, NA_real_
  ),
  grp = c(
    rep("Time-fixed (biased)", 6),
    rep("Time-varying (correct)", 6),
    rep("Landmark (correct)", 4)
  ),
  stringsAsFactors = FALSE
)

# ---- 2. 因子顺序：y 自上而下 = future -> ever -> time-varying -> landmark ----
ylev <- c("Future-fixed (time-reversed)",
          "Ever-fixed (crude)",
          "Ever-fixed (adjusted)",
          "Time-varying Cox (crude)",
          "Time-varying Cox (adjusted)",
          "Time-varying, excl. index_only",
          "Landmark day 7 (adjusted)",
          "Landmark day 28 (adjusted)")
d$lab <- factor(d$lab, levels = rev(ylev))
d$ep  <- factor(d$ep, levels = c("90-day mortality", "28-day mortality"))
d$grp <- factor(d$grp, levels = c("Time-fixed (biased)",
                                  "Time-varying (correct)",
                                  "Landmark (correct)"))

col_grp <- c("Time-fixed (biased)"    = "#d73027",
             "Time-varying (correct)" = "#2c7fb8",
             "Landmark (correct)"     = "#1a9850")
shp_grp <- c("Time-fixed (biased)"    = 16,   # 圆
             "Time-varying (correct)" = 15,   # 方
             "Landmark (correct)"     = 17)   # 三角

# ---- 3. 绘图 ----
p <- ggplot(d, aes(x = hr, y = lab, color = grp, shape = grp,
                   xmin = lo, xmax = hi)) +
  # 左保护 / 右危害的极淡底色，强化“错误全在左、正确全在右”
  annotate("rect", xmin = 0.015, xmax = 1, ymin = -Inf, ymax = Inf,
           fill = "#d73027", alpha = 0.05) +
  annotate("rect", xmin = 1, xmax = 2.6, ymin = -Inf, ymax = Inf,
           fill = "#2c7fb8", alpha = 0.05) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey35", linewidth = 0.5) +
  geom_errorbar(orientation = "y", height = 0.18, linewidth = 0.8) +
  geom_point(size = 2.8) +
  # 错误 / 时变 / landmark 三组之间的分隔线
  geom_hline(yintercept = c(6.5, 2.5), color = "grey85", linewidth = 0.4) +
  facet_wrap(~ ep, nrow = 1) +
  scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 1.5, 2),
                labels = c("0.1", "0.2", "0.5", "1", "1.5", "2")) +
  scale_color_manual(values = col_grp) +
  scale_shape_manual(values = shp_grp) +
  labs(x = "Hazard ratio (95% CI, log scale; left of 1 = protective, right = harmful)",
       y = NULL,
       title = if (SHOW_TITLE) "Time-fixed bias versus time-varying / landmark estimates" else NULL,
       color = NULL, shape = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(color = "grey92"),
        plot.title = element_text(size = 11, hjust = 0.5),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom",
        legend.box = "vertical")

print(p)

# ---- 4. 保存（png + pdf）到项目根目录 ----
ggsave(file.path(FIG_DIR, "fig_cox_landmark_forest.png"), p, width = 9.2, height = 6.2, dpi = 600)
ggsave(file.path(FIG_DIR, "fig_cox_landmark_forest.pdf"), p, width = 9.2, height = 6.2, device = cairo_pdf)
cat("Figures saved to the project root:\n",
    " fig_cox_landmark_forest.png / .pdf\n")
