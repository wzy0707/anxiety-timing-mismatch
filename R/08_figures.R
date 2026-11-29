# =============================================================================
# 08_figures.R
# Publication figures for the Shintani-style time-mismatch study
#   Fig 1: false-protection heatmap (plasmode grid, true HR = 1)
#   Fig 2: real-cohort ladder of naive OR estimates (point + 95% CI)
#
# 运行：在 RStudio 打开本脚本，点 Source；或 setwd 到项目根目录后 source(...)
# 依赖：ggplot2（首次运行若缺会自动安装）
# 输入：sim_results_grid.csv（由 07_plasmode_simulation.R 在项目根目录生成）
# 输出（写入项目根目录）：
#   fig1_false_protection_heatmap.png / .pdf
#   fig2_real_cohort_ladder.png       / .pdf
# 图中文字统一英文，匹配 BMC Medical Research Methodology 投稿与图注规范。
# =============================================================================

## ---- 0. 依赖 ----------------------------------------------------------------
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}
library(ggplot2)

# 投稿版默认无图内标题（图注放在正文）；需要带标题预览时把这里改成 TRUE
SHOW_TITLE <- FALSE

## ---- 自动定位项目根（不依赖工作目录）----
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

## ---- Fig 1. false-protection heatmap (true HR = 1) --------------------------
grid_file <- file.path(OUT_DIR, "sim_results_grid.csv")
if (!file.exists(grid_file)) {
  stop(sprintf(paste0("找不到 sim_results_grid.csv（应位于：%s）。\n",
      "  该文件只有脚本 07 在 full 模式下才会生成：请把 07 顶部 RUN_MODE 改为 \"full\" 后重跑，\n",
      "  或用命令行 Rscript 07_plasmode_simulation.R --args full，然后再运行本脚本。"),
      grid_file))
}
grid <- read.csv(grid_file, stringsAsFactors = FALSE)
h0   <- grid[grid$trueHR == 1, ]
h0$protect_pct <- h0$sig_protect * 100
h0$med_dx  <- factor(h0$med_dx, levels = c(14, 7, 3))           # 14 d on top
h0$p_late  <- factor(h0$p_late, levels = c(0.1, 0.2, 0.3),
                     labels = c("10%", "20%", "30%"))
h0$method  <- factor(h0$method,
                     levels = c("future-fixed", "ever-fixed", "time-varying"),
                     labels = c("Future-fixed (time-reversed)",
                                "Ever-fixed",
                                "Time-varying (correct)"))

fig1 <- ggplot(h0, aes(x = p_late, y = med_dx, fill = protect_pct)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.0f", protect_pct)), size = 3.4) +
  scale_fill_gradient(low = "#ffffff", high = "#b30000",
                      limits = c(0, 100), name = "False protection (%)") +
  facet_wrap(~ method, nrow = 1) +
  labs(x = "Proportion with delayed diagnosis",
       y = "Median diagnostic delay (days)",
       title = if (SHOW_TITLE) "False protective associations under a true HR = 1 (1000 simulated trials per scenario)" else NULL,
       subtitle = if (SHOW_TITLE) "Cell value = percentage of trials producing a significant protective estimate" else NULL) +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "#f2f2f2", color = NA),
        panel.grid = element_blank(),
        plot.title = element_text(size = 10.5),
        plot.subtitle = element_text(size = 9, face = "italic"))

ggsave(file.path(FIG_DIR, "fig1_false_protection_heatmap.png"), fig1,
       width = 9.5, height = 3.6, dpi = 600)
ggsave(file.path(FIG_DIR, "fig1_false_protection_heatmap.pdf"), fig1,
       width = 9.5, height = 3.6, device = cairo_pdf)

## ---- Fig 2. real-cohort ladder (point + 95% CI) -----------------------------
# Numbers taken from script 03 (Table 3): OR vs none, 28-day and 90-day death.
ord <- c("Future vs none", "Ever vs none",
         "Excluding future (index codes kept)", "Prior only vs none")
ladder <- data.frame(
  grp  = ord,
  or28 = c(0.09, 0.93, 1.22, 1.24),
  lo28 = c(0.02, 0.69, 0.89, 0.80),
  hi28 = c(0.36, 1.25, 1.66, 1.93),
  or90 = c(0.15, 0.93, 1.26, 1.35),
  lo90 = c(0.06, 0.70, 0.93, 0.87),
  hi90 = c(0.36, 1.23, 1.71, 2.08),
  stringsAsFactors = FALSE)

long <- rbind(
  data.frame(grp = ladder$grp, or = ladder$or28, lo = ladder$lo28,
             hi = ladder$hi28, horizon = "28-day mortality",
             stringsAsFactors = FALSE),
  data.frame(grp = ladder$grp, or = ladder$or90, lo = ladder$lo90,
             hi = ladder$hi90, horizon = "90-day mortality",
             stringsAsFactors = FALSE))
long$grp <- factor(long$grp, levels = rev(ord))    # Future on top
long$horizon <- factor(long$horizon,
                       levels = c("28-day mortality", "90-day mortality"))

fig2 <- ggplot(long, aes(x = or, y = grp, color = horizon, shape = horizon,
                         xmin = lo, xmax = hi)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbar(orientation = "y", height = 0.15,
                position = position_dodge(width = 0.5), linewidth = 0.7) +
  geom_point(size = 2.4, position = position_dodge(width = 0.5)) +
  scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 2),
                labels = c("0.1", "0.2", "0.5", "1", "2")) +
  scale_color_manual(values = c("28-day mortality" = "#4575b4",
                                "90-day mortality" = "#d73027")) +
  scale_shape_manual(values = c("28-day mortality" = 16,   # 圆
                                "90-day mortality" = 15)) +  # 方，色盲友好
  labs(x = "Odds ratio (95% CI, log scale)", y = NULL,
       title = if (SHOW_TITLE) "Real-cohort ladder: from time-reversed to baseline analysis" else NULL,
       color = NULL, shape = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top",
        panel.grid.minor = element_blank(),
        plot.title = element_text(size = 10.5))

ggsave(file.path(FIG_DIR, "fig2_real_cohort_ladder.png"), fig2,
       width = 8.5, height = 4.2, dpi = 600)
ggsave(file.path(FIG_DIR, "fig2_real_cohort_ladder.pdf"), fig2,
       width = 8.5, height = 4.2, device = cairo_pdf)

cat("Figures saved to the project root:\n",
    "  fig1_false_protection_heatmap.png / .pdf\n",
    "  fig2_real_cohort_ladder.png       / .pdf\n", sep = "")
