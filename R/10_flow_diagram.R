# ============================================================
# 10_flow_diagram.R
# 队列筛选 / 纳入流程图（CONSORT 风格，全英文，规整网格排版）
# 数字来自分析队列（analysis_cohort.csv）与 06 脚本，全部已核实。
# 仅依赖 ggplot2；输出 png（600 dpi）+ 矢量 pdf 到 figures 目录。
# 用法：打开 10_flow_diagram.R 全部 Run；或 source(完整路径)。
# ============================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}
library(ggplot2)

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

# 是否在图内显示标题。投稿版默认 FALSE（图注放在正文）；需要屏幕预览可改 TRUE。
SHOW_TITLE <- FALSE

# ===========================================================================
# 1. 框定义：x0,x1,y0,y1（统一对齐、框高按文字行数给足，绝不溢出）
#    画布坐标 x: 0–12，y: 0–12
# ===========================================================================
boxes <- data.frame(
  id = c("cohort","excluded","primary","none","prior","indexonly","future",
         "tv","exclidx","logistic","landmark"),
  x0 = c(2.6, 0.3, 5.6, 0.3, 3.25, 6.2, 9.15,  0.3, 6.2, 0.3, 6.2),
  x1 = c(9.4, 4.6, 11.7, 2.85, 5.8, 8.75, 11.7,  5.8, 11.7, 5.8, 11.7),
  y0 = c(10.5, 8.5, 8.7, 6.7, 6.7, 6.7, 6.7,      4.6, 4.6, 2.4, 2.4),
  y1 = c(11.9, 10.0, 9.9, 7.7, 7.7, 7.7, 7.7,      5.7, 5.7, 3.5, 3.5),
  fill = c("#F2F2F2", "#F7DEDE", "#E2ECF6", "#FFFFFF", "#FFFFFF", "#FFFFFF",
           "#FFFFFF", "#F4F6F8", "#F4F6F8", "#F4F6F8", "#F4F6F8"),
  stringsAsFactors = FALSE)

lbl <- c(
  cohort     = paste("Analytic cohort",
                     "Stage IV lung cancer, first ICU admission",
                     "code time reconstructable",
                     "n = 1356", sep = "\n"),
  excluded   = paste("Excluded (adv_timed = 0), n = 260",
                     "Metastatic / IV code first recorded",
                     "only in a later admission; definitional survivors",
                     "28-d death 0; 90-d death 13 (5.0%); sensitivity only",
                     sep = "\n"),
  primary    = paste("Time-consistent primary cohort",
                     "(adv_timed = 1), n = 1096", sep = "\n"),
  none       = "None\nn = 842",
  prior      = "Prior\nn = 93",
  indexonly  = "Index-only\nn = 116",
  future     = "Future\nn = 45",
  tv         = paste("Time-varying Cox (counting process), n = 1096",
                     "Crude & adjusted; plasmode skeleton; all 4 groups",
                     sep = "\n"),
  exclidx    = paste("Sensitivity: excluding index-only, n = 980",
                     "None + prior + future", sep = "\n"),
  logistic   = paste("Adjusted logistic / Firth, n = 935",
                     "Prior vs none", sep = "\n"),
  landmark   = paste("Landmark: day 7 n = 857 (28- & 90-d)",
                     "day 28 n = 606 (90-d only)", sep = "\n")
)
boxes$label <- lbl[boxes$id]

# 各框中心（连接线用）
cx <- (boxes$x0 + boxes$x1) / 2; names(cx) <- boxes$id
cy <- (boxes$y0 + boxes$y1) / 2; names(cy) <- boxes$id

# ===========================================================================
# 2. 正交连接线（无箭头，靠层级表达流向；全部为直角折线）
#    按逻辑显式列出全部 20 条线段
# ===========================================================================
seg <- data.frame(
  x = c(
    6.0, 6.0, 6.0, 2.45, 8.65,                       # L1 cohort -> L2（5）
    8.65, 1.575, 1.575, 4.525, 7.475, 10.425,        # L2 primary -> L3（6）
    1.575, 4.525, 7.475, 10.425, 1.575, 3.05, 8.95,  # L3 -> L4 汇聚（7）
    3.05, 8.95),                                     # L4 -> L5（2）
  y = c(
    10.5, 10.2, 10.2, 10.2, 10.2,
    8.7, 8.2, 8.2, 8.2, 8.2, 8.2,
    6.7, 6.7, 6.7, 6.7, 6.4, 6.4, 6.4,
    4.6, 4.6),
  xend = c(
    6.0, 2.45, 8.65, 2.45, 8.65,
    8.65, 10.425, 1.575, 4.525, 7.475, 10.425,
    1.575, 4.525, 7.475, 10.425, 10.425, 3.05, 8.95,
    3.05, 8.95),
  yend = c(
    10.2, 10.2, 10.2, 10.0, 9.9,
    8.2, 8.2, 7.7, 7.7, 7.7, 7.7,
    6.4, 6.4, 6.4, 6.4, 6.4, 5.7, 5.7,
    3.5, 3.5),
  stringsAsFactors = FALSE)

p <- ggplot() +
  geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.5, color = "grey40") +
  geom_rect(data = boxes,
            aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1),
            fill = boxes$fill, color = "grey40", linewidth = 0.5) +
  geom_text(data = boxes,
            aes(x = (x0 + x1) / 2, y = (y0 + y1) / 2, label = label),
            size = 3.0, lineheight = 0.95) +
  coord_fixed(xlim = c(0, 12), ylim = c(1.2, 12.2), expand = FALSE) +
  theme_void(base_size = 11) +
  theme(plot.margin = margin(6, 6, 6, 6),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12))

if (SHOW_TITLE) p <- p + labs(title = "Flow of participants and analytic samples")

print(p)
ggsave(file.path(FIG_DIR, "fig_flow_diagram.png"), p,
       width = 8.6, height = 8.0, dpi = 600)
ggsave(file.path(FIG_DIR, "fig_flow_diagram.pdf"), p,
       width = 8.6, height = 8.0, device = cairo_pdf)
cat("Figures saved to figures:\n",
    " fig_flow_diagram.png / .pdf\n")
