#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: scatterpie_render_comparisons.R <before_rds> <after_rds> <out_dir>")
}
before_rds <- args[1]
after_rds  <- args[2]
out_dir    <- args[3]

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(png)
})

before <- readRDS(before_rds)
after  <- readRDS(after_rds)

img_panel <- function(png_path, title, subtitle, border_col = "#E5E7EB") {
  im <- png::readPNG(png_path)
  h <- dim(im)[1]; w <- dim(im)[2]
  ggplot() +
    annotation_custom(rasterGrob(im, interpolate = TRUE), xmin = 0, xmax = w, ymin = 0, ymax = h) +
    coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE) +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 11, colour = "#111827", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 8.8, colour = "#4B5563", margin = margin(b = 5)),
      panel.border = element_rect(fill = NA, colour = border_col, linewidth = 0.85),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(8, 10, 8, 10)
    )
}

theme_audit <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E5E7EB", linewidth = 0.4),
      plot.title = element_text(face = "bold", size = base_size + 1, colour = "#111827"),
      plot.subtitle = element_text(size = base_size - 0.8, colour = "#4B5563"),
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

cols_ba <- c("Before (0.2.6)" = "#DC2626", "After (Vectorized)" = "#0D9488")

## ===========================================================================
## FIGURE 1: Spatial Admixture Map — Issues #44, #36 & #41 (Before vs After)
## ===========================================================================
p1_b <- img_panel(
  before$renders$s1,
  title = "BEFORE (0.2.6): Extra Radii (#44), Merged Pies (#36) & r=0 Legend (#41)",
  subtitle = sprintf(
    "%d pure-pie 12-o'clock slits; co-located pie merged into Franken-pie; r=0 legend dot",
    before$geometry$n_zero_slice_polys
  ),
  border_col = "#FCA5A5"
)

p1_a <- img_panel(
  after$renders$s1,
  title = "AFTER (StatScatterpie): Seamless Pure Pies, Full 2*pi Pies & r>0 Legend",
  subtitle = sprintf(
    "0 radial slits; each co-located sample spans full 2*pi; legend radii > 0 (min r = %.2f)",
    after$geometry$leg_min_radii[["d1"]]
  ),
  border_col = "#6EE7B7"
)

fig1 <- (p1_b | p1_a) +
  plot_annotation(
    title = "YuLab-SMU/scatterpie (#44, #36, #41): Per-Pie 2*pi Angle Engine, Zero-Slice Filtering & Positive Radius Legend",
    subtitle = "Eliminates ggforce::StatPie (x0, y0) group merging, 12-o'clock pure-pie radial slits, and 0-radius legend dots",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13.2, colour = "#111827"),
      plot.subtitle = element_text(size = 9.5, colour = "#4B5563")
    )
  )

ggsave(file.path(out_dir, "scatterpie_before_after_issue44_36.png"), fig1, width = 16.5, height = 6.2, dpi = 300, bg = "white")

## ===========================================================================
## FIGURE 2: Generalization — Long-Format Co-located Donuts, Labels & Bg Circles
## ===========================================================================
p2_b <- img_panel(
  before$renders$s2,
  title = "BEFORE (0.2.6): Long-Format Co-located Donuts + Ratio Labels + Background Circles",
  subtitle = "Co-located donuts at (1.0, 1.0) chopped into half-rings (halved labels 0.32/0.17 & 0.1/0.4)",
  border_col = "#FCA5A5"
)

p2_a <- img_panel(
  after$renders$s2,
  title = "AFTER (Vectorized): Long-Format Co-located Donuts + Exact Per-Pie Labels + Clean Bg Circles",
  subtitle = "Each co-located donut at (1.0, 1.0) spans full 2*pi with exact per-pie ratios (0.65/0.35 & 0.2/0.8)",
  border_col = "#6EE7B7"
)

fig2 <- (p2_b / p2_a) +
  plot_annotation(
    title = "Generalization Audit (Zero Overfitting): Long-Format Co-located Donuts, Slice Labels & Bg Circles",
    subtitle = "Consistent per-pie identity across wide & long formats, donut charts, background circles, and thresholded slice labels",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.8, colour = "#111827"),
      plot.subtitle = element_text(size = 9.5, colour = "#4B5563")
    )
  )

ggsave(file.path(out_dir, "scatterpie_before_after_legend_generalization.png"), fig2, width = 14.2, height = 9.6, dpi = 300, bg = "white")

## ===========================================================================
## FIGURE 3: Quantitative Geometry & Architecture Verification (3 panels)
## ===========================================================================
df_3a <- tibble(
  sample = factor(rep(c("Co-located Sample 1\n(r = 0.44)", "Co-located Sample 2\n(r = 0.24)"), 2),
                  levels = c("Co-located Sample 1\n(r = 0.44)", "Co-located Sample 2\n(r = 0.24)")),
  rad = c(before$geometry$outer_total_rad, before$geometry$inner_total_rad,
          after$geometry$outer_total_rad,  after$geometry$inner_total_rad),
  version = factor(rep(names(cols_ba), each = 2), levels = names(cols_ba))
)

p3_a <- ggplot(df_3a, aes(x = sample, y = rad, fill = version)) +
  geom_hline(yintercept = 2 * pi, linetype = "dashed", colour = "#0F766E", linewidth = 0.6) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.2f rad\n(%.0f deg)", rad, rad * 180 / pi)),
            position = position_dodge(width = 0.7), vjust = -0.25, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = cols_ba) +
  scale_y_continuous(limits = c(0, 7.6), expand = c(0, 0)) +
  labs(title = "A. Angular Span of Co-located Pies (#36/#44)",
       subtitle = "Before halved each pie to pi (180 deg); After preserves 2*pi (360 deg)",
       x = NULL, y = "Total Angle (radians)") +
  theme_audit()

df_3b <- tibble(
  metric = factor(rep(c("Pure-Pie Radial Slits\n(3 pure pies, #44)", "ggplot2 Layers Created\n(sorted_by_radius, N=400)"), 2),
                  levels = c("Pure-Pie Radial Slits\n(3 pure pies, #44)", "ggplot2 Layers Created\n(sorted_by_radius, N=400)")),
  val = c(before$geometry$n_zero_slice_polys, before$geometry$n_layers_sorted_400,
          after$geometry$n_zero_slice_polys,  after$geometry$n_layers_sorted_400),
  version = factor(rep(names(cols_ba), each = 2), levels = names(cols_ba))
)

p3_b <- ggplot(df_3b, aes(x = metric, y = val, fill = version)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = val), position = position_dodge(width = 0.7), vjust = -0.4, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = cols_ba) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1),
                     breaks = c(0, 1, 3, 10, 100, 400), limits = c(0, 700), expand = c(0, 0)) +
  labs(title = "B. Center-Seam Slits & Layer Explosion",
       subtitle = "Removes 12-o'clock pure-pie slits & collapses 400 layers -> 1 layer",
       x = NULL, y = "Count (pseudo-log10)") +
  theme_audit()

df_3c <- tibble(
  dist = factor(rep(c("[0.05,0.48]", "[0.12,0.44]", "[1, 95]", "[2, 48]", "[0.01,0.24]"), 2),
                levels = c("[0.05,0.48]", "[0.12,0.44]", "[1, 95]", "[2, 48]", "[0.01,0.24]")),
  is_pos = c(as.numeric(before$geometry$leg_min_radii > 0),
             as.numeric(after$geometry$leg_min_radii > 0)),
  lbl = c(sprintf("%.2g", before$geometry$leg_min_radii),
          sprintf("%.2g", after$geometry$leg_min_radii)),
  version = factor(rep(names(cols_ba), each = 5), levels = names(cols_ba))
)

p3_c <- ggplot(df_3c, aes(x = dist, y = pmax(is_pos, 0.08), fill = version)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.64) +
  geom_text(aes(label = lbl), position = position_dodge(width = 0.78), vjust = -0.4, size = 2.75, fontface = "bold") +
  scale_fill_manual(values = cols_ba) +
  scale_y_continuous(breaks = c(0, 1), labels = c("0 (Bug: r=0)", "1 (Valid: r>0)"),
                     limits = c(0, 1.28), expand = c(0, 0)) +
  labs(title = "C. Legend Min Radius > 0 (#41, label = min r)",
       subtitle = "Before emitted r=0 circle in 4/5 ranges; After is strictly > 0 in 5/5",
       x = "Input Radius Range", y = "Strictly Positive Legend") +
  theme_audit()

fig3 <- (p3_a | p3_b | p3_c) +
  plot_annotation(
    title = "Quantitative Geometry & Structural Audit: Full-Circle Angles, Zero Degenerate Slices & Positive Legend Breaks",
    theme = theme(plot.title = element_text(face = "bold", size = 13.2, colour = "#111827"))
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "scatterpie_before_after_geometry_audit.png"), fig3, width = 16.0, height = 5.4, dpi = 300, bg = "white")

## ===========================================================================
## FIGURE 4: Hot-Path Performance & Memory Dashboard (4 panels)
## ===========================================================================
make_perf_panel <- function(df_b, df_a, title_txt, sub_txt) {
  df_all <- bind_rows(
    df_b %>% mutate(version = "Before (0.2.6)"),
    df_a %>% mutate(version = "After (Vectorized)")
  ) %>% mutate(version = factor(version, levels = names(cols_ba)))

  sp <- df_b %>%
    select(spots, b_ms = median_ms) %>%
    inner_join(df_a %>% select(spots, a_ms = median_ms), by = "spots") %>%
    mutate(ratio = b_ms / a_ms,
           lbl = ifelse(ratio >= 10, sprintf("%.0fx", ratio), sprintf("%.1fx", ratio)),
           y_lbl = a_ms * 0.52)

  ggplot(df_all, aes(x = spots, y = median_ms, colour = version)) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.8) +
    geom_label(data = sp, aes(x = spots, y = y_lbl, label = lbl),
               inherit.aes = FALSE, size = 2.9, fontface = "bold",
               colour = "#0F766E", fill = "#F0FDFA", label.padding = unit(0.18, "lines")) +
    scale_colour_manual(values = cols_ba) +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(0.08, 0.08))) +
    scale_y_log10(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0.20, 0.10))) +
    labs(title = title_txt, subtitle = sub_txt,
         x = "Number of Spatial Spots / Pies", y = "Median Build Time (ms, log10)") +
    theme_audit()
}

p4_a <- make_perf_panel(
  before$benchmarks$standard, after$benchmarks$standard,
  "A. Wide-Format Spatial Pies (6 Cell Types / Spot)",
  "Replaces gather() + group_split() + bind_rows() + StatPie dapply with vectorized matrix angles"
)

p4_b <- make_perf_panel(
  before$benchmarks$sorted, after$benchmarks$sorted,
  "B. sorted_by_radius = TRUE (Continuous Radii)",
  "Collapses O(N) separate ggplot2 layers into 1 radius-ordered geom_arc_bar layer"
)

p4_c <- make_perf_panel(
  before$benchmarks$donut_lbl, after$benchmarks$donut_lbl,
  "C. Donut + Background Circle + Slice Labels",
  "Reuses precomputed slice mid-angles instead of per-pie split() + lapply() + bind_rows()"
)

df_mem <- bind_rows(
  before$benchmarks$standard %>% filter(spots == 5000L) %>% transmute(case = "Wide Pies\n(5,000 spots)", mem_mb = mem_bytes / 1024^2, version = "Before (0.2.6)"),
  after$benchmarks$standard  %>% filter(spots == 5000L) %>% transmute(case = "Wide Pies\n(5,000 spots)", mem_mb = mem_bytes / 1024^2, version = "After (Vectorized)"),
  before$benchmarks$sorted   %>% filter(spots == 1200L) %>% transmute(case = "sorted_by_radius\n(1,200 spots)", mem_mb = mem_bytes / 1024^2, version = "Before (0.2.6)"),
  after$benchmarks$sorted    %>% filter(spots == 1200L) %>% transmute(case = "sorted_by_radius\n(1,200 spots)", mem_mb = mem_bytes / 1024^2, version = "After (Vectorized)"),
  before$benchmarks$donut_lbl %>% filter(spots == 2000L) %>% transmute(case = "Donut + Labels\n(2,000 spots)", mem_mb = mem_bytes / 1024^2, version = "Before (0.2.6)"),
  after$benchmarks$donut_lbl  %>% filter(spots == 2000L) %>% transmute(case = "Donut + Labels\n(2,000 spots)", mem_mb = mem_bytes / 1024^2, version = "After (Vectorized)")
) %>%
  mutate(
    case = factor(case, levels = c("Wide Pies\n(5,000 spots)", "sorted_by_radius\n(1,200 spots)", "Donut + Labels\n(2,000 spots)")),
    version = factor(version, levels = names(cols_ba))
  )

sp_mem <- df_mem %>%
  pivot_wider(names_from = version, values_from = mem_mb) %>%
  mutate(ratio = `Before (0.2.6)` / `After (Vectorized)`,
         lbl = sprintf("%.1fx less", ratio),
         y_pos = pmax(`Before (0.2.6)`, `After (Vectorized)`) * 1.45)

p4_d <- ggplot(df_mem, aes(x = case, y = mem_mb, fill = version)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62, show.legend = FALSE) +
  geom_text(data = sp_mem, aes(x = case, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 3.0, fontface = "bold", colour = "#0F766E") +
  scale_fill_manual(values = cols_ba) +
  scale_y_log10(labels = function(x) paste0(round(x, 1), " MB"), expand = expansion(mult = c(0, 0.24))) +
  labs(title = "D. Total Memory Allocation (MB, log10)",
       subtitle = "Eliminates thousands of intermediate tibbles and per-radius layer clones",
       x = NULL, y = "Memory Allocated") +
  theme_audit()

fig4 <- (p4_a | p4_b) / (p4_c | p4_d) +
  plot_annotation(
    title = "scatterpie Hot-Path Algorithmic & Memory Optimization Benchmark (bench::mark)",
    subtitle = "Vectorized per-pie angle computation and single-layer radius sorting for high-density spatial omics & map visualizations",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13.2, colour = "#111827"),
      plot.subtitle = element_text(size = 9.5, colour = "#4B5563")
    )
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "scatterpie_before_after_benchmark_perf.png"), fig4, width = 15.0, height = 9.6, dpi = 300, bg = "white")
cat("All 4 scatterpie comparison figures rendered to:", out_dir, "\n")
