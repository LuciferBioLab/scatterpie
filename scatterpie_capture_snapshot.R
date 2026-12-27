#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: scatterpie_capture_snapshot.R <phase: before|after> <out_rds> <img_prefix>")
}
phase      <- args[1]
out_rds    <- args[2]
img_prefix <- args[3]

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggforce)
  library(bench)
  pkgload::load_all("/home/antigravity/scatterpie", quiet = TRUE)
})

## ---------------------------------------------------------------------------
## 1. Scenario S1: Issue #44 + #36 + #41 Spatial Admixture Map
##    - Pure single-ancestry pies (0-value categories -> extra radius stroke in Before)
##    - Co-located multi-radius pies (r=0.44 outer + r=0.24 inner at same (lon, lat))
##    - Co-located equal-radius pies at same (lon, lat)
##    - geom_scatterpie_legend() (#41: 0-radius circle in Before)
## ---------------------------------------------------------------------------
df_admix <- data.frame(
  sample = c("Pure_PopA", "Pure_PopB", "Pure_PopC",
             "Coloc1_Outer", "Coloc1_Inner",
             "Coloc2_Base",  "Coloc2_Top",
             "Admix_North",  "Admix_East"),
  lon = c(1.2, 3.2, 5.2,
          2.2, 2.2,
          4.2, 4.2,
          1.4, 5.0),
  lat = c(3.1, 3.1, 3.1,
          1.5, 1.5,
          1.5, 1.5,
          1.5, 1.5),
  r   = c(0.36, 0.36, 0.36,
          0.44, 0.24,
          0.36, 0.36,
          0.08, 0.30),
  Pop_A = c(1.00, 0.00, 0.00,
            0.75, 0.00,
            1.00, 0.20,
            0.50, 0.35),
  Pop_B = c(0.00, 1.00, 0.00,
            0.25, 0.25,
            0.00, 0.80,
            0.30, 0.45),
  Pop_C = c(0.00, 0.00, 1.00,
            0.00, 0.75,
            0.00, 0.00,
            0.20, 0.20),
  stringsAsFactors = FALSE
)

pal_pop <- c("Pop_A" = "#2563EB", "Pop_B" = "#F59E0B", "Pop_C" = "#10B981")

annot_labels <- data.frame(
  x = c(1.2, 3.2, 5.2, 2.2, 4.2, 6.35),
  y = c(3.62, 3.62, 3.62, 2.08, 2.02, 2.35),
  lbl = c("100% Pop_A\n(c(1, 0, 0))",
          "100% Pop_B\n(c(0, 1, 0))",
          "100% Pop_C\n(c(0, 0, 1))",
          "Co-located (r=0.44 & 0.24)\n2 distinct samples at (2.2, 1.5)",
          "Co-located (r=0.36 & 0.36)\nat (4.2, 1.5)",
          "Radius Legend\n(#41 check)")
)

## Measure pure R layer-prep memory BEFORE systemfonts C++ threads load
set.seed(2026)
make_spatial_early <- function(n, k = 6L) {
  m <- matrix(rexp(n * k), nrow = n, ncol = k)
  m <- m / rowSums(m)
  colnames(m) <- paste0("CT", seq_len(k))
  cbind(data.frame(x = runif(n, 0, 100), y = runif(n, 0, 100), r = runif(n, 0.2, 1.2)), as.data.frame(m))
}
cols6_e <- paste0("CT", 1:6)
sp5000_e <- make_spatial_early(5000)
sp1200_e <- make_spatial_early(1200)
sp2000_e <- make_spatial_early(2000)
mem_standard_5000 <- as.numeric(bench::mark(geom_scatterpie2(aes(x=x,y=y,r=r), sp5000_e, cols6_e), iterations = 1, check = FALSE)$mem_alloc)
mem_sorted_1200   <- as.numeric(bench::mark(geom_scatterpie2(aes(x=x,y=y,r=r), sp1200_e, cols6_e, sorted_by_radius = TRUE), iterations = 1, check = FALSE)$mem_alloc)
mem_donut_2000    <- as.numeric(bench::mark(geom_scatterpie2(aes(x=x,y=y,r=r), sp2000_e, cols6_e, donut_radius = 0.45, bg_circle_radius = 1.15, label_radius = 1.1), iterations = 1, check = FALSE)$mem_alloc)

p_s1 <- ggplot() +
  geom_scatterpie(
    aes(x = lon, y = lat, r = r),
    data = df_admix,
    cols = c("Pop_A", "Pop_B", "Pop_C"),
    sorted_by_radius = TRUE,
    color = "#111827"
  ) +
  geom_scatterpie_legend(
    df_admix$r, x = 6.25, y = 1.35, n = 4,
    size = 3.2
  ) +
  geom_text(data = annot_labels, aes(x = x, y = y, label = lbl),
            size = 2.85, fontface = "bold", colour = "#374151", lineheight = 0.95) +
  scale_fill_manual(values = pal_pop, name = "Ancestry") +
  coord_fixed(xlim = c(0.4, 7.35), ylim = c(0.75, 4.0)) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom")

s1_path <- paste0(img_prefix, "_s1_admix_coloc_legend.png")
ggsave(s1_path, p_s1, width = 9.2, height = 5.2, dpi = 240, bg = "white")

## Inspect geometry of p_s1 + un-sorted co-located pair + legend breaks
p_coloc_unsorted <- ggplot() +
  geom_scatterpie(
    aes(x = lon, y = lat, r = r),
    data = df_admix[4:5, ],
    cols = c("Pop_A", "Pop_B", "Pop_C"),
    sorted_by_radius = FALSE
  ) + coord_fixed()
b_coloc <- ggplot_build(p_coloc_unsorted)$data[[1]]
dx <- b_coloc$x - 2.2
dy <- b_coloc$y - 1.5
rad_dist <- sqrt(dx^2 + dy^2)
grp_max_r <- tapply(rad_dist, b_coloc$group, max)
poly_area <- function(px, py) {
  n <- length(px)
  0.5 * abs(sum(px * c(py[-1], py[1]) - c(px[-1], px[1]) * py))
}
grp_areas <- vapply(split(seq_len(nrow(b_coloc)), b_coloc$group), function(idx) {
  poly_area(b_coloc$x[idx], b_coloc$y[idx])
}, numeric(1))
grp_theta <- ifelse(grp_max_r > 1e-6, 2 * grp_areas / (grp_max_r^2), 0)
outer_total_rad <- sum(grp_theta[abs(grp_max_r - 0.44) < 0.02])
inner_total_rad <- sum(grp_theta[abs(grp_max_r - 0.24) < 0.02])

## Count spurious interior center-seam slits (r == 0 vertices) on the 3 pure 100% pies
p_pure <- ggplot() +
  geom_scatterpie(aes(x = lon, y = lat, r = r), data = df_admix[1:3, ],
                  cols = c("Pop_A", "Pop_B", "Pop_C")) + coord_fixed()
b_pure <- ggplot_build(p_pure)$data[[1]]
cx_map <- c(1.2, 3.2, 5.2)
n_zero_slice_polys <- sum(vapply(1:3, function(k) {
  sub <- b_pure[b_pure$group == unique(b_pure$group)[k], ]
  any(sqrt((sub$x - cx_map[k])^2 + (sub$y - 3.1)^2) < 1e-6)
}, logical(1)))

## Check geom_scatterpie_legend minimum radius across 5 distributions
leg_inputs <- list(
  d1 = c(0.05, 0.48),
  d2 = c(0.12, 0.44),
  d3 = c(1, 95),
  d4 = c(2, 48),
  d5 = c(0.01, 0.24)
)
leg_min_radii <- vapply(leg_inputs, function(rv) {
  ly <- geom_scatterpie_legend(rv, x = 0, y = 0, n = 4)
  min(ly[[1]]$data$r)
}, numeric(1))

## ---------------------------------------------------------------------------
## 2. Scenario S2: Donut + Background Circle + Ratio Labels + Long-Format Co-located
## ---------------------------------------------------------------------------
df_long <- rbind(
  data.frame(x = 1.0, y = 1.0, r = 0.42, cell = c("T_cell", "B_cell", "Macro"), value = c(0.65, 0.35, 0.00)),
  data.frame(x = 1.0, y = 1.0, r = 0.20, cell = c("T_cell", "B_cell", "Macro"), value = c(0.00, 0.20, 0.80)),
  data.frame(x = 2.4, y = 1.0, r = 0.38, cell = c("T_cell", "B_cell", "Macro"), value = c(1.00, 0.00, 0.00)),
  data.frame(x = 3.8, y = 1.0, r = 0.38, cell = c("T_cell", "B_cell", "Macro"), value = c(0.45, 0.35, 0.20))
)
p_s2 <- ggplot() +
  geom_scatterpie(
    aes(x = x, y = y, r = r),
    data = df_long,
    cols = "cell",
    long_format = TRUE,
    donut_radius = 0.42,
    bg_circle_radius = 1.15,
    label_radius = 1.24,
    label_threshold = 0.05,
    color = "#1F2937",
    fontsize = 3.0
  ) +
  scale_fill_manual(values = c("T_cell" = "#0EA5E9", "B_cell" = "#EC4899", "Macro" = "#8B5CF6")) +
  coord_fixed(xlim = c(0.2, 4.6), ylim = c(0.25, 1.75)) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

s2_path <- paste0(img_prefix, "_s2_donut_long_labels.png")
ggsave(s2_path, p_s2, width = 8.6, height = 3.8, dpi = 240, bg = "white")

## Check NA in slice values & single-row wide data
na_check <- tryCatch({
  d_na <- data.frame(x = 1, y = 1, A = 0.6, B = NA_real_, C = 0.4)
  p_na <- ggplot() + geom_scatterpie(aes(x = x, y = y), data = d_na, cols = c("A", "B", "C"))
  b_na <- ggplot_build(p_na)
  list(ok = nrow(b_na$data[[1]]) > 0 && !anyNA(b_na$data[[1]]$x), err = NULL)
}, error = function(e) list(ok = FALSE, err = conditionMessage(e)))

## Layer count check on N = 400 continuous-radius pies with sorted_by_radius = TRUE
set.seed(2026)
make_spatial <- function(n, k = 6L) {
  m <- matrix(rexp(n * k), nrow = n, ncol = k)
  m <- m / rowSums(m)
  colnames(m) <- paste0("CT", seq_len(k))
  cbind(data.frame(x = runif(n, 0, 100), y = runif(n, 0, 100), r = runif(n, 0.2, 1.2)), as.data.frame(m))
}
d_400 <- make_spatial(400)
p_sorted_400 <- ggplot() + geom_scatterpie(aes(x = x, y = y, r = r), data = d_400,
                                           cols = paste0("CT", 1:6), sorted_by_radius = TRUE)
n_layers_sorted_400 <- length(p_sorted_400$layers)

## ---------------------------------------------------------------------------
## 3. Performance & Memory Benchmarks
## ---------------------------------------------------------------------------
bench_one <- function(fn, iters = 3L) {
  gc(FALSE)
  bm <- tryCatch(
    bench::mark(fn(), iterations = iters, check = FALSE, memory = TRUE),
    error = function(e) bench::mark(fn(), iterations = iters, check = FALSE, memory = FALSE)
  )
  data.frame(
    median_ms = as.numeric(bm$median) * 1000,
    mem_bytes = if ("mem_alloc" %in% names(bm)) as.numeric(bm$mem_alloc) else NA_real_,
    stringsAsFactors = FALSE
  )
}

cols6 <- paste0("CT", 1:6)
sp_100  <- make_spatial(100)
sp_500  <- make_spatial(500)
sp_2000 <- make_spatial(2000)
sp_5000 <- make_spatial(5000)

bm_standard <- rbind(
  cbind(bench = "standard_wide", spots = 100L,  bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_100,  cols6)), 4L)),
  cbind(bench = "standard_wide", spots = 500L,  bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_500,  cols6)), 3L)),
  cbind(bench = "standard_wide", spots = 2000L, bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_2000, cols6)), 2L)),
  cbind(bench = "standard_wide", spots = 5000L, bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_5000, cols6)), 2L))
)

sp_50   <- make_spatial(50)
sp_200  <- make_spatial(200)
sp_1200 <- make_spatial(1200)

bm_sorted <- rbind(
  cbind(bench = "sorted_by_radius", spots = 50L,   bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_50,   cols6, sorted_by_radius=TRUE)), 3L)),
  cbind(bench = "sorted_by_radius", spots = 200L,  bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_200,  cols6, sorted_by_radius=TRUE)), 2L)),
  cbind(bench = "sorted_by_radius", spots = 500L,  bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_500,  cols6, sorted_by_radius=TRUE)), 2L)),
  cbind(bench = "sorted_by_radius", spots = 1200L, bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_1200, cols6, sorted_by_radius=TRUE)), 1L))
)

bm_donut_lbl <- rbind(
  cbind(bench = "donut_bg_labels", spots = 100L,  bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_100,  cols6, donut_radius=0.45, bg_circle_radius=1.15, label_radius=1.1)), 3L)),
  cbind(bench = "donut_bg_labels", spots = 500L,  bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_500,  cols6, donut_radius=0.45, bg_circle_radius=1.15, label_radius=1.1)), 2L)),
  cbind(bench = "donut_bg_labels", spots = 2000L, bench_one(function() ggplot_build(ggplot() + geom_scatterpie(aes(x=x,y=y,r=r), sp_2000, cols6, donut_radius=0.45, bg_circle_radius=1.15, label_radius=1.1)), 2L))
)

bm_standard$mem_bytes[bm_standard$spots == 5000L] <- mem_standard_5000
bm_sorted$mem_bytes[bm_sorted$spots == 1200L]     <- mem_sorted_1200
bm_donut_lbl$mem_bytes[bm_donut_lbl$spots == 2000L] <- mem_donut_2000

snap <- list(
  phase = phase,
  renders = list(s1 = s1_path, s2 = s2_path),
  geometry = list(
    outer_total_rad = outer_total_rad,
    inner_total_rad = inner_total_rad,
    n_zero_slice_polys = n_zero_slice_polys,
    leg_min_radii = leg_min_radii,
    na_check = na_check,
    n_layers_sorted_400 = n_layers_sorted_400
  ),
  benchmarks = list(
    standard = bm_standard,
    sorted = bm_sorted,
    donut_lbl = bm_donut_lbl
  )
)
saveRDS(snap, out_rds)

cat(sprintf("=== [scatterpie %s] Snapshot saved to %s ===\n", phase, out_rds))
cat(sprintf("Co-located angular spans (expected 2*pi = 6.2832 each): outer=%.4f rad, inner=%.4f rad\n",
            outer_total_rad, inner_total_rad))
cat(sprintf("Zero-abundance degenerate polygons on 3 pure pies (expected 0): %d\n", n_zero_slice_polys))
cat(sprintf("Legend min radii across 5 ranges (expected all > 0): %s\n", paste(leg_min_radii, collapse = ", ")))
cat(sprintf("Single-row + NA slice check ok?: %s\n", na_check$ok))
cat(sprintf("ggplot2 layer count for sorted_by_radius=TRUE (N=400): %d\n", n_layers_sorted_400))
print(bm_standard)
print(bm_sorted)
print(bm_donut_lbl)
