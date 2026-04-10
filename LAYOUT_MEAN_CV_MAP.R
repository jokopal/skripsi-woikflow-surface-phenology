################################################################################
# PETA ANALISIS TUTUPAN LAMUN: RATA-RATA & KOEFISIEN VARIASI
# Pulau Osi | 2022–2025 | n = 24 periode bimonthly
#
# ROOT CAUSE FIX:
#   geom_raster menggunakan dataframe biasa (bukan objek sf), sehingga
#   coord_sf tidak tahu CRS koordinat x/y meskipun raster asli ber-CRS WGS84.
#   → Solusi: coord_sf(crs = sf::st_crs(4326), expand = FALSE)
#     Ini memberitahu ggspatial bahwa x/y adalah koordinat geografis WGS84.
################################################################################

# ==============================================================================
# 0. LIBRARY
# ==============================================================================
pkgs <- c("terra", "sf", "ggplot2", "dplyr", "cowplot", "ggspatial")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}))

library(terra)
library(sf)
library(ggplot2)
library(dplyr)
library(cowplot)
library(ggspatial)

# ==============================================================================
# 1. KONFIGURASI PATH — DARI MASTER SCRIPT
# ==============================================================================
# Variabel yang HARUS tersedia dari Master Script:
#   - out_lsp_analysis : folder output analisis STL/LSP (berisi raster Mean & CV)
#   - out_layout_map   : folder output layout peta

# Memanggil file dari output Script F (STL/LSP Analysis)
path_mean  <- file.path(out_lsp_analysis, "spatial_maps/1_Peta_Mean_Tutupan.tif")
path_cv    <- file.path(out_lsp_analysis, "spatial_maps/2_Peta_CV_Stabilitas.tif")

# Output folder
output_dir_i <- out_layout_map
dir.create(output_dir_i, showWarnings = FALSE, recursive = TRUE)

cat("   → Input Mean:", basename(path_mean), "\n")
cat("   → Input CV:", basename(path_cv), "\n")

MAX_PX <- 800

# ==============================================================================
# 2. LOAD RASTER
# ==============================================================================
cat("============================================================\n")
cat(" PETA ANALISIS MEAN & CV TUTUPAN LAMUN\n")
cat("============================================================\n\n")
cat("--- [1] Load raster ---\n")

r_mean <- terra::rast(path_mean)
r_cv   <- terra::rast(path_cv)

# Cek & set CRS jika kosong
set_crs_jika_kosong <- function(r, nama) {
  crs_info <- tryCatch(terra::crs(r, describe = TRUE)$name, error = function(e) NA)
  if (is.na(crs_info) || nchar(trimws(crs_info)) == 0 || crs_info == "unknown") {
    terra::crs(r) <- "EPSG:4326"
    cat(sprintf("  [FIX] %-12s: CRS tidak ada → set WGS84\n", nama))
  } else {
    cat(sprintf("  [OK]  %-12s: CRS = %s\n", nama, crs_info))
  }
  r
}

r_mean <- set_crs_jika_kosong(r_mean, "Mean raster")
r_cv   <- set_crs_jika_kosong(r_cv,   "CV raster")

# Agregasi (CRS dikembalikan setelah agregasi)
agg_raster <- function(r) {
  crs_asli <- terra::crs(r)
  f <- max(1L, as.integer(ceiling(max(terra::nrow(r), terra::ncol(r)) / MAX_PX)))
  if (f > 1) {
    r <- terra::aggregate(r, fact = f, fun = "mean", na.rm = TRUE)
    terra::crs(r) <- crs_asli
  }
  r
}

r_mean <- agg_raster(r_mean)
r_cv   <- agg_raster(r_cv)
cat(sprintf("\n  Mean : %d x %d px\n", terra::ncol(r_mean), terra::nrow(r_mean)))
cat(sprintf("  CV   : %d x %d px\n\n", terra::ncol(r_cv),   terra::nrow(r_cv)))

# ==============================================================================
# 3. HITUNG KUANTIL
# ==============================================================================
cat("--- [2] Hitung kuantil ---\n")

vals_mean <- as.numeric(terra::values(r_mean, na.rm = TRUE))
vals_cv   <- as.numeric(terra::values(r_cv,   na.rm = TRUE))

q_mean <- quantile(vals_mean, probs = c(0, .25, .50, .75, 1), na.rm = TRUE)
q_cv   <- quantile(vals_cv,   probs = c(0, .25, .50, .75, 1), na.rm = TRUE)

cat(sprintf("  Mean: Q0=%.2f  Q25=%.2f  Q50=%.2f  Q75=%.2f  Q100=%.2f\n",
            q_mean[1], q_mean[2], q_mean[3], q_mean[4], q_mean[5]))
cat(sprintf("  CV  : Q0=%.2f  Q25=%.2f  Q50=%.2f  Q75=%.2f  Q100=%.2f\n\n",
            q_cv[1], q_cv[2], q_cv[3], q_cv[4], q_cv[5]))

# ==============================================================================
# 4. KLASIFIKASI RASTER → 4 KELAS KUANTIL
# ==============================================================================
cat("--- [3] Klasifikasi ---\n")

buat_rcl <- function(q) {
  matrix(c(q[1],q[2],1,  q[2],q[3],2,
           q[3],q[4],3,  q[4],q[5],4),
         ncol = 3, byrow = TRUE)
}

mean_cls <- terra::classify(r_mean, buat_rcl(q_mean),
                            include.lowest = TRUE, right = FALSE)
cv_cls   <- terra::classify(r_cv,   buat_rcl(q_cv),
                            include.lowest = TRUE, right = FALSE)

# Paksa nilai maks ke kelas 4
terra::values(mean_cls)[terra::values(r_mean) >= q_mean[5]] <- 4L
terra::values(cv_cls)  [terra::values(r_cv)   >= q_cv[5]]   <- 4L

# Kembalikan CRS
terra::crs(mean_cls) <- terra::crs(r_mean)
terra::crs(cv_cls)   <- terra::crs(r_cv)

cat("  [OK] Selesai\n\n")

# ==============================================================================
# 5. LABEL KELAS — Q4 langsung menyebut nama zona
# ==============================================================================
lbl_mean <- c(
  sprintf("Q1  %.1f \u2013 %.1f%%",  q_mean[1], q_mean[2]),
  sprintf("Q2  %.1f \u2013 %.1f%%",  q_mean[2], q_mean[3]),
  sprintf("Q3  %.1f \u2013 %.1f%%",  q_mean[3], q_mean[4]),
  sprintf("Q4  \u2265%.1f%%  \u25ba  Zona Inti Persisten", q_mean[4])
)

lbl_cv <- c(
  sprintf("Q1  %.1f \u2013 %.1f%%",  q_cv[1], q_cv[2]),
  sprintf("Q2  %.1f \u2013 %.1f%%",  q_cv[2], q_cv[3]),
  sprintf("Q3  %.1f \u2013 %.1f%%",  q_cv[3], q_cv[4]),
  sprintf("Q4  \u2265%.1f%%  \u25ba  Zona Sangat Fluktuatif", q_cv[4])
)

# ==============================================================================
# 6. KONVERSI KE DATAFRAME
# ==============================================================================
cat("--- [4] Konversi ke dataframe ---\n")

to_df <- function(r_cls, lbls) {
  df <- terra::as.data.frame(r_cls, xy = TRUE)
  names(df)[3] <- "kelas"
  df$kelas <- factor(df$kelas, levels = 1:4, labels = lbls)
  df
}

df_mean <- to_df(mean_cls, lbl_mean)
df_cv   <- to_df(cv_cls,   lbl_cv)

# Dataframe Q4-CV untuk overlay
df_cv_q4 <- terra::as.data.frame(cv_cls, xy = TRUE)
names(df_cv_q4)[3] <- "kelas"
df_cv_q4 <- df_cv_q4 %>% dplyr::filter(kelas == 4)

cat(sprintf("  df_mean  : %s baris\n", format(nrow(df_mean),  big.mark = ",")))
cat(sprintf("  df_cv    : %s baris\n", format(nrow(df_cv),    big.mark = ",")))
cat(sprintf("  df_cv_q4 : %s baris\n\n", format(nrow(df_cv_q4), big.mark = ",")))

# ==============================================================================
# 7. STATISTIK RINGKAS
# ==============================================================================
n_total      <- length(vals_mean)
n_persisten  <- sum(vals_mean >= q_mean[4], na.rm = TRUE)
n_fluktuatif <- sum(vals_cv   >= q_cv[4],   na.rm = TRUE)

stat_mean_str <- sprintf(
  "\u03bc=%.1f%% | \u03c3=%.1f%% | Q75=%.1f%% | Zona persisten=%.1f%% piksel",
  mean(vals_mean), sd(vals_mean), q_mean[4],
  n_persisten / n_total * 100
)
stat_cv_str <- sprintf(
  "CV\u0305=%.1f%% | \u03c3=%.1f%% | Q75=%.1f%% | Zona fluktuatif=%.1f%% piksel",
  mean(vals_cv), sd(vals_cv), q_cv[4],
  n_fluktuatif / n_total * 100
)

cat(sprintf("  Mean: %s\n",   stat_mean_str))
cat(sprintf("  CV  : %s\n\n", stat_cv_str))

# ==============================================================================
# 8. PALET WARNA
# ==============================================================================
PAL_MEAN <- c(
  "#d9f5d9",   # Q1 — hijau sangat pucat
  "#74c476",   # Q2 — hijau muda
  "#238b45",   # Q3 — hijau tua
  "#004529"    # Q4 — hijau kehitaman (Zona Inti Persisten)
)

PAL_CV <- c(
  "#ffffb2",   # Q1 — kuning pucat
  "#fecc5c",   # Q2 — kuning-oranye
  "#f03b20",   # Q3 — merah-oranye
  "#67000d"    # Q4 — merah darah gelap (Zona Sangat Fluktuatif)
)

COL_OVERLAY <- "#ff6600"

# ==============================================================================
# 9. TEMA & HELPER
# ==============================================================================
tema_peta <- function(base = 9) {
  theme_bw(base_size = base) +
    theme(
      panel.background   = element_rect(fill = "#d0e9f5", color = NA),
      panel.grid.major   = element_line(color = "white", linewidth = 0.2,
                                        linetype = "dotted"),
      panel.grid.minor   = element_blank(),
      panel.border       = element_rect(fill = NA, color = "gray25",
                                        linewidth = 0.5),
      plot.title         = element_text(size = base + 2, face = "bold",
                                        hjust = 0,
                                        margin = margin(b = 1, unit = "mm")),
      plot.subtitle      = element_text(size = base - 1, color = "gray30",
                                        hjust = 0,
                                        margin = margin(b = 0.5, unit = "mm")),
      plot.caption       = element_text(size = base - 2.5, color = "gray45",
                                        hjust = 1,
                                        margin = margin(t = 2, unit = "mm")),
      axis.text          = element_text(size = base - 2, color = "gray35"),
      axis.title         = element_blank(),
      axis.ticks         = element_line(linewidth = 0.3, color = "gray50"),
      legend.position    = "bottom",
      legend.title       = element_text(size = base - 1, face = "bold"),
      legend.text        = element_text(size = base - 1.5),
      legend.key.size    = unit(4,  "mm"),
      legend.key.width   = unit(6,  "mm"),
      legend.box         = "vertical",
      legend.box.spacing = unit(1,  "mm"),
      legend.spacing.y   = unit(0.5,"mm"),
      legend.margin      = margin(t = 1, unit = "mm"),
      plot.margin        = margin(t = 5, r = 6, b = 4, l = 6, unit = "mm"),
      plot.background    = element_rect(fill = "white", color = NA)
    )
}

layer_scalebar <- function(loc = "bl") {
  ggspatial::annotation_scale(
    location   = loc, width_hint = 0.20,
    text_cex   = 0.65, line_width = 0.7,
    pad_x      = unit(5, "mm"), pad_y = unit(5, "mm")
  )
}

layer_north <- function(loc = "br") {
  ggspatial::annotation_north_arrow(
    location    = loc, which_north = "true",
    height      = unit(1.1, "cm"), width = unit(0.85, "cm"),
    pad_x       = unit(5, "mm"),   pad_y = unit(8, "mm"),
    style       = north_arrow_fancy_orienteering(
      fill     = c("gray15", "white"),
      line_col = "gray15",
      text_col = "gray15",
      text_size = 7
    )
  )
}

# ==============================================================================
# 10. FUNGSI PETA TUNGGAL
# ROOT CAUSE FIX: coord_sf(crs = sf::st_crs(4326))
# Tanpa ini, ggspatial tidak tahu CRS dari koordinat dataframe x/y
# ==============================================================================
buat_peta <- function(df, palet, nama_legenda,
                      judul, subjudul, caption_txt,
                      base_size = 9) {
  cols <- setNames(palet, levels(df$kelas))
  
  ggplot() +
    geom_raster(data = df, aes(x = x, y = y, fill = kelas),
                interpolate = FALSE) +
    scale_fill_manual(
      name     = nama_legenda,
      values   = cols,
      na.value = "transparent",
      drop     = FALSE,
      guide    = guide_legend(
        title.position = "top",
        ncol           = 2,
        override.aes   = list(color = NA)
      )
    ) +
    layer_scalebar("bl") +
    layer_north("br") +
    # *** FIX: beritahu coord_sf bahwa x/y adalah WGS84 ***
    coord_sf(crs = sf::st_crs(4326), expand = FALSE) +
    labs(title    = judul,
         subtitle = subjudul,
         caption  = caption_txt) +
    tema_peta(base_size)
}

# ==============================================================================
# 11. PRODUK 1 — PETA MEAN (A4 Portrait)
# ==============================================================================
cat("--- [5] Render Peta Mean ---\n")

p1 <- buat_peta(
  df           = df_mean,
  palet        = PAL_MEAN,
  nama_legenda = "Rata-rata tutupan lamun (%)",
  judul        = "Rata-rata Tutupan Lamun \u2014 Pulau Osi",
  subjudul     = paste0("Analisis temporal 2022\u20132025  \u2022  ",
                        "n = 24 periode bimonthly  \u2022  ", stat_mean_str),
  caption_txt  = paste0(
    "Q4 (\u2265", sprintf("%.1f", q_mean[4]),
    "%) = Zona Inti Persisten: 25% piksel dengan rata-rata tutupan tertinggi  |  ",
    "Klasifikasi: 4 kelas kuantil berbasis distribusi data  |  ",
    "Sumber: Analisis citra satelit"
  )
)

out1 <- file.path(output_dir_i, "Peta1_Mean_Tutupan_A4.png")
ggsave(out1, p1, width = 210/25.4, height = 297/25.4,
       dpi = 500, units = "in", bg = "white")
cat(sprintf("  [OK] %s\n\n", basename(out1)))

# ==============================================================================
# 12. PRODUK 2 — PETA CV (A4 Portrait)
# ==============================================================================
cat("--- [6] Render Peta CV ---\n")

p2 <- buat_peta(
  df           = df_cv,
  palet        = PAL_CV,
  nama_legenda = "Koefisien variasi tutupan lamun (%)",
  judul        = "Koefisien Variasi Tutupan Lamun \u2014 Pulau Osi",
  subjudul     = paste0("Analisis temporal 2022\u20132025  \u2022  ",
                        "n = 24 periode bimonthly  \u2022  ", stat_cv_str),
  caption_txt  = paste0(
    "Q4 (\u2265", sprintf("%.1f", q_cv[4]),
    "%) = Zona Sangat Fluktuatif: 25% piksel dengan variabilitas tertinggi  |  ",
    "Klasifikasi: 4 kelas kuantil berbasis distribusi data  |  ",
    "Sumber: Analisis citra satelit"
  )
)

out2 <- file.path(output_dir_i, "Peta2_CV_Tutupan_A4.png")
ggsave(out2, p2, width = 210/25.4, height = 297/25.4,
       dpi = 500, units = "in", bg = "white")
cat(sprintf("  [OK] %s\n\n", basename(out2)))

# ==============================================================================
# 13. PRODUK 3 — PANEL 2-PETA (A4 Landscape)
# ==============================================================================
cat("--- [7] Render Panel 2-Peta ---\n")

p1p <- buat_peta(df_mean, PAL_MEAN,
                 "Rata-rata tutupan (%)",
                 "(A)  Rata-rata Tutupan",
                 sprintf("Q75=%.1f%%  \u25ba  Zona Inti Persisten", q_mean[4]),
                 NULL, base_size = 8)

p2p <- buat_peta(df_cv,  PAL_CV,
                 "Koefisien variasi (%)",
                 "(B)  Koefisien Variasi",
                 sprintf("Q75=%.1f%%  \u25ba  Zona Sangat Fluktuatif", q_cv[4]),
                 NULL, base_size = 8)

p3_grid <- cowplot::plot_grid(p1p, p2p, ncol = 2,
                              rel_widths = c(1, 1), align = "hv")

p3_final <- cowplot::ggdraw(p3_grid) +
  cowplot::draw_label(
    "Analisis Spasial Persistensi & Variabilitas Tutupan Lamun \u2014 Pulau Osi (2022\u20132025)",
    x = 0.5, y = 0.987, hjust = 0.5, vjust = 1,
    size = 11, fontface = "bold", color = "gray8"
  ) +
  cowplot::draw_label(
    paste0(
      "(A) Q4 \u2265", sprintf("%.1f", q_mean[4]),
      "% = Zona Inti Persisten    ",
      "(B) Q4 \u2265", sprintf("%.1f", q_cv[4]),
      "% = Zona Sangat Fluktuatif  |  ",
      "Klasifikasi 4 kelas kuantil  |  Sumber: Analisis citra satelit"
    ),
    x = 0.5, y = 0.012, hjust = 0.5, vjust = 0,
    size = 6.5, color = "gray40"
  )

out3 <- file.path(output_dir_i, "Peta3_Panel_Mean_CV_A4Landscape.png")
ggsave(out3, p3_final, width = 297/25.4, height = 210/25.4,
       dpi = 500, units = "in", bg = "white")
cat(sprintf("  [OK] %s\n\n", basename(out3)))

# ==============================================================================
# 14. PRODUK 4 — PETA OVERLAY (A4 Portrait)
# ==============================================================================
cat("--- [8] Render Peta Overlay ---\n")

LBL_FLUKT <- sprintf("Zona Sangat Fluktuatif (CV \u2265 %.1f%%)", q_cv[4])
cols_ovl  <- setNames(PAL_MEAN, levels(df_mean$kelas))

# Baris dummy untuk entry legenda zona fluktuatif
df_dummy <- data.frame(x = NA_real_, y = NA_real_, zona = LBL_FLUKT)

p4 <- ggplot() +
  
  # Layer 1: Base Mean
  geom_raster(data = df_mean,
              aes(x = x, y = y, fill = kelas),
              interpolate = FALSE) +
  scale_fill_manual(
    name     = "Rata-rata tutupan lamun (%)",
    values   = cols_ovl,
    na.value = "transparent",
    drop     = FALSE,
    guide    = guide_legend(
      title.position = "top",
      ncol           = 2,
      order          = 1,
      override.aes   = list(color = NA, alpha = 1)
    )
  ) +
  
  # Layer 2: Zona Q4-CV oranye semi-transparan
  geom_raster(data        = df_cv_q4,
              aes(x = x, y = y),
              fill        = COL_OVERLAY,
              alpha       = 0.45,
              interpolate = FALSE,
              inherit.aes = FALSE) +
  
  # Layer dummy: hanya untuk entry legenda oranye
  geom_point(data        = df_dummy,
             aes(x = x, y = y, color = zona),
             size        = 0,
             na.rm       = TRUE,
             inherit.aes = FALSE) +
  scale_color_manual(
    name   = "Lapisan analisis",
    values = setNames(COL_OVERLAY, LBL_FLUKT),
    guide  = guide_legend(
      title.position = "top",
      order          = 2,
      override.aes   = list(shape = 22, size = 4.5,
                            fill  = COL_OVERLAY, color = NA, alpha = 0.55)
    )
  ) +
  
  layer_scalebar("bl") +
  layer_north("br") +
  # *** FIX: sama seperti peta lain ***
  coord_sf(crs = sf::st_crs(4326), expand = FALSE) +
  labs(
    title    = "Overlay Persistensi & Variabilitas \u2014 Pulau Osi",
    subtitle = sprintf(
      "2022\u20132025  \u2022  n=24  \u2022  Persisten=%.1f%% piksel  |  Fluktuatif=%.1f%% piksel",
      n_persisten/n_total*100, n_fluktuatif/n_total*100
    ),
    caption  = paste0(
      "Base: rata-rata tutupan (4 kelas kuantil hijau)  |  ",
      "Oranye = Zona Sangat Fluktuatif (Q4 CV \u2265",
      sprintf("%.1f", q_cv[4]), "%)  |  ",
      "Hijau pekat (Q4) tanpa oranye = tutupan tinggi + stabil  |  ",
      "Sumber: Analisis citra satelit"
    )
  ) +
  tema_peta(9)

out4 <- file.path(output_dir_i, "Peta4_Overlay_Persisten_Fluktuatif_A4.png")
ggsave(out4, p4, width = 210/25.4, height = 297/25.4,
       dpi = 500, units = "in", bg = "white")
cat(sprintf("  [OK] %s\n\n", basename(out4)))

# ==============================================================================
# 15. RINGKASAN
# ==============================================================================
cat("============================================================\n")
cat(" SELESAI — 4 Produk Kartografi\n")
cat(sprintf(" Folder: %s\n", output_dir_i))
cat("------------------------------------------------------------\n")
cat(sprintf("  [1] %s\n", basename(out1)))
cat(sprintf("  [2] %s\n", basename(out2)))
cat(sprintf("  [3] %s\n", basename(out3)))
cat(sprintf("  [4] %s\n", basename(out4)))
cat("------------------------------------------------------------\n")
cat("  Threshold Q75 (data-driven):\n")
cat(sprintf("    Mean \u2265 %.2f%% = Zona Inti Persisten   (%.1f%% piksel)\n",
            q_mean[4], n_persisten/n_total*100))
cat(sprintf("    CV   \u2265 %.2f%% = Zona Fluktuatif      (%.1f%% piksel)\n",
            q_cv[4],   n_fluktuatif/n_total*100))
cat("============================================================\n")