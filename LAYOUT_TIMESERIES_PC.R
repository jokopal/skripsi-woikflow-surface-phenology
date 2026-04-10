################################################################################
# LAYOUT PETA RUNTUN WAKTU TUTUPAN LAMUN — PULAU OSI (2022–2025)
# Format  : A4 Landscape (297×210 mm) @ 300 DPI
# Grid    : 4 Baris (Tahun) × 6 Kolom (Bimonth) = 24 Panel
# Raster  : 1_PersentaseLamun.tif … 24_PersentaseLamun.tif
# Simbologi: hijau pucat (#87ff87, 0%) → hijau pekat (#0c350c, 100%)
################################################################################

# ==============================================================================
# 0. LIBRARY
# ==============================================================================
pkgs <- c("terra", "ggplot2", "dplyr", "scales")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}))

library(terra)
library(ggplot2)
library(dplyr)
library(scales)

# ==============================================================================
# 1. KONFIGURASI PATH — DARI MASTER SCRIPT
# ==============================================================================
# Variabel yang HARUS tersedia dari Master Script:
#   - out_ts_regress   : folder output time-series regresi (berisi raster 1-24)
#   - out_lsp_analysis : folder output analisis STL/LSP (berisi CSV lengkap)
#   - out_layout_map   : folder output layout peta

raster_dir <- file.path(out_ts_regress, "maps")
csv_path   <- file.path(out_lsp_analysis, "timeseries_diagnostics/Data_TimeSeries_Lengkap.csv")

# Output folder
output_dir_j <- out_layout_map
dir.create(output_dir_j, showWarnings = FALSE, recursive = TRUE)

output_png <- file.path(output_dir_j, "Peta_TimeSeries_Lamun_A4.png")
output_pdf <- file.path(output_dir_j, "Peta_TimeSeries_Lamun_A4.pdf")

cat("   → Input raster dir:", raster_dir, "\n")
cat("   → Input CSV:", basename(csv_path), "\n")

# ==============================================================================
# 2. FUNGSI NAMA RASTER — DIPERBAIKI
#    Konvensi aktual: {panel_id}_PersentaseLamun.tif
#    panel_id = urut 1-24 sesuai baris CSV (Year ASC, BiMonth ASC)
# ==============================================================================
nama_raster <- function(panel_id) {
  sprintf("%d_PersentaseLamun.tif", panel_id)
}

# Resolusi agregasi per panel (turunkan bila RAM terbatas)
MAX_PX_PER_PANEL <- 500

# ==============================================================================
# 3. LOAD CSV & METADATA 24 PANEL
# ==============================================================================
cat("============================================================\n")
cat(" LAYOUT PETA RUNTUN WAKTU TUTUPAN LAMUN\n")
cat("============================================================\n\n")
cat("--- [1] Memuat metadata CSV ---\n")

df_csv <- read.csv(csv_path) %>%
  dplyr::mutate(Date = as.Date(Date)) %>%
  dplyr::arrange(Year, BiMonth) %>%
  dplyr::mutate(
    panel_id    = dplyr::row_number(),   # 1-24, urut tahun-bimonth
    date_str    = format(Date, "%Y-%m-%d"),
    start_month = (BiMonth - 1L) * 2L + 1L,

    # Label periode bimonth (bahasa Indonesia)
    bi_lbl = dplyr::case_when(
      BiMonth == 1 ~ "Jan\u2013Feb",
      BiMonth == 2 ~ "Mar\u2013Apr",
      BiMonth == 3 ~ "Mei\u2013Jun",
      BiMonth == 4 ~ "Jul\u2013Agu",
      BiMonth == 5 ~ "Sep\u2013Okt",
      BiMonth == 6 ~ "Nov\u2013Des"
    ),

    # Label strip: baris-1 = "Jan–Feb 2022"  baris-2 = "τ̄ = 65.8%"
    facet_lbl = paste0(bi_lbl, " ", Year,
                       "\n\u03c4\u0305 = ", sprintf("%.1f", Tutupan), "%"),

    # Path raster lengkap
    raster_file = file.path(raster_dir, nama_raster(panel_id))
  )

# Verifikasi
n_exist <- sum(file.exists(df_csv$raster_file))
cat(sprintf("  Raster ditemukan : %d / 24\n", n_exist))

if (n_exist < 24) {
  miss <- df_csv$raster_file[!file.exists(df_csv$raster_file)]
  cat("  Tidak ditemukan  :\n")
  invisible(lapply(miss, function(f) cat(sprintf("    - %s\n", basename(f)))))
}

if (n_exist == 0) stop(
  "\n[ERROR] Semua raster tidak ditemukan di:\n  ", raster_dir,
  "\n  Pastikan nama file sesuai: 1_PersentaseLamun.tif ... 24_PersentaseLamun.tif\n"
)
cat("\n")

# ==============================================================================
# 4. SIMBOLOGI (dari QML: singlebandpseudocolor, INTERPOLATED, 5 stop)
# ==============================================================================
QML_VAL <- c(  0,   25,   50,   75,  100)
QML_COL <- c("#87ff87", "#68cd68", "#499a49", "#2a682a", "#0c350c")
QML_RES <- scales::rescale(QML_VAL, to = c(0, 1))

# ==============================================================================
# 5. REFERENSI RASTER — EXTENT & SCALEBAR
# ==============================================================================
cat("--- [2] Menghitung extent & scalebar ---\n")

idx_first <- which(file.exists(df_csv$raster_file))[1]
r_ref     <- terra::rast(df_csv$raster_file[idx_first])
ev        <- as.vector(terra::ext(r_ref))
X0 <- ev[1]; X1 <- ev[2]; Y0 <- ev[3]; Y1 <- ev[4]

n_row  <- terra::nrow(r_ref)
n_col  <- terra::ncol(r_ref)
agg_f  <- max(1L, as.integer(ceiling(max(n_row, n_col) / MAX_PX_PER_PANEL)))
is_geo <- terra::is.lonlat(r_ref)
lat_c  <- (Y0 + Y1) / 2

# Panjang scalebar ≈ 20% lebar peta
if (is_geo) {
  km_per_deg <- 111.32 * cos(lat_c * pi / 180)
  map_km     <- (X1 - X0) * km_per_deg
  sc_km      <- max(0.5, round(map_km * 0.20 / 0.5) * 0.5)
  sc_len     <- sc_km / km_per_deg
  sc_lbl     <- paste0(sc_km, " km")
  crs_lbl    <- "WGS 84 (geografis)"
} else {
  map_m  <- (X1 - X0)
  sc_m   <- signif(map_m * 0.20, 2)
  sc_len <- sc_m
  sc_lbl <- ifelse(sc_m >= 1000,
                   paste0(round(sc_m / 1000, 1), " km"),
                   paste0(sc_m, " m"))
  crs_lbl <- "Proyeksi (meter)"
}

# Koordinat scalebar (pojok kiri-bawah tiap panel)
SB_X0   <- X0 + (X1 - X0) * 0.04
SB_X1   <- SB_X0 + sc_len
SB_Y    <- Y0 + (Y1 - Y0) * 0.042
SB_YTXT <- Y0 + (Y1 - Y0) * 0.095
SB_TICK <- (Y1 - Y0) * 0.015

cat(sprintf("  CRS      : %s\n", crs_lbl))
cat(sprintf("  Extent   : X [%.4f, %.4f]  Y [%.4f, %.4f]\n", X0, X1, Y0, Y1))
cat(sprintf("  Raster   : %d × %d px → agregasi ×%d\n", n_col, n_row, agg_f))
cat(sprintf("  Scalebar : %s\n\n", sc_lbl))

# ==============================================================================
# 6. LOAD SEMUA RASTER → SATU DATA FRAME
# ==============================================================================
cat("--- [3] Memuat 24 raster ke dataframe ---\n")

df_all <- do.call(rbind, lapply(seq_len(nrow(df_csv)), function(i) {
  fpath <- df_csv$raster_file[i]
  lbl   <- df_csv$facet_lbl[i]

  if (!file.exists(fpath)) {
    cat(sprintf("  [--] Panel %2d %-18s → tidak ada\n",
                df_csv$panel_id[i], df_csv$bi_lbl[i]))
    return(data.frame(x = NA_real_, y = NA_real_, value = NA_real_,
                      facet_lbl = lbl, stringsAsFactors = FALSE))
  }

  r <- terra::rast(fpath)
  if (agg_f > 1) r <- terra::aggregate(r, fact = agg_f, fun = "mean", na.rm = TRUE)

  df        <- terra::as.data.frame(r, xy = TRUE)
  names(df)[3] <- "value"
  df        <- df[!is.na(df$value), , drop = FALSE]
  df$facet_lbl <- lbl

  cat(sprintf("  [OK] Panel %2d %-18s → %s px  x\u0305=%.1f%%\n",
              df_csv$panel_id[i], df_csv$bi_lbl[i],
              format(nrow(df), big.mark = ","),
              mean(df$value, na.rm = TRUE)))
  df
}))

# Pastikan urutan facet = urutan waktu (Year ASC, BiMonth ASC), bukan alfabet
df_all$facet_lbl <- factor(df_all$facet_lbl, levels = df_csv$facet_lbl)

cat(sprintf("\n  Total baris dataframe : %s\n\n",
            format(nrow(df_all), big.mark = ",")))

# ==============================================================================
# 7. SCALEBAR LAYER (annotate → muncul seragam di semua panel)
# ==============================================================================
layer_sb <- list(
  # Garis horizontal
  annotate("segment",
           x = SB_X0, xend = SB_X1, y = SB_Y, yend = SB_Y,
           color = "black", linewidth = 0.65),
  # Tick kiri
  annotate("segment",
           x = SB_X0, xend = SB_X0,
           y = SB_Y - SB_TICK, yend = SB_Y + SB_TICK,
           color = "black", linewidth = 0.55),
  # Tick kanan
  annotate("segment",
           x = SB_X1, xend = SB_X1,
           y = SB_Y - SB_TICK, yend = SB_Y + SB_TICK,
           color = "black", linewidth = 0.55),
  # Label teks
  annotate("label",
           x     = (SB_X0 + SB_X1) / 2,
           y     = SB_YTXT,
           label = sc_lbl,
           size  = 1.9, fontface = "bold",
           fill  = "white", color = "black",
           label.size    = 0,
           label.padding = unit(0.05, "cm"))
)

# ==============================================================================
# 8. RENDER PLOT UTAMA
# ==============================================================================
cat("--- [4] Merender plot ---\n")

p_main <- ggplot(df_all, aes(x = x, y = y, fill = value)) +

  geom_raster(interpolate = FALSE, na.rm = TRUE) +

  scale_fill_gradientn(
    name   = "Persentase Tutupan Lamun (%)",
    colors = QML_COL,
    values = QML_RES,
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    labels = c("0%", "25%", "50%", "75%", "100%"),
    na.value = "white",
    guide  = guide_colorbar(
      direction       = "horizontal",
      title.position  = "top",
      title.hjust     = 0.5,
      barwidth        = unit(8, "cm"),
      barheight       = unit(0.45, "cm"),
      frame.colour    = "gray25",
      frame.linewidth = 0.5,
      ticks.colour    = "gray25",
      ticks.linewidth = 0.5,
      label.theme     = element_text(size = 7.5, color = "gray10"),
      title.theme     = element_text(size = 8.5, face = "bold", color = "gray10")
    )
  ) +

  # 4 baris × 6 kolom, kiri→kanan = Jan–Feb s/d Nov–Des, atas→bawah = 2022→2025
  facet_wrap(~facet_lbl, nrow = 4, ncol = 6) +

  coord_equal(expand = FALSE) +

  layer_sb +

  labs(
    title    = "Peta Runtun Waktu Tutupan Lamun \u2014 Pulau Osi (2022\u20132025)",
    subtitle = paste0(
      "Resolusi temporal: bimonthly (6 periode/tahun, 24 panel total)  \u2022  ",
      "Hijau pucat = 0%  \u2192  Hijau pekat = 100%  \u2022  ",
      crs_lbl
    ),
    caption = paste0(
      "\u03c4\u0305 = rata-rata tutupan per periode (sumber: tabel statistik)  \u2022  ",
      "Scalebar: ", sc_lbl, " (seragam semua panel)  \u2022  ",
      "Sumber: Analisis citra satelit"
    )
  ) +

  theme_bw(base_size = 8) +
  theme(
    # Judul
    plot.title    = element_text(size = 11, face = "bold", hjust = 0.5,
                                 margin = margin(t = 3, b = 1, unit = "mm")),
    plot.subtitle = element_text(size = 7,  color = "gray35", hjust = 0.5,
                                 margin = margin(t = 0, b = 2, unit = "mm")),
    plot.caption  = element_text(size = 5.5, color = "gray50", hjust = 0.5,
                                 margin = margin(t = 1, b = 0, unit = "mm")),

    # Strip (label atas panel: periode + rata-rata)
    strip.background = element_rect(fill = "gray93", color = "gray40",
                                    linewidth = 0.3),
    strip.text = element_text(size = 6.2, face = "bold", lineheight = 1.2,
                              color = "gray8",
                              margin = margin(t = 2, b = 2, l = 1, r = 1,
                                             unit = "mm")),

    # Panel
    panel.background = element_rect(fill = "white", color = NA),
    panel.border     = element_rect(fill = NA, color = "gray40", linewidth = 0.3),
    panel.grid       = element_blank(),
    panel.spacing    = unit(1.2, "mm"),

    # Axis → sembunyikan koordinat
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),

    # Legenda tunggal di bawah
    legend.position   = "bottom",
    legend.box        = "horizontal",
    legend.margin     = margin(t = 1, b = 2, unit = "mm"),
    legend.background = element_rect(fill = "white", color = NA),

    # Margin kanvas
    plot.margin     = margin(t = 4, r = 5, b = 3, l = 5, unit = "mm"),
    plot.background = element_rect(fill = "white", color = NA)
  )

cat("  [OK] Selesai.\n\n")

# ==============================================================================
# 9. SIMPAN OUTPUT — A4 LANDSCAPE 300 DPI
# ==============================================================================
cat("--- [5] Menyimpan output ---\n")

W_IN <- 297 / 25.4   # 11.69 inch
H_IN <- 210 / 25.4   #  8.27 inch

cat(sprintf("  PNG: %s\n", output_png))
ggsave(output_png, plot = p_main,
       width = W_IN, height = H_IN,
       dpi = 300, units = "in", bg = "white")

tryCatch({
  cat(sprintf("  PDF: %s\n", output_pdf))
  ggsave(output_pdf, plot = p_main,
         width = W_IN, height = H_IN,
         device = cairo_pdf, units = "in", bg = "white")
  cat("  [OK] PDF berhasil.\n")
}, error = function(e) {
  cat(sprintf("  [!] PDF dilewati: %s\n", conditionMessage(e)))
})

# ==============================================================================
# 10. RINGKASAN
# ==============================================================================
cat("\n============================================================\n")
cat(" SELESAI\n")
cat(sprintf("  PNG          : %s\n", output_png))
cat(sprintf("  PDF          : %s\n", output_pdf))
cat(sprintf("  Kanvas       : 297 \u00d7 210 mm (A4 Landscape)\n"))
cat(sprintf("  Resolusi     : 500 DPI (\u2248%.0f \u00d7 %.0f px)\n",
            W_IN * 300, H_IN * 300))
cat(sprintf("  Grid         : 4 baris (tahun) \u00d7 6 kolom (bimonth)\n"))
cat(sprintf("  Scalebar     : %s (seragam)\n", sc_lbl))
cat(sprintf("  Raster dimuat: %d / 24\n", n_exist))
cat("============================================================\n")
