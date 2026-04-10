################################################################################
# SCRIPT F: STL DECOMPOSITION & PHENOLOGY EXTRACTION
################################################################################

library(terra)
library(ggplot2)
library(dplyr)
library(tidyr)
library(lubridate)
library(zoo)
library(gridExtra)
library(gtable)
library(grid)
library(ggnewscale)

# ==============================================================================
# KONFIGURASI DIREKTORI & PARAMETER
# ==============================================================================
input_tif_dir  <- file.path(out_ts_regress, "maps")
output_dir_f   <- out_lsp_analysis

map_dir     <- file.path(output_dir_f, "spatial_maps")
ts_plot_dir <- file.path(output_dir_f, "timeseries_diagnostics")
pheno_dir   <- file.path(output_dir_f, "phenology_plots")

for (d in c(map_dir, ts_plot_dir, pheno_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("╔═══════════════════════════════════════════════════════════════════════════╗\n")
cat("║         SCRIPT F: ANALISIS FENOLOGI LAMUN (STL + SPLINE)                  ║\n")
cat("╚═══════════════════════════════════════════════════════════════════════════╝\n\n")

# ==============================================================================
# KONSTANTA & HELPER FUNCTIONS
# ==============================================================================

# Label BiMonth — konstant karena definisi periode bimonthly tidak berubah
bln_lbl      <- c("Jan-Feb", "Mar-Apr", "Mei-Jun", "Jul-Agt", "Sep-Okt", "Nov-Des")
get_x_labels <- function(breaks) bln_lbl[((breaks - 1) %% 6) + 1]

# Tema Standar ggplot2
tema_standar <- theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 13),
    plot.subtitle    = element_text(color = "gray35", size = 10),
    panel.grid.minor = element_blank()
  )

theme_fix_legend <- theme(
  legend.position = "bottom",
  legend.box = "horizontal",
  legend.margin = margin(t = 5, b = 5),
  legend.box.margin = margin(5, 5, 5, 5),
  plot.margin = margin(10, 20, 10, 20)
)

# Palet warna metrik fenologi — konsisten di seluruh plot
col_metrik <- c(
  "SOS (Start of Season)" = "forestgreen",
  "POS (Peak Season)"     = "darkorange",
  "EOS (End of Season)"   = "firebrick"
)
shp_metrik <- c(
  "SOS (Start of Season)" = 17,
  "POS (Peak Season)"     = 15,
  "EOS (End of Season)"   = 19
)

# ==============================================================================
# PETA SPASIAL (Mean & CV) — Prasyarat sebelum analisis temporal
# ==============================================================================
cat("PREPROCESSING: Produksi Peta Spasial (Mean & CV)...\n")

tif_files    <- list.files(input_tif_dir, pattern = "\\.tif$", full.names = TRUE)
file_indices <- as.numeric(stringr::str_extract(basename(tif_files), "^[0-9]+"))
if (!any(is.na(file_indices))) tif_files <- tif_files[order(file_indices)]

master_grid  <- rast(tif_files[1])
aligned_list <- list(master_grid)
for (i in 2:length(tif_files)) {
  tmp <- rast(tif_files[i])
  if (!ext(tmp) == ext(master_grid)) tmp <- resample(tmp, master_grid, method = "bilinear")
  aligned_list[[i]] <- tmp
}
img_stack <- rast(aligned_list)

mean_map <- app(img_stack, mean, na.rm = TRUE)
sd_map   <- app(img_stack, sd,   na.rm = TRUE)
cv_map   <- (sd_map / mean_map) * 100
cv_map[mean_map == 0] <- 0

writeRaster(mean_map, file.path(map_dir, "1_Peta_Mean_Tutupan.tif"),   overwrite = TRUE)
writeRaster(cv_map,   file.path(map_dir, "2_Peta_CV_Stabilitas.tif"),  overwrite = TRUE)

rast_to_df <- function(r, var_name) {
  df <- as.data.frame(r, xy = TRUE)
  colnames(df)[3] <- var_name
  na.omit(df)
}

p_mean <- ggplot(rast_to_df(mean_map, "Tutupan"),
                 aes(x = x, y = y, fill = Tutupan)) +
  geom_raster() +
  scale_fill_viridis_c(option = "viridis", name = "Tutupan (%)") +
  coord_fixed() + theme_minimal(base_size = 12) +
  theme_fix_legend +
  labs(title    = "Peta Rata-rata Kerapatan Spasial",
       subtitle = "Estimasi agregat temporal 2022-2025") +
  theme(axis.text = element_blank(), axis.title = element_blank(),
        panel.grid = element_blank())
ggsave(file.path(map_dir, "1_Plot_Mean_Map.png"),
       p_mean, width = 9, height = 7, bg = "white", dpi = 300, limitsize = FALSE)

p_cv <- ggplot(rast_to_df(cv_map, "CV") %>% mutate(CV = pmin(CV, 100)),
               aes(x = x, y = y, fill = CV)) +
  geom_raster() +
  scale_fill_viridis_c(option = "magma", name = "CV (%)") +
  coord_fixed() + theme_minimal(base_size = 12) +
  theme_fix_legend +
  labs(title    = "Peta Koefisien Variasi (Stabilitas Habitat)",
       subtitle = "Area terang = fluktuasi temporal tinggi") +
  theme(axis.text = element_blank(), axis.title = element_blank(),
        panel.grid = element_blank())
ggsave(file.path(map_dir, "2_Plot_CV_Map.png"),
       p_cv, width = 9, height = 7, bg = "white", dpi = 300, limitsize = FALSE)

cat("   ✓ Peta spasial tersimpan.\n\n")


cat("═══════════════════════════════════════════════════════════════════════════\n")
cat("BABAK 1: DEKOMPOSISI SINYAL (STL)\n")
cat("═══════════════════════════════════════════════════════════════════════════\n")

mean_temporal <- global(img_stack, "mean", na.rm = TRUE)[, 1]
dates <- seq(
  as.Date(paste(start_year, start_month, "01", sep = "-")),
  by = "2 months",
  length.out = length(mean_temporal)
)

df_ts <- data.frame(
  ID      = seq_along(mean_temporal),
  Date    = dates,
  Tutupan = mean_temporal
)
df_ts$Year    <- year(df_ts$Date)
df_ts$BiMonth <- rep(1:6, length.out = nrow(df_ts))

ts_obj  <- ts(df_ts$Tutupan, start = c(start_year, 1), frequency = freq_ts)
stl_res <- stl(ts_obj, s.window = "periodic")

df_ts$Trend     <- as.numeric(stl_res$time.series[, "trend"])
df_ts$Seasonal  <- as.numeric(stl_res$time.series[, "seasonal"])
df_ts$Remainder <- as.numeric(stl_res$time.series[, "remainder"])
df_ts$Smoothed  <- df_ts$Trend + df_ts$Seasonal   # bebas residu

cat("   ✓ STL selesai: 24 titik bimonthly dengan Trend + Seasonal.\n")
cat("   ✓ Smoothed = Trend + Seasonal (bebas residu).\n\n")

cat("\n═══════════════════════════════════════════════════════════════════════════\n")
cat("BABAK 2: EKSTRAKSI FENOLOGI (FIRST DERIVATIVE BIMONTHLY STL)\n")
cat("═══════════════════════════════════════════════════════════════════════════\n")

# 2A. Overlay Periodiktologi Bimonthly (Agregasi 4 tahun → 6 titik)
clim_base <- df_ts %>%
  group_by(BiMonth) %>%
  summarise(Mean_Smoothed = mean(Smoothed, na.rm = TRUE), .groups = "drop")

cat("   ✓ Overlay Periodiktologi Bimonthly (rata-rata 4 tahun):\n")
for (i in 1:6) {
  cat(sprintf("     BiMonth %d (%s): %.2f%%\n", 
              i, bln_lbl[i], clim_base$Mean_Smoothed[i]))
}

# 2B. First Derivative Bimonthly — Selisih tutupan antar periode
# Konversi: 1 BiMonth = 52.143/6 = 8.69 minggu
# SUMBER TUNGGAL — jangan re-komputasi di hilir
minggu_per_bimonth <- 52.143 / 6

clim_base$Deriv1_bm <- c(
  diff(clim_base$Mean_Smoothed) / minggu_per_bimonth,   # BiMonth 1-5
  (clim_base$Mean_Smoothed[6] - clim_base$Mean_Smoothed[5]) / minggu_per_bimonth  # BiMonth 6
)

cat("\n   ✓ First Derivative Bimonthly (%/minggu):\n")
for (i in 1:6) {
  cat(sprintf("     BiMonth %d: %+.4f %%/minggu\n", i, clim_base$Deriv1_bm[i]))
}

# 2C. Ekstraksi Metrik Fenologi (Rule Base)
# SUMBER TUNGGAL — variabel fenologi dihitung sekali di sini, digunakan di semua plot

# POS: BiMonth dengan nilai Mean_Smoothed tertinggi
pos_bm  <- clim_base$BiMonth[which.max(clim_base$Mean_Smoothed)]
pos_val <- clim_base$Mean_Smoothed[clim_base$BiMonth == pos_bm]

# SOS: BiMonth dengan akselerasi tertinggi (Deriv1_bm max) SEBELUM POS
search_sos_bm <- clim_base %>% filter(BiMonth < pos_bm)
if (nrow(search_sos_bm) == 0) {
  search_sos_bm <- clim_base %>% filter(BiMonth > pos_bm)  # Wrap-around
}
sos_bm  <- search_sos_bm$BiMonth[which.max(search_sos_bm$Deriv1_bm)]
sos_val <- clim_base$Mean_Smoothed[clim_base$BiMonth == sos_bm]

# EOS: BiMonth dengan penurunan tercepat (Deriv1_bm min) SETELAH POS
search_eos_bm <- clim_base %>% filter(BiMonth > pos_bm)
if (nrow(search_eos_bm) == 0) {
  search_eos_bm <- clim_base %>% filter(BiMonth < pos_bm)  # Wrap-around
}
eos_bm  <- search_eos_bm$BiMonth[which.min(search_eos_bm$Deriv1_bm)]
eos_val <- clim_base$Mean_Smoothed[clim_base$BiMonth == eos_bm]

cat("\n   ✓ METRIK FENOLOGI (Rule Base dari Derivatif Bimonthly STL):\n")
cat(sprintf("     → SOS (Start of Season): BiMonth %d (%s) | %.2f%% | Deriv: %+.4f %%/minggu\n",
            sos_bm, bln_lbl[sos_bm], sos_val, clim_base$Deriv1_bm[sos_bm]))
cat(sprintf("     → POS (Peak of Season) : BiMonth %d (%s) | %.2f%% | (Puncak tertinggi)\n",
            pos_bm, bln_lbl[pos_bm], pos_val))
cat(sprintf("     → EOS (End of Season)  : BiMonth %d (%s) | %.2f%% | Deriv: %+.4f %%/minggu\n",
            eos_bm, bln_lbl[eos_bm], eos_val, clim_base$Deriv1_bm[eos_bm]))

cat("\n═══════════════════════════════════════════════════════════════════════════\n")
cat("BABAK 3: KALENDER FENOLOGI (SPLINE POST-EXTRACTION)\n")
cat("═══════════════════════════════════════════════════════════════════════════\n")

# 3A. Replikasi 3x untuk menghindari edge-effect
clim_3x <- data.frame(
  Bulan_Ke = 1:18,
  Label    = rep(bln_lbl, 3),
  Nilai    = rep(clim_base$Mean_Smoothed, 3)
)

# 3B. Cubic Spline Monotonik (monoH.FC — mencegah overshooting)
f_spline <- splinefun(clim_3x$Bulan_Ke, clim_3x$Nilai, method = "monoH.FC")

# 3C. Generate 52 titik per siklus (resolusi mingguan)
N_SPLINE_WEEKLY <- 52
N_SPLINE <- 3 * N_SPLINE_WEEKLY  # 156 titik untuk 3 siklus
minggu_seq <- seq(1, 18, length.out = N_SPLINE)
df_smooth_3x <- data.frame(Waktu = minggu_seq, Tutupan = f_spline(minggu_seq))

# 3D. Hitung turunan pertama dari spline (laju perubahan per minggu)
# SUMBER TUNGGAL — jangan re-komputasi di hilir
df_smooth_3x$Deriv1 <- c(NA, diff(df_smooth_3x$Tutupan) /
                           (diff(df_smooth_3x$Waktu) * minggu_per_bimonth))
df_smooth_3x$Deriv1[1] <- df_smooth_3x$Deriv1[2]

cat(sprintf("   ✓ Spline interpolasi: %d titik mingguan (3 siklus)\n", N_SPLINE))
cat(sprintf("   ✓ Resolusi per siklus: %d titik (setara 52 minggu/tahun)\n", N_SPLINE_WEEKLY))

# 3E. Laju per-minggu pada titik SOS, POS, EOS (dari spline)
# Fungsi untuk mendapatkan laju di titik fenologi tertentu
get_deriv_at <- function(bm) {
  approx(df_smooth_3x$Waktu, df_smooth_3x$Deriv1, xout = bm + 6)$y
}

# Hitung laju spline di titik-titik fenologi yang sudah diekstraksi di BABAK 2
sos_deriv <- get_deriv_at(sos_bm)
pos_deriv <- get_deriv_at(pos_bm)
eos_deriv <- get_deriv_at(eos_bm)

cat("\n   ✓ Laju perubahan mingguan (dari spline) di titik fenologi:\n")
cat(sprintf("     SOS (BiMonth %d): %+.4f %%/minggu\n", sos_bm, sos_deriv))
cat(sprintf("     POS (BiMonth %d): %+.4f %%/minggu\n", pos_bm, pos_deriv))
cat(sprintf("     EOS (BiMonth %d): %+.4f %%/minggu\n", eos_bm, eos_deriv))
sos_deriv <- get_deriv_at(sos_bm)
pos_deriv <- get_deriv_at(pos_bm)
eos_deriv <- get_deriv_at(eos_bm)

cat("\n   ✓ Laju perubahan mingguan (dari Spline):\n")
cat(sprintf("     → SOS: %+.4f %%/minggu\n", sos_deriv))
cat(sprintf("     → POS: %+.4f %%/minggu\n", pos_deriv))
cat(sprintf("     → EOS: %+.4f %%/minggu\n", eos_deriv))

# 3G. Konsistensi antar tahun (Pearson r)
df_wide  <- df_ts %>%
  dplyr::select(BiMonth, Year, Smoothed) %>%
  pivot_wider(names_from = Year, values_from = Smoothed, names_prefix = "Th_")
cor_mat  <- cor(df_wide[, -1], use = "pairwise.complete.obs", method = "pearson")
mean_cor <- mean(cor_mat[upper.tri(cor_mat)])

cat(sprintf("\n   ✓ Konsistensi antar tahun (Pearson r): %.3f\n", mean_cor))

# Export data time series lengkap
write.csv(df_ts, file.path(ts_plot_dir, "Data_TimeSeries_Lengkap.csv"), row.names = FALSE)
cat(sprintf("   ✓ CSV tersimpan: Data_TimeSeries_Lengkap.csv\n\n"))

cat("═══════════════════════════════════════════════════════════════════════════\n")
cat("BABAK 4: EKSEKUSI STORYBOARD (VISUALISASI)\n")
cat("═══════════════════════════════════════════════════════════════════════════\n\n")

# ==============================================================================
# PLOT 1: Dekomposisi STL 4-Panel (Raw, Trend, Seasonal, Smoothed)
# ==============================================================================
# Membuktikan bahwa sinyal musiman berhasil diekstrak dengan bersih
cat("PLOT 1: Dekomposisi STL 4-Panel...\n")

p_raw <- ggplot(df_ts, aes(x = Date, y = Tutupan)) +
  geom_line(color = "steelblue", linewidth = 1.0) +
  geom_point(color = "steelblue", size = 2, alpha = 0.7) +
  tema_standar +
  theme_fix_legend +
  labs(title = "Data Raw (Observasi)", x = "", y = "Tutupan (%)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_trend <- ggplot(df_ts, aes(x = Date, y = Trend)) +
  geom_line(color = "darkblue", linewidth = 1.2) +
  tema_standar +
  theme_fix_legend +
  labs(title = "Komponen Tren", x = "", y = "Tren (%)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_seasonal <- ggplot(df_ts, aes(x = Date, y = Seasonal)) +
  geom_line(color = "darkred", linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  tema_standar +
  theme_fix_legend +
  labs(title = "Komponen Musiman", x = "", y = "Musiman (%)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_smoothed <- ggplot(df_ts, aes(x = Date)) +
  geom_point(aes(y = Tutupan), color = "gray60", size = 2.5, alpha = 0.6) +
  geom_line(aes(y = Tutupan), color = "gray80", linewidth = 0.5, alpha = 0.5) +
  geom_line(aes(y = Smoothed, linetype = "Smoothed (Ŷ)"),
            color = "darkgreen", linewidth = 1.2) +
  scale_linetype_manual(name = "", values = c("Smoothed (Ŷ)" = "solid")) +
  scale_x_date(date_breaks = "4 months", date_labels = "%b %Y") +
  tema_standar +
  theme_fix_legend +
  labs(title    = "Smoothed",
       subtitle = "Titik abu = raw | Garis hijau = (Ŷ) (bebas residu)",
       x = "Periode Observasi", y = "Tutupan (%)") +
  theme(axis.text.x    = element_text(angle = 15, hjust = 1, face = "bold"),
        legend.position = "bottom")

ggsave(
  file.path(pheno_dir, "1_Plot_Dekomposisi_STL_4Panel.png"),
  gridExtra::grid.arrange(p_raw, p_trend, p_seasonal, p_smoothed,
                          ncol = 1, heights = c(1, 1, 1, 1.3)),
  width = 11, height = 12, dpi = 300, bg = "white", limitsize = FALSE
)
cat("   ✓ Plot 1 tersimpan.\n")

p_recon <- ggplot(df_ts, aes(x = Date)) +
  geom_point(aes(y = Tutupan), color = "gray60", size = 2.5, alpha = 0.6) +
  geom_line( aes(y = Tutupan), color = "gray80", linewidth = 0.5, alpha = 0.5) +
  geom_line( aes(y = Smoothed, linetype = "Smoothed (Ŷ)"),
             color = "darkgreen", linewidth = 1.2) +
  scale_linetype_manual(name = "", values = c("Smoothed (Ŷ)" = "solid")) +
  scale_x_date(date_breaks = "4 months", date_labels = "%b %Y") +
  tema_standar +
  theme_fix_legend +
  labs(title    = "Smoothed",
       subtitle = "Titik abu = raw | Garis hijau = (Ŷ) bebas residu",
       x = "Periode Observasi", y = "Tutupan (%)") +
  theme(axis.text.x    = element_text(angle = 15, hjust = 1, face = "bold"),
        legend.position = "bottom")

ggsave(
  file.path(pheno_dir, "1_Plot_Dekomposisi_STL_3Panel.png"),
  gridExtra::grid.arrange(p_trend, p_seasonal, p_recon,
                          ncol    = 1,
                          heights = c(1, 1, 1)),
  width = 11, height = 10, dpi = 300, bg = "white", limitsize = FALSE
)
cat("   ✓ Plot 1 tersimpan.\n")

# ==============================================================================
# 6. PLOT 2: Overlay Tahunan + Rata-rata Periodik
# ==============================================================================
cat("STEP 5: Plot 2 — Overlay Tahunan...\n")

p_overlay <- ggplot(df_ts, aes(x = BiMonth, y = Smoothed)) +
  geom_line( aes(group = Year, color = factor(Year)), linewidth = 0.8, alpha = 0.4) +
  geom_point(aes(color = factor(Year)), size = 2, alpha = 0.4) +
  geom_line(data = clim_base,
            aes(x = BiMonth, y = Mean_Smoothed,
                color = "Rata-rata Overlay Periodik"),
            linewidth = 1.8) +
  geom_point(data = clim_base, aes(x = BiMonth, y = Mean_Smoothed),
             shape = 21, fill = "white", color = "black", size = 4, stroke = 1.5) +
  annotate("text",
           x = 5.8, y = max(df_ts$Smoothed, na.rm = TRUE),
           label = "Rata-rata Periodik (Ŷ)",
           hjust = 1, fontface = "italic", size = 3.5) +
  # Label size dihapus untuk menghindari warning
  annotate("label",
           x = 0.7, y = min(df_ts$Smoothed, na.rm = TRUE),
           label = paste0("Pearson r = ", round(mean_cor, 3),
                          "\n(konsistensi antar tahun)"),
           hjust = 0, size = 3.5, fontface = "bold",
           fill = "lightyellow", color = "black") +
  scale_x_continuous(breaks = 1:6, labels = bln_lbl) +
  scale_color_manual(
    name = "",
    values = c(
      "Rata-rata Overlay Periodik" = "black",
      setNames(scales::viridis_pal(option = "turbo")(length(unique(df_ts$Year))),
               as.character(sort(unique(df_ts$Year))))
    )
  ) +
  tema_standar +
  theme_fix_legend +
  labs(
    title    = "Overlay Kurva (Ŷ) Tahunan & Ekstraksi Nilai Tengah",
    subtitle = paste0("6 titik hitam = Rata-rata Periodik → input Smoothing Spline | ",
                      "r = ", round(mean_cor, 3)),
    x = "Periode Dua-Bulanan", y = "Tutupan Smoothed (%)"
  ) +
  theme(legend.position = "bottom")

ggsave(file.path(pheno_dir, "2_Plot_Overlay_Mean_Periodik.png"),
       p_overlay, width = 9, height = 6, dpi = 300, bg = "white", limitsize = FALSE)
cat("   ✓ Plot 2 tersimpan.\n")

# ==============================================================================
# 7. PLOT 3: Ekstraksi Fenologi — Derivatif Bimonthly & Metrik SOS/POS/EOS
# ==============================================================================
cat("STEP 6: Plot 3 — First Derivative Bimonthly & Ekstraksi Metrik (Antiklinal SOS-SOS')...\n")
# CATATAN: Plot ini visualisasi hasil ekstraksi MURNI dari first derivative 
# bimonthly STL (6 titik BELUM displine). Menggunakan LINEAR interpolation 
# dari clim_3x untuk menampilkan kurva antiklinal SOS→POS→EOS→SOS'.

# 7A. Buat data untuk kurva linear dari clim_3x (18 titik replikasi)
# Interpolasi LINEAR (bukan cubic spline) untuk visualisasi yang smooth
n_interp <- 200  # Jumlah titik untuk kurva halus
waktu_interp <- seq(1, 18, length.out = n_interp)
tutupan_interp <- approx(
  x = clim_3x$Bulan_Ke, 
  y = clim_3x$Nilai, 
  xout = waktu_interp,
  method = "linear"  # LINEAR interpolation, bukan spline
)$y

df_kurva_linear <- data.frame(
  Waktu = waktu_interp,
  Tutupan = tutupan_interp
)

# 7B. Buat data derivative dari 6 titik clim_base (BELUM displine)
# Replikasi 3x untuk visualisasi antiklinal
deriv_3x <- data.frame(
  Waktu = rep(1:6, 3) + rep(c(0, 6, 12), each = 6),
  Deriv1_bm = rep(clim_base$Deriv1_bm, 3)
)

# 7C. Tentukan range waktu untuk antiklinal SOS→SOS' (1 siklus penuh)
# Konversi BiMonth ke posisi dalam clim_3x
bm_to_week <- function(bm) (bm - 1) * (52/6) + 1
w_sos <- bm_to_week(sos_bm)
w_pos <- bm_to_week(pos_bm)
w_eos <- bm_to_week(eos_bm)
w_sos_next <- w_sos + 52  # SOS' = SOS + 1 tahun (52 minggu)

# Adjust untuk wrap-around jika perlu
if (w_pos < w_sos) w_pos <- w_pos + 52
if (w_eos < w_pos) w_eos <- w_eos + 52

# Map ke posisi dalam clim_3x (BiMonth space, bukan minggu)
# sos_bm di siklus tengah = sos_bm + 6
pos_antiklinal <- sos_bm + 6
if (pos_bm >= sos_bm) {
  pos_antiklinal_pos <- pos_bm + 6
} else {
  pos_antiklinal_pos <- pos_bm + 12  # wrap ke siklus ketiga
}
if (eos_bm >= sos_bm) {
  pos_antiklinal_eos <- eos_bm + 6
} else {
  pos_antiklinal_eos <- eos_bm + 12  # wrap ke siklus ketiga
}
pos_antiklinal_sos_next <- sos_bm + 12  # SOS' di siklus ketiga

# Filter data untuk range antiklinal (SOS ke SOS')
df_vis_antiklinal <- df_kurva_linear %>%
  filter(Waktu >= pos_antiklinal & Waktu <= pos_antiklinal_sos_next)

# 7D. Scale factor untuk dual-axis (tutupan vs derivative)
scale_fac <- max(clim_base$Mean_Smoothed, na.rm = TRUE) / 
  max(abs(clim_base$Deriv1_bm), na.rm = TRUE)

# 7E. Color mapping
col_map3 <- c(
  "Tutupan Lamun (6 Titik Overlay Periodiktologi, Linear Interp.)" = "darkgreen",
  "Laju Perubahan Bimonthly (Deriv1)" = "steelblue",
  col_metrik
)
shp_map3 <- c(
  "Tutupan Lamun (6 Titik Overlay Periodiktologi, Linear Interp.)" = NA,
  "Laju Perubahan Bimonthly (Deriv1)" = NA,
  shp_metrik
)

# 7F. Markers untuk SOS, POS, EOS di kurva antiklinal
mk_cov <- data.frame(
  x = c(pos_antiklinal, pos_antiklinal_pos, pos_antiklinal_eos),
  y = c(sos_val, pos_val, eos_val),
  Tipe = c("SOS (Start of Season)", "POS (Peak Season)", "EOS (End of Season)")
)
mk_drv <- data.frame(
  x = c(pos_antiklinal, pos_antiklinal_pos, pos_antiklinal_eos),
  y = c(clim_base$Deriv1_bm[sos_bm], 
        clim_base$Deriv1_bm[pos_bm], 
        clim_base$Deriv1_bm[eos_bm]) * scale_fac,
  Tipe = c("SOS (Start of Season)", "POS (Peak Season)", "EOS (End of Season)")
)

# 7G. X-axis breaks untuk antiklinal (label BiMonth yang sesuai)
n_breaks_antiklinal <- 7  # SOS sampai SOS' (1 tahun = 6 BiMonth + 1)
x_breaks_antiklinal <- seq(pos_antiklinal, pos_antiklinal_sos_next, length.out = n_breaks_antiklinal)
# Label dimulai dari SOS
x_labels_antiklinal <- bln_lbl[((seq(sos_bm, sos_bm + 6) - 1) %% 6) + 1]

# 7H. Plot ekstraksi dengan antiklinal SOS-SOS'
p_deriv <- ggplot() +
  # Area derivative (background)
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray50") +
  
  # Line plot derivative (6 titik dari clim_base$Deriv1_bm)
  geom_line(data = deriv_3x %>% filter(Waktu >= pos_antiklinal & Waktu <= pos_antiklinal_sos_next),
            aes(x = Waktu, y = Deriv1_bm * scale_fac,
                color = "Laju Perubahan Bimonthly (Deriv1)"),
            linetype = "solid", linewidth = 1.2) +
  geom_point(data = deriv_3x %>% filter(Waktu >= pos_antiklinal & Waktu <= pos_antiklinal_sos_next),
             aes(x = Waktu, y = Deriv1_bm * scale_fac),
             color = "steelblue", size = 3, shape = 16) +
  
  # Kurva tutupan (linear interpolation dari clim_3x)
  geom_line(data = df_vis_antiklinal,
            aes(x = Waktu, y = Tutupan,
                color = "Tutupan Lamun (6 Titik Overlay Periodiktologi, Linear Interp.)"),
            linewidth = 1.8) +
  
  # Titik Overlay Periodiktologi 6 asli
  geom_point(data = clim_3x %>% filter(Bulan_Ke >= pos_antiklinal & Bulan_Ke <= pos_antiklinal_sos_next),
             aes(x = Bulan_Ke, y = Nilai),
             shape = 21, fill = "white", color = "darkgreen", size = 4, stroke = 1.5) +
  
  # Markers SOS/POS/EOS
  geom_point(data = mk_cov,
             aes(x = x, y = y, color = Tipe, shape = Tipe), size = 5) +
  geom_point(data = mk_drv,
             aes(x = x, y = y, color = Tipe, shape = Tipe), size = 5) +
  
  # Vertical lines untuk SOS/POS/EOS
  geom_vline(xintercept = c(pos_antiklinal, pos_antiklinal_pos, pos_antiklinal_eos),
             linetype = "dashed",
             color = c("forestgreen", "darkorange", "firebrick"),
             alpha = 0.6) +
  
  # Annotations
  annotate("text", x = pos_antiklinal, y = sos_val + 1.5,
           label = paste0("SOS\n", bln_lbl[sos_bm]),
           color = "forestgreen", fontface = "bold", size = 3.5) +
  annotate("text", x = pos_antiklinal_pos, y = pos_val + 1.5,
           label = paste0("POS\n", bln_lbl[pos_bm]),
           color = "darkorange", fontface = "bold", size = 3.5) +
  annotate("text", x = pos_antiklinal_eos, y = eos_val + 1.5,
           label = paste0("EOS\n", bln_lbl[eos_bm]),
           color = "firebrick", fontface = "bold", size = 3.5) +
  annotate("text", x = pos_antiklinal_sos_next, y = sos_val + 1.5,
           label = paste0("SOS'\n", bln_lbl[sos_bm]),
           color = "forestgreen", fontface = "bold", size = 3.5, alpha = 0.7) +
  
  # Scales
  scale_color_manual(name = "", values = col_map3) +
  scale_shape_manual(name = "", values = shp_map3) +
  scale_x_continuous(breaks = x_breaks_antiklinal, 
                     labels = x_labels_antiklinal,
                     expand = c(0.02, 0.02)) +
  scale_y_continuous(
    name = "Persentase Tutupan (%)",
    sec.axis = sec_axis(~ . / scale_fac,
                        name = "Laju Perubahan Bimonthly (% per Minggu)")
  ) +
  
  # Theme
  tema_standar +
  theme_fix_legend +
  guides(
    color = guide_legend(nrow = 2, byrow = TRUE),
    shape = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  theme(
    legend.position = "bottom",
    legend.key.width = unit(1.2, "cm"),
    axis.text.x = element_text(angle = 15, hjust = 1),
    plot.margin = ggplot2::margin(t = 10, r = 25, b = 10, l = 25)
  ) +
  labs(
    title = "Ekstraksi Fenologi: Antiklinal SOS→POS→EOS→SOS' (6 Titik Overlay Periodiktologi, Belum Displine)",
    subtitle = "[KURVA: Linear interpolation dari 6 titik Overlay Periodiktologi] | [DERIVATIVE: Forward difference 6 titik] | [EKSTRAKSI: SOS/POS/EOS dari derivative]"
  )

ggsave(file.path(pheno_dir, "3a_Plot_Derivatif_Bimonthly_Ekstraksi.png"),
       p_deriv, width = 12, height = 7, dpi = 300, bg = "white", limitsize = FALSE)
cat("   ✓ Plot 3 tersimpan.\n")

# =========================
# PANEL 1: f (Tutupan)
# =========================
p_f <- ggplot() +
  geom_line(data = df_vis_antiklinal,
            aes(x = Waktu, y = Tutupan),
            color = "darkgreen", linewidth = 1.8) +
  
  geom_point(data = clim_3x %>% 
               filter(Bulan_Ke >= pos_antiklinal & Bulan_Ke <= pos_antiklinal_sos_next),
             aes(x = Bulan_Ke, y = Nilai),
             shape = 21, fill = "white", color = "darkgreen", size = 4, stroke = 1.5) +
  
  geom_point(data = mk_cov,
             aes(x = x, y = y, color = Tipe, shape = Tipe), size = 4) +
  
  geom_vline(xintercept = c(pos_antiklinal, pos_antiklinal_pos, pos_antiklinal_eos),
             linetype = "dashed",
             color = c("forestgreen", "darkorange", "firebrick"),
             alpha = 0.6) +
  
  scale_x_continuous(breaks = x_breaks_antiklinal,
                     labels = x_labels_antiklinal) +
  
  scale_color_manual(values = col_metrik) +
  scale_shape_manual(values = shp_metrik) +
  
  tema_standar +
  theme_fix_legend +
  labs(title = "f(t): Tutupan Lamun (Overlay Periodik)",
       x = NULL, y = "Tutupan (%)")

# =========================
# PANEL 2: f’ (Derivative)
# =========================
p_fp <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  
  geom_line(data = deriv_3x %>% 
              filter(Waktu >= pos_antiklinal & Waktu <= pos_antiklinal_sos_next),
            aes(x = Waktu, y = Deriv1_bm),
            color = "steelblue", linewidth = 1.5) +
  
  geom_point(data = deriv_3x %>% 
               filter(Waktu >= pos_antiklinal & Waktu <= pos_antiklinal_sos_next),
             aes(x = Waktu, y = Deriv1_bm),
             color = "steelblue", size = 3) +
  
  geom_point(data = data.frame(
    x = c(pos_antiklinal, pos_antiklinal_pos, pos_antiklinal_eos),
    y = c(clim_base$Deriv1_bm[sos_bm],
          clim_base$Deriv1_bm[pos_bm],
          clim_base$Deriv1_bm[eos_bm]),
    Tipe = c("SOS (Start of Season)", "POS (Peak Season)", "EOS (End of Season)")
  ),
  aes(x = x, y = y, color = Tipe, shape = Tipe),
  size = 4) +
  
  scale_x_continuous(breaks = x_breaks_antiklinal,
                     labels = x_labels_antiklinal) +
  
  scale_color_manual(values = col_metrik) +
  scale_shape_manual(values = shp_metrik) +
  
  tema_standar +
  theme_fix_legend +
  labs(title = "f'(t): Laju Perubahan Bimonthly",
       x = "Periode Bimonthly", y = "% / minggu")

# ==============================================================================
# 8. PLOT 4: Kalender Biologi Antiklinal (Hasil Ekstraksi dari 6 Titik)
# ==============================================================================
cat("STEP 7: Plot 4 — Kalender Biologi Antiklinal (Hasil Ekstraksi)...\n")
# CATATAN: Plot ini menampilkan hasil ekstraksi SOS/POS/EOS dari 6 titik
# Overlay Periodik (BELUM displine) dalam bentuk kalender biologis antiklinal
# SOS → POS → EOS → SOS' menggunakan LINEAR interpolation.

# Gunakan data linear interpolation yang sudah dibuat di Plot 3
# Range waktu untuk antiklinal SOS→SOS'
bm_to_pos <- function(bm) bm + 6  # Map ke siklus tengah clim_3x

# Tentukan posisi dalam clim_3x untuk antiklinal
pos_sos <- sos_bm + 6
if (pos_bm >= sos_bm) {
  pos_pos <- pos_bm + 6
} else {
  pos_pos <- pos_bm + 12
}
if (eos_bm >= sos_bm) {
  pos_eos <- eos_bm + 6
} else {
  pos_eos <- eos_bm + 12
}
pos_sos_next <- sos_bm + 12

# Filter kurva linear untuk antiklinal
df_bio_linear <- df_kurva_linear %>%
  filter(Waktu >= pos_sos & Waktu <= pos_sos_next)

# Shading fase ekologis
shading_bio_linear <- data.frame(
  xmin = c(pos_sos, pos_pos),
  xmax = c(pos_pos, pos_sos_next),
  Fase = c("Greenup", "Senescence")
)

# Markers SOS/POS/EOS
markers_bio <- data.frame(
  x = c(pos_sos, pos_pos, pos_eos),
  y = c(sos_val, pos_val, eos_val),
  Tipe = c("SOS (Start of Season)", "POS (Peak Season)", "EOS (End of Season)")
)

# X-axis breaks
n_breaks_bio <- 7
x_breaks_bio <- seq(pos_sos, pos_sos_next, length.out = n_breaks_bio)
x_labels_bio <- bln_lbl[((seq(sos_bm, sos_bm + 6) - 1) %% 6) + 1]

y_min_bio <- min(df_bio_linear$Tutupan, na.rm = TRUE)
y_max_bio <- max(df_bio_linear$Tutupan, na.rm = TRUE)
y_pad_bio <- (y_max_bio - y_min_bio) * 0.18

p_kalender_bio <- ggplot() +
  geom_rect(data = shading_bio_linear,
            aes(xmin = xmin, xmax = xmax,
                ymin = -Inf, ymax = Inf, fill = Fase),
            alpha = 0.22, inherit.aes = FALSE) +
  geom_line(data = df_bio_linear,
            aes(x = Waktu, y = Tutupan),
            color = "#1a7a3e", linewidth = 2) +
  geom_point(data = clim_3x %>% filter(Bulan_Ke >= pos_sos & Bulan_Ke <= pos_sos_next),
             aes(x = Bulan_Ke, y = Nilai),
             shape = 21, fill = "white", color = "#1a7a3e", size = 4, stroke = 1.5) +
  geom_vline(xintercept = c(pos_sos, pos_pos, pos_eos),
             linetype = "dashed",
             color = c("forestgreen", "darkorange", "firebrick"),
             alpha = 0.6) +
  geom_point(data = markers_bio,
             aes(x = x, y = y, color = Tipe, shape = Tipe),
             size = 5, stroke = 1.2) +
  geom_point(aes(x = pos_sos_next, y = sos_val),
             color = "forestgreen", shape = 17, size = 5, stroke = 1.2) +
  annotate("text", x = pos_sos, y = sos_val - y_pad_bio * 0.8,
           label = sprintf("SOS\n%s\n%.1f%%", bln_lbl[sos_bm], sos_val),
           color = "forestgreen", fontface = "bold", size = 3.4, hjust = 0.5) +
  annotate("text", x = pos_pos, y = pos_val + y_pad_bio * 0.6,
           label = sprintf("POS\n%s\n%.1f%%", bln_lbl[pos_bm], pos_val),
           color = "darkorange", fontface = "bold", size = 3.4, hjust = 0.5) +
  annotate("text", x = pos_eos, y = eos_val + y_pad_bio * 0.6,
           label = sprintf("EOS\n%s\n%.1f%%", bln_lbl[eos_bm], eos_val),
           color = "firebrick", fontface = "bold", size = 3.4, hjust = 0.5) +
  annotate("text", x = pos_sos_next, y = sos_val - y_pad_bio * 0.8,
           label = sprintf("SOS'\n%s", bln_lbl[sos_bm]),
           color = "forestgreen", fontface = "bold", size = 3.4, hjust = 0.5) +
  annotate("label", x = mean(c(pos_sos, pos_pos)), 
           y = y_max_bio + y_pad_bio * 0.3,
           label = "Fase Pertumbuhan",
           fill = "#c2e699", alpha = 0.7, size = 3, fontface = "bold") +
  annotate("label", x = mean(c(pos_pos, pos_eos)), 
           y = y_max_bio + y_pad_bio * 0.3,
           label = "Fase Peluruhan",
           fill = "#fec44f", alpha = 0.7, size = 3, fontface = "bold") +
  scale_fill_manual(
    name = "Fase Ekologis:",
    values = c("Greenup" = "#c2e699",
               "Senescence" = "#fec44f")
  ) +
  scale_color_manual(name = "Metrik Fenologi:", values = col_metrik) +
  scale_shape_manual(name = "Metrik Fenologi:", values = shp_metrik) +
  scale_x_continuous(breaks = x_breaks_bio,
                     labels = x_labels_bio,
                     expand = c(0.04, 0.04)) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  tema_standar +
  theme_fix_legend +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    axis.text.x = element_text(face = "bold", size = 10),
    panel.grid.major = element_line(color = "gray90")
  ) +
  labs(
    title = "Kalender Biologi Lamun — Antiklinal SOS→POS→EOS→SOS' (Hasil Ekstraksi 6 Titik)",
    subtitle = "[KURVA: Linear interpolation dari 6 titik overlay periodik BELUM displine] | [Greenup + Senescence phases]",
    x = "Periode Dua-Bulanan", y = "Persentase Tutupan (%)"
  )

ggsave(file.path(pheno_dir, "4_Plot_Kalender_Biologi_Hasil_Ekstraksi.png"),
       p_kalender_bio, width = 10, height = 6, dpi = 300, bg = "white", limitsize = FALSE)
cat("   ✓ Plot 4 tersimpan.\n")

# ==============================================================================
# 9. PLOT 5a: Proses Spline Kalender (Post-Extraction dengan Overlay Raw)
# ==============================================================================
cat("STEP 8: Plot 5a - Proses Spline Kalender (dengan Overlay Smoothed (Ŷ) Raw)...\n")

y_sp_min <- min(df_smooth_3x$Tutupan[df_smooth_3x$Waktu <= 6], na.rm = TRUE)
y_sp_max <- max(df_smooth_3x$Tutupan[df_smooth_3x$Waktu <= 6], na.rm = TRUE)

p_spline <- ggplot() +
  geom_jitter(data    = df_ts,
              aes(x = BiMonth, y = Smoothed,
                  color = "Data Observasi Smoothed (Ŷ) Raw"),
              width   = 0.06, alpha = 0.22, size = 2.8) +
  geom_line(data = df_smooth_3x %>% filter(Waktu >= 1 & Waktu <= 6),
            aes(x = Waktu, y = Tutupan,
                color = "Kurva Spline (Kontinu n=52)"),
            linewidth = 1.5) +
  geom_point(data = clim_3x %>% filter(Bulan_Ke <= 6),
             aes(x = Bulan_Ke, y = Nilai,
                 fill = "Rata-rata Overlay Periodik (6 Titik Input)"),
             shape = 21, color = "black", size = 5, stroke = 1) +
  annotate("label",
           x    = 5.5,
           y    = y_sp_min + (y_sp_max - y_sp_min) * 0.05,
           label = "Cubic Spline\nn = 52 titik/siklus",
           hjust = 1, size = 3.2, fontface = "bold.italic",
           fill = "white", color = "darkgreen") +
  scale_color_manual(
    name   = "",
    values = c(
      "Kurva Spline (Kontinu n=52)"     = "darkgreen",
      "Data Observasi Smoothed (Ŷ) Raw" = "steelblue"
    )
  ) +
  scale_fill_manual(
    name   = "",
    values = c("Rata-rata Overlay Periodiktologi (6 Titik Input)" = "orange")
  ) +
  scale_x_continuous(breaks = 1:6, labels = bln_lbl) +
  tema_standar +
  theme_fix_legend +
  labs(
    title    = "Proses Spline Kalender: 6 Titik Overlay Periodiktologi → 52 Titik Kontinyu (Post-Extraction)",
    subtitle = "[Overlay biru: 24 observasi Smoothed (Ŷ) raw] | [Titik oranye: 6 Overlay Periodiktologi input] | [Hijau: Cubic spline monoH.FC]",
    x = "Periode Dua-Bulanan", y = "Persentase Tutupan (%)"
  ) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1),
        legend.position = "bottom")

ggsave(file.path(pheno_dir, "5a_Plot_Proses_Spline_Kalender.png"),
       p_spline, width = 10, height = 5, dpi = 300, bg = "white", limitsize = FALSE)
cat("   ✓ Plot 5a tersimpan.\n")

# ==============================================================================
# 10. PLOT 5b: Kalender Biologi dengan Raw Overlay + Laju Perubahan Per Minggu
# ==============================================================================
cat("STEP 9: Plot 5b — Kalender Biologi Raw Overlay (Smoothed (Ŷ) + Laju Per Minggu)...\n")

# Buat spline 52 minggu untuk resolusi mingguan (1 tahun = 52 minggu)
N_SPLINE_WEEKLY <- 52
minggu_per_siklus <- 52  # 1 siklus tahunan = 52 minggu

# Posisi kalender: geser supaya SOS di awal, full cycle sampai SOS'
bm_to_week <- function(bm) (bm - 1) * (52/6) + 1

# Posisi marker dalam skala minggu
w_sos      <- bm_to_week(sos_bm)
w_pos      <- bm_to_week(pos_bm)
w_eos      <- bm_to_week(eos_bm)
w_sos_next <- w_sos + 52  # Satu tahun kemudian (52 minggu)

# Adjust jika POS/EOS ada di bimonth sebelum SOS → tambah 52 untuk wrap around
if (w_pos < w_sos) w_pos <- w_pos + 52
if (w_eos < w_pos) w_eos <- w_eos + 52

# Generate spline full cycle: dari SOS ke SOS' (52 minggu)
minggu_seq_cal <- seq(w_sos, w_sos_next, length.out = 200)
# Map ke posisi dalam clim_3x (siklus tengah untuk edge-effect safety)
minggu_lookup <- ((minggu_seq_cal - 1) %% 52) / (52/6) + 1 + 6
df_bio_cal <- data.frame(
  Waktu   = minggu_seq_cal,
  Tutupan = f_spline(minggu_lookup)
)

# Shading fase ekologis
shading_bio <- data.frame(
  xmin = c(w_sos, w_pos),
  xmax = c(w_pos, w_sos_next),
  Fase = c("Greenup (Fase Pertumbuhan)", "Senescence (Fase Peluruhan)")
)

# Markers untuk SOS, POS, EOS, SOS'
markers_cal <- data.frame(
  x    = c(w_sos, w_pos, w_eos),
  y    = c(sos_val, pos_val, eos_val),
  Tipe = c("SOS (Start of Season)", "POS (Peak Season)", "EOS (End of Season)")
)

# X-axis breaks: posisi bimonthly (6 per siklus)
n_breaks_cal <- ceiling((w_sos_next - w_sos) / (52/6)) + 1
x_breaks_cal <- w_sos + (0:(n_breaks_cal-1)) * (52/6)
x_labels_cal <- bln_lbl[((seq_along(x_breaks_cal) - 1 + sos_bm - 1) %% 6) + 1]

# Hitung derivative spline untuk laju per minggu
df_bio_cal$Deriv_weekly <- c(NA, diff(df_bio_cal$Tutupan) / diff(df_bio_cal$Waktu))
df_bio_cal$Deriv_weekly[1] <- df_bio_cal$Deriv_weekly[2]

# Tambahkan data raw observasi yang di-map ke skala minggu
df_ts_minggu <- df_ts %>%
  mutate(Waktu_Minggu = bm_to_week(BiMonth))
# Adjust untuk antiklinal (shift supaya dalam range SOS-SOS')
df_ts_minggu <- df_ts_minggu %>%
  mutate(Waktu_Adjusted = case_when(
    Waktu_Minggu < w_sos ~ Waktu_Minggu + 52,
    TRUE ~ Waktu_Minggu
  )) %>%
  filter(Waktu_Adjusted >= w_sos & Waktu_Adjusted <= w_sos_next)

y_min_5b <- min(c(df_bio_cal$Tutupan, df_ts_minggu$Smoothed), na.rm = TRUE)
y_max_5b <- max(c(df_bio_cal$Tutupan, df_ts_minggu$Smoothed), na.rm = TRUE)
y_pad_5b <- (y_max_5b - y_min_5b) * 0.18

# Laju per minggu di SOS/POS/EOS
sos_laju_minggu <- approx(df_bio_cal$Waktu, df_bio_cal$Deriv_weekly, xout = w_sos)$y
pos_laju_minggu <- approx(df_bio_cal$Waktu, df_bio_cal$Deriv_weekly, xout = w_pos)$y
eos_laju_minggu <- approx(df_bio_cal$Waktu, df_bio_cal$Deriv_weekly, xout = w_eos)$y

# Baseline untuk ribbon gradasi
y_baseline_5b <- y_min_5b - 1

p_kalender_5b <- ggplot() +
  # ===== SHADING FASE (DISCRETE SCALE) =====
  geom_rect(
    data = shading_bio,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "orange",
    alpha = 0.15,
    inherit.aes = FALSE
  ) +
  # ===== RIBBON DERIVATIVE (CONTINUOUS SCALE) =====
  geom_ribbon(
    data = df_bio_cal,
    aes(x = Waktu,
        ymin = y_baseline_5b,
        ymax = Tutupan,
        fill = Deriv_weekly),
    alpha = 0.7
  ) +
  
  scale_fill_gradient2(
    name     = "Laju Perubahan\n(%/minggu)",
    low      = "#ffffcc",
    mid      = "#78c679",
    high     = "#005a32",
    midpoint = 0,
    guide    = guide_colorbar(barwidth = 8, barheight = 0.6,
                              title.position = "top", title.hjust = 0.5)
  ) +
  # Raw overlay data Smoothed (Ŷ)
  geom_point(data = df_ts_minggu,
             aes(x = Waktu_Adjusted, y = Smoothed),
             color = "steelblue", alpha = 0.35, size = 2.5, shape = 16) +
  # Kurva spline (garis tebal di atas ribbon)
  geom_line(data = df_bio_cal,
            aes(x = Waktu, y = Tutupan),
            color = "#1a7a3e", linewidth = 2.2) +
  geom_vline(xintercept = c(w_sos, w_pos, w_eos),
             linetype = "dashed",
             color = c("forestgreen", "darkorange", "firebrick"),
             alpha = 0.6) +
  geom_point(data = markers_cal,
             aes(x = x, y = y, color = Tipe, shape = Tipe),
             size = 5, stroke = 1.2) +
  geom_point(aes(x = w_sos_next, y = sos_val),
             color = "forestgreen", shape = 17, size = 5, stroke = 1.2) +
  # Annotations dengan laju per minggu
  annotate("text", x = w_sos, y = sos_val - y_pad_5b * 0.9,
           label = sprintf("SOS: %s\n%.1f%%\nLaju: %+.3f%%/minggu", 
                           bln_lbl[sos_bm], sos_val, sos_laju_minggu),
           color = "forestgreen", fontface = "bold", size = 3, hjust = 0.5) +
  annotate("text", x = w_pos, y = pos_val + y_pad_5b * 0.9,
           label = sprintf("POS: %s\n%.1f%%\nLaju: %+.3f%%/minggu", 
                           bln_lbl[pos_bm], pos_val, pos_laju_minggu),
           color = "darkorange", fontface = "bold", size = 3, hjust = 0.5) +
  annotate("text", x = w_eos, y = eos_val + y_pad_5b * 0.9,
           label = sprintf("EOS: %s\n%.1f%%\nLaju: %+.3f%%/minggu", 
                           bln_lbl[eos_bm], eos_val, eos_laju_minggu),
           color = "firebrick", fontface = "bold", size = 3, hjust = 0.5) +
  annotate("text", x = w_sos_next, y = sos_val - y_pad_5b * 0.9,
           label = sprintf("SOS': %s", bln_lbl[sos_bm]),
           color = "forestgreen", fontface = "bold", size = 3, hjust = 0.5) +
  scale_color_manual(name = "Metrik Fenologi:", values = col_metrik) +
  scale_shape_manual(name = "Metrik Fenologi:", values = shp_metrik) +
  scale_x_continuous(breaks = x_breaks_cal,
                     labels = x_labels_cal,
                     expand = c(0.04, 0.04)) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  tema_standar +
  theme_fix_legend +
  guides(
    fill = guide_colorbar(order = 1),
    color = guide_legend(order = 2, nrow = 1),
    shape = guide_legend(order = 2, nrow = 1)
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    axis.text.x = element_text(face = "bold", size = 10),
    panel.grid.major = element_line(color = "gray90")
  ) +
  labs(
    title = "Kalender Biologi Lamun — Antiklinal SOS→SOS' dengan Raw Overlay & Gradasi Laju Pertumbuhan",
    subtitle = "[Kurva hijau: Spline 52 titik] | [Gradasi: Laju perubahan per minggu] | [Titik biru: Observasi Smoothed (Ŷ) raw]",
    x = "Kalender Mingguan", y = "Persentase Tutupan (%)"
  )

ggsave(file.path(pheno_dir, "5b_Plot_Kalender_Biologi_Raw_Overlay.png"),
       p_kalender_5b, width = 12, height = 7, dpi = 300, bg = "white", limitsize = FALSE)
cat("   ✓ Plot 5b tersimpan.\n")

# ==============================================================================
# 11. PLOT 6: Synoptic Overview dengan Gradasi Laju Perubahan Mingguan
# ==============================================================================
cat("STEP 10: Plot 6 — Synoptic Overview (Landscape A4)...\n")

# Generate spline 52 minggu per siklus untuk mendapatkan laju perubahan mingguan
N_WEEKS_PER_YEAR <- 52
waktu_4yr_weekly <- seq(1, 24, length.out = 24 * (N_WEEKS_PER_YEAR / 6))

# Map ke posisi dalam clim_3x (siklus tengah)
waktu_lookup_weekly <- ((waktu_4yr_weekly - 1) %% 6) + 1 + 6
spline_ideal_weekly <- f_spline(waktu_lookup_weekly)

# Hitung tanggal yang sesuai
date_ideal_weekly <- as.Date(
  approx(1:24, as.numeric(df_ts$Date), xout = waktu_4yr_weekly, rule = 2)$y,
  origin = "1970-01-01"
)

# Hitung laju perubahan per minggu (derivative)
deriv_weekly <- c(NA, diff(spline_ideal_weekly))  # Perubahan per minggu
deriv_weekly[1] <- deriv_weekly[2]

# Dataframe untuk plotting dengan gradasi
df_ideal_4yr <- data.frame(
  Date     = date_ideal_weekly,
  Tutupan  = spline_ideal_weekly,
  Deriv    = deriv_weekly,
  ymin     = min(spline_ideal_weekly) - 2  # Baseline untuk ribbon
)

# Normalisasi derivative untuk gradasi warna (0-1)
max_deriv <- max(abs(deriv_weekly), na.rm = TRUE)
df_ideal_4yr$Deriv_Norm <- (deriv_weekly / max_deriv + 1) / 2  # Scale ke 0-1

get_proj_date <- function(bm_pos) {
  as.Date(approx(1:24, as.numeric(df_ts$Date), xout = bm_pos, rule = 2)$y,
          origin = "1970-01-01")
}

df_proj_markers <- data.frame(
  Date    = c(get_proj_date(sos_bm + c(0, 6, 12, 18)),
              get_proj_date(pos_bm + c(0, 6, 12, 18)),
              get_proj_date(eos_bm + c(0, 6, 12, 18))),
  Tutupan = c(rep(sos_val, 4), rep(pos_val, 4), rep(eos_val, 4)),
  Tipe    = factor(
    c(rep("SOS (Start of Season)", 4),
      rep("POS (Peak Season)", 4),
      rep("EOS (End of Season)", 4)),
    levels = c("SOS (Start of Season)", "POS (Peak Season)", "EOS (End of Season)")
  )
)
write.csv(df_proj_markers,
          file.path(ts_plot_dir, "Data_Proyeksi_Metrik_4Tahun.csv"),
          row.names = FALSE)

year_bounds <- df_ts %>%
  group_by(Year) %>%
  summarise(xmin = min(Date), xmax = max(Date), .groups = "drop") %>%
  mutate(alt = row_number() %% 2 == 0)

mean_smooth <- mean(df_ts$Smoothed, na.rm = TRUE)
sd_smooth   <- sd(df_ts$Smoothed,   na.rm = TRUE)

# Buat segmen untuk gradasi warna hijau berdasarkan laju perubahan
# Warna hijau lebih gelap = laju perubahan lebih positif (pertumbuhan)
n_seg <- nrow(df_ideal_4yr) - 1
df_segments <- data.frame(
  x_start  = df_ideal_4yr$Date[-nrow(df_ideal_4yr)],
  x_end    = df_ideal_4yr$Date[-1],
  y_start  = df_ideal_4yr$Tutupan[-nrow(df_ideal_4yr)],
  y_end    = df_ideal_4yr$Tutupan[-1],
  Deriv    = df_ideal_4yr$Deriv[-1]
)
# Clamp derivative untuk warna: hijau = pertumbuhan, kuning = penurunan
df_segments$color_val <- pmax(0, df_segments$Deriv)  # Hanya nilai positif untuk gradasi hijau

# Plot utama dengan gradasi ribbon di bawah kurva
y_baseline <- min(df_ideal_4yr$Tutupan, na.rm = TRUE) - 1

p_syn_main <- ggplot() +
  # Background tahunan (menggunakan annotate untuk menghindari konflik scale)
  {
    lapply(1:nrow(year_bounds), function(i) {
      if (year_bounds$alt[i]) {
        annotate("rect",
                 xmin = year_bounds$xmin[i], xmax = year_bounds$xmax[i],
                 ymin = -Inf, ymax = Inf,
                 fill = "steelblue", alpha = 0.06)
      }
    })
  } +
  # Band Mean ± 1SD
  annotate("rect",
           xmin = min(df_ts$Date), xmax = max(df_ts$Date),
           ymin = mean_smooth - sd_smooth,
           ymax = mean_smooth + sd_smooth,
           fill = "seagreen", alpha = 0.08) +
  geom_hline(yintercept = mean_smooth,
             linetype   = "dotted", color = "seagreen", linewidth = 0.8) +
  # Gradasi hijau di bawah kurva berdasarkan laju perubahan mingguan
  geom_ribbon(data = df_ideal_4yr,
              aes(x = Date, ymin = y_baseline, ymax = Tutupan,
                  fill = Deriv),
              alpha = 0.6) +
  scale_fill_gradient2(
    name     = "Laju Perubahan\n(%/minggu)",
    low      = "#ffffcc",     # Kuning pucat (penurunan)
    mid      = "#78c679",     # Hijau sedang (stabil)
    high     = "#005a32",     # Hijau tua (pertumbuhan cepat)
    midpoint = 0,
    guide    = guide_colorbar(barwidth = 8, barheight = 0.5)
  ) +
  # Data observasi ((Ŷ))
  geom_line(data = df_ts,
            aes(x = Date, y = Smoothed),
            color = "gray50", linewidth = 0.9, linetype = "dashed") +
  # Model spline smoothed
  geom_line(data = df_ideal_4yr,
            aes(x = Date, y = Tutupan),
            color = "darkgreen", linewidth = 1.4) +
  # Marker fenologi
  geom_point(data = df_proj_markers,
             aes(x = Date, y = Tutupan, color = Tipe, shape = Tipe),
             size = 4.5) +
  geom_vline(data = df_proj_markers,
             aes(xintercept = Date, color = Tipe),
             linetype = "dotted", alpha = 0.45) +
  # Label tahun
  geom_text(data = year_bounds,
            aes(x     = xmin + (xmax - xmin) / 2,
                y     = Inf,
                label = as.character(Year)),
            vjust = 1.5, fontface = "bold", size = 3.5,
            color = "gray40", inherit.aes = FALSE) +
  annotate("text",
           x     = min(df_ts$Date) + 20,
           y     = mean_smooth + sd_smooth + 0.8,
           label = sprintf("Mean = %.1f%% \u00b1 %.1f%%", mean_smooth, sd_smooth),
           hjust = 0, size = 3.2, color = "seagreen", fontface = "bold.italic") +
  scale_color_manual(
    name   = "",
    values = col_metrik
  ) +
  scale_shape_manual(
    name   = "",
    values = shp_metrik
  ) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y") +
  tema_standar +
  theme_fix_legend +
  labs(
    title    = "Synoptic Overview: Proyeksi Dinamika Fenologi Lamun (2022–2025)",
    subtitle = paste0("Kurva hijau = Model spline 52 minggu (monoH.FC) | ",
                      "Gradasi = Laju perubahan mingguan | ",
                      "Band = Mean \u00b1 1SD"),
    x = NULL, y = "Persentase Tutupan (%)"
  ) +
  guides(
    color = guide_legend(nrow = 1, order = 1),
    shape = guide_legend(nrow = 1, order = 1),
    fill  = guide_colorbar(order = 2)
  ) +
  theme(
    legend.position = "bottom",
    legend.box      = "horizontal",
    axis.text.x     = element_text(angle = 0, hjust = 0.5,
                                   face = "bold", size = 8),
    plot.margin     = ggplot2::margin(t = 10, r = 10, b = 2, l = 10)
  )

# Calendar strip di bawah
n_periods    <- nrow(df_ts)
df_cal_strip <- data.frame(
  x_start = df_ts$Date,
  x_end   = c(df_ts$Date[-1], df_ts$Date[n_periods] + 61),
  bm_lbl  = bln_lbl[df_ts$BiMonth]
)
cal_pal <- setNames(
  c("#fff9c4", "#c8e6c9", "#a5d6a7", "#81c784", "#4caf50", "#2e7d32"),
  bln_lbl
)

p_cal_strip <- ggplot(df_cal_strip) +
  geom_rect(aes(xmin  = x_start, xmax = x_end,
                ymin  = 0, ymax = 1, fill = bm_lbl),
            color = "white", linewidth = 0.3) +
  geom_text(aes(x     = x_start + (x_end - x_start) / 2,
                y     = 0.5,
                label = bm_lbl),
            size = 2.4, fontface = "bold", color = "black") +
  scale_x_date(
    limits      = c(min(df_ts$Date), max(df_ts$Date) + 61),
    expand      = c(0, 0),
    date_breaks = "2 months",
    date_labels = "%b\n%Y"
  ) +
  scale_fill_manual(values = cal_pal) +
  theme_void(base_size = 8) +
  theme_fix_legend +
  theme(
    legend.position = "none",
    axis.text.x     = element_text(size = 7, hjust = 0.5, color = "gray30"),
    plot.margin     = ggplot2::margin(t = 0, r = 10, b = 5, l = 10)
  )

ggsave(
  file.path(pheno_dir, "6_Plot_Synoptic_Overview_4Tahun.png"),
  gridExtra::grid.arrange(
    p_syn_main, p_cal_strip,
    ncol    = 1,
    heights = c(6, 1)
  ),
  width = 16, height = 8, dpi = 300, bg = "white", limitsize = FALSE
)
cat("   ✓ Plot 6 tersimpan.\n")

# Export data laju perubahan mingguan ke CSV
df_weekly_export <- df_ideal_4yr %>%
  dplyr::select(Date, Tutupan, Deriv) %>%
  dplyr::rename(
    Tutupan_Spline = Tutupan,
    Laju_Perminggu = Deriv
  )
write.csv(df_weekly_export,
          file.path(ts_plot_dir, "Data_Spline_Weekly_Rate.csv"),
          row.names = FALSE)
cat("   ✓ Data laju mingguan tersimpan: Data_Spline_Weekly_Rate.csv\n")

# ==============================================================================
# 13. PLOT 7: Tabel Metrik Fenologi
# ==============================================================================
cat("STEP 12: Plot 7 — Tabel Metrik...\n")

tabel_metrik <- data.frame(
  Indikator = c(
    "Start of Season (SOS)", "Peak of Season (POS)", "End of Season (EOS)",
    "Tutupan SOS (%)", "Tutupan POS (%)", "Tutupan EOS (%)",
    "Konsistensi Musiman (Pearson r)"
  ),
  Periode = c(bln_lbl[sos_bm], bln_lbl[pos_bm], bln_lbl[eos_bm],
              "-", "-", "-", "-"),
  Nilai   = c(sos_bm, pos_bm, eos_bm,
              round(sos_val, 2), round(pos_val, 2), round(eos_val, 2),
              round(mean_cor, 3))
)
write.csv(tabel_metrik,
          file.path(ts_plot_dir, "Data_Tabel_Metrik_Fenologi.csv"),
          row.names = FALSE)

tema_tabel <- ttheme_minimal(
  core    = list(bg_params = list(fill = c("white", "gray95")),
                 fg_params = list(fontsize = 11)),
  colhead = list(bg_params = list(fill = "darkcyan"),
                 fg_params = list(col = "white", fontface = "bold", fontsize = 12))
)
t_padded <- gtable::gtable_add_padding(
  tableGrob(tabel_metrik, rows = NULL, theme = tema_tabel),
  unit(c(0.7, 0.7, 0.7, 0.7), "cm")
)
ggsave(file.path(pheno_dir, "7_Tabel_Metrik_Fenologi.png"),
       plot = t_padded, width = 9, height = 3.5, bg = "white", dpi = 300, limitsize = FALSE)
cat("   ✓ Plot 7 tersimpan.\n")

# ==============================================================================
# 14. PLOT 8: Phenology Polar Plot
# ==============================================================================
cat("STEP 13: Plot 8 — Polar Plot...\n")

# Memastikan label bulan berurutan secara kategorikal
df_ts$BiMonth_Label <- factor(df_ts$BiMonth, levels = 1:6, labels = bln_lbl)

# 1. Agregasi Rata-rata Musiman (geom_polygon otomatis menutup polanya)
avg_polar <- df_ts %>%
  group_by(BiMonth_Label) %>%
  summarise(Tutupan = mean(Smoothed, na.rm = TRUE), .groups = "drop") %>%
  mutate(Year = "Rata-rata Musiman")

# 2. Kalkulasi Limit Sumbu Y Dinamis (Ini Kunci agar Fluktuasi Terlihat Ekstrem!)
y_min_polar <- floor(min(df_ts$Smoothed, na.rm = TRUE)) - 5
y_max_polar <- ceiling(max(df_ts$Smoothed, na.rm = TRUE)) + 2

p_polar <- ggplot() +
  # Poligon Rata-rata Musiman (Layer paling bawah)
  geom_polygon(data = avg_polar,
               aes(x = BiMonth_Label, y = Tutupan, group = 1),
               fill = "seagreen", color = "darkgreen",
               alpha = 0.25, linewidth = 2) +
  
  # Poligon per tahun (Layer atasnya)
  geom_polygon(data = df_ts,
               aes(x = BiMonth_Label, y = Smoothed,
                   group = Year, color = factor(Year)),
               fill = NA, linewidth = 0.8, alpha = 0.7) +
  
  # Titik observasi per tahun
  geom_point(data = df_ts,
             aes(x = BiMonth_Label, y = Smoothed,
                 color = factor(Year)),
             size = 2.5, alpha = 0.8) +
  
  # Mengubah sistem koordinat menjadi Polar
  coord_polar(start = 0) +
  
  # FIX UTAMA: Limit Y dinamis (Pusat polar tidak 0%, agar kelopak terekspos)
  scale_y_continuous(limits = c(y_min_polar, y_max_polar)) +
  scale_color_viridis_d(option = "plasma") +
  theme_minimal(base_size = 13) +
  theme_fix_legend +
  labs(
    title    = "Siklus Biologis Tertutup — Polar Plot Fenologi Lamun",
    subtitle = paste0("Overlay konsistensi kurva (Ŷ) antar tahun | ",
                      "Poligon hijau = Rata-rata Musiman | ",
                      "Pearson r = ", round(mean_cor, 3)),
    x = "", y = "", color = "Tahun:"
  ) +
  theme(
    axis.text.x      = element_text(face = "bold", size = 11, color = "black"),
    axis.text.y      = element_text(size = 8, color = "gray50"), # Menampilkan skala persentase
    panel.grid.major = element_line(color = "gray85"),
    legend.position  = "right"
  )

ggsave(file.path(pheno_dir, "8_Phenology_Polar_Plot.png"),
       p_polar, width = 8, height = 7, dpi = 300, bg = "white", limitsize = FALSE)
cat("   ✓ Plot 8 tersimpan.\n")

# ==============================================================================
# [TAMBAHAN] PLOT DIAGNOSTIK: STL 3-Panel HORIZONTAL (ts_plot_dir)
# ==============================================================================
cat("PLOT TAMBAHAN: STL 3-Panel Horizontal (Diagnostik)...\n")

p_stl_raw <- ggplot(df_ts, aes(x = Date, y = Tutupan)) +
  geom_line(color = "steelblue", linewidth = 1.1) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y") +
  tema_standar +
  theme_fix_legend +
  labs(title = "Raw Data", x = NULL, y = "Nilai") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_stl_trend <- ggplot(df_ts, aes(x = Date, y = Trend)) +
  geom_line(color = "steelblue", linewidth = 1.1) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y") +
  tema_standar +
  theme_fix_legend +
  labs(title = "Tren", x = NULL, y = "Nilai") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_stl_seasonal <- ggplot(df_ts, aes(x = Date, y = Seasonal)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_line(color = "steelblue", linewidth = 1.1) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y") +
  tema_standar +
  theme_fix_legend +
  labs(title = "Musiman", x = NULL, y = "Nilai") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_stl_resid <- ggplot(df_ts, aes(x = Date, y = Remainder)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_line(color = "steelblue", linewidth = 1.1) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y") +
  tema_standar +
  theme_fix_legend +
  labs(title = "Residu", x = "Waktu", y = "Nilai")

ggsave(
  file.path(ts_plot_dir, "Diagnostik_STL_4Panel_Vertikal.png"),
  gridExtra::grid.arrange(
    p_stl_raw, p_stl_trend, p_stl_seasonal, p_stl_resid,
    ncol    = 1,
    heights = c(1, 1, 1, 1),          # ← proporsi tinggi sama rata
    top     = grid::textGrob(
      "Dekomposisi STL: Rata-rata Tutupan Lamun",
      gp = grid::gpar(fontsize = 14, fontface = "bold")
    )
  ),
  width = 15, height = 12, dpi = 300, bg = "white", limitsize = FALSE
)
cat("   ✓ STL 4-Panel Vertikal tersimpan.\n\n")

# ==============================================================================
# [TAMBAHAN] PRODUKSI LAPORAN TXT KOMPREHENSIF
# Letakkan di AKHIR script, setelah semua metrik sudah terhitung
# ==============================================================================
cat("LAPORAN: Menyusun TXT Report Komprehensif...\n")

report_path <- file.path(ts_plot_dir, "LAPORAN_ANALISIS_LENGKAP.txt")
sink(report_path)   # redirect semua cat() ke file

cat("================================================================================\n")
cat("        LAPORAN ANALISIS SPASIOTEMPORAL & FENOLOGI LAMUN\n")
cat("================================================================================\n")
cat(sprintf("  Tanggal Produksi : %s\n", format(Sys.time(), "%d %B %Y, %H:%M:%S")))
cat(sprintf("  Periode Data     : %s s/d %s\n",
            format(min(df_ts$Date), "%d %b %Y"),
            format(max(df_ts$Date), "%d %b %Y")))
cat(sprintf("  Jumlah Observasi : %d titik (interval 2-bulanan)\n", nrow(df_ts)))
cat(sprintf("  Frekuensi TS     : %d siklus/tahun\n", freq_ts))
cat("================================================================================\n\n")

# ------------------------------------------------------------------------------
# BAGIAN 1: STATISTIK DESKRIPTIF DATA RAW
# ------------------------------------------------------------------------------
cat("--------------------------------------------------------------------------------\n")
cat("  1. STATISTIK DESKRIPTIF DATA TUTUPAN (RAW)\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("  Mean             : %.4f %%\n",  mean(df_ts$Tutupan, na.rm = TRUE)))
cat(sprintf("  Median           : %.4f %%\n",  median(df_ts$Tutupan, na.rm = TRUE)))
cat(sprintf("  Std. Dev.        : %.4f %%\n",  sd(df_ts$Tutupan, na.rm = TRUE)))
cat(sprintf("  Minimum          : %.4f %% (%s)\n",
            min(df_ts$Tutupan, na.rm = TRUE),
            format(df_ts$Date[which.min(df_ts$Tutupan)], "%b %Y")))
cat(sprintf("  Maksimum         : %.4f %% (%s)\n",
            max(df_ts$Tutupan, na.rm = TRUE),
            format(df_ts$Date[which.max(df_ts$Tutupan)], "%b %Y")))
cat(sprintf("  Range            : %.4f %%\n",
            diff(range(df_ts$Tutupan, na.rm = TRUE))))
cat(sprintf("  CV (Variabilitas): %.2f %%\n",
            (sd(df_ts$Tutupan, na.rm = TRUE) / mean(df_ts$Tutupan, na.rm = TRUE)) * 100))
cat("\n")

# ------------------------------------------------------------------------------
# BAGIAN 2: DEKOMPOSISI STL
# ------------------------------------------------------------------------------
cat("--------------------------------------------------------------------------------\n")
cat("  2. DEKOMPOSISI STL\n")
cat("--------------------------------------------------------------------------------\n")

var_raw      <- var(df_ts$Tutupan,   na.rm = TRUE)
var_trend    <- var(df_ts$Trend,     na.rm = TRUE)
var_seasonal <- var(df_ts$Seasonal,  na.rm = TRUE)
var_resid    <- var(df_ts$Remainder, na.rm = TRUE)

cat("  [a] Komponen Trend\n")
cat(sprintf("      Range Trend      : %.4f – %.4f %%\n",
            min(df_ts$Trend), max(df_ts$Trend)))
cat(sprintf("      Perubahan Net    : %.4f %% (%s → %s)\n",
            df_ts$Trend[nrow(df_ts)] - df_ts$Trend[1],
            format(df_ts$Date[1], "%b %Y"),
            format(df_ts$Date[nrow(df_ts)], "%b %Y")))
cat(sprintf("      Kontribusi Var.  : %.1f %% dari total variasi raw\n",
            (var_trend / var_raw) * 100))

cat("\n  [b] Komponen Seasonal\n")
cat(sprintf("      Amplitudo        : %.4f %% (peak-to-trough)\n",
            max(df_ts$Seasonal) - min(df_ts$Seasonal)))
cat(sprintf("      Nilai Maks.      : %.4f %%\n", max(df_ts$Seasonal)))
cat(sprintf("      Nilai Min.       : %.4f %%\n", min(df_ts$Seasonal)))
cat(sprintf("      Kontribusi Var.  : %.1f %% dari total variasi raw\n",
            (var_seasonal / var_raw) * 100))

cat("\n  [c] Komponen Remainder (Residu)\n")
cat(sprintf("      Std. Dev. Residu : %.4f %%\n",  sd(df_ts$Remainder, na.rm = TRUE)))
cat(sprintf("      Nilai Ekstrem +  : %.4f %%\n",  max(df_ts$Remainder, na.rm = TRUE)))
cat(sprintf("      Nilai Ekstrem -  : %.4f %%\n",  min(df_ts$Remainder, na.rm = TRUE)))
cat(sprintf("      Kontribusi Var.  : %.1f %% dari total variasi raw\n",
            (var_resid / var_raw) * 100))
n_outlier <- sum(abs(df_ts$Remainder) > sd(df_ts$Remainder, na.rm = TRUE), na.rm = TRUE)
cat(sprintf("      Outlier (> 1 SD) : %d dari %d observasi (%.1f %%)\n",
            n_outlier, nrow(df_ts), (n_outlier / nrow(df_ts)) * 100))
cat("\n")

# ------------------------------------------------------------------------------
# BAGIAN 3: ACF RESIDU
# ------------------------------------------------------------------------------
cat("--------------------------------------------------------------------------------\n")
cat("  3. DIAGNOSTIK AUTOKORELASI (ACF RESIDU)\n")
cat("--------------------------------------------------------------------------------\n")

acf_rep    <- acf(df_ts$Remainder, lag.max = 12, plot = FALSE)
acf_vals   <- as.numeric(acf_rep$acf)[-1]   # buang lag-0
acf_lags   <- as.numeric(acf_rep$lag)[-1]
ci_rep     <- qnorm(0.975) / sqrt(nrow(df_ts))
sig_lags   <- acf_lags[abs(acf_vals) > ci_rep]

cat(sprintf("  Batas CI 95%%      : ± %.4f\n", ci_rep))
if (length(sig_lags) == 0) {
  cat("  Lag Signifikan    : TIDAK ADA — residu bersifat white noise ✓\n")
} else {
  cat(sprintf("  Lag Signifikan    : %s\n", paste(sig_lags, collapse = ", ")))
  cat("  Interpretasi      : Ada sisa pola sistematis pada lag tersebut\n")
}
cat(sprintf("  ACF Lag-6 (1 thn) : %.4f %s\n",
            acf_vals[6],
            ifelse(abs(acf_vals[6]) > ci_rep, "[SIGNIFIKAN]", "[tidak signifikan]")))
cat("\n")

# ------------------------------------------------------------------------------
# BAGIAN 4: EKSTRASI INKLINASI & DERIVATIF ← DIPERDALAM
# ------------------------------------------------------------------------------
cat("--------------------------------------------------------------------------------\n")
cat("  4. EKSTRAKSI INKLINASI & DERIVATIF (Plot 4)\n")
cat("--------------------------------------------------------------------------------\n")

# Hitung derivatif pertama dari Trend (slope per periode)
trend_deriv <- c(NA, diff(df_ts$Trend) / as.numeric(diff(df_ts$Date)))
df_ts$Trend_Slope <- trend_deriv

# Segmentasi: fase naik vs turun
fase_naik  <- df_ts[!is.na(df_ts$Trend_Slope) & df_ts$Trend_Slope > 0, ]
fase_turun <- df_ts[!is.na(df_ts$Trend_Slope) & df_ts$Trend_Slope < 0, ]

cat("  [a] Derivatif Pertama Tren (Slope per Hari)\n")
cat(sprintf("      Slope Maks.      : %+.6f %%/hari (%s)\n",
            max(trend_deriv, na.rm = TRUE),
            format(df_ts$Date[which.max(trend_deriv)], "%b %Y")))
cat(sprintf("      Slope Min.       : %+.6f %%/hari (%s)\n",
            min(trend_deriv, na.rm = TRUE),
            format(df_ts$Date[which.min(trend_deriv)], "%b %Y")))
cat(sprintf("      Slope Rata-rata  : %+.6f %%/hari\n",
            mean(trend_deriv, na.rm = TRUE)))
cat(sprintf("      Slope Per Tahun  : %+.4f %%/tahun\n",
            mean(trend_deriv, na.rm = TRUE) * 365))

cat("\n  [b] Segmentasi Fase Tren\n")
cat(sprintf("      Fase Naik        : %d periode (%.1f %% observasi)\n",
            nrow(fase_naik), (nrow(fase_naik) / nrow(df_ts)) * 100))
cat(sprintf("      Fase Turun       : %d periode (%.1f %% observasi)\n",
            nrow(fase_turun), (nrow(fase_turun) / nrow(df_ts)) * 100))
cat(sprintf("      Net Arah Tren    : %s\n",
            ifelse(mean(trend_deriv, na.rm = TRUE) > 0, "POSITIF (pertumbuhan dominan)", "NEGATIF (degradasi dominan)")))

cat("\n  [c] Derivatif Pertama Seasonal (Laju Perubahan Musiman)\n")
seas_deriv <- c(NA, diff(df_ts$Seasonal) / as.numeric(diff(df_ts$Date)))
cat(sprintf("      Laju Kenaikan Maks.  : %+.6f %%/hari (%s)\n",
            max(seas_deriv, na.rm = TRUE),
            format(df_ts$Date[which.max(seas_deriv)], "%b %Y")))
cat(sprintf("      Laju Penurunan Maks. : %+.6f %%/hari (%s)\n",
            min(seas_deriv, na.rm = TRUE),
            format(df_ts$Date[which.min(seas_deriv)], "%b %Y")))

cat("\n  [d] Titik Infleksi Tren (Perubahan Arah Slope)\n")
slope_sign  <- sign(trend_deriv)
infleksi_id <- which(diff(slope_sign) != 0) + 1
if (length(infleksi_id) > 0) {
  for (idx in infleksi_id) {
    cat(sprintf("      Infleksi @ %s  — slope: %+.6f → %+.6f %%/hari\n",
                format(df_ts$Date[idx], "%b %Y"),
                trend_deriv[idx - 1], trend_deriv[idx]))
  }
} else {
  cat("      Tidak ditemukan titik infleksi (tren monoton)\n")
}
cat("\n")

# ------------------------------------------------------------------------------
# BAGIAN 5: METRIK FENOLOGI (SOS, POS, EOS)
# ------------------------------------------------------------------------------
cat("--------------------------------------------------------------------------------\n")
cat("  5. METRIK FENOLOGI\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("  Pearson r (konsistensi antar tahun) : %.4f\n", mean_cor))
cat(sprintf("  Interpretasi : %s\n",
            ifelse(mean_cor >= 0.8, "Konsistensi TINGGI — pola musiman stabil",
                   ifelse(mean_cor >= 0.5, "Konsistensi SEDANG — ada variasi antar tahun",
                          "Konsistensi RENDAH — pola musiman tidak stabil"))))
cat("\n")
cat(sprintf("  Start of Season (SOS) : BiMonth %d (%s) — %.2f %% (Laju: %+.3f %%/minggu)\n",
            sos_bm, bln_lbl[sos_bm], sos_val, sos_deriv))
cat(sprintf("  Peak of Season  (POS) : BiMonth %d (%s) — %.2f %% (Laju: %+.3f %%/minggu)\n",
            pos_bm, bln_lbl[pos_bm], pos_val, pos_deriv))
cat(sprintf("  End of Season   (EOS) : BiMonth %d (%s) — %.2f %% (Laju: %+.3f %%/minggu)\n",
            eos_bm, bln_lbl[eos_bm], eos_val, eos_deriv))
cat(sprintf("  Panjang Season        : %d BiMonth periode\n",
            (eos_bm - sos_bm + 6) %% 6 + 1))
cat(sprintf("  Amplitudo Fenologi    : %.2f %% (POS - SOS)\n",
            pos_val - sos_val))
cat("\n")

# ------------------------------------------------------------------------------
# BAGIAN 6: STATISTIK PER TAHUN
# ------------------------------------------------------------------------------
cat("--------------------------------------------------------------------------------\n")
cat("  6. RINGKASAN STATISTIK PER TAHUN\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("  %-6s  %-10s  %-10s  %-10s  %-10s  %-10s\n",
            "Tahun", "Mean(%)", "SD(%)", "Min(%)", "Max(%)", "Trend_Net"))
cat(sprintf("  %s\n", strrep("-", 65)))

for (yr in sort(unique(df_ts$Year))) {
  sub <- df_ts[df_ts$Year == yr, ]
  trend_net <- sub$Trend[nrow(sub)] - sub$Trend[1]
  cat(sprintf("  %-6d  %-10.3f  %-10.3f  %-10.3f  %-10.3f  %+.3f\n",
              yr,
              mean(sub$Tutupan, na.rm = TRUE),
              sd(sub$Tutupan,   na.rm = TRUE),
              min(sub$Tutupan,  na.rm = TRUE),
              max(sub$Tutupan,  na.rm = TRUE),
              trend_net))
}
cat("\n")

# ------------------------------------------------------------------------------
# PENUTUP
# ------------------------------------------------------------------------------
cat("================================================================================\n")
cat("  OUTPUT FILES\n")
cat("================================================================================\n")
cat(sprintf("  Direktori Output  : %s\n", output_dir_f))
cat(sprintf("  CSV Time-Series   : %s\n", file.path(ts_plot_dir, "Data_TimeSeries_Lengkap.csv")))
cat(sprintf("  CSV Metrik Fenol. : %s\n", file.path(ts_plot_dir, "Data_Tabel_Metrik_Fenologi.csv")))
cat(sprintf("  Laporan Ini       : %s\n", report_path))
cat("================================================================================\n")
cat(sprintf("  Laporan selesai diproduksi: %s\n", format(Sys.time(), "%d %B %Y, %H:%M:%S")))
cat("================================================================================\n")

sink()   # kembalikan output ke konsol
cat(sprintf("   ✓ Laporan TXT tersimpan: %s\n\n", report_path))

cat("\nSelesai\n")
