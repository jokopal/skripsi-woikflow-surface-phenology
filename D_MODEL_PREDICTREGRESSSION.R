################################################################################
# SCRIPT D Regression Model RFR
################################################################################

library(sf)
library(terra)
library(randomForest)
library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)

# Menerima variabel global dari Master Script
origin_class_path <- file.path(out_rf_model, "10_Habitat_Bentik.shp")
train_shp_path    <- rfr_train_path
test_shp_path     <- rfr_test_path
output_dir_d      <- out_rfr_model    # Renamed to avoid shadowing global output_dir
target_var        <- rfr_target_var

dir.create(output_dir_d, recursive = TRUE, showWarnings = FALSE)

cat("============================================================\n")
cat("MEMULAI PEMODELAN REGRESI SPASIAL (TUTUPAN LAMUN)\n")
cat("============================================================\n\n")

# ==============================================================================
# 2. LOAD DATA, MASKING SPASIAL & EKSTRAKSI PREDIKTOR ON-SITE
# ==============================================================================
cat("1. Menyiapkan Data, Prediktor, dan Ekstraksi Masking...\n")

# --- A. MEMBUAT MASK LAMUN DARI OUTPUT SCRIPT A ---
origin_vec <- st_read(origin_class_path, quiet = TRUE)

char_cols <- names(origin_vec)[sapply(origin_vec, function(x) is.character(x) || is.factor(x))]
if(length(char_cols) == 0) stop("❌ FATAL ERROR: Tidak ditemukan kolom teks/kelas pada peta klasifikasi origin!")

kolom_target <- char_cols[1]
origin_vec[[kolom_target]] <- trimws(as.character(origin_vec[[kolom_target]]))

mask_lamun <- origin_vec %>%
  filter(tolower(!!sym(kolom_target)) %in% tolower(kelas_target_mask))

if(nrow(mask_lamun) == 0) {
  cat("\nKelas tersedia:", unique(origin_vec[[kolom_target]]), "\n")
  stop("❌ FATAL ERROR: Tidak ada poligon lamun target pada peta klasifikasi origin!")
}

cat("   ✓ Mask Lamun berhasil dibuat dari", nrow(mask_lamun), "poligon.\n")

# --- B. FILTER TITIK SAMPEL MENGGUNAKAN MASK SPASIAL ---
train_sf <- st_read(train_shp_path, quiet = TRUE)
test_sf  <- st_read(test_shp_path, quiet = TRUE)

if(st_crs(train_sf) != st_crs(mask_lamun)) train_sf <- st_transform(train_sf, st_crs(mask_lamun))
if(st_crs(test_sf) != st_crs(mask_lamun))  test_sf  <- st_transform(test_sf,  st_crs(mask_lamun))

train_sf <- st_filter(train_sf, mask_lamun)
test_sf  <- st_filter(test_sf,  mask_lamun)

if(nrow(train_sf) == 0 || nrow(test_sf) == 0) {
  stop("❌ FATAL ERROR: Semua titik sampel hilang setelah difilter oleh Mask Lamun!")
}

cat("   ✓ Sampel Train tersisa setelah masking spasial:", nrow(train_sf), "titik.\n")
cat("   ✓ Sampel Test tersisa setelah masking spasial :", nrow(test_sf),  "titik.\n")

# --- C. EKSTRAKSI PREDIKTOR ON-SITE (B2=Biru, B3=Hijau, B4=Merah) ---
# Tidak membaca kolom pre-extracted dari shapefile — ekstraksi langsung dari raster
# Menggunakan parameter dari Master Script (n_bands_use, band_names)
prediktor_cols <- band_names

citra_temp    <- rast(citra_origin_path)
citra_vis_ext <- citra_temp[[1:n_bands_use]]
names(citra_vis_ext) <- band_names

train_extracted <- terra::extract(citra_vis_ext, vect(train_sf))[, -1]
test_extracted  <- terra::extract(citra_vis_ext, vect(test_sf))[, -1]

train_data <- st_drop_geometry(train_sf)
test_data  <- st_drop_geometry(test_sf)

train_data[[target_var]] <- as.numeric(train_data[[target_var]])
test_data[[target_var]]  <- as.numeric(test_data[[target_var]])

train_data <- cbind(train_data[, target_var, drop = FALSE], train_extracted)
test_data  <- cbind(test_data[,  target_var, drop = FALSE], test_extracted)

train_data <- na.omit(train_data[, c(target_var, prediktor_cols)])
test_data  <- na.omit(test_data[,  c(target_var, prediktor_cols)])

cat("   ✓ Target Variabel :", target_var, "(Kontinu)\n")
cat("   ✓ Prediktor       :", paste(prediktor_cols, collapse = ", "), "\n")
cat("   ✓ Sampel Train final:", nrow(train_data), "| Sampel Test final:", nrow(test_data), "\n")

# ==============================================================================
# 3. OPTIMASI MODEL — GRID SEARCH BERDASARKAN TEST RMSE
# ==============================================================================
cat("\n2. Memulai Pencarian Parameter (Grid Search) Regresi...\n")

mtry_vals     <- seq(1, n_bands_use, by = 1)
hasil_iterasi <- data.frame(mtry = integer(), OOB_RMSE = numeric(), Test_RMSE = numeric(), Test_R2 = numeric())
model_list    <- list()

set.seed(123)
for(m in mtry_vals) {
  cat("   -> Menguji mtry =", m, "...\n")
  
  rf_model <- randomForest(
    x         = train_data[, prediktor_cols],
    y         = train_data[[target_var]],
    mtry      = m,
    ntree     = 500,
    importance = TRUE
  )
  
  prediksi_test <- predict(rf_model, newdata = test_data[, prediktor_cols])
  aktual_test   <- test_data[[target_var]]
  
  rmse_val <- sqrt(mean((aktual_test - prediksi_test)^2))
  r2_val   <- cor(aktual_test, prediksi_test)^2
  oob_rmse <- sqrt(rf_model$mse[rf_model$ntree])
  
  hasil_iterasi <- rbind(hasil_iterasi, data.frame(
    mtry      = m,
    OOB_RMSE  = oob_rmse,
    Test_RMSE = rmse_val,
    Test_R2   = r2_val
  ))
  model_list[[as.character(m)]] <- rf_model
}

best_idx   <- which.min(hasil_iterasi$Test_RMSE)
best_mtry  <- hasil_iterasi$mtry[best_idx]
best_model <- model_list[[as.character(best_mtry)]]

cat("   ✓ Model optimal: mtry =", best_mtry,
    "| RMSE Uji =", round(hasil_iterasi$Test_RMSE[best_idx], 2), "\n")

# Metrik final pada test set
prediksi_final <- predict(best_model, newdata = test_data[, prediktor_cols])
aktual_final   <- test_data[[target_var]]
mae_final      <- mean(abs(aktual_final - prediksi_final))
rmse_final     <- sqrt(mean((aktual_final - prediksi_final)^2))
r2_final       <- cor(aktual_final, prediksi_final)^2
bias_final     <- mean(prediksi_final - aktual_final)

rmse_string <- formatC(rmse_final, format = "f", digits = 2)
saveRDS(best_model, file.path(output_dir_d, paste0("Model_RFR_mtry", best_mtry, "_RMSE", rmse_string, ".rds")))
write.csv(hasil_iterasi, file.path(output_dir_d, "1_ringkasan_iterasi_rfr.csv"), row.names = FALSE)

# ==============================================================================
# 4. VISUALISASI SAINTIFIK UNTUK REGRESI
# ==============================================================================
cat("\n3. Memproduksi Grafik Analisis Kinerja...\n")

# ------------------------------------------------------------------------------
# A. PLOT KONVERGENSI MODEL (OOB RMSE vs ntree) — Dual Axis + Rolling SD
# ------------------------------------------------------------------------------
oob_rmse_curve <- sqrt(best_model$mse)
n_trees        <- best_model$ntree
window_size    <- 50

rolling_sd <- numeric(n_trees)
rolling_sd[1:(window_size - 1)] <- NA
for(i in window_size:n_trees) {
  rolling_sd[i] <- sd(oob_rmse_curve[(i - window_size + 1):i])
}

oob_data <- data.frame(Trees = 1:n_trees, RMSE = oob_rmse_curve, Rolling_SD = rolling_sd)

threshold_sd <- 0.05
plateau_tree <- min(which(rolling_sd < threshold_sd))
if(is.infinite(plateau_tree)) plateau_tree <- n_trees

scale_factor <- max(oob_data$RMSE, na.rm = TRUE) / max(oob_data$Rolling_SD, na.rm = TRUE)

plot_conv <- ggplot(oob_data, aes(x = Trees)) +
  geom_line(aes(y = RMSE, color = "OOB RMSE"), linewidth = 1) +
  geom_line(aes(y = Rolling_SD * scale_factor, color = "Rolling SD (Variabilitas)"),
            linetype = "twodash", linewidth = 0.8) +
  geom_hline(yintercept = threshold_sd * scale_factor, linetype = "dotted",
             color = "blue", linewidth = 1) +
  geom_vline(xintercept = plateau_tree, linetype = "dashed",
             color = "darkred", linewidth = 0.8) +
  annotate("label", x = plateau_tree, y = max(oob_rmse_curve) * 0.95,
           label = paste("Konvergensi Tercapai\n(ntree =", plateau_tree, ")"),
           color = "darkred", fontface = "bold", fill = "white") +
  scale_y_continuous(
    name = "Out-Of-Bag (OOB) RMSE (%)",
    sec.axis = sec_axis(~ . / scale_factor, name = "Rolling SD (Jendela 50 Pohon)")
  ) +
  scale_color_manual(values = c("OOB RMSE" = "darkred", "Rolling SD (Variabilitas)" = "steelblue")) +
  theme_bw(base_size = 12) +
  labs(title    = "Dinamika Konvergensi Algoritma Regresi (Learning Curve)",
       subtitle = "Pembuktian matematis titik stabilisasi berdasarkan penurunan variabilitas internal (RMSE)",
       x = "Jumlah Pohon Keputusan (ntree)", color = "Indikator:") +
  theme(legend.position = "bottom", legend.background = element_rect(color = "gray"))

ggsave(file.path(output_dir_d, "2_Plot_Konvergensi_RMSE.png"),
       plot = plot_conv, width = 9, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# B. TABEL RINGKASAN METRIK NUMERIK
# ------------------------------------------------------------------------------
tabel_metrik <- data.frame(
  Metrik = c("Best mtry", "Jumlah Pohon (ntree)",
             "OOB RMSE (Internal)", "Test RMSE (Eksternal)",
             "Mean Absolute Error (MAE)", "R-Squared (R²)", "Bias Rata-Rata"),
  Nilai = c(
    best_mtry,
    best_model$ntree,
    round(sqrt(best_model$mse[best_model$ntree]), 2),
    round(rmse_final,  2),
    round(mae_final,   2),
    round(r2_final,    3),
    round(bias_final,  2)
  )
)

tema_tabel <- ttheme_minimal(
  core    = list(bg_params  = list(fill = c("white", "gray95")),
                 fg_params  = list(fontsize = 12)),
  colhead = list(bg_params  = list(fill = "darkcyan"),
                 fg_params  = list(col = "white", fontface = "bold", fontsize = 13))
)

t_grob   <- tableGrob(tabel_metrik, rows = NULL, theme = tema_tabel)
t_padded <- gtable::gtable_add_padding(t_grob, unit(c(1, 1, 1, 1), "cm"))
ggsave(file.path(output_dir_d, "3_Tabel_Metrik_Regresi.png"),
       plot = t_padded, width = 6, height = 4, bg = "white", dpi = 300)

# ------------------------------------------------------------------------------
# C. PLOT 1:1 — Kesesuaian Prediksi vs Observasi Lapangan
# ------------------------------------------------------------------------------
df_eval          <- data.frame(Aktual = aktual_final, Prediksi = prediksi_final)
df_eval$Residual <- df_eval$Aktual - df_eval$Prediksi
df_eval$AbsError <- abs(df_eval$Residual)

lm_fit    <- lm(Prediksi ~ Aktual, data = df_eval)
lm_r2     <- summary(lm_fit)$r.squared
lm_slope  <- coef(lm_fit)[2]
lm_interc <- coef(lm_fit)[1]

xy_min <- floor(min(c(df_eval$Aktual, df_eval$Prediksi)))
xy_max <- ceiling(max(c(df_eval$Aktual, df_eval$Prediksi)))

plot_1to1 <- ggplot(df_eval, aes(x = Aktual, y = Prediksi)) +
  geom_point(color = "steelblue", alpha = 0.6, size = 3) +
  # Garis kesesuaian sempurna (slope = 1, intercept = 0)
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "black", linewidth = 1) +
  # Garis regresi linear aktual
  geom_smooth(method = "lm", color = "darkred",
              se = TRUE, fill = "lightpink", linewidth = 0.9) +
  # Anotasi persamaan regresi & R² (vjust = 1 agar teks menggantung ke bawah dan tidak terpotong)
  annotate("label",
           x     = xy_min + (xy_max - xy_min) * 0.02,
           y     = xy_max,
           label = sprintf("Regresi Linear:\ny = %.2fx + %.2f\nR² = %.3f",
                           lm_slope, lm_interc, lm_r2),
           hjust = 0, vjust = 1, fontface = "bold", fill = "white",
           color = "darkred", size = 4) +
  scale_x_continuous(limits = c(xy_min, xy_max), expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(limits = c(xy_min, xy_max), expand = expansion(mult = c(0.05, 0.10))) +
  theme_bw(base_size = 12) +
  theme(plot.margin = ggplot2::margin(t = 15, r = 15, b = 15, l = 15)) +
  labs(title    = "Kesesuaian Nilai Prediksi Terhadap Observasi Lapangan",
       subtitle = "Garis putus-putus merepresentasikan kesesuaian sempurna (1:1)",
       x = "Persentase Tutupan Aktual (%)",
       y = "Persentase Tutupan Prediksi (%)")

ggsave(file.path(output_dir_d, "4_plot_1to1.png"),
       plot = plot_1to1, width = 7.5, height = 7, dpi = 300)

# ------------------------------------------------------------------------------
# D. RMSE SCATTER PLOT — Deviasi Individual + Selimut Toleransi ±RMSE
# ------------------------------------------------------------------------------
ribbon_df <- data.frame(Aktual = c(xy_min, xy_max))

plot_rmse_scatter <- ggplot(df_eval, aes(x = Aktual, y = Prediksi)) +
  geom_ribbon(data = ribbon_df,
              aes(x = Aktual, ymin = Aktual - rmse_final, ymax = Aktual + rmse_final),
              inherit.aes = FALSE, fill = "gold", alpha = 0.20) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "gray30", linewidth = 0.9) +
  geom_point(aes(color = AbsError), size = 3.5, alpha = 0.85) +
  scale_color_gradientn(
    colours = c("steelblue", "gold", "orangered"),
    name    = "Abs. Error (%)"
  ) +
  annotate("label",
           x     = xy_min + (xy_max - xy_min) * 0.02,
           y     = xy_max - (xy_max - xy_min) * 0.05,
           label = sprintf("RMSE = %.2f%%\nMAE  = %.2f%%\nBias = %.2f%%\nR²   = %.3f",
                           rmse_final, mae_final, bias_final, r2_final),
           hjust = 0, vjust = 1,
           fontface = "bold", fill = "white", color = "black", size = 4) +
  annotate("text",
           x = xy_max, y = xy_max + rmse_final,
           label = sprintf("+%.2f%% (RMSE)", rmse_final),
           hjust = 1, vjust = -0.5, color = "darkgoldenrod", size = 3.5, fontface = "italic") +
  annotate("text",
           x = xy_max, y = xy_max - rmse_final,
           label = sprintf("-%.2f%% (RMSE)", rmse_final),
           hjust = 1, vjust = 1.5, color = "darkgoldenrod", size = 3.5, fontface = "italic") +
  # Ekspansi margin kanan agar label +RMSE tidak menabrak garis tepi
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  theme_bw(base_size = 12) +
  theme(plot.margin = ggplot2::margin(t = 15, r = 20, b = 15, l = 15)) +
  labs(title    = "Sebaran Kesalahan Prediksi Individual (RMSE Scatter)",
       subtitle = sprintf("Zona kuning = toleransi ±1 RMSE (%.2f%%); warna titik = magnitude absolute error",
                          rmse_final),
       x = "Persentase Tutupan Aktual (%)",
       y = "Persentase Tutupan Prediksi (%)")

ggsave(file.path(output_dir_d, "5_plot_rmse_scatter.png"),
       plot = plot_rmse_scatter, width = 8.5, height = 7, dpi = 300)

# ------------------------------------------------------------------------------
# E. PLOT RESIDUAL — Diagnosis Pola Kesalahan Sistematis
# ------------------------------------------------------------------------------
plot_resid <- ggplot(df_eval, aes(x = Prediksi, y = Residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  # Titik oranye solid persis seperti pada gambar 5_plot_residual.png
  geom_point(color = "darkorange", alpha = 0.6, size = 3) +
  # Kurva LOESS warna biru
  geom_smooth(method = "loess", color = "blue", se = FALSE, linewidth = 1) +
  theme_bw(base_size = 12) +
  # Memastikan margin kanvas proporsional dan teks aman
  theme(plot.margin = ggplot2::margin(t = 15, r = 15, b = 15, l = 15)) +
  labs(title    = "Sebaran Residual Model",
       subtitle = "Mendiagnosis pola kesalahan estimasi (Heteroskedastisitas)",
       x = "Nilai Prediksi (%)",
       y = "Residual (Aktual - Prediksi)")

ggsave(file.path(output_dir_d, "15_plot_residual.png"),
       plot = plot_resid, width = 9, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# F. PLOT VARIABLE IMPORTANCE (%IncMSE) — Penamaan B2/B3/B4
# ------------------------------------------------------------------------------
imp_df          <- as.data.frame(importance(best_model))
imp_df$Feature  <- rownames(imp_df)

plot_imp <- ggplot(imp_df, aes(x = reorder(Feature, `%IncMSE`), y = `%IncMSE`)) +
  geom_bar(stat = "identity", fill = "seagreen", width = 0.6) +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(title    = "Tingkat Kepentingan Variabel Prediktor (%IncMSE)",
       subtitle = "Besaran lonjakan error (MSE) apabila band spektral dihilangkan dari model regresi",
       x = "Band Spektral",
       y = "Persentase Kenaikan MSE (%IncMSE)")

ggsave(file.path(output_dir_d, "6_plot_variable_importance.png"),
       plot = plot_imp, width = 8, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# G. PLOT SENSITIVITAS GRID SEARCH (OOB RMSE vs Test RMSE per mtry)
# ------------------------------------------------------------------------------
hasil_long <- hasil_iterasi %>%
  pivot_longer(cols = c(OOB_RMSE, Test_RMSE),
               names_to = "Metrik", values_to = "Nilai")

plot_mtry <- ggplot(hasil_long, aes(x = mtry, y = Nilai, color = Metrik, group = Metrik)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_text(aes(label = sprintf("%.2f", Nilai)),
            vjust = -1.2, show.legend = FALSE, size = 3.5, fontface = "bold") +
  geom_vline(xintercept = best_mtry, linetype = "dotted",
             color = "darkgreen", linewidth = 1) +
  annotate("label",
           x = best_mtry,
           y = max(hasil_long$Nilai) * 1.05,
           label = paste("mtry Optimal:", best_mtry),
           color = "darkgreen", fontface = "bold") +
  scale_color_manual(
    values = c("OOB_RMSE" = "firebrick", "Test_RMSE" = "steelblue"),
    labels = c("OOB_RMSE"  = "OOB RMSE (Internal)",
               "Test_RMSE" = "Test RMSE (Eksternal)")
  ) +
  scale_x_continuous(breaks = mtry_vals) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  theme_bw(base_size = 12) +
  labs(title    = "Profil Kinerja Grid Search Hyperparameter (Regresi)",
       subtitle = "Perbandingan OOB RMSE internal vs Test RMSE eksternal per skenario mtry",
       x = "Jumlah Prediktor per Split (mtry)",
       y = "RMSE (%)",
       color = "Metrik:") +
  theme(legend.position = "bottom")

ggsave(file.path(output_dir_d, "7_plot_sensitivitas_mtry.png"),
       plot = plot_mtry, width = 9, height = 6, dpi = 300)

# ==============================================================================
# 5. INFERENSI SPASIAL — RASTER KONTINU & VEKTOR INTERVAL
# ==============================================================================
cat("\n4. Memulai Pemetaan Spasial...\n")

citra <- rast(citra_origin_path)

# Crop dan mask citra ke area lamun
if(crs(citra) != crs(mask_lamun)) mask_lamun <- st_transform(mask_lamun, crs(citra))
citra_masked  <- crop(citra, vect(mask_lamun), mask = TRUE)
citra_visible <- citra_masked[[1:n_bands_use]]
names(citra_visible) <- prediktor_cols

cat("   -> Melakukan prediksi nilai tutupan kontinu...\n")
peta_regresi <- predict(citra_visible, best_model, na.rm = TRUE)

tif_output <- file.path(output_dir_d, "8_Peta_Persentase_Lamun_Kontinu.tif")
writeRaster(peta_regresi, tif_output, overwrite = TRUE)
cat("   ✓ Peta Raster TIF tersimpan.\n")

cat("   -> Mereklasifikasi raster ke interval kelas untuk ekspor vektor...\n")
rcl_mat <- matrix(c(
  -Inf,  25, 1,
  25,  50, 2,
  50,  75, 3,
  75, Inf, 4
), ncol = 3, byrow = TRUE)

peta_interval <- classify(peta_regresi, rcl_mat, right = TRUE)

tryCatch({
  vec_map <- as.polygons(peta_interval, dissolve = TRUE)
  sf_map  <- st_as_sf(vec_map)
  
  colnames(sf_map)[1] <- "ID_Kelas"
  keterangan_kelas    <- c("1" = "0 - 25%", "2" = "25 - 50%",
                           "3" = "50 - 75%", "4" = "75 - 100%")
  sf_map$Tutupan  <- keterangan_kelas[as.character(sf_map$ID_Kelas)]
  sf_map$Luas_Ha  <- as.numeric(st_area(sf_map)) / 10000
  
  shp_output <- file.path(output_dir_d, "9_Peta_Interval_Tutupan.shp")
  st_write(sf_map, shp_output,
           driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
  cat("   ✓ Peta Vektor interval kelas tersimpan.\n")
  
}, error = function(e) {
  cat("   ⚠️ Proses vektorisasi terhenti:", e$message, "\n")
})

cat("\nSelesai\n")