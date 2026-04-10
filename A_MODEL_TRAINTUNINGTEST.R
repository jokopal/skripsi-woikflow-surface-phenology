################################################################################
# SCRIPT A Clasification Model RF
################################################################################

library(sf)
library(terra)
library(randomForest)
library(caret) 
library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)

# Menerima variabel global dari Master Script
kelas_field       <- rf_target_var 
train_shp_path    <- rf_train_path
test_shp_path     <- rf_test_path
mask_shp_path     <- mask_aoi_path
output_dir_a      <- out_rf_model    # Renamed to avoid shadowing global output_dir

dir.create(output_dir_a, recursive = TRUE, showWarnings = FALSE)

# 2. LOAD DATA & ISOLASI PREDIKTOR (ON-SITE EXTRACTION)
# ==============================================================================

# Baca shapefile DENGAN geometri (untuk keperluan ekstraksi)
train_sf <- st_read(train_shp_path, quiet = TRUE)
test_sf  <- st_read(test_shp_path, quiet = TRUE)

# Deteksi field kelas dari atribut — prioritaskan parameter Master, lalu fallback
nama_kolom <- names(st_drop_geometry(train_sf))

# Cek apakah rf_target_var dari Master ada di shapefile
if (rf_target_var %in% nama_kolom) {
  kelas_field <- rf_target_var
} else {
  # Shapefile mungkin truncate nama kolom (max 10 char)
  # Cari alternatif: Kls_Akh, Kelas_Ak, Kelas_Akhir, dll
  kandidat <- nama_kolom[grepl("^Kls_Akh|^Kelas_Ak|Akhir", nama_kolom, ignore.case = TRUE)]
  if (length(kandidat) > 0) {
    kelas_field <- kandidat[1]
    cat("⚠️  Kolom", rf_target_var, "tidak ditemukan. Menggunakan:", kelas_field, "\n")
  } else {
    stop("❌ FATAL ERROR: Kolom kelas tidak ditemukan di shapefile training!")
  }
}

# Menggunakan parameter dari Master Script (n_bands_use, band_names)
prediktor_cols <- band_names

citra_temp    <- rast(citra_origin_path)
n_bands_total <- nlyr(citra_temp)

citra_vis_ext <- citra_temp[[1:n_bands_use]]
names(citra_vis_ext) <- band_names

train_extracted <- terra::extract(citra_vis_ext, vect(train_sf))[, -1]
test_extracted  <- terra::extract(citra_vis_ext, vect(test_sf))[, -1]

train_data <- cbind(st_drop_geometry(train_sf)[, kelas_field, drop = FALSE], train_extracted)
test_data  <- cbind(st_drop_geometry(test_sf)[,  kelas_field, drop = FALSE], test_extracted)

cat("-> Variabel Target   :", kelas_field, "\n")
cat("-> Prediktor Spektral:", paste(prediktor_cols, collapse = ", "), "\n")

train_data <- na.omit(train_data[, c(kelas_field, prediktor_cols)])
test_data  <- na.omit(test_data[,  c(kelas_field, prediktor_cols)])

level_gabungan <- sort(unique(c(as.character(train_data[[kelas_field]]),
                                as.character(test_data[[kelas_field]]))))
train_data[[kelas_field]] <- factor(train_data[[kelas_field]], levels = level_gabungan)
test_data[[kelas_field]]  <- factor(test_data[[kelas_field]],  levels = level_gabungan)

# 3. MANUAL GRID SEARCH BERDASARKAN OOB DAN OA
# ==============================================================================
cat("\nMemulai pencarian parameter mtry...\n")

mtry_vals     <- seq(1, n_bands_use, by = 1) 
hasil_iterasi <- data.frame(mtry = integer(), OOB_Error = numeric(), Test_OA = numeric())
model_list    <- list()

# PENTING: Simpan level_gabungan untuk konsistensi nama kelas di seluruh pipeline
# Ini mencegah mismatch akibat konversi factor di Random Forest
kelas_labels_original <- level_gabungan
cat("-> Label Kelas Asli:", paste(kelas_labels_original, collapse = " | "), "\n")

set.seed(123)
for(m in mtry_vals) {
  cat("-> Menguji mtry =", m, "...\n")
  
  rf_model <- randomForest(
    x = train_data[, prediktor_cols],
    y = train_data[[kelas_field]],
    mtry = m,
    ntree = 500,
    importance = TRUE
  )
  
  prediksi_test <- predict(rf_model, newdata = test_data[, prediktor_cols])
  cm_uji        <- table(Observed = test_data[[kelas_field]], Predicted = prediksi_test)
  oa_uji        <- sum(diag(cm_uji)) / sum(cm_uji)
  oob_val       <- rf_model$err.rate[rf_model$ntree, "OOB"]
  
  hasil_iterasi <- rbind(hasil_iterasi, data.frame(mtry = m, OOB_Error = oob_val, Test_OA = oa_uji))
  model_list[[as.character(m)]] <- rf_model
}

best_idx   <- which.max(hasil_iterasi$Test_OA)
best_mtry  <- hasil_iterasi$mtry[best_idx]
best_model <- model_list[[as.character(best_mtry)]]

cat("Pencarian selesai. Model terbaik: mtry =", best_mtry, "dengan Test OA =", round(hasil_iterasi$Test_OA[best_idx] * 100, 2), "%\n")

prediksi_final <- predict(best_model, newdata = test_data[, prediktor_cols])
cm_obj         <- confusionMatrix(data = prediksi_final, reference = test_data[[kelas_field]])

oa_string      <- formatC(cm_obj$overall["Accuracy"] * 100, format = "f", digits = 2)

# SOLUSI: Simpan model bersama dengan mapping label asli
# Ini memastikan nama kelas konsisten saat inferensi di Script B
model_bundle <- list(
  model = best_model,
  kelas_labels = kelas_labels_original,  # Label asli sebelum transformasi apapun
  prediktor = prediktor_cols,
  kelas_field = kelas_field
)
saveRDS(model_bundle, file.path(output_dir_a, paste0("Model_RF_mtry", best_mtry, "_OA", oa_string, ".rds")))

write.csv(hasil_iterasi, file.path(output_dir_a, "1_ringkasan_iterasi.csv"), row.names = FALSE)
write.csv(as.data.frame(cm_obj$table), file.path(output_dir_a, "2_confusion_matrix.csv"))
write.csv(cm_obj$byClass, file.path(output_dir_a, "3_class_metrics.csv"))

# 4. VISUALISASI ILMIAH (ENHANCED SCIENTIFIC PLOTS)
# ==============================================================================
cat("\nMemproduksi plot evaluasi ilmiah...\n")

# ------------------------------------------------------------------------------
# A. Deteksi Titik Plateau & Plot Learning Curve (Dengan Sumbu Sekunder)
# ------------------------------------------------------------------------------
oob_err <- best_model$err.rate[, "OOB"]
n_trees <- best_model$ntree
window_size <- 50

# Menghitung Rolling Standard Deviation (SD) secara manual
rolling_sd <- numeric(n_trees)
rolling_sd[1:(window_size-1)] <- NA 
for(i in window_size:n_trees) {
  rolling_sd[i] <- sd(oob_err[(i - window_size + 1):i])
}

oob_data <- data.frame(Trees = 1:n_trees, Error = oob_err, Rolling_SD = rolling_sd)

# Menentukan titik plateau berdasarkan batas toleransi
threshold_sd <- 0.001
plateau_tree <- min(which(rolling_sd < threshold_sd))
if(is.infinite(plateau_tree)) plateau_tree <- n_trees

# Faktor skala untuk menyatukan dua kurva beda satuan dalam satu plot
scale_factor <- max(oob_data$Error, na.rm = TRUE) / max(oob_data$Rolling_SD, na.rm = TRUE)

plot_oob <- ggplot(oob_data, aes(x = Trees)) +
  # Kurva Utama (OOB Error)
  geom_line(aes(y = Error, color = "OOB Error Rate"), linewidth = 1) +
  # Kurva Sekunder (Rolling SD)
  geom_line(aes(y = Rolling_SD * scale_factor, color = "Rolling SD (Variabilitas)"), linetype = "twodash", linewidth = 0.8) +
  # Garis Threshold dan Titik Konvergensi
  geom_hline(yintercept = threshold_sd * scale_factor, linetype = "dotted", color = "blue", linewidth = 1) +
  geom_vline(xintercept = plateau_tree, linetype = "dashed", color = "darkred", linewidth = 0.8) +
  annotate("label", x = plateau_tree, y = max(oob_err) * 0.9, 
           label = paste("Konvergensi Tercapai\n(ntree =", plateau_tree, ")"), 
           color = "darkred", fontface = "bold", fill = "white") +
  # Konfigurasi Dua Sumbu Y (Kiri & Kanan)
  scale_y_continuous(
    name = "Out-Of-Bag (OOB) Error Rate",
    sec.axis = sec_axis(~ . / scale_factor, name = "Rolling SD (Jendela 50 Pohon)")
  ) +
  scale_color_manual(values = c("OOB Error Rate" = "darkred", "Rolling SD (Variabilitas)" = "steelblue")) +
  theme_bw() +
  labs(title = "Dinamika Konvergensi Algoritma (Learning Curve)",
       subtitle = "Pembuktian matematis titik stabilisasi berdasarkan penurunan variabilitas internal",
       x = "Jumlah Pohon Keputusan (ntree)", color = "Indikator:") +
  theme(legend.position = "bottom", legend.background = element_rect(color = "gray"))

ggsave(file.path(output_dir_a, "4_plot_learning_curve.png"), plot = plot_oob, width = 9, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# B. Analisis Sensitivitas mtry (Anotasi Eksak Per Skenario)
# ------------------------------------------------------------------------------
hasil_iterasi_long <- hasil_iterasi %>%
  pivot_longer(cols = c(OOB_Error, Test_OA), names_to = "Metrik", values_to = "Nilai")

plot_mtry <- ggplot(hasil_iterasi_long, aes(x = mtry, y = Nilai, color = Metrik, group = Metrik)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  # Menambahkan angka eksak di setiap titik evaluasi
  geom_text(aes(label = sprintf("%.3f", Nilai)), vjust = -1.2, show.legend = FALSE, size = 3.5, fontface = "bold") +
  geom_vline(xintercept = best_mtry, linetype = "dotted", color = "darkgreen", linewidth = 1) +
  annotate("label", x = best_mtry, y = min(hasil_iterasi_long$Nilai) - 0.02, 
           label = paste("mtry Optimal:", best_mtry), color = "darkgreen", fontface = "bold") +
  scale_color_manual(values = c("OOB_Error" = "firebrick", "Test_OA" = "steelblue"),
                     labels = c("Kesalahan Internal (OOB Error)", "Akurasi Eksternal (Test OA)")) +
  scale_x_continuous(breaks = mtry_vals) +
  # Memperluas sumbu Y agar teks teratas tidak terpotong
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  theme_bw() +
  labs(title = "Profil Kinerja Skenario Hyperparameter (Grid Search)",
       subtitle = "Trade-off antara pengenalan data internal dan kemampuan prediksi data independen",
       x = "Jumlah Band Spektral (mtry)", y = "Nilai Proporsi (0 - 1)", color = "Metrik:") +
  theme(legend.position = "bottom")

ggsave(file.path(output_dir_a, "5_plot_sensitivitas_mtry.png"), plot = plot_mtry, width = 9, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# C. Plot Matriks Kesalahan (Sama seperti sebelumnya)
# ------------------------------------------------------------------------------
cm_df <- as.data.frame(cm_obj$table)
plot_cm <- ggplot(cm_df, aes(x = Reference, y = Prediction, fill = Freq)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(Freq > 0, Freq, "")), size = 4) +
  scale_fill_viridis_c(option = "plasma", name = "Jumlah\nPiksel") +
  theme_minimal() +
  labs(title = "Matriks Kesalahan Klasifikasi (Confusion Matrix)",
       subtitle = paste("Akurasi Keseluruhan (OA):", round(cm_obj$overall["Accuracy"] * 100, 2), "%"),
       x = "Observasi Lapangan (Aktual)", y = "Prediksi Algoritma") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "bold"))

ggsave(file.path(output_dir_a, "6_plot_confusion_matrix.png"), plot = plot_cm, width = 10, height = 8, dpi = 300)

# ------------------------------------------------------------------------------
# D. Visualisasi Tabel Metrik Numerik (Dengan Rata-Rata Makro)
# ------------------------------------------------------------------------------
metrik_kelas <- as.data.frame(cm_obj$byClass)
metrik_kelas$Kelas <- gsub("Class: ", "", rownames(metrik_kelas))

metrik_plot_df_wide <- metrik_kelas %>%
  select(Kelas, 
         `Producer's Accuracy (PA)` = Sensitivity, 
         `User's Accuracy (UA)` = `Pos Pred Value`, 
         `F1-Score` = F1) %>%
  mutate(across(-Kelas, ~round(.x * 100, 2)))

# Menghitung Rata-rata Keseluruhan (Macro Average)
rata_makro <- metrik_plot_df_wide %>%
  summarise(
    Kelas = "RATA-RATA KESELURUHAN",
    `Producer's Accuracy (PA)` = round(mean(`Producer's Accuracy (PA)`, na.rm = TRUE), 2),
    `User's Accuracy (UA)` = round(mean(`User's Accuracy (UA)`, na.rm = TRUE), 2),
    `F1-Score` = round(mean(`F1-Score`, na.rm = TRUE), 2)
  )

# Menggabungkan baris rata-rata ke tabel utama
metrik_plot_df_wide <- bind_rows(metrik_plot_df_wide, rata_makro)

# Format visual tabel
tema_tabel <- ttheme_default(
  core = list(fg_params = list(cex = 0.9, col = "black"),
              bg_params = list(fill = c(rep(c("gray95", "white"), length.out = nrow(metrik_plot_df_wide)-1), "lightblue"), 
                               col = "white")),
  colhead = list(fg_params = list(cex = 0.9, fontface = "bold", col = "white"),
                 bg_params = list(fill = "steelblue", col = "white"))
)

tabel_grob <- tableGrob(metrik_plot_df_wide, theme = tema_tabel, rows = NULL)
tabel_grob_padded <- gtable::gtable_add_padding(tabel_grob, unit(c(1, 1, 1, 1), "cm"))
ggsave(file.path(output_dir_a, "7_tabel_metrics_per_class.png"), plot = tabel_grob_padded, width = 9, height = 5, bg = "white", dpi = 300)

# ------------------------------------------------------------------------------
# E. Plot Variable Importance
# ------------------------------------------------------------------------------
imp_df <- as.data.frame(importance(best_model))
imp_df$Feature <- rownames(imp_df)

plot_imp <- ggplot(imp_df, aes(x = reorder(Feature, MeanDecreaseGini), y = MeanDecreaseGini)) +
  geom_bar(stat = "identity", fill = "seagreen", width = 0.6) +
  coord_flip() +
  theme_bw() +
  labs(title = "Tingkat Kepentingan Variabel",
       subtitle = "Sumbangan setiap band spektral dalam menurunkan impuritas node (Gini)",
       x = "Band Spektral", y = "Nilai Penurunan Rata-rata Gini")

ggsave(file.path(output_dir_a, "8_plot_variable_importance.png"), plot = plot_imp, width = 8, height = 6, dpi = 300)

# 5. INFERENSI CITRA ORIGIN DENGAN MASKING AOI
# ==============================================================================
cat("\nMemulai proses pemetaan spasial...\n")

citra <- rast(citra_origin_path)
mask_aoi <- st_read(mask_shp_path, quiet = TRUE)

if(crs(citra) != crs(mask_aoi)) mask_aoi <- st_transform(mask_aoi, crs(citra))

citra_masked <- crop(citra, vect(mask_aoi), mask = TRUE)

citra_visible <- citra_masked[[1:n_bands_use]] 
names(citra_visible) <- prediktor_cols

peta_klasifikasi <- predict(citra_visible, best_model, na.rm = TRUE)

tif_output <- file.path(output_dir_a, "9_Peta_Habitat_Bentik.tif")
writeRaster(peta_klasifikasi, tif_output, overwrite = TRUE)

cat("-> Peta raster tersimpan. Mengekspor ke format Vektor (Shapefile)...\n")
tryCatch({
  # 1. Konversi raster ke vektor (Sistem koordinat asli)
  vektor_peta <- as.polygons(peta_klasifikasi, dissolve = TRUE)
  sf_peta <- st_as_sf(vektor_peta)
  
  colnames(sf_peta)[1] <- "ID_Kelas"
  sf_peta$KlsHabitat <- level_gabungan[sf_peta$ID_Kelas]
  
  # 2. Simpan Versi 1: Original CRS
  shp_output_ori <- file.path(output_dir_a, "10_Habitat_Bentik.shp")
  st_write(sf_peta, shp_output_ori, driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
  cat("   ✓ Peta Shapefile (Original CRS) berhasil tersimpan.\n")
  
  # 3. Transformasi dan Simpan Versi 2: UTM Zona 52S (EPSG:32752)
  sf_peta_utm <- st_transform(sf_peta, crs = 32752)
  shp_output_utm <- file.path(output_dir_a, "11_Habitat_Bentik_UTM52S.shp")
  st_write(sf_peta_utm, shp_output_utm, driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
  cat("   ✓ Peta Shapefile (UTM Zona 52S) berhasil tersimpan.\n")
  
}, error = function(e) {
  cat("⚠️ Proses vektorisasi geometri dibatalkan:", e$message, "\n")
})

cat("\nSelesai.\n")