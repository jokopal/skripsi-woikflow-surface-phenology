################################################################################
# PREPARATION SAMPEL MODEL RFR 
################################################################################

library(sf)
library(dplyr)
library(ggplot2)
library(caret)
# ==============================================================================
# 1. KONFIGURASI PATH & VARIABEL
# ==============================================================================
project_dir  <- "D:/project"                 
input_shp    <- file.path(project_dir, "codeclass_subset.shp") 

# Output difokuskan ke satu direktori final
output_dir   <- file.path(project_dir, "#skenario_fix_coba/0_sample_data/data_rfr")    
target_field <- "PLAMUN"                               

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("============================================================\n")
cat("MEMULAI PREPARASI DATA REGRESI \n")
cat("============================================================\n\n")

# ==============================================================================
# 2. LOAD DATA & PEMBUATAN STRATA (BINNING)
# ==============================================================================
cat("Membaca Shapefile Data Lapangan...\n")
shp <- st_read(input_shp, quiet = TRUE)

if(!target_field %in% names(shp)) stop(paste("❌ Kolom target", target_field, "tidak ditemukan!"))

# Membuat Binning (Interval Kelas) untuk tujuan Stratifikasi
# Hal ini menjamin bahwa sampel dengan tutupan rendah, sedang, hingga tinggi 
# akan terbagi rata 70:30 antara Train dan Test.
cat("Membuat interval strata (binning) untuk keseimbangan distribusi...\n")
shp <- shp %>%
  mutate(
    strata_temp = cut(
      .data[[target_field]], 
      breaks = c(-Inf, 0, 25, 50, 75, Inf), 
      labels = c("0%", "1-25%", "26-50%", "51-75%", "76-100%"),
      include.lowest = TRUE
    )
  )

# ==============================================================================
# 3. STRATIFIED SPLITTING (70% TRAIN : 30% TEST)
# ==============================================================================
cat("\nMelakukan pemisahan proporsional Train/Test (70:30)...\n")

set.seed(123) 
# createDataPartition memastikan proporsi interval data target terjaga sempurna
train_indices <- createDataPartition(shp$strata_temp, p = 0.70, list = FALSE)

train_shp <- shp[train_indices, ]
test_shp  <- shp[-train_indices, ]

train_shp$Tipe <- "Train"
test_shp$Tipe  <- "Test"
all_samples    <- rbind(train_shp, test_shp)

# Cek Distribusi (Info Konsol)
cat("  -> Total Sampel Populasi :", nrow(shp), "titik\n")
cat("  -> Total Sampel Train    :", nrow(train_shp), "titik\n")
cat("  -> Total Sampel Test     :", nrow(test_shp), "titik\n\n")

cat("  Statistik Deskriptif:\n")
cat("  -> Train", target_field, ": Mean =", round(mean(train_shp[[target_field]], na.rm=TRUE), 1), 
    "| Min =", min(train_shp[[target_field]], na.rm=TRUE), 
    "| Max =", max(train_shp[[target_field]], na.rm=TRUE), "\n")
cat("  -> Test", target_field, " : Mean =", round(mean(test_shp[[target_field]], na.rm=TRUE), 1),  
    "| Min =", min(test_shp[[target_field]], na.rm=TRUE),  
    "| Max =", max(test_shp[[target_field]], na.rm=TRUE), "\n\n")


# ==============================================================================
# 4. VISUALISASI SAINTIFIK (SPASIAL & DISTRIBUSI)
# ==============================================================================
cat("Merender grafik laporan visual (Spasial & Kepadatan)...\n")

# A. PLOT SEBARAN SPASIAL (2 PANEL TERPISAH)
all_samples_plot <- all_samples %>%
  group_by(Tipe) %>%
  mutate(Label_Panel = paste0(Tipe, " (n = ", n(), ")")) %>%
  ungroup()

plot_sebaran <- ggplot(all_samples_plot) +
  geom_sf(aes(color = Tipe, shape = Tipe), size = 1.2, alpha = 0.6) +
  scale_color_manual(values = c("Train" = "blue", "Test" = "red")) +
  facet_wrap(~Label_Panel) + 
  theme_bw(base_size = 12) +
  labs(title = "Persebaran Spasial Sampel Regresi (Stratified 70:30)",
       subtitle = "Titik sampel dikontrol berdasarkan interval kerapatan agar tidak bias spasial",
       x = "Longitude", y = "Latitude") +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "lightgray"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(output_dir, "1_plot_sebaran_spasial.png"), plot = plot_sebaran, width = 10, height = 5, dpi = 300)

# B. EVALUASI DISTRIBUSI TARGET VARIABEL (DENSITAS PLAMUN)
plot_target <- ggplot(all_samples, aes(x = .data[[target_field]], fill = Tipe)) +
  geom_density(alpha = 0.5, color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("Train" = "#1b9e77", "Test" = "#d95f02")) +
  theme_bw(base_size = 12) +
  labs(title = "Kurva Densitas Variabel Target Regresi", 
       subtitle = paste("Distribusi keseimbangan persentase tutupan lamun antara Train dan Test"),
       x = "Persentase Tutupan Lapangan (%)", y = "Densitas Kepadatan Data") +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        legend.title = element_blank())

ggsave(file.path(output_dir, "2_distribusi_target_regresi.png"), plot = plot_target, width = 8, height = 6, dpi = 300)


# ==============================================================================
# 5. EKSPOR DATA FINAL UNTUK PEMODELAN
# ==============================================================================
cat("Menyimpan shapefile final (Tanpa ekstraksi raster)...\n")

# Membuang kolom bantuan strata_temp dan Tipe agar Shapefile tetap bersih
train_shp_final <- train_shp %>% select(-Tipe, -strata_temp)
test_shp_final  <- test_shp  %>% select(-Tipe, -strata_temp)

st_write(train_shp_final, file.path(output_dir, "train_rfr.shp"), driver = "ESRI Shapefile", delete_layer=TRUE, quiet=TRUE)
st_write(test_shp_final,  file.path(output_dir, "test_rfr.shp"),  driver = "ESRI Shapefile", delete_layer=TRUE, quiet=TRUE)

# ==============================================================================
# 6. KURVA DENSITAS SPEKTRAL B2 (TRAIN VS TEST)
# ==============================================================================
cat("\nMengekstrak nilai Band 2 Citra Origin untuk Kurva Densitas (Train vs Test)...\n")
library(terra) # Pastikan terra dimuat untuk membaca citra

# Definisikan path citra (Sesuaikan jika nama file citra origin Anda berbeda)
citra_path <- file.path(project_dir, "citra_origin_s3.tif") 

if(file.exists(citra_path)) {
  citra_raster <- rast(citra_path)
  
  # Ekstrak nilai spektral ke objek all_samples yang berisi Train dan Test
  pts_extract <- terra::extract(citra_raster, vect(all_samples))
  band_target <- names(citra_raster)[2] # Asumsi B2 (Green) ada di indeks ke-2
  all_samples$B2_Green <- pts_extract[[2]]
  
  # Plot Kurva Densitas Spektral (Train vs Test)
  p_density_b2 <- ggplot(all_samples %>% filter(!is.na(B2_Green)), 
                         aes(x = B2_Green, fill = Tipe, color = Tipe)) +
    geom_density(alpha = 0.5, linewidth = 1) +
    scale_fill_manual(values = c("Train" = "#185FA5", "Test" = "#e6550d")) +
    scale_color_manual(values = c("Train" = "#0C447C", "Test" = "#b30000")) +
    theme_bw(base_size = 12) +
    labs(title = "Kurva Densitas Spektral Band 2 (Hijau): Train vs Test - Regresi RF",
         subtitle = "Membuktikan keseimbangan distribusi nilai piksel antara data latih (70%) dan uji (30%)",
         x = paste("Reflektansi / DN -", band_target), y = "Densitas",
         fill = "Dataset", color = "Dataset") +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  
  ggsave(file.path(output_dir, "3_Kurva_Densitas_Spektral_TrainTest.png"), p_density_b2, width=8, height=5, dpi=300)
  cat("  -> [OK] Plot Densitas Spektral B2 (Train vs Test) tersimpan.\n")
} else {
  cat("  -> [WARNING] File citra_origin_s3.tif tidak ditemukan. Plot densitas dilewati.\n")
}


# ==============================================================================
# 7. LAPORAN METRIK PREPARASI DATA REGRESI (.TXT)
# ==============================================================================
cat("\nMengekstrak Laporan Metrik Preparasi Regresi...\n")

report_file <- file.path(output_dir, "4_Laporan_Metrik_Regresi.txt")

capture.output({
  cat("==================================================================\n")
  cat("LAPORAN PREPARASI DATA & STRATIFIED SPLIT MODEL REGRESI (RFR)\n")
  cat("==================================================================\n\n")
  
  cat("1. INFORMASI UMUM DATASET\n")
  cat(sprintf("   - Total Populasi Sampel : %d titik\n", nrow(shp)))
  cat(sprintf("   - Target Variabel       : %s\n\n", target_field))
  
  cat("2. DISTRIBUSI STRATIFIKASI (INTERVAL KELAS TARGET)\n")
  cat("   (Digunakan untuk menjamin keseimbangan rentang data saat splitting 70:30)\n")
  print(table(shp$strata_temp))
  cat("\n")
  
  cat("3. DISTRIBUSI PEMBAGIAN DATA LATIH (TRAIN) & UJI (TEST)\n")
  cat(sprintf("   - Data Latih (Train) : %d titik (%.1f%%)\n", nrow(train_shp), (nrow(train_shp)/nrow(shp))*100))
  cat(sprintf("   - Data Uji (Test)    : %d titik (%.1f%%)\n\n", nrow(test_shp), (nrow(test_shp)/nrow(shp))*100))
  
  cat("4. STATISTIK DESKRIPTIF TARGET VARIABEL (Train vs Test)\n")
  cat(sprintf("   [TRAIN] Mean: %.2f | Min: %.2f | Max: %.2f | SD: %.2f\n", 
              mean(train_shp[[target_field]], na.rm=TRUE), min(train_shp[[target_field]], na.rm=TRUE), 
              max(train_shp[[target_field]], na.rm=TRUE), sd(train_shp[[target_field]], na.rm=TRUE)))
  cat(sprintf("   [TEST]  Mean: %.2f | Min: %.2f | Max: %.2f | SD: %.2f\n", 
              mean(test_shp[[target_field]], na.rm=TRUE), min(test_shp[[target_field]], na.rm=TRUE), 
              max(test_shp[[target_field]], na.rm=TRUE), sd(test_shp[[target_field]], na.rm=TRUE)))
  
}, file = report_file)

cat("\nSelesai\n")