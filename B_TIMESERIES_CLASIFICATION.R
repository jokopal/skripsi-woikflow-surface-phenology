################################################################################
# SCRIPT B Time-series Clasification RF
################################################################################

library(sf)
library(terra)
library(randomForest)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

model_dir         <- out_rf_model
mask_shp_path     <- mask_aoi_path 
output_base       <- out_ts_class

map_dir           <- file.path(output_base, "maps")
vec_dir           <- file.path(output_base, "vectors")
report_dir        <- file.path(output_base, "reports")
for(d in c(map_dir, vec_dir, report_dir)) dir.create(d, recursive=TRUE, showWarnings=FALSE)

cat("============================================================\n")
cat("MEMULAI BATCH INFERENCE TIME-SERIES (24 CITRA)\n")
cat("============================================================\n\n")

# 2. LOAD MODEL DAN REFERENSI SPASIAL
# ==============================================================================
cat("1. Memuat Model dan Referensi Spasial...\n")

model_files <- list.files(model_dir, pattern = "\\.rds$", full.names = TRUE)
if(length(model_files) == 0) stop("❌ FATAL ERROR: Model RDS tidak ditemukan!")
model_bundle <- readRDS(model_files[length(model_files)])

# PENTING: Deteksi format model (bundle baru vs model lama)
# Bundle baru: list dengan $model dan $kelas_labels
# Model lama: objek randomForest langsung
if(is.list(model_bundle) && "model" %in% names(model_bundle)) {
  rf_model <- model_bundle$model
  kelas_labels_asli <- model_bundle$kelas_labels
  cat("   ✓ Format Model: BUNDLE (dengan label kelas asli)\n")
} else {
  rf_model <- model_bundle
  kelas_labels_asli <- rf_model$classes
  cat("   ⚠️ Format Model: LEGACY (menggunakan rf_model$classes)\n")
}

prediktor_asli <- rownames(rf_model$importance)
cat("   ✓ Kebutuhan Variabel Model:", paste(prediktor_asli, collapse = ", "), "\n")
cat("   ✓ Label Kelas Asli:", paste(kelas_labels_asli, collapse = " | "), "\n")

# Memuat Masking Area
mask_poly <- st_read(mask_shp_path, quiet = TRUE)

# Memuat Citra Origin untuk Referensi Skala (hanya untuk logging)
ref_img <- rast(citra_origin_path)
if(nlyr(ref_img) > length(prediktor_asli)) ref_img <- subset(ref_img, 1:length(prediktor_asli))
ref_max_val <- global(ref_img, max, na.rm=TRUE)[1,1]
cat("   ✓ Referensi Max Value Origin:", ref_max_val, "\n")

# Fungsi Auto-Scaling — DIKENDALIKAN OLEH PARAMETER MASTER
# Jika enable_autoscaling = FALSE, fungsi ini hanya logging tanpa mengubah data
normalize_if_needed <- function(img, ref_max, do_normalize = enable_autoscaling) {
  curr_max <- global(img, max, na.rm=TRUE)[1,1]
  
  if(!is.na(curr_max) && curr_max > (ref_max * 5)) {
    scale_factor <- curr_max / ref_max
    
    if(do_normalize) {
      # Mode AKTIF: normalisasi data
      img <- img / scale_factor
      cat(" [NORMALIZED:", round(scale_factor, 1), "x] ")
    } else {
      # Mode LOGGING: hanya catat anomali, TIDAK mengubah data
      cat(" [⚠️ SKALA ANOMALI:", round(scale_factor, 1), "x - DATA TIDAK DIUBAH] ")
    }
  }
  return(img)
}

cat("   ✓ Auto-scaling:", ifelse(enable_autoscaling, "AKTIF", "NONAKTIF (preserving spectral dynamics)"), "\n")

# Mengecek dan mengurutkan citra target
target_files <- list.files(citra_target_dir, pattern = "\\.tif$", full.names = TRUE)
if(length(target_files) == 0) stop("❌ FATAL ERROR: Tidak ada file .tif yang ditemukan!")

file_indices <- as.numeric(str_extract(basename(target_files), "^[0-9]+"))
if(!any(is.na(file_indices))) target_files <- target_files[order(file_indices)]
cat("   ✓ Total", length(target_files), "citra siap diproses.\n\n")

# 3. BATCH PROCESSING LOOP
# ==============================================================================
cat("2. Memulai Klasifikasi Massal...\n")
rekap_luasan <- data.frame()

for(f_path in target_files) {
  fname <- tools::file_path_sans_ext(basename(f_path))
  cat("   -> Memproses:", fname, "...")
  
  tryCatch({
    img <- rast(f_path)[[1:3]]
    
    # Penyesuaian Geometri
    if(crs(img) != crs(mask_poly)) mask_poly <- st_transform(mask_poly, crs(img))
    
    # Crop citra menggunakan Mask
    img_masked <- crop(img, vect(mask_poly), mask = TRUE)
    
    # Eksekusi Auto-Scaling sebelum model membaca nilai piksel
    img_masked <- normalize_if_needed(img_masked, ref_max_val)
    
    if(nlyr(img_masked) < length(prediktor_asli)) {
      cat(" ⚠️ SKIPPED: Jumlah band kurang.\n")
      next 
    }
    
    # Standarisasi Nama Band
    names(img_masked)[1:length(prediktor_asli)] <- prediktor_asli
    img_masked <- subset(img_masked, prediktor_asli)
    
    # Klasifikasi Model
    pred_map <- predict(img_masked, rf_model, na.rm = TRUE)
    writeRaster(pred_map, file.path(map_dir, paste0(fname, "_classified.tif")), overwrite = TRUE)
    
    # Vektorisasi dan Penghitungan Luas
    vec_map <- as.polygons(pred_map, dissolve = TRUE)
    sf_map  <- st_as_sf(vec_map)
    colnames(sf_map)[1] <- "Nilai_Pred"
    
    # PERBAIKAN: Gunakan kelas_labels_asli untuk mapping yang konsisten
    # Ini memastikan nama kelas tetap sama dengan yang ada di data training asli
    if(is.numeric(sf_map$Nilai_Pred)) {
      sf_map$KlsHabitat <- kelas_labels_asli[sf_map$Nilai_Pred]
    } else {
      # Jika sudah character/factor, normalisasi spacing dan cari padanan terdekat
      raw_vals <- as.character(sf_map$Nilai_Pred)
      sf_map$KlsHabitat <- sapply(raw_vals, function(v) {
        # Normalisasi: hapus spasi berlebih, trim
        v_clean <- trimws(gsub("\\s+", " ", v))
        # Cari exact match dulu
        if(v_clean %in% kelas_labels_asli) return(v_clean)
        # Fallback: fuzzy match (abaikan perbedaan spasi di sekitar +)
        v_pattern <- gsub("\\s*\\+\\s*", " ?\\\\+ ?", v_clean)
        idx <- grep(paste0("^", v_pattern, "$"), kelas_labels_asli, ignore.case = TRUE)
        if(length(idx) > 0) return(kelas_labels_asli[idx[1]])
        # Fallback final: kembalikan nilai asli
        return(v_clean)
      })
    }
    
    sf_map$Luas_Ha <- as.numeric(st_area(sf_map)) / 10000 
    st_write(sf_map, file.path(vec_dir, paste0(fname, "_classified.shp")), driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
    
    # Rekap Luasan ke tabel
    rekap_temp <- sf_map %>%
      st_drop_geometry() %>%
      filter(!is.na(KlsHabitat)) %>%
      group_by(KlsHabitat) %>%
      summarise(Total_Ha = sum(Luas_Ha, na.rm = TRUE)) %>%
      mutate(Citra_ID = fname)
    
    rekap_luasan <- bind_rows(rekap_luasan, rekap_temp)
    cat(" Sukses.\n")
    
  }, error = function(e) {
    cat(" ❌ Gagal:", e$message, "\n")
  })
}

# 4. REPORTING (TIME SERIES)
# ==============================================================================
cat("\n3. Menyusun Laporan Dinamika Luasan Habitat...\n")

if(nrow(rekap_luasan) > 0) {
  write.csv(rekap_luasan, file.path(report_dir, "1_rekap_luasan_temporal_Ha.csv"), row.names = FALSE)
  
  rekap_luasan$Citra_ID <- factor(rekap_luasan$Citra_ID, levels = unique(rekap_luasan$Citra_ID))
  
  plot_dinamika <- ggplot(rekap_luasan, aes(x = Citra_ID, y = Total_Ha, color = KlsHabitat, group = KlsHabitat)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    scale_color_viridis_d(option = "turbo") +
    theme_bw() +
    labs(title = "Dinamika Luasan Habitat Bentik (Time-Series)",
         x = "Periode Perekaman", y = "Total Luasan (Hektar)", color = "Habitat:") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
          legend.position = "bottom")
  
  ggsave(file.path(report_dir, "2_plot_dinamika_luasan.png"), plot = plot_dinamika, width = 12, height = 7, dpi = 300)
  cat("   ✓ Grafik dinamika luasan berhasil disimpan.\n")
} else {
  cat("   ⚠️ Tidak ada data luasan yang terekap. Plot dibatalkan.\n")
}

cat("\nSelesai\n")