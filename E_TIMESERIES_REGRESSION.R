################################################################################
# SCRIPT E Time-series Regression RFR
################################################################################

library(sf)
library(terra)
library(randomForest)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(lwgeom)

model_dir         <- out_rfr_model
mask_target_dir   <- out_mask_seagrass

output_base       <- out_ts_regress
map_dir           <- file.path(output_base, "maps")
vec_dir           <- file.path(output_base, "vectors")
report_dir        <- file.path(output_base, "reports")

for(d in c(map_dir, vec_dir, report_dir)) dir.create(d, recursive=TRUE, showWarnings=FALSE)

cat("============================================================\n")
cat("MEMULAI INFERENSI REGRESI TIME-SERIES (24 CITRA)\n")
cat("============================================================\n\n")

# 2. MEMUAT MODEL DAN REFERENSI SKALA
# ==============================================================================
cat("1. Menyiapkan Model dan Parameter Radiometrik...\n")

model_files <- list.files(model_dir, pattern = "Model_RFR_.*\\.rds$", full.names = TRUE)
if(length(model_files) == 0) stop("❌ Model Regresi (RDS) tidak ditemukan di folder 6_regression_output!")

# Mengambil model terakhir/terbaik
rfr_model <- readRDS(model_files[length(model_files)])

prediktor_asli <- rownames(rfr_model$importance)
cat("   ✓ Kebutuhan Variabel Model:", paste(prediktor_asli, collapse = ", "), "\n")

# ✅ GANTI: Threshold Logging Tanpa Normalisasi (Script E — Regresi)
REFLEKTANSI_MAX_VALID <- 10000
REFLEKTANSI_MIN_VALID <- 0

log_anomali_path <- file.path(report_dir, "LOG_ANOMALI_SKALA.txt")
cat(sprintf("[LOG ANOMALI SKALA — Script E]\nDibuat: %s\n%s\n\n",
            Sys.time(), strrep("=", 60)),
    file = log_anomali_path, append = FALSE)

check_scale_anomaly <- function(img, fname, log_path,
                                max_valid = REFLEKTANSI_MAX_VALID,
                                min_valid = REFLEKTANSI_MIN_VALID) {
  n_band    <- nlyr(img)
  ada_anomali <- FALSE
  
  for (b in seq_len(n_band)) {
    band_vals <- img[[b]]
    curr_max  <- global(band_vals, "max", na.rm = TRUE)[1, 1]
    curr_min  <- global(band_vals, "min", na.rm = TRUE)[1, 1]
    
    if (!is.na(curr_max) && curr_max > max_valid) {
      pesan <- sprintf(
        "[ANOMALI-TINGGI] Citra: %-35s | Band: %d | Max: %.2f > Ambang: %.1f\n",
        fname, b, curr_max, max_valid
      )
      cat(pesan)
      cat(pesan, file = log_path, append = TRUE)
      ada_anomali <- TRUE
    }
    if (!is.na(curr_min) && curr_min < min_valid) {
      pesan <- sprintf(
        "[ANOMALI-RENDAH ] Citra: %-35s | Band: %d | Min: %.2f < Ambang: %.1f\n",
        fname, b, curr_min, min_valid
      )
      cat(pesan)
      cat(pesan, file = log_path, append = TRUE)
      ada_anomali <- TRUE
    }
  }
  if (!ada_anomali) {
    cat(sprintf("[OK] %-35s → semua band valid\n", fname),
        file = log_path, append = TRUE)
  }
  return(invisible(NULL))
}

# 3. MEMASANGKAN CITRA DENGAN MASKING SPESIFIK (MATCHING)
# ==============================================================================
cat("2. Memetakan Pasangan Citra dan Masking...\n")

target_files <- list.files(citra_target_dir, pattern = "\\.tif$", full.names = TRUE)
mask_files   <- list.files(mask_target_dir, pattern = "\\.shp$", full.names = TRUE)

if(length(target_files) == 0) stop("❌ Tidak ada citra target ditemukan!")
if(length(mask_files) == 0) stop("❌ Tidak ada mask spesifik ditemukan di 5_masking_lamun!")

# Ekstraksi ID numerik agar citra bulan ke-X pasti dipotong oleh mask bulan ke-X
df_citra <- data.frame(
  ID_Num = as.numeric(str_extract(basename(target_files), "^[0-9]+")),
  Path_Citra = target_files
)

df_mask <- data.frame(
  ID_Num = as.numeric(str_extract(basename(mask_files), "^[0-9]+")),
  Path_Mask = mask_files
)

proses_batch <- merge(df_citra, df_mask, by = "ID_Num")
proses_batch <- proses_batch[order(proses_batch$ID_Num), ]

cat("   ✓ Berhasil memetakan", nrow(proses_batch), "pasangan Citra dan Mask.\n\n")

# 4. PROSES INFERENSI KONTINU (LOOPING 24 CITRA)
# ==============================================================================
cat("3. Memulai Klasifikasi Regresi Massal...\n")

rekap_ekologis <- data.frame()

# Matriks interval untuk luaran vektor (Kuartil: 0-25, 25-50, 50-75, 75-100)
rcl_mat <- matrix(c(-Inf, 25, 1, 
                    25, 50, 2, 
                    50, 75, 3, 
                    75, Inf, 4), ncol = 3, byrow = TRUE)
keterangan_kelas <- c("1" = "0 - 25%", "2" = "25 - 50%", "3" = "50 - 75%", "4" = "75 - 100%")

for(i in 1:nrow(proses_batch)) {
  id_citra  <- proses_batch$ID_Num[i]
  fname     <- tools::file_path_sans_ext(basename(proses_batch$Path_Citra[i]))
  cat("   -> [ID:", id_citra, "]", fname, "...")
  
  tryCatch({
    # A. Pra-Pemrosesan Spasial
    # --- TAMBAHKAN [[1:3]] DI SINI ---
    img  <- rast(proses_batch$Path_Citra[i])[[1:3]]
    mask <- st_read(proses_batch$Path_Mask[i], quiet = TRUE)
    
    if(crs(img) != crs(mask)) mask <- st_transform(mask, crs(img))
    
    if(nrow(mask) == 0) {
      cat(" ⚠️ SKIPPED: Poligon mask kosong (Tidak ada kelas target).\n")
      next
    }
    
    # Memotong citra strictly pada area padang lamun
    img_masked <- crop(img, vect(mask), mask = TRUE)
    check_scale_anomaly(img_masked, fname, log_anomali_path)
    
    if(nlyr(img_masked) < length(prediktor_asli)) {
      cat(" ⚠️ SKIPPED: Band citra tidak mencukupi.\n")
      next 
    }
    
    # Standarisasi nama layer ke Band_1, Band_2, dst.
    names(img_masked)[1:length(prediktor_asli)] <- prediktor_asli
    img_masked <- subset(img_masked, prediktor_asli)
    
    # B. Prediksi Kontinu
    pred_map <- predict(img_masked, rfr_model, na.rm = TRUE)
    
    # Ekstrak nilai rata-rata kerapatan pada bulan/periode tersebut
    mean_cover <- global(pred_map, "mean", na.rm = TRUE)[1,1]
    
    # Menyimpan peta raster murni (.tif)
    tif_out <- file.path(map_dir, paste0(fname, "_PersentaseLamun.tif"))
    writeRaster(pred_map, tif_out, overwrite = TRUE)
    
    # C. Reklasifikasi dan Vektorisasi
    peta_interval <- classify(pred_map, rcl_mat, right = TRUE)
    vec_map       <- as.polygons(peta_interval, dissolve = TRUE)
    sf_map        <- st_as_sf(vec_map)
    
    colnames(sf_map)[1] <- "ID_Kelas"
    sf_map$KlsTutupan   <- keterangan_kelas[as.character(sf_map$ID_Kelas)]
    sf_map$Luas_Ha      <- as.numeric(st_area(sf_map)) / 10000 
    
    shp_out <- file.path(vec_dir, paste0(fname, "_IntervalLamun.shp"))
    st_write(sf_map, shp_out, driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
    
    # D. Agregasi Data Ekologis
    rekap_temp <- sf_map %>%
      st_drop_geometry() %>%
      filter(!is.na(KlsTutupan)) %>%
      group_by(KlsTutupan) %>%
      summarise(Luas_Ha = sum(Luas_Ha, na.rm = TRUE)) %>%
      mutate(Citra_ID = fname,
             Urutan = id_citra,
             RataRata_Tutupan = mean_cover)
    
    rekap_ekologis <- bind_rows(rekap_ekologis, rekap_temp)
    cat(" Sukses.\n")
    
  }, error = function(e) {
    cat(" ❌ Gagal:", e$message, "\n")
  })
}

# 5. VISUALISASI DINAMIKA WAKTU (TIME-SERIES PLOTTING)
# ==============================================================================
cat("\n4. Menyusun Laporan Visual Dinamika Kerapatan (Standar Publikasi)...\n")

if(nrow(rekap_ekologis) > 0) {
  write.csv(rekap_ekologis, file.path(report_dir, "1_rekap_dinamika_lamun.csv"), row.names = FALSE)
  
  rekap_ekologis <- rekap_ekologis %>% arrange(Urutan)
  rekap_ekologis$Citra_ID <- factor(rekap_ekologis$Citra_ID, levels = unique(rekap_ekologis$Citra_ID))
  
  # ============================================================================
  # A. Plot Tren Kerapatan Rata-Rata [+SD sebagai pita bayangan]
  # ============================================================================
  df_mean       <- rekap_ekologis %>% select(Citra_ID, Urutan, RataRata_Tutupan) %>% distinct()
  mean_all_time <- mean(df_mean$RataRata_Tutupan, na.rm = TRUE)
  max_all_time  <- max(df_mean$RataRata_Tutupan,  na.rm = TRUE)
  min_all_time  <- min(df_mean$RataRata_Tutupan,  na.rm = TRUE)
  sd_all_time   <- sd(df_mean$RataRata_Tutupan,   na.rm = TRUE)   # <-- TAMBAHAN SD
  
  id_max <- df_mean$Citra_ID[which.max(df_mean$RataRata_Tutupan)]
  id_min <- df_mean$Citra_ID[which.min(df_mean$RataRata_Tutupan)]
  
  # ============================================================================
  # STATISTIK DESKRIPTIF — LAPORAN TXT
  # ============================================================================
  median_all_time <- median(df_mean$RataRata_Tutupan, na.rm = TRUE)
  range_all_time  <- max_all_time - min_all_time
  cv_all_time     <- (sd_all_time / mean_all_time) * 100
  
  # Periode dengan nilai max & min (label teks)
  label_max <- as.character(df_mean$Citra_ID[which.max(df_mean$RataRata_Tutupan)])
  label_min <- as.character(df_mean$Citra_ID[which.min(df_mean$RataRata_Tutupan)])
  
  # Helper: format angka dengan koma desimal (gaya Indonesia)
  fmt_id <- function(x, d = 2) format(round(x, d), nsmall = d, big.mark = ".", decimal.mark = ",")
  
  # Lebar kolom
  W_PARAM <- 30
  W_VAL   <- 12
  
  # Baris separator
  sep_line  <- paste0(strrep("=", W_PARAM + W_VAL + 7), "\n")
  sep_thin  <- paste0(strrep("-", W_PARAM + W_VAL + 7), "\n")
  
  # Header baris tabel
  header_row <- sprintf("| %-*s | %*s |\n", W_PARAM, "Parameter Statistik", W_VAL, "Nilai (%)")
  
  # Fungsi pembuat baris tabel
  baris <- function(param, nilai_str) {
    sprintf("| %-*s | %*s |\n", W_PARAM, param, W_VAL, nilai_str)
  }
  
  # Susun isi laporan
  laporan_txt <- paste0(
    sep_line,
    sprintf("  LAPORAN STATISTIK DESKRIPTIF — RATA-RATA TUTUPAN LAMUN\n"),
    sprintf("  Dibuat   : %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("  N Periode: %d citra\n", nrow(df_mean)),
    sep_line,
    "\n",
    header_row,
    sep_thin,
    baris("Rata-rata",          fmt_id(mean_all_time)),
    baris("Nilai Tengah (Median)", fmt_id(median_all_time)),
    baris("Standar Deviasi",    fmt_id(sd_all_time)),
    baris("Minimum",            fmt_id(min_all_time)),
    baris("Maksimum",           fmt_id(max_all_time)),
    baris("Selisih (Range)",    fmt_id(range_all_time)),
    baris("Koefisien Variasi",  fmt_id(cv_all_time)),
    sep_thin,
    "\n",
    sep_line,
    sprintf("  DETAIL PERIODIK\n"),
    sep_line,
    sprintf("  Periode dengan tutupan TERTINGGI : %s (%.2f%%)\n", label_max, max_all_time),
    sprintf("  Periode dengan tutupan TERENDAH  : %s (%.2f%%)\n", label_min, min_all_time),
    sprintf("  Rata-rata ± 1SD                  : %.2f%% ± %.2f%%\n",
            mean_all_time, sd_all_time),
    sprintf("  Batas bawah zona SD              : %.2f%%\n", mean_all_time - sd_all_time),
    sprintf("  Batas atas zona SD               : %.2f%%\n", mean_all_time + sd_all_time),
    "\n",
    sep_line,
    "  INTERPRETASI VARIABILITAS\n",
    sep_line,
    sprintf("  CV = %.2f%% → %s\n",
            cv_all_time,
            dplyr::case_when(
              cv_all_time < 10  ~ "Variabilitas RENDAH (tutupan sangat stabil antar periode)",
              cv_all_time < 20  ~ "Variabilitas SEDANG (fluktuasi moderat antar periode)",
              cv_all_time < 30  ~ "Variabilitas TINGGI (fluktuasi signifikan antar periode)",
              TRUE              ~ "Variabilitas SANGAT TINGGI (dinamika ekstrem antar periode)"
            )),
    sep_line
  )
  
  # Tulis ke file TXT
  stat_report_path <- file.path(report_dir, "0_statistik_deskriptif_tutupan.txt")
  writeLines(laporan_txt, con = stat_report_path, useBytes = FALSE)
  
  # Tampilkan ringkasan ke konsol
  cat("\n")
  cat(sep_line)
  cat("  STATISTIK DESKRIPTIF — RATA-RATA TUTUPAN LAMUN\n")
  cat(sep_line)
  cat(header_row)
  cat(sep_thin)
  cat(baris("Rata-rata",             fmt_id(mean_all_time)))
  cat(baris("Nilai Tengah (Median)", fmt_id(median_all_time)))
  cat(baris("Standar Deviasi",       fmt_id(sd_all_time)))
  cat(baris("Minimum",               fmt_id(min_all_time)))
  cat(baris("Maksimum",              fmt_id(max_all_time)))
  cat(baris("Selisih (Range)",       fmt_id(range_all_time)))
  cat(baris("Koefisien Variasi",     fmt_id(cv_all_time)))
  cat(sep_thin)
  cat(sprintf("  → Disimpan: %s\n", basename(stat_report_path)))
  cat(sep_line)
  cat("\n")
  
  plot_mean <- ggplot(df_mean, aes(x = Citra_ID, y = RataRata_Tutupan)) +
    
    # --- TAMBAHAN: Pita Mean ± 1SD sebagai zona referensi variabilitas ---
    annotate("rect",
             xmin = -Inf, xmax = Inf,
             ymin = mean_all_time - sd_all_time,
             ymax = mean_all_time + sd_all_time,
             fill = "lightgreen", alpha = 0.20) +
    
    geom_line(group = 1, color = "seagreen", linewidth = 1.2) +
    geom_point(size = 3, color = "darkgreen") +
    
    # Garis & label Mean
    geom_hline(yintercept = mean_all_time, linetype = "dashed", color = "darkred", linewidth = 0.8) +
    annotate("text", x = 1, y = mean_all_time + 1.5,
             label = paste0("Mean: ", round(mean_all_time, 2), "%"),
             color = "darkred", hjust = 0, fontface = "bold", size = 3.5) +
    
    # --- TAMBAHAN: Label batas atas & bawah SD ---
    annotate("text", x = 1, y = mean_all_time + sd_all_time + 1.2,
             label = paste0("+1SD: ", round(mean_all_time + sd_all_time, 2), "%"),
             color = "forestgreen", hjust = 0, fontface = "italic", size = 3.0) +
    annotate("text", x = 1, y = mean_all_time - sd_all_time - 1.5,
             label = paste0("\u20131SD: ", round(mean_all_time - sd_all_time, 2), "%"),
             color = "forestgreen", hjust = 0, fontface = "italic", size = 3.0) +
    
    # Titik & label Max
    geom_point(data = df_mean[which.max(df_mean$RataRata_Tutupan), ],
               aes(x = Citra_ID, y = RataRata_Tutupan),
               size = 5, color = "navy", shape = 18) +
    annotate("text", x = id_max, y = max_all_time + 2.5,
             label = paste0("Max: ", round(max_all_time, 2), "%"),
             color = "navy", hjust = 0.5, fontface = "bold") +
    
    # Titik & label Min
    geom_point(data = df_mean[which.min(df_mean$RataRata_Tutupan), ],
               aes(x = Citra_ID, y = RataRata_Tutupan),
               size = 5, color = "darkorange", shape = 18) +
    annotate("text", x = id_min, y = min_all_time - 2.5,
             label = paste0("Min: ", round(min_all_time, 2), "%"),
             color = "darkorange", hjust = 0.5, fontface = "bold") +
    
    scale_y_continuous(limits = c(25, 100), breaks = seq(25, 100, by = 15)) +
    theme_bw() +
    labs(title    = "Dinamika Rata-Rata Kerapatan Padang Lamun",
         subtitle = "Pita hijau = zona ±1 Standar Deviasi dari rata-rata historis",
         x = "Periode Perekaman (ID Citra)",
         y = "Rata-Rata Persentase Tutupan (%)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
  
  ggsave(file.path(report_dir, "2_plot_tren_kerapatan_rata2.png"),
         plot = plot_mean, width = 12, height = 6, dpi = 300)
  
  # ============================================================================
  # B. Persiapan Data Bersama untuk Plot Komposisi (3a & 3b)
  # ============================================================================
  # Generate label bulan dinamis berdasarkan parameter Master Script
  bulan_nama <- c("Jan", "Mar", "Mei", "Jul", "Sep", "Nov")
  bulan_labels <- character(n_periods)
  tahun_awal <- start_year
  for (i in 1:n_periods) {
    idx_bulan <- ((i - 1) %% 6) + 1
    tahun <- tahun_awal + ((i - 1) %/% 6)
    bulan_labels[i] <- paste0(bulan_nama[idx_bulan], "-", substr(as.character(tahun), 3, 4))
  }
  
  df_enhanced <- rekap_ekologis %>%
    group_by(Urutan) %>%
    mutate(Total_Area = sum(Luas_Ha, na.rm = TRUE),
           Persentase  = (Luas_Ha / Total_Area) * 100) %>%
    ungroup() %>%
    mutate(Periode_Bulan = bulan_labels[Urutan])
  
  df_enhanced$KlsTutupan    <- factor(df_enhanced$KlsTutupan,
                                      levels = c("0 - 25%", "25 - 50%", "50 - 75%", "75 - 100%"))
  df_enhanced$Periode_Bulan <- factor(df_enhanced$Periode_Bulan, levels = bulan_labels)
  
  # Ringkasan total Ha per periode (dipakai di plot 3a)
  df_total <- df_enhanced %>%
    group_by(Periode_Bulan) %>%
    summarise(Total_Area = sum(Luas_Ha, na.rm = TRUE), .groups = "drop")
  
  # Palet warna & teks bersama
  palet_isi  <- c("0 - 25%"  = "#ffffcc",
                  "25 - 50%" = "#c2e699",
                  "50 - 75%" = "#78c679",
                  "75 - 100%" = "#238443")
  
  palet_teks <- c("0 - 25%"  = "black",
                  "25 - 50%" = "black",
                  "50 - 75%" = "black",
                  "75 - 100%" = "white")
  
  tema_komposisi <- theme_classic(base_size = 14) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", face = "bold"),
      axis.text.y  = element_text(color = "black"),
      axis.line    = element_line(color = "black", linewidth = 0.5),
      axis.ticks   = element_line(color = "black"),
      legend.position          = "top",
      legend.title             = element_text(face = "bold"),
      legend.background        = element_blank(),
      legend.box.background    = element_blank(),   # <-- tanpa outline legend
      panel.grid               = element_blank(),
      plot.title               = element_text(face = "bold", size = 16),
      plot.subtitle            = element_text(color = "gray40", size = 11)
    )
  
  # ============================================================================
  # C. Plot 3a — Komposisi PERSENTASE + Total Ha di atas bar (TANPA OUTLINE)
  # ============================================================================
  plot_persen <- ggplot(df_enhanced,
                        aes(x = Periode_Bulan, y = Persentase, fill = KlsTutupan)) +
    
    # color = NA  →  tanpa outline pada bar
    geom_bar(stat = "identity", position = "stack", width = 0.8, color = NA) +
    
    # Label % di dalam segmen
    geom_text(aes(label = ifelse(Persentase > 4, sprintf("%.1f%%", Persentase), ""),
                  color = KlsTutupan),
              position  = position_stack(vjust = 0.5),
              size = 3.0, fontface = "bold", show.legend = FALSE) +
    
    # Total Ha di atas bar (rotasi 90° agar muat)
    geom_text(data        = df_total,
              aes(x = Periode_Bulan, y = 102,
                  label = sprintf("%.1f Ha", Total_Area)),
              inherit.aes = FALSE,
              size = 2.6, fontface = "bold", angle = 90,
              hjust = 0, color = "gray25") +
    
    scale_fill_manual(values  = palet_isi)  +
    scale_color_manual(values = palet_teks) +
    # Batas y sedikit di atas 100 untuk ruang label Ha
    scale_y_continuous(limits = c(0, 118),
                       breaks = seq(0, 100, by = 20),
                       labels = paste0(seq(0, 100, by = 20), "%"),
                       expand = c(0, 0)) +
    tema_komposisi +
    labs(title    = "Komposisi Kerapatan Lamun per Kelas (%)",
         subtitle = "Angka di atas bar = total luas habitat per periode (Ha)",
         x    = "Periode Observasi (2022\u20132025)",
         y    = "Proporsi Komposisi (%)",
         fill = "Interval Kerapatan:")
  
  ggsave(file.path(report_dir, "3a_plot_komposisi_persen.png"),
         plot = plot_persen, width = 12, height = 6.5, dpi = 400)
  
  # ============================================================================
  # D. Plot 3b — Komposisi LUAS Ha + label Ha & % kontras (TANPA OUTLINE)
  # ============================================================================
  # Rentang y dinamis & rapat (max + 8% padding, bukan fixed)
  y_batas <- max(df_total$Total_Area, na.rm = TRUE) * 1.08
  y_tick  <- pretty(c(0, y_batas), n = 7)
  
  plot_jurnal <- ggplot(df_enhanced,
                        aes(x = Periode_Bulan, y = Luas_Ha, fill = KlsTutupan)) +
    
    # color = NA  →  tanpa outline pada bar
    geom_bar(stat = "identity", position = "stack", width = 0.8, color = NA) +
    
    # Label Ha + % dengan kotak putih kontras tinggi di setiap segmen
    geom_label(aes(label = ifelse(Persentase > 5,
                                  sprintf("%.1f Ha\n%.0f%%", Luas_Ha, Persentase), "")),
               position      = position_stack(vjust = 0.5),
               size          = 2.5,
               fontface      = "bold",
               color         = "black",          # teks hitam selalu kontras
               fill          = "white",           # kotak putih → kontras pada semua warna hijau
               alpha         = 0.72,
               linewidth     = 0,                 # tanpa border kotak label
               label.padding = unit(0.12, "lines"),
               show.legend   = FALSE) +
    
    scale_fill_manual(values = palet_isi) +
    scale_y_continuous(limits = c(0, y_batas),
                       breaks = y_tick,
                       expand = c(0, 0)) +
    tema_komposisi +
    # Tambahkan grid horisontal ringan untuk keterbacaan skala Ha
    theme(panel.grid.major.y = element_line(color = "grey92", linetype = "dotted")) +
    labs(title    = "Pergeseran Komposisi Area Kerapatan Lamun",
         subtitle = "Distribusi luas spasial per kelas kerapatan daun lintas periode",
         x    = "Periode Observasi (2022\u20132025)",
         y    = "Luas Spasial Habitat (Hektar)",
         fill = "Interval Kerapatan Daun:")
  
  ggsave(file.path(report_dir, "3b_plot_komposisi_luasan_ha.png"),
         plot = plot_jurnal, width = 12, height = 6.5, dpi = 400)
  
  cat("   \u2713 Seluruh grafik (2, 3a, 3b) berhasil diproduksi (Standar Publikasi).\n")
} else {
  cat("   \u26a0\ufe0f Tidak ada data luasan yang berhasil diekstrak.\n")
}

cat("\nSelesai\n")