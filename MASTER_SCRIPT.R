################################################################################
# 00_MASTER_WORKFLOW.R : FULL AUTOMATED SEAGRASS PIPELINE
################################################################################

# Membersihkan environment sebelum pipeline berjalan
rm(list = ls())

# ==============================================================================
# BLOK 1: DEKLARASI PARAMETER GLOBAL (USER INPUT REQUIRED)
# ==============================================================================
# Di sinilah satu-satunya tempat Anda mengatur folder dan nama file!

# 1A. Direktori Utama
project_dir       <- "D:/project"
script_dir        <- file.path(project_dir, "skripsi-workflow") # Sesuai dengan nama folder asli
# 1B. Data Mentah (Raw Resources)
citra_origin_path <- file.path(project_dir, "citra_origin_s3.tif")
citra_target_dir  <- file.path(project_dir, "citra_skenario3_quantile_subset")     # Folder berisi 24 citra multitemporal
mask_aoi_path     <- file.path(project_dir, "mask_re_subset.shp")         # Masking batas pulau/perairan umum

# 1C. Data Sampel Lapangan (Sudah melalui tahap reduksi kelas/refine)
sample_dir_rf  <- file.path(project_dir, "#skenario_fix_coba/0_sample_data/data_rf")  # Klasifikasi
sample_dir_rfr <- file.path(project_dir, "#skenario_fix_coba/0_sample_data/data_rfr") # Regresi
rf_train_path  <- file.path(sample_dir_rf, "train_rf.shp")
rf_test_path   <- file.path(sample_dir_rf, "test_rf.shp")
rfr_train_path <- file.path(sample_dir_rfr, "train_rfr.shp")
rfr_test_path  <- file.path(sample_dir_rfr, "test_rfr.shp")
# 1D. Parameter Analitis
rf_target_var     <- "Kls_Akh"     # Nama kolom kelas habitat di SHP (truncated dari Kelas_Akhir)
rfr_target_var    <- "PLAMUN"      # Nama kolom persentase di SHP Regresi

# Kelas target untuk masking — hanya 4 kelas yang mengandung lamun signifikan
# Sesuai revisi: eliminasi Mix class karena proporsi lamun tidak dominan
kelas_target_mask <- c(
  "Lamun Dominan",
  "Substrat Dominan",
  "Lamun + Substrat",
  "Substrat + Lamun"
)

# Auto-scaling pada inferensi time-series (Script B)
enable_autoscaling <- FALSE  # TRUE = normalisasi otomatis, FALSE = pertahankan nilai asli

start_year        <- 2022
start_month       <- 1 
freq_ts           <- 6             # Bimonthly
n_periods         <- 24            # Jumlah periode observasi (24 = 4 tahun bimonthly)

# 1D-2. Parameter Spektral Sentinel-2 (Konsisten untuk Script A, B, D, E)
n_bands_use       <- 3
band_names        <- c("B2", "B3", "B4")  # Blue, Green, Red

# 1E. Parameter Lingkungan
iklim_bimonthly_path <- file.path(project_dir, "PulauOsi_Iklim_BiMonthly_GABUNGAN_2022_2025.csv")
iklim_monthly_path   <- file.path(project_dir, "PulauOsi_Iklim_Bulanan_GABUNGAN_2022_2025.csv")
# ==============================================================================
# BLOK 2: DEKLARASI FOLDER OUTPUT OTOMATIS (JANGAN DIUBAH)
# ==============================================================================
# Master script akan mengelola folder output untuk memastikan Skrip B bisa membaca output Skrip A, dst.

output_dir        <- "D:/project/#skenario_fix_coba"
out_rf_model      <- file.path(output_dir, "1_model_classification")
out_ts_class      <- file.path(output_dir, "2_benthic_timeseries")
out_mask_seagrass <- file.path(output_dir, "3_mask_seagrass")
out_rfr_model     <- file.path(output_dir, "4_model_regression")
out_ts_regress    <- file.path(output_dir, "5_percentcover_timeseries")
out_lsp_analysis  <- file.path(output_dir, "6_stl_lsp_analysis")
out_env_analysis  <- file.path(output_dir, "7_analisis_lingkungan")
out_layout_map    <- file.path(output_dir, "8_layout_map")

# 2B. Parameter Visualisasi Layout Peta
basemap_path      <- file.path(project_dir, "basemap_utm.tif")  # Basemap UTM untuk layout peta

# ==============================================================================
# BLOK 3: EKSEKUSI PIPELINE BERANTAI
# ==============================================================================
cat("============================================================\n")
cat("🚀 MEMULAI PIPELINE OTOMATIS: OBSERVASI BENTHIK -> FENOLOGI\n")
cat("============================================================\n\n")

t0 <- Sys.time()

# --- TAHAP 1: PEMODELAN KLASIFIKASI HABITAT ---
cat("⏳ [1/6] Menjalankan SCRIPT A (Pelatihan Model Klasifikasi RF)...\n")
# Skrip A akan membaca `rf_train_path`, melatih model, dan menyimpannya di `out_rf_model`
source(file.path(script_dir, "A_MODEL_TRAINTUNINGTEST.R"))

# --- TAHAP 2: INFERENSI KLASIFIKASI MULTI-WAKTU ---
cat("\n⏳ [2/6] Menjalankan SCRIPT B (Klasifikasi 24 Citra Temporal)...\n")
# Skrip B membaca model dari `out_rf_model` dan menyebarkannya ke 24 citra
source(file.path(script_dir, "B_TIMESERIES_CLASIFICATION.R"))

# --- TAHAP 3: ISOLASI AREA LAMUN (MASKING) ---
cat("\n⏳ [3/6] Menjalankan SCRIPT C (Pembuatan Mask Lamun Spesifik)...\n")
# Skrip C mengambil vektor dari Tahap 2, memfilter `kelas_target_mask`, simpan di `out_mask_seagrass`
source(file.path(script_dir, "C_MASK_SEAGRASS.R"))

# --- TAHAP 4: PEMODELAN REGRESI PERSENTASE TUTUPAN ---
cat("\n⏳ [4/6] Menjalankan SCRIPT D (Pelatihan Model Regresi RFR)...\n")
# Skrip D mencari file mask khusus citra origin di `out_mask_seagrass` untuk membatasi training regresi
source(file.path(script_dir, "D_MODEL_PREDICTREGRESSSION.R"))

# --- TAHAP 5: INFERENSI REGRESI MULTI-WAKTU ---
cat("\n⏳ [5/6] Menjalankan SCRIPT E (Regresi Kontinu 24 Citra Temporal)...\n")
# Skrip E memotong 24 citra menggunakan 24 mask dari Tahap 3, lalu meregresinya
source(file.path(script_dir, "E_TIMESERIES_REGRESSION.R"))

# --- TAHAP 6: ANALISIS SPASIOTEMPORAL & FENOLOGI ---
cat("\n⏳ [6/6] Menjalankan SCRIPT F (Analisis LSP & Dekomposisi STL)...\n")
# Skrip F membaca tumpukan TIF kontinu dari Tahap 5, menghitung turunan, dan membuat plot
source(file.path(script_dir, "F_ANALYSIS_LSP_STL_SPATIAL.R"))

# --- TAHAP 7: ANALISIS FENOLOGI VS LINGKUNGAN TERPADU ---
cat("\n⏳ [7/10] Menjalankan SCRIPT G (Analisis Statistik Lingkungan & MLR)...\n")
source(file.path(script_dir, "G_ANALYSIS_SST_PRECIPITATION_WIND.R"))

cat("\n⏳ [8/10] Menjalankan LAYOUT I (Peta Mean & CV Tutupan)...\n")
source(file.path(script_dir, "LAYOUT_MEAN_CV_MAP.R"))

cat("\n⏳ [9/10] Menjalankan LAYOUT J (Peta Time-Series Percent Cover)...\n")
source(file.path(script_dir, "LAYOUT_TIMESERIES_PC.R"))

t1 <- Sys.time()
durasi <- round(difftime(t1, t0, units = "mins"), 2)

cat("\n============================================================\n")
cat("🎉 PIPELINE SELESAI DENGAN SUKSES!\n")
cat("Total Waktu Komputasi:", durasi, "menit.\n")
cat("============================================================\n")