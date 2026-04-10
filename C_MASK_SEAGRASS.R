################################################################################
# SCRIPT C Mask Seagrass
################################################################################
library(sf)
library(dplyr)
library(stringr)

input_vec_dir     <- file.path(out_ts_class, "vectors")
output_vec_dir    <- out_mask_seagrass

kelas_target <- kelas_target_mask

dir.create(output_vec_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# FUNGSI HELPER: Normalisasi Nama Kelas untuk Matching yang Robust
# ==============================================================================
# Menangani variasi:
# - "Lamun + Substrat" vs "Lamun +Substrat" vs "Lamun+Substrat"
# - "Lamun Dominan" vs "Lamun dominated" vs "Lamun Dominated"
# - Spasi berlebih, trailing/leading whitespace

normalize_kelas_name <- function(x) {
  x <- trimws(x)                          # Hapus spasi leading/trailing
  x <- gsub("\\s+", " ", x)              # Normalisasi multiple spasi jadi single
  x <- gsub("\\s*\\+\\s*", " + ", x)     # Normalisasi spasi di sekitar "+"
  x <- tolower(x)                         # Lowercase untuk perbandingan
  return(x)
}

# Fungsi untuk mencari padanan kelas target
match_kelas_to_target <- function(kelas_aktual, kelas_target_list) {
  norm_aktual <- normalize_kelas_name(kelas_aktual)
  norm_target <- sapply(kelas_target_list, normalize_kelas_name)
  
  # Exact match setelah normalisasi
  if(norm_aktual %in% norm_target) {
    return(kelas_target_list[which(norm_target == norm_aktual)[1]])
  }
  
  # Fuzzy match: "dominated" → "dominan"
  norm_aktual_fix <- gsub("dominated", "dominan", norm_aktual)
  if(norm_aktual_fix %in% norm_target) {
    return(kelas_target_list[which(norm_target == norm_aktual_fix)[1]])
  }
  
  # Tidak ditemukan
  return(NA)
}

# 3. MENGUMPULKAN DAFTAR FILE
# ==============================================================================
target_files <- list.files(input_vec_dir, pattern = "\\.shp$", full.names = TRUE)

if(length(target_files) == 0) {
  stop("❌ FATAL ERROR: Tidak ada file .shp yang ditemukan di folder ", input_vec_dir)
}

file_indices <- as.numeric(str_extract(basename(target_files), "^[0-9]+"))
if(!any(is.na(file_indices))) target_files <- target_files[order(file_indices)]

cat("   ✓ Total", length(target_files), "shapefile siap difilter.\n")
cat("   ✓ Kelas target yang dicari:\n")
for(k in kelas_target) cat("     -", k, "\n")
cat("\n")

# 4. LOOPING PROSES FILTER & EXPORT
# ==============================================================================
cat("Memulai filtering spasial...\n")

for(f_path in target_files) {
  fname <- tools::file_path_sans_ext(basename(f_path))
  cat("   -> Memproses:", fname, "...")
  
  tryCatch({
    shp_asli <- st_read(f_path, quiet = TRUE)
    
    # FIX 1: Deteksi kolom kelas secara otomatis (KlsHabitat prioritas, fallback ke ID_Kelas)
    kol_kelas <- NULL
    if ("KlsHabitat" %in% colnames(shp_asli)) {
      kol_kelas <- "KlsHabitat"
    } else if ("ID_Kelas" %in% colnames(shp_asli)) {
      kol_kelas <- "ID_Kelas"
      cat("\n     ⚠️  PERINGATAN: Kolom 'KlsHabitat' tidak ditemukan, menggunakan 'ID_Kelas'.")
    } else {
      stop("Kolom kelas ('KlsHabitat' / 'ID_Kelas') tidak ditemukan di shapefile ini.")
    }
    
    # FIX 2: Normalisasi nama kelas aktual dan mapping ke target
    kelas_aktual <- unique(as.character(shp_asli[[kol_kelas]]))
    
    # Buat mapping: kelas_aktual → kelas_target (atau NA jika tidak cocok)
    mapping_kelas <- sapply(kelas_aktual, function(k) match_kelas_to_target(k, kelas_target))
    mapping_df <- data.frame(
      Kelas_Aktual = kelas_aktual,
      Kelas_Target = mapping_kelas,
      stringsAsFactors = FALSE
    )
    
    # Tampilkan diagnostik
    kelas_cocok <- mapping_df$Kelas_Aktual[!is.na(mapping_df$Kelas_Target)]
    kelas_lewat <- mapping_df$Kelas_Aktual[is.na(mapping_df$Kelas_Target)]
    
    cat("\n     Kelas ditemukan   :", paste(kelas_aktual, collapse = " | "))
    cat("\n     Kelas dipertahankan:", paste(kelas_cocok, collapse = " | "))
    cat("\n     Kelas dieliminasi  :", paste(kelas_lewat, collapse = " | "))
    
    # FIX 3: Ganti nama kelas aktual dengan nama kelas target yang sesuai
    # Ini memastikan konsistensi penamaan di output
    shp_asli$KlsHabitat_Norm <- sapply(as.character(shp_asli[[kol_kelas]]), function(k) {
      matched <- match_kelas_to_target(k, kelas_target)
      if(is.na(matched)) return(NA)
      return(matched)
    })
    
    # Filter — hanya baris yang berhasil di-mapping ke kelas target
    shp_filtered <- shp_asli %>%
      filter(!is.na(KlsHabitat_Norm))
    
    # Update kolom KlsHabitat dengan nama yang sudah dinormalisasi
    shp_filtered[[kol_kelas]] <- shp_filtered$KlsHabitat_Norm
    shp_filtered <- shp_filtered %>% select(-KlsHabitat_Norm)
    
    if(nrow(shp_filtered) == 0) {
      cat("\n     ⚠️ SKIPPED: Tidak ada satu pun kelas target ditemukan di file ini.\n")
      next
    }
    
    shp_out_path <- file.path(output_vec_dir, paste0(fname, "_MaskLamun.shp"))
    st_write(shp_filtered, shp_out_path, driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
    
    cat("\n     ✅ Sukses (Tersisa", nrow(shp_filtered), "dari", nrow(shp_asli), "poligon).\n")
    
  }, error = function(e) {
    cat("\n     ❌ Gagal:", e$message, "\n")
  })
}

cat("\nSelesai\n")