# Memuat pustaka
library(terra)

# 1. Konfigurasi Direktori
# Sesuaikan path ini dengan lokasi folder dan file di perangkat Anda
input_dir <- "D:/project/citra_skenario6"
output_dir <- "D:/project/citra_skenario4"
shp_path <- "D:/project/subset_area.shp"

# Memeriksa dan membuat folder output jika belum tersedia
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Folder output berhasil dibuat.\n")
}

# 2. Memuat Data Vektor (Subset Shapefile)
batas_subset <- vect(shp_path)

# Membuat daftar semua file berekstensi TIFF di dalam folder input
tiff_files <- list.files(path = input_dir, pattern = "\\.tif$", full.names = TRUE)

# 3. Iterasi Komputasi untuk Setiap Citra
for (file_path in tiff_files) {
  
  # Mengekstrak nama file agar output memiliki nama yang sama
  file_name <- basename(file_path)
  
  # Memuat data raster
  r <- rast(file_path)
  
  # Memastikan sistem proyeksi (CRS) antara raster dan shapefile selaras
  # Jika berbeda, shapefile akan diproyeksikan ulang mengikuti raster
  if (crs(r) != crs(batas_subset)) {
    batas_subset <- project(batas_subset, crs(r))
  }
  
  # A. Memotong extent raster sesuai bounding box shapefile
  r_cropped <- crop(r, batas_subset)
  
  # B. Menghilangkan nilai piksel di luar bentuk poligon (mengubahnya menjadi NA)
  r_masked <- mask(r_cropped, batas_subset)
  
  # Menentukan lokasi penyimpanan file akhir
  output_path <- file.path(output_dir, file_name)
  
  # Menyimpan raster hasil pemotongan
  writeRaster(r_masked, output_path, overwrite = TRUE)
  
  # Menampilkan log progres di konsol R
  cat("Berhasil memotong dan menyimpan citra:", file_name, "\n")
}