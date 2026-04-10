################################################################################
# LAYOUT PETA HABITAT BENTIK PESISIR — PULAU OSI
# 3 Versi: Simple (hitam), Moderate (basemap), High (basemap + inset + tabel)
# Format: A4 Portrait (V1, V2) | A4 Landscape (V3)
# CRS: UTM (dari data vektor & TIF)
#
# STANDALONE SCRIPT — tidak membutuhkan master script atau variabel global
# Semua path & konfigurasi dideklarasikan di Bagian 1 (KONFIGURASI)
################################################################################

# ==============================================================================
# 0. LIBRARY
# ==============================================================================
pkgs <- c("sf", "terra", "ggplot2", "dplyr", "ggspatial",
          "cowplot", "tidyterra", "scales", "grid", "gridExtra")

pkg_missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(pkg_missing) > 0) {
  message("Menginstal paket yang belum ada: ", paste(pkg_missing, collapse = ", "))
  install.packages(pkg_missing, dependencies = TRUE)
}

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(ggplot2)
  library(dplyr)
  library(ggspatial)
  library(cowplot)
  library(tidyterra)
  library(scales)
  library(grid)
  library(gridExtra)
})

# ==============================================================================
# 1. KONFIGURASI — SESUAIKAN BAGIAN INI SEBELUM MENJALANKAN SKRIP
# ==============================================================================

# --- [A] PATH INPUT ---

# Path lengkap ke file shapefile habitat bentik hasil klasifikasi
# Contoh: "D:/Penelitian/Output_RF/Habitat_Bentik_Osi.shp"
PATH_VEKTOR <- "D:/project/#skenario_fix/1_model_classification/11_Habitat_Bentik_UTM52S.shp"

# Path lengkap ke file basemap TIF (RGB atau single band, dalam UTM)
# Contoh: "D:/Penelitian/Data/Basemap_UTM_Osi.tif"
# Isi NULL jika tidak tersedia → V2 akan menggunakan latar abu-abu
PATH_BASEMAP <- "D:/project/basemap_utm.tif"

# Nama kolom yang berisi label/nama kelas habitat di shapefile
# Contoh: "Kelas", "Class", "habitat", dll.
KOLOM_KELAS <- "ID_Kelas"

# --- [B] PATH OUTPUT ---

# Folder output peta — akan dibuat otomatis jika belum ada
# Semua output (PNG + CSV) akan disimpan di sini
OUTPUT_DIR <- "D:/project/#skenario_fix/8_layout_map"

# --- [C] PARAMETER KARTOGRAFIS ---

# Padding batas peta (proporsi dari lebar/tinggi extent data)
# 0.05 = 5% padding di setiap sisi
PAD_EXTENT <- 0.05

# Resolusi output (DPI)
OUTPUT_DPI <- 400

# ==============================================================================
# 2. VALIDASI KONFIGURASI & INISIALISASI
# ==============================================================================

# Buat output dir
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Validasi file input
stopifnot(
  "PATH_VEKTOR harus diisi (bukan string kosong)" = nchar(trimws(PATH_VEKTOR)) > 0,
  "KOLOM_KELAS harus diisi (bukan string kosong)" = nchar(trimws(KOLOM_KELAS)) > 0
)

if (!file.exists(PATH_VEKTOR)) {
  stop(sprintf(
    "\n[FATAL] File vektor tidak ditemukan:\n  %s\nPeriksa PATH_VEKTOR di bagian KONFIGURASI.",
    PATH_VEKTOR
  ))
}

basemap_tersedia <- !is.null(PATH_BASEMAP) &&
  nchar(trimws(PATH_BASEMAP)) > 0 &&
  file.exists(PATH_BASEMAP)

if (!basemap_tersedia) {
  message("[INFO] Basemap TIF tidak tersedia → V2 akan menggunakan latar abu-abu")
}

cat("============================================================\n")
cat(" LAYOUT PETA HABITAT BENTIK — PULAU OSI\n")
cat("============================================================\n")
cat(sprintf("  Vektor  : %s\n", basename(PATH_VEKTOR)))
cat(sprintf("  Basemap : %s\n", if (basemap_tersedia) basename(PATH_BASEMAP) else "(tidak ada)"))
cat(sprintf("  Output  : %s\n", OUTPUT_DIR))
cat("============================================================\n\n")

# ==============================================================================
# 3. LOAD & VALIDASI VEKTOR
# ==============================================================================
cat("--- [1] Load data vektor ---\n")

sf::sf_use_s2(FALSE)

hab <- tryCatch(
  sf::st_read(PATH_VEKTOR, quiet = TRUE),
  error = function(e) stop(sprintf("[FATAL] Gagal membaca shapefile: %s", conditionMessage(e)))
)

# Validasi kolom kelas
if (!KOLOM_KELAS %in% names(hab)) {
  stop(sprintf(
    "\n[FATAL] Kolom '%s' tidak ditemukan di shapefile.\nKolom yang tersedia: %s\nPeriksa KOLOM_KELAS di bagian KONFIGURASI.",
    KOLOM_KELAS, paste(names(hab), collapse = ", ")
  ))
}

# Perbaiki geometri
n_invalid <- sum(!sf::st_is_valid(hab))
if (n_invalid > 0) {
  cat(sprintf("  [FIX] Memperbaiki %d geometri tidak valid...\n", n_invalid))
  hab <- sf::st_make_valid(hab)
}

# Set/validasi CRS
if (is.na(sf::st_crs(hab))) {
  cat("  [FIX] CRS tidak ada → set WGS84\n")
  sf::st_crs(hab) <- 4326
}

# Proyeksikan ke UTM jika masih dalam geographic (lon/lat)
if (sf::st_is_longlat(hab)) {
  centroid <- sf::st_centroid(sf::st_union(hab)) |> sf::st_coordinates()
  utm_zone <- floor((centroid[1, "X"] + 180) / 6) + 1
  hem_code <- ifelse(centroid[1, "Y"] >= 0, "+north", "+south")
  crs_utm  <- sprintf("+proj=utm +zone=%d %s +datum=WGS84 +units=m +no_defs",
                      utm_zone, hem_code)
  hab      <- sf::st_transform(hab, crs = crs_utm)
  cat(sprintf("  [OK] Diproyeksikan ke UTM Zone %d\n", utm_zone))
} else {
  cat(sprintf("  [OK] CRS sudah proyeksi: %s\n", sf::st_crs(hab)$input))
}

# Buang baris dengan kelas NA
n_na <- sum(is.na(hab[[KOLOM_KELAS]]))
if (n_na > 0) {
  cat(sprintf("  [WARN] %d fitur dengan kelas NA → dibuang\n", n_na))
  hab <- hab[!is.na(hab[[KOLOM_KELAS]]), ]
}

kelas_unik <- sort(unique(hab[[KOLOM_KELAS]]))
cat(sprintf("  [OK] Jumlah fitur : %d\n", nrow(hab)))
cat(sprintf("  [OK] Kelas habitat: %d kelas\n", length(kelas_unik)))
cat(sprintf("       %s\n\n", paste(kelas_unik, collapse = " | ")))

# ==============================================================================
# 4. SIMBOLOGI — KONTRAS TINGGI, CLUSTER WARNA PER TIPE HABITAT
# ==============================================================================
# Karang       → merah (jenuh)
# Lamun        → hijau
# Substrat     → kuning-coklat
# Campuran     → warna antara dua habitat terlibat
# Makroalga    → ungu (unik, berbeda dari semua)

PALET_HABITAT <- c(
  "Karang"                   = "#CC0000",
  "Karang dengan Lamun"      = "#FF6600",
  "Lamun"                    = "#00A651",
  "Lamun dengan Karang"      = "#0077B6",
  "Makroalga"                = "#7B2FBE",
  "Substrat"                 = "#F5C518",
  "Substrat dan Makroalga"   = "#CC66FF",
  "Substrat dengan Lamun"    = "#AADD00"
)

# Sinkronkan palet dengan kelas yang benar-benar ada di data
palet_aktif <- PALET_HABITAT[names(PALET_HABITAT) %in% kelas_unik]

# Warna fallback untuk kelas tidak terduga di luar daftar
kelas_tak_dikenal <- kelas_unik[!kelas_unik %in% names(palet_aktif)]
if (length(kelas_tak_dikenal) > 0) {
  cat(sprintf("  [WARN] Kelas tidak ada di palet → diberi warna abu:\n"))
  cat(sprintf("         %s\n", paste(kelas_tak_dikenal, collapse = ", ")))
  extra_cols        <- colorRampPalette(c("#999999", "#444444"))(length(kelas_tak_dikenal))
  names(extra_cols) <- kelas_tak_dikenal
  palet_aktif       <- c(palet_aktif, extra_cols)
}

# Rename kolom kelas agar ggplot bisa pakai nama generik
hab <- hab |> dplyr::rename(kelas_habitat = dplyr::all_of(KOLOM_KELAS))

# ==============================================================================
# 5. HITUNG LUAS PER KELAS
# ==============================================================================
cat("--- [2] Hitung luas per kelas ---\n")

df_luas <- hab |>
  dplyr::mutate(luas_m2 = as.numeric(sf::st_area(geometry))) |>
  sf::st_drop_geometry() |>
  dplyr::group_by(kelas = kelas_habitat) |>
  dplyr::summarise(luas_ha = sum(luas_m2, na.rm = TRUE) / 10000, .groups = "drop") |>
  dplyr::arrange(dplyr::desc(luas_ha)) |>
  dplyr::mutate(
    pct      = luas_ha / sum(luas_ha) * 100,
    luas_fmt = sprintf("%.1f", luas_ha),
    pct_fmt  = sprintf("%.1f%%", pct)
  )

total_ha <- sum(df_luas$luas_ha)
cat(sprintf("  Total luas: %.1f ha\n", total_ha))
for (i in seq_len(nrow(df_luas))) {
  cat(sprintf("  %-30s : %7.1f ha  (%5.1f%%)\n",
              df_luas$kelas[i], df_luas$luas_ha[i], df_luas$pct[i]))
}
cat("\n")

# ==============================================================================
# 6. EXTENT & BATAS TAMPILAN PETA
# ==============================================================================
cat("--- [3] Hitung extent & batas peta ---\n")

bb     <- sf::st_bbox(hab)
span_x <- as.numeric(bb["xmax"] - bb["xmin"])
span_y <- as.numeric(bb["ymax"] - bb["ymin"])

xlim_map <- c(bb["xmin"] - span_x * PAD_EXTENT, bb["xmax"] + span_x * PAD_EXTENT)
ylim_map <- c(bb["ymin"] - span_y * PAD_EXTENT, bb["ymax"] + span_y * PAD_EXTENT)

cat(sprintf("  Extent : X[%.0f – %.0f]  Y[%.0f – %.0f]\n",
            xlim_map[1], xlim_map[2], ylim_map[1], ylim_map[2]))
cat(sprintf("  Span   : %.0f m × %.0f m\n\n", span_x, span_y))

# ==============================================================================
# 7. FUNGSI HELPER KARTOGRAFI
# ==============================================================================

fn_scalebar <- function(loc = "bl", width = 0.18, cex = 0.65) {
  ggspatial::annotation_scale(
    location   = loc,
    width_hint = width,
    text_cex   = cex,
    line_width = 0.6,
    pad_x      = unit(5, "mm"),
    pad_y      = unit(5, "mm")
  )
}

fn_north <- function(loc = "br", h = 1.0,
                     col_fill = c("gray15", "white"), col_text = "gray15") {
  ggspatial::annotation_north_arrow(
    location    = loc,
    which_north = "true",
    height      = unit(h, "cm"),
    width       = unit(h * 0.75, "cm"),
    pad_x       = unit(5, "mm"),
    pad_y       = unit(8, "mm"),
    style       = north_arrow_fancy_orienteering(
      fill     = col_fill,
      line_col = col_text,
      text_col = col_text,
      text_size = 7
    )
  )
}

# Legenda kustom sebagai ggplot grob (dipakai di V3)
fn_legenda_grob <- function(palet, bg = "white", alpha_bg = 0.92,
                            text_col = "gray10", base_size = 7) {
  df_leg <- data.frame(
    kelas = factor(names(palet), levels = names(palet)),
    x     = 1,
    y     = rev(seq_along(palet))
  )
  ggplot(df_leg, aes(x = x, y = y, color = kelas)) +
    geom_point(shape = 15, size = 4) +
    geom_text(aes(label = kelas), x = 1.15, hjust = 0,
              size = base_size / 2.5, color = text_col) +
    scale_color_manual(values = palet, guide = "none") +
    scale_x_continuous(limits = c(0.8, 3.5), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0.1, 0.1)) +
    theme_void(base_size = base_size) +
    theme(
      plot.background = element_rect(fill  = alpha(bg, alpha_bg),
                                     color = "gray60", linewidth = 0.4),
      plot.margin     = margin(6, 8, 6, 8)
    )
}

# ==============================================================================
# 8. TEMA DASAR (3 VARIAN)
# ==============================================================================

tema_base <- function(bg_panel = "white", bg_plot = "white",
                      grid_col = "gray60", grid_alpha = 0.4,
                      axis_col = "gray30", base = 9) {
  theme_bw(base_size = base) +
    theme(
      panel.background  = element_rect(fill = bg_panel, color = NA),
      panel.grid.major  = element_line(color = alpha(grid_col, grid_alpha),
                                       linewidth = 0.25),
      panel.grid.minor  = element_blank(),
      panel.border      = element_rect(fill = NA, color = "gray25", linewidth = 0.6),
      plot.background   = element_rect(fill = bg_plot, color = NA),
      plot.title        = element_text(size = base + 2, face = "bold", hjust = 0.5,
                                       margin = margin(b = 1, unit = "mm")),
      plot.subtitle     = element_text(size = base - 1, color = "gray40", hjust = 0.5,
                                       margin = margin(b = 0.5, unit = "mm")),
      plot.caption      = element_text(size = base - 2, color = "gray50", hjust = 1,
                                       margin = margin(t = 1, unit = "mm")),
      axis.text         = element_text(size = base - 2, color = axis_col),
      axis.title        = element_blank(),
      axis.ticks        = element_line(linewidth = 0.3, color = alpha(axis_col, 0.6)),
      legend.position   = "bottom",
      legend.title      = element_text(size = base - 1, face = "bold"),
      legend.text       = element_text(size = base - 1.5),
      legend.key.size   = unit(4, "mm"),
      legend.key.width  = unit(6, "mm"),
      legend.background = element_rect(fill = "transparent", color = NA),
      plot.margin       = margin(t = 4, r = 5, b = 4, l = 5, unit = "mm")
    )
}

tema_v1 <- function(base = 9) {
  tema_base(bg_panel = "#000000", bg_plot = "#111111",
            grid_col = "#ffffff", grid_alpha = 0.18,
            axis_col = "#cccccc", base = base) +
    theme(
      plot.title        = element_text(color = "white",   face = "bold",
                                       hjust = 0.5, size = base + 2),
      plot.subtitle     = element_text(color = "#aaaaaa", hjust = 0.5, size = base - 1),
      plot.caption      = element_text(color = "#888888", hjust = 1,   size = base - 2),
      legend.text       = element_text(color = "white"),
      legend.title      = element_text(color = "white", face = "bold"),
      legend.background = element_rect(fill  = alpha("#000000", 0.7),
                                       color = alpha("white", 0.2), linewidth = 0.3)
    )
}

tema_v2 <- function(base = 9) {
  tema_base(bg_panel = "transparent", bg_plot = "white",
            grid_col = "gray40", grid_alpha = 0.35,
            axis_col = "gray30", base = base) +
    theme(
      legend.background = element_rect(fill  = alpha("white", 0.90),
                                       color = "gray60", linewidth = 0.3),
      legend.margin     = margin(4, 6, 4, 6)
    )
}

# ==============================================================================
# 9. LAYER VEKTOR (dipakai di semua versi)
# ==============================================================================

layer_vektor <- function(alpha_fill = 1.0) {
  list(
    geom_sf(
      data        = hab,
      aes(fill    = kelas_habitat),
      color       = NA,
      alpha       = alpha_fill,
      inherit.aes = FALSE
    ),
    scale_fill_manual(
      name     = "Kelas Habitat",
      values   = palet_aktif,
      na.value = "gray50",
      guide    = guide_legend(
        title.position = "top",
        ncol           = 2,
        override.aes   = list(color = NA, alpha = 1)
      )
    )
  )
}

# Label CRS untuk caption
crs_label <- tryCatch(sf::st_crs(hab)$input, error = function(e) "UTM")

# ==============================================================================
# 10. VERSI 1 — SIMPLE (LATAR HITAM, VEKTOR ONLY)
# ==============================================================================
cat("--- [4] Render Versi 1 — Simple (latar hitam) ---\n")

p1 <- ggplot() +
  layer_vektor(alpha_fill = 0.95) +
  fn_scalebar("bl") +
  fn_north("br", col_fill = c("gray80", "gray30"), col_text = "white") +
  coord_sf(crs = sf::st_crs(hab), xlim = xlim_map, ylim = ylim_map, expand = FALSE) +
  labs(
    title    = "Peta Habitat Bentik Pesisir Pulau Osi",
    subtitle = "Klasifikasi objek berbasis citra — Sistem koordinat UTM",
    caption  = paste0("Proyeksi: ", crs_label,
                      "  \u2022  Sumber: Analisis citra satelit")
  ) +
  tema_v1(base = 9)

out1 <- file.path(OUTPUT_DIR, "V1_Simple_HabitatBentik_A4.png")
ggsave(out1, p1, width = 210 / 25.4, height = 297 / 25.4,
       dpi = OUTPUT_DPI, units = "in", bg = "#111111")
cat(sprintf("  [OK] %s\n\n", basename(out1)))

# ==============================================================================
# 11. VERSI 2 — MODERATE (BASEMAP TIF + VEKTOR OVERLAY)
# ==============================================================================
cat("--- [5] Render Versi 2 — Moderate (basemap) ---\n")

p2_base <- ggplot()

if (basemap_tersedia) {
  r_base <- tryCatch(
    terra::rast(PATH_BASEMAP),
    error = function(e) {
      message(sprintf("  [WARN] Gagal baca basemap: %s → fallback abu", conditionMessage(e)))
      NULL
    }
  )
  
  if (!is.null(r_base)) {
    # Selaraskan CRS
    if (!terra::same.crs(r_base, hab)) {
      r_base <- terra::project(r_base, terra::crs(hab))
      cat("  [FIX] Basemap diproyeksikan ke CRS vektor\n")
    }
    
    # Crop ke extent peta
    r_crop <- terra::crop(r_base,
                          terra::ext(xlim_map[1], xlim_map[2], ylim_map[1], ylim_map[2]))
    
    cat(sprintf("  [OK] Basemap: %d band, %d × %d px\n",
                terra::nlyr(r_crop), terra::ncol(r_crop), terra::nrow(r_crop)))
    
    if (terra::nlyr(r_crop) >= 3) {
      p2_base <- p2_base + tidyterra::geom_spatraster_rgb(
        data = r_crop, r = 1, g = 2, b = 3, maxcell = 5e6
      )
    } else {
      p2_base <- p2_base +
        tidyterra::geom_spatraster(
          data = r_crop,
          aes(fill = !!rlang::sym(names(r_crop)[1]))
        ) +
        scale_fill_distiller(palette = "Greys", na.value = "transparent", guide = "none")
    }
  }
} else {
  cat("  [INFO] Basemap tidak tersedia → latar abu-abu\n")
  p2_base <- p2_base +
    annotate("rect",
             xmin = xlim_map[1], xmax = xlim_map[2],
             ymin = ylim_map[1], ymax = ylim_map[2],
             fill = "gray88")
}

p2 <- p2_base +
  layer_vektor(alpha_fill = 0.78) +
  fn_scalebar("bl") +
  fn_north("br") +
  coord_sf(crs = sf::st_crs(hab), xlim = xlim_map, ylim = ylim_map, expand = FALSE) +
  labs(
    title    = "Peta Habitat Bentik Pesisir Pulau Osi",
    subtitle = "Klasifikasi objek berbasis citra — Sistem koordinat UTM",
    caption  = paste0("Proyeksi: ", crs_label,
                      "  \u2022  Basemap: citra satelit  \u2022  Sumber: Analisis citra satelit")
  ) +
  tema_v2(base = 9)

out2 <- file.path(OUTPUT_DIR, "V2_Moderate_HabitatBentik_A4.png")
ggsave(out2, p2, width = 210 / 25.4, height = 297 / 25.4,
       dpi = OUTPUT_DPI, units = "in", bg = "white")
cat(sprintf("  [OK] %s\n\n", basename(out2)))

# ==============================================================================
# 12. VERSI 3 — HIGH (BASEMAP + INSET LOKASI + TABEL LUAS) — A4 LANDSCAPE
# ==============================================================================
cat("--- [6] Render Versi 3 — High (landscape + inset + tabel) ---\n")

# Peta utama (dari V2, tanpa legenda & judul — akan ditambah manual)
p3_main <- p2 +
  theme(legend.position = "none",
        plot.margin     = margin(2, 2, 2, 2, unit = "mm")) +
  labs(title = NULL, subtitle = NULL, caption = NULL)

# --- INSET PETA LOKASI ---
inset_ok <- FALSE

if (requireNamespace("rnaturalearth",     quietly = TRUE) &&
    requireNamespace("rnaturalearthdata", quietly = TRUE)) {
  tryCatch({
    indo <- rnaturalearth::ne_countries(
      country    = "Indonesia",
      scale      = "medium",
      returnclass = "sf"
    ) |> sf::st_transform(4326)
    
    pt_osi <- sf::st_centroid(sf::st_union(sf::st_transform(hab, 4326)))
    
    p3_inset <- ggplot() +
      geom_sf(data = indo, fill = "gray80", color = "gray50", linewidth = 0.2) +
      geom_sf(data = pt_osi, color = "#E8000D", size = 3, shape = 16) +
      coord_sf(xlim = c(95, 141), ylim = c(-11, 6), expand = FALSE) +
      theme_void() +
      theme(
        panel.background = element_rect(fill = "#d4eaf7", color = NA),
        panel.border     = element_rect(fill = NA, color = "gray40", linewidth = 0.5),
        plot.background  = element_rect(fill = "white", color = "gray50", linewidth = 0.5),
        plot.margin      = margin(0, 0, 0, 0)
      )
    
    inset_ok <- TRUE
    cat("  [OK] Inset lokasi: rnaturalearth\n")
  }, error = function(e) {
    message(sprintf("  [WARN] rnaturalearth gagal: %s", conditionMessage(e)))
  })
}

if (!inset_ok) {
  # Fallback inset
  p3_inset <- ggplot() +
    annotate("rect",  xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "#d4eaf7") +
    annotate("text",  x = 0.5, y = 0.65, label = "Pulau Osi",
             size = 3, fontface = "bold", color = "gray20") +
    annotate("text",  x = 0.5, y = 0.45, label = "Maluku, Indonesia",
             size = 2.5, color = "gray40") +
    annotate("point", x = 0.5, y = 0.55, color = "#E8000D", size = 3) +
    theme_void() +
    theme(
      panel.border    = element_rect(fill = NA, color = "gray50", linewidth = 0.5),
      plot.background = element_rect(fill = "white", color = "gray50", linewidth = 0.5)
    )
  cat("  [INFO] Inset: placeholder (install rnaturalearth untuk inset sesungguhnya)\n")
}

# --- TABEL LUAS ---
df_tabel <- df_luas |>
  dplyr::select(kelas, luas_fmt, pct_fmt) |>
  dplyr::rename(
    "Kelas Habitat" = kelas,
    "Luas (ha)"     = luas_fmt,
    "%"             = pct_fmt
  )

# Baris total
df_tabel <- rbind(
  df_tabel,
  data.frame(
    "Kelas Habitat" = "TOTAL",
    "Luas (ha)"     = sprintf("%.1f", total_ha),
    "%"             = "100.0%",
    check.names     = FALSE
  )
)

p3_tabel <- gridExtra::tableGrob(
  df_tabel,
  rows  = NULL,
  theme = gridExtra::ttheme_minimal(
    core = list(
      fg_params = list(fontsize = 7, col = "gray10"),
      bg_params = list(
        fill = c(rep(c("white", "gray96"), length.out = nrow(df_tabel) - 1), "gray85"),
        col  = NA
      )
    ),
    colhead = list(
      fg_params = list(fontsize = 7.5, fontface = "bold", col = "gray5"),
      bg_params = list(fill = "gray25", col = NA)
    )
  )
)

# --- LEGENDA (grob terpisah untuk kontrol ukuran) ---
p3_legenda <- fn_legenda_grob(palet_aktif, bg = "white", alpha_bg = 0.95,
                              text_col = "gray10", base_size = 8)

# --- PANEL KANAN: INSET + LEGENDA + TABEL ---
p3_kanan <- cowplot::plot_grid(
  p3_inset,
  p3_legenda,
  gridExtra::arrangeGrob(p3_tabel),
  ncol        = 1,
  rel_heights = c(1.2, 1.5, 1.8)
)

# --- RAKIT FINAL ---
p3_grid <- cowplot::plot_grid(
  p3_main,
  p3_kanan,
  ncol       = 2,
  rel_widths = c(0.72, 0.28),
  align      = "h",
  axis       = "tb"
)

p3_final <- cowplot::ggdraw(p3_grid) +
  cowplot::draw_label(
    "Peta Habitat Bentik Pesisir Pulau Osi",
    x = 0.38, y = 0.985, hjust = 0.5, vjust = 1,
    size = 12, fontface = "bold", color = "gray5"
  ) +
  cowplot::draw_label(
    paste0(
      "Klasifikasi objek berbasis citra satelit  \u2022  ",
      "Proyeksi: ", crs_label, "  \u2022  ",
      "Total habitat: ", sprintf("%.1f", total_ha), " ha  \u2022  ",
      "Sumber: Analisis citra satelit"
    ),
    x = 0.38, y = 0.010, hjust = 0.5, vjust = 0,
    size = 6, color = "gray45"
  )

out3 <- file.path(OUTPUT_DIR, "V3_High_HabitatBentik_A4Landscape.png")
ggsave(out3, p3_final, width = 297 / 25.4, height = 210 / 25.4,
       dpi = OUTPUT_DPI, units = "in", bg = "white")
cat(sprintf("  [OK] %s\n\n", basename(out3)))

# ==============================================================================
# 13. EKSPOR TABEL LUAS (CSV)
# ==============================================================================
out_csv <- file.path(OUTPUT_DIR, "luas_per_kelas_habitat.csv")
write.csv(df_luas, out_csv, row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("  [OK] Tabel luas: %s\n\n", basename(out_csv)))

# ==============================================================================
# 14. RINGKASAN AKHIR
# ==============================================================================
cat("============================================================\n")
cat(" SELESAI — 3 Versi Peta Habitat Bentik\n")
cat(sprintf(" Output folder: %s\n", OUTPUT_DIR))
cat("------------------------------------------------------------\n")
cat(sprintf("  [V1]  %s\n        Latar hitam | Vektor only\n",   basename(out1)))
cat(sprintf("  [V2]  %s\n        Basemap TIF | Vektor overlay\n", basename(out2)))
cat(sprintf("  [V3]  %s\n        Basemap | Inset | Tabel luas\n", basename(out3)))
cat(sprintf("  [CSV] %s\n",                                        basename(out_csv)))
cat("------------------------------------------------------------\n")
cat(sprintf("  Ukuran: V1, V2 = A4 Portrait (210×297 mm)  |  V3 = A4 Landscape (297×210 mm)\n"))
cat(sprintf("  DPI: %d\n", OUTPUT_DPI))
cat("------------------------------------------------------------\n")
cat("  Simbologi aktif:\n")
for (k in names(palet_aktif)) {
  cat(sprintf("    %-30s : %s\n", k, palet_aktif[k]))
}
cat("============================================================\n")