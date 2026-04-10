# ==============================================================================
# LAYOUT PETA FOTO LAPANGAN v2
# - Komposit true color Band 3-2-1
# - Koordinat UTM (tanpa simbol derajat)
# - Label Y-axis vertikal (rotasi 90°)
# - Panel thumbnail foto rapi dengan label
# ==============================================================================

# ---- 1. LOAD PAKET -----------------------------------------------------------
pkgs <- c("terra", "sf", "ggplot2", "ggspatial", "magick",
          "grid", "gridExtra", "cowplot", "dplyr", "ggrepel", "scales")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

# ---- 2. KONFIGURASI (SESUAIKAN) ---------------------------------------------
PATH_BASEMAP   <- "basemap_utm.tif"
PATH_SHP       <- "fotolap.shp"
FOLDER_FOTO    <- "fotolapangan"
OUTPUT_FILE    <- "layout_peta_fotolap.png"
OUTPUT_DPI     <- 200
JUDUL_PETA     <- "Peta Foto Lapangan"
SUBJUDUL       <- "Dokumentasi Titik Pengamatan"
MAX_FOTO_PANEL <- 10       # maks thumbnail di panel

WARNA_TITIK    <- "#E63946"
WARNA_LABEL    <- "#1D3557"
WARNA_BORDER   <- "#1D3557"
WARNA_BADGE_BG <- "#FFFFFF"   # background badge label
WARNA_BADGE_BD <- "#E63946"   # border badge label

# ==============================================================================
# ---- 3. FUNGSI BANTU ---------------------------------------------------------
# ==============================================================================

# -- Percentile stretch untuk tampilan true color yang baik --
stretch_band <- function(x, low = 0.02, high = 0.98) {
  q <- quantile(x, c(low, high), na.rm = TRUE)
  x <- pmax(pmin(x, q[2]), q[1])
  (x - q[1]) / (q[2] - q[1])
}

# -- Resolve path foto (handle Windows backslash + fallback ke folder lokal) --
resolve_foto_path <- function(dir_val, folder = FOLDER_FOTO) {
  if (is.na(dir_val) || trimws(dir_val) == "") return(NA_character_)
  p <- gsub("\\\\", "/", dir_val)
  if (file.exists(p)) return(normalizePath(p))
  alt <- file.path(folder, basename(p))
  if (file.exists(alt)) return(normalizePath(alt))
  warning("Foto tidak ditemukan: ", p, call. = FALSE)
  NA_character_
}

# -- Buat grob thumbnail foto dengan label di bawah --
buat_thumb <- function(path_foto, label = "", w = 400, h = 300) {
  has_foto <- !is.na(path_foto) && file.exists(path_foto)
  
  if (has_foto) {
    img <- tryCatch(
      magick::image_read(path_foto) |>
        magick::image_resize(paste0(w, "x", h, "^")) |>
        magick::image_extent(paste0(w, "x", h), gravity = "center") |>
        magick::image_border("#cccccc", "2x2"),
      error = function(e) NULL
    )
  } else img <- NULL
  
  # Bangun viewport layout: foto (atas) + label (bawah)
  vp_outer <- viewport(layout = grid.layout(
    nrow    = 2,
    heights = unit(c(1, 0.18), c("null", "npc"))
  ))
  
  if (!is.null(img)) {
    arr      <- as.raster(img)
    foto_grob <- rasterGrob(arr, interpolate = TRUE,
                            width = unit(1, "npc"), height = unit(1, "npc"),
                            vp = viewport(layout.pos.row = 1))
  } else {
    foto_grob <- grobTree(
      rectGrob(gp = gpar(fill = "grey88", col = "grey70"),
               vp = viewport(layout.pos.row = 1)),
      textGrob("Foto\ntidak tersedia",
               gp = gpar(fontsize = 10, col = "grey50"),
               vp = viewport(layout.pos.row = 1))
    )
  }
  
  label_grob <- textGrob(
    label,
    gp = gpar(fontsize = 10, fontface = "bold", col = WARNA_LABEL),
    vp = viewport(layout.pos.row = 2)
  )
  
  grobTree(foto_grob, label_grob, vp = vp_outer)
}

# -- Format angka UTM (pisah ribuan dengan titik, tanpa desimal) --
fmt_utm <- function(x) {
  formatC(x, format = "f", digits = 0, big.mark = ".", decimal.mark = ",")
}

# ==============================================================================
# ---- 4. BACA DATA ------------------------------------------------------------
# ==============================================================================

message("Membaca basemap...")
rast_raw <- terra::rast(PATH_BASEMAP)

if (is.na(crs(rast_raw, proj = TRUE))) {
  message("  CRS tidak ditemukan, diasumsikan UTM Zone 52S (EPSG:32752).")
  crs(rast_raw) <- "EPSG:32752"
}
crs_rast <- terra::crs(rast_raw)
ext_map  <- ext(rast_raw)

message("Membaca shapefile...")
sf_raw   <- sf::st_read(PATH_SHP, quiet = TRUE) |>
  sf::st_transform(crs = crs_rast)

sf_titik <- sf_raw |>
  dplyr::mutate(
    foto_path = sapply(dir, resolve_foto_path),
    label_id  = as.character(id),
    X         = sf::st_coordinates(geometry)[, 1],
    Y         = sf::st_coordinates(geometry)[, 2]
  )

message("  ", nrow(sf_titik), " titik foto ditemukan.")

# ==============================================================================
# ---- 5. SIAPKAN RASTER TRUE COLOR (BAND 3-2-1) + STRETCH --------------------
# ==============================================================================

message("Mempersiapkan komposit true color (Band 3-2-1)...")

nb <- terra::nlyr(rast_raw)
if (nb < 3) stop("Basemap harus memiliki minimal 3 band untuk komposit RGB.")

# Ambil band 3,2,1 -> R,G,B
rast_321 <- rast_raw[[c(3, 2, 1)]]
names(rast_321) <- c("red", "green", "blue")

# Downsample jika terlalu besar
max_dim  <- 2000
max_side <- max(ncol(rast_321), nrow(rast_321))
if (max_side > max_dim) {
  fac      <- ceiling(max_side / max_dim)
  rast_321 <- terra::aggregate(rast_321, fact = fac, fun = "mean")
  message("  Aggregate faktor ", fac, " -> ", ncol(rast_321),
          " x ", nrow(rast_321), " px")
}

# Percentile stretch tiap band agar true color terlihat natural
message("  Stretching bands...")
vals <- terra::values(rast_321, dataframe = FALSE)  # matrix [npix x 3]

for (i in 1:3) {
  v <- vals[, i]
  q <- quantile(v, c(0.02, 0.98), na.rm = TRUE)
  v <- pmax(pmin(v, q[2]), q[1])
  v <- (v - q[1]) / (q[2] - q[1]) * 255
  vals[, i] <- v
}

terra::values(rast_321) <- vals

# ==============================================================================
# ---- 6. HITUNG PROPORSI LAYOUT -----------------------------------------------
# ==============================================================================

asp_w   <- as.numeric(ext_map[2] - ext_map[1])
asp_h   <- as.numeric(ext_map[4] - ext_map[3])
rasio   <- asp_w / asp_h

# Total canvas: peta 65% lebar, panel 35% lebar
# Tinggi ditentukan dari tinggi peta
lebar_total  <- 18        # inci
lebar_peta   <- lebar_total * 0.65
tinggi_peta  <- lebar_peta / rasio
tinggi_total <- max(tinggi_peta + 1.8, 8)   # +1.8 inci untuk header
tinggi_total <- min(tinggi_total, 13)

message(sprintf("Canvas: %.1f x %.1f in | Rasio peta: %.3f",
                lebar_total, tinggi_total, rasio))

# ==============================================================================
# ---- 7. PETA UTAMA -----------------------------------------------------------
# ==============================================================================

message("Membuat peta utama...")

# Tick positions: otomatis 5 interval
n_tick_x <- 5
n_tick_y <- 5
breaks_x <- pretty(c(ext_map[1], ext_map[2]), n = n_tick_x)
breaks_y <- pretty(c(ext_map[3], ext_map[4]), n = n_tick_y)

plot_peta <- ggplot() +
  
  # -- Basemap RGB --
  layer_spatial(
    data        = rast_321,
    interpolate = TRUE,
    alpha       = 1
  ) +
  scale_fill_identity() +    # RGB sudah di-stretch, pakai identity
  
  # -- Titik Foto: shadow/halo putih di bawah titik merah --
  geom_sf(
    data   = sf_titik,
    shape  = 21, size = 6.5, stroke = 0,
    color  = NA, fill = scales::alpha("white", 0.7)
  ) +
  geom_sf(
    data   = sf_titik,
    shape  = 21, size = 4.5, stroke = 2,
    color  = WARNA_TITIK, fill = WARNA_TITIK
  ) +
  # Titik putih kecil di tengah (highlight)
  geom_sf(
    data   = sf_titik,
    shape  = 16, size = 1.2,
    color  = "white"
  ) +
  
  # -- Label Titik: badge bulat dengan border merah --
  ggrepel::geom_label_repel(
    data              = sf_titik,
    aes(x = X, y = Y, label = label_id),
    size              = 5,
    fontface          = "bold",
    color             = WARNA_TITIK,
    fill              = WARNA_BADGE_BG,
    label.size        = 0.55,           # border tebal
    label.r           = unit(0.25, "lines"),  # sudut rounded
    label.padding     = unit(0.22, "lines"),
    box.padding       = unit(0.4, "lines"),
    point.padding     = unit(0.3, "lines"),
    min.segment.length = 0.2,
    segment.color     = WARNA_TITIK,
    segment.size      = 0.5,
    segment.alpha     = 0.8,
    max.overlaps      = 25,
    seed              = 42
  ) +
  
  # -- Skala --
  annotation_scale(
    location   = "bl",
    width_hint = 0.25,
    style      = "ticks",
    line_width = 0.8,
    text_cex   = 0.75,
    pad_x      = unit(0.5, "cm"),
    pad_y      = unit(0.5, "cm"),
    unit_category = "metric"
  ) +
  
  # -- Arah Utara --
  annotation_north_arrow(
    location    = "tr",
    which_north = "true",
    style       = north_arrow_fancy_orienteering(
      fill     = c("white", WARNA_LABEL),
      line_col = WARNA_LABEL,
      text_col = WARNA_LABEL,
      text_size = 9
    ),
    pad_x  = unit(0.5, "cm"),
    pad_y  = unit(0.5, "cm"),
    height = unit(1.8, "cm"),
    width  = unit(1.8, "cm")
  ) +
  
  # -- Koordinat UTM --
  coord_sf(
    xlim   = c(ext_map[1], ext_map[2]),
    ylim   = c(ext_map[3], ext_map[4]),
    expand = FALSE,
    datum  = sf::st_crs(crs_rast)
  ) +
  
  # Sumbu X (bawah & atas) - Easting
  scale_x_continuous(
    breaks = breaks_x,
    labels = fmt_utm,
    sec.axis = dup_axis(name = NULL)   # label di atas juga
  ) +
  
  # Sumbu Y (kiri & kanan) - Northing, vertikal (rotasi 90°)
  scale_y_continuous(
    breaks = breaks_y,
    labels = fmt_utm,
    sec.axis = dup_axis(name = NULL)   # label di kanan juga
  ) +
  
  # -- Nama Sumbu --
  labs(x = "Easting (m)", y = "Northing (m)") +
  
  # -- Tema Profesional --
  theme_bw(base_size = 9) +
  theme(
    # Border peta
    panel.border     = element_rect(color = WARNA_BORDER, linewidth = 1.2),
    # Grid
    panel.grid.major = element_line(color = "grey75", linewidth = 0.3,
                                    linetype = "dashed"),
    panel.grid.minor = element_blank(),
    # Label sumbu X (horizontal, bawah & atas)
    axis.text.x      = element_text(size = 7, color = "grey25",
                                    hjust = 0.5, vjust = 0.5),
    axis.text.x.top  = element_text(size = 7, color = "grey25",
                                    hjust = 0.5, vjust = 0.5),
    # Label sumbu Y (vertikal, kiri & kanan)
    axis.text.y      = element_text(size = 7, color = "grey25",
                                    angle = 90, hjust = 0.5, vjust = 0.5),
    axis.text.y.right = element_text(size = 7, color = "grey25",
                                     angle = 90, hjust = 0.5, vjust = 0.5),
    # Judul sumbu
    axis.title.x     = element_text(size = 8, face = "bold", color = WARNA_LABEL,
                                    margin = margin(t = 4)),
    axis.title.y     = element_text(size = 8, face = "bold", color = WARNA_LABEL,
                                    margin = margin(r = 4)),
    axis.ticks       = element_line(color = "grey50", linewidth = 0.4),
    axis.ticks.length = unit(0.15, "cm"),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.margin      = margin(4, 4, 4, 4)
  )

# ==============================================================================
# ---- 8. PANEL THUMBNAIL FOTO -------------------------------------------------
# ==============================================================================

message("Membuat panel foto...")

n_foto    <- min(nrow(sf_titik), MAX_FOTO_PANEL)
foto_df   <- sf_titik[seq_len(n_foto), ]

# Grid 2 kolom x 5 baris untuk 10 foto (lebih rapi di panel vertikal)
if (n_foto <= 6) {
  n_kolom <- 2; n_baris <- ceiling(n_foto / 2)
} else if (n_foto <= 9) {
  n_kolom <- 3; n_baris <- ceiling(n_foto / 3)
} else {
  n_kolom <- 2; n_baris <- ceiling(n_foto / 2)   # 2x5 untuk 10 foto
}
n_sel     <- n_baris * n_kolom

# Buat list grob
grob_list <- vector("list", n_sel)
for (i in seq_len(n_foto)) {
  grob_list[[i]] <- buat_thumb(
    path_foto = foto_df$foto_path[i],
    label     = paste0("Titik ", foto_df$label_id[i])
  )
}
# Isi cell kosong
for (j in (n_foto + 1):n_sel) {
  if (j <= n_sel)
    grob_list[[j]] <- nullGrob()
}

# Grid thumbnail dengan padding merata
thumb_grid <- gridExtra::arrangeGrob(
  grobs   = grob_list,
  ncol    = n_kolom,
  nrow    = n_baris,
  padding = unit(0.25, "cm")
)

# Judul panel
judul_panel <- textGrob(
  "DOKUMENTASI FOTO",
  gp = gpar(fontsize = 9, fontface = "bold", col = WARNA_LABEL,
            fontfamily = "sans")
)

# Garis di bawah judul panel
garis_panel <- linesGrob(
  x  = unit(c(0.02, 0.98), "npc"),
  y  = unit(c(0.5, 0.5), "npc"),
  gp = gpar(col = WARNA_LABEL, lwd = 0.8)
)

panel_final <- gridExtra::arrangeGrob(
  judul_panel,
  garis_panel,
  thumb_grid,
  nrow    = 3,
  heights = unit(c(0.45, 0.12, 1), c("cm", "cm", "null"))
)

# ==============================================================================
# ---- 9. HEADER ---------------------------------------------------------------
# ==============================================================================

# Ambil info CRS
crs_name <- tryCatch(sf::st_crs(crs_rast)$Name, error = function(e) "UTM")

header_grob <- gridExtra::arrangeGrob(
  textGrob(
    JUDUL_PETA,
    gp = gpar(fontsize = 18, fontface = "bold", col = WARNA_LABEL)
  ),
  textGrob(
    SUBJUDUL,
    gp = gpar(fontsize = 10, col = "grey35", fontface = "italic")
  ),
  textGrob(
    paste0("Sistem Koordinat: ", crs_name,
           "   \u2502   Sumber: Basemap Citra Satelit",
           "   \u2502   ", format(Sys.Date(), "%B %Y")),
    gp = gpar(fontsize = 7.5, col = "grey55")
  ),
  nrow    = 3,
  heights = unit(c(0.75, 0.42, 0.33), "cm")
)

# Garis bawah header
garis_header <- linesGrob(
  x  = unit(c(0, 1), "npc"),
  y  = unit(c(0.5, 0.5), "npc"),
  gp = gpar(col = WARNA_LABEL, lwd = 1.2)
)

header_blok <- gridExtra::arrangeGrob(
  header_grob,
  garis_header,
  nrow    = 2,
  heights = unit(c(1, 0.1), c("null", "cm"))
)

# ==============================================================================
# ---- 10. FOOTER INFO ---------------------------------------------------------
# ==============================================================================

# Garis atas footer
garis_footer <- linesGrob(
  x  = unit(c(0, 1), "npc"),
  y  = unit(c(0.5, 0.5), "npc"),
  gp = gpar(col = "grey70", lwd = 0.6)
)

footer_grob <- gridExtra::arrangeGrob(
  garis_footer,
  textGrob(
    paste0(
      "Jumlah Titik: ", nrow(sf_titik),
      "   \u2502   Extent: ",
      sprintf("%.0f - %.0f m E, %.0f - %.0f m N",
              ext_map[1], ext_map[2], ext_map[3], ext_map[4]),
      "   \u2502   Komposit Band: 3-2-1 (True Color)"
    ),
    gp = gpar(fontsize = 6.5, col = "grey50")
  ),
  nrow    = 2,
  heights = unit(c(0.08, 0.28), "cm")
)

# ==============================================================================
# ---- 11. SUSUN LAYOUT AKHIR --------------------------------------------------
# ==============================================================================

message("Menyusun layout akhir...")

grob_peta <- ggplotGrob(plot_peta)

# Garis vertikal pemisah peta & panel foto
garis_v <- linesGrob(
  x  = unit(c(0.5, 0.5), "npc"),
  y  = unit(c(0.02, 0.98), "npc"),
  gp = gpar(col = "grey70", lwd = 0.8)
)

# Konten utama: peta (kiri) | panel foto (kanan)
konten_utama <- gridExtra::arrangeGrob(
  grob_peta,
  garis_v,
  panel_final,
  ncol   = 3,
  widths = unit(c(0.64, 0.01, 0.35), "npc")
)

# Seluruh layout: header | konten | footer
layout_lengkap <- gridExtra::arrangeGrob(
  header_blok,
  konten_utama,
  footer_grob,
  nrow    = 3,
  heights = unit(c(1.7, 1, 0.38), c("cm", "null", "cm")),
  padding = unit(0.35, "cm")
)

# Border luar
layout_final <- cowplot::ggdraw() +
  cowplot::draw_grob(layout_lengkap,
                     x = 0.01, y = 0.01,
                     width = 0.98, height = 0.98) +
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_rect(aes(xmin = 0.004, xmax = 0.996,
                ymin = 0.004, ymax = 0.996),
            fill = NA, color = WARNA_BORDER, linewidth = 1)

# ==============================================================================
# ---- 12. SIMPAN --------------------------------------------------------------
# ==============================================================================

message("Menyimpan: ", OUTPUT_FILE)
ggsave(
  filename = OUTPUT_FILE,
  plot     = layout_final,
  width    = lebar_total,
  height   = tinggi_total,
  dpi      = OUTPUT_DPI,
  bg       = "white"
)

message("\u2705 Selesai -> ", OUTPUT_FILE)
message(sprintf("   Ukuran: %.1f x %.1f in @ %d dpi", lebar_total, tinggi_total, OUTPUT_DPI))

# ==============================================================================
# CATATAN:
# - Band 3,2,1 dipakai sebagai R,G,B (true color) dengan percentile stretch 2-98%
# - Koordinat UTM: sumbu X horizontal (bawah+atas), sumbu Y vertikal 90° (kiri+kanan)
# - resolve_foto_path() otomatis handle path Windows (backslash) dan cari di FOLDER_FOTO
# - Naikkan MAX_FOTO_PANEL untuk tampilkan lebih banyak thumbnail
# - Ganti OUTPUT_DPI ke 300 untuk hasil cetak
# ==============================================================================