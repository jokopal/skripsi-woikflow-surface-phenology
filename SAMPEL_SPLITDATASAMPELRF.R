################################################################################
# DATA PREPARATION: ECOLOGICAL CLUSTERING, FILTERING & STRATIFIED SPLIT (70:30)
# Storyboard 6 Babak: Ekologi -> Evaluasi -> Nomenklatur -> Validasi -> Filter -> Split
################################################################################

library(sf)
library(dplyr)
library(ggplot2)
library(tidyr)
library(terra)
library(ggalluvial)
library(vegan)      # Jarak Komposisional (Bray-Curtis)
library(cluster)    # Metrik Evaluasi Clustering (Silhouette)
library(caret)      # Engine Stratified Random Sampling

# ==============================================================================
# KONFIGURASI PATH & VARIABEL
# ==============================================================================
project_dir     <- "D:/project"
input_shp       <- file.path(project_dir, "codeclass_subset.shp")
citra_raster    <- rast(file.path(project_dir, "citra_origin_s3.tif"))

output_dir      <- file.path(project_dir, "#skenario_fix_coba/0_sample_data/data_rf")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

kelas_field     <- "KLSKMPSSI" 

komposisi_cols <- c(
  "PLAMUN"    = "Lamun",
  "SUBDSR"    = "Substrat",
  "KARANG"    = "Karang",
  "MAKROALGA" = "Makroalga"
)

cat("============================================================\n")
cat("MEMULAI REDUKSI EKOLOGIS, FILTERING NOISE & SPLITTING (70:30)\n")
cat("============================================================\n\n")

cat("Membaca Shapefile Induk observasi spasial...\n")
all_samples <- st_read(input_shp, quiet = TRUE)
if(!kelas_field %in% names(all_samples)) stop("Kolom kelas asal tidak ditemukan pada shapefile!")

# ==============================================================================
# BABAK 1: KEKERABATAN EKOLOGIS (JARAK BRAY-CURTIS & DENDROGRAM)
# ==============================================================================
cat("Menghitung profil agregat dan jarak ekologis antar-kelas raw...\n")

mean_comp <- all_samples %>%
  st_drop_geometry() %>%
  group_by(.data[[kelas_field]]) %>%
  summarise(across(all_of(names(komposisi_cols)), ~ mean(.x, na.rm = TRUE)),
            Jumlah_Sampel = n()) %>%
  filter(Jumlah_Sampel > 0)

comp_matrix <- as.matrix(mean_comp[, names(komposisi_cols)])
rownames(comp_matrix) <- mean_comp[[kelas_field]]

bray_dist <- vegdist(comp_matrix, method = "bray")
hc <- hclust(bray_dist, method = "ward.D2")

# Ekspor gambar dendrogram murni (belum ada kotak partisi)
png(file.path(output_dir, "1_Dendrogram_BrayCurtis.png"), width=10, height=7, units="in", res=300)
par(mar=c(2, 4, 4, 2))
plot(hc, main="Dendrogram Jarak Komposisional (Bray-Curtis + Ward.D2)", 
     xlab="", sub="Struktur Kekerabatan Kelas Raw", ylab="Jarak Ketidaksamaan", cex=0.85)
dev.off()

# ==============================================================================
# BABAK 2: PENENTUAN OBJEKTIF (EVALUASI SILHOUETTE BAR CHART)
# ==============================================================================
cat("Mengevaluasi kepadatan klaster dengan batasan resolusi tematik...\n")

min_k_target <- 5
max_k_target <- min(15, nrow(mean_comp) - 1)
sil_scores <- numeric(max_k_target)

for (k in 2:max_k_target) {
  temp_clusters <- cutree(hc, k = k)
  sil <- silhouette(temp_clusters, bray_dist)
  sil_scores[k] <- mean(sil[, 3])
}

best_k <- which.max(sil_scores[min_k_target:max_k_target]) + min_k_target - 1

final_clusters <- cutree(hc, k = best_k)
mean_comp$Cluster_ID <- final_clusters

# Update ulang plot Dendrogram dengan kotak merah yang sesuai jumlah klaster optimal
png(file.path(output_dir, "1_Dendrogram_BrayCurtis.png"), width=10, height=7, units="in", res=300)
par(mar=c(2, 4, 4, 2))
plot(hc, main="Dendrogram Jarak Komposisional (Bray-Curtis + Ward.D2)", 
     xlab="", sub="Struktur Kekerabatan Kelas Raw", ylab="Jarak Ketidaksamaan", cex=0.85)
rect.hclust(hc, k=best_k, border="firebrick")
dev.off()

df_sil <- data.frame(k = 2:max_k_target, Silhouette = sil_scores[2:max_k_target])

# Plot 2: Silhouette Bar Chart (Bersih tanpa anotasi ekstra)
p_sil_bar <- ggplot(df_sil, aes(x = factor(k), y = Silhouette, fill = (k == best_k))) +
  geom_col(color = "black", width = 0.7) +
  scale_fill_manual(values = c("FALSE" = "steelblue", "TRUE" = "firebrick")) +
  geom_text(aes(label = sprintf("%.3f", Silhouette)), vjust = -0.5, size = 3.5, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw(base_size = 12) +
  labs(title = "Evaluasi Reduksi Kelas (Silhouette Width)",
       subtitle = paste("Pencarian puncak homogenitas difokuskan pada rentang ekologis:", min_k_target, "hingga", max_k_target, "kelas"),
       x = "Jumlah Partisi Kelas (K)", y = "Rata-rata Indeks Silhouette") +
  theme(legend.position = "none", 
        axis.text.x = element_text(face = "bold", size = 11))

ggsave(file.path(output_dir, "2_Evaluasi_Silhouette_BarChart.png"), p_sil_bar, width=8, height=5, dpi=300)

# ==============================================================================
# BABAK 3 [ENHANCED]: TRANSLASI NOMENKLATUR WICAKSONO 2023
# Hierarki: Dominant > Subclass (+) > Mix Class
# Rule 1: Cover >80% & lainnya <20%         → "[A] Dominan"
# Rule 2: Cover <20%                         → Irrelevant (tidak masuk nama)
# Rule 3: Selisih antara kelas relevan <20%  → "Mix [A] [B]"
# Rule 4: Selisih antara kelas relevan >20%  → "[A] + [B]"  (Subclass)
# ==============================================================================
cat("Mengaplikasikan nomenklatur hierarki Wicaksono 2023...\n")

cluster_profiles <- mean_comp %>%
  group_by(Cluster_ID) %>%
  summarise(across(all_of(names(komposisi_cols)),
                   ~ weighted.mean(.x, w = Jumlah_Sampel, na.rm = TRUE)))

# --------------------------------------------------------------------------
# FUNGSI UTAMA: assign_wicaksono_name()
# Input : comp_row  = named numeric vector, nilai % tiap komponen
#         col_mapping = named vector pemetaan kolom → label tampil
# Output: string nomenklatur hierarki
# --------------------------------------------------------------------------
assign_wicaksono_name <- function(comp_row, col_mapping) {
  
  # Langkah 0 — Semua NA → Unclassified
  if (all(is.na(comp_row))) return("Unclassified")
  comp_row[is.na(comp_row)] <- 0
  
  # Langkah 1 — Rule 2: Filter komponen irrelevant (<20%)
  relevant_idx   <- comp_row >= 20
  relevant_vals  <- comp_row[relevant_idx]
  relevant_names <- col_mapping[names(relevant_vals)]
  
  # Jika tidak ada komponen ≥20% → kelas tidak terdefinisi
  if (length(relevant_vals) == 0) return("Unclassified")
  
  # Urutkan dari tertinggi ke terendah
  ord            <- order(relevant_vals, decreasing = TRUE)
  relevant_vals  <- relevant_vals[ord]
  relevant_names <- relevant_names[ord]
  
  top1_val  <- relevant_vals[1]
  top1_name <- relevant_names[1]
  
  # Langkah 2 — Rule 1: DOMINANT
  # Syarat: komponen teratas >80% DAN semua lainnya <20%
  # (Catatan: "or <80%" di Wicaksono merujuk bahwa threshold dominan bisa
  #  diinterpretasi sebagai: 1 kelas mendominasi jelas tanpa rival relevan)
  others_all_irrelevant <- all(comp_row[names(comp_row) != names(relevant_vals)[1]] < 20)
  
  if (top1_val > 80 && others_all_irrelevant) {
    return(paste0(top1_name, " Dominan"))
  }
  
  # Untuk kasus hanya 1 kelas relevan (≥20%) meskipun nilainya tidak >80%
  if (length(relevant_vals) == 1) {
    return(paste0(top1_name, " Dominan"))
  }
  
  top2_val  <- relevant_vals[2]
  top2_name <- relevant_names[2]
  
  # Hitung selisih antara komponen #1 dan #2
  selisih <- top1_val - top2_val
  
  # Langkah 3 — Rule 3: MIX CLASS (selisih < 20%)
  if (selisih < 20) {
    # Jika ada komponen ke-3 yang relevan, sertakan juga
    if (length(relevant_vals) >= 3) {
      top3_name <- relevant_names[3]
      return(paste0("Mix ", top1_name, " ", top2_name, " ", top3_name))
    }
    return(paste0("Mix ", top1_name, " ", top2_name))
  }
  
  # Langkah 4 — Rule 4: SUBCLASS (selisih ≥ 20%)
  # Format: "[Dominan] + [Subkelas]"
  # Jika ada komponen relevan ke-3, tambahkan juga
  if (length(relevant_vals) >= 3) {
    top3_name <- relevant_names[3]
    return(paste0(top1_name, " + ", top2_name, " + ", top3_name))
  }
  return(paste0(top1_name, " + ", top2_name))
}

# --------------------------------------------------------------------------
# Terapkan ke semua cluster profile
# --------------------------------------------------------------------------
cluster_profiles$Kelas_Akhir <- apply(
  cluster_profiles[, names(komposisi_cols)], 1,
  function(x) assign_wicaksono_name(x, komposisi_cols)
)

# --------------------------------------------------------------------------
# TABEL AUDIT NOMENKLATUR — Cetak ke konsol & simpan ke TXT
# --------------------------------------------------------------------------
cat("\n--- AUDIT NOMENKLATUR WICAKSONO 2023 ---\n")
audit_tabel <- cluster_profiles %>%
  select(Cluster_ID, all_of(names(komposisi_cols)), Kelas_Akhir) %>%
  mutate(
    # Identifikasi tipe nomenklatur yang ditetapkan
    Tipe_Nomenklatur = case_when(
      grepl("^Mix",     Kelas_Akhir) ~ "Mix Class    (selisih <20%)",
      grepl("\\+",      Kelas_Akhir) ~ "Subclass     (selisih >20%)",
      grepl("Dominan",  Kelas_Akhir) ~ "Dominant     (>80% atau 1 rival)",
      TRUE                           ~ "Unclassified"
    )
  )

print(as.data.frame(audit_tabel), digits = 1)
cat("\n")

# Simpan audit ke file teks
writeLines(
  capture.output(print(as.data.frame(audit_tabel), digits = 1)),
  file.path(output_dir, "3b_Audit_Nomenklatur_Wicaksono2023.txt")
)

# --------------------------------------------------------------------------
# PLOT VALIDASI KOMPOSISI — Stacked bar dengan label nomenklatur
# --------------------------------------------------------------------------
df_audit_long <- audit_tabel %>%
  select(Kelas_Akhir, Tipe_Nomenklatur, all_of(names(komposisi_cols))) %>%
  pivot_longer(cols = all_of(names(komposisi_cols)),
               names_to = "Komponen", values_to = "Persentase") %>%
  mutate(
    Komponen     = komposisi_cols[Komponen],
    Kelas_Akhir  = factor(Kelas_Akhir),
    Tipe_label   = sub("\\s+\\(.*", "", Tipe_Nomenklatur)  # Label singkat
  )

warna_komponen <- c(
  "Lamun"     = "#2ca25f",
  "Substrat"  = "#d4b483",
  "Karang"    = "#e34a33",
  "Makroalga" = "#2b8cbe"
)

p_nomenklatur <- ggplot(df_audit_long,
                        aes(x = reorder(Kelas_Akhir, -Persentase),
                            y = Persentase, fill = Komponen)) +
  geom_col(position = "stack", color = "white", width = 0.75) +
  
  # Garis ambang batas visual
  geom_hline(yintercept = 80, linetype = "dashed", color = "firebrick",
             linewidth = 0.7, alpha = 0.8) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "gray40",
             linewidth = 0.6, alpha = 0.8) +
  
  # Anotasi tipe nomenklatur di atas bar
  geom_text(data = df_audit_long %>%
              group_by(Kelas_Akhir, Tipe_label) %>%
              summarise(total = sum(Persentase), .groups = "drop"),
            aes(x = Kelas_Akhir, y = total + 2, label = Tipe_label,
                fill = NULL),
            size = 3, fontface = "bold.italic", color = "gray20",
            vjust = 0, inherit.aes = FALSE) +
  
  scale_fill_manual(values = warna_komponen) +
  scale_y_continuous(limits = c(0, 115),
                     breaks = c(0, 20, 40, 60, 80, 100)) +
  coord_flip() +
  theme_bw(base_size = 11) +
  labs(
    title    = "Validasi Nomenklatur Kelas — Hierarki Wicaksono (2023)",
    subtitle = paste0(
      "Garis merah putus = ambang Dominant (80%)  |  ",
      "Garis titik = ambang relevansi (20%)  |  ",
      "Label italic = tipe nomenklatur yang ditetapkan"
    ),
    x    = "Kelas Akhir (Nomenklatur Final)",
    y    = "Komposisi Benthik (%)",
    fill = "Komponen"
  ) +
  theme(
    legend.position = "bottom",
    axis.text.y     = element_text(face = "bold", size = 9),
    plot.subtitle   = element_text(size = 8.5, color = "gray30")
  )

ggsave(file.path(output_dir, "3_Validasi_Nomenklatur_Wicaksono2023.png"),
       p_nomenklatur, width = 12, height = 7, dpi = 300)

# --------------------------------------------------------------------------
# Mapping kelas ke data spasial (tidak berubah dari script asli)
# --------------------------------------------------------------------------
mapping_kelas <- mean_comp %>%
  select(all_of(kelas_field), Cluster_ID) %>%
  left_join(cluster_profiles %>% select(Cluster_ID, Kelas_Akhir),
            by = "Cluster_ID")

all_samples <- all_samples %>%
  left_join(mapping_kelas, by = kelas_field)

# --------------------------------------------------------------------------
# DIAGRAM ALLUVIAL (tidak berubah)
# --------------------------------------------------------------------------
data_alluvial <- all_samples %>%
  st_drop_geometry() %>%
  select(Kelas_Awal = all_of(kelas_field), Kelas_Akhir) %>%
  distinct() %>%
  mutate(Bobot_Sama = 1)

p_alluvial <- ggplot(data_alluvial,
                     aes(axis1 = Kelas_Awal, axis2 = Kelas_Akhir,
                         y = Bobot_Sama)) +
  geom_alluvium(aes(fill = Kelas_Akhir), alpha = 0.6, width = 1/4) +
  geom_stratum(width = 1/4, fill = "gray95", color = "gray20") +
  geom_text(stat = "stratum",
            aes(label = after_stat(stratum)), size = 3, fontface = "bold") +
  scale_x_discrete(
    limits  = c("Asal: Observasi Lapangan",
                "Target: Nomenklatur Wicaksono 2023"),
    expand  = c(0.20, 0.05)) +
  theme_minimal(base_size = 12) +
  labs(title = "Peta Struktural Translasi Kelas → Nomenklatur Wicaksono 2023",
       y = NULL) +
  theme(legend.position  = "none",
        axis.text.y      = element_blank(),
        axis.ticks.y     = element_blank(),
        axis.text.x      = element_text(face = "bold"),
        panel.grid       = element_blank())

ggsave(file.path(output_dir, "3_Alluvial_Ekologis.png"),
       p_alluvial, width = 13, height = 9, dpi = 300)

# ==============================================================================
# BABAK 4: VALIDASI KOMPOSISI (STACKED BAR)
# ==============================================================================
df_plot_comp <- cluster_profiles %>%
  select(Kelas_Akhir, all_of(names(komposisi_cols))) %>%
  pivot_longer(cols = all_of(names(komposisi_cols)), names_to = "Komponen", values_to = "Persentase") %>%
  mutate(Komponen = komposisi_cols[Komponen])

p_comp <- ggplot(df_plot_comp, aes(x = reorder(Kelas_Akhir, -Persentase), y = Persentase, fill = Komponen)) +
  geom_bar(stat = "identity", position = "stack", color="black", linewidth=0.2) +
  scale_fill_manual(values = c("Lamun"="#31a354", "Substrat"="#fed976", "Karang"="#e6550d", "Makroalga"="#c51b8a")) +
  theme_bw(base_size=12) +
  labs(title="Pembedahan Komposisi Kelas Hasil Reduksi", 
       subtitle="Verifikasi silang: Proporsi penyusun habitat mendasari penamaan label",
       x="Kelas Identifikasi Akhir", y="Rata-rata Persentase Tutupan (%)", fill="Penyusun:") +
  theme(axis.text.x = element_text(angle = 15, hjust=1, face="bold"), legend.position = "top")
ggsave(file.path(output_dir, "4_Profil_Komposisi_Bar.png"), p_comp, width=10, height=6, dpi=300)

# ==============================================================================
# BABAK 5: ELIMINASI NOISE [ENHANCED — LABEL JUMLAH SAMPEL DI SETIAP BAR]
# ==============================================================================
cat("Mengeksekusi Minimum Sample Thresholding dan membuat visualisasi filtrasi...\n")

batas_minimum <- 5

distribusi_awal <- all_samples %>%
  st_drop_geometry() %>%
  group_by(Kelas_Akhir) %>%
  summarise(Total_Sampel = n()) %>%
  mutate(Status = ifelse(Total_Sampel >= batas_minimum, "Dipertahankan", "Dieliminasi")) %>%
  arrange(desc(Total_Sampel))

# Hitung ringkasan untuk subtitle dinamis
n_dipertahankan <- sum(distribusi_awal$Status == "Dipertahankan")
n_dieliminasi   <- sum(distribusi_awal$Status == "Dieliminasi")
total_sampel_ok <- sum(distribusi_awal$Total_Sampel[distribusi_awal$Status == "Dipertahankan"])

p_filter <- ggplot(distribusi_awal,
                   aes(x = reorder(Kelas_Akhir, Total_Sampel),
                       y = Total_Sampel, fill = Status)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.4, width = 0.7) +
  
  # [ENHANCED] Label jumlah sampel di ujung kanan setiap bar
  geom_text(aes(label = paste0("n = ", Total_Sampel)),
            hjust = -0.15,
            fontface = "bold",
            size = 3.5,
            color = "gray20") +
  
  # [ENHANCED] Label Status (Dipertahankan/Dieliminasi) di dalam bar
  geom_text(aes(label = Status, y = Total_Sampel / 2),
            hjust = 0.5,
            size = 3.0,
            color = "white",
            fontface = "italic") +
  
  geom_hline(yintercept = batas_minimum, linetype = "dashed",
             color = "darkred", linewidth = 1.2) +
  coord_flip() +
  
  # [ENHANCED] Tambah ruang di kanan untuk label "n = xxx"
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  scale_fill_manual(values = c("Dipertahankan" = "seagreen", "Dieliminasi" = "tomato")) +
  theme_bw(base_size = 12) +
  labs(
    title    = "Distribusi Populasi Kelas & Eliminasi Noise Ekologis",
    subtitle = paste0(
      "Threshold minimum n = ", batas_minimum, " sampel per kelas  |  ",
      "Dipertahankan: ", n_dipertahankan, " kelas (", total_sampel_ok, " sampel)  |  ",
      "Dieliminasi: ", n_dieliminasi, " kelas"
    ),
    x       = "Nomenklatur Kelas Akhir",
    y       = "Total Kuantitas Titik Survei",
    caption = "Minimum Sample Thresholding mencegah class-imbalance ekstrem saat stratified split 70:30."
  ) +
  theme(
    legend.position  = "bottom",
    legend.title     = element_blank(),
    axis.text.y      = element_text(face = "bold"),
    plot.caption     = element_text(face = "italic", color = "gray40", size = 9),
    plot.subtitle    = element_text(size = 9.5, color = "gray30")
  ) +
  annotate("label", x = 1.5, y = batas_minimum + 0.5,
           label = paste("Threshold Eliminasi (n =", batas_minimum, ")"),
           color = "darkred", fontface = "bold", hjust = 0, size = 3.5)

ggsave(file.path(output_dir, "5_Plot_Eliminasi_Noise_Kelas.png"),
       p_filter, width = 11, height = 6.5, dpi = 300)

cat("  -> [OK] Plot Eliminasi Noise dengan label sampel tersimpan.\n\n")

# Mengaplikasikan filter ke data spasial
all_samples$Kelas_Akhir <- as.character(all_samples$Kelas_Akhir)
all_samples <- all_samples %>%
  group_by(Kelas_Akhir) %>%
  filter(n() >= batas_minimum) %>%
  ungroup()

# ==============================================================================
# BABAK 6: KESEIMBANGAN SPASIAL (STRATIFIED SPLIT 70:30 & PETA)
# ==============================================================================
cat("Melakukan pemisahan proporsional Train/Test berdasarkan Kelas Akhir yang valid...\n")

set.seed(123)
train_idx <- createDataPartition(all_samples$Kelas_Akhir, p = 0.70, list = FALSE)

train_shp <- all_samples[train_idx, ]
test_shp  <- all_samples[-train_idx, ]

train_shp$Tipe <- "Train"
test_shp$Tipe  <- "Test"
all_samples_split <- rbind(train_shp, test_shp)

# Pembuatan Plot 6 (Peta Spasial Standar - Tidak Diubah)
all_samples_plot <- all_samples_split %>%
  group_by(Tipe) %>%
  mutate(Label_Panel = paste0(Tipe, " (n = ", n(), ")")) %>%
  ungroup()

plot_sebaran <- ggplot(all_samples_plot) +
  geom_sf(aes(color = Tipe, shape = Tipe), size = 1.2, alpha = 0.6) +
  scale_color_manual(values = c("Train" = "blue", "Test" = "red")) +
  facet_wrap(~Label_Panel) + 
  theme_bw(base_size = 12) +
  labs(title = "Persebaran Spasial Sampel Klasifikasi Berstrata (70:30)",
       subtitle = "Noise eliminasi telah diterapkan. Stratifikasi terkalibrasi menghindari class-imbalance.",
       x = "Longitude", y = "Latitude") +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "lightgray"),
        strip.text = element_text(face = "bold"))
ggsave(file.path(output_dir, "6_Plot_Sebaran_Spasial.png"), plot_sebaran, width = 10, height = 5, dpi = 300)

# ==============================================================================
# BABAK 7: KURVA DENSITAS SPEKTRAL B2 (TRAIN VS TEST)
# ==============================================================================
cat("Mengekstrak nilai Band 2 Citra Origin untuk Kurva Densitas (Train vs Test)...\n")

# Memanggil citra raster origin


# Mengekstrak nilai ke all_samples_plot (yang sudah memiliki label 'Train' dan 'Test' dari Babak 6)
pts_extract <- terra::extract(citra_raster, vect(all_samples_plot))
band_target <- names(citra_raster)[2] # Asumsi B2 (Green) ada di indeks ke-2
all_samples_plot$B2_Green <- pts_extract[[2]]

# Plot Kurva Densitas Spektral (Train vs Test)
p_density <- ggplot(all_samples_plot %>% filter(!is.na(B2_Green)), 
                    aes(x = B2_Green, fill = Tipe, color = Tipe)) +
  geom_density(alpha = 0.5, linewidth = 1) +
  scale_fill_manual(values = c("Train" = "#185FA5", "Test" = "#e6550d")) +
  scale_color_manual(values = c("Train" = "#0C447C", "Test" = "#b30000")) +
  theme_bw(base_size = 12) +
  labs(title = "Kurva Densitas Spektral Band 2 (Hijau): Train vs Test - Klasifikasi RF",
       subtitle = "Membuktikan keseimbangan distribusi nilai piksel antara data latih (70%) dan uji (30%)",
       x = paste("Reflektansi / DN -", band_target), y = "Densitas",
       fill = "Dataset", color = "Dataset") +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave(file.path(output_dir, "7_Kurva_Densitas_Spektral_TrainTest.png"), p_density, width=8, height=5, dpi=300)

cat("  -> [OK] Plot Densitas Spektral (Train vs Test) tersimpan.\n\n")

# ==============================================================================
# BABAK 8: EKSPOR DATA & LAPORAN METRIK REDUKSI (.TXT)
# ==============================================================================
cat("Menyimpan shapefile final dan mengekstrak Laporan Metrik Reduksi...\n")

# 1. Ekspor Shapefile Final
# Pastikan Anda menghapus kolom sementara agar shapefile bersih
train_shp_final <- train_shp %>% select(-Tipe, -Cluster_ID)
test_shp_final  <- test_shp  %>% select(-Tipe, -Cluster_ID)

st_write(train_shp_final, file.path(output_dir, "train_rf.shp"), driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
st_write(test_shp_final,  file.path(output_dir, "test_rf.shp"),  driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)

# 2. Kalkulasi Korelasi Cophenetic untuk Uji Validitas Ward.D2
coph_cor <- cor(bray_dist, cophenetic(hc)) 

# 3. Ekspor Text Report (Metrik)
report_file <- file.path(output_dir, "8_Laporan_Metrik_Reduksi.txt")

capture.output({
  cat("==================================================================\n")
  cat("LAPORAN METRIK REDUKSI & EVALUASI CLUSTERING KELAS BENTHIK\n")
  cat("==================================================================\n\n")
  
  cat("1. METRIK JARAK BRAY-CURTIS (DISSIMILARITY MATRIX)\n")
  cat("   Mengukur ketidaksamaan komposisi ekologis antar kelas mentah.\n")
  cat(sprintf("   - Jarak Minimum  : %.4f\n", min(bray_dist)))
  cat(sprintf("   - Jarak Maksimum : %.4f\n", max(bray_dist)))
  cat(sprintf("   - Rata-rata Jarak: %.4f\n\n", mean(bray_dist)))
  
  cat("2. METRIK HIERARCHICAL CLUSTERING (WARD.D2)\n")
  cat(sprintf("   - Cophenetic Correlation: %.4f\n", coph_cor))
  cat("     (Mendekati 1.0 menunjukkan struktur pohon hierarki merepresentasikan matriks jarak dengan sangat baik)\n\n")
  
  cat("3. METRIK SILHOUETTE INDEX\n")
  cat("   Menguji k (jumlah klaster) optimal melalui kohesi dan separasi.\n")
  print(df_sil)
  cat(sprintf("\n   -> K-Optimal Terpilih: %d Kelas (Skor Silhouette Max: %.4f)\n\n", best_k, max(df_sil$Silhouette)))
  
  cat("4. DISTRIBUSI & ELIMINASI KELAS (THRESHOLD <", batas_minimum, "SAMPEL)\n")
  print(as.data.frame(distribusi_awal))
  cat("\n")
  
  cat("5. DISTRIBUSI FINAL DATA LATIH (TRAIN) & UJI (TEST) 70:30\n")
  # Menghitung silang antara Kelas_Akhir dan Tipe (Train/Test)
  distribusi_split <- table(Train_Test = all_samples_plot$Tipe, Kelas = all_samples_plot$Kelas_Akhir)
  print(distribusi_split)
  
}, file = report_file)

cat("  -> [OK] Laporan Metrik Reduksi (.txt) berhasil disimpan.\n")
cat("✅ SELURUH PROSES PREPARASI DATA SELESAI.\n")

# ==============================================================================
# EKSPOR DATA FINAL
# ==============================================================================
cat("Menyimpan shapefile final...\n")

train_shp_final <- train_shp %>% select(-Tipe, -Cluster_ID)
test_shp_final  <- test_shp  %>% select(-Tipe, -Cluster_ID)

st_write(train_shp_final, file.path(output_dir, "train_rf.shp"), driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)
st_write(test_shp_final,  file.path(output_dir, "test_rf.shp"),  driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)

cat("Selesai\n")