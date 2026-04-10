################################################################################
# SCRIPT G [ENHANCED]: ANALISIS KAUSALITAS IKLIM TERHADAP FENOLOGI LAMUN
# Enhancement: ACF ggplot2, 6-Panel Scatter, 3-Zone Cross-Corr, Marginal Report
################################################################################

library(dplyr); library(lubridate); library(ggplot2)
library(tidyr); library(zoo); library(gridExtra); library(grid)
library(ggtext)  # <-- TAMBAHAN: untuk rich text di label

cat("========================================================\n")
cat(" MEMULAI ANALISIS KAUSALITAS LINGKUNGAN (ENHANCED)\n")
cat("========================================================\n")

# Buat folder output jika belum ada
if (!dir.exists(out_env_analysis)) dir.create(out_env_analysis, recursive = TRUE)

# ==============================================================================
# TEMA
# ==============================================================================
tema_standar <- theme_bw() + theme(
  panel.border   = element_rect(color = "midnightblue", linewidth = 1),
  plot.title     = element_text(face = "bold", size = 10, color = "midnightblue"),
  axis.title     = element_text(face = "bold", size = 9),
  axis.text      = element_text(size = 8, color = "black")
)

tema_utama <- theme_bw() + theme(
  panel.border   = element_rect(color = "midnightblue", linewidth = 1.2),
  plot.title     = element_text(face = "bold", size = 12, color = "midnightblue"),
  plot.subtitle  = element_text(size = 9, color = "gray20"),
  strip.background = element_rect(fill = "midnightblue"),
  strip.text     = element_text(color = "white", face = "bold", size = 10)
)

# ENHANCEMENT: 3 kategori signifikansi (bukan 2)
cek_sig <- Vectorize(function(p) {
  if (is.na(p))    return("N/A")
  if (p < 0.001)   return("***")
  if (p < 0.01)    return("**")
  if (p < 0.05)    return("*")
  if (p < 0.10)    return(".")
  return("ns")
})

# ==============================================================================
# 1. PERSIAPAN DATA
# ==============================================================================
path_lamun <- file.path(out_lsp_analysis, "timeseries_diagnostics/Data_TimeSeries_Lengkap.csv")
df_lamun   <- read.csv(path_lamun, stringsAsFactors = FALSE)
df_lamun$Date <- as.Date(df_lamun$Date)

df_iklim <- read.csv(iklim_bimonthly_path, stringsAsFactors = FALSE) %>%
  rename(Date = period_label, CH = rainfall_mm, SPL = sst_celsius, Angin = wind_speed_ms)
df_iklim$Date <- as.Date(paste0(df_iklim$Date, "-01"))

# ENHANCEMENT: Muat juga data resolusi bulanan
df_iklim_mo <- read.csv(iklim_monthly_path, stringsAsFactors = FALSE) %>%
  rename(Date = period_label, CH_mo = rainfall_mm, SPL_mo = sst_celsius, Angin_mo = wind_speed_ms)
df_iklim_mo$Date <- as.Date(paste0(df_iklim_mo$Date, "-01"))

merged_data <- df_lamun %>%
  inner_join(df_iklim,    by = "Date") %>%
  inner_join(df_iklim_mo, by = "Date") %>%
  arrange(Date)

n_obs  <- nrow(merged_data)
r_crit <- qt(0.975, df = n_obs - 2) / sqrt(n_obs - 2 + qt(0.975, df = n_obs - 2)^2)

cat(sprintf("  -> n observasi: %d | r-kritis (alpha=0.05): ±%.4f\n", n_obs, r_crit))

# ==============================================================================
# 2. PRASYARAT EKSPLORATIF: TIME-SERIES, STANDARDIZASI, & ACF
# ==============================================================================
cat("2. Memproduksi Plot Eksploratif (Time-Series, Z-Score, & ACF)...\n")

# ------------------------------------------------------------------------------
# PLOT A: Dinamika 4-Panel Lingkungan (Raw Scale)
# ------------------------------------------------------------------------------
# Pivot data ke format 'long' agar mudah difacet oleh ggplot
# PERBAIKAN: Menggunakan nama variabel SPL (bukan SST)
df_long <- merged_data %>%
  select(Date, Lamun = Smoothed, SPL, Curah_Hujan = CH, Kecepatan_Angin = Angin) %>%
  pivot_longer(cols = -Date, names_to = "Variabel", values_to = "Nilai")

# Mengunci urutan panel
df_long$Variabel <- factor(df_long$Variabel, levels = c("Lamun", "SPL", "Curah_Hujan", "Kecepatan_Angin"))

plot_4panel <- ggplot(df_long, aes(x = Date, y = Nilai, color = Variabel)) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.5) +
  facet_wrap(~Variabel, scales = "free_y", ncol = 1, strip.position = "right") +
  scale_color_manual(values = c(
    "Lamun" = "forestgreen", "SPL" = "firebrick", 
    "Curah_Hujan" = "steelblue", "Kecepatan_Angin" = "darkorange"
  )) +
  scale_x_date(date_labels = "%b %Y", date_breaks = "4 months") +
  tema_utama +
  labs(
    title = "Dinamika Temporal Bimonthly (Raw Scale)",
    subtitle = "Fluktuasi asli tutupan lamun (Smoothed) dan parameter lingkungan",
    x = "Periode", y = "Nilai Observasi"
  ) +
  theme(legend.position = "none")

ggsave(file.path(out_env_analysis, "01_Dinamika_4Panel_Lingkungan.png"), plot_4panel, width = 10, height = 8, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT B: Super-Overlay 4 Variabel (Z-Score Standardized)
# ------------------------------------------------------------------------------
# PERBAIKAN: Menggunakan nama variabel SPL (bukan SST)
plot_super <- ggplot(merged_data, aes(x = Date)) +
  geom_line(aes(y = scale(Smoothed), color = "Lamun (Smoothed)"), linewidth = 1.2) +
  geom_line(aes(y = scale(SPL), color = "SPL"), linewidth = 0.8, linetype = "dashed") +
  geom_line(aes(y = scale(CH), color = "Curah Hujan"), linewidth = 0.8, linetype = "dashed") +
  geom_line(aes(y = scale(Angin), color = "Kecepatan Angin"), linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = c(
    "Lamun (Smoothed)" = "forestgreen", "SPL" = "firebrick", 
    "Curah Hujan" = "steelblue", "Kecepatan Angin" = "darkorange"
  )) +
  scale_x_date(date_labels = "%b %Y", date_breaks = "4 months") +
  tema_utama +
  labs(
    title = "Super-Overlay 4 Variabel (Z-Score Standardized)",
    subtitle = "Standardisasi menyeimbangkan unit (\u00B0C, mm, m/s, %) untuk komparasi fluktuasi pada sumbu yang sama",
    x = "Periode", y = "Standardized Value (Z-Score)", color = "Parameter"
  ) +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold"))

ggsave(file.path(out_env_analysis, "05_SuperOverlay_4Variabel_ZScore.png"), plot_super, width = 10, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# PLOT C: ACF Plot (ggplot2)
# ------------------------------------------------------------------------------
cat("   -> Memproduksi ACF Plot (ggplot2)...\n")

acf_obj  <- acf(merged_data$Smoothed, lag.max = 6, plot = FALSE)
df_acf   <- data.frame(
  Lag = as.numeric(acf_obj$lag),
  ACF = as.numeric(acf_obj$acf)
)
ci_bound <- qnorm(0.975) / sqrt(n_obs)  # ±1.96/√n

p_acf <- ggplot(df_acf, aes(x = Lag, y = ACF)) +
  annotate("ribbon", x = c(-0.5, 6.5), ymin = -ci_bound, ymax = ci_bound,
           fill = "steelblue", alpha = 0.10) +
  geom_hline(yintercept =  ci_bound, linetype = "dashed", color = "steelblue", linewidth = 0.7) +
  geom_hline(yintercept = -ci_bound, linetype = "dashed", color = "steelblue", linewidth = 0.7) +
  geom_hline(yintercept = 0, color = "gray30", linewidth = 0.5) +
  geom_segment(aes(xend = Lag, y = 0, yend = ACF,
                   color = abs(ACF) > ci_bound), linewidth = 8, lineend = "butt") +
  geom_point(aes(color = abs(ACF) > ci_bound), size = 3) +
  geom_text(aes(label = sprintf("%.2f", ACF),
                vjust = ifelse(ACF >= 0, -0.8, 1.8)),
            size = 3.2, fontface = "bold") +
  geom_text(data = subset(df_acf, abs(ACF) > ci_bound & Lag > 0),
            aes(label = paste0("Lag ", Lag, "\n(sig.)")),
            vjust = ifelse(subset(df_acf, abs(ACF) > ci_bound & Lag > 0)$ACF >= 0, -2.2, 2.8),
            size = 2.8, color = "firebrick", fontface = "italic") +
  scale_color_manual(values = c("TRUE" = "midnightblue", "FALSE" = "gray60"),
                     labels = c("TRUE" = "Signifikan (|r| > CI)", "FALSE" = "Tidak Signifikan"),
                     name = NULL) +
  scale_x_continuous(breaks = 0:6) +
  scale_y_continuous(limits = c(-1.05, 1.05)) +
  tema_utama +
  labs(
    title    = "Autocorrelation Function (ACF) — Tutupan Lamun (Smoothed)",
    subtitle = sprintf(
      "Pita biru = batas kritis ±%.3f (α = 0.05, n = %d)  |  Lag signifikan mengindikasikan persistensi deret waktu",
      ci_bound, n_obs),
    x = "Lag (1 unit = 1 Periode Bimonthly / ~2 Bulan)",
    y = "Koefisien Autokorelasi (ACF)"
  ) +
  theme(legend.position = "bottom")

ggsave(file.path(out_env_analysis, "01_Prasyarat_ACF_Lamun_Enhanced.png"),
       p_acf, width = 9, height = 5, dpi = 300)

# ==============================================================================
# 3. [ENHANCED] SCATTER 6-PANEL (Bimonthly + Monthly)
# ==============================================================================
cat("3. Analisis Korelasi Sinkron — 6 Panel (Bi + Monthly)...\n")

buat_scatter <- function(data, x_var, x_label, col_pt, col_ln, title) {
  lm_mod <- lm(as.formula(paste("Smoothed ~", x_var)), data = data)
  ct     <- cor.test(data[[x_var]], data$Smoothed, method = "pearson")
  r2     <- summary(lm_mod)$r.squared
  sig    <- cek_sig(ct$p.value)
  
  lbl <- sprintf("Pearson r = %.3f\nR² = %.3f\np = %.4f %s\nn = %d",
                 ct$estimate, r2, ct$p.value, sig, nrow(data))
  
  lbl_color <- if (ct$p.value < 0.05) "darkgreen" else
    if (ct$p.value < 0.10) "darkorange" else col_ln
  
  ggplot(data, aes(x = .data[[x_var]], y = Smoothed)) +
    geom_point(color = col_pt, size = 2.5, alpha = 0.75) +
    geom_smooth(method = "lm", color = col_ln, fill = col_pt,
                alpha = 0.15, formula = y ~ x, linewidth = 1) +
    geom_rug(color = col_pt, alpha = 0.4, linewidth = 0.4) +
    annotate("label",
             x = max(data[[x_var]], na.rm = TRUE),
             y = max(data$Smoothed, na.rm = TRUE),
             label = lbl, hjust = 1, vjust = 1,
             fontface = "bold", size = 3.2,
             color = lbl_color,
             fill  = "white", alpha = 0.88) +
    tema_standar + 
    labs(title = title, x = x_label, y = "Tutupan Lamun (Smoothed %)")
}

p_ch_bi   <- buat_scatter(merged_data, "CH",    "CH Bimonthly (mm)",   "steelblue",  "midnightblue", "A. Lamun vs CH (Bi)")
p_ch_mo   <- buat_scatter(merged_data, "CH_mo",    "CH Bulanan (mm)",  "steelblue",  "midnightblue", "B. Lamun vs CH (Mo)")
p_spl_bi  <- buat_scatter(merged_data, "SPL",   "SPL Bimonthly (°C)",  "firebrick",  "darkred",      "C. Lamun vs SPL (Bi)")
p_spl_mo  <- buat_scatter(merged_data, "SPL_mo",   "SPL Bulanan (°C)", "firebrick",  "darkred",      "D. Lamun vs SPL (Mo)")
p_wnd_bi  <- buat_scatter(merged_data, "Angin", "Angin Bimonthly (m/s)","darkorange","saddlebrown",  "E. Lamun vs Angin (Bi)")
p_wnd_mo  <- buat_scatter(merged_data, "Angin_mo", "Angin Bulanan (m/s)","darkorange","saddlebrown", "F. Lamun vs Angin (Mo)")

plot_cor_6panel <- grid.arrange(
  p_ch_bi, p_ch_mo,
  p_spl_bi, p_spl_mo,
  p_wnd_bi, p_wnd_mo,
  ncol = 2,
  top = textGrob(
    "Korelasi Sinkron (Lag-0) dan Regresi Linear (Bi & Mo)",
    gp = gpar(fontsize = 13, fontface = "bold", col = "midnightblue")),
  bottom = textGrob(
    "Catatan: Hasil tidak signifikan (ns) memperkuat justifikasi diperlukannya Analisis Lag (Jeda Waktu).",
    gp = gpar(fontsize = 9, col = "gray30", fontface = "italic"))
)

ggsave(file.path(out_env_analysis, "02_Korelasi_Sinkron_Lag0_6Panel.png"),
       plot_cor_6panel, width = 12, height = 14, dpi = 300)

# ==============================================================================
# 4. [ENHANCED] CROSS-CORRELATION — 3 Zona, Anotasi n, Bimonthly + Monthly
# ==============================================================================
cat("4. Analisis Cross-Correlation (Lag Positif)...\n")

run_lag <- function(data, env_var, label, resolusi, max_lag = 3) {
  do.call(rbind, lapply(0:max_lag, function(lag) {
    x  <- data[[env_var]]
    y  <- lead(data$Smoothed, n = lag)
    ok <- complete.cases(x, y)
    if (sum(ok) > 5) {
      ct <- cor.test(x[ok], y[ok], method = "pearson")
      data.frame(Variabel  = label,
                 Resolusi  = resolusi,
                 Lag       = lag,
                 r         = round(ct$estimate, 4),
                 p_value   = ct$p.value,
                 n         = sum(ok))
    } else {
      data.frame(Variabel = label, Resolusi = resolusi,
                 Lag = lag, r = NA, p_value = NA, n = sum(ok))
    }
  }))
}

df_lag <- bind_rows(
  # Bimonthly
  run_lag(merged_data, "SPL",   "SPL",   "Resolusi Bimonthly"),
  run_lag(merged_data, "CH",    "CH",    "Resolusi Bimonthly"),
  run_lag(merged_data, "Angin", "Angin", "Resolusi Bimonthly"),
  # Monthly
  run_lag(merged_data, "SPL_mo",   "SPL",   "Resolusi Bulanan"),
  run_lag(merged_data, "CH_mo",    "CH",    "Resolusi Bulanan"),
  run_lag(merged_data, "Angin_mo", "Angin", "Resolusi Bulanan")
) %>%
  mutate(
    Status = case_when(
      is.na(p_value)          ~ "N/A",
      p_value < 0.05          ~ "Signifikan (p < 0.05)",
      p_value < 0.10          ~ "Marginal (0.05 ≤ p < 0.10)",
      TRUE                    ~ "Tidak Signifikan (p ≥ 0.10)"
    ),
    label_bar = sprintf("%.2f%s", r, cek_sig(p_value)),
    label_n   = paste0("n=", n),
    Variabel  = factor(Variabel, levels = c("Angin", "CH", "SPL")),
    Resolusi  = factor(Resolusi, levels = c("Resolusi Bimonthly", "Resolusi Bulanan"))
  )

df_peak <- df_lag %>%
  filter(!is.na(r)) %>%
  group_by(Variabel, Resolusi) %>%
  slice_max(abs(r), n = 1) %>%
  ungroup()

p_lag_enhanced <- ggplot(df_lag %>% filter(!is.na(r)),
                         aes(x = factor(Lag), y = r, fill = Status)) +
  geom_col(color = "white", width = 0.72) +
  geom_hline(yintercept =  0,      color = "gray30",  linewidth = 0.6) +
  geom_hline(yintercept =  r_crit, color = "red3",    linewidth = 0.9, linetype = "dashed") +
  geom_hline(yintercept = -r_crit, color = "red3",    linewidth = 0.9, linetype = "dashed") +
  
  geom_text(aes(label = label_bar,
                vjust = ifelse(r >= 0, -0.4, 1.4)),
            size = 3.2, fontface = "bold", color = "gray15") +
  
  geom_text(aes(label = label_n,
                y = ifelse(r >= 0, r / 2, r / 2)),
            size = 2.5, color = "white", fontface = "italic") +
  
  geom_point(data = df_peak,
             aes(x = factor(Lag), y = r + ifelse(r >= 0, 0.04, -0.04)),
             shape = 25, size = 2.5, fill = "gold", color = "gray30",
             inherit.aes = FALSE) +
  
  scale_fill_manual(values = c(
    "Signifikan (p < 0.05)"           = "#2166ac",
    "Marginal (0.05 ≤ p < 0.10)"      = "#f4a582",
    "Tidak Signifikan (p ≥ 0.10)"     = "gray75",
    "N/A"                             = "gray90"
  )) +
  scale_x_discrete(labels = c("0\n(Sinkron)", "+1", "+2", "+3\n(Iklim\nMendahului)")) +
  
  facet_grid(Variabel ~ Resolusi) +
  
  tema_utama +
  labs(
    title    = "Cross-Correlation: Pengaruh Parameter Lingkungan Terhadap Tutupan Lamun",
    subtitle = sprintf(
      "Garis merah putus-putus = batas kritis r (±%.3f) pada α = 0.05  |  ▼ = lag dengan |r| maksimum per panel",
      r_crit),
    x    = "Lag Waktu (1 unit Lag = 1 Periode Bimonthly / 2 Bulan)",
    y    = "Koefisien Korelasi (Pearson r)",
    fill = "Signifikansi (p-value)"
  ) +
  theme(legend.position = "bottom",
        legend.key.size = unit(0.5, "cm"))

ggsave(file.path(out_env_analysis, "03_CrossCorrelation_LagPositif_6Panel.png"),
       p_lag_enhanced, width = 11, height = 10, dpi = 300)

# ==============================================================================
# 5. [ENHANCED] LAPORAN TXT — Termasuk Marginal & Semua Lag
# ==============================================================================
cat("5. Menulis Laporan TXT Terpadu...\n")
report_file <- file.path(out_env_analysis, "LAPORAN_KAUSALITAS_LINGKUNGAN.txt")
sink(report_file)

cat("======================================================================\n")
cat(" LAPORAN STATISTIK: ANALISIS KORELASI & CROSS-CORRELATION\n")
cat("======================================================================\n\n")
cat(sprintf("[INFO DATA]\n"))
cat("----------------------------------------------------------------------\n")
cat(sprintf(" Jumlah Observasi Bimonthly (n) : %d\n", n_obs))
cat(sprintf(" Batas Kritis Korelasi (r)      : ±%.4f (alpha = 0.05)\n", r_crit))
cat("----------------------------------------------------------------------\n\n")

cat("[A] KORELASI SINKRON (LAG-0)\n")
cat("----------------------------------------------------------------------\n")
for(res_lbl in c("Resolusi Bimonthly", "Resolusi Bulanan")) {
  sub <- df_lag %>% filter(Resolusi == res_lbl, Lag == 0)
  for(i in 1:nrow(sub)) {
    cat(sprintf(" Variabel : %s %s\n", sub$Variabel[i],
                ifelse(res_lbl == "Resolusi Bimonthly", "Bimonthly", "Bulanan")))
    cat(sprintf(" Lag      : 0\n"))
    cat(sprintf(" r        : %+.4f\n", sub$r[i]))
    cat(sprintf(" p-value  : %.4f\n",  sub$p_value[i]))
    cat(sprintf(" n        : %d\n",    sub$n[i]))
    cat("----------------------------------------------------------------------\n")
  }
}

cat("\n[B] CROSS-CORRELATION (SEMUA LAG POSITIF)\n")
for(res_lbl in c("Resolusi Bimonthly", "Resolusi Bulanan")) {
  for(var_lbl in c("SPL", "CH", "Angin")) {
    cat("----------------------------------------------------------------------\n")
    cat(sprintf(" Variabel : %s %s\n", var_lbl,
                ifelse(res_lbl == "Resolusi Bimonthly", "Bimonthly", "Bulanan")))
    cat("----------------------------------------------------------------------\n")
    sub <- df_lag %>% filter(Resolusi == res_lbl, Variabel == var_lbl)
    for(i in 1:nrow(sub)) {
      cat(sprintf(" Lag      : +%d\n", sub$Lag[i]))
      cat(sprintf(" r        : %+.4f\n", sub$r[i]))
      cat(sprintf(" p-value  : %.4f\n",  sub$p_value[i]))
      cat(sprintf(" n        : %d\n",    sub$n[i]))
      cat("----------------------------------------------------------------------\n")
    }
  }
}

cat("\n[C] RINGKASAN NILAI EKSTREM (BERDASARKAN |r| MAKSIMUM)\n")
cat("----------------------------------------------------------------------\n")
df_peak_report <- df_lag %>%
  filter(!is.na(r)) %>%
  group_by(Variabel, Resolusi) %>%
  slice_max(abs(r), n = 1) %>%
  ungroup() %>%
  arrange(Variabel, Resolusi)

for(i in 1:nrow(df_peak_report)) {
  cat(sprintf(" Variabel : %s (%s)\n",
              df_peak_report$Variabel[i], df_peak_report$Resolusi[i]))
  cat(sprintf(" Lag      : +%d\n",         df_peak_report$Lag[i]))
  cat(sprintf(" r        : %+.4f\n",       df_peak_report$r[i]))
  cat(sprintf(" p-value  : %.4f (%s)\n",   df_peak_report$p_value[i],
              df_peak_report$Status[i]))
  cat("----------------------------------------------------------------------\n")
}

cat("\n======================================================================\n")
sink()

cat("\n========================================================\n")
cat(" SCRIPT G SELESAI. Semua output & Visual tersimpan di:\n")
cat(" ->", out_env_analysis, "\n")
cat("========================================================\n")