
# ---- persiapan-data-deseq2 ----
# Mengambil matriks cacah ASV
cts <- as(
  otu_table(ps_clean),
  "matrix"
)

# Memastikan ASV sebagai baris
if (!taxa_are_rows(ps_clean)) {
  cts <- t(cts)
}

# Validasi data cacah
stopifnot(
  ncol(cts) == 24,
  nrow(cts) > 0,
  all(is.finite(cts)),
  all(cts >= 0),
  all(cts == floor(cts)),
  all(rowSums(cts) > 0),
  all(colSums(cts) > 0),
  !anyDuplicated(rownames(cts)),
  !anyDuplicated(colnames(cts))
)

# Contoh ASV Count Table
knitr::kable(
  head(cts[, 1:6]),
  caption = "Contoh ASV Count Table"
)

# Pemeriksaan karakteristik data cacah
jumlah_nol <- sum(cts == 0)
persentase_nol <- mean(cts == 0) * 100

ringkasan_count <- data.frame(
  Parameter = c(
    "Jumlah ASV",
    "Jumlah sampel",
    "Total reads",
    "Missing value",
    "Nilai negatif",
    "Jumlah nilai nol",
    "Persentase nilai nol (%)"
  ),
  Nilai = c(
    nrow(cts),
    ncol(cts),
    sum(cts),
    sum(is.na(cts)),
    sum(cts < 0),
    jumlah_nol,
    round(persentase_nol, 2)
  )
)

knitr::kable(
  ringkasan_count,
  format.args = list(
    big.mark = ".",
    scientific = FALSE
  ),
  caption = "Karakteristik Data Cacah ASV"
)

# ---- pemeriksaan-overdispersion ----
# Menghitung mean dan variance
mean_variance <- data.frame(
  ASV = rownames(cts),
  Mean = rowMeans(cts),
  Variance = apply(cts, 1, var)
)

# Rasio variance terhadap mean
mean_variance$Rasio <- with(
  mean_variance,
  Variance / Mean
)

# Pemeriksaan overdispersion
mean_variance$Overdispersion <- ifelse(
  mean_variance$Variance >
    mean_variance$Mean,
  "Ya",
  "Tidak"
)

# Jumlah ASV dengan variance > mean
jumlah_overdispersion <- sum(
  mean_variance$Overdispersion == "Ya"
)

pct_overdispersion <- 100 *
  jumlah_overdispersion /
  nrow(mean_variance)

median_rasio_mv <- median(
  mean_variance$Rasio
)

# Ringkasan pemeriksaan
ringkasan_overdispersion <- data.frame(
  Parameter = c(
    "Jumlah ASV",
    "ASV dengan variance > mean",
    "ASV dengan variance <= mean",
    "Persentase variance > mean (%)",
    "Median rasio variance terhadap mean"
  ),
  Nilai = c(
    nrow(mean_variance),
    jumlah_overdispersion,
    nrow(mean_variance) -
      jumlah_overdispersion,
    round(pct_overdispersion, 2),
    round(median_rasio_mv, 3)
  )
)

knitr::kable(
  ringkasan_overdispersion,
  caption = "Pemeriksaan Mean dan Variance Data Cacah"
)

# ---- visualisasi-mean-variance ----
# Visualisasi mean dan variance
grafik_mv <- mean_variance %>%
  dplyr::filter(
    Mean > 0,
    Variance > 0
  ) %>%
  ggplot(
    aes(
      x = Mean,
      y = Variance,
      color = Overdispersion
    )
  ) +
  geom_point(
    alpha = 0.6,
    size = 1.5
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(
    values = c(
      "Ya" = "#D7191C",
      "Tidak" = "#2C7BB6"
    )
  ) +
  labs(
    title = "Hubungan Mean dan Variance",
    subtitle = "Garis putus-putus menunjukkan variance = mean",
    x = "Mean Count",
    y = "Variance Count",
    color = "Variance > Mean"
  ) +
  theme_minimal(base_size = 12)

print(grafik_mv)

ggsave(
  file.path(dir_fig, "Mean_Variance.png"),
  grafik_mv,
  width = 8,
  height = 5,
  dpi = 300
)

# ---- prefiltering-deseq2 ----
# Kriteria prefiltering
MIN_COUNT <- 10
MIN_SAMPLE <- 6

# Seleksi ASV
keep <- rowSums(
  cts >= MIN_COUNT
) >= MIN_SAMPLE

# ASV Count Table hasil prefiltering
cts_f <- cts[
  keep,
  ,
  drop = FALSE
]

# Validasi hasil filtering
stopifnot(
  nrow(cts_f) > 0,
  ncol(cts_f) == ncol(cts),
  identical(
    colnames(cts_f),
    colnames(cts)
  ),
  all(is.finite(cts_f)),
  all(cts_f >= 0),
  all(cts_f == floor(cts_f)),
  all(colSums(cts_f) > 0)
)

# Menyeragamkan tipe data
storage.mode(cts_f) <- "integer"

# Jumlah ASV sebelum dan setelah filtering
asv_sebelum_prefilter <- nrow(cts)
asv_setelah_prefilter <- nrow(cts_f)

asv_dibuang_prefilter <-
  asv_sebelum_prefilter -
  asv_setelah_prefilter

# Persentase ASV dipertahankan
pct_asv_prefilter <- 100 *
  nrow(cts_f) / nrow(cts)

# Persentase reads dipertahankan
pct_reads_prefilter <- 100 *
  sum(cts_f) / sum(cts)

# Ringkasan hasil prefiltering
ringkasan_filter <- data.frame(
  Tahap = c(
    "Sebelum prefiltering",
    "Setelah prefiltering"
  ),
  Jumlah_ASV = c(
    nrow(cts),
    nrow(cts_f)
  ),
  Jumlah_Reads = c(
    sum(cts),
    sum(cts_f)
  )
)

knitr::kable(
  ringkasan_filter,
  format.args = list(
    big.mark = ".",
    scientific = FALSE
  ),
  caption = "Ringkasan Prefiltering DESeq2"
)

# ---- desain-deseq2 ----
# Mengambil metadata
coldata <- as(
  sample_data(ps_clean),
  "data.frame"
)

# Memeriksa kesesuaian identitas sampel
stopifnot(
  !anyDuplicated(rownames(coldata)),
  setequal(
    colnames(cts_f),
    rownames(coldata)
  )
)

# Menyesuaikan urutan sampel
coldata <- coldata[
  colnames(cts_f),
  ,
  drop = FALSE
]

# Menentukan kondisi referensi
coldata$Fire <- factor(
  coldata$Fire,
  levels = c("Control", "Burned")
)

# Menentukan kedalaman referensi
coldata$Depth <- factor(
  coldata$Depth,
  levels = c(
    "0_5",
    "35_40",
    "95_100"
  )
)

# Validasi metadata
stopifnot(
  identical(
    colnames(cts_f),
    rownames(coldata)
  ),
  !anyNA(coldata$Fire),
  !anyNA(coldata$Depth)
)

# Distribusi sampel
tab_deseq <- table(
  coldata$Fire,
  coldata$Depth
)

knitr::kable(
  addmargins(tab_deseq),
  caption = "Distribusi Sampel dalam Desain DESeq2"
)

# Matriks desain
X <- model.matrix(
  ~ Depth + Fire,
  data = coldata
)

# Memeriksa kelayakan model
stopifnot(
  qr(X)$rank == ncol(X),
  nrow(X) > ncol(X)
)

# Membentuk objek DESeqDataSet
dds <- DESeqDataSetFromMatrix(
  countData = cts_f,
  colData = coldata,
  design = ~ Depth + Fire
)

dds

# ---- pemodelan-deseq2 ----
# Pemodelan DESeq2
dds <- tryCatch(
  DESeq(
    dds,
    test = "Wald",
    sfType = "poscounts"
  ),
  error = function(e) {

    # Mengulang hanya jika berkaitan
    # dengan estimasi tren dispersi
    if (!grepl(
      "dispersion|curve fit",
      conditionMessage(e),
      ignore.case = TRUE
    )) {
      stop(e)
    }

    message(
      "Menggunakan fitType = local: ",
      conditionMessage(e)
    )

    DESeq(
      dds,
      test = "Wald",
      sfType = "poscounts",
      fitType = "local"
    )
  }
)

# Nama koefisien model
resultsNames(dds)

# Validasi koefisien kondisi kebakaran
stopifnot(
  "Fire_Burned_vs_Control" %in%
    resultsNames(dds)
)

# Menyimpan objek model
saveRDS(
  dds,
  file.path(dir_out, "dds_fitted.rds")
)

# ---- normalisasi-size-factor ----
# Faktor normalisasi
sf <- sizeFactors(dds)

# Validasi size factor
stopifnot(
  length(sf) == ncol(dds),
  all(is.finite(sf)),
  all(sf > 0)
)

# Tabel faktor normalisasi
tabel_sf <- data.frame(
  Run = colnames(dds),
  Sample = coldata$Sample,
  Fire = coldata$Fire,
  Depth = coldata$Depth,
  Size_Factor = sf
)

knitr::kable(
  tabel_sf,
  digits = 4,
  row.names = FALSE,
  caption = "Normalisasi Size Factor"
)

# Contoh count setelah normalisasi
knitr::kable(
  head(
    counts(
      dds,
      normalized = TRUE
    )[, 1:6]
  ),
  digits = 3,
  caption = "Contoh Count Setelah Normalisasi"
)

# Menyimpan faktor normalisasi
write.csv(
  tabel_sf,
  file.path(
    dir_out,
    "DESeq2_size_factors.csv"
  ),
  row.names = FALSE
)

# ---- estimasi-dispersi ----
# Visualisasi estimasi dispersi
plotDispEsts(dds)

# Menyimpan grafik dispersi
png(
  filename = file.path(
    dir_fig,
    "DESeq2_Dispersion.png"
  ),
  width = 2400,
  height = 1500,
  res = 300
)

plotDispEsts(dds)

dev.off()

# Mengambil estimasi dispersi
disp_asv <- dispersions(dds)

# Dispersi yang dapat diestimasi
disp_valid <- disp_asv[
  is.finite(disp_asv) &
    disp_asv > 0
]

stopifnot(
  length(disp_valid) > 0
)

# ---- pengujian-wald-fdr ----
# Ambang signifikansi
PADJ_CUTOFF <- 0.05
LFC_CUTOFF <- 1

# Hasil Wald Test dan koreksi FDR
res <- results(
  dds,
  contrast = c(
    "Fire",
    "Burned",
    "Control"
  ),
  alpha = PADJ_CUTOFF,
  pAdjustMethod = "BH"
)

# Mengubah hasil menjadi data frame
res_df <- as.data.frame(res)

# Identitas ASV
res_df$ASV <- rownames(res_df)

# Validasi hasil
stopifnot(
  nrow(res_df) == nrow(dds),
  !anyDuplicated(res_df$ASV),
  all(
    res_df$padj[
      !is.na(res_df$padj)
    ] >= 0
  ),
  all(
    res_df$padj[
      !is.na(res_df$padj)
    ] <= 1
  )
)

# Ringkasan hasil DESeq2
summary(res)

# ---- penggabungan-deseq2-taksonomi ----
# Kolom taksonomi yang digunakan
kolom_tax <- c(
  "ASV",
  "Label",
  "Nama",
  "Key",
  "Rank",
  "RankNo",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus"
)

# Validasi identitas taksonomi
stopifnot(
  all(kolom_tax %in% names(tax_all)),
  !anyDuplicated(tax_all$ASV),
  all(res_df$ASV %in% tax_all$ASV)
)

# Penggabungan hasil DESeq2 dan taksonomi
res_df <- dplyr::left_join(
  res_df,
  tax_all[, kolom_tax],
  by = "ASV"
)

# Validasi hasil penggabungan
stopifnot(
  nrow(res_df) == nrow(dds),
  !anyDuplicated(res_df$ASV),
  !anyNA(res_df$Label)
)

# Contoh hasil pengujian
knitr::kable(
  head(
    res_df %>%
      dplyr::arrange(padj) %>%
      dplyr::select(
        ASV,
        Nama,
        baseMean,
        log2FoldChange,
        lfcSE,
        stat,
        pvalue,
        padj
      ),
    10
  ),
  digits = 5,
  row.names = FALSE,
  caption = "Hasil Wald Test, FDR, dan Identifikasi Taksonomi"
)

# Jumlah ASV dengan adjusted p-value
jumlah_asv_dievaluasi <- sum(
  is.finite(res_df$padj) &
    is.finite(res_df$log2FoldChange)
)

jumlah_asv_tidak_dievaluasi <-
  nrow(res_df) -
  jumlah_asv_dievaluasi

# Jumlah ASV signifikan secara statistik
jumlah_signifikan_statistik <- sum(
  is.finite(res_df$padj) &
    is.finite(res_df$log2FoldChange) &
    res_df$padj < PADJ_CUTOFF
)

# ---- klasifikasi-asv-diferensial ----
# Status ASV yang memenuhi kriteria
STATUS_SIG <- c(
  "Naik di Burned",
  "Turun di Burned"
)

# Klasifikasi hasil DESeq2
res_df$Status <- dplyr::case_when(

  !is.finite(res_df$padj) |
    !is.finite(res_df$log2FoldChange) ~
    "Tidak dievaluasi",

  res_df$padj < PADJ_CUTOFF &
    res_df$log2FoldChange >= LFC_CUTOFF ~
    "Naik di Burned",

  res_df$padj < PADJ_CUTOFF &
    res_df$log2FoldChange <= -LFC_CUTOFF ~
    "Turun di Burned",

  TRUE ~ "NS"
)

# Ringkasan klasifikasi
status_levels <- c(
  "Naik di Burned",
  "Turun di Burned",
  "NS",
  "Tidak dievaluasi"
)

ringkasan_deseq <- as.data.frame(
  table(
    factor(
      res_df$Status,
      levels = status_levels
    )
  )
)

colnames(ringkasan_deseq) <- c(
  "Status",
  "Jumlah_ASV"
)

# Persentase setiap kategori
ringkasan_deseq$Persentase <- round(
  100 * ringkasan_deseq$Jumlah_ASV /
    nrow(res_df),
  2
)

knitr::kable(
  ringkasan_deseq,
  caption = "Ringkasan Klasifikasi Hasil DESeq2"
)

# Memilih ASV yang memenuhi kriteria
hasil_ASV_signifikan <- res_df %>%
  dplyr::filter(
    Status %in% STATUS_SIG
  ) %>%
  dplyr::arrange(padj)

# Jumlah ASV setiap kategori
jumlah_naik <- sum(
  res_df$Status == "Naik di Burned"
)

jumlah_turun <- sum(
  res_df$Status == "Turun di Burned"
)

jumlah_ns <- sum(
  res_df$Status == "NS"
)

jumlah_tidak_dievaluasi <- sum(
  res_df$Status == "Tidak dievaluasi"
)

jumlah_signifikan <- nrow(
  hasil_ASV_signifikan
)

# Signifikan statistik tetapi efek < 1
jumlah_efek_kecil <- sum(
  is.finite(res_df$padj) &
    is.finite(res_df$log2FoldChange) &
    res_df$padj < PADJ_CUTOFF &
    abs(res_df$log2FoldChange) <
      LFC_CUTOFF
)

# Validasi klasifikasi
stopifnot(
  sum(ringkasan_deseq$Jumlah_ASV) ==
    nrow(res_df),
  jumlah_signifikan ==
    jumlah_naik + jumlah_turun,
  jumlah_signifikan_statistik ==
    jumlah_signifikan + jumlah_efek_kecil
)

# ---- top20-asv-diferensial ----
# Memilih maksimal 20 ASV teratas
top20_ASV <- hasil_ASV_signifikan %>%
  dplyr::select(
    ASV,
    Label,
    Phylum,
    baseMean,
    log2FoldChange,
    padj,
    Status
  ) %>%
  head(20)

# Menampilkan hasil
if (nrow(top20_ASV) > 0) {

  knitr::kable(
    top20_ASV,
    digits = 5,
    row.names = FALSE,
    caption = "ASV Diferensial Teratas Berdasarkan Adjusted P-Value"
  )

} else {

  cat(
    "Tidak terdapat ASV yang memenuhi",
    "kriteria kelimpahan diferensial."
  )

}

# Menyimpan seluruh hasil DESeq2
write.csv(
  res_df,
  file.path(
    dir_out,
    "DESeq2_results_Burned_vs_Control.csv"
  ),
  row.names = FALSE
)

# Menyimpan ASV diferensial
write.csv(
  hasil_ASV_signifikan,
  file.path(
    dir_out,
    "DESeq2_ASV_signifikan.csv"
  ),
  row.names = FALSE
)

# Menyimpan ASV diferensial teratas
write.csv(
  top20_ASV,
  file.path(
    dir_out,
    "DESeq2_top20_ASV.csv"
  ),
  row.names = FALSE
)

# Menyimpan ringkasan klasifikasi
write.csv(
  ringkasan_deseq,
  file.path(
    dir_out,
    "DESeq2_summary.csv"
  ),
  row.names = FALSE
)

# ---- transformasi-vst ----
# Transformasi VST
vsd <- varianceStabilizingTransformation(
  dds,
  blind = TRUE
)

# Matriks hasil transformasi
vst_mat <- assay(vsd)

# Validasi hasil transformasi
stopifnot(
  nrow(vst_mat) == nrow(dds),
  ncol(vst_mat) == ncol(dds),
  identical(
    rownames(vst_mat),
    rownames(dds)
  ),
  identical(
    colnames(vst_mat),
    colnames(dds)
  ),
  all(is.finite(vst_mat))
)

# Ringkasan matriks VST
ringkasan_vst <- data.frame(
  Parameter = c(
    "Jumlah ASV",
    "Jumlah sampel",
    "Nilai minimum VST",
    "Nilai maksimum VST"
  ),
  Nilai = c(
    nrow(vst_mat),
    ncol(vst_mat),
    round(min(vst_mat), 3),
    round(max(vst_mat), 3)
  )
)

knitr::kable(
  ringkasan_vst,
  caption = "Ringkasan Hasil Transformasi VST"
)

# Menyimpan matriks VST
saveRDS(
  vst_mat,
  file.path(dir_out, "vst_matrix.rds")
)

# ---- analisis-pca ----
# Varians setiap ASV
rv <- apply(
  vst_mat,
  1,
  var
)

# Memilih ASV dengan varians positif
valid_rv <- which(
  is.finite(rv) & rv > 0
)

stopifnot(
  length(valid_rv) >= 2
)

# Seleksi maksimal 500 ASV
sel <- valid_rv[
  order(
    rv[valid_rv],
    decreasing = TRUE
  )
]

sel <- head(sel, 500)

# Analisis PCA
pca <- prcomp(
  t(vst_mat[sel, , drop = FALSE]),
  center = TRUE,
  scale. = FALSE
)

# Persentase varians yang dijelaskan
pct <- round(
  100 * pca$sdev^2 /
    sum(pca$sdev^2),
  1
)

# Validasi hasil PCA
stopifnot(
  ncol(pca$x) >= 2,
  all(is.finite(pct)),
  all(
    rownames(pca$x) %in%
      rownames(coldata)
  )
)

# Menyusun data PCA
pca_df <- data.frame(
  pca$x[
    ,
    seq_len(min(3, ncol(pca$x))),
    drop = FALSE
  ],
  coldata[
    rownames(pca$x),
    c("Fire", "Depth", "Sample"),
    drop = FALSE
  ]
)

# Jumlah ASV yang digunakan
jumlah_asv_pca <- length(sel)

# Varians kumulatif PC1 dan PC2
pct_pc12 <- round(
  100 * sum(pca$sdev[1:2]^2) /
    sum(pca$sdev^2),
  1
)

# Ringkasan PCA
ringkasan_pca <- data.frame(
  Komponen = c(
    "PC1",
    "PC2",
    "Kumulatif PC1 dan PC2"
  ),
  Varians_pct = c(
    pct[1],
    pct[2],
    pct_pc12
  )
)

knitr::kable(
  ringkasan_pca,
  caption = "Persentase Varians Komponen Utama"
)

# ---- visualisasi-pca ----
# Visualisasi PCA
p_pca <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = Fire,
    shape = Depth
  )
) +
  geom_point(
    size = 4,
    alpha = 0.9
  ) +
  scale_color_manual(
    values = c(
      Control = "#2C7BB6",
      Burned = "#D7191C"
    )
  ) +
  scale_shape_manual(
    values = c(
      "0_5" = 16,
      "35_40" = 17,
      "95_100" = 15
    ),
    labels = c(
      "0–5 cm",
      "35–40 cm",
      "95–100 cm"
    )
  ) +
  labs(
    title = "PCA Komunitas Mikrobioma Tanah Gambut",
    subtitle = paste(
      jumlah_asv_pca,
      "ASV dengan varians terbesar"
    ),
    x = paste0(
      "PC1 (", pct[1], "%)"
    ),
    y = paste0(
      "PC2 (", pct[2], "%)"
    ),
    color = "Kondisi",
    shape = "Kedalaman"
  ) +
  theme_bw(base_size = 13)

print(p_pca)

# Menyimpan grafik
ggsave(
  file.path(dir_fig, "PCA_plot.png"),
  p_pca,
  width = 8,
  height = 6,
  dpi = 300
)

# ---- persiapan-volcano-plot ----
# Menggunakan ambang dari Bab 6
stopifnot(
  PADJ_CUTOFF > 0,
  PADJ_CUTOFF < 1,
  LFC_CUTOFF > 0
)

# Menyiapkan data Volcano Plot
vol <- res_df %>%
  dplyr::filter(
    is.finite(padj),
    is.finite(log2FoldChange)
  ) %>%
  dplyr::mutate(
    neg_log10_padj = -log10(
      pmax(
        padj,
        .Machine$double.xmin
      )
    )
  )

# Memilih maksimal 12 label ASV
top_lab <- vol %>%
  dplyr::filter(
    Status %in% STATUS_SIG
  ) %>%
  dplyr::arrange(padj) %>%
  head(12)

# Jumlah ASV yang divisualisasikan
jumlah_asv_volcano <- nrow(vol)

jumlah_naik_vol <- sum(
  vol$Status == "Naik di Burned"
)

jumlah_turun_vol <- sum(
  vol$Status == "Turun di Burned"
)

jumlah_ns_vol <- sum(
  vol$Status == "NS"
)

jumlah_diferensial_vol <-
  jumlah_naik_vol + jumlah_turun_vol

# Validasi klasifikasi
stopifnot(
  jumlah_asv_volcano > 0,
  jumlah_asv_volcano ==
    jumlah_naik_vol +
    jumlah_turun_vol +
    jumlah_ns_vol
)

# ---- visualisasi-volcano-plot ----
# Membuat Volcano Plot
p_vol <- ggplot(
  vol,
  aes(
    x = log2FoldChange,
    y = neg_log10_padj,
    color = Status
  )
) +
  geom_point(
    alpha = 0.7,
    size = 2
  ) +
  geom_hline(
    yintercept = -log10(PADJ_CUTOFF),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = c(
      -LFC_CUTOFF,
      LFC_CUTOFF
    ),
    linetype = "dashed"
  ) +
  scale_color_manual(
    values = c(
      "Naik di Burned" = "#D7191C",
      "Turun di Burned" = "#2C7BB6",
      "NS" = "grey70"
    ),
    breaks = c(
      "Naik di Burned",
      "Turun di Burned",
      "NS"
    ),
    labels = c(
      "Naik di Burned",
      "Turun di Burned",
      "Tidak memenuhi kriteria"
    )
  ) +
  labs(
    title = "Volcano Plot",
    subtitle = "Burned vs Control dengan penyesuaian kedalaman",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-Value",
    color = "Status"
  ) +
  theme_bw(base_size = 13)

# Menambahkan label ASV teratas
if (nrow(top_lab) > 0) {

  p_vol <- p_vol +
    ggrepel::geom_text_repel(
      data = top_lab,
      aes(label = Label),
      size = 3,
      max.overlaps = Inf,
      show.legend = FALSE,
      seed = 123
    )

}

print(p_vol)

# Menyimpan grafik
ggsave(
  file.path(
    dir_fig,
    "Volcano_plot.png"
  ),
  p_vol,
  width = 9,
  height = 7,
  dpi = 300
)

# ---- persiapan-clustered-heatmap ----
# Memilih maksimal 30 ASV diferensial
top_ids <- res_df %>%
  dplyr::filter(
    Status %in% STATUS_SIG
  ) %>%
  dplyr::arrange(padj) %>%
  head(30) %>%
  dplyr::pull(ASV)

# Memastikan data berbentuk matriks
vst_mat <- as.matrix(vst_mat)

# Validasi identitas ASV
stopifnot(
  all(
    top_ids %in%
      rownames(vst_mat)
  )
)

# Membentuk matriks heatmap
mat_heatmap <- vst_mat[
  top_ids,
  ,
  drop = FALSE
]

# Menghapus ASV tanpa variasi
if (nrow(mat_heatmap) > 0) {

  sd_asv <- apply(
    mat_heatmap,
    1,
    sd
  )

  mat_heatmap <- mat_heatmap[
    is.finite(sd_asv) & sd_asv > 0,
    ,
    drop = FALSE
  ]

}

# Validasi identitas sampel
stopifnot(
  all(
    colnames(mat_heatmap) %in%
      rownames(coldata)
  )
)

# Membuat anotasi sampel
ann_col <- as.data.frame(
  coldata[
    colnames(mat_heatmap),
    c("Fire", "Depth"),
    drop = FALSE
  ]
)

# Warna anotasi
ann_colors <- list(
  Fire = c(
    Control = "#2C7BB6",
    Burned = "#D7191C"
  ),
  Depth = c(
    "0_5" = "#66C2A5",
    "35_40" = "#FC8D62",
    "95_100" = "#8DA0CB"
  )
)

# Label taksonomi ASV
label_heatmap <- res_df$Label[
  match(
    rownames(mat_heatmap),
    res_df$ASV
  )
]

# Jumlah ASV yang ditampilkan
jumlah_asv_heatmap <- nrow(
  mat_heatmap
)

# ---- visualisasi-clustered-heatmap ----
# Membuat Clustered Heatmap
if (nrow(mat_heatmap) > 0) {

  heatmap_plot <- pheatmap::pheatmap(
    mat_heatmap,
    scale = "row",
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    labels_row = label_heatmap,

    # Hierarchical clustering
    cluster_rows = nrow(mat_heatmap) >= 2,
    cluster_cols = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "ward.D2",

    # Pengaturan visualisasi
    color = colorRampPalette(
      c(
        "navy",
        "white",
        "firebrick3"
      )
    )(100),
    fontsize_row = 8,
    fontsize_col = 8,
    angle_col = 90,
    border_color = "grey60",
    main = "Clustered Heatmap: Burned vs Control",
    silent = TRUE
  )

  # Menampilkan grafik
  grid::grid.newpage()

  grid::grid.draw(
    heatmap_plot$gtable
  )

  # Menyimpan grafik
  ggsave(
    file.path(
      dir_fig,
      "Heatmap_signifikan.png"
    ),
    plot = heatmap_plot$gtable,
    width = 12,
    height = 10,
    dpi = 300
  )

} else {

  cat(
    "Tidak terdapat ASV diferensial",
    "yang dapat ditampilkan pada heatmap."
  )

}

# ---- penyimpanan-hasil-analisis-inti ----
# Informasi analisis
info_analisis <- list(
  bioproject = bioproject,
  err_scale = ERR_SCALE,
  trunc_f = TRUNC_F,
  trunc_r = TRUNC_R,
  trim_left = TRIM_LEFT,
  min_count = MIN_COUNT,
  min_sample = MIN_SAMPLE,
  padj_cutoff = PADJ_CUTOFF,
  lfc_cutoff = LFC_CUTOFF,
  design = "~ Depth + Fire",
  contrast = "Burned vs Control",
  n_sample = ncol(cts_f),
  n_asv = nrow(cts_f)
)

# Menyusun hasil analisis inti
hasil_inti <- list(
  res_df = res_df,
  vst_mat = vst_mat,
  coldata = coldata,
  pca_df = pca_df,
  pct = pct,
  tax_all = tax_all,
  cts_f = cts_f,
  info_analisis = info_analisis
)

# Validasi kesesuaian hasil
stopifnot(
  nrow(res_df) == nrow(vst_mat),
  setequal(
    res_df$ASV,
    rownames(vst_mat)
  ),
  identical(
    colnames(vst_mat),
    rownames(coldata)
  ),
  nrow(pca_df) == nrow(coldata)
)

# Menyimpan hasil analisis inti
saveRDS(
  hasil_inti,
  file.path(
    dir_out,
    "hasil_inti.rds"
  ),
  compress = "xz"
)

# Validasi file
stopifnot(
  file.exists(
    file.path(
      dir_out,
      "hasil_inti.rds"
    )
  )
)

# Menampilkan informasi analisis
info_analisis

# ---- persiapan-ekstensi ----
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(knitr)

# Membaca hasil analisis sebelumnya
ps_clean <- readRDS(file.path(dir_out, "ps_clean.rds"))
hasil_inti <- readRDS(file.path(dir_out, "hasil_inti.rds"))

res_df <- hasil_inti$res_df
vst_mat <- hasil_inti$vst_mat
coldata <- hasil_inti$coldata
pca_df <- hasil_inti$pca_df
pct <- hasil_inti$pct
tax_all <- hasil_inti$tax_all
info_analisis <- hasil_inti$info_analisis

STATUS_SIG <- c(
  "Naik di Burned",
  "Turun di Burned"
)

label_depth <- c(
  "0_5" = "0-5 cm",
  "35_40" = "35-40 cm",
  "95_100" = "95-100 cm"
)

label_fire <- c(
  "Control" = "Tidak Terbakar",
  "Burned" = "Terbakar"
)

warna_kondisi <- c(
  "Control" = "#2C7BB6",
  "Burned" = "#D7191C"
)

data.frame(
  Keterangan = c(
    "Jumlah sampel",
    "ASV bersih",
    "ASV dianalisis DESeq2",
    "ASV diferensial"
  ),
  Jumlah = c(
    nsamples(ps_clean),
    ntaxa(ps_clean),
    nrow(res_df),
    sum(res_df$Status %in% STATUS_SIG)
  )
) %>%
  kable(caption = "Data Analisis Kelimpahan Relatif")

# ---- perhitungan-ra ----
# Matriks cacah ASV
cts_all <- as(otu_table(ps_clean), "matrix")

if (!taxa_are_rows(ps_clean)) {
  cts_all <- t(cts_all)
}

# Memeriksa kesesuaian data
stopifnot(
  setequal(colnames(cts_all), rownames(coldata)),
  setequal(rownames(cts_all), tax_all$ASV),
  !anyDuplicated(tax_all$ASV),
  all(colSums(cts_all) > 0),
  all(is.finite(cts_all)),
  all(cts_all >= 0)
)

# Menyesuaikan urutan data
cts_all <- cts_all[, rownames(coldata), drop = FALSE]

tax_rel <- tax_all[
  match(rownames(cts_all), tax_all$ASV),
  , drop = FALSE
]

# Menghitung kelimpahan relatif
rel <- sweep(cts_all, 2, colSums(cts_all), "/") * 100

# Memastikan total setiap sampel 100%
stopifnot(
  all(abs(colSums(rel) - 100) < 1e-6)
)

data.frame(
  Parameter = c(
    "Jumlah ASV",
    "Jumlah sampel",
    "Total reads",
    "Minimum total RA (%)",
    "Maksimum total RA (%)"
  ),
  Nilai = c(
    nrow(rel),
    ncol(rel),
    sum(cts_all),
    round(min(colSums(rel)), 2),
    round(max(colSums(rel)), 2)
  )
) %>%
  kable(
    caption = "Hasil Perhitungan Kelimpahan Relatif",
    format.args = list(
      big.mark = ".",
      scientific = FALSE
    )
  )

# ---- fungsi-agregasi ----
# Metadata sampel
meta_kecil <- data.frame(
  Run = rownames(coldata),
  SampleLabel = coldata$Sample,
  Fire = coldata$Fire,
  Depth = coldata$Depth
)

# Memastikan empat sampel setiap kelompok
stopifnot(
  !anyDuplicated(meta_kecil$Run),
  !anyDuplicated(meta_kecil$SampleLabel),
  !anyNA(meta_kecil),
  all(table(meta_kecil$Fire, meta_kecil$Depth) == 4)
)

# Urutan sampel
urut_sampel <- with(
  meta_kecil,
  SampleLabel[order(Fire, Depth, SampleLabel)]
)

meta_kecil$SampleLabel <- factor(
  meta_kecil$SampleLabel,
  levels = urut_sampel
)

# Mengubah matriks menjadi tabel panjang
mat_to_long <- function(mat) {

  df <- as.data.frame(
    as.table(mat),
    stringsAsFactors = FALSE
  )

  names(df) <- c("Taxon", "Run", "Abundance")

  df <- left_join(df, meta_kecil, by = "Run")

  stopifnot(!anyNA(df$Fire), !anyNA(df$Depth))

  df
}

# Agregasi dan pemilihan taksonomi dominan
agg_top <- function(mat, group, n) {

  stopifnot(
    length(group) == nrow(mat),
    !anyNA(group)
  )

  hasil <- rowsum(mat, group = group)

  hasil <- hasil[
    order(rowMeans(hasil), decreasing = TRUE),
    , drop = FALSE
  ]

  top <- head(rownames(hasil), n)

  mat_top <- rbind(
    hasil[top, , drop = FALSE],
    Lainnya = colSums(
      hasil[
        !rownames(hasil) %in% top,
        , drop = FALSE
      ]
    )
  )

  stopifnot(
    all(abs(colSums(hasil) - 100) < 1e-6),
    all(abs(colSums(mat_top) - 100) < 1e-6)
  )

  df <- mat_to_long(mat_top)

  df$Taxon <- factor(
    df$Taxon,
    levels = rownames(mat_top)
  )

  list(full = hasil, long = df)
}

# Fungsi rata-rata kelompok
rata_kel <- function(df) {

  df %>%
    group_by(Fire, Depth, Taxon) %>%
    summarise(
      Abundance = mean(Abundance),
      .groups = "drop"
    )
}

# Fungsi warna diagram batang
warna_taksa <- function(taksa) {

  kategori <- if (is.factor(taksa)) {
    levels(taksa)
  } else {
    unique(as.character(taksa))
  }

  warna <- setNames(
    grDevices::hcl.colors(
      length(kategori),
      palette = "Dark 3"
    ),
    kategori
  )

  if ("Lainnya" %in% kategori) {
    warna["Lainnya"] <- "grey70"
  }

  warna
}

# ---- agregasi-phylum ----
# Identitas Phylum
fil <- as.character(tax_rel$Phylum)

fil[is.na(fil) | trimws(fil) == ""] <- "Unclassified"

# Agregasi 10 kelompok dominan
hasil_phylum <- agg_top(rel, fil, 10)

rel_phylum <- hasil_phylum$full
ph_long <- hasil_phylum$long

# Tabel Phylum dominan
top_phylum <- data.frame(
  Taxon = rownames(rel_phylum),
  Mean_RA = rowMeans(rel_phylum),
  row.names = NULL
) %>%
  head(10)

kable(
  top_phylum,
  digits = 3,
  caption = "Sepuluh Phylum Dominan"
)

phylum_dominan <- top_phylum$Taxon[1]
pct_phylum_dominan <- top_phylum$Mean_RA[1]

# ---- agregasi-taksonomi ----
# Identitas taksonomi unik
kunci <- tax_rel[
  !duplicated(tax_rel$Key),
  c("Key", "Nama", "Rank")
]

stopifnot(
  !anyNA(kunci$Key),
  !anyNA(kunci$Nama)
)

kunci$Label <- make.unique(
  as.character(kunci$Nama)
)

grp_tax <- kunci$Label[
  match(tax_rel$Key, kunci$Key)
]

# Agregasi 15 kelompok dominan
hasil_tax <- agg_top(rel, grp_tax, 15)

rel_tax <- hasil_tax$full
ge_long <- hasil_tax$long

# Tabel taksonomi dominan
top_tax <- data.frame(
  Taxon = rownames(rel_tax),
  Mean_RA = rowMeans(rel_tax),
  row.names = NULL
) %>%
  head(15)

top_tax$Rank <- kunci$Rank[
  match(top_tax$Taxon, kunci$Label)
]

kable(
  top_tax[, c("Taxon", "Rank", "Mean_RA")],
  digits = 3,
  caption = "Lima Belas Kelompok Taksonomi Dominan"
)

tax_dominan <- top_tax$Taxon[1]
pct_tax_dominan <- top_tax$Mean_RA[1]

# ---- barplot-phylum-kelompok ----
ph_mean <- rata_kel(ph_long)
ge_mean <- rata_kel(ge_long)

p_ph_grup <- ggplot(
  ph_mean,
  aes(x = Fire, y = Abundance, fill = Taxon)
) +
  geom_col(width = 0.8) +
  facet_wrap(
    ~ Depth,
    nrow = 1,
    labeller = labeller(Depth = label_depth)
  ) +
  scale_x_discrete(labels = label_fire) +
  scale_fill_manual(values = warna_taksa(ph_long$Taxon)) +
  labs(
    title = "Kelimpahan Relatif Phylum",
    x = "Kondisi Tanah",
    y = "Kelimpahan Relatif (%)",
    fill = "Phylum"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

print(p_ph_grup)

ggsave(
  file.path(dir_fig, "Barplot_filum_kelompok.png"),
  p_ph_grup,
  width = 11,
  height = 6,
  dpi = 300
)

# ---- barplot-phylum-sampel ----
p_ph_sampel <- ggplot(
  ph_long,
  aes(x = SampleLabel, y = Abundance, fill = Taxon)
) +
  geom_col(width = 0.9) +
  facet_grid(
    . ~ Fire + Depth,
    scales = "free_x",
    space = "free_x",
    labeller = labeller(
      Fire = label_fire,
      Depth = label_depth
    )
  ) +
  scale_fill_manual(values = warna_taksa(ph_long$Taxon)) +
  labs(
    title = "Kelimpahan Relatif Phylum per Sampel",
    x = "Sampel",
    y = "Kelimpahan Relatif (%)",
    fill = "Phylum"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

print(p_ph_sampel)

ggsave(
  file.path(dir_fig, "Barplot_filum_sampel.png"),
  p_ph_sampel,
  width = 12,
  height = 6,
  dpi = 300
)

# ---- barplot-taksonomi ----
p_ge_grup <- ggplot(
  ge_mean,
  aes(x = Fire, y = Abundance, fill = Taxon)
) +
  geom_col(width = 0.8) +
  facet_wrap(
    ~ Depth,
    nrow = 1,
    labeller = labeller(Depth = label_depth)
  ) +
  scale_x_discrete(labels = label_fire) +
  scale_fill_manual(values = warna_taksa(ge_long$Taxon)) +
  labs(
    title = "Kelimpahan Relatif Taksonomi Terdalam",
    x = "Kondisi Tanah",
    y = "Kelimpahan Relatif (%)",
    fill = "Taksonomi"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

print(p_ge_grup)

ggsave(
  file.path(dir_fig, "Barplot_taksonomi_kelompok.png"),
  p_ge_grup,
  width = 12,
  height = 7,
  dpi = 300
)

# ---- perbandingan-kedalaman ----
# Rata-rata seluruh Phylum
ph_grup_all <- rata_kel(mat_to_long(rel_phylum))
ge_grup_all <- rata_kel(mat_to_long(rel_tax))

# Phylum dominan setiap kondisi dan kedalaman
dominan_phylum <- ph_grup_all %>%
  filter(Taxon != "Unclassified") %>%
  group_by(Fire, Depth) %>%
  slice_max(Abundance, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(
    Phylum = Taxon,
    Phylum_pct = Abundance
  )

# Taksonomi terdalam dominan
dominan_tax <- ge_grup_all %>%
  group_by(Fire, Depth) %>%
  slice_max(Abundance, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(
    Taksonomi = Taxon,
    Taksonomi_pct = Abundance
  )

komposisi_dominan <- left_join(
  dominan_phylum,
  dominan_tax,
  by = c("Fire", "Depth")
) %>%
  arrange(Depth, Fire)

kable(
  komposisi_dominan,
  digits = 3,
  caption = "Mikroorganisme Dominan Berdasarkan Kedalaman"
)

# Selisih kelimpahan relatif
perubahan_phylum <- ph_grup_all %>%
  filter(Taxon != "Unclassified") %>%
  pivot_wider(
    names_from = Fire,
    values_from = Abundance
  ) %>%
  mutate(Selisih = Burned - Control)

# Tiga perbedaan terbesar setiap kedalaman
perbandingan_phylum <- perubahan_phylum %>%
  group_by(Depth) %>%
  slice_max(abs(Selisih), n = 3, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(Depth, desc(abs(Selisih)))

kable(
  perbandingan_phylum,
  digits = 3,
  caption = "Perbedaan Kelimpahan Relatif Phylum"
)

# ---- grafik-perbandingan-kedalaman ----
p_selisih <- ggplot(
  perbandingan_phylum,
  aes(
    x = Selisih,
    y = reorder(Taxon, Selisih),
    fill = Selisih > 0
  )
) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(
    ~ Depth,
    ncol = 1,
    scales = "free_y",
    labeller = labeller(Depth = label_depth)
  ) +
  scale_fill_manual(
    values = c("TRUE" = "#D7191C", "FALSE" = "#2C7BB6"),
    labels = c(
      "FALSE" = "Lebih rendah atau sama",
      "TRUE" = "Lebih tinggi"
    )
  ) +
  labs(
    title = "Perbedaan Komposisi Phylum",
    subtitle = "Burned dikurangi Control",
    x = "Selisih (poin persentase)",
    y = NULL,
    fill = "Pada Burned"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

print(p_selisih)

ggsave(
  file.path(dir_fig, "Perbandingan_phylum_kedalaman.png"),
  p_selisih,
  width = 10,
  height = 6,
  dpi = 300
)

# ---- interpretasi-kedalaman ----
for (depth in names(label_depth)) {

  x <- perbandingan_phylum %>%
    filter(Depth == depth) %>%
    slice_max(abs(Selisih), n = 1, with_ties = FALSE)

  if (nrow(x) > 0) {

    cat(
      "\n\n**Kedalaman ", label_depth[depth], "**\n\n",
      x$Taxon, " memiliki perbedaan terbesar. ",
      "Kelimpahan relatifnya sebesar ",
      round(x$Burned, 2), "% pada tanah terbakar dan ",
      round(x$Control, 2), "% pada tanah tidak terbakar. ",
      "Selisihnya sebesar ",
      round(abs(x$Selisih), 2),
      " poin persentase.\n\n",
      sep = ""
    )
  }
}

# ---- simpan-relative-abundance ----
write.csv(
  ph_long,
  file.path(dir_out, "relative_abundance_phylum.csv"),
  row.names = FALSE
)

write.csv(
  ge_long,
  file.path(dir_out, "relative_abundance_taxonomy.csv"),
  row.names = FALSE
)

write.csv(
  komposisi_dominan,
  file.path(dir_out, "dominant_taxonomy_by_depth.csv"),
  row.names = FALSE
)

write.csv(
  perubahan_phylum,
  file.path(dir_out, "phylum_comparison_by_depth.csv"),
  row.names = FALSE
)

# ---- seleksi-awal ----
ind <- res_df %>%
  filter(
    is.finite(padj),
    is.finite(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  ) %>%
  arrange(padj)

stopifnot(
  !anyDuplicated(ind$ASV),
  all(ind$ASV %in% rownames(rel)),
  identical(colnames(rel), rownames(coldata))
)

is_ctrl <- coldata$Fire == "Control"
is_burn <- coldata$Fire == "Burned"

kable(
  as.data.frame(table(ind$Status)),
  col.names = c("Status", "Jumlah ASV"),
  caption = "Kandidat Awal Bioindikator"
)

# ---- perhitungan-prevalensi ----
r_asv <- rel[ind$ASV, , drop = FALSE]
k_asv <- cts_all[ind$ASV, , drop = FALSE]

# Kelimpahan relatif
ind$rel_Control <- rowMeans(
  r_asv[, is_ctrl, drop = FALSE]
)

ind$rel_Burned <- rowMeans(
  r_asv[, is_burn, drop = FALSE]
)

# Prevalensi
ind$prev_Control <- 100 * rowMeans(
  k_asv[, is_ctrl, drop = FALSE] > 0
)

ind$prev_Burned <- 100 * rowMeans(
  k_asv[, is_burn, drop = FALSE] > 0
)

# Kondisi berdasarkan arah Log2FC
naik <- ind$log2FoldChange > 0

ind$rel_fav <- ifelse(
  naik,
  ind$rel_Burned,
  ind$rel_Control
)

ind$prev_fav <- ifelse(
  naik,
  ind$prev_Burned,
  ind$prev_Control
)

ind$Kategori <- ifelse(
  naik,
  "Kandidat indikator area terbakar",
  "Kandidat indikator area tidak terbakar"
)

kable(
  head(ind[, c(
    "ASV",
    "rel_Control",
    "rel_Burned",
    "prev_Control",
    "prev_Burned"
  )]),
  digits = 3,
  caption = "Kelimpahan Relatif dan Prevalensi"
)

# ---- seleksi-bioindikator ----
MIN_RELABUND <- 0.1
MIN_PREV_PCT <- 50
MIN_RANK <- 3

lolos_ra <- ind$rel_fav >= MIN_RELABUND
lolos_prev <- ind$prev_fav >= MIN_PREV_PCT

lolos_tax <- !is.na(ind$RankNo) &
  ind$RankNo >= MIN_RANK

ind$Memenuhi_kriteria <-
  lolos_ra & lolos_prev & lolos_tax

stopifnot(!anyNA(ind$Memenuhi_kriteria))

bio_final <- ind %>%
  filter(Memenuhi_kriteria)

ringkasan_bioindikator <- data.frame(
  Kriteria = c(
    "Lolos DESeq2",
    "Memenuhi kelimpahan relatif",
    "Memenuhi prevalensi",
    "Memenuhi resolusi taksonomi",
    "Lolos seluruh kriteria"
  ),
  Jumlah_ASV = c(
    nrow(ind),
    sum(lolos_ra),
    sum(lolos_prev),
    sum(lolos_tax),
    nrow(bio_final)
  )
)

kable(
  ringkasan_bioindikator,
  caption = "Hasil Seleksi Kandidat Bioindikator"
)

# ---- karakterisasi-bioindikator ----
kategori_bio <- c(
  "Kandidat indikator area terbakar",
  "Kandidat indikator area tidak terbakar"
)

kandidat <- bio_final %>%
  group_by(Key, Nama, Rank, Phylum) %>%
  summarise(
    Jumlah_ASV = n(),
    Burned = sum(log2FoldChange > 0),
    Control = sum(log2FoldChange < 0),
    .groups = "drop"
  ) %>%
  arrange(desc(Jumlah_ASV))

kable(
  kandidat %>% select(-Key),
  caption = "Kelompok Taksonomi Kandidat Bioindikator"
)

jumlah_bio_burned <- sum(
  bio_final$Kategori == kategori_bio[1]
)

jumlah_bio_control <- sum(
  bio_final$Kategori == kategori_bio[2]
)

ringkasan_kandidat <- data.frame(
  Kategori = kategori_bio,
  Jumlah_ASV = c(
    jumlah_bio_burned,
    jumlah_bio_control
  )
)

ringkasan_kandidat$Persentase <-
  100 * ringkasan_kandidat$Jumlah_ASV /
  max(nrow(bio_final), 1)

kable(
  ringkasan_kandidat,
  digits = 2,
  caption = "Distribusi Kandidat Bioindikator"
)

# ---- literatur-bioindikator ----
dir.create("data", showWarnings = FALSE)

f_lit <- file.path(
  "data",
  "literatur_bioindikator.csv"
)

kol_lit <- c(
  "Fungsi_ekologis",
  "Hubungan_lingkungan",
  "Implikasi_restorasi",
  "Referensi"
)

lit_template <- kandidat %>%
  select(Key, Nama) %>%
  distinct(Key, .keep_all = TRUE)

for (k in kol_lit) {
  lit_template[[k]] <- rep(
    NA_character_,
    nrow(lit_template)
  )
}

# Mempertahankan literatur yang sudah tersedia
if (file.exists(f_lit)) {

  lit <- read.csv(
    f_lit,
    stringsAsFactors = FALSE,
    colClasses = "character",
    na.strings = c("", "NA")
  )

  stopifnot(
    all(c("Key", "Nama", kol_lit) %in% names(lit)),
    !anyDuplicated(lit$Key),
    !anyNA(lit$Key)
  )

  lit <- bind_rows(
    lit,
    lit_template %>% filter(!Key %in% lit$Key)
  )

} else {

  lit <- lit_template

}

write.csv(
  lit,
  f_lit,
  row.names = FALSE,
  na = ""
)

# Menggabungkan hasil analisis dan literatur
ind_final <- ind %>%
  left_join(
    lit[, c("Key", kol_lit), drop = FALSE],
    by = "Key"
  ) %>%
  arrange(desc(Memenuhi_kriteria), padj)

stopifnot(
  nrow(ind_final) == nrow(ind),
  !anyDuplicated(ind_final$ASV)
)

# Memeriksa kelengkapan isian literatur
ind_final$Literatur_lengkap <- Reduce(
  `&`,
  lapply(
    ind_final[, kol_lit, drop = FALSE],
    function(x) {
      !is.na(x) & nzchar(trimws(x))
    }
  )
)

bio_final <- ind_final %>%
  filter(Memenuhi_kriteria)

kajian_akhir <- bio_final %>%
  filter(Literatur_lengkap) %>%
  distinct(Key, .keep_all = TRUE) %>%
  select(Nama, all_of(kol_lit))

data.frame(
  Keterangan = c(
    "Kelompok taksonomi kandidat",
    "Kelompok dengan literatur lengkap",
    "Kelompok dengan literatur belum lengkap"
  ),
  Jumlah = c(
    n_distinct(bio_final$Key),
    nrow(kajian_akhir),
    n_distinct(bio_final$Key) - nrow(kajian_akhir)
  )
) %>%
  kable(caption = "Kelengkapan Kajian Literatur")

# ---- tampilkan-literatur ----
if (nrow(kajian_akhir) > 0) {

  for (i in seq_len(nrow(kajian_akhir))) {

    cat(
      "\n\n**", kajian_akhir$Nama[i], "**\n\n",
      "- Fungsi ekologis: ",
      kajian_akhir$Fungsi_ekologis[i], "\n",
      "- Hubungan lingkungan: ",
      kajian_akhir$Hubungan_lingkungan[i], "\n",
      "- Implikasi restorasi: ",
      kajian_akhir$Implikasi_restorasi[i], "\n",
      "- Referensi: ",
      kajian_akhir$Referensi[i], "\n\n",
      sep = ""
    )
  }

} else {

  cat("Kajian literatur kandidat belum tersedia.")

}

# ---- grafik-bioindikator ----
if (nrow(bio_final) > 0) {

  bio_plot <- bio_final %>%
    mutate(
      Label_plot = paste(ASV, Nama, sep = " - ")
    )

  p_ind <- ggplot(
    bio_plot,
    aes(
      x = log2FoldChange,
      y = reorder(Label_plot, log2FoldChange),
      fill = Kategori
    )
  ) +
    geom_col(width = 0.75) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed"
    ) +
    scale_fill_manual(
      values = setNames(
        c("#D7191C", "#2C7BB6"),
        kategori_bio
      )
    ) +
    labs(
      title = "Kandidat Bioindikator Ekologis",
      subtitle = "Burned vs Control",
      x = "Log2 Fold Change",
      y = NULL,
      fill = "Kategori"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      axis.text.y = element_text(size = 8)
    )

  print(p_ind)

  ggsave(
    file.path(dir_fig, "Bioindikator_kandidat.png"),
    p_ind,
    width = 11,
    height = 9,
    dpi = 300
  )

} else {

  cat("Tidak terdapat kandidat bioindikator.")

}

# ---- tabel-bioindikator ----
tabel_bioindikator <- bio_final %>%
  select(
    ASV,
    Nama,
    Rank,
    Phylum,
    log2FoldChange,
    padj,
    rel_Control,
    rel_Burned,
    prev_Control,
    prev_Burned,
    Kategori,
    Literatur_lengkap
  ) %>%
  arrange(padj)

top10_bio <- head(tabel_bioindikator, 10)

top10_bio$padj <- formatC(
  top10_bio$padj,
  format = "e",
  digits = 3
)

kable(
  top10_bio[, c(
    "ASV",
    "Nama",
    "log2FoldChange",
    "padj"
  )],
  digits = 3,
  caption = "Sepuluh Kandidat Bioindikator Teratas"
)

kable(
  top10_bio[, c(
    "ASV",
    "rel_Control",
    "rel_Burned",
    "prev_Control",
    "prev_Burned"
  )],
  digits = 3,
  col.names = c(
    "ASV",
    "RA Control (%)",
    "RA Burned (%)",
    "Prev. Control (%)",
    "Prev. Burned (%)"
  ),
  caption = "Kelimpahan Relatif dan Prevalensi Kandidat"
)

# ---- kandidat-utama ----
bio_utama <- bio_final %>%
  group_by(Kategori) %>%
  slice_min(padj, n = 1, with_ties = FALSE) %>%
  ungroup()

for (i in seq_len(nrow(bio_utama))) {

  cat(
    "\n\n**", bio_utama$Kategori[i], "**\n\n",
    bio_utama$Nama[i],
    " (", bio_utama$ASV[i], ") ",
    "memiliki kelimpahan relatif sebesar ",
    round(bio_utama$rel_Burned[i], 3),
    "% pada tanah terbakar dan ",
    round(bio_utama$rel_Control[i], 3),
    "% pada tanah tidak terbakar. ",
    "Prevalensinya masing-masing sebesar ",
    round(bio_utama$prev_Burned[i], 2),
    "% dan ",
    round(bio_utama$prev_Control[i], 2),
    "%.\n\n",
    sep = ""
  )
}

# ---- simpan-bioindikator ----
write.csv(
  ind_final,
  file.path(dir_out, "bioindikator_kandidat.csv"),
  row.names = FALSE
)

write.csv(
  bio_final,
  file.path(dir_out, "Bioindikator_terpilih.csv"),
  row.names = FALSE
)

write.csv(
  kandidat,
  file.path(dir_out, "Ringkasan_taksonomi_bioindikator.csv"),
  row.names = FALSE
)

# ---- profil-mikrobioma ----
profil_kelompok <- function(mat) {

  mat_to_long(mat) %>%
    group_by(Taxon, Fire, Depth) %>%
    summarise(
      Mean_RA = mean(Abundance),
      SD_RA = sd(Abundance),
      Prevalensi = 100 * mean(Abundance > 0),
      Jumlah_terdeteksi = sum(Abundance > 0),
      Jumlah_sampel = n(),
      .groups = "drop"
    )
}

profil_phylum <- profil_kelompok(rel_phylum)
profil_taxonomy <- profil_kelompok(rel_tax)

# Validasi total RA
for (df in list(profil_phylum, profil_taxonomy)) {

  audit <- df %>%
    group_by(Fire, Depth) %>%
    summarise(
      Total_RA = sum(Mean_RA),
      .groups = "drop"
    )

  stopifnot(
    nrow(audit) == 6,
    all(abs(audit$Total_RA - 100) < 1e-6),
    all(df$Jumlah_sampel == 4)
  )
}

contoh_profil <- profil_phylum %>%
  filter(
    Fire == "Burned",
    Depth == "95_100"
  ) %>%
  arrange(desc(Mean_RA)) %>%
  head(5)

kable(
  contoh_profil,
  digits = 3,
  caption = "Profil Mikrobioma Burned Kedalaman 95-100 cm"
)

# ---- profil-bioindikator ----
stopifnot(
  all(bio_final$ASV %in% rownames(rel)),
  !anyDuplicated(bio_final$ASV)
)

mat_bio <- rel[bio_final$ASV, , drop = FALSE]

bio_depth <- mat_to_long(mat_bio) %>%
  rename(ASV = Taxon) %>%
  left_join(
    bio_final[, c("ASV", "Nama", "Kategori")],
    by = "ASV"
  ) %>%
  group_by(ASV, Nama, Kategori, Fire, Depth) %>%
  summarise(
    Mean_RA = mean(Abundance),
    Prevalensi = 100 * mean(Abundance > 0),
    Jumlah_terdeteksi = sum(Abundance > 0),
    Jumlah_sampel = n(),
    .groups = "drop"
  )

stopifnot(
  nrow(bio_depth) == nrow(bio_final) * 6,
  all(bio_depth$Jumlah_sampel == 4)
)

kable(
  head(bio_depth),
  digits = 3,
  caption = "Contoh Profil Kandidat Bioindikator"
)

# ---- simpan-data-aplikasi ----
dir.create(
  "app/data",
  recursive = TRUE,
  showWarnings = FALSE
)

app_data <- list(
  info = info_analisis,
  metadata = coldata,
  results = res_df,
  vst = vst_mat,
  pca = pca_df,
  pca_variance = pct,
  phylum = ph_long,
  taxonomy = ge_long,
  bioindicator = ind_final,
  n_asv_clean = ntaxa(ps_clean),
  total_reads = sum(sample_sums(ps_clean)),
  profil_phylum = profil_phylum,
  profil_taxonomy = profil_taxonomy,
  bio_depth = bio_depth
)

stopifnot(
  length(app_data) == 14,
  nrow(app_data$metadata) == 24,
  identical(
    colnames(app_data$vst),
    rownames(app_data$metadata)
  ),
  setequal(
    app_data$results$ASV,
    rownames(app_data$vst)
  ),
  nrow(app_data$bio_depth) == nrow(bio_final) * 6
)

f_app <- "app/data/app_data.rds"

saveRDS(
  app_data,
  f_app,
  compress = "xz"
)

app_check <- readRDS(f_app)

stopifnot(identical(app_data, app_check))

data.frame(
  Keterangan = c(
    "Jumlah komponen",
    "Jumlah sampel",
    "Jumlah ASV bersih",
    "ASV dianalisis DESeq2",
    "ASV diferensial",
    "Kandidat bioindikator",
    "Profil kandidat",
    "Ukuran RDS (MiB)"
  ),
  Nilai = c(
    length(app_check),
    nrow(app_check$metadata),
    app_check$n_asv_clean,
    nrow(app_check$results),
    nrow(ind),
    nrow(bio_final),
    nrow(app_check$bio_depth),
    round(file.info(f_app)$size / 1024^2, 3)
  )
) %>%
  kable(caption = "Ringkasan Data Aplikasi")

# ---- membuat-app-r ----
app_code <- r"---(
# ============================================================
# PEATBIO - TROPICAL PEATLAND MICROBIOME EXPLORER
# KELOMPOK 7 - BIOINFORMATIKA
# ============================================================

library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(DT)

# ============================================================
# A. DATA DAN FUNGSI
# ============================================================

# Membaca data penelitian
if (file.exists("data/app_data.rds")) {
  d <- readRDS("data/app_data.rds")
} else if (file.exists("app/data/app_data.rds")) {
  d <- readRDS("app/data/app_data.rds")
} else {
  stop("File app_data.rds tidak ditemukan.")
}

komponen <- c(
  "info", "metadata", "results", "vst",
  "pca", "pca_variance", "phylum", "taxonomy",
  "bioindicator", "n_asv_clean", "total_reads",
  "profil_phylum", "profil_taxonomy", "bio_depth"
)

stopifnot(
  all(komponen %in% names(d)),
  identical(colnames(d$vst), rownames(d$metadata)),
  setequal(d$results$ASV, rownames(d$vst))
)

label_depth <- c(
  "0_5" = "0-5 cm",
  "35_40" = "35-40 cm",
  "95_100" = "95-100 cm"
)

label_fire <- c(
  "Control" = "Tidak Terbakar",
  "Burned" = "Terbakar"
)

pilihan_depth <- setNames(
  names(label_depth), label_depth
)

pilihan_fire <- setNames(
  names(label_fire), label_fire
)

semua_depth <- c("Semua" = "all", pilihan_depth)
semua_fire <- c("Semua" = "all", pilihan_fire)

warna_fire <- c(
  "Control" = "#2C7BB6",
  "Burned" = "#D7191C"
)

warna_status <- c(
  "Naik di Burned" = "#D7191C",
  "Turun di Burned" = "#2C7BB6",
  "NS" = "grey70",
  "Tidak dievaluasi" = "grey90"
)

warna_depth <- c(
  "0_5" = "#FEE08B",
  "35_40" = "#66C2A5",
  "95_100" = "#5E4FA2"
)

kategori_bio <- c(
  "Kandidat indikator area terbakar",
  "Kandidat indikator area tidak terbakar"
)

warna_bio <- setNames(
  c("#D7191C", "#2C7BB6"),
  kategori_bio
)

STATUS_SIG <- c(
  "Naik di Burned",
  "Turun di Burned"
)

hasil_awal <- d$results %>%
  filter(
    is.finite(padj),
    is.finite(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )

bio_final <- d$bioindicator %>%
  filter(Memenuhi_kriteria) %>%
  arrange(padj)

# Fungsi filter

filter_data <- function(df, fire = "all", depth = "all") {

  if (!is.null(fire) && fire != "all") {
    df <- df[df$Fire == fire, , drop = FALSE]
  }

  if (!is.null(depth) && depth != "all") {
    df <- df[df$Depth == depth, , drop = FALSE]
  }

  df
}

# Fungsi warna taksonomi

warna_taksa <- function(x) {

  kategori <- if (is.factor(x)) {
    levels(x)
  } else {
    unique(as.character(x))
  }

  warna <- setNames(
    grDevices::hcl.colors(
      length(kategori),
      "Dark 3"
    ),
    kategori
  )

  if ("Lainnya" %in% kategori) {
    warna["Lainnya"] <- "grey70"
  }

  warna
}

# Fungsi tabel

buat_tabel <- function(df) {

  DT::datatable(
    df,
    rownames = FALSE,
    filter = "top",
    options = list(
      pageLength = 10,
      scrollX = TRUE
    )
  )
}

# Fungsi kotak informasi

info_box <- function(judul, isi) {

  div(
    class = "info-box",
    h4(judul),
    p(isi)
  )
}

# Fungsi kartu ringkasan

kartu <- function(judul, nilai, keterangan = "") {

  div(
    class = "stat-card",
    p(judul),
    h2(nilai),
    tags$small(keterangan)
  )
}

# Fungsi materi edukasi

materi <- function(judul, isi,
                   rumus = NULL, contoh = NULL) {

  tags$details(
    class = "section-box",
    tags$summary(strong(judul)),
    p(isi),
    if (!is.null(rumus)) p(rumus),
    if (!is.null(contoh)) {
      p(strong("Contoh: "), contoh)
    }
  )
}

# Fungsi unduh CSV

unduh_csv <- function(nama, data_fun) {

  downloadHandler(
    filename = function() {
      paste0(nama, "_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(
        data_fun(),
        file,
        row.names = FALSE
      )
    }
  )
}

# ============================================================
# B. USER INTERFACE
# ============================================================

ui <- fluidPage(

  withMathJax(),

  tags$head(
    tags$style(HTML("

      body {
        background: #F4F7F4;
        color: #26382F;
        font-family: Arial, sans-serif;
      }

      h1, h2, h3, h4 {
        color: #234D3C;
        font-weight: 600;
      }

      p {
        line-height: 1.65;
      }

      .hero {
        background: linear-gradient(
          110deg, #163D30, #397E65
        );
        color: white;
        padding: 30px;
        border-radius: 12px;
        margin: 20px 0;
      }

      .hero h1, .hero h3 {
        color: white;
      }

      .section-box, .stat-card {
        background: white;
        padding: 18px;
        border: 1px solid #DFE7E0;
        border-radius: 10px;
        margin-bottom: 15px;
      }

      .stat-card {
        border-top: 4px solid #397E65;
        min-height: 130px;
      }

      .info-box {
        background: #EAF2EC;
        border-left: 4px solid #397E65;
        padding: 15px;
        border-radius: 6px;
        margin: 15px 0;
      }

      .nav-tabs {
        margin-bottom: 15px;
      }

      .nav-tabs > li.active > a {
        background: #234D3C !important;
        color: white !important;
      }

      .well {
        background: #EDF4EE;
        border-color: #DCE6DD;
      }

      .btn-default {
        background: #397E65;
        color: white;
        border: none;
      }

      .footer {
        text-align: center;
        padding: 20px;
        color: #718078;
      }

      summary {
        cursor: pointer;
      }

    "))
  ),

  div(
    class = "hero",
    h1("PeatBio"),
    h3("Tropical Peatland Microbiome Explorer"),
    p(
      "Jelajahi kehidupan mikroorganisme tanah gambut
      dan pahami potensinya untuk penelitian restorasi."
    ),
    p("Kelompok 7 | UAS Bioinformatika")
  ),

  tabsetPanel(

    # ========================================================
    # TAB 1. BERANDA
    # ========================================================

    tabPanel(
      "Beranda",

      br(),

      div(
        class = "section-box",

        h2("Mengenal Mikrobioma Tanah Gambut"),

        p(
          "Tanah gambut menyimpan karbon dan menjadi
          tempat hidup berbagai mikroorganisme.
          Mikroorganisme berperan dalam penguraian
          bahan organik dan siklus unsur hara."
        ),

        p(
          "PeatBio membantu pengguna mengetahui
          perbedaan komposisi mikroorganisme
          pada area terbakar dan tidak terbakar."
        )
      ),

      fluidRow(

        column(
          3,
          kartu(
            "Jumlah Sampel",
            nrow(d$metadata),
            "Sampel tanah gambut"
          )
        ),

        column(
          3,
          kartu(
            "ASV Bersih",
            format(
              d$n_asv_clean,
              bbig.mark = ".",
              decimal.mark = ","
            )
          )
        ),

        column(
          3,
          kartu(
            "ASV Diferensial",
            nrow(hasil_awal),
            "padj < 0.05 dan |Log2FC| >= 1"
          )
        ),

        column(
          3,
          kartu(
            "Kandidat Bioindikator",
            nrow(bio_final)
          )
        )
      ),

      div(
        class = "section-box",
        h3("Temuan Utama"),
        textOutput("temuan_utama"),
        h4("Phylum Dominan"),
        tableOutput("dominan_global")
      ),

      div(
        class = "section-box",
        h3("Distribusi Sampel"),
        tableOutput("distribusi_sampel"),
        p(
          "Terdapat dua kondisi tanah,
          tiga kedalaman, dan empat sampel
          pada setiap kelompok."
        )
      ),

      div(
        class = "section-box",
        h3("Sumber Dataset"),
        tableOutput("informasi_dataset"),

        tags$a(
          "NCBI BioProject PRJNA772087",
          href = paste0(
            "https://www.ncbi.nlm.nih.gov/bioproject/",
            d$info$bioproject
          ),
          target = "_blank"
        ),

        br(),
        br(),

        p(
          "Bandla et al. (2024).
          Elevated methane flux in a tropical
          peatland post-fire is linked to
          depth-dependent changes in peat
          microbiome assembly."
        ),

        tags$a(
          "Publikasi asli",
          href = "https://doi.org/10.1038/s41522-024-00478-9",
          target = "_blank"
        ),

        p(
          "Data tersedia melalui NCBI SRA.
          Lisensi khusus dataset belum terverifikasi."
        ),

        tags$a(
          "Kebijakan penggunaan data NCBI",
          href = "https://www.ncbi.nlm.nih.gov/home/about/policies/",
          target = "_blank"
        )
      ),

      fluidRow(
        column(
          6,
          info_box(
            "SDG 13 - Climate Action",
            "Mendukung pemahaman mikrobioma
            yang berpotensi berkaitan dengan
            siklus karbon tanah gambut."
          )
        ),

        column(
          6,
          info_box(
            "SDG 15 - Life on Land",
            "Mendukung edukasi dan penelitian
            konservasi serta restorasi tanah gambut."
          )
        )
      )
    ),

    # ========================================================
    # TAB 2. EKSPLORASI MIKROBIOMA
    # ========================================================

    tabPanel(
      "Eksplorasi Mikrobioma",

      br(),

      h2("Jelajahi Mikroorganisme Tanah Gambut"),

      p(
        "Pilih kondisi dan kedalaman tanah untuk
        mengetahui mikroorganisme yang ditemukan."
      ),

      fluidRow(

        column(
          4,
          selectInput(
            "explore_fire",
            "Kondisi Tanah",
            pilihan_fire,
            selected = "Burned"
          )
        ),

        column(
          4,
          selectInput(
            "explore_depth",
            "Kedalaman Tanah",
            pilihan_depth,
            selected = "95_100"
          )
        ),

        column(
          4,
          selectInput(
            "explore_rank",
            "Tingkatan Taksonomi",
            choices = c(
              "Phylum" = "phylum",
              "Taksonomi Terdalam" = "taxonomy"
            )
          )
        )
      ),

      fluidRow(

        column(
          4,

          div(
            class = "section-box",

            h3("Penampang Tanah Gambut"),

            plotOutput(
              "soil_profile",
              height = "440px",
              click = "soil_click"
            ),

            helpText(
              "Klik lapisan berwarna untuk
              mengganti kedalaman tanah."
            ),

            tags$small(
              "Gambar merupakan ilustrasi edukatif,
              bukan foto atau hasil pengukuran tanah."
            ),

            hr(),

            textOutput("explore_info")
          )
        ),

        column(
          8,

          div(
            class = "section-box",

            h3("Mikroorganisme Dominan"),

            selectInput(
              "explore_n",
              "Jumlah kelompok",
              choices = c(5, 10, 15),
              selected = 10
            ),

            plotOutput(
              "explore_plot",
              height = "400px"
            ),

            textOutput("explore_interpretasi")
          )
        )
      ),

      div(
        class = "section-box",

        h3("Perbandingan Terbakar dan Tidak Terbakar"),

        plotOutput(
          "compare_plot",
          height = "400px"
        ),

        textOutput("compare_interpretasi"),

        p(
          "Perbandingan ini bersifat deskriptif,
          bukan pengujian statistik khusus kedalaman."
        )
      ),

      div(
        class = "section-box",

        h3("Detail Mikroorganisme"),

        checkboxInput(
          "detected_only",
          "Hanya tampilkan kelompok yang terdeteksi",
          TRUE
        ),

        DTOutput("explore_table"),

        downloadButton(
          "download_explore",
          "Unduh Profil Mikrobioma"
        )
      )
    ),

    # ========================================================
    # TAB 3. ANALISIS ILMIAH
    # ========================================================

    tabPanel(
      "Analisis Ilmiah",

      br(),

      sidebarLayout(

        sidebarPanel(
          width = 3,

          h4("Filter Statistik"),

          sliderInput(
            "padj",
            "Adjusted p-value",
            min = 0.001,
            max = 0.10,
            value = 0.05,
            step = 0.001
          ),

          sliderInput(
            "lfc",
            "Minimum Absolut Log2FC",
            min = 0,
            max = 5,
            value = 1,
            step = 0.1
          ),

          sliderInput(
            "nheat",
            "Jumlah ASV Heatmap",
            min = 5,
            max = 50,
            value = 30,
            step = 5
          ),

          actionButton(
            "reset",
            "Reset Filter"
          ),

          hr(),

          verbatimTextOutput("ringkasan"),

          helpText(
            "Slider memperbarui Volcano Plot,
            Heatmap dan tabel tanpa menjalankan
            ulang DESeq2."
          )
        ),

        mainPanel(
          width = 9,

          tabsetPanel(

            # PCA

            tabPanel(
              "PCA",

              br(),

              fluidRow(
                column(
                  6,
                  selectInput(
                    "pca_fire",
                    "Kondisi",
                    semua_fire
                  )
                ),
                column(
                  6,
                  selectInput(
                    "pca_depth",
                    "Kedalaman",
                    semua_depth
                  )
                )
              ),

              plotOutput(
                "pca_plot",
                height = "500px"
              ),

              textOutput("pca_interpretasi"),

              info_box(
                "Cara Membaca",
                "Setiap titik merupakan satu sampel.
                Titik yang berdekatan memiliki
                profil mikrobioma yang lebih mirip.
                Filter tidak menghitung ulang PCA."
              )
            ),

            # Volcano Plot

            tabPanel(
              "Volcano Plot",

              br(),

              plotOutput(
                "volcano_plot",
                height = "500px"
              ),

              textOutput("volcano_interpretasi"),

              info_box(
                "Cara Membaca",
                "Merah menunjukkan estimasi
                kelimpahan lebih tinggi pada Burned,
                biru lebih rendah, dan abu-abu
                tidak memenuhi kriteria seleksi."
              )
            ),

            # Heatmap

            tabPanel(
              "Heatmap",

              br(),

              fluidRow(
                column(
                  6,
                  selectInput(
                    "heat_fire",
                    "Kondisi",
                    semua_fire
                  )
                ),
                column(
                  6,
                  selectInput(
                    "heat_depth",
                    "Kedalaman",
                    semua_depth
                  )
                )
              ),

              plotOutput(
                "heatmap_plot",
                height = "750px"
              ),

              info_box(
                "Cara Membaca",
                "Baris menunjukkan ASV dan kolom
                menunjukkan sampel. Merah berarti
                nilai VST di atas rata-rata ASV,
                sedangkan biru di bawah rata-rata.
                Warna bukan persentase kelimpahan."
              ),

              p(
                "Row Z-score dihitung dari seluruh
                sampel sebelum filter diterapkan."
              )
            ),

            # Tabel Taksonomi

            tabPanel(
              "Tabel Taksonomi",

              br(),

              checkboxInput(
                "signifikan",
                "Hanya ASV yang memenuhi kriteria",
                TRUE
              ),

              DTOutput("tabel_taksa"),

              downloadButton(
                "download_deseq",
                "Unduh Hasil DESeq2"
              )
            ),

            # Relative Abundance

            tabPanel(
              "Relative Abundance",

              br(),

              fluidRow(
                column(
                  6,
                  selectInput(
                    "ra_rank",
                    "Taksonomi",
                    choices = c(
                      "Phylum" = "phylum",
                      "Taksonomi Terdalam" = "taxonomy"
                    )
                  )
                ),

                column(
                  6,
                  selectInput(
                    "ra_jenis",
                    "Visualisasi",
                    choices = c(
                      "Rata-rata Kelompok" = "kelompok",
                      "Setiap Sampel" = "sampel"
                    )
                  )
                )
              ),

              fluidRow(
                column(
                  6,
                  selectInput(
                    "ra_fire",
                    "Kondisi",
                    semua_fire
                  )
                ),
                column(
                  6,
                  selectInput(
                    "ra_depth",
                    "Kedalaman",
                    semua_depth
                  )
                )
              ),

              plotOutput(
                "relative_plot",
                height = "600px"
              ),

              info_box(
                "Cara Membaca",
                "Setiap warna menunjukkan kelompok
                taksonomi. Total setiap batang adalah
                100%. Grafik menampilkan kelompok
                dominan global dan kategori Lainnya."
              )
            )
          )
        )
      )
    ),

    # ========================================================
    # TAB 4. BIOINDIKATOR DAN RESTORASI
    # ========================================================

    tabPanel(
      "Bioindikator & Restorasi",

      br(),

      h2("Kandidat Bioindikator Ekologis"),

      p(
        "Kandidat bioindikator merupakan ASV
        yang berasosiasi dengan kondisi lingkungan
        berdasarkan hasil analisis penelitian."
      ),

      fluidRow(

        column(
          4,
          kartu(
            "Total Kandidat",
            nrow(bio_final)
          )
        ),

        column(
          4,
          kartu(
            "Kandidat Area Terbakar",
            sum(
              bio_final$Kategori == kategori_bio[1]
            )
          )
        ),

        column(
          4,
          kartu(
            "Kandidat Area Tidak Terbakar",
            sum(
              bio_final$Kategori == kategori_bio[2]
            )
          )
        )
      ),

      info_box(
        "Kriteria Seleksi",
        paste(
          "Adjusted p-value < 0.05,",
          "|Log2FC| >= 1, kelimpahan relatif >= 0.1%,",
          "prevalensi >= 50%, dan minimal Class.",
          "Kriteria ini tetap dan tidak mengikuti slider."
        )
      ),

      fluidRow(

        column(
          4,
          selectInput(
            "bio_category",
            "Kategori",
            choices = c(
              "Semua" = "all",
              "Area Terbakar" = kategori_bio[1],
              "Area Tidak Terbakar" = kategori_bio[2]
            )
          )
        ),

        column(
          4,
          selectInput(
            "bio_depth",
            "Kedalaman",
            semua_depth
          )
        ),

        column(
          4,
          textInput(
            "bio_search",
            "Cari Nama atau ASV"
          )
        )
      ),

      textOutput("bio_summary"),

      div(
        class = "section-box",

        h3("Log2 Fold Change Kandidat"),

        plotOutput(
          "bio_plot",
          height = "700px"
        ),

        p(
          "Log2FC berasal dari model DESeq2 global,
          bukan pengujian setiap kedalaman."
        )
      ),

      div(
        class = "section-box",

        h3("Profil Kandidat Berdasarkan Kedalaman"),

        radioButtons(
          "bio_metric",
          "Ukuran yang Ditampilkan",
          choices = c(
            "Kelimpahan Relatif (%)" = "Mean_RA",
            "Prevalensi (%)" = "Prevalensi"
          ),
          inline = TRUE
        ),

        plotOutput(
          "bio_depth_plot",
          height = "700px"
        ),

        DTOutput("bio_depth_table"),

        downloadButton(
          "download_bio_depth",
          "Unduh Profil Kandidat"
        )
      ),

      div(
        class = "section-box",

        h3("Daftar Kandidat dan Literatur"),

        DTOutput("bio_table"),

        downloadButton(
          "download_bio",
          "Unduh Kandidat Bioindikator"
        )
      ),

      info_box(
        "Implikasi Restorasi",
        paste(
          "Kandidat dapat diteliti sebagai penanda",
          "perubahan lingkungan dan kondisi tanah",
          "referensi. Keberhasilan restorasi tetap",
          "memerlukan pengukuran lingkungan dan",
          "validasi menggunakan sampel independen."
        )
      )
    ),

    # ========================================================
    # TAB 5. METODOLOGI DAN EDUKASI
    # ========================================================

    tabPanel(
      "Metodologi & Edukasi",

      br(),

      h2("Alur Penelitian"),

      div(
        class = "section-box",

        tags$ol(

          tags$li(
            "Pengumpulan data 16S rRNA dari NCBI SRA."
          ),

          tags$li(
            "Quality Control, filtering, dan trimming."
          ),

          tags$li(
            "Denoising DADA2 dan penghapusan chimera."
          ),

          tags$li(
            "Identifikasi taksonomi menggunakan SILVA."
          ),

          tags$li(
            "Prefiltering dan pemodelan DESeq2."
          ),

          tags$li(
            "Visualisasi PCA, Volcano Plot dan Heatmap."
          ),

          tags$li(
            "Analisis kelimpahan relatif dan bioindikator."
          ),

          tags$li(
            "Visualisasi interaktif menggunakan R Shiny."
          )
        )
      ),

      h2("Istilah dan Rumus"),

      materi(
        "1. ASV",
        paste(
          "ASV merupakan varian sekuens DNA",
          "hasil denoising. ASV bukan jumlah spesies."
        )
      ),

      materi(
        "2. Phred Quality Score",
        "Probabilitas kesalahan pembacaan basa DNA.",
        "$$P(error)=10^{-Q/10}$$",
        "Q30 memiliki probabilitas kesalahan nominal 0.1%."
      ),

      materi(
        "3. Distribusi Poisson",
        "Distribusi data cacah dengan mean dan varians sama.",
        "$$E(X)=Var(X)=\\lambda$$",
        "Jika lambda = 30, mean dan varians = 30."
      ),

      materi(
        "4. Binomial Negatif",
        "Distribusi data cacah yang mengakomodasi overdispersion.",
        "$$Var(K)=\\mu+\\alpha\\mu^2$$",
        "Mean 30 dan dispersi 0.8 menghasilkan varians 750."
      ),

      materi(
        "5. Normalisasi DESeq2",
        "Menyesuaikan perbedaan skala count antarsampel.",
        "$$K_{ij}^{norm}=\\frac{K_{ij}}{s_j}$$",
        "Count 1000 dan size factor 2 menghasilkan 500."
      ),

      materi(
        "6. Model DESeq2",
        paste(
          "Desain ~ Depth + Fire membandingkan",
          "kondisi tanah dengan memperhitungkan",
          "perbedaan kedalaman."
        ),
        paste0(
          "$$\\log_2(q_{ij})=",
          "\\beta_{i0}+\\beta_{i1}D_{1j}+",
          "\\beta_{i2}D_{2j}+\\beta_{i3}Fire_j$$"
        )
      ),

      materi(
        "7. Log2 Fold Change",
        "Menunjukkan arah dan besar perbedaan kelimpahan.",
        "$$\\log_2FC=\\log_2\\left(\\frac{q_B}{q_C}\\right)$$",
        "Log2FC +1 berarti dua kali; -1 berarti setengah."
      ),

      materi(
        "8. Wald Test",
        "Menguji apakah koefisien model berbeda dari nol.",
        "$$W=\\frac{\\hat{\\beta}}{SE(\\hat{\\beta})}$$"
      ),

      materi(
        "9. Adjusted p-value",
        paste(
          "Nilai p dikoreksi dengan metode",
          "Benjamini-Hochberg untuk pengujian berganda."
        ),
        "$$FDR=E\\left[\\frac{V}{\\max(R,1)}\\right]$$"
      ),

      materi(
        "10. VST",
        paste(
          "Transformasi untuk mengurangi hubungan",
          "antara rata-rata dan varians count.",
          "Digunakan pada PCA dan Heatmap."
        )
      ),

      materi(
        "11. PCA",
        "Merangkum variasi data menjadi komponen utama.",
        "$$EV_k=\\frac{\\lambda_k}{\\sum_j\\lambda_j}\\times100\\%$$",
        paste0(
          "PC1 dan PC2 menjelaskan ",
          round(sum(d$pca_variance[1:2]), 1),
          "% variasi data PCA."
        )
      ),

      materi(
        "12. Volcano Plot",
        "Menampilkan besar perbedaan dan bukti statistik.",
        "$$x=\\log_2FC,\\quad y=-\\log_{10}(padj)$$"
      ),

      materi(
        "13. Row Z-score",
        "Menunjukkan posisi nilai VST terhadap rata-rata ASV.",
        "$$Z_{ij}=\\frac{X_{ij}-\\bar X_i}{s_i}$$"
      ),

      materi(
        "14. Euclidean Distance",
        "Mengukur jarak antara dua profil data.",
        "$$d(a,b)=\\sqrt{\\sum_k(a_k-b_k)^2}$$"
      ),

      materi(
        "15. Relative Abundance",
        "Persentase reads suatu ASV dalam satu sampel.",
        "$$RA_{ij}=\\frac{K_{ij}}{\\sum_kK_{kj}}\\times100\\%$$",
        "500 dari 50000 reads menghasilkan 1%."
      ),

      materi(
        "16. Agregasi Taksonomi",
        "Menjumlahkan RA dari kelompok taksonomi yang sama.",
        "$$RA_{tj}=\\sum_{i\\in t}RA_{ij}$$",
        "10% + 8% + 5% = 23%."
      ),

      materi(
        "17. Prevalensi",
        "Persentase sampel yang mendeteksi mikroorganisme.",
        "$$Prev=\\frac{n_{terdeteksi}}{n_{sampel}}\\times100\\%$$",
        "3 dari 4 sampel menghasilkan prevalensi 75%."
      ),

      materi(
        "18. Selisih Kelimpahan Relatif",
        "Membandingkan rata-rata RA Burned dan Control.",
        "$$\\Delta RA=\\overline{RA}_B-\\overline{RA}_C$$",
        "30% dikurangi 10% menghasilkan 20 poin persentase."
      ),

      div(
        class = "section-box",

        h3("Keterbatasan Penelitian"),

        tags$ul(

          tags$li(
            "Data observasional tidak membuktikan sebab-akibat."
          ),

          tags$li(
            "Model galat sekuensing menggunakan
            probabilitas nominal Phred."
          ),

          tags$li(
            "DESeq2 tidak menguji interaksi
            kondisi kebakaran dan kedalaman."
          ),

          tags$li(
            "Estimasi Log2FC belum menggunakan lfcShrink."
          ),

          tags$li(
            "Data 16S rRNA tidak mengukur
            jumlah sel dan aktivitas metabolisme langsung."
          ),

          tags$li(
            "Kandidat bioindikator belum divalidasi
            menggunakan dataset independen."
          )
        )
      )
    )
  ),

  div(
    class = "footer",
    p("PeatBio | Kelompok 7 Bioinformatika | 2026")
  )
)

# ============================================================
# C. SERVER
# ============================================================

server <- function(input, output, session) {

  # ==========================================================
  # C.1 BERANDA
  # ==========================================================

  output$temuan_utama <- renderText({

    paste0(
      "Dari ", nrow(d$results),
      " ASV yang dianalisis, ",
      nrow(hasil_awal),
      " memenuhi kriteria DESeq2. ",
      sum(hasil_awal$log2FoldChange > 0),
      " memiliki estimasi kelimpahan lebih tinggi dan ",
      sum(hasil_awal$log2FoldChange < 0),
      " lebih rendah pada tanah terbakar."
    )
  })

  output$dominan_global <- renderTable({

    d$phylum %>%
      filter(Taxon != "Lainnya") %>%
      group_by(Taxon) %>%
      summarise(
        Mean_RA = mean(Abundance),
        .groups = "drop"
      ) %>%
      arrange(desc(Mean_RA)) %>%
      head(5)

  }, digits = 3)

  output$distribusi_sampel <- renderTable({

    tab <- table(
      d$metadata$Fire,
      d$metadata$Depth
    )

    rownames(tab) <- unname(
      label_fire[rownames(tab)]
    )

    colnames(tab) <- unname(
      label_depth[colnames(tab)]
    )

    addmargins(tab)

  }, rownames = TRUE)

  output$informasi_dataset <- renderTable({

    data.frame(

      Keterangan = c(
        "BioProject",
        "Jenis data",
        "Jumlah sampel",
        "ASV bersih",
        "Total reads",
        "Desain model"
      ),

      Informasi = c(
        d$info$bioproject,
        "16S rRNA amplicon",
        nrow(d$metadata),
        d$n_asv_clean,
        d$total_reads,
        d$info$design
      )
    )
  })

  # ==========================================================
  # C.2 EKSPLORASI MIKROBIOMA
  # ==========================================================

  explore_all <- reactive({

    req(input$explore_rank, input$explore_depth)

    df <- if (input$explore_rank == "phylum") {
      d$profil_phylum
    } else {
      d$profil_taxonomy
    }

    df %>%
      filter(Depth == input$explore_depth)
  })

  explore_data <- reactive({

    explore_all() %>%
      filter(Fire == input$explore_fire) %>%
      arrange(desc(Mean_RA), Taxon)
  })

  explore_top <- reactive({

    explore_data() %>%
      filter(Mean_RA > 0) %>%
      head(as.integer(input$explore_n))
  })

  # ----------------------------------------------------------
  # Ilustrasi penampang tanah interaktif
  # ----------------------------------------------------------

  output$soil_profile <- renderPlot({

    req(input$explore_fire, input$explore_depth)

    terbakar <- input$explore_fire == "Burned"

    tanah <- data.frame(
      xmin = 0.5,
      xmax = 2.5,
      ymin = -c(25, 50, 75, 100),
      ymax = -c(0, 25, 50, 75),
      Warna = if (terbakar) {
        c("#604534", "#533B2C", "#463025", "#35251E")
      } else {
        c("#92704D", "#765437", "#573D2B", "#422E22")
      }
    )

    lapisan <- data.frame(
      Depth = names(label_depth),
      Minimum = c(0, 35, 95),
      Maximum = c(5, 40, 100),
      Label = unname(label_depth)
    )

    lapisan$Tengah <- (
      lapisan$Minimum + lapisan$Maximum
    ) / 2

    lapisan$Warna <- ifelse(
      lapisan$Depth == input$explore_depth,
      "#F4D35E",
      "#AE9272"
    )

    # Tekstur hanya untuk ilustrasi

    tekstur <- data.frame(
      x = 0.55 + ((seq_len(300) * 37) %% 190) / 100,
      y = -(0.5 + ((seq_len(300) * 43) %% 990) / 10)
    )

    p_soil <- ggplot() +

      geom_rect(
        data = tanah,
        aes(
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax,
          fill = Warna
        )
      ) +

      geom_point(
        data = tekstur,
        aes(x, y),
        color = "#C8AB87",
        size = 0.8,
        alpha = 0.25
      ) +

      annotate(
        "rect",
        xmin = 0.5,
        xmax = 2.5,
        ymin = 0,
        ymax = 2,
        fill = if (terbakar) "#292524" else "#688D42"
      ) +

      geom_rect(
        data = lapisan,
        aes(
          xmin = 0.5,
          xmax = 2.5,
          ymin = -Maximum,
          ymax = -Minimum,
          fill = Warna
        ),
        color = "#E8D7B6"
      ) +

      scale_fill_identity() +

      geom_segment(
        data = lapisan,
        aes(
          x = 2.5,
          xend = 2.75,
          y = -Tengah,
          yend = -Tengah
        ),
        color = "grey40"
      ) +

      geom_text(
        data = lapisan,
        aes(
          x = 2.8,
          y = -Tengah,
          label = Label
        ),
        hjust = 0,
        size = 3.5
      )

    # Vegetasi permukaan tanah

    vegetasi <- data.frame(
      x = if (terbakar) {
        c(0.8, 1.5, 2.2)
      } else {
        seq(0.6, 2.4, length.out = 15)
      }
    )

    vegetasi$tinggi <- rep(
      c(8, 13, 10, 15),
      length.out = nrow(vegetasi)
    )

    p_soil +

      geom_segment(
        data = vegetasi,
        aes(
          x = x,
          xend = x,
          y = 2,
          yend = tinggi
        ),
        color = if (terbakar) "#292524" else "#527A36",
        linewidth = if (terbakar) 2 else 0.8
      ) +

      geom_segment(
        data = vegetasi,
        aes(
          x = x,
          xend = x - 0.12,
          y = tinggi - 4,
          yend = tinggi
        ),
        color = if (terbakar) "#292524" else "#789B48"
      ) +

      scale_y_continuous(
        breaks = -seq(0, 100, 20),
        labels = seq(0, 100, 20),
        limits = c(-105, 18)
      ) +

      scale_x_continuous(
        breaks = NULL,
        limits = c(0, 4.5)
      ) +

      labs(
        title = label_fire[input$explore_fire],
        subtitle = paste(
          "Terpilih:",
          label_depth[input$explore_depth]
        ),
        x = NULL,
        y = "Kedalaman (cm)"
      ) +

      theme_minimal() +

      theme(
        panel.grid = element_blank(),
        plot.title = element_text(
          hjust = 0.5,
          face = "bold"
        ),
        plot.subtitle = element_text(hjust = 0.5)
      )

  }, res = 100)

  # Klik lapisan tanah

  observeEvent(input$soil_click, {

    klik <- input$soil_click

    req(
      is.finite(klik$x),
      is.finite(klik$y)
    )

    if (klik$x < 0.5 || klik$x > 2.5) {
      return()
    }

    kedalaman <- -klik$y

    pilihan <- case_when(
      kedalaman >= 0 & kedalaman <= 5 ~ "0_5",
      kedalaman >= 35 & kedalaman <= 40 ~ "35_40",
      kedalaman >= 95 & kedalaman <= 100 ~ "95_100",
      TRUE ~ NA_character_
    )

    if (!is.na(pilihan)) {

      updateSelectInput(
        session,
        "explore_depth",
        selected = pilihan
      )
    }
  })

  output$explore_info <- renderText({

    df <- explore_data()

    jumlah <- sum(
      d$metadata$Fire == input$explore_fire &
      d$metadata$Depth == input$explore_depth
    )

    paste0(
      label_fire[input$explore_fire],
      " | ",
      label_depth[input$explore_depth],
      " | ",
      jumlah,
      " sampel | ",
      sum(df$Mean_RA > 0),
      " kelompok taksonomi terdeteksi."
    )
  })

  output$explore_plot <- renderPlot({

    df <- explore_top()

    validate(
      need(nrow(df) > 0, "Tidak ada data.")
    )

    ggplot(
      df,
      aes(
        x = Mean_RA,
        y = reorder(Taxon, Mean_RA)
      )
    ) +
      geom_col(
        fill = warna_fire[input$explore_fire]
      ) +
      geom_text(
        aes(label = sprintf("%.2f%%", Mean_RA)),
        hjust = -0.1,
        size = 3.5
      ) +
      scale_x_continuous(
        expand = expansion(mult = c(0, 0.25))
      ) +
      labs(
        x = "Rata-rata Kelimpahan Relatif (%)",
        y = NULL
      ) +
      theme_bw()

  }, res = 100)

  output$explore_interpretasi <- renderText({

    df <- explore_top()

    validate(
      need(nrow(df) > 0, "Tidak ada data.")
    )

    paste0(
      "Kelompok paling dominan adalah ",
      df$Taxon[1], " sebesar ",
      round(df$Mean_RA[1], 2),
      "%. Kelompok ini ditemukan pada ",
      df$Jumlah_terdeteksi[1], " dari ",
      df$Jumlah_sampel[1], " sampel."
    )
  })

  # Perbandingan kondisi

  explore_compare <- reactive({

    explore_all() %>%
      select(Taxon, Fire, Mean_RA) %>%
      pivot_wider(
        names_from = Fire,
        values_from = Mean_RA
      ) %>%
      mutate(Selisih = Burned - Control) %>%
      arrange(desc(abs(Selisih)))
  })

  output$compare_plot <- renderPlot({

    df <- head(explore_compare(), 5) %>%
      select(Taxon, Control, Burned) %>%
      pivot_longer(
        cols = c(Control, Burned),
        names_to = "Fire",
        values_to = "Mean_RA"
      )

    validate(
      need(nrow(df) > 0, "Tidak ada data.")
    )

    ggplot(
      df,
      aes(
        x = Mean_RA,
        y = reorder(Taxon, Mean_RA, FUN = max),
        fill = Fire
      )
    ) +
      geom_col(position = "dodge") +
      scale_fill_manual(
        values = warna_fire,
        labels = label_fire
      ) +
      labs(
        x = "Kelimpahan Relatif (%)",
        y = NULL,
        fill = "Kondisi"
      ) +
      theme_bw() +
      theme(legend.position = "bottom")

  }, res = 100)

  output$compare_interpretasi <- renderText({

    df <- explore_compare()

    validate(
      need(nrow(df) > 0, "Tidak ada data.")
    )

    paste0(
      "Perbedaan terbesar terdapat pada ",
      df$Taxon[1], ": ",
      round(df$Burned[1], 2),
      "% pada Burned dan ",
      round(df$Control[1], 2),
      "% pada Control. Selisihnya ",
      round(abs(df$Selisih[1]), 2),
      " poin persentase."
    )
  })

  explore_table_data <- reactive({

    df <- explore_data()

    if (isTRUE(input$detected_only)) {
      df <- df %>% filter(Mean_RA > 0)
    }

    df
  })

  output$explore_table <- renderDT({

    buat_tabel(explore_table_data()) %>%
      formatRound(
        c("Mean_RA", "SD_RA", "Prevalensi"),
        3
      )
  })

  output$download_explore <- unduh_csv(
    "Profil_Mikrobioma",
    explore_table_data
  )

  # ==========================================================
  # C.3 FILTER DESEQ2
  # ==========================================================

  observeEvent(input$reset, {

    updateSliderInput(session, "padj", value = 0.05)
    updateSliderInput(session, "lfc", value = 1)
    updateSliderInput(session, "nheat", value = 30)
  })

  hasil_reaktif <- reactive({

    d$results %>%
      mutate(
        Status = case_when(

          !is.finite(padj) |
            !is.finite(log2FoldChange) ~
            "Tidak dievaluasi",

          padj < input$padj &
            log2FoldChange > 0 &
            log2FoldChange >= input$lfc ~
            "Naik di Burned",

          padj < input$padj &
            log2FoldChange < 0 &
            log2FoldChange <= -input$lfc ~
            "Turun di Burned",

          TRUE ~ "NS"
        )
      )
  })

  output$ringkasan <- renderPrint({

    df <- hasil_reaktif()

    cat("Total ASV:", nrow(df), "\n\n")

    cat(
      "Naik di Burned:",
      sum(df$Status == "Naik di Burned"),
      "\n"
    )

    cat(
      "Turun di Burned:",
      sum(df$Status == "Turun di Burned"),
      "\n"
    )

    cat(
      "Tidak memenuhi:",
      sum(df$Status == "NS"),
      "\n"
    )

    cat(
      "Tidak dievaluasi:",
      sum(df$Status == "Tidak dievaluasi"),
      "\n"
    )

    cat(
      "Total memenuhi:",
      sum(df$Status %in% STATUS_SIG)
    )
  })

  # ==========================================================
  # C.4 PCA
  # ==========================================================

  output$pca_plot <- renderPlot({

    df <- filter_data(
      d$pca,
      input$pca_fire,
      input$pca_depth
    )

    validate(
      need(nrow(df) > 0, "Tidak ada sampel.")
    )

    ggplot(
      df,
      aes(
        PC1,
        PC2,
        color = Fire,
        shape = Depth
      )
    ) +
      geom_point(size = 4) +
      scale_color_manual(
        values = warna_fire,
        labels = label_fire
      ) +
      scale_shape_manual(
        values = c(
          "0_5" = 16,
          "35_40" = 17,
          "95_100" = 15
        ),
        labels = label_depth
      ) +
      coord_cartesian(
        xlim = range(d$pca$PC1),
        ylim = range(d$pca$PC2)
      ) +
      labs(
        title = "PCA Mikrobioma Tanah Gambut",
        x = paste0(
          "PC1 (", d$pca_variance[1], "%)"
        ),
        y = paste0(
          "PC2 (", d$pca_variance[2], "%)"
        ),
        color = "Kondisi",
        shape = "Kedalaman"
      ) +
      theme_bw() +
      theme(legend.position = "bottom")

  }, res = 100)

  output$pca_interpretasi <- renderText({

    paste0(
      "PC1 dan PC2 menjelaskan ",
      round(sum(d$pca_variance[1:2]), 1),
      "% variasi data PCA. Pemisahan titik secara visual ",
      "belum membuktikan signifikansi statistik."
    )
  })

  # ==========================================================
  # C.5 VOLCANO PLOT
  # ==========================================================

  output$volcano_plot <- renderPlot({

    df <- hasil_reaktif() %>%
      filter(
        is.finite(padj),
        is.finite(log2FoldChange)
      ) %>%
      mutate(
        NegLogP = -log10(
          pmax(padj, .Machine$double.xmin)
        )
      )

    validate(
      need(nrow(df) > 0, "Tidak ada data.")
    )

    ggplot(
      df,
      aes(
        x = log2FoldChange,
        y = NegLogP,
        color = Status
      )
    ) +
      geom_point(size = 2.5, alpha = 0.8) +
      geom_hline(
        yintercept = -log10(input$padj),
        linetype = "dashed"
      ) +
      geom_vline(
        xintercept = c(-input$lfc, input$lfc),
        linetype = "dashed"
      ) +
      scale_color_manual(values = warna_status) +
      labs(
        title = "Volcano Plot: Burned vs Control",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value"
      ) +
      theme_bw() +
      theme(legend.position = "bottom")

  }, res = 100)

  output$volcano_interpretasi <- renderText({

    df <- hasil_reaktif()

    paste0(
      sum(df$Status == "Naik di Burned"),
      " ASV memiliki estimasi kelimpahan lebih tinggi dan ",
      sum(df$Status == "Turun di Burned"),
      " lebih rendah pada Burned berdasarkan filter."
    )
  })

  # ==========================================================
  # C.6 CLUSTERED HEATMAP
  # ==========================================================

  output$heatmap_plot <- renderPlot({

    ids <- hasil_reaktif() %>%
      filter(Status %in% STATUS_SIG) %>%
      arrange(padj) %>%
      head(input$nheat) %>%
      pull(ASV)

    ids <- intersect(ids, rownames(d$vst))

    validate(
      need(length(ids) > 0, "Tidak ada ASV terpilih.")
    )

    mat <- as.matrix(
      d$vst[ids, , drop = FALSE]
    )

    valid <- apply(
      mat,
      1,
      function(x) {
        all(is.finite(x)) &&
          is.finite(sd(x)) &&
          sd(x) > 0
      }
    )

    mat <- mat[valid, , drop = FALSE]

    validate(
      need(nrow(mat) > 0, "Variasi ASV tidak mencukupi.")
    )

    # Row Z-score seluruh sampel

    mat_z <- t(scale(t(mat)))

    batas <- max(abs(mat_z))

    validate(
      need(
        is.finite(batas) && batas > 0,
        "Nilai Z-score tidak valid."
      )
    )

    # Filter sampel

    meta <- filter_data(
      d$metadata,
      input$heat_fire,
      input$heat_depth
    )

    mat_z <- mat_z[
      , rownames(meta), drop = FALSE
    ]

    validate(
      need(ncol(mat_z) >= 2, "Sampel tidak mencukupi.")
    )

    ann <- as.data.frame(
      meta[, c("Fire", "Depth"), drop = FALSE]
    )

    ann$Fire <- factor(
      ann$Fire,
      levels = names(warna_fire)
    )

    ann$Depth <- factor(
      ann$Depth,
      levels = names(warna_depth)
    )

    hm <- pheatmap::pheatmap(

      mat_z,

      scale = "none",

      annotation_col = ann,

      annotation_colors = list(
        Fire = warna_fire,
        Depth = warna_depth
      ),

      cluster_rows = nrow(mat_z) >= 2,
      cluster_cols = ncol(mat_z) >= 2,

      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean",
      clustering_method = "complete",

      color = colorRampPalette(
        c("navy", "white", "firebrick3")
      )(100),

      breaks = seq(
        -batas,
        batas,
        length.out = 101
      ),

      border_color = NA,
      fontsize_row = 8,
      fontsize_col = 8,
      angle_col = "90",
      silent = TRUE
    )

    grid::grid.newpage()
    grid::grid.draw(hm$gtable)

  }, res = 100, execOnResize = TRUE)

  # ==========================================================
  # C.7 TABEL TAKSONOMI
  # ==========================================================

  tabel_deseq <- reactive({

    df <- hasil_reaktif()

    if (isTRUE(input$signifikan)) {

      df <- df %>%
        filter(Status %in% STATUS_SIG)
    }

    df %>%
      select(
        ASV, Nama, Rank, Phylum,
        baseMean, log2FoldChange,
        padj, Status
      ) %>%
      arrange(padj)
  })

  output$tabel_taksa <- renderDT({

    buat_tabel(tabel_deseq()) %>%
      formatRound(
        c("baseMean", "log2FoldChange"),
        3
      ) %>%
      formatSignif("padj", 4)
  })

  output$download_deseq <- unduh_csv(
    "DESeq2",
    tabel_deseq
  )

  # ==========================================================
  # C.8 RELATIVE ABUNDANCE
  # ==========================================================

  output$relative_plot <- renderPlot({

    req(input$ra_rank, input$ra_jenis)

    df_all <- if (input$ra_rank == "phylum") {
      d$phylum
    } else {
      d$taxonomy
    }

    df <- filter_data(
      df_all,
      input$ra_fire,
      input$ra_depth
    )

    validate(
      need(nrow(df) > 0, "Tidak ada data.")
    )

    if (input$ra_jenis == "kelompok") {

      df_mean <- df %>%
        group_by(Fire, Depth, Taxon) %>%
        summarise(
          Abundance = mean(Abundance),
          .groups = "drop"
        )

      p <- ggplot(
        df_mean,
        aes(Fire, Abundance, fill = Taxon)
      ) +
        geom_col(width = 0.8) +
        facet_wrap(
          ~ Depth,
          labeller = labeller(
            Depth = label_depth
          )
        ) +
        scale_x_discrete(labels = label_fire)

    } else {

      p <- ggplot(
        df,
        aes(SampleLabel, Abundance, fill = Taxon)
      ) +
        geom_col(width = 0.9) +
        facet_grid(
          . ~ Fire + Depth,
          scales = "free_x",
          space = "free_x",
          labeller = labeller(
            Fire = label_fire,
            Depth = label_depth
          )
        ) +
        theme(
          axis.text.x = element_text(
            angle = 90,
            hjust = 1
          )
        )
    }

    p +
      scale_fill_manual(
        values = warna_taksa(df_all$Taxon)
      ) +
      labs(
        title = "Komposisi Mikrobioma Tanah Gambut",
        x = NULL,
        y = "Kelimpahan Relatif (%)",
        fill = "Taksonomi"
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        axis.text.x = element_text(
          angle = if (input$ra_jenis == "sampel") 90 else 0,
          hjust = if (input$ra_jenis == "sampel") 1 else 0.5
        )
      )

  }, res = 100)

  # ==========================================================
  # C.9 BIOINDIKATOR
  # ==========================================================

  bio_filtered <- reactive({

    df <- bio_final

    if (input$bio_category != "all") {

      df <- df %>%
        filter(Kategori == input$bio_category)
    }

    kata <- trimws(input$bio_search)

    if (nzchar(kata)) {

      df <- df[
        grepl(
          tolower(kata),
          tolower(paste(df$Nama, df$ASV)),
          fixed = TRUE
        ),
        , drop = FALSE
      ]
    }

    df
  })

  bio_profil <- reactive({

    df <- d$bio_depth %>%
      filter(ASV %in% bio_filtered()$ASV)

    filter_data(
      df,
      depth = input$bio_depth
    )
  })

  bio_display <- reactive({

    ids <- bio_profil() %>%
      filter(Mean_RA > 0) %>%
      pull(ASV) %>%
      unique()

    bio_filtered() %>%
      filter(ASV %in% ids)
  })

  output$bio_summary <- renderText({

    paste0(
      nrow(bio_display()),
      " kandidat global terdeteksi berdasarkan pilihan. ",
      "Log2FC dan adjusted p-value berasal dari DESeq2 global."
    )
  })

  output$bio_plot <- renderPlot({

    df <- bio_display() %>%
      mutate(
        Label_plot = paste(ASV, Nama, sep = " - ")
      )

    validate(
      need(nrow(df) > 0, "Tidak ada kandidat.")
    )

    ggplot(
      df,
      aes(
        log2FoldChange,
        reorder(Label_plot, log2FoldChange),
        fill = Kategori
      )
    ) +
      geom_col() +
      geom_vline(
        xintercept = 0,
        linetype = "dashed"
      ) +
      scale_fill_manual(values = warna_bio) +
      labs(
        x = "Log2 Fold Change",
        y = NULL,
        fill = "Kategori"
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        axis.text.y = element_text(size = 8)
      )

  }, res = 100)

  output$bio_depth_plot <- renderPlot({

    req(input$bio_metric)

    df <- bio_profil() %>%
      filter(ASV %in% bio_display()$ASV) %>%
      mutate(
        Nilai = .data[[input$bio_metric]],
        Label = paste(ASV, Nama, sep = " - ")
      )

    validate(
      need(nrow(df) > 0, "Tidak ada kandidat.")
    )

    ggplot(
      df,
      aes(
        Nilai,
        reorder(Label, Nilai, FUN = max),
        fill = Fire
      )
    ) +
      geom_col(position = "dodge") +
      facet_wrap(
        ~ Depth,
        labeller = labeller(
          Depth = label_depth
        )
      ) +
      scale_fill_manual(
        values = warna_fire,
        labels = label_fire
      ) +
      labs(
        x = if (input$bio_metric == "Mean_RA") {
          "Kelimpahan Relatif (%)"
        } else {
          "Prevalensi (%)"
        },
        y = NULL,
        fill = "Kondisi"
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        axis.text.y = element_text(size = 7)
      )

  }, res = 100)

  output$bio_depth_table <- renderDT({

    buat_tabel(bio_profil()) %>%
      formatRound(
        c("Mean_RA", "Prevalensi"),
        3
      )
  })

  output$bio_table <- renderDT({

    df <- bio_display() %>%
      select(
        ASV,
        Nama,
        Rank,
        log2FoldChange,
        padj,
        Kategori,
        Fungsi_ekologis,
        Hubungan_lingkungan,
        Implikasi_restorasi,
        Referensi
      )

    kol_lit <- c(
      "Fungsi_ekologis",
      "Hubungan_lingkungan",
      "Implikasi_restorasi",
      "Referensi"
    )

    for (k in kol_lit) {

      kosong <- is.na(df[[k]]) |
        !nzchar(trimws(df[[k]]))

      df[[k]][kosong] <- "Belum tersedia"
    }

    buat_tabel(df) %>%
      formatRound("log2FoldChange", 3) %>%
      formatSignif("padj", 4)
  })

  output$download_bio <- unduh_csv(
    "Kandidat_Bioindikator",
    bio_display
  )

  output$download_bio_depth <- unduh_csv(
    "Profil_Bioindikator",
    bio_profil
  )
}

# ============================================================
# D. MENJALANKAN APLIKASI
# ============================================================

shinyApp(ui = ui, server = server)

)---"

# Menyimpan kode aplikasi
writeLines(
  app_code,
  "app/app.R",
  useBytes = TRUE
)

# Memeriksa sintaks
invisible(
  parse(file = "app/app.R")
)
