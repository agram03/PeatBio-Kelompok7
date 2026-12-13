
# ---- setup ----
knitr::opts_chunk$set(
  echo = TRUE,
  warning = FALSE,
  message = FALSE,
  fig.align = "center",
  fig.width = 8,
  fig.height = 5,
  out.width = "85%",
  dpi = 300
)

# ---- pemanggilan-package ----
# Pengambilan metadata
library(rentrez)

# Preprocessing data bioinformatika
library(Biostrings)
library(ShortRead)
library(dada2)

# Pengelolaan data mikrobioma
library(phyloseq)

# Analisis statistik
library(DESeq2)

# Pengolahan data
library(dplyr)
library(tidyr)

# Visualisasi data
library(ggplot2)
library(ggrepel)
library(pheatmap)

# Penyajian tabel
library(knitr)

# Pengaturan random seed
set.seed(123)

# ---- membuat-folder ----
# Menentukan lokasi folder utama
dir_raw <- "data/raw_fastq"
dir_out <- "output"
dir_fig <- "output/figures"

# Daftar folder penelitian
folder <- c(
  "data",
  dir_raw,
  "metadata",
  "reference",
  "processed_data",
  dir_out,
  "scripts",
  dir_fig,
  "reports",
  "app",
  "app/data"
)

# Membuat folder apabila belum tersedia
for (f in folder) {
  if (!dir.exists(f)) {
    dir.create(
      f,
      showWarnings = FALSE,
      recursive = TRUE
    )
  }
}

# Memeriksa keberadaan seluruh folder
if (!all(dir.exists(folder))) {
  stop("Terdapat folder penelitian yang gagal dibuat.")
}

# Menampilkan struktur dan status folder
struktur_folder <- data.frame(
  Folder = folder,

  Fungsi = c(
    "Menyimpan data penelitian",
    "Menyimpan data FASTQ mentah",
    "Menyimpan informasi sampel",
    "Menyimpan database referensi taksonomi SILVA",
    "Menyimpan hasil preprocessing",
    "Menyimpan hasil analisis statistik",
    "Menyimpan kode R",
    "Menyimpan grafik hasil analisis",
    "Menyimpan laporan penelitian",
    "Menyimpan aplikasi R Shiny",
    "Menyimpan data RDS untuk aplikasi R Shiny"
  ),

  Status = ifelse(
    dir.exists(folder),
    "Tersedia",
    "Tidak tersedia"
  )
)

knitr::kable(
  struktur_folder,
  row.names = FALSE,
  caption = "Struktur dan Status Folder Penelitian"
)

# ---- lingkungan-komputasi ----
# Informasi perangkat lunak
info_komputasi <- data.frame(
  Komponen = c(
    "Versi R",
    "Sistem Operasi",
    "Platform",
    "Random Seed"
  ),

  Informasi = c(
    R.version.string,
    Sys.info()[["sysname"]],
    R.version$platform,
    "123"
  )
)

knitr::kable(
  info_komputasi,
  row.names = FALSE,
  caption = "Informasi Lingkungan Komputasi"
)

# Package utama penelitian
package_utama <- c(
  "rentrez",
  "Biostrings",
  "ShortRead",
  "dada2",
  "phyloseq",
  "DESeq2",
  "dplyr",
  "tidyr",
  "ggplot2",
  "ggrepel",
  "pheatmap"
)

# Informasi versi package
versi_package <- data.frame(
  Package = package_utama,
  Versi = sapply(
    package_utama,
    function(p) as.character(packageVersion(p))
  )
)

knitr::kable(
  versi_package,
  row.names = FALSE,
  caption = "Versi Package Utama Penelitian"
)

# Menyimpan informasi lingkungan komputasi
write.csv(
  versi_package,
  file.path(dir_out, "versi_package.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(dir_out, "session_info.txt")
)

# ---- sumber-dataset ----
# Nomor akses BioProject
bioproject <- "PRJNA772087"

# Informasi sumber dataset
sumber_dataset <- data.frame(
  Keterangan = c(
    "BioProject",
    "Sumber data",
    "Jenis data",
    "Objek penelitian",
    "Lokasi penelitian",
    "Jenis sekuensing yang dipilih",
    "Target gen",
    "Kondisi sampel",
    "Kedalaman tanah",
    "Jumlah sampel yang direncanakan",
    "Publikasi terkait"
  ),

  Informasi = c(
    bioproject,
    "NCBI Sequence Read Archive (SRA)",
    "Data sekunder",
    "Mikrobioma tanah gambut tropis",
    "Brunei Darussalam",
    "16S rRNA amplicon sequencing",
    "Gen 16S rRNA",
    "Burned dan Control",
    "0-5 cm, 35-40 cm, dan 95-100 cm",
    "24 sampel",
    "Bandla et al. (2024)"
  )
)

knitr::kable(
  sumber_dataset,
  row.names = FALSE,
  caption = "Informasi Sumber Dataset Penelitian"
)

# ---- pengambilan-metadata ----
# Lokasi penyimpanan metadata
runinfo_file <- file.path(
  "data",
  "metadata_runinfo.csv"
)

# Mengatur batas waktu koneksi
options(timeout = 3600)

# Memeriksa apakah metadata sudah tersedia
metadata_baru <- !file.exists(runinfo_file)

if (metadata_baru) {

  # Mencari data SRA berdasarkan BioProject
  search_results <- rentrez::entrez_search(
    db = "sra",
    term = bioproject,
    retmax = 1000
  )

  # Memastikan data ditemukan
  if (length(search_results$ids) == 0) {
    stop(
      "Data SRA tidak ditemukan untuk BioProject tersebut."
    )
  }

  # Memastikan seluruh record pencarian diperoleh
  if (search_results$count >
      length(search_results$ids)) {

    stop(
      "Hasil pencarian belum lengkap. Periksa retmax atau gunakan pagination."
    )
  }

  # Mengambil informasi RunInfo dari NCBI
  raw_metadata <- rentrez::entrez_fetch(
    db = "sra",
    id = search_results$ids,
    rettype = "runinfo",
    retmode = "text"
  )

  # Mengubah metadata menjadi data frame
  metadata <- read.csv(
    text = raw_metadata,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  sumber_metadata <- "NCBI SRA"

} else {

  # Membaca metadata yang sudah tersimpan
  metadata <- read.csv(
    runinfo_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  sumber_metadata <- "File CSV lokal"
}

# Memeriksa apakah metadata memiliki data
if (nrow(metadata) == 0) {
  stop("Metadata tidak berisi data.")
}

# Memeriksa kolom penting
kolom_wajib <- c(
  "Run",
  "Experiment",
  "BioSample"
)

kolom_tidak_ada <- setdiff(
  kolom_wajib,
  names(metadata)
)

if (length(kolom_tidak_ada) > 0) {
  stop(
    paste(
      "Kolom metadata tidak ditemukan:",
      paste(kolom_tidak_ada, collapse = ", ")
    )
  )
}

# Menyeragamkan identitas metadata
for (kolom in kolom_wajib) {
  metadata[[kolom]] <- trimws(
    as.character(metadata[[kolom]])
  )
}

# Memeriksa identitas yang kosong
for (kolom in kolom_wajib) {

  if (any(
    is.na(metadata[[kolom]]) |
    metadata[[kolom]] == ""
  )) {

    stop(
      paste(
        "Terdapat identitas kosong pada kolom",
        kolom
      )
    )
  }
}

# Memeriksa format accession sequencing run
if (!all(
  grepl("^(SRR|ERR|DRR)[0-9]+$", metadata$Run)
)) {
  stop("Terdapat format Run accession yang tidak sesuai.")
}

# Memeriksa duplikasi sequencing run
if (anyDuplicated(metadata$Run) > 0) {
  stop("Terdapat sequencing run yang terduplikasi.")
}

# Memeriksa BioProject jika kolom tersedia
if ("BioProject" %in% names(metadata)) {

  proyek_valid <- !is.na(metadata$BioProject) &
    trimws(metadata$BioProject) == bioproject

  if (!all(proyek_valid)) {
    stop("Terdapat metadata yang tidak sesuai dengan BioProject.")
  }
}

# Menyimpan metadata baru setelah validasi
if (metadata_baru) {

  write.csv(
    metadata,
    runinfo_file,
    row.names = FALSE
  )
}

# Menampilkan ringkasan pengambilan metadata
ringkasan_metadata <- data.frame(
  Keterangan = c(
    "BioProject",
    "Sumber metadata",
    "Jumlah baris metadata",
    "Jumlah kolom metadata",
    "Jumlah Run duplikat",
    "Lokasi penyimpanan",
    "Status validasi awal"
  ),

  Hasil = c(
    bioproject,
    sumber_metadata,
    nrow(metadata),
    ncol(metadata),
    sum(duplicated(metadata$Run)),
    runinfo_file,
    "Berhasil"
  )
)

knitr::kable(
  ringkasan_metadata,
  row.names = FALSE,
  caption = "Ringkasan Pengambilan dan Validasi Metadata"
)

# ---- dimensi-struktur-data ----
# Dimensi metadata
dimensi_metadata <- data.frame(
  Keterangan = c(
    "Jumlah baris",
    "Jumlah kolom"
  ),
  Jumlah = c(
    nrow(metadata),
    ncol(metadata)
  )
)

knitr::kable(
  dimensi_metadata,
  row.names = FALSE,
  caption = "Dimensi Metadata Penelitian"
)

# Pemeriksaan struktur setiap variabel
struktur_metadata <- data.frame(
  Variabel = names(metadata),

  Tipe_Data = sapply(
    metadata,
    function(x) paste(class(x), collapse = ", ")
  ),

  Jumlah_Kosong = sapply(
    metadata,
    function(x) {
      sum(is.na(x) | trimws(as.character(x)) == "")
    }
  )
)

# Menampilkan struktur metadata
knitr::kable(
  struktur_metadata,
  row.names = FALSE,
  caption = "Struktur dan Kelengkapan Variabel Metadata",
  longtable = knitr::is_latex_output()
)

# Memilih informasi penting
metadata_ringkas <- metadata %>%
  dplyr::select(
    any_of(c(
      "Run",
      "Experiment",
      "BioSample",
      "SampleName",
      "Sample Name",
      "LibraryStrategy",
      "Assay Type",
      "LibraryLayout",
      "Model",
      "spots"
    ))
  )

# Menampilkan contoh metadata
knitr::kable(
  head(metadata_ringkas, 6),
  row.names = FALSE,
  caption = "Contoh Metadata Penelitian"
)

# ---- karakteristik-sekuensing ----
# Menentukan kolom jenis sekuensing
if ("LibraryStrategy" %in% names(metadata)) {
  kolom_strategy <- "LibraryStrategy"
} else if ("Assay Type" %in% names(metadata)) {
  kolom_strategy <- "Assay Type"
} else {
  stop("Kolom jenis sekuensing tidak ditemukan.")
}

# Fungsi untuk membuat tabel distribusi
ringkas_kategori <- function(x) {

  x <- trimws(as.character(x))

  x[is.na(x) | x == ""] <- "Tidak tersedia"

  hasil <- as.data.frame(
    table(x),
    stringsAsFactors = FALSE
  )

  names(hasil) <- c("Kategori", "Jumlah")

  hasil$Persentase <- round(
    hasil$Jumlah / sum(hasil$Jumlah) * 100,
    2
  )

  hasil <- hasil[
    order(-hasil$Jumlah),
    ,
    drop = FALSE
  ]

  hasil
}

# Jenis sekuensing
jenis_sekuensing <- ringkas_kategori(
  toupper(metadata[[kolom_strategy]])
)

knitr::kable(
  jenis_sekuensing,
  row.names = FALSE,
  caption = "Distribusi Jenis Sekuensing"
)

# Konfigurasi pembacaan DNA
if ("LibraryLayout" %in% names(metadata)) {

  layout_sekuensing <- ringkas_kategori(
    toupper(metadata$LibraryLayout)
  )

  knitr::kable(
    layout_sekuensing,
    row.names = FALSE,
    caption = "Distribusi Konfigurasi Sekuensing"
  )

} else {
  cat("Informasi LibraryLayout tidak tersedia.\n")
}

# Platform sekuensing
if ("Platform" %in% names(metadata)) {

  platform_sekuensing <- ringkas_kategori(
    metadata$Platform
  )

  knitr::kable(
    platform_sekuensing,
    row.names = FALSE,
    caption = "Distribusi Platform Sekuensing"
  )
}

# Instrumen sekuensing
if ("Model" %in% names(metadata)) {

  instrumen_sekuensing <- ringkas_kategori(
    metadata$Model
  )

  knitr::kable(
    instrumen_sekuensing,
    row.names = FALSE,
    caption = "Distribusi Instrumen Sekuensing"
  )
}

# Informasi organisme atau sumber biologis
if ("ScientificName" %in% names(metadata)) {

  organisme_dataset <- ringkas_kategori(
    metadata$ScientificName
  )

  knitr::kable(
    organisme_dataset,
    row.names = FALSE,
    caption = "Informasi Organisme atau Sumber Biologis"
  )
}

# Menghitung jumlah run berdasarkan jenis sekuensing
strategy <- toupper(
  trimws(as.character(metadata[[kolom_strategy]]))
)

jumlah_amplicon <- sum(
  strategy == "AMPLICON",
  na.rm = TRUE
)

jumlah_wgs <- sum(
  strategy == "WGS",
  na.rm = TRUE
)

# ---- jumlah-eksperimen-sampel ----
# Jumlah sequencing run unik
jumlah_run <- length(
  unique(metadata$Run)
)

# Jumlah eksperimen unik
jumlah_experiment <- length(
  unique(metadata$Experiment)
)

# Jumlah BioSample unik
jumlah_biosample <- length(
  unique(metadata$BioSample)
)

# Ringkasan dataset
ringkasan_dataset <- data.frame(
  Keterangan = c(
    "Sequencing Run",
    "SRA Experiment",
    "Sampel Biologis (BioSample)"
  ),

  Jumlah = c(
    jumlah_run,
    jumlah_experiment,
    jumlah_biosample
  )
)

knitr::kable(
  ringkasan_dataset,
  row.names = FALSE,
  caption = "Ringkasan Jumlah Run, Eksperimen, dan BioSample"
)

# Jumlah sequencing run pada setiap BioSample
run_per_biosample <- metadata %>%
  dplyr::group_by(BioSample) %>%
  dplyr::summarise(
    Jumlah_Run = n_distinct(Run),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(Jumlah_Run))

# Distribusi jumlah run per BioSample
distribusi_run_biosample <- run_per_biosample %>%
  dplyr::count(
    Jumlah_Run,
    name = "Jumlah_BioSample"
  )

knitr::kable(
  distribusi_run_biosample,
  row.names = FALSE,
  caption = "Distribusi Jumlah Run pada Setiap BioSample"
)

# Jumlah BioSample dengan lebih dari satu run
biosample_multi_run <- sum(
  run_per_biosample$Jumlah_Run > 1
)

# ---- seleksi-dataset-amplicon ----
# Nomor eksperimen yang digunakan
srx_ids <- paste0(
  "SRX",
  12658941:12658964
)

# Pemeriksaan kolom wajib
kolom_seleksi <- c(
  "Run",
  "Experiment",
  "BioSample",
  "LibraryLayout",
  kolom_strategy
)

kolom_seleksi_hilang <- setdiff(
  kolom_seleksi,
  names(metadata)
)

if (length(kolom_seleksi_hilang) > 0) {
  stop(
    paste(
      "Kolom untuk seleksi tidak ditemukan:",
      paste(kolom_seleksi_hilang, collapse = ", ")
    )
  )
}

# Menyeragamkan jenis sekuensing
strategy <- toupper(
  trimws(as.character(metadata[[kolom_strategy]]))
)

# Menyeragamkan konfigurasi sekuensing
layout <- toupper(
  trimws(as.character(metadata$LibraryLayout))
)

# Seleksi data AMPLICON
data_amplicon <- metadata[
  which(strategy == "AMPLICON"),
  ,
  drop = FALSE
]

# Seleksi AMPLICON paired-end
data_amplicon_paired <- metadata[
  which(
    strategy == "AMPLICON" &
    layout == "PAIRED"
  ),
  ,
  drop = FALSE
]

# Seleksi berdasarkan nomor eksperimen
run_amp <- data_amplicon_paired %>%
  dplyr::filter(
    Experiment %in% srx_ids
  )

# Mengurutkan sesuai nomor eksperimen
run_amp <- run_amp[
  order(match(run_amp$Experiment, srx_ids)),
  ,
  drop = FALSE
]

# Memeriksa eksperimen yang belum ditemukan
srx_hilang <- setdiff(
  srx_ids,
  run_amp$Experiment
)

if (length(srx_hilang) > 0) {
  stop(
    paste(
      "Eksperimen yang belum ditemukan:",
      paste(srx_hilang, collapse = ", ")
    )
  )
}

# Validasi hasil seleksi
stopifnot(
  nrow(run_amp) == 24,
  setequal(run_amp$Experiment, srx_ids),
  !anyDuplicated(run_amp$Experiment),
  !anyDuplicated(run_amp$Run),
  !anyNA(run_amp$BioSample)
)

# Menetapkan metadata terpilih
metadata_terpilih <- run_amp

# Ringkasan tahapan seleksi
ringkasan_seleksi <- data.frame(
  Tahapan = c(
    "Seluruh sequencing run",
    "Data AMPLICON",
    "AMPLICON paired-end",
    "Eksperimen terpilih"
  ),

  Jumlah = c(
    nrow(metadata),
    nrow(data_amplicon),
    nrow(data_amplicon_paired),
    nrow(metadata_terpilih)
  )
)

knitr::kable(
  ringkasan_seleksi,
  row.names = FALSE,
  caption = "Tahapan Seleksi Dataset Penelitian"
)

# ---- informasi-dataset-terpilih ----
# Informasi identitas sampel
informasi_dataset <- metadata_terpilih %>%
  dplyr::select(
    any_of(c(
      "Run",
      "Experiment",
      "BioSample",
      "SampleName",
      "Sample Name"
    ))
  )

knitr::kable(
  informasi_dataset,
  row.names = FALSE,
  caption = "Identitas Dataset Terpilih",
  longtable = knitr::is_latex_output()
)

# Informasi teknis sekuensing
informasi_teknis <- metadata_terpilih %>%
  dplyr::select(
    any_of(c(
      "Run",
      "LibraryStrategy",
      "Assay Type",
      "LibraryLayout",
      "Platform",
      "Model"
    ))
  )

knitr::kable(
  informasi_teknis,
  row.names = FALSE,
  caption = "Karakteristik Sekuensing Dataset Terpilih",
  longtable = knitr::is_latex_output()
)

# Informasi ukuran data sekuensing
informasi_ukuran <- metadata_terpilih %>%
  dplyr::select(
    any_of(c(
      "Run",
      "spots",
      "bases",
      "size_MB"
    ))
  )

if (ncol(informasi_ukuran) > 1) {

  knitr::kable(
    informasi_ukuran,
    row.names = FALSE,
    caption = "Informasi Ukuran Data Sekuensing",
    longtable = knitr::is_latex_output()
  )
}

# Jumlah identitas unik pada dataset terpilih
jumlah_run_terpilih <- n_distinct(
  metadata_terpilih$Run
)

jumlah_experiment_terpilih <- n_distinct(
  metadata_terpilih$Experiment
)

jumlah_biosample_terpilih <- n_distinct(
  metadata_terpilih$BioSample
)

# Pemeriksaan BioSample dengan lebih dari satu run
biosample_terpilih_ganda <- metadata_terpilih %>%
  dplyr::count(
    BioSample,
    name = "Jumlah_Run"
  ) %>%
  dplyr::filter(Jumlah_Run > 1)

# Ringkasan dataset terpilih
ringkasan_terpilih <- data.frame(
  Keterangan = c(
    "Sequencing Run unik",
    "Experiment unik",
    "BioSample unik",
    "BioSample dengan lebih dari satu run"
  ),

  Jumlah = c(
    jumlah_run_terpilih,
    jumlah_experiment_terpilih,
    jumlah_biosample_terpilih,
    nrow(biosample_terpilih_ganda)
  )
)

knitr::kable(
  ringkasan_terpilih,
  row.names = FALSE,
  caption = "Ringkasan Identitas Dataset Terpilih"
)

# Menampilkan BioSample berulang jika ditemukan
if (nrow(biosample_terpilih_ganda) > 0) {

  knitr::kable(
    biosample_terpilih_ganda,
    row.names = FALSE,
    caption = "BioSample dengan Lebih dari Satu Run"
  )

  warning(
    "Terdapat BioSample berulang. Periksa desain penelitian sebelum analisis statistik."
  )
}

# ---- kode-identitas-sampel ----
# Keterangan kode sampel
kode_sampel <- data.frame(
  Kode = c(
    "B pada posisi pertama",
    "C pada posisi pertama",
    "A pada posisi kedua",
    "P pada posisi kedua",
    "B pada posisi kedua",
    "1-4 pada posisi ketiga"
  ),

  Keterangan = c(
    "Burned (tanah terbakar)",
    "Control (tanah tidak terbakar)",
    "Kedalaman 0-5 cm",
    "Kedalaman 35-40 cm",
    "Kedalaman 95-100 cm",
    "Nomor sampel"
  )
)

knitr::kable(
  kode_sampel,
  row.names = FALSE,
  caption = "Keterangan Kode Identitas Sampel"
)

# ---- pengelompokan-sampel ----
# Menentukan kolom nama sampel
kolom_nama_sampel <- intersect(
  c("SampleName", "Sample Name"),
  names(metadata_terpilih)
)

if (length(kolom_nama_sampel) == 0) {
  stop("Kolom nama sampel tidak ditemukan.")
}

# Fungsi menyeragamkan nama sampel
normalisasi_nama <- function(x) {

  x <- toupper(
    trimws(as.character(x))
  )

  gsub("_", "-", x)
}

# Mengambil nama sampel
sample_id <- normalisasi_nama(
  metadata_terpilih[[kolom_nama_sampel[1]]]
)

# Pemeriksaan jika kedua kolom tersedia
if (length(kolom_nama_sampel) == 2) {

  nama_alternatif <- normalisasi_nama(
    metadata_terpilih[[kolom_nama_sampel[2]]]
  )

  # Mengisi nama yang kosong dari kolom alternatif
  kosong <- is.na(sample_id) | sample_id == ""

  sample_id[kosong] <- nama_alternatif[kosong]

  # Memeriksa perbedaan antara kedua kolom
  keduanya_tersedia <-
    !is.na(sample_id) &
    sample_id != "" &
    !is.na(nama_alternatif) &
    nama_alternatif != ""

  if (any(
    sample_id[keduanya_tersedia] !=
    nama_alternatif[keduanya_tersedia]
  )) {
    stop("Terdapat perbedaan identitas pada kedua kolom nama sampel.")
  }
}

# Memeriksa format nama sampel
format_valid <- !is.na(sample_id) &
  grepl("^[BC]-[APB]-[1-4]$", sample_id)

if (!all(format_valid)) {
  stop(
    paste(
      "Format nama sampel tidak sesuai:",
      paste(sample_id[!format_valid], collapse = ", ")
    )
  )
}

# Memeriksa nama sampel duplikat
stopifnot(
  !anyDuplicated(sample_id)
)

# Menentukan kondisi kebakaran
kondisi <- ifelse(
  grepl("^B-", sample_id),
  "Yes",
  "No"
)

# Menentukan kedalaman tanah
kedalaman <- dplyr::case_when(
  grepl("^[BC]-A-", sample_id) ~ "0-5 cm",
  grepl("^[BC]-P-", sample_id) ~ "35-40 cm",
  grepl("^[BC]-B-", sample_id) ~ "95-100 cm",
  TRUE ~ NA_character_
)

# Mengambil nomor sampel
nomor_sampel <- as.integer(
  sub("^.*-", "", sample_id)
)

# Membentuk metadata dengan format seragam
meta_amp <- data.frame(
  Run = metadata_terpilih$Run,

  Experiment = metadata_terpilih$Experiment,

  BioSample = metadata_terpilih$BioSample,

  `Assay Type` = toupper(
    trimws(
      as.character(
        metadata_terpilih[[kolom_strategy]]
      )
    )
  ),

  `Sample Name` = sample_id,

  fire = kondisi,

  Depth = kedalaman,

  SampleNumber = nomor_sampel,

  check.names = FALSE
)

# Pemeriksaan hasil pengelompokan
stopifnot(
  !anyNA(meta_amp$fire),
  all(meta_amp$fire %in% c("Yes", "No")),
  !anyNA(meta_amp$Depth),
  all(meta_amp$Depth %in% c(
    "0-5 cm",
    "35-40 cm",
    "95-100 cm"
  )),
  all(meta_amp$SampleNumber %in% 1:4)
)

# Membentuk metadata final
meta <- meta_amp %>%
  dplyr::transmute(

    Run = Run,

    Sample = `Sample Name`,

    Fire = factor(
      ifelse(
        fire == "Yes",
        "Burned",
        "Control"
      ),
      levels = c("Control", "Burned")
    ),

    Depth = factor(
      Depth,
      levels = c(
        "0-5 cm",
        "35-40 cm",
        "95-100 cm"
      ),
      labels = c(
        "0_5",
        "35_40",
        "95_100"
      )
    ),

    Experiment = Experiment,

    BioSample = BioSample,

    SampleNumber = SampleNumber

  ) %>%
  as.data.frame()

# Menetapkan Run sebagai identitas baris
rownames(meta) <- meta$Run

# Menampilkan metadata utama
knitr::kable(
  meta[, c(
    "Run",
    "Sample",
    "Fire",
    "Depth",
    "SampleNumber"
  )],
  row.names = FALSE,
  caption = "Pengelompokan Kondisi dan Kedalaman Sampel",
  longtable = knitr::is_latex_output()
)

# ---- distribusi-sampel-tabel ----
# Distribusi kondisi dan kedalaman
tab_desain <- table(
  meta$Fire,
  meta$Depth
)

# Menambahkan total baris dan kolom
tabel_distribusi <- addmargins(
  tab_desain
)

# Mengganti label kedalaman untuk laporan
colnames(tabel_distribusi) <- c(
  "0-5 cm",
  "35-40 cm",
  "95-100 cm",
  "Total"
)

rownames(tabel_distribusi) <- c(
  "Control",
  "Burned",
  "Total"
)

knitr::kable(
  tabel_distribusi,
  caption = "Distribusi Sampel Berdasarkan Kondisi Kebakaran dan Kedalaman"
)

# Pemeriksaan keseimbangan jumlah sampel
desain_seimbang <- all(
  tab_desain == 4
)

# Jumlah sampel setiap kondisi
jumlah_control <- sum(
  meta$Fire == "Control"
)

jumlah_burned <- sum(
  meta$Fire == "Burned"
)

# Jumlah sampel setiap kedalaman
jumlah_per_kedalaman <- table(
  meta$Depth
)

# ---- validasi-metadata ----
# Membentuk kombinasi nama sampel yang diharapkan
kombinasi_sampel <- expand.grid(
  Kondisi = c("B", "C"),
  Kedalaman = c("A", "P", "B"),
  Nomor = 1:4,
  stringsAsFactors = FALSE
)

sampel_diharapkan <- with(
  kombinasi_sampel,
  paste(
    Kondisi,
    Kedalaman,
    Nomor,
    sep = "-"
  )
)

# Daftar pemeriksaan metadata
pemeriksaan_metadata <- c(

  "Jumlah sampel sesuai rancangan" =
    nrow(meta) == 24,

  "Identitas Run lengkap" =
    all(!is.na(meta$Run) & meta$Run != ""),

  "Run tidak terduplikasi" =
    !anyDuplicated(meta$Run),

  "Nama sampel tidak terduplikasi" =
    !anyDuplicated(meta$Sample),

  "Experiment tidak terduplikasi" =
    !anyDuplicated(meta$Experiment),

  "BioSample lengkap" =
    all(!is.na(meta$BioSample) & meta$BioSample != ""),

  "BioSample tidak terduplikasi" =
    !anyDuplicated(meta$BioSample),

  "Kategori kondisi kebakaran sesuai" =
    all(
      !is.na(meta$Fire) &
      meta$Fire %in% c("Control", "Burned")
    ),

  "Kategori kedalaman sesuai" =
    all(
      !is.na(meta$Depth) &
      meta$Depth %in% c(
        "0_5",
        "35_40",
        "95_100"
      )
    ),

  "Seluruh kombinasi sampel tersedia" =
    setequal(
      meta$Sample,
      sampel_diharapkan
    ),

  "Run sesuai dengan metadata terpilih" =
    setequal(
      meta$Run,
      metadata_terpilih$Run
    ),

  "Experiment sesuai rancangan" =
    setequal(
      meta$Experiment,
      srx_ids
    ),

  "Distribusi sampel seimbang" =
    all(tab_desain == 4),

  "Identitas baris sesuai dengan Run" =
    identical(
      rownames(meta),
      as.character(meta$Run)
    )
)

# Membentuk tabel hasil validasi
hasil_validasi <- data.frame(
  Pemeriksaan = names(pemeriksaan_metadata),

  Status = ifelse(
    pemeriksaan_metadata,
    "Valid",
    "Tidak valid"
  )
)

knitr::kable(
  hasil_validasi,
  row.names = FALSE,
  caption = "Hasil Validasi Metadata Penelitian"
)

# Menghentikan analisis jika validasi gagal
if (!all(pemeriksaan_metadata)) {

  pemeriksaan_gagal <- names(
    pemeriksaan_metadata
  )[!pemeriksaan_metadata]

  stop(
    paste(
      "Validasi metadata gagal:",
      paste(
        pemeriksaan_gagal,
        collapse = "; "
      )
    )
  )
}

# Jumlah pemeriksaan yang berhasil
jumlah_validasi <- sum(
  pemeriksaan_metadata
)

# ---- penyimpanan-metadata ----
# Lokasi penyimpanan metadata final
metadata_final_file <- file.path(
  "data",
  "metadata_analisis.csv"
)

# Lokasi daftar accession Run
srr_file <- file.path(
  "data",
  "SRR_Acc_List.txt"
)

# Lokasi hasil validasi
validasi_file <- file.path(
  dir_out,
  "validasi_metadata.csv"
)

# Menyimpan metadata final
write.csv(
  meta,
  metadata_final_file,
  row.names = FALSE
)

# Menyimpan daftar accession Run
writeLines(
  as.character(meta$Run),
  srr_file
)

# Menyimpan hasil validasi
write.csv(
  hasil_validasi,
  validasi_file,
  row.names = FALSE
)

# Memeriksa file hasil penyimpanan
file_metadata <- c(
  metadata_final_file,
  srr_file,
  validasi_file
)

stopifnot(
  all(file.exists(file_metadata)),
  all(file.info(file_metadata)$size > 0)
)

# Membaca kembali metadata yang disimpan
metadata_cek <- read.csv(
  metadata_final_file,
  stringsAsFactors = FALSE
)

# Memeriksa kesesuaian file yang disimpan
stopifnot(
  nrow(metadata_cek) == nrow(meta),

  identical(
    metadata_cek$Run,
    as.character(meta$Run)
  ),

  identical(
    metadata_cek$Sample,
    as.character(meta$Sample)
  ),

  identical(
    metadata_cek$Fire,
    as.character(meta$Fire)
  ),

  identical(
    metadata_cek$Depth,
    as.character(meta$Depth)
  ),

  identical(
    metadata_cek$BioSample,
    as.character(meta$BioSample)
  ),

  identical(
    readLines(srr_file),
    as.character(meta$Run)
  )
)

# Ringkasan file hasil penyimpanan
ringkasan_file_metadata <- data.frame(
  File = file_metadata,

  Ukuran_KB = round(
    file.info(file_metadata)$size / 1024,
    2
  ),

  Status = "Tersimpan"
)

knitr::kable(
  ringkasan_file_metadata,
  row.names = FALSE,
  caption = "File Hasil Pengolahan Metadata"
)

# ---- pengambilan-alamat-fastq ----
# Memeriksa metadata hasil Bab 4
stopifnot(
  exists("meta"),
  "Run" %in% names(meta),
  nrow(meta) == 24,
  !anyNA(meta$Run),
  !anyDuplicated(meta$Run)
)

# Alamat API ENA
ena_url <- paste0(
  "https://www.ebi.ac.uk/ena/portal/api/filereport?",
  "accession=", bioproject,
  "&result=read_run",
  "&fields=run_accession,fastq_ftp,fastq_md5",
  "&format=tsv&limit=0"
)

# Lokasi penyimpanan informasi ENA
ena_file <- file.path(
  "data",
  "ENA_PRJNA772087.tsv"
)

# Memastikan folder tersedia
dir.create(
  "data",
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  dir_raw,
  showWarnings = FALSE,
  recursive = TRUE
)

# Mengambil informasi FASTQ
if (file.exists(ena_file)) {

  ena_all <- read.delim(
    ena_file,
    stringsAsFactors = FALSE
  )

  sumber_ena <- "File lokal"

} else {

  ena_all <- read.delim(
    ena_url,
    stringsAsFactors = FALSE
  )

  sumber_ena <- "ENA API"
}

# Pemeriksaan kolom wajib
kolom_ena <- c(
  "run_accession",
  "fastq_ftp",
  "fastq_md5"
)

stopifnot(
  all(kolom_ena %in% names(ena_all)),
  nrow(ena_all) > 0
)

# Menyimpan informasi ENA jika baru diunduh
if (sumber_ena == "ENA API") {

  write.table(
    ena_all,
    ena_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# Seleksi berdasarkan Run hasil EDA
ena <- ena_all %>%
  dplyr::filter(
    run_accession %in% meta$Run
  )

# Memeriksa Run yang belum ditemukan
run_hilang <- setdiff(
  meta$Run,
  ena$run_accession
)

if (length(run_hilang) > 0) {

  stop(
    paste(
      "Run tidak ditemukan dalam informasi ENA:",
      paste(run_hilang, collapse = ", ")
    )
  )
}

# Menyesuaikan urutan dengan metadata
ena <- ena[
  order(match(ena$run_accession, meta$Run)),
  ,
  drop = FALSE
]

# Validasi identitas Run
stopifnot(
  nrow(ena) == nrow(meta),
  nrow(ena) == 24,
  !anyDuplicated(ena$run_accession),
  identical(
    as.character(ena$run_accession),
    as.character(meta$Run)
  )
)

# Pemeriksaan kelengkapan alamat dan MD5
stopifnot(
  all(!is.na(ena$fastq_ftp)),
  all(trimws(ena$fastq_ftp) != ""),
  all(!is.na(ena$fastq_md5)),
  all(trimws(ena$fastq_md5) != "")
)

# Memisahkan alamat FASTQ
daftar_url <- strsplit(
  ena$fastq_ftp,
  ";",
  fixed = TRUE
)

# Memisahkan checksum MD5
daftar_md5 <- strsplit(
  ena$fastq_md5,
  ";",
  fixed = TRUE
)

# Memastikan setiap Run memiliki dua file
stopifnot(
  all(lengths(daftar_url) == 2),
  all(lengths(daftar_md5) == 2)
)

# Memeriksa format checksum MD5
stopifnot(
  all(
    grepl(
      "^[0-9a-fA-F]{32}$",
      unlist(daftar_md5)
    )
  )
)

# Membentuk daftar file FASTQ
fastq_manifest <- data.frame(
  Run = rep(
    ena$run_accession,
    lengths(daftar_url)
  ),

  URL = unlist(
    daftar_url,
    use.names = FALSE
  ),

  MD5 = unlist(
    daftar_md5,
    use.names = FALSE
  ),

  stringsAsFactors = FALSE
)

# Nama file FASTQ
fastq_manifest$File <- basename(
  fastq_manifest$URL
)

# Menentukan arah pembacaan
fastq_manifest$Read <- dplyr::case_when(
  grepl("_1\\.fastq\\.gz$", fastq_manifest$File) ~ "R1",
  grepl("_2\\.fastq\\.gz$", fastq_manifest$File) ~ "R2",
  TRUE ~ NA_character_
)

# Lokasi file lokal
fastq_manifest$Path <- file.path(
  dir_raw,
  fastq_manifest$File
)

# Validasi pasangan FASTQ
stopifnot(
  nrow(fastq_manifest) == 48,
  !anyNA(fastq_manifest$Read),
  !anyDuplicated(fastq_manifest$File),
  all(
    table(
      fastq_manifest$Run,
      fastq_manifest$Read
    ) == 1
  ),
  all(
    fastq_manifest$File ==
      paste0(
        fastq_manifest$Run,
        ifelse(fastq_manifest$Read == "R1", "_1", "_2"),
        ".fastq.gz"
      )
  )
)

# Memeriksa keberadaan file FASTQ lokal
fastq_manifest$Tersedia <- file.exists(
  fastq_manifest$Path
)

# Menghitung jumlah file
jumlah_fastq <- nrow(fastq_manifest)

jumlah_r1 <- sum(
  fastq_manifest$Read == "R1"
)

jumlah_r2 <- sum(
  fastq_manifest$Read == "R2"
)

jumlah_fastq_lokal <- sum(
  fastq_manifest$Tersedia
)

jumlah_fastq_belum_ada <- sum(
  !fastq_manifest$Tersedia
)

# Menyimpan informasi ENA terpilih
ena_terpilih_file <- file.path(
  "data",
  "ENA_PRJNA772087_terpilih.tsv"
)

write.table(
  ena,
  ena_terpilih_file,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Menyimpan daftar file FASTQ
write.csv(
  fastq_manifest,
  file.path("data", "FASTQ_manifest.csv"),
  row.names = FALSE
)

# Ringkasan pengambilan informasi FASTQ
ringkasan_ena <- data.frame(
  Keterangan = c(
    "BioProject",
    "Sumber informasi ENA",
    "Jumlah Run pada informasi awal ENA",
    "Jumlah Run terpilih",
    "Jumlah file forward (R1)",
    "Jumlah file reverse (R2)",
    "Total file FASTQ yang dibutuhkan",
    "File FASTQ tersedia secara lokal",
    "File FASTQ belum tersedia",
    "Status validasi alamat FASTQ"
  ),

  Hasil = c(
    bioproject,
    sumber_ena,
    nrow(ena_all),
    nrow(ena),
    jumlah_r1,
    jumlah_r2,
    jumlah_fastq,
    jumlah_fastq_lokal,
    jumlah_fastq_belum_ada,
    "Berhasil"
  )
)

knitr::kable(
  ringkasan_ena,
  row.names = FALSE,
  caption = "Ringkasan Pengambilan Informasi FASTQ"
)

# ---- fungsi-pengunduhan-fastq ----
# Fungsi pemeriksaan checksum MD5
cek_md5 <- function(file, md5_benar) {

  # Memeriksa keberadaan file
  if (!file.exists(file)) {
    return(FALSE)
  }

  # Memeriksa ukuran file
  ukuran <- file.info(file)$size

  if (is.na(ukuran) || ukuran <= 0) {
    return(FALSE)
  }

  # Menghitung checksum MD5 file lokal
  md5_lokal <- unname(
    tools::md5sum(file)
  )

  # Membandingkan dengan MD5 dari ENA
  isTRUE(
    tolower(md5_lokal) ==
      tolower(trimws(md5_benar))
  )
}

# Fungsi pengunduhan FASTQ
unduh_aman <- function(
    url_tanpa_skema,
    tujuan,
    md5_benar,
    maks_coba = 5) {

  # Memeriksa keberadaan file sebelumnya
  file_lama <- file.exists(tujuan)

  # Menggunakan kembali file lama yang valid
  if (cek_md5(tujuan, md5_benar)) {

    return(list(
      Status = "Digunakan kembali",
      MD5_valid = TRUE,
      Percobaan = 0L
    ))
  }

  # Menentukan lokasi file sementara
  tmp <- paste0(tujuan, ".part")

  # Membersihkan file sementara saat fungsi selesai
  on.exit(unlink(tmp), add = TRUE)

  # Menyiapkan folder penyimpanan
  dir.create(
    dirname(tujuan),
    showWarnings = FALSE,
    recursive = TRUE
  )

  # Mengatur batas waktu pengunduhan
  timeout_lama <- getOption("timeout")

  options(
    timeout = max(timeout_lama, 600)
  )

  on.exit(
    options(timeout = timeout_lama),
    add = TRUE
  )

  # Menghapus skema URL jika sudah tersedia
  url_tanpa_skema <- sub(
    "^(https?|ftp)://",
    "",
    url_tanpa_skema
  )

  # Melakukan percobaan pengunduhan
  for (k in seq_len(maks_coba)) {

    # Menghapus file sementara sebelumnya
    unlink(tmp)

    # Menggunakan HTTPS dan FTP secara bergantian
    skema <- ifelse(
      k %% 2 == 1,
      "https://",
      "ftp://"
    )

    url <- paste0(
      skema,
      url_tanpa_skema
    )

    # Mengunduh file sementara
    berhasil <- tryCatch({

      status <- download.file(
        url = url,
        destfile = tmp,
        mode = "wb",
        quiet = TRUE,
        method = "libcurl"
      )

      isTRUE(status == 0)

    }, error = function(e) {

      FALSE

    }, warning = function(w) {

      FALSE

    })

    # Memeriksa integritas file hasil unduhan
    if (berhasil && cek_md5(tmp, md5_benar)) {

      # Menghapus file lama hanya setelah
      # file pengganti berhasil divalidasi
      if (file.exists(tujuan)) {
        unlink(tujuan)
      }

      # Memindahkan file sementara
      pindah <- file.rename(tmp, tujuan)

      # Memeriksa keberhasilan penyimpanan
      if (isTRUE(pindah) &&
          cek_md5(tujuan, md5_benar)) {

        return(list(

          Status = ifelse(
            file_lama,
            "Diunduh ulang",
            "Diunduh baru"
          ),

          MD5_valid = TRUE,

          Percobaan = k
        ))
      }
    }

    # Menghapus file sementara yang gagal
    unlink(tmp)

    # Memberikan jeda sebelum percobaan berikutnya
    if (k < maks_coba) {
      Sys.sleep(5)
    }
  }

  # Mengembalikan status apabila pengunduhan gagal
  return(list(
    Status = "Gagal",
    MD5_valid = FALSE,
    Percobaan = maks_coba
  ))
}

# ---- pengunduhan-fastq ----
# Memeriksa daftar FASTQ hasil Subbab 5.1
stopifnot(
  exists("fastq_manifest"),

  all(
    c("Run", "URL", "MD5", "File", "Read", "Path") %in%
      names(fastq_manifest)
  ),

  nrow(fastq_manifest) == 48,

  !anyDuplicated(fastq_manifest$File),

  setequal(fastq_manifest$Run, meta$Run),

  all(
    table(
      fastq_manifest$Run,
      fastq_manifest$Read
    ) == 1
  )
)

# Memastikan folder penyimpanan tersedia
dir.create(
  dir_raw,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  dir_out,
  showWarnings = FALSE,
  recursive = TRUE
)

# Menyiapkan tabel hasil pengunduhan
hasil_unduh <- fastq_manifest[
  ,
  c("Run", "Read", "File", "Path", "MD5")
]

# Menambahkan kolom hasil pemeriksaan
hasil_unduh$Status <- NA_character_
hasil_unduh$MD5_valid <- FALSE
hasil_unduh$Percobaan <- 0L
hasil_unduh$Ukuran_MB <- NA_real_

# Memeriksa dan mengunduh setiap file FASTQ
for (i in seq_len(nrow(fastq_manifest))) {

  hasil <- unduh_aman(

    url_tanpa_skema = fastq_manifest$URL[i],

    tujuan = fastq_manifest$Path[i],

    md5_benar = fastq_manifest$MD5[i],

    maks_coba = 5
  )

  # Menyimpan status pengunduhan
  hasil_unduh$Status[i] <- hasil$Status

  hasil_unduh$MD5_valid[i] <- hasil$MD5_valid

  hasil_unduh$Percobaan[i] <- hasil$Percobaan

  # Menghitung ukuran file dalam MB
  if (file.exists(fastq_manifest$Path[i])) {

    hasil_unduh$Ukuran_MB[i] <- round(
      file.info(fastq_manifest$Path[i])$size /
        1024^2,
      2
    )
  }

  # Menampilkan perkembangan proses
  cat(
    sprintf(
      "[%02d/%02d] %s : %s\n",
      i,
      nrow(fastq_manifest),
      fastq_manifest$File[i],
      hasil$Status
    )
  )
}

# Menghitung jumlah file berdasarkan status
jumlah_reuse <- sum(
  hasil_unduh$Status == "Digunakan kembali"
)

jumlah_unduh_baru <- sum(
  hasil_unduh$Status == "Diunduh baru"
)

jumlah_unduh_ulang <- sum(
  hasil_unduh$Status == "Diunduh ulang"
)

jumlah_gagal <- sum(
  hasil_unduh$Status == "Gagal"
)

jumlah_md5_valid <- sum(
  hasil_unduh$MD5_valid
)

# Menghitung total ukuran FASTQ yang valid
total_fastq_mb <- sum(
  file.info(
    hasil_unduh$Path[hasil_unduh$MD5_valid]
  )$size,
  na.rm = TRUE
) / 1024^2

total_fastq_gb <- total_fastq_mb / 1024

# Menghitung persentase penggunaan file lama
persen_reuse <- round(
  jumlah_reuse / nrow(hasil_unduh) * 100,
  2
)

# Menyimpan dokumentasi pengunduhan
log_unduh_file <- file.path(
  dir_out,
  "FASTQ_download_log.csv"
)

write.csv(
  hasil_unduh,
  log_unduh_file,
  row.names = FALSE
)

# Memeriksa file yang gagal
gagal <- hasil_unduh$File[
  !hasil_unduh$MD5_valid
]

if (length(gagal) > 0) {

  print(gagal)

  stop(
    paste(
      "Terdapat",
      length(gagal),
      "file FASTQ yang belum valid.",
      "Periksa FASTQ_download_log.csv",
      "dan jalankan kembali chunk ini."
    )
  )
}

# Validasi akhir seluruh file FASTQ
stopifnot(
  nrow(hasil_unduh) == 48,

  all(file.exists(hasil_unduh$Path)),

  all(hasil_unduh$MD5_valid),

  jumlah_md5_valid == 48,

  jumlah_gagal == 0,

  jumlah_reuse +
    jumlah_unduh_baru +
    jumlah_unduh_ulang +
    jumlah_gagal == nrow(hasil_unduh)
)

# Memperbarui status ketersediaan file
fastq_manifest$Tersedia <- file.exists(
  fastq_manifest$Path
)

fastq_manifest$MD5_valid <- hasil_unduh$MD5_valid

write.csv(
  fastq_manifest,
  file.path("data", "FASTQ_manifest.csv"),
  row.names = FALSE
)

# Membentuk tabel ringkasan
ringkasan_unduh <- data.frame(

  Keterangan = c(
    "Jumlah file FASTQ yang dibutuhkan",
    "File lama digunakan kembali",
    "File baru diunduh",
    "File diunduh ulang",
    "File gagal",
    "File lolos validasi MD5",
    "Persentase penggunaan file lama",
    "Total ukuran FASTQ (MB)",
    "Total ukuran FASTQ (GB)",
    "Status pengunduhan"
  ),

  Hasil = c(
    nrow(hasil_unduh),
    jumlah_reuse,
    jumlah_unduh_baru,
    jumlah_unduh_ulang,
    jumlah_gagal,
    jumlah_md5_valid,
    paste0(persen_reuse, "%"),
    round(total_fastq_mb, 2),
    round(total_fastq_gb, 2),
    "Berhasil"
  )
)

knitr::kable(
  ringkasan_unduh,
  row.names = FALSE,
  caption = "Ringkasan Pengunduhan dan Validasi FASTQ"
)

# ---- pemeriksaan-kelengkapan-fastq ----
# Memeriksa objek yang diperlukan
stopifnot(
  exists("meta"),
  exists("fastq_manifest"),
  exists("dir_raw"),
  exists("dir_out")
)

# Memeriksa kolom metadata
stopifnot(
  all(
    c("Run", "Sample", "Fire", "Depth") %in%
      names(meta)
  ),
  nrow(meta) == 24,
  !anyNA(meta$Run),
  !anyDuplicated(meta$Run),
  !anyNA(meta$Sample),
  !anyDuplicated(meta$Sample),
  !anyNA(meta$Fire),
  !anyNA(meta$Depth)
)

# Memeriksa informasi FASTQ hasil Subbab 5.2
stopifnot(
  all(
    c("Run", "Read", "File", "Path", "MD5_valid") %in%
      names(fastq_manifest)
  ),
  nrow(fastq_manifest) == 48,
  !anyDuplicated(fastq_manifest$File),
  !anyNA(fastq_manifest$MD5_valid),
  all(fastq_manifest$MD5_valid),
  setequal(fastq_manifest$Run, meta$Run)
)

# Memeriksa jumlah pasangan setiap Run
tab_pasangan <- table(
  fastq_manifest$Run,
  fastq_manifest$Read
)

stopifnot(
  nrow(tab_pasangan) == 24,
  setequal(colnames(tab_pasangan), c("R1", "R2")),
  all(tab_pasangan == 1)
)

# Menentukan urutan identitas Run
sample.names <- sort(
  as.character(meta$Run)
)

# Memisahkan informasi forward dan reverse
manifest_F <- fastq_manifest[
  fastq_manifest$Read == "R1",
  ,
  drop = FALSE
]

manifest_R <- fastq_manifest[
  fastq_manifest$Read == "R2",
  ,
  drop = FALSE
]

# Menyesuaikan urutan forward dan reverse
manifest_F <- manifest_F[
  match(sample.names, manifest_F$Run),
  ,
  drop = FALSE
]

manifest_R <- manifest_R[
  match(sample.names, manifest_R$Run),
  ,
  drop = FALSE
]

# Lokasi file forward dan reverse
fnFs <- as.character(manifest_F$Path)
fnRs <- as.character(manifest_R$Path)

# Memberikan identitas Run pada setiap file
names(fnFs) <- sample.names
names(fnRs) <- sample.names

# Mengambil identitas Run dari nama FASTQ
run_F <- sub(
  "_1\\.fastq\\.gz$",
  "",
  basename(fnFs)
)

run_R <- sub(
  "_2\\.fastq\\.gz$",
  "",
  basename(fnRs)
)

# Menyesuaikan urutan metadata
meta <- meta[
  match(sample.names, meta$Run),
  ,
  drop = FALSE
]

rownames(meta) <- as.character(meta$Run)

# Memeriksa keberadaan file
ada_R1 <- file.exists(fnFs)
ada_R2 <- file.exists(fnRs)

# Memeriksa ukuran file dalam byte
ukuran_R1 <- file.info(fnFs)$size
ukuran_R2 <- file.info(fnRs)$size

# Memeriksa kesesuaian pasangan
pasangan_sesuai <-
  run_F == run_R &
  run_F == sample.names &
  run_R == sample.names

# Memeriksa kesesuaian metadata
metadata_sesuai <-
  sample.names == as.character(meta$Run)

# Memeriksa status MD5 dari Subbab 5.2
md5_R1 <- manifest_F$MD5_valid
md5_R2 <- manifest_R$MD5_valid

# Menentukan status setiap pasangan
status_pasangan <-
  ada_R1 &
  ada_R2 &
  !is.na(ukuran_R1) &
  !is.na(ukuran_R2) &
  ukuran_R1 > 0 &
  ukuran_R2 > 0 &
  pasangan_sesuai &
  metadata_sesuai &
  md5_R1 &
  md5_R2

# Membentuk tabel pemeriksaan pasangan FASTQ
tabel_pasangan_fastq <- data.frame(
  Run = sample.names,
  Sample = as.character(meta$Sample),
  Fire = as.character(meta$Fire),
  Depth = as.character(meta$Depth),

  File_R1 = basename(fnFs),
  File_R2 = basename(fnRs),

  Ukuran_R1_MiB = round(
    ukuran_R1 / 1024^2, 2
  ),

  Ukuran_R2_MiB = round(
    ukuran_R2 / 1024^2, 2
  ),

  MD5_R1 = md5_R1,
  MD5_R2 = md5_R2,

  Pasangan_Sesuai = pasangan_sesuai,
  Metadata_Sesuai = metadata_sesuai,

  Status = ifelse(
    status_pasangan,
    "Valid",
    "Tidak valid"
  ),

  row.names = NULL
)

# Menyimpan tabel pemeriksaan lengkap
write.csv(
  tabel_pasangan_fastq,
  file.path(
    dir_out,
    "FASTQ_pair_validation.csv"
  ),
  row.names = FALSE
)

# Menghitung jumlah pasangan
jumlah_pasangan <- length(sample.names)

jumlah_pasangan_valid <- sum(
  status_pasangan,
  na.rm = TRUE
)

jumlah_pasangan_tidak_valid <-
  jumlah_pasangan - jumlah_pasangan_valid

# Menghentikan proses jika terdapat pasangan tidak valid
if (jumlah_pasangan_tidak_valid > 0) {

  print(
    tabel_pasangan_fastq[
      is.na(status_pasangan) | !status_pasangan,
      ,
      drop = FALSE
    ]
  )

  stop(
    "Terdapat pasangan FASTQ yang tidak valid. Periksa hasil validasi."
  )
}

# Memeriksa kesesuaian urutan akhir
stopifnot(
  length(fnFs) == 24,
  length(fnRs) == 24,

  identical(
    as.character(run_F),
    as.character(run_R)
  ),

  identical(
    names(fnFs),
    sample.names
  ),

  identical(
    names(fnRs),
    sample.names
  ),

  identical(
    rownames(meta),
    sample.names
  ),

  identical(
    as.character(meta$Run),
    sample.names
  ),

  all(status_pasangan)
)

# Menghitung distribusi sampel
tab_desain_fastq <- table(
  meta$Fire,
  meta$Depth
)

# Memeriksa keseimbangan rancangan penelitian
stopifnot(
  setequal(
    rownames(tab_desain_fastq),
    c("Control", "Burned")
  ),
  setequal(
    colnames(tab_desain_fastq),
    c("0_5", "35_40", "95_100")
  ),
  identical(
    dim(tab_desain_fastq),
    c(2L, 3L)
  ),
  all(tab_desain_fastq == 4)
)

# Memeriksa seluruh FASTQ dalam folder
fastq_dalam_folder <- list.files(
  dir_raw,
  pattern = "\\.fastq\\.gz$",
  full.names = FALSE
)

# Daftar FASTQ yang digunakan
fastq_digunakan <- c(
  basename(fnFs),
  basename(fnRs)
)

# Mengidentifikasi FASTQ tambahan
fastq_tambahan <- setdiff(
  fastq_dalam_folder,
  fastq_digunakan
)

# Menghitung jumlah file
jumlah_forward <- length(fnFs)
jumlah_reverse <- length(fnRs)

total_fastq_valid <-
  jumlah_forward + jumlah_reverse

jumlah_fastq_folder <- length(
  fastq_dalam_folder
)

jumlah_fastq_tambahan <- length(
  fastq_tambahan
)

# Ringkasan pemeriksaan FASTQ
ringkasan_fastq <- data.frame(

  Keterangan = c(
    "Jumlah Run penelitian",
    "Jumlah file forward (R1)",
    "Jumlah file reverse (R2)",
    "Total FASTQ yang digunakan",
    "Jumlah pasangan FASTQ valid",
    "Jumlah pasangan tidak valid",
    "Total FASTQ dalam folder",
    "FASTQ tambahan yang tidak digunakan",
    "Kesesuaian urutan metadata",
    "Keseimbangan distribusi sampel",
    "Status pemeriksaan"
  ),

  Hasil = c(
    jumlah_pasangan,
    jumlah_forward,
    jumlah_reverse,
    total_fastq_valid,
    jumlah_pasangan_valid,
    jumlah_pasangan_tidak_valid,
    jumlah_fastq_folder,
    jumlah_fastq_tambahan,
    "Sesuai",
    "Seimbang",
    "Berhasil"
  )
)

# Menyimpan ringkasan pemeriksaan
write.csv(
  ringkasan_fastq,
  file.path(
    dir_out,
    "FASTQ_pair_summary.csv"
  ),
  row.names = FALSE
)

# Menampilkan ringkasan pemeriksaan
knitr::kable(
  ringkasan_fastq,
  row.names = FALSE,
  caption = "Ringkasan Pemeriksaan Kelengkapan FASTQ"
)

# ---- fungsi-pemeriksaan-kualitas ----
# Jumlah maksimum reads yang diperiksa
N_QC <- 2000L

# Fungsi pemeriksaan kualitas reads
cek_kualitas <- function(
    f,
    n = N_QC,
    detail = FALSE) {

  # Memastikan file tersedia
  stopifnot(file.exists(f))

  # Membaca sebagian reads
  streamer <- ShortRead::FastqStreamer(
    f,
    n = n
  )

  on.exit(close(streamer), add = TRUE)

  fq <- ShortRead::yield(streamer)

  # Memastikan reads tersedia
  if (length(fq) == 0) {
    stop("Tidak terdapat reads dalam file: ", f)
  }

  # Mengambil matriks kualitas
  q <- as(
  Biostrings::quality(fq),
  "matrix"
  )

  # Mengambil nilai Q-score yang valid
  q_valid <- as.numeric(q)
  q_valid <- q_valid[!is.na(q_valid)]

  stopifnot(
    length(q_valid) > 0,
    all(is.finite(q_valid)),
    all(q_valid >= 0)
  )

  # Nilai Q-score yang berbeda
  nilai <- sort(unique(q_valid))

  # Menentukan arah reads
  arah <- dplyr::case_when(
    grepl(
      "(_1|_F_filt)\\.fastq\\.gz$",
      basename(f)
    ) ~ "R1",

    grepl(
      "(_2|_R_filt)\\.fastq\\.gz$",
      basename(f)
    ) ~ "R2",

    TRUE ~ NA_character_
  )

  # Jumlah basa yang diperiksa
  n_basa <- length(q_valid)

  # Jumlah basa berdasarkan kualitas
  n_Q20 <- sum(q_valid >= 20)
  n_Q30 <- sum(q_valid >= 30)

  # Ringkasan kualitas setiap file
  ringkasan <- data.frame(
    file = basename(f),
    arah = arah,

    n_nilai_Q = length(nilai),

    nilai_Q = paste(
      nilai,
      collapse = ", "
    ),

    Q_rata2 = round(
      mean(q_valid), 1
    ),

    n_reads = length(fq),
    n_basa = n_basa,

    Q_min = min(q_valid),

    Q_median = median(q_valid),

    Q_max = max(q_valid),

    Q_sd = sd(q_valid),

    n_Q20 = n_Q20,
    n_Q30 = n_Q30,

    Q20_pct = round(
      100 * n_Q20 / n_basa, 2
    ),

    Q30_pct = round(
      100 * n_Q30 / n_basa, 2
    ),

    stringsAsFactors = FALSE
  )

  # Mempertahankan kompatibilitas
  # dengan Subbab 5.8
  if (!detail) {
    return(ringkasan)
  }

  # Distribusi frekuensi Q-score
  tab_q <- table(q_valid)

  distribusi <- data.frame(
    file = basename(f),
    arah = arah,

    Q_score = as.numeric(
      names(tab_q)
    ),

    Frekuensi = as.numeric(tab_q)
  )

  # Profil kualitas berdasarkan posisi basa
  profil <- do.call(
    rbind,

    lapply(seq_len(ncol(q)), function(j) {

      x <- q[, j]
      x <- x[!is.na(x)]

      if (length(x) == 0) {
        return(NULL)
      }

      data.frame(
        file = basename(f),
        arah = arah,
        Posisi = j,
        n_basa = length(x),
        Jumlah_Q = sum(x),

        Q_mean = mean(x),
        Q_median = median(x),

        Q25 = unname(
          quantile(x, 0.25)
        ),

        Q75 = unname(
          quantile(x, 0.75)
        )
      )
    })
  )

  # Mengembalikan hasil lengkap
  list(
    ringkasan = ringkasan,
    distribusi = distribusi,
    profil = profil
  )
}

# ---- pemeriksaan-kualitas-fastq ----
# Memastikan pasangan FASTQ tersedia
stopifnot(
  length(fnFs) == 24,
  length(fnRs) == 24,
  all(file.exists(fnFs)),
  all(file.exists(fnRs))
)

# Daftar seluruh file FASTQ
files_qc <- unname(
  c(fnFs, fnRs)
)

# Lokasi penyimpanan hasil QC
qc_file <- file.path(
  dir_out,
  "quality_check.csv"
)

qc_rds <- file.path(
  dir_out,
  "quality_check_detail.rds"
)

# Lokasi cadangan hasil lama
qc_lama_file <- file.path(
  dir_out,
  "quality_check_legacy.csv"
)

# Membaca hasil pemeriksaan lama
qc_lama <- NULL

if (file.exists(qc_file)) {

  qc_lama <- tryCatch(

    read.csv(
      qc_file,
      stringsAsFactors = FALSE
    ),

    error = function(e) NULL
  )
}

# Memeriksa kesesuaian hasil lama
qc_lama_valid <- !is.null(qc_lama) &&
  all(
    c(
      "file",
      "arah",
      "n_nilai_Q",
      "nilai_Q",
      "Q_rata2"
    ) %in% names(qc_lama)
  ) &&
  nrow(qc_lama) == 48 &&
  !anyDuplicated(qc_lama$file) &&
  setequal(
    qc_lama$file,
    basename(files_qc)
  ) &&
  all(is.finite(qc_lama$Q_rata2))

# Menyimpan cadangan CSV versi lama
if (qc_lama_valid &&
    !("Q30_pct" %in% names(qc_lama)) &&
    !file.exists(qc_lama_file)) {

  file.copy(
    qc_file,
    qc_lama_file
  )
}

# Identitas file dan parameter pemeriksaan
info_qc <- file.info(files_qc)

idx_manifest <- match(
  basename(files_qc),
  fastq_manifest$File
)

stopifnot(
  !anyNA(idx_manifest),
  all(
    fastq_manifest$MD5_valid[idx_manifest]
  )
)

qc_signature <- list(

  files = basename(files_qc),

  md5 = as.character(
    fastq_manifest$MD5[idx_manifest]
  ),

  ukuran = as.numeric(
    info_qc$size
  ),

  modifikasi = as.numeric(
    info_qc$mtime
  ),

  n_reads = N_QC,

  metode = "first_reads_v1",

  ShortRead_version = as.character(
    packageVersion("ShortRead")
  )
)

# Membaca cache hasil pemeriksaan
qc_cache <- NULL

if (file.exists(qc_rds)) {

  qc_cache <- tryCatch(
    readRDS(qc_rds),
    error = function(e) NULL
  )
}

# Memeriksa kesesuaian cache
cache_valid <- is.list(qc_cache) &&

  all(
    c(
      "signature",
      "ringkasan",
      "distribusi",
      "profil"
    ) %in% names(qc_cache)
  ) &&

  identical(
    qc_cache$signature,
    qc_signature
  ) &&

  nrow(qc_cache$ringkasan) == 48 &&

  identical(
    as.character(
      qc_cache$ringkasan$file
    ),
    basename(files_qc)
  ) &&

  all(
    c(
      "n_reads",
      "n_basa",
      "Q20_pct",
      "Q30_pct"
    ) %in% names(qc_cache$ringkasan)
  ) &&

  all(
    c(
      "file",
      "arah",
      "Q_score",
      "Frekuensi"
    ) %in% names(qc_cache$distribusi)
  ) &&

  all(
    c(
      "file",
      "arah",
      "Posisi",
      "n_basa",
      "Jumlah_Q"
    ) %in% names(qc_cache$profil)
  )

# Menggunakan kembali hasil QC jika valid
if (cache_valid) {

  qc_tab <- qc_cache$ringkasan
  qc_dist <- qc_cache$distribusi
  qc_pos <- qc_cache$profil

  sumber_qc <- "Hasil pemeriksaan sebelumnya"

} else {

  # Pemeriksaan kualitas setiap FASTQ
  qc_detail <- lapply(
    files_qc,

    function(f) {

      cat(
        "Memeriksa:",
        basename(f),
        "\n"
      )

      cek_kualitas(
        f,
        n = N_QC,
        detail = TRUE
      )
    }
  )

  # Menggabungkan ringkasan
  qc_tab <- do.call(
    rbind,

    lapply(
      qc_detail,
      function(x) x$ringkasan
    )
  )

  # Menggabungkan distribusi Q-score
  qc_dist <- do.call(
    rbind,

    lapply(
      qc_detail,
      function(x) x$distribusi
    )
  )

  # Menggabungkan profil posisi basa
  qc_pos <- do.call(
    rbind,

    lapply(
      qc_detail,
      function(x) x$profil
    )
  )

  sumber_qc <- "Pemeriksaan FASTQ"

  # Menyimpan hasil lengkap
  saveRDS(

    list(
      signature = qc_signature,
      ringkasan = qc_tab,
      distribusi = qc_dist,
      profil = qc_pos
    ),

    qc_rds
  )
}

# Merapikan identitas baris
rownames(qc_tab) <- NULL
rownames(qc_dist) <- NULL
rownames(qc_pos) <- NULL

# Validasi hasil pemeriksaan
stopifnot(
  nrow(qc_tab) == 48,

  !anyNA(qc_tab$arah),

  sum(qc_tab$arah == "R1") == 24,

  sum(qc_tab$arah == "R2") == 24,

  all(qc_tab$n_reads > 0),

  all(qc_tab$n_reads <= N_QC),

  all(qc_tab$n_basa > 0),

  all(qc_tab$Q20_pct >= 0),

  all(qc_tab$Q20_pct <= 100),

  all(qc_tab$Q30_pct >= 0),

  all(
    qc_tab$Q30_pct <= qc_tab$Q20_pct
  ),

  sum(qc_dist$Frekuensi) ==
    sum(qc_tab$n_basa),

  sum(qc_pos$n_basa) ==
    sum(qc_tab$n_basa)
)

# Menambahkan identitas Run
qc_tab$Run <- sub(
  "_[12]\\.fastq\\.gz$",
  "",
  qc_tab$file
)

# Menghubungkan metadata
idx_meta <- match(
  qc_tab$Run,
  meta$Run
)

stopifnot(!anyNA(idx_meta))

qc_tab$Fire <- as.character(
  meta$Fire[idx_meta]
)

qc_tab$Depth <- as.character(
  meta$Depth[idx_meta]
)

# Menyimpan hasil pemeriksaan
write.csv(
  qc_tab,
  qc_file,
  row.names = FALSE
)

write.csv(
  qc_dist,
  file.path(
    dir_out,
    "quality_score_distribution.csv"
  ),
  row.names = FALSE
)

write.csv(
  qc_pos,
  file.path(
    dir_out,
    "quality_position_profile.csv"
  ),
  row.names = FALSE
)

# Ringkasan jumlah reads dan basa
total_reads_qc <- sum(
  qc_tab$n_reads
)

total_basa_qc <- sum(
  qc_tab$n_basa
)

# Ringkasan pemeriksaan
ringkasan_qc <- data.frame(

  Keterangan = c(
    "Sumber hasil pemeriksaan",
    "Jumlah file FASTQ",
    "Jumlah file R1",
    "Jumlah file R2",
    "Maksimum reads per file",
    "Total reads yang diperiksa",
    "Total basa yang diperiksa"
  ),

  Hasil = c(
    sumber_qc,
    nrow(qc_tab),
    sum(qc_tab$arah == "R1"),
    sum(qc_tab$arah == "R2"),
    N_QC,
    total_reads_qc,
    total_basa_qc
  )
)

knitr::kable(
  ringkasan_qc,
  row.names = FALSE,
  caption = "Ringkasan Pemeriksaan Kualitas FASTQ"
)

# ---- ringkasan-kualitas-r1-r2 ----
# Ringkasan kualitas setiap arah reads
qc_summary <- qc_tab %>%

  dplyr::group_by(arah) %>%

  dplyr::summarise(

    Jumlah_File = dplyr::n(),

    Jumlah_Reads = sum(n_reads),

    Jumlah_Basa = sum(n_basa),

    Q20_pct = round(
      100 * sum(n_Q20) /
        sum(n_basa),
      2
    ),

    Q30_pct = round(
      100 * sum(n_Q30) /
        sum(n_basa),
      2
    ),

    .groups = "drop"
  )

# Menghitung rata-rata Q-score
# berdasarkan frekuensi seluruh basa
qc_mean <- qc_dist %>%

  dplyr::group_by(arah) %>%

  dplyr::summarise(

    Q_rata2 = round(
      sum(Q_score * Frekuensi) /
        sum(Frekuensi),
      2
    ),

    .groups = "drop"
  )

# Menggabungkan ringkasan
qc_summary <- dplyr::left_join(
  qc_summary,
  qc_mean,
  by = "arah"
)

# Mengambil hasil R1 dan R2
qc_R1 <- qc_summary[
  qc_summary$arah == "R1",
  ,
  drop = FALSE
]

qc_R2 <- qc_summary[
  qc_summary$arah == "R2",
  ,
  drop = FALSE
]

# Menentukan arah dengan rata-rata
# kualitas lebih tinggi
arah_Q_tertinggi <- if (

  qc_R1$Q_rata2 > qc_R2$Q_rata2

) {

  "R1"

} else if (

  qc_R1$Q_rata2 < qc_R2$Q_rata2

) {

  "R2"

} else {

  "R1 dan R2 memiliki nilai yang sama"
}

# Selisih rata-rata Q-score
selisih_Q <- round(
  abs(
    qc_R1$Q_rata2 -
      qc_R2$Q_rata2
  ),
  2
)

# Menampilkan tabel ringkasan
knitr::kable(

  qc_summary[
    ,
    c(
      "arah",
      "Jumlah_File",
      "Q_rata2",
      "Q20_pct",
      "Q30_pct"
    )
  ],

  col.names = c(
    "Arah",
    "Jumlah File",
    "Rata-rata Q",
    "Q20 (%)",
    "Q30 (%)"
  ),

  row.names = FALSE,

  caption = "Perbandingan Kualitas Forward dan Reverse Reads"
)

# ---- distribusi-phred-quality ----
# Menggabungkan distribusi setiap arah
qc_dist_summary <- qc_dist %>%

  dplyr::group_by(
    arah,
    Q_score
  ) %>%

  dplyr::summarise(

    Frekuensi = sum(Frekuensi),

    .groups = "drop"
  ) %>%

  dplyr::group_by(arah) %>%

  dplyr::mutate(

    Persentase =
      100 * Frekuensi /
      sum(Frekuensi)
  ) %>%

  dplyr::ungroup()

# Menghitung nilai Q-score unik
nilai_Q_R1 <- sort(
  unique(
    qc_dist_summary$Q_score[
      qc_dist_summary$arah == "R1"
    ]
  )
)

nilai_Q_R2 <- sort(
  unique(
    qc_dist_summary$Q_score[
      qc_dist_summary$arah == "R2"
    ]
  )
)

# Menentukan Q-score paling sering muncul
modus_Q <- qc_dist_summary %>%

  dplyr::group_by(arah) %>%

  dplyr::slice_max(
    order_by = Frekuensi,
    n = 1,
    with_ties = FALSE
  ) %>%

  dplyr::ungroup()

modus_R1 <- modus_Q$Q_score[
  modus_Q$arah == "R1"
]

modus_R2 <- modus_Q$Q_score[
  modus_Q$arah == "R2"
]

# Visualisasi distribusi Q-score
p_q_dist <- ggplot(

  qc_dist_summary,

  aes(
    x = Q_score,
    y = Persentase,
    fill = arah
  )
) +

  geom_col(
    width = 0.8,
    alpha = 0.8
  ) +

  geom_vline(
    xintercept = 20,
    linetype = "dashed",
    color = "grey40"
  ) +

  geom_vline(
    xintercept = 30,
    linetype = "dashed",
    color = "darkgreen"
  ) +

  facet_wrap(
    ~ arah,
    ncol = 1
  ) +

  scale_fill_manual(
    values = c(
      "R1" = "#377EB8",
      "R2" = "#E69F00"
    )
  ) +

  labs(
    title = "Distribusi Phred Quality Score",
    x = "Phred Quality Score",
    y = "Persentase Basa (%)"
  ) +

  theme_minimal() +

  theme(
    legend.position = "none"
  )

print(p_q_dist)

ggsave(

  file.path(
    dir_fig,
    "QC_distribusi_Q_score.png"
  ),

  plot = p_q_dist,
  width = 9,
  height = 5,
  dpi = 300
)

# ---- profil-kualitas-posisi ----
# Menggabungkan profil berdasarkan posisi
qc_pos_summary <- qc_pos %>%

  dplyr::group_by(
    arah,
    Posisi
  ) %>%

  dplyr::summarise(

    Jumlah_Basa = sum(n_basa),

    Q_mean = sum(Jumlah_Q) /
      sum(n_basa),

    .groups = "drop"
  )

# Profil posisi R1
profil_R1 <- qc_pos_summary[
  qc_pos_summary$arah == "R1",
  ,
  drop = FALSE
]

# Profil posisi R2
profil_R2 <- qc_pos_summary[
  qc_pos_summary$arah == "R2",
  ,
  drop = FALSE
]

# Fungsi mencari kualitas pada posisi tertentu
ambil_Q_posisi <- function(
    data,
    posisi) {

  x <- data$Q_mean[
    data$Posisi == posisi
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  round(x[1], 2)
}

# Mengevaluasi posisi pemotongan lama
Q_R1_250 <- ambil_Q_posisi(
  profil_R1,
  250
)

Q_R2_200 <- ambil_Q_posisi(
  profil_R2,
  200
)

# Membuat visualisasi profil kualitas
p_q_pos <- ggplot(

  qc_pos_summary,

  aes(
    x = Posisi,
    y = Q_mean,
    color = arah
  )
) +

  geom_line(
    linewidth = 0.8
  ) +

  geom_hline(
    yintercept = 20,
    linetype = "dashed",
    color = "grey40"
  ) +

  geom_hline(
    yintercept = 30,
    linetype = "dashed",
    color = "darkgreen"
  ) +

  geom_vline(
    xintercept = 250,
    linetype = "dotted",
    color = "#377EB8"
  ) +

  geom_vline(
    xintercept = 200,
    linetype = "dotted",
    color = "#E69F00"
  ) +

  scale_color_manual(
    values = c(
      "R1" = "#377EB8",
      "R2" = "#E69F00"
    )
  ) +

  labs(
    title = "Profil Kualitas Berdasarkan Posisi Basa",
    x = "Posisi Basa (bp)",
    y = "Rata-rata Phred Quality Score",
    color = "Arah Reads"
  ) +

  theme_minimal()

print(p_q_pos)

ggsave(

  file.path(
    dir_fig,
    "QC_profil_posisi_basa.png"
  ),

  plot = p_q_pos,
  width = 9,
  height = 5,
  dpi = 300
)

# ---- identifikasi-primer ----
# Sekuens primer sesuai penelitian
PRIMER_F <- "GTGYCAGCMGCCGCGGTAA"
PRIMER_R <- "CCGYCAATTYMTTTRAGTTT"

# Jumlah reads yang diperiksa
N_PRIMER_QC <- 2000L

# Toleransi perbedaan basa
MAX_MISMATCH_PRIMER <- 1L

# Ambang pemeriksaan primer
MIN_PRIMER_PCT <- 80

# Memeriksa format sekuens primer
stopifnot(
  grepl("^[ACGTRYSWKMBDHVN]+$", PRIMER_F),
  grepl("^[ACGTRYSWKMBDHVN]+$", PRIMER_R)
)

# Informasi primer
informasi_primer <- data.frame(
  Primer = c("515F", "926R"),

  Arah = c("Forward", "Reverse"),

  Sekuens = c(PRIMER_F, PRIMER_R),

  Panjang_bp = c(
    nchar(PRIMER_F),
    nchar(PRIMER_R)
  ),

  Target = c("V4-V5", "V4-V5")
)

knitr::kable(
  informasi_primer,
  row.names = FALSE,
  caption = "Informasi Primer yang Digunakan"
)

# ---- fungsi-pemeriksaan-panjang-primer ----
# Memanggil package yang diperlukan
library(ShortRead)
library(Biostrings)

# Fungsi utama pemeriksaan reads
cek_reads_primer <- function(
    f,
    primer,
    n = N_PRIMER_QC,
    max_mismatch = MAX_MISMATCH_PRIMER) {

  # Memastikan file tersedia
  stopifnot(file.exists(f))

  # Membaca sebagian reads
  streamer <- FastqStreamer(
    f,
    n = n
  )

  on.exit(close(streamer), add = TRUE)

  fq <- yield(streamer)

  # Memastikan reads tersedia
  if (length(fq) == 0) {
    stop("FASTQ tidak memiliki reads: ", f)
  }

  # Mengambil sekuens DNA
  rd <- sread(fq)

  # Menghitung panjang setiap read
  panjang <- width(rd)

  # Menentukan arah pembacaan
  arah <- ifelse(
    grepl("_1\\.fastq\\.gz$", basename(f)),
    "R1",
    ifelse(
      grepl("_2\\.fastq\\.gz$", basename(f)),
      "R2",
      NA_character_
    )
  )

  # Mengambil identitas Run
  run_id <- sub(
    "_[12]\\.fastq\\.gz$",
    "",
    basename(f)
  )

  # Ringkasan panjang reads
  ringkasan_panjang <- data.frame(
    File = basename(f),
    Run = run_id,
    Arah = arah,

    Jumlah_Reads = length(panjang),

    Minimum = min(panjang),

    Q1 = unname(
      quantile(panjang, 0.25)
    ),

    Median = median(panjang),

    Mean = round(
      mean(panjang), 2
    ),

    Q3 = unname(
      quantile(panjang, 0.75)
    ),

    Maximum = max(panjang),

    SD = sd(panjang),

    stringsAsFactors = FALSE
  )

  # Distribusi panjang reads
  tab_panjang <- table(panjang)

  distribusi_panjang <- data.frame(
    File = basename(f),
    Run = run_id,
    Arah = arah,

    Panjang_bp = as.numeric(
      names(tab_panjang)
    ),

    Frekuensi = as.numeric(
      tab_panjang
    )
  )

  # Memilih reads yang cukup panjang
  panjang_primer <- nchar(primer)

  rd_valid <- rd[
    panjang >= panjang_primer
  ]

  # Jumlah reads yang dapat diperiksa
  n_valid <- length(rd_valid)

  # Pemeriksaan primer
  if (n_valid > 0) {

    # Mengambil bagian awal reads
    pre <- subseq(
      rd_valid,
      start = 1,
      width = panjang_primer
    )

    # Pemeriksaan tanpa mismatch
    cocok_exact <- vcountPattern(
      DNAString(primer),
      pre,
      max.mismatch = 0,
      fixed = FALSE
    ) > 0

    # Pemeriksaan dengan toleransi mismatch
    cocok_toleransi <- vcountPattern(
      DNAString(primer),
      pre,
      max.mismatch = max_mismatch,
      fixed = FALSE
    ) > 0

    n_exact <- sum(cocok_exact)

    n_cocok <- sum(cocok_toleransi)

  } else {

    n_exact <- 0L
    n_cocok <- 0L
  }

  # Ringkasan keberadaan primer
  ringkasan_primer <- data.frame(
    File = basename(f),
    Run = run_id,
    Arah = arah,

    Primer = primer,

    Panjang_Primer = panjang_primer,

    Jumlah_Reads = length(rd),

    Reads_Diperiksa = n_valid,

    Reads_Terlalu_Pendek =
      length(rd) - n_valid,

    Primer_Exact = n_exact,

    Primer_Toleransi = n_cocok,

    Exact_pct = if (n_valid > 0) {
      100 * n_exact / n_valid
    } else {
      NA_real_
    },

    Primer_pct = if (n_valid > 0) {
      100 * n_cocok / n_valid
    } else {
      NA_real_
    }
  )

  # Mengembalikan seluruh hasil
  list(
    panjang = ringkasan_panjang,
    distribusi = distribusi_panjang,
    primer = ringkasan_primer
  )
}

# Mempertahankan fungsi panjang reads lama
cek_panjang <- function(f) {

  primer <- if (
    grepl("_1\\.fastq\\.gz$", basename(f))
  ) {
    PRIMER_F
  } else {
    PRIMER_R
  }

  cek_reads_primer(
    f,
    primer
  )$panjang
}

# Mempertahankan fungsi primer lama
frac_primer <- function(f, primer) {

  hasil <- cek_reads_primer(
    f,
    primer
  )

  hasil$primer$Primer_pct / 100
}

# ---- pemeriksaan-panjang-primer ----
# Memastikan data tersedia
stopifnot(
  length(fnFs) == 24,
  length(fnRs) == 24,
  identical(names(fnFs), sample.names),
  identical(names(fnRs), sample.names),
  all(file.exists(fnFs)),
  all(file.exists(fnRs))
)

# Daftar file yang diperiksa
files_reads <- unname(
  c(fnFs, fnRs)
)

# Primer untuk setiap file
primer_reads <- c(
  rep(PRIMER_F, length(fnFs)),
  rep(PRIMER_R, length(fnRs))
)

# Lokasi penyimpanan hasil
panjang_file <- file.path(
  dir_out,
  "read_length_check.csv"
)

primer_file <- file.path(
  dir_out,
  "primer_check.csv"
)

cache_reads_file <- file.path(
  dir_out,
  "read_length_primer_detail.rds"
)

primer_legacy_file <- file.path(
  dir_out,
  "primer_check_legacy.csv"
)

# Mencadangkan hasil primer lama
if (
  file.exists(primer_file) &&
  !file.exists(cache_reads_file) &&
  !file.exists(primer_legacy_file)
) {

  file.copy(
    primer_file,
    primer_legacy_file
  )
}

# Menghubungkan file dengan manifest
idx_reads <- match(
  basename(files_reads),
  fastq_manifest$File
)

stopifnot(
  !anyNA(idx_reads),
  all(
    fastq_manifest$MD5_valid[idx_reads]
  )
)

# Informasi file sumber
info_reads <- file.info(files_reads)

# Identitas data dan metode pemeriksaan
signature_reads <- list(
  files = basename(files_reads),

  md5 = as.character(
    fastq_manifest$MD5[idx_reads]
  ),

  ukuran = as.numeric(
    info_reads$size
  ),

  modifikasi = as.numeric(
    info_reads$mtime
  ),

  primer_F = PRIMER_F,
  primer_R = PRIMER_R,

  n_reads = N_PRIMER_QC,

  max_mismatch = MAX_MISMATCH_PRIMER,

  metode = "prefix_IUPAC_v1",

  ShortRead_version = as.character(
    packageVersion("ShortRead")
  ),

  Biostrings_version = as.character(
    packageVersion("Biostrings")
  )
)

# Membaca cache lama
cache_reads <- NULL

if (file.exists(cache_reads_file)) {

  cache_reads <- tryCatch(
    readRDS(cache_reads_file),
    error = function(e) NULL
  )
}

# Memeriksa kesesuaian cache
cache_reads_valid <-
  is.list(cache_reads) &&

  all(
    c(
      "signature",
      "panjang",
      "distribusi",
      "primer"
    ) %in% names(cache_reads)
  ) &&

  identical(
    cache_reads$signature,
    signature_reads
  ) &&

  is.data.frame(cache_reads$panjang) &&

  is.data.frame(cache_reads$distribusi) &&

  is.data.frame(cache_reads$primer) &&

  nrow(cache_reads$panjang) == 48 &&

  nrow(cache_reads$primer) == 48 &&

  identical(
    as.character(cache_reads$panjang$File),
    basename(files_reads)
  ) &&

  identical(
    as.character(cache_reads$primer$File),
    basename(files_reads)
  )

# Menggunakan cache jika sesuai
if (cache_reads_valid) {

  panjang_reads <- cache_reads$panjang

  distribusi_reads <- cache_reads$distribusi

  primer_detail <- cache_reads$primer

  sumber_panjang_primer <-
    "Hasil pemeriksaan sebelumnya"

} else {

  # Memeriksa setiap FASTQ
  hasil_reads <- lapply(
    seq_along(files_reads),

    function(i) {

      cat(
        "Memeriksa:",
        basename(files_reads[i]),
        "\n"
      )

      cek_reads_primer(
        f = files_reads[i],

        primer = primer_reads[i],

        n = N_PRIMER_QC,

        max_mismatch = MAX_MISMATCH_PRIMER
      )
    }
  )

  # Menggabungkan hasil panjang reads
  panjang_reads <- do.call(
    rbind,

    lapply(
      hasil_reads,
      function(x) x$panjang
    )
  )

  # Menggabungkan distribusi panjang
  distribusi_reads <- do.call(
    rbind,

    lapply(
      hasil_reads,
      function(x) x$distribusi
    )
  )

  # Menggabungkan hasil primer
  primer_detail <- do.call(
    rbind,

    lapply(
      hasil_reads,
      function(x) x$primer
    )
  )

  sumber_panjang_primer <-
    "Pemeriksaan FASTQ"
}

# Merapikan identitas baris
rownames(panjang_reads) <- NULL
rownames(distribusi_reads) <- NULL
rownames(primer_detail) <- NULL

# Memeriksa hasil
stopifnot(
  nrow(panjang_reads) == 48,

  nrow(primer_detail) == 48,

  !anyNA(panjang_reads$Arah),

  !anyNA(primer_detail$Arah),

  all(panjang_reads$Jumlah_Reads > 0),

  all(
    panjang_reads$Jumlah_Reads <=
      N_PRIMER_QC
  ),

  all(panjang_reads$Minimum > 0),

  all(
    panjang_reads$Minimum <=
      panjang_reads$Median
  ),

  all(
    panjang_reads$Median <=
      panjang_reads$Maximum
  ),

  identical(
    panjang_reads$File,
    primer_detail$File
  ),

  all(
    panjang_reads$Jumlah_Reads ==
      primer_detail$Jumlah_Reads
  ),

  sum(distribusi_reads$Frekuensi) ==
    sum(panjang_reads$Jumlah_Reads),

  all(
    primer_detail$Primer_Exact <=
      primer_detail$Primer_Toleransi
  ),

  all(
    primer_detail$Primer_Toleransi <=
      primer_detail$Reads_Diperiksa
  ),

  all(
    primer_detail$Reads_Diperiksa +
      primer_detail$Reads_Terlalu_Pendek ==
      primer_detail$Jumlah_Reads
  )
)

# Menyimpan cache setelah validasi
if (!cache_reads_valid) {

  saveRDS(
    list(
      signature = signature_reads,
      panjang = panjang_reads,
      distribusi = distribusi_reads,
      primer = primer_detail
    ),

    cache_reads_file
  )
}

# Menyimpan hasil pemeriksaan
write.csv(
  panjang_reads,
  panjang_file,
  row.names = FALSE
)

write.csv(
  distribusi_reads,
  file.path(
    dir_out,
    "read_length_distribution.csv"
  ),
  row.names = FALSE
)

write.csv(
  primer_detail,
  file.path(
    dir_out,
    "primer_check_detail.csv"
  ),
  row.names = FALSE
)

# Ringkasan panjang reads setiap arah
ringkasan_panjang <- distribusi_reads %>%

  dplyr::group_by(Arah) %>%

  dplyr::summarise(

    Jumlah_File = dplyr::n_distinct(File),

    Jumlah_Reads = sum(Frekuensi),

    Minimum = min(Panjang_bp),

    Mean = round(
      sum(Panjang_bp * Frekuensi) /
        sum(Frekuensi),
      2
    ),

    Median = median(
      rep(Panjang_bp, Frekuensi)
    ),

    Maximum = max(Panjang_bp),

    .groups = "drop"
  )

# Mengambil ringkasan R1 dan R2
panjang_R1 <- ringkasan_panjang[
  ringkasan_panjang$Arah == "R1",
  ,
  drop = FALSE
]

panjang_R2 <- ringkasan_panjang[
  ringkasan_panjang$Arah == "R2",
  ,
  drop = FALSE
]

# Total reads yang diperiksa
total_reads_panjang <- sum(
  panjang_reads$Jumlah_Reads
)

# Menampilkan ringkasan
knitr::kable(
  ringkasan_panjang,
  row.names = FALSE,
  caption = "Ringkasan Panjang Forward dan Reverse Reads"
)

# ---- distribusi-panjang-reads ----
# Menggabungkan distribusi panjang reads
distribusi_panjang_summary <- distribusi_reads %>%

  dplyr::group_by(
    Arah,
    Panjang_bp
  ) %>%

  dplyr::summarise(
    Frekuensi = sum(Frekuensi),
    .groups = "drop"
  ) %>%

  dplyr::group_by(Arah) %>%

  dplyr::mutate(
    Persentase =
      100 * Frekuensi /
      sum(Frekuensi)
  ) %>%

  dplyr::ungroup()

# Panjang reads yang paling sering ditemukan
modus_panjang <- distribusi_panjang_summary %>%

  dplyr::group_by(Arah) %>%

  dplyr::slice_max(
    Frekuensi,
    n = 1,
    with_ties = FALSE
  ) %>%

  dplyr::ungroup()

modus_panjang_R1 <- modus_panjang$Panjang_bp[
  modus_panjang$Arah == "R1"
]

modus_panjang_R2 <- modus_panjang$Panjang_bp[
  modus_panjang$Arah == "R2"
]

# Parameter pemotongan sebelumnya
# Hanya digunakan sebagai referensi evaluasi
trunc_referensi <- data.frame(
  Arah = c("R1", "R2"),
  Batas = c(250, 200)
)

# Evaluasi panjang terhadap parameter lama
evaluasi_panjang <- distribusi_panjang_summary %>%

  dplyr::left_join(
    trunc_referensi,
    by = "Arah"
  ) %>%

  dplyr::group_by(Arah) %>%

  dplyr::summarise(

    Persen_Memenuhi = round(
      100 *
        sum(
          Frekuensi[Panjang_bp >= Batas]
        ) /
        sum(Frekuensi),
      2
    ),

    .groups = "drop"
  )

persen_panjang_R1 <- evaluasi_panjang$Persen_Memenuhi[
  evaluasi_panjang$Arah == "R1"
]

persen_panjang_R2 <- evaluasi_panjang$Persen_Memenuhi[
  evaluasi_panjang$Arah == "R2"
]

# Visualisasi distribusi panjang
p_panjang <- ggplot(
  distribusi_panjang_summary,

  aes(
    x = Panjang_bp,
    y = Persentase,
    fill = Arah
  )
) +

  geom_col(
    width = 0.8
  ) +

  geom_vline(
    data = trunc_referensi,

    aes(xintercept = Batas),

    linetype = "dashed",
    color = "red"
  ) +

  facet_wrap(
    ~ Arah,
    ncol = 1
  ) +

  scale_fill_manual(
    values = c(
      "R1" = "#377EB8",
      "R2" = "#E69F00"
    )
  ) +

  labs(
    title = "Distribusi Panjang Reads",
    x = "Panjang Reads (bp)",
    y = "Persentase Reads (%)"
  ) +

  theme_minimal() +

  theme(
    legend.position = "none"
  )

print(p_panjang)

# Menyimpan visualisasi
ggsave(
  file.path(
    dir_fig,
    "Distribusi_Panjang_Reads.png"
  ),

  plot = p_panjang,
  width = 8,
  height = 5,
  dpi = 300
)

# ---- hasil-pemeriksaan-primer ----
# Memisahkan hasil primer R1
primer_R1 <- primer_detail[
  primer_detail$Arah == "R1",
  ,
  drop = FALSE
]

# Memisahkan hasil primer R2
primer_R2 <- primer_detail[
  primer_detail$Arah == "R2",
  ,
  drop = FALSE
]

# Menyesuaikan urutan Run
primer_R1 <- primer_R1[
  match(sample.names, primer_R1$Run),
  ,
  drop = FALSE
]

primer_R2 <- primer_R2[
  match(sample.names, primer_R2$Run),
  ,
  drop = FALSE
]

# Memeriksa identitas Run
stopifnot(
  nrow(primer_R1) == 24,
  nrow(primer_R2) == 24,

  identical(
    as.character(primer_R1$Run),
    sample.names
  ),

  identical(
    as.character(primer_R2$Run),
    sample.names
  )
)

# Mempertahankan format tabel lama
tab_primer <- data.frame(

  sampel = sample.names,

  R1_berprimer_pct = round(
    primer_R1$Primer_pct,
    1
  ),

  R2_berprimer_pct = round(
    primer_R2$Primer_pct,
    1
  )
)

# Menyimpan hasil pemeriksaan primer
write.csv(
  tab_primer,
  primer_file,
  row.names = FALSE
)

# Menampilkan hasil setiap sampel
knitr::kable(
  tab_primer,
  row.names = FALSE,
  caption = "Persentase Keberadaan Primer pada Setiap Sampel"
)

# ---- ringkasan-pemeriksaan-primer ----
# Ringkasan keberadaan primer
ringkasan_primer <- primer_detail %>%

  dplyr::group_by(Arah) %>%

  dplyr::summarise(

    Jumlah_File = dplyr::n(),

    Reads_Diperiksa = sum(
      Reads_Diperiksa
    ),

    Reads_Terlalu_Pendek = sum(
      Reads_Terlalu_Pendek
    ),

    Exact_pct = if (
      sum(Reads_Diperiksa) > 0
    ) {
      round(
        100 * sum(Primer_Exact) /
          sum(Reads_Diperiksa),
        2
      )
    } else {
      NA_real_
    },

    Primer_pct = if (
      sum(Reads_Diperiksa) > 0
    ) {
      round(
        100 * sum(Primer_Toleransi) /
          sum(Reads_Diperiksa),
        2
      )
    } else {
      NA_real_
    },

    Minimum_pct = round(
      min(Primer_pct_file <- primer_detail$Primer_pct[
        primer_detail$Arah == dplyr::cur_group()$Arah
      ]),
      2
    ),

    .groups = "drop"
  )

# Ringkasan setiap arah
hasil_primer_R1 <- ringkasan_primer[
  ringkasan_primer$Arah == "R1",
  ,
  drop = FALSE
]

hasil_primer_R2 <- ringkasan_primer[
  ringkasan_primer$Arah == "R2",
  ,
  drop = FALSE
]

# Menampilkan tabel ringkasan
knitr::kable(
  ringkasan_primer,
  row.names = FALSE,
  caption = "Ringkasan Keberadaan Primer"
)

# ---- validasi-keberadaan-primer ----
# Menggunakan persentase sebelum pembulatan
primer_R1_valid <-
  !is.na(primer_R1$Primer_pct) &
  primer_R1$Primer_pct >= MIN_PRIMER_PCT

primer_R2_valid <-
  !is.na(primer_R2$Primer_pct) &
  primer_R2$Primer_pct >= MIN_PRIMER_PCT

# Validasi setiap pasangan
primer_pasangan_valid <-
  primer_R1_valid &
  primer_R2_valid

# Menghitung jumlah sampel
jumlah_primer_R1_valid <- sum(
  primer_R1_valid
)

jumlah_primer_R2_valid <- sum(
  primer_R2_valid
)

jumlah_primer_pasangan_valid <- sum(
  primer_pasangan_valid
)

jumlah_primer_tidak_valid <- length(
  sample.names
) - jumlah_primer_pasangan_valid

# Membentuk tabel validasi
validasi_primer <- data.frame(

  Run = sample.names,

  R1_pct = primer_R1$Primer_pct,

  R2_pct = primer_R2$Primer_pct,

  Status_R1 = ifelse(
    primer_R1_valid,
    "Memenuhi",
    "Tidak memenuhi"
  ),

  Status_R2 = ifelse(
    primer_R2_valid,
    "Memenuhi",
    "Tidak memenuhi"
  ),

  Status_Pasangan = ifelse(
    primer_pasangan_valid,
    "Memenuhi",
    "Tidak memenuhi"
  )
)

# Menyimpan hasil validasi
write.csv(
  validasi_primer,
  file.path(
    dir_out,
    "primer_validation.csv"
  ),
  row.names = FALSE
)

# Ringkasan validasi
ringkasan_validasi_primer <- data.frame(

  Keterangan = c(
    "Jumlah Run penelitian",
    "Ambang pemeriksaan primer (%)",
    "R1 memenuhi kriteria",
    "R2 memenuhi kriteria",
    "Pasangan memenuhi kriteria",
    "Pasangan tidak memenuhi kriteria",
    "Status pemeriksaan"
  ),

  Hasil = c(
    length(sample.names),
    MIN_PRIMER_PCT,
    jumlah_primer_R1_valid,
    jumlah_primer_R2_valid,
    jumlah_primer_pasangan_valid,
    jumlah_primer_tidak_valid,

    ifelse(
      jumlah_primer_tidak_valid == 0,
      "Berhasil",
      "Perlu evaluasi"
    )
  )
)

knitr::kable(
  ringkasan_validasi_primer,
  row.names = FALSE,
  caption = "Ringkasan Validasi Keberadaan Primer"
)

# Menghentikan proses apabila tidak memenuhi
if (jumlah_primer_tidak_valid > 0) {

  print(
    validasi_primer[
      !primer_pasangan_valid,
      ,
      drop = FALSE
    ]
  )

  stop(
    paste(
      "Terdapat",
      jumlah_primer_tidak_valid,
      "pasangan FASTQ yang memerlukan evaluasi primer."
    )
  )
}

# ---- parameter-filtering ----
# Memanggil package DADA2
library(dada2)

# Posisi pemotongan reads
TRUNC_F <- 250L
TRUNC_R <- 200L

# Panjang primer yang dihapus
TRIM_LEFT <- c(
  nchar(PRIMER_F),
  nchar(PRIMER_R)
)

# Parameter kualitas
MAX_N <- 0L
MAX_EE <- c(2, 2)
TRUNC_Q <- 2L

# Penghapusan PhiX
RM_PHIX <- TRUE

# Penyimpanan FASTQ terkompresi
COMPRESS_FASTQ <- TRUE

# Pengaturan multithreading
MT <- .Platform$OS.type != "windows"

# Panjang reads setelah trimming
PANJANG_F <- TRUNC_F - TRIM_LEFT[1]
PANJANG_R <- TRUNC_R - TRIM_LEFT[2]

# Memeriksa parameter
stopifnot(
  length(TRIM_LEFT) == 2,
  length(MAX_EE) == 2,
  PANJANG_F > 0,
  PANJANG_R > 0,
  all(MAX_EE > 0),
  MAX_N >= 0,
  TRUNC_Q >= 0
)

# Informasi parameter
parameter_filtering <- data.frame(
  Parameter = c(
    "truncLen R1",
    "truncLen R2",
    "trimLeft R1",
    "trimLeft R2",
    "Panjang akhir R1",
    "Panjang akhir R2",
    "maxN",
    "maxEE R1",
    "maxEE R2",
    "truncQ",
    "rm.phix",
    "compress",
    "multithread"
  ),

  Nilai = c(
    TRUNC_F,
    TRUNC_R,
    TRIM_LEFT[1],
    TRIM_LEFT[2],
    PANJANG_F,
    PANJANG_R,
    MAX_N,
    MAX_EE[1],
    MAX_EE[2],
    TRUNC_Q,
    RM_PHIX,
    COMPRESS_FASTQ,
    MT
  )
)

knitr::kable(
  parameter_filtering,
  row.names = FALSE,
  caption = "Parameter Filtering dan Trimming"
)

# Menyimpan informasi parameter
write.csv(
  parameter_filtering,
  file.path(
    dir_out,
    "filtering_parameters.csv"
  ),
  row.names = FALSE
)

# ---- evaluasi-overlap ----
# Minimum overlap default mergePairs DADA2
MIN_OVERLAP <- 12L

# Skenario panjang amplikon tanpa primer
skenario_amplicon <- seq(
  350,
  420,
  by = 10
)

# Evaluasi overlap
evaluasi_overlap <- data.frame(
  Panjang_Amplicon = skenario_amplicon,

  Panjang_R1 = PANJANG_F,

  Panjang_R2 = PANJANG_R,

  Overlap = PANJANG_F +
    PANJANG_R -
    skenario_amplicon
)

# Status kecukupan overlap
evaluasi_overlap$Status <- ifelse(
  evaluasi_overlap$Overlap >= MIN_OVERLAP,

  "Memenuhi panjang minimum",

  "Tidak memenuhi panjang minimum"
)

# Panjang maksimum amplikon
# yang memenuhi overlap minimum
maks_amplicon <- PANJANG_F +
  PANJANG_R -
  MIN_OVERLAP

knitr::kable(
  evaluasi_overlap,
  row.names = FALSE,
  caption = "Evaluasi Teoretis Kecukupan Overlap"
)

# ---- persiapan-filtering ----
# Pengaturan keamanan komputasi
# FALSE: tidak menjalankan filtering ulang
IZINKAN_FILTER_ULANG <- FALSE

# Mengizinkan penggunaan cache lama
# setelah lolos pemeriksaan kompatibilitas
IZINKAN_CACHE_LAMA <- TRUE

# Memastikan identitas sampel sesuai
stopifnot(
  length(sample.names) == 24,
  !anyDuplicated(sample.names),

  length(fnFs) == 24,
  length(fnRs) == 24,

  identical(names(fnFs), sample.names),
  identical(names(fnRs), sample.names),

  all(file.exists(fnFs)),
  all(file.exists(fnRs))
)

# Mempertahankan nama folder asli
filter_tag <- paste0(
  "F", TRUNC_F,
  "_R", TRUNC_R,
  "_L",
  paste(TRIM_LEFT, collapse = "-")
)

dir_filt <- file.path(
  "data",
  paste0("filtered_", filter_tag)
)

dir.create(
  dir_filt,
  showWarnings = FALSE,
  recursive = TRUE
)

# Lokasi FASTQ hasil filtering
filtFs <- file.path(
  dir_filt,
  paste0(sample.names, "_F_filt.fastq.gz")
)

filtRs <- file.path(
  dir_filt,
  paste0(sample.names, "_R_filt.fastq.gz")
)

names(filtFs) <- sample.names
names(filtRs) <- sample.names

# Lokasi cache hasil filtering
f_out <- file.path(
  dir_filt,
  "filter_out.rds"
)

# Lokasi catatan validasi baru
f_manifest <- file.path(
  dir_filt,
  "filter_manifest.rds"
)

# Fungsi identitas file
identitas_file <- function(files) {

  info <- file.info(files)

  data.frame(
    File = basename(files),
    Ukuran = as.numeric(info$size),
    Modifikasi = as.numeric(info$mtime),
    stringsAsFactors = FALSE
  )
}

# Identitas FASTQ mentah
raw_files <- unname(c(fnFs, fnRs))

# Menghubungkan dengan manifest MD5
idx_filter <- match(
  basename(raw_files),
  fastq_manifest$File
)

stopifnot(
  !anyNA(idx_filter),
  all(fastq_manifest$MD5_valid[idx_filter])
)

# Parameter dan identitas data saat ini
signature_filter <- list(
  sample_names = sample.names,

  raw_files = identitas_file(raw_files),

  raw_md5 = as.character(
    fastq_manifest$MD5[idx_filter]
  ),

  truncLen = c(TRUNC_F, TRUNC_R),

  trimLeft = TRIM_LEFT,

  primer = c(PRIMER_F, PRIMER_R),

  maxN = MAX_N,

  maxEE = MAX_EE,

  truncQ = TRUNC_Q,

  rm.phix = RM_PHIX,

  compress = COMPRESS_FASTQ
)

# Informasi keberadaan hasil lama
informasi_cache <- data.frame(
  Keterangan = c(
    "Folder hasil filtering",
    "Jumlah FASTQ R1 tersedia",
    "Jumlah FASTQ R2 tersedia",
    "filter_out.rds tersedia",
    "filter_manifest.rds tersedia"
  ),

  Hasil = c(
    dir_filt,
    sum(file.exists(filtFs)),
    sum(file.exists(filtRs)),
    file.exists(f_out),
    file.exists(f_manifest)
  )
)

knitr::kable(
  informasi_cache,
  row.names = FALSE,
  caption = "Ketersediaan Hasil Filtering Sebelumnya"
)

# ---- fungsi-validasi-filtering ----
# Fungsi validasi struktur filter_out.rds
validasi_filter_out <- function(x) {

  if (
    !(is.matrix(x) || is.data.frame(x))
  ) {
    return(FALSE)
  }

  if (
    !all(
      c("reads.in", "reads.out") %in%
        colnames(x)
    )
  ) {
    return(FALSE)
  }

  if (
    nrow(x) != length(sample.names) ||
    is.null(rownames(x)) ||
    anyDuplicated(rownames(x)) ||
    !setequal(rownames(x), sample.names)
  ) {
    return(FALSE)
  }

  reads_in <- x[, "reads.in"]
  reads_out <- x[, "reads.out"]

  if (
    !is.numeric(reads_in) ||
    !is.numeric(reads_out)
  ) {
    return(FALSE)
  }

  all(
    is.finite(reads_in),
    is.finite(reads_out),
    reads_in > 0,
    reads_out > 0,
    reads_out <= reads_in,
    reads_in == floor(reads_in),
    reads_out == floor(reads_out)
  )
}

# Fungsi pemeriksaan FASTQ hasil filtering
cek_fastq_filtered <- function(
    f,
    jumlah_diharapkan,
    panjang_diharapkan,
    n = 2000L) {

  if (!file.exists(f)) {
    stop("File tidak ditemukan: ", f)
  }

  if (
    is.na(file.info(f)$size) ||
    file.info(f)$size <= 0
  ) {
    stop("File kosong: ", f)
  }

  # Menghitung jumlah reads dalam FASTQ
  jumlah_reads <- as.numeric(
    ShortRead::countFastq(f)$records
  )

  # Memeriksa sebagian reads
  streamer <- ShortRead::FastqStreamer(
    f,
    n = n
  )

  on.exit(close(streamer), add = TRUE)

  fq <- ShortRead::yield(streamer)

  if (length(fq) == 0) {
    stop("FASTQ tidak memiliki reads: ", f)
  }

  rd <- ShortRead::sread(fq)
  panjang <- width(rd)

  # Pemeriksaan basa N
  jumlah_N <- Biostrings::vcountPattern(
    "N",
    rd,
    fixed = TRUE
  )

  data.frame(
    File = basename(f),

    Jumlah_Diharapkan = jumlah_diharapkan,

    Jumlah_Aktual = jumlah_reads,

    Reads_QC = length(fq),

    Panjang_Minimum = min(panjang),

    Panjang_Maksimum = max(panjang),

    Panjang_Diharapkan = panjang_diharapkan,

    Jumlah_Sesuai =
      jumlah_reads == jumlah_diharapkan,

    Panjang_Sesuai =
      all(panjang == panjang_diharapkan),

    Tanpa_N =
      all(jumlah_N == 0),

    stringsAsFactors = FALSE
  )
}

# Fungsi validasi seluruh FASTQ
validasi_semua_filtered <- function(out) {

  hasil_F <- lapply(
    sample.names,

    function(s) {

      cek_fastq_filtered(
        f = filtFs[s],

        jumlah_diharapkan =
          out[s, "reads.out"],

        panjang_diharapkan =
          PANJANG_F
      )
    }
  )

  hasil_R <- lapply(
    sample.names,

    function(s) {

      cek_fastq_filtered(
        f = filtRs[s],

        jumlah_diharapkan =
          out[s, "reads.out"],

        panjang_diharapkan =
          PANJANG_R
      )
    }
  )

  hasil <- do.call(
    rbind,
    c(hasil_F, hasil_R)
  )

  hasil$Run <- rep(
    sample.names,
    times = 2
  )

  hasil$Arah <- rep(
    c("R1", "R2"),
    each = length(sample.names)
  )

  hasil$Valid <- with(
    hasil,
    Jumlah_Sesuai &
      Panjang_Sesuai &
      Tanpa_N
  )

  rownames(hasil) <- NULL

  hasil
}

# ---- pelaksanaan-filtering ----
# Inisialisasi hasil
out_lama <- NULL
manifest_lama <- NULL
validasi_filtered <- NULL

cache_filter_valid <- FALSE
sumber_filtering <- "Belum tersedia"
asal_cache <- "Belum diketahui"

# Memeriksa kelengkapan file lama
file_lengkap <-
  file.exists(f_out) &&
  all(file.exists(filtFs)) &&
  all(file.exists(filtRs))

# Membaca hasil filtering lama
if (file_lengkap) {

  out_lama <- tryCatch(
    readRDS(f_out),
    error = function(e) NULL
  )
}

# Memeriksa struktur hasil lama
struktur_valid <- validasi_filter_out(
  out_lama
)

# Membaca manifest jika tersedia
if (file.exists(f_manifest)) {

  manifest_lama <- tryCatch(
    readRDS(f_manifest),
    error = function(e) NULL
  )
}

# Pemeriksaan cache
if (file_lengkap && struktur_valid) {

  out_lama <- out_lama[
    sample.names,
    ,
    drop = FALSE
  ]

  # Identitas file hasil filtering
  identitas_filtered <- identitas_file(
    c(filtFs, filtRs, f_out)
  )

  # Memeriksa manifest baru
  manifest_valid <-
    is.list(manifest_lama) &&

    identical(
      manifest_lama$signature,
      signature_filter
    ) &&

    identical(
      manifest_lama$filtered_files,
      identitas_filtered
    ) &&

    is.data.frame(
      manifest_lama$validasi
    ) &&

    nrow(
      manifest_lama$validasi
    ) == 48 &&

    "Valid" %in%
      names(manifest_lama$validasi) &&

    isTRUE(
      all(manifest_lama$validasi$Valid)
    )

  if (manifest_valid) {

    # Menggunakan hasil validasi sebelumnya
    validasi_filtered <-
      manifest_lama$validasi

    cache_filter_valid <- TRUE

    sumber_filtering <-
      "Cache filtering tervalidasi"

    asal_cache <- manifest_lama$asal_cache

  } else if (
    !file.exists(f_manifest) &&
    IZINKAN_CACHE_LAMA
  ) {

    # Validasi cache versi lama
    validasi_filtered <- tryCatch(

      validasi_semua_filtered(out_lama),

      error = function(e) {

        message(
          "Validasi gagal: ",
          conditionMessage(e)
        )

        NULL
      }
    )

    cache_filter_valid <-
      !is.null(validasi_filtered) &&
      nrow(validasi_filtered) == 48 &&
      isTRUE(all(validasi_filtered$Valid))

    if (cache_filter_valid) {

      sumber_filtering <-
        "Cache lama lolos pemeriksaan kompatibilitas"

      asal_cache <-
        "Cache lama tanpa manifest historis"
    }
  }
}

# Menggunakan hasil filtering lama
if (cache_filter_valid) {

  out <- out_lama

  cat(
    "Menggunakan hasil filtering lama.\n"
  )

} else {

  # Mencegah filtering ulang otomatis
  if (!IZINKAN_FILTER_ULANG) {

    stop(
      paste(
        "Cache filtering belum dapat digunakan.",
        "Periksa file dan parameter terlebih dahulu.",
        "Filtering ulang tidak dijalankan."
      )
    )
  }

  # Folder baru agar hasil lama tidak tertimpa
  filter_tag <- paste0(
    filter_tag,
    "_baru_",
    format(
      Sys.time(),
      "%Y%m%d_%H%M%S"
    )
  )

  dir_filt <- file.path(
    "data",
    paste0("filtered_", filter_tag)
  )

  dir.create(
    dir_filt,
    recursive = TRUE,
    showWarnings = FALSE
  )

  filtFs <- file.path(
    dir_filt,
    paste0(
      sample.names,
      "_F_filt.fastq.gz"
    )
  )

  filtRs <- file.path(
    dir_filt,
    paste0(
      sample.names,
      "_R_filt.fastq.gz"
    )
  )

  names(filtFs) <- sample.names
  names(filtRs) <- sample.names

  f_out <- file.path(
    dir_filt,
    "filter_out.rds"
  )

  f_manifest <- file.path(
    dir_filt,
    "filter_manifest.rds"
  )

  # Menjalankan filtering baru
  out <- dada2::filterAndTrim(
    fnFs,
    filtFs,
    fnRs,
    filtRs,

    truncLen = c(
      TRUNC_F,
      TRUNC_R
    ),

    trimLeft = TRIM_LEFT,

    maxN = MAX_N,

    maxEE = MAX_EE,

    truncQ = TRUNC_Q,

    rm.phix = RM_PHIX,

    compress = COMPRESS_FASTQ,

    multithread = MT
  )

  # Menyesuaikan identitas sampel
  idx_out <- match(
    basename(fnFs),
    rownames(out)
  )

  stopifnot(!anyNA(idx_out))

  out <- out[
    idx_out,
    ,
    drop = FALSE
  ]

  rownames(out) <- sample.names

  stopifnot(
    validasi_filter_out(out)
  )

  # Validasi hasil baru
  validasi_filtered <-
    validasi_semua_filtered(out)

  stopifnot(
    all(validasi_filtered$Valid)
  )

  # Menyimpan hasil baru
  saveRDS(out, f_out)

  sumber_filtering <-
    "Filtering dan trimming baru"

  asal_cache <-
    "Filtering dijalankan dengan parameter tercatat"
}

# Validasi akhir
stopifnot(
  validasi_filter_out(out),

  nrow(validasi_filtered) == 48,

  all(validasi_filtered$Valid),

  all(file.exists(filtFs)),

  all(file.exists(filtRs))
)

# Memastikan urutan sampel
out <- out[
  sample.names,
  ,
  drop = FALSE
]

# Menyimpan manifest validasi
saveRDS(

  list(
    signature = signature_filter,

    filtered_files = identitas_file(
      c(filtFs, filtRs, f_out)
    ),

    validasi = validasi_filtered,

    asal_cache = asal_cache,

    versi_validasi_dada2 =
      as.character(
        packageVersion("dada2")
      ),

    tanggal_validasi = Sys.time()
  ),

  f_manifest
)

# Menyimpan tabel validasi
write.csv(
  validasi_filtered,

  file.path(
    dir_out,
    "filtered_fastq_validation.csv"
  ),

  row.names = FALSE
)

# Ringkasan hasil validasi
ringkasan_filtering <- data.frame(
  Keterangan = c(
    "Sumber hasil filtering",
    "Asal cache",
    "Jumlah sampel",
    "Jumlah FASTQ R1",
    "Jumlah FASTQ R2",
    "Jumlah FASTQ lolos validasi"
  ),

  Hasil = c(
    sumber_filtering,
    asal_cache,
    nrow(out),
    length(filtFs),
    length(filtRs),
    sum(validasi_filtered$Valid)
  )
)

knitr::kable(
  ringkasan_filtering,
  row.names = FALSE,
  caption = "Ringkasan Validasi Hasil Filtering"
)

# ---- evaluasi-retensi-reads ----
# Membentuk tabel retensi setiap sampel
retensi_reads <- data.frame(
  Run = rownames(out),

  Reads_Awal = as.numeric(
    out[, "reads.in"]
  ),

  Reads_Filtered = as.numeric(
    out[, "reads.out"]
  ),

  stringsAsFactors = FALSE
)

# Menghitung reads yang dibuang
retensi_reads$Reads_Dibuang <-
  retensi_reads$Reads_Awal -
  retensi_reads$Reads_Filtered

# Menghitung persentase retensi
retensi_reads$Retensi_pct <-
  100 *
  retensi_reads$Reads_Filtered /
  retensi_reads$Reads_Awal

# Menghitung persentase reads dibuang
retensi_reads$Dibuang_pct <-
  100 - retensi_reads$Retensi_pct

# Menghubungkan metadata penelitian
idx_retensi <- match(
  retensi_reads$Run,
  meta$Run
)

stopifnot(!anyNA(idx_retensi))

retensi_reads$Sample <-
  meta$Sample[idx_retensi]

retensi_reads$Fire <-
  meta$Fire[idx_retensi]

retensi_reads$Depth <-
  meta$Depth[idx_retensi]

# Memeriksa hasil retensi
stopifnot(
  nrow(retensi_reads) == 24,

  all(
    retensi_reads$Retensi_pct >= 0
  ),

  all(
    retensi_reads$Retensi_pct <= 100
  ),

  all(
    retensi_reads$Reads_Awal ==
      retensi_reads$Reads_Filtered +
      retensi_reads$Reads_Dibuang
  )
)

# Menyimpan hasil setiap sampel
write.csv(
  retensi_reads,

  file.path(
    dir_out,
    "filtering_retention.csv"
  ),

  row.names = FALSE
)

# Menampilkan hasil setiap sampel
knitr::kable(
  retensi_reads[
    ,
    c(
      "Sample",
      "Reads_Awal",
      "Reads_Filtered",
      "Reads_Dibuang",
      "Retensi_pct"
    )
  ],

  digits = 2,

  col.names = c(
    "Sampel",
    "Reads Awal",
    "Reads Filtered",
    "Reads Dibuang",
    "Retensi (%)"
  ),

  row.names = FALSE,

  caption = "Hasil Filtering dan Retensi Reads Setiap Sampel"
)

# ---- ringkasan-retensi-filtering ----
# Jumlah pasangan reads awal
total_reads_awal <- sum(
  retensi_reads$Reads_Awal
)

# Jumlah pasangan reads setelah filtering
total_reads_filtered <- sum(
  retensi_reads$Reads_Filtered
)

# Jumlah pasangan reads yang dibuang
total_reads_dibuang <- sum(
  retensi_reads$Reads_Dibuang
)

# Persentase retensi keseluruhan
retensi_total <- 100 *
  total_reads_filtered /
  total_reads_awal

# Persentase reads yang dibuang
dibuang_total <- 100 - retensi_total

# Statistik retensi setiap sampel
retensi_mean <- mean(
  retensi_reads$Retensi_pct
)

retensi_median <- median(
  retensi_reads$Retensi_pct
)

retensi_min <- min(
  retensi_reads$Retensi_pct
)

retensi_max <- max(
  retensi_reads$Retensi_pct
)

retensi_sd <- sd(
  retensi_reads$Retensi_pct
)

# Sampel dengan retensi terendah
sampel_retensi_min <- retensi_reads$Sample[
  which.min(retensi_reads$Retensi_pct)
]

# Sampel dengan retensi tertinggi
sampel_retensi_max <- retensi_reads$Sample[
  which.max(retensi_reads$Retensi_pct)
]

# Ringkasan hasil filtering
ringkasan_retensi <- data.frame(
  Keterangan = c(
    "Total pasangan reads awal",
    "Total pasangan reads setelah filtering",
    "Total pasangan reads dibuang",
    "Retensi keseluruhan (%)",
    "Reads dibuang (%)",
    "Rata-rata retensi sampel (%)",
    "Median retensi sampel (%)",
    "Retensi minimum (%)",
    "Retensi maksimum (%)",
    "Standar deviasi retensi"
  ),

  Nilai = c(
    total_reads_awal,
    total_reads_filtered,
    total_reads_dibuang,
    retensi_total,
    dibuang_total,
    retensi_mean,
    retensi_median,
    retensi_min,
    retensi_max,
    retensi_sd
  )
)

knitr::kable(
  ringkasan_retensi,
  digits = 2,
  row.names = FALSE,
  caption = "Ringkasan Retensi Reads Setelah Filtering"
)

write.csv(
  ringkasan_retensi,

  file.path(
    dir_out,
    "filtering_retention_summary.csv"
  ),

  row.names = FALSE
)

# ---- visualisasi-persentase-retensi ----
# Visualisasi persentase retensi
p_retensi <- ggplot(

  retensi_reads,

  aes(
    x = reorder(
      Sample,
      Retensi_pct
    ),

    y = Retensi_pct,

    fill = Fire
  )
) +

  geom_col(
    width = 0.7
  ) +

  geom_text(

    aes(
      label = paste0(
        round(Retensi_pct, 1),
        "%"
      )
    ),

    hjust = -0.1,

    size = 3
  ) +

  geom_hline(
    yintercept = retensi_median,

    linetype = "dashed",

    color = "grey30"
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      "Control" = "#2C7BB6",
      "Burned" = "#D7191C"
    )
  ) +

  scale_y_continuous(
    breaks = seq(0, 100, 20),

    limits = c(0, 110)
  ) +

  labs(
    title = "Retensi Reads Setiap Sampel",
    x = "Sampel",
    y = "Retensi Reads (%)",
    fill = "Kondisi Tanah"
  ) +

  theme_minimal()

print(p_retensi)

ggsave(
  file.path(
    dir_fig,
    "Retensi_Reads_Sampel.png"
  ),

  plot = p_retensi,
  width = 9,
  height = 7,
  dpi = 300
)

# ---- retensi-kondisi-kedalaman ----
# Menyesuaikan urutan faktor
retensi_reads$Fire <- factor(
  retensi_reads$Fire,

  levels = c(
    "Control",
    "Burned"
  )
)

retensi_reads$Depth <- factor(
  retensi_reads$Depth,

  levels = c(
    "0_5",
    "35_40",
    "95_100"
  )
)

# Ringkasan retensi setiap kondisi
retensi_kondisi <- retensi_reads %>%

  dplyr::group_by(Fire) %>%

  dplyr::summarise(

    Jumlah_Sampel = dplyr::n(),

    Reads_Awal = sum(Reads_Awal),

    Reads_Filtered = sum(Reads_Filtered),

    Retensi_Total = 100 *
      sum(Reads_Filtered) /
      sum(Reads_Awal),

    Mean_Retensi = mean(Retensi_pct),

    SD_Retensi = sd(Retensi_pct),

    .groups = "drop"
  )

# Ringkasan berdasarkan kondisi
# dan kedalaman tanah
retensi_kelompok <- retensi_reads %>%

  dplyr::group_by(
    Fire,
    Depth
  ) %>%

  dplyr::summarise(

    Jumlah_Sampel = dplyr::n(),

    Reads_Awal = sum(Reads_Awal),

    Reads_Filtered = sum(Reads_Filtered),

    Retensi_Total = 100 *
      sum(Reads_Filtered) /
      sum(Reads_Awal),

    Mean_Retensi = mean(Retensi_pct),

    SD_Retensi = sd(Retensi_pct),

    Minimum = min(Retensi_pct),

    Maximum = max(Retensi_pct),

    .groups = "drop"
  )

# Memastikan enam kelompok tersedia
stopifnot(
  nrow(retensi_kelompok) == 6,

  all(
    retensi_kelompok$Jumlah_Sampel == 4
  )
)

# Ringkasan retensi kondisi
retensi_control <- retensi_kondisi$Mean_Retensi[
  retensi_kondisi$Fire == "Control"
]

retensi_burned <- retensi_kondisi$Mean_Retensi[
  retensi_kondisi$Fire == "Burned"
]

# Selisih retensi kondisi
selisih_retensi_kondisi <- abs(
  retensi_control -
    retensi_burned
)

# Kelompok dengan retensi terendah
kelompok_min <- retensi_kelompok[
  which.min(
    retensi_kelompok$Mean_Retensi
  ),
  ,
  drop = FALSE
]

# Kelompok dengan retensi tertinggi
kelompok_max <- retensi_kelompok[
  which.max(
    retensi_kelompok$Mean_Retensi
  ),
  ,
  drop = FALSE
]

# Menampilkan tabel
knitr::kable(
  retensi_kelompok,

  digits = 2,

  row.names = FALSE,

  caption = "Retensi Reads Berdasarkan Kondisi dan Kedalaman Tanah"
)

# Menyimpan hasil
write.csv(
  retensi_kelompok,

  file.path(
    dir_out,
    "filtering_retention_group.csv"
  ),

  row.names = FALSE
)

# ---- quality-control-filtered ----
# Lokasi hasil pemeriksaan kualitas sebelumnya
qc_filtered_file <- file.path(
  dir_out, "quality_check_filtered.csv"
)

# Daftar FASTQ hasil filtering
files_filtered <- c(filtFs, filtRs)

# Identitas arah reads
arah_filtered <- c(
  rep("R1", length(filtFs)),
  rep("R2", length(filtRs))
)

# Memastikan file FASTQ tersedia
stopifnot(
  length(files_filtered) == 48,
  all(file.exists(files_filtered))
)

# Membaca hasil pemeriksaan sebelumnya
qc_filtered <- if (file.exists(qc_filtered_file)) {
  tryCatch(
    read.csv(
      qc_filtered_file,
      stringsAsFactors = FALSE
    ),
    error = function(e) NULL
  )
} else {
  NULL
}

# Validasi hasil pemeriksaan lama
cache_qc_valid <-
  !is.null(qc_filtered) &&
  all(c("file", "arah", "Q_rata2") %in%
        names(qc_filtered)) &&
  nrow(qc_filtered) == length(files_filtered) &&
  !anyDuplicated(qc_filtered$file) &&
  setequal(
    qc_filtered$file,
    basename(files_filtered)
  ) &&
  is.numeric(qc_filtered$Q_rata2) &&
  all(is.finite(qc_filtered$Q_rata2)) &&
  all(qc_filtered$Q_rata2 >= 0) &&
  all(qc_filtered$Q_rata2 <= 93) &&
  isTRUE(
    file.info(qc_filtered_file)$mtime >=
      max(file.info(files_filtered)$mtime)
  )

# Menggunakan hasil lama jika valid
if (cache_qc_valid) {

  qc_filtered <- qc_filtered[
    match(
      basename(files_filtered),
      qc_filtered$file
    ),
    ,
    drop = FALSE
  ]

  sumber_qc_filtered <- "Hasil pemeriksaan sebelumnya"

} else {

  # Pemeriksaan ulang kualitas, bukan filtering ulang
  qc_filtered <- do.call(
    rbind,
    lapply(files_filtered, cek_kualitas)
  )

  sumber_qc_filtered <- "Pemeriksaan kualitas baru"
}

# Menyesuaikan identitas arah reads
qc_filtered$arah <- arah_filtered

rownames(qc_filtered) <- NULL

# Validasi akhir
stopifnot(
  nrow(qc_filtered) == 48,
  identical(
    as.character(qc_filtered$file),
    basename(unname(files_filtered))
  ),
  all(is.finite(qc_filtered$Q_rata2)),
  all(qc_filtered$Q_rata2 >= 0),
  all(qc_filtered$Q_rata2 <= 93)
)

# Menyimpan hasil jika pemeriksaan baru dilakukan
if (!cache_qc_valid) {
  write.csv(
    qc_filtered,
    qc_filtered_file,
    row.names = FALSE
  )
}

# Ringkasan kualitas berdasarkan arah reads
ringkasan_qc_filtered <- qc_filtered %>%
  dplyr::group_by(arah) %>%
  dplyr::summarise(
    Jumlah_File = dplyr::n(),
    Q_Rata_Rata = mean(Q_rata2),
    Q_Minimum = min(Q_rata2),
    Q_Maksimum = max(Q_rata2),
    .groups = "drop"
  )

# Menampilkan sumber hasil
cat("Sumber hasil:", sumber_qc_filtered, "\n")

# Menampilkan ringkasan kualitas
knitr::kable(
  ringkasan_qc_filtered,
  digits = 2,
  col.names = c(
    "Arah Reads",
    "Jumlah File",
    "Rata-rata Q-score",
    "Minimum Q-score",
    "Maksimum Q-score"
  ),
  caption = "Ringkasan Kualitas Reads Setelah Filtering"
)

# Nilai untuk interpretasi
q_filtered_F <- ringkasan_qc_filtered$Q_Rata_Rata[
  ringkasan_qc_filtered$arah == "R1"
]

q_filtered_R <- ringkasan_qc_filtered$Q_Rata_Rata[
  ringkasan_qc_filtered$arah == "R2"
]

selisih_q_filtered <- abs(
  q_filtered_F - q_filtered_R
)

# ---- model-kesalahan-sekuensing ----
# Skala probabilitas kesalahan
ERR_SCALE <- 1

# Fungsi pembentukan model galat nominal
make_fixed_err <- function(scale = 1, nQ = 42) {

  nt <- c("A", "C", "G", "T")

  rn <- as.vector(
    t(outer(nt, nt, paste, sep = "2"))
  )

  q <- 0:(nQ - 1)

  # Probabilitas kesalahan total
  e_total <- pmin(
    10^(-q / 10) * scale,
    0.75
  )

  # Matriks probabilitas transisi basa
  err <- matrix(
    0,
    nrow = 16,
    ncol = nQ,
    dimnames = list(rn, q)
  )

  for (r in seq_along(rn)) {

    sama <- substr(rn[r], 1, 1) ==
      substr(rn[r], 3, 3)

    err[r, ] <- if (sama) {
      1 - e_total
    } else {
      e_total / 3
    }
  }

  err
}

# Membentuk model galat
err_fixed <- make_fixed_err(ERR_SCALE)

# Validasi dimensi dan probabilitas
stopifnot(
  all(dim(err_fixed) == c(16, 42)),
  all(is.finite(err_fixed)),
  all(err_fixed > 0 & err_fixed < 1)
)

# Memastikan jumlah probabilitas setiap basa = 1
for (basa in c("A", "C", "G", "T")) {

  idx <- substr(
    rownames(err_fixed), 1, 1
  ) == basa

  stopifnot(
    all(
      abs(
        colSums(
          err_fixed[idx, , drop = FALSE]
        ) - 1
      ) < 1e-10
    )
  )
}

# Contoh probabilitas transisi basa
contoh_error <- data.frame(
  Transisi = rownames(err_fixed)[1:4],
  Q10 = err_fixed[1:4, "10"],
  Q20 = err_fixed[1:4, "20"],
  Q30 = err_fixed[1:4, "30"],
  Q40 = err_fixed[1:4, "40"]
)

knitr::kable(
  contoh_error,
  digits = 6,
  caption = "Contoh Probabilitas Transisi Basa Berdasarkan Phred Quality Score"
)

# ---- penyimpanan-cache-preprocessing ----
# Lokasi cache berdasarkan pengaturan analisis
tag <- paste0(
  filter_tag,
  "_E",
  ERR_SCALE
)

dir_cache <- file.path(
  dir_out,
  paste0("cache_", tag)
)

dir.create(
  dir_cache,
  showWarnings = FALSE,
  recursive = TRUE
)

# Fungsi penyimpanan hasil komputasi
cache <- function(nama, expr) {

  f <- file.path(
    dir_cache,
    paste0(nama, ".rds")
  )

  if (file.exists(f)) {
    return(readRDS(f))
  }

  hasil <- expr

  saveRDS(hasil, f)

  hasil
}

# Pemeriksaan ketersediaan cache
file_cache <- c(
  "dadaFs.rds",
  "dadaRs.rds",
  "mergers.rds",
  "seqtab_nochim.rds",
  "taxa.rds"
)

status_cache <- data.frame(
  File = file_cache,
  Tersedia = file.exists(
    file.path(dir_cache, file_cache)
  )
)

knitr::kable(
  status_cache,
  caption = "Ketersediaan Hasil Komputasi Preprocessing"
)

# ---- denoising-merging ----
# Pemeriksaan kesesuaian input
stopifnot(
  length(filtFs) == length(sample.names),
  length(filtRs) == length(sample.names),
  !anyDuplicated(sample.names),
  all(file.exists(filtFs)),
  all(file.exists(filtRs)),
  identical(names(filtFs), sample.names),
  identical(names(filtRs), sample.names)
)

# Denoising forward reads
dadaFs <- cache(
  "dadaFs",
  dada(
    filtFs,
    err = err_fixed,
    multithread = MT
  )
)

# Denoising reverse reads
dadaRs <- cache(
  "dadaRs",
  dada(
    filtRs,
    err = err_fixed,
    multithread = MT
  )
)

# Validasi jumlah hasil denoising
stopifnot(
  length(dadaFs) == length(sample.names),
  length(dadaRs) == length(sample.names)
)

# Identitas sampel
names(dadaFs) <- sample.names
names(dadaRs) <- sample.names

# Penggabungan paired-end reads
mergers <- cache(
  "mergers",
  mergePairs(
    dadaFs,
    filtFs,
    dadaRs,
    filtRs,
    minOverlap = 12,
    maxMismatch = 0,
    verbose = FALSE
  )
)

# Validasi jumlah hasil penggabungan
stopifnot(
  length(mergers) == length(sample.names)
)

names(mergers) <- sample.names

# Menghitung jumlah reads setiap tahapan
jumlah_denoised_F <- vapply(
  dadaFs,
  function(x) sum(getUniques(x)),
  numeric(1)
)

jumlah_denoised_R <- vapply(
  dadaRs,
  function(x) sum(getUniques(x)),
  numeric(1)
)

jumlah_merged <- vapply(
  mergers,
  function(x) sum(x$abundance),
  numeric(1)
)

# Validasi hasil penggabungan
stopifnot(
  all(jumlah_merged > 0),
  all(
    jumlah_merged <=
      pmin(jumlah_denoised_F, jumlah_denoised_R)
  )
)

# Ringkasan hasil
total_denoised_F <- sum(jumlah_denoised_F)
total_denoised_R <- sum(jumlah_denoised_R)
total_merged <- sum(jumlah_merged)

total_merge_rate <- 100 * total_merged /
  sum(pmin(jumlah_denoised_F, jumlah_denoised_R))

ringkasan_denoising <- data.frame(
  Tahapan = c(
    "Denoising R1",
    "Denoising R2",
    "Penggabungan Paired-End"
  ),
  Jumlah_Sampel = c(
    length(dadaFs),
    length(dadaRs),
    length(mergers)
  ),
  Jumlah_Reads = c(
    total_denoised_F,
    total_denoised_R,
    total_merged
  )
)

knitr::kable(
  ringkasan_denoising,
  format.args = list(big.mark = "."),
  caption = "Ringkasan Hasil Denoising dan Penggabungan Paired-End Reads"
)

# ---- pembentukan-asv-count-table ----
# Membentuk ASV Count Table
seqtab <- makeSequenceTable(mergers)

# Validasi identitas sampel
stopifnot(
  !anyDuplicated(rownames(seqtab)),
  setequal(rownames(seqtab), sample.names)
)

# Menyesuaikan urutan sampel
seqtab <- seqtab[
  sample.names,
  ,
  drop = FALSE
]

# Validasi ASV Count Table
stopifnot(
  nrow(seqtab) == 24,
  ncol(seqtab) > 0,
  identical(rownames(seqtab), sample.names),
  all(is.finite(seqtab)),
  all(seqtab >= 0),
  all(seqtab == floor(seqtab)),
  all(rowSums(seqtab) > 0),
  all(colSums(seqtab) > 0),
  !anyDuplicated(colnames(seqtab))
)

# Ringkasan ASV Count Table
jumlah_sampel_asv <- nrow(seqtab)
jumlah_asv_awal <- ncol(seqtab)
total_reads_asv <- sum(seqtab)

reads_per_sampel_asv <- rowSums(seqtab)

# Pemeriksaan distribusi panjang sekuens
len_tab <- table(
  nchar(getSequences(seqtab))
)

panjang_asv <- nchar(
  getSequences(seqtab)
)

panjang_min_asv <- min(panjang_asv)
panjang_max_asv <- max(panjang_asv)

modus_panjang_asv <- as.integer(
  names(len_tab)[which.max(len_tab)]
)

# Ringkasan hasil
ringkasan_asv <- data.frame(
  Parameter = c(
    "Jumlah sampel",
    "Jumlah ASV awal",
    "Total reads",
    "Minimum reads per sampel",
    "Maksimum reads per sampel",
    "Panjang minimum ASV (bp)",
    "Panjang maksimum ASV (bp)",
    "Panjang ASV paling umum (bp)"
  ),
  Nilai = c(
    jumlah_sampel_asv,
    jumlah_asv_awal,
    total_reads_asv,
    min(reads_per_sampel_asv),
    max(reads_per_sampel_asv),
    panjang_min_asv,
    panjang_max_asv,
    modus_panjang_asv
  )
)

knitr::kable(
  ringkasan_asv,
  format.args = list(
    big.mark = ".",
    scientific = FALSE
  ),
  caption = "Ringkasan Pembentukan ASV Count Table"
)

# ---- filtering-panjang-sekuens ----
# Panjang sekuens paling umum
mode_len <- as.integer(
  names(len_tab)[which.max(len_tab)]
)

# Toleransi panjang sekuens
TOL_LEN <- 15L

# Batas panjang sekuens
min_len <- mode_len - TOL_LEN
max_len <- mode_len + TOL_LEN

# Seleksi ASV berdasarkan panjang sekuens
keep_len <- nchar(colnames(seqtab)) >= min_len &
  nchar(colnames(seqtab)) <= max_len

# ASV Count Table setelah filtering panjang
seqtab2 <- seqtab[
  ,
  keep_len,
  drop = FALSE
]

# Validasi hasil filtering
stopifnot(
  nrow(seqtab2) == nrow(seqtab),
  identical(
    rownames(seqtab2),
    rownames(seqtab)
  ),
  ncol(seqtab2) > 0,
  all(rowSums(seqtab2) > 0),
  all(nchar(colnames(seqtab2)) >= min_len),
  all(nchar(colnames(seqtab2)) <= max_len)
)

# Jumlah ASV sebelum dan setelah filtering
asv_sebelum_len <- ncol(seqtab)
asv_setelah_len <- ncol(seqtab2)
asv_dibuang_len <- asv_sebelum_len - asv_setelah_len

# Jumlah reads sebelum dan setelah filtering
reads_sebelum_len <- sum(seqtab)
reads_setelah_len <- sum(seqtab2)
reads_dibuang_len <- reads_sebelum_len - reads_setelah_len

# Persentase ASV dan reads yang dipertahankan
pct_asv_len <- 100 *
  asv_setelah_len / asv_sebelum_len

pct_reads_len <- 100 *
  reads_setelah_len / reads_sebelum_len

# Ringkasan hasil filtering
ringkasan_length <- data.frame(
  Parameter = c(
    "Modus panjang ASV (bp)",
    "Batas minimum panjang (bp)",
    "Batas maksimum panjang (bp)",
    "ASV sebelum filtering",
    "ASV setelah filtering",
    "ASV yang dibuang",
    "ASV dipertahankan (%)",
    "Reads sebelum filtering",
    "Reads setelah filtering",
    "Reads yang dibuang",
    "Reads dipertahankan (%)"
  ),
  Nilai = c(
    mode_len,
    min_len,
    max_len,
    asv_sebelum_len,
    asv_setelah_len,
    asv_dibuang_len,
    round(pct_asv_len, 2),
    reads_sebelum_len,
    reads_setelah_len,
    reads_dibuang_len,
    round(pct_reads_len, 2)
  )
)

knitr::kable(
  ringkasan_length,
  format.args = list(
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE
  ),
  caption = "Ringkasan Hasil Filtering Panjang Sekuens"
)

# ---- penghapusan-chimera ----
# Menghapus chimera atau menggunakan hasil lama
seqtab.nochim <- cache(
  "seqtab_nochim",
  removeBimeraDenovo(
    seqtab2,
    method = "consensus",
    multithread = MT,
    verbose = FALSE
  )
)

# Validasi hasil penghapusan chimera
stopifnot(
  nrow(seqtab.nochim) == nrow(seqtab2),
  identical(
    rownames(seqtab.nochim),
    rownames(seqtab2)
  ),
  ncol(seqtab.nochim) > 0,
  all(rowSums(seqtab.nochim) > 0),
  all(
    colnames(seqtab.nochim) %in%
      colnames(seqtab2)
  ),
  all(
    seqtab.nochim ==
      seqtab2[
        ,
        colnames(seqtab.nochim),
        drop = FALSE
      ]
  )
)

# Jumlah ASV sebelum dan setelah
asv_sebelum_chim <- ncol(seqtab2)
asv_setelah_chim <- ncol(seqtab.nochim)

asv_dibuang_chim <-
  asv_sebelum_chim - asv_setelah_chim

# Jumlah reads sebelum dan setelah
reads_sebelum_chim <- sum(seqtab2)
reads_setelah_chim <- sum(seqtab.nochim)

reads_dibuang_chim <-
  reads_sebelum_chim - reads_setelah_chim

# Persentase ASV yang dipertahankan
pct_asv_chim <- 100 *
  asv_setelah_chim / asv_sebelum_chim

# Persentase reads yang dipertahankan
pct_chim <- 100 *
  reads_setelah_chim / reads_sebelum_chim

# Ringkasan hasil penghapusan chimera
ringkasan_chimera <- data.frame(
  Parameter = c(
    "ASV sebelum penghapusan chimera",
    "ASV setelah penghapusan chimera",
    "ASV yang dibuang",
    "ASV dipertahankan (%)",
    "Reads sebelum penghapusan chimera",
    "Reads setelah penghapusan chimera",
    "Reads yang dibuang",
    "Reads dipertahankan (%)"
  ),
  Nilai = c(
    asv_sebelum_chim,
    asv_setelah_chim,
    asv_dibuang_chim,
    round(pct_asv_chim, 2),
    reads_sebelum_chim,
    reads_setelah_chim,
    reads_dibuang_chim,
    round(pct_chim, 2)
  )
)

knitr::kable(
  ringkasan_chimera,
  format.args = list(
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE
  ),
  caption = "Ringkasan Hasil Penghapusan Chimera"
)

# ---- evaluasi-preprocessing ----
# Fungsi menghitung jumlah reads
getN <- function(x) {
  sum(getUniques(x))
}

# Pelacakan reads pada setiap tahapan
track <- data.frame(
  input = out[sample.names, "reads.in"],
  filtered = out[sample.names, "reads.out"],
  denoisedF = sapply(
    dadaFs[sample.names], getN
  ),
  denoisedR = sapply(
    dadaRs[sample.names], getN
  ),
  merged = sapply(
    mergers[sample.names],
    function(x) sum(x$abundance)
  ),
  length_filtered = rowSums(
    seqtab2
  )[sample.names],
  nonchim = rowSums(
    seqtab.nochim
  )[sample.names],
  row.names = sample.names
)

# Validasi hasil read tracking
stopifnot(
  nrow(track) == 24,
  identical(rownames(track), sample.names),
  all(is.finite(as.matrix(track))),
  all(track > 0),
  all(track$filtered <= track$input),
  all(track$denoisedF <= track$filtered),
  all(track$denoisedR <= track$filtered),
  all(
    track$merged <=
      pmin(track$denoisedF, track$denoisedR)
  ),
  all(track$length_filtered <= track$merged),
  all(track$nonchim <= track$length_filtered)
)

# Persentase retensi filtering
track$pct_filter <- round(
  100 * track$filtered / track$input,
  2
)

# Tingkat keberhasilan penggabungan
track$merge_rate <- round(
  100 * track$merged /
    pmin(track$denoisedF, track$denoisedR),
  2
)

# Persentase retensi filtering panjang
track$pct_length <- round(
  100 * track$length_filtered / track$merged,
  2
)

# Persentase retensi penghapusan chimera
track$pct_nonchim <- round(
  100 * track$nonchim / track$length_filtered,
  2
)

# Persentase retensi akhir
track$pct_final <- round(
  100 * track$nonchim / track$input,
  2
)

# Menyimpan hasil read tracking
write.csv(
  track,
  file.path(dir_out, "read_tracking.csv")
)

# Ringkasan total reads setiap tahapan
tahapan_reads <- c(
  "Raw Reads",
  "Filtering",
  "Denoising R1",
  "Denoising R2",
  "Merging",
  "Length Filtering",
  "Non-chimera"
)

jumlah_reads_tahapan <- c(
  sum(track$input),
  sum(track$filtered),
  sum(track$denoisedF),
  sum(track$denoisedR),
  sum(track$merged),
  sum(track$length_filtered),
  sum(track$nonchim)
)

ringkasan_preprocessing <- data.frame(
  Tahapan = tahapan_reads,
  Jumlah_Reads = jumlah_reads_tahapan,
  Retensi_pct = round(
    100 * jumlah_reads_tahapan /
      sum(track$input),
    2
  )
)

# Menampilkan ringkasan preprocessing
knitr::kable(
  ringkasan_preprocessing,
  col.names = c(
    "Tahapan Preprocessing",
    "Jumlah Reads",
    "Retensi terhadap Data Awal (%)"
  ),
  format.args = list(
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE
  ),
  caption = "Ringkasan Hasil Preprocessing Data Sekuensing"
)

# Menyimpan ringkasan preprocessing
write.csv(
  ringkasan_preprocessing,
  file.path(
    dir_out,
    "preprocessing_summary.csv"
  ),
  row.names = FALSE
)

# Nilai untuk interpretasi
total_input_preprocessing <- sum(track$input)
total_final_preprocessing <- sum(track$nonchim)

retensi_akhir <- 100 *
  total_final_preprocessing /
  total_input_preprocessing

total_reads_hilang <-
  total_input_preprocessing -
  total_final_preprocessing

median_merge <- median(track$merge_rate)

median_retensi_akhir <- median(track$pct_final)

min_retensi_akhir <- min(track$pct_final)
max_retensi_akhir <- max(track$pct_final)

sampel_retensi_terendah <- rownames(track)[
  which.min(track$pct_final)
]

sampel_retensi_tertinggi <- rownames(track)[
  which.max(track$pct_final)
]

# ---- visualisasi-preprocessing ----
# Mengatur urutan tahapan
ringkasan_preprocessing$Tahapan <- factor(
  ringkasan_preprocessing$Tahapan,
  levels = tahapan_reads
)

# Visualisasi jumlah reads
p_preprocessing <- ggplot(
  ringkasan_preprocessing,
  aes(
    x = Tahapan,
    y = Jumlah_Reads
  )
) +
  geom_col(
    fill = "#287271",
    width = 0.65
  ) +
  geom_text(
    aes(
      label = paste0(
        round(Retensi_pct, 1),
        "%"
      )
    ),
    vjust = -0.5,
    size = 3.8
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      big.mark = ".",
      decimal.mark = ","
    ),
    expand = expansion(
      mult = c(0, 0.12)
    )
  ) +
  labs(
    title = "Evaluasi Retensi Reads",
    subtitle = "Persentase dihitung terhadap jumlah reads awal",
    x = "Tahapan Preprocessing",
    y = "Jumlah Reads"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    ),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold"
    )
  )

print(p_preprocessing)

# Menyimpan visualisasi
ggsave(
  filename = file.path(
    dir_fig,
    "Evaluasi_Preprocessing.png"
  ),
  plot = p_preprocessing,
  width = 10,
  height = 6,
  dpi = 300
)

# ---- identifikasi-taksonomi ----
# Lokasi database SILVA
silva_file <- "data/silva_nr99_v138.1_train_set.fa.gz"

# Alamat pengunduhan database
silva_url <- paste0(
  "https://zenodo.org/record/4587955/files/",
  "silva_nr99_v138.1_train_set.fa.gz"
)

# Mengunduh database jika belum tersedia
if (!file.exists(silva_file)) {

  download.file(
    silva_url,
    silva_file,
    mode = "wb",
    method = "libcurl"
  )
}

# Validasi database
stopifnot(
  file.exists(silva_file),
  file.info(silva_file)$size > 0
)

# Identifikasi taksonomi atau penggunaan cache lama
taxa <- cache(
  "taxa",
  assignTaxonomy(
    seqtab.nochim,
    silva_file,
    multithread = MT,
    tryRC = TRUE
  )
)

# Tingkatan taksonomi
rank_tax <- c(
  "Kingdom",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus"
)

# Validasi kesesuaian ASV dan tabel taksonomi
stopifnot(
  nrow(taxa) == ncol(seqtab.nochim),
  identical(
    rownames(taxa),
    colnames(seqtab.nochim)
  ),
  all(rank_tax %in% colnames(taxa)),
  !anyDuplicated(rownames(taxa))
)

# Contoh hasil identifikasi taksonomi
knitr::kable(
  head(taxa[, rank_tax, drop = FALSE]),
  row.names = FALSE,
  caption = "Contoh Hasil Identifikasi Taksonomi ASV"
)

# ---- ringkasan-identifikasi-taksonomi ----
# Jumlah ASV yang dianalisis
jumlah_asv_tax <- nrow(taxa)

# Identifikasi taksonomi yang tersedia
tax_identified <- !is.na(
  taxa[, rank_tax, drop = FALSE]
) & taxa[, rank_tax, drop = FALSE] != ""

# Jumlah ASV teridentifikasi setiap tingkatan
jumlah_teridentifikasi <- colSums(
  tax_identified
)

# Ringkasan keberhasilan identifikasi
ringkasan_tax <- data.frame(
  Tingkatan = rank_tax,
  Total_ASV = jumlah_asv_tax,
  Teridentifikasi = as.integer(
    jumlah_teridentifikasi
  ),
  Tidak_Teridentifikasi = as.integer(
    jumlah_asv_tax -
      jumlah_teridentifikasi
  ),
  Persentase = round(
    100 * jumlah_teridentifikasi /
      jumlah_asv_tax,
    2
  )
)

# Menampilkan ringkasan
knitr::kable(
  ringkasan_tax,
  col.names = c(
    "Tingkatan Taksonomi",
    "Total ASV",
    "Teridentifikasi",
    "Tidak Teridentifikasi",
    "Teridentifikasi (%)"
  ),
  caption = "Keberhasilan Identifikasi pada Setiap Tingkatan Taksonomi"
)

# Nilai untuk interpretasi
pct_kingdom <- ringkasan_tax$Persentase[
  ringkasan_tax$Tingkatan == "Kingdom"
]

pct_phylum <- ringkasan_tax$Persentase[
  ringkasan_tax$Tingkatan == "Phylum"
]

pct_genus <- ringkasan_tax$Persentase[
  ringkasan_tax$Tingkatan == "Genus"
]

jumlah_genus <- ringkasan_tax$Teridentifikasi[
  ringkasan_tax$Tingkatan == "Genus"
]

# Menyimpan ringkasan
write.csv(
  ringkasan_tax,
  file.path(
    dir_out,
    "taxonomy_assignment_summary.csv"
  ),
  row.names = FALSE
)

# ---- konstruksi-phyloseq ----
# Validasi kesesuaian data
stopifnot(
  identical(
    colnames(seqtab.nochim),
    rownames(taxa)
  ),
  !anyDuplicated(rownames(meta)),
  all(
    rownames(seqtab.nochim) %in%
      rownames(meta)
  )
)

# Mengambil sekuens ASV
seqs <- colnames(seqtab.nochim)

# Membuat identitas unik ASV
asv_ids <- sprintf(
  "ASV%04d",
  seq_along(seqs)
)

names(seqs) <- asv_ids

# Menyimpan sekuens asli
saveRDS(
  seqs,
  file.path(dir_out, "asv_sequences.rds")
)

# Memberikan identitas pada ASV Count Table
seqtab_asv <- seqtab.nochim
colnames(seqtab_asv) <- asv_ids

# Memberikan identitas pada tabel taksonomi
taxa_asv <- taxa
rownames(taxa_asv) <- asv_ids

# Menyesuaikan urutan metadata
meta_phyloseq <- meta[
  rownames(seqtab_asv),
  ,
  drop = FALSE
]

# Validasi kesesuaian identitas
stopifnot(
  identical(
    rownames(seqtab_asv),
    rownames(meta_phyloseq)
  ),
  identical(
    colnames(seqtab_asv),
    rownames(taxa_asv)
  )
)

# Membentuk objek phyloseq
ps <- phyloseq(
  otu_table(
    seqtab_asv,
    taxa_are_rows = FALSE
  ),
  sample_data(meta_phyloseq),
  tax_table(taxa_asv)
)

# Menampilkan objek phyloseq
ps

# ---- filtering-taksonomi ----
# Mempertahankan Bacteria dan Archaea
# Mengeluarkan Chloroplast dan Mitochondria
ps_clean <- subset_taxa(
  ps,
  Kingdom %in% c("Bacteria", "Archaea") &
    (is.na(Order) | Order != "Chloroplast") &
    (is.na(Family) | Family != "Mitochondria")
)

# Menghapus ASV dengan total count nol
ps_clean <- prune_taxa(
  taxa_sums(ps_clean) > 0,
  ps_clean
)

# Validasi hasil filtering
stopifnot(
  nsamples(ps_clean) == 24,
  ntaxa(ps_clean) > 0,
  all(sample_sums(ps_clean) > 0),
  setequal(
    sample_names(ps_clean),
    sample.names
  ),
  all(
    taxa_names(ps_clean) %in%
      names(seqs)
  )
)

# Jumlah ASV sebelum dan setelah filtering
asv_sebelum_tax <- ntaxa(ps)
asv_setelah_tax <- ntaxa(ps_clean)

asv_dibuang_tax <-
  asv_sebelum_tax - asv_setelah_tax

# Jumlah reads sebelum dan setelah filtering
reads_sebelum_tax <- sum(sample_sums(ps))
reads_setelah_tax <- sum(sample_sums(ps_clean))

# Persentase retensi
pct_asv_tax <- 100 *
  asv_setelah_tax / asv_sebelum_tax

pct_reads_tax <- 100 *
  reads_setelah_tax / reads_sebelum_tax

# Ringkasan filtering taksonomi
audit_preprocessing <- data.frame(
  Tahap = c(
    "Sebelum filtering taksonomi",
    "Setelah filtering taksonomi"
  ),
  Jumlah_ASV = c(
    asv_sebelum_tax,
    asv_setelah_tax
  ),
  Jumlah_Reads = c(
    reads_sebelum_tax,
    reads_setelah_tax
  )
)

knitr::kable(
  audit_preprocessing,
  format.args = list(
    big.mark = ".",
    scientific = FALSE
  ),
  caption = "Ringkasan Filtering Taksonomi"
)

# ---- identitas-taksonomi-asv ----
# Tingkatan taksonomi
ranks <- c(
  "Kingdom",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus"
)

# Mengambil matriks taksonomi
tax_mat <- as(
  tax_table(ps_clean),
  "matrix"
)[, ranks, drop = FALSE]

# Menyeragamkan nilai kosong
tax_mat[
  !is.na(tax_mat) &
    trimws(tax_mat) == ""
] <- NA_character_

# Memastikan setiap ASV memiliki
# minimal satu informasi taksonomi
stopifnot(
  all(rowSums(!is.na(tax_mat)) > 0)
)

# Tingkatan taksonomi terdalam
deep <- apply(
  tax_mat,
  1,
  function(x) {
    max(which(!is.na(x)))
  }
)

# Nama taksonomi terdalam
nama_dalam <- tax_mat[
  cbind(
    seq_len(nrow(tax_mat)),
    deep
  )
]

# Membentuk tabel taksonomi
tax_all <- data.frame(
  ASV = rownames(tax_mat),
  tax_mat,
  stringsAsFactors = FALSE,
  row.names = rownames(tax_mat)
)

# Tingkatan taksonomi
tax_all$Rank <- ranks[deep]
tax_all$RankNo <- deep

# Nama taksonomi
tax_all$Nama <- ifelse(
  deep == 6,
  nama_dalam,
  paste0(
    "uncl. ",
    nama_dalam,
    " (",
    ranks[deep],
    ")"
  )
)

# Label unik untuk visualisasi
tax_all$Label <- paste0(
  tax_all$Nama,
  " [",
  tax_all$ASV,
  "]"
)

# Identitas garis keturunan taksonomi
tax_all$Key <- vapply(
  seq_len(nrow(tax_mat)),
  function(i) {
    paste(
      tax_mat[i, 1:deep[i]],
      collapse = ";"
    )
  },
  character(1)
)

# Validasi identitas ASV
stopifnot(
  !anyDuplicated(tax_all$ASV),
  nrow(tax_all) == ntaxa(ps_clean),
  setequal(
    tax_all$ASV,
    taxa_names(ps_clean)
  )
)

# Contoh identitas taksonomi
knitr::kable(
  head(
    tax_all[, c(
      "ASV",
      "Phylum",
      "Class",
      "Family",
      "Genus",
      "Rank",
      "Nama"
    )]
  ),
  row.names = FALSE,
  caption = "Identitas Taksonomi ASV"
)

# ---- ringkasan-identitas-taksonomi ----
# Distribusi tingkatan taksonomi terdalam
ringkasan_rank <- as.data.frame(
  table(
    factor(
      tax_all$Rank,
      levels = ranks
    )
  )
)

colnames(ringkasan_rank) <- c(
  "Tingkatan",
  "Jumlah_ASV"
)

# Persentase setiap tingkatan
ringkasan_rank$Persentase <- round(
  100 * ringkasan_rank$Jumlah_ASV /
    nrow(tax_all),
  2
)

# Jumlah ASV teridentifikasi sampai Genus
jumlah_asv_genus <- sum(
  tax_all$Rank == "Genus"
)

persentase_asv_genus <- 100 *
  jumlah_asv_genus / nrow(tax_all)

knitr::kable(
  ringkasan_rank,
  caption = "Distribusi Tingkatan Taksonomi Terdalam ASV"
)

# ---- penyimpanan-preprocessing ----
# Menyimpan objek phyloseq
saveRDS(
  ps_clean,
  file.path(dir_out, "ps_clean.rds")
)

# Menyimpan identitas taksonomi
write.csv(
  tax_all,
  file.path(dir_out, "taxonomy_ASV.csv"),
  row.names = FALSE
)

# Menyimpan metadata akhir
metadata_final <- as(
  sample_data(ps_clean),
  "data.frame"
)

write.csv(
  metadata_final,
  file.path(
    dir_out,
    "metadata_preprocessing.csv"
  ),
  row.names = FALSE
)

# Ringkasan data akhir
jumlah_sampel_final <- nsamples(ps_clean)
jumlah_asv_final <- ntaxa(ps_clean)
jumlah_reads_final <- sum(
  sample_sums(ps_clean)
)

# Jumlah sampel berdasarkan kondisi
jumlah_control_final <- sum(
  metadata_final$Fire == "Control"
)

jumlah_burned_final <- sum(
  metadata_final$Fire == "Burned"
)

# Sequencing depth
depth_reads_final <- sample_sums(
  ps_clean
)

# Retensi terhadap reads awal
retensi_preprocessing_final <- 100 *
  jumlah_reads_final / sum(track$input)

# Ringkasan hasil akhir
ringkasan_phyloseq <- data.frame(
  Keterangan = c(
    "Jumlah sampel",
    "Jumlah sampel Control",
    "Jumlah sampel Burned",
    "Jumlah ASV akhir",
    "Total reads akhir",
    "Minimum reads per sampel",
    "Median reads per sampel",
    "Maksimum reads per sampel",
    "Retensi terhadap reads awal (%)"
  ),
  Jumlah = c(
    jumlah_sampel_final,
    jumlah_control_final,
    jumlah_burned_final,
    jumlah_asv_final,
    jumlah_reads_final,
    min(depth_reads_final),
    median(depth_reads_final),
    max(depth_reads_final),
    round(retensi_preprocessing_final, 2)
  )
)

knitr::kable(
  ringkasan_phyloseq,
  format.args = list(
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE
  ),
  caption = "Ringkasan Akhir Preprocessing Data Mikrobioma"
)

# Menyimpan ringkasan akhir
write.csv(
  ringkasan_phyloseq,
  file.path(
    dir_out,
    "final_preprocessing_summary.csv"
  ),
  row.names = FALSE
)

# Validasi file hasil preprocessing
stopifnot(
  file.exists(
    file.path(dir_out, "ps_clean.rds")
  ),
  file.exists(
    file.path(dir_out, "taxonomy_ASV.csv")
  ),
  file.exists(
    file.path(dir_out, "asv_sequences.rds")
  )
)
