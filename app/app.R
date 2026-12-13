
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


