# Combines:
#   code 1.R              -> STEP 1  clean BV-BRC AMR phenotypes  -> amr_clean.rds
#   code 1b.R             -> STEP 2  draw the genome sample        -> sampled_genome_antibiotic.csv, genome_list.txt
#   (metadata step)       -> STEP 3  genome metadata for sample    -> meta_sampled.rds
#   code 2 not finished.R -> STEP 4  AMR genes via BV-BRC API      -> amr_genes.rds
#   NEW                   -> STEP 5  gene matrix + LASSO models per antibiotic
#   NEW                   -> STEP 6  Shiny visualizer
#
# Every step is cached: if its output file already exists it is loaded instead
# of rebuilt. Set REBUILD_ALL <- TRUE (or delete the .rds) to force a rerun.
#
# Run: open the "shii idk fam" RStudio project, open this file, click "Source".
# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
pkgs <- c("tidyverse", "httr2", "glmnet", "shiny", "bslib", "plotly", "DT")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs)

suppressPackageStartupMessages({
  library(tidyverse)
  library(shiny)
  library(bslib)
  library(plotly)
  library(DT)
})

# ---- 0b. Settings ------------------------------------------------------------
# FIX: paths are now relative to the project folder (was "~/shii idk fam/...",
# which only works on one machine / one home directory layout).
amr_path        <- "PATRIC_genomes_AMR.txt"
meta_path       <- "genome_metadata"
target_abx      <- c("ampicillin", "tetracycline", "ceftriaxone", "gentamicin")
cap             <- 1000      # max genomes per antibiotic in the sample
seed            <- 2026

REBUILD_ALL     <- FALSE     # TRUE = ignore every cached .rds and rebuild
DOWNLOAD_GENES  <- TRUE      # FALSE = skip the API step (app still runs)
GENE_TEST_RUN   <- FALSE     # TRUE = only download 3 genomes (quick API check)
batch_size      <- 25        # genomes per API request
batch_dir       <- "amr_genes_batches_v2"   # new folder: old one cached an EMPTY result
RUN_APP         <- TRUE

if (!file.exists(amr_path) && !file.exists("amr_clean.rds")) {
  stop("Cannot find ", amr_path, " in ", getwd(),
       ".\nOpen the 'shii idk fam.Rproj' project (or setwd() to that folder) first.")
}

use_cache <- function(path) file.exists(path) && !REBUILD_ALL
read_ids  <- function(x) as.character(x)   # genome ids must ALWAYS stay character

# =============================================================================
# STEP 1 - clean the BV-BRC AMR phenotype table          (was code 1.R)
# =============================================================================
if (use_cache("amr_clean.rds")) {
  message("STEP 1: using cached amr_clean.rds")
  amr_clean <- read_rds("amr_clean.rds")
} else {
  message("STEP 1: cleaning ", amr_path, " ...")
  amr_raw <- read_tsv(amr_path, col_types = cols(.default = "c"))

  needed_cols  <- c("genome_id", "genome_name", "antibiotic", "resistant_phenotype")
  missing_cols <- setdiff(needed_cols, names(amr_raw))
  if (length(missing_cols) > 0) {
    stop("Missing columns: ", paste(missing_cols, collapse = ", "))
  }

  amr_clean <- amr_raw |>
    mutate(
      antibiotic = str_to_lower(str_squish(antibiotic)),
      phenotype  = str_to_lower(str_squish(resistant_phenotype))
    ) |>
    filter(
      str_detect(genome_name, regex("^Escherichia coli", ignore_case = TRUE)),
      !str_detect(genome_name, regex("shigella", ignore_case = TRUE)),
      antibiotic %in% target_abx,
      phenotype %in% c("resistant", "intermediate", "susceptible")
    ) |>
    group_by(genome_id, antibiotic) |>
    summarise(
      n_records = n(),
      n_labels  = n_distinct(phenotype),
      phenotype = if (n_labels == 1) first(phenotype) else "conflict",
      .groups   = "drop"
    ) |>
    mutate(
      conflict  = phenotype == "conflict",
      resistant = case_when(
        phenotype == "resistant"   ~ 1L,
        phenotype == "susceptible" ~ 0L,
        TRUE                       ~ NA_integer_
      )
    )
  rm(amr_raw); invisible(gc())
  write_rds(amr_clean, "amr_clean.rds")
}
amr_clean <- amr_clean |> mutate(genome_id = read_ids(genome_id))

cat("\nSTEP 1 summary - genome x antibiotic rows by phenotype:\n")
amr_clean |> count(antibiotic, phenotype) |> print(n = Inf)
cat("Conflicting duplicates flagged:", sum(amr_clean$conflict), "\n")

# =============================================================================
# STEP 2 - draw the genome sample                         (was code 1b.R)
# =============================================================================
if (use_cache("sampled_genome_antibiotic.csv") && file.exists("genome_list.txt")) {
  message("STEP 2: using cached sampled_genome_antibiotic.csv")
  sampled_df <- read_csv("sampled_genome_antibiotic.csv",
                         col_types = cols(genome_id = "c", .default = "c")) |>
    mutate(resistant = as.integer(resistant))
} else {
  message("STEP 2: sampling genomes ...")
  set.seed(seed)                       # set HERE so the sample is identical
  model_df     <- amr_clean |> filter(!is.na(resistant))   # even if step 1 was cached
  selected_ids <- character(0)
  sampled      <- list()

  # smallest antibiotics first so their genomes are reused for the big ones
  for (ab in c("ceftriaxone", "tetracycline", "gentamicin", "ampicillin")) {
    d <- model_df |> filter(antibiotic == ab)
    if (nrow(d) <= cap) {
      pick <- d
    } else {
      d      <- d |> mutate(already = genome_id %in% selected_ids, rnd = runif(n()))
      half   <- cap %/% 2
      n_s    <- sum(d$resistant == 0)
      n_r    <- sum(d$resistant == 1)
      take_s <- min(half, n_s)
      take_r <- min(half, n_r)
      if (take_s < half) take_r <- min(cap - take_s, n_r)
      if (take_r < half) take_s <- min(cap - take_r, n_s)
      pick <- bind_rows(
        d |> filter(resistant == 0) |> arrange(desc(already), rnd) |> slice_head(n = take_s),
        d |> filter(resistant == 1) |> arrange(desc(already), rnd) |> slice_head(n = take_r)
      )
    }
    selected_ids  <- union(selected_ids, pick$genome_id)
    sampled[[ab]] <- pick |> select(genome_id, antibiotic, phenotype, resistant)
  }
  sampled_df <- bind_rows(sampled)
  write_csv(sampled_df, "sampled_genome_antibiotic.csv")
  write_lines(sort(unique(sampled_df$genome_id)), "genome_list.txt")
}
genome_ids <- read_lines("genome_list.txt")
stopifnot(all(genome_ids %in% amr_clean$genome_id))
cat("\nSTEP 2 summary - unique genomes:", length(genome_ids), "\n")
sampled_df |> count(antibiotic, resistant) |> print()

# =============================================================================
# STEP 3 - genome metadata for the sample        (rebuilds meta_sampled.rds)
# =============================================================================
if (use_cache("meta_sampled.rds")) {
  message("STEP 3: using cached meta_sampled.rds")
  meta_sampled <- read_rds("meta_sampled.rds")
} else if (file.exists(meta_path)) {
  message("STEP 3: reading ", meta_path, " (large file, takes a minute) ...")
  meta_sampled <- read_tsv(meta_path, col_types = cols(.default = "c")) |>
    filter(genome_id %in% genome_ids)
  write_rds(meta_sampled, "meta_sampled.rds")
} else {
  warning("No metadata file found - geography/host tabs will be empty.")
  meta_sampled <- tibble(
    genome_id = character(), genome_name = character(), mlst = character(),
    serovar = character(), pathovar = character(), isolation_country = character(),
    collection_date = character(), latitude = character(), longitude = character(),
    host_name = character(), genome_length = character(), gc_content = character()
  )
}

western_hemisphere <- c("USA", "United States", "Canada", "Mexico", "Brazil",
                        "Argentina", "Chile", "Peru", "Colombia", "Ecuador",
                        "Venezuela", "Uruguay", "Paraguay", "Bolivia",
                        "Guatemala", "Honduras", "Nicaragua", "Cuba", "Haiti")

meta_clean <- meta_sampled |>
  distinct(genome_id, .keep_all = TRUE) |>
  transmute(
    genome_id = read_ids(genome_id),
    genome_name, mlst, serovar, pathovar,
    country   = na_if(str_squish(isolation_country), ""),
    country   = if_else(str_to_lower(country) == "control", NA_character_, country),
    year      = as.integer(str_extract(collection_date, "(19|20)\\d{2}")),
    lat       = suppressWarnings(as.numeric(latitude)),
    lon       = suppressWarnings(as.numeric(longitude)),
    # FIX: some rows of the same location have a lost minus sign (66.15 vs -66.15)
    lon       = if_else(country %in% western_hemisphere & lon > 0, -lon, lon),
    host_raw  = str_to_lower(coalesce(host_name, "")),
    host      = case_when(
      host_raw == ""                                              ~ "Unknown",
      str_detect(host_raw, "homo sapiens|human|patient")         ~ "Human",
      str_detect(host_raw, "bovine|cattle|calf|cow|bos |bos$|dairy|steer") ~ "Cattle",
      str_detect(host_raw, "chicken|gallus|poultry|turkey|broiler") ~ "Poultry",
      str_detect(host_raw, "pig|swine|sus scrofa|porcine|hog")   ~ "Swine",
      str_detect(host_raw, "dog|canis|cat|felis")                ~ "Companion animal",
      TRUE                                                        ~ str_to_sentence(host_raw)
    ),
    genome_length = suppressWarnings(as.numeric(genome_length)),
    gc_content    = suppressWarnings(as.numeric(gc_content))
  ) |>
  select(-host_raw)

# =============================================================================
# STEP 4 - AMR gene annotations from the BV-BRC API   (was code 2 not finished.R)
# =============================================================================
# FIXES vs the old script:
#  * values in the RQL query must be in double quotes (%22). Unquoted
#    `eq(property,Antibiotic%20Resistance)` silently returns ZERO rows - that is
#    why batch_1.tsv only had a header line.
#  * text/tsv returns "Genome ID" (display names), so the old `genome_id` check
#    always failed. We now select() the fields -> snake_case column names.
#  * empty results are no longer cached forever (old cache skipped them).
#  * we remember which genomes were queried, so genomes with no AMR hit become
#    an all-zero row instead of disappearing.
gene_fields <- c("genome_id", "gene", "product", "antibiotics_class",
                 "antibiotics", "source", "evidence", "classification")

clean_names <- function(x) str_replace_all(str_to_lower(str_squish(x)), "[^a-z0-9]+", "_")

get_gene_batch <- function(ids) {
  dest <- file.path(batch_dir, paste0("batch_", ids[1], "_", ids[length(ids)], ".rds"))
  if (file.exists(dest)) return(read_rds(dest))

  id_list <- paste0("%22", ids, "%22", collapse = ",")
  url <- paste0(
    "https://www.bv-brc.org/api/sp_gene/?",
    "and(in(genome_id,(", id_list, ")),eq(property,%22Antibiotic%20Resistance%22))",
    "&select(", paste(gene_fields, collapse = ","), ")",
    "&limit(25000)"
  )
  resp <- httr2::request(url) |>
    httr2::req_headers(Accept = "text/tsv") |>
    httr2::req_user_agent("AMR-explorer student project (R httr2)") |>
    httr2::req_timeout(300) |>   # the BV-BRC server can be slow (~1-2 MB per batch)
    # retry_on_failure: also retry dropped connections ("Connection was reset")
    httr2::req_retry(max_tries = 4, retry_on_failure = TRUE, backoff = \(i) 5 * i) |>
    httr2::req_perform()

  body <- httr2::resp_body_string(resp)
  dat  <- read_tsv(I(body), col_types = cols(.default = "c"), show_col_types = FALSE)
  names(dat) <- clean_names(names(dat))
  if (!"genome_id" %in% names(dat)) {
    stop("API answer has no genome_id column. First line: ", str_trunc(body, 200))
  }
  out <- list(ids = ids, data = dat)
  if (nrow(dat) > 0) write_rds(out, dest)   # never cache an empty answer
  Sys.sleep(0.5)                            # be polite to the server
  out
}

if (use_cache("amr_genes.rds") && !GENE_TEST_RUN) {
  message("STEP 4: using cached amr_genes.rds")
  amr_genes_obj <- read_rds("amr_genes.rds")
} else if (DOWNLOAD_GENES) {
  message("STEP 4: downloading AMR genes from BV-BRC ...")
  dir.create(batch_dir, showWarnings = FALSE)
  ids_to_get <- if (GENE_TEST_RUN) genome_ids[1:3] else genome_ids
  batches    <- split(ids_to_get, ceiling(seq_along(ids_to_get) / batch_size))
  results    <- vector("list", length(batches))
  for (i in seq_along(batches)) {
    results[[i]] <- tryCatch(
      get_gene_batch(batches[[i]]),
      error = \(e) { message("  batch ", i, " failed: ", conditionMessage(e)); NULL }
    )
    if (i %% 10 == 0) message("  ", i, "/", length(batches), " batches")
  }
  ok <- compact(results)
  amr_genes_obj <- list(
    queried_ids = unlist(map(ok, "ids")),
    genes       = map(ok, "data") |> list_rbind()
  )
  cat("Batches OK:", length(ok), "of", length(batches), "\n")
  if (length(ok) == length(batches)) {
    write_rds(amr_genes_obj, if (GENE_TEST_RUN) "amr_genes_test.rds" else "amr_genes.rds")
  } else if (length(ok) > 0) {
    message("  Some batches failed - using partial data now. Re-source the script ",
            "later: finished batches are cached and only the missing ones are retried.")
  }
} else {
  cached_batches <- if (dir.exists(batch_dir)) {
    list.files(batch_dir, pattern = "\\.rds$", full.names = TRUE)
  } else {
    character()
  }
  if (length(cached_batches) > 0) {
    message("STEP 4: DOWNLOAD_GENES = FALSE; loading ", length(cached_batches),
            " already-cached batches from ", batch_dir)
    ok <- map(cached_batches, read_rds)
    amr_genes_obj <- list(
      queried_ids = unique(unlist(map(ok, "ids"))),
      genes       = map(ok, "data") |> list_rbind()
    )
  } else {
    amr_genes_obj <- list(queried_ids = character(), genes = tibble(genome_id = character()))
  }
}

amr_genes   <- amr_genes_obj$genes
queried_ids <- read_ids(amr_genes_obj$queried_ids)
has_genes   <- nrow(amr_genes) > 0
cat("STEP 4 summary - genomes queried:", length(queried_ids),
    "| with >=1 AMR gene:", n_distinct(amr_genes$genome_id), "\n")

# =============================================================================
# STEP 5 - presence/absence matrix + LASSO logistic model per antibiotic
# =============================================================================
auc_rank <- function(y, p) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
roc_curve <- function(y, p) {
  # Aggregate tied probabilities so ties form a diagonal segment matching auc_rank()
  d <- tibble(y = y, p = p) |>
    group_by(p) |>
    summarise(pos = sum(y == 1), neg = sum(y == 0), .groups = "drop") |>
    arrange(desc(p))
  tibble(fpr = c(0, cumsum(d$neg) / sum(d$neg)),
         tpr = c(0, cumsum(d$pos) / sum(d$pos)))
}

gene_mat <- NULL
if (has_genes) {
  gene_long <- amr_genes |>
    mutate(
      genome_id = read_ids(genome_id),
      # most records have an empty "gene" field -> fall back to the product name
      feature   = str_squish(if_else(is.na(gene) | gene == "", product, gene))
    ) |>
    filter(!is.na(feature), feature != "") |>
    distinct(genome_id, feature, antibiotics_class)

  feats    <- sort(unique(gene_long$feature))
  gene_mat <- matrix(0, length(queried_ids), length(feats),
                     dimnames = list(queried_ids, feats))
  idx <- cbind(match(gene_long$genome_id, queried_ids), match(gene_long$feature, feats))
  gene_mat[idx[complete.cases(idx), , drop = FALSE]] <- 1

  gene_class <- gene_long |>
    group_by(feature) |>
    summarise(antibiotics_class = paste(unique(na.omit(na_if(antibiotics_class, ""))),
                                        collapse = "; "), .groups = "drop")
}

fit_amr_model <- function(ab, min_prev = 5) {
  if (is.null(gene_mat)) return(NULL)
  d <- sampled_df |> filter(antibiotic == ab, genome_id %in% rownames(gene_mat))
  y <- d$resistant
  if (length(unique(y)) < 2 || min(table(y)) < 15) return(NULL)

  set.seed(seed)
  test <- unlist(lapply(split(seq_along(y), y), \(i) sample(i, round(0.25 * length(i)))))

  X     <- gene_mat[d$genome_id, , drop = FALSE]
  X_tr  <- X[-test, , drop = FALSE]
  prev  <- colSums(X_tr)
  keep  <- prev >= min_prev & prev <= nrow(X_tr) - min_prev
  if (sum(keep) < 2) return(NULL)
  X_tr  <- X_tr[, keep, drop = FALSE]
  X_te  <- X[test, keep, drop = FALSE]

  cv   <- glmnet::cv.glmnet(X_tr, y[-test], family = "binomial",
                            alpha = 1, nfolds = 5, type.measure = "auc")
  p    <- as.numeric(predict(cv, X_te, s = "lambda.1se", type = "response"))
  yt   <- y[test]
  cf   <- as.matrix(coef(cv, s = "lambda.1se"))
  coefs <- tibble(feature = rownames(cf), coef = cf[, 1]) |>
    filter(feature != "(Intercept)", coef != 0) |>
    arrange(desc(abs(coef)))

  list(antibiotic = ab, auc = auc_rank(yt, p), roc = roc_curve(yt, p),
       pred = tibble(truth = factor(yt, 0:1, c("Susceptible", "Resistant")), prob = p),
       coefs = coefs, n_train = length(y) - length(test), n_test = length(test),
       n_features = ncol(X_tr),
       accuracy = mean((p >= 0.5) == yt))
}

models <- list()
if (has_genes) {
  message("STEP 5: fitting LASSO models ...")
  models <- set_names(target_abx) |> map(\(ab) tryCatch(fit_amr_model(ab), error = \(e) {
    message("  model ", ab, " failed: ", conditionMessage(e)); NULL
  })) |> compact()
  walk(models, \(m) cat(sprintf("  %-13s test AUC = %.3f  (%d genes kept)\n",
                                m$antibiotic, m$auc, nrow(m$coefs))))
}

# =============================================================================
# STEP 6 - Shiny visualizer
# =============================================================================
pal_pheno <- c(resistant = "#ff4d6d", intermediate = "#ffb703",
               susceptible = "#2ec4b6", conflict = "#8d99ae")
accent    <- "#8b5cf6"

dark_layout <- function(p, ...) {
  defaults <- list(
    paper_bgcolor = "rgba(0,0,0,0)",
    plot_bgcolor  = "rgba(0,0,0,0)",
    font          = list(color = "#d7dbe7", family = "Inter, system-ui, sans-serif"),
    xaxis         = list(gridcolor = "rgba(255,255,255,0.07)",
                         zerolinecolor = "rgba(255,255,255,0.15)",
                         automargin = TRUE),
    yaxis         = list(gridcolor = "rgba(255,255,255,0.07)",
                         zerolinecolor = "rgba(255,255,255,0.15)",
                         automargin = TRUE),
    legend        = list(orientation = "h", y = -0.15),
    margin        = list(t = 30, r = 20, b = 40, l = 50)
  )
  args <- modifyList(defaults, list(...))
  do.call(layout, c(list(p), args)) |>
    config(displaylogo = FALSE)
}

app_theme <- bs_theme(
  version = 5, bg = "#0b0d17", fg = "#e6e8f2", primary = accent,
  secondary = "#22d3ee", success = "#2ec4b6", danger = "#ff4d6d",
  base_font = font_collection(font_google("Inter", local = FALSE), "system-ui", "sans-serif"),
  heading_font = font_collection(font_google("Space Grotesk", local = FALSE), "system-ui", "sans-serif"),
  "card-bg" = "rgba(255,255,255,0.035)", "border-radius" = "1rem"
)

app_css <- "
body { background: radial-gradient(1200px 600px at 10% -10%, rgba(139,92,246,.25), transparent 60%),
                    radial-gradient(900px 500px at 110% 10%, rgba(34,211,238,.18), transparent 60%),
                    #0b0d17 !important; }
.card { border: 1px solid rgba(255,255,255,.08); backdrop-filter: blur(8px);
        box-shadow: 0 10px 30px rgba(0,0,0,.35); transition: transform .2s, box-shadow .2s; }
.card:hover { transform: translateY(-2px); box-shadow: 0 16px 40px rgba(139,92,246,.18); }
.card-header { background: transparent; font-weight: 600; letter-spacing: .3px;
               border-bottom: 1px solid rgba(255,255,255,.06); }
.bslib-value-box { border: none !important; }
.vb-1 { background: linear-gradient(135deg,#7c3aed,#4f46e5) !important; }
.vb-2 { background: linear-gradient(135deg,#0891b2,#22d3ee) !important; }
.vb-3 { background: linear-gradient(135deg,#e11d48,#ff4d6d) !important; }
.vb-4 { background: linear-gradient(135deg,#059669,#2ec4b6) !important; }
.navbar { background: rgba(11,13,23,.75) !important; backdrop-filter: blur(10px);
          border-bottom: 1px solid rgba(255,255,255,.06); }
.navbar-brand { font-weight: 700; background: linear-gradient(90deg,#a78bfa,#22d3ee);
                -webkit-background-clip: text; -webkit-text-fill-color: transparent; }
.empty-note { opacity: .7; padding: 2rem; text-align: center; }
"

vbox <- function(id, title, icon_name, cls) {
  value_box(title = title, value = textOutput(id), showcase = icon(icon_name),
            class = cls, theme = NULL)
}

ui <- page_navbar(
  title = "E. coli AMR Predictor",
  theme = app_theme,
  header = tags$head(tags$style(HTML(app_css))),
  sidebar = sidebar(
    width = 280, open = "desktop",
    radioButtons("dataset", "Dataset",
                 c("Model sample" = "sample", "All cleaned E. coli" = "all")),
    checkboxGroupInput("abx", "Antibiotics", choices = target_abx, selected = target_abx),
    hr(),
    selectInput("focus_abx", "Focus antibiotic (genes / model / map)",
                choices = target_abx, selected = "ampicillin"),
    sliderInput("top_n", "Top N genes", min = 5, max = 40, value = 20, step = 1),
    hr(),
    div(class = "small text-muted",
        sprintf("Genomes in sample: %d", length(genome_ids)), br(),
        sprintf("Gene data: %s", if (has_genes) paste(length(queried_ids), "genomes") else "not downloaded"))
  ),

  nav_panel("Overview", icon = icon("chart-pie"),
    layout_columns(fill = FALSE,
      vbox("vb_genomes", "Genomes", "dna", "vb-1"),
      vbox("vb_records", "Genome x antibiotic tests", "vial", "vb-2"),
      vbox("vb_res", "Resistant", "triangle-exclamation", "vb-3"),
      vbox("vb_countries", "Countries (sample)", "earth-americas", "vb-4")
    ),
    layout_columns(col_widths = c(8, 4),
      card(full_screen = TRUE, card_header("Phenotype by antibiotic"), plotlyOutput("p_pheno")),
      card(full_screen = TRUE, card_header("Resistant vs susceptible"), plotlyOutput("p_donut"))
    )
  ),

  nav_panel("Co-resistance", icon = icon("link"),
    layout_columns(col_widths = c(6, 6),
      card(full_screen = TRUE, card_header("P(resistant to column | resistant to row)"),
           plotlyOutput("p_heat")),
      card(full_screen = TRUE, card_header("Most common resistance profiles"),
           plotlyOutput("p_profiles"))
    )
  ),

  nav_panel("Geography & hosts", icon = icon("globe"),
    layout_columns(col_widths = c(12, 6, 6),
      card(full_screen = TRUE, card_header(textOutput("map_title", inline = TRUE)),
           plotlyOutput("p_map", height = "420px")),
      card(full_screen = TRUE, card_header("% resistant by host"), plotlyOutput("p_host")),
      card(full_screen = TRUE, card_header("% resistant by collection year"), plotlyOutput("p_year"))
    )
  ),

  nav_panel("Genes", icon = icon("dna"),
    layout_columns(col_widths = c(7, 5),
      card(full_screen = TRUE, card_header("Gene prevalence: resistant vs susceptible"),
           plotlyOutput("p_genes", height = "560px")),
      card(full_screen = TRUE, card_header("Gene association (odds ratio, Fisher test)"),
           DTOutput("t_genes"))
    )
  ),

  nav_panel("Model", icon = icon("brain"),
    layout_columns(fill = FALSE,
      vbox("vb_auc", "Test AUC", "bullseye", "vb-1"),
      vbox("vb_acc", "Accuracy @ 0.5", "check", "vb-2"),
      vbox("vb_nfeat", "Genes selected / candidates", "filter", "vb-3"),
      vbox("vb_n", "Train / test genomes", "users", "vb-4")
    ),
    layout_columns(col_widths = c(4, 4, 4),
      card(full_screen = TRUE, card_header("ROC curve (held-out 25%)"), plotlyOutput("p_roc")),
      card(full_screen = TRUE, card_header("LASSO coefficients"), plotlyOutput("p_coef")),
      card(full_screen = TRUE, card_header("Predicted probability by true class"), plotlyOutput("p_pred"))
    )
  ),

  nav_panel("Data", icon = icon("table"),
    navset_card_tab(
      nav_panel("Phenotypes", DTOutput("t_pheno")),
      nav_panel("Metadata",   DTOutput("t_meta")),
      nav_panel("AMR genes",  DTOutput("t_amr"))
    )
  ),
  nav_spacer(),
  nav_item(tags$a(icon("database"), href = "https://www.bv-brc.org", target = "_blank",
                  title = "Data: BV-BRC"))
)

server <- function(input, output, session) {

  pheno <- reactive({
    base <- if (input$dataset == "sample") {
      sampled_df
    } else {
      amr_clean |> select(genome_id, antibiotic, phenotype, resistant)
    }
    validate(need(length(input$abx) > 0, "Select at least one antibiotic."))
    base |> filter(antibiotic %in% input$abx)
  })

  sample_meta <- reactive({
    sampled_df |> filter(antibiotic == input$focus_abx) |>
      inner_join(meta_clean, by = "genome_id")
  })

  # ---- Overview ---------------------------------------------------------------
  output$vb_genomes   <- renderText(format(n_distinct(pheno()$genome_id), big.mark = ","))
  output$vb_records   <- renderText(format(nrow(pheno()), big.mark = ","))
  output$vb_res <- renderText({
    m <- mean(pheno()$resistant, na.rm = TRUE)
    if (is.nan(m)) "n/a" else sprintf("%.1f%%", 100 * m)
  })
  output$vb_countries <- renderText(n_distinct(na.omit(meta_clean$country)))

  output$p_pheno <- renderPlotly({
    d <- pheno() |> count(antibiotic, phenotype)
    plot_ly(d, x = ~antibiotic, y = ~n, color = ~phenotype, colors = pal_pheno,
            type = "bar", hovertemplate = "%{x}<br>%{y:,} genomes<extra>%{fullData.name}</extra>") |>
      layout(barmode = "stack", xaxis = list(title = ""), yaxis = list(title = "Genomes")) |>
      dark_layout()
  })

  output$p_donut <- renderPlotly({
    d <- pheno() |> filter(!is.na(resistant)) |>
      count(label = if_else(resistant == 1, "resistant", "susceptible"))
    validate(need(nrow(d) > 0, "No resistant/susceptible records in selection."))
    plot_ly(d, labels = ~label, values = ~n, type = "pie", hole = 0.62,
            marker = list(colors = unname(pal_pheno[d$label]),
                          line = list(color = "#0b0d17", width = 3)),
            textinfo = "percent") |>
      dark_layout(showlegend = TRUE)
  })

  # ---- Co-resistance ----------------------------------------------------------
  wide <- reactive({
    pheno() |> filter(!is.na(resistant)) |>
      select(genome_id, antibiotic, resistant) |>
      pivot_wider(names_from = antibiotic, values_from = resistant)
  })

  output$p_heat <- renderPlotly({
    w <- wide(); abx <- intersect(input$abx, names(w))
    validate(need(length(abx) >= 2, "Need at least two antibiotics."))
    grid <- expand_grid(a = abx, b = abx) |>
      mutate(stats = map2(a, b, \(a, b) {
        ra <- !is.na(w[[a]]) & !is.na(w[[b]]) & w[[a]] == 1
        tibble(n = sum(ra), p = if (sum(ra) >= 5) mean(w[[b]][ra] == 1) else NA_real_)
      })) |> unnest(stats)
    z <- matrix(grid$p, length(abx), byrow = TRUE, dimnames = list(abx, abx))
    txt <- matrix(sprintf("R to %s → R to %s<br>%s (n=%d)", grid$a, grid$b,
                          ifelse(is.na(grid$p), "n/a", sprintf("%.0f%%", 100 * grid$p)), grid$n),
                  length(abx), byrow = TRUE)
    plot_ly(x = abx, y = abx, z = z, type = "heatmap", text = txt, hoverinfo = "text",
            colorscale = list(c(0, "#0f172a"), c(0.5, "#7c3aed"), c(1, "#ff4d6d")),
            zmin = 0, zmax = 1) |>
      add_annotations(x = grid$b, y = grid$a,
                      text = ifelse(is.na(grid$p), "", sprintf("%.0f%%", 100 * grid$p)),
                      showarrow = FALSE, font = list(color = "white")) |>
      dark_layout(xaxis = list(title = ""), yaxis = list(title = "", autorange = "reversed"))
  })

  output$p_profiles <- renderPlotly({
    w <- wide(); abx <- intersect(input$abx, names(w))
    prof <- w |>
      mutate(n_tested = rowSums(!is.na(across(all_of(abx)))),
             profile = pmap_chr(across(all_of(abx)), \(...) {
               v <- c(...); r <- names(v)[!is.na(v) & v == 1]
               if (length(r) == 0) "pan-susceptible" else paste(str_sub(r, 1, 3) |> str_to_upper(), collapse = " + ")
             })) |>
      filter(n_tested >= 2) |>
      count(profile, sort = TRUE) |> slice_head(n = 12)
    validate(need(nrow(prof) > 0, "No genomes tested against 2+ selected antibiotics."))
    plot_ly(prof, y = ~reorder(profile, n), x = ~n, type = "bar", orientation = "h",
            marker = list(color = ~n, colorscale = list(c(0, "#22d3ee"), c(1, accent)))) |>
      dark_layout(xaxis = list(title = "Genomes (tested on ≥2)"), yaxis = list(title = ""))
  })

  # ---- Geography & hosts --------------------------------------------------------
  output$map_title <- renderText(sprintf("%% resistant to %s by country (model sample)", input$focus_abx))

  output$p_map <- renderPlotly({
    d <- sample_meta() |> filter(!is.na(country)) |>
      group_by(country) |> summarise(n = n(), pct = 100 * mean(resistant), .groups = "drop")
    validate(need(nrow(d) > 0, "No country metadata for this antibiotic."))
    plot_geo(d, locationmode = "country names") |>
      add_trace(type = "choropleth", locations = ~country, z = ~pct,
                text = ~sprintf("%s<br>%.0f%% resistant (n=%d)", country, pct, n),
                hoverinfo = "text", zmin = 0, zmax = 100,
                colorscale = list(c(0, "#2ec4b6"), c(0.5, "#7c3aed"), c(1, "#ff4d6d")),
                marker = list(line = list(color = "rgba(255,255,255,.3)", width = 0.5)),
                colorbar = list(title = "% R")) |>
      layout(geo = list(bgcolor = "rgba(0,0,0,0)", showframe = FALSE,
                        showcoastlines = TRUE, coastlinecolor = "rgba(255,255,255,.25)",
                        showland = TRUE, landcolor = "#161a2e",
                        showocean = TRUE, oceancolor = "#0b0d17",
                        projection = list(type = "natural earth"))) |>
      dark_layout()
  })

  output$p_host <- renderPlotly({
    d <- sample_meta() |> mutate(host = fct_lump_n(host, 8)) |>
      group_by(host) |> summarise(n = n(), pct = 100 * mean(resistant), .groups = "drop")
    validate(need(nrow(d) > 0, "No host metadata for this antibiotic."))
    plot_ly(d, x = ~pct, y = ~reorder(host, pct), type = "bar", orientation = "h",
            text = ~paste0("n=", n), textposition = "outside",
            marker = list(color = ~pct, colorscale = list(c(0, "#2ec4b6"), c(1, "#ff4d6d")),
                          cmin = 0, cmax = 100)) |>
      dark_layout(xaxis = list(title = "% resistant", range = c(0, 110)), yaxis = list(title = ""))
  })

  output$p_year <- renderPlotly({
    d <- sample_meta() |> filter(!is.na(year)) |>
      group_by(year) |> summarise(n = n(), pct = 100 * mean(resistant), .groups = "drop")
    validate(need(nrow(d) > 0, "No collection years available."))
    plot_ly(d, x = ~year) |>
      add_bars(y = ~n, name = "Genomes", yaxis = "y2",
               marker = list(color = "rgba(34,211,238,.25)")) |>
      add_lines(y = ~pct, name = "% resistant", line = list(color = "#ff4d6d", width = 3, shape = "spline")) |>
      add_markers(y = ~pct, name = "% resistant", showlegend = FALSE,
                  marker = list(color = "#ff4d6d", size = ~pmin(4 + sqrt(n) * 1.5, 18))) |>
      dark_layout(yaxis = list(title = "% resistant", range = c(0, 105)),
                  yaxis2 = list(overlaying = "y", side = "right", title = "Genomes",
                                showgrid = FALSE),
                  xaxis = list(title = ""))
  })

  # ---- Genes ------------------------------------------------------------------
  gene_assoc <- reactive({
    validate(need(has_genes, "No gene data yet. Set DOWNLOAD_GENES <- TRUE and re-source the script (needs internet)."))
    d <- sampled_df |> filter(antibiotic == input$focus_abx, genome_id %in% rownames(gene_mat))
    validate(need(sum(d$resistant == 1) > 0 && sum(d$resistant == 0) > 0,
                  "Need both resistant and susceptible genomes with gene data."))
    X  <- gene_mat[d$genome_id, , drop = FALSE]
    r  <- d$resistant == 1
    a  <- colSums(X[r, , drop = FALSE]);  b <- sum(r) - a        # R: gene+, gene-
    c_ <- colSums(X[!r, , drop = FALSE]); d_ <- sum(!r) - c_     # S: gene+, gene-
    keep <- (a + c_) >= 3
    tibble(feature = colnames(X), a, b, c = c_, d = d_)[keep, ] |>
      mutate(
        prev_R = 100 * a / sum(r), prev_S = 100 * c / sum(!r),
        diff   = prev_R - prev_S,
        OR     = ((a + .5) * (d + .5)) / ((b + .5) * (c + .5)),
        p      = pmap_dbl(list(a, b, c, d), \(a, b, c, d) fisher.test(matrix(c(a, b, c, d), 2))$p.value),
        p_adj  = p.adjust(p, "BH")
      ) |>
      left_join(gene_class, by = "feature") |>
      arrange(p, desc(abs(diff)))
  })

  output$p_genes <- renderPlotly({
    g <- gene_assoc() |> slice_max(abs(diff), n = input$top_n, with_ties = FALSE) |>
      mutate(label = make.unique(str_trunc(feature, 55)), label = fct_reorder(label, diff))
    plot_ly(g, y = ~label) |>
      add_segments(x = ~prev_S, xend = ~prev_R, yend = ~label, showlegend = FALSE,
                   line = list(color = "rgba(255,255,255,.25)", width = 3)) |>
      add_markers(x = ~prev_S, name = "Susceptible", marker = list(color = "#2ec4b6", size = 11),
                  text = ~feature, hovertemplate = "%{text}<br>S: %{x:.1f}%<extra></extra>") |>
      add_markers(x = ~prev_R, name = "Resistant", marker = list(color = "#ff4d6d", size = 11),
                  text = ~feature, hovertemplate = "%{text}<br>R: %{x:.1f}%<extra></extra>") |>
      dark_layout(xaxis = list(title = "% of genomes carrying gene", range = c(-2, 102)),
                  yaxis = list(title = "", tickfont = list(size = 10)),
                  margin = list(l = 10))
  })

  output$t_genes <- renderDT({
    gene_assoc() |>
      transmute(Gene = feature, Class = antibiotics_class, `%R` = round(prev_R, 1),
                `%S` = round(prev_S, 1), OR = signif(OR, 3), `p (BH)` = signif(p_adj, 2)) |>
      datatable(rownames = FALSE, style = "bootstrap5",
                options = list(pageLength = 12, scrollX = TRUE, order = list(list(5, "asc"))))
  })

  # ---- Model ------------------------------------------------------------------
  mod <- reactive({
    validate(need(has_genes, "No gene data yet - the model needs STEP 4 to finish."))
    m <- models[[input$focus_abx]]
    validate(need(!is.null(m), "Not enough data to fit a model for this antibiotic."))
    m
  })
  output$vb_auc   <- renderText(sprintf("%.3f", mod()$auc))
  output$vb_acc   <- renderText(sprintf("%.1f%%", 100 * mod()$accuracy))
  output$vb_nfeat <- renderText(sprintf("%d / %d", nrow(mod()$coefs), mod()$n_features))
  output$vb_n     <- renderText(sprintf("%d / %d", mod()$n_train, mod()$n_test))

  output$p_roc <- renderPlotly({
    m <- mod()
    plot_ly(m$roc, x = ~fpr, y = ~tpr, type = "scatter", mode = "lines",
            line = list(color = accent, width = 3), fill = "tozeroy",
            fillcolor = "rgba(139,92,246,.2)", name = sprintf("AUC %.3f", m$auc)) |>
      add_lines(x = c(0, 1), y = c(0, 1), line = list(dash = "dash", color = "grey"),
                name = "chance", inherit = FALSE) |>
      dark_layout(xaxis = list(title = "False positive rate"),
                  yaxis = list(title = "True positive rate"))
  })

  output$p_coef <- renderPlotly({
    cf <- mod()$coefs |> slice_head(n = input$top_n)
    validate(need(nrow(cf) > 0, "LASSO kept no genes (intercept-only model)."))
    cf <- cf |> mutate(label = make.unique(str_trunc(feature, 45)),
                       label = fct_reorder(label, coef))
    plot_ly(cf, x = ~coef, y = ~label, type = "bar", orientation = "h", text = ~feature,
            hovertemplate = "%{text}<br>coef %{x:.2f}<extra></extra>",
            marker = list(color = ifelse(cf$coef > 0, "#ff4d6d", "#2ec4b6"))) |>
      dark_layout(xaxis = list(title = "log-odds (↑ resistant)"),
                  yaxis = list(title = "", tickfont = list(size = 10)), margin = list(l = 10))
  })

  output$p_pred <- renderPlotly({
    plot_ly(mod()$pred, x = ~truth, y = ~prob, color = ~truth, type = "violin",
            colors = c(Susceptible = "#2ec4b6", Resistant = "#ff4d6d"),
            box = list(visible = TRUE), meanline = list(visible = TRUE), points = "all",
            jitter = 0.4, pointpos = 0, marker = list(size = 4, opacity = .5)) |>
      dark_layout(yaxis = list(title = "P(resistant)", range = c(0, 1)),
                  xaxis = list(title = ""), showlegend = FALSE)
  })

  # ---- Data tables --------------------------------------------------------------
  dt <- function(x) datatable(x, rownames = FALSE, filter = "top", style = "bootstrap5",
                              options = list(pageLength = 15, scrollX = TRUE))
  output$t_pheno <- renderDT(dt(pheno()))
  output$t_meta  <- renderDT(dt(meta_clean |> select(genome_id, genome_name, country, year,
                                                      host, mlst, serovar, pathovar)))
  output$t_amr   <- renderDT({
    validate(need(has_genes, "No gene data downloaded yet."))
    dt(amr_genes)
  })
}

app <- shinyApp(ui, server)
if (RUN_APP) runApp(app, launch.browser = TRUE)

