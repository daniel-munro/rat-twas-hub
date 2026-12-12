# Generate gene pages

# Inputs:
# data/panels.tsv
# data/all_models.tsv
# data/traits.tsv
# GTF annotation passed as the first command-line argument
# data/twas_out/{trait}.all.tsv (for each trait listed in traits.tsv)

# Outputs:
# jekyll/genes/{gene}.md
# jekyll/genes/{gene}/{gene}.associations.tsv.gz
# jekyll/_data/gene_models/{gene}.tsv

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
gtf_file <- args[[1]]

gtf_attributes <- function(attributes, key) {
  pattern <- as.character(str_glue("(?:^|; )\\Q{key}\\E \\\"([^\\\"]*)\\\""))
  stringr::str_match(attributes, stringr::regex(pattern))[, 2]
}

yaml_quote <- function(value) {
  escaped <- str_replace_all(value, fixed("'"), "''")
  str_glue("'{escaped}'")
}

gene_id <- function(pheno_id) {
  # Extract gene ID from RNA phenotype ID
  stringr::str_replace(pheno_id, "__.+$", "")
}

shorten_ids <- function(pheno_id, modality) {
  # Remove extra information from RNA phenotype IDs
  # alternative TSS/polyA:            {gene_id}__grp_{grp#}_{up|down}stream_{transcript_id}      -> {transcript_id}
  # gene expression & mRNA stability: {gene_id}                                                  -> {gene_id}
  # intron excision ratio:            {gene_id}__{chrom}_{pos1}_{pos2}_clu_{cluster_id}_{strand} -> {chrom}_{pos1}_{pos2}
  # isoform ratio:                    {gene_id}__{transcript_id}                                 -> {transcript_id}
  dplyr::case_when(
    modality %in% c("alternative TSS", "alternative polyA") ~ pheno_id |> stringr::str_replace("^.+stream_", ""),
    modality == "intron excision ratio" ~ pheno_id |> stringr::str_replace("^.+__", "") |> stringr::str_replace("_clu_.+$", ""),
    modality == "isoform ratio" ~ pheno_id |> stringr::str_replace("^.+__", ""),
    .default = pheno_id
  )
}

traits <- read_tsv("data/traits.tsv", col_types = "ccicccc")
tbl_panels <- read_tsv("data/panels.tsv", col_types = "-c-cc-")
models <- read_tsv("data/all_models.tsv", col_types = "cccciiiddddddddddddd") |>
  rename(pheno_id = ID) |>
  left_join(tbl_panels, by = "PANEL", relationship = "many-to-one") |>
  mutate(gene_id = gene_id(pheno_id), row = row_number())

# Align each trait to the same model rows before ranking or exporting. Keep
# only two numeric matrices in memory across traits (about 79M pairs).
keys <- select(models, PANEL, pheno_id)
z <- matrix(NA_real_, nrow(models), nrow(traits))
p <- matrix(NA_real_, nrow(models), nrow(traits))
for (j in seq_len(nrow(traits))) {
  results <- read_tsv(traits$OUTPUT[j],
    col_types = cols_only(PANEL = "c", ID = "c", TWAS.Z = "d", TWAS.P = "d"))
  stop_for_problems(results)
  aligned <- left_join(keys, results, by = c("PANEL", "pheno_id" = "ID"),
    relationship = "one-to-one", unmatched = "error")
  z[, j] <- aligned$TWAS.Z
  p[, j] <- aligned$TWAS.P
}

# Compute the heatmap denominator from observed scores, independently of
# the legacy trait summary which counts missing scores as zero.
traits$mean_chisq <- colMeans(z^2, na.rm = TRUE)
models <- models |>
  mutate(sum_z_sq = rowSums(z^2, na.rm = TRUE)) |>
  arrange(gene_id, desc(sum_z_sq)) |>
  mutate(model_num = row_number(), .by = gene_id)

tbl_gene_annotations <- read_tsv(
  gtf_file,
  comment = "#",
  col_names = c("chrom", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"),
  col_types = "cccddcccc"
) |>
  filter(feature == "gene") |>
  transmute(
    gene_id = gtf_attributes(attributes, "gene_id"),
    full_name = gtf_attributes(attributes, "description"),
    chrom,
    start = as.integer(start),
    end = as.integer(end),
    strand
  )

tbl_models <- models |>
  select(
    gene_id,
    model_num,
    tissue = TISSUE,
    modality = MODALITY,
    pheno_id,
    hsq = HSQ,
    hsq_se = HSQ.SE,
    hsq_pv = HSQ.PV,
    eqtl_r2 = TOP1.R2,
    blup_r2 = BLUP.R2,
    enet_r2 = ENET.R2,
    lasso_r2 = LASSO.R2,
    eqtl_pv = TOP1.PV,
    blup_pv = BLUP.PV,
    enet_pv = ENET.PV,
    lasso_pv = LASSO.PV,
  ) |>
  mutate(
    pheno_id = shorten_ids(pheno_id, modality),
    hsq = round(hsq, 2),
    hsq_se = round(hsq_se, 2),
    hsq_pv = format(hsq_pv, digits = 3, scientific = TRUE, trim = TRUE),
    eqtl_r2 = round(eqtl_r2, 2),
    blup_r2 = round(blup_r2, 2),
    enet_r2 = round(enet_r2, 2),
    lasso_r2 = round(lasso_r2, 2),
    eqtl_pv = format(eqtl_pv, digits = 3, scientific = TRUE, trim = TRUE),
    blup_pv = format(blup_pv, digits = 3, scientific = TRUE, trim = TRUE),
    enet_pv = format(enet_pv, digits = 3, scientific = TRUE, trim = TRUE),
    lasso_pv = format(lasso_pv, digits = 3, scientific = TRUE, trim = TRUE),
  )

gene_rows <- split(seq_len(nrow(models)), models$gene_id)
all_genes <- names(gene_rows)

gene_annotations <- tibble(gene_id = all_genes) |>
  left_join(tbl_gene_annotations, by = "gene_id", relationship = "one-to-one")

if (anyNA(gene_annotations$chrom)) {
  stop(str_glue(
    "GTF annotation is missing for modeled genes: {str_c(gene_annotations$gene_id[is.na(gene_annotations$chrom)], collapse = ', ')}"
  ))
}

# These directories contain only generated gene outputs. Clear them so genes
# absent from the current model table do not leave obsolete pages or tables.
unlink("jekyll/genes", recursive = TRUE)
unlink("jekyll/_data/gene_models", recursive = TRUE)
dir.create("jekyll/genes", recursive = TRUE)
dir.create("jekyll/_data/gene_models", recursive = TRUE)

for (i in seq_along(all_genes)) {
  g_id <- all_genes[i]
  annotation <- gene_annotations[i, ]
  rows <- gene_rows[[i]]
  fout_page <- str_glue("jekyll/genes/{g_id}.md")
  fout_models <- str_glue("jekyll/_data/gene_models/{g_id}.tsv")

  c(
    "---",
    str_glue('title: "{g_id}"'),
    str_glue("permalink: genes/{g_id}/"),
    "layout: gene",
    str_glue("id: {g_id}"),
    if (!is.na(annotation$full_name)) str_glue("full_name: {yaml_quote(annotation$full_name)}"),
    str_glue("chrom: {yaml_quote(annotation$chrom)}"),
    str_glue("start: {annotation$start}"),
    str_glue("end: {annotation$end}"),
    str_glue("strand: {yaml_quote(annotation$strand)}"),
    "---"
  ) |>
    write_lines(fout_page)

  # Trait-major order matches R's column-major matrix storage.
  gene <- models[rows, ]
  trait_index <- rep(seq_len(nrow(traits)), each = nrow(gene))
  model_index <- rep(seq_len(nrow(gene)), times = nrow(traits))
  associations <- tibble(
    trait_id = traits$ID[trait_index],
    trait_name = traits$NAME[trait_index],
    gene_id = g_id,
    model_num = gene$model_num[model_index],
    panel = gene$PANEL[model_index],
    tissue = gene$TISSUE[model_index],
    modality = gene$MODALITY[model_index],
    pheno_id = gene$pheno_id[model_index],
    twas_z = as.vector(z[gene$row, , drop = FALSE]),
    twas_p = as.vector(p[gene$row, , drop = FALSE]),
    significant = twas_p < 0.05 / nrow(models),
    trait_mean_chisq = traits$mean_chisq[trait_index]
  )
  dir.create(file.path("jekyll/genes", g_id))
  write_tsv(associations, str_glue("jekyll/genes/{g_id}/{g_id}.associations.tsv.gz"),
    num_threads = 1)

  tbl_models[rows, ] |>
    select(-gene_id) |>
    write_tsv(fout_models)

  if (i %% 1000 == 0) cat(i, "genes processed\n")
}

cat("Finished writing gene pages with trait associations.\n")
