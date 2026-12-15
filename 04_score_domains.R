suppressPackageStartupMessages({
  library(dplyr)
  library(GenomicRanges)
  library(rtracklayer)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
})

## ============================
## 1. Load data
## ============================

pf_h1 <- rtracklayer::import("final_data/new_hap1_pfam_sel.gff3", format = "gff3")
pf_h2 <- rtracklayer::import("final_data/new_hap2_pfam_sel.gff3", format = "gff3")

genes_h1 <- rtracklayer::import("final_data/bLusSve1.hap1.gff", format = "gff3")
genes_h2 <- rtracklayer::import("final_data/bLusSve1.hap2.gff", format = "gff3")

## Keep only domains of interest
keep_domains <- c("MHC_I", "MHC_II_beta")

pf_h1 <- pf_h1[pf_h1$Name %in% keep_domains]
pf_h2 <- pf_h2[pf_h2$Name %in% keep_domains]

## ============================
## 2. Assign PFAM hits to genes
## ============================

pfam_hits_per_gene <- function(pf_gr, genes_gr, hap) {
  genes_gr <- genes_gr[genes_gr$type == "gene"]
  
  ov <- GenomicRanges::findOverlaps(pf_gr, genes_gr, ignore.strand = TRUE)
  
  if (length(ov) == 0) {
    return(tibble::tibble(
      hap = character(),
      gene_id = character(),
      gene_name = character(),
      pfam_name = character(),
      pfam_start = integer(),
      pfam_end = integer(),
      hmm_start = integer(),
      hmm_end = integer(),
      hmm_len = numeric(),
      e_value = numeric(),
      score = numeric()
    ))
  }
  
  q <- S4Vectors::queryHits(ov)
  s <- S4Vectors::subjectHits(ov)
  
  tibble::tibble(
    hap        = hap,
    gene_id    = as.character(genes_gr$ID[s]),
    gene_name  = if ("Name" %in% names(S4Vectors::mcols(genes_gr))) {
      as.character(genes_gr$Name[s])
    } else {
      NA_character_
    },
    pfam_name  = as.character(pf_gr$Name[q]),
    pfam_start = GenomicRanges::start(pf_gr)[q],
    pfam_end   = GenomicRanges::end(pf_gr)[q],
    hmm_start  = suppressWarnings(as.integer(pf_gr$hmm_start[q])),
    hmm_end    = suppressWarnings(as.integer(pf_gr$hmm_end[q])),
    hmm_len    = suppressWarnings(as.numeric(pf_gr$qlen[q])),
    e_value    = suppressWarnings(as.numeric(pf_gr$e_value[q])),
    score      = suppressWarnings(as.numeric(pf_gr$score[q]))
  ) %>%
    dplyr::arrange(hap, gene_id, pfam_name, pfam_start, pfam_end)
}

pfam_hits_tbl <- dplyr::bind_rows(
  pfam_hits_per_gene(pf_h1, genes_h1, "hap1"),
  pfam_hits_per_gene(pf_h2, genes_h2, "hap2")
)



## ============================
## 3. Collapse redundant overlapping hits
## Keep best hit per overlapping genomic range
## ============================

# pfam_best_nonredundant <- pfam_hits_tbl %>%
#   mutate(
#     hmm_start = as.integer(hmm_start),
#     hmm_end   = as.integer(hmm_end),
#     hmm_len   = as.numeric(hmm_len),
#     e_value   = as.numeric(e_value),
#     score     = as.numeric(score)
#   ) %>%
#   group_by(hap, gene_id, gene_name, pfam_name) %>%
#   group_modify(~{
#     d <- arrange(.x, pfam_start, pfam_end, e_value, desc(score))
#     
#     cluster <- integer(nrow(d))
#     k <- 0L
#     current_end <- -Inf
#     
#     for (i in seq_len(nrow(d))) {
#       if (d$pfam_start[i] > current_end) {
#         k <- k + 1L
#         current_end <- d$pfam_end[i]
#       } else {
#         current_end <- max(current_end, d$pfam_end[i], na.rm = TRUE)
#       }
#       cluster[i] <- k
#     }
#     
#     d %>%
#       mutate(range_cluster = cluster) %>%
#       group_by(range_cluster) %>%
#       arrange(e_value, desc(score), .by_group = TRUE) %>%
#       slice(1) %>%
#       ungroup()
#   }) %>%
#   ungroup() %>%
#   arrange(hap, gene_id, pfam_name, pfam_start, pfam_end)

pfam_best_nonredundant <- pfam_hits_tbl %>%
  dplyr::mutate(
    hmm_start = as.integer(hmm_start),
    hmm_end   = as.integer(hmm_end),
    hmm_len   = as.numeric(hmm_len),
    e_value   = as.numeric(e_value),
    score     = as.numeric(score)
  ) %>%
  dplyr::group_by(hap, gene_id, gene_name, pfam_name) %>%
  dplyr::group_modify(~{
    d <- dplyr::arrange(.x, pfam_start, pfam_end, e_value, dplyr::desc(score))
    
    cluster <- integer(nrow(d))
    k <- 0L
    current_end <- -Inf
    
    for (i in seq_len(nrow(d))) {
      if (d$pfam_start[i] > current_end) {
        k <- k + 1L
        current_end <- d$pfam_end[i]
      } else {
        current_end <- max(current_end, d$pfam_end[i], na.rm = TRUE)
      }
      cluster[i] <- k
    }
    
    d %>%
      dplyr::mutate(range_cluster = cluster) %>%
      dplyr::group_by(range_cluster) %>%
      dplyr::arrange(e_value, dplyr::desc(score), .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()
  }) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(hap, gene_id, pfam_name, pfam_start, pfam_end)

## ============================
## 4. Merge retained hits per gene x domain
## ============================

pfam_hits_merged <- pfam_best_nonredundant %>%
  dplyr::group_by(hap, gene_id, gene_name, pfam_name) %>%
  dplyr::summarise(
    pfam_start = min(pfam_start, na.rm = TRUE),
    pfam_end   = max(pfam_end, na.rm = TRUE),
    hmm_start  = min(hmm_start, na.rm = TRUE),
    hmm_end    = max(hmm_end, na.rm = TRUE),
    #hmm_len    = dplyr::first(hmm_len[!is.na(hmm_len)]),
    hmm_len = dplyr::first(na.omit(hmm_len), default = NA_real_),
    score      = mean(score, na.rm = TRUE),
    e_value    = mean(e_value, na.rm = TRUE),
    n_hits     = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    hmm_covered  = hmm_end - hmm_start + 1,
    hmm_fraction = hmm_covered / hmm_len
  ) %>%
  dplyr::arrange(hap, gene_id, pfam_name, pfam_start, pfam_end)

pfam_hits_by_gene <- pfam_hits_merged %>%
  dplyr::select(
    hap,
    gene_id,
    gene_name,
    pfam_name,
    hmm_start,
    hmm_end,
    hmm_len,
    hmm_fraction,
    score,
    e_value,
    pfam_start,
    pfam_end,
    n_hits
  ) %>%
  dplyr::arrange(hap, gene_id, pfam_name, pfam_start)

## ============================
## 5. Final list of complete genes
## Criteria:
##   hmm_fraction >= 0.85
##   score >= 65
## ============================

complete_hit_threshold_fraction <- 0.85
complete_hit_threshold_score <- 65

plot_df <- pfam_hits_by_gene %>%
  dplyr::filter(is.na(gene_name) | gene_name != "CD1D") %>%
  dplyr::mutate(
    passed = !is.na(hmm_fraction) &
      !is.na(score) &
      hmm_fraction >= complete_hit_threshold_fraction &
      score >= complete_hit_threshold_score,
    label = if_else(passed, NA_character_, gene_id)
  )

p <- ggplot(plot_df, aes(x = hmm_fraction, y = score, color = pfam_name)) +
  geom_point(alpha = 0.5) +
  geom_text_repel(
    data = filter(plot_df, !passed),
    aes(label = label),
    size = 1,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    show.legend = FALSE
  ) +
  facet_grid(rows = vars(hap)) +
  geom_hline(yintercept = complete_hit_threshold_score, color = "red") +
  geom_vline(xintercept = complete_hit_threshold_fraction, color = "red")

ggsave(
  filename = "sequence_comparisons/cds_segments/pfam_scores.png",
  plot = p,
  width = 8,
  height = 8,
  dpi = 300
)

complete_hits <- pfam_hits_by_gene %>%
  dplyr::filter(
    !is.na(hmm_fraction),
    !is.na(score),
    hmm_fraction >= complete_hit_threshold_fraction,
    score >= complete_hit_threshold_score
  ) %>%
  dplyr::arrange(hap, gene_id, pfam_name)

complete_genes <- complete_hits %>%
  dplyr::group_by(hap, gene_id, gene_name) %>%
  dplyr::summarise(
    domains_passing = paste(sort(unique(pfam_name)), collapse = ";"),
    best_score = max(score, na.rm = TRUE),
    best_fraction = max(hmm_fraction, na.rm = TRUE),
    n_complete_hits = n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(hap, gene_id)

readr::write_tsv(complete_genes, "sequence_comparisons/cds_segments/pfam_hits_by_gene.tsv")
