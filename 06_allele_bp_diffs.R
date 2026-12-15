suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
  library(stringr)
  library(tidyr)
})

# =========================================================
# Core helpers
# =========================================================

score_pair <- function(a, b) {
  keep <- !(a == "-" & b == "-")
  bp_compared <- sum(keep)
  
  if (bp_compared == 0) {
    return(c(bp_compared = NA_integer_, bp_diff = NA_integer_))
  }
  
  bp_diff <- sum(a[keep] != b[keep])
  
  c(bp_compared = bp_compared, bp_diff = bp_diff)
}

read_alignment_matrix <- function(in_fa) {
  aln <- Biostrings::readDNAStringSet(in_fa)
  mat <- as.matrix(aln)
  list(mat = mat, ids = rownames(mat))
}

format_match_table <- function(df, query_col, match_col) {
  df |>
    dplyr::transmute(
      locus,
      query = .data[[query_col]],
      match = .data[[match_col]],
      bp = paste0(bp_diff, ";", bp_compared)
    )
}

# =========================================================
# Header parsing
# =========================================================

parse_hap_header <- function(x) {
  parts <- stringr::str_split(x, "\\|", simplify = TRUE)
  
  coords <- if (ncol(parts) >= 5) parts[, 5] else NA_character_
  coords <- stringr::str_remove(coords, "^SUPER_")
  coord_match <- stringr::str_match(coords, "^(.*)_([0-9]+)_([0-9]+)_([+-])$")
  
  tibble::tibble(
    seq_name = x,
    hap = if (ncol(parts) >= 1) parts[, 1] else NA_character_,
    gene_id = if (ncol(parts) >= 3) parts[, 3] else NA_character_,
    chr = coord_match[, 2],
    start = suppressWarnings(as.integer(coord_match[, 3])),
    end = suppressWarnings(as.integer(coord_match[, 4])),
    strand = coord_match[, 5]
  ) |>
    dplyr::filter(hap %in% c("hap1", "hap2"))
}

# =========================================================
# hap vs GenBank
# =========================================================

best_query_to_target_matches <- function(in_fa, locus_name) {
  aln <- read_alignment_matrix(in_fa)
  mat <- aln$mat
  ids <- aln$ids
  
  parts <- stringr::str_split(ids, "\\|", simplify = TRUE)
  seq_type <- if (ncol(parts) >= 1) parts[, 1] else rep(NA_character_, length(ids))
  
  query_idx <- which(stringr::str_detect(seq_type, stringr::regex("^hap[12]$", ignore_case = TRUE)))
  target_idx <- which(stringr::str_detect(ids, "^(MF|MN)[0-9]+"))
  
  if (length(query_idx) == 0) stop("No hap1/hap2 query sequences found.")
  if (length(target_idx) == 0) stop("No GenBank target sequences found.")
  
  lapply(query_idx, function(i) {
    a <- mat[i, ]
    
    lapply(target_idx, function(j) {
      s <- score_pair(a, mat[j, ])
      
      tibble::tibble(
        query_seq = ids[i],
        match_seq = ids[j],
        bp_compared = as.integer(s["bp_compared"]),
        bp_diff = as.integer(s["bp_diff"])
      )
    }) |>
      dplyr::bind_rows() |>
      dplyr::filter(!is.na(bp_diff), !is.na(bp_compared)) |>
      dplyr::arrange(bp_diff, dplyr::desc(bp_compared)) |>
      dplyr::slice(1)
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(locus = locus_name, .before = 1)
}

# =========================================================
# hap vs hap
# =========================================================

pairwise_hap_table <- function(in_fa) {
  aln <- read_alignment_matrix(in_fa)
  mat <- aln$mat
  ids <- aln$ids
  
  meta <- parse_hap_header(ids)
  keep_idx <- match(meta$seq_name, ids)
  
  mat <- mat[keep_idx, , drop = FALSE]
  ids <- rownames(mat)
  n <- nrow(mat)
  
  pair_idx <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  
  pairs <- lapply(seq_len(nrow(pair_idx)), function(k) {
    i <- pair_idx[k, 1]
    j <- pair_idx[k, 2]
    s <- score_pair(mat[i, ], mat[j, ])
    
    tibble::tibble(
      seq1 = ids[i],
      seq2 = ids[j],
      bp_compared = as.integer(s["bp_compared"]),
      bp_diff = as.integer(s["bp_diff"])
    )
  }) |>
    dplyr::bind_rows()
  
  pairs |>
    dplyr::left_join(meta, by = c("seq1" = "seq_name")) |>
    dplyr::left_join(meta, by = c("seq2" = "seq_name"), suffix = c("_1", "_2"))
}

make_directed_pairs <- function(pair_df) {
  dplyr::bind_rows(
    pair_df |>
      dplyr::transmute(
        query_seq = seq1,
        query_hap = hap_1,
        query_gene_id = gene_id_1,
        query_chr = chr_1,
        query_start = start_1,
        query_end = end_1,
        query_strand = strand_1,
        match_seq = seq2,
        match_hap = hap_2,
        match_gene_id = gene_id_2,
        match_chr = chr_2,
        match_start = start_2,
        match_end = end_2,
        match_strand = strand_2,
        bp_compared,
        bp_diff
      ),
    pair_df |>
      dplyr::transmute(
        query_seq = seq2,
        query_hap = hap_2,
        query_gene_id = gene_id_2,
        query_chr = chr_2,
        query_start = start_2,
        query_end = end_2,
        query_strand = strand_2,
        match_seq = seq1,
        match_hap = hap_1,
        match_gene_id = gene_id_1,
        match_chr = chr_1,
        match_start = start_1,
        match_end = end_1,
        match_strand = strand_1,
        bp_compared,
        bp_diff
      )
  )
}

best_hap_matches <- function(pair_df, mode = c("within", "between")) {
  mode <- match.arg(mode)
  
  directed <- make_directed_pairs(pair_df) |>
    dplyr::filter(!is.na(bp_diff), !is.na(bp_compared))
  
  directed <- if (mode == "within") {
    directed |> dplyr::filter(query_hap == match_hap)
  } else {
    directed |> dplyr::filter(query_hap != match_hap)
  }
  
  directed |>
    dplyr::group_by(query_seq) |>
    dplyr::filter(bp_diff == min(bp_diff)) |>
    dplyr::filter(bp_compared == max(bp_compared)) |>
    dplyr::ungroup() |>
    dplyr::arrange(
      query_hap, query_gene_id, query_chr, query_start,
      bp_diff, dplyr::desc(bp_compared),
      match_hap, match_gene_id, match_chr, match_start
    )
}

run_hap_match_analysis <- function(in_fa, locus_name) {
  pair_df <- pairwise_hap_table(in_fa)
  
  list(
    hap_within_best_matches = best_hap_matches(pair_df, "within") |>
      dplyr::mutate(locus = locus_name, .before = 1),
    hap_between_best_matches = best_hap_matches(pair_df, "between") |>
      dplyr::mutate(locus = locus_name, .before = 1)
  )
}

# =========================================================
# Run analyses
# =========================================================

mhci_query_to_genbank <- best_query_to_target_matches(
  "sequence_comparisons/msa/MHCI_e3_nucleotide_extracts_aligned.fas",
  "MHCI"
)

mhcii_query_to_genbank <- best_query_to_target_matches(
  "sequence_comparisons/msa/MHCIIB_e2_nucleotide_extracts_aligned.fas",
  "MHCII"
)

query_to_genbank_best_matches <- dplyr::bind_rows(
  mhci_query_to_genbank,
  mhcii_query_to_genbank
) |>
  tidyr::separate(query_seq, into = c("hap", NA, "gene_id", NA, NA), sep = "\\|")

mhci_hap_matches <- run_hap_match_analysis(
  "sequence_comparisons/msa/MHCI_e3_nucleotide_extracts_aligned.fas",
  "MHCI"
)

mhcii_hap_matches <- run_hap_match_analysis(
  "sequence_comparisons/msa/MHCIIB_e2_nucleotide_extracts_aligned.fas",
  "MHCII"
)

hap_between_best_matches <- dplyr::bind_rows(
  mhci_hap_matches$hap_between_best_matches,
  mhcii_hap_matches$hap_between_best_matches
)

hap_within_best_matches <- dplyr::bind_rows(
  mhci_hap_matches$hap_within_best_matches,
  mhcii_hap_matches$hap_within_best_matches
)

# =========================================================
# Final output tables
# =========================================================

genbank_best_match_table <- query_to_genbank_best_matches |>
  dplyr::mutate(query = paste0(hap, "|", gene_id)) |>
  format_match_table(query_col = "query", match_col = "match_seq")

hap_between_best_match_table <- hap_between_best_matches |>
  dplyr::mutate(
    query = paste0(query_hap, "|", query_gene_id),
    match = paste0(match_hap, "|", match_gene_id)
  ) |>
  format_match_table(query_col = "query", match_col = "match")

hap_within_best_match_table <- hap_within_best_matches |>
  dplyr::mutate(
    query = paste0(query_hap, "|", query_gene_id),
    match = paste0(match_hap, "|", match_gene_id)
  ) |>
  format_match_table(query_col = "query", match_col = "match")

# Optional writes
readr::write_tsv(genbank_best_match_table, "sequence_comparisons/msa/genbank_best_match_table.tsv")
readr::write_tsv(hap_between_best_match_table, "sequence_comparisons/msa/hap_between_best_match_table.tsv")
readr::write_tsv(hap_within_best_match_table, "sequence_comparisons/msa/hap_within_best_match_table.tsv")