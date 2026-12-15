suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(data.table)
  library(tidyr)
  library(purrr)
  library(zoo)
  library(patchwork)
  library(Biostrings)
  library(rtracklayer)
  library(ggrepel)
  library(stringr)
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
  library(tibble)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

## ============================
## 1. Parameters
## ============================

chrom            <- "SUPER_35"
chrom_short      <- sub("^SUPER_", "", chrom)

plot_data_mode <- tolower(Sys.getenv("MHC_PLOT_DATA", "compact"))
if (!plot_data_mode %in% c("compact", "full")) {
  stop("MHC_PLOT_DATA must be 'compact' or 'full'")
}

if (plot_data_mode == "compact") {
  hap1_fasta_path <- "final_data/bLusSve1.1.hap1.SUPER_35.fa"
  hap2_fasta_path <- "final_data/bLusSve1.1.hap2.SUPER_35.fa"
  hap1_fai_path <- paste0(hap1_fasta_path, ".fai")
  hap2_fai_path <- paste0(hap2_fasta_path, ".fai")
  paf_path <- "final_data/bLusSve1.1.hap1_to_bLusSve1.1.hap2.SUPER_35.paf"
  coverage_hifi_path <- "final_data/coverage.SUPER_35.bedgraph"
  coverage_ont_path <- "final_data/coverage_ont.SUPER_35.bedgraph"
} else {
  hap1_fasta_path <- "final_data/bLusSve1.1.hap1.fa"
  hap2_fasta_path <- "final_data/bLusSve1.1.hap2.fa"
  hap1_fai_path <- paste0(hap1_fasta_path, ".fai")
  hap2_fai_path <- paste0(hap2_fasta_path, ".fai")
  paf_path <- "final_data/bLusSve1.1.hap1_to_bLusSve1.1.hap2.paf"
  coverage_hifi_path <- "final_data/coverage.bedgraph"
  coverage_ont_path <- "final_data/coverage_ont.bedgraph"
}

bin_size         <- 50
smooth_window_bp <- 50000
downsample_step  <- 50
min_N_run        <- 50

pfam_hap1 <- "final_data/new_hap1_pfam_sel.gff3"
pfam_hap2 <- "final_data/new_hap2_pfam_sel.gff3"

keep_domains <- c("MHC_II_alpha", "MHC_II_beta", "MHC_I", "C1-set")

geneset_values <- c(
  MHCIIB_C1set = "#0e8d9e",
  MHCIIA_C1set = "#c24c4c",
  MHCI_C1set   = "#6f60a6",
  MHCI_only    = "#6f60a650",
  MHCIIB_only  = "#0e8d9e50",
  C1set_only   = "#99979350",
  flanking     = "#545048"
)

domain_colors <- c(
  MHC_II_alpha = "#c24c4c",
  MHC_II_beta  = "#0e8d9e",
  MHC_I        = "#6f60a6",
  `C1-set`     = "#99979350"
)

make_locus_palette <- function(base_col, light_col = "grey95", n = 11) {
  grDevices::colorRampPalette(c(base_col, light_col))(n)
}

mhci_palette   <- make_locus_palette("#6f60a6", "grey95", 11)
mhciib_palette <- make_locus_palette("#0e8d9e", "grey95", 11)

## ============================
## 2. Generic helpers
## ============================

read_fai_len <- function(path, chrom) {
  read_tsv(
    path,
    col_names = c("chrom", "length", "off", "lb", "lw"),
    col_types = "ciiii",
    show_col_types = FALSE
  ) %>%
    filter(chrom == !!chrom) %>%
    select(chrom, length)
}

read_genes_tbl <- function(path, hap, chrom) {
  gff <- import(path)
  genes <- gff[gff$type == "gene" & seqnames(gff) == chrom]
  
  tibble(
    hap            = hap,
    gene_id        = as.character(genes$ID),
    gene_name      = as.character(genes$Name),
    chr            = as.character(seqnames(genes)),
    start          = start(genes),
    end            = end(genes),
    strand         = as.character(strand(genes)),
    gene_class     = if ("gene_class" %in% names(mcols(genes))) as.character(genes$gene_class) else NA_character_,
    pfam_hmm_score = if ("pfam_hmm_score" %in% names(mcols(genes))) as.character(genes$pfam_hmm_score) else NA_character_,
    pfam_hmm_start = if ("pfam_hmm_start" %in% names(mcols(genes))) as.character(genes$pfam_hmm_start) else NA_character_,
    pfam_hmm_end   = if ("pfam_hmm_end"   %in% names(mcols(genes))) as.character(genes$pfam_hmm_end)   else NA_character_,
    pfam_fraction  = if ("pfam_fraction"  %in% names(mcols(genes))) as.character(genes$pfam_fraction)  else NA_character_
  )
}

read_gene_gr <- function(path, chrom) {
  gff <- import(path)
  gff[gff$type == "gene" & seqnames(gff) == chrom]
}

read_cov_track <- function(path, hap_prefix, chrom) {
  read_tsv(
    path,
    col_names = c("chrom", "start", "end", "value"),
    col_types = "ciid",
    show_col_types = FALSE
  ) %>%
    filter(startsWith(chrom, hap_prefix)) %>%
    mutate(chrom = sub(paste0("^", hap_prefix), "", chrom)) %>%
    filter(chrom == !!chrom)
}

# expand_to_bins <- function(df, bin_size = 50) {
#   df %>%
#     mutate(
#       bin_start = map2(
#         start, end,
#         ~ if (.y > .x) seq(.x, .y - 1L, by = bin_size) else integer(0L)
#       )
#     ) %>%
#     unnest(bin_start) %>%
#     transmute(
#       chrom,
#       start = bin_start,
#       end   = bin_start + bin_size,
#       score = value
#     )
# }

expand_to_bins <- function(df, bin_size = 50) {
  df %>%
    mutate(
      bin_start = map2(start, end, function(start_i, end_i) {
        if (end_i > start_i) {
          seq(start_i, end_i - 1L, by = bin_size)
        } else {
          integer(0L)
        }
      })
    ) %>%
    unnest(bin_start) %>%
    transmute(
      chrom,
      start = bin_start,
      end = bin_start + bin_size,
      score = value
    )
}

smooth_cov <- function(df, window_bp = 50000, bin = 50) {
  df %>%
    mutate(mid = (start + end) / 2) %>%
    arrange(mid) %>%
    mutate(
      score_smooth = zoo::rollapply(
        score,
        width   = max(1, window_bp / bin),
        FUN     = mean,
        fill    = NA,
        align   = "center",
        partial = TRUE
      )
    )
}

downsample <- function(df, step = 50) {
  df %>% filter((row_number() %% step) == 1)
}

smooth_cov_track <- function(df, dataset, bin_size, smooth_window_bp, downsample_step) {
  df %>%
    expand_to_bins(bin_size) %>%
    smooth_cov(window_bp = smooth_window_bp, bin = bin_size) %>%
    downsample(step = downsample_step) %>%
    mutate(dataset = dataset)
}

find_N_runs <- function(dna_string, min_run = 1) {
  s <- as.character(dna_string)
  chars <- strsplit(s, "")[[1]]
  r <- rle(chars)
  
  ends   <- cumsum(r$lengths)
  starts <- c(1, head(ends, -1) + 1)
  
  idx <- which(r$values %in% c("N", "n") & r$lengths >= min_run)
  if (length(idx) == 0) {
    return(tibble(start = integer(0), end = integer(0)))
  }
  
  tibble(
    start = starts[idx] - 1,
    end   = ends[idx]
  )
}

read_hits <- function(path, hap_label) {
  if (!file.exists(path)) stop("PFAM file not found: ", path)
  
  read_tsv(
    path,
    comment = "#",
    col_names = c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"),
    col_types = cols(
      seqid      = col_character(),
      source     = col_character(),
      type       = col_character(),
      start      = col_integer(),
      end        = col_integer(),
      score      = col_character(),
      strand     = col_character(),
      phase      = col_character(),
      attributes = col_character()
    ),
    show_col_types = FALSE,
    progress = FALSE
  ) %>%
    distinct() %>%
    mutate(
      hap     = hap_label,
      domain  = str_match(attributes %||% "", "(?:^|;)Name=([^;]+)")[, 2],
      e_value = str_match(attributes %||% "", "(?:^|;)e_value=([^;]+)")[, 2],
      e_value = suppressWarnings(as.numeric(e_value)),
      score   = suppressWarnings(-log10(e_value))
    ) %>%
    filter(
      !is.na(start), !is.na(end),
      end >= start,
      !is.na(score), is.finite(score),
      !is.na(domain), domain != ""
    )
}

annotate_with_gene_gr <- function(hits_df, genes_gr) {
  genes_gr <- genes_gr[genes_gr$type == "gene"]
  
  out0 <- hits_df %>%
    mutate(
      gene_id     = NA_character_,
      gene_name   = NA_character_,
      gene_start  = NA_integer_,
      gene_end    = NA_integer_,
      gene_strand = NA_character_,
      rel_start   = NA_integer_,
      rel_end     = NA_integer_
    )
  
  if (nrow(hits_df) == 0 || length(genes_gr) == 0) return(out0)
  
  hits_gr <- GRanges(
    seqnames = hits_df$seqid,
    ranges   = IRanges(start = hits_df$start, end = hits_df$end),
    strand   = "*"
  )
  
  ov <- findOverlaps(hits_gr, genes_gr, ignore.strand = TRUE)
  if (length(ov) == 0) return(out0)
  
  q <- queryHits(ov)
  s <- subjectHits(ov)
  
  ov_w <- width(pintersect(hits_gr[q], genes_gr[s], ignore.strand = TRUE))
  best <- tapply(seq_along(q), q, function(ix) ix[which.max(ov_w[ix])])
  
  qbest <- as.integer(names(best))
  sbest <- s[unlist(best)]
  
  out <- out0
  out$gene_id[qbest] <- as.character(mcols(genes_gr)$ID[sbest])
  
  if ("Name" %in% names(mcols(genes_gr))) {
    out$gene_name[qbest] <- as.character(mcols(genes_gr)$Name[sbest])
  }
  
  out$gene_start[qbest]  <- start(genes_gr)[sbest]
  out$gene_end[qbest]    <- end(genes_gr)[sbest]
  out$gene_strand[qbest] <- as.character(strand(genes_gr)[sbest])
  
  out %>%
    mutate(
      rel_start = if_else(
        gene_strand == "-",
        gene_end - end + 1L,
        start - gene_start + 1L
      ),
      rel_end = if_else(
        gene_strand == "-",
        gene_end - start + 1L,
        end - gene_start + 1L
      )
    ) %>%
    filter(
      !is.na(gene_id),
      !is.na(rel_start), !is.na(rel_end)
    )
}

build_hits_tbl <- function(chrom, pfam_hap1, pfam_hap2, genes_h1, genes_h2, keep_domains = NULL) {
  hits_tbl <- bind_rows(
    read_hits(pfam_hap1, "hap1") %>%
      filter(seqid == chrom) %>%
      annotate_with_gene_gr(genes_h1),
    read_hits(pfam_hap2, "hap2") %>%
      filter(seqid == chrom) %>%
      annotate_with_gene_gr(genes_h2)
  )
  
  if (!is.null(keep_domains)) {
    hits_tbl <- hits_tbl %>% filter(domain %in% keep_domains)
  }
  
  hits_tbl %>%
    select(
      hap, seqid, start, end, domain, score,
      gene_id, gene_name, gene_start, gene_end, gene_strand,
      rel_start, rel_end
    )
}

map_hits_to_layout <- function(hits_tbl, gene_layout, y_fun = NULL) {
  out <- hits_tbl %>%
    inner_join(
      gene_layout %>% select(hap, gene_id, x0, x1, strand),
      by = c("hap", "gene_id")
    ) %>%
    mutate(
      gene_len_bp = pmax(1L, gene_end - gene_start + 1L),
      rel0 = pmin(rel_start, rel_end),
      rel1 = pmax(rel_start, rel_end),
      f0 = pmax(0, pmin(1, (rel0 - 1) / gene_len_bp)),
      f1 = pmax(0, pmin(1, (rel1 - 1) / gene_len_bp)),
      hit_x0 = if_else(strand == "+", x0 + f0 * (x1 - x0), x1 - f1 * (x1 - x0)),
      hit_x1 = if_else(strand == "+", x0 + f1 * (x1 - x0), x1 - f0 * (x1 - x0)),
      x_mid  = (hit_x0 + hit_x1) / 2
    ) %>%
    filter(is.finite(x_mid), is.finite(score))
  
  if (!is.null(y_fun)) {
    out <- out %>% mutate(y = y_fun(hap))
  }
  
  out
}

## ============================
## 3. FASTA header parsing + matching
## ============================

parse_header <- function(x) {
  parts <- str_split(x, "\\|", simplify = TRUE)
  
  coords <- if (ncol(parts) >= 5) parts[, 5] else NA_character_
  coords <- str_remove(coords, "^SUPER_")
  coord_match <- str_match(coords, "^(.*)_([0-9]+)_([0-9]+)_([+-])$")
  
  tibble(
    seq_name = x,
    hap      = if (ncol(parts) >= 1) parts[, 1] else NA_character_,
    gene_id  = if (ncol(parts) >= 3) parts[, 3] else NA_character_,
    chr      = coord_match[, 2],
    start    = suppressWarnings(as.integer(coord_match[, 3])),
    end      = suppressWarnings(as.integer(coord_match[, 4])),
    strand   = coord_match[, 5]
  ) %>%
    filter(hap %in% c("hap1", "hap2"))
}

pairwise_difference_table <- function(in_fa) {
  aln <- readDNAStringSet(in_fa)
  mat <- as.matrix(aln)
  ids <- rownames(mat)
  
  meta <- parse_header(ids)
  keep_idx <- match(meta$seq_name, ids)
  
  mat <- mat[keep_idx, , drop = FALSE]
  ids <- rownames(mat)
  n <- nrow(mat)
  
  pair_idx <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  
  pair_list <- vector("list", nrow(pair_idx))
  for (k in seq_len(nrow(pair_idx))) {
    i <- pair_idx[k, 1]
    j <- pair_idx[k, 2]
    
    a <- mat[i, ]
    b <- mat[j, ]
    
    keep <- !(a == "-" & b == "-")
    compared <- sum(keep)
    
    pair_list[[k]] <- tibble(
      seq1 = ids[i],
      seq2 = ids[j],
      positions_dissimilar = if (compared == 0) NA_integer_ else sum(a[keep] != b[keep])
    )
  }
  
  pairs <- bind_rows(pair_list)
  
  meta1 <- meta %>%
    rename(
      seq1      = seq_name,
      hap_1     = hap,
      gene_id_1 = gene_id,
      chr_1     = chr,
      start_1   = start,
      end_1     = end,
      strand_1  = strand
    )
  
  meta2 <- meta %>%
    rename(
      seq2      = seq_name,
      hap_2     = hap,
      gene_id_2 = gene_id,
      chr_2     = chr,
      start_2   = start,
      end_2     = end,
      strand_2  = strand
    )
  
  pairs %>%
    left_join(meta1, by = "seq1") %>%
    left_join(meta2, by = "seq2")
}

get_best_matches <- function(pair_df, mode = c("within", "between")) {
  mode <- match.arg(mode)
  
  directed_pairs <- bind_rows(
    pair_df %>%
      transmute(
        query_seq    = seq1,
        query_hap    = hap_1,
        query_gene_id = gene_id_1,
        query_chr    = chr_1,
        query_start  = start_1,
        query_end    = end_1,
        query_strand = strand_1,
        match_seq    = seq2,
        match_hap    = hap_2,
        match_gene_id = gene_id_2,
        match_chr    = chr_2,
        match_start  = start_2,
        match_end    = end_2,
        match_strand = strand_2,
        positions_dissimilar
      ),
    pair_df %>%
      transmute(
        query_seq    = seq2,
        query_hap    = hap_2,
        query_gene_id = gene_id_2,
        query_chr    = chr_2,
        query_start  = start_2,
        query_end    = end_2,
        query_strand = strand_2,
        match_seq    = seq1,
        match_hap    = hap_1,
        match_gene_id = gene_id_1,
        match_chr    = chr_1,
        match_start  = start_1,
        match_end    = end_1,
        match_strand = strand_1,
        positions_dissimilar
      )
  )
  
  filtered <- if (mode == "within") {
    directed_pairs %>% filter(query_hap == match_hap)
  } else {
    directed_pairs %>% filter(query_hap != match_hap)
  }
  
  filtered %>%
    filter(!is.na(positions_dissimilar)) %>%
    group_by(query_seq) %>%
    filter(positions_dissimilar == min(positions_dissimilar)) %>%
    ungroup() %>%
    arrange(
      query_hap, query_gene_id, query_chr, query_start,
      positions_dissimilar, match_hap, match_gene_id, match_chr, match_start
    )
}

run_best_match_analysis <- function(in_fa, locus_name = NULL) {
  pair_df <- pairwise_difference_table(in_fa)
  
  within_best  <- get_best_matches(pair_df, mode = "within")
  between_best <- get_best_matches(pair_df, mode = "between")
  
  if (!is.null(locus_name)) {
    within_best  <- within_best  %>% mutate(analysis_locus = locus_name, .before = 1)
    between_best <- between_best %>% mutate(analysis_locus = locus_name, .before = 1)
  }
  
  list(
    within_best  = within_best,
    between_best = between_best
  )
}

## ============================
## 4. Gene arrow plotting
## ============================

plot_gene_arrows <- function(
    genes_df,
    chr,
    mode = c("facet", "stacked"),
    haps = c("hap1", "hap2"),
    gene_unit = 0.5,
    bp_per_gene_unit = 800000,
    spacer_min = 0.08,
    alpha = 0.2,
    gene_min = 0.7,
    gene_max = 1.2,
    height = NULL,
    head_frac = 0.30,
    head_min = NULL,
    head_max = NULL,
    fill_values = geneset_values,
    return_layout = FALSE
) {
  mode <- match.arg(mode)
  
  if (is.null(height))   height   <- if (mode == "facet") 0.40 else 0.22
  if (is.null(head_min)) head_min <- if (mode == "facet") 0.20 else 0.12
  if (is.null(head_max)) head_max <- if (mode == "facet") 0.80 else 0.35
  
  stopifnot(all(c("hap", "chr", "start", "end", "strand", "gene_id", "class") %in% names(genes_df)))
  
  make_layout <- function(df) {
    ref_len <- median(pmax(1L, df$end - df$start), na.rm = TRUE)
    
    df %>%
      arrange(start) %>%
      mutate(
        len_bp      = pmax(1L, end - start),
        prev_end    = lag(end),
        gap_bp      = if_else(row_number() == 1L, 0L, pmax(0L, start - prev_end)),
        spacer_w    = pmax(spacer_min, gap_bp / bp_per_gene_unit),
        size_factor = pmin(gene_max, pmax(gene_min, (len_bp / ref_len) ^ alpha)),
        gene_w      = gene_unit * size_factor,
        inc         = if_else(row_number() == 1L, 0, gene_w + spacer_w),
        x0          = 1 + cumsum(inc),
        x1          = x0 + gene_w,
        x_mid       = (x0 + x1) / 2
      )
  }
  
  laid_out <- genes_df %>%
    filter(chr == !!chr, hap %in% haps) %>%
    mutate(hap = factor(hap, levels = c("hap1", "hap2"))) %>%
    group_by(hap) %>%
    group_modify(~ make_layout(.x)) %>%
    ungroup() %>%
    mutate(
      y_mid = case_when(
        mode == "stacked" & hap == "hap1" ~ 1,
        mode == "stacked" & hap == "hap2" ~ 2,
        mode == "facet"                   ~ 1
      )
    )
  
  row_to_poly <- function(g) {
    gene_w_local <- g$x1 - g$x0
    head_w <- pmin(head_max, pmax(head_min, gene_w_local * head_frac))
    
    y0 <- g$y_mid - height / 2
    y1 <- g$y_mid + height / 2
    
    if (g$strand == "+") {
      tibble(
        hap = g$hap,
        gene_id = g$gene_id,
        class = g$class,
        x = c(g$x0, g$x1 - head_w, g$x1 - head_w, g$x1, g$x1 - head_w, g$x1 - head_w, g$x0),
        y = c(y0,   y0,           y0,           g$y_mid, y1,           y1,           y1)
      )
    } else {
      tibble(
        hap = g$hap,
        gene_id = g$gene_id,
        class = g$class,
        x = c(g$x1, g$x0 + head_w, g$x0 + head_w, g$x0, g$x0 + head_w, g$x0 + head_w, g$x1),
        y = c(y0,   y0,            y0,            g$y_mid, y1,            y1,            y1)
      )
    }
  }
  
  polys <- bind_rows(lapply(seq_len(nrow(laid_out)), function(i) {
    row_to_poly(laid_out[i, , drop = FALSE])
  }))
  
  labels_df <- laid_out %>%
    mutate(
      label = if_else(!is.na(gene_name) & gene_name != "", paste0(gene_name, " | ", gene_id), gene_id),
      y_lab = case_when(
        mode == "facet"   & hap == "hap2" ~ 1 + height / 2 + 0.12,
        mode == "facet"   & hap == "hap1" ~ 1 - height / 2 - 0.12,
        mode == "stacked" & hap == "hap2" ~ 2 + height / 2 + 0.06,
        mode == "stacked" & hap == "hap1" ~ 1 - height / 2 - 0.06
      ),
      hjust_val = case_when(
        mode == "facet"   ~ 0,
        mode == "stacked" & hap == "hap2" ~ 0,
        mode == "stacked" & hap == "hap1" ~ 1
      )
    ) %>%
    select(hap, gene_id, label, x_mid, y_lab, hjust_val)
  
  p <- ggplot() +
    geom_polygon(
      data = polys,
      aes(x = x, y = y, group = interaction(hap, gene_id), fill = class),
      colour = "#403d3750",
      linewidth = 0.2
    ) +
    scale_fill_manual(values = fill_values) +
    geom_text(
      data = labels_df,
      aes(x = x_mid, y = y_lab, label = label, hjust = hjust_val),
      angle = 90,
      size = if (mode == "facet") 1 else 1.8,
      inherit.aes = FALSE
    ) +
    labs(x = NULL, y = NULL, fill = NULL) +
    theme_minimal() +
    theme(
      plot.margin = margin(10, 10, 10, 10),
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  if (mode == "facet") {
    p <- p +
      coord_cartesian(
        xlim = c(1, max(laid_out$x1, na.rm = TRUE)),
        ylim = c(1 - height / 2 - 0.35, 1 + height / 2 + 0.35),
        expand = FALSE,
        clip = "off"
      ) +
      facet_grid(rows = vars(hap), scales = "fixed") +
      theme(
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text.y = element_text(hjust = 0)
      )
  } else {
    p <- p +
      coord_cartesian(
        xlim = c(1, max(laid_out$x1, na.rm = TRUE) + 0.1),
        ylim = c(0.65, 2.35),
        expand = FALSE,
        clip = "off"
      ) +
      scale_y_continuous(
        breaks = c(1, 2),
        labels = c("hap1", "hap2")
      )
  }
  
  if (return_layout) {
    list(
      plot = p,
      layout = laid_out %>% select(hap, chr, gene_id, start, end, strand, class, x0, x1, x_mid),
      polys = polys,
      labels = labels_df
    )
  } else {
    p
  }
}

## ============================
## 5. FAI and chromosome extents
## ============================

fai1 <- read_fai_len(hap1_fai_path, chrom)
fai2 <- read_fai_len(hap2_fai_path, chrom)

if (nrow(fai1) == 0) stop("Chrom ", chrom, " not found in hap1 .fai")
if (nrow(fai2) == 0) stop("Chrom ", chrom, " not found in hap2 .fai")

chr_len1 <- fai1$length[1]
chr_len2 <- fai2$length[1]
max_len  <- max(chr_len1, chr_len2, na.rm = TRUE)
pad      <- max_len * 0.01
x_limits <- c(-pad, max_len + pad)

chroms_df <- bind_rows(
  fai1 %>% mutate(hap = "hap1", y = -0.5, x_start = 0, x_end = length),
  fai2 %>% mutate(hap = "hap2", y =  0.5, x_start = 0, x_end = length)
)

## ============================
## 6. PAF ribbons
## ============================

paf <- fread(
  paf_path,
  header = FALSE,
  fill   = TRUE,
  select = 1:12
) %>%
  as_tibble()

names(paf) <- c(
  "q_name", "q_len", "q_start", "q_end", "strand",
  "t_name", "t_len", "t_start", "t_end",
  "n_match", "aln_len", "mapq"
)

paf <- paf %>%
  filter(q_name == chrom, t_name == chrom) %>%
  mutate(
    t_plot_start = ifelse(strand == "+", t_start, t_end),
    t_plot_end   = ifelse(strand == "+", t_end,   t_start),
    block_id     = row_number()
  )

ribbons <- bind_rows(
  paf %>% transmute(block_id, x = q_start,      y = -0.5, corner = 1),
  paf %>% transmute(block_id, x = q_end,        y = -0.5, corner = 2),
  paf %>% transmute(block_id, x = t_plot_end,   y =  0.5, corner = 3),
  paf %>% transmute(block_id, x = t_plot_start, y =  0.5, corner = 4)
) %>%
  arrange(block_id, corner)

## ============================
## 7. Gene models
## ============================

genes_df <- bind_rows(
  read_genes_tbl("final_data/hap1_overlap_genes.gff3", "hap1", chrom),
  read_genes_tbl("final_data/hap2_overlap_genes.gff3", "hap2", chrom)
) %>%
  mutate(
    mid   = (start + end) / 2,
    class = coalesce(gene_class, sub("_[0-9]+$", "", gene_id))
  )

genes_plot <- genes_df %>%
  mutate(y_base = ifelse(hap == "hap1", -0.5, 0.5)) %>%
  arrange(hap, mid) %>%
  group_by(hap, strand) %>%
  mutate(
    band   = (row_number() - 1) %% 3,
    offset = (band + 1) * 0.03,
    y_pos  = ifelse(strand == "+", y_base + offset, y_base - offset)
  ) %>%
  ungroup()

genes_h1 <- read_gene_gr("final_data/hap1_overlap_genes.gff3", chrom)
genes_h2 <- read_gene_gr("final_data/hap2_overlap_genes.gff3", chrom)

## ============================
## 8. Coverage
## ============================

cov_sources <- tribble(
  ~path,                            ~dataset, ~hap_prefix, ~hap,
  coverage_ont_path,  "ONT",  "H1_",       "hap1",
  coverage_hifi_path, "HiFi", "H1_",       "hap1",
  coverage_ont_path,  "ONT",  "H2_",       "hap2",
  coverage_hifi_path, "HiFi", "H2_",       "hap2"
)

cov_smooth_all <- pmap_dfr(
  cov_sources,
  function(path, dataset, hap_prefix, hap) {
    read_cov_track(path, hap_prefix, chrom) %>%
      smooth_cov_track(
        dataset = dataset,
        bin_size = bin_size,
        smooth_window_bp = smooth_window_bp,
        downsample_step = downsample_step
      ) %>%
      mutate(hap = hap)
  }
)

hap1_cov_smooth <- cov_smooth_all %>% filter(hap == "hap1")
hap2_cov_smooth <- cov_smooth_all %>% filter(hap == "hap2")

## ============================
## 9. Gaps
## ============================

hap1_fa <- readDNAStringSet(hap1_fasta_path)
hap2_fa <- readDNAStringSet(hap2_fasta_path)

if (!(chrom %in% names(hap1_fa))) stop("Chrom ", chrom, " not found in hap1 fasta")
if (!(chrom %in% names(hap2_fa))) stop("Chrom ", chrom, " not found in hap2 fasta")

gaps_all <- bind_rows(
  find_N_runs(hap1_fa[[chrom]], min_run = min_N_run) %>% mutate(hap = "hap1", y = -0.5),
  find_N_runs(hap2_fa[[chrom]], min_run = min_N_run) %>% mutate(hap = "hap2", y =  0.5)
)

gap_indicator_width <- max_len * 0.002

gaps_all_ind <- gaps_all %>%
  mutate(
    mid  = (start + end) / 2,
    xmin = mid - gap_indicator_width / 2,
    xmax = mid + gap_indicator_width / 2
  )

## ============================
## 10. Plot p1
## ============================

p_chr <- ggplot() +
  geom_polygon(
    data  = ribbons,
    aes(x = x, y = y, group = block_id),
    fill  = "#9eada9",
    color = "#9eada9",
    linewidth = 0.2,
    alpha = 0.2
  ) +
  geom_segment(
    data = chroms_df,
    aes(x = x_start, xend = x_end, y = y, yend = y),
    linewidth = 4,
    lineend   = "round",
    colour    = "grey30"
  ) +
  geom_rect(
    data = gaps_all_ind,
    aes(xmin = xmin, xmax = xmax, ymin = y - 0.01, ymax = y + 0.01),
    fill   = "white",
    colour = NA
  ) +
  geom_point(
    data = genes_plot,
    aes(x = mid, y = y_pos, colour = class),
    size = 1.6
  ) +
  scale_colour_manual(values = geneset_values) +
  scale_y_continuous(
    breaks = c(0.5, -0.5),
    labels = c("hap2", "hap1"),
    limits = c(-1, 1),
    name   = NULL
  ) +
  scale_x_continuous(limits = x_limits, expand = c(0, 0)) +
  theme_minimal() +
  theme(
    panel.grid   = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y  = element_text(size = 10),
    axis.ticks.y = element_blank()
  )

make_cov_plot <- function(df, title, x_lab = NULL) {
  ggplot(df) +
    geom_line(
      aes(x = mid, y = score_smooth, linetype = dataset),
      colour = "black",
      linewidth = 0.4
    ) +
    scale_linetype_manual(values = c(HiFi = "dashed", ONT = "solid")) +
    scale_x_continuous(limits = x_limits, expand = c(0, 0)) +
    theme_bw() +
    labs(
      title    = title,
      y        = "coverage",
      x        = x_lab,
      linetype = NULL
    ) +
    theme(panel.grid = element_blank())
}

p_cov_h2 <- make_cov_plot(hap2_cov_smooth, "h2-coverage")
p_cov_h1 <- make_cov_plot(hap1_cov_smooth, "h1-coverage", "genomic position")

p1 <- p_cov_h2 / p_chr / p_cov_h1 +
  plot_layout(heights = c(0.5, 2, 0.5))

p1

ggsave(
  p1,
  filename = "manuscript_plots/figure3_synteny_and_coverage_SUPER_35.pdf",
  height = 8,
  width = 15
)

## ============================
## 11. Plot p2
## ============================

res_facet <- plot_gene_arrows(
  genes_df,
  chr = chrom,
  mode = "facet",
  gene_unit = 0.5,
  bp_per_gene_unit = 800000,
  spacer_min = 0.08,
  gene_max = 1.2,
  gene_min = 0.7,
  return_layout = TRUE
)

p2 <- res_facet$plot
gene_layout_facet <- res_facet$layout

hits_tbl <- build_hits_tbl(
  chrom = chrom,
  pfam_hap1 = pfam_hap1,
  pfam_hap2 = pfam_hap2,
  genes_h1 = genes_h1,
  genes_h2 = genes_h2,
  keep_domains = keep_domains
)

hits_p2 <- map_hits_to_layout(hits_tbl, gene_layout_facet)

p2 <- p2 +
  geom_point(
    data = hits_p2,
    aes(x = x_mid, y = 1 + 0.26, colour = domain, size = score),
    inherit.aes = FALSE,
    alpha = 0.85
  ) +
  scale_colour_manual(values = domain_colors, na.value = "grey60") +
  scale_size_continuous(range = c(0.6, 2.2)) +
  guides(
    size   = guide_legend(title = "-log10(e-value)"),
    colour = guide_legend(title = "Domain")
  )

p2
ggsave(
  p2,
  filename = "manuscript_plots/figure3_gene_orientation_SUPER_35.pdf",
  height = 1.4,
  width = 15
)

