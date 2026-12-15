suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(rtracklayer)
  library(GenomicRanges)
  library(readr)
  library(tidyr)
  library(cowplot)
})

## ============================
## 1. Parameters
## ============================

# Chromosome / scaffold to plot
chrom <- "SUPER_35"
chrom_short <- sub("^SUPER_", "", chrom)

# Fill colours for gene classes
geneset_values <- c(
  MHCIIB_C1set = "#0e8d9e",
  MHCIIA_C1set = "#c24c4c",
  MHCI_C1set   = "#6f60a6",
  MHCI_only    = "#6f60a650",
  MHCIIB_only  = "#0e8d9e50",
  C1set_only   = "#99979350",
  flanking     = "#545048"
)

# Colours for between-haplotype link classes
locus_line_cols <- c(
  MHCI  = "#6f60a6",
  MHCII = "#0e8d9e"
)

# Small helper to generate light-to-dark palettes if needed later
make_locus_palette <- function(base_col, light_col = "grey95", n = 11) {
  grDevices::colorRampPalette(c(base_col, light_col))(n)
}

mhci_palette   <- make_locus_palette("#6f60a6", "grey95", 11)
mhciib_palette <- make_locus_palette("#0e8d9e", "grey95", 11)

# Height of each gene arrow
gene_height <- 0.22

# Parameters controlling the appearance of between-haplotype links
link_curvature <- 0.06
link_alpha_step_bp <- 2
link_alpha_zero_bp <- 36
link_alpha_max <- 1.00
link_width_exact <- 0.70
link_width_1bp   <- 0.55
link_width_other <- 0.35


## ============================
## 2. Gene models
## ============================

# Read a GFF3 file and extract only gene features for the chosen chromosome.
# Returns a tidy tibble with the core fields needed for plotting.
read_genes <- function(path, hap, chrom) {
  gff <- rtracklayer::import(path)
  genes <- gff[
    gff$type == "gene" &
      as.character(GenomicRanges::seqnames(gff)) == chrom
  ]
  
  tibble::tibble(
    hap        = hap,
    gene_id    = as.character(genes$ID),
    gene_name  = as.character(genes$Name),
    chr        = as.character(GenomicRanges::seqnames(genes)),
    start      = GenomicRanges::start(genes),
    end        = GenomicRanges::end(genes),
    strand     = as.character(GenomicRanges::strand(genes)),
    gene_class = if ("gene_class" %in% names(S4Vectors::mcols(genes))) {
      as.character(genes$gene_class)
    } else {
      NA_character_
    }
  )
}

# Read both haplotypes and combine into one table
genes_df <- dplyr::bind_rows(
  read_genes("final_data/hap1_overlap_genes.gff3", "hap1", chrom),
  read_genes("final_data/hap2_overlap_genes.gff3", "hap2", chrom)
) |>
  dplyr::mutate(
    # If gene_class is missing, infer a broader class from gene_id
    class = dplyr::coalesce(gene_class, sub("_[0-9]+$", "", gene_id))
  )


## ============================
## 3. Gene arrow layout
## ============================

# Build a plotting layout where genes are drawn as evenly spaced arrows.
# Real genomic distances are compressed into a simple linear display so that
# short genes remain visible and gaps do not dominate the plot.
plot_gene_arrows <- function(
    genes_df,
    chr,
    haps = c("hap1", "hap2"),
    gene_unit = 0.5,
    bp_per_gene_unit = 800000,
    spacer_min = 0.08,
    alpha = 0.2,
    gene_min = 0.7,
    gene_max = 1.2,
    height = 0.22,
    head_frac = 0.30,
    head_min = 0.12,
    head_max = 0.35,
    fill_values = geneset_values,
    return_layout = FALSE
) {
  stopifnot(all(c("hap", "chr", "start", "end", "strand", "gene_id", "class") %in% names(genes_df)))
  
  # Convert genomic coordinates into plot-space coordinates.
  # Each gene gets a visual width based on its bp length, but the range of
  # widths is compressed so that very long genes do not dominate.
  make_layout <- function(df) {
    ref_len <- stats::median(pmax(1L, df$end - df$start), na.rm = TRUE)
    
    df |>
      dplyr::arrange(start) |>
      dplyr::mutate(
        len_bp      = pmax(1L, end - start),
        prev_end    = dplyr::lag(end),
        gap_bp      = dplyr::if_else(dplyr::row_number() == 1L, 0L, pmax(0L, start - prev_end)),
        spacer_w    = pmax(spacer_min, gap_bp / bp_per_gene_unit),
        size_factor = (len_bp / ref_len)^alpha,
        size_factor = pmin(gene_max, pmax(gene_min, size_factor)),
        gene_w      = gene_unit * size_factor,
        inc         = dplyr::if_else(dplyr::row_number() == 1L, 0, gene_w + spacer_w),
        x0          = 1 + cumsum(inc),
        x1          = x0 + gene_w,
        x_mid       = (x0 + x1) / 2
      )
  }
  
  # Convert one gene row into a polygon shaped like an arrow.
  row_to_poly <- function(g) {
    gene_w_local <- g$x1 - g$x0
    head_w <- pmin(head_max, pmax(head_min, gene_w_local * head_frac))
    
    y_mid <- if (g$hap == "hap2") 2 else 1
    y0 <- y_mid - height / 2
    y1 <- y_mid + height / 2
    
    if (g$strand == "+") {
      tibble::tibble(
        hap = g$hap,
        gene_id = g$gene_id,
        class = g$class,
        x = c(g$x0, g$x1 - head_w, g$x1 - head_w, g$x1, g$x1 - head_w, g$x1 - head_w, g$x0),
        y = c(y0,   y0,           y0,           y_mid, y1,           y1,           y1)
      )
    } else {
      tibble::tibble(
        hap = g$hap,
        gene_id = g$gene_id,
        class = g$class,
        x = c(g$x1, g$x0 + head_w, g$x0 + head_w, g$x0, g$x0 + head_w, g$x0 + head_w, g$x1),
        y = c(y0,   y0,            y0,            y_mid, y1,            y1,            y1)
      )
    }
  }
  
  # Build plot-space coordinates separately for each haplotype
  laid_out <- genes_df |>
    dplyr::filter(chr == !!chr, hap %in% haps) |>
    dplyr::mutate(hap = factor(hap, levels = c("hap1", "hap2"))) |>
    dplyr::group_by(hap) |>
    dplyr::group_modify(~ make_layout(.x)) |>
    dplyr::ungroup()
  
  # Convert all genes into arrow polygons
  polys <- dplyr::bind_rows(lapply(seq_len(nrow(laid_out)), function(i) {
    row_to_poly(laid_out[i, , drop = FALSE])
  }))
  
  # Build a label table for gene names / IDs
  labels_df <- laid_out |>
    dplyr::mutate(
      label = dplyr::if_else(
        !is.na(gene_name) & gene_name != "",
        paste0(gene_name, " | ", gene_id),
        gene_id
      ),
      y_lab = dplyr::if_else(
        hap == "hap2",
        2 + height / 2 + 0.06,
        1 - height / 2 - 0.06
      )
    ) |>
    dplyr::select(hap, gene_id, label, x_mid, y_lab)
  
  # Draw the base gene plot
  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(
      data = polys,
      mapping = ggplot2::aes(
        x = x,
        y = y,
        group = interaction(hap, gene_id),
        fill = class
      ),
      colour = "#403d3750",
      linewidth = 0.2
    ) +
    ggplot2::scale_fill_manual(values = fill_values) +
    ggplot2::geom_text(
      data = labels_df,
      mapping = ggplot2::aes(
        x = x_mid,
        y = y_lab,
        label = label
      ),
      angle = 90,
      size = 1.8,
      hjust = ifelse(labels_df$hap == "hap2", 0, 1)
    ) +
    ggplot2::coord_cartesian(
      xlim = c(1, max(laid_out$x1, na.rm = TRUE) + 0.1),
      # Expanded to allow more room for GenBank labels
      ylim = c(0.35, 2.65),
      expand = FALSE,
      clip = "off"
    ) +
    ggplot2::scale_y_continuous(
      breaks = c(1, 2),
      labels = c("hap1", "hap2")
    ) +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    )
  
  # Return the plot plus the internal layout if requested.
  # The layout is reused later to place links and annotations.
  if (return_layout) {
    list(
      plot = p,
      layout = laid_out |>
        dplyr::select(hap, chr, gene_id, start, end, strand, class, x0, x1, x_mid),
      polys = polys,
      labels = labels_df
    )
  } else {
    p
  }
}

# Build the base plot and keep the layout tables for downstream joins
res <- plot_gene_arrows(
  genes_df = genes_df,
  chr = chrom,
  gene_unit = 0.5,
  bp_per_gene_unit = 800000,
  spacer_min = 0.08,
  gene_max = 1.2,
  gene_min = 0.7,
  height = gene_height,
  return_layout = TRUE
)

gene_layout <- res$layout


## ============================
## 4. Link helpers
## ============================

# Convert bp difference into alpha.
# Exact matches are darkest, then alpha fades as bp difference increases.
# At or above alpha_zero_bp, links become invisible.
bp_diff_to_alpha <- function(bp_diff,
                             alpha_zero_bp = 10,
                             alpha_step_bp = 2,
                             alpha_max = 1) {
  stopifnot(alpha_zero_bp > 0)
  stopifnot(alpha_step_bp > 0)
  
  n_steps <- ceiling(alpha_zero_bp / alpha_step_bp)
  step_id <- floor(bp_diff / alpha_step_bp)
  
  alpha_vals <- alpha_max * (1 - (step_id / n_steps))
  alpha_vals[bp_diff >= alpha_zero_bp] <- 0
  
  pmax(0, pmin(alpha_max, alpha_vals))
}

# Encode mismatch classes as line types
bp_diff_to_linetype <- function(bp_diff) {
  dplyr::case_when(
    bp_diff == 0 ~ "solid",
    bp_diff == 1 ~ "dashed",
    bp_diff >= 2 ~ "dotted",
    TRUE ~ "solid"
  )
}

# Encode mismatch classes as line widths
bp_diff_to_linewidth <- function(bp_diff,
                                 width_exact = 0.70,
                                 width_1bp = 0.55,
                                 width_other = 0.35) {
  dplyr::case_when(
    bp_diff == 0 ~ width_exact,
    bp_diff == 1 ~ width_1bp,
    bp_diff >= 2 ~ width_other,
    TRUE ~ width_other
  )
}


## ============================
## 5. Between-haplotype links
## ============================

# Read best-match table between haplotypes
hap_between_df <- readr::read_tsv(
  "sequence_comparisons/msa/hap_between_best_match_table.tsv",
  show_col_types = FALSE
)

# Parse query / match IDs, parse bp differences, and attach x positions
# for the relevant genes from the layout table.
between_links <- hap_between_df |>
  tidyr::separate(query, into = c("query_hap", "query_gene_id"), sep = "\\|") |>
  tidyr::separate(match, into = c("match_hap", "match_gene_id"), sep = "\\|") |>
  tidyr::separate(bp, into = c("bp_diff", "bp_compared"), sep = ";", convert = TRUE) |>
  dplyr::left_join(
    gene_layout |>
      dplyr::select(hap, gene_id, query_x = x_mid),
    by = c("query_hap" = "hap", "query_gene_id" = "gene_id")
  ) |>
  dplyr::left_join(
    gene_layout |>
      dplyr::select(hap, gene_id, match_x = x_mid),
    by = c("match_hap" = "hap", "match_gene_id" = "gene_id")
  ) |>
  dplyr::filter(!is.na(query_x), !is.na(match_x))

# Collapse reciprocal matches into a single undirected hap1 <-> hap2 edge
between_links_collapsed_all <- between_links |>
  dplyr::mutate(
    hap1_gene_id = dplyr::if_else(query_hap == "hap1", query_gene_id, match_gene_id),
    hap2_gene_id = dplyr::if_else(query_hap == "hap2", query_gene_id, match_gene_id),
    x_hap1 = dplyr::if_else(query_hap == "hap1", query_x, match_x),
    x_hap2 = dplyr::if_else(query_hap == "hap2", query_x, match_x)
  ) |>
  dplyr::group_by(locus, hap1_gene_id, hap2_gene_id) |>
  dplyr::summarise(
    bp_diff = max(bp_diff, na.rm = TRUE),
    bp_compared = max(bp_compared, na.rm = TRUE),
    x_hap1 = dplyr::first(x_hap1),
    x_hap2 = dplyr::first(x_hap2),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    y_hap1 = 1 + gene_height / 2,
    y_hap2 = 2 - gene_height / 2,
    line_type = bp_diff_to_linetype(bp_diff),
    line_alpha = bp_diff_to_alpha(
      bp_diff = bp_diff,
      alpha_zero_bp = link_alpha_zero_bp,
      alpha_step_bp = link_alpha_step_bp,
      alpha_max = link_alpha_max
    ),
    line_width = bp_diff_to_linewidth(
      bp_diff = bp_diff,
      width_exact = link_width_exact,
      width_1bp = link_width_1bp,
      width_other = link_width_other
    )
  )

# Keep only links that will actually be visible
between_links_collapsed <- between_links_collapsed_all |>
  dplyr::filter(line_alpha > 0)

# Optional QC table:
# identify cases where reciprocal searches disagree on bp difference
reciprocal_disagreement <- between_links |>
  dplyr::mutate(
    hap1_gene_id = dplyr::if_else(query_hap == "hap1", query_gene_id, match_gene_id),
    hap2_gene_id = dplyr::if_else(query_hap == "hap2", query_gene_id, match_gene_id)
  ) |>
  dplyr::group_by(locus, hap1_gene_id, hap2_gene_id) |>
  dplyr::summarise(
    n_bp_diff = dplyr::n_distinct(bp_diff),
    bp_diffs = paste(sort(unique(bp_diff)), collapse = ","),
    .groups = "drop"
  ) |>
  dplyr::filter(n_bp_diff > 1)


## ============================
## 6. Within-haplotype exact-match links
## ============================

# Read best-match table within haplotypes
hap_within_df <- readr::read_tsv(
  file = "sequence_comparisons/msa/hap_within_best_match_table.tsv",
  show_col_types = FALSE
)

# Parse, keep only exact matches, and attach x positions
within_links <- hap_within_df |>
  tidyr::separate(query, into = c("query_hap", "query_gene_id"), sep = "\\|") |>
  tidyr::separate(match, into = c("match_hap", "match_gene_id"), sep = "\\|") |>
  tidyr::separate(bp, into = c("bp_diff", "bp_compared"), sep = ";", convert = TRUE) |>
  dplyr::filter(bp_diff == 0) |>
  dplyr::left_join(
    gene_layout |>
      dplyr::select(hap, gene_id, query_x = x_mid),
    by = c("query_hap" = "hap", "query_gene_id" = "gene_id")
  ) |>
  dplyr::left_join(
    gene_layout |>
      dplyr::select(hap, gene_id, match_x = x_mid),
    by = c("match_hap" = "hap", "match_gene_id" = "gene_id")
  ) |>
  dplyr::filter(!is.na(query_x), !is.na(match_x))

# Collapse reciprocal duplicates within each haplotype
within_links_collapsed <- within_links |>
  dplyr::mutate(
    hap = query_hap,
    gene_a = if_else(query_gene_id <= match_gene_id, query_gene_id, match_gene_id),
    gene_b = if_else(query_gene_id <= match_gene_id, match_gene_id, query_gene_id),
    x_a = if_else(query_gene_id <= match_gene_id, query_x, match_x),
    x_b = if_else(query_gene_id <= match_gene_id, match_x, query_x)
  ) |>
  dplyr::group_by(hap, gene_a, gene_b) |>
  dplyr::summarise(
    x_a = dplyr::first(x_a),
    x_b = dplyr::first(x_b),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    y = dplyr::case_when(
      hap == "hap1" ~ 1 - gene_height / 2,
      hap == "hap2" ~ 2 + gene_height / 2
    ),
    curvature = dplyr::case_when(
      hap == "hap1" ~ -0.35,
      hap == "hap2" ~ 0.35
    )
  )

within_links_hap1 <- within_links_collapsed |>
  dplyr::filter(hap == "hap1")

within_links_hap2 <- within_links_collapsed |>
  dplyr::filter(hap == "hap2")


## ============================
## 7. GenBank matches
## ============================

# Read best GenBank hit per query gene
gen_bank_df <- readr::read_tsv(
  file = "sequence_comparisons/msa/genbank_best_match_table.tsv",
  show_col_types = FALSE
)

# Parse the query gene ID and bp difference, then join onto the plotting
# layout so each gene gets an x position. This is used only as an annotation
# track, not as a link track.
gen_bank_links <- gen_bank_df |>
  tidyr::separate(query, into = c("query_hap", "query_gene_id"), sep = "\\|") |>
  tidyr::separate(bp, into = c("bp_diff", "bp_compared"), sep = ";", convert = TRUE) |>
  dplyr::left_join(
    gene_layout |>
      dplyr::select(hap, gene_id, x_mid),
    by = c("query_hap" = "hap", "query_gene_id" = "gene_id")
  ) |>
  dplyr::filter(!is.na(x_mid)) |>
  dplyr::mutate(
    # Put GenBank labels further away from the gene name labels
    y_lab = dplyr::case_when(
      query_hap == "hap1" ~ 1 - gene_height / 2 - 0.32,
      query_hap == "hap2" ~ 2 + gene_height / 2 + 0.32
    ),
    # Label content. Change this if you want only accession or only bp_diff.
    label = paste0(match, " | ", bp_diff, " bp")
  )


## ============================
## 8. Comparative gene plot
## ============================

# Start from the base gene arrow plot, then add:
# 1. Between-haplotype links
# 2. Within-haplotype exact-match curves
# 3. GenBank annotation labels for each gene
p_comparative <- res$plot +
  ggplot2::geom_curve(
    data = between_links_collapsed,
    mapping = ggplot2::aes(
      x = x_hap1,
      y = y_hap1,
      xend = x_hap2,
      yend = y_hap2,
      colour = locus,
      linetype = line_type,
      alpha = line_alpha,
      linewidth = line_width
    ),
    curvature = link_curvature,
    lineend = "round",
    inherit.aes = FALSE
  ) +
  ggplot2::geom_curve(
    data = within_links_hap1,
    mapping = ggplot2::aes(
      x = x_a,
      y = y,
      xend = x_b,
      yend = y
    ),
    curvature = -0.35,
    colour = "black",
    linewidth = 0.35,
    alpha = 0.8,
    lineend = "round",
    inherit.aes = FALSE
  ) +
  ggplot2::geom_curve(
    data = within_links_hap2,
    mapping = ggplot2::aes(
      x = x_a,
      y = y,
      xend = x_b,
      yend = y
    ),
    curvature = 0.35,
    colour = "black",
    linewidth = 0.35,
    alpha = 0.8,
    lineend = "round",
    inherit.aes = FALSE
  ) +
  ggplot2::geom_text(
    data = gen_bank_links,
    mapping = ggplot2::aes(
      x = x_mid + 0.15,
      y = y_lab,
      label = label,
      colour = locus
    ),
    angle = 90,
    size = 1.8,
    hjust = ifelse(gen_bank_links$query_hap == "hap2", 0, 1),
    inherit.aes = FALSE
  ) +
  ggplot2::scale_colour_manual(values = locus_line_cols) +
  ggplot2::scale_linetype_identity() +
  ggplot2::scale_alpha_identity() +
  ggplot2::scale_linewidth_identity()


## ============================
## 9. Histogram of bp_diff
## ============================

# Count between-haplotype links by locus and bp difference
bp_hist_df <- between_links_collapsed_all |>
  dplyr::count(locus, bp_diff) |>
  dplyr::mutate(
    line_alpha = bp_diff_to_alpha(
      bp_diff,
      alpha_zero_bp = link_alpha_zero_bp,
      alpha_step_bp = link_alpha_step_bp,
      alpha_max = link_alpha_max
    )
  )

# Plot the mismatch distribution.
# The alpha scheme matches the main comparative plot so the histogram and
# links use the same visual logic.
bp_hist <- bp_hist_df |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = bp_diff,
      y = n,
      fill = locus
    )
  ) +
  ggplot2::geom_col(
    ggplot2::aes(alpha = line_alpha),
    width = 0.9,
    colour = "black",
    linewidth = 0.25
  ) +
  ggplot2::geom_vline(
    xintercept = link_alpha_zero_bp,
    linetype = "dotted",
    linewidth = 0.6
  ) +
  ggplot2::scale_fill_manual(values = locus_line_cols) +
  ggplot2::scale_alpha_identity() +
  ggplot2::facet_grid(rows = ggplot2::vars(locus)) +
  ggplot2::scale_x_continuous(
    breaks = seq(
      0,
      max(bp_hist_df$bp_diff, na.rm = TRUE),
      1
    )
  ) +
  ggplot2::labs(
    x = "bp difference",
    y = "count"
  ) +
  ggplot2::theme(
    panel.background = ggplot2::element_blank(),
    plot.background = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    axis.line = ggplot2::element_line(colour = "black"),
    strip.background = ggplot2::element_blank(),
    legend.position = "none",
    axis.text.x = ggplot2::element_text(size = 8)
  )


## ============================
## 10. Combine and save
## ============================

# Wrap the histogram in a cowplot layout, then stack histogram and main plot
p_bp_diff <- cowplot::plot_grid(bp_hist, NULL, NULL, nrow = 1)

final_plot <- cowplot::plot_grid(
  p_bp_diff,
  p_comparative,
  nrow = 2,
  rel_widths = c(1, 1),
  rel_heights = c(1, 1)
)

# Draw to the current device
#final_plot

# Save to file
# ggsave(
#   filename = "manuscript_plots/supplementary_figure_6.pdf",
#   plot = final_plot,
#   height = 3,
#   width = 15
# )

# ===========


## ============================
## 9b. Custom bp-diff legend
## ============================

bp_legend_df <- tidyr::crossing(
  locus = names(locus_line_cols),
  bp_diff = 0:(link_alpha_zero_bp - 1)
) |>
  dplyr::mutate(
    line_alpha = bp_diff_to_alpha(
      bp_diff,
      alpha_zero_bp = link_alpha_zero_bp,
      alpha_step_bp = link_alpha_step_bp,
      alpha_max = link_alpha_max
    ),
    # Keep line types darker at low bp_diff so they stay readable
    line_alpha_strong = dplyr::case_when(
      bp_diff == 0 ~ 1.00,
      bp_diff == 1 ~ 0.95,
      bp_diff == 2 ~ 0.85,
      TRUE ~ pmax(line_alpha, 0.70)
    ),
    line_type = bp_diff_to_linetype(bp_diff),
    line_width = bp_diff_to_linewidth(
      bp_diff,
      width_exact = 1.10,
      width_1bp = 0.80,
      width_other = 0.45
    ),
    y = dplyr::case_when(
      locus == "MHCI" ~ 2,
      locus == "MHCII" ~ 1
    )
  )

bp_legend <- ggplot2::ggplot(
  bp_legend_df,
  ggplot2::aes(x = bp_diff, y = y)
) +
  ggplot2::geom_tile(
    ggplot2::aes(fill = locus, alpha = line_alpha),
    height = 0.7,
    width = 1,
    colour = NA
  ) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = bp_diff - 0.48,
      xend = bp_diff + 0.48,
      y = y,
      yend = y,
      colour = locus,
      linetype = line_type,
      linewidth = line_width,
      alpha = line_alpha_strong
    ),
    lineend = "round"
  ) +
  ggplot2::geom_vline(
    xintercept = link_alpha_zero_bp - 0.5,
    linetype = "dotted",
    linewidth = 0.3
  ) +
  ggplot2::scale_fill_manual(values = locus_line_cols) +
  ggplot2::scale_colour_manual(values = locus_line_cols) +
  ggplot2::scale_alpha_identity() +
  ggplot2::scale_linetype_identity() +
  ggplot2::scale_linewidth_identity() +
  ggplot2::scale_x_continuous(
    breaks = seq(0, link_alpha_zero_bp - 1, by = 2),
    expand = c(0.01, 0.01)
  ) +
  ggplot2::scale_y_continuous(
    breaks = c(1, 2),
    labels = c("MHCII", "MHCI"),
    expand = c(0.1, 0.1)
  ) +
  ggplot2::labs(
    x = "bp difference",
    y = NULL
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    axis.text = ggplot2::element_text(size = 8),
    axis.title.x = ggplot2::element_text(size = 9),
    legend.position = "none"
  )

## ============================
## 10. Combine and save
## ============================

bp_legend_line <- cowplot::plot_grid(NULL, 
                                     bp_legend,  
                                     nrow = 1, 
                                     rel_widths = c(2.3, 1))

final_plot <- cowplot::plot_grid(
  bp_legend_line,
  p_comparative,
  nrow = 2,
  rel_heights = c(0.2, 1)
)

# Draw to the current device
final_plot

# Save to file
ggsave(
  filename = "manuscript_plots/supplementary_figure_6.pdf",
  plot = final_plot,
  height = 3.5,
  width = 15
)
