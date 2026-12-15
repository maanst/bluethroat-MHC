library(Biostrings)
library(dplyr)
library(ggplot2)
library(ape)
library(ggtree)
library(aplot)

# =============================================================================
# Combined tree + alignment plot with:
# - alignment segments
# - exon boundary markers (from 10N-separated CDS)
# - start codon
# - first in-frame stop
# - best rescue downstream stop (k=1/2) as filled symbols
# - NO downstream rescue stop as open circle (k=1) / open triangle (k=2) at
#   the last aligned base (nudged left 1 bp to avoid clipping)
# =============================================================================

root_on_largest_matching_clade <- function(tr,
                                           include_rx,
                                           exclude = character(0),
                                           ignore.case = TRUE) {
  n_tip <- length(tr$tip.label)
  if (n_tip < 3L) stop("Tree too small to root.")
  
  nodes <- (n_tip + 1):(n_tip + tr$Nnode)
  
  best_tips <- character(0)
  best_size <- -1L
  
  for (nd in nodes) {
    cl <- ape::extract.clade(tr, nd)$tip.label
    
    if (length(cl) <= best_size) next
    if (length(cl) >= n_tip) next
    if (length(exclude) && any(cl %in% exclude)) next
    
    if (all(grepl(include_rx, cl, ignore.case = ignore.case))) {
      best_tips <- cl
      best_size <- length(cl)
    }
  }
  
  if (best_size < 2L) {
    stop("No suitable monophyletic clade found for rooting with include_rx (after exclusions).")
  }
  
  ape::root(tr, outgroup = best_tips, resolve.root = TRUE)
}

plot_MHC_tree_alignment <- function(tree_file, sep_fa, aln_fa,
                                    root_include_rx = NULL,
                                    root_exclude = character(0)) {
  
  tree      <- read.tree(tree_file)
  sep_seqs  <- readDNAStringSet(sep_fa)   # with 10N separators
  aln_seqs  <- readDNAStringSet(aln_fa)   # aligned, NO separators
  
  short_id <- function(x) sub(":.*$", "", x)
  
  make_plot_label <- function(full) {
    if (grepl("westerdahl", full, ignore.case = TRUE)) return(full)
    
    parts <- strsplit(full, "\\|")[[1]]
    if (length(parts) >= 3) {
      hap   <- parts[1]
      super <- parts[3]
      last  <- parts[length(parts)]
      
      last_after_colon <- sub("^[^:]*:", "", last)
      coord_str        <- sub(":.*$", "", last_after_colon)
      
      coord_num <- suppressWarnings(as.numeric(coord_str))
      if (!is.na(coord_num)) {
        coord_lab <- paste0(round(coord_num / 1000), "k")
      } else {
        coord_lab <- coord_str
      }
      return(paste(hap, super, coord_lab, sep = "_"))
    }
    
    sub(":.*$", "", full)
  }
  
  get_cds_fragment_ends <- function(x, sep_pattern = "N{10,}") {
    s <- as.character(x)
    parts <- unlist(strsplit(s, sep_pattern))
    lens  <- nchar(parts)
    if (length(lens) <= 1L) return(integer(0))
    cumsum(lens)[-length(lens)]
  }
  
  # --- rescue stop helpers (operate in ungapped CDS coords) ---
  find_stops_in_frame <- function(s_nogap, frame0 = 0L) {
    n <- nchar(s_nogap)
    starts <- seq.int(1L + frame0, n - 2L, by = 3L)
    if (!length(starts)) return(integer(0))
    codons <- substring(s_nogap, starts, starts + 2L)
    starts[codons %in% c("TAA", "TAG", "TGA")]
  }
  
  first_inframe_stop <- function(s_nogap) {
    st <- find_stops_in_frame(s_nogap, frame0 = 0L)
    if (!length(st)) NA_integer_ else st[1]
  }
  
  best_rescue_stop <- function(s_nogap, k_set = c(1L, 2L)) {
    s1 <- first_inframe_stop(s_nogap)
    if (is.na(s1)) return(NULL)
    
    n <- nchar(s_nogap)
    
    out <- lapply(k_set, function(k) {
      frame0_new <- (3L - (k %% 3L)) %% 3L
      stops_new  <- find_stops_in_frame(s_nogap, frame0 = frame0_new)
      
      s2 <- stops_new[stops_new >= (s1 + 3L)][1]
      if (is.na(s2)) s2 <- NA_integer_
      
      ext <- if (is.na(s2)) (n - s1 + 1L) else (s2 - s1)
      
      data.frame(
        s1 = s1, k = k, s2 = s2,
        extension_bases = ext,
        stringsAsFactors = FALSE
      )
    })
    
    res <- dplyr::bind_rows(out)
    res <- res[order(-res$extension_bases, res$k), , drop = FALSE]
    res[1, , drop = FALSE]
  }
  
  # ------------------------------------------------------------------
  # Harmonize names
  # ------------------------------------------------------------------
  
  aln_short <- short_id(names(aln_seqs))
  sep_short <- short_id(names(sep_seqs))
  tree_tip  <- tree$tip.label
  
  common_short <- Reduce(intersect, list(tree_tip, aln_short, sep_short))
  if (length(common_short) == 0L) {
    stop("No common IDs between tree tips and FASTA headers (after shortening).")
  }
  
  tree_pruned <- keep.tip(tree, common_short)
  
  if (!is.null(root_include_rx)) {
    tree_pruned <- root_on_largest_matching_clade(
      tree_pruned,
      include_rx = root_include_rx,
      exclude    = root_exclude
    )
  }
  
  p_tmp <- ggtree(tree_pruned, layout = "rectangular", branch.length = "none")
  tip_order_short <- p_tmp$data %>%
    dplyr::filter(isTip) %>%
    dplyr::arrange(y) %>%
    dplyr::pull(label)
  
  ord_aln <- match(tip_order_short, aln_short)
  ord_sep <- match(tip_order_short, sep_short)
  
  if (any(is.na(ord_aln)) || any(is.na(ord_sep))) {
    stop("Could not match all tree tips to FASTA headers.")
  }
  
  aln_seqs <- aln_seqs[ord_aln]
  sep_seqs <- sep_seqs[ord_sep]
  
  stopifnot(identical(short_id(names(aln_seqs)), tip_order_short))
  stopifnot(identical(short_id(names(sep_seqs)), tip_order_short))
  
  # ------------------------------------------------------------------
  # Labels
  # ------------------------------------------------------------------
  
  plot_labels <- vapply(names(aln_seqs), make_plot_label, character(1))
  
  id_map <- data.frame(
    label      = tip_order_short,
    full       = names(aln_seqs),
    plot_label = plot_labels,
    stringsAsFactors = FALSE
  )
  
  label_lookup <- setNames(id_map$plot_label, id_map$label)
  
  # ------------------------------------------------------------------
  # Frame check info (also provides ungapped_len)
  # ------------------------------------------------------------------
  
  frame_info <- lapply(names(aln_seqs), function(nm) {
    s_aln   <- as.character(aln_seqs[[nm]])
    s_nogap <- gsub("-", "", s_aln)
    len     <- nchar(s_nogap)
    data.frame(
      seq          = nm,
      short        = short_id(nm),
      ungapped_len = len,
      mod3         = len %% 3,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()
  
  # ------------------------------------------------------------------
  # Exon ends in ungapped coords
  # ------------------------------------------------------------------
  
  exon_ends_ungapped <- lapply(names(sep_seqs), function(nm) {
    ends <- get_cds_fragment_ends(sep_seqs[[nm]])
    if (!length(ends)) return(NULL)
    data.frame(
      seq          = nm,
      short        = short_id(nm),
      ungapped_pos = ends,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()
  
  # ------------------------------------------------------------------
  # Map ungapped positions to alignment columns
  # ------------------------------------------------------------------
  
  chars <- lapply(as.character(aln_seqs), function(z) strsplit(z, "")[[1]])
  names(chars) <- names(aln_seqs)
  
  map_ungapped_to_aln <- function(seqname, ungapped_pos) {
    row <- chars[[seqname]]
    if (is.null(row)) return(NA_integer_)
    is_gap  <- row == "-"
    is_base <- !is_gap
    idx <- which(cumsum(is_base) == ungapped_pos)[1]
    if (is.na(idx)) NA_integer_ else idx
  }
  
  markers_df <- exon_ends_ungapped %>%
    rowwise() %>%
    mutate(pos = map_ungapped_to_aln(seq, ungapped_pos)) %>%
    ungroup() %>%
    filter(!is.na(pos))
  
  # ------------------------------------------------------------------
  # Start and stop positions
  # ------------------------------------------------------------------
  
  starts_ungapped <- data.frame(
    seq          = names(aln_seqs),
    short        = short_id(names(aln_seqs)),
    ungapped_pos = 1L,
    stringsAsFactors = FALSE
  )
  
  starts_df <- starts_ungapped %>%
    rowwise() %>%
    mutate(pos = map_ungapped_to_aln(seq, ungapped_pos)) %>%
    ungroup() %>%
    filter(!is.na(pos))
  
  stops_ungapped_list <- lapply(names(aln_seqs), function(nm) {
    s_aln   <- as.character(aln_seqs[[nm]])
    s_nogap <- gsub("-", "", s_aln)
    if (nchar(s_nogap) < 3) return(NULL)
    
    dna <- DNAString(s_nogap)
    aa  <- translate(dna, if.fuzzy.codon = "X")
    aa_chars <- strsplit(as.character(aa), "")[[1]]
    stop_idx <- which(aa_chars == "*")
    if (!length(stop_idx)) return(NULL)
    
    j <- stop_idx[1]
    ungapped_pos <- 3 * (j - 1) + 1
    data.frame(
      seq          = nm,
      short        = short_id(nm),
      ungapped_pos = ungapped_pos,
      stringsAsFactors = FALSE
    )
  })
  
  stops_ungapped <- bind_rows(stops_ungapped_list)
  
  stops_df <- stops_ungapped %>%
    rowwise() %>%
    mutate(pos = map_ungapped_to_aln(seq, ungapped_pos)) %>%
    ungroup() %>%
    filter(!is.na(pos))
  
  # ------------------------------------------------------------------
  # Best rescue per sequence
  # ------------------------------------------------------------------
  
  rescue_list <- lapply(names(aln_seqs), function(nm) {
    s_aln   <- as.character(aln_seqs[[nm]])
    s_nogap <- gsub("-", "", s_aln)
    if (nchar(s_nogap) < 3) return(NULL)
    
    rr <- best_rescue_stop(s_nogap, k_set = c(1L, 2L))
    if (is.null(rr)) return(NULL)
    
    rr$seq   <- nm
    rr$short <- short_id(nm)
    rr
  })
  
  rescue_df <- dplyr::bind_rows(rescue_list) %>%
    dplyr::filter(extension_bases > 3)
  
  message("Best rescue positions:")
  print(
    rescue_df %>%
      dplyr::select(short, k, s1, s2, extension_bases) %>%
      dplyr::arrange(dplyr::desc(extension_bases), k)
  )
  
  assign("rescue_df", rescue_df, envir = .GlobalEnv)
  
  # Rescued stop positions (only where s2 exists)
  rescue_plot_df <- rescue_df %>%
    filter(!is.na(s2)) %>%
    rowwise() %>%
    mutate(
      ungapped_pos = s2,
      pos = map_ungapped_to_aln(seq, ungapped_pos)
    ) %>%
    ungroup() %>%
    filter(!is.na(pos))
  
  # No downstream stop: plot at last aligned base (pos of last ungapped base),
  # then nudge left 1 bp to avoid clipping at panel edge.
  rescue_nostop_plot_df <- rescue_df %>%
    dplyr::filter(is.na(s2)) %>%
    dplyr::left_join(frame_info, by = c("seq", "short")) %>%
    dplyr::mutate(
      ungapped_pos = ungapped_len,
      pos = as.integer(mapply(map_ungapped_to_aln, seq, ungapped_pos)),
      pos = pmax.int(1L, pos - 1L)
    ) %>%
    dplyr::filter(!is.na(pos))
  
  
  # ------------------------------------------------------------------
  # Build bar representation from alignment
  # ------------------------------------------------------------------
  
  seg_list <- lapply(names(chars), function(s) {
    row <- chars[[s]]
    is_gap  <- row == "-"
    is_base <- !is_gap
    pos <- which(is_base)
    if (!length(pos)) return(NULL)
    run_start <- pos[c(TRUE, diff(pos) > 1)]
    run_end   <- pos[c(diff(pos) > 1, TRUE)]
    data.frame(
      seq   = s,
      short = short_id(s),
      start = run_start,
      end   = run_end
    )
  })
  segments_df <- bind_rows(seg_list)
  
  # Join frame info
  segments_df            <- left_join(segments_df,          frame_info, by = c("seq", "short"))
  markers_df             <- left_join(markers_df,           frame_info, by = c("seq", "short"))
  starts_df              <- left_join(starts_df,            frame_info, by = c("seq", "short"))
  stops_df               <- left_join(stops_df,             frame_info, by = c("seq", "short"))
  rescue_plot_df          <- left_join(rescue_plot_df,       frame_info, by = c("seq", "short"))
  rescue_nostop_plot_df   <- left_join(rescue_nostop_plot_df, frame_info, by = c("seq", "short"))
  
  # Order factors to match ggtree order
  segments_df$short          <- factor(segments_df$short,          levels = tip_order_short)
  markers_df$short           <- factor(markers_df$short,           levels = tip_order_short)
  starts_df$short            <- factor(starts_df$short,            levels = tip_order_short)
  stops_df$short             <- factor(stops_df$short,             levels = tip_order_short)
  rescue_plot_df$short        <- factor(rescue_plot_df$short,       levels = tip_order_short)
  rescue_nostop_plot_df$short <- factor(rescue_nostop_plot_df$short, levels = tip_order_short)
  
  # ------------------------------------------------------------------
  # Alignment plot
  # ------------------------------------------------------------------
  
  p_align <- ggplot() +
    geom_segment(
      data = segments_df,
      aes(x = start, xend = end, y = short, yend = short, colour = factor(mod3)),
      linewidth = 1
    ) +
    geom_point(
      data = markers_df,
      aes(x = pos, y = short),
      shape = 124,
      size  = 3
    ) +
    geom_point(
      data = starts_df,
      aes(x = pos, y = short),
      color = "#0E392A",
      shape = 16,
      size  = 2
    ) +
    geom_point(
      data = stops_df,
      aes(x = pos, y = short),
      color = "#B32D12",
      shape = 8,
      size  = 2.2
    ) +
    geom_point(
      data = rescue_plot_df,
      aes(x = pos, y = short, shape = factor(k)),
      color = "#B32D12",
      size  = 1.6,
      alpha = 0.8
    ) +
    geom_point(
      data = dplyr::filter(rescue_nostop_plot_df, k == 1L),
      aes(x = pos, y = short),
      shape = 1,
      color = "#B32D12",
      size  = 2,
      stroke = 1.0,
      alpha = 1,
      show.legend = FALSE
    ) +
    geom_point(
      data = dplyr::filter(rescue_nostop_plot_df, k == 2L),
      aes(x = pos, y = short),
      shape = 2,
      color = "#B32D12",
      size  = 2,
      stroke = 1.0,
      alpha = 1,
      show.legend = FALSE
    ) +
    scale_shape_manual(values = c(`1` = 16, `2` = 17)) +
    scale_colour_manual(
      name   = "len %% 3",
      values = c(`0` = "black", `1` = "darkgrey", `2` = "lightgrey")
    ) +
    scale_y_discrete(labels = label_lookup) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.06))) +
    coord_cartesian(clip = "off") +
    theme_bw() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid = element_blank()
    ) +
    labs(x = "Alignment position", y = NULL, shape = "rescue k")
  
  # ------------------------------------------------------------------
  # Tree plot
  # ------------------------------------------------------------------
  
  p_tree <- ggtree(tree_pruned,
                   layout = "rectangular",
                   branch.length = "none") +
    scale_x_continuous(expand = expansion(mult = c(.1, .2))) +
    theme(
      plot.margin   = margin(5, 5, 5, 5),
      axis.title.y  = element_blank(),
      axis.text.y   = element_blank(),
      axis.ticks.y  = element_blank()
    )
  
  p_align %>% insert_left(p_tree, width = 0.4)
}

# ------------------------------------------------------------------
# Example calls
# ------------------------------------------------------------------

corvid_rx <- "westerdahl\\|(Cmon|Ccor)-"

p_MHCI <- plot_MHC_tree_alignment(
  tree_file = "sequence_comparisons/nwk/MHCI_initial_NJ_tree.nwk",
  sep_fa    = "sequence_comparisons/bothHaps_MHCI_fullCDS_w_westerdahl_Nsep10.fa",
  aln_fa    = "sequence_comparisons/msa/bothHaps_MHCI_fullCDS_w_westerdahl_aligned.fas",
  root_include_rx = corvid_rx
)
p_MHCI
ggsave("manuscript_plots/MHCI_smallexonsrm_simplified.pdf", p_MHCI, height = 12, width = 12)

p_MHCIIB <- plot_MHC_tree_alignment(
  tree_file = "sequence_comparisons/nwk/MHCIIB_initial_NJ_tree.nwk",
  sep_fa    = "sequence_comparisons/bothHaps_MHCIIB_fullCDS_w_westerdahl_Nsep10.fa",
  aln_fa    = "sequence_comparisons/msa/bothHaps_MHCIIB_fullCDS_w_westerdahl_aligned.fas",
  root_include_rx = corvid_rx,
  root_exclude = c("westerdahl|Cmon-DAB*195_1", "westerdahl|Cmon-DAB*261_1")
)
p_MHCIIB
ggsave("manuscript_plots/MHCIIB_smallexonsrm_simplified.pdf", p_MHCIIB, height = 25, width = 12)
