

drop_short_cds_and_matching_exons <- function(gr, min_bp = 3L) {
  stopifnot(inherits(gr, "GRanges"))
  
  if (!all(c("type", "Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, Parent")
  
  type <- as.character(mcols(gr)$type)
  
  short_cds_idx <- which(type == "CDS" & width(gr) < min_bp)
  if (length(short_cds_idx) == 0) return(gr)
  
  short_cds <- gr[short_cds_idx]
  
  exon_idx <- which(
    type == "exon" &
      as.character(mcols(gr)$Parent) %in% as.character(mcols(short_cds)$Parent) &
      paste(seqnames(gr), start(gr), end(gr), strand(gr), as.character(mcols(gr)$Parent), sep = ":") %in%
      paste(seqnames(short_cds), start(short_cds), end(short_cds), strand(short_cds), as.character(mcols(short_cds)$Parent), sep = ":")
  )
  
  gr[-unique(c(short_cds_idx, exon_idx))]
}


drop_genes <- function(gr, gene_ids) {
  stopifnot(inherits(gr, "GRanges"))
  
  if (!("ID" %in% colnames(mcols(gr))))
    stop("No 'ID' column found.")
  
  if (!("Parent" %in% colnames(mcols(gr))))
    stop("No 'Parent' column found.")
  
  gene_ids <- unique(gene_ids)
  
  is_gene <- as.character(gr$type) == "gene"
  all_gene_ids <- as.character(mcols(gr)$ID[is_gene])
  
  # ---- strict check ----
  missing_ids <- setdiff(gene_ids, all_gene_ids)
  if (length(missing_ids) > 0) {
    stop(
      sprintf(
        "The following gene IDs were not found as type=='gene': %s",
        paste(missing_ids, collapse = ", ")
      )
    )
  }
  
  # ---- collect descendants ----
  to_remove_ids <- gene_ids
  
  repeat {
    parent_vals <- as.character(mcols(gr)$Parent)
    child_ids <- as.character(mcols(gr)$ID)[parent_vals %in% to_remove_ids]
    child_ids <- child_ids[!is.na(child_ids)]
    new_ids <- setdiff(child_ids, to_remove_ids)
    
    if (length(new_ids) == 0) break
    to_remove_ids <- c(to_remove_ids, new_ids)
  }
  
  drop_rows <- as.character(mcols(gr)$ID) %in% to_remove_ids
  gr_out <- gr[!drop_rows]
  
  gr_out
}



extract_genes <- function(gr, gene_ids) {
  stopifnot(inherits(gr, "GRanges"))
  
  if (!("ID" %in% colnames(mcols(gr))))
    stop("No 'ID' column found.")
  
  if (!("Parent" %in% colnames(mcols(gr))))
    stop("No 'Parent' column found.")
  
  gene_ids <- unique(gene_ids)
  
  is_gene <- as.character(gr$type) == "gene"
  all_gene_ids <- as.character(mcols(gr)$ID[is_gene])
  
  # ---- strict existence check ----
  missing_ids <- setdiff(gene_ids, all_gene_ids)
  if (length(missing_ids) > 0) {
    stop(
      sprintf(
        "The following gene IDs were not found as type=='gene': %s",
        paste(missing_ids, collapse = ", ")
      )
    )
  }
  
  # ---- collect full gene models ----
  to_keep_ids <- gene_ids
  
  repeat {
    parent_vals <- as.character(mcols(gr)$Parent)
    child_ids <- as.character(mcols(gr)$ID)[parent_vals %in% to_keep_ids]
    child_ids <- child_ids[!is.na(child_ids)]
    new_ids <- setdiff(child_ids, to_keep_ids)
    
    if (length(new_ids) == 0) break
    to_keep_ids <- c(to_keep_ids, new_ids)
  }
  
  keep_rows <- as.character(mcols(gr)$ID) %in% to_keep_ids
  gr_out <- gr[keep_rows]
  
  gr_out
}


strip_utrs_and_rebuild_helixer <- function(gr, exon_source = "Helixer") {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("ID","Parent","type") %in% colnames(mcols(gr))))
    stop("Need mcols: ID, Parent, type")
  
  type <- as.character(mcols(gr)$type)
  
  # 1) Drop UTRs + old exons
  drop_types <- c("five_prime_UTR", "three_prime_UTR", "UTR", "exon")
  gr2 <- gr[!(type %in% drop_types)]
  
  # 2) Rebuild exons from CDS (Helixer layout: CDS Parent = mRNA ID)
  cds <- gr2[as.character(mcols(gr2)$type) == "CDS"]
  if (length(cds) == 0) stop("No CDS found after dropping UTR/exon.")
  
  tx <- as.character(mcols(cds)$Parent)
  if (anyNA(tx)) stop("Some CDS rows have NA Parent (mRNA ID).")
  
  new_exon <- cds
  mcols(new_exon)$type <- "exon"
  if ("source" %in% colnames(mcols(new_exon))) mcols(new_exon)$source <- exon_source
  if ("phase"  %in% colnames(mcols(new_exon))) mcols(new_exon)$phase  <- NA
  
  exon_idx <- ave(seq_along(tx), tx, FUN = seq_along)
  mcols(new_exon)$ID     <- paste0(tx, ".exon.", exon_idx)
  mcols(new_exon)$Parent <- tx
  
  gr3 <- GenomicRanges::sort(c(gr2, new_exon))
  
  # 3) Adjust mRNA and gene coordinates to match CDS-only reality
  if (!all(c("type", "ID", "Parent") %in% colnames(mcols(gr3))))
    stop("After rebuild, missing required mcols: type, ID, Parent")
  
  type3 <- as.character(mcols(gr3)$type)
  genes <- gr3[type3 == "gene"]
  mrnas <- gr3[type3 == "mRNA"]
  cds3  <- gr3[type3 == "CDS"]
  
  if (length(mrnas) == 0) stop("No mRNA features found after rebuild.")
  if (length(genes) == 0) stop("No gene features found after rebuild.")
  if (length(cds3) == 0)  stop("No CDS features found after rebuild.")
  if (anyNA(mcols(mrnas)$ID)) stop("Some mRNA have NA ID.")
  if (anyNA(mcols(genes)$ID)) stop("Some genes have NA ID.")
  if (anyNA(mcols(mrnas)$Parent)) stop("Some mRNA have NA Parent (gene ID).")
  if (anyNA(mcols(cds3)$Parent)) stop("Some CDS have NA Parent (mRNA ID).")
  
  cds_by_tx <- split(cds3, as.character(mcols(cds3)$Parent))
  mrna_id <- as.character(mcols(mrnas)$ID)
  
  missing_tx <- setdiff(mrna_id, names(cds_by_tx))
  if (length(missing_tx) > 0) {
    stop("Some mRNAs have no CDS children: ", paste(head(missing_tx, 20), collapse = ", "))
  }
  
  mrnas_new <- mrnas
  for (i in seq_along(mrnas_new)) {
    txi <- mrna_id[i]
    r <- range(cds_by_tx[[txi]])
    if (length(unique(seqnames(cds_by_tx[[txi]]))) != 1L) stop("CDS spans multiple seqnames for mRNA: ", txi)
    if (length(unique(as.character(strand(cds_by_tx[[txi]])))) != 1L) stop("CDS spans multiple strands for mRNA: ", txi)
    ranges(mrnas_new)[i] <- ranges(r)
    seqnames(mrnas_new)[i] <- seqnames(r)
    strand(mrnas_new)[i] <- strand(r)
  }
  
  mrna_by_gene <- split(mrnas_new, as.character(mcols(mrnas_new)$Parent))
  gene_id <- as.character(mcols(genes)$ID)
  
  missing_gene <- setdiff(gene_id, names(mrna_by_gene))
  if (length(missing_gene) > 0) {
    stop("Some genes have no mRNA children: ", paste(head(missing_gene, 20), collapse = ", "))
  }
  
  genes_new <- genes
  for (i in seq_along(genes_new)) {
    gi <- gene_id[i]
    r <- range(mrna_by_gene[[gi]])
    if (length(unique(seqnames(mrna_by_gene[[gi]]))) != 1L) stop("mRNA spans multiple seqnames for gene: ", gi)
    if (length(unique(as.character(strand(mrna_by_gene[[gi]])))) != 1L) stop("mRNA spans multiple strands for gene: ", gi)
    ranges(genes_new)[i] <- ranges(r)
    seqnames(genes_new)[i] <- seqnames(r)
    strand(genes_new)[i] <- strand(r)
  }
  
  other <- gr3[!(type3 %in% c("gene", "mRNA"))]
  out <- GenomicRanges::sort(c(other, mrnas_new, genes_new))
  
  out
}

validate_helixer_stripped <- function(before, after) {
  stopifnot(inherits(before, "GRanges"), inherits(after, "GRanges"))
  
  req_cols <- c("type", "ID")
  missing_cols <- setdiff(req_cols, colnames(mcols(after)))
  if (length(missing_cols) > 0) {
    stop("After object is missing required mcols: ", paste(missing_cols, collapse = ", "))
  }
  
  # 1) No missing types (this is what bit you)
  if (anyNA(mcols(after)$type)) {
    bad_n <- sum(is.na(mcols(after)$type))
    stop("After object has NA in 'type' for ", bad_n, " rows. GFF is invalid.")
  }
  
  # 2) No UTR features remain
  utr_types <- c("five_prime_UTR", "three_prime_UTR", "UTR")
  bad <- intersect(unique(as.character(mcols(after)$type)), utr_types)
  if (length(bad) > 0) stop("UTR types still present: ", paste(bad, collapse = ", "))
  
  # 3) Must have CDS and exon
  n_cds  <- sum(as.character(mcols(after)$type) == "CDS")
  n_exon <- sum(as.character(mcols(after)$type) == "exon")
  if (n_cds == 0) stop("No CDS features present after stripping.")
  if (n_exon == 0) stop("No exon features present after rebuilding.")
  
  # 4) Exon count must match CDS count (because we copy 1:1)
  if (n_exon != n_cds) {
    stop(sprintf("Exon count (%d) != CDS count (%d).", n_exon, n_cds))
  }
  
  # 5) Exons must have Parent and it must not be NA
  if (!("Parent" %in% colnames(mcols(after)))) stop("After object lacks 'Parent' column.")
  ex <- after[as.character(mcols(after)$type) == "exon"]
  if (anyNA(mcols(ex)$Parent)) stop("Some exon rows have NA Parent.")
  
  # 6) Exon coordinates must equal CDS coordinates when keyed by transcript Parent
  cds <- after[as.character(mcols(after)$type) == "CDS"]
  if (anyNA(mcols(cds)$Parent)) stop("Some CDS rows have NA Parent (cannot validate).")
  
  cds_sig <- paste(seqnames(cds), start(cds), end(cds), strand(cds), mcols(cds)$Parent, sep=":")
  ex_sig  <- paste(seqnames(ex),  start(ex),  end(ex),  strand(ex),  mcols(ex)$Parent,  sep=":")
  
  if (!setequal(cds_sig, ex_sig)) stop("Exon ranges do not match CDS ranges (by transcript Parent).")
  
  invisible(TRUE)
}



# Editing 


get_mrna_id_from_gene <- function(gr, gene_id) {
  type <- as.character(mcols(gr)$type)
  if (!("ID" %in% colnames(mcols(gr))) || !("Parent" %in% colnames(mcols(gr))) || !("type" %in% colnames(mcols(gr))))
    stop("Need mcols: ID, Parent, type")
  
  mrna <- gr[type == "mRNA" & as.character(mcols(gr)$Parent) == gene_id]
  if (length(mrna) == 0) stop("No mRNA found for gene: ", gene_id)
  if (length(mrna) > 1)  stop("More than one mRNA for gene (expected 1): ", gene_id)
  
  as.character(mcols(mrna)$ID)
}

get_cds_for_gene <- function(gr, gene_id) {
  tx <- get_mrna_id_from_gene(gr, gene_id)
  type <- as.character(mcols(gr)$type)
  cds <- gr[type == "CDS" & as.character(mcols(gr)$Parent) == tx]
  if (length(cds) == 0) stop("No CDS found for gene: ", gene_id)
  cds
}

add_manual_tx_with_cds_union <- function(gr, gene_id, cds_union, source_value = "manual") {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  type <- as.character(mcols(gr)$type)
  
  gene <- gr[type == "gene" & as.character(mcols(gr)$ID) == gene_id]
  if (length(gene) == 0) stop("Gene not found: ", gene_id)
  if (length(gene) > 1)  stop("Multiple gene features with same ID: ", gene_id)
  
  if (length(cds_union) == 0) stop("cds_union is empty.")
  
  # Ensure cds_union is on a single seqname/strand
  if (length(unique(seqnames(cds_union))) != 1L) stop("cds_union spans multiple seqnames.")
  if (length(unique(as.character(strand(cds_union)))) != 1L) stop("cds_union spans multiple strands.")
  
  # Create a new transcript ID under this gene
  tx_id <- paste0(gene_id, ".manual1")
  
  # Create the mRNA feature spanning the union
  tx_range <- range(cds_union)
  
  mrna <- tx_range
  mcols(mrna) <- S4Vectors::DataFrame(
    source = source_value,
    type   = "mRNA",
    score  = NA,
    phase  = NA,
    ID     = tx_id,
    Parent = gene_id
  )
  
  # CDS children under tx
  new_cds <- cds_union
  mcols(new_cds) <- S4Vectors::DataFrame(
    source = source_value,
    type   = "CDS",
    score  = NA,
    phase  = 0,  # placeholder; set properly later if needed
    ID     = paste0(tx_id, ".CDS.", seq_along(new_cds)),
    Parent = tx_id
  )
  
  # matching exons for browser friendliness
  new_exon <- new_cds
  mcols(new_exon)$type <- "exon"
  mcols(new_exon)$phase <- NA
  mcols(new_exon)$ID <- paste0(tx_id, ".exon.", seq_along(new_exon))
  
  out <- GenomicRanges::sort(c(gr, mrna, new_cds, new_exon))
  out
}

drop_transcripts <- function(gr, tx_ids) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  tx_ids <- unique(tx_ids)
  type <- as.character(mcols(gr)$type)
  
  # strict: transcripts must exist as mRNA
  is_tx <- type == "mRNA" & as.character(mcols(gr)$ID) %in% tx_ids
  found <- as.character(mcols(gr)$ID[is_tx])
  missing <- setdiff(tx_ids, found)
  if (length(missing) > 0) stop("Transcript IDs not found as type=='mRNA': ", paste(missing, collapse = ", "))
  
  # remove the transcript rows and all descendants (anything whose Parent traces to these tx IDs)
  to_remove <- tx_ids
  repeat {
    parent_vals <- as.character(mcols(gr)$Parent)
    child_ids <- as.character(mcols(gr)$ID)[parent_vals %in% to_remove]
    child_ids <- child_ids[!is.na(child_ids)]
    new_ids <- setdiff(child_ids, to_remove)
    if (length(new_ids) == 0) break
    to_remove <- c(to_remove, new_ids)
  }
  
  gr[!(as.character(mcols(gr)$ID) %in% to_remove)]
}

trim_gene_to_children <- function(gr, gene_id) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  type <- as.character(mcols(gr)$type)
  
  gene_idx <- which(type == "gene" & as.character(mcols(gr)$ID) == gene_id)
  if (length(gene_idx) != 1) stop("Expected exactly 1 gene row for: ", gene_id)
  
  # remaining mRNAs under this gene
  mrna_idx <- which(type == "mRNA" & as.character(mcols(gr)$Parent) == gene_id)
  if (length(mrna_idx) == 0) stop("No mRNA children remain for gene: ", gene_id)
  
  r <- range(gr[mrna_idx])
  
  gr_out <- gr
  ranges(gr_out)[gene_idx] <- ranges(r)
  seqnames(gr_out)[gene_idx] <- seqnames(r)
  strand(gr_out)[gene_idx] <- strand(r)
  
  GenomicRanges::sort(gr_out)
}


inherit_mrna_metadata <- function(gr, from_tx_id, to_tx_id, cols = NULL) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID")
  
  type <- as.character(mcols(gr)$type)
  
  from_idx <- which(type == "mRNA" & as.character(mcols(gr)$ID) == from_tx_id)
  to_idx   <- which(type == "mRNA" & as.character(mcols(gr)$ID) == to_tx_id)
  
  if (length(from_idx) != 1) stop("Expected exactly 1 from mRNA: ", from_tx_id)
  if (length(to_idx)   != 1) stop("Expected exactly 1 to mRNA: ", to_tx_id)
  
  mc <- mcols(gr)
  
  if (is.null(cols)) {
    # default: copy everything except core identity/structure fields
    cols <- setdiff(colnames(mc), c("ID","Parent","type","source","score","phase"))
  } else {
    missing <- setdiff(cols, colnames(mc))
    if (length(missing) > 0) stop("Requested cols not present in mcols: ", paste(missing, collapse = ", "))
  }
  
  for (cc in cols) {
    mc[to_idx, cc] <- mc[from_idx, cc]
  }
  
  mcols(gr) <- mc
  gr
}

# make_manual_model_from_union <- function(gr,
#                                          gene_base,
#                                          drop_overlap_with,
#                                          merge_with,
#                                          drop_genes_after = character(),
#                                          manual_tag = "manual1",
#                                          source_value = "manual",
#                                          inherit_mrna_cols = NULL) {
#   stopifnot(inherits(gr, "GRanges"))
#   if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
#     stop("Need mcols: type, ID, Parent")
#   
#   merge_with <- unique(merge_with)
#   drop_overlap_with <- unique(drop_overlap_with)
#   if (length(drop_overlap_with) != 1) stop("drop_overlap_with must be length 1 (a single gene ID).")
#   
#   manual_tx_id <- paste0(gene_base, ".", manual_tag)
#   
#   # 1) get CDS
#   cds_base <- get_cds_for_gene(gr, gene_base)
#   cds_drop <- get_cds_for_gene(gr, drop_overlap_with)
#   
#   # 2) remove base CDS that overlap drop gene CDS
#   hits <- findOverlaps(cds_base, cds_drop, ignore.strand = FALSE)
#   drop_idx <- unique(queryHits(hits))
#   cds_base_keep <- cds_base[-drop_idx]
#   if (length(cds_base_keep) == 0) stop("All CDS from ", gene_base, " overlapped ", drop_overlap_with, "; nothing left.")
#   
#   # 3) union with merge_with CDS
#   cds_merge <- do.call(c, lapply(merge_with, function(g) get_cds_for_gene(gr, g)))
#   merged_union <- reduce(c(cds_base_keep, cds_merge), ignore.strand = FALSE)
#   
#   # 4) add manual transcript under the baseline gene
#   out <- add_manual_tx_with_cds_union(
#     gr = gr,
#     gene_id = gene_base,
#     cds_union = merged_union,
#     source_value = source_value
#   )
#   
#   # 5) optionally drop other genes entirely (e.g. helixer donors)
#   if (length(drop_genes_after) > 0) {
#     out <- drop_genes(out, drop_genes_after)
#   }
#   
#   # 6) inherit metadata from the baseline mRNA (the non-manual one under gene_base)
#   type <- as.character(mcols(out)$type)
#   tx_ids <- as.character(mcols(out)$ID[type == "mRNA" & as.character(mcols(out)$Parent) == gene_base])
#   
#   if (!(manual_tx_id %in% tx_ids)) stop("Expected manual transcript not found: ", manual_tx_id)
#   
#   baseline_tx <- setdiff(tx_ids, manual_tx_id)
#   if (length(baseline_tx) != 1) {
#     stop("Expected exactly 1 baseline mRNA under ", gene_base, " to inherit from; found: ",
#          paste(baseline_tx, collapse = ", "))
#   }
#   
#   out <- inherit_mrna_metadata(
#     gr = out,
#     from_tx_id = baseline_tx,
#     to_tx_id = manual_tx_id,
#     cols = inherit_mrna_cols
#   )
#   
#   # 7) drop all other transcripts under gene_base except the manual transcript
#   tx_to_drop <- setdiff(tx_ids, manual_tx_id)
#   if (length(tx_to_drop) > 0) {
#     out <- drop_transcripts(out, tx_to_drop)
#   }
#   
#   # 8) trim gene span to remaining children so label moves in JBrowse
#   out <- trim_gene_to_children(out, gene_base)
#   
#   out
# }


set_cds_phase_strict <- function(gr, tx_id) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent","phase") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent, phase")
  
  type <- as.character(mcols(gr)$type)
  
  cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
  if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
  
  cds <- gr[cds_idx]
  
  st <- unique(as.character(strand(cds)))
  if (length(st) != 1) stop("CDS spans multiple strands for transcript: ", tx_id)
  st <- st[1]
  
  # Transcript order
  if (st == "-") {
    o <- order(start(cds), decreasing = TRUE)
  } else {
    o <- order(start(cds), decreasing = FALSE)
  }
  cds <- cds[o]
  cds_idx <- cds_idx[o]
  
  # Strict: no overlaps among CDS segments (self-overlaps excluded)
  hits <- GenomicRanges::findOverlaps(cds, cds, ignore.strand = FALSE)
  bad <- which(queryHits(hits) != subjectHits(hits))
  if (length(bad) > 0) {
    i <- queryHits(hits)[bad[1]]
    j <- subjectHits(hits)[bad[1]]
    stop(
      "Overlapping CDS segments for transcript: ", tx_id,
      " (segment ", i, " overlaps segment ", j, ")"
    )
  }
  
  # Phase calculation
  L <- width(cds)
  n <- length(L)
  ph <- integer(n)
  ph[1] <- 0
  if (n >= 2) {
    for (i in 2:n) {
      prev_coding_mod3 <- (L[i-1] - ph[i-1]) %% 3
      ph[i] <- (3 - prev_coding_mod3) %% 3
    }
  }
  
  # Silent validation (error-only)
  if (any(!(ph %in% c(0L, 1L, 2L))))
    stop("Computed phase outside {0,1,2} for transcript: ", tx_id)
  
  coding_total <- sum(L - ph)
  if ((coding_total %% 3) != 0) {
    stop("Total coding length not divisible by 3 for transcript: ", tx_id,
         " (sum(width - phase) = ", coding_total, ")")
  }
  
  # Write back phases in computed order
  mcols(gr)$phase[cds_idx] <- ph
  gr
}


# make_manual_model_from_union <- function(gr,
#                                          gene_base,
#                                          drop_overlap_with,
#                                          merge_with,
#                                          drop_genes_after = character(),
#                                          manual_tag = "manual1",
#                                          source_value = "manual",
#                                          inherit_mrna_cols = NULL,
#                                          set_cds_phase = TRUE) {
#   stopifnot(inherits(gr, "GRanges"))
#   if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
#     stop("Need mcols: type, ID, Parent")
#   
#   # ---- local helpers (used only here) ----
#   inherit_mrna_metadata_local <- function(gr, from_tx_id, to_tx_id, cols = NULL) {
#     if (!all(c("type","ID") %in% colnames(mcols(gr))))
#       stop("Need mcols: type, ID")
#     
#     type <- as.character(mcols(gr)$type)
#     from_idx <- which(type == "mRNA" & as.character(mcols(gr)$ID) == from_tx_id)
#     to_idx   <- which(type == "mRNA" & as.character(mcols(gr)$ID) == to_tx_id)
#     
#     if (length(from_idx) != 1) stop("Expected exactly 1 from mRNA: ", from_tx_id)
#     if (length(to_idx)   != 1) stop("Expected exactly 1 to mRNA: ", to_tx_id)
#     
#     mc <- mcols(gr)
#     
#     if (is.null(cols)) {
#       cols <- setdiff(colnames(mc), c("ID","Parent","type","source","score","phase"))
#     } else {
#       missing <- setdiff(cols, colnames(mc))
#       if (length(missing) > 0) stop("Requested cols not present in mcols: ", paste(missing, collapse = ", "))
#     }
#     
#     for (cc in cols) mc[to_idx, cc] <- mc[from_idx, cc]
#     mcols(gr) <- mc
#     gr
#   }
#   
#   set_cds_phase_strict_local <- function(gr, tx_id) {
#     if (!all(c("type","ID","Parent","phase") %in% colnames(mcols(gr))))
#       stop("Need mcols: type, ID, Parent, phase")
#     
#     type <- as.character(mcols(gr)$type)
#     cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
#     if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
#     
#     cds <- gr[cds_idx]
#     
#     st <- unique(as.character(strand(cds)))
#     if (length(st) != 1) stop("CDS spans multiple strands for transcript: ", tx_id)
#     st <- st[1]
#     
#     o <- if (st == "-") order(start(cds), decreasing = TRUE) else order(start(cds), decreasing = FALSE)
#     cds <- cds[o]
#     cds_idx <- cds_idx[o]
#     
#     hits <- GenomicRanges::findOverlaps(cds, cds, ignore.strand = FALSE)
#     bad <- which(queryHits(hits) != subjectHits(hits))
#     if (length(bad) > 0) {
#       i <- queryHits(hits)[bad[1]]
#       j <- subjectHits(hits)[bad[1]]
#       stop("Overlapping CDS segments for transcript: ", tx_id, " (segment ", i, " overlaps segment ", j, ")")
#     }
#     
#     L <- width(cds)
#     n <- length(L)
#     ph <- integer(n)
#     ph[1] <- 0
#     if (n >= 2) {
#       for (i in 2:n) {
#         prev_coding_mod3 <- (L[i-1] - ph[i-1]) %% 3
#         ph[i] <- (3 - prev_coding_mod3) %% 3
#       }
#     }
#     
#     if (any(!(ph %in% c(0L, 1L, 2L))))
#       stop("Computed phase outside {0,1,2} for transcript: ", tx_id)
#     
#     coding_total <- sum(L - ph)
#     if ((coding_total %% 3) != 0) {
#       stop("Total coding length not divisible by 3 for transcript: ", tx_id,
#            " (sum(width - phase) = ", coding_total, ")")
#     }
#     
#     mcols(gr)$phase[cds_idx] <- ph
#     gr
#   }
#   
#   # ---- main logic ----
#   merge_with <- unique(merge_with)
#   drop_overlap_with <- unique(drop_overlap_with)
#   if (length(drop_overlap_with) != 1) stop("drop_overlap_with must be length 1 (a single gene ID).")
#   
#   manual_tx_id <- paste0(gene_base, ".", manual_tag)
#   
#   cds_base <- get_cds_for_gene(gr, gene_base)
#   cds_drop <- get_cds_for_gene(gr, drop_overlap_with)
#   
#   hits <- GenomicRanges::findOverlaps(cds_base, cds_drop, ignore.strand = FALSE)
#   drop_idx <- unique(queryHits(hits))
#   cds_base_keep <- cds_base[-drop_idx]
#   if (length(cds_base_keep) == 0) stop("All CDS from ", gene_base, " overlapped ", drop_overlap_with, "; nothing left.")
#   
#   cds_merge <- do.call(c, lapply(merge_with, function(g) get_cds_for_gene(gr, g)))
#   merged_union <- GenomicRanges::reduce(c(cds_base_keep, cds_merge), ignore.strand = FALSE)
#   
#   out <- add_manual_tx_with_cds_union(
#     gr = gr,
#     gene_id = gene_base,
#     cds_union = merged_union,
#     source_value = source_value
#   )
#   
#   if (length(drop_genes_after) > 0) out <- drop_genes(out, drop_genes_after)
#   
#   type <- as.character(mcols(out)$type)
#   tx_ids <- as.character(mcols(out)$ID[type == "mRNA" & as.character(mcols(out)$Parent) == gene_base])
#   
#   if (!(manual_tx_id %in% tx_ids)) stop("Expected manual transcript not found: ", manual_tx_id)
#   
#   baseline_tx <- setdiff(tx_ids, manual_tx_id)
#   if (length(baseline_tx) != 1) {
#     stop("Expected exactly 1 baseline mRNA under ", gene_base, " to inherit from; found: ",
#          paste(baseline_tx, collapse = ", "))
#   }
#   
#   out <- inherit_mrna_metadata_local(out, from_tx_id = baseline_tx, to_tx_id = manual_tx_id, cols = inherit_mrna_cols)
#   
#   tx_to_drop <- setdiff(tx_ids, manual_tx_id)
#   if (length(tx_to_drop) > 0) out <- drop_transcripts(out, tx_to_drop)
#   
#   out <- trim_gene_to_children(out, gene_base)
#   
#   if (isTRUE(set_cds_phase)) {
#     out <- set_cds_phase_strict_local(out, manual_tx_id)
#   }
#   
#   out
# }

# updated version

make_manual_model_from_union <- function(gr,
                                         gene_base,
                                         drop_overlap_with = NULL,   # NULL means "skip overlap removal"
                                         merge_with,
                                         drop_genes_after = character(),
                                         manual_tag = "manual1",
                                         source_value = "manual",
                                         inherit_mrna_cols = NULL,
                                         set_cds_phase = TRUE) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  # ---- local helpers (used only here) ----
  inherit_mrna_metadata_local <- function(gr, from_tx_id, to_tx_id, cols = NULL) {
    if (!all(c("type","ID") %in% colnames(mcols(gr))))
      stop("Need mcols: type, ID")
    
    type <- as.character(mcols(gr)$type)
    from_idx <- which(type == "mRNA" & as.character(mcols(gr)$ID) == from_tx_id)
    to_idx   <- which(type == "mRNA" & as.character(mcols(gr)$ID) == to_tx_id)
    
    if (length(from_idx) != 1) stop("Expected exactly 1 from mRNA: ", from_tx_id)
    if (length(to_idx)   != 1) stop("Expected exactly 1 to mRNA: ", to_tx_id)
    
    mc <- mcols(gr)
    
    if (is.null(cols)) {
      cols <- setdiff(colnames(mc), c("ID","Parent","type","source","score","phase"))
    } else {
      missing <- setdiff(cols, colnames(mc))
      if (length(missing) > 0) stop("Requested cols not present in mcols: ", paste(missing, collapse = ", "))
    }
    
    for (cc in cols) mc[to_idx, cc] <- mc[from_idx, cc]
    mcols(gr) <- mc
    gr
  }
  
  set_cds_phase_strict_local <- function(gr, tx_id) {
    if (!all(c("type","ID","Parent","phase") %in% colnames(mcols(gr))))
      stop("Need mcols: type, ID, Parent, phase")
    
    type <- as.character(mcols(gr)$type)
    cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
    if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
    
    cds <- gr[cds_idx]
    
    st <- unique(as.character(strand(cds)))
    if (length(st) != 1) stop("CDS spans multiple strands for transcript: ", tx_id)
    st <- st[1]
    
    o <- if (st == "-") order(start(cds), decreasing = TRUE) else order(start(cds), decreasing = FALSE)
    cds <- cds[o]
    cds_idx <- cds_idx[o]
    
    hits <- GenomicRanges::findOverlaps(cds, cds, ignore.strand = FALSE)
    bad <- which(queryHits(hits) != subjectHits(hits))
    if (length(bad) > 0) {
      i <- queryHits(hits)[bad[1]]
      j <- subjectHits(hits)[bad[1]]
      stop("Overlapping CDS segments for transcript: ", tx_id, " (segment ", i, " overlaps segment ", j, ")")
    }
    
    L <- width(cds)
    n <- length(L)
    ph <- integer(n)
    ph[1] <- 0
    if (n >= 2) {
      for (i in 2:n) {
        prev_coding_mod3 <- (L[i-1] - ph[i-1]) %% 3
        ph[i] <- (3 - prev_coding_mod3) %% 3
      }
    }
    
    if (any(!(ph %in% c(0L, 1L, 2L))))
      stop("Computed phase outside {0,1,2} for transcript: ", tx_id)
    
    coding_total <- sum(L - ph)
    if ((coding_total %% 3) != 0) {
      stop("Total coding length not divisible by 3 for transcript: ", tx_id,
           " (sum(width - phase) = ", coding_total, ")")
    }
    
    mcols(gr)$phase[cds_idx] <- ph
    gr
  }
  
  # ---- main logic ----
  merge_with <- unique(merge_with)
  
  if (!is.null(drop_overlap_with)) {
    drop_overlap_with <- unique(drop_overlap_with)
    if (length(drop_overlap_with) != 1) stop("drop_overlap_with must be a single gene ID or NULL.")
  }
  
  manual_tx_id <- paste0(gene_base, ".", manual_tag)
  
  # 1) get base CDS
  cds_base <- get_cds_for_gene(gr, gene_base)
  cds_base_keep <- cds_base
  
  # 2) optionally remove base CDS that overlap another gene's CDS
  if (!is.null(drop_overlap_with)) {
    cds_drop <- get_cds_for_gene(gr, drop_overlap_with)
    hits <- GenomicRanges::findOverlaps(cds_base, cds_drop, ignore.strand = FALSE)
    drop_idx <- unique(queryHits(hits))
    cds_base_keep <- cds_base[-drop_idx]
    if (length(cds_base_keep) == 0) stop("All CDS from ", gene_base, " overlapped ", drop_overlap_with, "; nothing left.")
  }
  
  # 3) union with merge_with CDS
  cds_merge <- do.call(c, lapply(merge_with, function(g) get_cds_for_gene(gr, g)))
  merged_union <- GenomicRanges::reduce(c(cds_base_keep, cds_merge), ignore.strand = FALSE)
  
  # 4) add manual transcript under the baseline gene
  out <- add_manual_tx_with_cds_union(
    gr = gr,
    gene_id = gene_base,
    cds_union = merged_union,
    source_value = source_value
  )
  
  # 5) optionally drop other genes entirely (e.g. helixer donors)
  if (length(drop_genes_after) > 0) out <- drop_genes(out, drop_genes_after)
  
  # 6) inherit metadata from the baseline mRNA (the non-manual one under gene_base)
  type <- as.character(mcols(out)$type)
  tx_ids <- as.character(mcols(out)$ID[type == "mRNA" & as.character(mcols(out)$Parent) == gene_base])
  
  if (!(manual_tx_id %in% tx_ids)) stop("Expected manual transcript not found: ", manual_tx_id)
  
  baseline_tx <- setdiff(tx_ids, manual_tx_id)
  if (length(baseline_tx) != 1) {
    stop("Expected exactly 1 baseline mRNA under ", gene_base, " to inherit from; found: ",
         paste(baseline_tx, collapse = ", "))
  }
  
  out <- inherit_mrna_metadata_local(out, from_tx_id = baseline_tx, to_tx_id = manual_tx_id, cols = inherit_mrna_cols)
  
  # 7) drop all other transcripts under gene_base except the manual transcript
  tx_to_drop <- setdiff(tx_ids, manual_tx_id)
  if (length(tx_to_drop) > 0) out <- drop_transcripts(out, tx_to_drop)
  
  # 8) trim gene span to remaining children so label moves in JBrowse
  out <- trim_gene_to_children(out, gene_base)
  
  # 9) set CDS phases for the manual transcript (strict)
  if (isTRUE(set_cds_phase)) out <- set_cds_phase_strict_local(out, manual_tx_id)
  
  out
}


update_coord_in_parent <- function(gr, seqname, parent_id, old_coord, new_coord,
                                   types = c("CDS","exon"),
                                   allow_many = FALSE) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  type <- as.character(mcols(gr)$type)
  
  keep <- as.character(seqnames(gr)) == seqname &
    as.character(mcols(gr)$Parent) == parent_id &
    type %in% types
  
  idx <- which(keep & (start(gr) == old_coord | end(gr) == old_coord))
  
  if (length(idx) == 0) stop("No matching features found for parent=", parent_id, " at coord=", old_coord)
  
  if (!allow_many) {
    if (length(idx) != 2) {
      df <- as.data.frame(gr[idx])[, c("seqnames","start","end","strand","source","type","phase","ID","Parent"), drop = FALSE]
      stop("Expected exactly 2 matches (CDS+exon). Found ", length(idx), ".\n",
           paste(capture.output(print(df, row.names = FALSE)), collapse = "\n"))
    }
    if (!setequal(as.character(mcols(gr)$type[idx]), c("CDS","exon"))) {
      stop("Expected matches to be exactly one CDS and one exon.")
    }
  }
  
  # Update both start/end wherever the old coordinate appears
  st <- start(gr)[idx]
  en <- end(gr)[idx]
  
  st[st == old_coord] <- new_coord
  en[en == old_coord] <- new_coord
  
  # Validate intervals did not invert
  if (any(st > en)) stop("Edit would create start > end for at least one feature.")
  
  start(gr)[idx] <- st
  end(gr)[idx] <- en
  
  gr
}


drop_tx_cds_by_index <- function(gr, tx_id, drop_idx, also_drop_exon = TRUE) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  type <- as.character(mcols(gr)$type)
  
  cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
  if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
  
  cds <- gr[cds_idx]
  
  st <- unique(as.character(strand(cds)))
  if (length(st) != 1) stop("CDS spans multiple strands for transcript: ", tx_id)
  st <- st[1]
  
  # order 5'->3' in transcript space
  o <- if (st == "-") order(start(cds), decreasing = TRUE) else order(start(cds), decreasing = FALSE)
  cds_idx_ord <- cds_idx[o]
  cds_ord <- cds[o]
  
  n <- length(cds_ord)
  if (any(drop_idx < 1 | drop_idx > n)) stop("drop_idx out of range (1..", n, ").")
  
  # rows to remove: selected CDS features
  rm_cds_rows <- cds_idx_ord[drop_idx]
  
  rm_rows <- rm_cds_rows
  
  if (isTRUE(also_drop_exon)) {
    exon_idx <- which(type == "exon" & as.character(mcols(gr)$Parent) == tx_id)
    if (length(exon_idx) > 0) {
      ex <- gr[exon_idx]
      oex <- if (st == "-") order(start(ex), decreasing = TRUE) else order(start(ex), decreasing = FALSE)
      exon_idx_ord <- exon_idx[oex]
      if (length(exon_idx_ord) == n) {
        rm_rows <- c(rm_rows, exon_idx_ord[drop_idx])
      } else {
        # fallback: drop exons that exactly match the CDS ranges being removed
        cds_rm <- gr[rm_cds_rows]
        ex_sig <- paste(seqnames(ex), start(ex), end(ex), strand(ex), sep=":")
        rm_sig <- paste(seqnames(cds_rm), start(cds_rm), end(cds_rm), strand(cds_rm), sep=":")
        rm_rows <- c(rm_rows, exon_idx[ex_sig %in% rm_sig])
      }
    }
  }
  
  gr[-unique(rm_rows)]
}


make_tx_cds_span_by_index <- function(gr, tx_id, from_idx, to_idx,
                                      replace = TRUE,
                                      also_make_exon = TRUE,
                                      source_value = "manual",
                                      phase_value = NA_integer_,
                                      id_prefix = "span") {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  type <- as.character(mcols(gr)$type)
  
  cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
  if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
  
  cds <- gr[cds_idx]
  
  st <- unique(as.character(strand(cds)))
  if (length(st) != 1) stop("CDS spans multiple strands for transcript: ", tx_id)
  st <- st[1]
  
  # order CDS 5'->3' in transcript space
  o <- if (st == "-") order(start(cds), decreasing = TRUE) else order(start(cds), decreasing = FALSE)
  cds_idx_ord <- cds_idx[o]
  cds_ord <- cds[o]
  
  n <- length(cds_ord)
  if (length(from_idx) != 1 || length(to_idx) != 1) stop("from_idx and to_idx must be length 1.")
  if (from_idx < 1 || from_idx > n || to_idx < 1 || to_idx > n) stop("Index out of range (1..", n, ").")
  if (from_idx > to_idx) stop("from_idx must be <= to_idx.")
  
  first <- cds_ord[from_idx]
  last  <- cds_ord[to_idx]
  
  # phase: inherit from upstream CDS (first in transcript order)
  upstream_phase <- NA_integer_
  if ("phase" %in% colnames(mcols(gr))) {
    upstream_phase <- mcols(gr)$phase[cds_idx_ord[from_idx]]
    if (length(upstream_phase) != 1) upstream_phase <- NA_integer_
  }
  if (is.na(phase_value)) phase_value <- upstream_phase
  
  if (st == "-") {
    new_start <- start(last)
    new_end   <- end(first)
  } else {
    new_start <- start(first)
    new_end   <- end(last)
  }
  
  if (length(unique(seqnames(c(first, last)))) != 1L) stop("Selected CDS span multiple seqnames.")
  if (new_start > new_end) stop("Computed start > end (unexpected).")
  
  new_cds <- GenomicRanges::GRanges(
    seqnames = seqnames(first),
    ranges   = IRanges::IRanges(start = new_start, end = new_end),
    strand   = strand(first)
  )
  
  new_id <- paste0(tx_id, ".CDS.", id_prefix, ".", from_idx, "_", to_idx)
  
  mcols(new_cds) <- S4Vectors::DataFrame(
    source = source_value,
    type   = "CDS",
    score  = NA,
    phase  = phase_value,
    ID     = new_id,
    Parent = tx_id
  )
  
  add_rows <- new_cds
  
  if (isTRUE(also_make_exon)) {
    new_exon <- new_cds
    mcols(new_exon)$type  <- "exon"
    mcols(new_exon)$phase <- NA
    mcols(new_exon)$ID    <- sub("\\.CDS\\.", ".exon.", new_id)
    add_rows <- c(add_rows, new_exon)
  }
  
  if (isTRUE(replace)) {
    rm_rows <- cds_idx_ord[from_idx:to_idx]
    
    if (isTRUE(also_make_exon)) {
      exon_idx <- which(type == "exon" & as.character(mcols(gr)$Parent) == tx_id)
      if (length(exon_idx) > 0) {
        ex <- gr[exon_idx]
        oex <- if (st == "-") order(start(ex), decreasing = TRUE) else order(start(ex), decreasing = FALSE)
        exon_idx_ord <- exon_idx[oex]
        
        if (length(exon_idx_ord) == n) {
          rm_rows <- c(rm_rows, exon_idx_ord[from_idx:to_idx])
        } else {
          # fallback: drop exons matching ranges of removed CDS
          cds_rm <- gr[cds_idx_ord[from_idx:to_idx]]
          ex_sig <- paste(seqnames(ex), start(ex), end(ex), strand(ex), sep=":")
          rm_sig <- paste(seqnames(cds_rm), start(cds_rm), end(cds_rm), strand(cds_rm), sep=":")
          rm_rows <- c(rm_rows, exon_idx[ex_sig %in% rm_sig])
        }
      }
    }
    
    gr <- gr[-unique(rm_rows)]
  }
  
  GenomicRanges::sort(c(gr, add_rows))
}



replace_gene_terminal_cds_from_gene <- function(gr,
                                                target_gene_id,
                                                donor_gene_id,
                                                which = c("first","last"),
                                                also_replace_exon = TRUE,
                                                source_value = "manual",
                                                set_cds_phase = FALSE,
                                                update_parent_coords = TRUE) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  which <- match.arg(which)
  
  trim_tx_to_cds <- function(gr, tx_id) {
    type <- as.character(mcols(gr)$type)
    
    tx_idx <- which(type == "mRNA" & as.character(mcols(gr)$ID) == tx_id)
    if (length(tx_idx) != 1) stop("Expected exactly 1 mRNA row for: ", tx_id)
    
    cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
    if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
    
    cds <- gr[cds_idx]
    if (length(unique(seqnames(cds))) != 1L) stop("CDS spans multiple seqnames for tx: ", tx_id)
    if (length(unique(as.character(strand(cds)))) != 1L) stop("CDS spans multiple strands for tx: ", tx_id)
    
    r <- range(cds)
    
    gr_out <- gr
    ranges(gr_out)[tx_idx]  <- ranges(r)
    seqnames(gr_out)[tx_idx] <- seqnames(r)
    strand(gr_out)[tx_idx] <- strand(r)
    
    gr_out
  }
  
  target_tx <- get_mrna_id_from_gene(gr, target_gene_id)
  donor_tx  <- get_mrna_id_from_gene(gr, donor_gene_id)
  
  type <- as.character(mcols(gr)$type)
  
  # --- target CDS order (5'->3') ---
  t_cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == target_tx)
  if (length(t_cds_idx) == 0) stop("No CDS found for target transcript: ", target_tx)
  t_cds <- gr[t_cds_idx]
  t_st <- unique(as.character(strand(t_cds)))
  if (length(t_st) != 1) stop("Target CDS spans multiple strands: ", target_tx)
  t_st <- t_st[1]
  t_o <- if (t_st == "-") order(start(t_cds), decreasing = TRUE) else order(start(t_cds), decreasing = FALSE)
  t_cds_idx_ord <- t_cds_idx[t_o]
  t_n <- length(t_cds_idx_ord)
  t_pick <- if (which == "first") 1 else t_n
  
  # phase to keep (avoid export warning)
  target_phase <- NA_integer_
  if ("phase" %in% colnames(mcols(gr))) {
    target_phase <- mcols(gr)$phase[t_cds_idx_ord[t_pick]]
  }
  
  # --- donor CDS order (5'->3') ---
  d_cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == donor_tx)
  if (length(d_cds_idx) == 0) stop("No CDS found for donor transcript: ", donor_tx)
  d_cds <- gr[d_cds_idx]
  d_st <- unique(as.character(strand(d_cds)))
  if (length(d_st) != 1) stop("Donor CDS spans multiple strands: ", donor_tx)
  d_st <- d_st[1]
  d_o <- if (d_st == "-") order(start(d_cds), decreasing = TRUE) else order(start(d_cds), decreasing = FALSE)
  d_cds_ord <- d_cds[d_o]
  d_pick <- if (which == "first") 1 else length(d_cds_ord)
  donor_seg <- d_cds_ord[d_pick]
  
  # sanity: must match target seqname/strand
  if (as.character(strand(donor_seg)) != t_st)
    stop("Target and donor strands differ: target=", t_st, " donor=", as.character(strand(donor_seg)))
  if (as.character(seqnames(donor_seg)) != as.character(seqnames(t_cds[1])))
    stop("Target and donor seqnames differ.")
  
  # 1) drop terminal CDS (and exon)
  gr2 <- drop_tx_cds_by_index(
    gr = gr,
    tx_id = target_tx,
    drop_idx = t_pick,
    also_drop_exon = also_replace_exon
  )
  
  # 2) add donor segment as CDS under target transcript (and exon)
  new_cds <- donor_seg
  mcols(new_cds) <- S4Vectors::DataFrame(
    source = source_value,
    type   = "CDS",
    score  = NA,
    phase  = target_phase,
    ID     = paste0(target_tx, ".CDS.repl.", which, ".", donor_gene_id),
    Parent = target_tx
  )
  
  add_rows <- new_cds
  
  if (isTRUE(also_replace_exon)) {
    new_exon <- new_cds
    mcols(new_exon)$type  <- "exon"
    mcols(new_exon)$phase <- NA
    mcols(new_exon)$ID    <- paste0(target_tx, ".exon.repl.", which, ".", donor_gene_id)
    add_rows <- c(add_rows, new_exon)
  }
  
  out <- GenomicRanges::sort(c(gr2, add_rows))
  
  # 3) update parent coords: mRNA then gene
  if (isTRUE(update_parent_coords)) {
    out <- trim_tx_to_cds(out, target_tx)
    out <- trim_gene_to_children(out, target_gene_id)
  }
  
  if (isTRUE(set_cds_phase)) {
    out <- set_cds_phase_strict(out, tx_id = target_tx)
  }
  
  out
}


# Edit a single CDS segment (and matching exon) by gene ID and CDS order (5'->3' in transcript space).
# new_start/new_end are GENOMIC coordinates (start <= end on the reference).
# cds_order is 1..N after ordering CDS 5'->3' (strand-aware).
set_gene_cds_terminal <- function(gr,
                                  gene_id,
                                  cds_order,
                                  new_start = NULL,
                                  new_end   = NULL,
                                  also_edit_exon = TRUE,
                                  update_parent_coords = TRUE,
                                  set_cds_phase = FALSE,
                                  check_adjacent_overlap = TRUE) {
  stopifnot(inherits(gr, "GRanges"))
  if (!all(c("type","ID","Parent") %in% colnames(mcols(gr))))
    stop("Need mcols: type, ID, Parent")
  
  if (xor(is.null(new_start), is.null(new_end)) == FALSE)
    stop("Set exactly one of new_start or new_end (and leave the other NULL).")
  
  # local helper: update transcript span to its CDS range
  trim_tx_to_cds_local <- function(gr, tx_id) {
    type <- as.character(mcols(gr)$type)
    
    tx_idx <- which(type == "mRNA" & as.character(mcols(gr)$ID) == tx_id)
    if (length(tx_idx) != 1) stop("Expected exactly 1 mRNA row for: ", tx_id)
    
    cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
    if (length(cds_idx) == 0) stop("No CDS found for transcript: ", tx_id)
    
    cds <- gr[cds_idx]
    if (length(unique(seqnames(cds))) != 1L) stop("CDS spans multiple seqnames for tx: ", tx_id)
    if (length(unique(as.character(strand(cds)))) != 1L) stop("CDS spans multiple strands for tx: ", tx_id)
    
    r <- range(cds)
    
    gr_out <- gr
    ranges(gr_out)[tx_idx]   <- ranges(r)
    seqnames(gr_out)[tx_idx] <- seqnames(r)
    strand(gr_out)[tx_idx]   <- strand(r)
    
    gr_out
  }
  
  tx_id <- get_mrna_id_from_gene(gr, gene_id)
  
  type <- as.character(mcols(gr)$type)
  cds_idx <- which(type == "CDS" & as.character(mcols(gr)$Parent) == tx_id)
  if (length(cds_idx) == 0) stop("No CDS found for gene: ", gene_id, " (tx: ", tx_id, ")")
  
  cds <- gr[cds_idx]
  st <- unique(as.character(strand(cds)))
  if (length(st) != 1) stop("CDS spans multiple strands for transcript: ", tx_id)
  st <- st[1]
  
  # order 5'->3' in transcript space
  o <- if (st == "-") order(start(cds), decreasing = TRUE) else order(start(cds), decreasing = FALSE)
  cds_idx_ord <- cds_idx[o]
  cds_ord <- gr[cds_idx_ord]
  
  n <- length(cds_ord)
  if (length(cds_order) != 1) stop("cds_order must be length 1.")
  if (cds_order < 1 || cds_order > n) stop("cds_order out of range (1..", n, ").")
  
  pick_row <- cds_idx_ord[cds_order]
  
  old_start <- start(gr)[pick_row]
  old_end   <- end(gr)[pick_row]
  
  # apply edit
  new_s <- old_start
  new_e <- old_end
  if (!is.null(new_start)) new_s <- as.integer(new_start)
  if (!is.null(new_end))   new_e <- as.integer(new_end)
  
  if (is.na(new_s) || is.na(new_e)) stop("new_start/new_end must be non-NA integers.")
  if (new_s > new_e) stop("Edit would create start > end for CDS.")
  
  start(gr)[pick_row] <- new_s
  end(gr)[pick_row]   <- new_e
  
  # also edit matching exon (same Parent + exact old range)
  if (isTRUE(also_edit_exon)) {
    exon_idx <- which(type == "exon" & as.character(mcols(gr)$Parent) == tx_id &
                        start(gr) == old_start & end(gr) == old_end)
    if (length(exon_idx) == 0) {
      stop("No matching exon found to edit (expected exon with same old range as CDS).")
    }
    if (length(exon_idx) > 1) {
      df <- as.data.frame(gr[exon_idx])[, c("seqnames","start","end","strand","source","type","phase","ID","Parent"), drop = FALSE]
      stop("Multiple matching exons found for old CDS range.\n",
           paste(capture.output(print(df, row.names = FALSE)), collapse = "\n"))
    }
    
    start(gr)[exon_idx] <- new_s
    end(gr)[exon_idx]   <- new_e
  }
  
  # optional: guard against creating overlaps with adjacent CDS segments (same tx)
  if (isTRUE(check_adjacent_overlap)) {
    # recompute ordered CDS after edit
    cds2 <- gr[cds_idx_ord]
    # find overlaps among CDS segments (ignore self)
    hits <- GenomicRanges::findOverlaps(cds2, cds2, ignore.strand = FALSE)
    bad <- which(queryHits(hits) != subjectHits(hits))
    if (length(bad) > 0) {
      i <- queryHits(hits)[bad[1]]
      j <- subjectHits(hits)[bad[1]]
      stop("Edit created overlapping CDS segments for tx: ", tx_id,
           " (ordered segments ", i, " and ", j, " overlap).")
    }
  }
  
  # update mRNA + gene spans
  if (isTRUE(update_parent_coords)) {
    gr <- trim_tx_to_cds_local(gr, tx_id)
    gr <- trim_gene_to_children(gr, gene_id)
  }
  
  # optional: recompute phases for the transcript (strict)
  if (isTRUE(set_cds_phase)) {
    gr <- set_cds_phase_strict(gr, tx_id = tx_id)
  }
  
  GenomicRanges::sort(gr)
}

# Examples:
# gr2 <- set_gene_cds_terminal(gr, "gene123", cds_order = 1, new_start = 100012)
# gr3 <- set_gene_cds_terminal(gr, "gene123", cds_order = 5, new_end   = 100999, set_cds_phase = TRUE)


find_super_ids <- function(gr) {
  ids <- as.character(mcols(gr)$ID)
  type <- as.character(mcols(gr)$type)
  unique(ids[!is.na(ids) & type == "gene" & grepl("^_SUPER_", ids)])
}

make_super_rename_map <- function(gr_super, gr_all, offset = 100L) {
  super_ids <- find_super_ids(gr_super)
  if (length(super_ids) == 0) {
    return(setNames(character(0), character(0)))
  }
  
  all_ids <- as.character(mcols(gr_all)$ID)
  all_types <- as.character(mcols(gr_all)$type)
  
  funcg_gene_ids <- unique(all_ids[
    !is.na(all_ids) &
      all_types == "gene" &
      grepl("^FUNCG[0-9]+$", all_ids)
  ])
  
  if (length(funcg_gene_ids) == 0) {
    stop("No FUNCG gene IDs found in gr_all")
  }
  
  max_n <- max(as.integer(sub("^FUNCG0*", "", funcg_gene_ids)))
  start_n <- max_n + as.integer(offset)
  
  new_ids <- sprintf("FUNCG%011d", seq(from = start_n, length.out = length(super_ids)))
  
  stats::setNames(new_ids, super_ids)
}

rename_super_prefix <- function(gr, old_gene, new_gene) {
  cols <- mcols(gr)
  
  esc <- function(x) gsub("([][{}()+*^$.|\\\\?])", "\\\\\\1", x)
  
  replace_prefix <- function(x, old, new) {
    if (is.null(x)) return(x)
    x <- as.character(x)
    sub(paste0("^", esc(old)), new, x)
  }
  
  replace_parent_prefix <- function(x, old, new) {
    if (is.null(x)) return(x)
    x <- as.character(x)
    
    vapply(x, function(one) {
      if (is.na(one) || one == "") return(one)
      parts <- trimws(strsplit(one, ",", fixed = TRUE)[[1]])
      parts <- sub(paste0("^", esc(old)), new, parts)
      paste(parts, collapse = ",")
    }, character(1))
  }
  
  if ("ID" %in% names(cols)) {
    cols$ID <- replace_prefix(cols$ID, old_gene, new_gene)
  }
  if ("Parent" %in% names(cols)) {
    cols$Parent <- replace_parent_prefix(cols$Parent, old_gene, new_gene)
  }
  if ("Name" %in% names(cols)) {
    cols$Name <- replace_prefix(cols$Name, old_gene, new_gene)
  }
  
  mcols(gr) <- cols
  gr
}

assert_no_super_left <- function(gr, label = deparse(substitute(gr))) {
  ids <- as.character(mcols(gr)$ID)
  parents <- as.character(mcols(gr)$Parent)
  names_col <- if ("Name" %in% names(mcols(gr))) as.character(mcols(gr)$Name) else rep(NA_character_, length(gr))
  
  bad <- grepl("_SUPER_", ids) |
    grepl("_SUPER_", parents) |
    grepl("_SUPER_", names_col)
  
  bad[is.na(bad)] <- FALSE
  
  if (any(bad)) {
    print(as.data.frame(gr[bad]))
    stop("Still found _SUPER_ entries in ", label)
  }
  
  invisible(TRUE)
}

rename_remaining_super_genes <- function(gr_super, gr_all, offset = 100L, verbose = TRUE) {
  super_map <- make_super_rename_map(
    gr_super = gr_super,
    gr_all = gr_all,
    offset = offset
  )
  
  gr_out <- gr_super
  
  if (length(super_map) == 0) {
    if (isTRUE(verbose)) message("No remaining _SUPER_ genes found.")
    return(list(gr = gr_out, map = super_map))
  }
  
  for (old_id in names(super_map)) {
    gr_out <- rename_super_prefix(
      gr = gr_out,
      old_gene = old_id,
      new_gene = super_map[[old_id]]
    )
  }
  
  assert_no_super_left(gr_out, "renamed SUPER subset")
  
  if (isTRUE(verbose)) {
    message("Renamed ", length(super_map), " _SUPER_ genes:")
    print(super_map)
  }
  
  list(gr = gr_out, map = super_map)
}

fix_parent_column <- function(gr) {
  if (!"Parent" %in% names(mcols(gr))) return(gr)
  
  p <- as.character(mcols(gr)$Parent)
  typ <- as.character(mcols(gr)$type)
  
  out <- vector("list", length(gr))
  
  for (i in seq_along(out)) {
    if (typ[i] == "gene") {
      out[[i]] <- character(0)
    } else {
      val <- p[i]
      if (is.na(val) || val == "" || val == ".") {
        out[[i]] <- character(0)
      } else {
        out[[i]] <- trimws(strsplit(val, ",", fixed = TRUE)[[1]])
      }
    }
  }
  
  mcols(gr)$Parent <- IRanges::CharacterList(out)
  gr
}
