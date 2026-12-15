library(rtracklayer)
library(GenomicRanges)
library(Biostrings)
library(Rsamtools)
library(dplyr)
library(readr)

## helper: flatten CharacterList Parent column to a simple character vector
parent_vec <- function(x) {
  vapply(x, function(y) if (length(y)) y[1] else NA_character_, character(1))
}

## helper: make labels safe for FASTA + Newick (avoid ':' and other separators)
sanitize_label <- function(x) {
  x <- gsub("[[:space:]:,();]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  make.unique(x)
}

## helper: read aligned fasta, strip gaps and any non-DNA characters, prefix names, sanitize
read_ungapped_fasta <- function(fa, prefix = "westerdahl|") {
  if (!file.exists(fa)) return(DNAStringSet())
  
  x_raw <- readDNAStringSet(fa)
  
  ## keep only IUPAC DNA letters
  seq_clean <- gsub("[^ACGTNacgtn]", "", as.character(x_raw))
  
  x <- DNAStringSet(seq_clean)
  names(x) <- sanitize_label(paste0(prefix, names(x_raw)))
  
  x
}

## flanking list (stable IDs used only for plotting)
flank <- read_csv(
  "final_data/flanking_genes.csv",
  col_names = c("hap_tag", "gene_id", "label"),
  col_types = "ccc"
)

## one function to process a haplotype
process_hap <- function(pfam_file, gff_file, fasta_file, hap_label, flank_tbl) {
  
  ## read Pfam annotation and main GFF
  pfam  <- import(pfam_file)
  helix <- import(gff_file)
  
  ## keep only gene features from main
  genes <- helix[helix$type == "gene"]
  
  ## exclude CD1-like genes (e.g., Name=CD1D)
  cd1_gene_ids <- character(0)
  if ("Name" %in% names(mcols(genes))) {
    cd1_gene_ids <- genes$ID[grepl("^CD1", genes$Name, ignore.case = TRUE)]
  }
  cd1_gene_ids <- unique(na.omit(cd1_gene_ids))
  
  ## Pfam description: prefer Name if available, else ID
  pf_desc <- if (!is.null(pfam$Name)) pfam$Name else pfam$ID
  
  ## classify Pfam hits into domain classes (MHCIIB, MHCIIA, MHCI, C1)
  pfam$domain_class <- ifelse(
    grepl("MHC_II_beta", pf_desc, ignore.case = TRUE), "MHCIIB",
    ifelse(
      grepl("MHC_II_alpha|MHCIIA", pf_desc, ignore.case = TRUE), "MHCIIA",
      ifelse(
        grepl("MHC_I|MHC I", pf_desc, ignore.case = TRUE), "MHCI",
        ifelse(
          grepl("C1-set|C1", pf_desc, ignore.case = TRUE), "C1",
          NA
        )
      )
    )
  )
  
  ## overlap Pfam domains with genes
  ov <- findOverlaps(genes, pfam, ignore.strand = TRUE)
  gene_ids <- genes$ID
  
  ## for each gene: list unique domain classes that overlap it
  dom_by_gene <- tapply(
    pfam$domain_class[subjectHits(ov)],
    gene_ids[queryHits(ov)],
    function(x) sort(unique(na.omit(x)))
  )
  
  ## label domain combinations
  combo_lab <- function(x) {
    if (length(x) == 0) return(NA_character_)
    if (all(c("MHCIIB", "C1") %in% x)) return("MHCIIB+C1")
    if (all(c("MHCIIA", "C1") %in% x)) return("MHCIIA+C1")
    if (all(c("MHCI",   "C1") %in% x)) return("MHCI+C1")
    if (identical(x, "C1"))     return("C1_only")
    if (identical(x, "MHCIIB")) return("MHCIIB_only")
    if (identical(x, "MHCIIA")) return("MHCIIA_only")
    if (identical(x, "MHCI"))   return("MHCI_only")
    paste(x, collapse = "+")
  }
  
  combo <- vapply(dom_by_gene, combo_lab, character(1))
  
  ## data frame: per gene, its combo label
  df <- data.frame(
    gene_id  = names(combo),
    combo    = unname(combo),
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$combo), ]
  
  ## gene coordinates
  coords <- data.frame(
    gene_id = genes$ID,
    chr     = as.character(seqnames(genes)),
    start   = start(genes),
    end     = end(genes),
    strand  = as.character(strand(genes)),
    stringsAsFactors = FALSE
  )
  
  ## join combo info to coordinates
  gene_domains <- merge(coords, df, by = "gene_id", all.x = TRUE)
  
  ## keep only genes that have a combo label
  gene_domains <- gene_domains[!is.na(gene_domains$combo), ]
  
  ## drop CD1 genes
  if (length(cd1_gene_ids)) {
    gene_domains <- gene_domains[!gene_domains$gene_id %in% cd1_gene_ids, ]
  }
  
  ## map combo -> gene_class strings used by plotting (no ID renaming)
  combo_to_class <- function(x) {
    if (is.na(x)) return(NA_character_)
    if (x == "MHCIIB+C1") return("MHCIIB_C1set")
    if (x == "MHCIIA+C1") return("MHCIIA_C1set")
    if (x == "MHCI+C1")   return("MHCI_C1set")
    if (x == "C1_only")   return("C1set_only")
    if (x == "MHCIIB_only") return("MHCIIB_only")
    if (x == "MHCIIA_only") return("MHCIIA_only")
    if (x == "MHCI_only")   return("MHCI_only")
    x
  }
  gene_domains$gene_class <- vapply(gene_domains$combo, combo_to_class, character(1))
  
  genes_final <- gene_domains
  gene_counts <- table(genes_final$gene_class)
  
  ## subset main GFF to genes that passed the overlap filter
  keep_gene_ids <- unique(genes_final$gene_id)
  
  mrna2 <- helix[helix$type == "mRNA"]
  cds2  <- helix[helix$type == "CDS"]
  exon2 <- helix[helix$type == "exon"]
  
  mrna2_parent <- parent_vec(mrna2$Parent)
  cds2_parent  <- parent_vec(cds2$Parent)
  exon2_parent <- parent_vec(exon2$Parent)
  
  ## gene_class map: gene_id -> gene_class
  gene_class_map <- genes_final$gene_class
  names(gene_class_map) <- genes_final$gene_id
  
  ## keep genes (no renaming), add gene_class attribute
  genes_keep <- genes[genes$ID %in% keep_gene_ids]
  genes_keep$gene_class <- unname(gene_class_map[genes_keep$ID])
  
  ## keep mRNAs whose parent gene is kept; add gene_class attribute via parent gene
  mrna_idx  <- mrna2_parent %in% keep_gene_ids
  mrna_keep <- mrna2[mrna_idx]
  mrna_keep$gene_class <- unname(gene_class_map[mrna2_parent[mrna_idx]])
  
  ## build tx -> gene map for propagating to exon/CDS
  tx2gene <- mrna2_parent[mrna_idx]
  names(tx2gene) <- mrna_keep$ID
  
  ## keep exons whose parent transcript is kept; add gene_class via tx->gene
  exon_idx  <- exon2_parent %in% names(tx2gene)
  exon_keep <- exon2[exon_idx]
  exon_gene <- unname(tx2gene[exon2_parent[exon_idx]])
  exon_keep$gene_class <- unname(gene_class_map[exon_gene])
  
  ## keep CDS whose parent transcript is kept; add gene_class via tx->gene
  cds_idx  <- cds2_parent %in% names(tx2gene)
  cds_keep <- cds2[cds_idx]
  cds_gene <- unname(tx2gene[cds2_parent[cds_idx]])
  cds_keep$gene_class <- unname(gene_class_map[cds_gene])
  
  ## combine kept features
  helix_keep <- c(genes_keep, mrna_keep, exon_keep, cds_keep)
  
  ## ---- add flanking genes (genes only, for plotting) ----
  hap_tag <- if (hap_label == "hap1") "H1" else if (hap_label == "hap2") "H2" else hap_label
  flank_ids <- flank_tbl$gene_id[flank_tbl$hap_tag == hap_tag]
  
  if (length(flank_ids) > 0) {
    flank_genes <- genes[genes$ID %in% flank_ids]
    
    missing <- setdiff(flank_ids, genes$ID)
    
    if (length(missing) > 0) {
      stop(
        "Missing flanking gene IDs in ", hap_label, ": ",
        paste(missing, collapse = ", "),
        ". Are all IDs gene IDs?"
      )
    }
    
    ## label as flanking
    flank_genes$gene_class <- "flanking"
    
    ## optional display label
    id2lab <- flank_tbl$label[match(flank_genes$ID, flank_tbl$gene_id)]
    flank_genes$flank_label <- id2lab
    
    ## avoid duplicates if any already kept
    kept_gene_ids_now <- helix_keep$ID[helix_keep$type == "gene"]
    flank_genes <- flank_genes[!(flank_genes$ID %in% kept_gene_ids_now)]
    
    helix_keep <- c(helix_keep, flank_genes)
  }
  
  ## sort by genomic position
  helix_keep <- helix_keep[order(seqnames(helix_keep), start(helix_keep), end(helix_keep))]
  
  ## write filtered main GFF for plotting (original IDs preserved; gene_class added)
  out_gff <- file.path("final_data", paste0(hap_label, "_overlap_genes.gff3"))
  rtracklayer::export(helix_keep, out_gff, format = "gff3")
  
  ## inner helper: get full CDS per transcript for a given combo
  extract_full_cds_for_combo <- function(combo_name,
                                         add_N_separators = FALSE,
                                         N_len = 10) {
    
    combo_df <- genes_final[genes_final$combo == combo_name, , drop = FALSE]
    if (nrow(combo_df) == 0) return(NULL)
    
    combo_ids <- combo_df$gene_id
    
    mrna <- helix[helix$type == "mRNA"]
    cds  <- helix[helix$type == "CDS"]
    
    mrna_parent <- parent_vec(mrna$Parent)
    cds_parent  <- parent_vec(cds$Parent)
    
    tx_ids_combo <- mrna$ID[mrna_parent %in% combo_ids]
    if (length(tx_ids_combo) == 0) return(NULL)
    
    sel_idx <- cds_parent %in% tx_ids_combo
    cds_sel <- cds[sel_idx]
    cds_tx  <- cds_parent[sel_idx]
    if (length(cds_sel) == 0) return(NULL)
    
    tx2gene_local <- mrna_parent[mrna_parent %in% combo_ids]
    names(tx2gene_local) <- mrna$ID[mrna_parent %in% combo_ids]
    
    fa <- FaFile(fasta_file)
    open(fa)
    cds_seqs <- Rsamtools::getSeq(fa, cds_sel)
    close(fa)
    
    tx_ids_unique <- unique(cds_tx)
    
    sep <- paste(rep("N", N_len), collapse = "")
    
    full_cds_list <- lapply(tx_ids_unique, function(tx) {
      idx_tx <- which(cds_tx == tx)
      
      s  <- start(cds_sel)[idx_tx]
      st <- as.character(strand(cds_sel)[idx_tx[1]])
      ord <- order(s)
      if (st == "-") ord <- rev(ord)
      
      pieces <- as.character(cds_seqs[idx_tx[ord]])
      
      if (add_N_separators) {
        DNAString(paste(pieces, collapse = sep))
      } else {
        DNAString(paste0(pieces, collapse = ""))
      }
    })
    
    full_cds <- DNAStringSet(full_cds_list)
    
    gene_for_tx <- unname(tx2gene_local[tx_ids_unique])
    
    gene_match <- match(gene_for_tx, genes_final$gene_id)
    chr   <- genes_final$chr[gene_match]
    gsta  <- genes_final$start[gene_match]
    gend  <- genes_final$end[gene_match]
    gstr  <- genes_final$strand[gene_match]
    
    raw_names <- sprintf(
      "%s|%s|%s|%s|%s_%d_%d_%s",
      hap_label, combo_name, gene_for_tx, tx_ids_unique, chr, gsta, gend, gstr
    )
    names(full_cds) <- sanitize_label(raw_names)
    
    full_cds
  }
  
  list(
    genes_final        = genes_final,
    helix_subset       = helix_keep,
    gene_counts        = gene_counts,
    ## clean CDS (no Ns)
    cds_MHCIIB         = extract_full_cds_for_combo("MHCIIB+C1", add_N_separators = FALSE),
    cds_MHCIIA         = extract_full_cds_for_combo("MHCIIA+C1", add_N_separators = FALSE),
    cds_MHCI           = extract_full_cds_for_combo("MHCI+C1",   add_N_separators = FALSE),
    ## CDS with N separators between exons
    cds_MHCIIB_sep     = extract_full_cds_for_combo("MHCIIB+C1", add_N_separators = TRUE, N_len = 10),
    cds_MHCIIA_sep     = extract_full_cds_for_combo("MHCIIA+C1", add_N_separators = TRUE, N_len = 10),
    cds_MHCI_sep       = extract_full_cds_for_combo("MHCI+C1",   add_N_separators = TRUE, N_len = 10)
  )
}

## ---- run for hap1 and hap2 -----------------------------------------------

hap1 <- process_hap(
  pfam_file  = "final_data/new_hap1_pfam_sel.gff3",
  gff_file   = "final_data/bLusSve1.hap1.gff",
  fasta_file = "final_data/bLusSve1.1.hap1.fa",
  hap_label  = "hap1",
  flank_tbl  = flank
)

hap2 <- process_hap(
  pfam_file  = "final_data/new_hap2_pfam_sel.gff3",
  gff_file   = "final_data/bLusSve1.hap2.gff",
  fasta_file = "final_data/bLusSve1.1.hap2.fa",
  hap_label  = "hap2",
  flank_tbl  = flank
)

## ---- merge hap CDS with Westerdahl full-length (aligned -> ungapped) -----

west_mhciib <- read_ungapped_fasta("external_data/MHCIIB_full_length_nucleotide_manuedit.fasta")
west_mhci   <- read_ungapped_fasta("external_data/MHCI_full_length_nucleotide_manuedit.fasta")
west_mhciia <- read_ungapped_fasta("external_data/MHCIIA_full_length_nucleotide_manuedit.fasta")

## MHCIIB (clean)
if (!is.null(hap1$cds_MHCIIB) || !is.null(hap2$cds_MHCIIB) || length(west_mhciib) > 0) {
  mhciib_all <- c(
    if (!is.null(hap1$cds_MHCIIB)) hap1$cds_MHCIIB else DNAStringSet(),
    if (!is.null(hap2$cds_MHCIIB)) hap2$cds_MHCIIB else DNAStringSet(),
    west_mhciib
  )
  writeXStringSet(mhciib_all, "sequence_comparisons/bothHaps_MHCIIB_fullCDS_w_westerdahl.fa")
}

## MHCIIA (clean)
if (!is.null(hap1$cds_MHCIIA) || !is.null(hap2$cds_MHCIIA) || length(west_mhciia) > 0) {
  mhciia_all <- c(
    if (!is.null(hap1$cds_MHCIIA)) hap1$cds_MHCIIA else DNAStringSet(),
    if (!is.null(hap2$cds_MHCIIA)) hap2$cds_MHCIIA else DNAStringSet(),
    west_mhciia
  )
  writeXStringSet(mhciia_all, "sequence_comparisons/bothHaps_MHCIIA_fullCDS_w_westerdahl.fa")
}

## MHCI (clean)
if (!is.null(hap1$cds_MHCI) || !is.null(hap2$cds_MHCI) || length(west_mhci) > 0) {
  mhci_all <- c(
    if (!is.null(hap1$cds_MHCI)) hap1$cds_MHCI else DNAStringSet(),
    if (!is.null(hap2$cds_MHCI)) hap2$cds_MHCI else DNAStringSet(),
    west_mhci
  )
  writeXStringSet(mhci_all, "sequence_comparisons/bothHaps_MHCI_fullCDS_w_westerdahl.fa")
}

## ---- write versions with 10N exon separators -------------------

## MHCIIB with 10N separators
if (!is.null(hap1$cds_MHCIIB_sep) || !is.null(hap2$cds_MHCIIB_sep) || length(west_mhciib) > 0) {
  mhciib_all_sep <- c(
    if (!is.null(hap1$cds_MHCIIB_sep)) hap1$cds_MHCIIB_sep else DNAStringSet(),
    if (!is.null(hap2$cds_MHCIIB_sep)) hap2$cds_MHCIIB_sep else DNAStringSet(),
    west_mhciib
  )
  writeXStringSet(mhciib_all_sep, "sequence_comparisons/bothHaps_MHCIIB_fullCDS_w_westerdahl_Nsep10.fa")
}

## MHCIIA with 10N separators
if (!is.null(hap1$cds_MHCIIA_sep) || !is.null(hap2$cds_MHCIIA_sep) || length(west_mhciia) > 0) {
  mhciia_all_sep <- c(
    if (!is.null(hap1$cds_MHCIIA_sep)) hap1$cds_MHCIIA_sep else DNAStringSet(),
    if (!is.null(hap2$cds_MHCIIA_sep)) hap2$cds_MHCIIA_sep else DNAStringSet(),
    west_mhciia
  )
  writeXStringSet(mhciia_all_sep, "sequence_comparisons/bothHaps_MHCIIA_fullCDS_w_westerdahl_Nsep10.fa")
}

## MHCI with 10N separators
if (!is.null(hap1$cds_MHCI_sep) || !is.null(hap2$cds_MHCI_sep) || length(west_mhci) > 0) {
  mhci_all_sep <- c(
    if (!is.null(hap1$cds_MHCI_sep)) hap1$cds_MHCI_sep else DNAStringSet(),
    if (!is.null(hap2$cds_MHCI_sep)) hap2$cds_MHCI_sep else DNAStringSet(),
    west_mhci
  )
  writeXStringSet(mhci_all_sep, "sequence_comparisons/bothHaps_MHCI_fullCDS_w_westerdahl_Nsep10.fa")
}