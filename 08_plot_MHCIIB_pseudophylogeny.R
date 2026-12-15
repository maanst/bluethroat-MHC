library(ape)
library(ggtree)
library(stringr)
library(readr)
library(dplyr)
library(ggplot2)

# Read allele -> dataset table (only for MHCIIB)
from_dataset_df <- read_tsv(
  file = "external_data/allele_dataset.tsv",
  col_names = c("allele_id", "dataset"),
  show_col_types = FALSE
)

nwk <- "sequence_comparisons/nwk/MHCIIB_e2_nucleotide_extracts_AA_NJ_tree.nwk"
tr  <- read.tree(nwk)

outgroup_tip <- "westerdahl|Tgut-DAB*1045_1"
trr <- root(tr, outgroup = outgroup_tip, resolve.root = TRUE)
clean_labels <- gsub("^[\"']+|[\"']+$", "", trr$tip.label)
plot_label <- clean_labels

is_genbank <- grepl("^(MN|MF)\\d", plot_label)
is_hap     <- grepl("^hap\\d+\\|", plot_label)
# the combined version drops genbank labels
plot_label[is_genbank] <- ""

# label builder: keep field 1 and 3
make_plot_label <- function(x) {
  parts <- strsplit(x, "\\|")[[1]]
  
  if (length(parts) >= 3) {
    out <- paste(parts[c(1,3)], collapse = "_")
  } else {
    out <- x
  }
  
  out <- gsub("_+", "_", out)
  out <- gsub("^_|_$", "", out)
  
  out
}

plot_label[!is_genbank] <- vapply(
  clean_labels[!is_genbank],
  make_plot_label,
  character(1)
)

tree_df <- data.frame(
  label = clean_labels,
  stringsAsFactors = FALSE
) %>%
  left_join(from_dataset_df, by = c("label" = "allele_id")) %>%
  mutate(
    plot_label = plot_label,
    dataset = if_else(is.na(dataset) & label != outgroup_tip, "Assembly", dataset),
    dataset = if_else(is.na(dataset) & label == outgroup_tip, "Outgroup", dataset),
    dataset = factor(dataset, levels = c("Rekdal2019","Rekdal2018","Assembly","Outgroup"))
  )

branch_length <- TRUE

if (branch_length) {
  p <- ggtree(trr, layout = "circular", color = "#dedbd9") %<+% tree_df
} else {
  p <- ggtree(trr, layout = "circular", color = "#dedbd9",
              branch.length = "none") %<+% tree_df
}

marked_nodes <- c(
  1340,1540,1570,1635,1676,1778,
  1929,2010,2054,2136,2173,2238,
  2334,2396,2467,2503,2122,1448
)

tip_df <- p$data %>%
  dplyr::filter(isTip) %>%
  dplyr::mutate(has_lab = !is.na(plot_label) & plot_label != "")

arrow_len   <- 0.03
label_extra <- 0.01

tip_lab_df <- tip_df %>%
  dplyr::filter(has_lab) %>%
  dplyr::mutate(
    x_arrow_end = x + arrow_len,
    x_text      = x + arrow_len + label_extra,
    hjust_text  = ifelse(angle > 90 & angle < 270, 1, 0),
    angle_text  = ifelse(angle > 90 & angle < 270, angle + 180, angle)
  )

p +
  geom_tippoint(
    aes(fill = dataset, size = dataset),
    shape = 21, color = "#665d5f", stroke = 0.3
  ) +
  scale_size_manual(
    values = c(
      Rekdal2019 = 1,
      Rekdal2018 = 1,
      Assembly   = 1.3,
      Outgroup   = 1.3
    ),
    guide = "none"
  ) +
  scale_fill_manual(
    values = c(
      Rekdal2019 = "#c7bbbc",
      Rekdal2018 = "#ede7e4",
      Assembly   = "#3E8ED6",
      Outgroup   = "#CB7133"
    ),
    na.value = "red"
  ) +
  geom_segment(
    data = tip_lab_df,
    aes(x = x_arrow_end, y = y, xend = x, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.25,
    linetype = "dotted",
    color = "#3b3b3b"
  ) +
  geom_text(
    data = tip_lab_df,
    aes(x = x_text, y = y, label = plot_label,
        angle = angle_text, hjust = hjust_text),
    inherit.aes = FALSE,
    size = 2,
    color = "#3b3b3b"
  ) +
  geom_text2(
    aes(subset = !isTip & node %in% marked_nodes,
        label = node),
    size = 2,
    color = "#3b3b3b"
  ) +
  theme(legend.position = "none")  -> MHCIIB_2018_and_2019

# New 2019 and 2018 

# ================= MHCIIB 2018 + 2019 =================

from_dataset_df <- read_tsv(
  file = "external_data/allele_dataset.tsv",
  col_names = c("allele_id", "dataset"),
  show_col_types = FALSE
)

nwk <- "sequence_comparisons/nwk/MHCIIB_e2_nucleotide_extracts_AA_NJ_tree.nwk"
tr  <- read.tree(nwk)

outgroup_tip <- "westerdahl|Tgut-DAB*1045_1"
trr <- root(tr, outgroup = outgroup_tip, resolve.root = TRUE)

# Clean labels
clean_labels <- gsub("^[\"']+|[\"']+$", "", trr$tip.label)
plot_label <- clean_labels

# Mark GenBank labels
is_genbank <- grepl("^(MN|MF)\\d", clean_labels)
# Drop GenBank labels
plot_label[is_genbank] <- ""

# Reformat non-GenBank labels
non_genbank_idx <- which(!is_genbank)

for (i in non_genbank_idx) {
  parts <- strsplit(clean_labels[i], "\\|")[[1]]
  
  if (length(parts) >= 3) {
    plot_label[i] <- paste(parts[c(1, 3)], collapse = "_")
  } else {
    plot_label[i] <- clean_labels[i]
  }
  
  plot_label[i] <- gsub("_+", "_", plot_label[i])
  plot_label[i] <- gsub("^_|_$", "", plot_label[i])
}

# Build metadata for plotting
tree_df <- data.frame(
  label = trr$tip.label,
  clean_label = clean_labels,
  is_genbank = is_genbank,
  stringsAsFactors = FALSE
) %>%
  left_join(from_dataset_df, by = c("clean_label" = "allele_id")) %>%
  mutate(
    plot_label = plot_label,
    dataset = case_when(
      is_genbank ~ "GenBank",
      clean_label == outgroup_tip ~ "Outgroup",
      !is.na(dataset) ~ dataset,
      TRUE ~ "Assembly"
    ),
    dataset = factor(
      dataset,
      levels = c("Rekdal2019", "Rekdal2018", "Assembly", "GenBank", "Outgroup")
    ),
    label_group = if_else(is_genbank, "GenBank", "Other")
  )

branch_length <- TRUE

if (branch_length) {
  p <- ggtree(
    trr,
    layout = "circular",
    color = "#dedbd9"
  ) %<+% tree_df
} else {
  p <- ggtree(
    trr,
    layout = "circular",
    color = "#dedbd9",
    branch.length = "none"
  ) %<+% tree_df
}

marked_nodes <- c(
  1340,1540,1570,1635,1676,1778,
  1929,2010,2054,2136,2173,2238,
  2334,2396,2467,2503,2122,1448
)

# Same label layout as MHCIIB_2018
tip_lab_df <- p$data %>%
  filter(isTip, !is.na(plot_label), plot_label != "") %>%
  mutate(
    x_arrow_end = max(x) + 0.5,
    x_text      = x_arrow_end + 0.8,
    hjust_text  = ifelse(angle > 90 & angle < 270, 1, 0),
    angle_text  = ifelse(angle > 90 & angle < 270, angle + 180, angle)
  )

p +
  geom_segment(
    data = tip_lab_df,
    aes(x = x, y = y, xend = x_arrow_end, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.2,
    linetype = "solid",
    color = "#e8d9cf"
  ) +
  geom_tippoint(
    aes(fill = dataset, size = dataset),
    shape = 21, color = "#665d5f", stroke = 0.3
  ) +
  geom_text(
    data = tip_lab_df,
    aes(
      x = x_text,
      y = y,
      label = plot_label,
      angle = angle_text,
      hjust = hjust_text,
      color = label_group
    ),
    inherit.aes = FALSE,
    size = 2
  ) +
  geom_text2(
    aes(subset = !isTip & node %in% marked_nodes, label = node),
    size = 2,
    color = "#3b3b3b"
  ) +
  scale_size_manual(
    values = c(
      Rekdal2019 = 1,
      Rekdal2018 = 1,
      Assembly   = 1.3,
      GenBank    = 0.5,
      Outgroup   = 1.3
    ),
    guide = "none",
    drop = FALSE
  ) +
  scale_fill_manual(
    values = c(
      Rekdal2019 = "#c7bbbc",
      Rekdal2018 = "#ede7e4",
      Assembly   = "#3E8ED6",
      GenBank    = "#ede7e4",
      Outgroup   = "#CB7133"
    ),
    na.value = "red",
    drop = FALSE
  ) +
  scale_color_manual(
    values = c(
      GenBank = "#b5b0ae",
      Other   = "#3b3b3b"
    ),
    guide = "none"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  theme(
    legend.position = "none",
    plot.margin = margin(20, 20, 20, 20)
  ) -> MHCIIB_2018_and_2019



# ================ 2018 only ==========================

tips_2019 <- from_dataset_df |> 
  dplyr::filter(dataset == "Rekdal2019") |> 
  dplyr::pull(allele_id)

trr_no2019 <- drop.tip(trr, tip = tips_2019)

# Keep only metadata that is not Rekdal2019
from_dataset_df_no2019 <- from_dataset_df %>%
  filter(dataset != "Rekdal2019")

# Clean tip labels for plotting
clean_labels <- gsub("^[\"']+|[\"']+$", "", trr_no2019$tip.label)
plot_label <- clean_labels

# Mark GenBank labels
is_genbank <- grepl("^(MN|MF)\\d", clean_labels)

# Reformat non-GenBank labels
non_genbank_idx <- which(!is_genbank)

for (i in non_genbank_idx) {
  parts <- strsplit(clean_labels[i], "\\|")[[1]]
  
  if (length(parts) >= 3) {
    plot_label[i] <- paste(parts[c(1, 3)], collapse = "_")
  } else {
    plot_label[i] <- clean_labels[i]
  }
  
  plot_label[i] <- gsub("_+", "_", plot_label[i])
  plot_label[i] <- gsub("^_|_$", "", plot_label[i])
}

# Build metadata for tree plotting
tree_df <- data.frame(
  label = trr_no2019$tip.label,   # keep original labels for matching to ggtree
  clean_label = clean_labels,
  is_genbank = is_genbank,
  stringsAsFactors = FALSE
) %>%
  left_join(from_dataset_df_no2019, by = c("clean_label" = "allele_id")) %>%
  mutate(
    plot_label = plot_label,
    dataset = case_when(
      is_genbank ~ "GenBank",
      clean_label == outgroup_tip ~ "Outgroup",
      !is.na(dataset) ~ dataset,
      TRUE ~ "Assembly"
    ),
    dataset = factor(
      dataset,
      levels = c("Rekdal2018", "Assembly", "GenBank", "Outgroup")
    ),
    label_group = if_else(is_genbank, "GenBank", "Other")
  )

# Build tree
p_no2019 <- ggtree(
  trr_no2019,
  layout = "circular",
  color = "#dedbd9"
) %<+% tree_df

# Create connector positions from plotted tree
tip_lab_df <- p_no2019$data %>%
  filter(isTip) %>%
  mutate(
    x_arrow_end = max(x)
  )

# Create connector + label positions from plotted tree
tip_lab_df <- p_no2019$data %>%
  filter(isTip, !is.na(plot_label), plot_label != "") %>%
  filter(isTip) %>%
  mutate(
    x_arrow_end = max(x) + 0.5,
    x_text      = x_arrow_end + 0.8,
    hjust_text  = ifelse(angle > 90 & angle < 270, 1, 0),
    angle_text  = ifelse(angle > 90 & angle < 270, angle + 180, angle)
  )


p_no2019 +
  geom_segment(
    data = tip_lab_df,
    aes(x = x, y = y, xend = x_arrow_end, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.2,
    linetype = "solid",
    color = "#e8d9cf"
  ) +
  geom_tippoint(
    aes(fill = dataset, size = dataset),
    shape = 21, color = "#665d5f", stroke = 0.3
  ) +
  geom_text(
    data = tip_lab_df,
    aes(
      x = x_text,
      y = y,
      label = plot_label,
      angle = angle_text,
      hjust = hjust_text,
      color = label_group
    ),
    inherit.aes = FALSE,
    size = 2
  ) +
  scale_size_manual(
    values = c(
      Assembly   = 1.3,
      GenBank    = 0.5,
      Outgroup   = 1.3
    ),
    guide = "none",
    drop = FALSE
  ) +
  scale_fill_manual(
    values = c(
      Assembly   = "#3E8ED6",
      GenBank    = "#ede7e4",
      Outgroup   = "#CB7133"
    ),
    na.value = "red",
    drop = FALSE
  ) +
  scale_color_manual(
    values = c(
      GenBank = "#b5b0ae",
      Other   = "#3b3b3b"
    ),
    guide = "none"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  theme(legend.position = "none",
        plot.margin = margin(20, 20, 20, 20)) -> MHCIIB_2018

MHCIIB_2018
# ============ MHCI =================

# Read tree
nwk <- "sequence_comparisons/nwk/MHCI_e3_nucleotide_extracts_AA_NJ_tree.nwk"
tr <- read.tree(nwk)

# Root tree
outgroup_tip <- "westerdahl|Tgut-UA*1045_1"
trr <- root(tr, outgroup = outgroup_tip, resolve.root = TRUE)

# Clean labels
clean_labels <- gsub("^[\"']+|[\"']+$", "", trr$tip.label)
plot_label <- clean_labels

# Mark GenBank labels
is_genbank <- grepl("^(MN|MF)\\d", clean_labels)

# Reformat non-GenBank labels
non_genbank_idx <- which(!is_genbank)

for (i in non_genbank_idx) {
  parts <- strsplit(clean_labels[i], "\\|")[[1]]
  
  if (length(parts) >= 3) {
    plot_label[i] <- paste(parts[c(1, 3)], collapse = "_")
  } else {
    plot_label[i] <- clean_labels[i]
  }
  
  plot_label[i] <- gsub("_+", "_", plot_label[i])
  plot_label[i] <- gsub("^_|_$", "", plot_label[i])
}

# Build metadata for plotting
tree_df <- data.frame(
  label = trr$tip.label,
  clean_label = clean_labels,
  plot_label = plot_label,
  is_genbank = is_genbank,
  stringsAsFactors = FALSE
)

tree_df$dataset <- ifelse(
  tree_df$clean_label == outgroup_tip, "Outgroup",
  ifelse(tree_df$is_genbank, "GenBank", "Assembly")
)

tree_df$dataset <- factor(
  tree_df$dataset,
  levels = c("Assembly", "GenBank", "Outgroup")
)

tree_df$label_group <- ifelse(tree_df$is_genbank, "GenBank", "Other")

# Build tree
p <- ggtree(
  trr,
  layout = "circular",
  color = "#dedbd9"
) %<+% tree_df

# Connector positions
tip_lab_df <- p$data[p$data$isTip, ]
tip_lab_df$x_arrow_end <- max(tip_lab_df$x) + 0.5

# Plot
p +
  geom_segment(
    data = tip_lab_df,
    aes(
      x = x, y = y, xend = x_arrow_end, yend = y,
      color = label_group
    ),
    inherit.aes = FALSE,
    linewidth = 0.2,
    linetype = "solid",
    color = "#e8d9cf"
  ) +
  geom_tippoint(
    aes(fill = dataset, size = dataset),
    shape = 21, color = "#665d5f", stroke = 0.3
  ) +
  geom_tiplab(
    aes(
      label = plot_label,
      color = label_group
    ),
    offset = 0.28,
    size = 2,
    align = FALSE
  ) +
  scale_size_manual(
    values = c(
      Assembly = 1.3,
      GenBank  = 1,
      Outgroup = 1.3
    ),
    guide = "none",
    drop = FALSE
  ) +
  scale_fill_manual(
    values = c(
      Assembly = "#3E8ED6",
      GenBank  = "#ede7e4",
      Outgroup = "#CB7133"
    ),
    drop = FALSE
  ) +
  scale_color_manual(
    values = c(
      GenBank = "#b5b0ae",
      Other   = "#3b3b3b"
    ),
    guide = "none"
  ) +
  theme(legend.position = "none") -> MHCI_2018

# Connector + label positions
tip_lab_df <- p$data %>%
  filter(isTip, !is.na(plot_label), plot_label != "") %>%
  mutate(
    x_arrow_end = max(x) + 0.1,
    x_text      = x_arrow_end + 0.2,
    hjust_text  = ifelse(angle > 90 & angle < 270, 1, 0),
    angle_text  = ifelse(angle > 90 & angle < 270, angle + 180, angle)
  )

# Plot
p +
  geom_segment(
    data = tip_lab_df,
    aes(x = x, y = y, xend = x_arrow_end, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.2,
    linetype = "solid",
    color = "#e8d9cf"
  ) +
  geom_tippoint(
    aes(fill = dataset, size = dataset),
    shape = 21, color = "#665d5f", stroke = 0.3
  ) +
  geom_text(
    data = tip_lab_df,
    aes(
      x = x_text,
      y = y,
      label = plot_label,
      angle = angle_text,
      hjust = hjust_text,
      color = label_group
    ),
    inherit.aes = FALSE,
    size = 2
  ) +
  scale_size_manual(
    values = c(
      Assembly = 1.3,
      GenBank  = 1,
      Outgroup = 1.3
    ),
    guide = "none",
    drop = FALSE
  ) +
  scale_fill_manual(
    values = c(
      Assembly = "#3E8ED6",
      GenBank  = "#ede7e4",
      Outgroup = "#CB7133"
    ),
    drop = FALSE
  ) +
  scale_color_manual(
    values = c(
      GenBank = "#b5b0ae",
      Other   = "#3b3b3b"
    ),
    guide = "none"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  theme(
    legend.position = "none",
    plot.margin = margin(20, 20, 20, 20)
  ) -> MHCI_2018

# ==============================================


ggsave(
  filename = "manuscript_plots/MHCI_2018_tree.pdf",
  plot = MHCI_2018,
  height = 4,
  width = 4
)
ggsave(
  filename = "manuscript_plots/MHCI_2018_tree.png",
  plot = MHCI_2018,
  height = 4,
  width = 4
)

ggsave(
  filename = "manuscript_plots/MHCIIB_2018_tree.pdf",
  plot = MHCIIB_2018,
  height = 5,
  width = 5
)
ggsave(
  filename = "manuscript_plots/MHCIIB_2018_tree.png",
  plot = MHCIIB_2018,
  height = 5,
  width = 5
)

ggsave(
  filename = "manuscript_plots/MHCIIB_2018_and_2019_tree.pdf",
  plot = MHCIIB_2018_and_2019,
  height = 10,
  width = 10
)
ggsave(
  filename = "manuscript_plots/MHCIIB_2018_and_2019_tree.png",
  plot = MHCIIB_2018_and_2019,
  height = 10,
  width = 10
)


