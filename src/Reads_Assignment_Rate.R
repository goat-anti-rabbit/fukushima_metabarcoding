# @ Nasrin Esteki 20261130
#Purpose: calculating and visualising the Taxonomy Assignment rate in the 16S and ITS objects
#
#
# Input:  results/objects/TSE_16S_taxonomy.rds        TreeSummarizedExperiment of the 39 soil samples 16S sequenced
#         results/objects/TSE_ITS_taxonomy.rds        TreeSummarizedExperiment of the 35 soil samples ITS sequenced
# Output: results/figures/assignment_rate_per_site_ITS.pdf     Plot of the taxonomy assignment rate in the ITS per site     
#         results/figures/assignment_rate_per_site_16S.pdf     Plot of the taxonomy assignment rate in the 16S per site
#         results/figures/assignment_rate_ITS.pdf         Plot of the taxonomy assignment rate in the ITS
#         results/figures/assignment_rate_16S.pdf         Plot of the taxonomy assignment rate in the 16S
#
#


library(dplyr)
library(tidyr)
library(ggplot2)
library(TreeSummarizedExperiment)

#Load the environment
source("src/config.R")
source("src/functions/functions.R")

### 1.1. Taxonomy Assignment Rate 16S 
###################################

# Read the TSE object and filter. Names with a confidence below 80 become "unclassified".

tse16 <- FUNS$filter_tse(readRDS(file.path(PATH$objects, "TSE_16S_taxonomy.rds")),min_confidence = 80)

#Select the taxonomy and get the status of the names
ranks <- c("phylum", "class", "order", "family", "genus")
status <- tse16 |>
  rowData() |>
  as.data.frame() |>
  select(all_of(ranks)) |>
  mutate(across(everything(), FUNS$name_status))

#Get the total reads count and double check the object
total_reads <- sum(assay(tse16, "counts"))
table(unlist(status), useNA = "ifany")
assayNames(tse16)

#Labels and colours (edit the left-hand names if the status values differ)
lab <- c(formal = "Formal name", placeholder = "Placeholder name", unclassified = "Unclassified")
cols <- c("Formal name" = "forestgreen", "Placeholder name" = "orchid4", "Unclassified" = "#ff7f0e")

#Prepare for the plots and add the counts per each ASV
plot_df <- status |>
  mutate(total = rowSums(assay(tse16, "counts"))) |>
  pivot_longer(all_of(ranks), names_to = "rank", values_to = "status") |>
  group_by(rank, status) |>
  summarise(reads = sum(total), .groups = "drop") |>
  mutate(
    rank   = factor(rank, levels = ranks),
    status = factor(lab[as.character(status)], levels = lab)
  )

#Build plt with proportions
plot_prop <- plot_df |>
  group_by(rank) |>
  mutate(prop = reads / sum(reads)) |>
  ungroup()

#Make the plot
p <- ggplot(plot_prop, aes(x = rank, y = prop, fill = status)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
  geom_hline(yintercept = 1, colour = "red",
             linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = 0.5, y = 1,
           label = paste("Total reads:", scales::comma(total_reads)),
           colour = "red", hjust = 0, vjust = -0.6, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_discrete(labels = tools::toTitleCase) +
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.08))) +
  guides(fill = guide_legend(reverse = TRUE)) +
  labs(title = "Taxonomic Assignment Rate 16S",
       x = "Taxonomic rank", y = "Proportion of reads") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 18),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())
#Save the plot
ggsave(file.path(PATH$figures, "assignment_rate_16S.pdf"),
       plot = p, width = 9, height = 5.5, units = "in")

### 1.2. Taxonomy Assignment Rate 16S per site 
#############################################

table(colData(tse16)$sampling_site) 

site_col <- "sampling_site"  

# Reads per taxon within each site (taxa x sites matrix)
idx <- split(seq_len(ncol(tse16)), colData(tse16)[[site_col]])
site_counts <- sapply(idx, function(i) rowSums(assay(tse16, "counts")[, i, drop = FALSE]))

# Status table per site
plot_df <- lapply(colnames(site_counts), function(s) {
  status |>
    mutate(total = site_counts[, s]) |>
    pivot_longer(all_of(ranks), names_to = "rank", values_to = "status") |>
    group_by(rank, status) |>
    summarise(reads = sum(total), .groups = "drop") |>
    mutate(site = s)
}) |>
  bind_rows() |>
  mutate(
    rank   = factor(rank, levels = ranks),
    status = factor(lab[as.character(status)], levels = lab)
  )

plot_prop <- plot_df |>
  group_by(site, rank) |>
  mutate(prop = reads / sum(reads)) |>
  ungroup()

site_names <- c(Okuma_pond = "Pond Okuma")

n_samples <- tibble(site = names(idx), n = lengths(idx)) |>
  mutate(label = ifelse(site %in% names(site_names), site_names[site], site))

site_labels <- setNames(
  paste0(n_samples$label, "\nn = ", n_samples$n),
  n_samples$site
)


p <- ggplot(plot_prop, aes(x = rank, y = prop, fill = status)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
  facet_wrap(~ site, ncol = 3,
             axes = "all",
             labeller = labeller(site = site_labels)) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_discrete(labels = tools::toTitleCase) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25),
                     labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  guides(fill = guide_legend(reverse = TRUE)) +
  labs(title = "Taxonomic Assignment Rate per Site 16S",
       x = "Taxonomic rank", y = "Proportion of reads") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 18),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey92", colour = "grey40"))

#Save the plot
ggsave(file.path(PATH$figures, "assignment_rate_per_site_16S.pdf"),
       plot = p, width = 8, height = 5.5, units = "in")

### 2.1. Taxonomy Assignment Rate ITS 
###################################

tseITS <- FUNS$filter_tse(readRDS(file.path(PATH$objects, "TSE_ITS_taxonomy.rds")),min_confidence = 80)

# Next, select the taxonomy and get the status of the names
ranks <- c("phylum", "class", "order", "family", "genus", "species")
status <- tseITS |>
  rowData() |>
  as.data.frame() |>
  select(all_of(ranks)) |>
  mutate(across(everything(), FUNS$name_status))

#Get the number of total reads and double check the object
total_reads <- sum(assay(tseITS, "counts"))
table(unlist(status), useNA = "ifany")
assayNames(tseITS)

#Labels and colours
lab <- c(formal = "Formal name", placeholder = "Placeholder name", unclassified = "Unclassified")
cols <- c("Formal name" = "forestgreen", "Placeholder name" = "orchid4", "Unclassified" = "#ff7f0e")

#Prepare for the plots and add the counts per each ASV
plot_df <- status |>
  mutate(total = rowSums(assay(tseITS, "counts"))) |>
  pivot_longer(all_of(ranks), names_to = "rank", values_to = "status") |>
  group_by(rank, status) |>
  summarise(reads = sum(total), .groups = "drop") |>
  mutate(
    rank   = factor(rank, levels = ranks),
    status = factor(lab[as.character(status)], levels = lab)
  )

plot_prop <- plot_df |>
  group_by(rank) |>
  mutate(prop = reads / sum(reads)) |>
  ungroup()

p <- ggplot(plot_prop, aes(x = rank, y = prop, fill = status)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
  geom_hline(yintercept = 1, colour = "red",
             linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = 0.5, y = 1,
           label = paste("Total reads:", scales::comma(total_reads)),
           colour = "red", hjust = 0, vjust = -0.6, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_discrete(labels = tools::toTitleCase) +
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.08))) +
  guides(fill = guide_legend(reverse = TRUE)) +
  labs(title = "Taxonomic Assignment Rate ITS",
       x = "Taxonomic rank", y = "Proportion of reads") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 18),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())
#save the plot
ggsave(file.path(PATH$figures, "assignment_rate_ITS.pdf"),
       plot = p, width = 8, height = 5.5, units = "in")

### 2.2. Taxonomy Assignment Rate ITS per site 
#############################################
table(colData(tseITS)$sampling_site) 

site_col <- "sampling_site"  

# Reads per taxon within each site (taxa x sites matrix)
idx <- split(seq_len(ncol(tseITS)), colData(tseITS)[[site_col]])
site_counts <- sapply(idx, function(i) rowSums(assay(tseITS, "counts")[, i, drop = FALSE]))

# Status table per site, then proportions within each site and rank
plot_df <- lapply(colnames(site_counts), function(s) {
  status |>
    mutate(total = site_counts[rownames(status), s]) |>
    pivot_longer(all_of(ranks), names_to = "rank", values_to = "status") |>
    group_by(rank, status) |>
    summarise(reads = sum(total), .groups = "drop") |>
    mutate(site = s)
}) |>
  bind_rows() |>
  mutate(
    rank   = factor(rank, levels = ranks),
    status = factor(lab[as.character(status)], levels = lab)
  )

plot_prop <- plot_df |>
  group_by(site, rank) |>
  mutate(prop = reads / sum(reads)) |>
  ungroup()

site_names <- c(Okuma_pond = "Pond Okuma")

n_samples <- tibble(site = names(idx), n = lengths(idx)) |>
  mutate(label = ifelse(site %in% names(site_names), site_names[site], site))

site_labels <- setNames(
  paste0(n_samples$label, "\nn = ", n_samples$n),
  n_samples$site
)


p <- ggplot(plot_prop, aes(x = rank, y = prop, fill = status)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
  facet_wrap(~ site, ncol = 3,
             axes = "all",
             labeller = labeller(site = site_labels)) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_discrete(labels = tools::toTitleCase) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25),
                     labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  guides(fill = guide_legend(reverse = TRUE)) +
  labs(title = "Taxonomic Assignment Rate per Site ITS",
       x = "Taxonomic rank", y = "Proportion of reads") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 18),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey92", colour = "grey40"))
#Save the plot
ggsave(file.path(PATH$figures, "assignment_rate_per_site_ITS.pdf"),
       plot = p, width = 9, height = 5.5, units = "in")
