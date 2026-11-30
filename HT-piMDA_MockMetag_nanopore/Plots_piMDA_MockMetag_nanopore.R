library(tidyverse)
library(igraph)
library(ggraph)
library(tidygraph)
library(ggplot2)
library(data.table)
library(Biostrings)
library(viridis)
library(cowplot)


##################################################

#1) Read mapping stats

parse_flagstat <- function(file_path) {
  lines <- readLines(file_path)
  
  # Extract the numbers (the part before the '+')
  counts <- as.numeric(gsub(" +.*", "", lines))
  
  # Extract the labels (everything after the '+ 0 ' or similar)
  # This regex cleans up common flagstat text patterns
  labels <- gsub("^[0-9]+ \\+ [0-9]+ ", "", lines)
  labels <- gsub(" \\(.+", "", labels) # Remove percentages like (95.2% : N/A)
  
  data.frame(category = labels, count = counts, stringsAsFactors = FALSE)
}

read_flagS_file <- function(barcode) {
  df <- parse_flagstat(paste0("FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_stats.txt")) %>% mutate(barcode=barcode)
  return(df)
}
barcodes <- paste0(sprintf("%02d", 11:19), "_cat")

flagstats_all_bc <- rbindlist(lapply(barcodes, read_flagS_file))


ggplot(flagstats_all_bc%>%filter(count>0,category %in% c("primary","secondary","supplementary","primary mapped")), 
       aes(x = category, y = count, fill = category)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  labs(title = "Read Mapping Rate by Barcode",
       x = "Barcode",
       y = "Number of Reads",
       fill = "Category") +
  geom_text(aes(label = count), 
            vjust = 0.2,      # Positions text slightly above the base
            hjust = -0.5,
            y = -Inf,          # Hardcodes the vertical position near the bottom
            fontface = "bold",
            size = 3.5,          # Adjust size to fit your barcode width
            angle = 90) +      # Rotate 90 degrees if numbers are long +
  facet_wrap(~barcode, scale="free_y", ncol=6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

flagstats_all_bc_mapping_ratio <- flagstats_all_bc %>%
  group_by(barcode) %>%
  summarise(
    total = count[category == "in total"][1],
    mapped = count[category == "mapped"][1],
    mapping_ratio = mapped / total * 100
  )

flagstats_all_bc_mapping_ratio$sample_type <- factor(
  c("NA", "RP_10ng", "RP_10ng", "RP_0.1ng", "RP_0.1ng",
    "PI_10ng", "PI_10ng", "PI_0.1ng", "PI_0.1ng"),
  levels = c("NA", "RP_10ng", "RP_0.1ng", "PI_10ng", "PI_0.1ng")
)

p_mapperc_nano <- ggplot(
  flagstats_all_bc_mapping_ratio, 
  aes(
    x = sample_type, 
    y = mapping_ratio, 
    fill = barcode
  )
) +
  # Outlined filled points dodged horizontally
  geom_point(
    position = position_dodge(width = 0.5), # Spreads out points within each sample
    shape = 21,
    size = 3.2,
    color = "black",       # Thin black ring
    stroke = 0.4,
    show.legend = FALSE    # Hide redundant legend (samples are on X-axis)
  ) +
  # Consistent publication palette matching previous figures
  scale_fill_manual(
    values = c(
      "#737373", 
      "#6baed6", "#6baed6", "#08519c", "#08519c", # RP blues
      "#fb6a4a", "#fb6a4a", "#a50f15", "#a50f15"  # PI reds
    )
  ) +
  # Y-axis scaling with percentage labels and 0-100% bounds
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.02, 0.05)) # Prevents clipping at 100%
  ) +
  labs(
    x = "Sample",
    y = "Mapped Reads (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis formatting
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    # Light horizontal guidelines for quick reading
    panel.grid.major.y = element_line(color = "gray90", linetype = "dashed")
  )

print(p_mapperc_nano)


#2) Classifying chimeric reads

barcodes <- paste0(sprintf("%02d", 11:24), "_cat")

read_chimera_file <- function(barcode) {
  
  dt <- fread(
    paste0(
      "FastQ_processed/barcode", barcode,
      "/barcode", barcode, "_chimeras_summary.csv"
    ),
    header = TRUE
  ) %>%
    mutate(barcode = barcode)
  
  return(dt)
}

chimera_all_bc <- rbindlist(lapply(barcodes, read_chimera_file))

barcode_cols <- c(
  "11_cat" = "gray50",
  "12_cat" = "darkblue","13_cat" = "darkblue",
  "14_cat" = "lightblue","15_cat" = "lightblue",
  "16_cat" = "red4","17_cat" = "red4",
  "18_cat" = "salmon","19_cat" = "salmon")

chimera_all_bc$value <- as.numeric(chimera_all_bc$value)

overview <- chimera_all_bc %>%
  filter(category == "overview")

ggplot(overview,
       aes(barcode, value, fill = barcode)) +
  geom_col() +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = barcode_cols) +
  theme_bw() +
  theme(legend.position = "none")

parts_summary <- chimera_all_bc %>%
  filter(category == "parts_summary")

ggplot(parts_summary,
       aes(barcode, value, fill = barcode)) +
  geom_col() +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = barcode_cols) +
  theme_bw() +
  theme(legend.position = "none")

parts_dist <- chimera_all_bc %>%
  filter(category == "parts_distribution",
         grepl("^pct_parts_", metric)) %>%
  mutate(
    parts = as.numeric(gsub("pct_parts_", "", metric))
  )

ggplot(parts_dist,
       aes(parts, value,
           color = barcode,
           group = barcode)) +
  geom_line(size = 1, alpha=0.5) +
  geom_point(size = 2, alpha=0.5) +
  xlim(2,10)+
  scale_color_manual(values = barcode_cols) +
  theme_bw() +
  labs(
    x = "Number of alignment parts",
    y = "% of chimeric reads"
  )

distances <- chimera_all_bc %>%
  filter(category == "genomic_distance_bp")
distances$value_plot <- distances$value + 1

ggplot(distances,
       aes(barcode, value_plot,
           fill = barcode)) +
  geom_col() +
  facet_wrap(~metric, scales = "free_y") +
  scale_y_log10() +
  scale_fill_manual(values = barcode_cols) +
  theme_bw() +
  theme(legend.position = "none") +
  labs(
    y = "Distance (bp, log10 scale)"
  )

summary_plot <- chimera_all_bc %>%
  filter(
    metric %in% c(
      "chimerism_rate_pct",
      "pct_inter-chromosomal",
      "pct_intra-chromosomal_inverted",
      "pct_intra-chromosomal_same_strand"
    )
  )

ggplot(summary_plot,
       aes(barcode, value, fill = barcode)) +
  geom_col() +
  facet_wrap(~metric, scales = "free_y",nrow=1) +
  scale_fill_manual(values = barcode_cols) +
  theme_bw() +
  theme(legend.position = "none")

p_chim_metag <- ggplot(
  summary_plot %>% filter(barcode %in% names(barcode_cols)), 
  aes(x = metric, y = value, fill = barcode)
) +
  # Dodged filled points with thin black border for high clarity
  geom_point(
    position = position_dodge(width = 0.55), # Spreads out barcodes per metric
    shape = 21,                              # Outlined circle
    size = 3.2,
    color = "black",                         # Crisp outer ring
    stroke = 0.4
  ) +
  # Unified publication palette with distinct shades for biological replicates
  scale_fill_manual(
    values = barcode_cols
  ) +
  # Safe Y-axis scaling (prevents clipping points sitting at 0% or 100%)
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = "Metric",
    y = "Percentage (%)",
    fill = "Sample Barcode"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis typography & rotated tick labels for metric names
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    # Light dashed horizontal grid lines for ease of quantitative reading
    panel.grid.major.y = element_line(color = "gray90", linetype = "dashed"),
    # Legend aesthetics
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

print(p_chim_metag)

ggsave(
  "Tmp_figures/p_chim_metag.svg",
  plot = p_chim_metag,
  width = 8,
  height = 7,
  units = "in"
)

#3) Read mapping distribution (by reference) (NOTE: THIS SHOULD BE DONE AT NUCLEOTIDE LEVEL)

barcodes <- paste0(sprintf("%02d", 11:24), "_cat")

read_cov_file <- function(barcode) {
  dt <- fread(paste0("FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_coverage.tsv"),
              header = TRUE) %>% mutate(barcode=barcode)
  return(dt)
}

cov_all_bc <- rbindlist(lapply(barcodes, read_cov_file)) %>% 
              group_by(barcode) %>%
              mutate(read_ref_ratio = numreads/sum(numreads))
setnames(cov_all_bc, gsub("#", "", names(cov_all_bc)))

ggplot(cov_all_bc, aes(x = barcode, y = read_ref_ratio, fill = rname)) +
  geom_bar(stat = "identity") +
  xlab("Barcode") +
  theme_minimal()

ggplot(cov_all_bc, aes(x = barcode, y = coverage, fill = rname)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  ylab("Coverage of reference") +
  xlab("Sample") +
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank()) 

col_list3 <- c("gray50","darkblue","darkblue","lightblue","lightblue","red4","red4","salmon","salmon")
ggplot(cov_all_bc %>% filter(!rname %in% c("5_p1_PA","6_p2_PA")) %>% filter(barcode %in% c("11_cat","12_cat","13_cat","14_cat","15_cat","16_cat","17_cat","18_cat","19_cat")),
       aes(x = rname, y = coverage, color = barcode)) +
  geom_jitter(size = 3, height = 0, width = 0.15) + #, 
  scale_color_manual(values = col_list3) +
  scale_y_continuous(labels = scales::label_number(suffix = "%")) + 
  ylab("Coverage of reference") +
  xlab("Reference") +
  theme_bw()

seq_mb <- data.frame(barcode = c("11_cat","12_cat","13_cat","14_cat","15_cat","16_cat","17_cat","18_cat","19_cat"),
                     seq_mb = c(282,286,617,490,295,177,105,65.86,143))

cov_all_bc <- cov_all_bc %>% left_join(seq_mb, by = "barcode")

p_cov_genomes_metag <- ggplot(
  cov_all_bc %>% filter(!rname %in% c("5_p1_PA","6_p2_PA")) %>% filter(barcode %in% c("11_cat","12_cat","13_cat","14_cat","15_cat","16_cat","17_cat","18_cat","19_cat")),
  aes(x = seq_mb, y = coverage, fill = barcode)
) +
  geom_point(
    shape = 21,
    size = 3.2,
    color = "black",
    stroke = 0.4,
    alpha = 0.90
  ) +
  facet_wrap(~ rname, nrow = 2) +
  scale_fill_manual(values = col_list3) +
  xlim(0,625) +
  scale_x_continuous(
    limits = c(0, 650),
    breaks = scales::breaks_pretty(n = 6),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  labs(
    x = "Sequenced Bases (Mb)",
    y = "Genome Coverage (%)",
    fill = "Barcode"
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.spacing = unit(1.5, "lines"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major = element_line(
      color = "gray92",
      linetype = "dashed"
    ),
    legend.position = "none",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    strip.text = element_text(face = "bold")
  )

print(p_cov_genomes_metag)

ggsave(
  "Indiv_tmp_plots/p_mapperc_metag.svg",
  plot = p_cov_genomes_metag,
  device = "svg",
  width = 6.2,
  height = 6,
  units = "in"
)

ggplot(cov_all_bc, aes(x = barcode, y = coverage, fill = rname)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  ylab("Coverage of reference") +
  xlab("Sample") +
  facet_wrap(~ rname, scales = "free", ncol = 1)+
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank()) 

color_4G <- c("#f0ac31","#ffdd33","#9585f2","#9ed8fd","#ddc9ff","#b28fc7","#d7d7d7")

ggplot(cov_all_bc %>% filter(rname %in% c("1_BS","2_EC","3_PA","4_KR")) %>% filter(barcode %in% c("11_cat","14_cat","15_cat","18_cat","19_cat")), aes(x = barcode, y = coverage, fill = rname)) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.7),
    width = 0.75
  ) +
  ylab("Coverage of reference") +
  xlab("Sample") +
  theme_minimal() +
  scale_fill_manual(values = color_4G) + 
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank()) 

  
#3) Mapping distribution
barcodes <- paste0(sprintf("%02d", 11:24), "_cat")


read_map_nuc_file <- function(barcode) {
  dt <- fread(paste0("FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_mapped_nuc.tsv"),
              header = TRUE) %>% mutate(barcode=barcode)
  return(dt)
}

color_4G <- c("#f0ac31","#ffdd33","#9585f2","#9ed8fd","#ddc9ff","#b28fc7","#d7d7d7")

read_map_nuc_all_bc <- rbindlist(lapply(barcodes, read_map_nuc_file))

ggplot(read_map_nuc_all_bc, aes(x = barcode, y = Percentage, fill = Genome)) +
  geom_bar(stat = "identity") +
  xlab("Barcode") +
  theme_minimal()

ggplot(read_map_nuc_all_bc, aes(x = barcode, y = Percentage, fill = Genome)) +
  geom_bar(stat = "identity", position=position_stack(reverse=TRUE)) +
  scale_fill_manual(values = color_4G)+
  xlab("Barcode") +
  theme_minimal()

read_map_nuc_all_bc <- read_map_nuc_all_bc %>%
  mutate(Genome_noP = recode(Genome,
                        "5_p1_PA" = "3_PA",
                        "6_p2_PA" = "3_PA"))

ggplot(read_map_nuc_all_bc %>% filter(barcode %in% c("11_cat","12_cat","13_cat","14_cat","15_cat","16_cat","17_cat","18_cat","19_cat")), aes(x = barcode, y = Percentage, fill = Genome_noP)) +
  geom_bar(stat = "identity", position=position_stack(reverse=TRUE)) +
  scale_fill_manual(values = color_4G)+
  xlab("Barcode") +
  theme_bw()


#4) Coverage/depth

read_depth_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/barcode",barcode,"/barcode",barcode,"_PC_map_sorted_depth.txt"), 
                    col.names = c("Chrom", "Position", "Depth"))  %>% mutate(barcode=barcode)
  return(depth_data)
}
barcodes <- paste0(sprintf("%02d", 11:19), "_cat")

depth_all_bc <- rbindlist(lapply(barcodes, read_depth_file)) 

 #- metrics -#
library(ineq)
depth_metrics <- depth_all_bc %>% group_by(barcode, Chrom) %>%
                                  summarise(cv_value = sd(Depth)/mean(Depth),
                                            gini = Gini(Depth))

window_size <- 50000 

depth_data_binned <- depth_all_bc %>%
  mutate(Bin_Pos = floor(Position / window_size) * window_size) %>%
  group_by(barcode, Chrom, Bin_Pos) %>%
  summarise(Mean_Depth = mean(Depth), .groups = 'drop')

p <- ggplot(depth_data_binned %>% filter(barcode %in% c("11_cat","14_cat","15_cat","18_cat","19_cat")), aes(x = Bin_Pos, y = Mean_Depth)) +
  # Use geom_area for a filled look, or geom_line for a simple line
  geom_area(fill = "steelblue", alpha = 0.6) + 
  geom_line(color = "steelblue") +
  theme_minimal() +
  labs(title = "Genome depth Distribution:",
       subtitle = paste0("Binned by ", window_size, "bp"),
       x = "Genomic Position (bp)",
       y = "Average Read Depth") +
  ylim(0,40)+
  facet_wrap(~barcode + Chrom, scales = "free", ncol = 1) 

p

#Chromosomes concatenated version
chrom_lengths <- depth_data_binned %>%
  group_by(Chrom) %>%
  summarise(chrom_length = max(Bin_Pos)) %>%
  ungroup()
chrom_offsets <- chrom_lengths %>%
  mutate(tot = cumsum(as.numeric(chrom_length)) - chrom_length) %>%
  select(-chrom_length)
plot_data <- depth_data_binned %>%
  left_join(chrom_offsets, by = "Chrom") %>%
  mutate(Global_Position = Bin_Pos + tot) %>%
  filter(Chrom %in%  c("1_BS","2_EC","3_PA","4_KR")) %>% 
  mutate(
    Normalized_Depth = case_when(
      barcode == "11_cat" ~ Mean_Depth / 1,
      barcode == "12_cat" ~ Mean_Depth / 1.04,
      barcode == "13_cat" ~ Mean_Depth / 2.24,
      barcode == "14_cat" ~ Mean_Depth / 1.75,
      barcode == "15_cat" ~ Mean_Depth / 1.08,
      barcode == "16_cat" ~ Mean_Depth / 0.65,
      barcode == "17_cat" ~ Mean_Depth / 0.39,
      barcode == "18_cat" ~ Mean_Depth / 0.25,
      barcode == "19_cat" ~ Mean_Depth / 0.53,
      TRUE ~ Mean_Depth # Fallback case just in case names don't match perfectly
    )
  ) %>% mutate(Normalized_Depth = pmin(Normalized_Depth, 60))
  
chrom_means <- plot_data %>%
  group_by(barcode, Chrom) %>%
  summarize(
    mean_depth = mean(Normalized_Depth, na.rm = TRUE),
    x_start = min(Global_Position),
    x_end = max(Global_Position),
    .groups = 'drop'
  )
axis_labels <- plot_data %>%
  group_by(Chrom) %>%
  summarize(center = (max(Global_Position) + min(Global_Position)) / 2)


ggplot(plot_data %>% filter(barcode %in% c("11_cat","15_cat","19_cat")), aes(x = Global_Position, y = Normalized_Depth, color = Chrom)) +
  geom_line(size = 0.7) +
  scale_color_manual(values = color_4G)+
  geom_segment(data = chrom_means  %>% filter(barcode %in% c("11_cat","15_cat","19_cat")), inherit.aes = FALSE,
               aes(x = x_start, xend = x_end, y = mean_depth, yend = mean_depth),
               color = "black", linetype = "longdash", size = 0.6, alpha=0.5) +
  # Optional: Add vertical dashed lines to cleanly separate chromosomes
  geom_vline(data = chrom_offsets %>% filter(tot > 0), 
             aes(xintercept = tot), linetype = "dashed", color = "gray50") +
  # Set X-axis labels at the center of each chromosome
  scale_x_continuous(label = axis_labels$Chrom, breaks = axis_labels$center) +
  # Customizing the look
  labs(title = "Concatenated Bacterial Chromosomes Depth Profile",
       x = "Chromosomes",
       y = "Average Window Depth") +
  theme_minimal() +
  theme(
    legend.position = "none", # Hide legend since X-axis labels handle identity
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1) # Rotate labels if long
  ) +
  ylim(0,150)+
  facet_wrap(~barcode, scales = "free", ncol = 1,strip.position = "left") 

#Trying color by sample in the same plot

sample_react_df <- data.frame(barcode = c("11_cat","12_cat","13_cat","14_cat","15_cat","16_cat","17_cat","18_cat","19_cat"),
                     sample_react = c("NA","RP_10","RP_10","RP_0.1","RP_0.1","PI_10","PI_10","PI_0.1","PI_0.1"))

sample_react_df$sample_react <- factor(sample_react_df$sample_react, levels = c("NA","RP_10","RP_0.1","PI_10","PI_0.1"))

plot_data_adj <- plot_data %>% left_join(sample_react_df, by = "barcode") %>%
  group_by(barcode) %>%
  mutate(
    Normalized_Mean_Depth = Mean_Depth / mean(Mean_Depth, na.rm = TRUE)
  ) %>%
  ungroup() %>% mutate(Normalized_Mean_Depth_adjPlot = pmin(Normalized_Mean_Depth, 4))


p_bacterial_depth_fig <- ggplot(
  plot_data_adj %>% filter(barcode %in% c("11_cat","12_cat","13_cat","14_cat","15_cat",
                                          "16_cat","17_cat","18_cat","19_cat")),
  aes(x = Global_Position, y = Normalized_Mean_Depth_adjPlot,
      color = barcode, fill = barcode, group = barcode)
) +
  geom_vline(
    data = chrom_offsets %>% filter(tot > 0),
    aes(xintercept = tot), color = "gray80", linewidth = 0.3, linetype = "dashed"
  ) +
  geom_ribbon(
    aes(ymin = 0, ymax = Normalized_Mean_Depth_adjPlot),
    alpha = 0.25, color = NA
  ) +
  geom_line(linewidth = 0.35, alpha = 0.5) +
  facet_wrap(~ sample_react, ncol = 1, strip.position = "left", scales = "free_y") +
  scale_x_continuous(breaks = axis_labels$center, labels = axis_labels$Chrom, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 4),  breaks = c(0, 2, 4), expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = col_list3) +
  scale_color_manual(values = col_list3) +
  labs(x = "Chromosome", y = "Coverage Depth", fill = "Barcode", color = "Barcode") +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "none",
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, size = 10, color = "black"),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    panel.grid = element_blank(),
    panel.spacing = unit(0.6, "lines"),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

print(p_bacterial_depth_fig)

ggsave(
  "Indiv_tmp_plots/p_bacterial_depth_fig.svg",
  plot = p_bacterial_depth_fig,
  device = "svg",
  width = 10,
  height = 4,
  units = "in"
)



#5) coverage (Depth) correlation

read_cov1k_file_N <- function(barcode) {
  coverage_data <- fread(
    paste0("FastQ_processed/barcode", barcode, "/barcode", barcode, "_PC_map_sorted_1kb_cov.txt")
  ) %>%
    mutate(barcode = barcode)
  
  return(coverage_data)
}

barcodes <- paste0(sprintf("%02d", 11:19), "_cat")

coverage_1k_all_bc_N <- rbindlist(lapply(barcodes, read_cov1k_file_N)) %>%
  select(chrom, pos, barcode, reads_all) %>%
  pivot_wider(
    names_from = barcode,
    values_from = reads_all
  )

coverage_1Mw_cor <- coverage_1k_all_bc_N %>% 
  select(all_of(barcodes)) %>%
  cor(use = "pairwise.complete.obs", method = "pearson")

coverage_cor_long <- as.data.frame(coverage_1Mw_cor) %>%
  tibble::rownames_to_column("Sample1") %>%
  pivot_longer(
    -Sample1,
    names_to = "Sample2",
    values_to = "Correlation"
  ) %>% 
  mutate(
    Sample1 = factor(Sample1, levels = barcodes),
    Sample2 = factor(Sample2, levels = barcodes)
  )

coverage_cor_plot <- coverage_cor_long %>% filter(Sample1 != Sample2)

p_intracor <- ggplot(coverage_cor_plot, aes(x = Sample1, y = Sample2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 3.5) +
  scale_fill_gradientn(
    colors = c(
      "#D95F5F",
      "white",
      "#D9EDF7",
      "#9ECAE1",
      "#6BAED6",
      "#2171B5"
    ),
    values = scales::rescale(
      c(-0.5, 0, 0.5, 0.75, 0.80, 1)
    ),
    limits = c(-0.5, 1),
    breaks = c(-0.5, 0, 0.5, 1)
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Pearson r"
  ) +
  coord_fixed() +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key.height = unit(1.2, "cm"),
    axis.ticks = element_blank()
  )

p_intracor



#6) GC bias

barcodes <- paste0(sprintf("%02d", 11:19), "_cat")

read_gc_file <- function(barcode) {
  dt <- fread(paste0("FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_sorted_primary_gc_bias_metrics.txt"),
              header = TRUE, skip = "#") %>% mutate(BARCODE=barcode)
  return(dt)
}

gc_bias_all <- rbindlist(lapply(barcodes, read_gc_file))


col_list3 <- c("gray50","darkblue","darkblue","lightblue","lightblue","red4","red4","salmon","salmon")
ggplot(gc_bias_all %>% filter(BARCODE %in% c("11_cat","12_cat","13_cat","14_cat","15_cat","16_cat","17_cat","18_cat","19_cat") ), aes(x = GC, y = NORMALIZED_COVERAGE, color = BARCODE)) +
  geom_point(alpha = 0.4, size=0.5) +
  geom_smooth(se=FALSE, linewidth = 1, span=0.2) +
  theme_bw() +
  #xlim(10,90)+
  ylim(0,4) + 
  scale_color_manual(values = col_list3)+
  labs(title = "GC Bias by Barcode",
       x = "GC content (%)",
       y = "Normalized Coverage") +
  guides(fill = "none")  # optional: removes duplicated legend for ribbon

#geom_ribbon(aes(ymin = NORMALIZED_COVERAGE - ERROR_BAR_WIDTH,
#                ymax = NORMALIZED_COVERAGE + ERROR_BAR_WIDTH,
#                fill = BARCODE), alpha = 0.2) +


#7) Metaquast plotting

#A) Combined reference
quast_cr <- fread("Metaquast_results/combined_reference/transposed_report.tsv",sep = "\t",check.names = TRUE,header = TRUE) %>% mutate(rname="All")


quast_cr_filtered <- quast_cr %>% filter(Assembly %in% c("barcode11_cat_flye_output_assembly",
                                                         "barcode12_cat_flye_output_assembly",
                                                         "barcode13_cat_flye_output_assembly",
                                                         "barcode14_cat_flye_output_assembly",
                                                         "barcode15_cat_flye_output_assembly",
                                                         "barcode16_cat_flye_output_assembly",
                                                         "barcode17_cat_flye_output_assembly",
                                                         "barcode18_cat_flye_output_assembly",
                                                         "barcode19_cat_flye_output_assembly")) %>%
  mutate(
    type = case_when(
      grepl("barcode11_cat_flye_output_assembly", Assembly) ~ "NA",
      grepl("barcode12_cat_flye_output_assembly", Assembly) ~ "RP_10ng",
      grepl("barcode13_cat_flye_output_assembly", Assembly) ~ "RP_10ng",
      grepl("barcode14_cat_flye_output_assembly", Assembly) ~ "RP_0.1ng",
      grepl("barcode15_cat_flye_output_assembly", Assembly) ~ "RP_0.1ng",
      grepl("barcode16_cat_flye_output_assembly", Assembly) ~ "PI_10ng",
      grepl("barcode17_cat_flye_output_assembly", Assembly) ~ "PI_10ng",
      grepl("barcode18_cat_flye_output_assembly", Assembly) ~ "PI_0.1ng",
      grepl("barcode19_cat_flye_output_assembly", Assembly) ~ "PI_0.1ng",
      TRUE ~ "other"
    ) ,
    type = factor(
      type,
      levels = c("NA", "RP_10ng", "RP_0.1ng", "PI_10ng", "PI_0.1ng")
    )
  )

color_4G <- c("gray50", "darkblue", "lightblue", "red4", "salmon")


p1 <- ggplot(quast_cr_filtered,
       aes(x = type,
           y = X..contigs.....0.bp.,
           color = type)) +
  geom_point(size = 3, alpha=0.7) +
  scale_color_manual(values = color_4G)+
  theme_bw() 

p2 <- ggplot(quast_cr_filtered,
       aes(x = type,
           y = Duplication.ratio,
           color = type)) +
  geom_point(size = 3, alpha=0.7) +
  scale_color_manual(values = color_4G)+
  theme_bw() 

p3 <- ggplot(quast_cr_filtered,
       aes(x = type,
           y = L50,
           color = type)) +
  geom_point(size = 3, alpha=0.7) +
  scale_color_manual(values = color_4G)+
  theme_bw() 

p4 <- ggplot(quast_cr_filtered,
       aes(x = type,
           y = X..misassemblies,
           color = type)) +
  geom_point(size = 3, alpha=0.7) +
  scale_color_manual(values = color_4G)+
  theme_bw() 

clean_theme <- theme(
  legend.position = "none",
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank()
)

plot_grid(
  p1 + clean_theme,
  p2 + clean_theme,
  p3 + clean_theme,
  p4 + clean_theme,
  ncol = 4
)




#B) Split by reference

quast_BS <- fread("Metaquast_results/runs_per_reference/1_BS/transposed_report.tsv",sep = "\t",check.names = TRUE,header = TRUE) %>% mutate(rname="1_BS")
quast_EC <- fread("Metaquast_results/runs_per_reference/2_EC/transposed_report.tsv",sep = "\t",check.names = TRUE,header = TRUE) %>% mutate(rname="2_EC")
quast_PA <- fread("Metaquast_results/runs_per_reference/3_PA/transposed_report.tsv",sep = "\t",check.names = TRUE,header = TRUE) %>% mutate(rname="3_PA")
quast_KR <- fread("Metaquast_results/runs_per_reference/4_KR/transposed_report.tsv",sep = "\t",check.names = TRUE,header = TRUE) %>% mutate(rname="4_KR")

quast_all <- rbind(quast_BS, quast_EC, quast_PA, quast_KR) %>% filter(Assembly %in% c("barcode11_cat_flye_output_assembly",
                                                                                      "barcode12_cat_flye_output_assembly",
                                                                                      "barcode13_cat_flye_output_assembly",
                                                                                      "barcode14_cat_flye_output_assembly",
                                                                                      "barcode15_cat_flye_output_assembly",
                                                                                      "barcode16_cat_flye_output_assembly",
                                                                                      "barcode17_cat_flye_output_assembly",
                                                                                      "barcode18_cat_flye_output_assembly",
                                                                                      "barcode19_cat_flye_output_assembly"))
quast_all <- quast_all %>%
  mutate(
    type = case_when(
      grepl("barcode11_cat_flye_output_assembly", Assembly) ~ "NA",
      grepl("barcode12_cat_flye_output_assembly", Assembly) ~ "RP_10ng",
      grepl("barcode13_cat_flye_output_assembly", Assembly) ~ "RP_10ng",
      grepl("barcode14_cat_flye_output_assembly", Assembly) ~ "RP_0.1ng",
      grepl("barcode15_cat_flye_output_assembly", Assembly) ~ "RP_0.1ng",
      grepl("barcode16_cat_flye_output_assembly", Assembly) ~ "PI_10ng",
      grepl("barcode17_cat_flye_output_assembly", Assembly) ~ "PI_10ng",
      grepl("barcode18_cat_flye_output_assembly", Assembly) ~ "PI_0.1ng",
      grepl("barcode19_cat_flye_output_assembly", Assembly) ~ "PI_0.1ng",
      TRUE ~ "other"
    )
  )

plot_df <- quast_all[, .(
  Assembly,
  rname,
  type,
  n_contigs = X..contigs,
  completeness = Genome.fraction....
)]

color_4G <- c("gray50", "salmon", "red4", "lightblue", "darkblue")

ggplot(plot_df,
       aes(x = n_contigs,
           y = completeness,
           color = type)) +
  geom_point(size = 3, alpha=0.7) +
  scale_color_manual(values = color_4G)+
  theme_bw() +
  facet_wrap(~rname, nrow=1, scales="free_x") +
  labs(
    x = "Number of contigs",
    y = "Genome fraction (%)",
    color = "Reference"
  )


print(names(quast))



