library(tidyverse)
library(igraph)
library(ggraph)
library(tidygraph)
library(ggplot2)
library(data.table)
library(Biostrings)
library(viridis)
library(cowplot)
library(vcfR)


### FLAGSTATS ###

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
  df <- parse_flagstat(paste0("FastQ_processed/", barcode,"/", barcode, "_aligned_sorted_flagstats.tsv")) %>% mutate(barcode=barcode)
  return(df)
}
barcodes <- c("Ctrl", "RP_1", "RP_2","PI_1", "PI_2")

flagstats_all_bc <- rbindlist(lapply(barcodes, read_flagS_file))


ggplot(flagstats_all_bc%>%filter(count>0,category %in% c("in total", "primary","primary mapped","properly paired","singletons")), 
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
  facet_wrap(~barcode, ncol=6) + #, scale="free_y"
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


plot_data_olapbars <- flagstats_all_bc %>%
  filter(category %in% c("in total", "primary mapped", "properly paired", "singletons")) %>%
  select(barcode, category, count) %>%
  pivot_wider(names_from = category, values_from = count) %>%
  mutate(
    `primary mapped` = 100 * `primary mapped` / `in total`,
    `properly paired` = 100 * `properly paired` / `in total`,
    singletons = 100 * singletons / `in total`
  ) %>%
  mutate(`in total` = 100) %>%
  select(barcode, `in total`, `primary mapped`, `properly paired`, singletons) %>%
  pivot_longer(
    -barcode,
    names_to = "category",
    values_to = "percentage"
  ) %>%
  mutate(
    category = factor(
      category,
      levels = c("in total", "primary mapped", "properly paired", "singletons")
    )
  )

p_flagstats_I <- ggplot(
  plot_data_olapbars, 
  aes(x = barcode, y = percentage, fill = category)
) +
  geom_col(
    position = "identity", 
    width = 0.65,
    color = "black",      # Essential outline to distinguish overlapping layers
    linewidth = 0.3
  ) +
  scale_fill_manual(
    values = c(
      "in total"           = "#E2E8F0", # Very light gray (background)
      "primary mapped"  = "#A0AEC0", # Medium gray
      "properly paired" = "#4A5568", # Dark gray
      "singletons"      = "#1A202C"  # Charcoal/Black (foreground)
    )
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.04))
  ) +
  labs(
    x = "Sample Barcode",
    y = "Reads",
    fill = "Alignment Category"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    panel.grid.major.y = element_line(color = "gray90", linetype = "dashed"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11)
  )

p_flagstats_I

    # adding nanopore results #

read_flagS_file_N <- function(barcode) {
  df <- parse_flagstat(paste0("../piMDA_hgDNA_ONTseq_Mar26/FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_stats.txt")) %>% mutate(barcode=barcode)
  return(df)
}
barcodes_N <- c("01", "02_cat", "03_cat","04_cat", "05_cat")

flagstats_all_bc_N <- rbindlist(lapply(barcodes_N, read_flagS_file_N))


flagstats_all_bc_NI <- rbind(flagstats_all_bc,flagstats_all_bc_N)

mapped_data <- flagstats_all_bc_NI %>% group_by(barcode) %>%
  summarise(total = count[category == "primary"], mapped = count[category == "primary mapped"]) %>%
  mutate(mapped = 100 * mapped / total, unmapped = 100 - mapped,
         barcode = factor(barcode, levels = c("01","Ctrl","02_cat","03_cat","RP_1","RP_2","04_cat","05_cat","PI_1","PI_2"))) %>%
  pivot_longer(c(mapped, unmapped), names_to = "status", values_to = "percentage") %>% 
  mutate(status = factor(status, levels = c("unmapped","mapped"))) 

ggplot(mapped_data, aes(barcode, percentage, fill = status)) +
  geom_col(width = 0.8) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  scale_fill_manual(values = c(mapped = "steelblue", unmapped = "gray80")) +
  labs(x = "Sample", y = "Reads (%)", fill = NULL) +
  theme_bw() +
  theme(panel.grid = element_blank())

mapped_data_recode <- mapped_data %>%
  mutate(
    sample = recode(
      barcode,
      "01" = "Ctrl_ONT",
      "Ctrl" = "Ctrl_ILL",
      "02_cat" = "RP_ONT",
      "03_cat" = "RP_ONT",
      "RP_1" = "RP_ILL",
      "RP_2" = "RP_ILL",
      "04_cat" = "PI_ONT",
      "05_cat" = "PI_ONT",
      "PI_1" = "PI_ILL",
      "PI_2" = "PI_ILL"
    )
  ) %>%
  mutate(sample = factor(
    sample,
    levels = c("Ctrl_ONT", "Ctrl_ILL",
               "RP_ONT", "RP_ILL",
               "PI_ONT", "PI_ILL")
  )) %>%
  filter(status == "mapped") 

p_mapperc <- ggplot(
  mapped_data_recode, 
  aes(
    x = sample, 
    y = percentage, 
    fill = sample, 
    group = row.names(mapped_data_recode) # Restores horizontal point dodging per row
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
      "#737373", "#252525", # Control grays
      "#6baed6", "#08519c", # RP blues
      "#fb6a4a", "#a50f15"  # PI reds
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

print(p_mapperc)




### COVERAGE ###

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_file <- function(barcode) {
  
  dt <- fread(paste0("FastQ_processed/", barcode,"/", barcode, "_aligned_sorted_220M_coverage.tsv"),
              header = TRUE) %>% mutate(barcode=barcode)
  return(dt)
}

cov_all_bc <- rbindlist(lapply(barcodes, read_cov_file))

setnames(cov_all_bc, gsub("#", "", names(cov_all_bc)))
# Extract chromosome number from RefSeq names
cov_all_bc$rname <- sub("NC_0*([0-9]+)\\..*", "\\1", cov_all_bc$rname)

# Optional: convert to chromosome labels
cov_all_bc$rname <- factor(
  c(1:22, "X", "Y", "M")[as.numeric(cov_all_bc$rname) - 60924],
  levels = c(as.character(1:22), "X", "Y", "M")
)


my_colors <- c(
  # Group 1: Soft Primaries
  "#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", 
  # Group 2: Earthy & Leafy
  "#B3DE69", "#FCCDE5", "#D9D9D9", "#BC80BD", "#CCEBC5", "#FFED6F", 
  # Group 3: Sky & Rose
  "#A6CEE3", "#B2DF8A", "#FB9A99", "#FDBF6F", "#CAB2D6", "#FFFF99", 
  # Group 4: Muted Tones (Replacing white/black)
  "#FBB4AE", "#B3CDE3", "#DECBE4", "#FED9A6", "#E5D8BD", "#333333"
)
ggplot(cov_all_bc, aes(x = barcode, y = coverage, fill = rname)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  ylab("Coverage of reference") +
  xlab("Sample") +
  theme_minimal() +
  scale_fill_manual(values = my_colors) +
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank()) 


ggplot(cov_all_bc, aes(x = barcode, y = coverage, fill = rname)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  ylab("Coverage of reference") +
  xlab("Sample") +
  facet_wrap(~ rname, scales = "free", ncol = 4)+
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank()) 


ggplot(cov_all_bc,
       aes(x = rname,
           y = coverage,
           group = barcode,
           color = barcode)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_color_manual(values=c("gray50","red","salmon","darkblue","lightblue"))+
  ylim(0,100)+
  theme_bw() 

ggplot(cov_all_bc,
       aes(x = rname,
           y = meandepth,
           group = barcode,
           color = barcode)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_color_manual(values=c("gray50","red","salmon","darkblue","lightblue"))+
  #ylim(0,70)+
  theme_bw() 


    # adding nanopore data # 

barcodes_N <- c("01", "02_cat", "03_cat","04_cat", "05_cat")

read_cov_file_N <- function(barcode) {
  
  dt <- fread(paste0("../piMDA_hgDNA_ONTseq_Mar26/FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_coverage.tsv"),
              header = TRUE) %>% mutate(barcode=barcode)
  return(dt)
}

cov_all_bc_N <- rbindlist(lapply(barcodes_N, read_cov_file_N)) 

setnames(cov_all_bc_N, gsub("#", "", names(cov_all_bc_N)))


cov_all_bc_IN <- rbind(cov_all_bc_N, cov_all_bc)

cov_all_bc_IN_total <- cov_all_bc_IN %>%
  group_by(barcode) %>%
  summarise(
    total_length = sum(endpos - startpos + 1),
    total_covbases = sum(covbases),
    mean_depth = sum(meandepth * (endpos - startpos + 1)) / total_length,
    coverage = 100 * total_covbases / total_length
  )

cov_all_bc_IN_total$sample_class <- c("NA_ONT","RP_ONT","RP_ONT","PI_ONT","PI_ONT",
                                      "NA_ILL","PI_ILL","PI_ILL","RP_ILL","RP_ILL")
cov_all_bc_IN_total$B_bases <- cov_all_bc_IN_total$mean_depth * 3.117

sample_colors <- c(
  "NA_ONT" = "gray80",
  "RP_ONT" = "lightblue",
  "PI_ONT" = "salmon",
  "NA_ILL" = "gray40",
  "RP_ILL" = "darkblue",
  "PI_ILL" = "red"
)

p_cov_GB <- ggplot(
  cov_all_bc_IN_total, 
  aes(x = B_bases, y = coverage, fill = sample_class)
) +
  # Outlined filled points for high contrast across overlapping regions
  geom_point(
    shape = 21,
    size = 3.2,
    color = "black",       # Crisp outer ring
    stroke = 0.4,
    alpha = 0.90           # Slight transparency in case points overlap slightly
  ) +
  # Continuous scale fill using your existing sample_colors vector
  scale_fill_manual(values = sample_colors) +
  # X-axis scaling with clean break intervals and edge expansion
  scale_x_continuous(
    limits = c(0, 70),
    breaks = seq(0, 70, 10),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  # Y-axis scaling with % labels and edge expansion (prevents clipping at 0% or 100%)
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  labs(
    x = "Mapped Bases (Gb)",
    y = "Genome Coverage (%)",
    fill = "Sample Class"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis typography
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    # Light grid lines to make coordinate scanning easy on scatter plots
    panel.grid.major = element_line(color = "gray92", linetype = "dashed"),
    # Legend formatting
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

print(p_cov_GB)

### DEPTH ###
read_depth_decay_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_aligned_sorted_220M.mosdepth.global.dist.txt"), 
                      col.names = c("Chrom", "Depth", "Coverage"))  %>% mutate(barcode=barcode)
  return(depth_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

depth_decay_all_bc <- rbindlist(lapply(barcodes, read_depth_decay_file))

ggplot(depth_decay_all_bc %>% filter(Chrom=="total"), aes(x = Depth, y = Coverage, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray50","red","salmon","darkblue","lightblue")) +
  xlim(1,200) +
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()



  #adding nanopore data#

read_depth_decay_file_N <- function(barcode) {
  depth_data <- fread(paste0("../piMDA_hgDNA_ONTseq_Mar26/FastQ_processed/barcode",barcode,"/barcode",barcode,"_PC_map_sorted_depth.mosdepth.global.dist.txt"), 
                      col.names = c("Chrom", "Depth", "Coverage"))  %>% mutate(barcode=barcode)
  return(depth_data)
}

depth_decay_all_bc_N <- rbindlist(lapply(barcodes_N, read_depth_decay_file_N))

depth_decay_all_bc_NI <- rbind(depth_decay_all_bc_N, depth_decay_all_bc)


p_dec <- ggplot(
  depth_decay_all_bc_NI %>% filter(Chrom=="total"), 
  aes(x = Depth, y = Coverage, color = barcode, group=barcode)
) +
  # Cumulative step lines with subtle transparency for overlapping curves
  geom_step(
    direction = "hv", 
    linewidth = 0.85, 
    alpha = 0.85
  ) +
  # Named color palette to ensure reliable color-to-barcode mapping
  # (Replace key names with your exact barcode string values as needed)
  scale_color_manual(
    values = c(
      "Ctrl"   = "#525252", "01" = "#737373",
      "RP_1"   = "#08519c", "RP_2"   = "#08519c", "02_cat"   = "#6baed6", "03_cat"   = "#6baed6",
      "PI_1"   = "#a50f15", "PI_2"   = "#a50f15", "04_cat"   = "#fb6a4a", "05_cat"   = "#fb6a4a"
    )
  ) +
  # Continuous X-axis scale (replaces xlim to prevent data clipping)
  scale_x_continuous(
    limits = c(1, 100),
    breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0.005, 0.02))
  ) +
  # Continuous Y-axis with clean percentage labels
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    labels = scales::percent,
    expand = expansion(mult = c(0.005, 0.02))
  ) +
  labs(
    x = "Coverage Depth (X)",
    y = "Fraction of Genome ≥ X Coverage",
    color = "Barcode",
    title = "Coverage Decay (mosdepth global distribution)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis typography
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    plot.title = element_text(face = "bold", size = 12, hjust = 0),
    # Light dashed gridlines to make checking exact depth thresholds (e.g., 20x, 30x, 100x) easy
    panel.grid.major = element_line(color = "gray92", linetype = "dashed"),
    # Legend formatting
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

p_dec


  #Now depth by regions

read_depth_file <- function(barcode) {
  depth_data <- fread(
    paste0("FastQ_processed/", barcode,
           "/", barcode, "_aligned_sorted_220M.regions.bed.gz"),
    col.names = c("Chrom", "Start", "End", "Depth")
  )  %>% mutate(barcode=barcode)
  return(depth_data)
}

depth_all_bc <- rbindlist(lapply(barcodes, read_depth_file))

  #Adding nanopore to plot

read_depth_file_N <- function(barcode) {
  depth_data <- fread(
    paste0("../piMDA_hgDNA_ONTseq_Mar26/FastQ_processed/barcode", barcode,
           "/barcode", barcode, "_PC_map_sorted_depth.regions.bed.gz"),
    col.names = c("Chrom", "Start", "End", "Depth")
  )  %>% mutate(barcode=barcode)
  return(depth_data)
}

depth_all_bc_N <- rbindlist(lapply(barcodes_N, read_depth_file_N))

depth_all_bc_NI <- rbind(depth_all_bc_N, depth_all_bc) 

all_barcodes_order <- c("01","Ctrl","02_cat","03_cat","RP_1","RP_2","04_cat","05_cat","PI_1","PI_2")

depth_all_bc_NI$barcode <- factor(depth_all_bc_NI$barcode, levels = all_barcodes_order)

depth_all_bc_NI <- depth_all_bc_NI %>%
  mutate(sample_class = case_when(
    barcode == "01"     ~ "1_NA_ONT",
    barcode == "Ctrl"   ~ "2_NA_ILL",
    barcode %in% c("02_cat", "03_cat") ~ "3_RP_ONT",
    barcode %in% c("RP_1", "RP_2")     ~ "4_RP_ILL",
    barcode %in% c("04_cat", "05_cat") ~ "5_PI_ONT",
    barcode %in% c("PI_1", "PI_2")     ~ "5_PI_ILL"
  ))

chrom_info <- depth_all_bc_NI %>%
  group_by(Chrom) %>%
  summarise(
    chr_len = max(End),
    .groups = "drop"
  ) %>%
  arrange(Chrom)

chrom_info$offset <- c(
  0,
  head(cumsum(as.numeric(chrom_info$chr_len)), -1)
)

chrom_info$center <- chrom_info$offset + chrom_info$chr_len/2

depth_all_bc_genome <- depth_all_bc_NI %>% left_join(chrom_info, by = "Chrom") %>% # create cumulative coordinates
  mutate(GenomePos = End + offset)

window_size <- 5000000

depth_wider_window <- depth_all_bc_genome %>%
  mutate(Window = floor(Start / window_size)) %>%
  group_by(Chrom, barcode, chr_len, offset, Window) %>%
  summarise(
    Depth = mean(Depth, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Start = Window * window_size,
    End = pmin(Start + window_size, chr_len),
    center = (Start + End) / 2,
    GenomePos = offset + center,
    Depth_lim = pmin(Depth, 50)
  ) %>%
  select(-Window) %>%
  mutate(sample_class = case_when(
    barcode == "01"     ~ "1_NA_ONT",
    barcode == "Ctrl"   ~ "2_NA_ILL",
    barcode %in% c("02_cat", "03_cat") ~ "3_RP_ONT",
    barcode %in% c("RP_1", "RP_2")     ~ "4_RP_ILL",
    barcode %in% c("04_cat", "05_cat") ~ "5_PI_ONT",
    barcode %in% c("PI_1", "PI_2")     ~ "6_PI_ILL"
  ))

barcode_col <- c("gray30","gray60","lightblue","lightblue","darkblue","darkblue","salmon","salmon","red","red")

chr_breaks <- chrom_info$offset
chrom_info <- chrom_info %>% mutate(center = offset + chr_len / 2,
                                    chr_label = c(
                                      "1", "2", "3", "4", "5", "6", "7", "8", "9", "10",
                                      "11", "12", "13", "14", "15", "16", "17", "18", "19", "20",
                                      "21", "22", "X", "Y"
                                    ))

p_human_depth_fig <- ggplot(
  depth_wider_window,
  aes(x = GenomePos, y = Depth_lim, color = barcode, fill = barcode, group = barcode)
) +
  # Background chromosome boundary dividers
  geom_vline(
    xintercept = chr_breaks[-1],
    color = "gray80",
    linewidth = 0.3,
    linetype = "dashed"
  ) +
  # Coverage fill area under curve
  geom_ribbon(
    aes(ymin = 0, ymax = Depth_lim),
    alpha = 0.25,
    color = NA
  ) +
  # Coverage track line
  geom_line(linewidth = 0.35) +
  # Stacked facets by sample class
  facet_wrap(
    ~ sample_class, 
    ncol = 1, 
    strip.position = "left", 
    scales = "free_y"
  ) +
  # SINGLE scale_x_continuous call (prevents overwriting breaks & labels)
  scale_x_continuous(
    breaks = chrom_info$center,
    labels = chrom_info$chr_label,
    expand = c(0, 0)
  ) +
  # Y-axis scaling (flush at y = 0, small top cushion to prevent clipping peaks)
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_fill_manual(values = barcode_col) +
  scale_color_manual(values = barcode_col) +
  labs(
    x = "Chromosome",
    y = "Coverage Depth",
    fill = "Barcode",
    color = "Barcode"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "none",
    # Facet strip label formatting
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, size = 10, color = "black"),
    # Axis text & typography
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.x = element_text(margin = margin(t = 8)),
    # Clean panel background
    panel.grid = element_blank(),
    panel.spacing = unit(0.6, "lines")
  )

print(p_human_depth_fig)

### Sample correlation (w/nanopore) ###
read_cov1M_file <- function(barcode) {
  coverage_data <- fread(
    paste0("FastQ_processed/", barcode, "/", barcode, "_aligned_sorted_220M_1Mb_cov.txt")
  ) %>%
    mutate(barcode = barcode)
  
  return(coverage_data)
}

barcodes <- c("Ctrl", "RP_1", "RP_2", "PI_1", "PI_2")

coverage_1Mw_all_bc <- rbindlist(
  lapply(barcodes, read_cov1M_file)
)


read_cov1M_file_N <- function(barcode) {
  coverage_data <- fread(
    paste0("../piMDA_hgDNA_ONTseq_Mar26/FastQ_processed/barcode", barcode, "/barcode", barcode, "_PC_map_sorted_1Mb_cov.txt")
  ) %>%
    mutate(barcode = barcode)
  
  return(coverage_data)
}

coverage_1Mw_all_bc_N <- rbindlist(
  lapply(barcodes_N, read_cov1M_file_N)
)

coverage_1Mw_all_bc_NI <- rbind(coverage_1Mw_all_bc, coverage_1Mw_all_bc_N)

coverage_1Mw_wide <- coverage_1Mw_all_bc_NI %>%
  select(chrom, pos, barcode, reads_all) %>%
  pivot_wider(
    names_from = barcode,
    values_from = reads_all
  )

coverage_1Mw_cor <- coverage_1Mw_wide %>% 
  select(all_of(c(barcodes,barcodes_N))) %>%
  cor(use = "pairwise.complete.obs", method = "pearson")

all_barcodes_order <- c("01", "Ctrl", "02_cat", "03_cat", "RP_1", "RP_2", "04_cat", "05_cat", "PI_1", "PI_2")

coverage_cor_long <- as.data.frame(coverage_1Mw_cor) %>%
  tibble::rownames_to_column("Sample1") %>%
  pivot_longer(
    -Sample1,
    names_to = "Sample2",
    values_to = "Correlation"
  ) %>% 
  mutate(
    Sample1 = factor(Sample1, levels = all_barcodes_order),
    Sample2 = factor(Sample2, levels = all_barcodes_order)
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

ggplot(coverage_1Mw_wide, aes(x = Ctrl, y = `01`)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Ctrl reads",
    y = "01 reads",
    title = "Coverage reproducibility: Ctrl vs 01"
  ) +
  theme_minimal()

ggplot(coverage_1Mw_wide, aes(x = RP_1, y = RP_2)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "RP_1 reads",
    y = "RP_2 reads",
    title = "Coverage reproducibility: RP_1 vs RP_2"
  ) +
  theme_minimal()

ggplot(coverage_1Mw_wide, aes(x = PI_1, y = PI_2)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "PI_1 reads",
    y = "PI_2 reads",
    title = "Coverage reproducibility: PI_1 vs PI_2"
  ) +
  theme_minimal()


### CG bias (w/nanopore) ###

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_gc_file <- function(barcode) {
  dt <- fread(paste0("FastQ_processed/", barcode,"/", barcode, "_aligned_sorted_220M_primary_gc_bias_metrics.txt"),
              header = TRUE, skip = "#") %>% mutate(BARCODE=barcode)
  return(dt)
}

gc_bias_all <- rbindlist(lapply(barcodes, read_gc_file))


read_gc_file_N <- function(barcode) {
  dt <- fread(paste0("../piMDA_hgDNA_ONTseq_Mar26/FastQ_processed/barcode", barcode,"/barcode", barcode, "_PC_map_sorted_primary_gc_bias_metrics.txt"),
              header = TRUE, skip = "#") %>% mutate(BARCODE=barcode)
  return(dt)
}

barcodes_N <- c("01", "02_cat", "03_cat","04_cat", "05_cat")
gc_bias_all_N <- rbindlist(lapply(barcodes_N, read_gc_file_N))

gc_bias_all_comb <- rbind(gc_bias_all, gc_bias_all_N)

barcode_col <- c("gray70","lightblue","lightblue","salmon","salmon","gray40","red","red","darkblue","darkblue")


# Publication-Grade GC Bias Plot
p_GCbias <- ggplot(
  gc_bias_all_comb, 
  aes(x = GC, y = NORMALIZED_COVERAGE, color = BARCODE)
) +
  # Reference line at y = 1 representing ideal, unbiased coverage
  geom_hline(
    yintercept = 1, 
    linetype = "dashed", 
    color = "gray50", 
    linewidth = 0.5
  ) +
  # Subtle background points
  geom_point(alpha = 0.3, size = 1.2) +
  # Smooth fit curves per barcode
  geom_smooth(se = FALSE, linewidth = 0.85, span = 0.2) +
  # Custom color palette
  scale_color_manual(values = barcode_col) +
  # X-axis scaling (10% to 90% GC)
  scale_x_continuous(
    limits = c(10, 90),
    breaks = seq(10, 90, 10),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  # Y-axis scaling (0 to 4 normalized coverage)
  scale_y_continuous(
    limits = c(0, 4),
    breaks = seq(0, 4, 1),
    expand = expansion(mult = c(0.01, 0.03))
  ) +
  labs(
    title = "GC Bias by Barcode",
    x = "GC Content",
    y = "Normalized Coverage",
    color = "Barcode"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis typography
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    plot.title = element_text(face = "bold", size = 12, hjust = 0),
    # Subtle dashed grid lines for scanning deviation from y = 1 baseline
    panel.grid.major = element_line(color = "gray92", linetype = "dashed"),
    # Legend formatting
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

print(p_GCbias)


# COVERAGE BY CYTOBANDS
read_cov_cbands_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_cytobands_depth.tsv"), 
                      col.names = c( "chr","start","end","band","stain",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_cytobands_GC.tsv"),
                  col.names = c("chr","start","end","band","stain",
                                "pct_at", "pct_gc","num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_cytobands_cov.tsv"), 
                      col.names = c( "chr","start","end","band","stain","n_reads","cov_bases","span_bases",
                                     "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  return(cov_data)
}


barcodes <- c("Ctrl", "RP_1", "RP_2", "PI_1", "PI_2")

read_cov_cbands_all_bc <- rbindlist(lapply(barcodes, read_cov_cbands_file))

read_cov_cbands_all_bc_depth_stain <- read_cov_cbands_all_bc %>%
  group_by(barcode, stain) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    n_bands = n(),
    .groups = "drop"
  ) %>%
  filter(stain != "gvar") %>%
  mutate(
    stain = factor(
      stain,
      levels = c("gpos100", "gpos75", "gpos50", "gpos25", "gneg")
    )
  )

read_cov_cbands_all_bc_depth_stain

p_cytobands_depth <- ggplot(
  read_cov_cbands_all_bc_depth_stain, 
  aes(x = stain, y = mean_depth, fill = barcode)
) +
  # Dodged filled points with thin black border for high contrast
  geom_point(
    position = position_dodge(width = 0.55), # Spreads out sample points per stain category
    shape = 21,                              # Outlined circle
    size = 3.2,
    color = "black",                         # Crisp outer ring
    stroke = 0.4
  ) +
  # Unified publication palette with distinct shades for biological replicates
  scale_fill_manual(
    values = c(
      "Ctrl" = "#525252", # Medium Gray
      "RP_1" = "#08519c", # Dark Navy
      "RP_2" = "#08519c", # Soft Blue
      "PI_1" = "#a50f15", # Dark Red
      "PI_2" = "#a50f15"  # Soft Red/Coral
    ),
    labels = c("Ctrl", "RP 1", "RP 2", "PI 1", "PI 2")
  ) +
  # Safe Y-axis scaling (prevents clipping points near 0 or 50)
  scale_y_continuous(
    limits = c(0, 50),
    breaks = seq(0, 50, 10),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = "Cytoband Stain",
    y = "Mean Depth",
    fill = "Barcode"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis typography & rotated tick labels for stain names (gneg, gpos, gvar, etc.)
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

print(p_cytobands_depth)

read_cov_cbands_all_bc_ord <- read_cov_cbands_all_bc %>%
  filter(stain != "gvar") %>%
  mutate(
    stain = factor(
      stain,
      levels = c("gpos100", "gpos75", "gpos50", "gpos25", "gneg")
    )
  )

  

read_cytobands_hist_file_all <- function(barcode) {
  cov_data <- fread(paste0("grep -v 'all' FastQ_processed/",barcode,"/",barcode,"_220M_cytobands_cov_hist.tsv"), 
                    col.names = c("chr","start","end","band","stain","depth","cov_bases","span_bases",
                                  "coverage")) %>% mutate(barcode=barcode)
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")
read_cytpbands_hist_RowAll_bc <- rbindlist(lapply(barcodes, read_cytobands_hist_file_all))

read_cytpbands_hist_RowAll_bc_decay <- read_cytpbands_hist_RowAll_bc %>%
  group_by(barcode, stain, depth) %>%
  summarise(
    cov_bases = sum(cov_bases),
    span_bases = sum(span_bases),
    coverage = cov_bases / span_bases,
    .groups = "drop"
  ) %>%
  arrange(barcode, stain, depth) %>%
  group_by(barcode, stain) %>%
  mutate(
    breadth = rev(cumsum(rev(coverage)))
  ) %>%
  ungroup()


p_dec_cytobands <- ggplot(read_cytpbands_hist_RowAll_bc_decay, aes(x = depth, y = breadth, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8, alpha = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray40","red","red","darkblue","darkblue")) +
  xlim(1,50) +
  facet_wrap(~ stain) + 
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()

p_dec_cytobands


# COVERAGE BY CENSAT

read_cov_censat_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_censat_depth.tsv"), 
                      col.names = c(
                        "chr", "start", "end", "name", "score", "strand",
                        "thickStart", "thickEnd", "itemRgb",
                        "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_censat_GC.tsv"),
                   col.names = c("chr", "start", "end", "name", "score", "strand","thickStart", "thickEnd", "itemRgb", 
                                 "pct_at", "pct_gc","num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_censat_cov.tsv"), 
                    col.names = c( "chr", "start", "end", "name", "score", "strand","thickStart", "thickEnd", "itemRgb", "n_reads", "cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_censat_all_bc <- rbindlist(lapply(barcodes, read_cov_censat_file)) %>% mutate(
  satellite_type = case_when(
    grepl("^ct_", name)     ~ "ct",
    grepl("^censat_", name) ~ "other",
    grepl("^hor_", name)    ~ "αsat",
    grepl("^dhor_", name)   ~ "αsat",
    grepl("^hsat1A_", name) ~ "hsat1",
    grepl("^hsat1B_", name) ~ "hsat1",
    grepl("^hsat2_", name)  ~ "hsat2",
    grepl("^hsat3_", name)  ~ "hsat3",
    grepl("^bsat_", name)   ~ "βsat",
    grepl("^gsat_", name)   ~ "other",
    grepl("^mon_", name)    ~ "αsat",
    grepl("^rDNA_", name)   ~ "rDNA",
    TRUE ~ "other"
  ))

read_cov_censat_all_bc_DepthGC <- read_cov_censat_all_bc %>% group_by(barcode, satellite_type) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    n_censat = n(),
    .groups = "drop"
  )

read_cov_censat_all_bc_DepthGC


read_censat_hist_file_all <- function(barcode) {
  cov_data <- fread(
    cmd = paste0(
      "grep -v 'all' FastQ_processed/", barcode, "/",
      barcode, "_220M_censat_cov_hist.tsv"
    ),
    col.names = c(
      "chr", "start", "end", "name", "score", "strand",
      "thickStart", "thickEnd", "itemRgb",
      "depth", "cov_bases", "span_bases", "coverage"
    )
  ) %>%
    mutate(barcode = barcode)
  
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")
read_censat_hist_RowAll_bc <- rbindlist(lapply(barcodes, read_censat_hist_file_all))

read_censat_hist_RowAll_bc <- read_censat_hist_RowAll_bc %>% mutate(
  satellite_type = case_when(
    grepl("^ct_", name)     ~ "ct",
    grepl("^censat_", name) ~ "other",
    grepl("^hor_", name)    ~ "αsat",
    grepl("^dhor_", name)   ~ "αsat",
    grepl("^hsat1A_", name) ~ "hsat1",
    grepl("^hsat1B_", name) ~ "hsat1",
    grepl("^hsat2_", name)  ~ "hsat2",
    grepl("^hsat3_", name)  ~ "hsat3",
    grepl("^bsat_", name)   ~ "βsat",
    grepl("^gsat_", name)   ~ "other",
    grepl("^mon_", name)    ~ "αsat",
    grepl("^rDNA_", name)   ~ "rDNA",
    TRUE ~ "other"
  )) %>%
  mutate(
    subtype_info = str_extract(name, "\\(.*\\)"),
    satellite_subtype = if_else(
      !is.na(subtype_info),
      paste0(satellite_type, " ", subtype_info),
      satellite_type
    )
  )


total_span <- read_censat_hist_RowAll_bc %>%
  distinct(barcode, satellite_type, chr, start, end, name, .keep_all = TRUE) %>%
  group_by(barcode, satellite_type) %>%
  summarise(total_span = sum(span_bases), .groups = "drop")

read_censat_hist_RowAll_bc_decay <- read_censat_hist_RowAll_bc %>%
  group_by(barcode, satellite_type, depth) %>%
  summarise(
    cov_bases = sum(cov_bases),
    .groups = "drop"
  ) %>%
  left_join(total_span, by = c("barcode", "satellite_type")) %>%
  arrange(barcode, satellite_type, depth) %>%
  group_by(barcode, satellite_type) %>%
  mutate(
    breadth = rev(cumsum(rev(cov_bases))) / total_span
  ) %>%
  ungroup()

p_dec_censat <- ggplot(read_censat_hist_RowAll_bc_decay, aes(x = depth, y = breadth, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8, alpha = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray40","red","red","darkblue","darkblue")) +
  xlim(1,50) +
  facet_wrap(~ satellite_type) + 
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()

p_dec_censat


total_span_sub <- read_censat_hist_RowAll_bc %>%
  distinct(barcode, satellite_subtype, chr, start, end, name, .keep_all = TRUE) %>%
  group_by(barcode, satellite_subtype) %>%
  summarise(total_span = sum(span_bases), .groups = "drop")

read_censat_hist_RowAll_bc_decay_sub <- read_censat_hist_RowAll_bc %>%
  group_by(barcode, satellite_subtype, depth) %>%
  summarise(
    cov_bases = sum(cov_bases),
    .groups = "drop"
  ) %>%
  left_join(total_span_sub, by = c("barcode", "satellite_subtype")) %>%
  arrange(barcode, satellite_subtype, depth) %>%
  group_by(barcode, satellite_subtype) %>%
  mutate(
    breadth = rev(cumsum(rev(cov_bases))) / total_span
  ) %>%
  ungroup()

p_dec_censat_sub <- ggplot(read_censat_hist_RowAll_bc_decay_sub %>% filter(total_span > 500000),
                           aes(x = depth, y = breadth, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8, alpha = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray40","red","red","darkblue","darkblue")) +
  xlim(1,50) +
  facet_wrap(~ satellite_subtype) + 
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()

p_dec_censat_sub

censat_breadth_20 <- read_censat_hist_RowAll_bc_decay %>%
  filter(depth == 20) %>%
  complete(
    barcode,
    satellite_type,
    fill = list(breadth = 0)
  ) %>%
  mutate(
    satellite_type = factor(
      satellite_type,
      levels = c(
        "ct","censat","hsat1B", "hsat1A", "hsat2", "dhor","hor","mon",
        "hsat3", "bsat", "gsat","rDNA"  
      )
    ),
    barcode = factor(
      barcode,
      levels = c("Ctrl", "RP_1", "RP_2", "PI_1", "PI_2")
    )
  )

p_censat_breadth20 <- ggplot(
  censat_breadth_20,
  aes(x = satellite_type, y = breadth, fill = barcode)
) +
  # Dodged columns with crisp black borders and optimal bar width
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.75,
    color = "black",
    linewidth = 0.35
  ) + 
  # Unified publication color palette with distinct replicate shades
  scale_fill_manual(
    values = c(
      "Ctrl" = "#525252", # Medium Gray
      "RP_1" = "#08519c", # Dark Navy
      "RP_2" = "#08519c", # Soft Blue
      "PI_1" = "#a50f15", # Dark Red
      "PI_2" = "#a50f15"  # Soft Red/Coral
    ),
    labels = c("Ctrl", "RP 1", "RP 2", "PI 1", "PI 2")
  ) +
  # Percentage Y-axis scaling with clean top padding to prevent 100% bar clipping
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    labels = scales::percent,
    expand = expansion(mult = c(0, 0.04))
  ) +
  labs(
    x = "Satellite Type",
    y = "Breadth at ≥20× Coverage",
    fill = "Barcode" # Corrected from color = "barcode"
  ) +
  theme_classic(base_size = 12) +
  theme(
    # Axis text typography & rotated x-axis labels for long satellite names
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    # Subtle dashed horizontal grid lines for percentage reference
    panel.grid.major.y = element_line(color = "gray90", linetype = "dashed"),
    # Legend aesthetics
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

print(p_censat_breadth20)


# COVERAGE BY EXON
read_cov_exon_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_exon_depth.tsv"), 
                      col.names = c( "chr","start","end",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_exon_GC.tsv"),
                   col.names = c("chr","start","end",
                                 "pct_at", "pct_gc","num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id)
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_exon_cov.tsv"), 
                    col.names = c( "chr","start","end","n_reads","cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  return(cov_data)
}
barcodes <- c("Ctrl", "RP_1","RP_2","PI_1","PI_2")

read_cov_exon_all_bc <- rbindlist(lapply(barcodes, read_cov_exon_file))

read_cov_exon_all_bc_DepthGC <- read_cov_exon_all_bc %>% group_by(barcode) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    n_exon = n(),
    .groups = "drop"
  )
read_cov_exon_all_bc_DepthGC



read_exon_hist_file_all <- function(barcode) {
  cov_data <- fread(paste0("grep 'all' FastQ_processed/",barcode,"/",barcode,"_220M_exon_cov_hist.tsv"), 
                    col.names = c( "chr", "depth", "cov_bases","span_bases",
                                   "coverage")) %>% mutate(barcode=barcode)
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")
read_exon_hist_RowAll_bc <- rbindlist(lapply(barcodes, read_exon_hist_file_all))

read_exon_hist_RowAll_bc_decay <- read_exon_hist_RowAll_bc %>%
  arrange(barcode, depth) %>%
  group_by(barcode) %>%
  mutate(
    breadth = rev(cumsum(rev(coverage)))
  ) %>%
  ungroup()

p_dec_exon <- ggplot(read_exon_hist_RowAll_bc_decay, aes(x = depth, y = breadth, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8, alpha = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray40","red","red","darkblue","darkblue")) +
  xlim(1,50) +
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()

p_dec_exon


# COVERAGE BY CDS
read_cov_cds_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_CDS_depth.tsv"), 
                      col.names = c( "chr","start","end",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_CDS_GC.tsv"),
                   col.names = c("chr","start","end",
                                 "pct_at", "pct_gc","num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id)
  
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_CDS_cov.tsv"), 
                    col.names = c( "chr","start","end","n_reads","cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  return(cov_data)
}
barcodes <- c("Ctrl", "RP_1","RP_2","PI_1","PI_2")

read_cov_cds_all_bc <- rbindlist(lapply(barcodes, read_cov_cds_file))


read_cov_cds_all_bc_DepthGC <- read_cov_cds_all_bc %>% group_by(barcode) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    n_cds = n(),
    .groups = "drop"
  )
read_cov_cds_all_bc_DepthGC




read_CDS_hist_file_all <- function(barcode) {
  cov_data <- fread(paste0("grep 'all' FastQ_processed/",barcode,"/",barcode,"_220M_CDS_cov_hist.tsv"), 
                    col.names = c( "chr", "depth", "cov_bases","span_bases",
                                   "coverage")) %>% mutate(barcode=barcode)
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")
read_CDS_hist_RowAll_bc <- rbindlist(lapply(barcodes, read_CDS_hist_file_all))

read_CDS_hist_RowAll_bc_decay <- read_CDS_hist_RowAll_bc %>%
  arrange(barcode, depth) %>%
  group_by(barcode) %>%
  mutate(
    breadth = rev(cumsum(rev(coverage)))
  ) %>%
  ungroup()

p_dec_CDS <- ggplot(read_CDS_hist_RowAll_bc_decay, aes(x = depth, y = breadth, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8, alpha = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray40","red","red","darkblue","darkblue")) +
  xlim(1,50) +
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()

p_dec_CDS

# Telomeres
read_cov_telomeres_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_telomeres_depth.tsv"), 
                      col.names = c( "chr","start","end",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_telomeres_GC.tsv"),
                   col.names = c("chr", "start", "end",
                                 "pct_at", "pct_gc", "num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_telomeres_cov.tsv"), 
                    col.names = c( "chr","start","end","n_reads", "cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  
  return(cov_data)
}
barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_telomeres_all_bc <- rbindlist(lapply(barcodes, read_cov_telomeres_file))

read_cov_telomeres_all_bc_DepthGC <- read_cov_telomeres_all_bc %>% group_by(barcode) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    .groups = "drop"
  )
read_cov_telomeres_all_bc_DepthGC

# GC imperfect homopolymers
read_cov_imphomopGCge21_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_imphomopGCge21_depth.tsv"), 
                      col.names = c( "chr","start","end",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_imphomopGCge21_GC.tsv"),
                   col.names = c("chr", "start", "end",
                                 "pct_at", "pct_gc", "num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_imphomopGCge21_cov.tsv"), 
                    col.names = c( "chr","start","end","n_reads", "cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  
  return(cov_data)
}
barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_imphomopGCge21_all_bc <- rbindlist(lapply(barcodes, read_cov_imphomopGCge21_file))

read_cov_imphomopGCge21_all_bc_DepthGC <- read_cov_imphomopGCge21_all_bc %>% group_by(barcode) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    .groups = "drop"
  )
read_cov_imphomopGCge21_all_bc_DepthGC

# GC perfect homopolymers
read_cov_homopGCge21_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_homopGCge21_depth.tsv"), 
                      col.names = c( "chr","start","end",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_homopGCge21_GC.tsv"),
                   col.names = c("chr", "start", "end",
                                 "pct_at", "pct_gc", "num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_homopGCge21_cov.tsv"), 
                    col.names = c( "chr","start","end","n_reads", "cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  
  return(cov_data)
}
barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_homopGCge21_all_bc <- rbindlist(lapply(barcodes, read_cov_homopGCge21_file))

read_cov_homopGCge21_all_bc_DepthGC <- read_cov_homopGCge21_all_bc %>% group_by(barcode) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    .groups = "drop"
  )
read_cov_homopGCge21_all_bc_DepthGC

# CpG islands
read_cov_cpg_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_CpG_depth.tsv"), 
                      col.names = c( "chr","start","end",
                                     "name","length", "CpG_count", "GC_count",
                                     "CpG_percent", "GC_percent", "ObsExp",
                                     "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_CpG_GC.tsv"),
                   col.names = c("chr", "start", "end", "name", "span_bases","cpg_count", "covered_bases", 
                                 "mean_depth","pct_covered", "frac_covered", "pct_at", "pct_gc",
                                 "num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_CpG_cov.tsv"), 
                    col.names = c( "chr","start","end","name","length", "CpG_count", "GC_count", "CpG_percent", "GC_percent", "ObsExp", "n_reads", "cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  
  return(cov_data)
}
barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_cpg_all_bc <- rbindlist(lapply(barcodes, read_cov_cpg_file))


read_cov_cpg_all_bc_DepthGC <- read_cov_cpg_all_bc %>% group_by(barcode) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    n_cpg_islands = n(),
    .groups = "drop"
  )
read_cov_cpg_all_bc_DepthGC



read_CpG_hist_file_all <- function(barcode) {
  cov_data <- fread(paste0("grep 'all' FastQ_processed/",barcode,"/",barcode,"_220M_CpG_cov_hist.tsv"), 
                    col.names = c( "chr", "depth", "cov_bases","span_bases",
                                   "coverage")) %>% mutate(barcode=barcode)
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")
read_CpG_hist_RowAll_bc <- rbindlist(lapply(barcodes, read_CpG_hist_file_all))

read_CpG_hist_RowAll_bc_decay <- read_CpG_hist_RowAll_bc %>%
  arrange(barcode, depth) %>%
  group_by(barcode) %>%
  mutate(
    breadth = rev(cumsum(rev(coverage)))
  ) %>%
  ungroup()

p_dec_CpG <- ggplot(read_CpG_hist_RowAll_bc_decay, aes(x = depth, y = breadth, color=barcode)) +
  geom_step(direction = "hv", linewidth = 0.8, alpha = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_color_manual(values = c("gray40","red","red","darkblue","darkblue")) +
  xlim(1,50) +
  labs(x = "Coverage depth (X)",
       y = "Fraction of genome ≥ X coverage",
       title = "Coverage decay (mosdepth global distribution)") +
  theme_minimal()

p_dec_CpG



# COVERAGE BY REPEAT MASKER

read_cov_repeatmasker_file <- function(barcode) {
  depth_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_RepeatMasker_depth.tsv"), 
                      col.names = c(
                        "chr", "start", "end", "rep_name", "score", "strand", "rep_class","rep_family","div","repeat_id", 
                        "depth"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(depth, span_id) 
  GC_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_RepeatMasker_GC.tsv"),
                   col.names = c("chr", "start", "end", "rep_name", "score", "strand", "rep_class","rep_family","div","repeat_id",
                                 "pct_at", "pct_gc","num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                                 "seq_len")) %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% select(pct_gc, span_id) 
  cov_data <- fread(paste0("FastQ_processed/",barcode,"/",barcode,"_220M_RepeatMasker_cov.tsv"), 
                    col.names = c( "chr", "start", "end", "rep_name", "score", "strand", "rep_class","rep_family","div","repeat_id", "n_reads", "cov_bases","span_bases",
                                   "coverage"))  %>% mutate(barcode=barcode, span_id = paste0(barcode,"_",chr,"_",start,"_",end)) %>% left_join(depth_data, by="span_id") %>% left_join(GC_data, by="span_id")
  
  return(cov_data)
}

barcodes <- c("Ctrl","RP_1","RP_2","PI_1","PI_2")

read_cov_repmask_all_bc <- rbindlist(lapply(barcodes, read_cov_repeatmasker_file))

read_cov_repmask_all_bc_DepthGC <- read_cov_repmask_all_bc %>% group_by(barcode, rep_family) %>%
  summarise(
    mean_depth = weighted.mean(depth, w = span_bases, na.rm = TRUE),
    mean_GC = weighted.mean(pct_gc, w = span_bases, na.rm = TRUE),
    total_bases = sum(span_bases, na.rm = TRUE),
    .groups = "drop"
  )

read_cov_repmask_all_bc_DepthGC



# plot all strats in depth vs GC

strats_depth_GC <- rbind(read_cov_cpg_all_bc_DepthGC %>% mutate(region = "CpG") %>% select(-n_cpg_islands),
                         #read_cov_cbands_all_bc_depth_stain %>% mutate(region = stain) %>% select(-stain, -n_bands),
                         read_cov_censat_all_bc_DepthGC %>% filter(satellite_type %in% c("hsat1","hsat2","hsat3","αsat","βsat","rDNA")) %>% mutate(region = satellite_type) %>% select(-satellite_type, -n_censat),
                         read_cov_exon_all_bc_DepthGC %>% mutate(region = "Exon") %>% select(-n_exon),
                         read_cov_cds_all_bc_DepthGC %>% mutate(region = "CDS") %>% select(-n_cds),
                         read_cov_telomeres_all_bc_DepthGC %>% mutate(region = "Telomeres"),
                         read_cov_imphomopGCge21_all_bc_DepthGC %>% mutate(region = "G/C Homopolymer\n(≥21 bp, imperfect)"),
                         read_cov_homopGCge21_all_bc_DepthGC %>% mutate(region = "G/C Homopolymer\n(≥21 bp, perfect)")) %>% 
                         mutate(barcode = factor(barcode, levels = c("Ctrl", "RP_1", "RP_2", "PI_1", "PI_2"))) %>%
                         group_by(region) %>%
                          mutate(
                            relative_depth = mean_depth / mean_depth[barcode == "Ctrl"]
                          ) %>%
                          ungroup()

region_gc <- strats_depth_GC %>%
  filter(barcode == "Ctrl") %>%
  select(barcode,region, mean_GC)

library(ggbreak)

p_strats_depth_gc <- ggplot(strats_depth_GC %>% filter(barcode != "Ctrl"), aes(mean_GC, relative_depth)) +
  geom_vline(data = region_gc, aes(xintercept = mean_GC), color = "gray80", linetype = "dashed", linewidth = 0.4) +
  geom_text(data = region_gc, aes(x = mean_GC, y = Inf, label = region), angle = 90, vjust = 1.2, hjust = 1.1, color = "grey20", size = 3.5, inherit.aes = FALSE) +
  geom_point(aes(fill = barcode), shape = 21, size = 2.8, color = "black", stroke = 0.4, alpha = 0.8) +
  scale_fill_manual(name = "Condition", values = c(RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15"), labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2")) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(0.02, 0.02)), breaks = seq(0.2, 0.9, by = 0.1)) +
  coord_cartesian(xlim = c(0.2, 0.9), clip = "off") +
  labs(x = "GC Content", y = "Mean Depth Relative to Non-amplified") +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black", size = 10), axis.text.x = element_text(color = "black"),
    axis.title = element_text(face = "bold"), axis.title.y = element_text(margin = margin(r = 8)), axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "right", legend.title = element_text(face = "bold", size = 10), legend.text = element_text(size = 9.5),
    plot.margin = margin(t = 18, r = 10, b = 10, l = 10)
  )

p_strats_depth_gc

p_strats_depth_gc +
  scale_x_break(c(0.25, 0.25), scales = 0) +
  scale_x_break(c(0.35, 0.35), scales = 20) +
  scale_x_break(c(0.55, 0.55), scales = 2)



### SNV stats (Gatk)

SNV_dp_metrics <- read_tsv("amplification_metrics_SNV.summary.tsv")

cols <- c(Ctrl = "#737373", RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15")

p_SNV_prec_rec <- SNV_dp_metrics %>%
  filter(query_min_dp == 10) %>%
  ggplot(aes(x = precision, y = sensitivity_recall, color = sample, fill = sample)) +
  geom_point(shape = 21, size = 3, stroke = 0.5, alpha = 0.85) +
  scale_color_manual(
    name = "Condition",
    values = cols,
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2", Ctrl = "Ctrl")
  ) +
  scale_fill_manual(
    name = "Condition",
    values = cols,
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2", Ctrl = "Ctrl")
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = scales::number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = scales::number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = "Precision",
    y = "Sensitivity"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    panel.grid.major = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10)
  )

print(p_SNV_prec_rec)

  #SNPs VAF distribution

SNV_dp_sites <- read_tsv("amplification_metrics_SNV.per_site.tsv")

ab_data_filtered <- SNV_dp_sites %>%
  mutate(
    QUERY_AB = as.numeric(QUERY_AB),
    QUERY_DP = as.numeric(QUERY_DP)
  ) %>%
  filter(
    QUERY_MIN_DP == 10,
    QUERY_DP > 10,
    !is.na(QUERY_AB),
    between(QUERY_AB, 0.05, 0.95)  # Filters strictly for 0.1 <= QUERY_AB <= 0.9
  ) %>%
  mutate(
    SAMPLE = factor(SAMPLE, levels = c("Ctrl", "RP_1", "RP_2", "PI_1", "PI_2"))
  )

plot_ab_balance <- ggplot(ab_data_filtered, aes(x = QUERY_AB, fill = SAMPLE, color = NULL)) +
  geom_histogram(
    aes(y = after_stat(count / sum(count))), 
    binwidth = 0.02, 
    alpha = 0.45, 
    position = "identity"
  ) +
  facet_wrap(~SAMPLE, nrow = 1) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = cols) +
  #scale_color_manual(values = cols) +
  labs(
    title = "Allele Balance Distribution",
    x = "Fraction of the alternative allele",
    y = "Percentage of Heterozygous Calls"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

plot_ab_balance


  #SNV vs dp in CDS-CpG

SNV_dp_metrics_CDS_CpG <- read_tsv("amplification_metrics_CDS-CpG_SNV.summary.tsv")
total_truth_snps <- unique(SNV_dp_metrics_CDS_CpG$ctrl_truth_snps)[1]

p_SNV_dp_metrics <- ggplot(SNV_dp_metrics_CDS_CpG %>% filter(sample != "Ctrl"), aes(x = query_min_dp, y = sensitivity_recall, group = sample)) +
  geom_line(aes(color = sample), linetype = "solid", linewidth = 0.7) +
  geom_point(aes(fill = sample), shape = 21, size = 2.8, color = "black", stroke = 0.4, alpha = 0.8) +
  scale_color_manual(
    name = "Condition",
    values = c(RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15"),
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2")
  ) +
  scale_fill_manual(
    name = "Condition",
    values = c(RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15"),
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2")
  ) +
  scale_x_continuous(
    breaks = c(10, 25, 50, 100),
    expand = expansion(mult = c(0.04, 0.04))
  ) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05)),
    sec.axis = sec_axis(
      ~ . * total_truth_snps,
      name = "True Positives (TP)",
      labels = scales::label_comma()
    )
  ) +
  coord_cartesian(clip = "off") +
  labs(x = "Calling Depth Threshold", y = "Sensitivity") +
  theme_classic(base_size = 11) +
  xlim(0,100)+
  theme(
    axis.text = element_text(color = "black", size = 10),
    axis.text.x = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.y.right = element_text(margin = margin(l = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9.5),
    plot.margin = margin(t = 18, r = 10, b = 10, l = 10)
  )

p_SNV_dp_metrics




  #Discovery of SNPs with sequenced bases

SNV_dp_metrics_1M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_1M_SNV.summary.tsv")
SNV_dp_metrics_5M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_5M_SNV.summary.tsv")
SNV_dp_metrics_10M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_10M_SNV.summary.tsv")
SNV_dp_metrics_20M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_20M_SNV.summary.tsv")
SNV_dp_metrics_50M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_50M_SNV.summary.tsv")
SNV_dp_metrics_220M <- read_tsv("amplification_metrics_CDS-CpG_SNV.summary.tsv")

SNV_dp_metrics_XM <- rbind(
  SNV_dp_metrics_1M %>% mutate(M_read_pairs = 1),
  SNV_dp_metrics_5M %>% mutate(M_read_pairs = 5),
  SNV_dp_metrics_10M %>% mutate(M_read_pairs = 10),
  SNV_dp_metrics_20M %>% mutate(M_read_pairs = 20),
  SNV_dp_metrics_50M %>% mutate(M_read_pairs = 50),
  SNV_dp_metrics_220M %>% filter(query_min_dp == 10) %>% mutate(M_read_pairs = 220)
)

SNV_dp_metrics_XM

SNV_dp_metrics_long <- SNV_dp_metrics_XM %>%
  pivot_longer(
    cols = c(query_callable_snps, TP),
    names_to = "metric",
    values_to = "count"
  ) %>%
  mutate(metric = factor(
    metric,
    levels = c("query_callable_snps", "TP"),
    labels = c("Callable SNPs", "True Positives (TP)")
  ))

cols <- c(Ctrl="#737373", RP_1="#08519c", RP_2="#08519c", PI_1="#a50f15", PI_2="#a50f15")

p_callable_and_tp <- SNV_dp_metrics_XM %>% filter(M_read_pairs < 100) %>%
  pivot_longer(c(query_callable_snps, TP), names_to = "metric", values_to = "count") %>%
  mutate(metric = factor(metric, levels = c("query_callable_snps", "TP"), labels = c("Callable SNPs", "True Positives (TP)"))) %>%
  ggplot(aes(M_read_pairs, count, color = sample, group = interaction(sample, metric))) +
  geom_point(data = \(.x) filter(.x, metric == "Callable SNPs"),aes(fill = sample), shape = 21, size = 2.8, stroke = 0.4, alpha = 0.9) +
  #geom_point(data = \(.x) filter(.x, metric == "True Positives (TP)"), aes(fill = sample), shape = 21, size = 2.8, stroke = 0.4, alpha = 0.9) +
  geom_line(data = \(.x) filter(.x, metric == "Callable SNPs"), aes(color = sample), linetype = "solid", linewidth = 0.7) +
  #geom_line(data = \(.x) filter(.x, metric == "True Positives (TP)"), aes(color = sample), linetype = "solid", linewidth = 0.7) +
  scale_color_manual(name = "Condition", values = cols) +
  scale_fill_manual(name = "Condition", values = cols) +
  scale_x_continuous(breaks = sort(unique(SNV_dp_metrics_XM$M_read_pairs)), expand = expansion(mult = 0.04)) +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA), expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Sequencing Depth (M Read Pairs)", y = "Number of Called SNVs") +
  theme_classic(base_size = 11) +
  xlim(0,50)+
  theme(
    axis.text = element_text(color = "black"), axis.title = element_text(face = "bold"),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.title = element_text(face = "bold")
  )

print(p_callable_and_tp)


  #SNPs correlation

SNV_dp_sites_CC <- read_tsv("amplification_metrics_CDS-CpG_SNV.per_site.tsv")

compare_replicates_grouped <- function(df, sample1, sample2, target_min_dp = 10) {
  
  # 1. Filter per-site data for target depth and sample pair
  pair_df <- df %>%
    filter(QUERY_MIN_DP == target_min_dp,
           SAMPLE %in% c(sample1, sample2)) %>%
    mutate(site_id = paste(CHROM, POS, REF, ALT, sep = ":"))
  
  # 2. Pivot to wide format to evaluate samples side-by-side per site
  wide_df <- pair_df %>%
    select(site_id, CTRL_CLASS, SAMPLE, QUERY_DEPTH_CLASS, QUERY_GT) %>%
    pivot_wider(
      id_cols = c(site_id, CTRL_CLASS),
      names_from = SAMPLE,
      values_from = c(QUERY_DEPTH_CLASS, QUERY_GT)
    )
  
  dp_col1 <- paste0("QUERY_DEPTH_CLASS_", sample1)
  dp_col2 <- paste0("QUERY_DEPTH_CLASS_", sample2)
  gt_col1 <- paste0("QUERY_GT_", sample1)
  gt_col2 <- paste0("QUERY_GT_", sample2)
  
  # 3. Base Universe: Positions callable in BOTH query samples
  both_callable <- wide_df %>%
    filter(.data[[dp_col1]] == "callable",
           .data[[dp_col2]] == "callable")
  
  # 4. Define the 4 group subsets
  groups <- list(
    "Both Samples Callable" = 
      both_callable,
    
    "Both Samples + Control Callable" = 
      both_callable %>% filter(CTRL_CLASS != "uncallable"),
    
    "Both Samples + Control 0/0" = 
      both_callable %>% filter(CTRL_CLASS == "hom_ref"),
    
    "Both Samples Callable + Control Uncallable" = 
      both_callable %>% filter(CTRL_CLASS == "uncallable")
  )
  
  # 5. Helper function to compute 2x2 contingency values per group
  eval_group <- function(group_name, group_df) {
    if (nrow(group_df) == 0) {
      return(tibble(
        Comparison         = paste(sample1, "vs", sample2),
        Group              = group_name,
        `Total Sites`      = 0,
        `Shared Positives` = 0,
        `Positive in 1`    = 0,
        `Positive in 2`    = 0,
        `Negative Both`    = 0,
        `Jaccard Index`    = NA_real_,
        `Odds Ratio`       = NA_real_,
        `P-value`          = NA_real_
      ))
    }
    
    # Classify non-reference variant calls (Positive) vs hom-ref (Negative)
    s1_pos <- !group_df[[gt_col1]] %in% c("0/0", ".") & !is.na(group_df[[gt_col1]])
    s2_pos <- !group_df[[gt_col2]] %in% c("0/0", ".") & !is.na(group_df[[gt_col2]])
    
    shared_pos <- sum(s1_pos & s2_pos)
    pos1_only  <- sum(s1_pos & !s2_pos)
    pos2_only  <- sum(!s1_pos & s2_pos)
    neg_both   <- sum(!s1_pos & !s2_pos)
    
    union_pos  <- shared_pos + pos1_only + pos2_only
    jaccard    <- if (union_pos > 0) shared_pos / union_pos else 0
    
    # Contingency Matrix for Fisher's Exact Test
    tab <- matrix(
      c(shared_pos, pos2_only, pos1_only, neg_both),
      nrow = 2,
      byrow = FALSE
    )
    
    fisher_res <- tryCatch(
      fisher.test(tab, alternative = "greater"),
      error = function(e) list(estimate = NA_real_, p.value = 1)
    )
    
    or_val <- unname(fisher_res$estimate)
    p_val  <- fisher_res$p.value
    
    tibble(
      Comparison         = paste(sample1, "vs", sample2),
      Group              = group_name,
      `Total Sites`      = nrow(group_df),
      `Shared Positives` = shared_pos,
      `Positive in 1`    = pos1_only,
      `Positive in 2`    = pos2_only,
      `Negative Both`    = neg_both,
      `Jaccard Index`    = round(jaccard, 4),
      `Odds Ratio`       = ifelse(is.na(or_val) || is.infinite(or_val), NA_real_, round(or_val, 2)),
      `P-value`          = ifelse(is.na(p_val), NA_real_, signif(p_val, 4))
    )
  }
  
  map2_dfr(names(groups), groups, eval_group)
}


# Run across replicate pairs
summary_table <- bind_rows(
  compare_replicates_grouped(SNV_dp_sites, "PI_1", "PI_2", target_min_dp = 10),
  compare_replicates_grouped(SNV_dp_sites, "RP_1", "RP_2", target_min_dp = 10)
)

print(summary_table)

FP_SNV_summary_table_plot <- summary_table %>%
  # Extract Method ("PI" or "RP")
  mutate(Method = factor(str_extract(Comparison, "^[^_]+"), levels = c("RP","PI"))) %>%
  select(Comparison, Method, Group, `Shared Positives`, `Positive in 1`, `Positive in 2`) %>%
  pivot_longer(
    cols = c(`Positive in 1`, `Shared Positives`, `Positive in 2`),
    names_to = "Category",
    values_to = "Count"
  ) %>%
  mutate(
    # Clean and wrap group names for concise x-axis labels
    Group_label = case_when(
      Group == "Both Samples Callable" ~ "Both\nCallable",
      Group == "Both Samples + Control Callable" ~ "Both +\nCtrl Callable",
      Group == "Both Samples + Control 0/0" ~ "Both +\nCtrl 0/0",
      Group == "Both Samples Callable + Control Uncallable" ~ "Both +\nCtrl Uncallable",
      TRUE ~ Group
    ),
    Group_label = factor(Group_label, levels = c(
      "Both\nCallable",
      "Both +\nCtrl Callable",
      "Both +\nCtrl 0/0",
      "Both +\nCtrl Uncallable"
    )),
    # CRITICAL: Order factor levels so "Shared Positives" is stacked in the MIDDLE
    Category = factor(Category, levels = c("Positive in 1", "Shared Positives", "Positive in 2")),
    # Map fill colors by method and category
    FillGroup = case_when(
      Category == "Shared Positives" ~ paste(Method, "shared"),
      TRUE ~ paste0(Method, "-specific")
    ),
    FillGroup = factor(FillGroup, levels = c("RP-specific", "RP shared", "PI shared", "PI-specific"))
  )

# 2. Generate Plot with 8 bars (4 RP + 4 PI)
p_FP_overlap <- ggplot(
  FP_SNV_summary_table_plot,
  aes(x = Group_label, y = Count, fill = FillGroup, group = Category)
) +
  geom_col(width = 0.6, color = "black", linewidth = 0.35) +
  # Separate into 4 RP + 4 PI bars via panel faceting
  facet_wrap(~ Method, scales = "free_x") +
  scale_fill_manual(
    values = c(
      "RP-specific" = "#08519c",
      "RP shared"   = "#6baed6",
      "PI shared"   = "#fb6a4a",
      "PI-specific" = "#a50f15"
    ),
    labels = c(
      "RP-specific SNVs",
      "RP shared SNVs",
      "PI shared SNVs",
      "PI-specific SNVs"
    ),
    name = NULL
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(x = NULL, y = "Number of SNVs") +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.text.x = element_text(size = 8.5),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "right",
    legend.text = element_text(size = 9.5),
    plot.margin = margin(t = 12, r = 10, b = 10, l = 10)
  )

p_FP_overlap




### Indels ###
INDEL_dp_metrics <- read_tsv("amplification_metrics_INDEL.summary.tsv")
p_INDEL_prec_rec <- INDEL_dp_metrics %>%
  filter(query_min_dp == 10) %>%
  ggplot(aes(x = precision, y = sensitivity_recall, color = sample, fill = sample)) +
  geom_point(shape = 21, size = 3, stroke = 0.5, alpha = 0.85) +
  scale_color_manual(
    name = "Condition",
    values = cols,
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2", Ctrl = "Ctrl")
  ) +
  scale_fill_manual(
    name = "Condition",
    values = cols,
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2", Ctrl = "Ctrl")
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = scales::number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = scales::number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = "Precision",
    y = "Sensitivity"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    panel.grid.major = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10)
  )

print(p_INDEL_prec_rec)

#SNPs VAF distribution

INDEL_dp_sites <- read_tsv("amplification_metrics_INDEL.per_site.tsv")

ab_data_filtered_indel <- INDEL_dp_sites %>%
  mutate(
    QUERY_AB = as.numeric(QUERY_AB),
    QUERY_DP = as.numeric(QUERY_DP)
  ) %>%
  filter(
    QUERY_MIN_DP == 10,
    QUERY_DP > 10,
    !is.na(QUERY_AB),
    between(QUERY_AB, 0.05, 0.95)  # Filters strictly for 0.1 <= QUERY_AB <= 0.9
  ) %>%
  mutate(
    SAMPLE = factor(SAMPLE, levels = c("Ctrl", "RP_1", "RP_2", "PI_1", "PI_2"))
  )

plot_ab_balance_indel <- ggplot(ab_data_filtered_indel, aes(x = QUERY_AB, fill = SAMPLE, color = NULL)) +
  geom_histogram(
    aes(y = after_stat(count / sum(count))), 
    binwidth = 0.02, 
    alpha = 0.45, 
    position = "identity"
  ) +
  facet_wrap(~SAMPLE, nrow = 1) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = cols) +
  #scale_color_manual(values = cols) +
  labs(
    title = "Allele Balance Distribution",
    x = "Fraction of the alternative allele",
    y = "Percentage of Heterozygous Calls"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

plot_ab_balance_indel


INDEL_dp_metrics_CC <- read_tsv("amplification_metrics_CpG-CDS_INDEL.summary.tsv")
total_truth_indel <- unique(INDEL_dp_metrics_CC$ctrl_truth_indels)[1]

p_INDEL_dp_metrics <- ggplot(INDEL_dp_metrics_CC, aes(x = query_min_dp, y = sensitivity_recall, group = sample)) +
  geom_line(aes(color = sample), linetype = "solid", linewidth = 0.7) +
  geom_point(aes(fill = sample), shape = 21, size = 2.8, color = "black", stroke = 0.4, alpha = 0.8) +
  scale_color_manual(
    name = "Condition",
    values = c(RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15"),
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2")
  ) +
  scale_fill_manual(
    name = "Condition",
    values = c(RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15"),
    labels = c(RP_1 = "RP 1", RP_2 = "RP 2", PI_1 = "PI 1", PI_2 = "PI 2")
  ) +
  scale_x_continuous(breaks = c(10, 25, 50, 100), expand = expansion(mult = c(0.04, 0.04))) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05)),
    sec.axis = sec_axis(~ . * total_truth_indel, name = "True Positives (TP)", labels = scales::label_comma())
  ) +
  coord_cartesian(clip = "off") +
  labs(x = "Calling Depth Threshold", y = "Sensitivity") +
  theme_classic(base_size = 11) +
  xlim(0,100)+
  theme(
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.title.y.right = element_text(margin = margin(l = 8)),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10)
  )

print(p_INDEL_dp_metrics)


  #Discovery of indels with different depth

INDEL_dp_metrics_1M  <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_1M_INDEL.summary.tsv")
INDEL_dp_metrics_5M  <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_5M_INDEL.summary.tsv")
INDEL_dp_metrics_10M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_10M_INDEL.summary.tsv")
INDEL_dp_metrics_20M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_20M_INDEL.summary.tsv")
INDEL_dp_metrics_50M <- read_tsv("FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_50M_INDEL.summary.tsv")

INDEL_dp_metrics_XM <- bind_rows(
  INDEL_dp_metrics_1M  %>% mutate(M_read_pairs = 1),
  INDEL_dp_metrics_5M  %>% mutate(M_read_pairs = 5),
  INDEL_dp_metrics_10M %>% mutate(M_read_pairs = 10),
  INDEL_dp_metrics_20M %>% mutate(M_read_pairs = 20),
  INDEL_dp_metrics_50M %>% mutate(M_read_pairs = 50)
)


cols <- c(Ctrl = "#737373", RP_1 = "#08519c", RP_2 = "#08519c", PI_1 = "#a50f15", PI_2 = "#a50f15")

p_callable_and_tp_indels <- INDEL_dp_metrics_XM %>% filter(M_read_pairs < 100, query_min_dp == 10) %>%
  pivot_longer(c(query_callable_indels, TP), names_to = "metric", values_to = "count") %>%
  mutate(metric = factor(metric, levels = c("query_callable_indels", "TP"), labels = c("Callable Indels", "True Positives (TP)"))) %>%
  ggplot(aes(M_read_pairs, count, color = sample, group = interaction(sample, metric))) +
  geom_point(data = \(.x) filter(.x, metric == "Callable Indels"),  aes(fill = sample), shape = 21, size = 2.8, stroke = 0.4, alpha = 0.9) +
  geom_line(data = \(.x) filter(.x, metric == "Callable Indels"), aes(color = sample), linetype = "solid", linewidth = 0.7) +
  #geom_point(data = \(.x) filter(.x, metric == "True Positives (TP)"), aes(fill = sample), shape = 21, size = 2.8, stroke = 0.4, alpha = 0.9) +
  scale_color_manual(name = "Condition", values = cols) +
  scale_fill_manual(name = "Condition", values = cols) +
  scale_x_continuous(breaks = sort(unique(INDEL_dp_metrics_XM$M_read_pairs)), expand = expansion(mult = 0.04)) +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Sequencing Depth (M Read Pairs)", y = "Number of Called Indels") +
  theme_classic(base_size = 11) +
  xlim(0,50)+
  theme(
    axis.text = element_text(color = "black"), axis.title = element_text(face = "bold"),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.title = element_text(face = "bold")
  )

print(p_callable_and_tp_indels)

  #Overlaps test

compare_replicates_grouped <- function(df, sample1, sample2, target_min_dp = 10) {
  pair_df <- df %>%
    filter(QUERY_MIN_DP == target_min_dp, SAMPLE %in% c(sample1, sample2)) %>%
    mutate(site_id = paste(CHROM, POS, REF, ALT, sep = ":"))
  
  wide_df <- pair_df %>%
    select(site_id, CTRL_CLASS, SAMPLE, QUERY_DEPTH_CLASS, QUERY_GT) %>%
    pivot_wider(
      id_cols = c(site_id, CTRL_CLASS),
      names_from = SAMPLE,
      values_from = c(QUERY_DEPTH_CLASS, QUERY_GT)
    )
  
  dp_col1 <- paste0("QUERY_DEPTH_CLASS_", sample1)
  dp_col2 <- paste0("QUERY_DEPTH_CLASS_", sample2)
  gt_col1 <- paste0("QUERY_GT_", sample1)
  gt_col2 <- paste0("QUERY_GT_", sample2)
  
  both_callable <- wide_df %>%
    filter(.data[[dp_col1]] == "callable", .data[[dp_col2]] == "callable")
  
  groups <- list(
    "Both Samples Callable"                      = both_callable,
    "Both Samples + Control Callable"            = both_callable %>% filter(CTRL_CLASS != "uncallable"),
    "Both Samples + Control 0/0"                 = both_callable %>% filter(CTRL_CLASS == "hom_ref"),
    "Both Samples Callable + Control Uncallable" = both_callable %>% filter(CTRL_CLASS == "uncallable")
  )
  
  eval_group <- function(group_name, group_df) {
    if (nrow(group_df) == 0) {
      return(tibble(
        Comparison = paste(sample1, "vs", sample2), Group = group_name,
        `Total Sites` = 0, `Shared Positives` = 0, `Positive in 1` = 0,
        `Positive in 2` = 0, `Negative Both` = 0, `Jaccard Index` = NA_real_,
        `Odds Ratio` = NA_real_, `P-value` = NA_real_
      ))
    }
    
    s1_pos <- !group_df[[gt_col1]] %in% c("0/0", ".") & !is.na(group_df[[gt_col1]])
    s2_pos <- !group_df[[gt_col2]] %in% c("0/0", ".") & !is.na(group_df[[gt_col2]])
    
    shared_pos <- sum(s1_pos & s2_pos)
    pos1_only  <- sum(s1_pos & !s2_pos)
    pos2_only  <- sum(!s1_pos & s2_pos)
    neg_both   <- sum(!s1_pos & !s2_pos)
    
    union_pos  <- shared_pos + pos1_only + pos2_only
    jaccard    <- if (union_pos > 0) shared_pos / union_pos else 0
    
    tab <- matrix(c(shared_pos, pos2_only, pos1_only, neg_both), nrow = 2, byrow = FALSE)
    fisher_res <- tryCatch(fisher.test(tab, alternative = "greater"), error = function(e) list(estimate = NA_real_, p.value = 1))
    
    tibble(
      Comparison         = paste(sample1, "vs", sample2),
      Group              = group_name,
      `Total Sites`      = nrow(group_df),
      `Shared Positives` = shared_pos,
      `Positive in 1`    = pos1_only,
      `Positive in 2`    = pos2_only,
      `Negative Both`    = neg_both,
      `Jaccard Index`    = round(jaccard, 4),
      `Odds Ratio`       = ifelse(is.na(fisher_res$estimate) || is.infinite(fisher_res$estimate), NA_real_, round(fisher_res$estimate, 2)),
      `P-value`          = ifelse(is.na(fisher_res$p.value), NA_real_, signif(fisher_res$p.value, 4))
    )
  }
  
  map2_dfr(names(groups), groups, eval_group)
}

summary_table_indels <- bind_rows(
  compare_replicates_grouped(INDEL_dp_sites, "PI_1", "PI_2", target_min_dp = 10),
  compare_replicates_grouped(INDEL_dp_sites, "RP_1", "RP_2", target_min_dp = 10)
)

FP_INDEL_summary_table_plot <- summary_table_indels %>%
  mutate(Method = factor(str_extract(Comparison, "^[^_]+"), levels = c("RP", "PI"))) %>%
  select(Comparison, Method, Group, `Shared Positives`, `Positive in 1`, `Positive in 2`) %>%
  pivot_longer(cols = c(`Positive in 1`, `Shared Positives`, `Positive in 2`), names_to = "Category", values_to = "Count") %>%
  mutate(
    Group_label = case_when(
      Group == "Both Samples Callable" ~ "Both Callable",
      Group == "Both Samples + Control Callable" ~ "Both + Ctrl Callable",
      Group == "Both Samples + Control 0/0" ~ "Both + Ctrl 0/0",
      Group == "Both Samples Callable + Control Uncallable" ~ "Both + Ctrl Uncallable",
      TRUE ~ Group
    ),
    Group_label = factor(Group_label, levels = c("Both Callable", "Both + Ctrl Callable", "Both + Ctrl 0/0", "Both + Ctrl Uncallable")),
    Category = factor(Category, levels = c("Positive in 1", "Shared Positives", "Positive in 2")),
    FillGroup = factor(
      case_when(Category == "Shared Positives" ~ paste(Method, "shared"), TRUE ~ paste0(Method, "-specific")),
      levels = c("RP-specific", "RP shared", "PI shared", "PI-specific")
    )
  )

p_FP_overlap_indels <- ggplot(FP_INDEL_summary_table_plot, aes(x = Group_label, y = Count, fill = FillGroup, group = Category)) +
  geom_col(width = 0.55, color = "black", linewidth = 0.35) +
  facet_wrap(~ Method) +
  scale_fill_manual(
    values = c("RP-specific" = "#08519c", "RP shared" = "#6baed6", "PI shared" = "#fb6a4a", "PI-specific" = "#a50f15"),
    breaks = c("RP-specific", "RP shared"),
    labels = c("Replicate-specific Indels", "Shared Indels"),
    name = NULL
  ) +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Number of Indels") +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black", size = 9),
    axis.text.x = element_text(size = 8.5, angle = 35, hjust = 1, vjust = 1),
    axis.title = element_text(face = "bold"),
    axis.title.y = element_text(margin = margin(r = 8)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.major.y = element_line(color = "gray92", linetype = "dotted", linewidth = 0.3),
    legend.position = "top",
    legend.text = element_text(size = 9.5),
    plot.margin = margin(t = 12, r = 10, b = 10, l = 10)
  )

print(p_FP_overlap_indels)



############# saving plots ############
library(svglite)

combined_plot_row_1 <- plot_grid(
  p_mapperc + theme(legend.position = "none"), 
  p_chim + theme(legend.position = "none"), 
  p_flagstats_I + theme(legend.position = "none"),
  p_cov_GB + theme(legend.position = "none"),
  nrow = 1,
  align = "h",
  axis = "tb"
)

combined_plot_row_1

combined_plot_row_2 <- plot_grid(  #
  p_dec + theme(legend.position = "none"), 
  p_GCbias + theme(legend.position = "none"),
  p_intracor,
  nrow = 1,
  align = "h",
  axis = "tb"
)

combined_plot_row_2

combined_plot_variants <- plot_grid(
  p_SNV_prec_rec + theme(legend.position = "none"),
  p_FP_overlap  + theme(legend.position = "none"),
  p_SNV_dp_metrics  + theme(legend.position = "none"), 
  p_callable_and_tp  + theme(legend.position = "none"), 
  p_INDEL_prec_rec + theme(legend.position = "none"),
  p_FP_overlap_indels  + theme(legend.position = "none"),
  p_INDEL_dp_metrics  + theme(legend.position = "none"), 
  p_callable_and_tp_indels + theme(legend.position = "none"),
  nrow = 2,
  align = "hv",
  axis = "tblr",
  rel_widths = c(1,1,1,1)
)
  
combined_plot_variants

svglite("Tmp_figures/Figure_7_SNV_Indels.svg", width = 16, height = 7)
print(combined_plot_variants)
dev.off()




ggsave(
  "Tmp_figures/Figure_hgDNA_row1.svg",
  plot = combined_plot_row_1,
  width = 15,
  height = 5.5,
  units = "in"
)

ggsave(
  "Tmp_figures/Figure_hgDNA_row2.svg",
  plot = combined_plot_row_2,
  width = 18,
  height = 5,
  units = "in"
)

ggsave(
  "Tmp_figures/Figure_hgDNA_row3.svg",
  plot = p_human_depth_fig,
  width = 18,
  height = 5,
  units = "in"
)

ggsave(
  "Tmp_figures/Figure_hgDNA_row4.svg",
  plot = p_strats_depth_gc + theme(legend.position = "none"),
  width = 8,
  height = 3.2,
  units = "in"
)


svglite("Tmp_figures/p_geneEx_cov.svg", width = 10, height = 4)
print(p_geneEx_cov)
dev.off()


combined_plot_ab_balance <- plot_grid(
  plot_ab_balance  + theme(legend.position = "none"),
  plot_ab_balance_indel + theme(legend.position = "none"),
  nrow = 2,
  align = "h",
  axis = "tb"
)

combined_plot_ab_balance

svglite("Tmp_figures/Figure_SX_ab_balance.svg", width = 14, height = 8)
print(combined_plot_ab_balance)
dev.off()
