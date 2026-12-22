#!/usr/bin/env Rscript
################################################################################
# TARGET figures 2-6 for HERV or LINE-1 (grouping: cancer type).
# Usage: Rscript 02_figures.R <HERV|LINE> [output folder] [stranded only: 0|1]
# Reads the tables written by 01_pipeline.R.
#   Fig 2  genome map of profiled loci (loci per 5 Mb, one ring per family group)
#   Fig 3  profiled samples by cancer type (donut)
#   Fig 4  filtering workflow with locus counts
#   Fig 5  UMAP of high-confidence loci coloured by cancer type
#   Fig 6  cancer-type-associated loci per cancer type (bubble plot)
################################################################################

args <- commandArgs(trailingOnly = TRUE)
CLASS <- if (length(args) >= 1) toupper(args[1]) else "HERV"
stopifnot(CLASS %in% c("HERV", "LINE"))
LABEL <- if (CLASS == "HERV") "HERV" else "LINE-1"
OUT_ROOT      <- if (length(args) >= 2) args[2] else "TARGET_Analysis"
STRANDED_ONLY <- length(args) >= 3 && args[3] == "1"
SAMPLE_NOTE <- paste0("One RNA-seq BAM per specimen, QC pass, tumor at diagnosis",
                      if (STRANDED_ONLY) ", stranded libraries only" else "")

BASE      <- Sys.getenv("TARGET_TE_BASE", unset = getwd())
OUTDIR    <- file.path(BASE, OUT_ROOT, CLASS, "Output")
TABLE_DIR <- file.path(OUTDIR, "tables")
FIG_DIR   <- file.path(OUTDIR, "figures")
LOCI_FILE <- file.path(BASE, "merged", paste0("TARGET_", tolower(CLASS), "_loci.tsv"))
HERV_GTF  <- file.path(BASE, "annotation", "HG38_HERV_all_families_telescope_ann.gtf")

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(circlize); library(scales)
})

# ---- Style -------------------------------------------------------------------
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"
TYPE_ORDER <- c("AML", "ALL", "NBL", "WT", "OS", "RT", "CCSK")
TYPE_COL <- c(AML = "#257de0", ALL = "#f47230", NBL = "#00b894", WT = "#f2a600",
              OS = "#ee7fac", RT = "#008a17", CCSK = "#6a4ce2")
TYPE_NAME <- c(AML = "Acute myeloid leukemia", ALL = "Acute lymphoblastic leukemia",
               NBL = "Neuroblastoma", WT = "Wilms tumor", OS = "Osteosarcoma",
               RT = "Rhabdoid tumor", CCSK = "Clear cell sarcoma of kidney")
TRACK_COL <- c("#257de0", "#f47230", "#00b894")
SEQ_RAMP <- c("#b6d5f8", "#519ced", "#1b64be", "#0e3d7e")

theme_fig <- function(base = 11) {
  theme_minimal(base_size = base) +
    theme(text = element_text(colour = INK),
          axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = base + 1),
          plot.subtitle = element_text(colour = INK2, size = base - 1),
          plot.caption = element_text(colour = INK2, size = base - 3, hjust = 0),
          legend.title = element_text(colour = INK2, size = base - 1),
          legend.text = element_text(colour = INK, size = base - 1),
          plot.background = element_rect(fill = "white", colour = NA))
}
save_gg <- function(p, stub, w, h) {
  ggsave(file.path(FIG_DIR, paste0(stub, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_DIR, paste0(stub, ".png")), p, width = w, height = h, dpi = 300, type = "cairo")
}
rd <- function(f) fread(file.path(TABLE_DIR, f), sep = "\t", data.table = FALSE)

funnel  <- rd("00_filter_funnel.tsv")
types   <- rd("02_cancer_type_counts.tsv")
umap_df <- rd("07_UMAP_high_confidence_coordinates_with_metadata.tsv")
knn     <- rd("07b_knn15_cancer_type_purity.tsv")
bubble  <- rd("09_cancer_type_bubble_summary.tsv")
N_SAMPLES <- sum(types$n_samples)
TYPE_ORDER <- intersect(TYPE_ORDER, types$cancer_type)

################################################################################
# Fig 2: genome map of profiled loci
################################################################################
loci <- fread(LOCI_FILE, sep = "\t", data.table = FALSE)
loci$length_bp <- loci$end - loci$start + 1

if (CLASS == "HERV") {
  gtf <- fread(cmd = paste("grep -v '^#'", shQuote(HERV_GTF)), sep = "\t", header = FALSE,
               data.table = TRUE, quote = "")
  setnames(gtf, c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attr"))
  ex <- gtf[feature == "exon"]
  ex[, locus := sub('.*locus "([^"]+)".*', "\\1", attr)]
  ex[, repFamily := sub('.*repFamily "([^"]+)".*', "\\1", attr)]
  ex[, geneRegion := sub('.*geneRegion "([^"]+)".*', "\\1", attr)]
  ann <- ex[, .(repFamily = names(sort(table(repFamily), decreasing = TRUE))[1],
                has_ltr = any(geneRegion == "ltr"), has_internal = any(geneRegion == "internal")),
            by = locus]
  loci <- merge(loci, as.data.frame(ann), by = "locus", all.x = TRUE, sort = FALSE)
  loci$track <- loci$repFamily
  track_levels <- c("ERV1", "ERVL", "ERVK")
  loci$track[!loci$track %in% track_levels] <- NA
} else {
  loci$track <- loci$family
  track_levels <- c("L1FLnI", "L1FLI", "L1ORF2")
}

chroms <- paste0("chr", c(1:22, "X", "Y"))
cyto <- read.cytoband(species = "hg38", chromosome.index = chroms)
chr_len <- cyto$chr.len[chroms]
main <- loci[loci$chrom %in% chroms & !is.na(loci$track), ]
main$mid <- (main$start + main$end) / 2
BIN <- 5e6
bins <- rbindlist(lapply(chroms, function(ch) {
  br <- unique(c(seq(0, chr_len[ch], by = BIN), chr_len[ch]))
  d <- main[main$chrom == ch, ]
  out <- data.table(chrom = ch, start = head(br, -1), end = br[-1])
  for (tr in track_levels) {
    out[[tr]] <- as.integer(table(cut(d$mid[d$track == tr], br, include.lowest = TRUE)))
  }
  out
}))
track_n <- table(factor(main$track, levels = track_levels))
track_pct <- round(100 * track_n / sum(track_n))

draw_circos <- function() {
  par(mar = c(0.5, 0.5, 2.2, 0.5))
  circos.clear()
  circos.par(start.degree = 90, gap.after = c(rep(1.2, 23), 10), cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.012, 0.012), points.overflow.warning = FALSE)
  circos.initialize(factors = factor(chroms, levels = chroms), xlim = cbind(rep(0, 24), chr_len))
  circos.track(ylim = c(0, 1), track.height = 0.035, bg.col = "#efefef", bg.border = NA,
               panel.fun = function(x, y) {
                 circos.text(CELL_META$xcenter, 2.3, sub("chr", "", CELL_META$sector.index),
                             cex = 0.75, col = INK2, niceFacing = TRUE)
               })
  for (i in seq_along(track_levels)) {
    tr <- track_levels[i]
    ymax <- max(bins[[tr]], 1)
    circos.track(ylim = c(0, ymax), track.height = 0.15, bg.border = NA, bg.col = "#fafafa",
                 panel.fun = function(x, y) {
                   b <- bins[bins$chrom == CELL_META$sector.index, ]
                   circos.rect(b$start, 0, b$end, b[[tr]], col = TRACK_COL[i], border = NA)
                 })
    circos.yaxis(side = "left", at = c(0, ymax), sector.index = "chr1", labels.cex = 0.45,
                 tick.length = convert_x(0.5, "mm", "chr1"), col = AXIS, labels.col = INK2)
  }
  text(0, 0.17, paste0("Loci per 5 Mb"), cex = 0.8, col = INK2)
  legend(x = 0, y = 0.12, xjust = 0.5, yjust = 1, bty = "n", cex = 0.8, text.col = INK,
         fill = TRACK_COL[seq_along(track_levels)], border = NA,
         legend = paste0(track_levels, "  ", format(as.integer(track_n), big.mark = ","),
                         " (", ifelse(track_pct < 1, "<1", track_pct), "%)"))
  title(main = paste0("Profiled ", LABEL, " loci (Telescope, hg38)"), col.main = INK, cex.main = 1.05)
  mtext("Rings, outer to inner, each on its own scale", side = 3, line = -0.4, cex = 0.7, col = INK2)
  circos.clear()
}
cairo_pdf(file.path(FIG_DIR, paste0("Fig2_", CLASS, "_genome_map.pdf")), width = 6.5, height = 6.8)
draw_circos(); invisible(dev.off())
png(file.path(FIG_DIR, paste0("Fig2_", CLASS, "_genome_map.png")), width = 6.5, height = 6.8,
    units = "in", res = 300, type = "cairo")
draw_circos(); invisible(dev.off())

dens <- data.frame(chrom = chroms, n_loci = as.integer(table(factor(loci$chrom, levels = chroms))),
                   chr_len_mb = as.numeric(chr_len) / 1e6)
dens$loci_per_mb <- dens$n_loci / dens$chr_len_mb
fwrite(dens, file.path(TABLE_DIR, "Fig2_loci_density_by_chromosome.tsv"), sep = "\t")
q <- quantile(loci$length_bp, c(0.25, 0.5, 0.75))
fig2_stats <- data.frame(
  metric = c("loci_profiled", "families", "loci_on_chr1_22_X_Y", "median_length_bp", "length_q25_bp",
             "length_q75_bp", "genome_wide_loci_per_mb", "densest_chromosome", "densest_loci_per_mb",
             paste0("n_", track_levels)),
  value = c(nrow(loci), length(unique(loci$family)), sum(loci$chrom %in% chroms), q[2], q[1], q[3],
            round(sum(dens$n_loci) / sum(dens$chr_len_mb), 2), dens$chrom[which.max(dens$loci_per_mb)],
            round(max(dens$loci_per_mb), 2), as.integer(track_n)))
if (CLASS == "HERV") {
  fig2_stats <- rbind(fig2_stats, data.frame(
    metric = c("pct_with_LTR_and_internal", "loci_without_ERV1_ERVL_ERVK_class"),
    value = c(round(100 * mean(loci$has_ltr & loci$has_internal, na.rm = TRUE), 1), sum(is.na(loci$track)))))
}
fwrite(fig2_stats, file.path(TABLE_DIR, "Fig2_genome_map_stats.tsv"), sep = "\t")

################################################################################
# Fig 3: profiled samples by cancer type (donut)
################################################################################
d3 <- types[match(TYPE_ORDER, types$cancer_type), ]
d3 <- d3[!is.na(d3$cancer_type), ]
d3$ymax <- cumsum(d3$n_samples); d3$ymin <- d3$ymax - d3$n_samples
d3$ymid <- (d3$ymin + d3$ymax) / 2
d3$big <- d3$n_samples / N_SAMPLES > 0.08
d3$lab <- paste0(d3$cancer_type, " (", comma(d3$n_samples), ")")
org <- do.call(rbind, lapply(split(d3, d3$organ_system), function(x)
  data.frame(organ_system = x$organ_system[1], ymin = min(x$ymin), ymax = max(x$ymax), n = sum(x$n_samples))))
org$ymid <- (org$ymin + org$ymax) / 2
# Rotate so the small solid-tumor slices sit at 3 o'clock, where stacked labels have room.
solid_mid <- org$ymid[org$organ_system == "Solid"] / N_SAMPLES * 2 * pi
org$lab <- paste0(org$organ_system, " (", comma(org$n), ")")
p3 <- ggplot() +
  geom_rect(data = org, aes(xmin = 1.75, xmax = 2.25, ymin = ymin, ymax = ymax, fill = lab),
            colour = "white", linewidth = 0.8) +
  scale_fill_manual(values = setNames(ifelse(org$organ_system == "Hematologic", "#8a8a8a", "#c9c9c9"), org$lab),
                    name = "Inner ring") +
  geom_rect(data = d3, aes(xmin = 2.3, xmax = 3.6, ymin = ymin, ymax = ymax),
            fill = TYPE_COL[d3$cancer_type], colour = "white", linewidth = 0.8) +
  geom_text(data = d3[d3$big, ], aes(x = 2.95, y = ymid, label = sub(" \\(", "\n(", lab)),
            colour = ifelse(d3$cancer_type[d3$big] == "WT", "#0b0b0b", "white"), fontface = "bold",
            size = 3.4, lineheight = 0.95) +
  geom_text(data = d3[!d3$big, ], aes(x = 3.75, y = ymid, label = lab), colour = INK, size = 3.3, hjust = 0) +
  annotate("text", x = 0, y = 0, label = comma(N_SAMPLES), size = 7.5, fontface = "bold", colour = INK, vjust = 0.1) +
  annotate("text", x = 0, y = 0, label = paste0("\n\n\ntumor samples\n", nrow(d3), " cancer types"),
           size = 3.1, colour = INK2, lineheight = 0.95) +
  coord_polar(theta = "y", start = pi / 2 - solid_mid, clip = "off") +
  scale_x_continuous(limits = c(0, 3.6), expand = c(0, 0), oob = scales::oob_keep) +
  scale_y_continuous(limits = c(0, N_SAMPLES), expand = c(0, 0)) +
  labs(title = "Profiled TARGET samples by cancer type",
       subtitle = SAMPLE_NOTE) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", colour = INK, size = 12),
        plot.subtitle = element_text(colour = INK2, size = 9),
        legend.position = "bottom", legend.title = element_text(colour = INK2, size = 9),
        legend.text = element_text(colour = INK, size = 9),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(8, 70, 8, 30))
save_gg(p3, paste0("Fig3_", CLASS, "_samples_by_cancer_type"), 6.6, 6.4)

################################################################################
# Fig 4: filtering workflow
################################################################################
fn <- setNames(funnel$n_loci, funnel$step)
n_test <- funnel$n_samples[funnel$step == "cancer_type_associated"]
d4 <- data.frame(
  n = c(fn["quantified"], fn["expressed"], fn["high_confidence"], fn["cancer_type_associated"]),
  head = c("loci quantified", "expressed", "high-confidence", "cancer-type-associated"),
  detail = c(paste0("Telescope, ", comma(N_SAMPLES), " TARGET tumor samples"),
             "log2(TPM+1) > 1 and >= 5 reads in >= 10 samples",
             "TMM logCPM; outlier and variance filters",
             paste0("Kruskal-Wallis BH-adj. P < 0.05 and Cohen's d > 0.8 (top type vs. rest); ",
                    nrow(bubble), " cancer types, ", comma(n_test), " samples")),
  y = 4:1)
d4$accent <- d4$head == "cancer-type-associated"
xmax <- max(d4$n)
p4 <- ggplot(d4) +
  geom_rect(aes(xmin = 0, xmax = n, ymin = y - 0.2, ymax = y + 0.2, fill = accent)) +
  scale_fill_manual(values = c(`FALSE` = "#9c9c9c", `TRUE` = "#257de0"), guide = "none") +
  geom_text(aes(x = xmax * 1.04, y = y + 0.13, label = paste0(comma(n), " ", head)),
            hjust = 0, fontface = "bold", size = 4, colour = INK) +
  geom_text(aes(x = xmax * 1.04, y = y - 0.17, label = detail), hjust = 0, size = 2.9, colour = INK2) +
  scale_x_continuous(limits = c(0, xmax * 3.9), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 4.5)) +
  labs(title = paste0("Locus-specific ", LABEL, " profiling workflow (TARGET)"),
       subtitle = "Bar length, number of loci remaining after each step") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", colour = INK, size = 12),
        plot.subtitle = element_text(colour = INK2, size = 9),
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(8, 8, 8, 8))
save_gg(p4, paste0("Fig4_", CLASS, "_filtering_workflow"), 8.5, 3.6)

################################################################################
# Fig 5: UMAP coloured by cancer type
################################################################################
umap_df$cancer_type <- factor(umap_df$cancer_type, levels = TYPE_ORDER)
n_by <- table(umap_df$cancer_type)
leg_lab <- setNames(paste0(TYPE_ORDER, "  ", TYPE_NAME[TYPE_ORDER], " (", comma(as.integer(n_by[TYPE_ORDER])), ")"),
                    TYPE_ORDER)
cent <- as.data.frame(as.data.table(umap_df)[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = cancer_type])
k_all <- knn[knn$cancer_type == "ALL_SAMPLES", ]; k_bal <- knn[knn$cancer_type == "MEAN_OF_TYPES", ]
rng <- function(v) { m <- mean(range(v)); h <- max(diff(range(umap_df$UMAP1)), diff(range(umap_df$UMAP2))) / 2 * 1.05; c(m - h, m + h) }
set.seed(1)
umap_base <- function(colour_col, values, labels, title, subtitle) {
  ggplot(umap_df[sample(nrow(umap_df)), ], aes(UMAP1, UMAP2, colour = .data[[colour_col]])) +
    geom_point(size = 0.7, alpha = 0.75, stroke = 0) +
    scale_colour_manual(values = values, labels = labels, name = NULL) +
    coord_fixed(xlim = rng(umap_df$UMAP1), ylim = rng(umap_df$UMAP2)) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = title, subtitle = subtitle) +
    theme_fig() + theme(panel.grid = element_blank(),
                        panel.border = element_rect(colour = AXIS, fill = NA, linewidth = 0.4))
}
type_labels <- function() {
  geom_label_repel(data = cent, mapping = aes(UMAP1, UMAP2, label = cancer_type), inherit.aes = FALSE,
                   colour = INK, fill = alpha("white", 0.85), size = 3.4, fontface = "bold",
                   label.size = 0.2, min.segment.length = 0, box.padding = 0.6, seed = 1,
                   show.legend = FALSE)
}
p5 <- umap_base("cancer_type", TYPE_COL, leg_lab,
                paste0("UMAP of ", comma(N_SAMPLES), " TARGET tumors from ", comma(fn["high_confidence"]),
                       " high-confidence ", LABEL, " loci"),
                paste0("TMM logCPM. ", round(100 * k_all$mean_knn15_same_type), "% of a sample's 15 nearest neighbors share its cancer type (chance ",
                       round(100 * k_all$chance), "%);\naveraged per cancer type, ",
                       round(100 * k_bal$mean_knn15_same_type), "% (chance ", round(100 * k_bal$chance), "%)")) +
  type_labels()
save_gg(p5, paste0("Fig5_", CLASS, "_UMAP_by_cancer_type"), 9.2, 6.3)

# Companion: the same UMAP by library mode, because cancer type is tied to it.
umap_df$mode <- factor(ifelse(umap_df$telescope_mode == "RF", "Stranded (RF)", "Unstranded"),
                       levels = c("Stranded (RF)", "Unstranded"))
# Cancer types in which every sample meets the condition, written as "A, B and C".
type_list <- function(condition) {
  types <- intersect(TYPE_ORDER, names(which(tapply(condition, as.character(umap_df$cancer_type), all))))
  if (length(types) < 2) return(paste(types))
  paste(paste(head(types, -1), collapse = ", "), tail(types, 1), sep = " and ")
}
p5b <- umap_base("mode", c("Stranded (RF)" = "#257de0", "Unstranded" = "#f47230"), waiver(),
                 paste0("Same UMAP coloured by library mode (", LABEL, ")"),
                 paste0(type_list(umap_df$mode == "Unstranded"), " are entirely unstranded; ",
                        type_list(umap_df$mode == "Stranded (RF)"), " entirely stranded")) +
  type_labels()
if (nlevels(droplevels(umap_df$mode)) > 1) save_gg(p5b, paste0("Fig5b_", CLASS, "_UMAP_by_library_mode"), 8.2, 6.3)

################################################################################
# Fig 6: cancer-type-associated loci per cancer type
################################################################################
b <- bubble[order(bubble$n_loci), ]
b$cancer_type <- factor(b$cancer_type, levels = b$cancer_type)
b$organ_system <- factor(b$organ_system, levels = c("Hematologic", "Solid"))
p6 <- ggplot(b, aes(n_samples, cancer_type)) +
  geom_point(data = b[b$n_loci == 0, ], shape = 1, size = 2, colour = AXIS) +
  geom_point(data = b[b$n_loci > 0, ], aes(size = n_loci, fill = mean_abs_cohens_d),
             shape = 21, colour = "white", stroke = 0.6) +
  geom_text(aes(x = max(b$n_samples) * 3.2, label = paste0(comma(n_loci), " loci")), hjust = 1, size = 3.2, colour = INK) +
  scale_size_area(max_size = 13, name = "Associated loci", breaks = pretty_breaks(3)) +
  scale_fill_gradientn(colours = SEQ_RAMP, name = "Mean |Cohen's d|") +
  scale_x_log10(labels = comma, breaks = c(10, 30, 100, 300, 1000, 3000), expand = expansion(mult = c(0.12, 0.04))) +
  scale_y_discrete(expand = expansion(add = 0.8)) +
  facet_grid(organ_system ~ ., scales = "free_y", space = "free_y") +
  guides(size = guide_legend(override.aes = list(fill = "#9c9c9c"), order = 1),
         fill = guide_colourbar(order = 2, barheight = unit(2.2, "cm"), barwidth = unit(0.35, "cm"))) +
  labs(title = paste0("Cancer-type-associated ", LABEL, " loci per cancer type"),
       subtitle = paste0(comma(fn["cancer_type_associated"]), " of ", comma(fn["high_confidence"]),
                         " high-confidence loci; number at right, loci assigned to that type"),
       x = "Number of samples (log scale)", y = NULL) +
  theme_fig() +
  theme(panel.grid.major.y = element_blank(), strip.text.y = element_text(angle = 0, colour = INK2, hjust = 0),
        axis.text.y = element_text(colour = INK, size = 10))
save_gg(p6, paste0("Fig6_", CLASS, "_associated_loci_per_cancer_type"), 7.6, 4.8)

message("Figures written to ", FIG_DIR)
