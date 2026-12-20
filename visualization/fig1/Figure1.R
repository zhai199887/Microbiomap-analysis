
library(data.table)
library(Matrix)
library(vegan)
library(ggplot2)
library(grid)
library(scales)
for (package in c("digest", "svglite", "ragg")) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing R package: ", package)
}

redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
command_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
editor_file <- if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) &&
                   rstudioapi::isAvailable()) rstudioapi::getSourceEditorContext()$path else ""
locations <- c(rev(source_files), editor_file, command_file, "Figure1.R", "visualization/fig1/Figure1.R")
locations <- locations[basename(locations) == "Figure1.R" & file.exists(locations)]
if (!length(locations)) stop("Open Figure1.R in RStudio or run Rscript visualization/fig1/Figure1.R.")
output <- dirname(normalizePath(locations[1], winslash = "/"))
matrices <- normalizePath(file.path(output, "../../tables/matrices"), winslash = "/")




source(file.path(dirname(dirname(matrices)), "pipeline/runtime/model_inputs.R"), local = TRUE)
inputs <- file.path(matrices, c("viruses_filtered.csv", "samples.csv", "votu_taxonomy_7033.csv"))
names(inputs) <- c("abundance", "metadata", "taxonomy")
flow_file <- file.path(matrices, "screening_flow.tsv")
stopifnot(all(file.exists(c(inputs, flow_file))))
cache <- file.path(output, "rds")
dir.create(cache, showWarnings = FALSE)
output <- Sys.getenv("FIGURE1_OUTPUT",output)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
rebuild <- "--rebuild" %in% commandArgs(trailingOnly = TRUE)
input_md5 <- unname(model_input_keys(inputs))
if (anyNA(input_md5)) stop("Cannot read a figure input.")
names(input_md5) <- names(inputs)

# Save complete results only. A change to the inputs or calculation invalidates the cache.
cached <- function(filename, dependencies, calculate) {
  calculation <- deparse(body(calculate), width.cutoff = 500L, control = "keepInteger")
  # The renamed input in this diagnostic does not affect the cached calculation.
  calculation <- sub("Invalid relative abundance in viruses_filtered.csv.",
                     "Invalid relative abundance in S4.", calculation, fixed=TRUE)
  key <- digest::digest(list(dependencies, calculation))
  path <- file.path(cache, filename)
  if (!rebuild && file.exists(path)) {
    saved <- readRDS(path)
    if (identical(saved$key, key)) {
      message("Reading ", filename)
      return(saved$value)
    }
    rm(saved)
  }
  if (redraw_only) stop("Missing or incompatible saved result: ", path, ". Check the data release and software versions.")
  message("Computing ", filename)
  value <- calculate()
  tmp <- tempfile(tmpdir = cache)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(list(key = key, value = value), tmp, compress = "gzip")
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
  value
}





# viruses_filtered.csv retains the denominator of the full detected virome; preserve zeros and specimen order.
taxonomy <- fread(inputs["taxonomy"], colClasses = "character", na.strings = NULL)
meta <- fread(inputs["metadata"], select = c("sample_key", "study_accession", "country",
                                            "n_runs", "viral_matrix_row_index"))
paired <- meta[!is.na(viral_matrix_row_index)][order(viral_matrix_row_index)]
stopifnot(!anyDuplicated(meta$sample_key), !anyDuplicated(taxonomy$taxon_id),
          identical(paired$viral_matrix_row_index, seq_len(nrow(paired)) - 1L))

profiles <- cached("viral_profiles.rds", input_md5, function() {
  wide <- fread(inputs["abundance"], colClasses = c("character", rep("numeric", nrow(taxonomy))),
                check.names = FALSE, showProgress = FALSE)
  stopifnot(identical(names(wide), c("sample_key", taxonomy$taxon_id)),
            identical(wide$sample_key, paired$sample_key))
  keys <- wide$sample_key
  wide[, sample_key := NULL]
  present <- lapply(wide, function(x) {
    if (anyNA(x) || any(x < 0 | x > 1)) stop("Invalid relative abundance in viruses_filtered.csv.")
    which(x > 0)
  })
  values <- Map(function(x, rows) x[rows], wide, present)
  sparseMatrix(i = unlist(present, use.names = FALSE),
               p = c(0L, cumsum(lengths(present))), x = unlist(values, use.names = FALSE),
               dims = c(length(keys), nrow(taxonomy)), dimnames = list(keys, taxonomy$taxon_id))
})
stopifnot(identical(rownames(profiles), paired$sample_key),
          identical(colnames(profiles), taxonomy$taxon_id),
          all(Matrix::rowSums(profiles) <= 1 + 1e-10))
n <- nrow(profiles)
profile_md5 <- unname(tools::md5sum(file.path(cache, "viral_profiles.rds")))
setDTthreads(min(8L, getDTthreads()))
theme_set(theme_bw(base_size = 11, base_family = "sans") +
            theme(axis.text = element_text(size = 11), plot.background = element_blank()))
short_count <- label_number(scale_cut = cut_short_scale())

# A. Cohort assembly. Labels follow the screening ledger and the matched specimen table.
cohort_flow <- fread(flow_file)
remaining <- function(reason, field) {
  value <- cohort_flow[[field]][match(reason, cohort_flow$exclusion)]
  stopifnot(length(value) == 1L, !is.na(value))
  value
}
cohort_runs <- c(sum(unlist(cohort_flow[1, .(runs_removed, runs_remaining)])),
                 remaining("incompatible_or_unresolved_shotgun", "runs_remaining"),
                 remaining("conflicting_host_site_or_non_specimen", "runs_remaining"),
                 remaining("viral_or_mixed_project_without_bulk_run_evidence", "runs_remaining"))
cohort_specimens <- c(remaining("geography_without_resolved_country", "sample_keys_remaining"),
                      nrow(meta), nrow(paired), sum(Matrix::rowSums(profiles) > 0))
cohort_counts <- c(cohort_runs, cohort_specimens)
draw_cohort <- function() {
  px <- function(v) (v - 72) / 427
  py <- function(v) (250 - v) / 230
  pt <- grid::convertHeight(grid::unit(1, "npc"), "points", valueOnly = TRUE) / 230
  rect <- function(left, top, right, bottom, radius, fill, stroke = NA) {
    grid::grid.roundrect(x = px((left + right) / 2), y = py((top + bottom) / 2),
      width = (right - left) / 427, height = (bottom - top) / 230,
      r = grid::unit(radius * pt, "points"), gp = grid::gpar(fill = fill, col = stroke, lwd = 1.5 * pt))
  }
  text <- function(label, xx, yy, size, face = "plain", colour = "black") {
    grid::grid.text(label, px(xx), py(yy),
      gp = grid::gpar(fontfamily = "sans", fontsize = size * pt, fontface = face, col = colour, lineheight = 1))
  }
  arrow <- function(xx, yy, dotted = FALSE) {
    ink <- if (dotted) "grey50" else "black"
    grid::grid.lines(px(xx), py(yy), arrow = grid::arrow(angle = 24, type = "closed",
      length = grid::unit(5 / 230, "snpc")),
      gp = grid::gpar(col = ink, fill = ink, lwd = 1.1 * pt, lty = if (dotted) "dotted" else "solid"))
  }
  rect(72, 20, 190, 181, 16, "#C2E8FF")
  rect(216, 20, 335, 250, 16, "#FFFAC3")
  rect(72, 193, 335, 250, 16, "#FFFAC3")
  rect(360, 20, 479, 95, 15, "#D3FDBE"); rect(360, 167, 479, 250, 15, "#D5D5D5")
  text("Retrieve runs\nfrom Branchwater", 131, 39, 10.2, "bold")
  text("Sample selection\nand matching", 276, 39, 10.2, "bold")
  text("Paired cohort", 420, 39, 10.2, "bold"); text("Shannon analysis", 420, 180, 9.8, "bold", "grey35")
  arrow(c(131, 131), c(106, 123)); arrow(c(131, 131), c(172, 198))
  arrow(c(180, 206, 206, 225), c(223, 223, 82, 82))
  arrow(c(276, 276), c(106, 123)); arrow(c(278, 278), c(172, 183))
  arrow(c(327, 354, 354, 371), c(223, 223, 73, 73))
  arrow(c(468, 497, 497, 474), c(73, 73, 218, 218), TRUE)
  boxes <- rbind(c(84,58,180,106), c(84,124,180,172), c(84,198,180,246), c(226,58,326,106),
                 c(228,124,330,172), c(225,183,327,246), c(371,58,468,88), c(363,190,474,246))
  caption <- c("in the public\nrun index", "with shotgun\nlibrary evidence", "from human gut\nsamples",
               "with bulk DNA\nsequencing", "with a known country\nor territory", "matched to Sandpiper\nby identifier and\ncomplete run set",
               "", "with at least one\nretained vOTU")
  for (i in seq_len(nrow(boxes))) {
    b <- boxes[i, ]; rect(b[1], b[2], b[3], b[4], (b[4] - b[2])/2, "white", "black")
    label <- paste(comma(cohort_counts[i]), if (i <= 4) "runs" else "samples")
    lines <- c(label, if (nzchar(caption[i])) strsplit(caption[i], "\n", fixed = TRUE)[[1]])
    for (j in seq_along(lines)) {
      face <- if (i == 8) "italic" else if (j == 1) "bold" else "plain"
      text(lines[j], mean(b[c(1,3)]), mean(b[c(2,4)]) + (j - (length(lines)+1)/2) * 10.1, 8.6, face)
    }
  }
}

# B. Number of retained vOTUs detected per specimen. Include empty profiles.
specimens <- cached("specimen_diversity.rds", list(profile_md5, packageVersion("vegan")), function() {
  x <- as(t(profiles), "dgCMatrix")
  richness <- diff(x@p)
  shannon <- rep(NA_real_, ncol(x))
  for (j in which(richness > 0L)) {
    values <- x@x[seq.int(x@p[j] + 1L, x@p[j + 1L])]
    shannon[j] <- vegan::diversity(values, index = "shannon")
  }
  data.table(sample_key = colnames(x), richness, shannon)
})
histogram <- function(values, xlabel, middle_label) {
  middle <- median(values)
  p <- ggplot(data.frame(value = values), aes(value)) +
    geom_histogram(bins = 50, fill = "black", colour = "black", linewidth = 0.45) +
    geom_vline(xintercept = middle, colour = "grey", linewidth = 1) +
    scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlabel, y = "Samples")
  peak <- max(layer_data(p, 1)$count)
  p + annotate("text", x = if (middle_label) middle else max(values) * 0.63,
               y = if (middle_label) peak * 1.08 else peak * 0.82,
               label = paste("median:", round(middle, 2)), size = 3.8)
}
b <- histogram(specimens$richness, "Detected vOTUs per sample", FALSE)
b
# C–E. Sum vOTUs by rank before counting positive specimens (Abdill).
# Unknown labels represent all vOTUs lacking an assignment at that rank.
ranks <- c("phylum", "order", "family", "class", "genus")
grouped <- cached("rank_abundances.rds", list(profile_md5, ranks), function() {
  setNames(lapply(ranks, function(rank) {
    label <- taxonomy[[rank]]
    label[is.na(label) | label == ""] <- "Unclassified"
    levels <- sort(unique(label), method = "radix")
    membership <- sparseMatrix(i = seq_along(label), j = match(label, levels), x = 1,
                               dims = c(length(label), length(levels)),
                               dimnames = list(taxonomy$taxon_id, levels))
    as.matrix(profiles %*% membership)
  }), ranks)
})
rank_md5 <- unname(tools::md5sum(file.path(cache, "rank_abundances.rds")))
rank_stats <- cached("rank_statistics.rds", rank_md5, function() {
  rbindlist(lapply(names(grouped), function(rank) {
    x <- grouped[[rank]]
    positive <- colSums(x > 0)
    data.table(rank, taxon = colnames(x), specimens = positive)
  }))
})
phylum_names <- rank_stats[rank == "phylum"][order(-specimens, taxon), taxon]
palette <- setNames(c("#BCD2EE", "#832161", "#06D6A0", "#E88873", "#6153CC", "grey"), phylum_names)
rank_bar_data <- function(rank_name, include_unclassified = TRUE) {
  candidates <- rank_stats[rank == rank_name]
  if (!include_unclassified) candidates <- candidates[taxon != "Unclassified"]
  shown <- head(candidates[order(-specimens, taxon)], 10L)
  parents <- unique(taxonomy[, .(taxon = get(rank_name), phylum)])
  parents <- parents[!is.na(taxon) & nzchar(taxon)]
  stopifnot(!anyDuplicated(parents$taxon))
  parent <- parents$phylum[match(shown$taxon, parents$taxon)]
  shown[, phylum := parent]
  shown[, label := ifelse(taxon == "Unclassified", "(Unclassified)", taxon)]
  shown[, label := factor(label, levels = rev(label))]
  shown
}
rank_bars <- function(rank_name) {
  shown <- rank_bar_data(rank_name)
  ggplot(shown, aes(label, specimens, colour = phylum, fill = phylum)) +
    geom_bar(stat = "identity", alpha = 0.5) +
    geom_text(aes(y = 1000, label = label), hjust = 0, size = 3.8, colour = "black") +
    coord_flip() + scale_fill_manual(values = palette, aesthetics = c("colour", "fill"),
                                    breaks = phylum_names, na.value = "grey") +
    scale_y_continuous(labels = short_count, limits = c(0, 155000),
                       breaks = c(0, 50000, 100000, 150000), expand = c(0, 0)) +
    labs(x = tools::toTitleCase(rank_name), y = if (rank_name == "order") "Samples" else NULL) +
    theme(legend.position = "none", panel.grid.minor.x = element_blank(), panel.grid.major.y = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
}
c_plot <- rank_bars("phylum")
d_plot <- rank_bars("order")
e_plot <- rank_bars("family")
c_plot
d_plot
e_plot
# F. Phylum abundance distribution across all paired specimens.
phyla <- grouped$phylum[, phylum_names, drop = FALSE]
phylum_long <- melt(as.data.table(phyla), measure.vars = colnames(phyla),
                    variable.name = "phylum", value.name = "fraction")
f <- ggplot(phylum_long, aes(fraction, colour = phylum)) +
  geom_freqpoly(bins = 30, linewidth = 1) + scale_colour_manual(values = palette) +
  scale_y_continuous(trans = pseudo_log_trans(base = 10), labels = short_count,
                     breaks = c(100, 1000, 10000, 100000)) +
  scale_x_continuous(labels = label_percent(), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 1)) + labs(x = "Relative abundance", y = "Samples") +
  theme(legend.position = "none")

# G. Shannon diversity of nonempty profiles.
g <- histogram(specimens[richness > 0, shannon], "Shannon diversity", TRUE)

# H. Named taxa observed in independent draws without replacement (Abdill et al.).
rank_levels <- c("phylum", "class", "order", "family", "genus")
sizes <- c(1, 10, 100, 500, 1000, seq(2000, 10000, 2000), seq(15000, 35000, 5000),
           seq(50000, 110000, 15000), 125000, 150000)
sizes <- sizes[sizes < n]
accumulation <- cached("votu_accumulation.rds", list(profile_md5, rank_levels, sizes), function() {
  set.seed(42, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  rbindlist(lapply(rank_levels, function(rank) {
    labels <- taxonomy[[rank]]
    keep <- which(!is.na(labels) & nzchar(labels))
    taxa <- sort(unique(labels[keep]), method = "radix")
    membership <- sparseMatrix(i = keep, j = match(labels[keep], taxa), x = 1,
                               dims = c(ncol(profiles), length(taxa)))
    at_rank <- profiles %*% membership
    detections <- lapply(seq_along(taxa), function(j) which(at_rank[, j] > 0))
    draws <- lapply(sizes, function(k) {
      observed <- replicate(101L, {
        selected <- logical(n)
        selected[sample.int(n, k)] <- TRUE
        sum(vapply(detections, function(rows) any(selected[rows]), logical(1)))
      })
      data.table(specimens = k, replicate = seq_along(observed), observed)
    })
    endpoint <- data.table(specimens = n, replicate = 1L, observed = sum(lengths(detections) > 0L))
    rbindlist(c(draws, list(endpoint)))[, level := tools::toTitleCase(rank)]
  }))
})
curve <- accumulation[, .(observed = mean(observed), sd = if (.N == 1L) 0 else sd(observed)),
                      by = .(level, specimens)]
labels <- copy(curve[specimens == n])
labels[, offset := c(Phylum = -3, Class = 2, Order = 7, Family = 3, Genus = -5)[level]]
h <- ggplot(curve, aes(specimens, observed, colour = level)) +
  geom_errorbar(aes(ymin = observed - sd, ymax = observed + sd), width = 3000) +
  geom_line() + geom_point(size = 1.5) +
  geom_text(data = labels, aes(x = n * 0.68, y = observed + offset, label = level),
            fontface = "bold", size = 3.5) +
  scale_colour_brewer(palette = "Dark2") +
  scale_x_continuous(breaks = c(0, 50000, 100000, 150000), labels = short_count) +
  scale_y_continuous(expand = expansion(add = 4)) +
  labs(x = "Samples", y = "Unique taxa") + theme(legend.position = "none")

# Panel frames in the published Figure 1 artwork (800 x 787 coordinate system).
panels <- list(b, c_plot, d_plot, e_plot, f, g, h)
frames <- rbind(c(570,22,783,223), c(73,278,292,479), c(318,278,537,479), c(564,278,783,479),
                c(73,548,261,749), c(334,548,522,749), c(596,548,783,749))
draw_panel <- function(plot, box) {
  grob <- ggplotGrob(plot)
  cell <- grob$layout[grob$layout$name == "panel", ]
  left <- sum(grob$widths[seq_len(cell$l - 1L)])
  top <- sum(grob$heights[seq_len(cell$t - 1L)])
  grob$widths[cell$l] <- convertWidth(unit((box[3] - box[1]) / 800, "npc"), "inches")
  grob$heights[cell$t] <- convertHeight(unit((box[4] - box[2]) / 787, "npc"), "inches")
  pushViewport(viewport(x = unit(box[1] / 800, "npc") - left, y = unit(1 - box[2] / 787, "npc") + top,
                        width = sum(grob$widths), height = sum(grob$heights), just = c("left", "top")))
  grid.draw(grob)
  popViewport()
}
draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(x = 72 / 800, y = 1 - 20 / 787, width = 427 / 800, height = 230 / 787,
                        just = c("left", "top")))
  draw_cohort()
  popViewport()
  for (i in seq_along(panels)) draw_panel(panels[[i]], frames[i, ])
  grid.text(LETTERS[1:8], x = c(13,510,13,307,555,13,273,535) / 800,
            y = 1 - c(16,16,273,273,273,541,541,541) / 787, just = c("left", "centre"),
            gp = gpar(fontfamily = "sans", fontface = "bold", fontsize = 13))
}
width <- 10
height <- width * 2065 / 2100
for (extension in c("pdf", "svg", "png")) {
  path <- file.path(output, paste0("Figure1.", extension))
  switch(extension,
         pdf = grDevices::cairo_pdf(path, width, height, bg = "white"),
         svg = svglite::svglite(path, width, height, bg = "white"),
         png = ragg::agg_png(path, width, height, units = "in", res = 300, background = "white"))
  tryCatch(draw_figure(), finally = grDevices::dev.off())
}


library(dplyr)
library(tidyr)
library(patchwork)

get_prevalence <- function(taxtable) {
  richness <- taxtable %>% mutate_if(is.numeric, ~1 * (. > 0))
  prevalence <- data.frame(colnames(richness), colSums(richness, na.rm=T))
  colnames(prevalence) <- c('taxon','samples')
  rownames(prevalence) <- NULL
  return(prevalence)
}


lineage <- rep("Viruses", nrow(taxonomy))
prevalence <- list()
for (rank in rank_levels) {
  label <- taxonomy[[rank]]
  label[is.na(label) | label == ""] <- "NA"
  lineage <- paste(lineage, label, sep = ".")
  taxa <- unique(lineage)
  membership <- sparseMatrix(i = seq_along(lineage), j = match(lineage, taxa), x = 1,
                             dims = c(length(lineage), length(taxa)),
                             dimnames = list(taxonomy$taxon_id, taxa))
  prevalence[[rank]] <- get_prevalence(as.data.frame(as.matrix(profiles %*% membership),
                                                     optional = TRUE))
}
prevalence.phylum <- prevalence$phylum
prevalence.class <- prevalence$class
prevalence.order <- prevalence$order
prevalence.family <- prevalence$family
prevalence.genus <- prevalence$genus

write.table(rbind(prevalence.phylum, prevalence.class, prevalence.order, prevalence.family, prevalence.genus),
          file=file.path(output, "Supplementary_Table_2.tsv"), row.names=F, sep='\t')


toplot.class <- rank_bar_data("class")[, .(taxon = as.character(label), samples = specimens, phylum)]
toplot.genus <- rank_bar_data("genus", include_unclassified = FALSE)[, .(taxon = as.character(label), samples = specimens, phylum)]
phylum_scale <- scale_fill_manual(values=palette, aesthetics=c('colour','fill'), na.value='grey')


number_scale <- function(samples, step) {
  upper <- (floor(max(samples) / step) + 1) * step
  scale_y_continuous(labels=label_number(scale_cut=cut_short_scale()),
                     limits=c(0, upper), breaks=seq(0, upper, by=step), expand=c(0, 0))
}

othersize = 3.8
label_geom <- function(offset) {
  geom_text(aes(x=taxon, label=taxon), y=offset, hjust=0, size=othersize, color='black')
}

plot.class <- ggplot(toplot.class, aes(x=reorder(taxon, samples),
                                       y=samples, fill=phylum, color=phylum)) +
  geom_bar(stat="identity", alpha=0.5) +
  label_geom(1000) +
  theme_bw() +
  number_scale(toplot.class$samples, 20000) +
  coord_flip() +
  labs(x='Class', y='', fill='Phylum', color='Phylum') +
  phylum_scale +
  theme(
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size=11),
    axis.ticks.y = element_blank()
  )

plot.genus <- ggplot(toplot.genus, aes(x=reorder(taxon, samples),
                                       y=samples, fill=phylum, color=phylum)) +
  geom_bar(stat="identity", alpha=0.5) +
  label_geom(35) +
  theme_bw() +
  number_scale(toplot.genus$samples, 1000) +
  coord_flip() +
  labs(x='Genus', y='Prevalence (samples)') +
  phylum_scale +
  theme(
    legend.position='none',
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size=11),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(output, "Supplementary_Figure_2.pdf"), plot = plot.class / plot.genus,
       device='pdf', height=9, width=9, units='in')


reldivide = function(x){
  x / sum(x)
}

# Convert an entire count table into a relative
# abundance table
make_rel <- function(table) {
  return(data.frame(t(apply(table, 1, reldivide))))
}

taxphylum <- phyla[rowSums(phyla) > 0, , drop = FALSE]
final.rel <- make_rel(taxphylum)
top_phyla <- data.frame(taxon = phylum_names)
set.seed(43)
subset <- final.rel[sample(nrow(final.rel), 5000), ]
subset$sample <- rownames(subset)
final.long <- subset %>%
  pivot_longer(!sample, names_to = "taxon", values_to = "rel")
final.long$taxon <- factor(final.long$taxon, levels=top_phyla$taxon)

final.long$sample <- factor(final.long$sample, levels=subset[
  order(subset[[top_phyla$taxon[1]]],
        subset[[top_phyla$taxon[1]]]+subset[[top_phyla$taxon[2]]],
        subset[[top_phyla$taxon[1]]]+subset[[top_phyla$taxon[2]]]+subset[[top_phyla$taxon[3]]]
    ),
]$sample)

stacked.conventional <- ggplot(final.long, aes(fill=taxon, y=rel, x=sample)) +
  geom_bar(stat="identity",width=1) +
  phylum_scale +
  scale_x_discrete(expand=c(0,0)) +
  scale_y_continuous(labels = scales::percent, expand=c(0,0)) +
  labs(x='Sample',y='Relative abundance', fill='Phylum') +
  theme_bw() +
  theme(
    axis.text.y = element_text(size=11),
    axis.title.y = element_text(size=11),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.spacing = unit(0, "cm"),
    panel.border = element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_blank(),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = FALSE))

ggsave(plot=stacked.conventional, file.path(output, "Supplementary_Figure_3.pdf"),
       device='pdf', height=3.6, width=10, units='in')

writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
