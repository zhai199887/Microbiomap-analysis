# Figure 3
library(data.table)
library(Matrix)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(scales)
library(patchwork)
library(grid)
library(lme4)
library(lmerTest)
library(ggridges)
library(viridis)
library(cowplot)
library(digest)
theme_set(theme_bw(base_size = 11))

redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
root <- Sys.getenv("MICROBIOMAP_ROOT")
if (!nzchar(root)) {
  sources <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names=FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  files <- c(rev(sources), cli, "Figure3.R", "visualization/fig3/Figure3.R")
  scripts <- files[basename(files) == "Figure3.R" & file.exists(files)]
  if (!length(scripts)) stop("Run Figure3.R from the project directory.")
  root <- dirname(dirname(dirname(normalizePath(scripts[1], winslash="/"))))
}
output <- file.path(root, "visualization/fig3")
matrices <- file.path(root, "tables/matrices")
fig1 <- file.path(root, "visualization/fig1/rds")
fig2 <- file.path(root, "visualization/fig2/rds")
cache <- file.path(output, "rds")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
output <- Sys.getenv("FIGURE3_OUTPUT",output)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
# Render all six PDFs before replacing the previous figure numbering.
plot_output <- tempfile("figure3_pdf_", tmpdir=normalizePath(cache, winslash="/", mustWork=TRUE))
if (!dir.create(plot_output) || !dir.exists(plot_output)) stop("Cannot create PDF staging directory: ", plot_output)
plot_output <- normalizePath(plot_output, winslash="/", mustWork=TRUE)
rebuild <- "--rebuild" %in% commandArgs(trailingOnly = TRUE)
# This revision is for redrawing already completed analyses.
# Set TRUE only when intentionally fitting missing or invalidated models.
ALLOW_MISSING_MODELS <- FALSE
allow_model_rebuild <- rebuild || ALLOW_MISSING_MODELS
inputs <- c(profiles = file.path(fig1, "viral_profiles.rds"),
            diversity = file.path(fig1, "specimen_diversity.rds"),
            regions = file.path(fig2, "specimen_regions.rds"),
            metadata = file.path(matrices, "samples.csv"),
            taxonomy = file.path(matrices, "votu_taxonomy_7033.csv"))
if (!all(file.exists(inputs))) stop("Missing input: ", paste(inputs[!file.exists(inputs)], collapse = "; "))
source(file.path(root, "pipeline/runtime/model_inputs.R"), local = TRUE)
signature <- model_input_keys(inputs)
if (anyNA(signature)) stop("Cannot read an input file.")

# Save complete results only. A change to inputs or calculation invalidates the cache.
# Each taxon cache contains all seven reference-level fits; no partial fits are cached.
original_cache_names <- function(hashes) {
  # Archived cache keys include the original absolute path labels.
  names(hashes) <- sub(paste0(root, "/"), "E:/Virus/", names(hashes), fixed=TRUE)
  hashes
}
cached <- function(filename, calculate, dependencies = NULL) {
  key <- digest(list(original_cache_names(signature), deparse(body(calculate), width.cutoff = 500L), dependencies))
  path <- file.path(cache, filename)
  if (!rebuild && file.exists(path)) {
    saved <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(saved) && identical(saved$key, key)) {
      message("Reading ", filename)
      return(saved$value)
    }
  }
  if (!allow_model_rebuild && grepl("(_LMM|regional_variance_scores)\\.rds$", basename(filename))) {
    stop("Missing or invalid statistical cache: ", path,
         "\nNo LMM/PCA is refitted in redraw mode. Restore the matching RDS, or set ALLOW_MISSING_MODELS <- TRUE if recomputation is intended.",
         call. = FALSE)
  }
  if (redraw_only) stop("Missing or incompatible saved result: ", path, ". Check the data release and software versions.")
  message("Computing ", filename)
  value <- calculate()
  tmp <- tempfile(tmpdir = cache)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(list(key = key, value = value), tmp, compress = "gzip")
  # On Windows file.rename cannot replace an existing destination reliably.
  # Preserve the old cache until a complete temporary file has been written.
  backup <- tempfile(tmpdir = cache)
  if (file.exists(path) && !file.rename(path, backup)) stop("Cannot replace ", path)
  if (!file.rename(tmp, path)) {
    if (file.exists(backup)) file.rename(backup, path)
    stop("Cannot publish ", path)
  }
  unlink(backup)
  value
}

plot_region_order <- c("Australia/New Zealand","Central and Southern Asia","Eastern and South-Eastern Asia","Latin America and the Caribbean",
                       "Northern Africa and Western Asia","Sub-Saharan Africa","Europe and Northern America")
regionDF <- data.frame(regions = c("Australia/New Zealand", "Central and Southern Asia",
                       "Eastern and South-Eastern Asia", "Europe and Northern America",
                       "Latin America and the Caribbean", "Northern Africa and Western Asia", "Sub-Saharan Africa"),
                       abbrs = c("ANZ","CSA","ESEA","ENA","LAC","NAWA","SSA"))
region_scale <- setNames(c("#009e74", "#56b3e9", "#0071b2", "#f0e442", "#e69d00", "#d55e00", "#cc79a7"), plot_region_order)
PREVALENCE <- 0.01
MEAN_ABUNDANCE <- 0.005
PSEUDOCOUNT <- 1e-6
ALPHA <- 0.05
EUROPE <- "Europe and Northern America"

profiles <- readRDS(inputs[["profiles"]])$value
specimens <- readRDS(inputs[["diversity"]])$value
regional <- readRDS(inputs[["regions"]])
meta <- fread(inputs[["metadata"]], select = c("sample_key", "country", "study_accession", "viral_matrix_row_index",
                  "sex", "age_category", "health_condition_group"), colClasses = c(sample_key = "character"), na.strings = c("", "NA"))
taxonomy <- fread(inputs[["taxonomy"]], colClasses = "character", na.strings = c("", "NA"))
paired <- meta[!is.na(viral_matrix_row_index)][order(viral_matrix_row_index)]
stopifnot(inherits(profiles, "dgCMatrix"), !anyDuplicated(paired$sample_key),
          !anyDuplicated(regional$sample), !anyDuplicated(taxonomy$taxon_id),
          all(c("taxon_id", "genus") %in% names(taxonomy)),
          identical(rownames(profiles), paired$sample_key),
          identical(as.character(specimens$sample_key), paired$sample_key),
          identical(paired$viral_matrix_row_index, seq_len(nrow(paired)) - 1L),
          setequal(colnames(profiles), taxonomy$taxon_id),
          all(is.finite(profiles@x)), all(profiles@x > 0),
          all(Matrix::rowSums(profiles) <= 1 + 1e-10))
taxonomy <- taxonomy[match(colnames(profiles), taxon_id)]
stopifnot(identical(taxonomy$taxon_id, colnames(profiles)))
# Use only the seven region assignments already saved by Figure 2.
paired[, region := as.character(regional$region[match(sample_key, regional$sample)])]
stopifnot(sum(!is.na(paired$region)) == nrow(regional),
          setequal(unique(na.omit(paired$region)), plot_region_order))
region_rows <- which(!is.na(paired$region) & paired$region %in% plot_region_order)

# Names: use the actual genus assignment and a unique species-level vOTU identifier.
# UHGV v1.0 does not supply a verified formal species name for every vOTU.
# An unassigned genus remains Unclassified; no genus or species name is invented.
genus_label <- trimws(taxonomy$genus)
genus_label[is.na(genus_label) | genus_label %in% c("", "NA", "Unclassified", "unclassified", "unknown", "g__")] <- "(Unclassified)"
short_id <- sub("^UHGV:", "", taxonomy$taxon_id)
taxaNames_all <- data.frame(full.taxon = taxonomy$taxon_id,
                           taxon = paste(genus_label, short_id), genus = genus_label,
                           stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(taxaNames_all$taxon))

# Cell STAR Methods: >=1% prevalence and >=0.5% mean relative abundance in the same region.
# This calculation uses unchanged abundances from viruses_filtered.csv; never add pseudocounts before selection.
# Preserve the historical S4 identifiers in the cache keys below.
selection <- cached("regional_votu_filter.rds", function() {
  stats <- rbindlist(lapply(regionDF$regions, function(currRegion) {
    x <- profiles[which(paired$region == currRegion), , drop = FALSE]
    prevalence <- Matrix::colSums(x > 0) / nrow(x)
    mean_abundance <- Matrix::colMeans(x)
    data.table(taxon_id = colnames(x), region = currRegion, n = nrow(x), prevalence,
               mean_abundance, pass = prevalence >= PREVALENCE & mean_abundance >= MEAN_ABUNDANCE)
  }))
  ids <- colnames(profiles)[colnames(profiles) %in% stats[pass == TRUE, taxon_id]]
  stopifnot(length(ids) >= 2L)
  list(stats = stats, ids = ids)
}, list(PREVALENCE, MEAN_ABUNDANCE, regionDF$regions, "S4 original denominator"))
taxa_in_analysis <- selection$ids
NUM_TAXA <- length(taxa_in_analysis)
# The original 1000-read threshold cannot be converted to a hash-abundance threshold.
# Require at least one detected vOTU among the selected features instead.
model_rows <- region_rows[Matrix::rowSums(profiles[region_rows, taxa_in_analysis, drop = FALSE] > 0) > 0]
metadata <- as.data.frame(paired[model_rows])
metadata$sample <- metadata$sample_key
metadata$project <- factor(metadata$study_accession)
stopifnot(!anyNA(metadata$project), all(nzchar(as.character(metadata$project))))
metadata$disease <- factor(ifelse(metadata$health_condition_group == "healthy_control" & !is.na(metadata$health_condition_group), "Healthy",
                           ifelse(metadata$health_condition_group == "disease_related_code" & !is.na(metadata$health_condition_group), "Disease", "Unknown")),
                           levels = c("Healthy", "Disease", "Unknown"))
metadata$sex <- tolower(trimws(metadata$sex))
metadata$sex[is.na(metadata$sex) | metadata$sex == ""] <- "unknown"
metadata$sex <- factor(metadata$sex, levels = c("female", "male", "unknown"))
metadata$age_category <- tolower(trimws(metadata$age_category))
metadata$age_category[is.na(metadata$age_category) | metadata$age_category == ""] <- "unknown"
metadata$age_category <- factor(metadata$age_category, levels = c("adult", "neonate", "infant", "child", "adolescent", "elderly", "unknown"))
metadata$region <- factor(metadata$region, levels = regionDF$regions)
stopifnot(!anyNA(metadata[, c("region", "project", "disease", "age_category", "sex")]))

# Recalculate from viruses_filtered.csv; never read the existing whole-vOTU CLR matrix.
votu <- as.matrix(profiles[model_rows, taxa_in_analysis, drop = FALSE])
stopifnot(identical(rownames(votu), metadata$sample))
scaled <- cached("scaled_votu_for_diffAbundance.rds", function() {
  x <- votu
  x[x == 0] <- PSEUDOCOUNT
  x <- log(x)
  clr <- x - rowMeans(x)
  stopifnot(max(abs(rowSums(clr))) < 1e-8)
  z <- scale(clr, center = TRUE, scale = TRUE)
  stopifnot(all(is.finite(z)), max(abs(colMeans(z))) < 1e-8,
            max(abs(apply(z, 2, sd) - 1)) < 1e-8)
  list(clr = clr, z = z)
}, list(taxa_in_analysis, metadata$sample, PSEUDOCOUNT, "zero-only replacement; row CLR; column Z-score"))
df <- cbind(metadata[, c("region", "project", "disease", "age_category", "sex"), drop = FALSE],
            as.data.frame(scaled$z, optional = TRUE))
stopifnot(identical(tail(names(df), NUM_TAXA), taxa_in_analysis))
message("Differential abundance: ", nrow(df), " specimens, ", NUM_TAXA, " vOTUs, ", nlevels(metadata$project), " BioProjects.")


# Cell diff_abundance_by_taxon.R: rotate all seven reference regions for each taxon.
# Formula adapted only for the agreed shotgun covariates; all fits use lmerTest.
run_ordered_model <- function(regionOrder,taxon,df,messageDF) {
  referenceRegion <- regionOrder[1]
  print(paste0('running model with reference level: ',referenceRegion))
  df$region <- factor(df$region,levels = regionOrder) #update the factor level
  full_model <- tryCatch(withCallingHandlers(
    lmer(get(taxon) ~ region + disease + age_category + sex + (1 | project),data=df),
    warning=function(w) {
      print(w)
      messageDF$messages <- c(messageDF$messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error=function(e) {
      stop(paste0(taxon, " / ", referenceRegion, " failed: ", conditionMessage(e)), call. = FALSE)
    })
  return(full_model)
}
fit_taxon <- function(taxon, df) {
  print(taxon)
  order <- regionDF$regions
  finalRes <- list()
  finalMessage <- list()
  finalAnova <- list()
  finalCoef <- list()
  for (i in seq_along(order)) {
    #rotate through each region as the reference level
    if (!(i==1)) {
      order <- append(order[2:7],order[1])
    }
    messageDF <- new.env(parent = emptyenv())
    messageDF$messages <- character()
    full_model <- run_ordered_model(order,taxon,df,messageDF)
    singular <- isSingular(full_model)
    if (nobs(full_model) != nrow(df)) stop("Model dropped specimens: ", taxon)
    anovaOutput <- as.data.frame(anova(full_model))
    anovaOutput$term <- rownames(anovaOutput)
    anovaOutput$taxon <- taxon
    anovaOutput$referenceRegion <- order[1]
    res <- summary(full_model)
    coef <- as.data.frame(res$coefficients)
    coef$term <- rownames(coef)
    coef$referenceRegion <- order[1]
    coef$taxon <- taxon
    terms <- paste0("region", order[-1])
    ord <- match(terms, coef$term)
    if (anyNA(ord)) stop("Missing region contrast (rank deficient model): ", taxon, " / ", order[1])
    finalRes[[i]] <- data.table(taxon = taxon, region1 = order[1], region2 = order[-1],
      estimate = coef[ord, "Estimate"], std_error = coef[ord, "Std. Error"],
      df = coef[ord, "df"], statistic = coef[ord, "t value"], p = coef[ord, "Pr(>|t|)"],
      n_specimens = nobs(full_model), singular = singular)
    # Keep ANOVA, all coefficients and fit diagnostics separately (avoid a Cartesian join).
    finalAnova[[i]] <- anovaOutput
    finalCoef[[i]] <- coef
    finalMessage[[i]] <- data.table(taxon = taxon, referenceRegion = order[1], singular = singular,
      warningOccurred = length(messageDF$messages) > 0,
      convergence_message = paste(full_model@optinfo$conv$lme4$messages, collapse = " | "),
      message = paste(unique(messageDF$messages), collapse = " | "))
  }
  results <- rbindlist(finalRes)
  stopifnot(nrow(results) == 42L, !anyNA(results$p), all(is.finite(results$p)),
            all(results$p >= 0 & results$p <= 1), all(is.finite(results$estimate)))
  list(results = results, anova = rbindlist(finalAnova), coefficients = rbindlist(finalCoef),
       diagnostics = rbindlist(finalMessage))
}
tax <- data.frame(V1 = taxa_in_analysis)
fit_dependencies <- list(taxa_in_analysis, metadata$sample, metadata[, c("region", "project", "disease", "age_category", "sex")],
                         PSEUDOCOUNT, deparse(body(run_ordered_model)), deparse(body(fit_taxon)),
                         as.character(packageVersion("lme4")), as.character(packageVersion("lmerTest")),
                         original_cache_names(tools::md5sum(file.path(cache, "scaled_votu_for_diffAbundance.rds"))))
# The aggregate differential cache is checked first. Read individual model caches
# only if the aggregate cache must be reconstructed; never refit valid caches.
load_votu_fits <- function() {
  fits <- vector("list", nrow(tax))
  names(fits) <- tax$V1
  for (currTaxon in tax$V1) {
    taxon <- currTaxon
    filename <- paste0(gsub("[^A-Za-z0-9_-]", "_", taxon), "_LMM.rds")
    fits[[taxon]] <- cached(filename, function() fit_taxon(taxon, df), list(fit_dependencies, taxon))
  }
  fits
}
delayedAssign("fits", load_votu_fits(), eval.env=environment(), assign.env=environment())
# BH correction: one family of all unique taxon x unordered region comparisons.
# Cell's archived fitting script emits raw p values and does not specify the BH family.
# Use the earlier reference in plot_region_order for each unordered pair, mirror its q value.
# Do not count the reverse-direction duplicate as a separate test.
differential <- cached("differential_abundance.rds", function() {
  results <- rbindlist(lapply(fits, `[[`, "results"))
  results[, r1 := match(region1, plot_region_order)]
  results[, r2 := match(region2, plot_region_order)]
  unique_pairs <- copy(results[r1 < r2])
  stopifnot(nrow(unique_pairs) == NUM_TAXA * choose(length(plot_region_order), 2),
            !anyDuplicated(unique_pairs[, .(taxon, region1, region2)]))
  unique_pairs[, padj := p.adjust(p, method = "BH")]
  unique_pairs[, significant := padj < ALPHA]
  reverse_pairs <- copy(unique_pairs)
  reverse_pairs[, `:=`(region1 = unique_pairs$region2, region2 = unique_pairs$region1,
                       estimate = -unique_pairs$estimate, statistic = -unique_pairs$statistic,
                       r1 = unique_pairs$r2, r2 = unique_pairs$r1)]
  directional <- rbindlist(list(unique_pairs, reverse_pairs))
  list(unique = unique_pairs, directional = directional, raw = results,
       anova = rbindlist(lapply(fits, `[[`, "anova")),
       coefficients = rbindlist(lapply(fits, `[[`, "coefficients")),
       diagnostics = rbindlist(lapply(fits, `[[`, "diagnostics")))
}, list(fit_dependencies, ALPHA, "global BH across unique pairs"))
fit_table <- copy(differential$unique)
fit_table[, label := taxaNames_all$taxon[match(taxon, taxaNames_all$full.taxon)]]
fit_table[, genus := taxaNames_all$genus[match(taxon, taxaNames_all$full.taxon)]]
fwrite(fit_table[, .(taxon, label, genus, region1, region2, estimate, std_error, df,
                       statistic, p, q = padj, significant, n_samples = n_specimens, singular)],
       file.path(output, "Supplementary_Table_7.tsv"), sep = "\t")
if (any(differential$diagnostics$warningOccurred | nzchar(differential$diagnostics$convergence_message))) {
  warning("LMM fit warnings/convergence messages exist; inspect readRDS(file.path(cache, 'differential_abundance.rds'))$value$diagnostics before publication.")
}


# Cell Figure 5 A-C, reused for the main vOTU plot and the five named ranks.
draw_differential <- function(differential, abundance, metadata, taxaNames_all,
                              taxa_in_analysis, plot_unit, prefix, figure_name) {
  # Figure 1 reference PDF: 720 x 708 pt. Use the same page for all six figures.
  # Typography is in physical points (geom text/labels use millimetres).
  old_theme <- theme_set(theme_bw(base_size = 12, base_family = "sans"))
  on.exit(theme_set(old_theme), add = TRUE)
  #load the input file
  #this contains the number of taxa that are differentially abundant between each region-region pair
  taxaCounts <- differential$unique[, .(freq=sum(significant)), by=.(region1,region2)]
  taxaCounts[, `:=`(region1 = region2, region2 = region1)]
  # Multiline full names follow the source figure's region labels.
  region_labels <- setNames(c("Australia/\nNew\nZealand", "Central and\nSouthern\nAsia",
                              "Eastern and\nSouth-\nEastern Asia", "Europe and\nNorthern\nAmerica",
                              "Latin\nAmerica\nand the\nCaribbean", "Northern\nAfrica and\nWestern\nAsia",
                              "Sub-Saharan\nAfrica"), regionDF$regions)
  labels <- data.frame(region2=regionDF$regions, regionLabel=unname(region_labels[regionDF$regions]))
  # Include all seven region color tiles and draw only the lower-triangular pairwise counts.
  taxaCounts[, `:=`(region1=as.character(region1),region2=as.character(region2))]

  plot_region_order <- c("Australia/New Zealand","Central and Southern Asia","Eastern and South-Eastern Asia","Latin America and the Caribbean",
                         "Northern Africa and Western Asia","Sub-Saharan Africa","Europe and Northern America")
  NUM_TAXA <- length(taxa_in_analysis) #number of taxa included in the differential abundance analysis
  legend_breaks <- if (NUM_TAXA >= 50L) sort(unique(c(c(10,20,30,50)[c(10,20,30,50)<NUM_TAXA],NUM_TAXA))) else sort(unique(c(seq.int(1L, NUM_TAXA, by=max(1L, ceiling(NUM_TAXA/5))), NUM_TAXA)))
  legend_limit <- if (NUM_TAXA >= 50L) max(70, NUM_TAXA) else NUM_TAXA
  bubble <- ggplot() + geom_point(data=taxaCounts,aes(x=factor(region1,levels=plot_region_order),y=factor(region2,levels=plot_region_order),
                                                       size=freq,fill="grey"),shape=21,stroke=0) +
    geom_text(data=taxaCounts,aes(x=factor(region1,levels=plot_region_order),y=factor(region2,levels=(plot_region_order)),label=freq),
              size=4.1,vjust=2.15) +
    geom_label(data=labels,aes(x=factor(region2,levels=plot_region_order),y=factor(region2,levels=plot_region_order),label=regionLabel,fill=region2),size=3.6, lineheight=0.86, label.padding=unit(0.10,"lines")) +
    scale_x_discrete(limits=plot_region_order, drop=FALSE) +
    scale_y_discrete(limits=plot_region_order, drop=FALSE) +
    theme(legend.position = "top",
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks = element_blank(),
          legend.title = element_text(size = 12),
          legend.text = element_text(size = 11),
          panel.spacing = unit(c(0,0,0,0),"pt"),
          plot.margin = unit(c(0,0,0,0),"pt") ) +
    scale_radius(range = c(2, 10),
                 limits=c(0,legend_limit),
                 breaks=legend_breaks) +
    guides(size = guide_legend(override.aes = list(fill = "grey", stroke = .25),
                               label.position = "bottom",
                               title.position = "top",
                               order = 1),
           fill="none",color="none") +
    labs(size = paste0("Number of \nDifferentially \nAbundant ", plot_unit),x = NULL, y = NULL) +
    scale_fill_manual(values=region_scale, aesthetics=c('colour','fill'))
  #get the legend from the plot
  size_legend <- cowplot::get_legend(bubble)

  bubble <- bubble + theme(legend.position = 'none') + inset_element(size_legend,0.04,0.61,0.54,0.98,align_to="panel")
  #create a label with the region colors to add to the x-axis of the plot
  label <- ggplot(labels) + geom_tile(aes(x=factor(region2,levels=plot_region_order),y=1,fill=region2)) +
    scale_fill_manual(values=region_scale, aesthetics=c('colour','fill')) +
    theme(#axis.text.x=element_text(angle = 45, hjust=1,size=8),
      axis.text.x=element_blank(),
      legend.position="none",
      axis.text.y=element_blank(),
      axis.ticks=element_blank(),
      axis.title=element_blank(),
      panel.spacing = unit(c(0,0,0,0),"pt"),
      plot.margin = unit(c(0,0,0,0),"pt")
    ) + scale_x_discrete(limits=plot_region_order, drop=FALSE, expand=c(0,0))+scale_y_discrete(expand=c(0,0))
  #combine the blot with the region
  overview <- wrap_elements(bubble + label + plot_layout(heights = c(39,1)))
  ##INPUTS: locally computed LMM results, relative abundances from viruses_filtered.csv and UHGV labels.
  pvals <- as.data.frame(differential$directional[region1 == EUROPE, .(taxon, region2, padj)])
  pvals$region2 <- factor(pvals$region2, levels=plot_region_order[plot_region_order != EUROPE])
  # Clamp adjusted p values only for the log10 color scale, not for statistical tests.
  pvals$padj <- pmax(pvals$padj, 2.2e-16)
  # viruses_filtered.csv already contains relative abundance using the full detected virome denominator.
  # Do not add one, re-close the selected subset or change raw mean abundance.
  taxa.rel <- as.data.frame(abundance, optional=TRUE)
  rownames(taxa.rel) <- metadata$sample
  taxaNames <- taxaNames_all[taxaNames_all$full.taxon %in% taxa_in_analysis, , drop=FALSE]
  #replace the full name with the parsed name in the pvals dataframe
  for (i in 1:length(taxaNames$full.taxon)) {
    currFullTaxon <- taxaNames$full.taxon[i]
    currTaxon <- taxaNames$taxon[i]
    pvals$taxon[pvals$taxon == currFullTaxon] <- currTaxon
  }

  if (!(identical(metadata$sample,rownames(taxa.rel)))) {
    stop("samples don't match")
  }
  ord <- match(colnames(taxa.rel),taxaNames$full.taxon)
  taxaNames <- taxaNames[ord,]
  colnames(taxa.rel) <- taxaNames$taxon #update the column names in genus to the parsed names

  taxa.means <- apply(taxa.rel,MARGIN=2,FUN=mean) #calculate the mean relative abundance of each taxon
  taxa.means <- data.frame(taxa.means)
  taxa.means$taxon <- rownames(taxa.means)
  #sort the data frame with the average abundances in order from highest to lowest abundance
  ord <- order(taxa.means$taxa.means,decreasing = T)
  taxa.means <- taxa.means[ord,]
  #create a barplot with the average relative abundances of each taxon
  # Fix the same row centers and endpoints for both heatmaps and the barplot.
  taxon_order <- rev(taxa.means$taxon)
  row_scale <- function() scale_y_discrete(limits=taxon_order, drop=FALSE, expand=c(0,0))
  row_coord <- function(xlim=NULL) coord_cartesian(xlim=xlim, ylim=c(0.5, NUM_TAXA+0.5), expand=FALSE)
  special_rank <- plot_unit %in% c("Phyla", "Classes")
  bar_upper <- max(pretty(c(0, max(taxa.means$taxa.means)), n=2L))
  bar_breaks <- c(0, bar_upper/2, bar_upper)
  bar_labels <- function(x) vapply(x, function(v) {
    if (v == 0) "0" else format(v, scientific=FALSE, trim=TRUE, drop0trailing=TRUE)
  }, character(1))
  # Main genus figure: all three ticks must be on one baseline, never staggered.
  bar_dodge <- if (identical(figure_name, "Figure3")) 1L else if (max(nchar(bar_labels(bar_breaks))) > 3L) 2L else 1L
  mean.bar <- ggplot(data=taxa.means) + geom_col(aes(x=taxa.means,y=factor(taxon,levels = taxon_order))) + xlab("Mean\nRelative\nAbundance") +
    theme(axis.title.y=element_blank(),
          panel.spacing =  unit(c(0, 0, 0, 0), "pt"),
          plot.margin = unit(c(0,9,0,7),"pt"),
          plot.background = element_rect(fill=NA, colour=NA),
          legend.background = element_rect(fill=NA, colour=NA),
          legend.box.background = element_rect(fill=NA, colour=NA),
          legend.key = element_rect(fill=NA, colour=NA),
          axis.text.y=element_blank(),
          axis.ticks.y=element_blank(),
          axis.title.x  = element_text(size=11, lineheight=0.95),
          axis.text.x = element_text(size=10.5)) +
    scale_x_continuous(breaks=bar_breaks, labels=bar_labels,
                       guide=guide_axis(n.dodge=bar_dodge, check.overlap=FALSE)) +
    row_scale() + row_coord(xlim=c(0, bar_upper*1.035))
  # Keep 53/57 single-line taxon labels within the fixed page height; use a larger size for small ranks.
  taxon_label_size <- if (NUM_TAXA >= 50L) 9.5 else 11
  #create a heat map with the p values comparing each region to Europe and Northern America for each taxon
  pval.heatmap <- ggplot(data=pvals) + geom_tile(aes(x=region2,y=factor(taxon,levels=rev(taxa.means$taxon)),fill=log10(padj))) +
    scale_fill_gradient2(low="red",high="white") +
    theme(axis.text.x = element_blank(),
          axis.title=element_blank(), legend.position = "top",
          axis.ticks = element_blank(),
          text=element_text(size=12),axis.text.y=element_text(size=taxon_label_size, margin=margin(r=2)),
          legend.title=element_text(size=11),legend.text=element_text(size=10.5),
          plot.background = element_rect(fill=NA, colour=NA),
          legend.background = element_rect(fill=NA, colour=NA),
          legend.box.background = element_rect(fill=NA, colour=NA),
          legend.key = element_rect(fill=NA, colour=NA)) + scale_x_discrete(expand=c(0,0)) + row_scale() + row_coord() +
    guides(fill=guide_colorbar(title="log10(q)",title.position = "top",title.hjust = 0.5,
                               theme=theme(legend.key.width=unit(1.12,"in"),legend.key.height=unit(0.13,"in"))))
  pval.heatmap.legend <- cowplot::get_legend(pval.heatmap)

  taxa.rel$region <- metadata$region
  #now we want to caluclate the average relative abundance for each taxon in each region
  for (i in 1:nrow(regionDF)) {
    currRegion <- regionDF$regions[i]
    counts <- taxa.rel[taxa.rel$region == currRegion,seq_len(NUM_TAXA)] #get a dataframe of the taxon abundances for only the samples in the current region
    means <- data.frame(apply(counts,MARGIN=2,mean)) %>% rownames_to_column(var="taxon") #calculate the mean for each taxon
    colnames(means) <- c("taxon","mean")
    means$region <- currRegion
    if (i == 1) {
      meanDF <- means #create the dataframe
    } else {
      meanDF <- rbind(meanDF,means) #if the dataframe already exists, add to it
    }
  }
  #make a heatmap showing the average relative abundance of each taxon in each region
  # Keep one original Viridis (blue-green-yellow) colourbar for the entire heatmap.
  # S16/S17 only: expand the highest abundance interval on that SAME continuous scale.
  # Preserve the original limits and the identity mapping for all non-dominant cells.
  mean_log_limits <- range(log10(meanDF$mean[meanDF$mean > 0]))
  mean_colour_scale <- scale_fill_viridis(limits=mean_log_limits)
  if (special_rank) {
    dominant <- if (plot_unit == "Phyla") "Uroviricota" else "Caudoviricetes"
    stopifnot(identical(as.character(taxa.means$taxon[1]), dominant))
    dominant_values <- log10(meanDF$mean[meanDF$taxon == dominant])
    other_values <- log10(meanDF$mean[meanDF$taxon != dominant & meanDF$mean > 0])
    lo <- mean_log_limits[1]
    hi <- mean_log_limits[2]
    other_max <- max(other_values)
    dominant_min <- min(dominant_values)
    stopifnot(all(is.finite(dominant_values)), length(dominant_values) == length(plot_region_order),
              length(other_values) > 0L, lo < other_max, other_max < dominant_min, dominant_min < hi)
    # Use only the yellow-green end of the existing Viridis palette for the top row.
    # The original colour coordinates of every lower row are kept exactly unchanged.
    yellow_start <- min(dominant_min, max(lo + 0.82*(hi-lo), other_max + 0.08*(hi-other_max)))
    stopifnot(other_max < yellow_start, yellow_start <= dominant_min, yellow_start < hi)
    expand_high <- function(x) {
      ifelse(x <= other_max, x,
             ifelse(x <= dominant_min,
                    other_max + (x-other_max)*(yellow_start-other_max)/(dominant_min-other_max),
                    yellow_start + (x-dominant_min)*(hi-yellow_start)/(hi-dominant_min)))
    }
    collapse_high <- function(x) {
      ifelse(x <= other_max, x,
             ifelse(x <= yellow_start,
                    other_max + (x-other_max)*(dominant_min-other_max)/(yellow_start-other_max),
                    dominant_min + (x-yellow_start)*(hi-dominant_min)/(hi-yellow_start)))
    }
    stopifnot(isTRUE(all.equal(expand_high(other_values), other_values)),
              isTRUE(all.equal(collapse_high(expand_high(c(lo, other_values, dominant_values, hi))),
                               c(lo, other_values, dominant_values, hi))),
              isTRUE(all.equal(expand_high(c(lo,hi)), c(lo,hi))))
    # The legend uses the real log10 abundance values, not the stretched coordinates.
    # Spread the high-value portion of the single colourbar; omit crowded tick labels.
    lower_breaks <- seq.int(ceiling(lo), floor(other_max))
    lower_breaks <- lower_breaks[lower_breaks >= lo & lower_breaks <= other_max]
    high_break <- log10(0.8)
    if (high_break <= dominant_min || high_break >= hi) high_break <- (dominant_min+hi)/2
    candidates <- sort(unique(c(lower_breaks, -1, high_break)))
    candidates <- candidates[candidates >= lo & candidates <= hi]
    tick_positions <- (expand_high(candidates)-lo)/(hi-lo)
    keep <- integer()
    for (k in rev(seq_along(candidates))) {
      if (!length(keep) || all(abs(tick_positions[k]-tick_positions[keep]) >= 0.16)) keep <- c(k,keep)
    }
    abundance_breaks <- candidates[keep]
    abundance_transform <- scales::new_transform("viridis_high_end_expanded",
                                                   transform=expand_high, inverse=collapse_high)
    mean_colour_scale <- scale_fill_viridis(limits=mean_log_limits, transform=abundance_transform,
                                           breaks=abundance_breaks,
                                           labels=function(x) format(round(x,2), trim=TRUE, scientific=FALSE, drop0trailing=TRUE))
  }
  mean.heatmap <- ggplot(meanDF) + geom_tile(aes(x=factor(region,levels = c("Australia/New Zealand","Central and Southern Asia",
                                                                            "Eastern and South-Eastern Asia","Latin America and the Caribbean",
                                                                            "Northern Africa and Western Asia","Sub-Saharan Africa",
                                                                            "Europe and Northern America")),
                                                 y=factor(taxon,levels = rev(taxa.means$taxon)),
                                                 fill=ifelse(mean > 0, log10(mean), NA_real_))) +
    mean_colour_scale +theme(
      axis.title.y=element_blank(),
      axis.text = element_blank(),
      axis.title.x = element_blank(),
      axis.ticks = element_blank(),
      panel.spacing =  unit(c(0, 0, 0, 0), "pt"),
      plot.margin = unit(c(0,0,0,0),"pt"),
      legend.text = element_text(size=10.5),
      legend.title = element_text(size=11),
      legend.position="top",
      plot.background = element_rect(fill=NA, colour=NA),
      legend.background = element_rect(fill=NA, colour=NA),
      legend.box.background = element_rect(fill=NA, colour=NA),
          legend.key = element_rect(fill=NA, colour=NA)) +
    scale_x_discrete(expand=c(0,0)) + row_scale() + row_coord() +
    guides(fill=guide_colorbar(title="Mean Relative\nAbundance",title.position = "top",title.hjust = 0.5, order=1,
                               theme=theme(legend.key.width=unit(if (special_rank) 1.30 else 1.12,"in"),legend.key.height=unit(0.13,"in"))))
  mean.heatmap <- mean.heatmap + geom_vline(xintercept=length(plot_region_order)-0.5,color="white",linetype="dashed")
  mean.heatmap.legend <- cowplot::get_legend(mean.heatmap)
  # Align Panel B by its physical panel rows, not by the outer plot bounding boxes.
  # The coloured region bands share the barplot's x-axis row, outside the data panels.
  # This avoids the different plot heights caused by the previous negative-y insets.
  pval.heatmap <- pval.heatmap + theme(legend.position="none")
  mean.heatmap <- mean.heatmap + theme(legend.position="none")
  bplots <- list(pval.heatmap, mean.heatmap, mean.bar)
  panel_ranges <- lapply(bplots, function(p) ggplot_build(p)$layout$panel_params[[1]]$y.range)
  stopifnot(all(vapply(panel_ranges, function(r) isTRUE(all.equal(as.numeric(r), c(0.5, NUM_TAXA+0.5))), logical(1))))
  bgrobs <- lapply(bplots, ggplotGrob)
  panel_cells <- lapply(bgrobs, function(g) g$layout[g$layout$name == "panel", , drop=FALSE])
  axis_cells <- lapply(bgrobs, function(g) g$layout[g$layout$name == "axis-b", , drop=FALSE])
  stopifnot(all(lengths(lapply(panel_cells, function(g) g$t)) == 1L),
            all(lengths(lapply(axis_cells, function(g) g$t)) == 1L),
            length(unique(vapply(bgrobs, function(g) length(g$heights), integer(1)))) == 1L,
            length(unique(vapply(panel_cells, function(g) as.integer(g$t), integer(1)))) == 1L,
            length(unique(vapply(axis_cells, function(g) as.integer(g$t), integer(1)))) == 1L)
  panel_row <- panel_cells[[1]]$t
  axis_row <- axis_cells[[1]]$t
  common_heights <- Reduce(grid::unit.pmax, lapply(bgrobs, function(g) g$heights))
  common_heights[panel_row] <- unit(1,"null")
  common_heights[axis_row] <- grid::unit.pmax(common_heights[axis_row], unit(2.6,"mm"))
  panel_widths <- if (identical(figure_name, "Figure3")) c(6, 7, 6.6) else c(6, 7, 5.8)
  for (i in seq_along(bgrobs)) {
    bgrobs[[i]]$heights <- common_heights
    bgrobs[[i]]$widths[panel_cells[[i]]$l] <- unit(panel_widths[i],"null")
  }
  add_region_band <- function(g, cell, regions) {
    nr <- length(regions)
    band <- grid::grobTree(
      grid::rectGrob(x=unit((seq_len(nr)-0.5)/nr,"npc"), y=unit(1,"npc")-unit(1.3,"mm"),
                     width=unit(1/nr,"npc"), height=unit(2.6,"mm"),
                     gp=grid::gpar(fill=unname(region_scale[regions]), col=NA)),
      grid::rectGrob(y=unit(1,"npc")-unit(1.3,"mm"), height=unit(2.6,"mm"),
                     gp=grid::gpar(fill=NA,col="black",lwd=0.5)))
    gtable::gtable_add_grob(g, band, t=axis_row, b=axis_row, l=cell$l, r=cell$r,
                           z=Inf, clip="off", name="region-band")
  }
  bgrobs[[1]] <- add_region_band(bgrobs[[1]], panel_cells[[1]], plot_region_order[plot_region_order != EUROPE])
  bgrobs[[2]] <- add_region_band(bgrobs[[2]], panel_cells[[2]], plot_region_order)
  # cbind.gtable uses a common height vector for all columns, including the data panel.
  aligned_B <- do.call(cbind, c(bgrobs, list(size="first")))
  bars <- wrap_elements(panel=aligned_B)
  #to make ridgeline plots of the top 5 taxa, we need to get the abundance data to a long format
  top_taxa <- head(taxa.means$taxon, 5L)
  # Main Figure 3C only: show Sawaravirus instead of Rockefellervirus.
  if (identical(figure_name, "Figure3") && identical(plot_unit, "Genera")) {
    stopifnot("Rockefellervirus" %in% top_taxa, "Sawaravirus" %in% taxa.means$taxon,
              !"Sawaravirus" %in% top_taxa)
    top_taxa[top_taxa == "Rockefellervirus"] <- "Sawaravirus"
  }
  # Supplementary Figure S19C only: replace the family with a singleton region
  # by the next most abundant family, keeping the original abundance ranking.
  if (identical(figure_name, "Supplementary_Figure_19") && identical(plot_unit, "Families")) {
    stopifnot("Flandersviridae" %in% top_taxa, "Inoviridae" %in% taxa.means$taxon,
              !"Inoviridae" %in% top_taxa)
    top_taxa <- taxa.means$taxon[taxa.means$taxon %in% c(setdiff(top_taxa, "Flandersviridae"), "Inoviridae")]
    stopifnot(length(top_taxa) == 5L)
  }
  taxa.long <- taxa.rel[,colnames(taxa.rel) %in% c(top_taxa,"region")] %>%
    pivot_longer(-region,names_to="taxon",values_to="rel_abundance")
  #make the taxon a factor to order the faceted plots
  taxa.long$taxon <- factor(taxa.long$taxon,levels=top_taxa)
  # Panel C: conditional abundance densities among detected specimens, for all six figures.
  # The original abundances, zero values, means, CLR, LMM and RDS are unchanged.
  # Each taxon has its own x-axis and a common density scale across its seven regions.
  ridge_bandwidth <- 0.35
  ridge_height <- 1.8
  # Retain full taxon names. Wrap long names without dropping a single character.
  ridge_label <- function(s) {
    if (identical(plot_unit, "vOTUs")) return(sub(" vOTU-", "\nvOTU-", s, fixed=TRUE))
    if (nchar(s) <= 11L) return(s)
    n <- nchar(s)
    hyphen <- gregexpr("-", s, fixed=TRUE)[[1L]]
    hyphen <- hyphen[hyphen > 0L & hyphen < n & abs(hyphen - n/2) <= 2L]
    split_at <- if (length(hyphen)) hyphen[which.min(abs(hyphen - n/2))] else ceiling(n/2)
    parts <- c(substr(s, 1L, split_at), substr(s, split_at+1L, n))
    # Exceptionally long names may require three or more lines instead of clipping.
    parts <- unlist(lapply(parts, function(part) {
      starts <- seq.int(1L, nchar(part), by=11L)
      substring(part, starts, pmin(starts+10L, nchar(part)))
    }), use.names=FALSE)
    paste(parts, collapse="\n")
  }
  strip_labels <- vapply(top_taxa, ridge_label, character(1), USE.NAMES=FALSE)
  strip_font <- 10
  strip_lineheight <- 0.95
  # Give every title at least two lines of space; short names are vertically centered.
  strip_lines <- max(2L, lengths(strsplit(strip_labels, "\n", fixed=TRUE)))
  strip_height <- unit(strip_lines*strip_font + 5, "pt")
  # Explicitly leave room above the seventh region's maximum possible ridge height.
  ridge_ylim <- c(0.65, length(plot_region_order) + ridge_height + 0.30)
  ridge_plots <- lapply(seq_along(top_taxa), function(j) {
    sub <- taxa.long[taxa.long$taxon == top_taxa[j] & taxa.long$rel_abundance > 0, , drop=FALSE]
    sub$taxon <- factor(as.character(sub$taxon), levels=top_taxa[j])
    sub$region <- factor(as.character(sub$region), levels=plot_region_order)
    stopifnot(all(is.finite(sub$rel_abundance)), nrow(sub) > 1L)
    n_detected <- table(sub$region)
    # A region with zero detections has no conditional abundance density.
    # One detection is an observed point, not an estimable regional distribution.
    # Retain these regions for explicit annotations instead of silently dropping them.
    if (any(n_detected < 2L)) message(top_taxa[j], ": regions with n=0 or n=1 are marked in Panel C; no density is invented.")
    # Keep the successful V8 linear scale for the dominant phylum/class only.
    # All remaining panels show log10 relative abundance among detections.
    if (special_rank && j == 1L) {
      sub$display_abundance <- sub$rel_abundance
      bw <- 0.05
      lim <- range(c(0, 1, sub$display_abundance)) + c(-3,3)*bw
      axis_breaks <- c(0, 1)
      axis_labels <- scales::label_percent(accuracy=1)
    } else {
      sub$display_abundance <- log10(sub$rel_abundance)
      bw <- ridge_bandwidth
      lim <- range(sub$display_abundance) + c(-3,3)*bw
      # Two separated power-of-ten ticks; retain all detections and KDE tails.
      span <- diff(lim)
      axis_breaks <- unique(c(ceiling(lim[1]+0.12*span), floor(min(0,lim[2]-0.12*span))))
      axis_breaks <- axis_breaks[axis_breaks >= lim[1] & axis_breaks <= lim[2]]
      if (length(axis_breaks) < 2L) {
        inside <- seq.int(ceiling(lim[1]), floor(lim[2]))
        inside <- inside[inside >= lim[1] & inside <= lim[2] & inside <= 0]
        axis_breaks <- if (length(inside) >= 2L) range(inside) else inside
      }
      axis_labels <- scales::math_format()
    }
    stopifnot(all(sub$display_abundance >= lim[1] & sub$display_abundance <= lim[2]))
    density_data <- sub[sub$region %in% names(n_detected)[n_detected >= 2L], , drop=FALSE]
    single_data <- sub[sub$region %in% names(n_detected)[n_detected == 1L], , drop=FALSE]
    sparse_data <- data.frame(region=factor(names(n_detected)[n_detected < 2L], levels=plot_region_order),
                              label=sprintf("n=%d", as.integer(n_detected[n_detected < 2L])))
    # Keep the existing KDE unchanged for every region with at least two detections.
    ridge <- ggplot(density_data) + geom_density_ridges(aes(x=display_abundance, y=region, fill=region),
                                      quantile_lines=TRUE, quantiles=2, bandwidth=bw,
                                      from=lim[1], to=lim[2], panel_scaling=TRUE,
                                      scale=ridge_height, rel_min_height=0) +
      scale_fill_manual(values=region_scale, aesthetics=c("colour","fill")) +
      scale_y_discrete(limits=plot_region_order, drop=FALSE) +
      scale_x_continuous(breaks=axis_breaks, labels=axis_labels,
                         expand=expansion(mult=0), guide=guide_axis(n.dodge=1L,check.overlap=FALSE)) +
      coord_cartesian(xlim=lim, ylim=ridge_ylim, expand=FALSE) +
      labs(x=NULL, y=if (j == 1L) "Density" else NULL) +
      theme(legend.position="none", axis.text.y=element_blank(), axis.ticks.y=element_blank(),
            text=element_text(colour="black"), axis.text.x=element_text(size=10),
            axis.title=element_text(size=12), plot.margin=margin(6,1,2,1))
    if (nrow(sparse_data)) {
      # Show a baseline for each sparse region, with the original regional colour.
      sparse_data$x0 <- rep(lim[1], nrow(sparse_data))
      sparse_data$x1 <- rep(lim[2], nrow(sparse_data))
      sparse_data$x_label <- rep(lim[1] + 0.12*diff(lim), nrow(sparse_data))
      ridge <- ridge + geom_segment(data=sparse_data,
        aes(x=x0, xend=x1, y=region, yend=region, colour=region),
        inherit.aes=FALSE, linewidth=0.35, show.legend=FALSE) +
        geom_text(data=sparse_data, aes(x=x_label, y=region, label=label),
                  inherit.aes=FALSE, size=2.5, hjust=0, vjust=-0.55, colour="black")
    }
    if (nrow(single_data)) {
      ridge <- ridge + geom_point(data=single_data,
        aes(x=display_abundance, y=region, fill=region), inherit.aes=FALSE,
        shape=21, size=2.1, stroke=0.35, colour="black", show.legend=FALSE)
    }
    ridge
  })
  # Align the physical panel rows, rather than the outer plot bounding boxes.
  # A dedicated common-height grey strip centers one-line and multiline labels.
  # Unlike separate facet strips, it cannot shrink for Uroviricota's short name.
  ridge_grobs <- lapply(ridge_plots, ggplotGrob)
  ridge_cells <- lapply(ridge_grobs, function(g) g$layout[g$layout$name == "panel", , drop=FALSE])
  stopifnot(all(vapply(ridge_cells, nrow, integer(1)) == 1L),
            length(unique(vapply(ridge_grobs, function(g) length(g$heights), integer(1)))) == 1L,
            length(unique(vapply(ridge_cells, function(g) as.integer(g$t), integer(1)))) == 1L)
  ridge_panel_row <- ridge_cells[[1L]]$t
  common_ridge_heights <- Reduce(grid::unit.pmax, lapply(ridge_grobs, function(g) g$heights))
  common_ridge_heights[ridge_panel_row] <- unit(1,"null")
  for (j in seq_along(ridge_grobs)) {
    g <- ridge_grobs[[j]]
    cell <- ridge_cells[[j]]
    g$heights <- common_ridge_heights
    g$widths[cell$l] <- unit(1,"null")
    g <- gtable::gtable_add_rows(g, heights=strip_height, pos=ridge_panel_row-1L)
    strip <- grid::grobTree(
      grid::rectGrob(gp=grid::gpar(fill="grey85", col="grey20", lwd=0.7)),
      grid::textGrob(strip_labels[j], x=0.5, y=0.5,
                     gp=grid::gpar(col="black", fontsize=strip_font,
                                   fontfamily="sans", lineheight=strip_lineheight)))
    g <- gtable::gtable_add_grob(g, strip, t=ridge_panel_row, b=ridge_panel_row,
                                l=cell$l, r=cell$r, clip="on", name="taxon-strip")
    ridge_grobs[[j]] <- g
  }
  aligned_C <- do.call(cbind, c(ridge_grobs, list(size="first")))
  aligned_C <- gtable::gtable_add_rows(aligned_C, heights=unit(22,"pt"))
  aligned_C <- gtable::gtable_add_grob(aligned_C,
    grid::textGrob("Relative Abundance", x=0.5, y=0.5,
                   gp=grid::gpar(col="black", fontsize=12, fontfamily="sans")),
    t=length(aligned_C$heights), b=length(aligned_C$heights),
    l=1L, r=length(aligned_C$widths), clip="off", name="ridge-x-title")
  ridges <- wrap_elements(full=aligned_C)
  #this is the layout we want for the figure
  layout2 <- "
#####
AAABB
AAABB
AAABB
AAABB
CCCBB
CCCBB
CCCBB
CCCBB
"

  # Two legends only: adjusted P value and the original blue-green-yellow abundance scale.
  legend_split <- 0.50
  fig3 <- overview + bars + inset_element(pval.heatmap.legend,0.02,1.005,legend_split-0.01,1.082,align_to = 'plot',ignore_tag = TRUE, clip=FALSE) +
    inset_element(mean.heatmap.legend,legend_split+0.01,1.005,0.99,1.082,align_to = 'plot',ignore_tag = TRUE, clip=FALSE)+ ridges +
    plot_layout(design=layout2, widths=c(1,1,1,1.13,1.13), heights=c(0.76,rep(1,8))) +
    plot_annotation(tag_levels = 'A', theme=theme(plot.tag=element_text(size=15, face="bold")))

  # Same physical PDF page as Figure1.pdf: 720 x 708 pt.
  width <- 720 / 72
  height <- 708 / 72
  ggsave(file.path(plot_output, paste0(figure_name, ".pdf")), plot=fig3, device=grDevices::cairo_pdf, width=width, height=height, units="in", bg="white")
  invisible(fig3)
}

draw_differential(differential, votu, metadata, taxaNames_all, taxa_in_analysis,
                  "vOTUs", "Figure3", "Supplementary_Figure_20")

# Cell pca.R: region-specific signatures use the full filtered table, not DA-selected taxa.
# Preserve the archived global-positive geometric mean (not the row-wise Figure 2 rCLR).
# Sparse implementation is algebraically equivalent to the archived zero handling.
gm_mean = function(x){
  exp(mean(log(x@x[x@x > 0])))
}
rclr <- function(a) {
  answer <- a
  answer@x <- log(a@x/gm_mean(a))
  return(Matrix::drop0(answer))
}
find_taxa <- function(regionselect, pc_cutoff, factor_cutoff) {
  print(date())
  set.seed(42)
  x <- data.transformed[regions==regionselect,,drop=FALSE]
  # prcomp(..., tol=0, center=FALSE): exact eigen-decomposition of X'X/(n-1).
  # No dense specimens x 7033 matrix or approximate truncated PCA is required.
  active <- which(Matrix::colSums(abs(x)) > 0)
  stopifnot(length(active) > 0L, nrow(x) > 1L)
  pca <- eigen(as.matrix(Matrix::crossprod(x[, active, drop=FALSE])) / (nrow(x)-1), symmetric=TRUE)
  if (min(pca$values) < -max(pca$values)*1e-8) stop("Invalid PCA eigenvalues")
  pca$values <- pmax(pca$values, 0)
  var_explained = pca$values / sum(pca$values)
  print('calculating scree data')
  scree <- data.frame(axis=seq_along(var_explained), explained=var_explained)
  scree$cumulative <- cumsum(scree$explained)
  print('Evaluating loadings')
  K <- 1L + sum(scree$cumulative < pc_cutoff)
  explained <- numeric(ncol(x))
  explained[active] <- rowSums(pca$vectors[,seq_len(K),drop=FALSE]^2)
  stopifnot(all(explained >= -1e-10 & explained <= 1+1e-10), abs(sum(explained)-K) < 1e-6)
  sums <- data.frame(taxon=colnames(x), explained=explained,
                     n_axes=K, cumulative=scree$cumulative[K], n_specimens=nrow(x)) %>% arrange(explained)
  print(sum(sums$explained))
  return(sums)
}
# Exclude Oceania and profiles without any retained vOTU. Retain distinct specimens even
# if two have identical abundance vectors. They are not duplicate specimen identifiers.
pca_rows <- region_rows[Matrix::rowSums(profiles[region_rows,,drop=FALSE] > 0) > 0]
regions <- paired$region[pca_rows]
pca_dependencies <- list(regionDF$regions, paired$sample_key[pca_rows], 0.5,
                         deparse(body(gm_mean)), deparse(body(rclr)), deparse(body(find_taxa)),
                         "full filtered S4; global positive rCLR; uncentered exact PCA")
regional_signatures <- cached("regional_variance_scores.rds", function() {
  data.transformed <- rclr(profiles[pca_rows,,drop=FALSE])
  # The original method runs PCA independently in each region.
  environment(find_taxa) <- environment()
  australia <- find_taxa('Australia/New Zealand', pc_cutoff=0.5, factor_cutoff=0.5)
  csasia <- find_taxa('Central and Southern Asia', pc_cutoff=0.5, factor_cutoff=0.5)
  ese_asia <- find_taxa('Eastern and South-Eastern Asia', pc_cutoff=0.5, factor_cutoff=0.5)
  europe <- find_taxa('Europe and Northern America', pc_cutoff=0.5, factor_cutoff=0.5)
  latam <- find_taxa('Latin America and the Caribbean', pc_cutoff=0.5, factor_cutoff=0.5)
  nafrica <- find_taxa('Northern Africa and Western Asia', pc_cutoff=0.5, factor_cutoff=0.5)
  safrica <- find_taxa('Sub-Saharan Africa', pc_cutoff=0.5, factor_cutoff=0.5)
  results <- setNames(list(australia, csasia, ese_asia, latam, nafrica, safrica, europe), plot_region_order)
  get_topn <- function(data) {
    n = 10
    data %>% arrange(desc(explained), taxon) %>% slice_head(n=n) %>% pull(taxon)
  }
  tokeep <- c(get_topn(australia), get_topn(csasia),
      get_topn(ese_asia), get_topn(europe),
      get_topn(latam), get_topn(nafrica), get_topn(safrica)
    ) %>% unique()
  table <- rbindlist(lapply(names(results), function(regionselect) {
    x <- as.data.table(results[[regionselect]])
    setorder(x, -explained, taxon)
    x[, `:=`(region=regionselect, rank=seq_len(.N), top10=seq_len(.N)<=10L)]
    x
  }))
  list(scores=table, top_taxa=tokeep)
}, pca_dependencies)
signature_table <- copy(regional_signatures$scores)
signature_table[, label := taxaNames_all$taxon[match(taxon, taxaNames_all$full.taxon)]]
signature_table[, genus := taxaNames_all$genus[match(taxon, taxaNames_all$full.taxon)]]
fwrite(signature_table[, .(region, taxon, label, genus, explained, rank, top10, n_axes, cumulative, n_samples = n_specimens)],
       file.path(output, "Supplementary_Table_8.tsv"), sep="\t")

# Figure 3 (genus) and Supplementary Figures S16-S19: all named taxa, no filtering.
# Use the existing Figure 1 rank-level RDS directly; do not regenerate Figure 1/2 or vOTU-level caches.
rank_file <- file.path(fig1, "rank_abundances.rds")
if (!file.exists(rank_file)) stop("Missing Figure 1 rank cache: ", rank_file)
rank_signature <- original_cache_names(tools::md5sum(rank_file))
if (anyNA(rank_signature)) stop("Cannot read Figure 1 rank cache.")
rank_profiles <- readRDS(rank_file)$value
rank_plan <- data.frame(rank=c("phylum","class","order","genus","family"),
                       count=c(6L,6L,6L,53L,21L),
                       unit=c("Phyla","Classes","Orders","Genera","Families"),
                       figure=c(16L,17L,18L,NA_integer_,19L), table=9:13, stringsAsFactors=FALSE)
stopifnot(all(rank_plan$rank %in% names(rank_profiles)),
          all(rank_plan$rank %in% names(taxonomy)))

# The same factor encodings, covariates, and seven-region cohort definition as Figure 3.
# Each rank retains all of its named columns and all specimens with at least one named taxon at that rank.
# All-zero rank profiles are not informative for rank-specific CLR and are excluded, as for the main analysis.
rank_metadata <- function(rows) {
  metadata <- as.data.frame(paired[rows])
  metadata$sample <- metadata$sample_key
  metadata$project <- factor(metadata$study_accession)
  stopifnot(!anyNA(metadata$project), all(nzchar(as.character(metadata$project))))
  metadata$disease <- factor(ifelse(metadata$health_condition_group == "healthy_control" & !is.na(metadata$health_condition_group), "Healthy",
                             ifelse(metadata$health_condition_group == "disease_related_code" & !is.na(metadata$health_condition_group), "Disease", "Unknown")),
                             levels = c("Healthy", "Disease", "Unknown"))
  metadata$sex <- tolower(trimws(metadata$sex))
  metadata$sex[is.na(metadata$sex) | metadata$sex == ""] <- "unknown"
  metadata$sex <- factor(metadata$sex, levels = c("female", "male", "unknown"))
  metadata$age_category <- tolower(trimws(metadata$age_category))
  metadata$age_category[is.na(metadata$age_category) | metadata$age_category == ""] <- "unknown"
  metadata$age_category <- factor(metadata$age_category, levels = c("adult", "neonate", "infant", "child", "adolescent", "elderly", "unknown"))
  metadata$region <- factor(metadata$region, levels = regionDF$regions)
  stopifnot(!anyNA(metadata[, c("region", "project", "disease", "age_category", "sex")]),
            all(table(metadata$region) > 0))
  metadata
}

rank_analysis <- function(rank, expected, plot_unit, figure_number, table_number) {
  # Keep rank-specific data and caches separate from the 57-vOTU main analysis.
  prefix <- paste0("Figure3_", rank)
  rank_cache <- paste0("rank_", rank)
  dir.create(file.path(cache, rank_cache), recursive=TRUE, showWarnings=FALSE)
  rank_abundance <- rank_profiles[[rank]]
  stopifnot(is.matrix(rank_abundance), identical(rownames(rank_abundance), paired$sample_key),
            !anyDuplicated(colnames(rank_abundance)), all(is.finite(rank_abundance)), all(rank_abundance >= 0),
            max(abs(rowSums(rank_abundance) - Matrix::rowSums(profiles))) < 1e-10)
  unknown_names <- c("", "na", "unclassified", "(unclassified)", "unknown", "unassigned", "(unassigned)")
  named <- !is.na(colnames(rank_abundance)) & !tolower(trimws(colnames(rank_abundance))) %in% unknown_names
  taxa_in_analysis <- colnames(rank_abundance)[named]
  taxonomy_names <- trimws(taxonomy[[rank]])
  taxonomy_names <- unique(taxonomy_names[!is.na(taxonomy_names) & !tolower(taxonomy_names) %in% unknown_names])
  stopifnot(length(taxa_in_analysis) == expected, setequal(taxa_in_analysis, taxonomy_names),
            !anyDuplicated(gsub("[^A-Za-z0-9_-]", "_", taxa_in_analysis)))
  NUM_TAXA <- length(taxa_in_analysis)
  # No taxon is removed based on regional or overall prevalence or abundance.
  model_rows <- region_rows[rowSums(rank_abundance[region_rows, named, drop=FALSE] > 0) > 0]
  metadata <- rank_metadata(model_rows)
  abundance <- rank_abundance[model_rows, named, drop=FALSE]
  stopifnot(identical(rownames(abundance), metadata$sample), all(colSums(abundance > 0) > 0))
  taxaNames_all <- data.frame(full.taxon=taxa_in_analysis, taxon=taxa_in_analysis, stringsAsFactors=FALSE)
  message(rank, ": ", nrow(metadata), " specimens, ", NUM_TAXA, " named taxa, ", nlevels(metadata$project), " BioProjects.")

  table_name <- sprintf("Supplementary_Table_%d.tsv", table_number)
  published_folder <- file.path(root,"visualization/fig3")
  # Support the historical numbering when recovering the verified result tables.
  published_candidates <- file.path(published_folder,
    c(table_name, sprintf("Supplementary_Table_%d.tsv", table_number+6L)))
  published_candidates <- published_candidates[file.exists(published_candidates)]
  cached_fit <- file.path(cache,rank_cache,"differential_abundance.rds")
  if (!allow_model_rebuild && !file.exists(cached_fit) && length(published_candidates)) {
    checksums <- c("cf08d327cf4c8ebbe9839abcaf14fbf70676a68e3d0c2d74d45a13bbd26681ce",
                   "465244affe9ee2ea731f8bb4d5fbec96037b57f854593656c95f8208458866c5",
                   "92c1852f216c36c1ee13026c7ccda0c46a374b810a52f9fe324aa3f4f1fac1a6",
                   "d3d9656e1bdeea513d8c34ec6733c09eee812dfe090a2084f2efde37fdea8620",
                   "6672159ac9e53253c17e5ee506f1cab503adcb890e574425c71877d2f2f013ef")
    candidate_hashes <- vapply(published_candidates, digest::digest, character(1),
                               algo="sha256",file=TRUE)
    matching <- which(candidate_hashes==checksums[table_number-8L])
    stopifnot(length(matching)>0L)
    published <- published_candidates[matching[1L]]
    tests <- fread(published)
    setnames(tests, "q", "padj")
    stopifnot(all(tests$rank==rank),setequal(tests$taxon,taxa_in_analysis),
              nrow(tests)==NUM_TAXA*choose(nrow(regionDF),2L),
              !anyDuplicated(tests[,.(taxon,region1,region2)]),
              "n_samples" %in% names(tests), all(tests$n_samples==nrow(metadata)),
              all(tests$significant==(tests$padj<ALPHA)),
              isTRUE(all.equal(tests$padj,p.adjust(tests$p,method="BH"),tolerance=1e-12)))
    forward <- tests[,.(taxon,region1,region2,padj)]
    backward <- tests[,.(taxon,region1=region2,region2=region1,padj)]
    figure_name <- if (is.na(figure_number)) "Figure3" else paste0("Supplementary_Figure_",figure_number)
    message("Redrawing ",rank," from verified published Table S",table_number," and the recovered abundance matrix.")
    draw_differential(list(unique=tests,directional=rbind(forward,backward)),abundance,metadata,
                      taxaNames_all,taxa_in_analysis,plot_unit,prefix,figure_name)
    dest <- file.path(normalizePath(output,winslash="/"),table_name)
    if (dest!=normalizePath(published,winslash="/"))
      stopifnot(file.copy(published,dest,overwrite=TRUE))
    return(data.table(rank=rank,figure=if (is.na(figure_number)) "3" else paste0("S",figure_number),
           table=paste0("S",table_number),taxa=NUM_TAXA,specimens=nrow(metadata),
           projects=nlevels(metadata$project),fitted_models=0L,unique_tests=nrow(tests),
           significant_tests=sum(tests$significant),singular_fits=NA_integer_,warning_fits=NA_integer_))
  }

  # Identical zero-only replacement, specimen-wise CLR and taxon-wise Z-score as main Figure 3.
  rank_dependencies <- list(rank_signature, rank, taxa_in_analysis, metadata$sample,
                            metadata[, c("region", "project", "disease", "age_category", "sex")],
                            PSEUDOCOUNT, deparse(body(rank_metadata)), "all named taxa; rank-specific nonempty specimens; S4 original denominator")
  scaled_path <- file.path(rank_cache, "scaled_for_diffAbundance.rds")
  scaled <- cached(scaled_path, function() {
    x <- abundance
    x[x == 0] <- PSEUDOCOUNT
    x <- log(x)
    clr <- x - rowMeans(x)
    stopifnot(max(abs(rowSums(clr))) < 1e-8)
    z <- scale(clr, center=TRUE, scale=TRUE)
    stopifnot(all(is.finite(z)), max(abs(colMeans(z))) < 1e-8,
              max(abs(apply(z, 2, sd) - 1)) < 1e-8)
    list(clr=clr, z=z)
  }, rank_dependencies)
  df <- cbind(metadata[, c("region", "project", "disease", "age_category", "sex"), drop=FALSE],
              as.data.frame(scaled$z, optional=TRUE))
  stopifnot(identical(tail(names(df), NUM_TAXA), taxa_in_analysis))

  # Reuse the unchanged Cell-adapted LMM fitter and seven reference rotations.
  rank_fit_dependencies <- list(rank_dependencies, deparse(body(run_ordered_model)), deparse(body(fit_taxon)),
                                 as.character(packageVersion("lme4")), as.character(packageVersion("lmerTest")),
                                 original_cache_names(tools::md5sum(file.path(cache, scaled_path))))
  # A valid rank-level differential cache bypasses all individual LMM files.
  load_rank_fits <- function() {
    fits <- vector("list", NUM_TAXA)
    names(fits) <- taxa_in_analysis
    for (taxon in taxa_in_analysis) {
      filename <- file.path(rank_cache, paste0(gsub("[^A-Za-z0-9_-]", "_", taxon), "_LMM.rds"))
      fits[[taxon]] <- cached(filename, function() fit_taxon(taxon, df), list(rank_fit_dependencies, taxon))
    }
    fits
  }
  delayedAssign("fits", load_rank_fits(), eval.env=environment(), assign.env=environment())

  # Same BH procedure, applied separately within each named rank.
  differential <- cached(file.path(rank_cache, "differential_abundance.rds"), function() {
    results <- rbindlist(lapply(fits, `[[`, "results"))
    results[, r1 := match(region1, plot_region_order)]
    results[, r2 := match(region2, plot_region_order)]
    unique_pairs <- copy(results[r1 < r2])
    stopifnot(nrow(unique_pairs) == NUM_TAXA * choose(length(plot_region_order), 2),
              !anyDuplicated(unique_pairs[, .(taxon, region1, region2)]))
    unique_pairs[, padj := p.adjust(p, method="BH")]
    unique_pairs[, significant := padj < ALPHA]
    reverse_pairs <- copy(unique_pairs)
    reverse_pairs[, `:=`(region1=unique_pairs$region2, region2=unique_pairs$region1,
                         estimate=-unique_pairs$estimate, statistic=-unique_pairs$statistic,
                         r1=unique_pairs$r2, r2=unique_pairs$r1)]
    directional <- rbindlist(list(unique_pairs, reverse_pairs))
    list(unique=unique_pairs, directional=directional, raw=results,
         anova=rbindlist(lapply(fits, `[[`, "anova")),
         coefficients=rbindlist(lapply(fits, `[[`, "coefficients")),
         diagnostics=rbindlist(lapply(fits, `[[`, "diagnostics")))
  }, list(rank_fit_dependencies, ALPHA, "BH across unique pairs within rank"))
  fit_table <- copy(differential$unique)
  fit_table[, rank := rank]
  fwrite(fit_table[, .(rank, taxon, region1, region2, estimate, std_error, df, statistic, p,
                       q = padj, significant, n_samples = n_specimens, singular)],
         file.path(output, table_name), sep="\t")
  if (any(differential$diagnostics$warningOccurred | nzchar(differential$diagnostics$convergence_message) | differential$diagnostics$singular)) {
    warning(rank, ": LMM warnings/convergence messages or singular fits; inspect ", file.path(cache, rank_cache, "differential_abundance.rds"), " ($value$diagnostics) before publication.")
  }
  figure_name <- if (is.na(figure_number)) "Figure3" else paste0("Supplementary_Figure_", figure_number)
  draw_differential(differential, abundance, metadata, taxaNames_all, taxa_in_analysis,
                    plot_unit, prefix, figure_name)
  data.table(rank=rank, figure=if (is.na(figure_number)) "3" else paste0("S",figure_number), table=paste0("S",table_number),
             taxa=NUM_TAXA, specimens=nrow(metadata), projects=nlevels(metadata$project),
             fitted_models=NUM_TAXA*length(plot_region_order), unique_tests=nrow(differential$unique),
             significant_tests=sum(differential$unique$significant), singular_fits=sum(differential$diagnostics$singular),
             warning_fits=sum(differential$diagnostics$warningOccurred | nzchar(differential$diagnostics$convergence_message)))
}
rank_summary <- rbindlist(lapply(seq_len(nrow(rank_plan)), function(i) {
  rank_analysis(rank_plan$rank[i], rank_plan$count[i], rank_plan$unit[i], rank_plan$figure[i], rank_plan$table[i])
}))
print(rank_summary)

# Publish only after all six staged PDFs are complete. Do not move staged files:
# Windows PDF viewers/cloud sync can cause a transient rename failure. Keep a verified
# source copy and backups until every destination has passed a byte-for-byte check.
figure_names <- c("Figure3", paste0("Supplementary_Figure_", 16:20))
pdf_names <- paste0(figure_names, ".pdf")
pdf_src <- file.path(plot_output, pdf_names)
pdf_dst <- file.path(normalizePath(output, winslash="/", mustWork=TRUE), pdf_names)
if (!all(file.exists(pdf_src)) || anyNA(file.info(pdf_src)$size) || any(file.info(pdf_src)$size <= 0)) {
  stop("Missing or empty staged PDF(s): ", paste(pdf_src[!file.exists(pdf_src) | is.na(file.info(pdf_src)$size) | file.info(pdf_src)$size <= 0], collapse="; "),
       "\nExisting output PDFs were not changed. Staged directory: ", plot_output, call.=FALSE)
}
pdf_src <- normalizePath(pdf_src, winslash="/", mustWork=TRUE)
md5_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  unname(suppressWarnings(tools::md5sum(path)))
}
same_pdf <- function(path, hash) isTRUE(!is.na(hash) && identical(md5_file(path), unname(hash)))
copy_verified <- function(src, dst, hash, attempts=6L) {
  for (attempt in seq_len(attempts)) {
    if (same_pdf(dst, hash)) return(TRUE)
    if (same_pdf(src, hash)) {
      suppressWarnings(file.copy(src, dst, overwrite=TRUE, copy.mode=FALSE, copy.date=FALSE))
      if (same_pdf(dst, hash)) return(TRUE)
    }
    if (attempt < attempts) Sys.sleep(0.5*attempt)
  }
  FALSE
}
new_hash <- unname(vapply(pdf_src, md5_file, character(1)))
if (anyNA(new_hash)) stop("Cannot verify staged PDFs: ", plot_output, call.=FALSE)
pdf_backup <- file.path(plot_output, "previous_pdfs")
if (!dir.create(pdf_backup) || !dir.exists(pdf_backup)) stop("Cannot create PDF backup directory: ", pdf_backup)
old_exists <- file.exists(pdf_dst)
old_hash <- rep(NA_character_, length(pdf_names))
for (i in which(old_exists)) {
  old_hash[i] <- md5_file(pdf_dst[i])
  if (is.na(old_hash[i]) || !copy_verified(pdf_dst[i], file.path(pdf_backup, pdf_names[i]), old_hash[i])) {
    stop("Cannot back up existing PDF; close it in the PDF viewer and rerun: ", pdf_dst[i],
         "\nStaged PDFs preserved: ", plot_output, call.=FALSE)
  }
}
attempted <- logical(length(pdf_names))
tryCatch({
  for (i in seq_along(pdf_names)) {
    attempted[i] <- TRUE
    if (!copy_verified(pdf_src[i], pdf_dst[i], new_hash[i])) {
      stop("Cannot copy or verify PDF: ", pdf_dst[i],
           "\nClose the PDF viewer or pause file synchronization. Staged PDFs preserved: ", plot_output)
    }
  }
  stopifnot(all(vapply(seq_along(pdf_names), function(i) same_pdf(pdf_dst[i], new_hash[i]), logical(1))))
}, error=function(e) {
  # Restore all attempted destinations, including a possibly incomplete failed copy.
  # Never delete a backup or staged PDF on a failed publication.
  for (i in which(attempted)) {
    if (old_exists[i]) {
      if (!copy_verified(file.path(pdf_backup, pdf_names[i]), pdf_dst[i], old_hash[i])) {
        warning("Previous PDF preserved in: ", file.path(pdf_backup, pdf_names[i]))
      }
    } else if (file.exists(pdf_dst[i])) {
      if (unlink(pdf_dst[i]) != 0L) warning("Cannot remove incomplete new PDF: ", pdf_dst[i])
    }
  }
  stop(conditionMessage(e), call.=FALSE)
})
message("Published and verified all six PDFs.")
unlink(plot_output, recursive=TRUE)

# Archive only the exact non-numbered exports and non-PDF images produced by earlier versions.
# Never remove or relocate an RDS, numbered supplementary table, or input file.
legacy_suffixes <- c("LMM_raw_directional", "LMM_ANOVA", "LMM_coefficients", "LMM_diagnostics",
                     "model_specimens", "model_cohort", "pairwise_counts", "regional_mean_abundance")
legacy_prefixes <- c("Figure3", paste0("Figure3_", rank_plan$rank))
legacy_tsv <- c(as.vector(outer(legacy_prefixes, legacy_suffixes, function(a,b) paste0(a, "_", b, ".tsv"))),
                paste0("Figure3_", rank_plan$rank, "_taxa.tsv"),
                "Figure3_votu_filter.tsv", "Figure3_regional_top10.tsv", "Figure3_rank_summary.tsv")
legacy_images <- as.vector(outer(figure_names, c(".svg", ".png"), paste0))
legacy_paths <- file.path(output, unique(c(legacy_tsv, legacy_images)))
legacy_paths <- legacy_paths[file.exists(legacy_paths) & !dir.exists(legacy_paths)]
if (length(legacy_paths)) {
  archive <- file.path(cache, "legacy_exports")
  dir.create(archive, recursive=TRUE, showWarnings=FALSE)
  for (src in legacy_paths) {
    dst <- file.path(archive, basename(src))
    if (file.exists(dst)) {
      hash <- unname(tools::md5sum(src))
      if (identical(hash, unname(tools::md5sum(dst)))) {
        if (unlink(src) != 0L) warning("Cannot remove duplicate export: ", src)
        next
      }
      ext <- tools::file_ext(dst)
      dst <- file.path(archive, paste0(tools::file_path_sans_ext(basename(dst)), "_", hash, ".", ext))
      if (file.exists(dst) && identical(hash, unname(tools::md5sum(dst)))) {
        if (unlink(src) != 0L) warning("Cannot remove duplicate export: ", src)
        next
      }
    }
    if (file.exists(dst) || !file.rename(src, dst)) warning("Cannot archive old export: ", src)
  }
}
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
