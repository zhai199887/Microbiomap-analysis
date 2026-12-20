# Figure 5

library(data.table)
library(Matrix)
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)
library(digest)
library(tibble)
library(grid)
library(lme4)
library(lmerTest)
library(viridis)
library(cowplot)

redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
root <- Sys.getenv("MICROBIOMAP_ROOT")
if (!nzchar(root)) {
  sources <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names=FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  files <- c(rev(sources), cli, "Figure5.R", "visualization/fig5/Figure5.R")
  scripts <- files[basename(files) == "Figure5.R" & file.exists(files)]
  if (!length(scripts)) stop("Run Figure5.R from the project directory.")
  root <- dirname(dirname(dirname(normalizePath(scripts[1], winslash="/"))))
}
fig1 <- file.path(root, "visualization/fig1/rds")
fig4 <- file.path(root, "visualization/fig4/rds")
output <- Sys.getenv("FIGURE5_OUTPUT", file.path(root, "visualization/fig5"))
cache <- if (redraw_only) file.path(root, "visualization/fig5/rds") else file.path(output, "rds")
inputs <- c(profiles = file.path(fig1, "viral_profiles.rds"),
            diversity = file.path(fig1, "specimen_diversity.rds"),
            groups = file.path(fig4, "specimen_and_group_data.rds"))
fig2 <- file.path(root, "visualization/fig2/rds")
rank_file <- file.path(fig1,"rank_abundances.rds")
meta_file <- file.path(fig4, "inputs/samples.csv")
bacteria_file <- file.path(root, "tables/matrices/bacteria_filtered.csv")
region_file <- file.path(fig2, "specimen_regions.rds")
ALLOW_MISSING_MODELS <- FALSE
workers <- as.integer(Sys.getenv("FIGURE5_WORKERS", "6"))
levels_age <- c("Neonate", "Infant", "Child", "Adolescent", "Adult", "Elderly")

# Age groups
age_data <- function() {
  profiles <- readRDS(inputs["profiles"])$value
  specimens <- readRDS(inputs["diversity"])$value
  annotated <- readRDS(inputs["groups"])$value
  paired <- annotated$specimens
  groups <- filter(annotated$groups, module == "Age") %>% arrange(order)
  stopifnot(inherits(profiles, "dgCMatrix"), !anyDuplicated(colnames(profiles)),
            all(is.finite(profiles@x)), all(profiles@x >= 0),
            !anyNA(paired$sample_key), !anyDuplicated(paired$sample_key),
            identical(rownames(profiles), paired$sample_key),
            identical(specimens$sample_key, paired$sample_key),
            all(specimens$richness == Matrix::rowSums(profiles > 0)),
            identical(groups$group_id, tolower(levels_age)),
            all(is.na(paired$Age) | paired$Age %in% groups$group_id))

  data <- data.frame(sample = paired$sample_key, age = paired$Age,
                     specnumber = specimens$richness) %>% filter(!is.na(age))
  data$age <- factor(data$age, levels = rev(groups$group_id), labels = rev(levels_age))
  samplecounts <- table(data$age) %>% as.data.frame() %>%
    mutate(printname = as.character(Var1))
  stopifnot(all(samplecounts$Freq == rev(groups$n_specimens)),
            sum(samplecounts$Freq) == nrow(data), all(samplecounts$Freq >= 2L))
  list(data = data, samplecounts = samplecounts)
}

publish <- function(tmp, path) {
  md5 <- function(x) unname(tools::md5sum(x))
  expected <- md5(tmp)
  if (is.na(expected) || file.size(tmp) == 0) stop("Invalid output: ", tmp)
  if (file.exists(path) && identical(expected, md5(path))) return(invisible(path))
  staged <- tempfile("pending-", tmpdir=dirname(path), fileext=paste0("-", basename(path)))
  if (!file.copy(tmp, staged) || !identical(md5(staged), expected))
    stop("Cannot stage ", path)
  tmp <- staged
  backup <- tempfile()
  if (file.exists(path) &&
      (!file.copy(path, backup) || !identical(md5(path), md5(backup))))
    stop("Cannot back up ", path, ". Staged file: ", tmp)
  if (!file.rename(tmp, path)) stop("Cannot replace ", path, ". Staged file: ", tmp)
  if (!identical(expected, md5(path))) {
    file.rename(path, tmp)
    if (file.exists(backup)) file.copy(backup, path, overwrite=TRUE)
    stop("Checksum mismatch: ", path, ". Staged file: ", tmp)
  }
}

source(file.path(root, "pipeline/runtime/model_inputs.R"), local = TRUE)
# Cache validation
cached <- function(filename, calculate, sources=inputs, dependencies=NULL, model=FALSE) {
  hashes <- setNames(unname(model_input_keys(sources)), names(sources))
  if (anyNA(hashes)) stop("Missing input: ", paste(sources[is.na(hashes)], collapse=", "))
  key <- digest(list(hashes, deparse(body(calculate)), levels_age, getRversion(),
                     packageVersion("Matrix"), packageVersion("dplyr")))
  if (!is.null(dependencies)) key <- digest(list(key, dependencies))
  path <- file.path(cache, filename)
  if (file.exists(path)) {
    saved <- readRDS(path)
    if (identical(saved$key, key) && identical(digest(saved$value), saved$checksum)) {
      message("Reading ", filename)
      return(saved$value)
    }
  }
  if (model && !ALLOW_MISSING_MODELS)
    stop("Missing or stale model: ", path, ". Set ALLOW_MISSING_MODELS <- TRUE for an intentional fit.")
  if (redraw_only) stop("Missing or incompatible saved result: ", path, ". Check the data release and software versions.")
  message("Computing ", filename)
  value <- calculate()
  tmp <- tempfile(fileext=".rds")
  saveRDS(list(key=key, inputs=hashes, checksum=digest(value), value=value), tmp)
  stopifnot(identical(readRDS(tmp)$value, value))
  publish(tmp, path)
  value
}

dir.create(cache, recursive=TRUE, showWarnings=FALSE)
ages <- cached("specimen_ages.rds", age_data)
data <- ages$data
samplecounts <- ages$samplecounts

agecolors <- setNames(c("#cc79a7", "#0071b2", "#d55e00",
                        "#56b3e9", "#009e74", "#e69d00"), levels_age)
age_scale <- scale_fill_manual(values=agecolors, aesthetics=c('fill'))

# 5A: Specimen counts
samplecount_plot <- ggplot(samplecounts, aes(y=Var1, x=Freq, fill=Var1)) +
  geom_bar(stat="identity", alpha=0.5) +
  geom_text(aes(x=1000, y=Var1, label=printname), hjust=0, size=4, color='black') +
  scale_x_continuous(
    breaks=c(0, 2e4, 5e4, 1e5),
    limits=c(0, max(101000, max(samplecounts$Freq) * 1.03)),
    expand=c(0,5000),
    labels=label_number(scale_cut=cut_short_scale())
  ) +
  age_scale +
  theme_bw(base_size=11) +
  labs(x='Samples', y='Age group') +
  theme(
    legend.position='none',
    axis.text.y=element_blank(),
    axis.text.x=element_text(size=10),
    rect=element_rect(fill='transparent')
  )

# 5B: Viral richness
depth <- ggplot(data, aes(x=specnumber, y=age, fill=age)) +
  geom_violin(quantiles=0.5, quantile.linetype=1) +
  scale_x_continuous(trans=pseudo_log_trans(sigma=2, base=10),
                     breaks=c(0,5,20,50,200)) +
  labs(x='Detected vOTUs', y='') + age_scale + theme_bw(base_size=11) +
  theme(legend.position='none', strip.background=element_blank(),
        axis.text.x=element_text(size=10), axis.text.y=element_blank(),
        axis.ticks.y=element_blank(), strip.text.x=element_blank(),
        strip.text.y=element_blank(), rect=element_rect(fill='transparent'))
toprow <- wrap_plots(list(samplecount_plot,depth),nrow=1,widths=c(7,4.65)) &
  theme(plot.margin=margin(1,4,0,3),panel.grid.minor=element_line(linewidth=.22),
        panel.grid.major=element_line(linewidth=.30),panel.border=element_rect(linewidth=.34))

# S25: Shannon diversity
age_shannon <- function() {
  specimens <- readRDS(inputs["diversity"])$value
  i <- match(data$sample, specimens$sample_key)
  stopifnot(!anyDuplicated(specimens$sample_key), !anyNA(i),
            identical(specimens$richness[i], data$specnumber))
  data$shannon <- specimens$shannon[i]
  unrarefied <- filter(data, specnumber > 0)
  age_samples <- split(unrarefied$shannon, unrarefied$age)
  stopifnot(all(lengths(age_samples) > 0), all(is.finite(unrarefied$shannon)))
  sample_size <- min(1000L, lengths(age_samples))
  set.seed(1234, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
  alpha <- bind_rows(lapply(names(age_samples), function(group) {
    values <- age_samples[[group]]
    data.frame(age = group, diversity = replicate(1000L,
      mean(values[sample.int(length(values), sample_size)])))
  }))
  alpha$age <- factor(alpha$age, levels = rev(levels_age))

  conf_interval <- function(data, side) {
    if (all(data == data[1])) return(data[1])
    result <- t.test(data)
    if (side == 'bottom') return(result$conf.int[1])
    return(result$conf.int[2])
  }
  alphadata <- alpha %>% group_by(age) %>% summarise(
    sd = sd(diversity), mean = mean(diversity), n = length(diversity),
    median = median(diversity), conf_bottom = conf_interval(diversity, 'bottom'),
    conf_top = conf_interval(diversity, 'top'), .groups = 'drop') %>%
    mutate(se = sd / sqrt(n))
  stopifnot(nrow(alphadata) == length(levels_age), all(alphadata$n == 1000L),
            all(is.finite(alpha$diversity)), all(alphadata$conf_bottom <= alphadata$mean),
            all(alphadata$mean <= alphadata$conf_top))
  list(n_specimens=lengths(age_samples), sample_size=sample_size, alpha=alpha, alphadata=alphadata)
}

shannon_sources <- c(inputs["diversity"], ages=file.path(cache, "specimen_ages.rds"))
shannon <- cached("age_shannon_resampling.rds", age_shannon, shannon_sources)
alphadata <- shannon$alphadata
rareplot <- ggplot(alphadata, aes(x=mean, y=age, xmin=conf_bottom,
                                 xmax=conf_top, color=age)) +
  geom_point() + geom_errorbar() +
  scale_fill_manual(values=agecolors, aesthetics=c('color')) +
  theme_bw() + labs(x='Shannon diversity', y='Age group') +
  theme(legend.position='none')

# Tables S22 and S23
summary_age <- alphadata[match(levels_age, alphadata$age), ]
stopifnot(identical(as.character(summary_age$age), levels_age),
          all(summary_age$n == 1000L), !anyNA(summary_age))

alpha_tests <- cached("age_wilcoxon.rds", function() {
  specimens <- readRDS(inputs["diversity"])$value
  unrarefied <- filter(data, specnumber > 0)
  i <- match(unrarefied$sample, specimens$sample_key)
  unrarefied$shannon <- specimens$shannon[i]
  unrarefied$age <- factor(unrarefied$age, levels=levels_age)
  stopifnot(!anyDuplicated(specimens$sample_key), !anyNA(i),
            identical(specimens$richness[i], unrarefied$specnumber),
            all(is.finite(unrarefied$shannon)), all(table(unrarefied$age) > 0))
  tests <- pairwise.wilcox.test(unrarefied$shannon, unrarefied$age,
                                p.adjust.method="hochberg", exact=FALSE)
  p <- tests$p.value
  stopifnot(identical(rownames(p), levels_age[-1]),
            identical(colnames(p), head(levels_age, -1)),
            all(is.na(p) == upper.tri(p)), all(p >= 0 & p <= 1, na.rm=TRUE))
  tests
}, shannon_sources)

tmp <- tempfile(fileext=".tsv")
write.table(summary_age, tmp, sep='\t', row.names=FALSE)
publish(tmp, file.path(output, "Supplementary_Table_22.tsv"))
write.table(alpha_tests$p.value, tmp, sep='\t', col.names=NA)
publish(tmp, file.path(output, "Supplementary_Table_23.tsv"))

# Genus-level models
PSEUDOCOUNT <- 1e-6
ALPHA <- 0.05
REFERENCE_AGE <- c(Virus="Elderly", Bacteria="Elderly")
regionDF <- data.frame(regions = c("Australia/New Zealand", "Central and Southern Asia",
                       "Eastern and South-Eastern Asia", "Europe and Northern America",
                       "Latin America and the Caribbean", "Northern Africa and Western Asia", "Sub-Saharan Africa"))

bacterial_genera <- function(keys) {
  wide <- fread(bacteria_file, sep=",", colClasses=c(sample_key="character"),
                check.names=FALSE, showProgress=FALSE)
  stopifnot(identical(wide$sample_key, keys), !anyDuplicated(names(wide)))
  wide[, sample_key := NULL]
  ids <- names(wide)
  stopifnot(all(grepl("; g__", ids, fixed=TRUE)))
  label <- sub(";.*$", "", sub("^.*; g__", "", ids))
  levels <- sort(unique(label), method="radix")
  membership <- sparseMatrix(i=seq_along(label), j=match(label, levels), x=1,
                             dims=c(length(label), length(levels)), dimnames=list(ids,levels))
  profiles <- as.matrix(wide)
  rownames(profiles) <- keys
  stopifnot(all(is.finite(profiles)), all(profiles>=0), all(profiles<=1),
            identical(colnames(profiles), rownames(membership)))
  abundance <- as.matrix(profiles %*% membership)
  stopifnot(max(abs(rowSums(abundance)-rowSums(profiles))) < 1e-10)
  abundance
}

prepare_genus <- function(viral) {
  meta <- fread(meta_file, select=c("sample_key","study_accession","viral_matrix_row_index",
                "sex","age_category","health_condition_group"),
                colClasses=c(sample_key="character"), na.strings=c("", "NA"))
  regional <- readRDS(region_file)
  paired <- meta[!is.na(viral_matrix_row_index)][order(viral_matrix_row_index)]
  stopifnot(!anyDuplicated(meta$sample_key), !anyDuplicated(regional$sample),
            identical(paired$viral_matrix_row_index, seq_len(nrow(paired))-1L))
  paired[, region := as.character(regional$region[match(sample_key,regional$sample)])]
  paired[, age_category := factor(tolower(trimws(age_category)), levels=tolower(levels_age), labels=levels_age)]
  age_rows <- which(!is.na(paired$age_category) & paired$region %in% regionDF$regions)
  rank_abundance <- if (viral) readRDS(rank_file)$value$genus else bacterial_genera(paired$sample_key)
  stopifnot(is.matrix(rank_abundance), identical(rownames(rank_abundance),paired$sample_key),
            !anyDuplicated(colnames(rank_abundance)), all(is.finite(rank_abundance)), all(rank_abundance>=0))
  if (viral) {
    profiles <- readRDS(inputs["profiles"])$value
    stopifnot(identical(rownames(profiles),paired$sample_key),
              max(abs(rowSums(rank_abundance)-Matrix::rowSums(profiles))) < 1e-10)
  }
  unknown_names <- c("", "na", "unclassified", "(unclassified)", "unknown", "unassigned", "(unassigned)")
  named <- !is.na(colnames(rank_abundance)) & !tolower(trimws(colnames(rank_abundance))) %in% unknown_names
  taxa_in_analysis <- colnames(rank_abundance)[named]
  model_rows <- age_rows[rowSums(rank_abundance[age_rows, named, drop=FALSE] > 0) > 0]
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
  metadata$region <- factor(metadata$region, levels = regionDF$regions)
  stopifnot(!anyNA(metadata[, c("region", "project", "disease", "age_category", "sex")]),
            all(table(metadata$region) > 0), all(table(metadata$age_category) > 0))
  abundance <- rank_abundance[model_rows, named, drop=FALSE]
  stopifnot(identical(rownames(abundance), metadata$sample), all(colSums(abundance > 0) > 0))
  x <- abundance
  x[x == 0] <- PSEUDOCOUNT
  x <- log(x)
  clr <- x - rowMeans(x)
  stopifnot(max(abs(rowSums(clr))) < 1e-8)
  z <- scale(clr, center=TRUE, scale=TRUE)
  stopifnot(all(is.finite(z)), max(abs(colMeans(z))) < 1e-8,
            max(abs(apply(z, 2, sd) - 1)) < 1e-8)
  list(metadata=metadata, abundance=abundance, z=z)
}

genus_inputs <- function(viral) {
  sources <- c(metadata=meta_file, region=region_file,
               if (viral) c(ranks=rank_file,inputs["profiles"]) else c(bacteria=bacteria_file))
  deps <- list(PSEUDOCOUNT, regionDF, packageVersion("data.table"), deparse(body(prepare_genus)),
               if (!viral) deparse(body(bacterial_genera)))
  cached(if(viral) "age_viral_genus_inputs.rds" else "age_bacterial_genus_inputs.rds",
         function() prepare_genus(viral), sources, deps)
}

run_ordered_model <- function(ageOrder,taxon,df,messageDF) {
  referenceAge <- ageOrder[1]
  df$age_category <- factor(df$age_category,levels = ageOrder)
  full_model <- tryCatch(withCallingHandlers(
    lmer(get(taxon) ~ age_category + region + disease + sex + (1 | project),data=df),
    warning=function(w) {
      print(w)
      messageDF$messages <- c(messageDF$messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error=function(e) {
      stop(paste0(taxon, " / ", referenceAge, " failed: ", conditionMessage(e)), call. = FALSE)
    })
  return(full_model)
}
fit_taxon <- function(taxon, df) {
  order <- levels_age
  finalRes <- list()
  finalMessage <- list()
  finalAnova <- list()
  finalCoef <- list()
  for (i in seq_along(order)) {
    if (!(i==1)) {
      order <- append(order[-1L],order[1])
    }
    messageDF <- new.env(parent = emptyenv())
    messageDF$messages <- character()
    full_model <- run_ordered_model(order,taxon,df,messageDF)
    singular <- isSingular(full_model)
    if (nobs(full_model) != nrow(df)) stop("Model dropped specimens: ", taxon)
    anovaOutput <- as.data.frame(anova(full_model))
    anovaOutput$term <- rownames(anovaOutput)
    anovaOutput$taxon <- taxon
    anovaOutput$referenceAge <- order[1]
    res <- summary(full_model)
    coef <- as.data.frame(res$coefficients)
    coef$term <- rownames(coef)
    coef$referenceAge <- order[1]
    coef$taxon <- taxon
    terms <- paste0("age_category", order[-1])
    ord <- match(terms, coef$term)
    if (anyNA(ord)) stop("Missing age contrast (rank deficient model): ", taxon, " / ", order[1])
    finalRes[[i]] <- data.table(taxon = taxon, age1 = order[1], age2 = order[-1],
      estimate = coef[ord, "Estimate"], std_error = coef[ord, "Std. Error"],
      df = coef[ord, "df"], statistic = coef[ord, "t value"], p = coef[ord, "Pr(>|t|)"],
      n_specimens = nobs(full_model), singular = singular)
    finalAnova[[i]] <- anovaOutput
    finalCoef[[i]] <- coef
    finalMessage[[i]] <- data.table(taxon = taxon, referenceAge = order[1], singular = singular,
      warningOccurred = length(messageDF$messages) > 0,
      convergence_message = paste(full_model@optinfo$conv$lme4$messages, collapse = " | "),
      message = paste(unique(messageDF$messages), collapse = " | "))
  }
  results <- rbindlist(finalRes)
  stopifnot(nrow(results) == 30L, !anyNA(results$p), all(is.finite(results$p)),
            all(results$p >= 0 & results$p <= 1), all(is.finite(results$estimate)))
  list(results = results, anova = rbindlist(finalAnova), coefficients = rbindlist(finalCoef),
       diagnostics = rbindlist(finalMessage))
}

fit_one_age <- function(taxon) fit_taxon(taxon, df)
fit_ages <- function(x) {
  metadata <- x$metadata
  taxa_in_analysis <- colnames(x$z)
  NUM_TAXA <- length(taxa_in_analysis)
  df <- cbind(metadata[, c("region", "project", "disease", "age_category", "sex"), drop=FALSE],
              as.data.frame(x$z, optional=TRUE))
  stopifnot(identical(tail(names(df), NUM_TAXA), taxa_in_analysis))
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(min(NUM_TAXA, workers))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, {
      library(data.table)
      library(lme4)
      library(lmerTest)
      setDTthreads(1L)
      NULL
    })
    parallel::clusterExport(cl, c("fit_taxon", "run_ordered_model", "levels_age", "df"),
                            envir=environment())
    fits <- parallel::parLapplyLB(cl, taxa_in_analysis, fit_one_age, chunk.size=1L)
  } else {
    fits <- lapply(taxa_in_analysis, fit_taxon, df=df)
  }
  results <- rbindlist(lapply(fits, `[[`, "results"))
  results[, r1 := match(age1, levels_age)]
  results[, r2 := match(age2, levels_age)]
  unique_pairs <- copy(results[r1 < r2])
  stopifnot(nrow(unique_pairs) == NUM_TAXA * choose(length(levels_age), 2),
            !anyDuplicated(unique_pairs[, .(taxon, age1, age2)]))
  unique_pairs[, padj := p.adjust(p, method = "BH")]
  unique_pairs[, significant := padj < ALPHA]
  reverse_pairs <- copy(unique_pairs)
  reverse_pairs[, `:=`(age1 = unique_pairs$age2, age2 = unique_pairs$age1,
                       estimate = -unique_pairs$estimate, statistic = -unique_pairs$statistic,
                       r1 = unique_pairs$r2, r2 = unique_pairs$r1)]
  directional <- rbindlist(list(unique_pairs, reverse_pairs))
  out <- list(unique = unique_pairs, directional = directional, raw = results,
       anova = rbindlist(lapply(fits, `[[`, "anova")),
       coefficients = rbindlist(lapply(fits, `[[`, "coefficients")),
       diagnostics = rbindlist(lapply(fits, `[[`, "diagnostics")))
  lapply(out, as.data.frame)
}

age_model <- function(viral, x) {
  dataset <- if (viral) "age_viral_genus_inputs.rds" else "age_bacterial_genus_inputs.rds"
  filename <- if (viral) "age_viral_genus_LMM.rds" else "age_bacterial_genus_LMM.rds"
  deps <- list(deparse(body(run_ordered_model)), deparse(body(fit_taxon)), deparse(body(fit_ages)),
               ALPHA, packageVersion("lme4"), packageVersion("lmerTest"), packageVersion("data.table"))
  fit <- cached(filename, function() fit_ages(x), c(dataset=file.path(cache,dataset)), deps, model=TRUE)
  stopifnot(nrow(fit$unique)==ncol(x$z)*choose(length(levels_age),2L),
            setequal(fit$unique$taxon, colnames(x$z)), all(fit$unique$n_specimens==nrow(x$z)))
  if (any(fit$diagnostics$warningOccurred | nzchar(fit$diagnostics$convergence_message)))
    warning("Inspect fit diagnostics in ", filename)
  fit
}

virus <- genus_inputs(TRUE)
virus_fit <- age_model(TRUE, virus)
bacteria <- genus_inputs(FALSE)
bacteria_fit <- age_model(FALSE, bacteria)

# 5C and 5D: Pairwise comparisons
bubble_counts <- function(fit, x, domain, panel) {
  n <- table(x$metadata$age_category)
  counts <- as.data.table(fit$unique)[, .(n_genera_tested=.N, n_significant_genera=sum(significant)),
                                      by=.(age1, age2)]
  counts[, `:=`(figure=panel, domain=domain, n_age1=as.integer(n[age1]), n_age2=as.integer(n[age2]),
                 n_specimens=nrow(x$abundance), n_projects=nlevels(x$metadata$project))]
  setcolorder(counts,c("figure","domain","age1","age2","n_age1","n_age2","n_specimens","n_projects",
                       "n_genera_tested","n_significant_genera"))
  counts[order(match(age1,levels_age),match(age2,levels_age))]
}
bubbles <- rbind(bubble_counts(virus_fit,virus,"Virus","5C"),bubble_counts(bacteria_fit,bacteria,"Bacteria","5D"))

age_bubble <- function(domain_name) {
  counts <- bubbles[domain==domain_name]
  n <- unique(counts$n_genera_tested)
  stopifnot(nrow(counts)==15L,length(n)==1L)
  labels <- data.frame(age=levels_age)
  legend_breaks <- if (domain_name=="Virus") c(5,10,20,30,n) else c(20,40,60,80,n)
  bubble <- ggplot() + theme_bw(base_size=8) +
    geom_point(data=counts,aes(x=age2,y=age1,size=n_significant_genera),shape=21,fill="grey50",stroke=0) +
    geom_text(data=counts,aes(x=age2,y=age1,label=n_significant_genera),size=3.52,vjust=2.035) +
    geom_label(data=labels,aes(x=age,y=age,label=age,fill=age),size=3.52,
               label.padding=unit(0.10,"lines"),linewidth=0.24) +
    scale_x_discrete(limits=levels_age, drop=FALSE,expand=expansion(add=.65)) +
    scale_y_discrete(limits=levels_age, drop=FALSE,expand=expansion(add=c(.90,.55))) +
    scale_radius(range=c(1.1,5.35),limits=c(0,n),breaks=legend_breaks) +
    scale_fill_manual(values=agecolors,guide="none") +
    guides(size=guide_legend(override.aes=list(fill="grey70",stroke=.22),
               theme=theme(legend.text.position="bottom", legend.title.position="top"))) +
    labs(x=NULL,y=NULL,size=paste0("Differentially abundant\n",if(domain_name=="Virus") "viral" else "bacterial"," genera")) +
    theme(legend.position="inside",legend.position.inside=c(.024,.963),legend.justification.inside=c(0,1),
          legend.direction="horizontal", legend.margin=margin(2,3,2,3),legend.key.width=unit(18,"bigpts"),
          legend.key.height=unit(11,"bigpts"),legend.key.spacing.x=unit(1.8,"bigpts"),
          legend.title=element_text(size=10,lineheight=.96),legend.text=element_text(size=9,margin=margin(t=1)),
          axis.ticks=element_blank(),axis.text=element_blank(),plot.margin=margin(0,0,0,0),
          panel.border=element_rect(linewidth=.34),panel.grid.major=element_line(linewidth=.25))
  ggplotGrob(bubble)
}

# 5E and S26: Heatmaps
age_heatmap <- function(differential, x, viral, block=1L) {
  ref_age <- REFERENCE_AGE[[if (viral) "Virus" else "Bacteria"]]
  old_theme <- theme_set(theme_bw(base_size = 12, base_family = "sans"))
  on.exit(theme_set(old_theme), add = TRUE)
  metadata <- x$metadata
  abundance <- x$abundance
  taxa_in_analysis <- colnames(abundance)
  NUM_TAXA <- length(taxa_in_analysis)
  pvals <- as.data.frame(as.data.table(differential$directional)[age1 == ref_age, .(taxon, age2, padj)])
  pvals$age2 <- factor(pvals$age2, levels=levels_age[levels_age != ref_age])
  pvals$padj <- pmax(pvals$padj, 2.2e-16)
  p_limits <- range(log10(pvals$padj))
  taxa.rel <- as.data.frame(abundance, optional=TRUE)
  rownames(taxa.rel) <- metadata$sample
  stopifnot(identical(metadata$sample, rownames(taxa.rel)))

  taxa.means <- apply(taxa.rel,MARGIN=2,FUN=mean)
  taxa.means <- data.frame(taxa.means)
  taxa.means$taxon <- rownames(taxa.means)
  ord <- order(taxa.means$taxa.means,decreasing = T)
  taxa.means <- taxa.means[ord,]
  taxa.rel$age <- metadata$age_category
  for (i in 1:length(levels_age)) {
    currAge <- levels_age[i]
    counts <- taxa.rel[taxa.rel$age == currAge,seq_len(NUM_TAXA)]
    means <- data.frame(apply(counts,MARGIN=2,mean)) %>% rownames_to_column(var="taxon")
    colnames(means) <- c("taxon","mean")
    means$age <- currAge
    if (i == 1) {
      meanDF <- means
    } else {
      meanDF <- rbind(meanDF,means)
    }
  }
  mean_log_limits <- range(log10(meanDF$mean[meanDF$mean > 0]))
  mean_colour_scale <- scale_fill_viridis(limits=mean_log_limits)
  if (!viral) {
    half <- ceiling(NUM_TAXA/2)
    rows <- if (block==1L) seq_len(half) else (half+1L):NUM_TAXA
    taxa.means <- taxa.means[rows,,drop=FALSE]
    pvals <- pvals[pvals$taxon %in% taxa.means$taxon,]
    meanDF <- meanDF[meanDF$taxon %in% taxa.means$taxon,]
    NUM_TAXA <- nrow(taxa.means)
  }
  taxon_order <- rev(taxa.means$taxon)
  row_scale <- function() scale_y_discrete(limits=taxon_order, drop=FALSE, expand=c(0,0))
  row_coord <- function(xlim=NULL) coord_cartesian(xlim=xlim, ylim=c(0.5, NUM_TAXA+0.5), expand=FALSE)
  bar_upper <- max(pretty(c(0, max(taxa.means$taxa.means)), n=2L))
  bar_breaks <- c(0, bar_upper/2, bar_upper)
  bar_labels <- function(x) vapply(x, function(v) {
    if (v == 0) "0" else format(v, scientific=FALSE, trim=TRUE, drop0trailing=TRUE)
  }, character(1))
  bar_dodge <- if (viral) 1L else if (max(nchar(bar_labels(bar_breaks))) > 3L) 2L else 1L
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
  taxon_label_size <- if (viral) 9 else if (NUM_TAXA >= 50L) 9.5 else 11
  pval.heatmap <- ggplot(data=pvals) + geom_tile(aes(x=age2,y=factor(taxon,levels=rev(taxa.means$taxon)),fill=log10(padj))) +
    scale_fill_gradient2(low="red",high="white",limits=p_limits) +
    theme(axis.text.x = element_blank(),
          axis.title=element_blank(), legend.position = "top",
          axis.ticks = element_blank(),
          text=element_text(size=12),axis.text.y=element_text(size=taxon_label_size, margin=margin(r=2)),
          legend.title=element_text(size=11),legend.text=element_text(size=10.5),
          plot.background = element_rect(fill=NA, colour=NA),
          legend.background = element_rect(fill=NA, colour=NA),
          legend.box.background = element_rect(fill=NA, colour=NA),
          legend.key = element_rect(fill=NA, colour=NA)) + scale_x_discrete(expand=c(0,0)) + row_scale() + row_coord() +
    guides(fill=guide_colorbar(display="rectangles", title="log10(q)",title.position = "top",title.hjust = 0.5,
                               theme=theme(legend.key.width=unit(1.12,"in"),legend.key.height=unit(0.13,"in"))))
  if (viral) {
    mean.bar <- mean.bar + labs(x="Mean relative\nabundance") +
      theme(axis.text.x=element_text(size=9),axis.title.x=element_text(size=10,margin=margin(t=1.6)),
            plot.margin=margin(0,6,0,5))
    compact_scale <- function(title, hjust=NULL) guide_colorbar(title=title, display="rectangles",
      title.position="top", title.hjust=.5,theme=theme(legend.key.width=unit(90,"bigpts"),
      legend.key.height=unit(6,"bigpts"),legend.title=element_text(size=10,hjust=hjust),
      legend.text=element_text(size=9), legend.margin=margin(0,0,0,0)))
    pval.heatmap <- pval.heatmap + guides(fill=compact_scale("log10(q)", hjust=.5))
  }
  pval.heatmap.legend <- cowplot::get_legend(pval.heatmap)
  mean.heatmap <- ggplot(meanDF) + geom_tile(aes(x=factor(age,levels=levels_age),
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
    guides(fill=guide_colorbar(display="rectangles", title="Mean Relative\nAbundance",title.position = "top",title.hjust = 0.5, order=1,
                               theme=theme(legend.key.width=unit(1.12,"in"),legend.key.height=unit(0.13,"in"))))
  borders <- match(ref_age, levels_age) + c(-0.5,0.5)
  mean.heatmap <- mean.heatmap + geom_vline(xintercept=borders[borders > 0.5 & borders < length(levels_age)+0.5],color="white",linetype="dashed")
  if (viral) mean.heatmap <- mean.heatmap +
    guides(fill=compact_scale("Mean relative abundance (log10)"))
  mean.heatmap.legend <- cowplot::get_legend(mean.heatmap)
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
  common_heights[axis_row] <- grid::unit.pmax(common_heights[axis_row], unit(if(viral) 1.8 else 2.6,"mm"))
  panel_widths <- if (viral) c(5, 6, 6.6) else c(5, 6, 5.8)
  for (i in seq_along(bgrobs)) {
    bgrobs[[i]]$heights <- common_heights
    bgrobs[[i]]$widths[panel_cells[[i]]$l] <- unit(panel_widths[i],"null")
  }
  add_age_band <- function(g, cell, groups) {
    nr <- length(groups)
    band <- grid::grobTree(
      grid::rectGrob(x=unit((seq_len(nr)-0.5)/nr,"npc"), y=unit(1,"npc")-unit(if(viral) 0.9 else 1.3,"mm"),
                     width=unit(1/nr,"npc"), height=unit(if(viral) 1.8 else 2.6,"mm"),
                     gp=grid::gpar(fill=unname(agecolors[groups]), col=NA)),
      grid::rectGrob(y=unit(1,"npc")-unit(if(viral) 0.9 else 1.3,"mm"), height=unit(if(viral) 1.8 else 2.6,"mm"),
                     gp=grid::gpar(fill=NA,col="black",lwd=0.5)))
    gtable::gtable_add_grob(g, band, t=axis_row, b=axis_row, l=cell$l, r=cell$r,
                           z=Inf, clip="off", name="age-band")
  }
  bgrobs[[1]] <- add_age_band(bgrobs[[1]], panel_cells[[1]], levels_age[levels_age != ref_age])
  bgrobs[[2]] <- add_age_band(bgrobs[[2]], panel_cells[[2]], levels_age)
  aligned_B <- do.call(cbind, c(bgrobs, list(size="first")))
  if (viral) return(list(body=aligned_B, p=pval.heatmap.legend, abundance=mean.heatmap.legend,
                          bottom=sum(common_heights[(panel_row+1L):length(common_heights)])))
  bars <- wrap_elements(panel=aligned_B)
  legend_split <- 0.50
  patchworkGrob(bars + inset_element(pval.heatmap.legend,0.02,1.005,legend_split-0.01,1.082,align_to='plot',ignore_tag=TRUE,clip=FALSE) +
    inset_element(mean.heatmap.legend,legend_split+0.01,1.005,0.99,1.082,align_to='plot',ignore_tag=TRUE,clip=FALSE))
}

# 5F and 5G: Age profiles
options(rgl.useNULL=TRUE)
library(tidyr)
library(stringr)
library(latrend)
library(kml)

age_profiles <- function() {
  keys <- data$sample
  phase <- match(as.character(data$age), levels_age)
  profiles <- readRDS(inputs["profiles"])$value[keys,,drop=FALSE]
  bac <- fread(bacteria_file, sep=",", colClasses=c(sample_key="character"),
               check.names=FALSE, showProgress=FALSE)
  stopifnot(!anyDuplicated(bac$sample_key), !anyNA(phase), identical(rownames(profiles),keys))
  i <- match(keys,bac$sample_key)
  stopifnot(!anyNA(i))
  bac <- as.matrix(bac[i,-1,with=FALSE])
  stopifnot(all(is.finite(bac)), all(bac>=0), all(bac<=1))
  colnames(bac) <- sub("^.*; s__", "", colnames(bac))
  rownames(bac) <- keys
  X <- cbind(profiles, Matrix::Matrix(bac,sparse=TRUE))
  ids <- colnames(X)
  stopifnot(!anyDuplicated(ids), all(nzchar(ids)), identical(rownames(X),keys))
  kingdoms <- rep(c("Virus","Bacteria"),c(ncol(profiles),ncol(bac)))
  nz <- Matrix::summary(X)
  long_dt <- tibble(species=ids[nz$j],sampleID=nz$i)
  prev_ab_dt <- long_dt %>%
    group_by(species) %>%
    filter(n_distinct(sampleID) >= 100) %>%
    ungroup()
  keep <- ids %in% prev_ab_dt$species
  samples <- sort(unique(prev_ab_dt$sampleID))
  stopifnot(length(samples)>0, all(tabulate(phase[samples],nbins=6)>0))
  blocks <- split(which(keep),ceiling(seq_len(sum(keep))/32L))
  prev_ab_meta_dt <- bind_rows(lapply(blocks, function(j) {
    block <- as.matrix(X[samples,j,drop=FALSE])
    tibble(species=rep(ids[j],each=nrow(block)), rounded_DOL=rep(phase[samples],length(j)),
           rel_abundance=as.vector(block)) %>%
      group_by(species, rounded_DOL) %>%
      summarize(avg_rel_abund=mean(rel_abundance), .groups="drop_last") %>%
      mutate(self_rel_abund=avg_rel_abund/sum(avg_rel_abund)) %>% ungroup()
  })) %>% arrange(species, rounded_DOL)
  stopifnot(nrow(prev_ab_meta_dt)==sum(keep)*6L,all(is.finite(prev_ab_meta_dt$self_rel_abund)),
            max(abs(tapply(prev_ab_meta_dt$self_rel_abund,prev_ab_meta_dt$species,sum)-1))<1e-10)
  list(values=prev_ab_meta_dt, kingdom=data.frame(species=ids[keep],kingdom=kingdoms[keep]),
       n_by_age=setNames(tabulate(phase[samples],nbins=6),levels_age))
}

profiles_age <- cached("age_profiles_by_stage.rds", age_profiles,
    c(inputs["profiles"], bacteria=bacteria_file, ages=file.path(cache,"specimen_ages.rds")),
    list(packageVersion("data.table"),packageVersion("tidyr")))

# Clustering
cluster_profiles <- function() {
  prev_ab_meta_dt <- profiles_age$values
  set.seed(1234,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  old <- options(latrend.id="species", latrend.time="rounded_DOL")
  on.exit(options(old))
  kmlMethod <- lcMethodKML(response = "self_rel_abund",
                         nClusters = 12,
                         nbRedrawing = 1)
  kmlMethods <- lcMethods(kmlMethod, nClusters = 1:12)
  kmlModels <- latrendBatch(kmlMethods,
                          data = prev_ab_meta_dt,
                          verbose = FALSE)
  kmlModelp <- subset(kmlModels, nClusters == 8, drop = TRUE)
  prev_modeled_dt <- prev_ab_meta_dt
  prev_modeled_dt$assignment <- predictAssignments(kmlModelp, newdata = prev_modeled_dt)
  stopifnot(!anyNA(prev_modeled_dt$assignment),length(unique(prev_modeled_dt$assignment))==8L)
  prev_modeled_dt <- merge(prev_modeled_dt, profiles_age$kingdom, by="species")
  diagnostics <- as.data.frame(metric(kmlModels,c("Dunn","ASW","WMAE","WRSS","BIC")))
  list(profiles=prev_modeled_dt,diagnostics=diagnostics)
}
subsets <- cached("age_temporal_subsets.rds", cluster_profiles,
                  c(profiles=file.path(cache,"age_profiles_by_stage.rds")),
                  list(packageVersion("latrend"),packageVersion("kml"),packageVersion("clusterCrit"),packageVersion("clValid")))

prev_modeled_dt <- subsets$profiles
subset_labels <- c(G="Subset 1",H="Subset 2",E="Subset 3",C="Subset 4",
                   F="Subset 5",D="Subset 6",A="Subset 7",B="Subset 8")
prev_modeled_dt$assignment <- unname(subset_labels[as.character(prev_modeled_dt$assignment)])
stopifnot(!anyNA(prev_modeled_dt$assignment))

# 5H: t-SNE
stage_tsne <- function() {
  subset_dt <- subsets$profiles
  species_sub_dt <- subset_dt %>%
    distinct(species, assignment)
  subset_self_wide_dt <- subset_dt %>%
    select(c(species, rounded_DOL, self_rel_abund)) %>%
    pivot_wider(names_from = rounded_DOL,
                values_from = self_rel_abund,
                values_fill = 0)
  species_l <- subset_self_wide_dt$species

  subset_self_wide_dt <- subset_self_wide_dt %>% select(-species)
  subset_prcomp1 <- prcomp(subset_self_wide_dt)
  stopifnot(ncol(subset_self_wide_dt)==6L,subset_prcomp1$sdev[6] < 1e-10)
  set.seed(1234,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  emb_bac <- Rtsne::Rtsne(subset_prcomp1$x[,1:5], perplexity = 30)

  embb_bac <- as.data.frame(emb_bac$Y)

  setDT(embb_bac)

  embb_bac$species <- species_l

  subset_assign_tSNE_dt <- merge(embb_bac, species_sub_dt,
                                by = "species")
  stopifnot(nrow(subset_assign_tSNE_dt)==length(species_l),
            all(is.finite(emb_bac$Y)), !anyDuplicated(subset_assign_tSNE_dt$species))
  as.data.frame(subset_assign_tSNE_dt)
}
subset_assign_tSNE_dt <- cached("age_temporal_tsne.rds",stage_tsne,
    c(subsets=file.path(cache,"age_temporal_subsets.rds")),
    list(packageVersion("Rtsne"),packageVersion("tidyr"),packageVersion("data.table")))
subset_assign_tSNE_dt$assignment <- unname(subset_labels[as.character(subset_assign_tSNE_dt$assignment)])

# 5I: Host correlations
host_file <- file.path(cache,"inputs","votus_metadata_extended.tsv.zst")
host_summary <- function() {
  stopifnot(unname(tools::md5sum(host_file))=="6702355349e933fb605e62a8bbaa50a9")
  con <- zstdfile(host_file,"rt")
  on.exit(close(con))
  fields <- strsplit(readLines(con,n=1L),"\t")[[1]]
  cols <- c("uhgv_votu","host_lineage_gtdb_r207")
  stopifnot(all(cols %in% fields))
  ref <- read.delim(con, header=FALSE, col.names=fields, quote="", comment.char="",
                    colClasses=ifelse(fields %in% cols,"character","NULL"))
  stopifnot(!anyDuplicated(ref$uhgv_votu))
  labels <- names(fread(bacteria_file,sep=",",nrows=0L,check.names=FALSE))[-1]
  sp <- sub("^.*; s__", "", labels)
  gen <- sub(";.*$", "", sub("^.*; g__", "g__", labels))
  merge_dt <- as.data.frame(subsets$profiles)
  viral <- merge_dt$kingdom=="Virus"
  j <- match(sub("^UHGV:","",merge_dt$species[viral]),ref$uhgv_votu)
  stopifnot(!anyNA(j), all(merge_dt$species[!viral] %in% sp))
  lineage <- ref$host_lineage_gtdb_r207[j]
  merge_dt$host_genus <- gen[match(merge_dt$species,sp)]
  merge_dt$host_genus[viral] <- ifelse(grepl(";g__[^;]+",lineage),
                                          sub(";.*$","",sub("^.*;g__","g__",lineage)),NA_character_)
  annotated <- n_distinct(merge_dt$species[viral & !is.na(merge_dt$host_genus)])
  merge_dt$king_host_species <- str_c(merge_dt$kingdom, "@",
                                      merge_dt$host_genus, "@",
                                      merge_dt$species)
  wide_host_dt <- merge_dt %>%
    filter(host_genus != "NA") %>%
    subset( select = c("king_host_species", "rounded_DOL", "self_rel_abund")) %>%
    distinct() %>%
    pivot_wider(names_from = king_host_species,
                values_from = self_rel_abund,
                values_fill = 0) %>%
    select(-rounded_DOL)

  data_cor <- cor(wide_host_dt[ , !grepl("Virus", colnames(wide_host_dt))],
                  wide_host_dt[ , grepl("Virus", colnames(wide_host_dt))])
  data_cor <- as.data.frame(data_cor)

  data_cor <- setDT(data_cor, keep.rownames = "Bacteria")

  cor_long <- data_cor %>%
    pivot_longer(!Bacteria, names_to = "Virus", values_to = "correlation")

  cor_long <- setDT(cor_long)

  cor_long <- cor_long[,
                       c("Bacteria_kingdom", "Bacteria_genus", "Bacteria_species")
                       := tstrsplit(Bacteria, "@", fixed=TRUE)
                       ]

  cor_long <- cor_long[,
                       c("Virus_kingdom", "Virus_host_genus", "Virus_species")
                       := tstrsplit(Virus, "@", fixed=TRUE)
                       ] %>%
    select(c(correlation, Virus_species, Virus_host_genus, Bacteria_species, Bacteria_genus))

  host_match_corr_dt <- cor_long %>%
    filter(Virus_host_genus == Bacteria_genus)
  stopifnot(nrow(host_match_corr_dt)>0, all(is.finite(host_match_corr_dt$correlation)))
  list(annotated=annotated, matched=as.data.frame(host_match_corr_dt))
}
host_results <- cached("age_host_summary.rds",host_summary,
                       c(uhgv=host_file, bacteria=bacteria_file, subsets=file.path(cache,"age_temporal_subsets.rds")),
                       list(packageVersion("tidyr"),packageVersion("data.table"),packageVersion("stringr")))
host_match_corr_dt <- host_results$matched

subset_colours <- setNames(c(unname(agecolors["Neonate"]), unname(agecolors["Infant"]),
    "#709FCB", unname(agecolors[c("Child","Adolescent","Adult")]), "#63CDB1",
    unname(agecolors["Elderly"])), paste("Subset",1:8))
host_names <- sort(unique(host_match_corr_dt$Virus_host_genus),method="radix")
host_colours <- setNames(colorRampPalette(unname(agecolors))(length(host_names)),host_names)

best_host <- host_match_corr_dt %>%
  group_by(Virus_species) %>%
  filter(correlation == max(correlation)) %>%
  ungroup()

# Tables S24-S30
genus_sources <- function(fit,x,domain,panel,heat_panel) {
  ref_age <- REFERENCE_AGE[[domain]]
  n <- table(x$metadata$age_category)
  pairs <- as.data.table(fit$unique)
  pairs[, `:=`(domain=domain,figure=panel,n_age1=as.integer(n[age1]),n_age2=as.integer(n[age2]))]
  pairs <- pairs[,.(figure,domain,taxon,age1,age2,n_age1,n_age2,n_specimens,
                      estimate_age2_minus_age1=estimate,std_error,df,statistic,p,q=padj,significant,singular)]
  pairs <- pairs[order(match(age1,levels_age),match(age2,levels_age),taxon)]
  overall <- colMeans(x$abundance)
  ids <- names(sort(overall,decreasing=TRUE))
  abundance <- rbindlist(lapply(levels_age,function(a){
    mat <- x$abundance[x$metadata$age_category==a,ids,drop=FALSE]
    pv <- fit$directional[fit$directional$age1==ref_age & fit$directional$age2==a,]
    data.table(figure=heat_panel,domain=domain,taxon=ids,display_order=seq_along(ids),age=a,
               n_age=nrow(mat),mean_relative_abundance=colMeans(mat),n_specimens=nrow(x$abundance),
               overall_mean_relative_abundance=unname(overall[ids]),
               reference=ref_age,q_vs_reference=pv$padj[match(ids,pv$taxon)])
  }))
  stopifnot(all(is.na(abundance$q_vs_reference)==(abundance$age==ref_age)))
  list(pairs=pairs, abundance=abundance[order(display_order,match(age,levels_age))])
}

source_tables <- function() {
  v <- genus_sources(virus_fit,virus,"Virus","5C","5E")
  b <- genus_sources(bacteria_fit,bacteria,"Bacteria","5D","S26")
  curves <- as.data.table(prev_modeled_dt)[,.(figure=ifelse(kingdom=="Virus","5F","5G"),
    domain=kingdom,subset=assignment,taxon=species,age=levels_age[rounded_DOL],
    n_specimens=unname(profiles_age$n_by_age[rounded_DOL]),mean_relative_abundance=avg_rel_abund,
    share_across_stages=self_rel_abund)]
  curves <- curves[order(figure,subset,taxon,match(age,levels_age))]
  means <- curves[,.(n_taxa=uniqueN(taxon),n_specimens=first(n_specimens),
                     mean_stage_share=mean(share_across_stages)),by=.(figure,domain,subset,age)]
  coords <- as.data.table(subset_assign_tSNE_dt)[,.(figure="5H",
    domain=profiles_age$kingdom$kingdom[match(species,profiles_age$kingdom$species)],
    taxon=species,subset=assignment,tSNE1=V1,tSNE2=V2)]
  counts <- table(host_match_corr_dt$Virus_species)
  dots <- as.data.table(best_host)[,.(figure="5I",vOTU=Virus_species,
    putative_host_genus=sub("^g__","",Virus_host_genus),
    n_species_compared=as.integer(counts[Virus_species]),n_stages=length(levels_age),
    max_pearson_r=correlation)]
  dots <- dots[order(putative_host_genus,vOTU)]
  stopifnot(nrow(bubbles)==30L,nrow(curves)==nrow(coords)*6L,nrow(means)==96L,
            !anyDuplicated(coords$taxon),!anyNA(means),!anyNA(coords),!anyNA(dots),
            length(unique(dots$vOTU))==length(counts))
  list(bubbles,rbind(v$pairs,b$pairs),rbind(v$abundance,b$abundance),curves,
       means,coords[order(subset,domain,taxon)],dots)
}
write_sources <- function() {
  tables <- source_tables()
  for (i in seq_along(tables)) {
    tables[[i]] <- setnames(copy(tables[[i]]), "n_specimens", "n_samples", skip_absent=TRUE)
    tmp <- tempfile(fileext=".tsv")
    fwrite(tables[[i]],tmp,sep="\t",na="NA",quote=FALSE)
    check <- fread(tmp,sep="\t",na.strings="NA",check.names=FALSE)
    stopifnot(identical(dim(check),dim(tables[[i]])),identical(names(check),names(tables[[i]])))
    publish(tmp,file.path(output,sprintf("Supplementary_Table_%d.tsv",23L+i)))
  }
}

# S27: Cluster metrics
subset_metrics <- function() {
  prev_ab_meta_dt <- profiles_age$values
  set.seed(1234,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  old <- options(latrend.id="species", latrend.time="rounded_DOL")
  on.exit(options(old))
  kmlMethod <- lcMethodKML(response = "self_rel_abund",
                         nClusters = 12,
                         nbRedrawing = 1)
  kmlMethods <- lcMethods(kmlMethod, nClusters = 1:12)
  kmlModels <- latrendBatch(kmlMethods,
                          data = prev_ab_meta_dt,
                          verbose = FALSE)
  kmlModelp <- subset(kmlModels, nClusters == 8, drop = TRUE)
  membership <- predictAssignments(kmlModelp, newdata = prev_ab_meta_dt)
  stopifnot(identical(as.character(membership), as.character(subsets$profiles$assignment[
    match(prev_ab_meta_dt$species,subsets$profiles$species)])))
  met_plot <- plotMetric(kmlModels, c("Dunn", "ASW", "WMAE", "WRSS",
                          "BIC", "estimationTime")) +
    geom_vline(xintercept = 8,
               color = "grey20",
               alpha = 0.6)

  metrics <- as.data.frame(met_plot$data[, c("nClusters","Metric","Value")])
  stopifnot(nrow(metrics)==72L, !anyDuplicated(metrics[c("nClusters","Metric")]))
  for (m in names(subsets$diagnostics)) {
    values <- metrics[metrics$Metric==m,]
    stopifnot(isTRUE(all.equal(values$Value[order(values$nClusters)],subsets$diagnostics[[m]], tolerance=1e-10)))
  }
  seconds <- metrics$Value[metrics$Metric=="estimationTime"]
  stopifnot(length(seconds)==12L,all(is.finite(seconds)),all(seconds>=0))
  grDevices::pdf(NULL, width=7, height=5)
  on.exit(grDevices::dev.off(), add=TRUE)
  list(metrics=metrics, plot=ggplotGrob(met_plot))
}
metric_series <- cached("age_subset_metrics.rds",subset_metrics,
    c(profiles=file.path(cache,"age_profiles_by_stage.rds"),subsets=file.path(cache,"age_temporal_subsets.rds")),
    list(packageVersion("latrend"),packageVersion("kml"),packageVersion("clusterCrit"),
         packageVersion("clValid"),packageVersion("ggplot2"),packageVersion("data.table")))

# S28: Host comparisons
host_comparison <- function() {
  labels <- names(fread(bacteria_file,sep=",",nrows=0L,check.names=FALSE))[-1]
  sp <- sub("^.*; s__", "", labels)
  gen <- sub(";.*$", "", sub("^.*; g__", "g__", labels))
  annotations <- distinct(host_results$matched, Virus_species, Virus_host_genus)
  stopifnot(!anyDuplicated(annotations$Virus_species),!anyDuplicated(sp))
  merge_dt <- subsets$profiles %>%
    filter(kingdom=="Bacteria" | species %in% annotations$Virus_species) %>%
    mutate(comp_genus=ifelse(kingdom=="Bacteria",gen[match(species,sp)],
                             annotations$Virus_host_genus[match(species,annotations$Virus_species)]))
  stopifnot(!anyNA(merge_dt$comp_genus))
  merge_dt$king_host_species <- str_c(merge_dt$kingdom, "@",
                                      merge_dt$comp_genus, "@",
                                      merge_dt$species)
  wide_host_dt <- merge_dt %>%
    filter(comp_genus != "NA") %>%
    subset( select = c("king_host_species", "rounded_DOL", "self_rel_abund")) %>%
    distinct() %>%
    pivot_wider(names_from = king_host_species,
                values_from = self_rel_abund,
                values_fill = 0) %>%
    select(-rounded_DOL)

  data_cor <- cor(wide_host_dt[ , !grepl("Virus", colnames(wide_host_dt))],
                  wide_host_dt[ , grepl("Virus", colnames(wide_host_dt))])
  data_cor <- as.data.frame(data_cor)

  data_cor <- setDT(data_cor, keep.rownames = "Bacteria")

  cor_long <- data_cor %>%
    pivot_longer(!Bacteria, names_to = "Virus", values_to = "correlation")

  cor_long <- setDT(cor_long)

  cor_long <- cor_long[,
                       c("Bacteria_kingdom", "Bacteria_genus", "Bacteria_species")
                       := tstrsplit(Bacteria, "@", fixed=TRUE)
                       ]

  cor_long <- cor_long[,
                       c("Virus_kingdom", "Virus_host_genus", "Virus_species")
                       := tstrsplit(Virus, "@", fixed=TRUE)
                       ] %>%
    select(c(correlation, Virus_species, Virus_host_genus, Bacteria_species, Bacteria_genus))

  host_match_corr_dt <- cor_long %>%
    filter(Virus_host_genus == Bacteria_genus)
  stopifnot(identical(as.data.frame(host_match_corr_dt),host_results$matched),
            all(is.finite(cor_long$correlation)))
  n_bacteria <- n_distinct(cor_long$Bacteria_species)
  stopifnot(nrow(cor_long)==n_bacteria*nrow(annotations))

  eligible <- cor_long %>%
    filter(Virus_host_genus != "Not Found") %>%
    mutate(predicted = case_when(
      Virus_host_genus == Bacteria_genus ~ "predicted_genus",
      TRUE ~ "not predicted"
    ),
    Virus_host_genus = gsub("g__", "", Virus_host_genus)
    ) %>%
    group_by(Virus_species) %>%
    filter(any(predicted == "predicted_genus")) %>%
    ungroup()
  avg_dt <- eligible %>%
    group_by(Virus_species, Virus_host_genus, predicted) %>%
    summarize(avg_cor = mean(correlation), .groups="drop")

  rank_sp_dt <- eligible %>%
    arrange(desc(correlation)) %>%
    group_by(Virus_species) %>%
    mutate(rank = row_number())
  top10 <- round(0.10*n_bacteria)
  rank_dt <- rank_sp_dt %>%
    filter(predicted == "predicted_genus") %>%
    slice_min(rank) %>%
    ungroup() %>%
    group_by(Virus_host_genus) %>%
    arrange(rank) %>%
    mutate(orderr = row_number(),
           `best rank` = case_when(rank == 1 ~ "best",
                           rank <= top10 ~ "top 10%",
                           TRUE ~ "other")) %>%
    arrange(desc(orderr)) %>%
    ungroup()
  stopifnot(nrow(avg_dt)==2L*nrow(annotations),nrow(rank_dt)==nrow(annotations),
            !anyDuplicated(rank_dt$Virus_species),all(rank_dt$rank %in% seq_len(n_bacteria)))
  list(averages=as.data.frame(avg_dt), ranks=as.data.frame(rank_dt[c("Virus_species","Virus_host_genus",
       "orderr","rank","best rank")]), n_bacteria=n_bacteria, top10=top10)
}
host_comparisons <- cached("age_host_comparisons.rds",host_comparison,
    c(hosts=file.path(cache,"age_host_summary.rds"),subsets=file.path(cache,"age_temporal_subsets.rds"),
      bacteria=bacteria_file),
    list(packageVersion("tidyr"),packageVersion("data.table"),packageVersion("stringr")))

plot_host_comparisons <- function() {
  big_corp <- host_comparisons$averages %>%
    ggplot(
      aes(x = predicted, y = avg_cor, fill = predicted)
    ) +
    geom_boxplot(outlier.shape = NA, linewidth=0.24) +
    geom_jitter(shape = 21, height = 0, width = 0, size=0.51, stroke=0.16) +
    ggpubr::stat_compare_means(label = "p.signif", label.y.npc = 0.97, size = 2.25) +
    scale_y_continuous(breaks=c(-1,0,1), expand=expansion(mult=c(.08,.47))) +
    scale_fill_manual(values = c("#E54E21", "#6C8645"),
                      name=NULL,labels=c("Other genera","Predicted host genus")) +
    facet_wrap(~Virus_host_genus,ncol=9) +
    theme_bw() +
    labs(x = "",
         y = "Average correlation between vOTU and bacterial genera") +
    theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),axis.title.x=element_blank())
  best_corr_rankp <- host_comparisons$ranks %>%
    ggplot(aes(x = orderr, y = rank, color = forcats::fct_reorder(`best rank`, rank))) +
    geom_point(size=.53,stroke=0) +
    scale_color_brewer(palette = "Dark2",
                       name="Best rank in predicted host genus",
                       labels=c("Rank 1",sprintf("Ranks 2-%d",host_comparisons$top10),
                                sprintf("Ranks %d-%d",host_comparisons$top10+1,host_comparisons$n_bacteria))) +
    scale_y_continuous(breaks=c(0,100,200),expand=expansion(mult=.07)) +
    facet_wrap(~Virus_host_genus,ncol=9) +
    theme_bw() +
    labs(x = "vOTUs",
         y = sprintf("rank (out of %d)",host_comparisons$n_bacteria))
  strips <- theme(strip.text.x=element_text(size=7,margin=margin(1.15,0,1.15,0)),
                  panel.spacing=unit(3,"pt"),panel.border=element_rect(linewidth=.28),
                  strip.background=element_rect(fill="grey92",linewidth=.28),
                  panel.grid.minor=element_blank(),panel.grid.major=element_line(linewidth=.18),
                  axis.title=element_text(size=10),axis.text=element_text(size=7),
                  axis.ticks.length=unit(1.7,"pt"),axis.ticks=element_line(linewidth=.23),
                  legend.position="inside",legend.position.inside=c(.724,.049),
                  legend.direction="horizontal",legend.key.size=unit(10,"pt"),
                  legend.title=element_text(size=9),legend.text=element_text(size=9),
                  legend.background=element_blank(),legend.margin=margin(0,0,0,0),
                  plot.margin=margin(6,3,5,3))
  cowplot::plot_grid(big_corp + strips, best_corr_rankp + strips +
                       guides(colour=guide_legend(override.aes=list(size=2))),
                     ncol=1,labels=c("A","B"),label_size=13, rel_heights=c(1,1.05))
}

# Supplementary figures
format_supplements <- function(pages) {
  files <- sprintf("Supplementary_Figure_%d.pdf",c(25L,26L,27L,28L))
  ranks <- host_comparisons$ranks
  counts <- table(factor(ranks[["best rank"]],levels=c("best","top 10%","other")))
  stopifnot(all(files %in% names(pages)), all(shannon$alphadata$n==1000L),
            shannon$sample_size==1000L, REFERENCE_AGE[["Bacteria"]]=="Elderly",
            sum(counts)==nrow(ranks), length(levels_age)==6L)
  python <- Sys.getenv("FIGURE5_PYTHON",unname(Sys.which("python")))
  if (!nzchar(python)) stop("Set FIGURE5_PYTHON to Python with PyMuPDF and ReportLab.")
  tmp <- tempfile("fig5-layout-")
  stopifnot(dir.create(tmp))
  script <- file.path(tmp,"captions.py")
  code <- r"-----(from io import BytesIO
from pathlib import Path
import os, sys
import fitz
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

target = Path(sys.argv[1])
genera, n, n_species, first, high, other, cutoff = map(int, sys.argv[2:9])
sources = sys.argv[9:]
assert n == first + high + other and len(sources) == 4
legends = {
    25: ("Subsampling diversity estimates by age group",
         "The x-axis indicates Shannon diversity, and the y-axis lists the six age groups. Each point "
         "indicates the mean alpha diversity calculated over 1,000 iterations of 1,000 samples per age "
         "group. The error bars indicate the 95% confidence interval for the mean across iterations, "
         "calculated using R’s t.test function. The means are also reported in Table S22."),
    26: ("Differential abundance of bacterial genera across age groups",
         "The red-white heatmap illustrates log10(q) values for each of the five other age groups "
         f"compared with the elderly group. The y-axis lists all {genera} bacterial genera, the x-axis "
         "indicates the comparison groups by color, and each cell represents the strength of the "
         "differential abundance result for that genus. The blue-green heatmap illustrates mean relative "
         "abundance (log 10) of each genus in each of the six age groups, as indicated by the x-axis. The "
         "bar chart illustrates the mean relative abundance of each genus across all age groups."),
    27: ("Cluster metrics for age-associated abundance subsets",
         "Six cluster metrics are plotted from 1 to 12 clusters: Dunn, Average Silhouette Width (ASW), WMAE, "
         "WRSS, Bayesian Information Criterion (BIC), and Estimation Time. A vertical grey line is drawn at "
         "clusters = 8 to show the chosen cluster number."),
    28: ("Virus-host correlation analysis",
         f"(A) Prevalent vOTUs (n = {n:,}) faceted by putative bacterial host genus are plotted by mean "
         "Pearson correlation across six age groups with bacterial species within the predicted genus versus "
         "all other bacterial species. The boxplot centre line is the median, the lower and upper hinges "
         "correspond to the first and third quartiles, and whiskers extend to the most extreme values within "
         "1.5× the IQR from each hinge. Two-sided Wilcoxon rank-sum test. (B) For each vOTU, the highest "
         f"correlation rank within the predicted host genus is plotted among {n_species} bacterial species. "
         f"For {first:,}/{n:,} vOTUs ({100*first/n:.1f}%), a bacterial species from the predicted host genus "
         f"had the best (rank #1) correlation. In a further {high:,}/{n:,} instances ({100*high/n:.1f}%), the "
         f"best host match ranked 2–{cutoff}, within the top 10% of all correlations. The remaining vOTUs "
         f"({other:,}/{n:,}, {100*other/n:.1f}%) did not have any putative hosts in the top 10% of "
         "correlations.")
}

width, height = 595.3, 841.9
left, top, margin = 25, 52, 72.024
for family, file in (("TNR", "times.ttf"), ("TNRbold", "timesbd.ttf")):
    pdfmetrics.registerFont(TTFont(family, str(Path(os.environ["WINDIR"]) / "Fonts" / file)))

def lines(body):
    for paragraph in body.splitlines():
        line = ""
        for word in paragraph.split():
            trial = (line + " " + word).strip()
            if pdfmetrics.stringWidth(trial, "TNR", 10) > width - 2*margin:
                yield line
                line = word
            else:
                line = trial
        yield line

for (number, (heading, body)), source in zip(legends.items(), sources):
    title = f"Figure S{number}. {heading}"
    with fitz.open(source) as art, fitz.open() as doc:
        assert len(art) == 1 and not art[0].get_images()
        page = doc.new_page(width=width, height=height)
        size = art[0].rect
        bottom = top + (width - 2*left)*size.height/size.width
        page.show_pdf_page(fitz.Rect(left, top, width-left, bottom), art, 0)
        buf = BytesIO()
        sheet = canvas.Canvas(buf, pagesize=(width,height), invariant=1)
        sheet.setFillColorRGB(0,0,0)
        y = height - bottom - 24
        sheet.setFont("TNRbold",10)
        sheet.drawString(margin, y, title)
        y -= 28
        sheet.setFont("TNR",10)
        for line in lines(body):
            if y < 30:
                raise ValueError(f"Caption exceeds page S{number}")
            sheet.drawString(margin, y, line)
            y -= 12
        sheet.save()
        with fitz.open(stream=buf.getvalue(),filetype="pdf") as caption:
            page.show_pdf_page(page.rect, caption, 0)
        doc.set_metadata({"title":title})
        dest = target / f"Supplementary_Figure_{number}.pdf"
        doc.save(dest, garbage=4, deflate=True, no_new_id=True)
    with fitz.open(dest) as result:
        p = result[0]
        printed = p.get_text(clip=fitz.Rect(0,bottom+5,width,height))
        assert len(result)==1 and not p.get_images()
        assert " ".join(printed.split())==" ".join((title+" "+body).split()), title
        assert p.get_text().count(f"Figure S{number}. ")==1)-----"
  writeLines(enc2utf8(code),script,useBytes=TRUE)
  args <- c(script,tmp,ncol(bacteria$z),nrow(ranks),host_comparisons$n_bacteria,
            as.integer(counts),host_comparisons$top10,unname(pages[files]))
  status <- system2(python,c("-B",vapply(args,shQuote,character(1))))
  if (status != 0L) stop("Figure 5 supplement layout failed.")
  pages[files] <- file.path(tmp,files)
  pages
}

# Table S31
top_bacteria <- function() {
  subset_dt <- prev_modeled_dt
  bac_sp_dt <- subset_dt %>%
    filter(kingdom == "Bacteria") %>%
    distinct(species, assignment)

  bac <- fread(bacteria_file,sep=",",colClasses=c(sample_key="character"),
               check.names=FALSE,showProgress=FALSE)
  i <- match(data$sample,bac$sample_key)
  stopifnot(!anyDuplicated(bac$sample_key), !anyNA(i), !anyDuplicated(i))
  bac <- as.matrix(bac[i,-1,with=FALSE])
  colnames(bac) <- sub("^.*; s__", "", colnames(bac))
  stopifnot(!anyDuplicated(colnames(bac)),all(bac_sp_dt$species %in% colnames(bac)),
            all(is.finite(bac)), all(bac>=0), all(bac<=1))
  hits <- which(bac>0,arr.ind=TRUE,useNames=FALSE)
  long_dt <- data.frame(species=colnames(bac)[hits[,2]],rel_abundance=bac[hits])
  only_bac_subs_dt <- merge(long_dt, bac_sp_dt, by = "species")

  bac_sub_sum_dt <- only_bac_subs_dt %>%
    group_by(species, assignment) %>%
    summarize(detections = n(),
              avg_rel_abundance = mean(rel_abundance), .groups="drop") %>%
    arrange(desc(detections))
  totals <- subset_dt %>% filter(kingdom=="Bacteria") %>% group_by(species) %>%
    summarize(abundance=sum(avg_rel_abund*profiles_age$n_by_age[rounded_DOL]), .groups="drop")
  stopifnot(nrow(bac_sub_sum_dt)==nrow(bac_sp_dt),all(bac_sub_sum_dt$detections>=100),
            isTRUE(all.equal(bac_sub_sum_dt$detections*bac_sub_sum_dt$avg_rel_abundance,
                   totals$abundance[match(bac_sub_sum_dt$species,totals$species)], tolerance=1e-10)))

  sup_tab_dt <- bac_sub_sum_dt %>%
    group_by(assignment) %>%
    top_n(5, (detections*avg_rel_abundance)) %>%
    arrange(assignment)
  list(all=as.data.frame(bac_sub_sum_dt), top=as.data.frame(sup_tab_dt))
}
bacteria_by_subset <- cached("age_bacteria_by_subset.rds", top_bacteria,
    c(bacteria=bacteria_file,ages=file.path(cache,"specimen_ages.rds"),
      profiles=file.path(cache,"age_profiles_by_stage.rds"),subsets=file.path(cache,"age_temporal_subsets.rds")),
    list(subset_labels,packageVersion("data.table")))

write_top_bacteria <- function() {
  sup_tab_dt <- bacteria_by_subset$top %>% group_by(assignment) %>%
    mutate(avg_rel_abundance = scales::label_percent()(avg_rel_abundance)) %>% ungroup()
  # Table S31 displays the group-wise rounded percentages with two decimal places.
  percent <- as.numeric(sub("%", "", sup_tab_dt$avg_rel_abundance, fixed=TRUE))
  sup_tab_dt$avg_rel_abundance <- sprintf("%.2f%%", percent)
  names(sup_tab_dt) <- c("Bacterial species","Temporal Assignment","Detections","Avg. Relative Abundance")
  tmp <- tempfile(fileext=".tsv")
  write.table(sup_tab_dt, file=tmp, sep="\t", row.names=FALSE, quote=FALSE)
  check <- fread(tmp,sep="\t",check.names=FALSE)
  stopifnot(nrow(check)==nrow(sup_tab_dt),identical(check[[1]],sup_tab_dt[[1]]),!anyNA(check))
  publish(tmp,file.path(output,"Supplementary_Table_31.tsv"))
}

# Figure assembly
draw_a4 <- function(virus_lines, virus_bars, bacteria_lines, bacteria_bars, subset_tsne_p, host_plot) {
  path <- tempfile(fileext=".pdf")
  grDevices::pdf(path, width=595/72, height=842/72, useDingbats=FALSE, timestamp=FALSE)
  on.exit(grDevices::dev.off())
  grid.newpage()
  place <- function(g,x,y,w,h) {
    pushViewport(viewport(x=unit(x,"bigpts"),y=unit(842-y,"bigpts"),just=c("left","top"),
                          width=unit(w,"bigpts"),height=unit(h,"bigpts")))
    grid.draw(g)
    popViewport()
  }
  tag <- function(label,x,y) {
    grid.text(label,x=unit(x,"bigpts"),y=unit(842-y,"bigpts"),just=c("left","top"),
              gp=gpar(fontface="bold",fontsize=13))
  }
  strip <- function(x,y,width) {
    for(i in seq_along(levels_age))
      grid.rect(x=unit(x+(i-.5)*width/6,"bigpts"),y=unit(842-y,"bigpts")-unit(.9,"mm"),
                width=unit(width/6,"bigpts"),height=unit(1.8,"mm"),
                gp=gpar(fill=agecolors[i],col=NA))
    grid.rect(x=unit(x+width/2,"bigpts"),y=unit(842-y,"bigpts")-unit(.9,"mm"),
              width=unit(width,"bigpts"),height=unit(1.8,"mm"),gp=gpar(fill=NA,col="black",lwd=.5))
  }
  place(patchworkGrob(toprow), 4, 18, 279, 134)
  tag("A",6,6); tag("B",180,6)
  e <- age_heatmap(virus_fit,virus,TRUE)
  bottom <- 490
  foot <- convertHeight(e$bottom, "bigpts", valueOnly=TRUE)
  place(e$body,281,36,311,bottom-36+foot)
  place(e$p,299,5,122,34)
  place(e$abundance,423,5,168,34)
  tag("E",286,6)
  place(age_bubble("Virus"),21,163,254,154)
  strip(21,317,254)
  tag("C",6,162)
  place(age_bubble("Bacteria"),21,336,254,bottom-336)
  strip(21,bottom,254)
  tag("D",6,335)
  small <- theme(text=element_text(size=9),axis.title=element_text(size=10),
    axis.text=element_text(size=8),axis.ticks.length=unit(1.4,"bigpts"),
    axis.title.x=element_text(margin=margin(t=2)),axis.title.y=element_text(margin=margin(r=2)),
    panel.grid.minor=element_blank(),panel.grid.major=element_line(linewidth=.18),
    axis.ticks=element_line(linewidth=.2),panel.border=element_rect(linewidth=.26),
    plot.margin=margin(0,2,0,2))
  small_lines <- function(p) {
    p$layers[[1]]$aes_params$linewidth <- .20
    p$layers[[2]]$aes_params$linewidth <- .70
    p + labs(y=NULL) + small + scale_y_continuous(breaks=c(0,.5,1),labels=c("0","0.5","1")) +
      theme(axis.text.y=element_text(margin=margin(r=1.5)), strip.text=element_text(size=8,margin=margin(1.5,0,1.5,0)),
            panel.spacing=unit(2.4,"bigpts"),strip.background=element_rect(linewidth=.25),
            axis.text.x=element_text(size=7,angle=90,hjust=1,vjust=.5))
  }
  small_bars <- function(p) {
    p$layers[[1]]$aes_params$linewidth <- .24
    p + labs(y=NULL) + small + theme(axis.text.x=element_text(size=7))
  }
  fg <- function(lines,bars,x) {
    place(ggplotGrob(small_lines(lines)),x,535,166,128)
    place(ggplotGrob(small_bars(bars)),x+166,535,60,128)
  }
  fg(virus_lines,virus_bars,4)
  fg(bacteria_lines,bacteria_bars,229)
  tag("F",6,520); tag("G",231,520)
  heading <- function(t, x, y, size=10) {
    grid.text(t,x=unit(x,"bigpts"),y=unit(842-y,"bigpts"),just=c("left","top"),gp=gpar(fontsize=size))
  }
  heading("Relative vOTU abundance",19,522)
  heading("Relative bacterial species abundance",245,522,9)
  heading("vOTUs",190,522)
  heading("Species",411,522)
  h <- subset_tsne_p + small + labs(colour="Subset") +
    guides(colour=guide_legend(nrow=2,byrow=TRUE,override.aes=list(size=1.5+.15*.stroke/(2*.pt),alpha=1))) +
    theme(legend.position="bottom",legend.text=element_text(size=8),
          legend.key.size=unit(7,"bigpts"),legend.margin=margin(0,0,0,0),
          legend.key.spacing.x=unit(1,"bigpts"),legend.box.spacing=unit(3,"bigpts"))
  host_plot$layers[[1]]$aes_params$linewidth <- .22
  host_plot$layers[[2]]$aes_params$linewidth <- .27
  host_plot$layers[[3]]$aes_params$size <- .72
  ip <- host_plot + labs(y="Best host\ncorrelation") + small + theme(axis.text.x=element_text(size=8,angle=90,hjust=1,vjust=.5))
  set.seed(1234,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  place(ggplotGrob(h),455,535,136,128)
  place(ggplotGrob(ip),4,675,587,164)
  tag("H",457,520); tag("I",6,666)
  path
}

# Export
render_figure5 <- function() {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  left <- age_heatmap(bacteria_fit, bacteria, FALSE, 1L)
  right <- age_heatmap(bacteria_fit, bacteria, FALSE, 2L)
  age_key <- ggplot(data.frame(age=levels_age),aes(x=factor(age,levels=levels_age),y=1,fill=age)) +
    geom_label(aes(label=age), size=3.6, label.padding=unit(0.1,"lines")) +
    age_scale + theme_void() + theme(legend.position="none")
  supp26 <- plot_spacer() +
    inset_element(age_key,0.08,0.959,0.92,0.997,align_to="full",clip=FALSE) +
    inset_element(left,0.005,0.002,0.494,0.890,align_to="full",clip=FALSE) +
    inset_element(right,0.506,0.002,0.995,0.890,align_to="full",clip=FALSE)

  subset_av_dt <- prev_modeled_dt %>%
    group_by(assignment) %>%
    filter(n_distinct(species) > 10) %>%
    ungroup() %>%
    group_by(assignment, rounded_DOL, kingdom) %>%
    summarize(sub_avg_rel_abund = mean(self_rel_abund), .groups="drop")
  coul <- subset_colours
  stage_axis <- scale_x_continuous(breaks=seq_along(levels_age),labels=levels_age,expand=expansion(add=.32))
  virus_lines <- prev_modeled_dt %>%
    filter(kingdom == "Virus") %>%
    ggplot(aes(x = rounded_DOL, y = self_rel_abund)) +
    geom_line(aes(group = species), color= "grey30", alpha = 0.2) +
    geom_line(data = subset_av_dt %>% filter(kingdom == "Virus"),
              aes(x = rounded_DOL, y = sub_avg_rel_abund, color = assignment),
              linewidth = 1.6) +
    scale_color_manual(values = coul) +
    facet_wrap(vars(assignment), nrow = 2) +
    coord_cartesian(ylim=c(0,1)) + stage_axis +
    labs(y="Relative vOTU\nabundance",x="Age group") +
    theme_bw() +
    theme(axis.text.x=element_text(angle=90, vjust=.5, hjust=1, size=8),legend.position="none")

  virus_bars <- prev_modeled_dt %>%
    filter(kingdom == "Virus") %>%
    group_by(assignment) %>%
    summarize(clust_size = n_distinct(species)) %>%
    ggplot(aes(x = assignment, y = clust_size, fill = assignment)) +
    geom_col(color = "grey20") +
    scale_fill_manual(values = coul) +
    labs(y = "vOTUs per subset") +
    theme_bw() +
    scale_x_discrete(labels=1:8) + labs(x="Subset") + theme(legend.position="none")

  bacteria_lines <- prev_modeled_dt %>%
    filter(kingdom == "Bacteria") %>%
    ggplot(aes(x = rounded_DOL, y = self_rel_abund)) +
    geom_line(aes(group = species), color= "grey30", alpha = 0.2) +
    geom_line(data = subset_av_dt %>% filter(kingdom == "Bacteria"),
              aes(x = rounded_DOL, y = sub_avg_rel_abund, color = assignment),
              linewidth = 1.6) +  scale_color_manual(values = coul) +
    facet_wrap(vars(assignment), nrow = 2) +
    coord_cartesian(ylim=c(0,1)) + stage_axis +
    labs(y="Relative bacterial\nspecies abundance",x="Age group") +
    theme_bw() +
    theme(axis.text.x=element_text(angle=90, vjust=.5, hjust=1, size=8),legend.position="none")

  bacteria_bars <- prev_modeled_dt %>%
    filter(kingdom == "Bacteria") %>%
    group_by(assignment) %>%
    summarize(clust_size = n_distinct(species)) %>%
    ggplot(aes(x = assignment, y = clust_size, fill = assignment)) +
    geom_col(color = "grey20") +
    scale_fill_manual(values = coul) +
    labs(y = "Species per subset") +
    theme_bw() +
    scale_x_discrete(labels=1:8) + labs(x="Subset") + theme(legend.position="none")

  subset_tsne_p <- subset_assign_tSNE_dt %>%
    ggplot(aes(x = V1, y = V2, colour = assignment)) +
    geom_point(alpha=0.85, shape=16, stroke=0, size=.64+.15*.stroke/(2*.pt)) +
    labs(x = "t-SNE 1",
         y = "t-SNE 2") +
    theme_bw() +
    scale_colour_manual(values = coul, labels=1:8)

  host_plot <- best_host %>%
    ggplot(aes(x = Virus_host_genus, y = correlation, color = Virus_host_genus)) +
    geom_boxplot(fill = "white", color = "grey50", outlier.shape = NA) +
    geom_hline(yintercept =0) +
    geom_jitter(width = 0.4, alpha = 0.7, stroke = 0) +
    scale_color_manual(values = host_colours) +
    theme_bw() +
    labs(x = "Putative host genus", y = "vOTU to predicted host, best correlation") +
    theme(axis.text.x = element_text(size=7, angle = 90, vjust = 0.5, hjust=1),
          legend.position = "none") +
    scale_x_discrete(labels = function(x) sub('g__', '', x))

  main <- draw_a4(virus_lines,virus_bars,bacteria_lines,bacteria_bars,subset_tsne_p,host_plot)

  check_page <- function(path,w,h,required) {
    page <- pdftools::pdf_pagesize(path)
    txt <- pdftools::pdf_data(path)[[1]]$text
    txt <- chartr("\u2212","-",txt)
    stopifnot(nrow(page)==1L,page$width==w,page$height==h,all(required %in% txt))
    path
  }
  supplement <- function(plot,width,height,required) {
    tmp <- tempfile(fileext=".pdf")
    ggsave(tmp, plot=plot, device="pdf", width=width, height=height, units="in",
           timestamp=FALSE, useDingbats=FALSE)
    check_page(tmp,round(width*72),round(height*72),required)
  }
  pages <- c(Figure5.pdf=check_page(main,595,842,c(LETTERS[1:9],levels_age,colnames(virus$z))),
             Supplementary_Figure_25.pdf=supplement(rareplot,9.6,4,c(levels_age,"Shannon","diversity")),
             Supplementary_Figure_26.pdf=supplement(supp26,10,708/72,c(levels_age,colnames(bacteria$z))),
             Supplementary_Figure_27.pdf=supplement(metric_series$plot,7,5,
               c("Dunn","ASW","WMAE","WRSS","BIC","estimationTime","nClusters")),
             Supplementary_Figure_28.pdf=supplement(plot_host_comparisons(),10,780/72,
               c("A","B","vOTUs",unique(host_comparisons$ranks$Virus_host_genus))))
  pages <- format_supplements(pages)
  write_sources()
  write_top_bacteria()
  for (name in names(pages)) publish(pages[[name]],file.path(output,name))
  session <- tempfile(fileext=".txt")
  writeLines(capture.output(sessionInfo()), session)
  publish(session, file.path(output,"sessionInfo.txt"))
  message("5A-B: ",nrow(data),"; 5C/E: ",nrow(virus$z),"; 5D/S26: ",nrow(bacteria$z),
          "; 5F-I: ",sum(profiles_age$n_by_age),". Output: ",output)
}
render_figure5()
