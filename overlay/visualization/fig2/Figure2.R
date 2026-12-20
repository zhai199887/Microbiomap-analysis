
library(data.table)
library(Matrix)
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)
library(ggridges)
library(ggnewscale)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(cartogram)
library(irlba)
library(digest)
library(svglite)

redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
root <- Sys.getenv("MICROBIOMAP_ROOT")
if (!nzchar(root)) {
  sources <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names=FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  files <- c(rev(sources), cli, "Figure2.R", "visualization/fig2/Figure2.R")
  scripts <- files[basename(files) == "Figure2.R" & file.exists(files)]
  if (!length(scripts)) stop("Run Figure2.R from the project directory.")
  root <- dirname(dirname(dirname(normalizePath(scripts[1], winslash="/"))))
}
output <- file.path(root, "visualization/fig2")
matrices <- file.path(root, "tables/matrices")
fig1 <- file.path(root, "visualization/fig1/rds")
cache <- file.path(output, "rds")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
output <- Sys.getenv("FIGURE2_OUTPUT",output)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
meta <- fread(file.path(matrices, "samples.csv"),
              select = c("sample_key", "country", "viral_matrix_row_index"),
              colClasses = c(sample_key = "character", country = "character"), na.strings = "")
profiles <- readRDS(file.path(fig1, "viral_profiles.rds"))$value
specimens <- readRDS(file.path(fig1, "specimen_diversity.rds"))$value
paired <- meta[!is.na(viral_matrix_row_index)][order(viral_matrix_row_index)]
stopifnot(inherits(profiles, "dgCMatrix"), !anyDuplicated(paired$sample_key),
          identical(rownames(profiles), paired$sample_key),
          identical(as.character(specimens$sample_key), paired$sample_key),
          all(specimens$richness == Matrix::rowSums(profiles > 0)),
          all(is.na(specimens$shannon) == (specimens$richness == 0)))

# Intermediate results are invalidated when inputs or analysis definitions change.
source(file.path(root, "pipeline/runtime/model_inputs.R"), local = TRUE)
signature <- model_input_keys(c(file.path(matrices, "samples.csv"),
  file.path(fig1, c("viral_profiles.rds", "specimen_diversity.rds"))))
original_cache_names <- function(hashes) {
  # Archived cache keys include the original absolute path labels.
  names(hashes) <- sub(paste0(root, "/"), "E:/Virus/", names(hashes), fixed=TRUE)
  hashes
}
cached <- function(filename, calculate, dependencies = NULL) {
  key <- digest(list(original_cache_names(signature), deparse(body(calculate)), dependencies))
  path <- file.path(cache, filename)
  if (file.exists(path)) {
    saved <- readRDS(path)
    if (identical(saved$key, key)) {
      message("Reading ", filename)
      return(saved$value)
    }
  }
  if (redraw_only) stop("Missing or incompatible saved result: ", path, ". Check the data release and software versions.")
  message("Computing ", filename)
  value <- calculate()
  tmp <- tempfile(tmpdir = cache)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(list(key = key, value = value), tmp)
  if (!file.copy(tmp, path, overwrite = TRUE)) stop("Cannot save ", path)
  value
}

regionlist <- c(
  'Europe and Northern America',
  'Australia/New Zealand',
  'Central and Southern Asia',
  'Eastern and South-Eastern Asia',
  'Oceania',
  'Northern Africa and Western Asia',
  'Latin America and the Caribbean',
  'Sub-Saharan Africa'
)

regioncolors <- setNames(c(
  "#cc79a7",
  "#009e74",
  "#56b3e9",
  "#0071b2",
  "#000000",
  "#e69d00",
  "#f0e442",
  "#d55e00"
), regionlist)
# Region colors.
region_scale <- scale_fill_manual(values=regioncolors, aesthetics=c('fill'))

# Country assignments from Abdill et al., Zenodo 13733483, regions.csv.
region_codes <- c(
  "Central and Southern Asia" = "AF BD BT IN IR KG KZ LK MV NP PK TJ TM UZ",
  "Sub-Saharan Africa" = "AO BF BI BJ BW CD CF CG CI CM CV DJ ER ET GA GH GM GN GQ GW KE KM LR LS MG ML MR MU MW MZ NA NE NG RW SC SH SL SN SO SS ST SZ TD TG TZ UG ZA ZM ZW",
  "Latin America and the Caribbean" = "AG AI AR AW BB BL BO BR BS BZ CL CO CR CU CW DM DO EC FK GD GF GP GS GT GY HN HT JM KN KY LC MF MS MX NI PA PE PR PY SR SV SX TC TT UY VC VE VG VI",
  "Eastern and South-Eastern Asia" = "BN CN HK ID IO JP KH KP KR LA MM MN MO MY PH SG TH TL TW VN",
  "Northern Africa and Western Asia" = "AE AM AZ BH CY DZ EG EH GE IL IQ JO KW LB LY MA OM PS QA SA SD SY TN TR YE",
  "Australia/New Zealand" = "AU NZ",
  "Europe and Northern America" = "AD AL AT AX BA BE BG BM BY CA CH CZ DE DK EE ES FI FO FR GB GG GL GR HR HU IE IM IS IT JE LI LT LU LV MC MD ME MK MT NL NO PL PM PT RO RS RU SE SI SK SM UA US VA",
  "Oceania" = "AS CK FJ FM GU HM KI MH MP NC NF NR NU PF PG PN PW SB TO UM VU WF WS",
  "unknown" = "unknown"
)
region_codes <- strsplit(region_codes, " ", fixed = TRUE)
regions <- data.frame(iso_a2 = unlist(region_codes, use.names = FALSE),
                      region = rep(names(region_codes), lengths(region_codes)))
region_lookup <- function(cc) regions$region[match(cc, regions$iso_a2)]

# A. Geographic regions and specimen-weighted cartogram.
paired[, region := region_lookup(country)]
stopifnot(!anyNA(paired$region))
world <- ne_countries(scale = "medium", type = "map_units", returnclass = "sf")
toplot <- world[world$iso_a2 != "AQ" & !is.na(world$iso_a2), ]
toplot$region <- region_lookup(toplot$iso_a2)
if ("iso_a2_eh" %in% names(toplot)) toplot$region <- coalesce(toplot$region, region_lookup(toplot$iso_a2_eh))

toplot$region[is.na(toplot$region) & toplot$subregion=='Caribbean'] <- 'Latin America and the Caribbean'
toplot$region[is.na(toplot$region) & toplot$subregion=='Eastern Africa'] <- 'Sub-Saharan Africa'
toplot$region[is.na(toplot$region) & toplot$subregion=='Northern Europe'] <- 'Europe and Northern America'
toplot$region[is.na(toplot$region) & toplot$subregion=='Polynesia'] <- 'Oceania'
toplot$region[is.na(toplot$region) & toplot$subregion=='South-Eastern Asia'] <- 'Eastern and South-Eastern Asia'
toplot$region[is.na(toplot$region) & toplot$subregion=='Western Asia'] <- 'Northern Africa and Western Asia'
toplot$region[is.na(toplot$region) & toplot$subregion=='Australia and New Zealand'] <- 'Australia/New Zealand'
toplot$region[is.na(toplot$region) & toplot$subregion=='Melanesia'] <- 'Oceania'
toplot$region[is.na(toplot$region) & toplot$subregion=='Western Europe'] <- 'Europe and Northern America'
toplot$region[is.na(toplot$region) & toplot$subregion=='Southern Europe'] <- 'Europe and Northern America'
toplot$region[is.na(toplot$region) & toplot$subregion=='Southern Asia'] <- 'Central and Southern Asia'

toplot$region <- factor(toplot$region,
                        levels=c(
                          'Europe and Northern America',
                          'Australia/New Zealand',
                          'Central and Southern Asia',
                          'Eastern and South-Eastern Asia',
                          'Oceania',
                          'Northern Africa and Western Asia',
                          'Latin America and the Caribbean',
                          'Sub-Saharan Africa'
                        ))
mapplot <- ggplot(data=toplot) +
  geom_sf(aes(fill=region), color=NA, linewidth=0.01) +
  coord_sf(crs = "+proj=eqearth +wktext") +
  labs(fill='Region membership') +
  region_scale +
  theme(
    legend.position='none',
    panel.background = element_rect(fill = "white"),
    panel.border = element_blank(),
    axis.text.x=element_blank(),
    axis.ticks.x=element_blank()
  )

mapplot <- mapplot + theme_void() + theme(legend.position = "none")
countrycounts <- paired[, .(samples = .N), by = country]
world$country <- as.character(world$iso_a2)
if ("iso_a2_eh" %in% names(world)) {
  missing_code <- !world$country %in% countrycounts$country
  world$country[missing_code] <- world$iso_a2_eh[missing_code]
}
map_units <- world[world$country %in% countrycounts$country, ] %>%
  select(country) %>% st_transform("+proj=eqearth +datum=WGS84 +units=m +no_defs") %>%
  st_make_valid() %>% group_by(country) %>% summarise(.groups = "drop") %>%
  left_join(as.data.frame(countrycounts), by = "country") %>%
  mutate(region = region_lookup(country))
stopifnot(nrow(map_units) > 0)
if (!setequal(map_units$country, countrycounts$country)) {
  warning("Countries without map geometry: ", paste(setdiff(countrycounts$country, map_units$country), collapse=", "))
}
carto <- cached("cartogram.rds", function() {
  cartogram_ncont(map_units, weight = "samples", k = 1, inplace = TRUE)
}, list(regions, packageVersion("cartogram"), packageVersion("rnaturalearthdata")))
cartoplot <- ggplot(carto) + geom_sf(aes(fill = region), colour = NA) +
  region_scale + theme_void() + theme(legend.position = "none")
map_panel <- mapplot / cartoplot

# B. Number of paired specimens per region.
levels_region <- c('Europe and Northern America', 'Eastern and South-Eastern Asia',
  'Sub-Saharan Africa', 'Central and Southern Asia', 'Australia/New Zealand',
  'Northern Africa and Western Asia', 'Latin America and the Caribbean')
data <- data.frame(sample = paired$sample_key, region = paired$region,
                   specnumber = specimens$richness, shannon = specimens$shannon)
data$region <- factor(data$region, levels = rev(c(levels_region, "Oceania")))
regional <- filter(data, region %in% levels_region) %>%
  mutate(region = factor(region, levels = rev(levels_region)))

rename_region <- function(data, oldname, newname) {
  data[data$printname==oldname,]$printname = newname
  return(data)
}

samplecounts <- data %>%
  filter(!region %in% c('Oceania','unknown'))

samplecounts <- table(samplecounts$region) %>%
  as.data.frame() %>%
  filter(!Var1 %in% c('Oceania','unknown')) %>%
  mutate(printname=as.character(Var1))

samplecounts$Var1 <- factor(samplecounts$Var1, levels=rev(c(
  'Europe and Northern America',
  'Eastern and South-Eastern Asia',
  'Sub-Saharan Africa',
  'Central and Southern Asia',
  'Australia/New Zealand',
  'Northern Africa and Western Asia',
  'Latin America and the Caribbean',
  'Oceania'
)))

# Shorten names for display
samplecounts <- samplecounts %>%
  rename_region('Europe and Northern America', 'Europe and N. America') %>%
  rename_region('Eastern and South-Eastern Asia', 'Eastern and SE Asia') %>%
  rename_region('Central and Southern Asia', 'Central and S. Asia') %>%
  rename_region('Northern Africa and Western Asia', 'N. Africa and W. Asia') %>%
  rename_region('Latin America and the Caribbean', 'Latin America/Caribbean')

samplecount_plot <- ggplot(samplecounts, aes(y=Var1, x=Freq, fill=Var1)) +
  geom_bar(stat="identity", alpha=0.5) +
  geom_text(
    aes(
      x=1000,
      y=Var1,
        label=printname
    ),
    hjust=0, size=4, color='black'
  ) +
  scale_x_continuous(
    breaks=c(0, 2e4, 5e4, 1e5),
    limits = c(0, max(101000, max(samplecounts$Freq) * 1.03)),
    expand=c(0,5000),
    labels = label_number(scale_cut = cut_short_scale())
  ) +
  region_scale +
  theme_bw() +
  labs(x='Samples',y='Region') +
  theme(
    legend.position = 'none',
    axis.text.y = element_blank(),
    axis.text.x = element_text(size=11),
    rect = element_rect(fill='transparent')
  )

# C. Shannon diversity and equal-size regional subsampling.
unrarefied <- filter(regional, specnumber > 0)
region_samples <- split(unrarefied$shannon, unrarefied$region)
stopifnot(all(lengths(region_samples) > 0), all(is.finite(unrarefied$shannon)))
sample_size <- min(1000L, lengths(region_samples))
message("Regional sample size: ", sample_size, "; repetitions: 1000")
if (!redraw_only) saveRDS(regional, file.path(cache, "specimen_regions.rds"))
alpha <- cached("regional_shannon_resampling.rds", function() {
  set.seed(1234)
  bind_rows(lapply(names(region_samples), function(reg) {
    values <- region_samples[[reg]]
    data.frame(region = reg, diversity = replicate(1000L,
      mean(values[sample.int(length(values), sample_size)])))
  }))
}, list(regions, sample_size, 1000L))
alpha$region <- factor(alpha$region, levels = rev(levels_region))
conf_interval <- function(data, side) {
  if (all(data == data[1])) return(data[1])
  result <- t.test(data)
  if (side == 'bottom') return(result$conf.int[1])
  return(result$conf.int[2])
}
alphadata <- alpha %>% group_by(region) %>% summarise(
  sd = sd(diversity), mean = mean(diversity), n = length(diversity),
  median = median(diversity), conf_bottom = conf_interval(diversity, 'bottom'),
  conf_top = conf_interval(diversity, 'top'), .groups = 'drop') %>%
  mutate(se = sd / sqrt(n))
if (!redraw_only) saveRDS(alphadata, file.path(cache, "alpha_summary.rds"))
write.table(alphadata, file.path(output, "Supplementary_Table_3.tsv"), sep = '\t', row.names = FALSE)
rareplot <- ggplot(alphadata, aes(x=mean, y=region, xmin=conf_bottom,
                                 xmax=conf_top, color=region)) +
  geom_point() + geom_errorbar() +
  scale_fill_manual(values=regioncolors, aesthetics=c('color')) +
  theme_bw() + labs(x='Shannon diversity', y='Region') +
  theme(legend.position='none')
ggsave(file.path(output, 'Supplementary_Figure_5.pdf'), plot=rareplot,
       device='pdf', height=4, width=9.6, units='in')

# Pairwise regional comparisons use the original Hochberg correction.
alpha_tests <- cached("regional_wilcoxon.rds", function() {
  pairwise.wilcox.test(unrarefied$shannon, unrarefied$region,
                       p.adjust.method = "hochberg", exact = FALSE)
}, regions)
write.table(alpha_tests$p.value, file.path(output, "Supplementary_Table_4.tsv"),
            sep = '\t', col.names = NA)

rawdiv <- ggplot(unrarefied, aes(x=shannon, y=region, fill=region)) +
  geom_violin(quantiles = 0.5, quantile.linetype = 1) +
  region_scale +
  geom_point(data=alphadata, mapping=aes(y=region, x=mean), size=2) +
  theme_bw() +
  theme(
    axis.title.y=element_blank(),
    axis.text.x = element_text(size=11),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = 'none',
    rect = element_rect(fill='transparent')
  ) +
  labs(x='Shannon diversity')

# D. Detected vOTUs per specimen, including zero detections.
depth <- ggplot(regional, aes(x=specnumber, y=region, fill=region)) +
  geom_violin(quantiles=0.5, quantile.linetype=1) +
  scale_x_continuous(trans=pseudo_log_trans(sigma=2, base=10),
                     breaks=c(0,5,20,50,200)) +
  labs(x='Detected vOTUs', y='') + region_scale + theme_bw() +
  theme(legend.position='none', strip.background=element_blank(),
        axis.text.x=element_text(size=11), axis.text.y=element_blank(),
        axis.ticks.y=element_blank(), strip.text.x=element_blank(),
        strip.text.y=element_blank(), rect=element_rect(fill='transparent'))

# E. Eight principal coordinates of the vOTU-level robust Aitchison distances.
# vegan 2.6-4 rCLR: center positive entries within each specimen, retain zeros.
# Centered truncated SVD is equivalent to classical PCoA of Euclidean rCLR distances.
nmds <- cached("nmds.rds", function() {
  x <- as(t(profiles[specimens$richness > 0, , drop = FALSE]), "dgCMatrix")
  x@x <- log(x@x)
  k <- diff(x@p)
  x@x <- x@x - rep(Matrix::colSums(x) / k, k)
  x <- as(t(drop0(x)), "dgCMatrix")
  center <- Matrix::colMeans(x)
  set.seed(45)
  fit <- irlba(x, nv=8, nu=8, center=center, tol=1e-7, maxit=2000)
  stopifnot(length(fit$d) == 8, all(is.finite(fit$d)), all(fit$d > 0))
  residual <- crossprod(x, fit$u) - outer(center, colSums(fit$u)) - sweep(fit$v, 2, fit$d, "*")
  stopifnot(max(sqrt(colSums(residual^2))/fit$d) < 1e-4)
  scores <- sweep(fit$u, 2, fit$d, '*')
  rownames(scores) <- rownames(x)
  colnames(scores) <- paste0('mds', 1:8)
  list(points=scores, eigen=fit$d^2,
       total_eigen=sum(x@x^2)-nrow(x)*sum(center^2))
}, list(packageVersion("irlba"), packageVersion("Matrix"), "vOTU-rclr-2.6-4"))
points <- data.frame(nmds$points, sample=rownames(nmds$points))
points.annotated <- left_join(points, data[, c('sample', 'region')], by='sample')
stopifnot(!anyNA(points.annotated$region), nrow(points.annotated) == nrow(points))
if (!redraw_only) saveRDS(points, file.path(cache, 'pcoa_points.rds'))
if (!redraw_only) saveRDS(points.annotated, file.path(cache, 'points.annotated.rds'))

# Relative contributions to the eight retained coordinates, as in Abdill et al.
scree <- data.frame(
  axis=seq_along(nmds$eigen),
  eigen=nmds$eigen,
  eigen.rel=nmds$eigen/sum(nmds$eigen)
)
scree$cumulative <- cumsum(scree$eigen.rel)

eigenvalues <- ggplot(scree, aes(x=axis,y=eigen)) +
  geom_bar(stat='identity') +
  theme_bw() +
  scale_x_continuous(breaks=seq(0,8), expand=c(0.01,0.01)) +
  labs(x='',
       y='Eigenvalue',
       title='Scree plot, MDS all samples'
  ) +
  theme(
    panel.grid.minor = element_blank()
  )
cumulative <- ggplot(scree, aes(x=axis,y=cumulative)) +
  geom_line(linewidth=1) +
  theme_bw() +
  scale_x_continuous(limits=c(1,8), breaks=seq(1,8), expand=c(0.065,0.065)) +
  scale_y_continuous(limits=c(0,1.05), labels = label_percent()) +
  labs(x='Component number',
       y='Cumulative share of eight axes'
  ) +
  theme(
    panel.grid.minor = element_blank()
  )

eigen_total <- sum(nmds$eigen) / 100 # Relative to the eight retained axes, not the full variance.

# Supplementary Figure 6. Eigenvalues and cumulative variance.
screeplot <- eigenvalues / cumulative
ggsave(file.path(output, 'Supplementary_Figure_6.pdf'), plot=screeplot, device='pdf', height=7, width=7, units='in')

# Main and supplementary ordination panels.
reordered.asia <- filter(points.annotated, region=='Eastern and South-Eastern Asia')
reordered.other <- filter(points.annotated, !region %in% c('Europe and Northern America', 'Eastern and South-Eastern Asia'))
reordered <- filter(points.annotated, region=='Europe and Northern America') %>%
  rbind(reordered.asia) %>% rbind(reordered.other)
axis_label <- function(v) paste0(toupper(v), ' (', round(nmds$eigen[as.integer(sub('mds','',v))]/eigen_total,1), '%)')
region_scatter <- function(v1,v2,xlims,ylims) {
  ggplot(reordered, aes(x=.data[[v1]], y=.data[[v2]], color=region)) +
    geom_point(size=0.1, alpha=0.5) + theme_bw() +
    labs(x='', y=axis_label(v2), color='Region', title='All samples') +
    scale_x_continuous(limits=xlims, expand=c(0,0)) +
    scale_y_continuous(limits=ylims, expand=c(0,0)) +
    scale_fill_manual(values=regioncolors, aesthetics=c('color')) +
    theme(legend.position='none', plot.title=element_text(size=10))
}

region_heat <- function(reg, xlab, ylab, newxlims, newylims, bins, v1, v2) {
  toplot <- points.annotated %>%
    filter(region == reg) %>%
    select(all_of(c(v1,v2))) # only grab the two dimensions specified

  background <- points.annotated %>%
    select(all_of(c(v1,v2)))

  colnames(toplot) <- c('v1','v2')
  colnames(background) <- c('v1','v2')
  heat <- ggplot(toplot, aes(x=v1, y=v2) ) +
            geom_bin_2d(data=background, bins=bins) +
            scale_colour_gradient(low='#d1d1d1', high='#d1d1d1', aesthetics='fill') +
            new_scale('fill') +
            geom_bin_2d(data=toplot, bins = bins)+
            scale_fill_viridis_c(trans="log10") +
            scale_x_continuous(limits=newxlims, expand=c(0,0)) +
            scale_y_continuous(limits=newylims, expand=c(0,0)) +
            geom_vline(xintercept=0) +
            geom_hline(yintercept=0) +
            theme_bw() +
            labs(
              x=xlab, 
              y=ylab,
              title=gsub('and ', 'and\n', reg)
            ) +
            theme(
              legend.position='none',
              plot.title = element_text(size=10)
            )
  return(heat)
}

build_page <- function(v1, v2, bins=50) {
  subxlims <- range(points.annotated[[v1]])*1.1
  subylims <- range(points.annotated[[v2]])*1.1
  panels <- lapply(seq_along(levels_region), function(i) {
    region_heat(levels_region[i], if(i==4) axis_label(v1) else '',
                if(i==4) toupper(v2) else '', subxlims, subylims, bins, v1, v2)
  })
  wrap_plots(c(list(region_scatter(v1,v2,subxlims,subylims)), panels), ncol=4, nrow=2)
}
regionheats <- build_page('mds1','mds2',30)
page1 <- build_page('mds1','mds2')
page2 <- build_page('mds1','mds3')
page3 <- build_page('mds2','mds3')
page4 <- build_page('mds1','mds4')
page5 <- build_page('mds2','mds4')
page6 <- build_page('mds3','mds4')
for (i in 1:6) {
  ggsave(file.path(output, paste0('Supplementary_Figure_', i+6, '.pdf')),
         plot=get(paste0('page',i)), device='pdf', height=5.6, width=10, units='in')
}

# F. Regional distributions of the first four principal coordinates.
mds_ridges <- function(mds, ylab) {
  toplot <- points.annotated %>%
    select(sample, region, all_of(mds)) %>%
    rename(all_of(c(selected=mds))) %>%
    filter(!region %in% c('', 'unknown', 'Oceania'))
  
  toplot$region <- factor(toplot$region,
                          levels=rev(c(
                            'Europe and Northern America',
                            'Eastern and South-Eastern Asia',
                            'Sub-Saharan Africa',
                            'Central and Southern Asia',
                            'Australia/New Zealand',
                            'Northern Africa and Western Asia',
                            'Latin America and the Caribbean',
                            'Oceania'
                          )))

  # Estimate densities from all coordinates using the same bandwidth per axis.
  density_range <- as.numeric(quantile(toplot$selected, c(0.01, 0.99)))
  ridge_bw <- max(bw.nrd0(toplot$selected), diff(density_range)/20)
  # Display the central score range without changing the density estimates.
  ridge_lims <- c(-0.8, 0.8)
  ridgeplot <- ggplot(toplot, aes(x=selected, y=region, fill=region)) +
    stat_density_ridges(quantile_lines = TRUE, quantiles = 2, bandwidth=ridge_bw) +
    scale_x_continuous(breaks=c(-0.8, -0.4, 0, 0.4, 0.8), expand=c(0,0)) +
    coord_cartesian(xlim=ridge_lims) +
    theme_bw() +
    region_scale +
    labs(x=toupper(mds),y='')
  
  if(ylab) {
    return(ridgeplot +
             theme(
               legend.position='none',
               plot.title = element_text(size=10),
               axis.text = element_text(size=11),
               rect = element_rect(fill='transparent')
             )
    )
  }
  return(ridgeplot +
           theme(
             legend.position='none',
             plot.title = element_text(size=10),
             axis.text.x = element_text(size=11),
             axis.text.y = element_blank(),
             axis.ticks.y = element_blank(),
             rect = element_rect(fill='transparent')
           )
  )
}

# Figure 2F
pmds1 <- mds_ridges('mds1', T)
pmds2 <- mds_ridges('mds2', FALSE)
pmds3 <- mds_ridges('mds3', FALSE)
pmds4 <- mds_ridges('mds4', FALSE)
# (for supplement)
pmds5 <- mds_ridges('mds5', T)
pmds6 <- mds_ridges('mds6', FALSE)
pmds7 <- mds_ridges('mds7', FALSE)
pmds8 <- mds_ridges('mds8', FALSE)

bottomrow <- pmds1 + pmds2 + pmds3 + pmds4 + plot_layout(ncol=4)
allmds <- pmds5 + pmds6 + pmds7 + pmds8 + plot_layout(ncol=4)
ggsave(file.path(output, 'Supplementary_Figure_13.pdf'), plot=allmds, device='pdf', height=3.5, width=10, units='in')

# Main figure assembly.
toprow <- wrap_plots(list(wrap_elements(full=map_panel)+labs(tag='A'),
                          samplecount_plot+labs(tag='B'), rawdiv+labs(tag='C'),
                          depth+labs(tag='D')), nrow=1, widths=c(9.5,7,4,4))
full <- toprow / (wrap_elements(full=regionheats)+labs(tag='E')) /
  (wrap_elements(full=bottomrow)+labs(tag='F')) + plot_layout(heights=c(3,5,4)) &
  theme(plot.tag=element_text(face='bold', size=13))
ggsave(file.path(output,'Figure2.pdf'), plot=full, device='pdf', height=10.2, width=8.7, units='in')
ggsave(file.path(output,'Figure2.svg'), plot=full, device=svglite::svglite, height=10.2, width=8.7, units='in')

# Supplementary Figure 4. Regional alpha diversity measures.
simpson <- cached("simpson.rds", function() {
  total <- Matrix::rowSums(profiles)
  ifelse(total > 0, 1 - Matrix::rowSums(profiles^2)/total^2, NA_real_)
})
unrarefied.simpson <- unrarefied %>% mutate(simpson=simpson[match(sample, rownames(profiles))])
unrarefied.specnumber <- regional

rawdiv.shannon <- ggplot(unrarefied, aes(x=shannon, y=region, fill=region)) +
  geom_boxplot(outlier.shape = NA) +
  region_scale +
  theme_bw() +
  theme(
    axis.title.y=element_blank(),
    axis.text.x = element_text(size=11),
        axis.ticks.y = element_blank(),
    legend.position = 'none',
    rect = element_rect(fill='transparent')
  ) +
  labs(x='Shannon diversity')

rawdiv.simpson <- ggplot(unrarefied.simpson, aes(x=simpson, y=region, fill=region)) +
  geom_boxplot(outlier.shape = NA) +
  region_scale +
  theme_bw() +
  theme(
    axis.title.y=element_blank(),
    axis.text.x = element_text(size=11),
    axis.ticks.y = element_blank(),
    legend.position = 'none'
  ) +
  labs(x='Simpson diversity')

rawdiv.specnumber <- ggplot(unrarefied.specnumber, aes(x=specnumber, y=region, fill=region)) +
  geom_boxplot(outlier.shape = NA) +
  region_scale +
  scale_x_continuous(breaks=seq(0, 100, 20), expand=c(0, 0)) +
  coord_cartesian(xlim=c(0, 100)) +
  theme_bw() +
  theme(
    axis.title.y=element_blank(),
    axis.text.x = element_text(size=11),
        axis.ticks.y = element_blank(),
    legend.position = 'none'
  ) +
  labs(x='Detected vOTUs per sample')

divplot <- rawdiv.shannon / rawdiv.simpson / rawdiv.specnumber

ggsave(file.path(output, 'Supplementary_Figure_4.pdf'), plot=divplot, device='pdf', height=10.2, width=9.6, units='in')

# Supplementary Figure 14. vOTU gain between regions (not phylogenetic diversity).
# Use the regional sampling design of the published phylogenetic gain analysis.
indices <- split(match(unrarefied$sample, rownames(profiles)), unrarefied$region)
gain_data <- cached("regional_votu_gain.rds", function() {
  set.seed(1234)
  bind_rows(lapply(seq_len(1000L), function(iteration) {
    observed <- vapply(indices, function(idx) {
      Matrix::colSums(profiles[idx[sample.int(length(idx), sample_size)], , drop=FALSE] > 0) > 0
    }, logical(ncol(profiles)))
    richness <- colSums(observed)
    gains <- outer(richness, richness, function(a,b) b) - crossprod(observed*1)
    grid <- expand.grid(base=names(indices), addition=names(indices), stringsAsFactors=FALSE)
    grid$baseline <- rep(richness, times=length(indices))
    grid$gain <- as.vector(gains)
    grid$relative_gain <- grid$gain/grid$baseline
    grid$iteration <- iteration
    grid
  }))
}, list(regions, sample_size, 1000L))
gain_summary <- gain_data %>% group_by(base,addition) %>%
  summarise(mean_gain=mean(gain), relative_gain=mean(relative_gain), .groups='drop')
write.table(gain_summary, file.path(output,'Supplementary_Table_6.tsv'), sep='\t', row.names=FALSE)
gain_summary$base <- factor(gain_summary$base, levels=levels_region)
gain_summary$addition <- factor(gain_summary$addition, levels=rev(levels_region))
gain_plot <- ggplot(gain_summary, aes(base, addition, fill=mean_gain)) +
  geom_tile() + geom_text(aes(label=round(mean_gain)),size=2.8) +
  scale_fill_gradient(low='white',high='#0071b2') + theme_bw() +
  labs(x='Base region',y='Addition region',fill='vOTU gain') +
  theme(axis.text.x=element_text(angle=45,hjust=1))
relative_gain_plot <- ggplot(gain_summary, aes(base, addition, fill=relative_gain)) +
  geom_tile() + geom_text(aes(label=percent(relative_gain,accuracy=0.1)),size=2.8) +
  scale_fill_gradient(low='white',high='#0071b2',labels=label_percent()) + theme_bw() +
  labs(x='Base region',y='Addition region',fill='Relative gain') +
  theme(axis.text.x=element_text(angle=45,hjust=1))
baseline_plot <- gain_data %>% filter(base==addition) %>%
  mutate(region=factor(base,levels=rev(levels_region))) %>%
  ggplot(aes(x=baseline,y=region,fill=region)) + geom_boxplot(outlier.shape=NA) +
  region_scale + theme_bw() + labs(x='Detected vOTUs',y='') + theme(legend.position='none')
ggsave(file.path(output,'Supplementary_Figure_14.pdf'),
       plot=(gain_plot+relative_gain_plot)/baseline_plot+plot_annotation(tag_levels='A'),
       device='pdf', height=9,width=12,units='in')

writeLines(capture.output(sessionInfo()), file.path(output,'sessionInfo.txt'))

# Regional clustering in the eight-dimensional space (Davies-Bouldin index).
# Euclidean centroids and RMS within-cluster distances, as in clusterSim::index.DB(p=2,q=2).
cluster_data <- filter(points.annotated, region %in% levels_region)
coordinates <- as.matrix(cluster_data[,paste0('mds',1:8)])
groups <- match(cluster_data$region, levels_region)
counts <- tabulate(groups, nbins=length(levels_region))
coords_sq <- cbind(coordinates, rowSums(coordinates^2))
DB <- function(g) {
  means <- rowsum(coords_sq, g, reorder=TRUE)/counts
  centers <- means[,1:8,drop=FALSE]
  S <- sqrt(pmax(0, means[,9]-rowSums(centers^2)))
  M <- as.matrix(dist(centers))
  R <- outer(S,S,'+')/M
  diag(R) <- -Inf
  mean(apply(R,1,max))
}
# Reuse completed permutations without silently rerunning an outdated cache.
db_path <- file.path(cache, "db_bootstrap_results.rds")
if (file.exists(db_path)) {
  db_results <- readRDS(db_path)$value
  db_nmds <- file.path(cache, "nmds.rds")
  db_inputs <- c(names(signature), db_nmds)
  cache_is_current <- isTRUE(all(file.mtime(db_inputs) <= file.mtime(db_path)))
  if (!cache_is_current) {
    # Restored files can have newer timestamps. Check the original bytes of the
    # archived permutation cache and its four inputs before accepting that case.
    archived_input_hashes <- c("72520c9a626d34732741e55e0b2e2982",
                               "b679feda41b2abf84a40d4a05eea1db4",
                               "7e3f20de936b4e733179f996518e15ca",
                               "3ac5bb25617bb15f116d0e2d568e791d")
    restored_input_hashes <- c(unname(signature), unname(tools::md5sum(db_nmds)))
    cache_is_current <- identical(restored_input_hashes, archived_input_hashes) &&
      identical(digest(db_path, algo="sha256", file=TRUE, serialize=FALSE),
                "de5c59110c1128a520061968bc7f1511c6d99e838dc588fee660af6720301f79")
    if (cache_is_current) message("Verified original DB cache against restored input hashes")
  }
  if (!cache_is_current ||
      length(db_results$permuted) != 250000L ||
      !all(is.finite(db_results$permuted)) ||
      !isTRUE(all.equal(db_results$observed, DB(groups), tolerance=1e-10)) ||
      !isTRUE(all.equal(db_results$p,
                        (1+sum(db_results$permuted<=db_results$observed))/250001))) {
    stop("DB cache does not match the current analysis. Archive it before recomputing.")
  }
  message("Reading db_bootstrap_results.rds")
} else {
  db_results <- cached("db_bootstrap_results.rds", function() {
    set.seed(45)
    observed <- DB(groups)
    permuted <- numeric(250000L)
    for (i in seq_along(permuted)) {
      permuted[i] <- DB(sample(groups))
      if (i %% 10000L == 0L) message("Regional label permutations: ", i)
    }
    list(observed=observed, permuted=permuted,
         p=(1+sum(permuted<=observed))/(1+length(permuted)))
  }, list(regions, nmds$eigen, body(DB), 250000L))
}
write.table(data.frame(replicate=0:length(db_results$permuted),
                       DB=c(db_results$observed,db_results$permuted)),
            file.path(output,'Supplementary_Table_5.tsv'), sep='\t',row.names=FALSE)
message('Davies-Bouldin index: ', db_results$observed, '; permutation P: ', db_results$p)

# Supplementary Figure 15. Cluster strength under shuffled regional labels.
db_plot <- ggplot(data.frame(DB=db_results$permuted), aes(x=DB)) +
  geom_histogram(bins=50, fill='grey28', colour='grey28') +
  geom_vline(xintercept=db_results$observed, colour='red', linewidth=0.8) +
  theme_bw() +
  labs(x='Davies-Bouldin Index', y='Iterations')
ggsave(file.path(output,'Supplementary_Figure_15.pdf'), plot=db_plot,
       device='pdf', height=6, width=8.5, units='in')
writeLines(capture.output(sessionInfo()), file.path(output,'sessionInfo.txt'))
