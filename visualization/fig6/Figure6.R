# Figure 6
library(data.table)
library(Matrix)
library(ggplot2)
library(grid)
library(digest)

redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
root <- Sys.getenv("MICROBIOMAP_ROOT", getwd())
output <- file.path(root, "visualization/fig6")
script <- c(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)),
            unlist(lapply(sys.frames(), function(x) x$ofile)))
script <- script[basename(script) == "Figure6.R" & file.exists(script)]
if (length(script)) output <- dirname(normalizePath(tail(script, 1), winslash = "/"))
cache <- file.path(output, "rds")
output <- Sys.getenv("FIGURE6_OUTPUT", output)
input_dir <- file.path(cache, "inputs")

inputs <- c(profiles  = file.path(input_dir, "paired_profiles.rds"),
            species_tree = file.path(input_dir, "gtdb_species.rds"),
            viral_tree = file.path(input_dir, "viral_tree.rds"),
            participants = file.path(input_dir, "participant_index.rds"),
            phylogeny = file.path(input_dir, "gtdb_subtree.rds"),
            clade     = file.path(input_dir, "clade_reference.rds"),
            locations = file.path(input_dir, "locations84.rds"),
            counts    = file.path(input_dir, "bray_counts.rds"),
            samples   = file.path(input_dir, "composition_inputs.rds"),
            reference = file.path(input_dir, "composition_reference.rds"))

cache_files <- c(resolution  = file.path(cache, "resolution.rds"),
                 representatives = file.path(cache, "shared_ko_profiles.rds"),
                 viral_tree  = file.path(cache, "viral_tree_functions.rds"),
                 project_tests = file.path(cache, "project_tests.rds"),
                 genus       = file.path(cache, "genus_functions.rds"),
                 clade       = file.path(cache, "clade_functions.rds"),
                 distance    = file.path(cache, "bray_curtis_density.rds"),
                 composition = file.path(cache, "group_composition.rds"),
                 breadth     = file.path(cache, "viral_ko_breadth.rds"))

python <- Sys.getenv("MICROBIOMAP_PYTHON", unname(Sys.which("python")))
font_dir <- file.path(Sys.getenv("WINDIR"), "Fonts")
fonts <- c(regular = file.path(font_dir, "times.ttf"), bold = file.path(font_dir, "timesbd.ttf"))
figures <- c(main = "Figure6.pdf", setNames(sprintf("Supplementary_Figure_%d.pdf",29:33),paste0("S",29:33)))
artwork <- c(S29 = "region_art.pdf", S30 = "bacterial_art.pdf", S31 = "scale_art.pdf",
             S32 = "frequency_art.pdf", S33 = "tree_art.pdf")
table_files <- sprintf("Supplementary_Table_%d.tsv", 32:39)
session_file <- "sessionInfo.txt"
archive <- file.path(output, "rds", "legacy_exports")
ALLOW_MISSING_MODELS <- FALSE

if (!ALLOW_MISSING_MODELS) stopifnot(file.exists(inputs[["counts"]]))
stopifnot(nzchar(python), all(file.exists(fonts)))
locations <- readRDS(inputs[["locations"]])
setnames(locations$pairs, c("BC.ASV", "BC.MG"), c("BC_taxonomic", "BC_functional"))
bray_counts <- readRDS(inputs[["counts"]])
composition_inputs <- readRDS(inputs[["samples"]])
composition_reference <- readRDS(inputs[["reference"]])
profiles <- readRDS(inputs[["profiles"]])
participants <- readRDS(inputs[["participants"]])
gtdb <- readRDS(inputs[["phylogeny"]])
viral_tree <- readRDS(inputs[["viral_tree"]])
species_tree <- readRDS(inputs[["species_tree"]])
clade_reference <- readRDS(inputs[["clade"]])
cache_data <- lapply(cache_files, function(path) if (file.exists(path)) readRDS(path))

stopifnot(!any(locations$pairs$S1 == "FJ"), !any(locations$pairs$S2 == "FJ"),
          all(locations$cells[, sum(count), by = domain]$V1 == 84 * 83))

# Save complete results only.
# A change to the inputs or calculation invalidates the cache.
cached <- function(name, sources, calculate, parameters, packages) {
  files <- inputs[sources]
  versions <- vapply(packages, function(pkg) as.character(packageVersion(pkg)), character(1))
  signature <- list(files = setNames(unname(tools::md5sum(files)), basename(files)),
                    calculation = deparse(body(calculate), width.cutoff = 500),
                    parameters = parameters, dependencies = versions)
  key <- digest(signature, algo = "sha256")
  path <- cache_files[[name]]
  item <- cache_data[[name]]
  if (!is.null(item) && identical(item$key, key)) {
    stopifnot(identical(item$checksum, digest(item$value, algo = "sha256")))
    return(item$value)
  }

  if (redraw_only) stop("Missing or incompatible saved result: ", path, ". Check the data release and software versions.")
  value <- calculate()
  item <- list(key = key, inputs = signature, value = value, checksum = digest(value, algo = "sha256"))
  next_file <- tempfile(pattern = name, tmpdir = cache, fileext = ".rds")
  saveRDS(item, next_file, version = 3)
  stopifnot(identical(readRDS(next_file)$checksum, item$checksum))
  if (file.exists(path)) {
    dir.create(archive, showWarnings = FALSE)
    old <- tempfile(pattern = name, tmpdir = archive, fileext = ".rds")
    if (!file.rename(path, old)) stop("Cannot archive ", path)
  }
  if (!file.rename(next_file, path)) {
    if (exists("old", inherits = FALSE)) file.rename(old, path)
    stop("Cannot save ", path)
  }
  value
}

# Distances
calculate_distances <- function() {
  x <- bray_counts
  h <- x$hex
  s <- x$summary
  stopifnot(all(h$ordered_pairs==2*h$unique_pairs),all(h$unique_pairs>0),
            !anyDuplicated(h[,.(domain,cell)]),nrow(s)==2L,max(x$check$absolute_error)<1e-10,
            all(s$unique_pairs+s$excluded_zero_tax==choose(s$specimens,2)),
            all(s$ordered_pairs==2*s$unique_pairs))
  i <- (h$cell-1L) %/% 46L
  j <- (h$cell-1L) %% 46L
  h <- copy(h)
  h[, compositional_BC := (j + .5*(i %% 2L))/45 - 1e-6]
  h[, functional_BC := sqrt(3)*i/90 - 1e-6]
  for (d in s$domain) {
    stopifnot(sum(h[domain==d,unique_pairs])==s[domain==d,unique_pairs])
  }
  list(summary=s, cells=h)
}

# Group composition
calculate_composition <- function() {
  data <- composition_inputs
  reference <- composition_reference
  samples <- data$samples
  n_age <- table(samples$age)
  n_region <- table(samples$region)
  geography <- reference$geography
  geo_n <- unique(geography[, .(region_id, country, specimens)])
  counts <- geo_n[, .(n = sum(specimens)), by = region_id]
  actual <- samples[!is.na(region), .N, by = country]
  stopifnot(!anyNA(samples$sample_key), !anyDuplicated(samples$sample_key),
            identical(is.na(samples$region), samples$country == "FJ"),
            !any(geo_n$country == "FJ"), !anyDuplicated(geo_n$country),
            setequal(geo_n$country, actual$country),
            all(geo_n$specimens == actual$N[match(geo_n$country, actual$country)]),
            length(n_age) == 6L, length(n_region) == 7L, all(n_age > 0),
            all(counts$n[match(names(n_region), counts$region_id)] == as.integer(n_region)),
            all(abs(geography[, sum(mean_percent), by = .(panel, domain, country)]$V1 - 100) < 1e-8))

  links <- reference$links
  stopifnot(uniqueN(links$KO) == 7204L, uniqueN(links$Superpathway) == 22L,
            !anyDuplicated(links[, .(KO, Superpathway)]),
            all(abs(links[, sum(weight), by = KO]$V1 - 1) < 1e-12))
  superpathways <- function(copies) {
    stopifnot(!anyDuplicated(rownames(copies)), !anyDuplicated(colnames(copies)),
              all(is.finite(copies@x)), all(copies@x > 0))
    groups <- sort(unique(links$Superpathway))
    selected <- links[KO %in% colnames(copies)]
    grouping <- sparseMatrix(i = match(selected$KO, colnames(copies)),
                             j = match(selected$Superpathway, groups), x = selected$weight,
                             dims = c(ncol(copies), length(groups)),
                             dimnames = list(colnames(copies), groups))
    by_super <- copies %*% grouping
    kept <- colnames(copies) %in% selected$KO
    stopifnot(max(abs(rowSums(by_super) - rowSums(copies[, kept, drop = FALSE]))) < 1e-8)
    list(copies = copies, functional = by_super, retained = kept)
  }

  composition_overlap <- function(domain, profile, annotations, samples) {
    present <- as.matrix(crossprod(profile$detections > 0, annotations$copies > 0)) > 0
    groups <- list(Age = table(samples$age), Region = table(samples$region))
    by_group <- frequency <- memberships <- list()
    for (module in names(groups)) {
      sizes <- groups[[module]]
      hits <- present[names(sizes), , drop = FALSE]
      n <- colSums(hits)
      memberships[[module]] <- data.table(
        module = module, domain = domain, KO = colnames(hits), mapped_to_selected_pathway = annotations$retained,
        n_groups = n, groups = apply(hits, 2, function(hit) paste(rownames(hits)[hit], collapse = "|")),
        shared_all = n == nrow(hits))
      memberships[[module]][, exclusive_to := fifelse(n_groups == 1L, groups, NA_character_)]
      for (scope in c("KOs mapped to selected pathways", "All annotated KOs")) {
        use <- if (scope == "All annotated KOs") rep(TRUE, ncol(hits)) else annotations$retained
        id <- paste(module, scope)
        by_group[[id]] <- data.table(
          module = module, domain = domain, KO_scope = scope,
          group = rownames(hits), specimens = as.integer(sizes),
          detected = rowSums(hits[, use, drop = FALSE]),
          exclusive = rowSums(hits[, use & n == 1L, drop = FALSE]),
          shared_all = sum(use & n == nrow(hits)), union_ko = sum(use & n > 0))
        frequency[[id]] <- data.table(
          module = module, domain = domain, KO_scope = scope,
          n_groups = seq_len(nrow(hits)), n_ko = tabulate(n[use], nbins = nrow(hits)))
        stopifnot(sum(frequency[[id]]$n_ko) == sum(use & n > 0),
                  sum(by_group[[id]]$exclusive) == frequency[[id]]$n_ko[1L],
                  sum(by_group[[id]]$detected) == sum(frequency[[id]]$n_groups * frequency[[id]]$n_ko))
      }
    }
    list(ko_counts = rbindlist(by_group), ko_frequency = rbindlist(frequency),
         ko_sets = rbindlist(memberships))
  }

  categories <- unique(geography[, .(panel, domain, feature, legend_order, color, legend_label)])
  age_table <- function(sums, domain_name, panel_id) {
    labels <- categories[panel == panel_id & domain == domain_name]
    display <- rownames(sums)
    display[!display %in% labels$feature] <- "Others"
    pooled <- rowsum(sums, display)
    stopifnot(setequal(rownames(pooled), labels$feature), identical(colnames(pooled), names(n_age)),
              max(abs(colSums(pooled) / as.numeric(n_age) - 1)) < 1e-9)
    pct <- sweep(100 * pooled, 2, as.numeric(n_age), "/")
    tab <- data.table(feature = rep(rownames(pct), times = ncol(pct)),
                      age = rep(colnames(pct), each = nrow(pct)),
                      specimens = rep(as.integer(n_age), each = nrow(pct)),
                      mean_percent = as.vector(pct))
    merge(tab, labels, by = "feature", sort = FALSE)
  }

  age <- overlap <- list()
  for (domain_name in names(reference$copies)) {
    x <- data[[domain_name]]
    annotation <- superpathways(reference$copies[[domain_name]])
    stopifnot(identical(rownames(x$taxonomy), rownames(annotation$copies)),
              identical(rownames(x$functional), rownames(annotation$copies)),
              identical(rownames(x$detections), rownames(annotation$copies)),
              identical(colnames(x$detections), c(names(n_age), names(n_region))),
              all(x$detections >= 0), all(x$detections <= rep(c(n_age, n_region), each = nrow(x$detections))))
    tax <- rowsum(x$taxonomy, x$taxa)
    functional <- as.matrix(crossprod(annotation$functional, x$functional))
    age[[domain_name]] <- rbind(age_table(tax, domain_name, "A"),
                                age_table(functional, domain_name, "B"))
    overlap[[domain_name]] <- composition_overlap(domain_name, x, annotation, samples)
  }
  age <- rbindlist(age)
  age[, age := factor(age, levels = names(n_age))]
  setcolorder(age, c("domain", "panel", "age", "specimens", "feature", "mean_percent",
                     "legend_order", "color", "legend_label"))
  setorder(age, domain, panel, age, legend_order)
  stopifnot(all(is.finite(age$mean_percent)), all(age$mean_percent >= 0),
            all(abs(age[, sum(mean_percent), by = .(panel, domain, age)]$V1 - 100) < 1e-8))
  list(age = age, geography = geography,
       ko_counts = rbindlist(lapply(overlap, "[[", "ko_counts")),
       ko_frequency = rbindlist(lapply(overlap, "[[", "ko_frequency")),
       ko_sets = rbindlist(lapply(overlap, "[[", "ko_sets")))
}

distance <- cached("distance", "counts", calculate_distances,
                   list(bins=45L,range=c(0,1),zero_taxonomy=FALSE,ordered=TRUE),c("data.table","digest"))
comp <- cached("composition", c("samples", "reference"),
               calculate_composition, list(top_taxa=11L,top_functions=17L,threshold=0,
                                           weighting="within-specimen",regions=7L),
               c("Matrix","data.table","digest"))

domain_order <- c("Viruses","Bacteria")
ages <- c("Neonate","Infant","Child","Adolescent","Adult","Elderly")
region_colours <- c(ANZ="#009E74",CSA="#56B3E9",ESEA="#0071B2",LAC="#F0E442",
                    NAWA="#E69D00",SSA="#D55E00",ENA="#CC79A7")
regions <- names(region_colours)
region_names <- vapply(regions, function(code) {
  unique(comp$geography[region_id==code,region_name])
}, character(1))
stopifnot(identical(levels(comp$age$age),ages),uniqueN(comp$geography$country)==84L,
          setequal(comp$geography$region_id,regions))

# Colours
tax_order <- list(
  Viruses=c("Hofneiviricota","Phixviricota","Cressdnaviricota",
            "Preplasmiviricota","Cossaviricota","Uroviricota"),
  Bacteria=c("Bacillota","Bacteroidota","Actinomycetota","Gammaproteobacteria",
             "Verrucomicrobiota","Desulfobacterota"))
tax_colour <- list(
  Viruses=setNames(c("#C08FAF","#82EACF","#F3C3B8","#529DEA","#FFFAC3","#DDE8F6"),tax_order$Viruses),
  Bacteria=setNames(c("#DDE8F6","#C08FAF","#82EACF","#F3C3B8","#FFFAC3","#8ABAF0"),
                    tax_order$Bacteria))

function_key <- unique(comp$geography[panel=="B",.(feature,legend_label,color)])
stopifnot(!anyDuplicated(function_key$feature))
function_key[feature=="Others",color:="#DDDDDD"]
fn_order <- c("Carbohydrate metabolism","Amino acid metabolism","Membrane transport",
              "Translation","Energy metabolism","Nucleotide metabolism","Replication and repair",
              "Signal transduction","Lipid metabolism","Cell growth and death","Cell motility",
              "Folding, sorting and degradation","Metabolism of other amino acids",
              "Drug resistance: antimicrobial","Metabolism of cofactors and vitamins",
              "Glycan biosynthesis and metabolism","Cellular community - prokaryotes",
              "Metabolism of terpenoids and polyketides","Biosynthesis of other secondary metabolites",
              "Xenobiotics biodegradation and metabolism","Others")
stopifnot(setequal(fn_order,function_key$feature))
fn_colour <- setNames(function_key$color,function_key$feature)
fn_labels <- setNames(fn_order,fn_order)

# Pool the two GTDB lineages at phylum rank.
pool_bacillota <- function(data,groups) {
  data <- copy(data)
  data[domain=="Bacteria" & panel=="A" & feature=="Bacillota_I",
       ':='(feature="Bacillota",legend_label="Bacillota")]
  data[,mean_percent:=sum(mean_percent),by=groups]
  unique(data,by=groups)
}

format_geography <- function(data) {
  data <- pool_bacillota(data,c("panel","domain","country","feature"))
  data[, origin_panel := panel]
  data[, panel := fifelse(domain=="Viruses",fifelse(origin_panel=="A","A","C"),
                           fifelse(origin_panel=="A","B","D"))]
  data[origin_panel=="B", ':='(color=unname(fn_colour[feature]),legend_order=match(feature,fn_order),
                               legend_label=unname(fn_labels[feature]))]
  for (d in domain_order) {
    data[origin_panel=="A" & domain==d, ':='(color=unname(tax_colour[[d]][feature]),
                                            legend_order=match(feature,tax_order[[d]]))]
  }
  data[,legend_order:=frank(legend_order,ties.method="dense"),by=.(domain,panel,country)]
  stopifnot(!anyNA(data$legend_order), !anyNA(data$color),
            all(abs(data[,sum(mean_percent),by=.(panel,country)]$V1-100)<1e-8))
  data[, region_number:=match(region_id,regions)]
  setorder(data,panel,region_number,country,legend_order)
  data[,region_number:=NULL]
  data
}
age_data <- pool_bacillota(comp$age,c("panel","domain","age","feature"))
age_data[,origin_panel:=panel]
age_data[,panel:=fifelse(domain=="Viruses",fifelse(origin_panel=="A","C","D"),
                        fifelse(origin_panel=="A","E","F"))]
age_data[origin_panel=="B", ':='(color=unname(fn_colour[feature]),legend_order=match(feature,fn_order),legend_label=feature)]
for (d in domain_order) {
  age_data[origin_panel=="A" & domain==d, ':='(color=unname(tax_colour[[d]][feature]),legend_order=match(feature,tax_order[[d]]))]
}
setorder(age_data,panel,age,legend_order)
geo_data <- format_geography(comp$geography)

# KO breadth
calculate_ko_breadth <- function() {
  ref <- composition_reference
  obs <- composition_inputs
  hits <- comp$ko_sets[module=="Age" & domain=="Viruses" & mapped_to_selected_pathway & n_groups>0,
                       .(KO, n_groups)]
  stopifnot(!anyDuplicated(hits$KO),all(hits$n_groups %in% 2:6),
            nrow(hits)==570L,hits[n_groups==6L,.N]==317L)
  links <- unique(ref$links[,.(KO,Superpathway)])
  members <- merge(links,hits,by="KO")
  counts <- dcast(members,Superpathway~n_groups,value.var="KO",fun.aggregate=uniqueN,fill=0L)
  cols <- as.character(2:6)
  counts[,n_viral_KOs:=rowSums(.SD),.SDcols=cols]
  counts[,shared_percent:=100*get("6")/n_viral_KOs]
  setnames(counts,cols,paste0("KOs_in_",cols,"_age_groups"))
  setorder(counts,-n_viral_KOs,Superpathway)
  stopifnot(nrow(counts)==22L,counts$n_viral_KOs[9]>counts$n_viral_KOs[10])
  counts[,in_Figure6H:=seq_len(.N)<=9L]
  sizes <- table(obs$samples$age)
  stopifnot(identical(names(sizes),ages),sum(sizes)==95931L)
  for (domain_name in domain_order) {
    copies <- ref$copies[[domain_name]]
    weight <- obs[[domain_name]]$functional
    stopifnot(identical(rownames(copies),rownames(weight)),identical(colnames(weight),ages))
    mapping <- ref$links[KO %in% colnames(copies)]
    assignment <- sparseMatrix(i=match(mapping$KO,colnames(copies)),
                               j=match(mapping$Superpathway,counts$Superpathway), x=mapping$weight,
                               dims=c(ncol(copies),nrow(counts)))
    profile <- as.matrix(crossprod(copies %*% assignment,weight))
    pct <- sweep(100*profile,2,as.numeric(sizes),"/")
    stopifnot(max(abs(colSums(pct)-100))<1e-8)
    check <- comp$age[domain==domain_name & panel=="B" & feature!="Others"]
    idx <- cbind(match(check$feature,counts$Superpathway),match(check$age,ages))
    stopifnot(max(abs(pct[idx]-check$mean_percent))<1e-9)
    columns <- paste0(domain_name,"_",ages,"_mean_pct")
    counts[,(columns):=as.data.table(pct)]
    if (domain_name=="Viruses") counts[,viral_mean_across_ages_pct:=rowMeans(pct)]
  }
  setorder(counts,-in_Figure6H,-viral_mean_across_ages_pct,Superpathway)
  counts[,figure_row:=fifelse(in_Figure6H,seq_len(.N),NA_integer_)]
  counts
}
breadth <- cached("breadth", c("samples", "reference"),
                  calculate_ko_breadth,
                  list(groups=ages,domains=domain_order,top_by_KO_count=9L,
                       upstream=unname(tools::md5sum(cache_files[["composition"]]))),
                  c("Matrix","data.table","digest"))

intersections <- comp$ko_sets[mapped_to_selected_pathway & n_groups>0,
                              .(kos=.N),by=.(module,domain,n_groups,groups,shared_all)]
setorder(intersections,module,domain,-kos,-n_groups,groups)
for (m in c("Age","Region")) {
  for (d in domain_order) {
    counts <- comp$ko_counts[module==m & domain==d & KO_scope=="KOs mapped to selected pathways"]
    cells <- intersections[module==m & domain==d]
    stopifnot(sum(cells$kos)==unique(counts$union_ko),
              sum(cells[shared_all==TRUE,kos])==unique(counts$shared_all))
  }
}
stopifnot(all(intersections[domain=="Bacteria",shared_all]))

# S31
calculate_resolution <- function() {
  specimens <- composition_inputs$samples
  keys <- specimens[!is.na(region), sample_key]
  n <- length(keys)
  stopifnot(n == 123248L, !anyDuplicated(keys))
  groups <- sort(unique(composition_reference$links$Superpathway))
  files <- character()
  stats <- list()
  for (d in domain_order) {
    x <- profiles[[d]]
    ko <- composition_reference$copies[[d]]
    stopifnot(identical(rownames(x),keys), identical(colnames(x),rownames(ko)))
    taxa <- if (d == "Bacteria") unname(profiles$phylum) else composition_inputs[[d]]$taxa
    if (d=="Bacteria") taxa[taxa=="Bacillota_I"] <- "Bacillota"
    z <- composition_reference$links[KO %in% colnames(ko)]
    link <- sparseMatrix(i=match(z$KO,colnames(ko)),j=match(z$Superpathway,groups),
                         x=z$weight,dims=c(ncol(ko),length(groups)))
    phylum <- sparseMatrix(i=seq_along(taxa),j=match(taxa,unique(taxa)),x=1)
    matrices <- list(Phylum=x%*%phylum, Superpathway=x%*%(ko%*%link))
    for (level in names(matrices)) {
      a <- as.matrix(matrices[[level]])
      stopifnot(all(rowSums(a)>0), all(is.finite(a)), all(a>=0))
      a <- a/rowSums(a)
      w <- 2*seq_len(n)-n-1
      avg <- sum(vapply(seq_len(ncol(a)),function(i) sum(sort(a[,i])*w),numeric(1)))/(n*(n-1))
      stats[[length(stats)+1L]] <- data.table(domain=d,level=level,specimens=n,
        pairs=choose(n,2),features=ncol(a),mean_BC=avg)
      path <- tempfile(tmpdir=tempdir(),fileext=".bin")
      writeBin(as.numeric(a),path,size=8,endian="little")
      files <- c(files,path)
    }
  }
  code <- r"-----(
import sys, os, numpy as np
from pathlib import Path
from scipy.spatial.distance import pdist, cdist
os.environ['CUDA_CACHE_DISABLE']='1'
kernel=None
try:
    vendor=Path(sys.executable).parent/'Lib'/'site-packages'/'nvidia'
    dlls=[os.add_dll_directory(str(p)) for p in vendor.glob('cuda_*/bin')] if os.name=='nt' else []
    import cupy as cp
    from cupy_backends.cuda.libs import nvrtc
    from cupy.cuda.function import Module
    if cp.cuda.runtime.getDeviceCount() and int(cp.cuda.Device().compute_capability)>=70:
        source=r'''
extern "C" __global__ void bray(const double* x, int n, int d, int st, int bins, int collect, unsigned long long* count,const long long* offset,double* res, double lower, double upper){
 int i=blockIdx.y+st;
 int j=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=n || j>=i)return;
 double a=0, b=0;
 for(int l=0;l<d;l++){
   double u=x[l*n+i],v=x[l*n+j];
   a+=fabs(u-v);
   b+=u+v;
 }
 double val=a/b;
 if(collect==2){
    double mn=val>=lower?val:2., mx=val<=upper?val:0.;
    unsigned mask=__activemask();
    for(int s=16;s>0;s>>=1){
       double a=__shfl_down_sync(mask,mn,s), b=__shfl_down_sync(mask,mx,s);
       if((threadIdx.x%32)+s<__popc(mask)){
          mn=fmin(mn,a);
          mx=fmax(mx,b);
       }
    }
    if(threadIdx.x%32==0){
       atomicMin(count,__double_as_longlong(mn)*1ULL);
       atomicMax(count+1,__double_as_longlong(mx)*1ULL);
    }
    return;
 }
 int k=val==0?0:(val>=1?bins+1:1+(int)(val*bins));
 if(collect && offset[k]<0) return;
 unsigned mask=__activemask();
 unsigned same=__match_any_sync(mask,k);
 int lane=threadIdx.x%32;
 int lead=__ffs(same)-1;
 unsigned long long spot=0;
 if(lane==lead) spot=atomicAdd(count+k,(unsigned long long)__popc(same));
 if(collect){
    spot=__shfl_sync(same,spot,lead);
    res[offset[k]+spot+__popc(same&((1u<<lane)-1))]=val;
 }
}
'''
        program=nvrtc.createProgram(source,'bray.cu',(),())
        nvrtc.compileProgram(program,('--gpu-architecture=sm_'+cp.cuda.Device().compute_capability,'--fmad=false'))
        module=Module()
        module.load(nvrtc.getCUBIN(program))
        nvrtc.destroyProgram(program)
        kernel=module.get_function('bray')
except (ImportError, OSError, RuntimeError):
    kernel=None

def box(x, bins=131072):
    n,d=x.shape
    pairs=n*(n-1)//2
    def blocks():
        for start in range(0,n,64):
            block=x[start:start+64]
            if start:
                yield cdist(block,x[:start],'braycurtis').ravel()
            yield pdist(block,'braycurtis')
    def codes(a):
        return np.where(a==0,0,np.where(a>=1,bins+1,1+(a*bins).astype(np.int64)))
    if kernel:
        data=cp.asarray(np.ascontiguousarray(x.T))
        def gpu(phase,offset=data,res=data,lo=0.,hi=1.):
            h=cp.asarray(np.zeros(bins+2,np.uint64) if phase!=2 else np.array([2.,0.]))
            for st in range(0,n,1024):
                m=min(1024,n-st)
                kernel(((st+m+255)//256,m,1),(256,1,1),
                       (data,np.int32(n),np.int32(d),np.int32(st),np.int32(bins),np.int32(phase),
                        h,offset,res,np.float64(lo),np.float64(hi)))
                cp.cuda.Stream.null.synchronize()
            return h.get()
        h=gpu(0).astype(np.int64)
    else:
        h=np.zeros(bins+2,np.int64)
        for a in blocks():
            h+=np.bincount(codes(a),minlength=h.size)
    assert h.sum()==pairs
    rank=(pairs-1)*np.array([.25,.50,.75])
    ranks=np.r_[np.floor(rank),np.ceil(rank)].astype(np.int64)
    cum=np.cumsum(h)
    cells=np.searchsorted(cum,ranks,side='right')
    chosen=set(cells)-{0,bins+1}
    off=np.full(h.size,-1,np.int64)
    size=0
    for c in chosen:
        off[c]=size
        size+=int(h[c])
    found={}
    if size:
        if kernel:
            dest=cp.empty(size,np.float64)
            h2=gpu(1,cp.asarray(off),dest)
            values=dest.get()
        else:
            h2=np.zeros_like(h)
            values=np.empty(size)
            for a in blocks():
                ix=codes(a)
                for c in chosen:
                    v=a[ix==c]
                    j=off[c]+h2[c]
                    values[j:j+len(v)]=v
                    h2[c]+=len(v)
        for c in chosen:
            assert h2[c]==h[c]
            rr=ranks[cells==c]-(cum[c]-h[c])
            v=values[off[c]:off[c]+h[c]]
            v.partition(rr)
            for i in rr:
                found[i+cum[c]-h[c]]=v[i]
    v=np.array([0. if c==0 else 1. if c==bins+1 else found[i] for i,c in zip(ranks,cells)])
    q=v[:3]+(rank-np.floor(rank))*(v[3:]-v[:3])
    span=1.5*(q[2]-q[0])
    lo,hi=q[0]-span,q[2]+span
    if kernel:
        low,high=gpu(2,lo=lo,hi=hi)
    else:
        low,high=2.,0.
        for a in blocks():
            low=min(low,a[a>=lo].min(initial=2.))
            high=max(high,a[a<=hi].max(initial=0.))
    return np.r_[low,q,high,h[0]]

for filename in sys.argv[2:]:
    a=np.fromfile(filename,dtype='<f8').reshape((int(sys.argv[1]),-1),order='F')
    assert np.allclose(a.sum(axis=1),1,rtol=0,atol=1e-12)
    s=a[:398]
    test=pdist(s,'braycurtis')
    q=np.quantile(test,[.25,.50,.75])
    span=1.5*(q[2]-q[0])
    expected=np.r_[min(test[test>=q[0]-span]),q,max(test[test<=q[2]+span]),sum(test==0)]
    np.testing.assert_allclose(box(s),expected,rtol=0,atol=1e-12)
    print(' '.join(format(v,'.17g') for v in box(a)))
)-----"
  values <- system2(python,c("-B","-X","utf8","-",n,shQuote(files)),input=code,stdout=TRUE)
  if (!is.null(attr(values,"status")) || length(values)!=4L) stop("Bray-Curtis calculation failed.")
  tab <- fread(text=paste(values,collapse="\n"),header=FALSE,
               col.names=c("whisker_low","Q1","median","Q3","whisker_high","zero_pairs"))
  ans <- cbind(rbindlist(stats),tab)
  stopifnot(all(ans$whisker_low>=0 & ans$whisker_high<=1),all(ans$zero_pairs<=ans$pairs))
  ans
}
resolution <- cached("resolution",c("profiles","samples","reference"),calculate_resolution,
                     list(pairs="unique",zeros=TRUE,type=7L,whisker=1.5),c("data.table","Matrix","digest"))

calculate_project_tests <- function() {
  ids <- composition_inputs$samples[!is.na(region), sample_key]
  stopifnot(identical(digest(ids, algo="sha256"), participants$key))
  people <- participants$index[!is.na(subject) & route %in% c("R1","R2") & confidence>=0.80 &
                               grepl("^PRJ[A-Z]+[0-9]+$",project)]
  setorder(people, project, subject, days, i, na.last=TRUE)
  people <- unique(people, by=c("project","subject"))
  people[, order_key:=vapply(ids[i], digest, character(1), algo="sha256", serialize=FALSE)]
  setorder(people, project, order_key)
  analyse <- function(people) {
    pairs <- people[, {
      odd <- seq_len(.N %/% 2L)*2L-1L
      .(first=i[odd], second=i[odd+1L])
    }, by=project]
    sel <- c(pairs$first,pairs$second)
    stopifnot(!anyDuplicated(sel), !anyNA(sel), all(sel %in% seq_along(ids)))
    bray <- function(mat) {
      a <- as.matrix(mat)
      stopifnot(all(is.finite(a)), all(a>=0), all(rowSums(a)>0))
      a <- a/rowSums(a)
      x <- a[seq_len(nrow(pairs)),,drop=FALSE]
      y <- a[nrow(pairs)+seq_len(nrow(pairs)),,drop=FALSE]
      rowSums(abs(x-y))/rowSums(x+y)
    }
    groups <- sort(unique(composition_reference$links$Superpathway))
    by_project <- rbindlist(lapply(domain_order, function(d) {
      ko <- composition_reference$copies[[d]]
      stopifnot(identical(rownames(profiles[[d]]),ids), identical(colnames(profiles[[d]]),rownames(ko)))
      x <- profiles[[d]][sel,,drop=FALSE]
      taxa <- if (d=="Bacteria") unname(profiles$phylum) else composition_inputs[[d]]$taxa
      if (d=="Bacteria") taxa[taxa=="Bacillota_I"] <- "Bacillota"
      z <- composition_reference$links[KO %in% colnames(ko)]
      link <- sparseMatrix(i=match(z$KO,colnames(ko)),j=match(z$Superpathway,groups),
                           x=z$weight,dims=c(ncol(ko),length(groups)))
      phylum <- sparseMatrix(i=seq_along(taxa),j=match(taxa,unique(taxa)),x=1)
      delta <- bray(x %*% (ko %*% link)) - bray(x %*% phylum)
      pairs[, .(domain=d, n_pairs=.N, delta_BC=median(delta[.I])), by=project]
    }))
    tests <- by_project[, {
      fit <- wilcox.test(delta_BC, mu=0, alternative="two.sided", exact=FALSE, correct=TRUE)
      n <- abs(delta_BC[delta_BC!=0])
      .(paired_participants=2L*sum(n_pairs), nonoverlapping_pairs=sum(n_pairs), projects=.N,
        projects_positive=sum(delta_BC>0), projects_negative=sum(delta_BC<0),
        zero_differences=sum(delta_BC==0), tied_abs_groups=sum(tabulate(match(n,unique(n)))>1L),
        median_delta_superpathway_minus_phylum=median(delta_BC), W_plus=unname(fit$statistic), P=fit$p.value)
    }, by=domain]
    tests[, q_BH:=p.adjust(P, method="BH")]
    tests[, significance:=fcase(q_BH<.0001,"****",q_BH<.001,"***",q_BH<.01,"**",q_BH<.05,"*",default="ns")]
    list(pairs=pairs, by_project=by_project, tests=tests)
  }
  main <- analyse(people)
  unique_ids <- people[, .N, by=subject][N==1L,subject]
  sensitivity <- analyse(people[subject %in% unique_ids])
  list(main=main, sensitivity=sensitivity)
}
project_tests <- cached("project_tests", c("profiles","samples","reference","participants"),
                        calculate_project_tests,
                        list(order="SHA256", contrast="Superpathway - Phylum", adjustment="BH",
                             R=as.character(getRversion())), c("data.table","Matrix","digest","stats"))

# S32-S33
calculate_genera <- function() {
  sets <- comp$ko_sets[mapped_to_selected_pathway & n_groups>0]
  common <- function(m) intersect(sets[module==m & domain=="Viruses",KO],
                                  sets[module==m & domain=="Bacteria",KO])
  kos <- sort(common("Age"))
  stopifnot(length(kos)==499L,setequal(kos,common("Region")))
  membership <- composition_reference$copies$Bacteria[,kos,drop=FALSE]>0
  ids <- rownames(membership)
  genus <- unname(profiles$genus[ids])
  phyla <- unique(data.table(genus=genus,phylum=unname(profiles$phylum[ids])))
  stopifnot(!anyNA(phyla),!anyDuplicated(phyla$genus),setequal(phyla$genus,gtdb$mapping$genus))
  hits <- rowsum(as.matrix(membership)*1L,genus)
  n <- as.integer(table(genus)[rownames(hits)])
  freq <- 100*hits/n
  names(n) <- rownames(freq)
  row_tree <- hclust(dist(t(freq)), method="ward.D2")
  col_tree <- hclust(dist(freq), method="ward.D2")
  row_group <- cutree(row_tree, k=5L)
  ro <- kos[row_tree$order]
  co <- rownames(freq)[col_tree$order]
  labels <- composition_reference$links[KO %in% kos,
     .(pathways=paste(sort(Superpathway),collapse=" | "),
       category=if (.N>1) "Multiple categories" else Superpathway),by=KO]
  major <- labels[category!="Multiple categories",.N,by=category][order(-N,category),head(category,7)]
  labels[!category %in% c(major,"Multiple categories"),category:="Other single categories"]
  category <- setNames(labels$category,labels$KO)
  classes <- c(major,"Multiple categories","Other single categories")
  phy <- ape::ladderize(ape::read.tree(text=gtdb$newick))
  topo <- ape::reorder.phylo(phy,"cladewise")
  leaves <- topo$edge[,2]
  genera <- topo$tip.label[leaves[leaves<=length(topo$tip.label)]]
  stopifnot(setequal(genera,co),sum(n)==228L,length(co)==109L,
            all(n[gtdb$mapping$genus]==gtdb$mapping$eligible_species))
  phylum <- setNames(phyla$phylum,phyla$genus)
  keep <- 2*hits>n
  counts <- t(rowsum(t(keep*1L),category[kos]))[genera,classes,drop=FALSE]
  stopifnot(all(rowSums(counts)==rowSums(keep)[genera]))
  carrier <- colSums(composition_reference$copies$Viruses[,kos,drop=FALSE]>0)
  age <- sets[domain=="Viruses" & module=="Age",setNames(n_groups,KO)]
  region <- sets[domain=="Viruses" & module=="Region",setNames(n_groups,KO)]
  tab <- data.table(KO=rep(ro,each=length(co)),genus=rep(co,length(ro)))
  tab[, ':='(KO_order=match(KO,ro),cluster=match(row_group[KO],unique(row_group[ro])),
             genus_order=match(genus,co),phylum=phylum[genus],species=n[genus],
             carriers=as.vector(hits[co,ro]),frequency_pct=as.vector(freq[co,ro]),
             KEGG_groups=labels$pathways[match(KO,labels$KO)],category=category[KO],
             viral_vOTUs=carrier[KO],viral_age_groups=age[KO],viral_regions=region[KO])]
  refs <- gtdb$mapping[match(genera,gtdb$mapping$genus),]
  by_genus <- data.table(tree_order=seq_along(genera),genus=genera,phylum=phylum[genera],
    n_species=n[genera],tree_species=refs$species,GTDB_accession=refs$accession,
    representative_rule=refs$selection,total_prevalent_KOs=rowSums(counts))
  by_genus <- cbind(by_genus,as.data.table(counts))
  stopifnot(!anyNA(tab),nrow(tab)==length(kos)*length(co),!anyDuplicated(tab[,.(KO,genus)]))
  list(rows=row_tree,cols=col_tree,order=ro,groups=row_group[ro],genera=co,phy=topo,
       frequency=freq[co,ro],category=category[ro],phylum=phylum,counts=counts,
       carrier_table=tab,summary=by_genus)
}
genus_data <- cached("genus",c("profiles","samples","reference","phylogeny"),calculate_genera,
                     list(threshold=0.5,k=5L,upstream=unname(tools::md5sum(cache_files[["composition"]]))),
                     c("Matrix","data.table","ape","digest"))

# Viral profiles
calculate_viral_tree <- function() {
  ids <- viral_tree$taxa
  tree <- ape::read.tree(text=viral_tree$newick)
  ko <- sort(genus_data$order)
  categories <- genus_data$category[ko]
  labels <- colnames(genus_data$counts)
  copies <- composition_reference$copies$Viruses
  original_tips <- tree$tip.label
  include <- intersect(original_tips,ids$tip)
  stopifnot(!anyDuplicated(ids$vOTU), setequal(ids$vOTU,rownames(copies)), length(ko)==499L,
            nrow(ids)==7016L, length(include)==6256L, all(rowSums(copies)>0))
  tree <- ape::ladderize(ape::keep.tip(tree, include))
  tree <- ape::reorder.phylo(tree,"cladewise")
  tips <- tree$edge[,2]
  order_tree <- tree$tip.label[tips[tips<=length(tree$tip.label)]]
  unplaced <- ids[!tip %in% order_tree][order(phylum, vOTU),tip]
  taxa <- ids[match(c(order_tree,unplaced),tip)]
  present <- (copies[taxa$vOTU,ko,drop=FALSE]>0)*1
  binary_cluster <- function(m) {
    n <- rowSums(m)
    x <- sqrt(outer(n,n,"+")-2*as.matrix(tcrossprod(m)))
    fastcluster::hclust(as.dist(x),method="ward.D2")
  }
  row_tree <- binary_cluster(t(present))
  col_tree <- binary_cluster(present)
  kk <- ko[row_tree$order]
  code <- cutree(row_tree,k=5L)[row_tree$order]
  block <- match(code,unique(code))
  v <- col_tree$order
  hits <- summary(present)
  positives <- data.table(vOTU=taxa$vOTU[hits$i], KO=ko[hits$j], display_order=hits$i,
                          vOTU_order=match(hits$i,v), KO_order=match(ko[hits$j],kk),
                          category=categories[hits$j])
  positives[,cluster:=block[KO_order]]
  setorder(positives,KO_order,vOTU_order)
  category_counts <- function(x) {
    out <- t(rowsum(t(as.matrix(x)*1L),categories))[ ,labels,drop=FALSE]
    stopifnot(all(rowSums(out)==rowSums(x)))
    out
  }
  counts <- category_counts(present)
  tip_table <- data.table(vOTU=taxa$vOTU, phylum=taxa$phylum,
                          on_UHGV_tree=taxa$tip %in% order_tree, display_order=seq_len(nrow(taxa)),
                          vOTU_order=match(seq_len(nrow(taxa)),v), total_shared_KOs=rowSums(counts))
  tip_table <- cbind(tip_table,as.data.table(counts))
  stopifnot(length(v)==7016L, nrow(positives)==11090L, uniqueN(positives$KO)==499L,
            !anyDuplicated(positives[,.(vOTU,KO)]),sum(counts)==nrow(positives),
            sum(rowSums(counts)>0)==5203L, !anyNA(tip_table), !anyNA(positives))
  list(phy=tree,counts=counts,rows=row_tree,cols=col_tree,block=block,
       categories=categories[kk],phylum=taxa$phylum,tips=tip_table,positive=positives)
}
viral_data <- cached("viral_tree",c("viral_tree","reference"),calculate_viral_tree,
                     list(k=5L,upstream=unname(tools::md5sum(cache_files[["genus"]]))),
                     c("Matrix","data.table","ape","fastcluster","digest"))

# Shared KOs
calculate_representatives <- function() {
  kos <- sort(genus_data$order)
  category <- genus_data$category[kos]
  species <- species_tree$mapping
  tr <- ape::read.tree(text=species_tree$newick)
  tr$tip.label <- species$species[match(tr$tip.label,species$tip)]
  tr <- ape::reorder.phylo(ape::ladderize(tr),"cladewise")
  ends <- tr$edge[,2]
  id <- tr$tip.label[ends[ends<=length(tr$tip.label)]]
  rb <- composition_reference$copies$Bacteria
  rv <- composition_reference$copies$Viruses
  stopifnot(setequal(id,rownames(rb)),length(id)==228L,!anyDuplicated(id))
  b <- (rb[id,kos,drop=FALSE]>0)*1
  v <- (rv[viral_data$tips$vOTU,kos,drop=FALSE]>0)*1
  z <- as.matrix(crossprod(b)+crossprod(v))
  ds <- as.dist(sqrt(outer(diag(z),diag(z),"+")-2*z))
  ht <- hclust(ds,method="ward.D2")
  hc <- hclust(dist(as.matrix(b)),method="ward.D2")
  ko <- kos[ht$order]
  code <- cutree(ht,k=5L)[ht$order]
  block <- match(code,unique(code))
  freq <- t(rowsum(t(as.matrix(b)),category))
  freq <- freq[,colnames(genus_data$counts),drop=FALSE]
  stopifnot(all(rowSums(freq)==rowSums(b)),all(colSums(b)>0),all(colSums(v)>0))
  map <- species[match(id,species$species),]
  tab <- data.table(species=id,genus=map$genus,phylum=unname(profiles$phylum[id]),
                    GTDB_accession=map$accession,display_order=seq_along(id),
                    species_order=match(seq_along(id),hc$order),total_shared_KOs=rowSums(b))
  hit <- summary(b)
  bt <- data.table(species=id[hit$i],KO=kos[hit$j],display_order=hit$i,
                   species_order=tab$species_order[hit$i],category=category[hit$j])
  vt <- copy(viral_data$positive)
  for (a in list(bt,vt)) {
    a[, KO_order:=match(KO,ko)]
    a[, cluster:=block[KO_order]]
  }
  setorder(bt,KO_order,species_order)
  setorder(vt,KO_order,vOTU_order)
  stopifnot(nrow(bt)==sum(b),nrow(vt)==sum(v),!anyNA(bt),!anyNA(vt),
            all(tabulate(vt$KO_order,499)==colSums(v)[ht$order]),
            all(tabulate(bt$KO_order,499)==colSums(b)[ht$order]))
  list(rows=ht,cols=hc,order=ko,block=block,categories=category[ko],phy=tr,
       counts=freq,bacteria=cbind(tab,as.data.table(freq)),b_positive=bt,v_positive=vt)
}
representatives <- cached("representatives",c("species_tree","reference","profiles"),
    calculate_representatives,list(k=5L,upstream=unname(tools::md5sum(cache_files[c("genus","viral_tree")]))),
    c("ape","Matrix","data.table","digest"))

# Infant Clade
calculate_clade <- function() {
  tr <- ape::read.tree(text=clade_reference$tree)
  tip <- tr$tip.label
  node <- ape::getMRCA(tr,c("vOTU-082918","vOTU-012385"))
  infant <- ape::extract.clade(tr,node)$tip.label
  stopifnot(length(tip)==1054L,length(infant)==34L,
    digest(paste(sort(infant),collapse="\n"),algo="sha256",serialize=FALSE)==
      "85309dd5f619779395e120f83188b0703ac8d0f2cdb05cc595064077afb048e0")
  a <- clade_reference$hosts
  j <- match(tip,a$uhgv_votu)
  stopifnot(!anyNA(j))
  lineage <- a$host_lineage_gtdb_r207[j]
  g <- ifelse(grepl(";g__[^;]+",lineage),sub(";.*$","",sub("^.*;g__","",lineage)),NA_character_)
  inside <- tip %in% infant
  bif <- g %in% "Bifidobacterium"
  x <- composition_reference$copies$Viruses[paste0("UHGV:",tip),,drop=FALSE]>0
  compare <- function(keep) {
    n1 <- sum(inside & keep)
    n2 <- sum(!inside & keep)
    left <- colSums(x[inside & keep,,drop=FALSE])
    right <- colSums(x[!inside & keep,,drop=FALSE])
    p <- mapply(function(a,b) {
      if (a+b==0 || a+b==n1+n2) return(1)
      fisher.test(matrix(c(a,n1-a,b,n2-b),2),alternative="two.sided")$p.value
    },left,right)
    data.table(KO=colnames(x),infant_carriers=left,infant_total=n1,
               other_carriers=right,other_total=n2,p=p,q_BH=p.adjust(p,"BH"))
  }
  agetab <- dcast(as.data.table(clade_reference$ages),vOTU~group,value.var="mean_relative_abundance_pct")
  sub <- clade_reference$subset
  carriers <- data.table(vOTU=tip,Infant_Clade=inside,predicted_host_genus=g,
    prediction_method=a$host_prediction_method[j],CheckV_quality=a$checkv_quality[j],
    age_subset=sub$subset[match(tip,sub$vOTU)],K13288=as.logical(x[,"K13288"]))
  carriers <- cbind(carriers,agetab[match(tip,vOTU),..ages])
  setnames(carriers,ages,paste0(ages,"_mean_pct"))
  tests <- rbindlist(list(All=compare(rep(TRUE,length(tip))),Bifidobacterium=compare(bif)),idcol="background")
  stopifnot(!anyNA(carriers$Infant_mean_pct),sum(inside & bif)==22L,nrow(tests)==2*ncol(x))
  list(carriers=carriers,tests=tests)
}
clade_data <- cached("clade",c("clade","reference"),calculate_clade,
                    list(ages=ages,tests="two-sided Fisher",correction="BH by background"),
                    c("Matrix","data.table","ape","digest"))

# Plot settings
fig_pt <- function(v) unit(v,"bigpts")
from_top <- function(v) unit(1,"npc")-fig_pt(v)
ink <- "#202020"
fig_text <- function(x,y,labels,size=9,align="left",face="plain",colour=ink,rot=0) {
  grid.text(labels,x=fig_pt(x),y=from_top(y),just=c(align,"centre"),rot=rot,
            gp=gpar(fontsize=size,fontface=face,col=colour,lineheight=1.00))
}
fig_rect <- function(x,y,w,h,fill,border=NA,lwd=.5) {
  grid.rect(fig_pt(x),from_top(y),fig_pt(w),fig_pt(h),just=c("left","top"),
            gp=gpar(fill=fill,col=border,lwd=lwd))
}
fig_line <- function(x1,y1,x2,y2,col=ink,lwd=.7,lty=1) {
  grid.segments(fig_pt(x1),from_top(y1),fig_pt(x2),from_top(y2),
                gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
}
panel_tag <- function(x,y,label) fig_text(x,y,label,13,face="bold",colour="black")
percent_scale <- function(v,expand) {
  if (!expand) return(v/100)
  (17/18)*pmin(v,10)/10 + (1/18)*pmax(v-10,0)/90
}

# A-B
plot_density <- function(domain_name) {
  z <- locations$cells[domain==domain_name]
  pairs <- locations$pairs[domain==domain_name]
  stopifnot(uniqueN(pairs$S1)==84L, setequal(pairs$S1,pairs$S2),
            !any(pairs$S1==pairs$S2), !anyDuplicated(pairs[,.(S1,S2)]),
            all(between(pairs$BC_taxonomic, 0, 1)), all(between(pairs$BC_functional, 0, 1)),
            sum(z$count)==nrow(pairs), nrow(pairs)==84L*83L)
  rx <- z$width[1] / 2
  ry <- z$height[1] / (2*sqrt(3))
  vertices <- data.frame(
    x=rep(z$x,each=6)+c(1,1,0,-1,-1,0)*rx,
    y=rep(z$y,each=6)+c(1,-1,-2,-1,1,2)*ry,
    cell=rep(seq_len(nrow(z)),each=6), count=rep(z$count,each=6))
  ggplot(vertices,aes(x=x,y=y,group=cell,fill=count)) +
    geom_polygon(colour=NA) +
    scale_fill_viridis_c(guide=guide_colourbar(display="rectangles",barwidth=fig_pt(8),barheight=fig_pt(67),
                            ticks.colour="white",nbin=256)) +
    scale_x_continuous(breaks=seq(0,1,.2),expand=expansion(mult=.035)) +
    scale_y_continuous(breaks=seq(0,1,.1),expand=expansion(mult=.035)) +
    xlab("compositional dissimilarity (Bray-Curtis)") +
    ylab("functional dissimilarity (Bray-Curtis)") +
    theme_bw() +
    theme(aspect.ratio=1.135,axis.title=element_text(size=10,colour="black"),
          axis.text=element_text(size=9,colour="black"),
          axis.ticks.length=fig_pt(2),panel.border=element_rect(linewidth=.34),
          panel.grid.major=element_line(colour="#E8E8E8",linewidth=.32),
          panel.grid.minor=element_line(colour="#EEEEEE",linewidth=.18),
          legend.title=element_text(size=8),legend.text=element_text(size=7.5),
          legend.margin=margin(0,0,0,0),legend.box.spacing=fig_pt(6),
          plot.margin=margin(3,2,2,6))
}

draw_scale <- function(x,y,width,expanded=FALSE,fontsize=9) {
  ticks <- if (expanded) c(0,2,4,6,8,10,100) else seq(0,100,by=25)
  positions <- x+width*percent_scale(ticks,expanded)
  fig_text(positions,y+ifelse(expanded & ticks==100,7,0),as.character(ticks),fontsize,"centre")
}
stack_bars <- function(frame,group_col,levels,x,y,width,step,height,expanded=FALSE) {
  a <- copy(frame)
  a[, group_row:=match(get(group_col),levels)]
  setorder(a,group_row,legend_order)
  a[, end:=cumsum(mean_percent),by=group_row]
  start <- x+width*percent_scale(a$end-a$mean_percent,expanded)
  finish <- x+width*percent_scale(a$end,expanded)
  top <- y+(a$group_row-1)*step
  visible <- finish>start
  fig_rect(start[visible],top[visible],(finish-start)[visible],height,a$color[visible])
  if (expanded) fig_line(x+width*17/18,y,x+width*17/18,y+(length(levels)-1)*step+height,
                     "#83888D",1.2,"11")
}
draw_legend <- function(labels,colors,x,y,rows,row_gap=10,size=8,italic=FALSE) {
  k <- seq_along(labels)-1L
  left <- x[1L+k%/%rows]
  top <- y+(k%%rows)*row_gap
  stopifnot(!anyNA(left),!anyNA(colors))
  fig_rect(left,top-3.4,6.8,6.8,colors)
  fig_text(left+9,top,labels,size,face=if (italic) "italic" else "plain")
}

# C-F
plot_age <- function(letter) {
  d <- copy(age_data[panel==letter])
  is_tax <- letter %in% c("C","E")
  zoom <- letter=="C"
  group <- c(C="Viral phyla", D="Viral functions", E="Bacterial taxa", F="Bacterial functions")
  d[, domain_label := unname(group[letter])]
  palette <- unique(d[order(legend_order),.(feature,color)])
  levels <- if (zoom) rev(palette$feature) else palette$feature
  d[, feature:=factor(feature,levels=levels)]
  setorder(d,age,-feature)
  zoom_scale <- function(u) 97*pmin(u,5)/5+3*pmax(u-5,0)/95
  d[,abundance:=mean_percent]
  if (zoom) d[,abundance:=diff(zoom_scale(c(0,cumsum(mean_percent)))),by=age]
  stopifnot(all(abs(d[,sum(abundance),by=age]$V1-100)<1e-8))
  ticks <- if (zoom) c(0:5,100) else seq(0,100,25)
  labels <- as.character(ticks)
  if (zoom) labels[length(ticks)] <- "100    "
  p <- ggplot(d,aes(age,abundance,fill=feature)) +
    geom_bar(stat="identity",width=.90) +
    scale_fill_manual(values=setNames(palette$color,palette$feature)) +
    facet_grid(~domain_label,scales="free_x") +
    scale_y_continuous(breaks=if(zoom) zoom_scale(ticks) else ticks,labels=labels,
                       limits=c(0,100.00001),expand=expansion(mult=.045)) +
    scale_x_discrete(expand=expansion(add=.56)) +
    labs(y=if(is_tax) "Relative abundance (%)" else "Relative KO abundance (%)",x=NULL) +
    theme_bw() +
    theme(plot.background=element_blank(),panel.background=element_blank(),panel.grid=element_blank(),
          panel.border=element_rect(colour="#555555",linewidth=.28,fill=NA),
          strip.background=element_rect(colour="#555555",linewidth=.28,fill="white"),
          strip.text=element_text(size=9,colour="black",margin=margin(3,1,3,1)),
          axis.title.y=element_text(size=9,colour="black",margin=margin(r=3)),
          axis.text.x=element_text(angle=45,hjust=1,vjust=1,size=8,colour="black"),
          axis.text.y=element_text(size=8,colour="black",margin=margin(r=2)),
          axis.ticks.length=fig_pt(2),axis.ticks=element_line(linewidth=.23),
          legend.position="none",plot.margin=margin(1,2,0,1))
  if (zoom) p <- p+geom_hline(yintercept=97,linetype="11",linewidth=.28,colour="#83888D")
  p
}

# G
panel_key <- function(x,y,letter,domain) {
  panel_tag(x,y,letter)
  fig_text(x+15,y,domain,10,face="bold",colour="black")
}

draw_ellipses <- function(domain_name,x,y) {
  a <- intersections[module=="Age" & domain==domain_name]
  if (domain_name=="Bacteria") {
    stopifnot(nrow(a)==1,a$shared_all)
    t <- seq(0,2*pi,length.out=601)
    grid.polygon(fig_pt(x+100*cos(t)),from_top(y-62*sin(t)),gp=gpar(col="black",fill="#33796F",lwd=.9))
    fig_text(x,y-5,format(a$kos,big.mark=","),11,"centre","bold","white")
    fig_text(x,y+7,"(100%)",9,"centre","bold","white")
    fig_text(x+c(-89,0,89,-89,0,89),y+c(-55,-72,-55,55,72,55),ages,8,"centre")
    return(invisible())
  }
  e <- matrix(c(-.0477728,-.1141095,1.22,.5022303,128.9242654,
    .1016301,-.237603,1.1091294,.6979216,169.8349847,
    .0568474,.0480516,1.1656165,.5969786,166.8546358,
    .2422763,.1795329,1.1409645,.6501379,41.3638438,
    -.0000004,-.0198111,1.2015067,.82,3.2323115,
    -.351657,.0000002,1.22,.8199858,76.0113864),6,5,byrow=TRUE)
  pos <- matrix(c(-.2634788,.034948,.3959606,.3135459,-.6978619,.2025952,
    -.8560468,.0022635,-.8140074,-.3356817,.1922721,.5367111,-1.0936655,-.0936094,
    .0486543,-.7615336,-.9630315,.2672914,-.5336786,-.4929543,.6244269,-.4902142,
    .2255927,.7116881,.4088347,-.6764685,.4702305,-.8567095,-.156328,.5442881,
    -.1101922,-.6180909,.6262613,.087107,.8583458,-.3392786,.5308083,-.2835306,
    -.6377038,.4796363),ncol=2,byrow=TRUE)
  theta <- e[,5]*pi/180
  inside <- function(i) {
    dx <- pos[,1]-e[i,1]; dy <- pos[,2]-e[i,2]
    ((dx*cos(theta[i])+dy*sin(theta[i]))/e[i,3])^2+
      ((dy*cos(theta[i])-dx*sin(theta[i]))/e[i,4])^2 < 1
  }
  label <- apply(sapply(1:6,inside),1,function(hit) paste(ages[hit],collapse="|"))
  stopifnot(!anyDuplicated(label),setequal(a$groups,label))
  n <- a$kos[match(label,a$groups)]
  scale <- 77
  t <- seq(0,2*pi,length.out=721)
  ring <- function(i) {
    u <- e[i,3]*cos(t); v <- e[i,4]*sin(t)
    cbind(e[i,1]+u*cos(theta[i])-v*sin(theta[i]),e[i,2]+u*sin(theta[i])+v*cos(theta[i]))
  }
  rings <- lapply(1:6,ring)
  boundary <- do.call(rbind,rings)
  for (i in 1:6) {
    dx <- boundary[,1]-e[i,1]; dy <- boundary[,2]-e[i,2]
    boundary <- boundary[((dx*cos(theta[i])+dy*sin(theta[i]))/e[i,3])^2+
                         ((dy*cos(theta[i])-dx*sin(theta[i]))/e[i,4])^2<=1.000001,,drop=FALSE]
  }
  hull <- chull(boundary)
  grid.polygon(fig_pt(x+scale*boundary[hull,1]),from_top(y-scale*boundary[hull,2]),
               gp=gpar(fill="#33796F",col=NA))
  for (xy in rings) grid.lines(fig_pt(x+scale*xy[,1]),from_top(y-scale*xy[,2]),gp=gpar(lwd=.7,col="black"))
  fig_text(x+scale*pos[,1],y-scale*pos[,2],n,8,"centre",colour=ifelse(a$shared_all[match(label,a$groups)],"white","black"))
  fig_text(x+scale*pos[1,1],y-scale*pos[1,2]+9,sprintf("(%.0f%%)",100*n[1]/sum(n)),7,"centre",colour="white")
  for (i in 1:6) {
    j <- which.max(rings[[i]][,1]^2+rings[[i]][,2]^2)
    end <- rings[[i]][j,]
    fig_text(x+end[1]*96,y-end[2]*88,ages[i],8,"centre")
  }
}

plot_viral_overlap <- function() {
  pdf(NULL, width=595/72, height=842/72)
  on.exit(dev.off())
  draw_ellipses("Viruses", 150, 728)
  grid.grab()
}

# H
plot_breadth <- function() {
  shown <- breadth[in_Figure6H==TRUE]
  pathways <- rev(shown$Superpathway)
  labels <- c("Metabolism of cofactors and vitamins"="Cofactors and vitamins",
              "Cellular community - prokaryotes"="Cellular community")
  axis_names <- pathways
  axis_names[pathways %in% names(labels)] <- labels[pathways[pathways %in% names(labels)]]
  pathway_boxplot_data <- rbindlist(lapply(domain_order,function(d) {
    tab <- melt(shown,id.vars="Superpathway",measure.vars=paste0(d,"_",ages,"_mean_pct"),
                value.name="relative_abundance")
    tab[,.(Pathway=factor(Superpathway,levels=pathways),Group=d,relative_abundance)]
  }))
  pathway_boxplot_data[,Group:=factor(Group,levels=c("Bacteria","Viruses"))]
  diff_path_KO <- melt(shown,id.vars="Superpathway",measure.vars=paste0("KOs_in_",2:6,"_age_groups"),
                       value.name="count")
  diff_path_KO[,Pathway:=factor(Superpathway,levels=pathways)]
  diff_path_KO[,breadth:=factor(sub("KOs_in_([2-6])_age_groups","\\1",variable),levels=2:6)]
  colours <- c(Bacteria="#754415",Viruses="#35978F")
  fills <- c("2"="#8C550A","3"="#DFC27D","4"="#FFFFFF","5"="#80CDC1","6"="#01665E")
  common <- theme_bw(base_size=8) +
    theme(panel.background=element_blank(),panel.grid=element_blank(),
          panel.border=element_rect(fill=NA,colour="#606060",linewidth=.25),
          legend.position="none",axis.title.y=element_blank(),
          axis.title.x=element_text(size=8,colour="black",margin=margin(b=5)),
          axis.text.x=element_text(size=7,colour="black",margin=margin(b=2)),
          axis.text.y=element_text(size=7.5,colour="black",margin=margin(r=2)),
          axis.ticks=element_line(linewidth=.2),axis.ticks.length=fig_pt(2),
          plot.margin=margin(1,2,1,1))
  boxes <- ggplot(pathway_boxplot_data,
                  aes(x=Pathway,y=relative_abundance,fill=Group,colour=Group)) +
    geom_boxplot(colour="black",linewidth=.1,outlier.colour=NA,
                 position=position_dodge(width=.75),width=.65) +
    geom_point(size=.1,stroke=.25,position=position_jitterdodge(
      jitter.width=.1,jitter.height=0,dodge.width=.75,seed=20261214)) +
    coord_flip() + scale_fill_manual(values=colours)+scale_colour_manual(values=colours) +
    scale_x_discrete(labels=axis_names,expand=expansion(add=.6)) +
    scale_y_continuous(position="right",breaks=seq(0,40,10),limits=c(0,40),
                       expand=expansion(mult=.045)) +
    labs(y="Relative abundance (%)")+common
  bars <- ggplot(diff_path_KO,aes(x=Pathway,y=count,fill=breadth)) +
    geom_bar(colour="black",linewidth=.1,stat="identity",position="fill") +
    coord_flip()+scale_fill_manual(values=fills) +
    scale_x_discrete(expand=expansion(add=.6)) +
    scale_y_continuous(position="right",breaks=(0:4)/4,labels=(0:4)*25,
                       expand=expansion(mult=.045)) +
    labs(y="Distribution of KOs (%)")+common+theme(axis.text.y=element_blank())
  draw <- function() {
    print(boxes,vp=viewport(x=fig_pt(390),y=from_top(697),width=fig_pt(205),height=fig_pt(176)))
    print(bars,vp=viewport(x=fig_pt(542),y=from_top(697),width=fig_pt(97),height=fig_pt(176)))
    fig_text(293,804,"Group",8,face="bold")
    for(i in 1:2) {
      x <- c(324,374)[i]
      fig_line(x-3,805,x+14,805,"black",.4)
      fig_rect(x,802,11,6,colours[domain_order[i]],"black",.4)
      fig_line(x+5.5,802,x+5.5,808,"black",.5)
      fig_text(x+16,805,domain_order[i],7.5)
    }
    fig_text(428,805,"Age groups per viral KO",7.4,face="bold")
    for (k in 1:5) {
      x <- 527+(k-1)*12
      fig_rect(x,801,12,8,fills[k],"black",.4)
      fig_text(x+6,815,names(fills)[k],7,"centre")
    }
  }
  recordGrob(draw(), list(draw = draw))
}

# S29
region_wrap <- c("Australia/\nNew Zealand","Central and\nSouthern Asia",
                 "Eastern and\nSouth-Eastern Asia","Latin America and\nthe Caribbean",
                 "Northern Africa and\nWestern Asia","Sub-Saharan Africa",
                 "Europe and\nNorthern America")
draw_geography <- function(path) {
  pdf(path,width=546/72,height=646/72,family="Helvetica",useDingbats=FALSE,timestamp=FALSE)
  on.exit(dev.off(),add=TRUE)
  grid.newpage()
  starts <- c(120,229,338,445)
  w <- 93
  labels <- c("Viral phyla","Bacterial taxa","Viral functions","Bacterial functions")
  for (i in seq_along(starts)) {
    x <- starts[i]
    panel_tag(x-6,8,LETTERS[i])
    fig_text(x+w/2+5,8,labels[i],8.4,"centre","bold")
    fig_text(x+w/2,21,if (i<3) "Relative abundance (%)" else "Relative KO abundance (%)",
        7.2,"centre")
    draw_scale(x,31,w,i==1L,7.2)
  }
  fig_text(0,8,"Region",9,face="bold")
  fig_text(96,11,"Country\ncode",7,"centre",face="bold")
  step <- 5.92
  top <- 43
  for (k in seq_along(regions)) {
    sub <- geo_data[region_id==regions[k]]
    sites <- unique(sub$country)
    hh <- length(sites)*step
    center <- top+hh/2-.35
    fig_rect(0,top,3,hh-.5,region_colours[k])
    fig_text(6,center,region_wrap[k],7.5)
    fig_text(96,top+(seq_along(sites)-.5)*step-.26,sites,7,"centre")
    for (i in 1:4) {
      stack_bars(sub[panel==LETTERS[i]],"country",sites,starts[i],top,w,step,step-.33,i==1L)
    }
    top <- top+hh+3.4
  }
  fig_text(0,top+7,"Viral phyla",8,face="bold")
  fig_text(83,top+7,"Bacterial taxa",8,face="bold")
  fig_text(180,top+7,"KEGG functional groups",8,face="bold")
  draw_legend(tax_order$Viruses,tax_colour$Viruses,0,top+19,6,9.3,7,TRUE)
  draw_legend(tax_order$Bacteria,tax_colour$Bacteria,83,top+19,7,9.3,7,TRUE)
  draw_legend(fn_labels[fn_order],fn_colour[fn_order],c(180,277,392),top+19,7,9.3,7)
}

# S30
draw_bacterial_supplement <- function(path) {
  pdf(path,width=546/72,height=220/72,family="Helvetica",useDingbats=FALSE,timestamp=FALSE)
  on.exit(dev.off(),add=TRUE)
  grid.newpage()
  draw_ellipses("Bacteria",273,110)
}

# Supplementary figures
genus_colors <- tax_colour$Bacteria
names(genus_colors)[names(genus_colors)=="Gammaproteobacteria"] <- "Pseudomonadota"
classes <- colnames(genus_data$counts)
class_colors <- c(fn_colour[classes[1:7]], "Multiple categories"="#7E719E", "Other single categories"="#898989")
class_names <- c("Replication and repair","Amino acid metabolism","Cofactors and vitamins",
                 "Carbohydrate metabolism","Signal transduction","Membrane transport",
                 "Cellular community - prokaryotes","Multiple categories","Other single categories")
start_art <- function(path,height) {
  pdf(path,width=546/72,height=height/72,family="Helvetica",useDingbats=FALSE,timestamp=FALSE)
  grid.newpage()
}
draw_resolution <- function(path) {
  start_art(path,389)
  on.exit(dev.off())
  pal <- c("#DC7063","#1AA6A6")
  for (i in 1:2) {
    d <- domain_order[i]
    s <- resolution[domain==d][match(c("Phylum","Superpathway"),level)]
    x <- 41+275*(i-1)
    y <- function(u) 354-313*u
    panel_tag(x-39,10,LETTERS[i])
    fig_text(x+110,11,d,11,"centre","bold","black")
    fig_rect(x,32,220,330,NA,"black",.65)
    fig_line(x+55,27,x+165,27,"black",.75)
    fig_line(x+c(55,165),27,x+c(55,165),30,"black",.75)
    fig_text(x+110,22,project_tests$main$tests[domain==d,significance],10,"centre","bold","black")
    ticks <- (0:5)/5
    fig_line(x-4,y(ticks),x,y(ticks),"black",.65)
    fig_text(x-7,y(ticks),sprintf("%.1f",ticks),9,"right",colour="black")
    fig_text(x-34,197,"Bray-Curtis dissimilarity",10,"centre",colour="black",rot=90)
    for (j in 1:2) {
      b <- x+c(55,165)[j]
      fig_line(b,y(s$whisker_low[j]),b,y(s$whisker_high[j]),"black",.7)
      fig_rect(b-28,y(s$Q3[j]),56,313*(s$Q3[j]-s$Q1[j]),pal[j],"black",.65)
      fig_line(b-28,y(s$median[j]),b+28,y(s$median[j]),"black",1.1)
      fig_line(b,362,b,366,"black",.7)
      fig_text(b,377,s$level[j],10,"centre",colour="black")
    }
  }
}
draw_hclust <- function(h,pos,base,span,side=FALSE) {
  n <- length(pos)
  center <- height <- numeric(2*n-1)
  center[h$order] <- pos
  height[seq_len(n)] <- base
  for(i in seq_len(n-1L)){
    a <- h$merge[i,]
    a <- ifelse(a<0,-a,n+a)
    center[n+i] <- mean(center[a])
    height[n+i] <- base-span*h$height[i]/max(h$height)
  }
  child <- as.vector(h$merge)
  child <- ifelse(child<0,-child,n+child)
  parent <- rep(n+seq_len(n-1L),2)
  x <- c(center[child],center[child])
  y <- c(height[child],height[parent])
  u <- c(center[child],center[parent])
  v <- rep(height[parent],2)
  if(side) fig_line(y,x,v,u,"#303030",.29) else fig_line(x,y,u,v,"#303030",if(n>1000) .07 else .35)
}
# S32-S33
phylum_strip <- function(x,y,width,phyla,palette) {
  run <- rle(unname(phyla))
  start <- cumsum(run$lengths)-run$lengths
  stopifnot(all(run$values %in% names(palette)))
  fig_rect(x+width*start,y,width*run$lengths,7,palette[run$values])
}

phylum_key <- function(x,y,label,palette,step,n=2L) {
  fig_text(x,y,label,9,face="bold",colour="black")
  nr <- ceiling(length(palette)/n)
  for (i in seq_along(palette)){
    xx <- x+step*((i-1)%/%nr)
    yy <- y+13+11*((i-1)%%nr)
    fig_rect(xx,yy-3.8,7.6,7.6,palette[i])
    fig_text(xx+10.5,yy,names(palette)[i],8,"left","italic","black")
  }
}

draw_frequency <- function(path) {
  start_art(path,556)
  on.exit(dev.off())
  a <- representatives
  b <- viral_data
  x <- c(44,272)
  span <- c(219,269)
  y <- 83
  h <- 343/length(a$order)
  yy <- y+(seq_along(a$block)-.5)*h+(a$block-1)*2.8
  draw_hclust(a$rows,yy,x[1]-11,31,TRUE)
  fig_rect(x[1]-9,yy-h/2,6,h+.03,class_colors[a$categories])
  pal <- viridisLite::viridis(2)
  for (i in 1:2) {
    bact <- i==1
    cols <- if (bact) a$cols else b$cols
    p <- if (bact) a$bacteria$phylum else b$tips$phylum
    if (bact) p[p=="Bacillota_I"] <- "Bacillota"
    colors <- if (bact) genus_colors else tax_colour$Viruses
    w <- span[i]/length(p)
    xx <- x[i]+(seq_along(p)-.5)*w
    panel_tag(x[i]-13,10,LETTERS[i])
    fig_text(x[i]+span[i]/2,11,c("Bacteria (228 species)","Viruses (7,016 vOTUs)")[i],
             10,"centre","bold","black")
    draw_hclust(cols,xx,y-11,49)
    phylum_strip(x[i],y-10,w,p[cols$order],colors)
    for (k in unique(a$block)) {
      ids <- which(a$block==k)
      fig_rect(x[i],min(yy[ids])-h/2,span[i],length(ids)*h,pal[1])
    }
    hit <- if (bact) a$b_positive else a$v_positive
    col <- if (bact) hit$species_order else hit$vOTU_order
    group <- cumsum(c(TRUE,diff(col)!=1L | diff(hit$KO_order)!=0L))
    start <- which(!duplicated(group))
    count <- tabulate(group)
    fig_rect(x[i]+(col[start]-1)*w,yy[hit$KO_order[start]]-h/2,w*count,h,pal[2])
  }
  fig_text(3,y-6,"Phylum",8,face="bold")
  phylum_key(3,453,"Bacterial phyla",genus_colors,102)
  phylum_key(229,453,"Viral phyla",tax_colour$Viruses,102)
  fig_text(455,453,"KO carriage",9,face="bold",colour="black")
  fig_rect(455,c(462,473),7.6,7.6,pal)
  fig_text(466,c(466,477),c("Absent","Present"),8)
  fig_text(3,511,"Superpathway",9,face="bold",colour="black")
  for (i in seq_along(class_names)) {
    left <- c(3,171,343)[(i-1)%/%3+1]
    top <- 524+11*((i-1)%%3)
    fig_rect(left,top-3.8,7.6,7.6,class_colors[i])
    fig_text(left+10.5,top,class_names[i],8,colour="black")
  }
}

draw_tree_counts <- function(path) {
  start_art(path,610)
  on.exit(dev.off())
  fig_text(5,318,"Number of KOs per representative",9.5,"centre",colour="black",rot=90)
  for(i in 1:2){
    bact <- i==1L
    data <- if (bact) representatives else viral_data
    tr <- data$phy
    n <- length(tr$tip.label)
    p <- if (bact) data$bacteria$phylum else data$tips$phylum
    if (bact) p[p=="Bacillota_I"] <- "Bacillota"
    colors <- if (bact) genus_colors else tax_colour$Viruses
    x <- c(35,300)[i]
    width <- c(231,240)[i]
    gap <- if (bact) 0 else 5
    step <- (width-gap)/length(p)
    edge <- x+n*step
    centers <- x+(seq_along(p)-.5)*step+gap*(seq_along(p)>n)
    panel_tag(x-17,10,LETTERS[i])
    fig_text(x+width/2,11,c("Bacteria (228 species)","Viruses (7,016 vOTUs)")[i],
             10,"centre","bold","black")
    fig_text(x+(edge-x)/2,27,c("GTDB phylogeny","UHGV phylogeny (6,256 vOTUs)")[i],8.5,"centre")
    if (!bact) fig_text(edge+gap+(width-gap-n*step)/2,58,"Off tree\n760",7.5,"centre")
    coord <- numeric(n+tr$Nnode)
    tips <- sub("^UHGV:","",rownames(data$counts)[seq_len(n)])
    stopifnot(setequal(tips,tr$tip.label))
    coord[match(tips,tr$tip.label)] <- centers[seq_len(n)]
    depth <- ape::node.depth.edgelength(tr)
    yy <- 36+50*depth/max(depth)
    children <- split(tr$edge[,2],tr$edge[,1])
    parents <- rev(unique(tr$edge[,1]))
    left <- right <- numeric(length(parents))
    for (j in seq_along(parents)) {
      node <- parents[j]
      extent <- range(coord[children[[as.character(node)]]])
      coord[node] <- mean(extent)
      left[j] <- extent[1]
      right[j] <- extent[2]
    }
    fig_line(left,yy[parents],right,yy[parents],"#181818",if (bact) .35 else .12)
    a <- tr$edge[,1]
    b <- tr$edge[,2]
    fig_line(coord[b],yy[a],coord[b],yy[b],"#181818",if (bact) .31 else .085)
    if (bact) fig_line(coord[seq_len(n)],yy[seq_len(n)],coord[seq_len(n)],88,"#C1C1C1",.22,"dotted")
    phylum_strip(x,89,step,p[seq_len(n)],colors)
    if (!bact) phylum_strip(edge+gap,89,step,p[-seq_len(n)],colors)
    fig_text(x-3,92,"Phylum",7.5,"right","bold")
    for (k in seq_along(classes)) {
      values <- data$counts[,k]
      y <- 114+(k-1)*48
      top <- max(pretty(c(0,max(values)),n=3))
      ticks <- unique(c(0,floor(top/2),top))
      fig_text(x,y-7,class_names[k],8.4,face="bold",colour="black")
      fig_line(x,y,x,y+31,"black",.5)
      fig_line(x,y+31,edge,y+31,"black",.5)
      if (!bact) fig_line(edge+gap,y+31,x+width,y+31,"black",.5)
      at <- y+31-31*ticks/top
      fig_line(x-2,at,x,at,"black",.5)
      fig_text(x-4,at,ticks,7,"right")
      for (ix in list(seq_len(n),which(seq_along(p)>n))) {
        if (!length(ix)) next
        rl <- rle(unname(values[ix]))
        first <- ix[1]+cumsum(rl$lengths)-rl$lengths
        ok <- rl$values>0
        h <- 31*rl$values[ok]/top
        fig_rect(centers[first[ok]]-step/2,y+31-h,step*rl$lengths[ok],h,class_colors[k])
      }
    }
    phylum_key(x,549,c("Bacterial phyla","Viral phyla")[i],colors,115)
  }
}

# Source data for Figures 6 and S29-S33
figure6_tables <- function() {
  bins <- copy(distance$cells)
  setnames(bins,c("unique_pairs","ordered_pairs","compositional_BC","functional_BC"),
           c("cell_unique_pairs","cell_ordered_pairs","compositional_BC_bin_center","functional_BC_bin_center"))
  totals <- copy(distance$summary)
  setnames(totals,c("unique_pairs","ordered_pairs"),c("total_unique_pairs","total_ordered_pairs"))
  by_sample <- merge(bins,totals,by="domain")
  distances <- rbindlist(list(country_pair=locations$pairs,sample_bin=by_sample),
                         idcol="record_type",use.names=TRUE,fill=TRUE)
  composition <- rbindlist(list(
    Age=age_data[,.(domain,panel,age,specimens,feature,mean_percent)],
    Geography=geo_data[,.(domain,panel,region_name,country,specimens,studies,feature,mean_percent)]),
    idcol="module",use.names=TRUE,fill=TRUE)
  setcolorder(composition,c("module","domain","panel","age","region_name","country",
                            "studies","specimens","feature","mean_percent"))

  ko <- comp$ko_sets[mapped_to_selected_pathway==TRUE,
                     .(module,domain,KO,n_groups,groups,shared_all,exclusive_to)]
  ko[,exact_intersection_size:=.N,by=.(module,domain,groups)]
  long_group <- function(x) {
    for (code in regions) x <- gsub(code,region_names[[code]],x,fixed=TRUE)
    x
  }
  ko[module=="Region", ':='(groups=long_group(groups),exclusive_to=long_group(exclusive_to))]
  keys <- representatives$order
  lookup <- genus_data$carrier_table[!duplicated(KO)]
  idx <- match(ko$KO,keys)
  ko[, ':='(shared_between_domains=!is.na(idx),heatmap_row=idx,
     cluster=representatives$block[idx],category=representatives$categories[idx],
     KEGG_groups=lookup$KEGG_groups[match(KO,lookup$KO)])]
  for (d in domain_order) {
    num <- colSums(composition_reference$copies[[d]]>0)
    ko[domain==d,n_carriers:=num[KO]]
  }

  tests <- project_tests$main$tests
  sensitivity <- copy(project_tests$sensitivity$tests)
  setnames(sensitivity,names(sensitivity)[-1],paste0("unique_ID_",names(sensitivity)[-1]))
  stats <- cbind(resolution,tests[match(resolution$domain,domain),-1,with=FALSE],
                 sensitivity[match(resolution$domain,domain),-1,with=FALSE])
  for (x in list(distances, composition, stats)) setnames(x, "specimens", "samples")

  b <- copy(representatives$bacteria)
  v <- copy(viral_data$tips)
  g <- copy(genus_data$summary)
  setnames(b,c("species","species_order"),c("representative","column_order"))
  setnames(v,c("vOTU","vOTU_order"),c("representative","column_order"))
  setnames(g,c("tree_order","n_species"),c("genus_tree_order","n_representatives"))
  b[, ':='(domain="Bacteria",n_representatives=1L)]
  v[, ':='(domain="Viruses",n_representatives=1L)]
  g[,domain:="Bacteria"]
  counts <- function(d,ids) as.matrix(composition_reference$copies[[d]][ids,keys]>0)*1L
  bac <- counts("Bacteria",b$representative)
  vir <- counts("Viruses",v$representative)
  gen <- rowsum(bac,b$genus)[g$genus,,drop=FALSE]
  stopifnot(all(rowSums(bac)==b$total_shared_KOs),all(rowSums(vir)==v$total_shared_KOs),
            all(rowSums(2*gen>g$n_representatives)==g$total_prevalent_KOs))
  tab <- rbindlist(list(species=b,vOTU=v,genus=g),idcol="unit",use.names=TRUE,fill=TRUE)
  tab[domain=="Bacteria" & phylum=="Bacillota_I",phylum:="Bacillota"]
  setcolorder(tab,c("unit","domain","representative","genus","phylum","n_representatives",
                    "GTDB_accession","on_UHGV_tree","display_order","column_order","genus_tree_order",
                    "tree_species","representative_rule","total_shared_KOs","total_prevalent_KOs",classes))
  carriers <- cbind(tab,as.data.table(rbind(bac,vir,gen)))
  list(distances,composition,ko,breadth,stats,carriers,clade_data$carriers,clade_data$tests)
}

# Export
render_figure6 <- function(figure) {
  stage <- tempfile("fig6-",tmpdir=output)
  if (!dir.create(stage)) stop("Could not prepare figure output")
  pdf(file.path(stage, figures[["main"]]),width=595/72,height=842/72,
      family="Helvetica",useDingbats=FALSE,timestamp=FALSE,title="Figure 6")
  tryCatch({
    grid.newpage()
    grid.draw(figure)
  }, finally=dev.off())
  draw_geography(file.path(stage, artwork[["S29"]]))
  draw_bacterial_supplement(file.path(stage, artwork[["S30"]]))

  draw_resolution(file.path(stage, artwork[["S31"]]))
  draw_frequency(file.path(stage, artwork[["S32"]]))
  draw_tree_counts(file.path(stage, artwork[["S33"]]))

  tables <- figure6_tables()
  for (i in seq_along(tables)) {
    file <- file.path(stage, table_files[i])
    fwrite(tables[[i]],file,sep="\t",quote=FALSE,na="NA")
    check <- fread(file,showProgress=FALSE)
    stopifnot(identical(dim(check),dim(tables[[i]])),identical(names(check),names(tables[[i]])))
  }
  writeLines(capture.output(sessionInfo()),file.path(stage, session_file),useBytes=TRUE)

  code <- r"-----(
from io import BytesIO
from pathlib import Path
import hashlib
import os
import platform
import sys
from datetime import datetime
import fitz
import reportlab
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

stage, archive, regular, bold = map(Path, sys.argv[1:5])
(main, s29, s30, s31, s32, s33, region_art, bacterial_art, scale_art, frequency_art,
 tree_art, session, *tables) = sys.argv[5:]
output = stage.parent
width, height = 595.3, 841.9
left, top, margin = 25, 52, 72.024
for family, font in (("TNR", regular), ("TNRbold", bold)):
    pdfmetrics.registerFont(TTFont(family, str(font)))

def lines(body):
    text = ""
    for word in body.split():
        trial = (text + " " + word).strip()
        if pdfmetrics.stringWidth(trial, "TNR", 10) > width-2*margin:
            yield text
            text = word
        else:
            text = trial
    if text:
        yield text

import csv
with (stage/tables[4]).open(encoding="utf-8",newline="") as f:
    test_rows = list(csv.DictReader(f, delimiter="\t"))
counts = {(int(r["nonoverlapping_pairs"]), int(r["projects"])) for r in test_rows}
assert len(counts) == 1
n_pairs, n_projects = counts.pop()
labels = {"****":"q < 0.0001","***":"q < 0.001","**":"q < 0.01","*":"q < 0.05","ns":"q >= 0.05"}
stars = {r["significance"] for r in test_rows}
key = ", ".join(s+label for s,label in labels.items() if s in stars)

captions = [
    (29, region_art, "Taxonomic and predicted functional composition of gut viruses and bacteria\nacross seven geographical regions, related to Figure 6",
     "(A and B) Taxonomic composition of gut viromes (A) and bacteriomes (B) across 84 countries "
     "(123,248 samples). "
     "Viral taxa are displayed at the phylum level. "
     "Gammaproteobacteria are displayed at the class level. "
     "The dashed line in (A) marks the change in scale at 10%.\n"
     "(C and D) Predicted functional composition of gut viromes (C) and bacteriomes (D). "
     "The 17 most abundant superpathways in each community are displayed separately, with the "
     "remainder grouped as “Others.” "
     "Bars show mean relative abundances by country.\n"
     "See also Table S33."),
    (30, bacterial_art, "Bacterial KEGG orthologs shared across six age groups, related to Figure 6",
     "The Venn diagram shows the overlap of bacterial KEGG orthologs (KOs) across six age groups. "
     "The green area represents the 3,085 KOs detected in all six groups (100%).\n"
     "See also Table S34."),
    (31, scale_art, "Taxonomic and functional dissimilarity between gut samples, related to Figure 6",
     "(A and B) Taxonomic and functional dissimilarity between gut metagenomic samples. "
     "Boxplots show pairwise Bray–Curtis dissimilarities across 123,248 samples based on phylum and "
     "KEGG superpathway profiles for viruses (A) and bacteria (B), including all 7,594,973,128 unique "
     "sample pairs. "
     "Center lines indicate medians, boxes span the interquartile range, and whiskers extend to the "
     "most extreme values within 1.5 interquartile ranges of the hinges. "
     "Asterisks indicate Benjamini–Hochberg-adjusted significance from two-sided Wilcoxon signed-rank "
     f"tests of median paired differences across {n_projects:,} BioProjects ({n_pairs:,} "
     f"non-overlapping participant pairs, {key}).\n"
     "See also Table S36."),
    (32, frequency_art, "Distribution of 499 shared KOs in gut bacterial and viral representatives, related to Figure 6",
     "(A and B) Clustering of 499 shared KOs in bacterial and viral reference genomes. "
     "The heatmaps show the distribution of individual KOs across bacterial and viral reference "
     "genomes. "
     "Columns represent 228 bacterial species (A) or 7,016 viral operational taxonomic units (vOTUs) "
     "(B). "
     "Yellow and purple indicate the presence and absence of a KO, respectively. "
     "Rows were clustered jointly and columns separately for bacteria and viruses using Euclidean "
     "distances and the ward.D2 method. "
     "Horizontal gaps separate five KO clusters. "
     "The left strip indicates KEGG superpathways, and the upper strips indicate phyla.\n"
     "See also Tables S34 and S37."),
    (33, tree_art, "Distribution of 499 shared KOs across bacterial and viral phylogenies, related to Figure 6",
     "(A and B) Functional landscape of 499 shared KOs in gut bacterial and viral genome "
     "representatives. "
     "Bar plots show the number of distinct KOs in each functional category for 228 bacterial species "
     "(A) and 7,016 vOTUs (B). "
     "KOs are grouped and color-coded based on their KEGG superpathways. "
     "KOs assigned to multiple categories are counted once in a separate track. "
     "Representatives are arranged according to their respective phylogenies. "
     "In (B), 6,256 vOTUs are ordered by the UHGV tree and the remaining 760 by phylum and identifier "
     "at right. "
     "The upper strips indicate phyla.\n"
     "See also Table S37."),
]
for number, filename, heading, body in captions:
    title_lines = f"Figure S{number}. {heading}".splitlines()
    title = " ".join(title_lines)
    with fitz.open(stage / filename) as src, fitz.open() as doc:
        assert len(src)==1 and not src[0].get_images()
        page = doc.new_page(width=width,height=height)
        size = src[0].rect
        bottom = top + (width-2*left)*size.height/size.width
        page.show_pdf_page(fitz.Rect(left,top,width-left,bottom),src,0)
        buf = BytesIO()
        c = canvas.Canvas(buf,pagesize=(width,height),invariant=1)
        y = height-bottom-(14 if len(title_lines)>1 else 24)
        c.setFont("TNRbold",10)
        for i, line in enumerate(title_lines):
            if pdfmetrics.stringWidth(line,"TNRbold",10)>width-2*margin:
                raise ValueError("Title too long for "+filename)
            c.drawString(margin,y-12*i,line)
        y -= 28
        c.setFont("TNR",10)
        for paragraph in body.splitlines():
            for line in lines(paragraph):
                if y<30:
                    raise ValueError(f"Caption below margin, S{number}: {y}")
                c.drawString(margin,y,line)
                y -= 12
        c.save()
        with fitz.open(stream=buf.getvalue(),filetype="pdf") as caption:
            page.show_pdf_page(page.rect,caption,0)
        doc.set_metadata({"title":title})
        dest = stage / {29: s29, 30: s30, 31: s31, 32: s32, 33: s33}[number]
        doc.save(dest,garbage=4,deflate=True,no_new_id=True)
    with fitz.open(dest) as check:
        text=check[0].get_text(clip=fitz.Rect(0,bottom+5,width,height))
        assert " ".join(text.split())==" ".join((title+" "+body).split())
        assert check[0].get_text().count(f"Figure S{number}. ")==1

with (stage / session).open("a",encoding="utf-8") as f:
    f.write(f"\nPython {platform.python_version()} | PyMuPDF {fitz.VersionBind} | ReportLab {reportlab.Version}\n")
names = [main, s29, s30, s31, s32, s33]
for name in names:
    file=stage/name
    with fitz.open(file) as doc:
        assert len(doc)==1 and file.stat().st_size>5000 and not doc[0].get_images()
        w,h=(595,842) if name == main else (width,height)
        assert abs(doc[0].rect.width-w)<.05 and abs(doc[0].rect.height-h)<.05
        paths = doc[0].get_drawings()
        if name == s31:
            assert doc[0].get_text().count("Superpathway") == 2
            assert sum(p["fill"] is not None for p in paths) >= 4
        else:
            assert len(paths) >= (1 if name == s30 else 15000 if name in (s32,s33) else 80)
        if any(not (doc[0].rect+(-.2,-.2,.2,.2)).contains(fitz.Rect(*word[:4]))
               for word in doc[0].get_text("words")):
            raise ValueError("Text exceeds page: "+name)

def md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()

names += tables + [session]
backup = archive / datetime.now().strftime("%Y%m%d-%H%M%S-%f")
replaced=[]
previous_session=None
try:
    for name in names:
        src,dest=stage/name,output/name
        expected=md5(src)
        if dest.exists():
            if md5(dest)==expected:
                src.unlink()
                continue
            if name == session:
                previous_session=dest.read_bytes()
            else:
                backup.mkdir(parents=True,exist_ok=True)
                os.replace(dest,backup/name)
        replaced.append(name)
        os.replace(src,dest)
        if md5(dest)!=expected:
            raise IOError("Output checksum mismatch: "+name)
except Exception:
    for name in reversed(replaced):
        if (output/name).exists():
            os.replace(output/name,stage/name)
        if name == session and previous_session is not None:
            (output/name).write_bytes(previous_session)
        elif (backup/name).exists():
            os.replace(backup/name,output/name)
    raise
for name in (region_art, bacterial_art, scale_art, frequency_art, tree_art):
    (stage/name).unlink()
stage.rmdir()
)-----"
  args <- c(stage, archive, fonts, figures, artwork, session_file, table_files)
  result <- system2(python, c("-B", "-X", "utf8", "-", shQuote(args)),
                    input=code,stdout=TRUE,stderr=TRUE)
  if (!is.null(attr(result,"status")) || dir.exists(stage)) {
    stop("Publication incomplete. Staged files: ",stage,"\n",paste(result,collapse="\n"))
  }
}

# Figure assembly
assemble_figure6 <- function(A, B, C, D, E, F, G, H) {
  density_panel <- function(p, letter, left) {
    print(p,vp=viewport(x=fig_pt(left+141),y=from_top(126),width=fig_pt(282),height=fig_pt(240)))
    panel_tag(left,11,letter)
  }
  age_panel <- function(p, letter, left) {
    print(p,vp=viewport(x=fig_pt(left+73),y=from_top(377),width=fig_pt(140),height=fig_pt(216)))
    panel_tag(left,277,letter)
  }
  draw <- function() {
    density_panel(A,"A",6)
    density_panel(B,"B",302)
    age_panel(C,"C",6)
    age_panel(D,"D",152)
    age_panel(E,"E",302)
    age_panel(F,"F",448)
    fig_text(c(10,99,202),505,c("Viral phyla","Bacterial taxa","KEGG functional groups"),9,face="bold")
    draw_legend(tax_order$Viruses,tax_colour$Viruses,10,520,6,10.6,8,TRUE)
    draw_legend(tax_order$Bacteria,tax_colour$Bacteria,99,520,7,10.6,8,TRUE)
    draw_legend(fn_labels[fn_order],fn_colour[fn_order],c(202,302,426),520,7,10.6,7)
    panel_key(6,612,"G","Viruses")
    grid.draw(G)
    panel_tag(279,612,"H")
    grid.draw(H)
  }
  recordGrob(draw(), list(draw = draw))
}

# Panels A-H
pA <- plot_density("Viruses")
pB <- plot_density("Bacteria")
pC <- plot_age("C")
pD <- plot_age("D")
pE <- plot_age("E")
pF <- plot_age("F")
pG <- plot_viral_overlap()
pH <- plot_breadth()

Figure6 <- assemble_figure6(pA, pB, pC, pD, pE, pF, pG, pH)
render_figure6(Figure6)
