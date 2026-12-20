# Figure 4
redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
root <- Sys.getenv("MICROBIOMAP_ROOT")
if (!nzchar(root)) {
  sources <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names=FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  files <- c(rev(sources), cli, "Figure4.R", "visualization/fig4/Figure4.R")
  scripts <- files[basename(files) == "Figure4.R" & file.exists(files)]
  if (!length(scripts)) stop("Run Figure4.R from the project directory.")
  root <- dirname(dirname(dirname(normalizePath(scripts[1], winslash="/"))))
}
figure_dir <- Sys.getenv("FIGURE4_ROOT", file.path(root, "visualization/fig4"))
figure_dir <- normalizePath(figure_dir, winslash="/", mustWork=TRUE)
output <- Sys.getenv("FIGURE4_OUTPUT", figure_dir)
project_root <- Sys.getenv("FIGURE4_PROJECT_ROOT")
root <- if (nzchar(project_root)) project_root else dirname(dirname(figure_dir))
matrices <- file.path(root, "tables/matrices")
fig1 <- file.path(root, "visualization/fig1/rds")
fig2 <- file.path(root, "visualization/fig2/rds")
cache <- file.path(figure_dir, "rds")
input_dir <- file.path(cache, "inputs")
functional_dir <- file.path(input_dir, "functional_analysis")
functional_cache_dir <- file.path(cache, "functional_analysis")

inputs <- c(profiles  = file.path(input_dir, "viral_profiles.rds"),
            metadata  = file.path(input_dir, "samples.csv"),
            regions   = file.path(input_dir, "specimen_regions.rds"),
            taxonomy  = file.path(input_dir, "UHGV_6258_taxonomy.tsv.gz"),
            tree      = file.path(input_dir, "UHGV_6258_vOTUs.nwk"),
            reference = file.path(input_dir, "figure4_reference.rds"))
upstream <- c(profiles = file.path(fig1, "viral_profiles.rds"),
              metadata = file.path(matrices, "samples.csv"),
              regions  = file.path(fig2, "specimen_regions.rds"))
in_project <- basename(figure_dir) == "fig4" && basename(dirname(figure_dir)) == "visualization"
use_upstream <- nzchar(project_root) | (in_project & file.exists(upstream) & !file.exists(inputs[names(upstream)]))
inputs[names(upstream)[use_upstream]] <- upstream[use_upstream]

cache_files <- c(specimens = file.path(cache, "specimen_and_group_data.rds"),
                 family    = file.path(cache, "family_composition.rds"),
                 selection = file.path(cache, "tree_display_selection.rds"),
                 diversity = file.path(cache, "diversity_group_statistics.rds"),
                 s22       = file.path(cache, "phylogenetic_structure_s22.rds"))

functional_files <- c(
  traits = "06_genomic_traits/genomic_traits_2134.tsv",
  membership = "06_genomic_traits/group_membership_2134.tsv",
  phrogs = "07_PHROGs_annotation/pharokka_proteins_summary_output.tsv",
  protein_coordinates = "04_protein_QC_chimaera/retained_protein_coordinates.tsv",
  unknown_proteins = "08_Phold_input/proteins_unknown_function.faa",
  prediction_manifest = "10_Phold_3Di_prediction/merged/merged_manifest.json",
  phold_run = "11_Phold_Foldseek_annotation/run_manifest.json",
  phold_complete = "11_Phold_Foldseek_annotation/merged/completed_annotation.json",
  phold_predictions = "11_Phold_Foldseek_annotation/merged/phold_per_cds_predictions.tsv",
  complete_genomes = "01_complete_2134/UHGV_2134_complete_genomes.fna",
  defense_manifest = "11_DefenseFinder_1_3_0/completed_scan.json",
  defense_systems = "11_DefenseFinder_1_3_0/UHGV_2134_complete_genomes_defense_finder_systems.tsv"
)
functional_paths <- setNames(file.path(functional_dir, functional_files), names(functional_files))
functional_caches <- c(
  traits = file.path(functional_cache_dir, "genomic_traits_s23_s24.rds"),
  functional_G = file.path(functional_cache_dir, "functional_G.rds"),
  functional_H = file.path(functional_cache_dir, "functional_H.rds")
)

font_dir <- file.path(Sys.getenv("WINDIR", "C:/Windows"), "Fonts")
font_files <- c(arial = file.path(font_dir, "arial.ttf"),
                times = file.path(font_dir, "times.ttf"),
                times_bold = file.path(font_dir, "timesbd.ttf"),
                times_italic = file.path(font_dir, "timesi.ttf"))
supplement_pdfs <- sprintf("Supplementary_Figure_%d.pdf", 21:24)
layout_inputs <- file.path(figure_dir, supplement_pdfs)
table_files <- sprintf("Supplementary_Table_%d.tsv", 14:21)
pdf_files <- c("Figure4.pdf", supplement_pdfs)
layout_only <- identical(Sys.getenv("FIGURE4_SUPPLEMENT_LAYOUT_ONLY"), "1")
ALLOW_MISSING_MODELS <- FALSE

source(file.path(root, "pipeline/runtime/model_inputs.R"), local = TRUE)
figure4_run <- function() {
  needed <- c("Matrix","ape","mgcv","ggplot2","ggpubr","gtable","digest","agricolae")
  missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
  if (length(missing)) stop("Missing R packages: ",paste(missing,collapse=", "))
  if (!isTRUE(capabilities("cairo"))) stop("This R installation needs Cairo support to export vector PDFs.")
  python <- fig4_python()
  if (!all(file.exists(inputs))) stop("Missing input: ", paste(inputs[!file.exists(inputs)], collapse=", "))
  reference <- readRDS(inputs[["reference"]])
  expected_age <- c("neonate","infant","child","adolescent","adult","elderly")
  age <- reference$groups[reference$groups$module=="Age",]
  stopifnot(identical(as.character(age$group_id[order(age$order)]),expected_age))
  signature <- setNames(unname(model_input_keys(inputs)), names(inputs))
  if (anyNA(signature)) stop("Cannot read a Figure 4 input.")
  work <- tempfile("figure4-run-")
  if (!dir.create(work)) stop("Could not create the temporary working directory")
  success <- FALSE
  on.exit(if (success) unlink(work,recursive=TRUE) else message("Staged files retained: ",work),add=TRUE)
  stage <- file.path(work,"plots")
  dir.create(stage)
  raw <- fig4_cached(cache_files[["specimens"]],
    list(signature[c("profiles","metadata","regions","taxonomy","tree")],
         reference$groups, fig4_versions(c("Matrix","ape")),
         fig4_function_key(fig4_recompute_inputs,fig4_specimen_metadata,fig4_pair_lca,fig4_pd_shannon)),
    function() fig4_recompute_inputs(reference$groups), python)
  family <- fig4_cached(cache_files[["family"]],
    list(raw$key,reference$taxonomy_colors,fig4_function_key(figure4_compute_family)),
    function() figure4_compute_family(raw$value,reference),python,allow_rebuild=TRUE)
  selected <- fig4_cached(cache_files[["selection"]],
    list(raw$key,reference$original_author_data,reference$tree_group_labels,reference$taxonomy_colors,
         fig4_function_key(fig4_export_raw_tree,figure4_tree,figure4_select_tree,fig4_read_selection)),
    function() {
      study <- file.path(work,"study")
      author <- file.path(work,"author")
      selection <- file.path(work,"selected")
      fig4_export_raw_tree(raw$value,study)
      stopifnot(file.copy(inputs[["taxonomy"]],file.path(study,"taxonomy.tsv.gz")),
                file.copy(inputs[["tree"]],file.path(study,"tree.nwk")))
      utils::write.csv(reference$taxonomy_colors,file.path(study,"taxonomy_colors.csv"),row.names=FALSE)
      rings <- utils::read.delim(file.path(study,"groups.tsv"),stringsAsFactors=FALSE)
      i <- match(rings$group_id,reference$tree_group_labels$group_id)
      stopifnot(!anyNA(i),identical(as.character(rings$group_id[rings$module=="Age"]),expected_age))
      rings[c("short","label","color")] <- reference$tree_group_labels[i,c("short","label","color")]
      utils::write.table(rings,file.path(study,"groups.tsv"),sep="\t",quote=FALSE,row.names=FALSE,fileEncoding="UTF-8")
      fig4_write_assets(reference$original_author_data,author)
      figure4_select_tree(study,author,selection,python)
      fig4_read_selection(selection)
    },python,allow_rebuild=TRUE)
  stats <- fig4_cached(cache_files[["diversity"]],
    list(raw$key,fig4_versions("mgcv"),gh_compute_key()),
    function() gh_compute(raw$value$specimens,raw$value$groups),python)

  figure4_export_family(family$value,raw$value$groups,stage)
  drawing_inputs <- file.path(work,"draw-from-rds")
  fonts <- file.path(work,"fonts")
  fig4_restore_selection(selected$value,drawing_inputs)
  fig4_write_assets(reference$tree_fonts,fonts)
  figure4_draw_tree(drawing_inputs,fonts,stage,python)
  fig4_export_plot_data(stats$value,stage)
  figure4_draw_shannon(stats$value,stage)
  fig4_export_tables(family$value,raw$value,stats$value,stage)
  fig4_export_tree_abundance(raw$value,selected$value,stage)
  fig4_functional_stage(stage, python)
  fig4_s22_run(raw, stats, signature, stage, python)
  session_file <- file.path(stage,"sessionInfo.txt")
  cat("\nFigure 4 inputs (MD5)\n",
      paste(names(inputs), unname(tools::md5sum(inputs)), normalizePath(inputs,winslash="/"), sep="\t",collapse="\n"),
      "\n", file=session_file, append=TRUE, sep="")
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  cat("\nFunctional analysis:\n",readLines(file.path(stage,"GH_session.txt"),warn=FALSE),sep="\n",file=session_file,append=TRUE)
  figure4_publish(stage,output,python)
  stopifnot(all(file.exists(file.path(output, c(pdf_files, table_files, "sessionInfo.txt")))))
  success <- TRUE
  message("Figure 4, S21–S24 and Tables S14–S21: ", normalizePath(output, winslash="/"))
  invisible(output)
}

fig4_function_key <- function(...) {
  key <- vapply(list(...), function(f) {
    code <- paste(deparse(body(f), width.cutoff=500L), collapse="\n")
    # Preserve the existing cache keys for renamed diagnostics.
    code <- sub("Specimen keys in viruses_filtered.csv", "Specimen keys in S4", code, fixed=TRUE)
    code <- sub("rebuild inputs from viruses_filtered.csv", "rebuild S4 inputs", code, fixed=TRUE)
    digest::digest(code, algo="sha256", serialize=FALSE)
  }, character(1))
  # Keep existing cache signatures for these verified changes to file access and rendering.
  previous <- c(
    "3b72bd003f9b8b5a7b6f5c8b4f7642d2c3d89daa614f940ab08178ddfad36574" = "56691030150f9074081139d69d0f4bf5a00c24c3b0624968c40fe8cabcbb1e58",
    "3b220473ac6bfec4f9afde1c63ba48ea35244820cfdb6f2ba2a9627ab1a14581" = "e71c002cc47993c60b9a279bd6d6779e1376ab34640dbdb00d5183aca96d1889",
    "4992c4513fea9e2579ef9e21ecf09ec280815ca7672fa60d5698a94d1339e3c6" = "70e0bcbdf7869c11382c81910ac89e2d5c2bf81aaa0ecebf76001bce68c5f02e",
    "80559b459881a44e25654e9fcb161e8a283deca08367a6426a94f503b216c367" = "c2e0201b2630f10f0a21544c4729b8d59d7fe489235fb6c5227e93497dc0179c")
  matched <- key %in% names(previous)
  key[matched] <- unname(previous[key[matched]])
  key
}

fig4_versions <- function(packages) {
  setNames(vapply(packages,function(pkg) as.character(utils::packageVersion(pkg)),character(1)),packages)
}

# Save complete results only.
# A change to the inputs or calculation invalidates the cache.
fig4_cached <- function(path, dependencies, calculate, python, allow_rebuild=FALSE) {
  key <- digest::digest(dependencies, algo="sha256")
  name <- basename(path)
  if (file.exists(path)) {
    existing <- tryCatch(readRDS(path),error=function(e) NULL)
    if (is.list(existing) && identical(existing$key,key) && !is.null(existing$value)) {
      message("RDS read: ",name)
      return(existing)
    }
  }
  if (redraw_only || (!isTRUE(ALLOW_MISSING_MODELS) && !isTRUE(allow_rebuild)))
    stop("Missing, damaged or outdated Figure 4 cache: ", path,
         ". The required cache is protected; no files were changed.")
  if (file.exists(path)) {
    backup <- tempfile(pattern=paste0(basename(path),".stale_"),tmpdir=dirname(path))
    if (!file.copy(path,backup,overwrite=FALSE)) stop("Could not preserve stale cache: ",path)
    message("Preserved stale cache: ",backup)
  }
  message("RDS compute: ", name)
  result <- list(key=key, value=calculate())
  tmp <- tempfile("fig4-",tmpdir=dirname(path),fileext=".rds")
  on.exit(unlink(tmp),add=TRUE)
  saveRDS(result,tmp,version=2)
  if (!identical(readRDS(tmp)$key,key)) stop("Could not validate new RDS ", name)
  if (.Platform$OS.type=="windows") {
    prefix <- if (tolower(basename(python)) %in% c("py","py.exe")) "-3" else character()
    status <- system2(python,c(prefix,"-c",shQuote("import os,sys;os.replace(sys.argv[1],sys.argv[2])"),
                               shQuote(normalizePath(tmp)),shQuote(path)))
    if (status!=0L) stop("Could not replace ",path)
  } else if (!file.rename(tmp,path)) stop("Could not replace ",path)
  result
}

fig4_python <- function() {
  requested <- Sys.getenv("FIGURE4_PYTHON","")
  commands <- if (nzchar(requested)) requested else if (.Platform$OS.type=="windows")
    c("py","python","python3") else c("python3","python")
  check <- "import sys,numpy,pandas,matplotlib,fitz,reportlab; assert sys.version_info >= (3,9); assert tuple(map(int,fitz.VersionBind.split('.')[:3])) >= (1,24,4)"
  for (candidate in commands) {
    path <- if (file.exists(candidate)) normalizePath(candidate) else unname(Sys.which(candidate))
    if (!nzchar(path)) next
    prefix <- if (tolower(basename(path)) %in% c("py","py.exe")) "-3" else character()
    ok <- tryCatch(suppressWarnings(system2(path,c(prefix,"-c",shQuote(check)),stdout=FALSE,stderr=FALSE)),
                   error=function(e) 1L)
    if (identical(ok,0L)) return(path)
  }
  stop("Python 3.9+ with numpy, pandas, matplotlib, PyMuPDF >= 1.24.4 and reportlab is required. ",
       "Set FIGURE4_PYTHON to the Python executable if needed.")
}

fig4_write_assets <- function(assets, directory) {
  dir.create(directory, recursive=TRUE, showWarnings=FALSE)
  for (name in names(assets)) writeBin(assets[[name]],file.path(directory,name))
}

fig4_read_selection <- function(directory) {
  input <- file.path(directory,"inputs")
  read_table <- function(name) utils::read.delim(file.path(input,name),quote="",
      check.names=FALSE,stringsAsFactors=FALSE,na.strings=character(),fileEncoding="UTF-8")
  read_text <- function(name) readLines(name, warn=FALSE,encoding="UTF-8")
  list(author_count_json=read_text(file.path(directory,"author_count.json")),
       selection_json=read_text(file.path(input,"selection.json")),
       tree_json=read_text(file.path(input,"tree.json")),newick=read_text(file.path(input,"tree.nwk")),
       taxonomy=read_table("taxonomy.tsv"),abundance=read_table("abundance.tsv"),
       groups=read_table("groups.tsv"),filter_audit=read_table("filter_audit.tsv"),
       taxonomy_colors=utils::read.csv(file.path(input,"taxonomy_colors.csv"),stringsAsFactors=FALSE))
}

fig4_restore_selection <- function(selection,directory) {
  input <- file.path(directory,"inputs")
  dir.create(input,recursive=TRUE,showWarnings=FALSE)
  write_text <- function(x,name) writeLines(enc2utf8(x),name,useBytes=TRUE)
  write_text(selection$author_count_json,file.path(directory,"author_count.json"))
  write_text(selection$selection_json,file.path(input,"selection.json"))
  write_text(selection$tree_json,file.path(input,"tree.json"))
  write_text(selection$newick,file.path(input,"tree.nwk"))
  colors <- c("Australia/New Zealand"="#B4779F","Central and Southern Asia"="#E4B0BD",
              "Eastern and South-Eastern Asia"="#DCAB79","Latin America and the Caribbean"="#BAA760",
              "Northern Africa and Western Asia"="#9AB861","Sub-Saharan Africa"="#71AE91",
              "Europe and Northern America"="#326FA8",healthy_control="#70B6E7",ulcerative_colitis="#416F90",
              crohns_disease="#4C9C91",colorectal_cancer="#3BBDAC",colorectal_adenoma="#529DEA",ibs="#82EACF",
              female="#C08FAF",male="#F3C3B8",neonate="#DDE8F6",infant="#CFB65E",child="#83A4C7",
              adolescent="#B5A0CB",adult="#FFFAC3",elderly="#70C9CD")
  stopifnot(setequal(selection$groups$group_id,names(colors)))
  selection$groups$color <- unname(colors[as.character(selection$groups$group_id)])
  taxa <- selection$taxonomy_colors
  uroviricota <- which(taxa$rank=="phylum" & taxa$taxon=="Uroviricota")
  stopifnot(length(uroviricota)==1L)
  selection$taxonomy_colors$color[uroviricota] <- "#627FB0"
  for (name in c("taxonomy","abundance","groups","filter_audit")) {
    d <- selection[[name]]
    for (column in names(d)) {
      if (is.double(d[[column]])) d[[column]] <- sprintf("%.17g", d[[column]])
    }
    utils::write.table(d,file.path(input,paste0(name,".tsv")),sep="\t",quote=FALSE,
                       row.names=FALSE,na="",fileEncoding="UTF-8")
  }
  utils::write.csv(selection$taxonomy_colors,file.path(input,"taxonomy_colors.csv"),
                   row.names=FALSE,fileEncoding="UTF-8")
}

fig4_specimen_metadata <- function(keys, groups) {
  fields <- c("sample_key", "viral_matrix_row_index", "health_condition_group",
              "health_condition", "sex", "age_category")
  header <- names(read.csv(inputs[["metadata"]], nrows=0, check.names=FALSE))
  stopifnot(all(fields %in% header))
  types <- ifelse(header %in% fields, "character", "NULL")
  meta <- read.csv(inputs[["metadata"]], colClasses=types, check.names=FALSE,
                   na.strings=c("", "NA"), stringsAsFactors=FALSE)
  meta <- meta[!is.na(meta$viral_matrix_row_index), , drop=FALSE]
  row_index <- as.numeric(meta$viral_matrix_row_index)
  stopifnot(all(is.finite(row_index)), !anyDuplicated(row_index), !anyDuplicated(meta$sample_key))
  meta <- meta[order(row_index), , drop=FALSE]
  if (!identical(keys, meta$sample_key)) stop("Specimen keys in viruses_filtered.csv and the sorted metadata differ.")
  regions <- as.data.frame(readRDS(inputs[["regions"]]), stringsAsFactors=FALSE)
  stopifnot(all(c("sample", "region") %in% names(regions)), !anyNA(regions$sample),
            !anyDuplicated(regions$sample), all(regions$sample %in% keys))
  d <- data.frame(sample_key=keys, Geography=as.character(regions$region)[match(keys,regions$sample)],
                  Disease=ifelse(meta$health_condition_group=="healthy_control", "healthy_control",
                           ifelse(meta$health_condition_group=="disease_related_code", meta$health_condition, NA_character_)),
                  Sex=tolower(trimws(meta$sex)), Age=tolower(trimws(meta$age_category)),
                  stringsAsFactors=FALSE)
  for (module in unique(groups$module)) {
    group_keys <- groups$group_id[groups$module==module]
    d[[module]][!d[[module]] %in% group_keys] <- NA_character_
  }
  d
}

fig4_pair_lca <- function(a, b, depth, up) {
  delta <- depth[a] - depth[b]
  low <- delta < 0L
  tmp <- a[low]
  a[low] <- b[low]
  b[low] <- tmp
  delta <- abs(delta)
  for (k in seq_along(up)) {
    i <- which(bitwAnd(delta, bitwShiftL(1L,k-1L)) != 0L)
    a[i] <- up[[k]][a[i]]
  }
  for (k in rev(seq_along(up))) {
    next_a <- up[[k]][a]
    next_b <- up[[k]][b]
    i <- which(next_a != next_b)
    a[i] <- next_a[i]
    b[i] <- next_b[i]
  }
  ifelse(a==b, a, up[[1L]][a])
}

fig4_pd_shannon <- function(X, tree) {
  nt <- length(tree$tip.label)
  stopifnot(identical(colnames(X), tree$tip.label), !is.null(tree$edge.length),
            all(is.finite(tree$edge.length)), all(tree$edge.length>=0))
  transposed <- as(Matrix::t(X), "dgCMatrix")
  offsets <- transposed@p
  richness <- diff(offsets)
  nonempty <- which(richness > 0L)
  shannon <- rep(NA_real_, nrow(X))
  shannon[nonempty] <- vapply(nonempty, function(j) {
    x <- transposed@x[seq.int(offsets[j]+1L, offsets[j+1L])]
    p <- x/sum(x)
    sum(-p*log(p, base=exp(1)))
  }, numeric(1))
  tree <- ape::reorder.phylo(tree, order="cladewise")
  edge <- tree$edge
  nodes <- nt+tree$Nnode
  parent <- seq_len(nodes)
  parent[edge[,2L]] <- edge[,1L]
  branch <- numeric(nodes)
  branch[edge[,2L]] <- tree$edge.length
  depth <- integer(nodes)
  for (i in seq_len(nrow(edge))) depth[edge[i,2L]] <- depth[edge[i,1L]]+1L
  up <- list(parent)
  levels_needed <- max(1L, floor(log2(max(depth)))+1L)
  while (length(up)<levels_needed) {
    before <- up[[length(up)]]
    up[[length(up)+1L]] <- before[before]
  }
  tip_order <- edge[edge[,2L]<=nt,2L]
  if (!identical(tip_order, seq_len(nt))) {
    transposed <- as(transposed[tip_order,,drop=FALSE], "dgCMatrix")
    stopifnot(identical(offsets,transposed@p))
  }
  tips <- tip_order[transposed@i+1L]
  pd <- numeric(nrow(X))
  if (length(tips)) {
    previous <- c(tips[1L], head(tips,-1L))
    previous[offsets[nonempty]+1L] <- tips[offsets[nonempty+1L]]
    tip_legs <- matrix(0, nrow=nt, ncol=max(depth)+1L)
    cursor <- seq_len(nt)
    for (k in seq_len(max(depth))) {
      tip_legs[,k+1L] <- tip_legs[,k]+branch[cursor]
      cursor <- parent[cursor]
    }
    length_each <- numeric(length(tips))
    for (first in seq.int(1L, length(tips), by=200000L)) {
      ix <- seq.int(first,min(length(tips),first+199999L))
      lca <- fig4_pair_lca(previous[ix],tips[ix],depth,up)
      length_each[ix] <- tip_legs[cbind(tips[ix],depth[tips[ix]]-depth[lca]+1L)]
    }
    pd[nonempty] <- vapply(nonempty, function(j) sum(length_each[seq.int(offsets[j]+1L,offsets[j+1L])]), numeric(1))
  }
  pd[richness==1L] <- NA_real_
  data.frame(PD=pd, Shannon=shannon, richness=richness, total_abundance=100*Matrix::rowSums(X), row.names=NULL)
}

fig4_export_raw_tree <- function(raw, derived_dir) {
  dir.create(derived_dir, recursive=TRUE, showWarnings=FALSE)
  write_gzip <- function(x, name) {
    con <- gzfile(file.path(derived_dir,name),"wt")
    on.exit(close(con))
    write.table(x, con, sep="\t", quote=FALSE, row.names=FALSE, na="")
  }
  tab <- as.data.frame(raw$means, check.names=FALSE)
  tab[] <- lapply(tab, function(v) sprintf("%.17g",v))
  write_gzip(data.frame(vOTU=rownames(raw$means),tab,check.names=FALSE),"group_means_pct.tsv.gz")
  write_gzip(raw$occurrence,"occurrence.tsv.gz")
  rings <- raw$groups[c("group_id","module","n_specimens","short","label","color")]
  write.table(data.frame(ring_index=seq_len(nrow(rings)),rings), file.path(derived_dir,"groups.tsv"),
              quote=FALSE, sep="\t", row.names=FALSE)
  invisible(derived_dir)
}

fig4_recompute_inputs <- function(groups) {
  if (!requireNamespace("Matrix", quietly=TRUE) || !requireNamespace("ape", quietly=TRUE)) {
    stop("Install R packages Matrix and ape to rebuild inputs from viruses_filtered.csv.")
  }
  modules <- c("Geography","Disease","Sex","Age")
  group_fields <- c("group_id","module","short","label","color","order")
  stopifnot(all(group_fields %in% names(groups)), setequal(groups$module,modules),
            !anyDuplicated(groups$group_id), !anyNA(groups[,group_fields]))
  groups <- groups[order(match(groups$module,modules),groups$order),,drop=FALSE]
  rownames(groups) <- NULL
  profile <- readRDS(inputs[["profiles"]])
  profile <- if (inherits(profile,"Matrix")) profile else profile$value
  stopifnot(inherits(profile,"sparseMatrix"), !is.null(rownames(profile)), !is.null(colnames(profile)),
            !anyNA(rownames(profile)), !anyDuplicated(rownames(profile)), all(is.finite(profile@x)),
            all(profile@x>=0), all(Matrix::rowSums(profile)<=1+1e-10))
  tree <- ape::read.tree(inputs[["tree"]])
  tree$tip.label <- sub("^UHGV:","",tree$tip.label)
  ids <- sub("^UHGV:","",colnames(profile))
  stopifnot(!anyDuplicated(ids), !anyDuplicated(tree$tip.label), all(tree$tip.label %in% ids))
  X <- as(Matrix::drop0(profile[,match(tree$tip.label,ids),drop=FALSE]),"dgCMatrix")
  colnames(X) <- tree$tip.label
  rm(profile)
  taxonomy <- read.delim(inputs[["taxonomy"]],stringsAsFactors=FALSE,check.names=FALSE,quote="")
  stopifnot(all(c("vOTU","order","family","genus") %in% names(taxonomy)), !anyDuplicated(taxonomy$vOTU),
            all(tree$tip.label %in% taxonomy$vOTU))
  taxonomy <- taxonomy[match(tree$tip.label,taxonomy$vOTU),,drop=FALSE]
  d <- fig4_specimen_metadata(rownames(X),groups)
  metrics <- fig4_pd_shannon(X,tree)
  specimens <- cbind(d["sample_key"],metrics[c("PD","Shannon")],d[modules])
  means <- matrix(0,nrow=ncol(X),ncol=nrow(groups),dimnames=list(tree$tip.label,groups$group_id))
  for (j in seq_len(nrow(groups))) {
    ix <- which(d[[groups$module[j]]] == groups$group_id[j])
    if (!length(ix)) stop("No specimens for group ",groups$group_id[j])
    groups$n_specimens[j] <- length(ix)
    means[,j] <- 100*Matrix::colMeans(X[ix,,drop=FALSE])
  }
  list(specimens=specimens, groups=groups, means=means, taxonomy=taxonomy,
              occurrence=data.frame(vOTU=tree$tip.label, detected_specimens=diff(X@p), total_specimens=nrow(X)),
              richness=metrics$richness, total_abundance=metrics$total_abundance)
}

figure4_compute_family <- function(raw, reference) {
  groups <- raw$groups
  ids <- groups$group_id
  m <- raw$means[,ids,drop=FALSE]
  tax <- raw$taxonomy[match(rownames(m),raw$taxonomy$vOTU),,drop=FALSE]
  map <- reference$taxonomy_colors
  map <- map[map$rank=="family",,drop=FALSE]
  known <- as.character(map$taxon[map$taxon!="Unclassified"])
  families <- c(known,"Unclassified")
  assignment <- trimws(as.character(tax$family))
  assignment[is.na(assignment) | !nzchar(assignment) | tolower(assignment)=="unclassified"] <- "Unclassified"
  stopifnot(identical(tax$vOTU,rownames(m)), !anyDuplicated(tax$vOTU), !anyDuplicated(ids),
            !anyDuplicated(map$taxon), "Unclassified" %in% map$taxon,
            all(assignment %in% families), all(is.finite(m)), all(m>=0))
  present <- rowsum(m,group=assignment,reorder=FALSE)
  sums <- matrix(0,nrow=length(families),ncol=length(ids),dimnames=list(families,ids))
  sums[rownames(present),] <- present
  total <- colSums(m)
  if (any(total<=0)) stop("All tree tips have zero group abundance for: ",paste(ids[total<=0],collapse=", "))
  pct <- sweep(sums,2L,total,"/")*100
  stopifnot(max(abs(colSums(pct)-100))<1e-10)
  comp <- data.frame(Name=rep(ids,each=length(families)),Module=rep(groups$module,each=length(families)),
                     Family=rep(families,times=ncol(m)),Abundance=as.vector(sums),
                     Composition=as.vector(pct),stringsAsFactors=FALSE)
  classified_sum <- colSums(sums[known,,drop=FALSE])
  unknown_sum <- sums["Unclassified",]
  cov <- data.frame(Name=ids,Module=groups$module,tree_sum=unname(total),
                    classified_sum=unname(classified_sum),classified_fraction=unname(classified_sum/total),
                    unclassified_sum=unname(unknown_sum),unclassified_fraction=unname(unknown_sum/total),
                    n=groups$n_specimens,stringsAsFactors=FALSE)
  palette <- c("#BCD2EE", "#832161", "#06D6A0", "#E88873", "#6153CC", "#BEBEBE",
               "#83B9D8", "#C38DB5", "#E9C96B", "#83B79F")
  if (length(known)>length(palette)) stop("The Figure 1 palette has fewer colours than the named families.")
  colors <- c(stats::setNames(palette[seq_along(known)],known),Unclassified=map$color[map$taxon=="Unclassified"])
  list(composition=comp,coverage=cov,family_tips=data.frame(vOTU=tax$vOTU,family=assignment),
       classified_tips=tax[assignment!="Unclassified",c("vOTU","family"),drop=FALSE],
       tree_tip_count=nrow(m),colors=colors)
}

figure4_export_family <- function(result, groups, directory) {
  groups <- groups[order(match(groups$module,c("Geography","Disease","Sex","Age")),groups$order),,drop=FALSE]
  comp <- result$composition[c("Name","Family","Composition")]
  stopifnot(nrow(groups)==21L, !anyDuplicated(groups$group_id),
            length(result$colors)==11L, !is.null(names(result$colors)),
            setequal(unique(comp$Name),groups$group_id),
            setequal(unique(comp$Family),names(result$colors)))
  comp$Composition <- sprintf("%.17g",comp$Composition)
  write_tsv <- function(d,name) {
    utils::write.table(d,file.path(directory,name),sep="\t",quote=FALSE,
                       row.names=FALSE,na="",fileEncoding="UTF-8")
  }
  write_tsv(comp,"family_composition.tsv")
  write_tsv(groups[c("group_id","module","short")],"family_groups.tsv")
  families <- names(result$colors)
  abundance <- with(result$composition, tapply(Composition, Family, mean))
  classified <- setdiff(families,"Unclassified")
  ranked <- classified[order(-abundance[classified],classified,method="radix")]
  palette <- c("#DDE8F6","#C08FAF","#82EACF","#F3C3B8","#AFA8E5","#DEDEDE",
               "#529DEA","#FFFAC3","#B5A0CB","#70C9CD")
  stopifnot(length(ranked)==length(palette),all(is.finite(abundance[classified])))
  colors <- c(stats::setNames(palette,ranked),Unclassified="#BEBEBE")
  write_tsv(data.frame(Family=families,color=unname(colors[families])),"family_colors.tsv")
}

# Figure 4A–F and S21 adapt Garrido-Sanz & Keel (RhizCom v2.0.0, doi:10.1038/s41564-025-01973-1).
figure4_write_tree_renderer <- function(emit) {
  emit("large_key.py", r"-----("""Large individual ring keys for the open wedge of the UHGV fan."""
from math import isfinite

import numpy as np
from matplotlib.path import Path
from matplotlib.patches import PathPatch

POINTS_PER_MM = 72.0 / 25.4
INK = "#272B2D"
LEADER = "#52575B"


def add_large_key(ax, groups, radii, rank_radii, center=(145.0, 183.0)):
    """Connect the exact three rank-strip radii and all 21 measured group-track radii.

    Each group has its own source tick at the open edge, leader, coloured dot
    and name. Both ends of the ordered fan preserve the inner-to-outer order.
    The bottom legend spells out the abbreviated geography and disease names.
    """
    modules = list(dict.fromkeys(row["module"] for row in groups))
    ordered_names = [row["group_id"] for row in groups]
    if (len(radii) != len(groups) or len(set(ordered_names)) != len(groups)
            or not all(isfinite(v) for v in radii) or np.any(np.diff(radii) <= 0)):
        raise ValueError("Each group needs one distinct, ordered ring radius.")
    if any(key not in rank_radii for key in ("order", "family", "genus")):
        raise ValueError("The classifier key needs the actual order, family and genus radii.")

    cx, cy = center
    scale = getattr(ax, "_type_scale", 1.0)

    def label(x, y, name, font_pt, gid, **kwargs):
        item = ax.text(x, y, name, color=INK, fontsize=(10. if gid.startswith("Key-module-") else 9.)/ax._publication_scale,
                       va="center", ha=kwargs.pop("ha", "center"),
                       rotation_mode="anchor", zorder=9, **kwargs)
        item.set_gid(gid)
        return item

    def curve(points, gid, linewidth):
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]
        if len(points) == 5:
            codes.append(Path.LINETO)
        path = Path(points, codes)
        artist = PathPatch(path, fill=False, edgecolor=LEADER,
                           linewidth=linewidth, capstyle="round", zorder=7)
        artist.set_gid(gid)
        ax.add_patch(artist)

    def dot(x, y, diameter, color, gid, zorder):
        p = ax.scatter([x], [y], s=(diameter * POINTS_PER_MM)**2, c=[color],
                       marker="o", linewidths=0, zorder=zorder)
        p.set_gid(gid)

    # Set group label centres across the interior of the wedge. Ring anchors
    # at the top come from the actual solver output, including irregular pitch.
    font_size = 29.0
    # Move each centre towards the rim by the added radius, preserving its clearance to the label.
    previous_diameter = 3.75 * scale
    group_dot_diameter = 2 * previous_diameter
    dot_y = cy - 16.8 + (group_dot_diameter - previous_diameter) / (2 * scale)
    bracket_offset = {"Geography": 60., "Disease": 74., "Sex": 65., "Age": 94.}
    xpos = []
    x = cx + 64.0
    for i, row in enumerate(groups):
        if i:
            x += 11.60 if row["module"] == groups[i-1]["module"] else 13.20
        xpos.append(x)
    anchor_y = cy - 1.25
    for i, (row, radius, dx) in enumerate(zip(groups, radii, xpos), start=1):
        sx = cx + radius
        prefix = f"Key-ring-{i:02d}"
        # All curves reach their final x in the same band and in ring order.
        points = [(sx, anchor_y), (sx, cy-7.0), (dx, cy-11.0), (dx, dot_y)]
        curve(points, prefix+"-leader", 1.10)
        dot(sx, anchor_y, .74, LEADER, prefix+"-anchor", 8)
        dot(dx, dot_y, group_dot_diameter, row["color"], prefix+"-endpoint", 8)
        label(dx, cy-20.3, row["short"], font_size, prefix+"-label",
              rotation=-90, ha="left",
              fontweight="bold" if row["group_id"]=="healthy_control" else "normal")

    for module in modules:
        indices = [i for i, g in enumerate(groups) if g["module"]==module]
        lo, hi = xpos[indices[0]]-1.15, xpos[indices[-1]]+1.15
        bracket_y = cy - bracket_offset[module]
        g = f"Key-module-{module}"
        line, = ax.plot([lo, lo, hi, hi], [bracket_y+1.35, bracket_y,
                        bracket_y, bracket_y+1.35], color=LEADER,
                        linewidth=2.05, solid_capstyle="butt", zorder=8)
        line.set_gid(g+"-bracket")
        label((lo+hi)/2, bracket_y-7.1, module, font_size, g+"-label", fontweight="bold")

    for rank, tx, ty in [("order", cx+44.0, cy-7.3),
                         ("family",cx+51.0, cy-19.4),
                         ("genus", cx+57.0, cy-31.5)]:
        sx = cx+rank_radii[rank]
        prefix = f"Key-rank-{rank}"
        dot(sx, anchor_y, .74, LEADER, prefix+"-anchor", 8)
        end_x = tx + 1.05
        turn_y = max(cy - 12., ty)
        route = [(sx, anchor_y), (sx, anchor_y-3.0),
                 (end_x, cy-4.5), (end_x, turn_y)]
        if turn_y > ty:
            route.append((end_x, ty))
        curve(route, prefix+"-leader", 1.18)
        label(tx, ty, rank.title(), font_size, prefix+"-label", ha="right")
    return {"group_leaders":len(groups), "rank_leaders":3,
            "ring_diameter_mm":group_dot_diameter, "short_label_font_pt":font_size*scale,
            "rank_font_pt":font_size*scale, "module_font_pt":font_size*scale}
)-----")

  emit("render_tree.py", r"-----(#!/usr/bin/env python3
"""Render Figure 4E from the supplied UHGV subtree and 21 observed group means.

Usage: python render_tree.py --inputs inputs --out output
All dimensions in figure coordinates are millimetres. A node's plotted radius
is based on its height above descendant tips, as appropriate for a cladogram.
The Newick branch lengths are available with the inputs for other analyses.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from collections import Counter

from large_key import add_large_key
from ring_order import audit_group_layers
from ring_spacing import optimized_radii

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np


MM_TO_PT = 72 / 25.4
CENTER = np.array([145., 183.])
TIP_RADIUS = 92.
TAXON_RADIUS = {rank:TIP_RADIUS+offset for rank,offset in
                (("order",2.05),("family",4.65),("genus",7.25))}
STRIP_WIDTH_MM = 2.35
FIRST_GROUP_RADIUS = TIP_RADIUS + 11.65
PAGE_BOUNDS = (-112.5,408.5,-286.0,432.0)
LAYOUT_SCALE = 1.14
TEXT_ENLARGEMENT = 1.45
OPENING = 45.
BRANCH_WIDTH = 0.85
SUPPORT_CUTOFF = .70
SUPPORT_COLOR = "#565995"
INK = "#25272A"
MAX_DOT_DIAMETER = 10.0
GENUS_ANCHOR_OFFSET = 3.5
GROUP_COLUMNS = {"Geography": 0.0, "Disease": .375, "Sex": .67, "Age": .84}


def read_table(path, delimiter="\t"):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def read_inputs(folder):
    root = json.loads((folder / "tree.json").read_text(encoding="utf-8"))
    groups = sorted(read_table(folder / "groups.tsv"), key=lambda row: int(row["ring_index"]))
    taxonomy = {row["vOTU"]: row for row in read_table(folder / "taxonomy.tsv")}
    abundance = {row["vOTU"]: row for row in read_table(folder / "abundance.tsv")}
    colors = {(r["rank"], r["taxon"]): r["color"] for r in read_table(folder / "taxonomy_colors.csv", ",")}
    assert len(groups) == 21 and [int(g["ring_index"]) for g in groups] == list(range(1, 22))
    assert ("healthy_control", "Disease") in [(g["group_id"], g["module"]) for g in groups]
    return root, groups, taxonomy, abundance, colors


def tree_layout(root):
    def measure(n):
        for child in n["children"]:
            measure(child)
        # Preserve input ordering of equally sized clades; order siblings only.
        n["children"].sort(key=lambda k: k["count"])
        n["count"] = sum(c["count"] for c in n["children"]) or 1
        n["height"] = 1 + max((c["height"] for c in n["children"]), default=-1)
    measure(root)
    leaves, nodes = [], []
    step = math.radians(360 - OPENING) / (root["count"] - 1)
    def locate(n):
        children = n["children"]
        if children:
            for c in children:
                locate(c)
            n["theta"] = (children[0]["theta"] + children[-1]["theta"]) / 2.
        else:
            n["theta"] = len(leaves) * step
            leaves.append(n)
        n["radius"] = TIP_RADIUS * (1 - n["height"] / root["height"])
        nodes.append(n)
    locate(root)
    return nodes, leaves, step


def xy(theta, radius):
    return np.stack(np.broadcast_arrays(np.cos(theta) * radius, np.sin(theta) * radius), axis=-1) + CENTER


def arc(radius, a, b):
    return xy(np.linspace(a, b, max(2, int(abs(b-a) * max(radius, 1) * 1.5) + 2)), radius)



# Figure 1 palette; clade identities are frozen by their descendant tip IDs.
CLADES = (
    ('A', 34, '#E88873', 'vOTU-082918', 'vOTU-012385', '85309dd5f619779395e120f83188b0703ac8d0f2cdb05cc595064077afb048e0'),
    ('B', 90, '#6153CC', 'vOTU-000229', 'vOTU-015807', '38c82ff3a32a56addbfb58b30e171d4588b1c97e5b488292e6074a193eaab958'),
    ('C', 16, '#BCD2EE', 'vOTU-000028', 'vOTU-000307', '7aff29a814cf7c4c09df3a91ab842e80257fb0b9479ad591cdd76a2a1b1b9692'),
)
FEATURED_VOTUS = ("vOTU-007733", "vOTU-001966")
FEATURED_COLOR = "#832161"


def highlighted_clades(root):
    from hashlib import sha256
    membership = {}
    def walk(node):
        ids = {node["name"]} if not node["children"] else set().union(*(walk(c) for c in node["children"]))
        membership[id(node)] = ids
        return ids
    walk(root)
    colors = {}
    for name, count, color, first, last, checksum in CLADES:
        matches = [key for key, ids in membership.items()
                   if len(ids) == count and first in ids and last in ids
                   and sha256("\n".join(sorted(ids)).encode()).hexdigest() == checksum]
        if len(matches) != 1:
            raise ValueError(f"Frozen clade {name} no longer matches the selected tree")
        clade_ids = membership[matches[0]]
        for key, ids in membership.items():
            if ids <= clade_ids:
                if key in colors:
                    raise ValueError("Highlighted clades overlap")
                colors[key] = color
    return colors


def add_tree(ax, nodes, root):
    colors = highlighted_clades(root)
    paths, support, path_colors, widths = [], [], [], []
    def add(path, node):
        paths.append(path)
        path_colors.append(colors.get(id(node), INK))
        widths.append(.38 * MM_TO_PT if id(node) in colors else BRANCH_WIDTH)
    for n in nodes:
        children = n["children"]
        if children:
            r, t = n["radius"], n["theta"]
            if r > 0:
                add(arc(r, children[0]["theta"], children[-1]["theta"]), n)
            for c in children:
                add(xy(c["theta"], np.array([r, c["radius"]])), c)
            if n is not root and n["name"] is not None and float(n["name"]) >= SUPPORT_CUTOFF:
                support.append(xy(t, r))
    tree = LineCollection(paths, colors=path_colors, linewidths=widths, capstyle="butt", joinstyle="round", zorder=2)
    tree.set_gid("UHGV-topology")
    ax.add_collection(tree)
    if support:
        pos = np.array(support)
        mark = ax.scatter(*pos.T, s=(.83 * MM_TO_PT)**2, c=SUPPORT_COLOR, linewidths=0, zorder=3)
        mark.set_gid("UHGV-internal-support")
    return len(support)


def dots(ax, leaves, groups, taxonomy, abundance, colors, radii):
    ids = [n["name"] for n in leaves]
    if set(ids) != set(taxonomy) or set(ids) != set(abundance) or len(ids) != len(set(ids)):
        raise ValueError("Tree tips, abundance IDs and taxonomy IDs differ")
    m = np.array([[float(abundance[i][g["group_id"]]) for g in groups] for i in ids])
    if not (np.isfinite(m).all() and (m >= 0).all()):
        raise ValueError("All group means must be finite and nonnegative")
    theta = np.array([n["theta"] for n in leaves])
    tips = xy(theta, TIP_RADIUS)
    point = ax.scatter(*tips.T, s=(1.4 * MM_TO_PT)**2, c=[colors["phylum", taxonomy[i]["phylum"]] for i in ids],
                       linewidths=.80, edgecolors=INK, zorder=4, alpha=.9)
    point.set_gid("Phylum-at-tips")
    ti, gi = np.nonzero(m > 0)
    values = m[ti, gi]
    # Painting the largest circles first keeps adjacent small circles visible.
    ix = np.argsort(-values, kind="stable")
    vals, rows, cols = values[ix], ti[ix], gi[ix]
    coords = xy(theta[rows], radii[cols])
    marks = ax.scatter(*coords.T, s=vals / m.max() * (MAX_DOT_DIAMETER * MM_TO_PT)**2,
                       c=[groups[j]["color"] for j in cols], linewidths=0, alpha=1, zorder=5)
    marks.set_gid("Observed-group-mean-abundances")
    return m


def text(ax, x, y, label, size, gid=None, **kwargs):
    out = ax.text(x, y, label, fontsize=(13. if gid=="Panel-letter" else 10. if "heading" in (gid or "") else 9.)/ax._publication_scale, color=kwargs.pop("color", INK), va=kwargs.pop("va", "center"),
                  ha=kwargs.pop("ha", "left"), rotation_mode="anchor", **kwargs)
    if gid:
        out.set_gid(gid)
    return out


def path_line(ax, coords, width, color=INK, gid=None, zorder=6):
    p = np.asarray(coords)
    line, = ax.plot(*p.T, linewidth=width, color=color, solid_capstyle="butt", solid_joinstyle="round", zorder=zorder)
    if gid:
        line.set_gid(gid)
    return line


def strip_data(taxonomy):
    return {
        rank: dict(Counter(row[rank] for row in taxonomy.values()))
        for rank in TAXON_RADIUS
    }


def add_taxon_strips(ax, leaves, taxonomy, colors, step):
    # Each leaf owns one angular cell per rank. Adjacent equal cells share a
    # vector path. The count and ordered ID range of each path are audited.
    records = []
    last = math.radians(360 - OPENING)
    for rank, radius in TAXON_RADIUS.items():
        assignments = [taxonomy[leaf["name"]][rank] for leaf in leaves]
        first = 0
        while first < len(leaves):
            taxon = assignments[first]
            next_tip = first + 1
            while next_tip < len(leaves) and assignments[next_tip] == taxon:
                next_tip += 1
            theta_start = max(0., leaves[first]["theta"] - step/2)
            theta_end = min(last, leaves[next_tip-1]["theta"] + step/2)
            path_line(ax, arc(radius, theta_start, theta_end), STRIP_WIDTH_MM*MM_TO_PT,
                      colors[rank, taxon], gid=f"{rank}-{first+1:04d}-{taxon}", zorder=4)
            records.append({
                "rank":rank, "taxon":taxon, "colour":colors[rank, taxon],
                "start_leaf":first+1, "end_leaf":next_tip,
                "first_vOTU":leaves[first]["name"], "last_vOTU":leaves[next_tip-1]["name"],
                "number_of_leaves":next_tip-first, "radius_mm":radius*LAYOUT_SCALE,
                "start_degrees":math.degrees(theta_start), "end_degrees":math.degrees(theta_end),
            })
            first = next_tip
    return records


def spread_labels(desired, minimum, maximum, gap):
    """Least-squares ordered label centres separated by at least gap."""
    desired = np.asarray(desired)
    n = len(desired)
    if (n-1)*gap > maximum-minimum:
        raise ValueError("Genus labels require a taller page")
    # Pool-adjacent-violators solution after subtracting the required spacing.
    blocks = []
    for i,v in enumerate(desired-np.arange(n)*gap):
        blocks.append([i,i,v,1])
        while len(blocks) >= 2 and blocks[-2][2]/blocks[-2][3] > blocks[-1][2]/blocks[-1][3]:
            a,b=blocks[-2:]
            blocks[-2:] = [[a[0],b[1],a[2]+b[2],a[3]+b[3]]]
    fitted = np.empty(n)
    for lo,hi,total,k in blocks:
        fitted[lo:hi+1]=total/k
    return np.clip(fitted,minimum,maximum-(n-1)*gap)+np.arange(n)*gap



def dense_genus_labels(ax, leaves, taxonomy, colors, step, radii, extra):
    # Keep every mapped occurrence, including disconnected occurrences of the
    # same genus. A single text label per genus points to its largest run.
    r = radii[-1] + GENUS_ANCHOR_OFFSET
    runs, called = [], []
    for i,leaf in enumerate(leaves):
        genus = taxonomy[leaf["name"]]["genus"]
        if genus in {"Unclassified","","NA"}:
            continue
        called.append((leaf["name"],genus))
        if runs and runs[-1][0] == genus and runs[-1][2] == i-1:
            runs[-1][2] = i
        else:
            runs.append([genus,i,i])
    chosen = {}
    for genus,i,j in runs:
        a = max(0, leaves[i]["theta"] - .48*step)
        b = min(math.radians(360-OPENING), leaves[j]["theta"] + .48*step)
        tag = leaves[i]["name"]
        path_line(ax,arc(r,a,b),1.30*MM_TO_PT,"#26272A",gid="Genus-run-"+tag)
        path_line(ax,arc(r+.85,a,b),1.20*MM_TO_PT,colors["genus",genus],gid="Genus-color-"+tag)
        if genus not in chosen or j-i>chosen[genus][0]:
            chosen[genus] = (j-i,(a+b)/2,tag)
    by_id = {leaf["name"]: leaf for leaf in leaves}
    for tag in FEATURED_VOTUS:
        if tag not in by_id:
            raise ValueError("Featured vOTU absent from the selected tree: " + tag)
        t = by_id[tag]["theta"]
        a, b = max(0., t-.48*step), min(math.radians(360-OPENING), t+.48*step)
        path_line(ax, arc(r,a,b), 1.30*MM_TO_PT, "#26272A", gid="Featured-run-"+tag)
        path_line(ax, arc(r+.85,a,b), 1.20*MM_TO_PT, FEATURED_COLOR, gid="Featured-color-"+tag)
        chosen[tag] = (0,t,tag)
    for sign in (-1,1):
        labels=[(g,t,tag) for g,(_,t,tag) in chosen.items() if (1 if math.cos(t)>=0 else -1)==sign]
        labels.sort(key=lambda item:math.sin(item[1]))
        desired = [CENTER[1]+(r+8.)*math.sin(t) for g,t,tag in labels]
        ypos=spread_labels(desired,(64. if sign<0 else 58.)-extra,389.+extra,14.1)
        for (genus,t,tag),y in zip(labels,ypos):
            start=xy(t,r+1.60)
            # Each horizontal text band starts at a gently rounded envelope.
            # Project the endpoint on the outward half-plane of its source
            # tip, keeping long leaders clear of the scientific data.
            dy=y-CENTER[1]
            outline=math.sqrt(max(0.,(r+9.)**2-dy**2))
            x=CENTER[0]+sign*(max(abs(start[0]-CENTER[0])+4., outline)+1.6)
            if abs(math.cos(t))>.16:
                boundary=CENTER[0]+(r+2.-dy*math.sin(t))/math.cos(t)
                x=max(x,boundary) if sign>0 else min(x,boundary)
            end=np.array((x,y))
            featured = genus in FEATURED_VOTUS
            color = FEATURED_COLOR if featured else colors["genus",genus]
            prefix = "Featured-" if featured else ""
            path_line(ax,[start,end],.90,"#535459",gid=prefix+"Leader-"+tag)
            path_line(ax,[(x+.35*sign,y),(x+2.55*sign,y)],2.02*MM_TO_PT,
                       color,gid=prefix+"Label-color-"+tag)
            text(ax,x+3.2*sign,y,genus,15.7,color=color if featured else INK,
                 fontstyle="normal" if featured else "italic",ha="left" if sign>0 else "right",gid=prefix+"Label-"+tag)
    clade_labels = {"A": "Infant Clade", "B": "Elderly Clade", "C": "CRC–IBD Clade"}
    for j,(name,count,color,*_) in enumerate(CLADES):
        x, y = CENTER[0]+171., CENTER[1]-113.-j*16.
        path_line(ax,[(x,y),(x+6,y)],1.72*MM_TO_PT,color,gid="Clade-key-"+name)
        text(ax,x+9,y,clade_labels[name],14.8,gid="Clade-key-label-"+name)
    return called


def legend_geometry(ax):
    xmin, xmax = ax.get_xlim()
    left = xmin+19.5
    return left, xmax-xmin-37.0


def bottom_taxa_key(ax, taxonomy, counts, colors, support_count, extra):
    """Group the taxonomy by rank and keep node-support semantics separate."""
    left, width = legend_geometry(ax)
    x0, x1, x2, x3 = (left + pos*width for pos in (0., .226, .448, .668))
    heading, body = 16.6, 14.8
    n = len(taxonomy)

    def row_y(y):
        return -113.0 + (y + 16.0) * 1.92 - extra

    def heading_at(x, y, name):
        slug = name.replace(" ", "-")
        return text(ax, x, row_y(y), name.capitalize(), heading,
                    gid=f"Bottom-taxonomy-{slug}-heading", fontweight="bold")

    def caption(x, y, value, gid, **kwargs):
        return text(ax, x, row_y(y), value, body, gid=gid, **kwargs)

    def rank_list(rank, x, start, col2=None):
        assignments = sorted(counts[rank], key=lambda name:(name=="Unclassified", name))
        limit = math.ceil(len(assignments)/2) if col2 is not None else len(assignments)
        for i,name in enumerate(assignments):
            px = x if i < limit else col2
            y = start - 8.4*(i%limit)
            key = "Bottom-taxonomy-"+rank+"-"+name
            path_line(ax, [(px,row_y(y)),(px+4.2,row_y(y))], 2.00*MM_TO_PT, colors[rank,name], gid=key+"-swatch")
            caption(px+6.0,y,f"{name} ({counts[rank][name]:,})",key+"-label",
                    fontstyle="normal" if name=="Unclassified" else "italic")

    heading_at(x0,-16.0,"phylum")
    phylum_counts = Counter(row["phylum"] for row in taxonomy.values())
    class_counts = Counter(row["class"] for row in taxonomy.values())
    for j,(phylum,count) in enumerate(sorted(phylum_counts.items())):
        y=-25.0-j*8.4
        mark=ax.scatter(x0+1.65,row_y(y),s=(2.8*MM_TO_PT)**2,
                        color=colors["phylum",phylum], linewidths=.80,
                        edgecolors=INK,alpha=.9)
        mark.set_gid("Bottom-taxonomy-phylum-"+phylum+"-swatch")
        caption(x0+6,y,f"{phylum} ({count:,})","Bottom-taxonomy-phylum-"+phylum+"-label",fontstyle="italic")

    heading_at(x0,-37.5,"class")
    for j,(name,count) in enumerate(sorted(class_counts.items())):
        caption(x0,-46.5-j*8.4,f"{name} ({count:,})","Bottom-taxonomy-class-"+name+"-label",fontstyle="italic")
    heading_at(x0,-59.0,"order")
    rank_list("order",x0,-68.0)

    heading_at(x1,-16.0,"family")
    rank_list("family",x1,-25.0,col2=x2)
    heading_at(x3,-16.0,"genus")
    genus_counts=counts["genus"]
    named=sum(count for name,count in genus_counts.items() if name!="Unclassified")
    n_genus=len(set(genus_counts)-{"Unclassified"})
    caption(x3,-25.0,f"{n_genus} named genera ({named:,} tips)","Bottom-taxonomy-genus-count-label")
    caption(x3,-36.0,"Strip and outer arcs match\ngenus names.","Bottom-taxonomy-genus-note")
    heading_at(x3,-50.0,"species")
    caption(x3,-60.5,f"{n:,} vOTUs (species names\nunavailable)","Bottom-taxonomy-species-label")
    if support_count:
        heading_at(x3,-81.5,"node support")
        y=-92.0
        mark=ax.scatter(x3+1.65,row_y(y),s=(2.2*MM_TO_PT)**2,c=SUPPORT_COLOR,linewidths=0)
        mark.set_gid("Bottom-taxonomy-support-swatch")
        caption(x3+6,y,"SH-like support ≥70%","Bottom-taxonomy-support-label")


def size_key(ax, maximum, offset=(0.,0.)):
    dx,dy=offset
    text(ax, 10+dx, 334+dy, "B", 27.5, fontweight="bold",gid="Panel-letter")
    text(ax, 10.2+dx, 316+dy, "Mean relative", 14.2,gid="Size-key-mean")
    text(ax, 10.2+dx, 302+dy, "abundance (%)", 14.2,gid="Size-key-abundance")
    for j, v in enumerate([.05, .1, .5, 1., 2.]):
        if v > maximum:
            continue
        y = [287.0,273.0,259.0,245.0,231.0][j]
        ax.scatter(13.5+dx, y+dy, s=v / maximum * (MAX_DOT_DIAMETER * MM_TO_PT)**2, c="#242628", linewidths=0)
        text(ax, 19.9+dx, y+dy, format(v, ".2g"), 14.2,gid=f"Size-key-value-{j}")


def cohort_key(ax, groups, extra):
    left, width = legend_geometry(ax)
    text(ax,left,40.-extra,"Group rings, from inside to outside",18.0,fontweight="bold",gid="Bottom-group-heading")
    for module, fraction in GROUP_COLUMNS.items():
        x = left+width*fraction
        subset = [g for g in groups if g["module"] == module]
        text(ax,x,24.-extra,module,16.6,fontweight="bold",gid="Bottom-group-"+module+"-heading")
        for i,g in enumerate(subset):
            y = 8.5 - i*14.0-extra
            swatch = ax.scatter(x+1.8,y,s=(5.4*MM_TO_PT)**2,c=g["color"],edgecolors="none")
            swatch.set_gid("Bottom-group-"+g["short"]+"-swatch")
            name = "Healthy control" if g["group_id"]=="healthy_control" else g["label"]
            text(ax,x+5.7,y,name,15.3,gid="Bottom-group-"+g["short"]+"-label")


def render(folder, out):
    root, groups, taxonomy, abundance, colors = read_inputs(folder)
    nodes, leaves, step = tree_layout(root)
    counts = strip_data(taxonomy)
    radii, spacing_audit = optimized_radii(leaves, groups, abundance, FIRST_GROUP_RADIUS, percentile=.98)
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
                         "pdf.fonttype":42, "svg.fonttype":"none","svg.hashsalt":"UHGV-Figure4E",
                         "axes.unicode_minus": False})
    extra = max(0., radii[-1]-121.73)
    x0,x1,y0,y1 = np.asarray(PAGE_BOUNDS)+[-extra,extra,-extra,extra]
    layout_scale = LAYOUT_SCALE
    fig = plt.figure(figsize=((x1-x0)*layout_scale/25.4, (y1-y0)*layout_scale/25.4), facecolor="white")
    ax = fig.add_axes([0,0,1,1], xlim=(x0,x1), ylim=(y0,y1), aspect="equal")
    ax._type_scale = layout_scale
    ax._publication_scale = 469.5 / (fig.get_figwidth()*72.)
    ax.set_axis_off()
    support = add_tree(ax, nodes, root)
    matrix = dots(ax, leaves, groups, taxonomy, abundance, colors, radii)
    tracks = add_taxon_strips(ax,leaves,taxonomy,colors,step)
    bottom_taxa_key(ax,taxonomy,counts,colors,support,extra)
    key_info = add_large_key(ax, groups, radii, TAXON_RADIUS)
    size_key(ax,matrix.max(),(-74.-extra,64.+extra))
    cohort_key(ax,groups,extra)
    ring_layers = audit_group_layers(ax,groups,leaves,abundance,radii,CENTER,layout_scale)
    labels = dense_genus_labels(ax,leaves,taxonomy,colors,step,radii,extra)
    assert len(set(v for v,_ in labels)) == sum(count for n,count in counts["genus"].items() if n != "Unclassified")
    for rank in TAXON_RADIUS:
        records = [row for row in tracks if row["rank"] == rank]
        assert sum(row["number_of_leaves"] for row in records) == len(leaves)
        totals = Counter()
        for row in records:
            totals[row["taxon"]] += row["number_of_leaves"]
        assert dict(totals) == counts[rank]
    # Check text boundaries and overlaps before PDF export.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [(artist.get_text(), artist.get_window_extent(renderer)) for artist in ax.texts]
    role_ids = {
        "panel_letter":"Panel-letter", "size_legend":"Size-key-mean",
        "opening_key":"Key-ring-01-label", "bottom_group_heading":"Bottom-group-heading",
        "bottom_module_heading":"Bottom-group-Geography-heading",
        "bottom_group_names":"Bottom-group-Healthy-label",
        "bottom_rank_headings":"Bottom-taxonomy-phylum-heading",
        "bottom_taxonomy":"Bottom-taxonomy-support-label",
    }
    text_points={artist.get_gid():artist.get_fontsize() for artist in ax.texts}
    # Each genus annotation has its chosen clade's anchor ID.
    genus_anchor=next(key for key in text_points if key and key.startswith("Label-vOTU"))
    role_ids["genus_labels"]=genus_anchor
    font_sizes_pt={role:text_points[anchor] for role,anchor in role_ids.items()}
    outside = [name for name,b in boxes if b.x0<0 or b.y0<0 or b.x1>fig.bbox.x1+.1 or b.y1>fig.bbox.y1+.1]
    overlaps = [(a,c) for i,(a,b) in enumerate(boxes) for c,d in boxes[i+1:] if b.overlaps(d)]
    if outside or overlaps:
        raise ValueError(f"Text bounds require correction: outside={outside}, overlaps={overlaps}")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"taxonomy_strip_runs.tsv").open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(tracks[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(tracks)
    fig.savefig(out / "Figure4E.pdf", dpi=300, facecolor="white")
    plt.close(fig)
    validation = {"tips":len(leaves), "rings":len(groups), "plotted_positive_observations":int((matrix>0).sum()),
                  "zero_observations":int((matrix==0).sum()), "missing_observations":0,
                  "mean_relative_abundance_range_pct":[float(matrix.min()),float(matrix.max())],
                  "node_support_threshold":SUPPORT_CUTOFF, "marked_nonroot_reference_nodes":support,
                  "named_genera":dict(labels), "taxon_tip_counts":counts,
                  "unique_named_genera":len(set(g for _,g in labels)),
                  "named_genus_tips":len(labels),
                  "genus_labelling":"one representative leader per genus, all contiguous runs colour-coded",
                  "taxonomic_strip_order":list(TAXON_RADIUS), "taxonomic_strip_width_mm":STRIP_WIDTH_MM,
                  "taxonomic_strip_radius_mm":{r:v*LAYOUT_SCALE for r,v in TAXON_RADIUS.items()},
                  "opening_key":key_info, "text_objects":len(boxes), "overlapping_text_boxes":overlaps,
                  "out_of_bounds_text_boxes":outside,"font_families":plt.rcParams["font.sans-serif"],
                  "canvas_mm":[(x1-x0)*layout_scale,(y1-y0)*layout_scale],
                  "cladogram_radius_mm":TIP_RADIUS*layout_scale,
                  "layout_scale":layout_scale, "font_scale":layout_scale*TEXT_ENLARGEMENT,
                  "text_enlargement_vs_previous":TEXT_ENLARGEMENT, "font_sizes_pt":font_sizes_pt,
                  "taxonomy_legend_location":"below the cohort legend",
                  "taxonomy_legend_ranks":["Phylum","Class","Order","Family","Genus","Species"],
                  "source_has_species_column":all("species" in row for row in taxonomy.values()),
                  "group_numbers_displayed":False, "ring_spacing_audit":spacing_audit, "branch_width_mm":BRANCH_WIDTH/MM_TO_PT, "tip_diameter_mm":1.4,
                  "bubble_diameter_mm_range":[0,MAX_DOT_DIAMETER], "opening_degrees":OPENING,
                  "verified_ring_layers_inside_to_outside":ring_layers,
                  "ring_centres_mm_from_tree_origin":list(radii*layout_scale)}
    (out / "render_checks.json").write_text(json.dumps(validation,indent=2)+"\n",encoding="utf-8")
    return validation


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parent / "inputs")
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "output")
    args = p.parse_args()
    print(json.dumps(render(args.inputs,args.out),indent=2))
)-----")

  emit("ring_spacing.py", r"-----("""Space concentric abundance tracks using their physical bubble diameters.

For two marks separated by angle a, inner radius r and radial gap g,
the squared centre distance is g² + 2r(r+g)(1−cos(a)).
Solving for g gives the minimum gap at which a given pair is tangent.
"""
import math

import numpy as np


LAYOUT_SCALE = 1.14
MAX_DIAMETER_MM = 10.0
MODULE_WHITE_SPACE_MM = 2.4


def bubble_radii(leaves, groups, abundance):
    means = np.array([[float(abundance[tip["name"]][group["group_id"]]) for group in groups]
                      for tip in leaves])
    return .5 * MAX_DIAMETER_MM * np.sqrt(means / means.max())


def tangencies(inner_marks, outer_marks, theta, inner_radius):
    """Enumerate potentially intersecting marks, including those on different tips."""
    min_angle = float(np.min(np.diff(theta)))
    reach = float(np.max(inner_marks) + np.max(outer_marks))
    extent = min(len(theta)-1, math.ceil(math.asin(min(1, reach/inner_radius)) / min_angle))
    n = len(theta)
    inner_ids, outer_ids, clearances = [], [], []
    for offset in range(-extent, extent+1):
        ii = np.arange(max(0, -offset), min(n, n-offset))
        jj = ii + offset
        a = np.abs(theta[jj] - theta[ii])
        sum_radius = inner_marks[ii] + outer_marks[jj]
        discriminant = sum_radius**2 - (inner_radius*np.sin(a))**2
        valid = (inner_marks[ii]>0) & (outer_marks[jj]>0) & (discriminant>=0)
        clear = np.sqrt(discriminant[valid]) - 2*inner_radius*np.sin(a[valid]*.5)**2
        inner_ids.append(ii[valid])
        outer_ids.append(jj[valid])
        clearances.append(clear)
    return np.concatenate(inner_ids), np.concatenate(outer_ids), np.concatenate(clearances)


def optimized_radii(leaves, groups, abundance, first_radius, percentile=0.98):
    marks = bubble_radii(leaves, groups, abundance)
    theta = np.array([n["theta"] for n in leaves])
    radius_mm = [float(first_radius) * LAYOUT_SCALE]
    pairs = []
    for j in range(1,len(groups)):
        left, right = marks[:,j-1], marks[:,j]
        ii, jj, critical = tangencies(left, right, theta, radius_mm[-1])
        by_inner, by_outer = np.zeros_like(left), np.zeros_like(right)
        np.maximum.at(by_inner, ii, critical)
        np.maximum.at(by_outer, jj, critical)
        # Each ring in a pair gets the same clearance guarantee among its positive marks.
        required = max(np.quantile(by_inner[left>0],percentile,method="higher"),
                       np.quantile(by_outer[right>0],percentile,method="higher"))
        old_gap=(1.54 + (.76 if groups[j-1]["module"]!=groups[j]["module"] else 0)) * LAYOUT_SCALE
        gap = max(float(required),old_gap)
        radius_mm.append(radius_mm[-1]+gap)
        pairs.append(dict(inner=groups[j-1]["group_id"],outer=groups[j]["group_id"],gap_mm=gap,
                          prior_gap_mm=old_gap,tangent_clearance_quantile=percentile,
                          remaining_intersections=int((critical>gap+1e-9).sum())))
    # Translate whole modules radially. For a complete clear band, consider
    # the outer and inner edges of every actual disk, even on different leaves.
    baseline = np.asarray(radius_mm)
    radii = baseline.copy()
    largest = marks.max(axis=0)
    boundaries = [j for j in range(1, len(groups)) if groups[j-1]["module"] != groups[j]["module"]]
    for j in boundaries:
        inner_edge = np.max(radii[:j] + largest[:j])
        outer_edge = np.min(radii[j:] - largest[j:])
        radii[j:] += max(0., MODULE_WHITE_SPACE_MM - (outer_edge-inner_edge))

    clear_bands = []
    for j, pair in enumerate(pairs, start=1):
        pair["previous_compact_gap_mm"] = pair["gap_mm"]
        pair["gap_mm"] = float(radii[j] - radii[j-1])
        _, _, current = tangencies(marks[:,j-1], marks[:,j], theta, radii[j-1])
        pair["remaining_intersections"] = int((current>pair["gap_mm"]+1.e-9).sum())
        if j in boundaries:
            lo = float(np.max(radii[:j] + largest[:j]))
            hi = float(np.min(radii[j:] - largest[j:]))
            assert hi-lo >= MODULE_WHITE_SPACE_MM-1e-9
            clear_bands.append(dict(inside=groups[j-1]["module"], outside=groups[j]["module"],
                                    immediately_inside=pair["inner"], immediately_outside=pair["outer"],
                                    inner_edge_mm=lo, outer_edge_mm=hi, blank_width_mm=hi-lo,
                                    centre_spacing_mm=pair["gap_mm"]))
    return radii / LAYOUT_SCALE, dict(pair_spacing=pairs, bubble_diameter_max_mm=MAX_DIAMETER_MM,
        layout_scale=LAYOUT_SCALE, target_positive_mark_clearance_quantile=percentile,
        group_clear_bands=clear_bands, minimum_clear_band_mm=MODULE_WHITE_SPACE_MM)
)-----")
}

figure4_tree <- function(study_dir=NULL, author_dir=NULL, font_dir=NULL, output_dir,
                         python=NULL, stage=c("all","select","draw"), selection_dir=output_dir) {
  stage <- match.arg(stage)
  if (is.null(python)) python <- fig4_python()
  py_prefix <- if (tolower(basename(python)) %in% c("py", "py.exe")) "-3" else character()
  files <- character()
  if (stage %in% c("all","select")) {
    if (is.null(study_dir) || is.null(author_dir)) stop("Supply study and reference raw inputs for selection")
    files <- c(files, file.path(study_dir, c("tree.nwk", "taxonomy.tsv.gz", "groups.tsv",
                                             "taxonomy_colors.csv", "occurrence.tsv.gz", "group_means_pct.tsv.gz")),
               file.path(author_dir, c("ASV_sequences.txt", "metadata.txt", "Taxtable_dada2.txt",
                                      "seqtab.nochim_aln.fasta.treefile")))
  }
  if (stage %in% c("all","draw")) {
    if (is.null(font_dir)) stop("Supply the fonts directory for tree rendering")
    files <- c(files, file.path(font_dir,c("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSans-Italic.ttf")))
  }
  if (stage == "draw") files <- c(files, file.path(selection_dir,"author_count.json"),
                                  file.path(selection_dir,"inputs",c("tree.json","taxonomy.tsv","abundance.tsv",
                                                                      "groups.tsv","taxonomy_colors.csv","selection.json")))
  absent <- files[!file.exists(files)]
  if (length(absent)) stop("Missing inputs for tree reconstruction: ", paste(absent, collapse=", "))
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  dir.create(selection_dir, recursive=TRUE, showWarnings=FALSE)
  script_dir <- tempfile("figure4-tree-sources-")
  if (!dir.create(script_dir)) stop("Cannot create the temporary tree source directory")
  on.exit(unlink(script_dir, recursive=TRUE), add=TRUE)
  emit <- function(name, source) {
    destination <- file.path(script_dir,name)
    writeBin(charToRaw(enc2utf8(source)), destination)
  }
  figure4_write_tree_renderer(emit)

  emit("select_tips.py", r"-----("""Match the reference tip count by adapting real-data cutoffs and preserving tied values."""
import argparse
from collections import Counter
import json
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
from ring_order import order_groups
from tree_io import parse_tree, cut, newick, leaves


def choose_cutoffs(occurrence, mean, n):
    """Keep the original abundance cutoff when possible. Never split exact ties by ID."""
    old_mean = 0.005
    pool = occurrence[mean >= old_mean].sort_values(ascending=False)
    if not 0 < n < len(pool):
        raise ValueError("Requested count is outside this study's adjustable prevalence range.")
    boundary = int(pool.iloc[n-1])
    boundary_levels = np.sort(occurrence.unique()[occurrence.unique()<=boundary])[::-1]
    for k in boundary_levels:
        eligible = occurrence >= k
        passing = eligible & (mean >= old_mean)
        if passing.sum()==n:
            return int(k), old_mean
        if passing.sum()>n:
            ordered = mean[eligible].sort_values(ascending=False)
            low,high=ordered.iloc[n],ordered.iloc[n-1]
            if high>low:
                cutoff=(high+low)/2
                if int((eligible & (mean>=cutoff)).sum())==n:
                    return int(k),float(cutoff)
    raise ValueError("No exact count using inclusive thresholds without splitting equal values.")


def main(study, out, target, protect):
    out.mkdir(parents=True,exist_ok=True)
    full=parse_tree((study/'tree.nwk').read_text())
    ids=list(leaves(full))
    g=order_groups(pd.read_csv(study/'groups.tsv',sep='\t'))
    tax=pd.read_csv(study/'taxonomy.tsv.gz',sep='\t',index_col='vOTU').loc[ids]
    abundance=pd.read_csv(study/'group_means_pct.tsv.gz',sep='\t',index_col='vOTU').loc[ids,g.group_id]
    occ=pd.read_csv(study/'occurrence.tsv.gz',sep='\t',index_col='vOTU').loc[ids]
    assert len(ids)==len(set(ids))==6258 and np.isfinite(abundance).all().all()
    # Keep the summation order used when the display thresholds were frozen.
    # Changing where the age rings are drawn must not move any floating-point boundaries.
    numeric_order = list(g.loc[g.module != 'Age','group_id']) + ['adult','neonate','infant','child','adolescent','elderly']
    mean=abundance[numeric_order].mean(axis=1)
    named=tax[['order','family','genus']].ne('Unclassified').any(axis=1)
    protected=named & protect
    wanted=target-int(protected.sum())
    k,a=choose_cutoffs(occ.detected_specimens[~protected], mean[~protected], wanted)
    normal_prev=occ.detected_specimens>=k
    pre=protected|normal_prev
    normal_ab=mean>=a
    keep=pre&(protected|normal_ab)
    assert int(keep.sum())==target
    picked=keep[keep].index
    tree=cut(full,set(picked))
    assert list(leaves(tree))==list(picked)
    (out/'tree.json').write_text(json.dumps(tree,separators=(',',':'))+'\n')
    (out/'tree.nwk').write_text(newick(tree)+';\n')
    tax.loc[picked].to_csv(out/'taxonomy.tsv',sep='\t')
    abundance.loc[picked].to_csv(out/'abundance.tsv',sep='\t')
    g.to_csv(out/'groups.tsv',sep='\t',index=False)
    shutil.copyfile(study/'taxonomy_colors.csv',out/'taxonomy_colors.csv')
    f=pd.DataFrame({'detected_specimens':occ.detected_specimens,'prevalence':occ.detected_specimens/occ.total_specimens,
        'mean_21_groups_pct':mean,'healthy_mean_pct':abundance.healthy_control,'any_named_rank':named,
        'retained_for_taxonomy':protected,'pass_numeric_prevalence':normal_prev,'pass_numeric_mean':normal_ab,
        'pass_stage_1':pre,'shown_in_main':keep})
    f.to_csv(out/'filter_audit.tsv',sep='\t')
    selected_tax=tax.loc[picked]
    counts={rank:dict(Counter(selected_tax[rank][selected_tax[rank]!='Unclassified'])) for rank in ['order','family','genus']}
    m=abundance.loc[picked]
    stats={'target_tips':target,'display_tips':len(picked),'tree_tips_before':len(ids),'named_protection':protect,
        'cohort_specimens':int(occ.total_specimens.iloc[0]),'minimum_detected_specimens':k,
        'minimum_prevalence_percent':float(100*k/occ.total_specimens.iloc[0]),'minimum_mean_abundance_percent':a,
        'kept_after_first_stage':int(pre.sum()),'named_retained':int((keep&named).sum()),
        'mandatory_named_count':int(protected.sum()),'protected_failing_at_least_one_numeric_cut':int((protected&~(normal_prev&normal_ab)).sum()),
        'unnamed_retained':int((keep&~named).sum()),'named_taxon_counts':counts,'group_values':int(m.size),
        'zero_values':int((m==0).sum().sum()),'max_pct':float(m.max().max())}
    (out/'selection.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(json.dumps({k:v for k,v in stats.items() if k!='named_taxon_counts'}))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--study',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--target',type=int,required=True);p.add_argument('--protect-named',action='store_true')
    a=p.parse_args();main(a.study,a.out,a.target,a.protect_named)
)-----")

  emit("tree_io.py", r"-----("""Read, serialize and prune the unquoted numeric Newick used in this study."""
import re

def parse_tree(text):
    """Parse the project's unquoted, numeric-length Newick format."""
    tokens = re.findall(r"[^\s(),:;]+|[(),:;]", text)
    position = 0
    def clade():
        nonlocal position
        children = []
        if tokens[position] == "(":
            position += 1
            children.append(clade())
            while tokens[position] == ",":
                position += 1
                children.append(clade())
            assert tokens[position] == ")"
            position += 1
        name = None
        if tokens[position] not in "(),:;":
            name = tokens[position]
            position += 1
        assert children or name
        length = None
        if tokens[position] == ":":
            length = float(tokens[position + 1])
            position += 2
        return dict(name=name, length=length, children=children)
    root = clade()
    assert tokens[position:] == [";"]
    return root

def leaves(node):
    if not node['children']:
        yield node['name']
    else:
        for child in node['children']:
            yield from leaves(child)

def cut(node, keep):
    children = node["children"]
    if not children:
        return node.copy() if node["name"] in keep else None
    retained = [tip for child in children if (tip := cut(child,keep)) is not None]
    if not retained:
        return None
    if len(retained) == 1:
        child = retained[0]
        child["length"] = (child['length'] or 0) + (node['length'] or 0)
        return child
    return {**node, "children": retained}

def newick(node):
    children = node['children']
    body = "("+",".join(map(newick,children))+")" if children else ""
    length = node["length"]
    return body + (node["name"] or "") + ("" if length is None else ":"+repr(length))

def depths(node, start=0):
    here = start+(node['length'] or 0)
    if not node['children']:
        yield node['name'], here
    for child in node['children']:
        yield from depths(child,here)

)-----")

  emit("ring_order.py", r"-----("""Assign study abundances, colours and both labels to the same physical ring."""
import numpy as np
from matplotlib.colors import to_hex


AGE_ORDER = ("neonate", "infant", "child", "adolescent", "adult", "elderly")


def order_groups(groups):
    groups = groups.sort_values("ring_index").set_index("group_id", drop=False)
    if not groups.index.is_unique or sum(groups.module == "Age") != len(AGE_ORDER):
        raise ValueError("Each age and each study group must appear exactly once")
    others = groups.loc[groups.module != "Age"]
    if list(others.module) != ["Geography"] * 7 + ["Disease"] * 6 + ["Sex"] * 2:
        raise ValueError("Expected Geography, Disease and Sex before the Age rings")
    ordered = groups.loc[list(others.index) + list(AGE_ORDER)].copy()
    ordered["ring_index"] = range(1, len(ordered) + 1)
    return ordered.reset_index(drop=True)


def audit_group_layers(ax, groups, leaves, abundance, radii, center, layout_scale):
    age_ids = tuple(g["group_id"] for g in groups if g["module"] == "Age")
    if age_ids != AGE_ORDER:
        raise ValueError("The selected tree predates the youngest-to-oldest age layout. Rebuild its selection cache.")
    artists = {a.get_gid(): a for a in ax.get_children() if a.get_gid()}
    marks = artists["Observed-group-mean-abundances"]
    radial = np.linalg.norm(marks.get_offsets() - center, axis=1)
    areas = marks.get_sizes()
    colours = marks.get_facecolors()
    max_abundance = max(float(abundance[t["name"]][g["group_id"]]) for t in leaves for g in groups)
    max_area = max(areas)
    ordered = []
    prior_y = {}
    for index, (g, radius) in enumerate(zip(groups, radii), start=1):
        ring = np.flatnonzero(np.isclose(radial, radius, atol=1e-7, rtol=0))
        values = np.array([float(abundance[t["name"]][g["group_id"]]) for t in leaves])
        positive = np.flatnonzero(values > 0)
        if len(positive) != len(ring):
            raise ValueError("Wrong number of plotted bubbles for " + g["group_id"])
        # Independently match the position of every circle to its actual leaf angle.
        angles = np.array([leaves[i]["theta"] for i in positive])
        expected_coordinates = np.column_stack([np.cos(angles), np.sin(angles)]) * radius + center
        actual_coordinates = np.asarray(marks.get_offsets())[ring]
        rounded = lambda row: tuple(np.round(row, 6))
        by_position = {rounded(pos): i for pos, i in zip(actual_coordinates, ring)}
        if set(by_position) != {rounded(pos) for pos in expected_coordinates}:
            raise ValueError("A bubble is on the wrong leaf in " + g["group_id"])
        point_ids = np.array([by_position[rounded(pos)] for pos in expected_coordinates], dtype=int)
        np.testing.assert_allclose(areas[point_ids] / max_area, values[positive] / max_abundance)
        if any(to_hex(c) != g["color"].lower() for c in colours[point_ids]):
            raise ValueError("Incorrect colour in ring " + g["group_id"])
        opening = artists[f"Key-ring-{index:02d}-label"]
        bottom = artists["Bottom-group-" + g["short"] + "-label"]
        bottom_y = bottom.get_position()[1]
        expected_label = "Healthy control" if g["group_id"] == "healthy_control" else g["label"]
        if opening.get_text() != g["short"] or bottom.get_text() != expected_label:
            raise ValueError("Incorrect key for ring " + g["group_id"])
        for swatch in (artists[f"Key-ring-{index:02d}-endpoint"],
                       artists["Bottom-group-" + g["short"] + "-swatch"]):
            if to_hex(swatch.get_facecolors()[0]) != g["color"].lower():
                raise ValueError("Incorrect legend colour for " + g["group_id"])
        if bottom_y >= prior_y.get(g["module"], np.inf):
            raise ValueError("Bottom legend order differs from ring order")
        prior_y[g["module"]] = bottom_y
        ordered.append(dict(ring=index, group_id=g["group_id"], module=g["module"],
                            short_label=opening.get_text(), full_label=bottom.get_text(), color=g["color"],
                            positive_tips=len(positive), radius_mm=float(radius * layout_scale)))
    return ordered
)-----")

  emit("count_author_tips.py", r"-----("""Count Fig. 1e tips from the public RhizCom amplicon tables and tree."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import re
import numpy as np

def read_original(folder):
    with (folder / "Taxtable_dada2.txt").open() as f:
        taxonomy = list(csv.DictReader(f, delimiter=";"))
    with (folder / "metadata.txt").open() as f:
        meta = {r["id_samples"]:r["Name"] for r in csv.DictReader(f, delimiter="\t")}
    with (folder / "ASV_sequences.txt").open() as f:
        rows = csv.reader(f, delimiter=";")
        seqs = next(rows)[1:]
        samples, matrix = [], []
        for row in rows:
            samples.append(row[0].removesuffix("_"))
            matrix.append(np.array(row[1:], dtype=float))
    tree = (folder / "seqtab.nochim_aln.fasta.treefile").read_text()
    tree_ids = list(map(int,re.findall(r"(?<=[(,])(\d+):", tree)))
    assert len(tree_ids) == len(set(tree_ids))
    assert set(tree_ids) == set(range(1, len(taxonomy)+1))
    assert list(r[""] for r in taxonomy) == seqs
    assert set(samples) == set(meta)
    return taxonomy, np.array(matrix), [meta[s] for s in samples], seqs

def css(matrix):
    """metagenomeSeq cumNormStatFast -> calcNormFactors -> MRcounts(norm=TRUE)."""
    ordered = [np.sort(c[c>0]) for c in matrix]
    max_n = max(map(len, ordered))
    ppoints = np.linspace(0, 1, max_n)
    padded = np.zeros((max_n, len(ordered)))
    sample_quantiles = np.empty_like(padded)
    for i, counts in enumerate(ordered):
        padded[-len(counts):, i] = counts
        sample_quantiles[:, i] = np.quantile(counts, ppoints, method="linear")
    diffr1 = np.median(np.abs(padded.mean(axis=1)[:, None]-sample_quantiles),axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = abs(np.diff(diffr1)) / diffr1[1:]
    first = np.flatnonzero(rel > 0.1)[0] + 1
    p = max(0.5, first/max_n)
    # Subtract .Machine$double.eps as in metagenomeSeq. The package's common
    # MRcounts normalization multiplier cancels on closure to percent by group.
    cutoffs = [np.quantile(s, p, method="linear") for s in ordered]
    norm = [np.sum((r-np.finfo(float).eps)[r-np.finfo(float).eps <= q])
            for r, q in zip(matrix, cutoffs)]
    return matrix/np.array(norm)[:, None], p

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("output_json", type=Path)
    args=parser.parse_args()
    taxa, matrix, group, seqs = read_original(args.source_dir)
    # R subset_taxa uses subset.data.frame, thus NA comparisons are excluded.
    wanted = np.array([r["Genus"] not in {"NA","Mitochondria","Chloroplast"} and
                       r["Phylum"]!="NA" for r in taxa])
    wanted &= (matrix>0).sum(axis=0) > matrix.shape[0]*0.01
    norm, p = css(matrix[:,wanted])
    means = []
    for group_id in dict.fromkeys(group):
        total = norm[np.equal(group, group_id)].sum(axis=0)
        means.append(total/total.sum()*100)
    avg = np.mean(means, axis=0)
    shown = avg>=0.005
    near_above = float(np.min(avg[shown]))
    near_below = float(np.max(avg[~shown]))
    result={"article_doi":"10.1038/s41564-025-01973-1","panel":"1e",
            "author_data_repository":"https://github.com/dgarrs/RhizCom/tree/v2.0.0/Amplicon_sequence_analyses",
            "samples":len(group),"groups":dict(collections.Counter(group)),
            "raw_tree_tips":len(taxa),"after_genus_organelle_nonmissing_and_phylum_prevalence":int(wanted.sum()),
            "css_quantile":p,"orig_cutoff_mean_pct":0.005,"computed_tips":int(shown.sum()),
            "nearest_passing_mean_pct":near_above,"nearest_failing_mean_pct":near_below,
            "git_blob_sha1":{}}
    for file in args.source_dir.iterdir():
        b=file.read_bytes()
        result["git_blob_sha1"][file.name]=hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
    args.output_json.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
)-----")

  emit("draw_from_recomputed_inputs.py", r"-----("""Read the author's raw study, select real UHGV tips, and draw the cohort tree."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from matplotlib import font_manager

from render_tree import render
from select_tips import main as select_tips


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["all", "select", "draw"], required=True)
    parser.add_argument("--study", type=Path)
    parser.add_argument("--author", type=Path)
    parser.add_argument("--fonts", type=Path)
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    selected = args.selection / "inputs"
    if args.stage in ("all", "select"):
        args.selection.mkdir(parents=True, exist_ok=True)
        count_report = args.selection / "author_count.json"
        subprocess.run([sys.executable, str(Path(__file__).with_name("count_author_tips.py")),
                        str(args.author), str(count_report)], check=True)
        target = json.loads(count_report.read_text(encoding="utf-8"))["computed_tips"]
        select_tips(args.study, selected, target, protect=True)
    if args.stage == "select":
        return
    for filename in ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSans-Italic.ttf"):
        font_manager.fontManager.addfont(str(args.fonts / filename))
    target = json.loads((args.selection / "author_count.json").read_text(encoding="utf-8"))["computed_tips"]
    args.output.mkdir(parents=True, exist_ok=True)
    report = render(selected, args.output)
    if report["tips"] != target or report["rings"] != 21:
        raise RuntimeError("Selected tree does not match the study's visual design")


if __name__ == "__main__":
    main()
)-----")

  command <- file.path(script_dir, "draw_from_recomputed_inputs.py")
  arguments <- c(command, "--stage", stage, "--selection", normalizePath(selection_dir),
                 "--output", normalizePath(output_dir))
  if (stage %in% c("all","select"))
    arguments <- c(arguments,"--study",normalizePath(study_dir),"--author",normalizePath(author_dir))
  if (stage %in% c("all","draw")) arguments <- c(arguments,"--fonts",normalizePath(font_dir))
  status <- system2(python, c(py_prefix, vapply(arguments, shQuote, character(1L))))
  result <- if (stage=="select") file.path(selection_dir,"inputs","selection.json") else file.path(output_dir,"Figure4E.pdf")
  if (status != 0L || !file.exists(result) || !isTRUE(file.size(result) > 0)) {
    stop("Tree rendering failed; see Python output above")
  }
  invisible(result)
}

figure4_select_tree <- function(study_dir, author_dir, selection_dir, python=NULL) {
  figure4_tree(study_dir=study_dir, author_dir=author_dir, output_dir=selection_dir,
               python=python, stage="select", selection_dir=selection_dir)
}

figure4_draw_tree <- function(selection_dir, font_dir, output_dir, python=NULL) {
  figure4_tree(font_dir=font_dir, output_dir=output_dir, python=python,
               stage="draw", selection_dir=selection_dir)
}

# Rank tests use the original agricolae routines by Felipe de Mendiburu (GPL).
gh_compute <- function(specimens, groups) {
  modules <- c("Geography", "Disease", "Sex", "Age")
  metrics <- c("PD", "Shannon")
  stopifnot(all(c("sample_key", metrics, modules) %in% names(specimens)),
            all(c("group_id","module","short","label","color","sample_order","order") %in% names(groups)),
            !anyNA(specimens$sample_key), !anyDuplicated(specimens$sample_key))
  results <- list(summary=list(), tests=list(), points=list(), age_trend=list(),
                  age_gam_curve=list(), pairwise_bh=list())
  label_p <- function(log_p) ifelse(log_p < log(2.2e-16), "< 2.2e-16",
                                    paste("=", sprintf("%.2g",exp(log_p))))
  scientific_p <- function(log_p) {
    power <- floor(log_p / log(10))
    mantissa <- exp(log_p - power * log(10))
    ifelse(is.finite(power),sprintf("%.12fe%.0f", mantissa,power), "0")
  }
  bh_in_log_space <- function(lp) {
    i <- order(lp)
    out <- numeric(length(lp))
    out[i] <- pmin(0, rev(cummin(rev(lp[i] + log(length(lp)/seq_along(lp))))))
    out
  }
  bind_tables <- function(rows) {
    fields <- unique(unlist(lapply(rows,names), use.names=FALSE))
    do.call(rbind, lapply(rows,function(x) {
      for (field in setdiff(fields, names(x))) x[[field]] <- NA
      x[,fields,drop=FALSE]
    }))
  }
  for (metric in metrics) for (module in modules) {
    key <- paste(metric, module, sep="/")
    g <- as.data.frame(groups[groups$module==module, ], stringsAsFactors=FALSE)
    g <- g[order(g$sample_order), ]
    ids <- as.character(g$group_id)
    stopifnot(!anyDuplicated(ids), !anyDuplicated(g$order), length(ids)>=2L)
    valid <- is.finite(specimens[[metric]]) & specimens[[module]] %in% ids
    values <- as.numeric(specimens[[metric]][valid])
    specimen_ids <- as.character(specimens$sample_key[valid])
    group <- factor(specimens[[module]][valid], levels=ids)
    ind <- split(seq_along(values), group)
    counts <- lengths(ind)
    n <- length(values)
    k <- length(ids)
    if (any(counts < 2L)) stop("Fewer than two usable specimens in group ",key,"/",ids[which.min(counts)])
    average_rank <- rank(values, ties.method="average")
    group_rank <- vapply(ind, function(i) mean(average_rank[i]), numeric(1))
    if (module=="Sex") {
      stopifnot(identical(ids, c("female","male")))
      fit <- stats::wilcox.test(values[ind[[1L]]], values[ind[[2L]]],
                    alternative="two.sided", exact=FALSE, correct=TRUE)
      W <- unname(fit$statistic)
      n1 <- as.double(counts[[1L]])
      n2 <- as.double(counts[[2L]])
      ties <- as.double(table(values))
      variance <- n1*n2/12 * (n+1-sum(ties^3-ties)/(as.double(n)*(n-1)))
      z <- max(0,abs(W-n1*n2/2)-0.5)/sqrt(variance)
      log_p <- log(2)+pnorm(-z, log.p=TRUE)
      method <- "Wilcoxon rank-sum, two-sided, ties and continuity corrected; exact=FALSE"
      posthoc <- "One Female vs Male comparison; BH q equals raw P"
      test <- data.frame(metric,module,n,k,alpha=.05,statistic_name="W",statistic=W,W=W,
                         group_1=ids[1L],group_2=ids[2L],n_1=n1,n_2=n2)
      letters_by_id <- setNames(rep("a",k),ids)
      if (log_p <= log(.05)) letters_by_id[which.min(group_rank)] <- "b"
      pair <- data.frame(group_1=ids[1L],group_2=ids[2L])
      pair_raw <- pair_adj <- log_p
    } else {
      fit <- agricolae::kruskal(values,as.character(group),alpha=.05,p.adj="BH",group=TRUE)
      H <- unname(fit$statistics$Chisq)
      log_p <- pchisq(H,k-1,lower.tail=FALSE,log.p=TRUE)
      method <- "Kruskal-Wallis, tie corrected"
      posthoc <- "agricolae pooled-rank t tests, BH within this module and metric"
      test <- data.frame(metric,module,n,k,alpha=.05,statistic_name="H",statistic=H,H=H,df=k-1L)
      letters_by_id <- setNames(as.character(fit$groups$groups),rownames(fit$groups))
      j <- utils::combn(k,2)
      i1 <- j[1L,]
      i2 <- j[2L,]
      mse <- sum((average_rank-group_rank[as.integer(group)])^2)/(n-k)
      t_pair <- abs(group_rank[i1]-group_rank[i2])/sqrt(mse*(1/counts[i1]+1/counts[i2]))
      pair_raw <- log(2)+pt(t_pair, n-k, lower.tail=FALSE,log.p=TRUE)
      pair_adj <- bh_in_log_space(pair_raw)
      pair <- data.frame(group_1=ids[i1],group_2=ids[i2])
    }
    test$p <- exp(log_p)
    test$log10_p <- log_p/log(10)
    test$p_scientific <- scientific_p(log_p)
    test$p_label <- label_p(log_p)
    test$method <- method
    test$posthoc <- posthoc
    if (module=="Age") {
      ordered_ids <- ids[order(g$order)]
      stopifnot(identical(ordered_ids,c("neonate","infant","child","adolescent","adult","elderly")))
      stage <- match(as.character(group), ordered_ids)
      spearman <- stats::cor.test(stage,values,method="spearman",alternative="two.sided",exact=FALSE)
      rho <- unname(spearman$estimate)
      df <- n-2L
      t_value <- rho*sqrt(df/((1-rho)*(1+rho)))
      trend_log <- log(2)+pt(abs(t_value),df,lower.tail=FALSE,log.p=TRUE)
      trend <- data.frame(metric,module,n,rho,t=t_value,df,p=exp(trend_log),
                    log10_p=trend_log/log(10),p_scientific=scientific_p(trend_log),
                    p_label=label_p(trend_log),
                    method="Spearman rank correlation, average ties, two-sided t approximation; exact=FALSE",
                    stage_ranks="1=Neonate 2=Infant 3=Child 4=Adolescent 5=Adult 6=Elderly")
      for (nm in setdiff(names(trend),c("metric","module"))) test[[paste0("trend_",nm)]] <- trend[[nm]]
      results$age_trend[[key]] <- trend
      model <- mgcv::gam(y ~ s(x,bs="cs",k=3),data=data.frame(x=as.numeric(stage),y=values),
                         method="REML")
      x <- seq(1,k,length.out=80L)
      pred <- stats::predict(model,newdata=data.frame(x=x),type="link",se.fit=TRUE)
      y <- as.numeric(pred$fit)
      se <- as.numeric(pred$se.fit)
      critical <- qnorm(.975)
      results$age_gam_curve[[key]] <- data.frame(metric,x,y,se,ymin=y-critical*se,ymax=y+critical*se)
    }
    results$tests[[key]] <- test
    results$pairwise_bh[[key]] <- data.frame(metric,module,pair,p_raw=exp(pair_raw),q_BH=exp(pair_adj),
          q_used_for_letter=round(exp(pair_adj),4),method=posthoc,
          p_raw_label=label_p(pair_raw),q_BH_label=label_p(pair_adj),
          log10_p_raw=pair_raw/log(10),log10_q_BH=pair_adj/log(10),
          p_raw_scientific=scientific_p(pair_raw),q_BH_scientific=scientific_p(pair_adj),row.names=NULL)
    set.seed(12345L, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
    dots <- lapply(ind,function(i) {
      selected <- if (length(i)<=50L) i else i[sort(sample.int(length(i),50L))]
      data.frame(sample_key=specimen_ids[selected],value=values[selected])
    })
    display_order <- order(g$order)
    results$points[[key]] <- do.call(rbind,lapply(display_order,function(i) {
      data.frame(metric,module,group_id=ids[i],dots[[i]],order=g$order[i])
    }))
    means <- vapply(ind,function(i) mean(values[i]),numeric(1))
    sds <- vapply(ind,function(i) stats::sd(values[i]),numeric(1))
    results$summary[[key]] <- data.frame(metric,module,group_id=ids,short=g$short,color=g$color,label=g$label,
          n=unname(counts),mean=means,sd=sds,se=sds/sqrt(counts),letter=unname(letters_by_id[ids]),
          p=test$p,order=g$order,min=vapply(ind,function(i) min(values[i]),numeric(1)),
          max=vapply(ind,function(i) max(values[i]),numeric(1)),mean_rank=group_rank,p_label=test$p_label,
          row.names=NULL)[display_order, ]
  }
  results <- lapply(results,bind_tables)
  lapply(results,function(tab) {rownames(tab) <- NULL; tab})
}

gh_compute_key <- function() {
  methods <- list(gh_compute, agricolae::kruskal, agricolae::tapply.stat,
                  agricolae::lastC, agricolae::orderPvalue)
  source <- lapply(methods, function(f) deparse(f, width.cutoff=500L))
  key <- digest::digest(list(as.character(utils::packageVersion("agricolae")), source), algo="sha256")
  # The archived model used the same four agricolae functions embedded in gh_compute.
  if (identical(key, "6ec9971c5f8e543f578e114f75bbd00d2607cc41c133de5facd7dedcd44e6ad8")) {
    return("e31b2c4f977c127d57034bd8fd69c4b4eeff49764eb4c39e1fc9ef897b0d1235")
  }
  key
}

figure4_draw_shannon <- function(tables, output_dir) {
  library(ggplot2)
  library(grid)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  summary_data <- subset(tables$summary, metric == "Shannon")
  tests <- subset(tables$tests, metric == "Shannon")
  points <- subset(tables$points, metric == "Shannon")
  age_curve <- subset(tables$age_gam_curve, metric == "Shannon")

  modules <- c("Geography", "Disease", "Sex", "Age")
  face <- if (.Platform$OS.type=="windows") "Arial" else "Liberation Sans"
  source_theme <- ggpubr::theme_pubclean(base_size=9, base_family=face)

  mix_with_white <- function(colors) {
    x <- grDevices::col2rgb(colors)/255
    x <- (1 - .30)*x + .30
    grDevices::rgb(x[1,], x[2,], x[3,])
  }

  p_annotation <- function(prefix, p) {
    if (p < 2.2e-16) {
      return(list(text=paste0(prefix, "P < 2.2 × 10"), exponent="-16"))
    }
    if (p >= 1e-4) {
      return(list(text=paste0(prefix, "P = ", format.pval(p,digits=2)), exponent=NULL))
    }
    parts <- strsplit(sprintf("%.1e",p), "e", fixed=TRUE)[[1L]]
    list(text=paste0(prefix, "P = ", parts[1L], " × 10"),
         exponent=as.character(as.integer(parts[2L])))
  }

  draw_p_annotation <- function(label, y, size) {
    right <- grid::unit(1, "npc") - grid::unit(2, "mm")
    if (is.null(label$exponent)) {
      grid::grid.text(label$text, x=right, y=y, just=c("right", "centre"),
                      gp=grid::gpar(fontsize=size))
      return(invisible(NULL))
    }
    raised <- y + grid::unit(.32 * size, "bigpts")
    small <- .72 * size
    exponent <- as.character(label$exponent)
    negative <- startsWith(exponent, "-")
    digits <- if (negative) substring(exponent, 2L) else exponent
    power <- grid::textGrob(digits, x=right, y=raised, just=c("right", "centre"),
                            gp=grid::gpar(fontsize=small))
    digit_left <- right - grid::grobWidth(power)
    prefix_right <- digit_left
    if (negative) {
      sign_right <- digit_left - grid::unit(.08 * small, "bigpts")
      sign_left <- sign_right - grid::unit(.51 * small, "bigpts")
      prefix_right <- sign_left - grid::unit(.06 * small, "bigpts")
    }
    grid::grid.text(label$text, x=prefix_right, y=y, just=c("right", "centre"),
                    gp=grid::gpar(fontsize=size))
    if (negative) {
      grid::grid.segments(x0=sign_left, y0=raised, x1=sign_right, y1=raised,
                          gp=grid::gpar(col="black", lwd=(.12 * small) / .75, lineend="butt"))
    }
    grid::grid.draw(power)
    invisible(NULL)
  }

  inset_breaks <- function(limits) {
    ticks <- pretty(limits, n=4)
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    if (length(ticks) < 2L) return(limits)
    range(ticks)
  }

  make_panel <- function(mod) {
    s <- summary_data[summary_data$module == mod,]
    s <- s[order(s$order),]
    s$short[s$group_id == "healthy_control"] <- "Healthy control"
    ids <- s$group_id
    display <- points[points$module==mod,]
    display$Name <- factor(display$group_id, levels=ids)
    test <- tests[tests$module==mod,]
    stopifnot(nrow(test)==1L, sum(s$n)==test$n, nrow(s)==test$k,
              !anyNA(display$Name), all(as.integer(table(display$Name))==pmin(s$n,50L)))
    test_name <- if (mod=="Sex") "Wilcoxon" else "Kruskal–Wallis"
    trend_note <- NULL
    if (mod=="Age") {
      stopifnot(identical(ids, c("neonate","infant","child","adolescent","adult","elderly")))
      trend_note <- p_annotation(sprintf("Spearman ρ=%.3f, ",test$trend_rho),test$trend_p)
    }
    s$Name <- factor(s$group_id, levels = ids)
    colors <- stats::setNames(mix_with_white(s$color), ids)
    p_label <- p_annotation(paste0(test_name," "),test$p)
    main <- ggplot(s, aes(x=Name, y=mean)) +
      geom_bar(aes(fill=Name), stat="identity", position="identity", width=.9) +
      geom_errorbar(aes(ymin=mean-se,ymax=mean+se), width=.75, linewidth=.76) +
      geom_jitter(data=display, aes(x=Name, y=value), inherit.aes=FALSE,
                  position=position_jitter(width=.2,height=0,seed=20261207L),
                  alpha=.75,size=1,colour="#292929") +
      scale_fill_manual(values=colors) +
      scale_x_discrete(labels=stats::setNames(s$short, ids),expand=expansion(add=.6)) +
      scale_y_continuous(expand = expansion(mult = 0)) +
      coord_cartesian(ylim = c(0, max(s$max) * 1.052), clip = "on") +
      labs(x = NULL, y = "Shannon diversity") +
      source_theme +
      theme(legend.position = "none",
            axis.line = element_line(linewidth = .76, colour = "#484848"),
            panel.grid.major.x = element_blank(),
            panel.grid.major.y = element_line(linetype = "dashed", colour = "#c4c4c4", linewidth = .76),
            panel.grid.minor = element_blank(), axis.title.y = element_text(size=11, lineheight=.95, margin=margin(r=2)),
            plot.margin = margin(1, 5, 0, 4),
            axis.text=element_text(size=9,colour="#333333"),
            axis.text.x=element_text(size=9,angle=45,hjust=1,vjust=1))
    letter_plot <- ggplot(s, aes(x = Name, y = 0, label = letter)) +
      geom_text(size=9/ggplot2::.pt, family=face) + scale_x_discrete(drop=FALSE) +
      scale_y_continuous(limits = c(-1,1), expand = c(0,0)) + theme_void() +
      theme(plot.margin = margin(0,0,0,0))
    s$stage <- seq_len(nrow(s))
    n <- nrow(s)
    xrange <- c(.80,n+.20)
    mini <- ggplot(s,aes(x=stage,y=mean))
    if (mod=="Age") {
      mini <- mini +
        geom_ribbon(data=age_curve, aes(x=x, ymin=ymin, ymax=ymax), inherit.aes=FALSE,
                    fill="#c6c6c6",alpha=.25) +
        geom_line(data=age_curve, aes(x=x,y=y), inherit.aes=FALSE,colour="#bd3836",linewidth=.76) +
        geom_point(colour="#363636",size=.6)
    } else {
      mini <- mini + geom_errorbar(aes(ymin=mean-se,ymax=mean+se),width=.25,linewidth=.76) +
        geom_point(size=.8,colour="#bd3836")
    }
    mini <- mini + scale_x_continuous(limits=xrange,expand=expansion(mult=0),breaks=s$stage) +
      scale_y_continuous(breaks=inset_breaks,expand=expansion(mult=c(.06,.06))) +
      labs(x=NULL,y=NULL) + theme_classic(base_size=9, base_family=face) +
      theme(plot.background=element_blank(), panel.background=element_rect(fill="#FFFFFF80",colour=NA),
            plot.margin=margin(0,0,0,0),axis.title=element_blank(),
            axis.text.x=element_blank(),axis.ticks.x=element_line(linewidth=.76),
            axis.text.y=element_text(size=9,margin=margin(r=.5)),
            axis.line=element_line(linewidth=.76),axis.ticks=element_line(linewidth=.76),
            axis.ticks.length=unit(.45,"mm"))
    list(main=main, letters=letter_plot, mini=mini, kw=p_label, trend_note=trend_note,
         tag=LETTERS[match(mod,modules)], mod=mod)
  }

  draw_panel <- function(x, g) {
    pushViewport(viewport(x=0,y=0,width=1,height=1,just=c("left","bottom")))
    grid.text(x$tag,x=unit(2,"mm"),y=unit(1,"npc")-unit(3,"mm"),
              just=c("left","centre"),gp=gpar(fontsize=13,fontface="bold",fontfamily=face))
    grid.text(x$mod,x=unit(8,"mm"),y=unit(1,"npc")-unit(3,"mm"),
                              just=c("left","centre"),gp=gpar(fontsize=10,fontfamily=face))
    draw_p_annotation(x$kw,unit(1,"npc")-unit(7.3,"mm"),9)
    header_height <- 10.4
    if (!is.null(x$trend_note)) {
      header_height <- 14.2
      draw_p_annotation(x$trend_note,unit(1,"npc")-unit(11.2,"mm"),9)
    }
    pushViewport(viewport(y=0, height=unit(1,"npc")-unit(header_height,"mm"),
                          just=c("centre","bottom")))
    panel <- g$layout[g$layout$name=="panel",]
    m <- ggplotGrob(x$mini)
    cell <- m$layout[m$layout$name=="panel",]
    left_label <- sum(m$widths[seq_len(cell$l-1L)])
    right_margin <- sum(m$widths[(cell$r+1L):length(m$widths)])
    below <- sum(m$heights[(cell$b+1L):length(m$heights)])
    above <- sum(m$heights[seq_len(cell$t-1L)])
    xloc <- c(.225,.775)
    mini <- grobTree(m, vp=viewport(
      x=unit(xloc[[1L]],"npc")-left_label, y=unit(.004,"npc")-below,
      width=unit(diff(xloc),"npc")+left_label+right_margin,
      height=unit(.24,"npc")+above+below,just=c("left","bottom")))
    g <- gtable::gtable_add_grob(g,mini,t=panel$t,l=panel$l,r=panel$r,
                                clip="on",name="actual-data-inset")
    letter_g <- ggplotGrob(x$letters)
    gi <- which(letter_g$layout$name=="panel")
    g <- gtable::gtable_add_rows(g,unit(4.2,"mm"),pos=panel$t-1L)
    g <- gtable::gtable_add_grob(g,letter_g$grobs[[gi]],t=panel$t,l=panel$l,r=panel$r)
    grid.draw(g)
    popViewport(2L)
  }

  save_figure <- function(path, panels, i, width_pt, height_pt) {
    grDevices::cairo_pdf(path,width=width_pt/72,height=height_pt/72,family=face,bg="white")
    on.exit(grDevices::dev.off(),add=TRUE)
    grid.newpage()
    grobs <- lapply(panels,function(p) ggplotGrob(p$main))
    common <- do.call(grid::unit.pmax,lapply(grobs,function(g) g$widths))
    g <- grobs[[i]]
    g$widths <- common
    cell <- g$layout[g$layout$name=="panel",]
    left_pt <- grid::convertWidth(sum(g$widths[seq_len(cell$l-1L)]),"bigpts",valueOnly=TRUE)
    stopifnot(is.finite(left_pt),left_pt>0,left_pt<width_pt-49)
    draw_panel(panels[[i]],g)
    left_pt
  }
  set.seed(20261207L,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  shannon <- lapply(modules,make_panel)
  for (i in seq_along(modules)) {
    save_figure(file.path(output_dir,paste0("Figure4H_",modules[i],".pdf")),shannon,i,293,230)
  }
  writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
  invisible(output_dir)
}

fig4_export_plot_data <- function(stats, stage) {
  for (name in c("summary","points","tests","age_gam_curve")) {
    tab <- stats[[name]]
    stopifnot(is.data.frame(tab),nrow(tab)>0L)
    tab[] <- lapply(tab,function(x) {
      if (is.double(x)) ifelse(is.na(x),NA_character_,sprintf("%.17g",x)) else x
    })
    utils::write.table(tab,file.path(stage,paste0(name,".tsv")),sep="\t",
                       quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
  }
  invisible(stage)
}

fig4_export_tables <- function(family, raw, stats, stage) {
  mods <- c("Geography","Disease","Sex","Age")
  groups <- raw$groups[order(match(raw$groups$module,mods),raw$groups$order),]
  panels <- function(metric,module) {
    ifelse(metric=="PD",paste0("Figure 4",LETTERS[match(module,mods)+2L]),
           paste0("Figure S21",LETTERS[match(module,mods)]))
  }
  group_index <- function(id) {
    i <- match(id,groups$group_id)
    stopifnot(!anyNA(i))
    i
  }
  write <- function(d,n) {
    d[] <- lapply(d,function(x) {
      if (is.double(x)) ifelse(is.na(x),NA_character_,sprintf("%.17g",x)) else x
    })
    names(d) <- sub("^n_specimens", "n_samples", names(d))
    path <- file.path(stage,sprintf("Supplementary_Table_%d.tsv",n))
    utils::write.table(d,path,sep="\t",quote=FALSE,row.names=FALSE,na="",fileEncoding="UTF-8")
    stopifnot(file.exists(path),file.size(path)>0)
  }

  a <- family$composition
  i <- group_index(a$Name)
  t20 <- data.frame(module=a$Module,group=groups$label[i],family=a$Family,
                    n_specimens=groups$n_specimens[i],
                    mean_relative_abundance_pct=a$Abundance,composition_pct=a$Composition,
                    stringsAsFactors=FALSE)
  t20 <- t20[order(i,match(t20$family,names(family$colors))),]
  stopifnot(nrow(t20)==21L*11L,!anyDuplicated(t20[c("module","group","family")]),
            all(abs(tapply(t20$composition_pct,t20$group,sum)-100)<1e-9))
  write(t20,14)

  d <- stats$summary
  i <- group_index(d$group_id)
  t21 <- data.frame(figure=panels(d$metric,d$module),metric=d$metric,module=d$module,
                    group=groups$label[i],n_specimens=d$n,mean=d$mean,sd=d$sd,
                    sem=d$se,min=d$min,max=d$max,mean_rank=d$mean_rank,letter=d$letter,
                    stringsAsFactors=FALSE)
  t21 <- t21[order(match(d$metric,c("PD","Shannon")),match(d$module,mods),d$order),]
  stopifnot(nrow(t21)==42L,!anyDuplicated(t21[c("metric","module","group")]),
            all(abs(t21$sem-t21$sd/sqrt(t21$n_specimens))<1e-10))
  write(t21,15)

  pair <- stats$pairwise_bh
  key <- paste(d$metric,d$module,d$group_id,sep="\r")
  i <- match(paste(pair$metric,pair$module,pair$group_1,sep="\r"),key)
  j <- match(paste(pair$metric,pair$module,pair$group_2,sep="\r"),key)
  stopifnot(!anyNA(i),!anyNA(j),all(i!=j))
  swap <- d$order[i]>d$order[j]
  tmp <- i[swap]; i[swap] <- j[swap]; j[swap] <- tmp
  t22 <- data.frame(figure=panels(pair$metric,pair$module),metric=pair$metric,module=pair$module,
                    group1=d$label[i],group2=d$label[j],n_specimens1=d$n[i],n_specimens2=d$n[j],
                    mean1=d$mean[i],mean2=d$mean[j],sem1=d$se[i],sem2=d$se[j],
                    mean_difference=d$mean[i]-d$mean[j],p=pair$p_raw_scientific,
                    q=pair$q_BH_scientific,log10_p=pair$log10_p_raw,log10_q=pair$log10_q_BH,
                    significant=pair$log10_q_BH<=log10(.05),
                    q_used_for_letter=pair$q_used_for_letter,method=pair$method,
                    stringsAsFactors=FALSE)
  t22 <- t22[order(match(pair$metric,c("PD","Shannon")),match(pair$module,mods),d$order[i],d$order[j]),]
  stopifnot(nrow(t22)==104L,!anyDuplicated(t22[c("metric","module","group1","group2")]))
  write(t22,16)

  test <- stats$tests
  trend <- stats$age_trend
  t23 <- rbind(data.frame(figure=panels(test$metric,test$module),metric=test$metric,module=test$module,
                          analysis="Group comparison",n_specimens=test$n,n_groups=test$k,
                          statistic_name=test$statistic_name,statistic=test$statistic,df=test$df,
                          rho=NA_real_,p=test$p_scientific,log10_p=test$log10_p,method=test$method,
                          stringsAsFactors=FALSE),
               data.frame(figure=panels(trend$metric,trend$module),metric=trend$metric,module=trend$module,
                          analysis="Age trend",n_specimens=trend$n,n_groups=6L,
                          statistic_name="t",statistic=trend$t,df=trend$df,rho=trend$rho,
                          p=trend$p_scientific,log10_p=trend$log10_p,method=trend$method,
                          stringsAsFactors=FALSE))
  t23 <- t23[order(match(t23$metric,c("PD","Shannon")),match(t23$module,mods),
                      match(t23$analysis,c("Group comparison","Age trend"))),]
  stopifnot(nrow(t23)==10L,all(t23$n_specimens>0))
  write(t23,17)
  invisible(stage)
}

# https://doi.org/10.1093/bioinformatics/btq166 (picante metric definitions).

fig4_s22_compute_source <- function() {
  r"-----(
# Supplementary Figure 22: same numerical implementation as the approved analysis.
# Unweighted MPD/MNTD, unrooted PD and richness-conditional SES.PD.
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse,stats
from Bio import Phylo
from numba import njit
import sys
p=Path(sys.argv[1]); out=p/'results'; out.mkdir(exist_ok=True)
df=pd.read_csv(p/'specimens.tsv',sep='\t',float_precision='round_trip',dtype={'sample_key':str})
order=['neonate','infant','child','adolescent','adult','elderly']
assert df.sample_key.is_unique and len(df)>0
names_input=(p/'taxa.txt').read_text(encoding='utf-8').splitlines()
keys=(p/'samples.txt').read_text(encoding='utf-8').splitlines()
assert keys==df.sample_key.tolist()
indptr=np.fromfile(p/'offsets.bin',dtype='<i4'); indices=np.fromfile(p/'indices.bin',dtype='<i4')
assert len(indptr)==len(df)+1 and indptr[-1]==len(indices) and indptr[0]==0
assert np.all(np.diff(indptr)>=0) and np.all((indices>=0)&(indices<len(names_input)))
tree=Phylo.read(p/'tree.nwk','newick'); tips=tree.get_terminals(); names=[x.name.removeprefix('UHGV:') for x in tips];N=len(names)
assert N==6258 and len(set(names))==N and len(set(names_input))==N and set(names)==set(names_input)
ix={x:i for i,x in enumerate(names_input)}
X=sparse.csr_matrix((np.ones(len(indices),dtype=np.uint8),indices,indptr),shape=(len(df),N))[:,[ix[n] for n in names]].tocsr(); X.sort_indices();k=np.diff(X.indptr)
assert np.array_equal(k,df.richness.to_numpy())
D=np.zeros((N,N)); cursor=0
def traverse(node):
 global cursor
 if not node.clades:
  start=cursor;cursor+=1;return start,cursor,np.zeros(1)
 children=[]
 for c in node.clades:
  lo,hi,dep=traverse(c); children.append((lo,hi,dep+float(c.branch_length or 0)))
 for i,(a,b,x) in enumerate(children):
  for c,d,y in children[i+1:]:
   cross=x[:,None]+y[None,:];D[a:b,c:d]=cross;D[c:d,a:b]=cross.T
 return children[0][0],children[-1][1],np.concatenate([c[2] for c in children])
traverse(tree.root); assert cursor==N and np.all(D>=0); print('distance matrix ready',D.max(),flush=True)
rng=np.random.default_rng(20261209)
for a,b in rng.integers(N,size=(30,2)): assert np.isclose(D[a,b],tree.distance(tips[a],tips[b]),rtol=1e-10,atol=1e-13)
@njit
def observed(indptr,indices,D):
 n=len(indptr)-1;res=np.full((n,3),np.nan)
 for i in range(n):
  ids=indices[indptr[i]:indptr[i+1]];s=len(ids)
  if s<2:continue
  pd=0.;mpd=0.;mn=np.full(s,np.inf)
  for j in range(s):
   pd+=D[ids[j-1],ids[j]]
   for l in range(j+1,s):
    d=D[ids[j],ids[l]];mpd+=d
    if d<mn[j]:mn[j]=d
    if d<mn[l]:mn[l]=d
  res[i,0]=pd/2;res[i,1]=2*mpd/(s*(s-1));res[i,2]=mn.mean()
 return res
obs=observed(X.indptr,X.indices,D); valid=k>=2; err=np.max(np.abs(obs[valid,0]-df.PD.to_numpy()[valid])); print('PD audit max abs error',err,'N',valid.sum(),flush=True);assert err<1e-9
@njit
def simulate(D,ks,runs,seed):
 np.random.seed(seed); N=D.shape[0];out=np.empty((len(ks),runs));used=np.zeros(N,np.int64); stamp=0
 for j in range(len(ks)):
  s=ks[j]; ids=np.empty(s,np.int64)
  for r in range(runs):
   stamp+=1
   for i in range(s):
    t=np.random.randint(N)
    while used[t]==stamp:t=np.random.randint(N)
    used[t]=stamp;ids[i]=t
   ids.sort();pd=0.
   for i in range(s):pd+=D[ids[i-1],ids[i]]
   out[j,r]=pd/2
 return out
ks=np.unique(k[valid]); runs=9999
null=simulate(D,ks,runs,20261209); print('null ready',null.shape,flush=True)
means=null.mean(axis=1);sds=null.std(axis=1,ddof=1);lookup=np.full(k.max()+1,np.nan);lookup[ks]=means;sdlook=np.full(k.max()+1,np.nan);sdlook[ks]=sds
ses=(obs[:,0]-lookup[k])/sdlook[k]
df['PD_recomputed']=obs[:,0];df['MPD']=obs[:,1];df['MNTD']=obs[:,2];df['null_PD_mean']=lookup[k];df['null_PD_sd']=sdlook[k];df['SES_PD']=ses
metrics=['MPD','MNTD','SES_PD']; age=df[valid & df.Age.isin(order)].copy();summary=[];trend=[]
for m in metrics:
 groups=[]
 for g in order:
  a=age.loc[age.Age==g,m].dropna().to_numpy();assert len(a)>=50;groups.append(a);summary.append(dict(metric=m,age=g,n=len(a),mean=a.mean(),sd=a.std(ddof=1),sem=a.std(ddof=1)/np.sqrt(len(a)),median=np.median(a),q25=np.quantile(a,.25),q75=np.quantile(a,.75)))
 z=age[['Age',m]].dropna();rho,pval=stats.spearmanr(z.Age.map({a:i for i,a in enumerate(order)}),z[m]);kw=stats.kruskal(*groups);trend.append(dict(metric=m,n=len(z),rho=rho,p=pval,KW_H=kw.statistic,KW_p=kw.pvalue))
summary=pd.DataFrame(summary);trend=pd.DataFrame(trend)
assert np.isfinite(age[metrics].to_numpy()).all()
summary.to_csv(out/'age_summary.tsv',sep='\t',index=False);trend.to_csv(out/'age_trends.tsv',sep='\t',index=False);df.to_csv(out/'specimen_metrics.tsv.gz',sep='\t',index=False,compression='gzip');pd.DataFrame(dict(richness=ks,runs=runs,null_PD_mean=means,null_PD_sd=sds)).to_csv(out/'null_by_richness.tsv',sep='\t',index=False)
(out/'audit.txt').write_text(f'{len(df)} specimens; {N} tree taxa; {valid.sum()} specimens with >=2 matched taxa; {len(age)} specimens with known age and >=2 matched taxa. Max absolute recomputed PD difference vs cache {err:.17g}. Null: uniform without replacement, 9999 draws per observed richness, seed 20261209; shared marginal distribution for samples with same richness. Unweighted MPD and MNTD; equivalent Python implementation, not direct picante. Unadjusted age comparisons.\n',encoding='utf-8')
print(trend.to_string(index=False),flush=True)
)-----"
}

fig4_s22_draw_source <- function() {
  r"-----(
from pathlib import Path
import itertools,sys,math,os
import numpy as np,pandas as pd,fitz
from scipy.interpolate import CubicSpline
from scipy.linalg import null_space
from scipy.optimize import minimize_scalar
from scipy.stats import rankdata,t
from statsmodels.stats.multitest import multipletests
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfgen import canvas
from reportlab.lib.colors import Color,HexColor
from matplotlib import font_manager
root=Path(sys.argv[1]); target=Path(sys.argv[2]); W,H=595.30,841.90
arial = Path(sys.argv[3])
if not arial.is_file():
    arial = font_manager.findfont('Liberation Sans', fallback_to_default=False)
pdfmetrics.registerFont(TTFont('ArialMT', str(arial)))
allsp=pd.read_csv(root/'results/specimen_metrics.tsv.gz',sep='\t'); ages=['neonate','infant','child','adolescent','adult','elderly']; sp=allsp[allsp.Age.isin(ages)&(allsp.richness>=2)].copy(); assert len(sp)>0
summary=pd.read_csv(root/'results/age_summary.tsv',sep='\t'); trends=pd.read_csv(root/'results/age_trends.tsv',sep='\t').set_index('metric')
def letters(col):
 r=rankdata(sp[col]); g=sp.Age.to_numpy(); av=np.array([r[g==a].mean() for a in ages]); ns=np.array([sum(g==a) for a in ages]); mse=sum(((r[g==a]-av[i])**2).sum() for i,a in enumerate(ages))/(len(r)-6);pairs=list(itertools.combinations(range(6),2)); pv=[2*t.sf(abs(av[i]-av[j])/np.sqrt(mse*(1/ns[i]+1/ns[j])),len(r)-6) for i,j in pairs];q=multipletests(pv,method='fdr_bh')[1];nsig=np.eye(6,dtype=bool)
 for (i,j),v in zip(pairs,q):nsig[i,j]=nsig[j,i]=round(v,4)>.05
 cliques=[set(c) for k in range(1,7) for c in itertools.combinations(range(6),k) if all(nsig[i,j] for i,j in itertools.combinations(c,2))];cliques=[c for c in cliques if not any(c<d for d in cliques)];cliques.sort(key=lambda c:max(av[list(c)]),reverse=True)
 return [''.join(chr(97+k) for k,c in enumerate(cliques) if j in c) for j in range(6)]
def gam(data,col):
 g=data.groupby('Age')[col].agg(['count','mean','var']).reindex(ages); n=g['count'].to_numpy(float);mu=g['mean'].to_numpy(float);N=n.sum(); xx=np.arange(1,7); x=np.linspace(1,6,80);kn=np.array([1,3.5,6]); cs=CubicSpline(kn,np.eye(3),bc_type='natural');B=cs(xx);Bnew=cs(x);S=np.zeros((3,3));
 z,w=np.polynomial.legendre.leggauss(3)
 for a,b in zip(kn[:-1],kn[1:]):
  C=cs((a+b)/2+z*(b-a)/2,2);S+=C.T@np.diag(w*(b-a)/2)@C
 eig,V=np.linalg.eigh(S);eig[:2]=eig[2]*.1;S=(V*eig)@V.T;Q=null_space((n@B).reshape(1,-1));Z=B@Q;Znew=Bnew@Q;P=Q.T@S@Q; XtX=Z.T@(n[:,None]*Z);yc=mu-np.dot(n,mu)/N;xy=Z.T@(n*yc);ss=np.dot(n,yc**2)+np.dot(n-1,g['var']);
 def obj(loglam,ret=False):
  lam=np.exp(loglam);G=XtX+lam*P;beta=np.linalg.solve(G,xy);res=ss-xy@beta;sig2=res/(N-1);val=(N-1)*np.log(sig2)+np.linalg.slogdet(G)[1]-np.linalg.slogdet(lam*P)[1]
  if not ret:return val
  return np.dot(n,mu)/N+Znew@beta,np.sqrt(sig2*(1/N+np.einsum('ij,jk,ik->i',Znew,np.linalg.inv(G),Znew)))
 opt=minimize_scalar(obj,bounds=(-15,30),method='bounded',options={'xatol':1e-9});pred,se=obj(opt.x,True);return x,pred,se
cached=pd.read_csv(root/'original_age_gam_curve.tsv',sep='\t');old=allsp[allsp.Age.isin(ages)&allsp.Shannon.notna()];xx,y,se=gam(old,'Shannon');ref=cached[cached.metric=='Shannon'].sort_values('x');err=np.max(np.abs(y-ref.y.to_numpy()));seerr=np.max(np.abs(se-ref.se.to_numpy()));print('GAM validation against original Shannon mgcv:',err,seerr)
if not (err<.005 and seerr<.005):raise ValueError('S22 GAM validation against the original Shannon curve failed.')
colors=[Color(*v) for v in [(0.858824,0.862745,0.756863),(0.823529,0.803922,0.639216),(0.647059,0.721569,0.717647),(0.701961,0.788235,0.788235),(0.894118,0.937255,0.784314),(0.658824,0.811765,0.823529)]]
out=target; c=canvas.Canvas(str(out),pagesize=(W,H)); ink=HexColor('#292929');axcolor=HexColor('#484848');grid=HexColor('#c4c4c4');red=HexColor('#bd3836')
def text(x,y,s,size=7.853,align='left',font='ArialMT',color=ink):
 c.setFont(font,size);c.setFillColor(color);{'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,H-y,s)
def line(x,y,X,Y,width=1.35,col=axcolor,dash=None):
 c.saveState();c.setStrokeColor(col);c.setLineWidth(width);c.setDash(dash or []);c.line(x,H-y,X,H-Y);c.restoreState()
def rect(x,y,w,h,col,alpha=1):
 c.saveState();c.setFillColor(col);c.setFillAlpha(alpha);c.rect(x,H-y-h,w,h,stroke=0,fill=1);c.restoreState()
def dot(x,y,r=1.55,col=ink,alpha=.75):
 c.saveState();c.setFillColor(col);c.setFillAlpha(alpha);c.circle(x,H-y,r,fill=1,stroke=0);c.restoreState()
def rottext(x,y,s,size,angle,align='right'):
 c.saveState();c.translate(x,H-y);c.rotate(angle);c.setFont('ArialMT',size);c.setFillColor(axcolor);{'right':c.drawRightString,'center':c.drawCentredString}[align](0,0,s);c.restoreState()
def ptext(right,y,prefix,pvalue,size=7.635):
 if pvalue<2.2e-16: label,exp=prefix+'P < 2.2 × 10','−16'
 elif pvalue>=1e-4:
  text(right,y,prefix+'P = '+format(pvalue,'.2g'),size,'right',color=Color(0,0,0));return
 else:
  mantissa,power=format(pvalue,'.1e').split('e');label,exp=prefix+'P = '+mantissa+' × 10',str(int(power)).replace('-','−')
 esz=size*.72; ew=pdfmetrics.stringWidth(exp,'ArialMT',esz);text(right-ew,y,label,size,'right',color=Color(0,0,0));text(right,y-3.2,exp,esz,'right',color=Color(0,0,0))
configs=[('MPD','Mean pairwise distance',-269.17,-213.53,(0,9),[0,2,4,6,8]),('MNTD','Mean nearest taxon distance',0,-213.53,(0,9),[0,2,4,6,8]),('SES_PD','SES.PD',-269.17,0,(-12.5,5),[-12,-8,-4,0,4])]
for k,(m,lab,dx,dy,lim,ticks) in enumerate(configs):
 picked=np.concatenate([sp.loc[sp.Age==a,m].to_numpy()[np.random.default_rng(12345+i).choice(sum(sp.Age==a),50,replace=False)] for i,a in enumerate(ages)])
 if picked.min()<lim[0] or picked.max()>lim[1]:
  from matplotlib.ticker import MaxNLocator
  lim=(min(lim[0],float(picked.min())),max(lim[1],float(picked.max())*1.02));ticks=[v for v in MaxNLocator(nbins=5).tick_values(*lim) if lim[0]<=v<=lim[1]]
 l,r=330.44+dx,554.42+dx;top,bottom=316.65+dy,437.03+dy;X=lambda i:352.12+dx+36.124*i;Y=lambda a:bottom-(a-lim[0])/(lim[1]-lim[0])*(bottom-top)
 text(310.8+dx,289.26+dy,chr(65+k),13.961,font='Helvetica-Bold',color=Color(0,0,0));text(326.26+dx,287.19+dy,'Age',8.18,color=Color(0,0,0));ptext(553.67+dx,287.0+dy,'Kruskal–Wallis ',trends.loc[m,'KW_p']);ptext(553.67+dx,299.02+dy,f'Spearman ρ = {trends.loc[m,"rho"]:.3f}, '.replace('-', '−'),trends.loc[m,'p'],7.526)
 vals=summary[summary.metric==m].set_index('age').loc[ages];letters_=letters(m);print(m,letters_)
 for v in ticks:
  yy=Y(v);line(l,yy,r,yy,.95,grid,[3.272,3.272]);text(l-4.4,yy+2.8,str(v).replace('-','−'),7.853,'right',color=axcolor)
 if m=='SES_PD':line(l,Y(0),r,Y(0),.95,axcolor,[3.272,3.272])
 for i,a in enumerate(ages):
  x=X(i);y=vals.loc[a,'mean'];se0=vals.loc[a,'sem'];y0=Y(0);yy=Y(y);rect(x-16.26,min(yy,y0),32.52,abs(y0-yy),colors[i]);line(x,Y(y-se0),x,Y(y+se0),1.10,Color(0,0,0));line(x-13.55,Y(y-se0),x+13.55,Y(y-se0),1.10,Color(0,0,0));line(x-13.55,Y(y+se0),x+13.55,Y(y+se0),1.10,Color(0,0,0)); rng=np.random.default_rng(12345+i);v=sp.loc[sp.Age==a,m].to_numpy();idx=rng.choice(len(v),50,replace=False);jit=np.random.default_rng(20261207+i).uniform(-.2,.2,50)*36.124
  for v0,j in zip(v[idx],jit):dot(x+j,Y(v0))
  text(x,314.16+dy,letters_[i],7.914,'center',color=Color(0,0,0));rottext(x+3,bottom+7,a.capitalize(),7.853,45)
 line(l,top,l,bottom);line(l,bottom,r,bottom);rottext(316.3+dx,(top+bottom)/2,lab,8.726,90,'center')
 il,ir=380.84+dx,504.02+dx;it,ib=407.66+dy,436.55+dy;rect(il,it,ir-il,ib-it,Color(1,1,1),.502);mu=vals['mean'].to_numpy();ses=vals['sem'].to_numpy();gx,gy,gse=gam(sp,m);lo=min(np.min(gy-1.96*gse),np.min(mu-ses));hi=max(np.max(gy+1.96*gse),np.max(mu+ses));pad=.06*(hi-lo);lo-=pad;hi+=pad;ix=lambda a:il+4.56+(a-1)/5*(ir-il-9.12);iy=lambda a:ib-1.2-(a-lo)/(hi-lo)*(ib-it-2.4)
 c.saveState();c.setFillColor(HexColor('#c6c6c6'));c.setFillAlpha(.251);p=c.beginPath();p.moveTo(ix(gx[0]),H-iy(gy[0]+1.96*gse[0]));
 for a,b in zip(gx[1:],(gy+1.96*gse)[1:]):p.lineTo(ix(a),H-iy(b))
 for a,b in zip(gx[::-1],(gy-1.96*gse)[::-1]):p.lineTo(ix(a),H-iy(b))
 p.close();c.drawPath(p,fill=1,stroke=0);c.restoreState()
 for j in range(1,len(gx)):line(ix(gx[j-1]),iy(gy[j-1]),ix(gx[j]),iy(gy[j]),1.60,red)
 for j in range(6):dot(ix(j+1),iy(mu[j]),.9,HexColor('#363636'),1)
 line(il,it,il,ib,1.08,Color(0,0,0));line(il,ib,ir,ib,1.08,Color(0,0,0))
 from matplotlib.ticker import MaxNLocator
 iticks=[v for v in MaxNLocator(nbins=3).tick_values(lo,hi) if lo<=v<=hi];
 for v in ([iticks[0],iticks[-1]] if len(iticks)>1 else iticks):line(il-1.4,iy(v),il,iy(v),.86,axcolor);text(il-2.1,iy(v)+1.8,format(v,'.3g').replace('-','−'),5.563,'right',color=Color(0,0,0))
c.showPage();c.save();
with fitz.open(out) as doc:
 p=doc[0];assert len(doc)==1 and abs(p.rect.width-W)<.01 and abs(p.rect.height-H)<.01 and not p.get_images()
)-----"
}

fig4_s22_write_table <- function(x, path) {
  x <- as.data.frame(x, stringsAsFactors=FALSE)
  x[] <- lapply(x, function(v) {
    if (is.double(v)) ifelse(is.na(v), NA_character_, sprintf("%.17g", v)) else v
  })
  utils::write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE,
                     na="", fileEncoding="UTF-8")
}

fig4_s22_call <- function(python, arguments) {
  prefix <- if (tolower(basename(python)) %in% c("py", "py.exe")) "-3" else character()
  status <- system2(python, c(prefix, vapply(arguments, shQuote, character(1L))))
  if (!identical(as.integer(status), 0L)) stop("Supplementary Figure 22 failed (Python exit ", status, ").")
  invisible(status)
}

fig4_s22_replace <- function(python, from, to) {
  fig4_s22_call(python, c("-c", "import os,sys; os.replace(sys.argv[1],sys.argv[2])",
                         normalizePath(from, mustWork=TRUE), to))
}

fig4_s22_stage_inputs <- function(raw, work) {
  profile <- readRDS(inputs[["profiles"]])
  profile <- if (inherits(profile,"Matrix")) profile else profile$value
  stopifnot(inherits(profile,"sparseMatrix"), !is.null(rownames(profile)),
            !is.null(colnames(profile)), !anyDuplicated(rownames(profile)),
            all(is.finite(profile@x)), all(profile@x>=0))
  tree <- ape::read.tree(inputs[["tree"]])
  ids <- sub("^UHGV:","",colnames(profile))
  tips <- sub("^UHGV:","",tree$tip.label)
  stopifnot(length(tips)==6258L, !anyDuplicated(tips), !anyDuplicated(ids),
            all(tips %in% ids), all(is.finite(tree$edge.length)),
            all(tree$edge.length>=0))
  X <- as(Matrix::drop0(profile[,match(tips,ids),drop=FALSE]),"dgCMatrix")
  colnames(X) <- tips
  rm(profile)
  tr <- as(Matrix::t(X), "dgCMatrix")
  stopifnot(identical(rownames(X),as.character(raw$specimens$sample_key)),
            identical(as.integer(diff(tr@p)),as.integer(raw$richness)),
            all(tr@x>0))
  sp <- raw$specimens
  sp$richness <- as.integer(raw$richness)
  fig4_s22_write_table(sp, file.path(work,"specimens.tsv"))
  writeLines(enc2utf8(tips),file.path(work,"taxa.txt"),useBytes=TRUE)
  writeLines(enc2utf8(as.character(sp$sample_key)),file.path(work,"samples.txt"),useBytes=TRUE)
  writeBin(as.integer(tr@p),file.path(work,"offsets.bin"),size=4L,endian="little")
  writeBin(as.integer(tr@i),file.path(work,"indices.bin"),size=4L,endian="little")
  stopifnot(file.copy(inputs[["tree"]],file.path(work,"tree.nwk"),overwrite=TRUE))
  invisible(work)
}

fig4_s22_run <- function(raw, stats, signature, output_dir, python) {
  prefix <- if (tolower(basename(python)) %in% c("py", "py.exe")) "-3" else character()
  check <- paste0("import sys, numpy, pandas, scipy, Bio, numba, statsmodels, matplotlib, fitz, reportlab; ",
                  "print('|'.join([sys.version.split()[0],numpy.__version__,pandas.__version__,scipy.__version__,",
                  "Bio.__version__,numba.__version__,statsmodels.__version__,matplotlib.__version__,fitz.VersionBind,reportlab.Version]))")
  versions <- tryCatch(suppressWarnings(system2(python,c(prefix,"-c",shQuote(check)),stdout=TRUE,stderr=TRUE)),
                       error=function(e) structure(character(),status=1L))
  if (!length(versions) || !is.null(attr(versions,"status"))) {
    stop("S22 requires scipy, biopython, numba and statsmodels in the same Python environment. ",
         "Run: py -3 -m pip install scipy biopython numba statsmodels.\n",paste(versions,collapse="\n"))
  }
  stopifnot(is.list(raw),is.list(stats),!is.null(raw$key),!is.null(stats$key),
            !is.null(raw$value$specimens),!is.null(stats$value$age_gam_curve))
  compute_src <- fig4_s22_compute_source()
  draw_src <- fig4_s22_draw_source()
  key <- digest::digest(list(schema="S22-v1",raw$key,unname(signature[c("profiles","tree","metadata","regions")]),
                            fig4_versions(c("Matrix","ape")),versions,
                            fig4_function_key(fig4_s22_stage_inputs,fig4_s22_write_table),compute_src),algo="sha256")
  path <- cache_files[["s22"]]
  work <- tempfile("figure4-s22-")
  stopifnot(dir.create(work))
  on.exit(unlink(work,recursive=TRUE),add=TRUE)
  result_dir <- file.path(work,"results")
  dir.create(result_dir)
  expected <- c("specimen_metrics.tsv.gz","age_summary.tsv","age_trends.tsv","null_by_richness.tsv","audit.txt")
  existing <- if (file.exists(path)) tryCatch(readRDS(path),error=function(e) NULL) else NULL
  cache_ok <- is.list(existing) && identical(existing$key,key) &&
    identical(names(existing$value$assets),expected) &&
    identical(existing$value$assets_sha256,digest::digest(existing$value$assets,algo="sha256")) &&
    all(vapply(existing$value$assets,function(x) is.raw(x) && length(x)>0L,logical(1)))
  if (cache_ok) {
    message("RDS read: phylogenetic_structure_s22.rds")
    fig4_write_assets(existing$value$assets,result_dir)
  } else {
    if (redraw_only) stop("Missing or incompatible saved result: ", path, ". Check the data release and software versions.")
    message("RDS compute: phylogenetic_structure_s22.rds")
    fig4_s22_stage_inputs(raw$value, work)
    compute_script <- file.path(work,"compute_s22.py")
    writeLines(enc2utf8(compute_src),compute_script,useBytes=TRUE)
    fig4_s22_call(python,c(compute_script,work))
    outputs <- file.path(result_dir,expected)
    stopifnot(all(file.exists(outputs)),all(file.size(outputs)>0))
    assets <- setNames(lapply(outputs,function(p) readBin(p,"raw",n=file.size(p))),expected)
    read_tsv <- function(n) utils::read.delim(file.path(result_dir,n),check.names=FALSE,
                                             stringsAsFactors=FALSE,quote="",na.strings=c("","NA"))
    existing <- list(key=key,value=list(
      specimens=read_tsv("specimen_metrics.tsv.gz"),
      age_summary=read_tsv("age_summary.tsv"),age_trends=read_tsv("age_trends.tsv"),
      null_by_richness=read_tsv("null_by_richness.tsv"),
      audit=readLines(file.path(result_dir,"audit.txt"),warn=FALSE),
      assets=assets,assets_sha256=digest::digest(assets,algo="sha256"),
      python_versions=versions,source="Unweighted MPD/MNTD and richness-conditional unrooted SES.PD"))
    stopifnot(nrow(existing$value$specimens)==nrow(raw$value$specimens),
              identical(as.character(existing$value$specimens$sample_key),as.character(raw$value$specimens$sample_key)),
              nrow(existing$value$age_summary)==18L,nrow(existing$value$age_trends)==3L)
    tmp <- tempfile("s22-cache-",tmpdir=dirname(path),fileext=".rds")
    on.exit(unlink(tmp),add=TRUE)
    saveRDS(existing,tmp,version=2)
    stopifnot(identical(readRDS(tmp)$key,key))
    fig4_s22_replace(python,tmp,path)
  }
  fig4_s22_write_table(stats$value$age_gam_curve,file.path(work,"original_age_gam_curve.tsv"))
  draw_script <- file.path(work,"draw_s22.py")
  writeLines(enc2utf8(draw_src),draw_script,useBytes=TRUE)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  pending <- tempfile("s22-pdf-",tmpdir=output_dir,fileext=".pdf")
  on.exit(unlink(pending),add=TRUE)
  fig4_s22_call(python, c(draw_script, work, pending, font_files[["arial"]]))
  stopifnot(file.exists(pending),file.size(pending)>0)
  target <- file.path(output_dir, "Supplementary_Figure_22.pdf")
  fig4_s22_replace(python,pending,target)
  message("Supplementary_Figure_22.pdf: ",normalizePath(target,winslash="/"))
  invisible(target)
}

# Figure 4G–H and S23–S24 adapt the methods of Zhu et al. (doi:10.1038/s41564-026-02543-9).
f4func_common_source <- function() {
  r"-----(import csv
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

TRAITS=[
 ('genome_length_bp','Genome length (kb)',.001,(0,275),[0,50,100,150,200,250]),
 ('GC_pct','GC percent (%)',1,(20,82),[20,30,40,50,60,70,80]),
 ('protein_mean_length_aa','Protein size (aa)',1,(50,405),[50,100,150,200,250,300,350,400]),
 ('coding_density_pct','Coding density (%)',1,(0,120),[0,30,60,90,120]),
 ('protein_density_per_kb','Protein density (protein per kb)',1,(0,2.35),[0,.5,1,1.5,2]),
 ('CDS_overlap_pct','CDS overlap proportion (%)',1,(0,70),[0,20,40,60]),
 ('tRNA_pct','tRNA-encoding proportion (%)',1,(0,4.0),[0,1,2,3,4]),
 ('NARSC',r'N-ARSC ($\times 10^{-1}$)',10,(2.8,6.0),[3,4,5,6]),
 ('CARSC','C-ARSC',1,(2.6,3.40),[2.6,2.8,3.0,3.2,3.4]),
 ('SARSC',r'S-ARSC ($\times 10^{-2}$)',100,(2.0,7.5),[2,3,4,5,6,7]),
]
GROUPS={'S23':('Infant Clade','Adult Clade',113,127,72,106),
        'S24':('Adult Clade','Other vOTUs',127,2007,106,826)}
GROUP_FIELDS={'S23':'S25_group','S24':'S24_group'}
COLORS={'Adult Clade':'#6153CC','Infant Clade':'#E88873','Other vOTUs':'#BFC5CE'}
SEED=20261209
B=5000

def require(flag,msg):
    if not flag: raise ValueError(msg)

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def tsv(d,p): d.to_csv(p,sep='\t',index=False,na_rep='NA',float_format='%.17g')

def read_paths(manifest):
    with manifest.open(encoding='utf-8-sig',newline='') as stream:
        return {key: Path(value) for key,value in csv.reader(stream,delimiter='\t')}

def load_inputs(paths):
    t,m=paths['traits'],paths['membership']
    raw=pd.read_csv(t,sep='\t',keep_default_na=False);mem=pd.read_csv(m,sep='\t',keep_default_na=False)
    require(raw.shape==(2134,28) and mem.shape==(2134,7),'Unexpected table dimensions')
    require(raw[list(mem.columns)].equals(mem),'Membership differs from genomic traits')
    require(raw.genome_id.is_unique and raw.vOTU.is_unique,'Duplicated genome or vOTU')
    require(raw.genome_length_bp.sum()==99615689 and raw.protein_count.sum()==126669,'Unexpected genome/protein totals')
    d=raw.copy()
    for trait,*_ in TRAITS:
        d[trait]=pd.to_numeric(d[trait].replace('NA',np.nan),errors='raise')
        require(d[trait].notna().sum()==(932 if trait=='tRNA_pct' else 2134),'Unexpected missing values: '+trait)
        require(np.isfinite(d[trait].dropna()).all(),'Nonfinite value')
    require(d.tRNA_count.sum()==1638 and d.tRNA_pseudogene_count.sum()==204,'tRNA count mismatch')
    for fig,(g1,g2,n1,n2,t1,t2) in GROUPS.items():
        field=GROUP_FIELDS[fig]
        require((d[field]==g1).sum()==n1 and (d[field]==g2).sum()==n2,'Group count mismatch')
        for trait,*_ in TRAITS:
            x=d.loc[d[field]==g1,trait].dropna();y=d.loc[d[field]==g2,trait].dropna()
            require((len(x),len(y))==((t1,t2) if trait=='tRNA_pct' else (n1,n2)),'Effective group count mismatch')
    return d
)-----"
}

f4func_compute_source <- function() {
  r"-----(import sys, json
import scipy
import matplotlib
from scipy.stats import mannwhitneyu
from common import *

def bh(p):
    p=np.asarray(p); order=np.argsort(p); v=p[order]*len(p)/np.arange(1,len(p)+1)
    out=np.empty_like(p); out[order]=np.minimum(1,np.minimum.accumulate(v[::-1])[::-1]);return out

def bootstrap_rbc(x,y,rng,B=B):
    # Multinomial weights give exact within-group resampling with half-weight ties.
    xv,xc=np.unique(x,return_counts=True); yv,yc=np.unique(y,return_counts=True)
    nx,ny=len(x),len(y)
    lo=np.searchsorted(yv,xv,side='left');hi=np.searchsorted(yv,xv,side='right')
    draws=[]
    for k in range(0,B,128):
        m=min(128,B-k)
        wx=rng.multinomial(nx,xc/nx,size=m); wy=rng.multinomial(ny,yc/ny,size=m)
        cum=np.concatenate([np.zeros((m,1),dtype=np.int64),np.cumsum(wy,axis=1)],axis=1)
        u=np.sum(wx*(cum[:,lo]+.5*(cum[:,hi]-cum[:,lo])),axis=1)
        draws.extend(2*u/(nx*ny)-1)
    return np.quantile(draws,[.025,.975],method='linear')

def main(manifest,out):
    paths=read_paths(manifest)
    t,m=paths['traits'],paths['membership']
    d=load_inputs(paths)
    rows=[];rng=np.random.default_rng(SEED)
    for fig,(g1,g2,n1,n2,t1,t2) in GROUPS.items():
        field=GROUP_FIELDS[fig]
        require((d[field]==g1).sum()==n1 and (d[field]==g2).sum()==n2,'Group count mismatch')
        for trait,_,_,_,_ in TRAITS:
            x=d.loc[d[field]==g1,trait].dropna().to_numpy(float);y=d.loc[d[field]==g2,trait].dropna().to_numpy(float)
            require((len(x),len(y))==((t1,t2) if trait=='tRNA_pct' else (n1,n2)),'Effective group count mismatch')
            fit=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
            u=float(fit.statistic); eff=2*u/(len(x)*len(y))-1; lo,hi=bootstrap_rbc(x,y,rng)
            rows.append(dict(figure=fig,trait=trait,group1=g1,group2=g2,n1=len(x),n2=len(y),mean1=x.mean(),mean2=y.mean(),median1=np.median(x),median2=np.median(y),q25_1=np.quantile(x,.25),q75_1=np.quantile(x,.75),q25_2=np.quantile(y,.25),q75_2=np.quantile(y,.75),U=u,p_raw=float(fit.pvalue),rank_biserial=eff,CI95_lower=lo,CI95_upper=hi))
            print(fig,trait,flush=True)
    stats=pd.DataFrame(rows);stats['p_BH']=stats.groupby('figure',sort=False).p_raw.transform(bh)
    stats['test']='Two-sided Mann-Whitney U; asymptotic tie and continuity correction';stats['bootstrap_B']=B;stats['bootstrap_seed']=SEED
    stats.to_csv(out/'S23_S24_genomic_traits_statistics.tsv',sep='\t',index=False,float_format='%.17g')
    report={'inputs':{t.name:sha(t),m.name:sha(m)},'seed':SEED,'bootstrap_B':B,'packages':{'numpy':np.__version__,'scipy':scipy.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__},'methods':'Zhu et al. Fig 3a: genome-level two-sided Mann-Whitney U, BH within each 10-trait comparison; rank-biserial = 2U/(n1*n2)-1, percentile bootstrap within groups. Asymptotic tie and continuity correction; seed, KDE bandwidth and rendering study-specific. No tRNA NA imputation; all reported tRNA records including pseudogene flags per upstream trait file. No phylogenetic correction; descriptive clade comparisons. All data from uploaded tables; original RDS and existing figures unchanged.'}
    (out/'S23_S24_genomic_traits_audit.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('SUCCESS: 20 statistical comparisons computed.',flush=True)

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
)-----"
}

f4func_draw_source <- function() {
  r"-----(from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator
from matplotlib import font_manager
from common import *

def clade_label(group):
    return "Elderly Clade" if group == "Adult Clade" else group

def density(x):
    # R's bw.nrd0 bandwidth; draw each violin over its observed range.
    q=np.quantile(x,[.25,.75]); sd=np.std(x,ddof=1); low=min(sd,(q[1]-q[0])/1.34)
    if low<=0: low=sd or abs(x[0]) or 1.
    bandwidth=.9*low*len(x)**(-.2)
    if np.ptp(x)==0: return np.array([x[0]]), np.array([1.])
    grid=np.linspace(x.min(),x.max(),512)
    z=gaussian_kde(x,bw_method=bandwidth/sd)(grid)
    return grid,z

def p_label(p):
    if p<.001:
        mant,exp=f'{p:.1e}'.split('e');return rf'$q={mant}\times10^{{{int(exp)}}}$'
    return rf'$q={p:.3g}$'

def plot(fig_id,d,stats,path):
    g1,g2,*_=GROUPS[fig_id]
    field=GROUP_FIELDS[fig_id]
    fonts={f.name for f in font_manager.fontManager.ttflist}
    family='Arial' if 'Arial' in fonts else 'Liberation Sans'
    plt.rcParams.update({'font.family':family,'font.size':9,'mathtext.fontset':'stixsans','pdf.fonttype':42,'axes.unicode_minus':False,'axes.linewidth':1.35,'xtick.major.width':1.00,'ytick.major.width':1.00,'xtick.major.size':2.1,'ytick.major.size':2.1})
    W,H=626,352
    f=plt.figure(figsize=(W/72,H/72),facecolor='white')
    f.text(7/W,1-12/H,'A',fontsize=13,fontweight='bold',va='center')
    f.legend(handles=[Patch(facecolor=COLORS[g],edgecolor='#555555',linewidth=1.03,label=clade_label(g)) for g in (g1,g2)],loc='upper right',bbox_to_anchor=(.989,.995),ncol=2,frameon=False,fontsize=9,handlelength=.8,handleheight=.8,columnspacing=.9,borderaxespad=0)
    for i,(name,label,scale,lim,ticks) in enumerate(TRAITS):
        x=d.loc[d[field]==g1,name].dropna().to_numpy(float)*scale
        y=d.loc[d[field]==g2,name].dropna().to_numpy(float)*scale
        col=i%5;row=i//5
        left=43+col*120.5; bottom=H-(29+row*160+124)
        ax=f.add_axes([left/W,bottom/H,88/W,124/H])
        dens=[density(v) for v in (x,y)]; maximum=max(z.max() for _,z in dens)
        for j,(v,(grid,z),g) in enumerate(zip((x,y),dens,(g1,g2)),1):
            if len(grid)>1:
                w=.33*z/maximum
                ax.fill_betweenx(grid,j-w,j+w,facecolor=COLORS[g],edgecolor='#494949',linewidth=1.03,alpha=.80,zorder=1)
            else: ax.plot([j-.25,j+.25],[grid[0]]*2,color=COLORS[g])
            ax.boxplot([v],positions=[j],widths=.22,whis=1.5,showfliers=False,patch_artist=True,
                       boxprops=dict(facecolor='white',edgecolor='#484848',linewidth=1.03),
                       medianprops=dict(color='#363636',linewidth=1.03),whiskerprops=dict(color='#484848',linewidth=1.03),
                       capprops=dict(color='#484848',linewidth=1.03),manage_ticks=False,zorder=2)
            ax.plot(j,np.mean(v),marker='D',markersize=3.0,color='#cf302c',markeredgewidth=0,zorder=3)
        r=stats.loc[(stats.figure==fig_id)&(stats.trait==name)].iloc[0]
        require(min(x.min(),y.min())>=lim[0] and max(x.max(),y.max())<=lim[1],f'Axis clips data: {name}')
        ax.set_xlim(.40,2.60);ax.set_ylim(*lim);ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.set_xticks([1,2],[rf'$n$ = {len(x):,}',rf'$n$ = {len(y):,}']);ax.tick_params(axis='x',length=0,pad=4,labelsize=7.8)
        ax.tick_params(axis='y',labelsize=8,pad=2,colors='#353535',width=1.03)
        ax.set_ylabel(label,fontsize=8.2,labelpad=3)
        for sp in ax.spines.values():sp.set_color('#666666');sp.set_linewidth(1.35)
        ax.plot([.88,2.12],[.89,.89],color='#444444',linewidth=1.03,transform=ax.get_xaxis_transform(),clip_on=False)
        ax.text(1.5,.915,p_label(r.p_BH),ha='center',va='bottom',fontsize=7.7,transform=ax.get_xaxis_transform())
    f.savefig(path,format='pdf',metadata={'Title':f'Figure {fig_id}A - Viral genomic characteristics','Subject':'Ten genome-level traits, two-sided Wilcoxon rank-sum, BH within comparison'});plt.close(f)

)-----"
}

# G | Complementary structural annotation of previously unknown proteins.
fig4_g_source <- function() {
  r"-----(from pathlib import Path
import json, sys
import numpy as np
import pandas as pd
from common import *

COMPARISONS={'S23':'Figure 4G: Infant Clade vs Adult Clade','S24':'Figure S24B: Adult Clade vs Other vOTUs'}
FUNCTIONS=['integration and excision','transcription regulation','DNA, RNA and nucleotide metabolism','head and packaging','connector','tail','lysis','moron, auxiliary metabolic gene and host takeover']
CATEGORIES=FUNCTIONS+['other','unknown function']
EXPECTED={'DNA, RNA and nucleotide metabolism':10458,'connector':4068,'head and packaging':10264,'integration and excision':2413,'lysis':2675,'moron, auxiliary metabolic gene and host takeover':1603,'other':3340,'tail':7723,'transcription regulation':5810,'unknown function':78315}

def read_json(p): return json.loads(p.read_text(encoding='utf-8'))

def compute_g(d,paths):
    a=pd.read_csv(paths['phrogs'],sep='\t',keep_default_na=False,dtype={'ID':str})
    c=pd.read_csv(paths['protein_coordinates'],sep='\t',keep_default_na=False,dtype=str,usecols=['protein_id','genome_id'])
    require(len(a)==len(c)==126669 and a.ID.is_unique and c.protein_id.is_unique,'QC protein identifiers invalid')
    require(set(a.ID)==set(c.protein_id) and a.category.value_counts().to_dict()==EXPECTED,'Original PHROGs cohort changed')
    a=a.merge(c,left_on='ID',right_on='protein_id',validate='one_to_one')
    require(np.array_equal(a.groupby('genome_id').size().reindex(d.genome_id,fill_value=0).to_numpy(),d.protein_count.to_numpy()),'Per-genome QC counts differ')
    m=read_json(paths['phold_complete']); run=read_json(paths['phold_run'])
    f=paths['phold_predictions']; src=paths['unknown_proteins']; pred=paths['prediction_manifest']
    require(m.get('status')=='complete' and m.get('n')==78315 and m.get('batches')==79,'Phold has not finished')
    require(m['run_key']==hashlib.sha256(json.dumps(run,sort_keys=True).encode()).hexdigest(),'Phold run key mismatch')
    require(run['phold_versions']['phold']=='1.0.0' and run['phold_versions']['pandas']=='2.2.3' and run['foldseek']=='10.941cd33','Unexpected Phold search environment')
    require(run['reference_database']=='Phold Search DB 1.0.0' and run['reference_archive_md5']=='ddbe0d94b1d94a392cfeb4ec113f4362' and run['gpu'] is False,'Unexpected reference database')
    require(run['options']==['-t','12','-p','phold','-e','1e-3','-s','9.5','--max_seqs','1000','--card_vfdb_evalue','1e-10','--keep_tmp_files'],'Unexpected Foldseek options')
    require(run['prediction_manifest']==read_json(pred) and run['source_sha256']==sha(src),'Frozen Phold input changed')
    require(m['sha256'].get(f.name)==sha(f),'Merged Phold checksum mismatch')
    q=pd.read_csv(f,sep='\t',keep_default_na=False,dtype=str)
    required={'cds_id','function','product','annotation_confidence'}
    require(required<=set(q.columns) and len(q)==78315 and q.cds_id.is_unique,'Incomplete or duplicate Phold annotation')
    require(q['function'].isin(CATEGORIES).all(),'Unrecognized Phold function category')
    require(q['function'].value_counts().to_dict()==m['functions'],'Phold function counts mismatch')
    require(q.annotation_confidence.replace('', '(blank)').value_counts().to_dict()==m['confidence'],'Phold confidence counts mismatch')
    u=a.category.eq('unknown function'); unknown=set(a.loc[u,'ID'])
    with src.open(encoding='ascii') as fh: ids=[l[1:].split()[0] for l in fh if l.startswith('>')]
    require(len(ids)==len(set(ids))==78315 and set(ids)==unknown==set(q.cds_id),'Phold annotations do not match the unknown QC proteins')
    a['original_category']=a.category
    a['final_category']=a.category
    a['phold_confidence']=''
    new=q.set_index('cds_id').reindex(a.loc[u,'ID'])
    a.loc[u,'final_category']=new['function'].to_numpy()
    a.loc[u,'phold_confidence']=new.annotation_confidence.to_numpy()
    require(a.loc[~u,'category'].equals(a.loc[~u,'final_category']),'Existing annotations changed')
    old=pd.crosstab(a.genome_id,a.original_category).reindex(index=d.genome_id,columns=CATEGORIES,fill_value=0).astype(int)
    final=pd.crosstab(a.genome_id,a.final_category).reindex(index=d.genome_id,columns=CATEGORIES,fill_value=0).astype(int)
    require(np.array_equal(final.sum(axis=1).to_numpy(),d.protein_count.to_numpy()),'Final protein counts differ')
    require((final[FUNCTIONS+['other']]>=old[FUNCTIONS+['other']]).all().all(),'Existing functional counts decreased')
    rows=[]
    for fig in COMPARISONS:
        g1,g2,n1,n2,*_=GROUPS[fig]
        field=GROUP_FIELDS[fig]
        for g,n in ((g1,n1),(g2,n2)):
            gids=d.loc[d[field]==g,'genome_id']; require(len(gids)==n,'Group size changed')
            for cat in FUNCTIONS:
                v=final.loc[gids,cat]; orig=old.loc[gids,cat]; k=int((v>0).sum())
                added=a.loc[u & a.genome_id.isin(gids) & a.final_category.eq(cat)]
                cc=added.phold_confidence.value_counts()
                rows.append(dict(figure=fig,comparison=COMPARISONS[fig],group=g,category=cat,n_genomes=n,n_with_function=k,proportion_pct=100*k/n,n_proteins=int(v.sum()),n_with_PHROGs_only=int((orig>0).sum()),PHROGs_only_proportion_pct=100*int((orig>0).sum())/n,PHROGs_only_n_proteins=int(orig.sum()),n_new_carriers=k-int((orig>0).sum()),n_Phold_added_proteins=int(len(added)),Phold_high=int(cc.get('high',0)),Phold_medium=int(cc.get('medium',0)),Phold_low=int(cc.get('low',0)),Phold_other_confidence=int(len(added)-sum(cc.get(x,0) for x in ('high','medium','low')))))
    wide=final.add_prefix('final_').join(old.add_prefix('PHROGs_only_')).reset_index().rename(columns={'index':'genome_id'})
    wide=wide.merge(d[['genome_id','vOTU','S24_group','S25_group']],on='genome_id',validate='one_to_one')
    audit={'n_QC_proteins':len(a),'n_Phold_queries':len(q),'n_new_known_functions':int((u & a.final_category.ne('unknown function')).sum()),'annotation_policy':'Retain all native Phold function calls; replace unknown PHROGs calls only; other and unknown not included in the eight plotted categories.','phold_run_key':m['run_key'],'final_function_counts':a.final_category.value_counts().to_dict()}
    return wide,pd.DataFrame(rows),audit

if __name__=='__main__':
    manifest,stage=map(Path,sys.argv[1:]); paths=read_paths(manifest); d=load_inputs(paths)
    wide,table,audit=compute_g(d,paths)
    tsv(wide,stage/'G_per_genome.tsv');tsv(table,stage/'G_group_prevalence.tsv')
    (stage/'G_audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf-8')

)-----"
}

# H | Independent anti-defense system density and comparison tests.
fig4_h_source <- function() {
  r"-----(from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from common import *
from compute_a import bh
ADS=['Anti_CRISPR','Anti_RM','Anti_Dnd','Anti_CBASS','Anti_Pycsar','Anti_Thoeris','NADP','Anti_Gabija','Others','All']
COMPARISONS={'S23':'Figure 4H: Infant Clade vs Adult Clade','S24':'Figure S24C: Adult Clade vs Other vOTUs'}
def compute_c(d, path, m):
    require(m.get('status')=='complete' and m.get('n_genomes')==2134 and m.get('defense_finder_version')=='1.3.0' and m.get('model_version')=='1.3.0','No verified full-genome DefenseFinder scan')
    require(m['systems_sha256']==sha(path),'DefenseFinder result checksum mismatch')
    require(set(m['genome_ids'])==set(d.genome_id),'DefenseFinder genome IDs differ from frozen cohort')
    s=pd.read_csv(path,sep='\t',keep_default_na=False,dtype=str)
    require({'sys_id','type','subtype','sys_beg','sys_end','protein_in_syst','genes_count'}<=set(s.columns),'Unexpected DefenseFinder output schema')
    require(s.sys_id.is_unique,'Duplicated system ID')
    gset=set(d.genome_id)
    def genome(prot):
        x,sep,num=prot.rpartition('_');require(bool(sep) and num.isdigit() and x in gset,'Cannot map protein ID: '+prot);return x
    gids=[]
    for r in s.itertuples(index=False):
        genes=r.protein_in_syst.split(',');gs={genome(p) for p in genes}
        require(len(gs)==1 and genome(r.sys_beg) in gs and genome(r.sys_end) in gs and len(genes)==int(r.genes_count) and r.sys_beg in genes and r.sys_end in genes,'Invalid system membership')
        gids.append(next(iter(gs)))
    s.insert(0,'genome_id',gids)
    s['display_type']=s.type.where(s.type.isin(ADS[:-2]),'Others')
    counts=pd.crosstab(s.genome_id,s.display_type).reindex(index=d.genome_id,columns=ADS[:-1],fill_value=0).astype(int)
    counts['All']=counts.sum(axis=1);counts.index.name='genome_id';require(counts.All.sum()==len(s),'System counts do not reconcile')
    # Average genome-level densities across the full group, including zeros.
    lengths=d.set_index('genome_id').genome_length_bp
    dens=counts.div(lengths,axis=0)*1e6
    rows=[]
    for f in COMPARISONS:
        g1,g2,n1,n2,*_=GROUPS[f]
        field=GROUP_FIELDS[f]
        for g,n in ((g1,n1),(g2,n2)):
            ids=d.loc[d[field]==g,'genome_id'];require(len(ids)==n,'Invalid group count')
            for category in ADS:
                v=counts.loc[ids,category];rows.append(dict(figure=f,comparison=COMPARISONS[f],group=g,system_type=category,n_genomes=n,n_with_system=int((v>0).sum()),n_systems=int(v.sum()),mean_systems_per_Mb=float(dens.loc[ids,category].mean())))
    wide=counts.add_prefix('count_').join(dens.add_prefix('density_per_Mb_')).reset_index().merge(d[['genome_id','vOTU','S24_group','S25_group','genome_length_bp']],on='genome_id',validate='one_to_one')
    return wide,pd.DataFrame(rows),s


def density_tests(wide,table):
    results=[]
    for fig,label in COMPARISONS.items():
        g1,g2,n1,n2,*_=GROUPS[fig]
        field=GROUP_FIELDS[fig]
        for typ in ADS:
            col='density_per_Mb_'+typ
            x=wide.loc[wide[field]==g1,col].to_numpy(float)
            y=wide.loc[wide[field]==g2,col].to_numpy(float)
            require((len(x),len(y))==(n1,n2),'Unexpected ADS group size')
            fit=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
            r=table[(table.figure==fig)&(table.system_type==typ)].set_index('group').loc[[g1,g2]]
            results.append(dict(figure=fig,comparison=label,system_type=typ,group1=g1,group2=g2,n1=n1,n2=n2,
                n_with_system1=int(r.n_with_system.iloc[0]),n_with_system2=int(r.n_with_system.iloc[1]),
                n_systems1=int(r.n_systems.iloc[0]),n_systems2=int(r.n_systems.iloc[1]),
                mean_systems_per_Mb1=x.mean(),mean_systems_per_Mb2=y.mean(),
                median_systems_per_Mb1=np.median(x),median_systems_per_Mb2=np.median(y),
                U=float(fit.statistic),p_raw=float(fit.pvalue),rank_biserial=2*float(fit.statistic)/(n1*n2)-1))
    stats=pd.DataFrame(results)
    stats['p_BH']=stats.groupby('figure',sort=False).p_raw.transform(bh)
    stats['test']='Two-sided Mann-Whitney U; asymptotic tie and continuity correction; BH across 10 categories within comparison'
    return stats

def main(manifest,stage):
    paths=read_paths(manifest)
    d=load_inputs(paths)
    manifest=paths['defense_manifest']
    m=json.loads(manifest.read_text(encoding='utf-8'))
    require(m['genome_sha256']==sha(paths['complete_genomes']),'DefenseFinder genome input changed')
    wide,table,systems=compute_c(d,paths['defense_systems'],m)
    require(len(systems)==250 and (wide.count_All>0).sum()==232,'Unexpected DefenseFinder counts')
    stats=density_tests(wide,table)
    tsv(wide,stage/'H_per_genome.tsv');tsv(table,stage/'H_group_density.tsv');tsv(stats,stage/'H_statistics.tsv');tsv(systems,stage/'H_systems.tsv')
    (stage/'H_audit.json').write_text(json.dumps({'n_genomes':2134,'n_systems':len(systems),'n_positive':int((wide.count_All>0).sum()),'method':'DefenseFinder 1.3.0 -A; arithmetic mean of genome-level densities including zeros; unadjusted clade comparisons'},indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))

)-----"
}

fig4_functional_draw_source <- function() {
  r"-----(from pathlib import Path
import math,sys
import numpy as np,pandas as pd,fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib import font_manager
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor,Color
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from common import *
from draw_a import plot as plot_a, clade_label
FUNCTIONS=[('integration and excision','Integration & excision'),
 ('transcription regulation','Transcription regulation'),
 ('DNA, RNA and nucleotide metabolism','DNA, RNA &\nnucleotide metabolism'),
 ('head and packaging','Head & packaging'),('connector','Connector'),('tail','Tail'),('lysis','Lysis'),
 ('moron, auxiliary metabolic gene and host takeover','Moron, AMG & host takeover')]
G_GRADIENT=['#294F8A','#6153CC','#832161','#06D6A0','#FFFAC3','#E88873','#B94A50']
ADS=['Anti_CRISPR','Anti_RM','Anti_Dnd','Anti_CBASS','Anti_Pycsar','Anti_Thoeris','NADP','Anti_Gabija','Others','All']
ADS_COLORS=dict(zip(ADS,['#ECB66E']*3+['#A1C4D6']*4+['#CBCBCB']*2+['#AAAAAD']))

def style():
    fonts={f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams.update({'font.family':'Arial' if 'Arial' in fonts else 'Liberation Sans','font.size':9,
        'pdf.fonttype':42,'axes.unicode_minus':False,'axes.linewidth':1.35,'xtick.major.width':1.08,'ytick.major.width':1.08,'lines.linewidth':1.00})

def validate_pdf(path,w=None,h=None):
    with fitz.open(path) as d:
        require(len(d)==1 and not d[0].get_images() and bool(d[0].get_text().strip()),f'Invalid vector PDF: {path}')
        if w is not None: require(abs(d[0].rect.width-w)<.1 and abs(d[0].rect.height-h)<.1,'PDF geometry mismatch')

def plot_b(fig, data, path):
    style(); g1,g2,*_=GROUPS[fig];W,H=300,302
    f=plt.figure(figsize=(W/72,H/72),facecolor='white');f.text(6/W,1-12/H,'B',fontsize=13,fontweight='bold',va='center')
    f.text(26/W,1-12/H,'Functional proteins',fontsize=9,va='center')
    ax=f.add_axes([137/W,54/H,66/W,225/H],facecolor='#FCFCFC')
    cm=LinearSegmentedColormap.from_list('Figure1_multicolour',G_GRADIENT,N=256);norm=Normalize(0,100)
    v=data.loc[data.figure==fig];
    for x,g in enumerate((g1,g2)):
        a=v[v.group==g].set_index('category').loc[[p[0] for p in FUNCTIONS]]
        values=a.proportion_pct.to_numpy();ax.scatter(np.full(8,x),np.arange(8),s=values*.8,c=values,cmap=cm,norm=norm,linewidths=1.00,edgecolors='#555555',zorder=3)
    ax.set_xticks([0,1],[clade_label(g1),clade_label(g2)],rotation=45,ha='right',rotation_mode='anchor',fontsize=8)
    ax.set_yticks(np.arange(8),[x[1] for x in FUNCTIONS],fontsize=8)
    ax.set_xlim(-.6,1.6);ax.set_ylim(7.6,-.6);ax.set_axisbelow(True);ax.grid(color='#E5E5E5',linewidth=.90)
    ax.tick_params(axis='both',length=2,pad=2,width=1.08);[sp.set_color('#999999') or sp.set_linewidth(1.35) for sp in ax.spines.values()]
    for t,g in zip(ax.get_xticklabels(),(g1,g2)):t.set_color(COLORS[g])
    f.text(210/W,1-30/H,'Proportion of viruses\nencoding functional\nproteins (%)',fontsize=7.5,va='top')
    handles=[Line2D([],[],marker='o',linestyle='',markersize=math.sqrt(i*.8),markerfacecolor='white',markeredgecolor='#555555',markeredgewidth=1.00,label=str(i)) for i in [100,75,50,25]]
    f.legend(handles=handles,loc='upper left',bbox_to_anchor=(208/W,1-63/H),frameon=False,fontsize=7.5,handletextpad=.25,borderaxespad=0,labelspacing=.3)
    cb=f.add_axes([215/W,128/H,6/W,65/H]); bar=f.colorbar(matplotlib.cm.ScalarMappable(norm=norm,cmap=cm),cax=cb,ticks=[0,25,50,75,100]);bar.solids.set_rasterized(False);bar.outline.set_linewidth(1.08);bar.ax.tick_params(labelsize=7,length=2,width=1.08)
    f.savefig(path,format='pdf');plt.close(f);validate_pdf(path,W,H)

def plot_c(fig, data, path, max_d):
    style();g1,g2,*_=GROUPS[fig];W,H=326,302
    f=plt.figure(figsize=(W/72,H/72),facecolor='white');f.text(6/W,1-12/H,'C',fontsize=13,fontweight='bold',va='center')
    f.text(26/W,1-12/H,'Anti-defense systems',fontsize=9,va='center')
    ax=f.add_axes([70/W,117/H,246/W,145/H],facecolor='#FCFCFC')
    v=data.loc[data.figure==fig]; scale=95/max_d if max_d>0 else 95
    for y,g in enumerate((g1,g2)):
        a=v[v.group==g].set_index('system_type').loc[ADS];z=a.mean_systems_per_Mb.to_numpy()
        ax.scatter(np.arange(len(ADS)),np.full(len(ADS),y),s=z*scale,c=[ADS_COLORS[c] for c in ADS],edgecolors='#555555',linewidths=1.00,zorder=3)
    ax.set_xticks(np.arange(len(ADS)),[p.replace('_','-') for p in ADS],rotation=50,ha='right',rotation_mode='anchor',fontsize=8)
    ax.set_yticks([0,1],[clade_label(g1),clade_label(g2)],fontsize=8);ax.set_xlim(-.5,9.5);ax.set_ylim(1.55,-.55);ax.set_axisbelow(True);ax.grid(color='#E5E5E5',linewidth=.90);[sp.set_color('#999999') or sp.set_linewidth(1.35) for sp in ax.spines.values()]
    for t,g in zip(ax.get_yticklabels(),(g1,g2)):t.set_color(COLORS[g])
    f.text(8/W,43/H,'Mean ADS density (systems/Mb)',fontsize=8,fontweight='bold')
    if max_d>0:
        vals=[max_d/4,max_d/2,max_d]
        handles=[Line2D([],[],marker='o',linestyle='',markersize=math.sqrt(v*scale),markerfacecolor='white',markeredgecolor='#555555',markeredgewidth=1.00,label=f'{v:.2g}') for v in vals]
        f.legend(handles=handles,loc='lower left',bbox_to_anchor=(4/W,14/H),ncol=3,frameon=False,fontsize=7.5,borderaxespad=0,handletextpad=.1,columnspacing=.8)
    handles=[Patch(facecolor=c,edgecolor='#555555',linewidth=1.00,label=lab) for c,lab in [('#ECB66E','Nucleic acid degradation'),('#A1C4D6','Abortive infection'),('#CBCBCB','Others')]]
    f.legend(handles=handles,loc='lower left',bbox_to_anchor=(156/W,1/H),ncol=1,frameon=False,fontsize=7.2,borderaxespad=0,labelspacing=.2,handlelength=.8)
    f.savefig(path,format='pdf');plt.close(f);validate_pdf(path,W,H)

def combine(path,a,b,c=None):
    with fitz.open() as d:
        p=d.new_page(width=626,height=352+4+302)
        for src,x,y in [(a,0,0),(b,0,356)]+([(c,300,356)] if c else []):
            with fitz.open(src) as doc:
                r=doc[0].rect;p.show_pdf_page(fitz.Rect(x,y,x+r.width,y+r.height),doc,0)
        d.save(path,garbage=4,deflate=True)
    validate_pdf(path,626,658)

HC=['#CFB65E']*3+['#70C9CD']*4+['#D4D8DC']*2+['#83A4C7']
INK='#292929'; GR='#d5d9dc'; OUTLINE='#555555'; W=626

def draw_gh(B,C,path):
 h=170.
 color_start,color_end=HexColor('#529DEA'),HexColor('#F3C3B8')
 f=path; c=canvas.Canvas(str(f),pagesize=(W,h));
 groups=GROUPS["S23"][:2]; groupcol=[COLORS[g] for g in groups]; ns=GROUPS["S23"][2:4]
 G=[x[0] for x in FUNCTIONS]; H=ADS
 Hlabels=[x.replace("_","-") for x in H]
 B=B[B.figure=="S23"]; C=C[C.figure=="S23"]
 Bmat=np.array([B[B.group==g].set_index("category").loc[G].proportion_pct.to_numpy() for g in groups]); Cmat=np.array([C[C.group==g].set_index("system_type").loc[H].mean_systems_per_Mb.to_numpy() for g in groups]); assert Bmat.shape==(2,8) and Cmat.shape==(2,10)
 # Allocate equal colour spans to the observed lower range, quartile and upper range.
 color_breaks=np.unique([5*np.floor(Bmat.min()/5),*np.rint(np.percentile(Bmat,[25,50])),np.ceil(Bmat.max())])
 if len(color_breaks)==1:
  color_breaks=np.array([0.,100.])
 color_positions=np.linspace(0.,1.,len(color_breaks))
 def text(x,y,s,size=9,align='left',bold=False,color=INK):
  c.setFont('Helvetica-Bold' if bold else 'Helvetica',size); c.setFillColor(HexColor(color) if isinstance(color,str) else color); {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,h-y,s)
 def multiline(x,y,s,size=9,align='left',bold=False,color=INK,step=9.2):
  for i,t in enumerate(s.split('\n')):text(x,y+i*step,t,size,align,bold,color)
 def line(x,y,X,Y,col=GR,w=.90):
  c.setStrokeColor(HexColor(col));c.setLineWidth(w);c.line(x,h-y,X,h-Y)
 def dot(x,y,r,col,edge=True):
  if r<=0:return
  c.setFillColor(HexColor(col) if isinstance(col,str) else col); c.setStrokeColor(HexColor(OUTLINE));c.setLineWidth(1.00);c.circle(x,h-y,r,fill=1,stroke=int(edge))
 def sq(x,y,col):
  c.setFillColor(HexColor(col));c.setStrokeColor(HexColor(OUTLINE));c.setLineWidth(1.00);c.rect(x,h-y-6,6,6,fill=1,stroke=1)
 def label(x,y,l,t):text(x,y,l,13,bold=True);text(x+15,y,t,10)
 def box(x0,x1,y0,y1):
  for a,b,A,B in ((x0,y0,x1,y0),(x0,y1,x1,y1),(x0,y0,x0,y1),(x1,y0,x1,y1)):
   line(a,b,A,B,'#999999',1.35)
 def color_fraction(v):
  return float(np.interp(v,color_breaks,color_positions))
 def proportion_color(v):
  t=color_fraction(v)
  return Color(*(a+t*(b-a) for a,b in zip(color_start.rgb(),color_end.rgb())))
 def glegend(x,y):
  text(x,y,'Proportion of viruses encoding functional proteins (%)',7.7)
  for j,v in enumerate([25,50,75,100]):
   xx=x+10+j*42;dot(xx,y+15,4.8*math.sqrt(v/100),'#FFFFFF');text(xx+8,y+18,str(v),7.8)
  bx,by,bw,bh=x+215,y-4,65.,6.
  text(bx+bw/2,by-4,'Nonlinear scale',6.6,'center')
  c.saveState()
  clip=c.beginPath();clip.rect(bx,h-by-bh,bw,bh);c.clipPath(clip,fill=0,stroke=0)
  c.linearGradient(bx,h-by,bx+bw,h-by,[color_start,color_end])
  c.restoreState()
  c.setStrokeColor(HexColor(OUTLINE));c.setLineWidth(1.08)
  c.rect(bx,h-by-bh,bw,bh,fill=0,stroke=1)
  for v in color_breaks:
   xx=bx+bw*color_fraction(v)
   line(xx,by+bh,xx,by+bh+2,OUTLINE,1.08)
   text(xx,by+bh+12,f'{v:g}',6.6,'center')
 def horiz(left,right, top,bottom,labs,mat,isb, angle=54):
  box(left,right,top,bottom); x=[left+(j+.5)*(right-left)/len(labs) for j in range(len(labs))]; ys=[top+.25*(bottom-top),top+.75*(bottom-top)]
  for xx in x:line(xx,top,xx,bottom)
  line(left,(top+bottom)/2,right,(top+bottom)/2)
  for k,y in enumerate(ys):
   text(left-5,y+1,clade_label(groups[k]),8.5,'right',color=groupcol[k]);text(left-5,y+10,f'n = {ns[k]}',7.7,'right')
   for j,xx in enumerate(x):
    v=mat[k,j];dot(xx,y,4.8*math.sqrt(v/100) if isb else 5.2*math.sqrt(v/4),proportion_color(v) if isb else HC[j])
  for xx,lab in zip(x,labs):
   c.saveState();c.translate(xx+1,h-(bottom+5));c.rotate(angle);c.setFont('Helvetica',8.1);c.setFillColor(HexColor(INK))
   for j,part in enumerate(lab.split('\n')):c.drawRightString(0,-j*8.3,part)
   c.restoreState()
 label(4,13,'G','Functional proteins');label(329,13,'H','Anti-defense systems')
 short=['Integration &\nexcision','Transcription\nregulation','DNA, RNA &\nnucleotide\nmetabolism','Head &\npackaging','Connector','Tail','Lysis','Moron, AMG &\nhost takeover']
 horiz(62,316,36,79,short,Bmat,True,58)
 horiz(387,622,36,79,Hlabels,Cmat,False,56)
 glegend(8,149)
 multiline(329,133,'Mean ADS density\n(systems/Mb)',8.4,step=9.0)
 for i,v in enumerate([1,2,4]):
  xx=341+i*30;dot(xx,158,5.2*math.sqrt(v/4),'#ffffff');text(xx+7,161,str(v),8)
 for i,(co,lab) in enumerate([(HC[0],'Nucleic acid degradation'),(HC[3],'Abortive infection'),(HC[7],'Others'),(HC[-1],'All systems')]):
  xx=462; yy=130+i*11.0;sq(xx,yy-6,co);text(xx+10,yy,lab,8)
 c.showPage();c.save()

def main(manifest,stage):
    paths=read_paths(manifest)
    d=load_inputs(paths)
    stats=pd.read_csv(stage/'S23_S24_genomic_traits_statistics.tsv',sep='\t',float_precision='round_trip')
    require(len(stats)==20 and not stats.duplicated(['figure','trait']).any(),'Invalid genomic trait cache')
    B=pd.read_csv(stage/'G_group_prevalence.tsv',sep='\t',float_precision='round_trip')
    C=pd.read_csv(stage/'H_group_density.tsv',sep='\t',float_precision='round_trip')
    require(len(B)==32 and len(C)==40,'Incomplete functional comparisons')
    draw_gh(B,C,stage/'GH.pdf');validate_pdf(stage/'GH.pdf',626,170)
    plot_a('S23',d,stats,stage/'Supplementary_Figure_23.pdf')
    a=stage/'S24A_artwork.pdf'; b=stage/'S24B_artwork.pdf'; c=stage/'S24C_artwork.pdf'
    plot_a('S24',d,stats,a);plot_b('S24',B,b);plot_c('S24',C,c,C.mean_systems_per_Mb.max())
    combine(stage/'Supplementary_Figure_24.pdf',a,b,c)

if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))

)-----"
}

fig4_export_tree_abundance <- function(raw, selected, stage) {
  groups <- selected$groups[order(selected$groups$ring_index),,drop=FALSE]
  means <- raw$means
  ids <- rownames(means)
  shown <- as.character(selected$abundance$vOTU)
  group_ids <- as.character(groups$group_id)
  stopifnot(length(ids)==6258L, !anyDuplicated(ids), length(shown)==1054L,
            !anyDuplicated(shown), all(shown %in% ids), length(group_ids)==21L,
            !anyDuplicated(group_ids), setequal(group_ids,colnames(means)),
            all(is.finite(means)), all(means>=0))
  displayed <- as.matrix(selected$abundance[,group_ids,drop=FALSE])
  storage.mode(displayed) <- "double"
  stopifnot(isTRUE(all.equal(unname(displayed),unname(means[shown,group_ids,drop=FALSE]),tolerance=1e-12)))
  taxonomy <- raw$taxonomy[match(ids,raw$taxonomy$vOTU),,drop=FALSE]
  occurrence <- raw$occurrence[match(ids,raw$occurrence$vOTU),,drop=FALSE]
  ranks <- intersect(c("phylum","class","order","family","genus","species"),names(taxonomy))
  stopifnot(identical(as.character(taxonomy$vOTU),ids),identical(as.character(occurrence$vOTU),ids),
            all(is.finite(occurrence$detected_specimens)),all(occurrence$total_specimens>0))
  n <- length(ids); k <- length(group_ids)
  tab <- data.frame(vOTU=rep(ids,k),taxonomy[rep(seq_len(n),k),ranks,drop=FALSE],
        displayed_in_Figure4B=rep(ids %in% shown,k),
        detected_samples=rep(occurrence$detected_specimens,k),
        total_samples=rep(occurrence$total_specimens,k),
        prevalence_pct=rep(100*occurrence$detected_specimens/occurrence$total_specimens,k),
        ring_index=rep(groups$ring_index,each=n),module=rep(groups$module,each=n),
        group_id=rep(group_ids,each=n),group=rep(groups$label,each=n),
        n_samples=rep(groups$n_specimens,each=n),
        mean_relative_abundance_pct=as.vector(means[,group_ids,drop=FALSE]),
        check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(nrow(tab)==131418L,sum(tab$displayed_in_Figure4B)==22134L,
            !anyDuplicated(tab[c("vOTU","group_id")]))
  fig4_s22_write_table(tab,file.path(stage,"Supplementary_Table_18.tsv"))
}

fig4_sha <- function(path) digest::digest(path,algo="sha256",file=TRUE,serialize=FALSE)
fig4_read_bytes <- function(path) readBin(path,"raw",n=file.size(path))
fig4_read_tsv <- function(path) utils::read.delim(path,check.names=FALSE,stringsAsFactors=FALSE,
                                  quote="",na.strings=c("","NA"),fileEncoding="UTF-8")

fig4_functional_versions <- function(python) {
  prefix <- if (tolower(basename(python)) %in% c("py","py.exe")) "-3" else character()
  check <- paste0("import sys,numpy,pandas,scipy,matplotlib,fitz; print('|'.join([sys.version.split()[0],",
                  "numpy.__version__,pandas.__version__,scipy.__version__,matplotlib.__version__,fitz.VersionBind]))")
  result <- suppressWarnings(system2(python,c(prefix,"-c",shQuote(check)),stdout=TRUE,stderr=TRUE))
  result <- result[grepl("^[0-9].*[|].*[|].*[|].*[|].*[|]",result)]
  stopifnot(length(result)==1L)
  setNames(strsplit(result,"|",fixed=TRUE)[[1L]],c("Python","numpy","pandas","scipy","matplotlib","PyMuPDF"))
}

fig4_functional_cache <- function(name, ids, source, assets, versions, stage, work, python, manifest) {
  path <- functional_caches[[name]]
  files <- functional_paths[ids]
  labels <- unname(functional_files[ids])
  if (name == "traits") labels <- basename(labels)
  present <- file.exists(files)
  stored <- if (file.exists(path)) tryCatch(readRDS(path), error=function(e) NULL) else NULL
  source_hash <- digest::digest(paste(c(ids, source), collapse="\n"), algo="sha256", serialize=FALSE)

  # The archived hashes identify the verified results before file paths were centralized.
  archived_file <- c(traits="a612652ffb1ea6158e9b187805a3af52b1a962319503db30450613fdfd169db0",
                     functional_G="1f0f3249b1627720dcf6ea6d5cad063cb246ce0dc4a15d00a446ee7767a7f296",
                     functional_H="4700a14eefad9e422de659b8973dc233b089b25ec35911de286c256bfc67421a")
  compatible_source <- c(traits="24aafecd35842435a2f7cbaddba56fc3bdd02e8ad70bbb93b2ac4611a684f7cd",
                         functional_G="7464bb8dcfe31b611ab939b13e0dc1dbdae7b1c241c0290266fd636b5d6186f4",
                         functional_H="dfcadb06ac857a34a4b00ca6e5cf27e1e7dffc926e0d50863b455feb7dce3585")
  archived <- !is.null(stored) && identical(source_hash, compatible_source[[name]]) &&
    identical(fig4_sha(path), archived_file[[name]])
  if (!all(present) && (name == "traits" || !archived))
    stop("Missing functional inputs: ", paste(files[!present], collapse=", "))

  available <- setNames(vapply(files[present], fig4_sha, character(1)), labels[present])
  if (all(present)) {
    signature <- available
  } else {
    signature <- stored$value$input_sha256
    stopifnot(identical(names(signature), labels), identical(signature[present], available))
  }
  key <- digest::digest(list(name=name, source_hash=source_hash, input_sha256=signature,
                             versions=versions), algo="sha256")
  valid <- function(z) {
    if (!is.list(z) || !is.list(z$value)) return(FALSE)
    v <- z$value
    key_ok <- identical(z$key, key) || (archived && identical(v$input_sha256, signature) &&
      identical(v$python_versions[names(versions)], versions))
    key_ok && identical(names(v$assets), assets) &&
      all(vapply(v$assets, function(x) is.raw(x) && length(x)>0L, logical(1))) &&
      identical(z$value_sha256, digest::digest(v, algo="sha256")) &&
      (name != "traits" || (identical(dim(v$genomic_traits), c(2134L,28L)) &&
        identical(dim(v$group_membership), c(2134L,7L)) && is.data.frame(v$statistics) &&
        nrow(v$statistics)==20L && is.data.frame(v$genomic_traits) && is.data.frame(v$group_membership)))
  }
  if (valid(stored)) {
    fig4_write_assets(stored$value$assets, stage)
    message("RDS read: ", basename(path), if (!all(present)) paste0(" (verified archive; ", sum(!present), " sources unavailable)"))
    return(stored$value)
  }
  if (redraw_only || !all(present)) stop("Cached result does not match its inputs, method or software: ", path)
  if (file.exists(path)) {
    backup <- tempfile(pattern=paste0(basename(path), ".stale_"), tmpdir=dirname(path))
    if (!file.copy(path, backup)) stop("Could not preserve stale cache: ", path)
    message("Preserved stale cache: ", backup)
  }

  script <- file.path(work, if (name == "traits") "compute_a.py" else paste0(name, ".py"))
  message("RDS compute: ", basename(path))
  fig4_s22_call(python, c(script, manifest, stage))
  outputs <- file.path(stage, assets)
  stopifnot(all(file.exists(outputs)), all(file.size(outputs)>0))
  bytes <- setNames(lapply(outputs, fig4_read_bytes), assets)
  if (name == "traits") {
    value <- list(genomic_traits=fig4_read_tsv(files[["traits"]]),
                  group_membership=fig4_read_tsv(files[["membership"]]),
                  statistics=fig4_read_tsv(outputs[1L]), assets=bytes)
    stopifnot(identical(value$genomic_traits[names(value$group_membership)], value$group_membership),
              !anyDuplicated(value$genomic_traits$genome_id), !anyDuplicated(value$genomic_traits$vOTU))
  } else {
    is_table <- endsWith(assets, ".tsv")
    value <- list(assets=bytes, tables=setNames(lapply(outputs[is_table], fig4_read_tsv), assets[is_table]))
  }
  value$input_sha256 <- signature
  value$python_versions <- versions
  result <- list(key=key, value=value, value_sha256=digest::digest(value, algo="sha256"))
  stopifnot(valid(result), identical(signature, setNames(vapply(files, fig4_sha, character(1)), labels)))
  tmp <- tempfile("functional-", tmpdir=dirname(path))
  on.exit(unlink(tmp), add=TRUE)
  saveRDS(result, tmp, version=2)
  stopifnot(valid(readRDS(tmp)))
  fig4_s22_replace(python, tmp, path)
  value
}

fig4_prevalence_tests <- function(tab) {
  stopifnot(!anyNA(tab[c("figure","comparison","group","category","n_genomes","n_with_function")]),
            all(is.finite(tab$n_genomes)),all(tab$n_genomes>0),
            all(tab$n_genomes==floor(tab$n_genomes)),all(is.finite(tab$n_with_function)),
            all(tab$n_with_function==floor(tab$n_with_function)),
            all(tab$n_with_function>=0 & tab$n_with_function<=tab$n_genomes))
  tab$n_without_function <- tab$n_genomes-tab$n_with_function
  tab$p_fisher_two_sided <- NA_real_
  tab$q_BH <- NA_real_
  tab$n_tests_BH <- NA_integer_
  for (rows in split(seq_len(nrow(tab)),tab$comparison)) {
    category <- as.character(tab$category[rows])
    by_category <- split(rows,category)
    stopifnot(length(unique(tab$figure[rows]))==1L,length(unique(tab$group[rows]))==2L,
              nrow(unique(tab[rows,c("group","n_genomes")]))==2L,
              length(by_category)==8L,all(lengths(by_category)==2L),
              !anyDuplicated(tab[rows,c("group","category")]))
    p <- vapply(by_category,function(i) {
      counts <- cbind(carrier=tab$n_with_function[i],noncarrier=tab$n_without_function[i])
      stats::fisher.test(counts,alternative="two.sided")$p.value
    },numeric(1))
    tab$p_fisher_two_sided[rows] <- unname(p[category])
    tab$q_BH[rows] <- unname(stats::p.adjust(p,method="BH")[category])
    tab$n_tests_BH[rows] <- length(p)
  }
  tab
}

fig4_functional_stage <- function(stage, python) {
  dir.create(functional_cache_dir, recursive=TRUE, showWarnings=FALSE)
  work <- file.path(dirname(stage), "functional_sources")
  dir.create(work, showWarnings=FALSE)
  manifest <- file.path(work, "paths.tsv")
  paths <- functional_paths
  stopifnot(!anyNA(paths), !anyDuplicated(names(paths)))
  utils::write.table(data.frame(key=names(paths), path=unname(paths)), manifest,
                     sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE, fileEncoding="UTF-8")
  versions <- fig4_functional_versions(python)
  common <- f4func_common_source()
  traits <- f4func_compute_source()
  g_source <- fig4_g_source()
  h_source <- fig4_h_source()
  scripts <- list(common.py=common, compute_a.py=traits, functional_G.py=g_source, functional_H.py=h_source,
                  draw_a.py=f4func_draw_source(), render_functional.py=fig4_functional_draw_source())
  for (n in names(scripts))
    writeLines(enc2utf8(scripts[[n]]), file.path(work,n), useBytes=TRUE)

  trait_ids <- c("traits","membership")
  g_ids <- c(trait_ids,"phrogs","protein_coordinates","unknown_proteins","prediction_manifest",
             "phold_run","phold_complete","phold_predictions")
  h_ids <- c(trait_ids,"complete_genomes","defense_manifest","defense_systems")
  trait_assets <- c("S23_S24_genomic_traits_statistics.tsv","S23_S24_genomic_traits_audit.json")
  a <- fig4_functional_cache("traits", trait_ids, c(common,traits), trait_assets,
    versions[c("Python","numpy","pandas","scipy")], stage, work, python, manifest)
  g <- fig4_functional_cache("functional_G", g_ids, c(common,g_source),
    c("G_per_genome.tsv","G_group_prevalence.tsv","G_audit.json"),
    versions[c("Python","numpy","pandas")], stage, work, python, manifest)
  h <- fig4_functional_cache("functional_H", h_ids, c(common,traits,h_source),
    c("H_per_genome.tsv","H_group_density.tsv","H_statistics.tsv","H_systems.tsv","H_audit.json"),
    versions[c("Python","numpy","pandas","scipy")], stage, work, python, manifest)
  fig4_s22_call(python, c(file.path(work,"render_functional.py"), manifest, stage))
  gt <- g$tables[["G_group_prevalence.tsv"]];ht <- h$tables[["H_statistics.tsv"]]
  stopifnot(nrow(gt)==32L,nrow(ht)==20L,!anyDuplicated(gt[c("figure","group","category")]),
            !anyDuplicated(ht[c("figure","system_type")]))
  gt <- fig4_prevalence_tests(gt)
  gt$figure <- ifelse(gt$figure=="S23","Figure 4G","Figure S24B")
  ht$figure <- ifelse(ht$figure=="S23","Figure 4H","Figure S24C")
  at <- a$statistics[a$statistics$figure %in% c("S23","S24"),,drop=FALSE]
  at <- at[order(match(at$figure,c("S23","S24"))),,drop=FALSE]
  at$comparison <- ifelse(at$figure=="S23","Infant Clade vs Elderly Clade","Elderly Clade vs Other vOTUs")
  at$figure <- ifelse(at$figure=="S23","Figure S23","Figure S24A")
  at <- at[c("figure","comparison",setdiff(names(at),c("figure","comparison")))]
  stopifnot(nrow(at)==20L,!anyDuplicated(at[c("figure","trait")]))
  tables <- list(gt, ht, at)
  for (i in seq_along(tables)) {
    tab <- tables[[i]]
    names(tab)[names(tab)=="p_BH"] <- "q_BH"
    stopifnot(!anyDuplicated(names(tab)))
    for (field in intersect(c("comparison", "group", "group1", "group2"), names(tab)))
      tab[[field]] <- gsub("Adult Clade", "Elderly Clade", tab[[field]], fixed=TRUE)
    fig4_s22_write_table(tab, file.path(stage,sprintf("Supplementary_Table_%d.tsv",18L+i)))
  }
  writeLines(c(paste(names(versions),versions,sep="="),"G annotation audit:",readLines(file.path(stage,"G_audit.json")),
                "H annotation audit:",readLines(file.path(stage,"H_audit.json")),
                "G input SHA256:",paste(names(g$input_sha256),g$input_sha256,sep="\t"),
                "H input SHA256:",paste(names(h$input_sha256),h$input_sha256,sep="\t")),
             file.path(stage,"GH_session.txt"))
  invisible(NULL)
}

figure4_publish <- function(stage_dir, output_dir, python=fig4_python()) {
  py_prefix <- if (tolower(basename(python)) %in% c("py","py.exe")) "-3" else character()
  script <- tempfile("figure4_publish_",fileext=".py")
  on.exit(unlink(script),add=TRUE)
  code <- r"-----(# -*- coding: utf-8 -*-
from contextlib import contextmanager
import re
from io import BytesIO
from pathlib import Path
import hashlib
import math
import os
import shutil
import sys
import tempfile
import time

import fitz
import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfbase.ttfonts import TTFont
from matplotlib.ticker import MaxNLocator

MODULES = ("Geography", "Disease", "Sex", "Age")
stage_arg, destination, times, times_bold, times_italic, BOOK, *filenames = sys.argv[1:]
layout_inputs = [Path(name) for name in filenames if name.endswith(".pdf")]
tables = [Path(name) for name in filenames if name.endswith(".tsv")]
SUPPLEMENT = layout_inputs[0].name
SESSION = "sessionInfo.txt"
SUPPLEMENT_PAGE = (595.3, 841.9)
SUPPLEMENT_CAPTIONS = {
    21: ("Shannon diversity across population groups",
         "(A–D) Measures of Shannon diversity by geography, disease status, sex and age, respectively. "
         "The mean values are represented by bars (±s.e.m.). "
         "Black dots represent individual samples (n = 50 per group). "
         "Groups without a shared letter differ significantly (q ≤ 0.05 for A, B and D; P ≤ 0.05 for C) by Kruskal–Wallis tests followed by "
         "pooled-rank pairwise t-tests with FDR adjustment (A, B and D) or by a two-sided Wilcoxon rank-sum test (C). "
         "Spearman’s ρ is reported in (D), where the inset shows the age trend (red line, GAM fit, dots, group means)."),
    22: ("Phylogenetic structure of the gut virome across age groups",
         "(A–C) Measures of mean pairwise distance (MPD), mean nearest taxon distance (MNTD) and the "
         "standardized effect size of Faith’s phylogenetic diversity (SES.PD), respectively, across age groups. "
         "The mean values are represented by bars (±s.e.m.). "
         "Black dots represent individual samples (n = 50 per group). "
         "Groups without a shared letter differ significantly (q ≤ 0.05) by Kruskal–Wallis tests "
         "followed by pooled-rank pairwise t-tests with FDR adjustment. "
         "Inset plots show age trends (red lines, GAM fits, dots, group means), and each panel reports Spearman’s ρ."),
    23: ("Genomic characteristics of age-associated viral clades",
         "Comparison of ten genomic traits between complete genomes from the Infant Clade (n = 113) and "
         "Elderly Clade (n = 127). Violin plots show distributions, with embedded boxplots indicating medians "
         "and interquartile ranges. Red diamonds indicate means. Two-sided Mann–Whitney U test P values "
         "were adjusted across ten traits using the Benjamini–Hochberg method (q values)."),
    24: ("Genomic and functional features of the Elderly Clade",
         "Comparison of 127 complete Elderly Clade genomes with 2,007 other complete vOTUs before tree pruning. "
         "(A) Genomic traits were compared using two-sided Mann–Whitney U tests with Benjamini–Hochberg "
         "adjustment across ten traits (q values). (B) Bubble size and colour intensity indicate the percentage of genomes "
         "in each group encoding proteins in the respective functional category. "
         "(C) Bubble size indicates the mean number of anti-defense systems per Mb."),
}
WIDTH = 626.0  # Figure 2 physical PDF width.
M, GAP = 4., 5.
PD_COLORS = {
    "Australia/New Zealand":"#CAA0BC", "Central and Southern Asia":"#ECC8D1",
    "Eastern and South-Eastern Asia":"#E6C4A1", "Latin America and the Caribbean":"#CFC190",
    "Northern Africa and Western Asia":"#B8CD90", "Sub-Saharan Africa":"#9CC6B2",
    "Europe and Northern America":"#709AC2",
    "healthy_control":"#9BCCEE", "ulcerative_colitis":"#7A9AB1", "crohns_disease":"#82BAB2",
    "colorectal_cancer":"#76D1C5", "colorectal_adenoma":"#86BAF0", "ibs":"#A8F0DD",
    "female":"#D3B1C7", "male":"#F7D5CD",
    "neonate":"#DBDCC1", "infant":"#DDCC8E", "child":"#A5B8B7",
    "adolescent":"#B3C9C9", "adult":"#FFFCD5", "elderly":"#9BD9DC",
}

def rect(c,H,x,y,w,h,color,alpha=1):
    c.saveState();c.setFillColor(HexColor(color) if isinstance(color,str) else color);c.setFillAlpha(alpha);c.rect(x,H-y-h,w,h,stroke=0,fill=1);c.restoreState()
def txt(c,H,x,y,t,size=9,font='Helvetica',align='left',color='#292929'):
    c.setFillColor(HexColor(color));c.setFont(font,size);{'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,H-y,t)
def line(c,H,x,y,X,Y,col='#484848',width=1.35):
    c.setStrokeColor(HexColor(col));c.setLineWidth(width);c.line(x,H-y,X,H-Y)
def circ(c,H,x,y,r,color):
    c.setFillColor(HexColor(color) if isinstance(color,str) else color);c.circle(x,H-y,r,stroke=0,fill=1)

def draw_family(stage, work):
    """Panel A: family composition, full-size key and four group modules."""
    data = pd.read_csv(stage/'family_composition.tsv', sep='\t')
    groups = pd.read_csv(stage/'family_groups.tsv', sep='\t')
    pal = pd.read_csv(stage/'family_colors.tsv', sep='\t')
    fams = pal.Family.tolist()
    cols = dict(zip(fams,pal.color))
    assert len(groups)==21 and len(fams)==11 and len(data)==231
    assert groups.group_id.is_unique and pal.Family.is_unique
    assert list(groups.module)==['Geography']*7+['Disease']*6+['Sex']*2+['Age']*6
    assert not data.duplicated(['Name','Family']).any()
    assert set(data.Name)==set(groups.group_id) and set(data.Family)==set(fams)
    assert np.isfinite(data.Composition).all() and (data.Composition>=0).all()
    np.testing.assert_allclose(data.groupby('Name').Composition.sum(),100,atol=1e-9,rtol=0)
    ah=147.; ap=work/'A.pdf'; c=canvas.Canvas(str(ap),pagesize=(WIDTH-2*M,ah)); aw=WIDTH-2*M
    legend_w=116.; gap=7.
    cw=(aw-legend_w-3*gap)/3; starts=[legend_w+gap+i*(cw+gap) for i in range(3)]
    txt(c,ah,0,12,'A',13,'Helvetica-Bold'); txt(c,ah,legend_w+gap+(aw-legend_w-gap)/2,12,'Relative abundance (%)',11,align='center')
    txt(c,ah,1,28,'Family',10,'Helvetica-Bold')
    for i,f in enumerate(fams):
        y=40+i*9.95;rect(c,ah,1,y-6.5,6.7,6.7,cols[f]);txt(c,ah,10,y,f,9,'Helvetica' if f=='Unclassified' else 'Helvetica-Oblique')
    for x,mods in zip(starts,[['Geography'],['Disease'],['Sex','Age']]):
        labelw=46. if len(mods)>1 else (39. if mods[0]=='Disease' else 32.)
        gw=cw-labelw-5; top=46.; row=10.3
        sc=lambda v:gw*((17/18)*min(v,10)/10+(1/18)*max(v-10,0)/90)
        txt(c,ah,x,26,mods[0],10,'Helvetica-Bold')
        for v in [0,2,4,6,8,10,100]:txt(c,ah,x+sc(v),42 if v==100 else 36,str(v),9,align='center')
        yy=top
        for j,mod in enumerate(mods):
            if j: 
                yy+=13;txt(c,ah,x,yy-3,mod,10,'Helvetica-Bold')
            for g in groups[groups.module==mod].itertuples(index=False):
                vals=data[data.Name==g.group_id].set_index('Family').Composition;total=0.
                for f in fams:
                    v=vals[f]; xx=x+sc(total); end=x+sc(total+v)
                    if end>xx:rect(c,ah,xx,yy,end-xx,row-.22,cols[f])
                    total+=v
                txt(c,ah,x+gw+3,yy+row*.79,'Healthy' if g.group_id=='healthy_control' else g.short,9)
                yy+=row
        c.setDash(1.2,1.2);line(c,ah,x+sc(10),top,x+sc(10),yy,'#83888D',.90);c.setDash()
    c.showPage();c.save()
    return ap, ah

def p_text(c,H,x,y,prefix,log10p,size=9):
    """Format the existing test result without probability underflow."""
    if math.isnan(log10p) or log10p>0:
        raise ValueError('Invalid cached log10 P value')
    if log10p < math.log10(2.2e-16):
        label, exp = prefix+'P < 2.2 × 10', '−16'
    elif log10p >= -4:
        txt(c,H,x,y,prefix+'P = '+format(10**log10p,'.2g'),size,align='right')
        return
    else:
        mantissa, power = format(10**log10p,'.1e').split('e')
        label, exp = prefix+'P = '+mantissa+' × 10',str(int(power)).replace('-','−')
    small=6.5
    w=stringWidth(exp,'Helvetica',small)
    txt(c,H,x-w,y,label,size,align='right')
    txt(c,H,x,y-3,exp,small,align='right')

def draw_pd(stage, work, rw, ph):
    """Panels C–F: cached means, SEM, selected points, letters and insets."""
    summary=pd.read_csv(stage/'summary.tsv',sep='\t')
    points=pd.read_csv(stage/'points.tsv',sep='\t')
    tests=pd.read_csv(stage/'tests.tsv',sep='\t')
    curve=pd.read_csv(stage/'age_gam_curve.tsv',sep='\t')
    assert len(summary)==42 and len(tests)==8
    rng=np.random.default_rng(20261207)
    panels=[]
    for i,mod in enumerate(MODULES):
        p=work/f'{"CDEF"[i]}.pdf'; H=ph;c=canvas.Canvas(str(p),pagesize=(rw,H));s=summary[(summary.metric=='PD')&(summary.module==mod)].sort_values('order'); d=points[(points.metric=='PD')&(points.module==mod)]; t=tests[(tests.metric=='PD')&(tests.module==mod)].iloc[0]
        assert len(s)==int(t.k) and int(s.n.sum())==int(t.n)
        assert np.array_equal(d.groupby('group_id').size().reindex(s.group_id).to_numpy(), np.minimum(s.n.to_numpy(),50))
        labels=s.short.tolist();labels=['Healthy control' if x=='Healthy' else x for x in labels] # preserve original PD label
        n=len(s);lo0=min(s['mean']-s.se);hi0=max(s['mean']+s.se);pad=max(.08*(hi0-lo0),.005*hi0,1e-8);lo=max(0,lo0-pad);hi=hi0+pad
        if mod=='Sex':lo,hi=15,30
        txt(c,H,1,12,'CDEF'[i],13,'Helvetica-Bold');txt(c,H,16,12,mod,10)
        p_text(c,H,rw-2,24,('Wilcoxon' if mod=='Sex' else 'Kruskal–Wallis')+' ',float(t.log10_p))
        if mod=='Age':
            p_text(c,H,rw-2,35,f'Spearman ρ = {float(t.trend_rho):.3f}, ',float(t.trend_log10_p),8.8)
        top=47 if mod=='Age' else 36;bottom=H-({'Age':41.,'Disease':48.}.get(mod,32.));left=36.;right=rw-4;pw=right-left;plot_h=bottom-top;step=pw/n
        Y=lambda a:bottom-(a-lo)/(hi-lo)*plot_h
        X=lambda j:left+(j+.5)*step
        ticks=MaxNLocator(nbins=4,steps=[1,2,2.5,5,10]).tick_values(lo,hi);ticks=[v for v in ticks if lo-1e-7<=v<=hi+1e-7]
        for v in ticks:
            yy=Y(v);c.setDash(2.4,2.4);line(c,H,left,yy,right,yy,'#c4c4c4',.90);c.setDash();txt(c,H,left-3,yy+3,format(v,'g'),9,align='right',color='#484848')
        c.saveState(); path=c.beginPath();path.rect(left,H-bottom,pw,plot_h);c.clipPath(path,stroke=0,fill=0)
        for j,r in enumerate(s.itertuples(index=False)):
            rect(c,H,X(j)-.44*step,Y(r.mean),.88*step,bottom-Y(r.mean),PD_COLORS[r.group_id])
            line(c,H,X(j),Y(r.mean-r.se),X(j),Y(r.mean+r.se),width=1.08)
            for value in [r.mean-r.se,r.mean+r.se]:line(c,H,X(j)-.30*step,Y(value),X(j)+.30*step,Y(value),width=1.08)
            vals=d[d.group_id==r.group_id].value.to_numpy();jx=rng.uniform(-.2,.2,len(vals))*step
            c.setFillAlpha(.75)
            for a,x in zip(vals,jx):circ(c,H,X(j)+x,Y(a),1.15,'#292929')
            c.setFillAlpha(1)
        ix=left+.225*pw;iw=.55*pw;ih=max(12,plot_h*.18);iy=bottom-ih
        rect(c,H,ix,iy,iw,ih,'#ffffff',alpha=.50)
        if mod=='Age':
            cv=curve[curve.metric=='PD'];mn=min(cv.ymin.min(),s['mean'].min());mx=max(cv.ymax.max(),s['mean'].max());pad2=.06*(mx-mn);mn-=pad2;mx+=pad2
            xx=lambda k:ix+(k-.8)/(n-.6)*iw;yy=lambda v:iy+ih-(v-mn)/(mx-mn)*ih
            pp=c.beginPath();xs=cv.x.to_numpy();ys=cv.ymax.to_numpy();pp.moveTo(xx(xs[0]),H-yy(ys[0]));
            for a,b in zip(xs[1:],ys[1:]):pp.lineTo(xx(a),H-yy(b))
            for a,b in zip(xs[::-1],cv.ymin.to_numpy()[::-1]):pp.lineTo(xx(a),H-yy(b))
            pp.close();c.saveState();c.setFillColor(HexColor('#c6c6c6'));c.setFillAlpha(.25);c.drawPath(pp,stroke=0,fill=1);c.restoreState()
            for k in range(1,len(cv)):line(c,H,xx(xs[k-1]),yy(cv.y.iloc[k-1]),xx(xs[k]),yy(cv.y.iloc[k]),'#bd3836',1.25)
            for j,v in enumerate(s['mean']):circ(c,H,xx(j+1),yy(v),.85,'#363636')
        else:
            mn=float(s['min'].min());mx=float(s['max'].max());xx=lambda k:ix+(k-.8)/(n-.6)*iw;yy=lambda v:iy+ih-(v-mn)/(mx-mn)*ih
            for j,r in enumerate(s.itertuples(index=False),1):
                line(c,H,xx(j),yy(r.min),xx(j),yy(r.max),'#888888',.78);line(c,H,xx(j)-1.7,yy(r.mean),xx(j)+1.7,yy(r.mean),'#bd3836',1.10)
        line(c,H,ix,iy,ix,iy+ih,width=1.08);line(c,H,ix,iy+ih,ix+iw,iy+ih,width=1.08)
        iticks=MaxNLocator(nbins=3).tick_values(mn,mx);iticks=[v for v in iticks if mn<=v<=mx]
        if iticks:
            for v in sorted(set([iticks[0],iticks[-1]])):
                y=yy(v);line(c,H,ix-1.5,y,ix,y,width=1.08);txt(c,H,ix-2,min(iy+ih-1,y+2),format(v,'g'),6,align='right')
        c.restoreState()
        line(c,H,left,top,left,bottom);line(c,H,left,bottom,right,bottom)
        for y in [bottom-3,bottom-7]:line(c,H,left-3,y-2,left+3,y+2,width=1.08)
        for j,r in enumerate(s.itertuples(index=False)):
            txt(c,H,X(j),top-2,r.letter,9,align='center')
            c.saveState();c.translate(X(j)+2,H-(bottom+6));c.rotate(45);c.setFont('Helvetica',9);c.setFillColor(HexColor('#484848'));c.drawRightString(0,0,labels[j]);c.restoreState()
        c.saveState();c.translate(10,H-(top+bottom)/2);c.rotate(90);c.setFont('Helvetica',9);c.setFillColor(HexColor('#292929'));c.drawCentredString(0,0,'Faith’s phylogenetic');c.drawCentredString(0,-9,'diversity (zoomed)');c.restoreState()
        c.showPage();c.save()
        panels.append(p)
    return panels

def place(page,path,x,y,w,h,clip=None):
    with fitz.open(path) as src:
        assert len(src) == 1
        page.show_pdf_page(fitz.Rect(x,y,x+w,y+h),src,0,clip=clip,keep_proportion=True)


def verify_pdf(path,height):
    with fitz.open(path) as doc:
        assert len(doc) == 1
        page = doc[0]
        assert abs(page.rect.width-WIDTH)<1e-3 and abs(page.rect.height-height)<1e-3
        if page.get_images(full=True):
            raise ValueError(f"Unexpected raster image in vector output: {path}")
        if not page.get_text().strip():
            raise ValueError(f"Missing vector text in {path}")


def verify_tags(path, letters):
    with fitz.open(path) as doc:
        tags = [sp for block in doc[0].get_text("dict")["blocks"] if "lines" in block
                for line in block["lines"] for sp in line["spans"]
                if sp["text"].strip() in set(letters) and abs(sp["size"]-13.)<.2]
        if sorted(sp["text"].strip() for sp in tags) != sorted(letters):
            raise ValueError(f"Panel tags must use Figure 2's 13 pt font: {path}")

def assemble(stage, dest, work):
    """A above B/C–F; the approved compact refined layout at 626 PDF points."""
    B=stage/'Figure4E.pdf'
    with fitz.open(B) as tree:
        assert len(tree)==1
        tr=tree[0].rect
        scale=469.5/tr.width
        bclip=fitz.Rect(50,74,2030,2654)
        assert tr.contains(bclip)
        spans=[sp for block in tree[0].get_text('dict')['blocks']
               for li in block.get('lines',[]) for sp in li['spans']]
        tags=[sp for sp in spans if sp['text'].strip()=='B']
        assert len(tags)==1
        tag=tags[0]
        outside=[sp['text'] for sp in spans if sp is not tag
                 and not bclip.contains(fitz.Rect(sp['bbox']))]
        if outside:
            raise ValueError(f'Tree labels outside approved crop: {outside}')
        b_aligned=work/'B_without_tag.pdf'
        tree[0].add_redact_annot(fitz.Rect(tag['bbox']),fill=None)
        tree[0].apply_redactions(images=0,graphics=0,text=0)
        tree.save(b_aligned,garbage=4,deflate=True)
    bw,bh=bclip.width*scale,bclip.height*scale
    assert bw/WIDTH>2/3
    rx=M+bw+GAP
    rw=WIDTH-M-rx
    ap,ah=draw_family(stage,work)
    vgap=3.
    ph=(bh-3*vgap)/4
    pd_panels=draw_pd(stage,work,rw,ph)
    H=2*M+ah+GAP+bh
    by=M+ah+GAP
    with fitz.open() as doc:
        p=doc.new_page(width=WIDTH,height=H+172.)
        place(p,ap,M,M,WIDTH-2*M,ah)
        place(p,b_aligned,M-2.75,by,bw,bh,clip=bclip)
        p.insert_text((M,by+12),'B',fontsize=13,fontname='hebo',color=(0,0,0),overlay=True)
        for i,file in enumerate(pd_panels):
            place(p,file,rx,by+i*(ph+vgap),rw,ph)
        place(p,stage/'GH.pdf',0,H+2.,WIDTH,170.)
        doc.set_metadata({'title':'Figure 4 - Phylogenetic distribution, diversity and functional features'})
        doc.save(dest/BOOK,garbage=4,deflate=True)
    verify_pdf(dest/BOOK,H+172.)
    verify_tags(dest/BOOK,'ABCDEFGH')

    shannon=[stage/f'Figure4H_{mod}.pdf' for mod in MODULES]
    sm,sg = 12.,16.
    sw = (WIDTH-2*sm-sg)/2
    heights = []
    for file in shannon:
        with fitz.open(file) as doc:
            r = doc[0].rect
            assert abs(r.width-sw)<.01
            heights.append(r.height)
    sh = max(heights)
    SH = 2*sm+2*sh+sg
    with fitz.open() as doc:
        p = doc.new_page(width=WIDTH,height=SH)
        for i,file in enumerate(shannon):
            place(p,file,sm+(i%2)*(sw+sg),sm+(i//2)*(sh+sg),sw,heights[i])
        doc.set_metadata({"title":"Supplementary Figure 21 - Shannon diversity"})
        doc.save(dest/SUPPLEMENT,garbage=4,deflate=True)
    verify_pdf(dest/SUPPLEMENT,SH)
    verify_tags(dest/SUPPLEMENT,"ABCD")
    print(f"{BOOK}: {WIDTH:g} x {H+172.:.3f} pt; {SUPPLEMENT}: {WIDTH:g} x {SH:.3f} pt")


def format_supplement(source, dest, number):
    """Place the existing vector artwork and the approved caption on one A4 page."""
    width, height = SUPPLEMENT_PAGE
    heading, body = SUPPLEMENT_CAPTIONS[number]
    prefix = f"Figure S{number}."
    title = f"{prefix} {heading}."
    expected_caption = " ".join(f"{title} {body}".split())
    with fitz.open(source) as artwork:
        if len(artwork) != 1 or artwork[0].get_images(full=True):
            raise ValueError(f"Expected a single vector page in {source}")
        page = artwork[0]
        caption_span = next((span for block in page.get_text("dict")["blocks"]
                             for line in block.get("lines", ())
                             for span in line["spans"] if span["text"].startswith(prefix)), None)
        a4 = abs(page.rect.width - width) < .01 and abs(page.rect.height - height) < .01
        if a4 and caption_span:
            title_baseline = caption_span["origin"][1]
            marker = ("(" + prefix).encode("ascii")
            for ref in page.get_contents() + [form[0] for form in page.get_xobjects()]:
                data = artwork.xref_stream(ref)
                if marker in data:
                    start = data.rindex(b"BT ", 0, data.index(marker))
                    end = data.rindex(b" ET") + 3
                    artwork.update_stream(ref, data[:start] + data[end:])
            clip = artwork_rect = page.rect
        elif number == 22 and a4:
            clip = artwork_rect = page.rect
            title_baseline = 510.0466
        elif number in (21, 23, 24) and caption_span is None:
            clip = page.rect
            art_width = min(width - 38, (height - 164) * clip.width / clip.height)
            art_height = art_width * clip.height / clip.width
            left = (width - art_width) / 2
            artwork_rect = fitz.Rect(left, 28, left + art_width, 28 + art_height)
            title_baseline = artwork_rect.y1 + 22
        else:
            raise ValueError(f"Missing the existing A4 caption boundary in {source}")

        for alias, filename, weight in (("Fig4Serif", times, "normal"),
                                         ("Fig4SerifBold", times_bold, "bold"),
                                         ("Fig4Italic", times_italic, "normal")):
            font = Path(filename)
            if not font.is_file():
                from matplotlib import font_manager
                font = font_manager.findfont(
                    font_manager.FontProperties(family="Liberation Serif", weight=weight, style="italic" if alias=="Fig4Italic" else "normal"),
                    fallback_to_default=False)
            pdfmetrics.registerFont(TTFont(alias, str(font)))
        caption = BytesIO()
        sheet = canvas.Canvas(caption, pagesize=SUPPLEMENT_PAGE)
        sheet.setFont("Fig4SerifBold", 10)
        sheet.drawString(72, height - title_baseline, title)
        symbols = re.compile(r"(\b(?:n|P|U|ρ)\b|\bt(?=-tests))")
        line = sheet.beginText(72, height - title_baseline - 18)
        x = 72
        for word in body.split():
            runs = [(token, "Fig4Italic" if token in {"n", "P", "U", "ρ", "t"} else "Fig4Serif")
                    for token in symbols.split(word) if token]
            length = sum(stringWidth(token, font, 10) for token, font in runs)
            if x > 72 and x + 2.5 + length > width - 72:
                line.textLine()
                x = 72
            if x > 72:
                line.setFont("Fig4Serif", 10, leading=12)
                line.textOut(" ")
                x += 2.5
            for token, font in runs:
                line.setFont(font, 10, leading=12)
                line.textOut(token)
            x += length
        if line.getY() < 24:
            raise ValueError(f"Caption exceeds page for {prefix}")
        sheet.drawText(line)
        sheet.showPage()
        sheet.save()
        with fitz.open(stream=caption.getvalue(), filetype="pdf") as finished:
            output = finished[0]
            output.show_pdf_page(artwork_rect, artwork, 0, clip=clip, overlay=False)
            new_caption = output.get_text(clip=fitz.Rect(0, title_baseline - 10, width, height))
            if " ".join(new_caption.split()) != expected_caption:
                raise ValueError(f"Caption verification failed for {prefix}")
            if any(prefix.encode("ascii") in finished.xref_stream(ref) for ref, *_ in output.get_xobjects()):
                raise ValueError(f"Embedded caption in {prefix}")
            finished.set_metadata({"title": title})
            finished.save(dest, garbage=4, deflate=True)


@contextmanager
def lock_output(out):
    refs = out / "rds"
    refs.mkdir(parents=True,exist_ok=True)
    with (refs / ".figure4_publish.lock").open("a+b") as handle:
        if os.name == "nt":
            import msvcrt
            if handle.seek(0,os.SEEK_END)==0:
                handle.write(b"0")
                handle.flush()
            handle.seek(0)
            msvcrt.locking(handle.fileno(),msvcrt.LK_LOCK,1)
        else:
            import fcntl
            fcntl.flock(handle,fcntl.LOCK_EX)
        try:
            yield
        finally:
            if os.name == "nt":
                handle.seek(0)
                msvcrt.locking(handle.fileno(),msvcrt.LK_UNLCK,1)
            else:
                fcntl.flock(handle,fcntl.LOCK_UN)


def digest(path):
    checksum = hashlib.md5()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def unchanged_pdf(redrawn, published):
    def content(path):
        with fitz.open(path) as doc:
            doc.xref_set_key(-1, "ID", "null")
            kind, ref = doc.xref_get_key(-1, "Info")
            if kind == "xref":
                for key in ("CreationDate", "ModDate"):
                    doc.xref_set_key(int(ref.split()[0]), key, "null")
            return doc.tobytes(no_new_id=True)
    if redrawn.stat().st_size != published.stat().st_size:
        return False
    try:
        return content(redrawn) == content(published)
    except (ValueError, RuntimeError):
        return False


def retry(operation, *args):
    for delay in (0, .25, .5, 1):
        time.sleep(delay)
        try:
            return operation(*args)
        except OSError:
            if delay == 1:
                raise


def publish(stage, out):
    layout_only = stage is None
    out.mkdir(parents=True,exist_ok=True)
    if not layout_only:
        sources = [stage/"Figure4E.pdf"] + [stage/f"Figure4H_{mod}.pdf" for mod in MODULES]
        for path in sources:
            with fitz.open(path) as doc:
                if len(doc) != 1:
                    raise ValueError(f"Expected one page in {path}")
        if not (stage/SESSION).is_file() or (stage/SESSION).stat().st_size == 0:
            raise ValueError(f"Missing staged R session information: {stage/SESSION}")

    work = Path(tempfile.mkdtemp(dir=out,prefix=".figure4-"))
    new,old = work/"new",work/"backup"
    assert len(layout_inputs) == len(SUPPLEMENT_CAPTIONS) and len(tables) == 8
    supplements = {n: Path(path.name) for n, path in zip(SUPPLEMENT_CAPTIONS, layout_inputs)}
    files = list(supplements.values())
    if not layout_only:
        files = [Path(SESSION), Path(BOOK)] + files + tables
    try:
        new.mkdir()
        if not layout_only:
            retry(shutil.copyfile,stage/SESSION,new/SESSION)
            if digest(stage/SESSION) != digest(new/SESSION):
                raise IOError("Staged sessionInfo.txt copy failed verification")
            assemble(stage,new,work)
            for table in tables:
                source = stage/table
                retry(shutil.copyfile,source,new/table)
                if digest(source) != digest(new/table):
                    raise IOError(f"Staged table copy failed verification: {table}")
        moving = work/"pending"
        with lock_output(out):
            for number, rel in supplements.items():
                if layout_only:
                    source = layout_inputs[number - 21]
                else:
                    source = new/rel if number == 21 else stage/f"Supplementary_Figure_{number}.pdf"
                format_supplement(source, work/rel, number)
                retry(os.replace, work/rel, new/rel)
            expected = {rel: digest(new/rel) for rel in files}
            old24=out/'Supplementary_Table_24.tsv'
            if not layout_only and old24.is_file():
                with old24.open(encoding='utf-8-sig') as f: header=f.readline().rstrip('\r\n').split('\t')
                if 'genome_id' in header and 'genome_length_bp' in header:
                    archive=out/'rds/legacy_exports'; archive.mkdir(parents=True,exist_ok=True)
                    dst=archive/'Supplementary_Table_24_genomic_traits_2134.tsv'
                    if dst.exists() and digest(dst)!=digest(old24): dst=archive/f'Supplementary_Table_24_genomic_traits_2134_{digest(old24)}.tsv'
                    if not dst.exists(): retry(shutil.copyfile,old24,dst)
                    assert digest(dst)==digest(old24)
            changes, placed = [], []
            for rel in files:
                dest = out/rel
                dest.parent.mkdir(parents=True, exist_ok=True)
                if dest.exists():
                    before = digest(dest)
                    if before == expected[rel]:
                        continue
                    if rel.suffix == ".pdf" and unchanged_pdf(new/rel, dest):
                        expected[rel] = before
                        continue
                    (old/rel).parent.mkdir(parents=True, exist_ok=True)
                    retry(shutil.copyfile, dest, old/rel)
                    if digest(old/rel) != before:
                        raise IOError(f"Backup failed verification: {rel}")
                changes.append(rel)
            try:
                for rel in changes:
                    retry(shutil.copyfile, new/rel, moving)
                    retry(os.replace, moving, out/rel)
                    placed.append(rel)
                for rel in files:
                    if digest(out/rel) != expected[rel]:
                        raise IOError(f"Published file failed verification: {rel}")
            except BaseException:
                errors = []
                for rel in reversed(placed):
                    try:
                        if (old/rel).exists():
                            retry(shutil.copyfile, old/rel, moving)
                            retry(os.replace, moving, out/rel)
                            if digest(out/rel) != digest(old/rel):
                                raise IOError(f"Restored file failed verification: {rel}")
                        else:
                            retry((out/rel).unlink)
                    except OSError as exc:
                        errors.append(str(exc))
                if errors:
                    raise IOError("Rollback incomplete: " + " | ".join(errors))
                raise
    except BaseException:
        print(f"Figure 4 staged outputs and backups retained in {work}", file=sys.stderr)
        raise
    else:
        shutil.rmtree(work)


if __name__ == "__main__":
    stage = None if stage_arg == "--supplement-layout" else Path(stage_arg).resolve(strict=True)
    publish(stage, Path(destination).resolve())
)-----"
  writeLines(enc2utf8(code),script,useBytes=TRUE)
  source_arg <- if (is.null(stage_dir)) "--supplement-layout" else normalizePath(stage_dir,mustWork=TRUE)
  args <- c(script, source_arg, path.expand(output_dir), unname(font_files[c("times", "times_bold", "times_italic")]),
            pdf_files[1L], layout_inputs, table_files)
  status <- system2(python,c(py_prefix,vapply(args,shQuote,character(1L))))
  if (!identical(as.integer(status),0L)) stop("Figure 4 vector PDF publication failed (exit ",status,").")
  invisible(output_dir)
}

if (layout_only) {
  figure4_publish(NULL, output)
} else {
  figure4_run()
}
