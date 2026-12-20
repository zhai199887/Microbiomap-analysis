library(data.table)
library(Matrix)
library(ape)
library(grid)
library(digest)
library(countrycode)
library(openxlsx)

redraw_only <- identical(Sys.getenv("MICROBIOMAP_REDRAW"), "1")
root <- Sys.getenv("MICROBIOMAP_ROOT")
if (!nzchar(root)) {
  sources <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names=FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  files <- c(rev(sources), cli, "Figure7.R", "visualization/fig7/Figure7.R")
  scripts <- files[basename(files) == "Figure7.R" & file.exists(files)]
  if (!length(scripts)) stop("Run Figure7.R from the project directory.")
  root <- dirname(dirname(dirname(normalizePath(scripts[1], winslash="/"))))
}
root <- file.path(root,"visualization")
output <- file.path(root, "fig7")
cache <- file.path(output, "rds")
output <- Sys.getenv("FIGURE7_OUTPUT", output)
input <- c(viral="fig1/rds/viral_profiles.rds",
           region="fig2/rds/specimen_regions.rds",
           clinical="fig4/rds/specimen_and_group_data.rds",
           phylo="fig4/rds/phylogenetic_structure_s22.rds",
           meta="fig4/rds/inputs/samples.csv",
           age="fig5/rds/specimen_ages.rds",
           samples="fig6/rds/inputs/composition_inputs.rds",
           paired="fig6/rds/inputs/paired_profiles.rds",
           reference="fig6/rds/inputs/composition_reference.rds",
           bacteria="fig6/rds/inputs/gtdb_species.rds",
           tree="fig6/rds/inputs/viral_tree.rds",
           people="fig6/rds/inputs/participant_index.rds")
input <- setNames(file.path(root,input), names(input))
catalog <- file.path(dirname(root),"inputs/cohort/catalog_sample_metadata_wide.parquet")
bmi_file <- file.path(cache,"bmi.rds")
hdi_file <- file.path(cache,"shdi_2022.rds")
population_file <- file.path(cache,"inputs","population_metadata.rds")
population_data <- readRDS(population_file)$data
site_data <- population_data[population_data$project!="PRJEB30834",]
rds <- c(cohort="cohort", ordination="ordination", phylogeny="phylogeny", models="models",
         coordinates="coordinates", geo="geographic_ordination", ena="ena_locations",
         imputed="location_sources", sensitivity="coordinate_sensitivity",
         suppdist="supplement_distances",supp="supplementary_results",
         associations="diversity_associations",variance="variance_partitioning",table46="diversity_tables",
         populations="population_tests")
rds <- setNames(file.path(cache,paste0(rds,".rds")),names(rds))
table_file <- "Supplementary_Table_40.xlsx"
figures <- file.path(output,c("Figure7.pdf","Supplementary_Figure_34.pdf"))
fonts <- file.path(Sys.getenv("WINDIR"),"Fonts")
session_file <- file.path(output,"sessionInfo.txt")
python <- Sys.getenv("MICROBIOMAP_PYTHON", unname(Sys.which("python")))
dir.create(cache, recursive=TRUE, showWarnings=FALSE)
stopifnot(all(file.exists(input)))
fetch <- function(k) {
  x <- readRDS(input[[k]])
  if ("value" %in% names(x)) x$value else x
}
regions <- c("ANZ","CSA","ESEA","LAC","NAWA","SSA","ENA")
seed <- 20261215L
perms <- 999L
min_d_samples <- 30L
k <- 10L
setDTthreads(8)
run_py <- function(code,args,render=FALSE) {
  if (redraw_only && !render) stop("A Figure 7 source cache is unavailable. Restore the saved release data.")
  stopifnot(nzchar(python))
  result <- system2(python,c("-B","-X","utf8","-",shQuote(args)),input=code,stdout=TRUE,stderr=TRUE)
  if (!is.null(attr(result,"status"))) stop(paste(result,collapse="\n"))
  result
}
cached <- function(id, deps, fn) {
  deps <- lapply(deps,function(z) if (is.language(z)) removeSource(z) else z)
  key <- digest(list(deps,body(removeSource(fn))),algo="sha256")
  if (file.exists(rds[[id]])) {
    obj <- readRDS(rds[[id]])
    if (identical(key,obj$key) && identical(digest(obj$value,algo="sha256"),obj$checksum)) return(obj$value)
  }
  if (redraw_only) stop("Missing or incompatible saved result: ", rds[[id]], ". Check the data release and software versions.")
  ans <- fn()
  saveRDS(list(key=key,value=ans,checksum=digest(ans,algo="sha256")),rds[[id]],compress=FALSE)
  ans
}
read_bmi <- function() {
  sig <- if (file.exists(catalog)) unname(tools::md5sum(catalog)) else NULL
  if (file.exists(bmi_file)) {
    rec <- readRDS(bmi_file)
    if ((is.null(sig)||identical(rec$source,sig))&&identical(rec$hash,digest(rec$data))) return(rec$data)
  }
  stopifnot(!is.null(sig))
  src <- r"----(
import sys
import pyarrow.parquet as pq
x=pq.read_table(sys.argv[1],columns=['sample_key','release_retired','bmi']).to_pandas()
x=x.loc[x.release_retired.isna(),['sample_key','bmi']].dropna()
assert not x.sample_key.duplicated().any()
x.to_csv(sys.stdout,sep='\t',index=False,lineterminator='\n')
)----"
  m <- fread(text=paste(run_py(src,catalog),collapse="\n"),sep="\t")
  m <- m[sample_key %chin% fread(input[["meta"]],select="sample_key")$sample_key]
  saveRDS(list(data=m,source=sig,hash=digest(m)),bmi_file)
  m
}
bmi <- read_bmi()
source(file.path(dirname(root), "pipeline/runtime/model_inputs.R"), local = TRUE)
fingerprint <- model_input_keys(c(input,bmi_file))
# Keep the path labels used when the archived results were produced.
names(fingerprint) <- sub(paste0(root, "/"), "D:/Virus/visualization/", names(fingerprint), fixed=TRUE)
cohort <- function() {
  meta <- fread(input[["meta"]],select=c("sample_key","age_at_collection_days","country","study_accession"))
  g <- fetch("clinical")
  p <- as.data.table(fetch("phylo")$specimens)
  fg <- fetch("samples")$samples
  r <- fetch("region")
  ag <- fetch("age")$data
  x <- copy(fg[!is.na(region),.(sample_key,country,region)])
  id <- fetch("people")
  stopifnot(!anyDuplicated(x$sample_key),!any(x$country=="FJ"),
            identical(digest(x$sample_key,algo="sha256"),id$key))
  j <- match(x$sample_key,p$sample_key)
  u <- match(x$sample_key,meta$sample_key)
  stopifnot(!anyNA(c(j,u)),all(meta$country[u]==x$country),
            all(as.character(r$region[match(x$sample_key,r$sample)])==p$Geography[j]),
            all(g$groups$short[match(p$Geography[j],g$groups$group_id)]==x$region))
  x[, ':='(idx=.I,age=meta$age_at_collection_days[u]/365.25,
           sex=as.character(p$Sex[j]),bmi=bmi$bmi[match(sample_key,bmi$sample_key)],
           diagnosis=g$groups$short[match(p$Disease[j],g$groups$group_id)],
           age_group=as.character(ag$age[match(sample_key,ag$sample)]),
           PD=p$PD[j],MPD=p$MPD[j],Shannon=p$Shannon[j],richness=p$richness[j],
           project=meta$study_accession[u])]
  stopifnot(identical(id$index$i,seq_len(nrow(x))))
  x[, ':='(person=id$index$subject,days=id$index$days)]
  flow <- function(what) data.table(stage=what,n=nrow(x),countries=uniqueN(x$country),regions=uniqueN(x$region))
  f1 <- flow("Figure 6 paired samples in seven regions")
  x <- x[is.finite(age)&!is.na(sex)&is.finite(bmi)&!is.na(country)]
  f2 <- flow("Age, sex, BMI and country available")
  x <- x[richness>=2 & is.finite(PD) & is.finite(Shannon)]
  f3 <- flow("Figure 4 phylogenetic diversity and richness >= 2")
  x <- x[!is.na(diagnosis)]
  f4 <- flow("Figure 4 clinical groups")
  x <- x[age>=18]
  f5 <- flow("Adults")
  setorder(x,project,person,days,idx,na.last=TRUE)
  x <- x[is.na(person) | !duplicated(x,by=c("project","person"))]
  setorder(x,idx)
  f6 <- flow("One sample per identified participant within project, unlinked samples retained")
  x[,linked:=!is.na(person)]
  x[,c("person","days"):=NULL]
  stopifnot(setequal(unique(x$region),regions),all(x$bmi>0),all(x$sex%in%c("male","female")))
  pr <- fetch("paired")
  V <- fetch("viral")
  ref <- fetch("reference")$copies
  ids <- x$sample_key
  stopifnot(identical(rownames(pr$Bacteria)[x$idx],ids),identical(rownames(pr$Viruses)[x$idx],ids))
  v <- V[ids,,drop=FALSE]
  b <- pr$Bacteria[x$idx,,drop=FALSE]
  tr <- read.tree(text=fetch("tree")$newick)
  bt <- fetch("bacteria")
  tb <- read.tree(text=bt$newick)
  tb$tip.label <- bt$mapping$species[match(tb$tip.label,bt$mapping$tip)]
  pa <- 1*(v[,paste0("UHGV:",tr$tip.label),drop=FALSE]>0)
  colnames(pa) <- tr$tip.label
  stopifnot(all(rowSums(pa)==x$richness),setequal(colnames(b),tb$tip.label))
  vk <- pr$Viruses[x$idx,rownames(ref$Viruses),drop=FALSE] %*% ref$Viruses
  bk <- b[,rownames(ref$Bacteria),drop=FALSE] %*% ref$Bacteria
  stopifnot(all(rowSums(vk)>0),all(rowSums(bk)>0),identical(rownames(vk),ids))
  x[,KO_richness:=as.numeric(rowSums(vk>0))]
  list(data=x,flow=rbindlist(list(f1,f2,f3,f4,f5,f6)),tree=tr,bacterial_tree=tb,
       v=v,pa=pa,bpa=1*(b[,tb$tip.label]>0),vk=vk,bk=bk)
}
a <- cached("cohort",list(fingerprint,regions),cohort)

ses_mpd <- function(pa, tr) {
  stopifnot(inherits(pa, "dgCMatrix"), identical(colnames(pa), tr$tip.label),
            !anyDuplicated(tr$tip.label), all(is.finite(tr$edge.length)),
            all(pa@x %in% 0:1), nrow(pa) > 1L, ncol(pa) > 1L)
  x <- Matrix::t(Matrix::drop0(pa))
  d <- ape::cophenetic.phylo(tr)
  Rcpp::cppFunction('
  Rcpp::NumericMatrix swap_mpd(Rcpp::IntegerVector p, Rcpp::IntegerVector j,
                               Rcpp::NumericMatrix d, int runs) {
    const int n = p.size()-1, m = j.size(), nt = d.nrow();
    std::vector<int> owner(m), id(m), rows(n);
    std::vector<unsigned char> changed(n);
    for (int i=0; i<n; ++i) {
      rows[i] = i;
      std::fill(owner.begin()+p[i],owner.begin()+p[i+1],i);
    }
    std::sort(rows.begin(),rows.end(),[&](int a,int b) {
      return p[a+1]-p[a] < p[b+1]-p[b];
    });
    bool possible = false;
    for (int k=1; k<n && !possible; ++k) {
      int a=rows[k-1], b=rows[k];
      possible = !std::includes(j.begin()+p[b],j.begin()+p[b+1],
                                j.begin()+p[a],j.begin()+p[a+1]);
    }
    if (!possible) Rcpp::stop("No independent swaps are possible");
    auto replace = [&](int u, int i, int b) {
      while (u>p[i] && id[u-1]>b) { id[u]=id[u-1]; --u; }
      while (u+1<p[i+1] && id[u+1]<b) { id[u]=id[u+1]; ++u; }
      id[u]=b;
      changed[i]=1;
    };
    const double *D=d.begin();
    auto mpd = [&](int i) {
      const int start=p[i], end=p[i+1], k=end-start;
      if (k<2) return NA_REAL;
      long double total=0;
      for (int a=start; a<end-1; ++a) {
        const double *col=D+size_t(id[a])*nt;
        for (int b=a+1; b<end; ++b) total += col[id[b]];
      }
      return double(total/(0.5L*k*(k-1)));
    };
    Rcpp::NumericMatrix out(n,runs+1);
    for (int r=0; r<=runs; ++r) {
      Rcpp::checkUserInterrupt();
      std::copy(j.begin(),j.end(),id.begin());
      std::fill(changed.begin(),changed.end(),0);
      for (int s=0; r>0 && s<1000; ) {
        int u=R_unif_index(m), v=R_unif_index(m);
        int i=owner[u], h=owner[v], a=id[u], b=id[v];
        if (i==h || a==b) continue;
        if (std::binary_search(id.begin()+p[i],id.begin()+p[i+1],b) ||
            std::binary_search(id.begin()+p[h],id.begin()+p[h+1],a)) continue;
        replace(u,i,b);
        replace(v,h,a);
        ++s;
      }
      for (int i=0; i<n; ++i) out(i,r) = (r==0 || changed[i]) ? mpd(i) : out(i,0);
    }
    return out;
  }', env=environment())
  seeds <- sample.int(1e8, 20L)
  null <- matrix(NA_real_, nrow(pa), 999L)
  for (k in seq_along(seeds)) {
    start <- 50L*(k-1L)+1L
    ix <- start:min(start+49L, 999L)
    set.seed(seeds[k])
    z <- swap_mpd(x@p, x@i, d, length(ix))
    if (k == 1L) observed <- z[, 1L]
    null[, ix] <- z[, -1L, drop=FALSE]
  }
  null_mean <- rowMeans(null)
  null_sd <- apply(null, 1L, sd)
  data.frame(observed, null_mean, null_sd, SES_MPD=(observed-null_mean)/null_sd,
             row.names=rownames(pa))
}

structure7 <- function() {
  set.seed(seed)
  p <- ses_mpd(a$pa, a$tree)
  stopifnot(max(abs(p$observed-a$data$MPD))<1e-8,all(p$null_sd>0), all(is.finite(p$SES_MPD)))
  p
}
phy <- cached("phylogeny",list(fingerprint, seed, body(ses_mpd)),structure7)

ordination <- function() {
  wd <- tempdir()
  binary <- function(x,path) {
    x <- as(drop0(x),"dgCMatrix")
    f <- file(path,"wb")
    on.exit(close(f))
    writeBin(as.integer(c(dim(x), length(x@x))),f)
    writeBin(x@p,f)
    writeBin(x@i,f)
    writeBin(x@x,f)
  }
  for (i in c("pa","bpa","v","vk","bk")) binary(a[[i]],file.path(wd,i))
  edge <- function(tree,file) write.table(cbind(tree$edge,tree$edge.length),file.path(wd,file),
                                         row.names=FALSE,col.names=FALSE,quote=FALSE)
  edge(a$tree,"v.tree")
  edge(a$bacterial_tree,"b.tree")
  code <- r"-----(
from pathlib import Path
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.spatial.distance import cdist
from threadpoolctl import threadpool_limits
import sys,os
threadpool_limits(limits=10)
os.environ['CUPY_CACHE_IN_MEMORY']='1'
os.environ['CUPY_TF32']='0'
try:
    import cupy as cp
    if os.environ.get("FIGURE7_CPU")=="1" or not cp.cuda.runtime.getDeviceCount(): cp=None
except Exception: cp=None

def product(a,b):
    if cp is None: return a@b
    return cp.asnumpy(cp.asarray(a)@cp.asarray(b))

def unifrac(pa,edge):
    m=pa.shape[1]
    parent={int(c): (int(p),i) for i,(p,c,w) in enumerate(edge)}
    x=[];y=[]
    for j in range(m):
        v=j+1
        while v in parent:
            v,h=parent[v]
            x.append(j); y.append(h)
    path=sp.csr_matrix((np.ones(len(x)),(x,y)),shape=(m,len(edge)))
    desc=(pa@path).toarray()>0
    w=edge[:,2]
    active=desc.any(axis=0)&(w>0)
    desc=desc[:,active].astype(float)
    w=w[active]
    lengths=desc@w
    shared=product(desc*w,desc.T)
    both=lengths[None,:]+lengths[:,None]
    dist=(both-2*shared)/(both-shared)
    np.fill_diagonal(dist,0)
    assert np.isfinite(dist).all() and dist.min()>-1e-9 and dist.max()<1+1e-9
    dist=np.clip((dist+dist.T)*.5,0,1)
    for u,v in [(0,1),(2,3),(7,9),(0,len(desc)-1)]:
        a,b=desc[u]>0,desc[v]>0
        assert abs(w[a^b].sum()/w[a|b].sum()-dist[u,v])<1e-10
    return dist

def can_cpu(a):
    pres=(a>0).astype(float)
    n=pres.sum(axis=1)
    cnt=n[:,None]+n[None,:]-pres@pres.T
    return cdist(a,a,'canberra')*(a.shape[1]/cnt)

def can_gpu(a):
    ker = cp.RawKernel(r'''
    extern "C" __global__ void can(const double *x, double *d, int n, int p, int first) {
      const int i = first+blockIdx.y, j = blockIdx.x*8+threadIdx.x/32, lane=threadIdx.x%32;
      if (i>=n || j>i) return;
      double s=0; int m=0;
      for(int k=lane; k<p; k+=32){
        double a=x[i*p+k], b=x[j*p+k], t=a+b;
        if(t>0){ s+=fabs(a-b)/t; ++m; }
      }
      for(int step=16;step>0;step/=2){
        s+=__shfl_down_sync(0xffffffff,s,step);
        m+=__shfl_down_sync(0xffffffff,m,step);
      }
      if(lane==0)d[i*n+j]=d[j*n+i]=s*p/m;
    }''','can')
    n,p=a.shape
    x=cp.asarray(a,order='C')
    out=cp.empty((n,n),dtype=cp.float64)
    for i in range(0,n,64):
        ker(((n+7)//8,min(64,n-i)),(256,),(x,out,np.int32(n),np.int32(p),np.int32(i)))
    return cp.asnumpy(out)

def canberra(x):
    a=(sp.diags(1.e6/np.asarray(x.sum(axis=1)).ravel()) @ x).log1p()
    a=np.asarray(a.toarray() if sp.issparse(a) else a)
    if cp is None: return can_cpu(a)
    return can_gpu(a)

def gower(d):
    g=-.5*d**2
    m=g.mean(1)
    g-=m[None,:]
    g-=m[:,None]
    g+=m.mean()
    return g

def axes(g,k):
    n=len(g)
    vals,vec=la.eigh(g,subset_by_index=(n-k,n-1),driver='evr',check_finite=False)
    vals=vals[::-1]
    vec=vec[:,::-1]
    assert vals.min()>0 and np.max(abs(g@vec-vec*vals))<1.e-8*max(1.,vals[0])
    sign=np.sign(vec[np.argmax(abs(vec),axis=0),np.arange(k)])
    return vec*(sign*np.sqrt(vals)),vals

def read_matrix(name):
    with open(wd/name,'rb') as f:
        nr,nc,m=np.fromfile(f,'<i4',3)
        indptr=np.fromfile(f,'<i4',nc+1)
        rows=np.fromfile(f,'<i4',m)
        vals=np.fromfile(f,'<f8',m)
    return sp.csc_matrix((vals,rows,indptr),shape=(nr,nc)).tocsr()

def pilot():
    global cp
    x=np.random.default_rng(7).random((192,256))
    x[x<.72]=0
    if cp is None:return
    try:
        b=product(x,x.T)
        c=can_gpu(x)
    except (ImportError,RuntimeError,OSError):
        cp=None
        return
    assert np.allclose(b,x@x.T,rtol=1e-12,atol=1e-12)
    cpu=can_cpu(x)
    assert np.allclose(c,cpu,rtol=1e-12,atol=1e-11)
    assert np.array_equal(np.argsort(c,axis=1),np.argsort(cpu,axis=1))

def cailliez(d):
    g=gower(d)
    m=d.mean(1)
    h=-d+m[:,None]+m[None,:]-m.mean()
    c=0.
    for j in range(18):
        k=g+c*h
        k.flat[::len(k)+1]+=c*c/2
        k-=(c*c/2)/len(k)
        e,y=la.eigh(k+1.,subset_by_index=(0,0),driver="evr",check_finite=False)
        if abs(e[0])<5.e-11 or (c==0 and e[0]>=0): return k,c
        slope=(y[:,0]@h@y[:,0])+c
        c+=np.sqrt(-2*e[0]) if j==0 else -e[0]/slope
    raise ValueError("Cailliez correction did not converge")

def main():
    pilot()
    unif=unifrac(read_matrix("pa"),np.loadtxt(wd/"v.tree"))
    unif.tofile(wd/"distance")
    v=gower(unif)
    values,vec=la.eigh(v,driver='evd',check_finite=False)
    w=values[::-1][:5]
    z=vec[:,::-1][:,:5]
    z=z*(np.sign(z[np.argmax(abs(z),axis=0),np.arange(5)])*np.sqrt(w))
    np.savetxt(wd/"pct",w/values[values>0].sum()*100.)
    del vec,values,v
    if cp is not None:cp.get_default_memory_pool().free_all_blocks()
    b=unifrac(read_matrix("bpa"),np.loadtxt(wd/"b.tree"))
    bc,c=cailliez(b)
    np.savetxt(wd/"constant",[c])
    x,_=axes(bc,10)
    del b,bc
    v=read_matrix("v").toarray()
    v[v==0]=1.e-6
    np.log(v,out=v)
    v-=v.mean(axis=1,keepdims=True)
    v-=v.mean(axis=0,keepdims=True)
    va,_=axes(product(v,v.T),5)
    del v
    if cp is not None:cp.get_default_memory_pool().free_all_blocks()
    vk=canberra(read_matrix("vk"))
    vs,_=axes(gower(vk),5)
    bk=canberra(read_matrix("bk"))
    bf,_=axes(gower(bk),10)
    np.savetxt(wd/"can.test",np.column_stack([vk[:12,:12],bk[:12,:12]]))
    np.savetxt(wd/"axes",np.column_stack([z,va,vs,x,bf]))

wd=Path(sys.argv[1])
main()
)-----"
  run_py(code,wd)
  n <- nrow(a$data)
  U <- matrix(readBin(file.path(wd,"distance"),"double",n=n*n),n,n)
  expect <- function(x) {
    y <- as.matrix(x[1:12,])
    as.matrix(dist(log1p(y/rowSums(y)*1e6),method="canberra"))
  }
  chk <- as.matrix(read.table(file.path(wd,"can.test")))
  stopifnot(max(abs(chk-cbind(expect(a$vk),expect(a$bk))))<1e-7)
  coords <- as.matrix(read.table(file.path(wd,"axes")))
  colnames(coords) <- c(paste0("U",1:5),paste0("A",1:5),paste0("K",1:5),paste0("C",1:10),paste0("F",1:10))
  stopifnot(nrow(coords)==n,all(is.finite(coords)),max(abs(U-t(U)))<1e-11,
            all(diag(U)==0),min(U)>=0,max(U)<=1)
  list(coords=coords,pct=scan(file.path(wd,"pct"),quiet=TRUE),uf=as.dist(U),
       cailliez=scan(file.path(wd,"constant"),quiet=TRUE))
}
ord <- cached("ordination",list(fingerprint,body(cohort)),ordination)

get_hdi <- function() {
  sig <- digest(list(a$data$sample_key,a$data$country,if (file.exists(catalog)) unname(tools::md5sum(catalog)) else readRDS(hdi_file)$source,body(removeSource(get_hdi))))
  if (file.exists(hdi_file)) {
    obj <- readRDS(hdi_file)
    if(identical(sig,obj$key)&&identical(obj$checksum,digest(obj$value))) return(obj$value)
  }
  wd <- tempdir()
  fwrite(a$data[,.(sample_key,country)],file.path(wd,"keys.tsv"),sep="\t")
  src <- r"-----(
import requests,io,hashlib,sys
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path
wd=Path(sys.argv[2])
ids=pd.read_csv(wd/"keys.tsv",sep="\t",dtype=str,keep_default_na=False)
cols=['sample_key','release_retired','location_region','location_locality']
loc=pq.read_table(sys.argv[1],columns=cols).to_pandas()
loc=loc[loc.release_retired.isna()].drop(columns=['release_retired'])
x=ids.merge(loc,how='left',on='sample_key',validate="1:1").fillna('')
iso=dict(zip("AU CA CM CN CZ DE DK ES FR GB IE IL IN IS IT JP LU MG MX MY NL NZ PE PL RU SE SG TZ US".split(),
             "AUS CAN CMR CHN CZE DEU DNK ESP FRA GBR IRL ISR IND ISL ITA JPN LUX MDG MEX MYS NLD NZL PER POL RUS SWE SGP TZA USA".split()))
url='https://public.data.ru.nl/imr/gdl_shdi_dsc_770_v1/Subnational%20HDI%20Data%20v10.2.csv'
raw=requests.get(url,timeout=120).content
assert hashlib.sha256(raw).hexdigest()=='2013c5b766149873988684acabe72459e1c4525bfac80d17e10bb7bbb9a526d9'
db=pd.read_csv(io.BytesIO(raw),usecols=['year','gdlcode','region','shdi'])
db=db.loc[db.year==2022]
assert len(db)==1987 and db.gdlcode.is_unique
lookup={e.gdlcode:(e.region,e.shdi) for e in db.itertuples(index=False)}
names={(k[:3],v[0].casefold()):k for k,v in lookup.items() if 'r' in k}
region={'CM:Centre':'CMRr102','CM:Centre Region':'CMRr102','CN:Shanghai Shi':'CHNr109',
'CN:Chongqing Shi':'CHNr122','CN:Guangxi Zhuangzu Zizhiqu':'CHNr120','DE:Baden-Wuerttemberg':'DEUr101',
'DK:Capital Region':'DNKr101','ES:Catalonia':'ESPr112','FR:Ile-de-France':'FRAr101','IE:Cork':'IRLr108',
'IT:Lombardy':'ITAr104','IT:Piedmont':'ITAr101','JP:Chiba':'JPNr104','JP:Gunma':'JPNr103',
'JP:Tokyo':'JPNr104','JP:Yamanashi':'JPNr104','NL:North Holland':'NLDr108','PL:Greater Poland Voivodeship':'POLr109',
'RU:Moscow':'RUSr101','TZ:Kilimanjaro region':'TZAr203'}
city={'CA:Toronto':'CANr106','CN:Beijing':'CHNr101','CN:Chongqing':'CHNr122','CN:Hangzhou':'CHNr111',
'CN:Wuhan':'CHNr117','CZ:Brno':'CZEr106','IE:Cork':'IRLr108','IT:Bari':'ITAr108','IT:Bologna':'ITAr117',
'IT:Parma':'ITAr117','IT:Turin':'ITAr101','NZ:Palmerston North':'NZLr108','SE:Stockholm':'SWEr101',
'US:Ann Arbor':'USAr123','US:Boston':'USAr122','US:Houston':'USAr144'}
def match(c,r,t):
    if c=='HK':return 'CHNr132','Hong Kong'
    code=names.get((iso[c],r.casefold())) or region.get(c+':'+r)
    if code:return code,'Region'
    code=city.get(c+':'+t)
    if code:return code,'Locality'
    return iso[c]+'t','National'
for c,r,t in x[['country','location_region','location_locality']].itertuples(index=False,name=None):
    code,mode=match(c,r.strip(),t.strip())
    assert code[:3]==iso.get(c,'CHN')
    print(code,mode,lookup[code][1],sep='\t')
)-----"
  x <- fread(text=paste(run_py(src,c(catalog,wd)),collapse="\n"),sep="\t",header=FALSE,
             col.names=c("code","level","HDI"))
  stopifnot(nrow(x)==nrow(a$data),!anyNA(x),all(x$HDI>0 & x$HDI<1),!any(x$HDI==0.739))
  x[,industrialism:=ifelse(HDI>0.739,"Industrialized","Non-industrialized")]
  saveRDS(list(key=sig,value=x,checksum=digest(x),source=unname(tools::md5sum(catalog))),hdi_file)
  x
}
hd <- get_hdi()

coord <- function() {
  wd <- tempdir()
  fwrite(a$data[,.(sample_key,country)],file.path(wd,"keys.tsv"),sep="\t")
  src <- r"-----(
import pandas as pd, sys
import pyarrow.parquet as pq
from pathlib import Path
wd=Path(sys.argv[2])
ids=pd.read_csv(wd/"keys.tsv",sep="\t",dtype=str,keep_default_na=False)
cols=['sample_key','release_retired','latitude','longitude','latitude__confidence','longitude__confidence','latitude__route','longitude__route']
loc=pq.read_table(sys.argv[1],columns=cols).to_pandas()
loc=loc[loc.release_retired.isna()].drop(columns=['release_retired'])
x=ids.merge(loc,how='left',on='sample_key',validate='1:1')
x[cols[2:]].to_csv(sys.stdout,sep='\t',index=False,na_rep="NA",lineterminator='\n')
)-----"
  read <- fread(text=paste(run_py(src,c(catalog,wd)),collapse="\n"),sep="\t",na.strings="NA")
  stopifnot(nrow(read)==nrow(a$data))
  read
}

geo_hash <- if(file.exists(catalog)) unname(tools::md5sum(catalog)) else readRDS(bmi_file)$source
xy <- cached("coordinates",list(a$data$sample_key,geo_hash),coord)
keep <- with(xy,is.finite(latitude)&is.finite(longitude)&abs(latitude)<=90&
              abs(longitude)<=180 & (latitude!=0 | longitude!=0))
geographic_ordination <- function() {
  subset <- a
  subset$data <- a$data[which(keep)]
  for(i in c("v","pa","bpa","vk","bk")) subset[[i]] <- a[[i]][which(keep),,drop=FALSE]
  fit <- ordination
  environment(fit) <- list2env(list(a=subset),parent=environment(ordination))
  out <- fit()
  ref <- as.dist(as.matrix(ord$uf)[keep,keep])
  stopifnot(max(abs(ref-out$uf))<1e-9)
  out
}
geo <- cached("geo",list(fingerprint,keep,body(cohort),body(ordination)),geographic_ordination)

ena_locations <- function() {
  meta <- fread(input[["meta"]],select=c("sample_key","runs","study_accession"))
  m <- meta[match(a$data$sample_key,sample_key)]
  stopifnot(identical(m$sample_key,a$data$sample_key))
  wd <- tempdir()
  fwrite(m[which(is.na(xy$latitude)|is.na(xy$longitude)),.(i=match(sample_key,m$sample_key),
         runs,study_accession)],file.path(wd,"locations.tsv"),sep="\t")
  src <- r"-----(
import sys,re,requests,csv,io,concurrent.futures,time
from pathlib import Path
import pandas as pd
wd=Path(sys.argv[1])
x=pd.read_csv(wd/'locations.tsv',sep='\t')
def fetch(project):
    url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+project+'&result=read_run&fields=run_accession,location,country&format=tsv'
    for j in range(3):
        try:
            r=requests.get(url,timeout=45)
            r.raise_for_status()
            t=csv.DictReader(io.StringIO(r.content.decode('utf8')),delimiter='\t')
            if 'location' not in t.fieldnames: raise ValueError('ENA schema')
            return project,{row['run_accession']:(row['location'],row['country']) for row in t}
        except Exception:
            time.sleep(j+1)
    return project,{}
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    byproject=dict(pool.map(fetch,sorted(set(x.study_accession))))
def parse(s):
    m=re.fullmatch(r'\s*([-+]?[0-9.]+)\s*([NS]?)\s*[,; ]+\s*([-+]?[0-9.]+)\s*([EW]?)\s*',s.upper())
    if m is None:return
    a,b,c,d=m.groups()
    lat=float(a)*(-1 if b=='S' else 1)
    lon=float(c)*(-1 if d=='W' else 1)
    if abs(lat)<=90 and abs(lon)<=180 and (lat or lon):return lat,lon
print('i','hits','unique_xy','lat','lon','place',sep='\t')
for r in x.itertuples():
    records=byproject[r.study_accession]
    obs=[records[y.strip()] for y in r.runs.split(',') if y.strip() in records]
    points={pt for u,v in obs if (pt:=parse(u)) is not None}
    site={v.split(':',1)[-1].strip() for u,v in obs if ':' in v}
    a,b=next(iter(points)) if len(points)==1 else ('NA','NA')
    print(r.i,len(obs),len(points),a,b,next(iter(site)) if len(site)==1 else 'NA',sep='\t')
)-----"
  data <- fread(text=paste(run_py(src,wd),collapse="\n"),sep="\t",na.strings="NA",quote="")
  stopifnot(nrow(data)==sum(is.na(xy$latitude)|is.na(xy$longitude)),!anyDuplicated(data$i))
  data
}
ena <- cached("ena",list(fingerprint,xy),ena_locations)

complete_locations <- function() {
  loc <- copy(a$data[,.(project,country)])
  people <- merge(data.table(i=seq_len(nrow(loc)),loc),ena,by="i",all.x=TRUE,sort=FALSE)
  stopifnot(identical(people$i,seq_len(nrow(loc))),all(ena$hits>0))
  people[, ':='(latitude=xy$latitude,longitude=xy$longitude,source="Archive",reference="Microbiome Repo")]
  people[,conflict:=!keep & country=="CN" & !is.na(lat) & lat>54 & lon<14]
  people[!keep & unique_xy==1L & !conflict, ':='(latitude=lat,longitude=lon,source="ENA",reference=project)]
  people[,city:=place]
  people[project=="PRJEB21528" & country=="CN",city:="Guangzhou"]
  people[project=="PRJEB10878" & country=="CN",city:="Hong Kong"]
  people[project=="PRJNA1082632" & country=="CA",city:="Kelowna"]
  people[project=="PRJNA1023929" & country=="US",city:="Indianapolis"]
  people[project=="PRJEB6070" & country=="DE",city:="Heidelberg"]
  people[project=="PRJEB70916" & country=="FR",city:="Paris"]
  people[project=="PRJEB46398" & country=="IE",city:="Cork"]
  people[project=="PRJEB29373" & country=="CN" & is.na(place) & hd$code=="CHNr101",city:="Beijing"]
  people[city=="Torino",city:="Turin"]
  cities <- fread(text="city,id,y,x
CA:Kelowna,5990579,49.88307,-119.48568
CA:Toronto,6167865,43.65333,-79.38389
CN:Wuhan,1791247,30.58333,114.26667
CN:Guangzhou,1809858,23.11667,113.25
CN:Chongqing,1814906,29.56026,106.55771
CN:Beijing,1816670,39.9075,116.39723
DE:Heidelberg,2907911,49.40768,8.69079
FR:Paris,2988507,48.85341,2.3488
GB:Edinburgh,2650225,55.95206,-3.19648
IE:Cork,2965140,51.89797,-8.47061
IT:Turin,3165524,45.07049,7.68682
IT:Parma,3171457,44.79935,10.32618
IT:Bologna,3181928,44.49381,11.33875
IT:Bari,3182351,41.12066,16.86982
NZ:Palmerston North,2185018,-40.35636,175.61113
SE:Stockholm,2673730,59.32938,18.06871
SG:Singapore,1880252,1.28967,103.85007
US:Indianapolis,4259418,39.76838,-86.15804
US:Houston,4699066,29.76328,-95.36327
US:Boston,4930956,42.35843,-71.05977
US:Ann Arbor,4984247,42.27756,-83.74088
US:San Diego,5391811,32.71571,-117.16472
CN:Hong Kong,1819729,22.27832,114.17469")
  j <- match(tolower(paste(people$country,people$city,sep=":")),tolower(cities$city))
  ix <- which(is.na(people$latitude)&!is.na(j))
  people[ix,':='(latitude=cities$y[j[ix]],longitude=cities$x[j[ix]],source="City",
                 reference=paste0("GeoNames ",cities$id[j[ix]]))]
  areas <- fread(text="region,y,x
AU-SA,-29.9989795118,135.7926790394
AU-NSW,-32.0990569888,147.0156754146
AU-QLD,-22.4029519551,144.5082910109
AU-WA,-25.1783219470,122.2265000114
AU-VIC,-36.8356190266,144.2976235722
US-OK,35.5726415097,-97.5042100605
TZ-09,-3.7646845291,37.6413558465
FR-IDF,48.70703,2.49434")
  people[country=="AU",admin:=paste0("AU-",place)]
  people[country=="US" & project=="PRJNA299502",admin:="US-OK"]
  people[country=="TZ" & project=="PRJNA686265",admin:="TZ-09"]
  people[country=="FR" & project=="PRJEB6070",admin:="FR-IDF"]
  j <- match(people$admin,areas$region)
  ix <- which(is.na(people$latitude)&!is.na(j))
  people[ix,':='(latitude=areas$y[j[ix]],longitude=areas$x[j[ix]],source="Administrative centroid",reference=admin)]
  centroids <- fread(text="iso,y,x
US,39.52760418136378,-99.14432916630732
AU,-25.57507176851369,134.35232732782492
FR,46.62609719762674,2.4585500160508
CM,5.694547286614244,12.7458431032562
CA,57.72443840546885,-101.67369384127956
CN,36.6289776038481,103.88464108467298
DE,51.09044628450559,10.38055913689519
IS,64.99137842842087,-18.58434453087538
SG,1.3545733865798006,103.80603615220478
IT,43.522746008511405,12.161899939484467
MG,-19.38676476461761,46.69626151867307
PE,-9.171987634470666,-74.35779357654144
PL,52.12244029122092,19.40652732547571
SE,62.82797534702197,16.738031827032753
IL,31.35643364689781,34.966528357144185
IN,22.89776605014126,79.59759153553568")
  ix <- which(is.na(people$latitude))
  j <- match(people$country,centroids$iso)
  people[ix,':='(latitude=centroids$y[j[ix]],longitude=centroids$x[j[ix]],
                 source="Country centroid",reference=country)]
  stopifnot(all(abs(people$latitude)<=90),all(abs(people$longitude)<=180),
            all(people$latitude[keep]==xy$latitude[keep]),all(people$longitude[keep]==xy$longitude[keep]))
  people[,.(latitude,longitude,source,reference,conflict)]
}
places <- cached("imputed",list(xy,ena,hd,a$data$sample_key),complete_locations)

recovered <- fread(text="country,project,code,HDI
AU,PRJNA604850,AUSr105,0.967
CA,PRJNA1082632,CANr110,0.945
CM,PRJEB27005,CMRr109,0.624
CN,PRJEB21528,CHNr119,0.821
CN,PRJEB10878,CHNr132,0.95
CN,PRJEB29373,CHNr101,0.91
DE,PRJEB6070,DEUr101,0.968
FR,PRJEB6070,FRAr101,0.955
PE,PRJNA268964,PERr102,0.728
PL,PRJNA1125836,POLr102,0.954
US,PRJNA268964,USAr137,0.901
US,PRJNA322188,USAr144,0.912")
j <- match(paste(a$data$country,a$data$project),paste(recovered$country,recovered$project))
ix <- which(!keep & hd$level=="National" & !is.na(j) & places$source!="Country centroid")
hd <- copy(hd)
hd[ix,':='(code=recovered$code[j[ix]],level="Recovered",HDI=recovered$HDI[j[ix]])]
hd[,industrialism:=ifelse(HDI>0.739,"Industrialized","Non-industrialized")]

forward <- function(distance, predictors, permutations) {
  wd <- tempdir()
  n <- attr(distance,"Size")
  g <- -0.5*as.matrix(distance)^2
  g <- sweep(g,1,rowMeans(g))
  g <- sweep(g,2,colMeans(g))
  total <- sum(diag(g))
  x <- model.matrix(~.,predictors)
  group <- attr(x,"assign")[-1]
  x <- scale(x[,-1,drop=FALSE],scale=FALSE)
  qr0 <- qr(x)
  d <- qr0$rank
  stopifnot(n==nrow(x),d==ncol(x))
  Q <- qr.Q(qr0)
  R <- qr.R(qr0)
  nperm <- nrow(permutations)
  inv <- vapply(seq_len(nperm),function(i)order(permutations[i,])-1L,integer(n))
  writeBin(c(inv),file.path(wd,"perm.bin"))
  writeBin(c(g),file.path(wd,"g.bin"))
  writeBin(c(Q),file.path(wd,"q.bin"))
  code <- r"-----(
import os,sys
import numpy as np
from pathlib import Path
from threadpoolctl import threadpool_limits
threadpool_limits(limits=10)
os.environ['CUPY_CACHE_IN_MEMORY']='1'
os.environ['CUPY_TF32']='0'
wd=Path(sys.argv[1])
n,d,epochs=map(int,sys.argv[2:])
Q=np.fromfile(wd/'q.bin',dtype='<f8').reshape(d,n).T
G=np.fromfile(wd/'g.bin',dtype='<f8').reshape(n,n)
indices=np.fromfile(wd/'perm.bin',dtype='<i4').reshape(epochs,n)
xp=np
if os.environ.get('FIGURE7_CPU')!='1':
    try:
        import cupy as cp
        first=Q[indices[0]]
        check=first.T@(G@first)
        t=cp.asarray(first)
        gg=cp.asarray(G)
        trial=cp.asnumpy(t.T@(gg@t))
        if not np.allclose(check,trial,atol=1.e-10,rtol=1.e-10): raise AssertionError("dbRDA numerical check")
        xp=cp
    except (ImportError,RuntimeError,OSError):pass
if xp is np: gg=G
q=xp.asarray(Q)
count=32
with open(wd/'gram.bin','wb') as f:
    for step in range(0,epochs,count):
        z=q[xp.asarray(indices[step:step+count])]
        m=len(z)
        u=z.transpose(1,0,2).reshape(n,m*d)
        proj=(gg@u).reshape(n,m,d).transpose(1,0,2)
        block=z.transpose(0,2,1)@proj
        if xp is not np:block=xp.asnumpy(block)
        if step==0:
            for j in range(min(3,m)):
                h=Q[indices[j]]
                assert np.max(np.abs(block[j]-h.T@(G@h)))<1.e-9
        np.ascontiguousarray(block).tofile(f)
)-----"
  run_py(code,c(wd,n,d,nperm))
  grams <- readBin(file.path(wd,"gram.bin"),"double",n=d*d*nperm)
  stopifnot(length(grams)==d*d*nperm)
  gram <- cbind(c(crossprod(Q,g%*%Q)),matrix(grams,d*d))
  chosen <- integer()
  fit <- rep(0,nperm+1L)
  results <- list()
  trials <- list()
  for (step in seq_along(predictors)) {
    cand <- setdiff(seq_along(predictors),chosen)
    cur <- which(group %in% chosen)
    tests <- lapply(cand,function(i) {
      cols <- c(cur,which(group==i))
      z <- qr.Q(qr(R[,cols,drop=FALSE]))
      explained <- c(crossprod(c(tcrossprod(z)),gram))
      rss <- total-explained
      df <- length(cols)-length(cur)
      Fval <- (explained-fit)/df/(rss/(n-length(cols)-1))
      p <- (1+sum(Fval[-1]>=Fval[1]-sqrt(.Machine$double.eps)))/(1+nperm)
      list(values=explained,row=data.table(step,term=names(predictors)[i],df,
           F_stat=Fval[1],p,AIC=n*log(rss[1]*(n-1)/n)+2*(1+length(cols)),
           change=(explained[1]-fit[1])/total,r2=explained[1]/total))
    })
    tab <- rbindlist(lapply(tests,"[[","row"))
    j <- order(tab$p,tab$AIC)[1]
    tab[,selected:=seq_len(.N)==j & p<0.05]
    trials[[step]] <- tab
    if (!tab$selected[j]) break
    results[[step]] <- tab[j]
    fit <- tests[[j]]$values
    chosen <- c(chosen,cand[j])
  }
  list(table=rbindlist(results),candidates=rbindlist(trials))
}

partition <- function(dat,pred,coords) {
  B <- c("Latitude","Longitude","Age","Sex","BMI")
  C <- paste0("C",seq_len(k))
  F <- paste0("F",seq_len(k))
  H <- "Health"
  I <- "HDI"
  Y <- cbind(PD=dat$PD,Shannon=dat$Shannon,Richness=dat$KO_richness,coords[,c(paste0("U",1:5),paste0("A",1:5),paste0("K",1:5))])
  fit1 <- function(y) {
    fit <- function(vars) lm(y~.,data=pred[,c(B,vars),drop=FALSE])
    base <- fit(NULL)
    full <- fit(c(C,F,H,I))
    add <- list(C=fit(C),F=fit(F),H=fit(H),I=fit(I))
    reduced <- list(C=fit(c(F,H,I)),F=fit(c(C,H,I)),CF=fit(c(H,I)),H=fit(c(C,F,I)),I=fit(c(C,F,H)))
    r2 <- function(m) summary(m)$r.squared
    marg <- r2(full)-vapply(reduced,r2,numeric(1))
    mx <- vapply(add,r2,numeric(1))-r2(base)
    pm <- vapply(add,function(m) anova(base,m)[2,6],numeric(1))
    p <- vapply(reduced,function(m) anova(full,m)[2,6],numeric(1))
    c(base=r2(base),shared4=unname(r2(full)-r2(base)-marg["H"]-marg["I"]-marg["CF"]),
      marg["C"],marg["F"],shared2=unname(marg["CF"]-marg["C"]-marg["F"]),marg["H"],marg["I"],
      full=r2(full),setNames(mx,paste0("max",names(mx))),
      setNames(p,paste0("raw",names(p))),setNames(pm,paste0("rawMax",names(pm))))
  }
  block <- c("vOTUs","KEGG","UniFrac","Aitchison","Canberra")
  ans <- data.table(measure=colnames(Y),panel=rep(c("F","G"),c(3,15)),
       block=rep(block,c(2,1,5,5,5)),
       label=c("Phylo. diversity","Shannon diversity","Richness",rep(paste0("PC",1:5),3)))
  ans <- cbind(ans,as.data.table(do.call(rbind,lapply(seq_len(ncol(Y)),function(i)fit1(Y[,i])))))
  correct <- function(t) {
    x <- as.matrix(t)
    as.data.table(matrix(p.adjust(c(x),"bonferroni"),nrow=nrow(x)))
  }
  ans[,c("pC","pF","pCF","pH","pI"):=correct(.SD),by=panel,.SDcols=c("rawC","rawF","rawCF","rawH","rawI")]
  ans[,c("pmC","pmF","pmH","pmI"):=correct(.SD),by=panel,.SDcols=c("rawMaxC","rawMaxF","rawMaxH","rawMaxI")]
  stopifnot(nrow(ans)==18L,all(is.finite(ans$pC)),max(abs(ans[,base+shared4+C+F+shared2+H+I-full]))<1e-9)
  ix <- match(ans$block,block)
  ans[order(ix,-full)]
}
fit_cohort <- function(which_rows,axes,coords) {
  d <- cbind(copy(a$data),hd)
  cc <- ord$coords
  d[, ':='(PCo1=cc[,"U1"],PCo2=cc[,"U2"],SES_MPD=phy$SES_MPD)]
  d[,':='(in_EFG=which_rows,has_archive_xy=keep,location_source=places$source,location_conflict=places$conflict)]
  samples <- d
  d <- d[which(which_rows)]
  cc <- axes$coords
  pred <- data.frame(Latitude=coords$latitude[which_rows],Longitude=coords$longitude[which_rows],Age=d$age,Sex=factor(d$sex),BMI=d$bmi,
                     cc[,c(paste0("C",seq_len(k)),paste0("F",seq_len(k)))],Health=factor(d$diagnosis),HDI=d$HDI)
  stopifnot(ncol(pred)==27)
  x <- model.matrix(~.,pred)
  stopifnot(qr(x)$rank==ncol(x))
  out <- partition(d,pred,cc)
  set.seed(seed)
  permutations <- permute::shuffleSet(nrow(d),nset=perms)
  e <- forward(axes$uf,pred,permutations)
  e$table[,group:=fcase(grepl("^C[0-9]",term),"C",grepl("^F[0-9]",term),"F",term=="Health","H",term=="HDI","I",default="Base")]
  e$table[,label:=fcase(group %in% c("C","F"),sub("^[CF]","PC",term),term=="Health","Health status",default=term)]
  stopifnot(all(e$table$p<.05),all(diff(e$table$r2)>0))
  list(data=samples,E=e$table,steps=e$candidates,part=out)
}
model_key <- list(fingerprint,a$data,phy,hd,places,keep,perms,k,seed,body(fit_cohort),body(partition),body(forward))
results <- cached("models",c(model_key,list(ord$coords)),
                  function() fit_cohort(rep(TRUE,nrow(a$data)),ord,places))
sensitivity <- cached("sensitivity",c(model_key,list(geo$coords,xy)),
                      function() fit_cohort(keep,geo,xy))

fig5 <- c("#CC79A7","#0071B2","#709FCB","#D55E00","#56B3E9","#009E74","#63CDB1","#E69D00")
region_col <- setNames(fig5[c(6,5,2,7,8,4,1)],regions)
hdi_col <- setNames(fig5[c(1,6)],c("Industrialized","Non-industrialized"))
rich_col <- fig5[c(2,5,6,8,4)]
quintile_col <- fig5[c(1,2,4,5,6)]
factors7 <- setNames(fig5[c(3,8,2,6,7,4,1)],c("base","shared4","C","F","shared2","H","I"))
c_limits <- c(0.6,1.0)

bacterial_pd <- function(a) {
  tr <- ape::reorder.phylo(a$bacterial_tree, "postorder")
  stopifnot(identical(tr$tip.label,colnames(a$bpa)), all(tr$edge.length>=0))
  b <- matrix(0,nrow(a$bpa),length(tr$tip.label)+tr$Nnode)
  b[,seq_along(tr$tip.label)] <- as.matrix(a$bpa)
  k <- Matrix::rowSums(a$bpa)
  y <- numeric(length(k))
  for(i in seq_len(nrow(tr$edge))) {
    j <- tr$edge[i,1]
    v <- b[,tr$edge[i,2]]
    b[,j] <- b[,j]+v
    y <- y+tr$edge.length[i]*(v>0 & v<k)
  }
  y
}

viral_distances <- function() {
  wd <- tempdir()
  n <- nrow(a$v)
  writeBin(as.double(t(as.matrix(a$v))),file.path(wd,"viral.bin"))
  w <- as.matrix(a$vk)
  w <- log1p(w/rowSums(w)*1e6)
  writeBin(as.double(t(w)),file.path(wd,"viral_ko.bin"))
  code <- r"-----(
import os,sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits
threadpool_limits(limits=10)
os.environ['CUPY_CACHE_IN_MEMORY']='1'
os.environ['CUPY_TF32']='0'
wd=Path(sys.argv[1])
n=int(sys.argv[2])
def distance(x,y,xp):
    g=xp.asarray(x)
    g=g@g.T
    diag=g.diagonal().copy()
    d=xp.sqrt(xp.maximum(diag[:,None]+diag[None,:]-2*g,0))
    xp.fill_diagonal(d,0)
    if xp is np:
        p=(y>0).astype(float)
        k=p.sum(1)
        return d,cdist(y,y,'canberra')*(y.shape[1]/(k[:,None]+k[None,:]-p@p.T))
    v=xp.asarray(y)
    out=xp.empty((len(y),len(y)),dtype=xp.float64)
    reduce=xp.ReductionKernel('float64 a,float64 b','float64 r',
        'a+b>0 ? abs(a-b)/(a+b) : 0.0','a+b','r=a','0','sumCanberra')
    count=xp.ReductionKernel('float64 a,float64 b','float64 r',
        'double(a+b>0)','a+b','r=a','0','countCanberra')
    for i in range(0,len(v),32):
        u=v[i:i+32,None,:]
        out[i:i+32]=reduce(u,v,axis=2)*v.shape[1]/count(u,v,axis=2)
    return xp.asnumpy(d),xp.asnumpy(out)

x=np.fromfile(wd/'viral.bin',dtype='<f8').reshape(n,-1)
y=np.fromfile(wd/'viral_ko.bin',dtype='<f8').reshape(n,-1)
x[x==0]=1.e-6
np.log(x,out=x)
x-=x.mean(1,keepdims=True)
x-=x.mean(0,keepdims=True)
xp=np
if os.environ.get('FIGURE7_CPU')!='1':
    try:
        import cupy as cp
        pilot=distance(x[:48],y[:48],cp)
        for cpu,gpu in zip(distance(x[:48],y[:48],np),pilot):
            assert np.allclose(cpu,gpu,rtol=1e-10,atol=1e-10)
            assert np.array_equal(np.argsort(cpu),np.argsort(gpu))
        xp=cp
    except (ImportError,RuntimeError,OSError):pass
a,k=distance(x,y,xp)
for name,d in [('aitchison',a),('canberra',k)]:
    assert np.isfinite(d).all() and np.allclose(d,d.T) and np.max(abs(d.diagonal()))<1.e-8
    with open(wd/name,'wb') as f:
        for i in range(n-1):d[i,i+1:].tofile(f)
g=-0.5*k**2
g-=g.mean(1)[:,None]
g-=g.mean(0)
ev=eigvalsh(g,check_finite=False)
np.savetxt(wd/'ko.axes',np.c_[ev[::-1][:2],100*ev[::-1][:2]/ev[ev>0].sum()])
)-----"
  run_py(code,c(wd,n))
  read_distance <- function(name) {
    x <- readBin(file.path(wd,name),"double",n=choose(n,2))
    stopifnot(length(x)==choose(n,2))
    structure(x,Size=as.integer(n),Diag=FALSE,Upper=FALSE,class="dist")
  }
  can <- read_distance("canberra")
  ait <- read_distance("aitchison")
  ev <- as.matrix(read.table(file.path(wd,"ko.axes")))
  stopifnot(max(abs(colSums(ord$coords[,c("K1","K2")]^2)/ev[,1]-1))<1e-7,
            max(abs(as.matrix(can)[1:12,1:12]-as.matrix(dist(w[1:12,],method="canberra"))))<1e-7)
  list(aitchison=ait,canberra=can,pct=ev[,2])
}
suppinfo <- cached("suppdist",list(fingerprint,body(cohort)),viral_distances)

# Preserve the historical panel ID in the cached tests; only the statistical columns are used.
supplementary_results <- function() {
  s <- copy(results$data)
  s[,':='(lat=places$latitude,lon=places$longitude,
          bacterial_richness=as.numeric(Matrix::rowSums(a$bpa>0)))]
  stopifnot(identical(s$sample_key,rownames(a$bpa)),all(is.finite(s$lat)),all(is.finite(s$lon)))
  spearman <- function(x,y) {
    if (length(x)<3 || uniqueN(x)<2 || uniqueN(y)<2) return(c(NA_real_,NA_real_))
    tst <- cor.test(x,y,method="spearman",exact=FALSE)
    c(unname(tst$estimate),tst$p.value)
  }
  assoc <- s[,{
    tst <- spearman(HDI,PD)
    co <- if (uniqueN(HDI)>1L) unname(coef(lm(PD~HDI))) else rep(NA_real_,2)
    .(n_samples=.N,n_HDI=uniqueN(HDI),HDI_min=min(HDI),HDI_max=max(HDI),
      intercept=co[1],slope=co[2],rho=tst[1],p=tst[2])
  },by=.(region=as.character(region),country)][order(country)]
  s[,location:=.GRP,by=.(lat,lon)]
  local <- s[,.(n_samples=.N,HDI_median=median(HDI),PCo1=mean(PCo1),PCo2=mean(PCo2)),by=location][order(location)]
  pos <- unique(s[,.(location,lon,lat)])[order(location)]
  hav <- geosphere::distm(as.matrix(pos[,.(lon,lat)]),fun=geosphere::distHaversine)/1000
  km <- as.numeric(as.dist(hav[s$location,s$location]))
  uf <- as.numeric(ord$uf)
  stopifnot(length(uf)==choose(nrow(s),2),all(is.finite(km)),length(km)==length(uf))
  rho <- cor(frank(km,ties.method="average"),frank(uf,ties.method="average"))
  slope <- cov(km,uf)/var(km)
  n <- length(km)
  geo <- data.table(n_pairs=n,km_min=min(km),km_max=max(km),intercept=mean(uf)-slope*mean(km),
                    slope=slope,rho=rho)
  column <- pmin(499L,as.integer(km/40))
  row <- pmin(399L,as.integer(uf*400))
  bins <- tabulate(column+500L*row+1L,nbins=200000)
  stopifnot(sum(bins)==n)
  id <- which(bins>0L)
  points <- data.table(km=(id-1L)%%500L*40+20,UniFrac=((id-1L)%/%500L+.5)/400,n=bins[id])
  rm(km,uf,row,column)
  set.seed(seed)
  perms7 <- permute::shuffleSet(nrow(s),nset=perms)
  x <- data.frame(HDI=s$HDI,Industrialization=factor(s$industrialism),Bacterial_richness=s$bacterial_richness)
  tests <- function(distances,vars,metric) {
    forward(distances,vars,perms7)$candidates[step==1L,
      .(panel=if(metric=="Canberra")"S35D" else "B",predictor=term,outcome=metric,
        model="Univariate PERMANOVA",n_samples=nrow(s),R2=r2,p=p)]
  }
  perm <- rbindlist(list(tests(ord$uf,x,"UniFrac"),tests(suppinfo$aitchison,x["HDI"],"Aitchison"),
                         tests(suppinfo$canberra,x["HDI"],"Canberra")))
  corrs <- rbindlist(lapply(c("HDI","bacterial_richness"),function(v) {
    rbindlist(lapply(c("PD","Shannon","KO_richness","bacterial_PD"),function(w) {
      if (v=="bacterial_richness" && w=="bacterial_PD") return(NULL)
      if (w=="bacterial_PD") s[,bacterial_PD:=bacterial_pd(a)]
      val <- spearman(s[[v]],s[[w]])
      data.table(panel=if(w=="bacterial_PD")"Comparison" else "A",
                 predictor=v,outcome=w,model="Spearman",n_samples=nrow(s),rho=val[1],p=val[2])
    }))
  }))
  list(A=assoc,B=local,C=geo,points=points,tests=rbindlist(list(perm,corrs),fill=TRUE))
}
sup <- cached("supp",list(fingerprint,results$data,places,seed,perms,body(forward),body(bacterial_pd),
                           body(viral_distances)),supplementary_results)
# Map the archived panel label to the current supplemental figure number.
sup$tests[outcome == "Canberra", panel := "S34D"]

prepare_panels <- function() {
  d <- copy(results$data)
  stopifnot(identical(d$sample_key,rownames(a$bpa)))
  d[,bacterial_richness:=as.numeric(Matrix::rowSums(a$bpa>0))]
  d[,bacterial_PD:=bacterial_pd(a)]
  quintile <- function(x) as.integer(cut(x,quantile(x,seq(0,1,.2)),include.lowest=TRUE))
  d[,':='(rich_q=quintile(bacterial_richness),hdi_q=quintile(HDI))]
  d[,freq:=.N,by=HDI]
  d[,offset:=((frank((.I*2654435761)%%4294967296,ties.method="first")-.5)/.N-.5)*2,by=HDI]
  d[,HDI_display:=HDI+offset*pmin(.014,.98*abs(HDI-.739),.002*log1p(freq))]
  stopifnot(all((d$HDI_display>.739)==(d$HDI>.739)),max(abs(d$HDI_display-d$HDI))<=.014)
  U <- as.matrix(ord$uf)
  distances <- function(g) lapply(1:5,function(i) {
    j <- which(g==i)
    as.numeric(as.dist(U[j,j,drop=FALSE]))
  })
  d[,':='(raw_x=HDI,plot_x=HDI_display)]
  countries <- d[,.(n=.N,x=median(HDI),y=median(SES_MPD)),by=.(label=country)]
  eligible <- countries[n>=min_d_samples][order(label)]
  stopifnot(nrow(eligible)>=3L,!anyDuplicated(eligible$label))
  list(data=d,C=distances(d$hdi_q),D=eligible,axis="HDI",E=results$E,part=results$part,pct=ord$pct)
}

W <- 595
H <- 842
ink <- "#111111"
tick <- "#464646"
txt <- function(x,y,label,size=8,face="plain",col=ink,just="centre",rot=0)
  grid.text(label,x/W,1-y/H,just=c(just,"centre"),rot=rot,
            gp=gpar(col=col,fontsize=size*4,fontface=face,lineheight=1.01))
ln <- function(x,y,col=ink,lwd=.4)
  grid.lines(x/W,1-y/H,gp=gpar(col=col,lwd=lwd*16/3,lineend="butt",linejoin="round"))
rect <- function(x0,y0,x1,y1,fill,col=NA,lwd=.35)
  grid.rect(x0/W,1-y0/H,width=(x1-x0)/W,height=(y1-y0)/H,just=c("left","top"),
            gp=gpar(fill=fill,col=col,lwd=lwd*16/3))
poly <- function(x,y,fill,col=NA,lwd=.35)
  grid.polygon(x/W,1-y/H,gp=gpar(fill=fill,col=col,lwd=lwd*16/3))
dots <- function(x,y,diam,fill,col=NA,lwd=.35)
  grid.circle(x/W,1-y/H,r=unit(diam*2,"bigpts"),gp=gpar(fill=fill,col=col,lwd=lwd*16/3))
tag <- function(x,y,label) txt(x,y,label,13,"bold","#000000","left")
lin <- function(a,b,r) function(v) a+diff(c(a,b))*(v-r[1])/diff(r)
tint <- function(x,p) rgb(t(col2rgb(x)*p+255*(1-p)),maxColorValue=255)
frame <- function(b) rect(b[1],b[2],b[3],b[4],NA,"#282828",.5)
grid_col <- "#E7E7E7"
xy_axes <- function(b,xr,yr,xt,yt,xlab,ylab,mini=FALSE) {
  x <- lin(b[1],b[3],xr)
  y <- lin(b[4],b[2],yr)
  atx <- xt[xt>=xr[1]&xt<=xr[2]]
  aty <- yt[yt>=yr[1]&yt<=yr[2]]
  s <- if(mini) 6.25 else 8
  for(v in x(atx)) {
    ln(c(v,v),b[c(2,4)],grid_col,.4)
    ln(c(v,v),b[4]+c(0,2),tick,.4)
  }
  for(v in y(aty)) {
    ln(b[c(1,3)],c(v,v),grid_col,.4)
    ln(b[1]-c(0,2),c(v,v),tick,.4)
  }
  txt(x(atx),b[4]+if(mini) 6 else 7,format(atx,trim=TRUE),s,col=tick)
  txt(b[1]-if(mini) 3.4 else 4.3,y(aty),format(aty,trim=TRUE),s,col=tick,just="right")
  txt(mean(b[c(1,3)]),b[4]+if(mini) 14 else 17.5,xlab,if(mini) 6.75 else 9.25)
  dx <- if(mini) 18.25 else if(ylab=="SES MPD") 29 else 24
  txt(b[1]-dx,mean(b[c(2,4)]),ylab,if(mini)7 else 9.25,rot=90)
}

draw_key <- function(z,y) {
  lab <- c("Australia/New Zealand","Central and Southern Asia","Eastern and South-Eastern Asia",
           "Latin America and the Caribbean","Northern Africa and Western Asia","Sub-Saharan Africa",
           "Europe and Northern America")
  xx <- c(12,12,12,140,140,271,271)
  yy <- y+c(11,21,31,11,21,11,21)
  txt(9,y,"Region",8.25,"bold",just="left")
  dots(xx,yy,4.6,region_col)
  txt(xx+5,yy,lab,7.5,just="left")
  txt(386,y,"Industrialism",8.25,"bold",just="left")
  dots(389,y+c(11,21),4.6,hdi_col)
  txt(394,y+c(11,21),names(hdi_col),7.5,just="left")
  txt(477,y,"Bacterial richness",8.25,"bold",just="left")
  q <- z$data[,.(lo=min(bacterial_richness),hi=max(bacterial_richness)),by=rich_q][order(rich_q)]
  x <- 480+c(0,38,76,0,38)
  h <- y+c(11,11,11,21,21)
  dots(x,h,4.6,rich_col)
  txt(x+5,h,sprintf("%d\u2013%d",q$lo,q$hi),7.5,just="left")
}

draw_ab <- function(z) {
  d <- z$data
  pct <- z$pct
  o <- order((as.double(seq_len(nrow(d)))*2654435761)%%4294967296)
  scat <- function(b,alpha,g,title_y) {
    mini <- g!=1
    xx <- if(alpha) d$plot_x else d$PCo1
    yy <- if(alpha) d$PD else d$PCo2
    r1 <- if(alpha) c(.46,1.005) else extendrange(xx,f=.045)
    r2 <- if(alpha) c(-3,125) else extendrange(yy,f=.045)
    x <- lin(b[1],b[3],r1)
    y <- lin(b[4],b[2],r2)
    colors <- switch(g,region_col[as.character(d$region)],hdi_col[d$industrialism],rich_col[d$rich_q])
    cap <- if(alpha) "Alpha diversity," else "Beta diversity,"
    lab <- c("by region","by industrialism","by bacterial richness")[g]
    center <- mean(b[c(1,3)])
    if (mini) {
      txt(center,title_y,cap,7.75)
      txt(center,title_y+8.5,lab,7.5)
    } else txt(center,title_y,paste(cap,lab),10.25)
    xt <- if(alpha) seq(.5,1,if(mini).2 else .1) else
          seq(-.2,.4,.2)
    yt <- if(alpha) seq(0,100,if(mini) 50 else 25) else seq(-.2,.3,.2)
    xy_axes(b,r1,r2,xt,yt,if(alpha) z$axis else sprintf("PCo 1 (%.1f%%)",pct[1]),
            if(alpha) if(mini)"Phylogenetic diversity" else "Phylogenetic diversity (Faith\u2019s PD)" else
            sprintf("PCo 2 (%.1f%%)",pct[2]),mini)
    size <- if(mini) if(alpha) 1.02 else 1.1 else if(alpha) 1.87 else 2.00
    opacity <- if(g==1) .62 else if(g==2) .54 else .62
    pal <- grDevices::adjustcolor(unname(colors[o]),alpha.f=opacity)
    dots(x(xx[o]),y(yy[o]),size,pal)
    if(alpha) {
      fit <- lm(PD~raw_x,data=d)
      xxr <- range(d$raw_x)
      ln(x(xxr),y(coef(fit)[1]+coef(fit)[2]*xxr),"#0071B2",if(mini).68 else .95)
    }
    frame(b)
  }
  arrows <- function(x,y) {
    for(k in c(-1,1)) {
      ln(c(x,x+6.4),y+k*c(0,8),ink,.55)
      poly(x+c(8.5,3.4,6.1,7.5),y+k*c(10.6,6.4,7.4,4.8),ink)
    }
  }
  for(i in 0:1) {
    u <- 297*i
    tag(6+u,10.5,c("A","B")[i+1])
    scat(c(35+u,24,185+u,191),i==0,1,11)
    scat(c(219+u,24,290+u,86),i==0,2,8)
    scat(c(219+u,129,290+u,191),i==0,3,113)
    arrows(u+188,107.5)
  }
  draw_key(z,223)
}
draw_c <- function(z,top) {
  tag(6,top,"C")
  b <- c(35,top+12,286,top+117)
  txt(mean(b[c(1,3)]),top,"Inter-sample UniFrac distance",10.25)
  y <- lin(b[4],b[2],c_limits)
  at <- seq(c_limits[1],c_limits[2],.1)
  for (j in y(at)) {
    ln(b[c(1,3)],c(j,j),grid_col,.4)
    ln(c(32.5,35),c(j,j),tick,.4)
  }
  txt(30,y(at),sprintf("%.1f",at),8,col=tick,just="right")
  centers <- seq(b[1]+25.1,b[3]-25.1,length.out=5)
  ds <- lapply(z$C,function(v) density(v,n=1024,from=min(v),to=max(v),bw="nrd0"))
  peak <- max(vapply(ds,function(v)max(v$y),0.0))
  for(i in 1:5) {
    x <- centers[i]
    ln(c(x,x),b[c(2,4)],grid_col,.4)
    v <- z$C[[i]]
    den <- ds[[i]]
    u <- seq(max(c_limits[1],min(v)),min(c_limits[2],max(v)),length.out=512)
    span <- 22.5*approx(den$x,den$y,xout=u,rule=2)$y/peak
    poly(x+c(span,-rev(span)),y(c(u,rev(u))),tint(quintile_col[i],.74),ink,.48)
    q <- quantile(v,c(.25,.50,.75),names=FALSE)
    whisk <- range(v[v>=q[1]-1.5*(q[3]-q[1]) & v<=q[3]+1.5*(q[3]-q[1])])
    ln(c(x,x),y(pmin(c_limits[2],pmax(c_limits[1],whisk))),ink,.45)
    rect(x-4.6,y(q[3]),x+4.6,y(q[1]),quintile_col[i],ink,.45)
    ln(x+c(-4.6,4.6),rep(y(q[2]),2),ink,.75)
    ln(c(x,x),b[4]+c(0,2),tick,.4)
    txt(x,b[4]+7.5,paste("Quintile",i),8,col=tick)
  }
  frame(b)
  txt(mean(b[c(1,3)]),b[4]+17.5,z$axis,9.25)
}
draw_d <- function(z,top) {
  tag(303,top,"D")
  d <- as.data.frame(z$D)
  fit <- lm(y~x,d)
  b <- c(338,top+12,587,top+117)
  seqx <- seq(min(d$x),max(d$x),length.out=200)
  ci <- predict(fit,data.frame(x=seqx),interval="confidence")
  xr <- c(.445,1.035)
  yr <- extendrange(c(ci,d$y),f=.075)
  x <- lin(b[1],b[3],xr)
  y <- lin(b[4],b[2],yr)
  xy_axes(b,xr,yr,seq(.5,1,.1),pretty(yr,4),z$axis,"SES MPD")
  poly(x(c(seqx,rev(seqx))),y(c(ci[,2],rev(ci[,3]))),"#D4D4D4A0")
  ln(x(seqx),y(ci[,1]),"#E69D00",1.15)
  xx <- x(d$x)
  yy <- y(d$y)
  st <- summary(fit)
  note <- c(sprintf("slope = %.3f",coef(fit)[2]),sprintf("R\u00b2 = %.3f",st$r.squared),
            sprintf("p = %.3g",st$coef[2,4]))
  txt(344,top+c(89,98,107),note,7.75,just="left")
  block <- c(338,top+83,408,top+113)
  occ <- rbind(cbind(xx-2.2,yy-2.2,xx+2.2,yy+2.2),block)
  labels <- list()
  crowded <- d$x>.90
  if(any(crowded)) {
    for (right in c(FALSE,TRUE)) {
      ids <- which(crowded & (d$x>=.942)==right)
      ids <- ids[order(yy[ids],xx[ids])]
      pos <- yy[ids]
      gap <- 8.2
      index <- seq_along(ids)-1
      pos <- isoreg(pos-gap*index)$yf+gap*index
      pos <- pos+max(0,top+17-min(pos))-max(0,max(pos)-top-112)
      for(j in seq_along(ids)) {
        i <- ids[j]
        u <- if(right) 578 else 514
        v <- pos[j]
        ln(c(xx[i],u+if(right)-6.5 else 6.5),c(yy[i],v),"#666666",.32)
        occ <- rbind(occ,c(u-6,v-4,u+6,v+4))
        labels[[i]] <- c(u,v)
      }
    }
  }
  for (i in setdiff(order(-rowSums(as.matrix(dist(cbind(xx,yy)))<=17),d$label),which(crowded))) {
    opts <- expand.grid(angle=c(pi/2,-pi/2,0,pi,pi/4,-pi/4,3*pi/4,-3*pi/4),r=seq(0,49,by=3))
    px <- xx[i]+cos(opts$angle)*(8+opts$r)
    py <- yy[i]+sin(opts$angle)*(7+opts$r)
    s <- opts$r+seq_along(px)/500
    s[px<346|px>579|py<top+17|py>top+112] <- 1e6
    for (h in seq_len(nrow(occ))) s <- s+1e4*(px-6<occ[h,3]&px+6>occ[h,1]&py-4<occ[h,4]&py+4>occ[h,2])
    s <- s+12*(abs(py-approx(x(seqx),y(ci[,1]),xout=px,rule=2)$y)<4 & px>=min(xx)&px<=max(xx))
    j <- which.min(s)
    u <- px[j]; v <- py[j]
    occ <- rbind(occ,c(u-6,v-4,u+6,v+4))
    if(opts$r[j]>2 || any((xx[i]-xx[-i])^2+(yy[i]-yy[-i])^2<14))
      ln(c(xx[i],u-(u-xx[i])*.26),c(yy[i],v-(v-yy[i])*.26),"#555555",.32)
    labels[[i]] <- c(u,v)
  }
  dots(xx,yy,2.8,ink)
  for (i in seq_along(labels)) txt(labels[[i]][1],labels[[i]][2],d$label[i],7.25)
  frame(b)
}

draw_eg <- function(z) {
  pal <- factors7
  axis <- function(lo,hi,at,bottom,lab,fmt) {
    pos <- lin(lo,hi,range(at))(at)
    for(x in pos) ln(c(x,x),bottom+c(0,2.5),tick,.38)
    txt(pos,bottom+7.3,sprintf(fmt,at),7.75,col=tick)
    txt((lo+hi)/2,bottom+18,lab,8.75)
  }
  tag(6,431,"E")
  txt(119,431,"Factors associated with viral composition",10)
  e <- as.data.frame(z$E)
  mix <- pal[c("base","C","F","H","I")]
  names(mix)[1] <- "Base"
  left <- 64
  right <- 214
  top <- 445
  bottom <- 750
  at <- pretty(c(0,max(e$r2)),5)
  x <- lin(left,right,range(at))
  for (u in x(at)) ln(c(u,u),c(top,bottom),grid_col,.4)
  dy <- (bottom-top)/nrow(e)
  for (i in seq_len(nrow(e))) {
    y <- top+(i-.5)*dy
    txt(left-4,y,e$label[i],8.25,col=tick,just="right")
    ln(left+c(-2,0),c(y,y),tick,.36)
    rect(left,y-dy*.423,x(e$r2[i]),y+dy*.423,mix[e$group[i]])
  }
  frame(c(left,top,right,bottom))
  axis(left,right,at,bottom,"Cumulative explained variance (R\u00b2)","%.2f")
  tag(231,431,"F")
  tag(231,552,"G")
  b <- c(303,426,437,487,497,587)
  for (alpha in c(TRUE,FALSE)) {
    if (alpha) {
      yy <- c(453,469,494)
      top <- 431
      bh <- 7.1
      bounds <- rbind(c(445,477),c(486,502))
      txt(298,443,"vOTUs",8.5,"bold",just="right")
      txt(298,483,"KEGG",8.5,"bold",just="right")
    } else {
      top <- 552
      gap <- 11.2
      starts <- c(566,630,694)
      yy <- rep(starts,each=5)+rep((1:5)-.5,3)*gap
      bh <- gap*.42
      bounds <- cbind(starts,starts+gap*5)
      for(i in 1:3) {
        yc <- mean(bounds[i,])
        txt(273,yc-5,if(i==3)"KEGG" else "vOTUs",9,"bold",just="right")
        txt(273,yc+5,c("UniFrac","Aitchison","Canberra")[i],8.25,col=tick,just="right")
      }
    }
    a <- as.data.frame(z$part)[z$part$panel==if(alpha)"F" else "G",]
    bars <- pmax(as.matrix(a[names(pal)])*100,0)
    pr <- as.matrix(a[c("pC","pF","pCF","pH","pI")])
    mx <- as.matrix(a[c("maxC","maxF","maxH","maxI")])*100
    mp <- as.matrix(a[c("pmC","pmF","pmH","pmI")])
    stopifnot(nrow(a)==length(yy))
    m1 <- ceiling(max(rowSums(bars))/10)*10
    m2 <- ceiling(max(mx)/10)*10
    leftx <- lin(b[1],b[2],c(0,m1))
    rightx <- lin(b[5]+3,b[6]-3,c(0,m2))
    tt <- 8.5
    txt(mean(b[1:2]),top,"Marginal effects (R\u00b2)",tt)
    txt(mean(b[3:4]),top-3.7,"Significant",7)
    txt(mean(b[3:4]),top+3.7,"marginal effects",7)
    txt(mean(b[5:6]),top,"Maximum effects (R\u00b2)",tt)
    cells <- seq(b[3]+.5,b[4]-.5,length.out=6)
    for (j in seq_len(nrow(bounds))) {
      for(v in leftx(seq(0,m1,20))) ln(c(v,v),bounds[j,],grid_col,.38)
      for(v in rightx(seq(0,m2,10))) ln(c(v,v),bounds[j,],grid_col,.38)
    }
    for(i in seq_along(yy)) {
      y <- yy[i]
      txt(b[1]-4,y,a$label[i],if(alpha)7.75 else 8,col=tick,just="right")
      edge <- leftx(c(0,cumsum(bars[i,])))
      for(k in which(bars[i,]>0)) rect(edge[k],y-bh,edge[k+1],y+bh,pal[k])
      for(k in which(pr[i,]<.05)) rect(cells[k]+.12,y-bh,cells[k+1]-.12,y+bh,pal[k+2])
      px <- rightx(mx[i,])
      u <- order(px)
      for(ids in split(u,cumsum(c(1,diff(px[u])>if(alpha)4.7 else 3.6)))) {
        dia <- min(if(alpha)4.3 else 3.35,(2*bh)/length(ids)-.35)
        cy <- y+(seq_along(ids)-mean(seq_along(ids)))*(dia+.35)
        for(j in seq_along(ids)) {
          k <- ids[j]
          col <- pal[c("C","F","H","I")][k]
          dots(px[k],cy[j],dia,if(mp[i,k]<.05)col else "white",col,.4)
        }
      }
    }
    for (j in seq_len(nrow(bounds))) {
      for (k in c(1,3,5)) frame(c(b[k],bounds[j,1],b[k+1],bounds[j,2]))
    }
    yb <- max(bounds[,2])
    axis(b[1],b[2],seq(0,m1,20),yb,"Explained variance (%)","%.0f")
    axis(b[5]+3,b[6]-3,seq(0,m2,10),yb,"Explained variance (%)","%.0f")
  }
  square <- function(x,y,i,s) {
    rect(x,y-3.5,x+7,y+3.5,pal[i])
    txt(x+10,y,s,8,just="left")
  }
  txt(10,785,"Factors",8.75,"bold",just="left")
  square(10,799,1,"Baseline covariates")
  txt(20,811,"(Latitude, longitude, age, sex, BMI)",7.75,just="left")
  square(10,825,7,"Industrialization (I, HDI)")
  square(174,799,3,"Bacterial composition (C)")
  square(174,812,4,"Bacterial functions (F)")
  square(174,825,6,"Health status (H)")
  square(319,799,2,"Non-Additive Effects (C, F, H, I)")
  square(319,812,5,"Non-Additive Effects (C, F)")
  txt(494,785,"Significance",8.75,"bold",just="left")
  dots(498,799,5,ink)
  txt(506,799,"True",8,just="left")
  dots(498,812,5,"white",ink,.5)
  txt(506,812,"False",8,just="left")
}

population_tests <- function() {
  d <- as.data.table(population_data)
  idx <- match(d$sample_key,results$data$sample_key)
  stopifnot(!anyNA(idx),!anyDuplicated(idx),all(d$project==results$data$project[idx]))
  u <- as.matrix(ord$uf)[idx,idx,drop=FALSE]
  fit <- function(rows,term=NULL) {
    sub <- copy(d[rows])
    dis <- as.dist(u[rows,rows,drop=FALSE])
    axes <- cmdscale(dis,k=2)
    sub[,':='(PC1=axes[,1],PC2=axes[,2])]
    if(is.null(term)) return(list(points=sub))
    group <- factor(sub[[term]])
    set.seed(seed)
    test <- vegan::adonis2(dis~group,permutations=perms)
    list(points=sub,R2=test$R2[1],F=test$F[1],p=test[["Pr(>F)"]][1])
  }
  cm <- d$project=="PRJEB30834"
  beti <- cm & d$ethnicity=="B\u00e9ti" & d$urbanism %in% c("Urban","Rural")
  sites <- sort(unique(site_data$locality))
  analyses <- setNames(lapply(sites,function(site) fit(!cm & d$locality==site,"ethnicity")),sites)
  comparisons <- rbindlist(lapply(analyses,function(k)
    data.table(R2=k$R2,F=k$F,`p-value`=k$p)),idcol="Locality")
  comparisons[,`Padj-value`:=p.adjust(`p-value`,"bonferroni")]
  irish <- which(results$data$country=="IE")
  axes <- cmdscale(as.dist(as.matrix(ord$uf)[irish,irish,drop=FALSE]),k=2)
  ie <- data.table(PC1=axes[,1],PC2=axes[,2],
                   ethnicity=site_data$ethnicity[match(results$data$sample_key[irish],site_data$sample_key)])
  stopifnot(sum(!is.na(ie$ethnicity))==nrow(analyses[["Cork"]]$points))
  list(Cameroon=fit(cm),E=fit(beti,"urbanism"),Ireland=list(points=ie),
       F=analyses[["Cork"]],comparisons=comparisons)
}
populations <- cached("populations",list(fingerprint,population_data,site_data,results$data$sample_key,
                      seed,perms,body(ordination),packageVersion("vegan")),population_tests)

draw_populations <- function(pop) {
  tag(14,426,"E")
  tag(309,426,"F")
  beti <- fig5[3]
  cork <- fig5[1]
  groups <- c(White_caucasian=fig5[2],Asian=fig5[4],Other=fig5[1])
  style <- c(Ngoantet="solid",Yaounde="22")
  stroke <- function(x,y,col=ink,lty="solid",width=.42) {
    grid.lines(x/W,1-y/H,gp=gpar(col=col,lty=lty,lwd=width*16/3,lineend="butt"))
  }
  outline <- function(pts) {
    v <- cluster::ellipsoidhull(as.matrix(pts[,.(PC1,PC2)]))
    cluster::ellipsoidPoints(v$cov,1.10*v$d2,v$loc)
  }
  axes <- function(pts,b,curves=list(),small=FALSE,pad=c(0,0)) {
    ext <- rbind(as.matrix(pts[,.(PC1,PC2)]),do.call(rbind,curves))
    xr <- extendrange(ext[,1],f=.07)
    yr <- extendrange(ext[,2],f=.07)
    yr <- yr+diff(yr)*pad
    x <- lin(b[1],b[3],xr)
    y <- lin(b[4],b[2],yr)
    ticks <- function(r) {
      v <- pretty(r,n=if(small)3 else 4)
      v[v>r[1]&v<r[2]]
    }
    for(k in ticks(xr)) {
      ln(rep(x(k),2),b[4]+c(0,1.8),tick,.32)
      txt(x(k),b[4]+5.5,format(k,trim=TRUE),5.7,col=tick)
    }
    for(k in ticks(yr)) {
      ln(b[1]-c(0,1.8),rep(y(k),2),tick,.32)
      txt(b[1]-2.9,y(k),format(k,trim=TRUE),5.7,col=tick,just="right")
    }
    txt(mean(b[c(1,3)]),b[4]+13,"PCo 1",7)
    txt(b[1]-19,mean(b[c(2,4)]),"PCo 2",7,rot=90)
    rect(b[1],b[2],b[3],b[4],NA,edge <- "#333333",.42)
    list(x=x,y=y)
  }
  markers <- function(x,y,kind,diam,col) {
    i <- kind=="Rural"
    if(any(i)) dots(x[i],y[i],diam,col)
    i <- kind=="Semi-rural"
    if(any(i)) rect(x[i]-.44*diam,y[i]-.44*diam,x[i]+.44*diam,y[i]+.44*diam,col)
    for (j in which(kind=="Urban"))
      poly(x[j]+diam*c(0,-.64,.64),y[j]+diam*c(-.7,.4,.4),col)
  }
  label <- function(x,y,key) {
    dx <- .5*convertWidth(grobWidth(textGrob(key,gp=gpar(fontsize=20))),"bigpts",valueOnly=TRUE)/4+1
    rect(x-dx,y-3.2,x+dx,y+3.2,"white","#888888",.25)
    txt(x,y,key,5)
  }
  lines_to_center <- function(pts,a) {
    mid <- c(a$x(mean(pts$PC1)),a$y(mean(pts$PC2)))
    for (j in seq_len(nrow(pts)))
      stroke(c(a$x(pts$PC1[j]),mid[1]),c(a$y(pts$PC2[j]),mid[2]),"#BBBBBB","42",.35)
    mid
  }
  cm <- pop$Cameroon$points
  sub <- pop$E$points
  spot <- c(29,505,108,585)
  zoom <- c(135,428,244,541)
  a <- axes(cm,spot,small=TRUE)
  centers <- lapply(split(cm,cm$locality),lines_to_center,a=a)
  markers(a$x(cm$PC1),a$y(cm$PC2),cm$urbanism,2.55,beti)
  for (id in names(centers)) {
    mid <- centers[[id]]
    dx <- c(Ngoantet=0,Mbalmayo=-12,Yaounde=8)[id]
    dy <- c(Ngoantet=-2,Mbalmayo=0,Yaounde=6)[id]
    label(mid[1]+dx,mid[2]+dy,if(id=="Yaounde") "Yaound\u00e9" else id)
  }
  txt(29,451,"Cameroon",8.2,"bold",just="left")
  txt(29,467,"Urbanism",6.6,"bold",just="left")
  kinds <- c("Rural","Urban","Semi-rural")
  markers(rep(31,3),c(476,485,494),kinds,3.8,ink)
  txt(36,c(476,485,494),kinds,6.1,just="left")
  txt(70,476,"Ethnicity",6.6,"bold",just="left")
  dots(72,485,3.7,beti)
  txt(77,485,"B\u00e9ti",6.3,just="left")
  ln(c(90,96),c(485,485),beti,.47)
  ln(c(122,96,124),c(431,485,538),beti,.47)
  ell <- lapply(split(sub,sub$locality),outline)
  a <- axes(sub,zoom,ell,pad=c(-.155,0))
  markers(a$x(sub$PC1),a$y(sub$PC2),sub$urbanism,4.65,beti)
  for(id in names(ell)) {
    ring <- ell[[id]]
    stroke(a$x(ring[,1]),a$y(ring[,2]),ink,style[id],.43)
  }
  txt(249,450,"Urbanism",6.7,"bold",just="left")
  markers(rep(251,2),c(459,468),kinds[1:2],4,ink)
  txt(256,c(459,468),kinds[1:2],6.3,just="left")
  txt(249,483,"Locality",6.7,"bold",just="left")
  for (i in 1:2) stroke(c(249,257),rep(483+9*i,2),ink,style[i],.5)
  txt(260,c(492,501),c("Ngoantet","Yaound\u00e9"),6.3,just="left")
  txt(249,516,"Ethnicity",6.7,"bold",just="left")
  dots(251,525,3.8,beti)
  txt(256,525,"B\u00e9ti",6.3,just="left")
  txt(241,c(523,529.5,536),c("PERMANOVA","Effect of urbanism",
       sprintf("p = %.3f",pop$E$p)),5.7,just="right")

  ie <- pop$Ireland$points
  sub <- pop$F$points
  local <- ie[!is.na(ethnicity)]
  stopifnot(nrow(local)==nrow(sub))
  spot <- c(324,505,403,585)
  zoom <- c(430,428,532,535)
  ring <- outline(local)
  a <- axes(ie,spot,list(ring),TRUE)
  dots(a$x(ie$PC1),a$y(ie$PC2),1.7,"#D3D3D3")
  mid <- lines_to_center(local,a)
  dots(a$x(local$PC1),a$y(local$PC2),2.35,groups[local$ethnicity])
  rx <- a$x(ring[,1])
  ry <- a$y(ring[,2])
  stroke(rx,ry,cork,width=.47)
  label(mid[1],mid[2],"Cork")
  hi <- which.min(ry)
  lo <- which.max(ry)
  ln(c(rx[hi],418),c(ry[hi],432),cork,.47)
  ln(c(rx[lo],532),c(ry[lo],551),cork,.47)
  txt(324,451,"Ireland",8.2,"bold",just="left")
  key <- function(x,y) {
    txt(x,y,"Ethnicity",6.7,"bold",just="left")
    dots(x+2,y+c(9,18,27),3.8,groups)
    txt(x+7,y+c(9,18,27),c("White Caucasian","Asian","Other"),6.1,just="left")
  }
  key(324,465)
  key(537,458)
  ell <- lapply(split(sub,sub$ethnicity),function(q) if(nrow(q)>=3L) outline(q))
  a <- axes(sub,zoom,ell,pad=c(0,.205))
  for (id in names(ell)) {
    curve <- ell[[id]]
    if(!is.null(curve)) stroke(a$x(curve[,1]),a$y(curve[,2]),groups[id],"42",.46)
  }
  ii <- order(factor(sub$ethnicity,levels=names(groups)))
  dots(a$x(sub$PC1[ii]),a$y(sub$PC2[ii]),3.95,groups[sub$ethnicity[ii]])
  adj <- pop$comparisons[Locality=="Cork",`Padj-value`]
  txt(433,c(433,439.5,446),c("PERMANOVA","Effect of ethnicity",
       sprintf("q = %.3f",adj)),5.7,just="left")
}

draw_s34 <- function(z) {
  axes <- function(b,xr,yr,xt,yt,xlab,ylab,sz=7) {
    x <- lin(b[1],b[3],xr)
    y <- lin(b[4],b[2],yr)
    xt <- xt[xt>=xr[1]&xt<=xr[2]]
    yt <- yt[yt>=yr[1]&yt<=yr[2]]
    for (a in x(xt)) ln(c(a,a),b[c(2,4)],grid_col,.38)
    for (a in y(yt)) ln(b[c(1,3)],c(a,a),grid_col,.38)
    txt(x(xt),b[4]+6.5,format(xt,trim=TRUE),sz,col=tick)
    txt(b[1]-3,y(yt),format(yt,trim=TRUE),sz,col=tick,just="right")
    txt(mean(b[c(1,3)]),b[4]+16.5,xlab,sz+1.3)
    txt(b[1]-22,mean(b[c(2,4)]),ylab,sz+1.3,rot=90)
    list(x=x,y=y)
  }
  tag(14,19,"A")
  tag(207,19,"B")
  tag(402,19,"C")
  b <- c(43,26,189,169)
  ax <- axes(b,c(.60,1.025),c(0,62),seq(.6,1,.1),seq(0,60,10),"HDI","Viral Faith\u2019s PD")
  country <- sup$A[n_HDI>1L]
  labels <- list(AU=c(.998,49),CA=c(.998,20),CM=c(.630,12),CN=c(.774,36),
                 DE=c(.998,41),ES=c(.884,15),GB=c(.91,56),IN=c(.749,5),IT=c(.833,46),
                 JP=c(.998,35),PL=c(.873,24),SE=c(.997,6),US=c(.998,26))
  for (i in seq_len(nrow(country))) {
    u <- country[i]
    x <- ax$x(c(u$HDI_min,u$HDI_max))
    y <- ax$y(u$intercept+u$slope*c(u$HDI_min,u$HDI_max))
    ln(x,y,region_col[u$region],1.22)
    lab <- labels[[u$country]]
    if (is.null(lab)) lab <- c(u$HDI_max,u$intercept+u$slope*u$HDI_max)
    px <- ax$x(lab[1])
    py <- ax$y(lab[2])
    j <- which.min((x-px)^2+(y-py)^2)
    if (abs(x[j]-px)>6 || abs(y[j]-py)>5)
      ln(c(x[j],px+sign(x[j]-px)*4.5),c(y[j],py),"#888888",.32)
    txt(px,py,u$country,6.8)
  }
  frame(b)
  b <- c(237,26,383,169)
  d <- z$data
  ax <- axes(b,extendrange(d$PCo1,f=.045),extendrange(d$PCo2,f=.045),seq(-.2,.4,.2),
             seq(-.2,.3,.1),sprintf("PCo 1 (%.1f%%)",ord$pct[1]),sprintf("PCo 2 (%.1f%%)",ord$pct[2]))
  dots(ax$x(d$PCo1),ax$y(d$PCo2),1,"#CACACAA0")
  scale <- colorRampPalette(c(hdi_col[2],"#EDEDED",hdi_col[1]))(101)
  local <- sup$B[order(-n_samples)]
  cols <- scale[round(200*(local$HDI_median-.48))+1L]
  stopifnot(!anyNA(cols))
  dots(ax$x(local$PCo1),ax$y(local$PCo2),2.55,cols,"#444444",.2)
  frame(b)
  txt(237,201,"HDI",7.5,"bold",just="left")
  x <- seq(257,381,length.out=102)
  rect(x[-102],198,x[-1]+.05,204,scale)
  rect(257,198,381,204,NA,tick,.3)
  at <- lin(257,381,c(.48,.98))(seq(.5,.9,.1))
  txt(at,210,sprintf("%.1f",seq(.5,.9,.1)),6.8,col=tick)
  b <- c(431,26,577,169)
  ax <- axes(b,c(0,20000),c(0,1),seq(0,20000,5000),seq(0,1,.2),
             "Geographic distance (km)","UniFrac distance",6.8)
  g <- sup$points
  shade <- gray(.93-.70*log(g$n)/log(max(g$n)))
  rect(ax$x(g$km-20),ax$y(g$UniFrac+.00125),ax$x(g$km+20)+.08,ax$y(g$UniFrac-.00125)+.08,shade)
  r <- sup$C
  km <- c(r$km_min,r$km_max)
  ln(ax$x(km),ax$y(r$intercept+r$slope*km),fig5[2],1.0)
  frame(b)
  tag(14,223,"D")
  txt(157,224,"KEGG KOs",9,"bold")
  b <- c(48,236,266,389)
  ko <- ord$coords[,c("K1","K2")]
  ax <- axes(b,extendrange(ko[,1],f=.045),extendrange(ko[,2],f=.045),seq(-400,600,200),
             seq(-400,400,200),sprintf("PCo 1 (%.1f%%)",suppinfo$pct[1]),
             sprintf("PCo 2 (%.1f%%)",suppinfo$pct[2]))
  j <- order((as.double(seq_len(nrow(d)))*2654435761)%%4294967296)
  dots(ax$x(ko[j,1]),ax$y(ko[j,2]),1.65,adjustcolor(region_col[as.character(d$region[j])],alpha.f=.67))
  frame(b)
  labels <- c("Australia/New Zealand","Central and Southern Asia","Eastern and South-Eastern Asia",
              "Latin America and the Caribbean","Northern Africa and Western Asia",
              "Sub-Saharan Africa","Europe and Northern America")
  txt(350,253,"Region",9,"bold",just="left")
  dots(353,seq(271,367,16),5.5,region_col)
  txt(361,seq(271,367,16),labels,8.7,just="left")
  draw_populations(populations)
}

export_figure7 <- function(z,supp=FALSE) {
  dest <- figures[1L+supp]
  plot <- file.path(tempdir(),basename(dest))
  pdf(plot,width=4*W/72,height=4*H/72,paper="special",family="Helvetica",useDingbats=FALSE,
      colormodel="rgb",timestamp=FALSE,title="Figure 7")
  grid.newpage()
  tryCatch(if(supp) draw_s34(z) else {draw_ab(z);draw_c(z,274);draw_d(z,274);draw_eg(z)},finally=dev.off())
  code <- r"-----(
from pathlib import Path
from io import BytesIO
import fitz,sys
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
dest=Path(sys.argv[2])
supp=sys.argv[3]=='TRUE'
title="Figure S34. Impact of host factors and geographic scales on gut virome alpha and beta diversity, related to Figure 7" if supp else 'Figure 7'
with fitz.open(sys.argv[1]) as src, fitz.open() as doc:
    assert len(src)==1 and not src[0].get_images()
    for num in range(1,src.xref_length()):
        if '/BaseFont /Helvetica' in src.xref_object(num):
            src.xref_set_key(num,"Encoding","/WinAnsiEncoding")
    W,H=595,842
    page=doc.new_page(width=W,height=H)
    page.show_pdf_page(page.rect,src,0)
    if supp:
        for family,file in [('TimesR','times.ttf'),('TimesB','timesbd.ttf')]:
            pdfmetrics.registerFont(TTFont(family,str(Path(sys.argv[4])/file)))
        buf=BytesIO()
        cv=canvas.Canvas(buf,pagesize=(W,H),invariant=1)
        y=H-620
        margin=47
        cv.setFont('TimesB',10)
        assert pdfmetrics.stringWidth(title,'TimesB',10)<W-2*margin
        cv.drawString(margin,y,title)
        cv.setFont('TimesR',9.5)
        y-=17
        paras=[
        "(A) Correlations between Faith’s phylogenetic diversity and HDI by country or territory. Linear regression lines for each country or territory with variation in HDI are shown. Lines are colored by region. Spearman correlations are shown in Table S40. Correlation coefficients varied in sign. Correlations reached nominal significance in Canada, China, Italy, Sweden, and the United States.",
        "(B) PCoA of unweighted UniFrac compositional dissimilarities at the vOTU level. Individual samples are shown in gray in the background. Mean positions of samples with the same geographic coordinates are shown. Locations are colored by median HDI.",
        "(C) Distribution of inter-sample compositional dissimilarities (unweighted UniFrac) by geographic distance (km). Geographic distances were calculated using the Haversine formula. The blue line represents the linear regression. Spearman ρ = 0.124.",
        "(D) PCoA of viral KEGG KO profiles. Dissimilarities were calculated using Canberra distances. Samples are colored by region as in (A). PERMANOVA with HDI, R² = 0.014, p = 0.001.",
        "(E) Ordination of viral composition (unweighted UniFrac) from three localities in Cameroon (left). Ordination restricted to rural and urban Béti samples is shown on the right. Samples were collected in Ngoantet (rural) and Yaoundé (urban). Viral composition differed by urbanism (PERMANOVA, p = 0.002).",
        "(F) Ordination of viral composition (unweighted UniFrac) in Ireland (left). Ordination restricted to samples from Cork with recorded ethnicity is shown on the right. Samples are colored by ethnicity. Viral composition differed among ethnic groups in Cork (PERMANOVA, q = 0.006)."]
        for para in paras:
            line=''
            for w in para.split()+[None]:
                if w is None or pdfmetrics.stringWidth(line+' '+w,'TimesR',9.5)>W-2*margin:
                    assert y>18
                    cv.drawString(margin,y,line)
                    y-=10.5
                    line=''
                if w is not None: line=(line+' '+w).strip()
        cv.save()
        with fitz.open(stream=buf.getvalue(),filetype='pdf') as cap:
            page.show_pdf_page(page.rect,cap,0)
    doc.set_metadata({'title':title})
    data=doc.tobytes(garbage=4,deflate=True,no_new_id=True)
with fitz.open(stream=data,filetype='pdf') as doc:
    page=doc[0]
    fitz.TOOLS.set_small_glyph_heights(True)
    words=page.get_text('words')
    assert set('ABCDEF' if supp else 'ABCDEFG') <= {w[4] for w in words}
    assert all(w[0]>=0 and w[1]>=0 and w[2]<=595 and w[3]<=842 for w in words)
if not dest.exists() or dest.read_bytes()!=data:
    dest.write_bytes(data)
)-----"
  invisible(run_py(code,c(plot,dest,supp,fonts,nrow(z$D),min_d_samples),render=TRUE))
}

association_tests <- function() {
  d <- results$data
  x <- data.frame(HDI=d$HDI,Industrialization=factor(d$industrialism),
                  Bacterial_richness=as.numeric(Matrix::rowSums(a$bpa>0)),
                  Bacterial_composition=ord$coords[,"C1"],Bacterial_functions=ord$coords[,"F1"],
                  Health=factor(d$diagnosis),Latitude=places$latitude,Longitude=places$longitude,
                  Age=d$age,Sex=factor(d$sex),BMI=d$bmi)
  set.seed(seed)
  permutations <- permute::shuffleSet(nrow(d),nset=perms)
  tests <- function(distance,measure) {
    z <- forward(distance/max(distance),x,permutations)$candidates
    z[step==1L,.(Trait=measure,Factor=term,R2=r2,p=p)]
  }
  beta <- rbindlist(list(tests(ord$uf,"UniFrac"),tests(suppinfo$aitchison,"Aitchison"),
                         tests(suppinfo$canberra,"Canberra")))
  check <- merge(beta,sup$tests[model=="Univariate PERMANOVA",.(Trait=outcome,Factor=predictor,R2,p)],
                 by=c("Trait","Factor"))
  stopifnot(nrow(check)==5L,max(abs(check$R2.x-check$R2.y))<1e-9,all(check$p.x==check$p.y))
  y <- data.frame(PD=d$PD,Shannon=d$Shannon,KO_richness=d$KO_richness,bacterial_PD=bacterial_pd(a))
  x$Sex <- as.integer(d$sex=="female")
  x$Industrialization <- as.integer(d$industrialism=="Industrialized")
  alpha <- rbindlist(lapply(names(y),function(metric) {
    rbindlist(lapply(setdiff(names(x),"Health"),function(variable) {
      test <- cor.test(x[[variable]],y[[metric]],method="spearman",exact=FALSE)
      data.table(Trait=metric,Factor=variable,rho=unname(test$estimate),p=test$p.value)
    }))
  }))
  list(alpha=alpha,beta=beta)
}
assoc <- cached("associations",list(fingerprint,places,results$data,ord$coords,body(forward),
                                     body(viral_distances),seed,perms),association_tests)

variance_sheets <- function() {
  d <- results$data
  c_vars <- paste0("C",1:10)
  f_vars <- paste0("F",1:10)
  x <- data.frame(Latitude=places$latitude,Longitude=places$longitude,
                  Age=d$age,Sex=factor(d$sex),BMI=d$bmi,ord$coords[,c(c_vars,f_vars)],
                  Health=factor(d$diagnosis),HDI=d$HDI)
  y <- cbind(PD=d$PD,Shannon=d$Shannon,Richness=d$KO_richness,ord$coords[,1:15])
  pt <- results$part
  extra <- function(response) {
    fit <- function(v) lm(response~.,data=x[,v,drop=FALSE])
    full <- fit(names(x))
    null <- fit(names(x)[1:5])
    pair <- fit(c(names(x)[1:5],c_vars,f_vars))
    anthro <- fit(setdiff(names(x),c("Age","Sex","BMI")))
    geography <- fit(setdiff(names(x),c("Latitude","Longitude")))
    total <- sum(anova(full)$`Sum Sq`)
    c(total=total,maxCF=(deviance(null)-deviance(pair))/total,
      rawMaxCF=anova(null,pair)[2,6],anthro=(deviance(anthro)-deviance(full))/total,
      geo=(deviance(geography)-deviance(full))/total,full=1-deviance(full)/total)
  }
  ext <- as.data.table(t(vapply(pt$measure,function(k)extra(y[,k]),numeric(6))))
  stopifnot(max(abs(ext$full-pt$full))<1e-9)
  trait <- c(PD="Alpha_PhyloDiv.PD",Shannon="Alpha_Shannon",Richness="Alpha_KEGG",
             setNames(paste0("Beta_UniFrac",1:5),paste0("U",1:5)),
             setNames(paste0("Beta_Aitchison",1:5),paste0("A",1:5)),
             setNames(paste0("Beta_KEGG",1:5),paste0("K",1:5)))
  tab <- data.table(Trait=unname(trait[pt$measure]),`Total Variance`=ext$total,
                    `R2 Full`=pt$full,`R2 Null`=pt$base)
  labels <- c("Bacterial composition","Bacterial functions","Composition and functions","Health status","HDI")
  total <- cbind(pt$maxC,pt$maxF,ext$maxCF,pt$maxH,pt$maxI)
  total_p <- cbind(pt$rawMaxC,pt$rawMaxF,ext$rawMaxCF,pt$rawMaxH,pt$rawMaxI)
  marginal <- cbind(pt$C,pt$F,pt$C+pt$F+pt$shared2,pt$H,pt$I)
  marginal_p <- cbind(pt$rawC,pt$rawF,pt$rawCF,pt$rawH,pt$rawI)
  tab[,paste("R2",labels):=as.data.table(total)]
  tab[,paste("P-value",labels):=as.data.table(total_p)]
  tab[,paste("Padj-value",labels[-3]):=pt[,.(pmC,pmF,pmH,pmI)]]
  tab[,paste("R2",labels,"(marg)"):=as.data.table(marginal)]
  tab[,`:=`(`R2 Anthropometrics (marg)`=ext$anthro,`R2 Geography (marg)`=ext$geo)]
  tab[,paste("P-value",labels,"(marg)"):=as.data.table(marginal_p)]
  tab[,paste("Padj-value",labels,"(marg)"):=pt[,.(pC,pF,pCF,pH,pI)]]
  setorder(tab,Trait)
  tab
}
variance <- cached("variance",list(fingerprint,results$part,places,ord$coords,results$data),variance_sheets)

association_blocks <- function(z) {
  d <- z$data
  country <- z$D
  blocks <- list()
  block <- function(title,tab) blocks[[title]] <<- tab
  correlation <- function(outcome,predictor)
    assoc$alpha[Trait==outcome & Factor==predictor,.(rho,`p-value`=p)]
  perm <- function(metric,predictor) {
    df <- if (predictor=="Health") uniqueN(d$diagnosis)-1L else 1L
    assoc$beta[Trait==metric & Factor==predictor,
      .(R2,F=R2*(nrow(d)-df-1L)/(df*(1-R2)),`p-value`=p)]
  }
  label <- "Correlation between Faith's phylogenetic diversity of vOTU-level taxonomic profiles and"
  block(paste(label,"HDI"),correlation("PD","HDI"))
  block("Correlation between Shannon diversity of vOTU-level taxonomic profiles and HDI",
        correlation("Shannon","HDI"))
  by_country <- sup$A[n_HDI>1,.(Country=countrycode(country,"iso2c","country.name.en"),
                               rho,`p-value`=p)][order(Country)]
  stopifnot(!anyNA(by_country),nrow(by_country)==sum(sup$A$n_HDI>1))
  block("Within-country correlations between Faith's PD of vOTU-level taxonomic profiles and HDI",by_country)
  vars <- c(Bacterial_composition="PC1 bacterial composition",Bacterial_functions="PC1 bacterial functions",
            Latitude="latitude",Age="age",BMI="BMI")
  for (v in names(vars)) block(paste(label,vars[v]),correlation("PD",v))
  block(paste(label,"sex"),d[,.(meanF=mean(PD[sex=="female"]),meanM=mean(PD[sex=="male"]),
             `Wilcoxon p-value`=wilcox.test(PD~sex,exact=FALSE)$p.value)])
  probs <- Diagonal(x=1/rowSums(a$vk)) %*% a$vk
  probs@x <- -probs@x*log(probs@x)
  sh <- cor.test(rowSums(probs),d$HDI,method="spearman",exact=FALSE)
  block("Correlation between Shannon diversity of KEGG KO profiles and HDI",
        data.table(rho=unname(sh$estimate),`p-value`=sh$p.value))
  block("PERMANOVA test between Aitchison compositional dissimilarities and HDI",perm("Aitchison","HDI"))
  block("Correlation between Faith's phylogenetic diversity of bacterial species and HDI",
        correlation("bacterial_PD","HDI"))
  block(paste(label,"bacterial richness"),correlation("PD","Bacterial_richness"))
  block("Correlation between KEGG KO richness and HDI",correlation("KO_richness","HDI"))
  block("Viral phylogenetic diversity by industrialization",
        d[,.(Samples=.N,Median=median(PD)),by=.(Industrialization=industrialism)][order(Industrialization)])
  block("Viral phylogenetic diversity by bacterial richness",
        d[,.(Minimum=min(bacterial_richness),Maximum=max(bacterial_richness),Median=median(PD)),
          by=.(Quintile=rich_q)][order(Quintile)])
  block("Within-quintile UniFrac compositional dissimilarities by HDI",
        rbindlist(lapply(seq_along(z$C),function(i) data.table(Quintile=i,Samples=sum(d$hdi_q==i),
                  Pairs=length(z$C[[i]]),Median=median(z$C[[i]])))))
  f <- c(HDI="HDI",Industrialization="industrialization",Bacterial_richness="bacterial richness",
         vars,Longitude="longitude",Sex="sex",Health="health status")
  for(v in names(f)) block(paste("PERMANOVA test between UniFrac compositional dissimilarities and",f[v]),
                           perm("UniFrac",v))
  block("PERMANOVA test between Canberra dissimilarities of KEGG KO profiles and HDI",perm("Canberra","HDI"))
  block("Correlation between UniFrac compositional dissimilarities and geographic distance",
        sup$C[,.(Pairs=n_pairs,rho,estimate=slope)])
  fit <- function(model,term,null=NULL) {
    sm <- summary(model)
    r2 <- if(is.null(null)) sm$r.squared else 1-deviance(model)/deviance(null)
    data.table(estimate=sm$coefficients[term,1],std.error=sm$coefficients[term,2],
               statistic=sm$coefficients[term,3],p.value=sm$coefficients[term,4],R2=r2)
  }
  for(v in c("PD","bacterial_PD")) {
    u <- d[,.(country,HDI,y=get(v))]
    trait <- if(v=="PD") "viral" else "bacterial"
    block(paste("Linear regression of",trait,"phylogenetic diversity on HDI"),fit(lm(y~HDI,u),"HDI"))
    block(paste("Within-country regression of",trait,"phylogenetic diversity on HDI"),
          fit(lm(y~factor(country)+HDI,u),"HDI",lm(y~factor(country),u)))
  }
  block("Regression of median SES MPD on median HDI by country or territory",fit(lm(y~x,country),"x"))
  block("Median HDI and SES MPD by country or territory",
        country[,.(Country=label,Samples=n,HDI=x,SES_MPD=y)])
  block("PERMANOVA test between UniFrac compositional dissimilarities and urbanism in B\u00e9ti samples",
        data.table(R2=populations$E$R2,F=populations$E$F,`p-value`=populations$E$p))
  block("Within-locality PERMANOVA tests between UniFrac compositional dissimilarities and ethnicity",
        populations$comparisons)
  block("Forward selection of factors associated with UniFrac compositional dissimilarities",
        results$E[,.(Factor=fcase(group=="C",paste("Bacterial composition",label),
                                  group=="F",paste("Bacterial functions",label),default=label),
                     R2=r2,F=F_stat,`p-value`=p)])
  blocks
}
leave_one_out <- function(d) {
  tab <- rbindlist(lapply(seq_len(nrow(d)),function(i) {
    m <- coef(summary(lm(y~x,d[-i])))[2,]
    data.table(left_out_country=d$label[i],estimate=m[1],std.error=m[2],statistic=m[3],p.value=m[4])
  }))
  tab[,sig:=fcase(p.value<.001,"***",p.value<.01,"**",p.value<.05,"*",default="ns")]
  tab
}

write_s40 <- function(blocks,variance,loo) {
  book <- createWorkbook(creator="Authors")
  modifyBaseFont(book,fontName="Calibri",fontSize=12)
  sheets <- c("AlphaBeta_HDI","AlphaBeta_VarPartitioning","SES_MPD_Leave-one-country-out")
  for (nm in sheets) addWorksheet(book,nm)
  bold <- createStyle(textDecoration="bold")
  sci <- createStyle(numFmt="0.00E+00")
  write_table <- function(sheet,tab,start,header=NULL) {
    names(tab) <- sub("^Padj-value", "q-value", names(tab))
    stopifnot(!anyDuplicated(names(tab)))
    writeData(book,sheet,tab,startRow=start,headerStyle=header)
    for (j in grep("^([PpqQ][-.]value|Wilcoxon p-value)",names(tab))) {
      x <- tab[[j]]
      small <- which(x<1e-4 & x>=1e-300)
      if(length(small)) addStyle(book,sheet,sci,rows=start+small,cols=j,gridExpand=TRUE)
      for (i in which(x<1e-300))
        writeData(book,sheet,"<1e-300",startRow=start+i,startCol=j,colNames=FALSE)
    }
  }
  row <- 1L
  for(title in names(blocks)) {
    writeData(book,1,title,startRow=row,colNames=FALSE)
    addStyle(book,1,bold,rows=row,cols=1)
    write_table(1,blocks[[title]],row+1L)
    row <- row+nrow(blocks[[title]])+3L
  }
  setColWidths(book,1,1:5,c(35,18,22,18,18))
  write_table(2,variance,1,bold)
  setColWidths(book,2,seq_along(variance),pmax(c(24,rep(17,ncol(variance)-1)),nchar(names(variance))+4))
  write_table(3,loo,1,bold)
  setColWidths(book,3,1:6,c(23,17,17,17,17,11))
  n <- nrow(loo)+1L
  writeData(book,3,c("Mean","Median"),startRow=n+3L,colNames=FALSE)
  writeFormula(book,3,sprintf(c("AVERAGE(B2:B%d)","MEDIAN(B2:B%d)"),n),startCol=2,startRow=n+3L)
  writeData(book,3,c("Max P","Min P"),startCol=4,startRow=n+3L,colNames=FALSE)
  writeFormula(book,3,sprintf(c("MAX(E2:E%d)","MIN(E2:E%d)"),n),startCol=5,startRow=n+3L)
  out <- file.path(tempdir(),table_file)
  book$worksheets_rels <- lapply(book$worksheets_rels,function(rel) rel[!grepl("drawings/",rel)])
  bounds <- c(paste0("E",row-2L),paste0(int2col(ncol(variance)),nrow(variance)+1L),paste0("F",n+4L))
  for (i in seq_along(bounds)) book$worksheets[[i]]$dimension <- sprintf('<dimension ref="A1:%s"/>',bounds[i])
  saveWorkbook(book,out,overwrite=TRUE)
  stopifnot(identical(getSheetNames(out),sheets),
            nrow(read.xlsx(out,sheet=2))==nrow(variance),
            nrow(read.xlsx(out,sheet=3))==nrow(loo)+2L)
  dest <- file.path(output,table_file)
  stopifnot(file.copy(out,dest,overwrite=TRUE),
            identical(unname(tools::md5sum(out)),unname(tools::md5sum(dest))))
}

panels <- prepare_panels()
table40 <- cached("table46",list(fingerprint,results$E,sup$A,sup$C,assoc,results$data,populations,
                                 body(association_blocks),body(prepare_panels),min_d_samples,body(leave_one_out)),
                  function() list(associations=association_blocks(panels),loo=leave_one_out(panels$D)))
write_s40(table40$associations,variance,table40$loo)
export_figure7(panels)
export_figure7(panels,TRUE)
writeLines(capture.output(sessionInfo()),session_file)

