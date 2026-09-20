args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
root <- normalizePath(args[1],winslash='/',mustWork=TRUE)
reference <- normalizePath(args[2],winslash='/',mustWork=TRUE)
stopifnot(root!=reference)
out <- args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(jsonlite);library(edgeR)})
atol <- 1e-10;rtol <- 1e-12;records <- list()
record <- function(path,pass,elements=NA_real_,error=NA_real_,detail='') {
 records[[length(records)+1L]] <<- list(path=path,pass=isTRUE(pass),elements=elements,max_abs_error=error,detail=detail)
}
check <- function(a,b,path) {
 if(is.data.frame(a)||is.data.frame(b)) {
  if(!is.data.frame(a)||!is.data.frame(b)||!identical(names(a),names(b))||!identical(dim(a),dim(b))) {record(path,FALSE,detail='Data frame structure differs');return()}
  for(n in names(a))check(a[[n]],b[[n]],paste0(path,'/',n))
  return()
 }
 if(is.list(a)||is.list(b)) {
  if(!is.list(a)||!is.list(b)||!identical(names(a),names(b))||length(a)!=length(b)){record(path,FALSE,detail='List structure differs');return()}
  for(i in seq_along(a))check(a[[i]],b[[i]],paste0(path,'/',if(is.null(names(a)))i else names(a)[i]))
  return()
 }
 if(!identical(dim(a),dim(b))||!identical(dimnames(a),dimnames(b))||!identical(names(a),names(b))||length(a)!=length(b)){record(path,FALSE,detail='Array structure or labels differ');return()}
 if(is.numeric(a)&&is.numeric(b)) {
  valid <- is.finite(a)&is.finite(b)
  specials <- identical(is.na(a),is.na(b))&&identical(is.nan(a),is.nan(b))&&identical(is.infinite(a),is.infinite(b))&&identical(a[is.infinite(a)],b[is.infinite(b)])
  delta <- abs(a[valid]-b[valid]);err <- if(length(delta))max(delta) else 0
  record(path,specials&&all(delta<=atol+rtol*abs(b[valid])),length(a),err)
 }else record(path,identical(as.character(a),as.character(b)),length(a))
}
read <- function(base,p)readRDS(file.path(base,p))
path <- 'outputs/publication_bootstrap_v1/bootstrap_single_scores.rds'
check(read(root,path),read(reference,path),path)
path <- 'work/publication_bootstrap_v1/draws.rds'
check(read(root,path),read(reference,path),path)
path <- 'work/publication_bootstrap_v1/count_models.rds'
a <- read(root,path);b <- read(reference,path)
record(paste0(path,'/ordered_model_names'),identical(names(a),names(b)),length(a))
# Historical matched-total15 metadata carries total16 normalization annotations.
# Verify their origin before removing only these fields from comparison copies.
extra <- c('group.1','lib.size.1','norm.factors.1')
base <- c('group','lib.size','norm.factors')
ix <- match(b$total_Ductal15$y$samples$sample,b$total16$y$samples$sample)
stopifnot(!anyNA(ix))
for(field in c('y','fit')) {
 old_samples<-b$total_Ductal15[[field]]$samples
 new_samples<-a$total_Ductal15[[field]]$samples
 stopifnot(identical(setdiff(names(old_samples),names(new_samples)),extra),length(setdiff(names(new_samples),names(old_samples)))==0L)
 for(i in seq_along(extra))stopifnot(identical(old_samples[[extra[i]]],b$total16$y$samples[[base[i]]][ix]))
 b$total_Ductal15[[field]]$samples<-old_samples[,!names(old_samples)%in%extra,drop=FALSE]
 record(paste0('total_Ductal15/',field,'/verified_legacy_annotation_origin'),TRUE,45,0,'Only inherited total16 group.1/lib.size.1/norm.factors.1 removed from reference comparison copy; active normalization unchanged')
}
for(n in intersect(names(a),names(b))) {
 check(a[[n]]$y$counts,b[[n]]$y$counts,paste0(n,'/counts'))
 check(a[[n]]$y$samples,b[[n]]$y$samples,paste0(n,'/samples'))
 check(a[[n]]$design,b[[n]]$design,paste0(n,'/design'))
 check(unclass(a[[n]]$fit),unclass(b[[n]]$fit),paste0(n,'/QL_fit'))
}
diag_path <- 'outputs/publication_bootstrap_v1/bootstrap_diagnostics.csv.gz'
a <- read.csv(gzfile(file.path(root,diag_path)),check.names=FALSE)
b <- read.csv(gzfile(file.path(reference,diag_path)),check.names=FALSE)
a$seconds <- NULL;b$seconds <- NULL
check(a,b,diag_path)
result <- list(status=if(all(vapply(records,function(x)x$pass,logical(1))))'PASS' else 'FAIL',atol=atol,rtol=rtol,scope='All 2000 x 7 x 461 bootstrap doubles; all draw identities; all 15 count models counts, active samples, design and every QL fit field. Only verified inherited total16 annotations group.1/lib.size.1/norm.factors.1 in historical matched-total15 sample metadata normalized in comparison copies. All 12000 diagnostic rows except runtime seconds. Historical qlf/voom fits are outside the current manuscript chain.',checks=records)
write_json(result,file.path(out,'R_model_comparison.json'),auto_unbox=TRUE,pretty=TRUE,digits=16,na='null')
writeLines(capture.output(sessionInfo()),file.path(out,'R_comparison_sessionInfo.txt'))
cat(result$status,' checks ',length(records),'\n')
if(result$status!='PASS')quit(status=1L)
