args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop('Usage: Rscript reproduce_arrays.R config.json output_directory')
cfg <- normalizePath(args[1],mustWork=TRUE)
out <- chartr(intToUtf8(92),'/',args[2])
if(dir.exists(out) && length(list.files(out,all.files=TRUE,no..=TRUE))) stop('Refusing nonempty output directory')
if(!requireNamespace('jsonlite',quietly=TRUE)) stop('jsonlite must be installed in configured R_LIBS_USER')
c <- jsonlite::fromJSON(cfg)
for(p in unlist(c$paths)) stopifnot(file.exists(p))
suppressPackageStartupMessages({library(affy);library(limma);library(digest)})
dir.create(out,recursive=TRUE,showWarnings=FALSE)
start <- proc.time()[3]
hashes <- data.frame(role=names(c$paths),path=unlist(c$paths),sha256=vapply(c$paths,function(p)digest(file=p,algo='sha256'),character(1)))
write.csv(hashes,file.path(out,'source_hashes.csv'),row.names=FALSE)
readmeta <- function(p) read.csv(p,fileEncoding='UTF-8-BOM',stringsAsFactors=FALSE)
process <- function(name,expected) {
  archive <- c$paths[[paste0(name,'_archive')]]
  meta <- readmeta(c$paths[[paste0(name,'_manifest')]])
  files <- untar(archive,list=TRUE)
  stopifnot(length(files)==expected,all(grepl('^GSM[0-9]+.*[.]CEL[.]gz$',files,ignore.case=TRUE)),!any(grepl('[/\\\\]',files)))
  cel <- file.path(out,paste0(name,'_cel'));dir.create(cel)
  untar(archive,exdir=cel)
  fp <- list.files(cel,full.names=TRUE)
  ids <- sub('^(GSM[0-9]+).*','\\1',basename(fp))
  stopifnot(!anyDuplicated(ids),setequal(ids,meta$sample_id))
  fp <- fp[match(meta$sample_id,ids)]
  # Always reprocess CEL files; never read a cached ExpressionSet.
  eset <- justRMA(filenames=basename(fp),celfile.path=cel,verbose=TRUE)
  x <- exprs(eset);colnames(x)<-meta$sample_id
  stopifnot(nrow(x)==54675,ncol(x)==expected,all(is.finite(x)))
  saveRDS(x,file.path(out,paste0(name,'_RMA.rds')))
  list(x=x,meta=meta)
}
bulk <- process('bulk',49)
external <- process('external',15)
ann_lines <- readLines(gzfile(c$paths$annotation),warn=FALSE)
i <- which(ann_lines=='!platform_table_begin');j <- which(ann_lines=='!platform_table_end')
stopifnot(length(i)==1,length(j)==1,j>i)
ann <- read.delim(text=paste(ann_lines[(i+1):(j-1)],collapse='\n'),check.names=FALSE,stringsAsFactors=FALSE,colClasses='character',na.strings=NULL)
ann <- ann[,c('ID','Gene symbol','Gene ID')];names(ann)<-c('probe_id','gene_symbol','entrez_id')
ok <- grepl('^[A-Za-z0-9_.-]+$',ann$gene_symbol) & grepl('^[0-9]+$',ann$entrez_id) & ann$gene_symbol!='---'
ann <- ann[ok & ann$probe_id %in% rownames(bulk$x),]
ann$mean_RMA <- rowMeans(bulk$x[ann$probe_id,,drop=FALSE])
ann <- ann[order(ann$gene_symbol,-ann$mean_RMA,ann$probe_id),]
ann <- ann[!duplicated(ann$gene_symbol),]
frozen <- read.csv(c$paths$probe_selection)
stopifnot(identical(ann$gene_symbol,frozen$gene_symbol),identical(ann$probe_id,frozen$probe_id))
write.csv(ann,file.path(out,'gene_probe_selection.csv'),row.names=FALSE)
checks <- list(probe_selection_identical=TRUE,selected_genes=nrow(ann),historical_matrix_comparisons='NOT_RUN_NO_REFERENCE')
for(name in c('bulk','external')) {
  z <- if(name=='bulk')bulk else external
  y <- z$x[ann$probe_id,,drop=FALSE];rownames(y)<-ann$gene_symbol
  saveRDS(y,file.path(out,paste0(name,'_gene_expression.rds')))
  if(name=='bulk') {
    keep <- z$meta$group %in% c('pSS','Sicca')
    md <- transform(z$meta[keep,],group=factor(group,levels=c('Sicca','pSS')),batch=factor(batch))
    design <- model.matrix(~batch+group,md)
  } else {
    keep <- tolower(as.character(z$meta$include_primary))=='true'
    md <- transform(z$meta[keep,],group=factor(group,levels=c('non_SS','SS')))
    design <- model.matrix(~group,md)
  }
  fit <- lmFit(y[,keep,drop=FALSE],design)
  effect <- fit$coefficients[,ncol(design)]
  write.csv(data.frame(gene_symbol=names(effect),logFC=unname(effect)),file.path(out,paste0(name,'_primary_effect.csv')),row.names=FALSE)
  checks[[name]] <- list(source_samples=ncol(y),primary_samples=sum(keep),genes=nrow(y),RMA_entries=length(z$x),gene_entries=length(y),design_rank=qr(design)$rank)
}
checks$elapsed_seconds <- unname(proc.time()[3]-start)
checks$source <- 'Reprocessed original CEL archives; fixed manifests and annotation; no cached RMA input to computation'
checks$environment <- 'Existing explicit R library; not a new package installation'
checks$script_sha256 <- digest(file=sub('^--file=','',commandArgs()[grepl('^--file=',commandArgs())]),algo='sha256')
jsonlite::write_json(checks,file.path(out,'reproduction_checks.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
print(checks)
