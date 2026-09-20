stopifnot(nzchar(Sys.getenv('R_LIBS_USER')))
suppressPackageStartupMessages({library(edgeR);library(jsonlite);library(digest)})
out<-'outputs/publication_bootstrap_v1';work<-'work/publication_bootstrap_v1'
hashes<-read.csv(file.path(out,'input_hashes.csv'))
stopifnot(all(vapply(hashes$path,function(p)digest(file=p,algo='sha256'),character(1))==hashes$sha256))
fingerprint<-digest(c(digest(file=file.path(out,'input_hashes.csv'),algo='sha256'),digest(file=file.path(out,'Analysis-Lock.json'),algo='sha256')),algo='sha256')
run_manifest<-file.path(work,'run_fingerprint.txt')
if(file.exists(run_manifest))stopifnot(identical(readLines(run_manifest),fingerprint))else writeLines(fingerprint,run_manifest)
inp<-readRDS(file.path(work,'bootstrap_inputs.rds'))
unit<-function(x){x[abs(x)<=1e-10]<-0;v<-sign(x)*rank(abs(x),ties.method='average')/(length(x)+1);z<-sqrt(sum(v*v));if(!is.finite(z)||z<=1e-10)stop('undefined direction');v/z}
one<-function(b){
 effects<-list();diagnostics<-list()
 for(n in c('bulk','external','total16','total_Ductal15','Ductal','Serous_acini')) {
  warn<-character();zero<-NA_integer_;unique_n<-NA_integer_;failed_genes<-NA_integer_;t0<-proc.time()[3]
  result<-tryCatch(withCallingHandlers({
   if(n %in% c('bulk','external')) {o<-inp$bulk[[n]];ix<-inp$draws[[n]][b,];unique_n<-length(unique(ix));q<-qr(o$design[ix,,drop=FALSE]);stopifnot(q$rank==ncol(o$design));z<-qr.coef(q,t(o$expr[,ix,drop=FALSE]))[o$coef,];names(z)<-rownames(o$expr);zero<-0L;failed_genes<-0L} else {
    o<-inp$counts[[n]];base<-if(n %in% c('total_Ductal15','Ductal'))'total15' else 'total16';src<-inp$counts[[if(base=='total15')'total_Ductal15' else 'total16']]$sample
    ix<-match(src[inp$draws[[base]][b,]],o$sample);stopifnot(!anyNA(ix));unique_n<-length(unique(ix))
    cc<-o$counts[,ix,drop=FALSE];colnames(cc)<-paste0('draw',b,'_slot',seq_along(ix));zero<-sum(rowSums(cc)==0)
    group<-factor(o$group[ix],levels=c('HC','SjS'));design<-model.matrix(~group)
    stopifnot(qr(design)$rank==ncol(design))
    y<-normLibSizes(DGEList(cc,group=group),method='TMM');stopifnot(all(is.finite(y$samples$norm.factors)),all(y$samples$norm.factors>0),all(y$samples$lib.size>0))
    fit<-glmQLFit(y,design,robust=TRUE,legacy=FALSE);failed_genes<-sum(fit$failed,na.rm=TRUE)
    if(failed_genes>0)stop('edgeR reported failed genes')
    z<-setNames(fit$coefficients[,2]/log(2),rownames(cc))
   }
   if(!all(is.finite(z)))stop('nonfinite coefficients');z
  },warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  ok<-!inherits(result,'error');if(ok)effects[[n]]<-result
  diagnostics[[n]]<-data.frame(draw=b,context=n,success=ok,unique_source_donors=unique_n,allzero_genes=zero,failed_genes=failed_genes,seconds=unname(proc.time()[3]-t0),warnings=paste(unique(warn),collapse=' | '),error=if(ok)'' else conditionMessage(result))
 }
 scores<-matrix(NA_real_,nrow(inp$views),length(inp$profiles),dimnames=list(inp$views$view,inp$profiles))
 for(i in seq_len(nrow(inp$views))){v<-inp$views[i,];if(is.null(effects[[v$context]]))next
  z<-tryCatch({u<-unit(effects[[v$context]][inp$domains[[v$domain]]]);-as.numeric(crossprod(u,inp$directions[[v$domain]]))},error=function(e)e)
  if(inherits(z,'error')){diagnostics[[paste0('score_',i)]]<-data.frame(draw=b,context=paste0('score_',v$view),success=FALSE,unique_source_donors=NA,allzero_genes=NA,failed_genes=NA,seconds=0,warnings='',error=conditionMessage(z))}else scores[i,]<-z
 }
 list(draw=b,scores=scores,diagnostics=do.call(rbind,diagnostics))
}
dir.create(file.path(work,'chunks'),showWarnings=FALSE)
cl<-parallel::makePSOCKcluster(8,outfile=file.path(work,'worker.log'))
parallel::clusterCall(cl,function(root){setwd(root);stopifnot(nzchar(Sys.getenv('R_LIBS_USER')));suppressPackageStartupMessages(library(edgeR));NULL},getwd())
parallel::clusterExport(cl,c('inp','unit','one'),envir=environment())
started<-Sys.time()
for(start in seq(1,inp$B,by=40)){
 end<-min(inp$B,start+39);p<-file.path(work,'chunks',sprintf('draws_%04d_%04d.rds',start,end))
 if(file.exists(p)){old<-readRDS(p);stopifnot(identical(old$fingerprint,fingerprint),identical(vapply(old$results,function(x)x$draw,integer(1)),seq.int(start,end)));cat('resume existing',end,'\n');next}
 ans<-parallel::parLapplyLB(cl,seq.int(start,end),one);saveRDS(list(fingerprint=fingerprint,results=ans),p)
 d<-do.call(rbind,lapply(ans,function(x)x$diagnostics));cat(format(Sys.time()),'completed',end,'/',inp$B,'model failures',sum(!d$success),'elapsed',round(as.numeric(difftime(Sys.time(),started,units='mins')),2),'min\n');flush.console()
}
parallel::stopCluster(cl)
chunks<-list.files(file.path(work,'chunks'),full.names=TRUE,pattern='^draws_.*rds$');results<-unlist(lapply(chunks,function(p){x<-readRDS(p);stopifnot(identical(x$fingerprint,fingerprint));x$results}),recursive=FALSE)
stopifnot(length(results)==inp$B,identical(vapply(results,function(x)x$draw,integer(1)),seq_len(inp$B)))
diagnostics<-do.call(rbind,lapply(results,function(x)x$diagnostics));write.csv(diagnostics,gzfile(file.path(out,'bootstrap_diagnostics.csv.gz')),row.names=FALSE)
arr<-array(NA_real_,c(inp$B,nrow(inp$views),length(inp$profiles)),dimnames=list(draw=seq_len(inp$B),view=inp$views$view,profile=inp$profiles))
for(b in seq_len(inp$B))arr[b,,]<-results[[b]]$scores
saveRDS(arr,file.path(out,'bootstrap_single_scores.rds'))
con<-gzfile(file.path(out,'bootstrap_single_scores.csv.gz'),'wt');writeLines('draw,view,profile,single',con)
for(i in seq_len(nrow(inp$views))){tab<-data.frame(draw=rep(seq_len(inp$B),length(inp$profiles)),view=inp$views$view[i],profile=rep(inp$profiles,each=inp$B),single=as.vector(arr[,i,]));write.table(tab,con,sep=',',row.names=FALSE,col.names=FALSE,quote=FALSE)};close(con)
capture.output(sessionInfo(),file=file.path(out,'production_sessionInfo.txt'))
write_json(list(completed_at=as.character(Sys.time()),attempts=inp$B,model_attempts=nrow(diagnostics),failed=sum(!diagnostics$success),score_finite_fraction=mean(is.finite(arr)),elapsed_minutes=as.numeric(difftime(Sys.time(),started,units='mins'))),file.path(out,'production_status.json'),pretty=TRUE,auto_unbox=TRUE)
cat('COMPLETE\n')
