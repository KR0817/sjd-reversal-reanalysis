stopifnot(nzchar(Sys.getenv('R_LIBS_USER')))
suppressPackageStartupMessages({library(edgeR);library(jsonlite);library(digest)})
out <- 'outputs/publication_bootstrap_v1';work <- 'work/publication_bootstrap_v1'
models <- readRDS(file.path(work,'count_models.rds'))
drug <- as.matrix(read.csv(gzfile(file.path(work,'drug_effects.csv.gz')),row.names=1,check.names=FALSE))
unit <- function(x) {
 x[abs(x)<=1e-10]<-0;v<-sign(x)*rank(abs(x),ties.method='average')/(length(x)+1)
 z<-sqrt(sum(v*v));if(!is.finite(z)||z<=1e-10)stop('undefined direction');v/z
}
bulk <- list()
for (name in c('bulk','external')) {
 if(name=='bulk') {p<-'outputs/public_run_v1/GSE40611_sample_manifest_v1.csv';e<-'work/public_run_v1/derived/GSE40611_gene_expression.rds'} else {p<-'outputs/public_run_v2/GSE23117_sample_manifest_v1.csv';e<-'work/public_run_v2/derived/GSE23117_fixed_gene_expression.rds'}
 meta<-read.csv(p,fileEncoding='UTF-8-BOM');meta<-meta[tolower(as.character(meta$include_primary))=='true',]
 stopifnot('sample_id' %in% names(meta),!anyNA(meta$sample_id))
 expr<-readRDS(e)[,meta$sample_id,drop=FALSE]
 if(name=='bulk') {meta$group<-factor(meta$group,levels=c('Sicca','pSS'));meta$batch<-factor(meta$batch);design<-model.matrix(~batch+group,meta);strata<-interaction(meta$batch,meta$group,drop=TRUE)} else {meta$group<-factor(meta$group,levels=c('non_SS','SS'));design<-model.matrix(~group,meta);strata<-meta$group}
 bulk[[name]]<-list(expr=expr,meta=meta,design=design,strata=strata,coef=ncol(design))
}
common<-rownames(drug)
domains<-list(historical=common,ductal=Reduce(intersect,list(common,rownames(models$Ductal$y),rownames(models$total_Ductal15$y))),serous=Reduce(intersect,list(common,rownames(models$Serous_acini$y),rownames(models$total16$y))),all_types=Reduce(intersect,c(list(common),lapply(models,function(o)rownames(o$y)))))
stopifnot(length(domains$all_types)>=1000)
directions<-lapply(domains,function(g)apply(drug[g,,drop=FALSE],2,unit))
counts<-lapply(models,function(o)list(counts=o$y$counts,group=factor(o$y$samples$group,levels=c('HC','SjS')),sample=o$y$samples$sample))
point_effect<-lapply(models,function(o)setNames(o$fit$coefficients[,2]/log(2),rownames(o$y)))
for(name in names(bulk)){o<-bulk[[name]];stopifnot(nrow(o$design)==ncol(o$expr),qr(o$design)$rank==ncol(o$design));point_effect[[name]]<-setNames(qr.coef(qr(o$design),t(o$expr))[o$coef,],rownames(o$expr))}
views<-data.frame(view=c('bulk','external','total16','total_Ductal15','Ductal','total16_serous','Serous'),context=c('bulk','external','total16','total_Ductal15','Ductal','total16','Serous_acini'),domain=c('historical','historical','historical','ductal','ductal','serous','serous'))
score<-function(effect,domain){u<-unit(effect[domains[[domain]]]);a<-as.numeric(crossprod(u,directions[[domain]]));names(a)<-colnames(drug);-a}
point<-do.call(rbind,lapply(seq_len(nrow(views)),function(i){v<-views[i,];data.frame(view=v$view,domain=v$domain,profile=colnames(drug),single=score(point_effect[[v$context]],v$domain))}))
allpoint<-do.call(rbind,lapply(names(point_effect),function(n)data.frame(context=n,profile=colnames(drug),single=score(point_effect[[n]],'all_types'))))
write.csv(point,file.path(out,'point_single_scores.csv'),row.names=FALSE)
write.csv(allpoint,file.path(out,'all_type_point_single_scores.csv'),row.names=FALSE)
# Baseline validation is separate from production input construction.
errors<-numeric(0)
set.seed(20260919);B<-2000L
draw<-function(strata)t(replicate(B,unlist(lapply(split(seq_along(strata),strata),function(j)sample(j,length(j),replace=TRUE)),use.names=FALSE)))
draws<-list(bulk=draw(bulk$bulk$strata),external=draw(bulk$external$strata),total16=draw(counts$total16$group),total15=draw(counts$total_Ductal15$group))
drawmap<-do.call(rbind,lapply(names(draws),function(n){ids<-switch(n,bulk=bulk$bulk$meta$sample_id,external=bulk$external$meta$sample_id,total16=counts$total16$sample,total15=counts$total_Ductal15$sample);m<-draws[[n]];data.frame(draw=rep(seq_len(B),each=ncol(m)),stratum_context=n,slot=rep(seq_len(ncol(m)),B),source_index=as.vector(t(m)),source_id=ids[as.vector(t(m))])}))
write.csv(drawmap,gzfile(file.path(out,'donor_draws.csv.gz')),row.names=FALSE)
saveRDS(draws,file.path(work,'draws.rds'))
production_counts<-counts[c('total16','total_Ductal15','Ductal','Serous_acini')]
saveRDS(list(counts=production_counts,bulk=bulk,domains=domains,directions=directions,views=views,draws=draws,profiles=colnames(drug),B=B),file.path(work,'bootstrap_inputs.rds'))
write_json(domains,file.path(out,'gene_domains.json'),pretty=TRUE,auto_unbox=TRUE)
write.csv(data.frame(domain=names(domains),genes=lengths(domains)),file.path(out,'gene_domain_sizes.csv'),row.names=FALSE)
sourcepaths<-c('work/publication_bootstrap_v1/count_models.rds','work/publication_bootstrap_v1/drug_effects.csv.gz','work/publication_bootstrap_v1/bootstrap_inputs.rds','work/publication_bootstrap_v1/draws.rds','work/publication_bootstrap_v1/prepare_bootstrap.R','work/publication_bootstrap_v1/prepare_drugs.py','work/publication_bootstrap_v1/run_bootstrap.R','outputs/public_run_v1/GSE40611_sample_manifest_v1.csv','outputs/public_run_v2/GSE23117_sample_manifest_v1.csv','work/public_run_v1/derived/GSE40611_gene_expression.rds','work/public_run_v2/derived/GSE23117_fixed_gene_expression.rds','outputs/public_run_v7/total_fits.rds','outputs/public_run_v4/SG_pseudobulk_samples.csv','outputs/public_review_v9/itcm/common_library_lock.json')
hashes<-data.frame(path=sourcepaths,sha256=vapply(sourcepaths,function(p)digest(file=p,algo='sha256'),character(1)))
write.csv(hashes,file.path(out,'input_hashes.csv'),row.names=FALSE)
lock<-list(frozen_at=as.character(Sys.time()),stage='FROZEN_BEFORE_PRODUCTION',attempts=B,seed=20260919,workers=8,chunk_size=40,baseline_max_errors=as.list(errors),domain_sizes=as.list(lengths(domains)),units='donors; primary array sample as original subject proxy',count_model='Original fixed retained genes; fresh TMM and edgeR 4.8.2 glmQLFit robust=TRUE legacy=FALSE internal dispersion on full fitted gene universe, coefficient 2 / log(2)',array_model='Fixed original preprocessing/probe selection; OLS batch+group (discovery) or group (external); stratify batch x group (discovery) and group (external)',pairing='Synchronize total15/Ductal donor IDs; synchronize total16/Serous donor IDs; independent array draws; shared draws across related views, not independent comparisons',allzero='Keep fixed universe; record all-zero genes and accept finite edgeR prior-regularized coefficients as algorithmic conventions; fail nonfinite coefficients or zero scored direction; never replace a failed draw',domain_refinement='Post-intake refinement before production: 1255-gene all-type domain retained for point map; primary bootstrap uses historical11714 or pairwise fixed domains to avoid rare types restricting primary comparisons. Not outcome-selected.',drug_scope='458 original dose10uM backgrounds plus100,316 and anchor137; no drug resampling; midpoint alpha0.5; no efficacy/synergy meaning',rank_rule='Backgrounds only; descending single or pair scores; top46 exact ties use ascending numeric profile; candidates percentile (background below -1e-10 + half ties within1e-10)/458',interval='95% percentile type7 conditional on fixed drug summaries, preprocessing, gene universe, fitted design, source eligibility; 2000 attempts, missing failures excluded with denominators',status='post-hoc supplement, not preregistration')
lock$invalidity_rule<-'Use all valid draws, no redraw. If >5% unavailable for a view/comparison, report intervals as diagnostic only and flag reliability; otherwise conditional percentile intervals with exact denominator. Even 0% failures does not establish nominal coverage at these sample sizes.'
write_json(lock,file.path(out,'Analysis-Lock.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
print(lock[c('domain_sizes','baseline_max_errors')]);cat('FROZEN\n')
