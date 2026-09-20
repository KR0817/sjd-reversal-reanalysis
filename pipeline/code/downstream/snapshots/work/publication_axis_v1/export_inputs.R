suppressPackageStartupMessages(library(jsonlite))
w <- 'work/publication_axis_v1'; dir.create(w,recursive=TRUE,showWarnings=FALSE)
inp <- readRDS('work/publication_bootstrap_v1/bootstrap_inputs.rds')
write_json(inp$views,file.path(w,'views.json'),dataframe='rows',auto_unbox=TRUE,pretty=TRUE)
write_json(inp$domains[c('historical','ductal','serous')],file.path(w,'domains.json'),auto_unbox=FALSE)
export <- function(x,n){writeBin(as.double(x),file.path(w,paste0(n,'.bin')),size=8,endian='little');write_json(list(dim=dim(x),dimnames=dimnames(x)),file.path(w,paste0(n,'.json')),auto_unbox=FALSE)}
b <- readRDS('outputs/publication_bootstrap_v1/bootstrap_single_scores.rds');export(b,'bootstrap')
models <- list(total16=readRDS('outputs/public_run_v7/total_fits.rds'),total_Ductal15=readRDS('work/publication_bootstrap_v1/count_models.rds')$total_Ductal15,Ductal=readRDS('outputs/public_run_v4/single_cell/Ductal_fits.rds'),Serous_acini=readRDS('outputs/public_run_v4/single_cell/Serous_acini_fits.rds'))
eff <- lapply(models,function(z)setNames(z$fit$coefficients[,2]/log(2),rownames(z$y)))
for(n in c('bulk','external')){
 z <- inp$bulk[[n]]; export(z$expr[inp$domains$historical,,drop=FALSE],paste0(n,'_expr'))
 write.csv(z$meta,file.path(w,paste0(n,'_meta.csv')),row.names=FALSE)
 export(z$design,paste0(n,'_design'))
 eff[[n]] <- setNames(drop(qr.coef(qr(z$design),t(z$expr))[ncol(z$design),]),rownames(z$expr))
}
u <- function(x){x[abs(x)<=1e-10]<-0;v<-sign(x)*rank(abs(x),ties.method='average');v/sqrt(sum(v*v))}
for(i in seq_len(nrow(inp$views))){v<-inp$views[i,];g<-inp$domains[[v$domain]];write.csv(data.frame(gene=g,direction=u(eff[[v$context]][g])),file.path(w,paste0('point_',v$view,'.csv')),row.names=FALSE)}
writeLines(capture.output(sessionInfo()),file.path(w,'R_sessionInfo.txt'))
print(inp$views);print(dim(b))
