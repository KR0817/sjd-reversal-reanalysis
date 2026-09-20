args<-commandArgs(trailingOnly=TRUE);root<-if(length(args))args[1] else 'outputs/manuscript_v1'
tpath<-function(x)file.path(root,'tables',x)
out<-file.path(root,'figures');dir.create(out,showWarnings=FALSE,recursive=TRUE)
draw<-function(name,fun,w=11,h=8){png(file.path(out,paste0(name,'.png')),width=w,height=h,units='in',res=240,type='cairo');fun();dev.off();cairo_pdf(file.path(out,paste0(name,'.pdf')),width=w,height=h,family='Arial');fun();dev.off()}
cols<-c('#0072B2','#D55E00')
draw('Figure1_sources_estimands',function(){
 par(mar=c(1,1,2,1));plot.new();plot.window(xlim=c(0,100),ylim=c(0,100));title('Data sources and distinct evidence questions',cex.main=1.3)
 boxtext<-function(x1,y1,x2,y2,label,fill='#EFF3F5'){rect(x1,y1,x2,y2,col=fill,border='#738493');text((x1+x2)/2,(y1+y2)/2,label,cex=.9)}
 boxtext(1,72,31,94,'GSE40611 | parotid bulk\n17 pSS / 14 sicca\nBatch-adjusted disease effect')
 boxtext(35,72,65,94,'GSE23117 | minor-gland bulk\n3 SS / 4 non-SS\nSame-batch disease effect')
 boxtext(69,72,99,94,'Xiang et al. | single-cell\n11 SjS / 5 symptomatic non-SS\nDonor-level count aggregation')
 boxtext(1,43,31,64,'ITCM fixed transcript summaries\n458 background profiles\nCatalpol / acteoside / PA\nAuthor-reported MCF-7, 12 h')
 boxtext(35,43,99,64,'Fixed gene domains and signed-rank negative cosine\nSingle profiles and equal-weight PA pair directions\n11,714 / 8,166 / 10,551 genes',fill='#E1EDF4')
 arrows(c(16,50,84),rep(72,3),c(50,60,84),rep(64,3),length=.08,col='#738493');arrows(31,53.5,35,53.5,length=.08,col='#738493')
 labs<-c('Library position\n458-profile percentile\nBest-single baseline','Donor uncertainty\n2,000 resamples\nCross-context ranking','Label evidence\n20,020 / 35 allocations\nWithin-batch counts fixed','Finite share replacement\n12-type / 4-type supports\nSame 16 donors')
 for(i in 1:4){x<-1+(i-1)*25;boxtext(x,11,x+23,32,labs[i]);arrows(67,43,x+11.5,32,length=.08,col='#738493')}
 text(50,3,'Library position, sample stability and conditional label evidence are different estimands.',cex=.9)
})
tr<-read.csv(tpath('S01_transferability_intervals.csv'));points<-read.csv(tpath('S11_point_single_scores.csv'))
draw('Figure2_transferability',function(){
 layout(matrix(c(1,2,2,1,3,3),2,3,byrow=TRUE),widths=c(1.1,1,1))
 a<-points[points$view=='bulk' & !points$profile%in%c(100,316,137),];b<-points[points$view=='external',];b<-b[match(a$profile,b$profile),]
 par(mar=c(5,5,4,1));plot(a$single,b$single,pch=16,cex=.5,col=adjustcolor(cols[1],.5),xlab='Discovery parotid bulk score',ylab='External minor-gland bulk score',main='A  All 458 background profiles',cex.main=.95);abline(h=0,v=0,col='grey80',lty=2)
 labels<-c(bulk_external='Parotid / minor-gland bulk',bulk_total16='Parotid bulk / total 16 donors',matched_total15_Ductal='Matched total / ductal',matched_total16_Serous='Matched total / serous acinar')
 for(kind in c('single','pair')){
  z<-tr[tr$metric=='spearman_rho' & tr$measure==kind,];y<-rev(1:nrow(z));par(mar=c(4,13,3,1));plot(z$point,y,type='n',xlim=c(-1,1),ylim=c(.5,4.5),yaxt='n',ylab='',xlab='Spearman rank correlation',main=paste(ifelse(kind=='single','B  Single profiles','C  Fixed PA pairs')),cex.main=1);abline(v=0,col='grey80',lty=2);segments(z$lower95,y,z$upper95,y,col=cols[ifelse(kind=='single',1,2)],lwd=2);points(z$point,y,pch=16,col=cols[ifelse(kind=='single',1,2)]);axis(2,at=y,labels=labels[z$comparison],las=2,cex.axis=.75)
 }
},w=12,h=7.5)
ca<-read.csv(tpath('S08_axis_candidate_intervals.csv'));ls<-read.csv(gzfile(tpath('S12_catalpol_label_scores.csv.gz')));ls$is_identity<-tolower(as.character(ls$is_identity))=='true'
draw('Figure3_axis_and_labels',function(){
 layout(matrix(c(1,1,2,3),2,2,byrow=TRUE),heights=c(1.2,1))
 a<-ca[ca$profile==316 & ca$measure=='pair' & ca$metric=='full_score',];b<-ca[ca$profile==316 & ca$measure=='pair' & ca$metric=='residual_score',];y<-rev(1:nrow(a));labs<-c('Discovery parotid bulk','External minor-gland bulk','Total 16 donors','Matched total 15 donors','Ductal','Total in serous gene domain','Serous acinar')
 par(mar=c(4,14,3,1));plot(0,0,type='n',xlim=range(c(a$lower95,a$upper95,b$lower95,b$upper95)),ylim=c(.5,7.5),yaxt='n',xlab='Catalpol + PA score',ylab='',main='A  One fixed background-centroid direction',cex.main=1)
 abline(v=0,col='grey80',lty=2);segments(a$lower95,y+.12,a$upper95,y+.12,col=cols[1],lwd=2);points(a$point,y+.12,pch=16,col=cols[1]);segments(b$lower95,y-.12,b$upper95,y-.12,col=cols[2],lwd=2);points(b$point,y-.12,pch=17,col=cols[2]);axis(2,at=y,labels=labs,las=2,cex.axis=.8);legend('bottomright',legend=c('Original','Re-normalized residual'),col=cols,pch=c(16,17),bty='n',cex=.75)
 for(v in c('bulk','external')){a<-ls[ls$view==v & ls$measure=='pair',];obs<-a$full[a$is_identity];stopifnot(length(obs)==1);par(mar=c(4,4,3,1));hist(a$full,breaks=ifelse(v=='bulk',40,12),col='#DDE6EC',border='white',xlab='Catalpol + PA score',ylab='Label allocations',main=ifelse(v=='bulk','B  Discovery parotid bulk','C  External minor-gland bulk'),cex.main=1);abline(v=obs,col=cols[2],lwd=2);legend('topleft',legend=c(paste('N =',nrow(a)),sprintf('Upper tail = %.4f',mean(a$full>=obs-1e-10)),'Orange line: observed labels'),bty='n',cex=.8)}
},w=11,h=9)
cov<-read.csv(tpath('S06_RNA_support_coverage.csv'));mix<-read.csv(tpath('S04_mixture_comparison_intervals.csv'))
draw('Figure4_finite_share_scenarios',function(){
 layout(matrix(c(1,2),1,2),widths=c(1,1.25))
 a<-cov[cov$scope=='common12',];b<-cov[cov$scope=='highcell4',];b<-b[match(a$sample,b$sample),];y<-rev(1:nrow(a));cl<-ifelse(a$group=='HC',cols[1],cols[2]);par(mar=c(5,8,4,1));plot(0,0,type='n',xlim=c(35,102),ylim=c(.5,16.5),yaxt='n',xlab='Observed RNA retained (%)',ylab='',main='A  Same-donor support coverage',cex.main=.95);segments(b$retained_RNA_share*100,y,a$retained_RNA_share*100,y,col='grey70');points(a$retained_RNA_share*100,y,pch=16,col=cl);points(b$retained_RNA_share*100,y,pch=17,col=cl);axis(2,at=y,labels=paste(a$sample,ifelse(a$group=='HC','non-SS','SjS')),las=2,cex.axis=.65);legend('bottomleft',legend=c('12 observed types','4 types with >=20 cells/donor'),pch=c(16,17),bty='n',cex=.65)
 z<-mix[mix$metric=='spearman_rho',];y<-rev(1:nrow(z));labs<-paste(ifelse(grepl('common12',z$standardized),'12 types','4 types'),ifelse(grepl('balanced',z$standardized),'balanced','non-SS'),ifelse(z$measure=='single','single','PA pair'),sep=' | ');par(mar=c(5,12,4,1));plot(0,0,type='n',xlim=c(-1,1),ylim=c(.5,8.5),yaxt='n',xlab='Observed / standardized rank correlation',ylab='',main='B  Finite RNA-share reference scenarios',cex.main=.95);abline(v=0,col='grey80',lty=2);cl<-ifelse(z$measure=='single',cols[1],cols[2]);segments(z$lower95,y,z$upper95,y,col=cl,lwd=2);points(z$point,y,pch=16,col=cl);axis(2,at=y,labels=labs,las=2,cex.axis=.7)
},w=12,h=7.5)
writeLines(capture.output(sessionInfo()),file.path(out,'figure_sessionInfo.txt'))
