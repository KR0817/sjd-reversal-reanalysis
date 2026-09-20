args <- commandArgs(trailingOnly=TRUE)
lib <- normalizePath(args[1],winslash='/',mustWork=TRUE)
out <- normalizePath(args[2],winslash='/',mustWork=TRUE)
initial_paths <- .libPaths()
stopifnot(length(initial_paths)==2L, normalizePath(initial_paths[1],winslash='/')==lib,
          normalizePath(initial_paths[2],winslash='/')==normalizePath(.Library,winslash='/'))
target <- read.csv(file.path(out,'r_dependency_target.csv'),stringsAsFactors=FALSE)
observed <- do.call(rbind,lapply(target$Package,function(p) {
  loadNamespace(p)
  data.frame(Package=p,Version=packageDescription(p)$Version,
             LibPath=normalizePath(dirname(find.package(p)),winslash='/'),stringsAsFactors=FALSE)
}))
observed$version_matches <- observed$Version==target$Version[match(observed$Package,target$Package)]
observed$path_is_external <- observed$LibPath==lib
write.csv(observed,file.path(out,'r_loaded_packages.csv'),row.names=FALSE)
stopifnot(nrow(observed)==44L,all(observed$version_matches),all(observed$path_is_external),
          as.character(packageVersion('edgeR'))=='4.8.2')
set.seed(20260921)
counts <- matrix(rnbinom(600,size=10,mu=100),100,6)
design <- model.matrix(~factor(c(0,0,0,1,1,1)))
y <- edgeR::DGEList(counts)
y <- edgeR::calcNormFactors(y)
y <- edgeR::estimateDisp(y,design,robust=TRUE)
fit <- edgeR::glmQLFit(y,design,robust=TRUE,legacy=FALSE)
tab <- edgeR::glmQLFTest(fit,coef=2)$table
stopifnot(nrow(tab)==100L,all(is.finite(tab$PValue)))
checks <- list(status='PASS',R=R.version.string,library_paths=.libPaths(),
  provenance='Fresh installation from hash-verified official binary/source archives',
  all_versions_match=all(observed$version_matches),all_third_party_paths_external=all(observed$path_is_external),
  loaded_package_count=nrow(observed),
  smoke=list(type='synthetic edgeR robust new QL',seed=20260921L,genes=100L,samples=6L,
             finite_pvalues=all(is.finite(tab$PValue))),
  scope='Runtime imports and synthetic usability only; no scientific analysis')
jsonlite::write_json(checks,file.path(out,'r_verification.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'r_sessionInfo.txt'))
cat('EXTERNAL_R_RUNTIME_PASS\n')
