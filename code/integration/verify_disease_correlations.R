root <- 'GBD2021'
ref <- read.csv(file.path(root,'disease_associations_complete.csv'))
errors <- c()
for (contrast in c('burden_2021','change_2010_2021')) {
  x <- read.csv(file.path(root,paste0('disease_',contrast,'_source.csv')),check.names=FALSE)
  rr <- ref[ref$contrast==contrast & ref$status=='estimated',]
  for (j in seq_len(nrow(rr))) {
    a <- x$LiverCancer;b <- x[[rr$disease[j]]]
    keep <- is.finite(a)&is.finite(b)
    stopifnot(sum(keep)==rr$countries[j])
    r <- cor(rank(a[keep],ties.method='average'),rank(b[keep],ties.method='average'))
    errors <- c(errors,abs(r-rr$rho[j]))
  }
}
stopifnot(length(errors)==206,max(errors)<1e-12)
age <- read.csv(file.path(root,'disease_liver_age_change_associations.csv'))
stopifnot(nrow(age)==126,all(age$countries==201),all(is.finite(age$rho)))
writeLines(c(paste('verified_correlations',length(errors)),paste('maximum_absolute_difference',max(errors)),'age_sex_pairs 126; countries_per_pair 201'),file.path(root,'disease_independent_R_verification.txt'))
cat('Verified',length(errors),'correlations; max difference',max(errors),'\n')
