# Run from this directory after installing the listed R packages.
needed <- c('ggplot2','patchwork','scales','svglite','ragg','sf','rnaturalearth','rnaturalearthdata')
missing <- needed[!vapply(needed,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
if(length(missing)) stop(paste('Install R packages:',paste(missing,collapse=', ')))
dir.create('outputs/figures',recursive=TRUE,showWarnings=FALSE)
dir.create('figures',showWarnings=FALSE)
scripts <- c('figure_historical_mortality.R', 'figure_geography_and_covariates.R', 'figure_cause_contributions.R', 'figure_annual_trajectories.R', 'figure_annual_summary.R', 'figure_disease_associations.R', 'figure_country_stability.R', 'figure_complete_diseases.R', 'figure_context_domains.R', 'figure_context_geography.R', 'figure_context_regions.R')
for (script in scripts) {
  status <- system2(file.path(R.home('bin'), 'Rscript'), shQuote(script))
  if (status != 0L) stop(paste('Figure script failed:', script))
}
