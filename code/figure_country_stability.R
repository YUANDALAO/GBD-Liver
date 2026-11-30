# All 204 countries; no selection by favourable outcome. R-only source and exports.
# Quantitative grid, 183 x 205 mm. Counts measure agreement, not probabilities.
library(ggplot2)
library(patchwork)
t <- read.csv('GBD2023/country_trend_sensitivity.csv',encoding='UTF-8')
t$offset <- as.integer(t$viral<0 & t$nonviral>0)
s <- aggregate(offset~country+end,t,sum)
countries <- sort(unique(s$country))
stopifnot(length(countries)==204,nrow(s)==612)
s$block <- match(s$country,countries)%/%52
# Fixed alphabetical blocks, exactly 51 countries in each.
s$block <- (match(s$country,countries)-1)%/%51+1
labels <- c('Democratic Republic of the Congo'='DR Congo',
 'Democratic People\'s Republic of Korea'='North Korea',
 'United Kingdom'='United Kingdom',
 'United States of America'='United States',
 'United Republic of Tanzania'='Tanzania',
 'Saint Vincent and the Grenadines'='St Vincent & Grenadines',
 'Bolivia (Plurinational State of)'='Bolivia',
 'Venezuela (Bolivarian Republic of)'='Venezuela',
 'Iran (Islamic Republic of)'='Iran',
 'Micronesia (Federated States of)'='Micronesia')
shorten <- function(x){m <- match(x,names(labels)); x[!is.na(m)] <- labels[m[!is.na(m)]]; x}
plots <- lapply(1:4,function(k){
  z <- subset(s,block==k)
  z$country <- factor(z$country,levels=rev(countries[((k-1)*51+1):(k*51)]))
  ggplot(z,aes(factor(end),country,fill=factor(offset)))+
    geom_tile(colour='white',linewidth=.2)+geom_text(aes(label=offset),size=1.8)+
    scale_fill_manual(values=c('0'='#F2F4F6','1'='#CAD7DF','2'='#8DB1BE','3'='#3D7E91'),drop=FALSE)+
    scale_y_discrete(labels=shorten)+
    labs(x='End year (start: 2010)',y=NULL,fill='Methods identifying offset',title=paste0('Countries\n',(k-1)*51+1,'-',k*51))+
    theme_minimal(base_size=6,base_family='Arial')+
    theme(panel.grid=element_blank(),axis.text.y=element_text(size=5.5),axis.text.x=element_text(size=6),
      plot.title=element_text(size=7,face='bold'),legend.position='bottom',
      plot.margin=margin(3,2,3,2),plot.tag=element_text(size=9,face='bold'))
})
p <- wrap_plots(plots,nrow=1,guides='collect')+
  plot_annotation(tag_levels='a',caption='Number of agreeing methods (0-3): endpoints, three-year means and annual linear trends. GBD point estimates; no significance inference.',
  theme=theme(plot.caption=element_text(size=6,hjust=0,family='Arial')))&theme(legend.position='bottom')
svglite::svglite('figures/S1_country_stability.svg',width=183/25.4,height=205/25.4);print(p);dev.off()
cairo_pdf('figures/S1_country_stability.pdf',width=183/25.4,height=205/25.4,family='Arial');print(p);dev.off()
ragg::agg_png('figures/S1_country_stability.png',width=183,height=205,units='mm',res=300);print(p);dev.off()
ragg::agg_tiff('figures/S1_country_stability.tiff',width=183,height=205,units='mm',res=600,compression='lzw');print(p);dev.off()
write.csv(s,'figures/S1_country_stability_source.csv',row.names=FALSE)
