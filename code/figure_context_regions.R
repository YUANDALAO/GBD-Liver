# describe the spread of all eligible contextual associations by region.
# Six-panel quantitative grid, R, 183 x 230 mm; no significance-based selection.
library(ggplot2);library(patchwork)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out <- file.path(root,'outputs/figures')
d <- read.csv(file.path(root,'GBD2021/context_regional_associations.csv'))
regions <- sort(unique(d$region))
titles <- c(SocialEconomicsEnvironment='Social and environmental',LifestyleDiets='Lifestyle and dietary',Physiology='Physiological')
panels <- list()
for(domain in names(titles)) for(contrast in c('level_2021','change_2010_2021')) {
 x <- d[d$domain==domain & d$contrast==contrast & d$status=='estimated',]
 counts <- table(factor(x$region,levels=regions))
 labels <- paste0(gsub('_',' ',regions),' (',as.integer(counts),')')
 x$region <- factor(x$region,levels=rev(regions))
 panels[[length(panels)+1]] <- ggplot(x,aes(rho,region))+
  geom_vline(xintercept=0,colour='#aaaaaa',linewidth=.25,linetype=2)+
  geom_boxplot(width=.55,outlier.shape=NA,fill='#dce7e9',colour='#476b79',linewidth=.25)+
  geom_point(position=position_jitter(width=0,height=.18,seed=20261117),size=.35,alpha=.35,colour='#34788a')+
  scale_y_discrete(limits=rev(regions),labels=rev(labels),drop=FALSE)+
  scale_x_continuous(limits=c(-1,1),breaks=c(-1,-.5,0,.5,1))+
  labs(title=paste(titles[[domain]],if(contrast=='level_2021')'| 2021 levels' else '| 2010-2021 changes'),x='Spearman correlation',y=NULL)+
  theme_classic(base_size=6.2,base_family='Arial')+
  theme(axis.text.y=element_text(size=5.4),axis.ticks.y=element_blank(),plot.title=element_text(size=7,face='bold'),plot.margin=margin(3,3,3,3))
}
p <- wrap_plots(panels,ncol=2)+plot_annotation(tag_levels='a',caption='Each point is one contextual field, not one country. Parentheses: number of estimable fields in that panel.\nBoxes: median and interquartile range across fields; whiskers extend to 1.5 IQR. All eligible fields are retained.\nEach correlation requires at least eight countries. Blank rows indicate no eligible comparison; fields are not independent replicates.',theme=theme(plot.caption=element_text(size=6,hjust=0),plot.tag=element_text(size=9,face='bold')))
name <- file.path(out,'SI_context_regions')
svglite::svglite(paste0(name,'.svg'),width=183/25.4,height=230/25.4);print(p);dev.off()
cairo_pdf(paste0(name,'.pdf'),width=183/25.4,height=230/25.4,family='Arial');print(p);dev.off()
ragg::agg_png(paste0(name,'.png'),width=183,height=230,units='mm',res=300);print(p);dev.off()
ragg::agg_tiff(paste0(name,'.tiff'),width=183,height=230,units='mm',res=600,compression='lzw');print(p);dev.off()
