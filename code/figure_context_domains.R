# show all estimable contextual comparisons and their actual sample sizes.
# R quantitative grids; 183 x 230 mm; no significance-based selection.
library(ggplot2);library(patchwork)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out <- file.path(root,'outputs/figures')
d <- read.csv(file.path(root,'GBD2021/context_endpoint_associations.csv'))
titles <- c(SocialEconomicsEnvironment='Social and environmental context',LifestyleDiets='Lifestyle and dietary context',Physiology='Physiological context')
index <- list();fig_num <- 4
for(domain in names(titles)) {
 x <- d[d$domain==domain,]
 ids <- sort(unique(x$predictor[x$status=='estimated']))
 np <- ceiling(length(ids)/100)
 pages <- split(ids,ceiling(seq_along(ids)/(length(ids)/np)))
 for(pg in seq_along(pages)) {
  id <- pages[[pg]]
  halves <- split(id,ceiling(seq_along(id)/(length(id)/2)))
  panels <- lapply(halves,function(keys){
   z <- x[x$predictor %in% keys,];z$predictor<-factor(z$predictor,levels=rev(keys))
   z$contrast<-factor(z$contrast,levels=c('level_2021','change_2010_2021'),labels=c('2021 level','2010-2021 change'))
   z$label<-ifelse(z$status=='estimated',sprintf('%.2f | %d',z$rho,z$countries),'Not estimable')
   ggplot(z,aes(contrast,predictor,fill=rho))+geom_tile(colour='white',linewidth=.3)+geom_text(aes(label=label),size=1.7)+scale_fill_gradient2(low='#367985',mid='white',high='#bc7953',limits=c(-1,1),na.value='#dddddd',name='Spearman r')+labs(x=NULL,y=NULL)+theme_minimal(base_size=6.5,base_family='Arial')+theme(panel.grid=element_blank(),axis.text.y=element_text(size=5.8),axis.text.x=element_text(size=6),legend.position='bottom')
  })
  p <- wrap_plots(panels,nrow=1,guides='collect')+plot_annotation(title=paste0(titles[[domain]],' (',pg,'/',np,')'),tag_levels='a',caption='Cells: Spearman correlation | number of countries. Minimum 50 complete countries and nonzero variation.\nAll fields estimable in either comparison are included; non-estimable fields remain in Table S3. No significance filter.',theme=theme(plot.title=element_text(size=10,face='bold'),plot.caption=element_text(size=6,hjust=0))) & theme(legend.position='bottom')
  name<-paste0('SI_context_',domain,'_',pg)
  height<-if(length(id)<30)100 else 230
  cairo_pdf(file.path(out,paste0(name,'.pdf')),width=183/25.4,height=height/25.4,family='Arial');print(p);dev.off()
  svglite::svglite(file.path(out,paste0(name,'.svg')),width=183/25.4,height=height/25.4);print(p);dev.off()
  ggsave(file.path(out,paste0(name,'.png')),p,width=183,height=height,units='mm',dpi=300)
  ggsave(file.path(out,paste0(name,'.tiff')),p,width=183,height=height,units='mm',dpi=600,compression='lzw')
  index[[length(index)+1]]<-data.frame(figure=paste0('S',fig_num),file=name,title=titles[[domain]],page=pg,predictors=length(id))
  fig_num<-fig_num+1
 }
}
write.csv(do.call(rbind,index),file.path(out,'context_figure_index.csv'),row.names=FALSE)
