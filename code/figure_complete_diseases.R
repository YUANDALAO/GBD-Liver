# Complete supplementary evidence: every estimable disease, both contrasts.
# Quantitative grid; R; 183 x 230 mm; identical correlation scale across panels.
library(ggplot2);library(patchwork)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out <- file.path(root,'outputs/figures')
d <- read.csv(file.path(root,'GBD2021/disease_associations_complete.csv'))
d <- d[d$status=='estimated',]
stopifnot(nrow(d)==206,length(unique(d$disease))==103)
names <- sort(unique(d$disease))
make_panel <- function(ids,title) {
 x <- d[d$disease %in% ids,]
 x$disease <- factor(x$disease,levels=rev(ids))
 x$contrast <- factor(x$contrast,levels=c('burden_2021','change_2010_2021'),labels=c('2021 level','2010-2021 change'))
 ggplot(x,aes(contrast,disease,fill=rho))+geom_tile(colour='white',linewidth=.2)+geom_text(aes(label=sprintf('%.2f',rho)),size=1.8)+scale_fill_gradient2(low='#367985',mid='white',high='#bc7953',limits=c(-1,1),name='Spearman r')+scale_y_discrete(labels=function(z)ifelse(z %in% c('HBV','HCV','NAFLD'),paste0(z,' *'),z))+labs(x=NULL,y=NULL,title=title)+theme_minimal(base_size=6.5,base_family='Arial')+theme(panel.grid=element_blank(),axis.text.y=element_text(size=6),axis.text.x=element_text(size=6),plot.title=element_text(face='bold',size=8),legend.position='bottom')
}
p <- (make_panel(names[1:52],'Diseases 1-52')|make_panel(names[53:103],'Diseases 53-103'))+plot_layout(guides='collect')+plot_annotation(tag_levels='a',caption='All 103 estimable disease fields; no significance filter. Each cell reports the correlation with liver cancer.\n* Total related-burden aggregates may overlap with liver cancer. Exact source names and sample sizes are in Table S2.',theme=theme(plot.caption=element_text(size=6,hjust=0))) & theme(legend.position='bottom')
cairo_pdf(file.path(out,'SI_complete_disease_associations.pdf'),width=183/25.4,height=230/25.4,family='Arial');print(p);dev.off()
svglite::svglite(file.path(out,'SI_complete_disease_associations.svg'),width=183/25.4,height=230/25.4);print(p);dev.off()
ggsave(file.path(out,'SI_complete_disease_associations.png'),p,width=183,height=230,units='mm',dpi=300)
ggsave(file.path(out,'SI_complete_disease_associations.tiff'),p,width=183,height=230,units='mm',dpi=600,compression='lzw')
