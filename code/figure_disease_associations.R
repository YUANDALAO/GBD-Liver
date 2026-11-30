# compare national burden associations with associations of changes.
# Quantitative grid plus a fixed-position descriptive network; no causal arrows.
# R backend; 183 x 205 mm; PDF/SVG editable text, PNG300, TIFF600.
library(ggplot2);library(patchwork)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
src <- file.path(root,'GBD2021')
out <- file.path(root,'outputs/figures')
d <- read.csv(file.path(src,'disease_associations_complete.csv'))
h <- read.csv(file.path(src,'disease_liver_age_change_associations.csv'))
e <- read.csv(file.path(src,'disease_change_network_edges.csv'))
core <- c('CLD','AlcoholUseDisorder','T2DM','CKD','IHD','Stroke')
labels <- c(CLD='Chronic liver disease',AlcoholUseDisorder='Alcohol use disorders',T2DM='Type 2 diabetes',CKD='Chronic kidney disease',IHD='Ischaemic heart disease',Stroke='Stroke',LiverCancer='Liver cancer')
theme_set(theme_classic(base_size=8,base_family='Arial')+theme(plot.title=element_text(face='bold',size=9),plot.subtitle=element_text(size=7),legend.title=element_text(size=7),legend.text=element_text(size=7)))
focus <- d[d$disease %in% core,]
focus$disease <- factor(focus$disease,levels=rev(core))
focus$contrast <- factor(focus$contrast,levels=c('burden_2021','change_2010_2021'),labels=c('Mortality in 2021','Change 2010\u20132021'))
a <- ggplot(focus,aes(rho,disease,colour=contrast,shape=contrast))+geom_vline(xintercept=0,colour='grey75',linewidth=.3)+geom_line(aes(group=disease),colour='grey65',linewidth=.45)+geom_point(size=2)+scale_y_discrete(labels=labels)+scale_colour_manual(values=c('#367985','#bc7953'))+labs(x='Spearman correlation with liver cancer',y=NULL,colour=NULL,shape=NULL,title='Burden levels and changes',subtitle='Countries are the units of observation')+theme(legend.position='bottom')
order <- c('Death','MaleDeath','FemaleDeath',paste0('Death_',c('0_4','5_9','10_14','15_19','20_24','25_29','30_34','35_39','40_44','45_49','50_54','55_59','60_64','65_69','70_74','75_79','80_84','85')))
ol <- c('Both sexes, ASMR','Male, ASMR','Female, ASMR',paste0(c('0\u20134','5\u20139','10\u201314','15\u201319','20\u201324','25\u201329','30\u201334','35\u201339','40\u201344','45\u201349','50\u201354','55\u201359','60\u201364','65\u201369','70\u201374','75\u201379','80\u201384','85+'),' years'))
h$outcome <- factor(h$outcome,levels=rev(order),labels=rev(ol))
h$disease <- factor(h$disease,levels=core)
b <- ggplot(h,aes(disease,outcome,fill=rho))+geom_tile(colour='white',linewidth=.3)+geom_text(aes(label=sprintf('%.2f',rho)),size=1.8,colour='#233843')+scale_fill_gradient2(low='#367985',mid='white',high='#bc7953',limits=c(-1,1),name='Spearman r',na.value='grey85')+scale_x_discrete(labels=c('Liver disease','Alcohol','T2 diabetes','Kidney disease','IHD','Stroke'))+labs(x=NULL,y=NULL,title='Mortality changes across age and sex',subtitle='2010\u20132021 changes; age-specific liver rates versus disease ASMRs')+theme(axis.text.x=element_text(angle=40,hjust=1),axis.ticks=element_blank(),axis.line=element_blank(),legend.position='bottom')
nodes <- data.frame(node=c('LiverCancer',core),angle=seq(pi/2,pi/2+2*pi,length.out=8)[1:7])
nodes$x <- cos(nodes$angle);nodes$y <- sin(nodes$angle)
edges <- merge(merge(e,nodes,by.x='source',by.y='node'),nodes,by.x='target',by.y='node',suffixes=c('','end'))
nodes$label <- c('Liver\ncancer','Chronic liver\ndisease','Alcohol use\ndisorders','Type 2\ndiabetes','Chronic kidney\ndisease','Ischaemic heart\ndisease','Stroke')
c <- ggplot()+geom_segment(data=edges,aes(x=x,y=y,xend=xend,yend=yend,colour=rho,linewidth=abs(rho)),alpha=1)+geom_point(data=nodes,aes(x,y),size=3,colour='#3f4b50')+geom_text(data=nodes,aes(ifelse(abs(x)>.9,x*1.7,x*1.25),y*1.36,label=label),size=2.4,lineheight=.9)+scale_colour_gradient2(low='#367985',mid='white',high='#bc7953',limits=c(-1,1),guide='none')+scale_linewidth_continuous(range=c(.15,1.5),limits=c(0,1),guide='none')+coord_equal(xlim=c(-2.15,2.15),ylim=c(-1.55,1.55),clip='off')+theme_void(base_family='Arial')+theme(legend.position='bottom',plot.title=element_text(size=9,face='bold'),plot.subtitle=element_text(size=7))+labs(title='Correlated changes across diseases',subtitle='All 21 pairs shown; positions do not encode similarity')
history <- read.csv(file.path(src,'liver_mortality_1990_2021.csv'))
disease <- read.csv(file.path(src,'disease_mortality_panel.csv'))
liver <- subset(history, country!='Global' & year %in% c(2010,2021), c(country,year,Death))
chronic <- subset(disease, disease=='CLD' & year %in% c(2010,2021), c(country,year,death_rate))
pairs <- reshape(merge(liver,chronic,by=c('country','year')),idvar='country',timevar='year',direction='wide')
comparison <- rbind(
 data.frame(country=pairs$country,contrast='2021 levels',liver=pairs$Death.2021*1e5,chronic=pairs$death_rate.2021),
 data.frame(country=pairs$country,contrast='2010-2021 change',liver=(pairs$Death.2021-pairs$Death.2010)*1e5,
  chronic=pairs$death_rate.2021-pairs$death_rate.2010))
comparison$liver_rank <- ave(comparison$liver,comparison$contrast,FUN=rank)
comparison$chronic_rank <- ave(comparison$chronic,comparison$contrast,FUN=rank)
stopifnot(nrow(comparison)==402,all(is.finite(comparison$liver)),all(is.finite(comparison$chronic)))
for (ix in unique(comparison$contrast)) {
 value <- subset(comparison,contrast==ix)
 expected <- focus$rho[focus$disease=='CLD' & as.integer(focus$contrast)==match(ix,unique(comparison$contrast))]
 stopifnot(abs(cor(value$liver_rank,value$chronic_rank)-expected)<1e-10)
}
write.csv(comparison,file.path(out,'chronic_liver_country_ranks_source.csv'),row.names=FALSE)
rank_plot <- ggplot(comparison,aes(chronic_rank,liver_rank))+
 geom_point(size=.8,alpha=.55,colour='#266a7d')+
 facet_wrap(~factor(contrast,levels=c('2021 levels','2010-2021 change')))+
 scale_x_continuous(breaks=c(1,100,201))+scale_y_continuous(breaks=c(1,100,201))+
 labs(x='Chronic liver disease rank',y='Liver cancer rank',title='a  Country ranks for chronic liver disease')+
 theme(strip.background=element_rect(fill='#edf2f3',colour=NA),strip.text=element_text(size=6.5),
  axis.text=element_text(size=6))
a <- a+coord_cartesian(xlim=c(-.2,.48))+scale_x_continuous(breaks=seq(-.2,.4,.2))+
 labs(title='b  Association strength across conditions',subtitle=NULL,x='Spearman correlation with liver cancer')
b <- b+labs(title='c  Correlations by age and sex',subtitle=NULL)
c <- c+labs(title='d  Network of correlated changes',subtitle=NULL)
p <- ((rank_plot|a)/(b|c))+plot_layout(heights=c(1,1.6),widths=c(1.08,1))+
 plot_annotation(caption='Historical 2021-release estimates. Each rank panel includes all 201 countries. Panels c and d use the same correlation colours.')
grDevices::cairo_pdf(file.path(out,'Figure_6.pdf'),width=183/25.4,height=207/25.4,family='Arial')
print(p);dev.off()
svglite::svglite(file.path(out,'Figure_6.svg'),width=183/25.4,height=207/25.4)
print(p);dev.off()
ggsave(file.path(out,'Figure_6.png'),p,width=183,height=207,units='mm',dpi=300)
ggsave(file.path(out,'Figure_6.tiff'),p,width=183,height=207,units='mm',dpi=600,compression='lzw')
