# map the geography of total and component mortality changes;
# report the number of locations matched to map polygons.
library(ggplot2);library(patchwork);library(sf);library(rnaturalearth)
out<-'outputs/figures/'
p<-read.csv('GBD2023/asmr_panel.csv',encoding='UTF-8')
p<-subset(p,location_name!='Global')
a<-subset(p,year==2010);b<-subset(p,year==2023)
b<-b[match(a$location_id,b$location_id),]
links<-read.csv('integration/location_crosswalk.csv',encoding='UTF-8')
b$country<-links$country[match(b$location_name,links$location_name)]
stopifnot(nrow(b)==204,!anyNA(b$country),!anyDuplicated(b$country))
for(k in c('viral','nonviral','total'))b[[paste0('change_',k)]]<-b[[k]]-a[[k]]
world<-ne_countries(scale=110,returnclass='sf')
world<-world[world$adm0_a3!='ATA',]
world$joincode<-world$adm0_a3
world$joincode[world$joincode=='KOS']<-'XKX'
world$joincode[world$joincode=='SDS']<-'SSD'
world$joincode[world$joincode=='PSX']<-'PSE'
idx<-match(world$joincode,b$country)
for(k in c('total','change_viral','change_nonviral','change_total'))world[[k]]<-b[[k]][idx]
b$mapped_110m<-b$country %in% world$joincode
mapped_count<-sum(b$mapped_110m)
change_limit<-max(abs(as.matrix(b[,c('change_total','change_viral','change_nonviral')])))
write.csv(b,paste0(out,'geography_source_all204.csv'),row.names=FALSE)
write.csv(b[!b$mapped_110m,c('country','location_name')],paste0(out,'geography_unmapped_locations.csv'),row.names=FALSE)
theme_set(theme_classic(base_size=7,base_family='Arial')+theme(plot.title=element_text(size=8,face='bold'),plot.subtitle=element_text(size=6),plot.tag=element_text(size=10,face='bold'),legend.title=element_text(size=6),legend.text=element_text(size=6)))
map<-function(k,title,diverge=FALSE){
 f<-ggplot(world)+geom_sf(aes(fill=.data[[k]]),colour='#777777',linewidth=.08)+
 coord_sf(crs='+proj=robin',datum=NA)+labs(title=title,subtitle=if(k=='total')'2023' else 'Absolute change, 2010-2023')+
 theme_void(base_family='Arial')+theme(plot.title=element_text(size=8,face='bold'),plot.subtitle=element_text(size=6),legend.position='bottom',legend.title=element_text(size=6),legend.text=element_text(size=6))
 if(diverge){f<-f+scale_fill_gradient2(low='#3D8194',mid='white',high='#BA714C',midpoint=0,limits=c(-change_limit,change_limit),breaks=c(-30,-3,0,3,30),trans=scales::pseudo_log_trans(sigma=.1),na.value='#DADADA',name='Deaths per 100,000')}
 else f<-f+scale_fill_gradient(low='#E8F0F1',high='#285B70',trans='sqrt',na.value='#DADADA',name='Deaths per 100,000')
 f
}
b <- b[order(b$total),]
b$rank <- seq_len(nrow(b))
ranked <- do.call(rbind,lapply(c('change_total','change_viral','change_nonviral'),function(k)
 data.frame(rank=b$rank,component=k,change=b[[k]])))
ranked$component <- factor(ranked$component,
 levels=c('change_nonviral','change_viral','change_total'),labels=c('Nonviral','Viral','Total'))
band <- ggplot(ranked,aes(rank,component,fill=change))+geom_tile()+
 scale_fill_gradient2(low='#3D8194',mid='white',high='#BA714C',limits=c(-change_limit,change_limit),
  breaks=c(-30,-3,-.3,0,.3,3,30),trans=scales::pseudo_log_trans(sigma=.1),name='Change per 100,000',guide=guide_colourbar(barwidth=grid::unit(68,'mm')))+
 scale_x_continuous(breaks=c(1,50,100,150,204),expand=c(0,0))+
 labs(title='e  Change across the full mortality distribution',
  x='Country rank by 2023 total ASMR (low to high)',y=NULL)+
 theme(legend.position='bottom',plot.margin=margin(3,12,3,8))
focus <- map('total','a  Total liver cancer mortality')
components <- (map('change_total','b  Total change',TRUE)+theme(legend.position='none')) |
 (map('change_viral','c  Viral change',TRUE)+theme(legend.position='none')) |
 (map('change_nonviral','d  Nonviral change',TRUE)+theme(legend.position='none'))
f <- (focus/components/band)+plot_layout(heights=c(2.5,1.4,1.05))+
 plot_annotation(caption='GBD 2023 estimates. Grey denotes unmatched polygons. Panel e includes all 204 study locations.',
  theme=theme(plot.caption=element_text(size=6,hjust=0)))
write.csv(b,paste0(out,'geography_ranked_source.csv'),row.names=FALSE)
savef<-function(f,n,h){
 svglite::svglite(paste0(out,n,'.svg'),width=183/25.4,height=h/25.4);print(f);dev.off()
 cairo_pdf(paste0(out,n,'.pdf'),width=183/25.4,height=h/25.4,family='Arial');print(f);dev.off()
 ragg::agg_png(paste0(out,n,'.png'),width=183,height=h,units='mm',res=300);print(f);dev.off()
 ragg::agg_tiff(paste0(out,n,'.tiff'),width=183,height=h,units='mm',res=600,compression='lzw');print(f);dev.off()
}
savef(f,'Figure_2',199)

r <- read.csv('GBD2021/mortality_within_country_results.csv')
panel <- read.csv('GBD2021/mortality_association_panel.csv')
labels <- c(UnsafeSanitation='Unsafe sanitation',UnsafeWaterSource='Unsafe water source',
 NoHandwashFacility='No handwashing facility',Asian='Asian population share',VitA='Vitamin A intake',
 SocioDemographicIdx='Sociodemographic index',HumanDevelopmentIdx='Human development index',
 InequalityAdjustedHDI='Inequality-adjusted HDI')
r <- r[order(r$beta),]
r$label <- factor(labels[r$predictor],levels=labels[r$predictor])
coverage <- do.call(rbind,lapply(r$predictor,function(key){
 available <- is.finite(panel[[key]]) & is.finite(panel$ASMR)
 data.frame(predictor=key,year=sort(unique(panel$year)),
  countries=as.integer(table(factor(panel$year[available],levels=sort(unique(panel$year))))))
}))
coverage$label <- factor(labels[coverage$predictor],levels=levels(r$label))
stopifnot(all(r$rows==as.integer(tapply(coverage$countries,coverage$label,sum))))
write.csv(coverage,paste0(out,'within_country_coverage_by_year.csv'),row.names=FALSE)
a <- ggplot(r,aes(beta,label))+
 geom_vline(xintercept=0,linetype=2,linewidth=.3,colour='#667986')+
 geom_segment(aes(x=lower,xend=upper,yend=label),colour='#567B92',linewidth=.65)+
 geom_point(colour='#23596F',size=1.7)+
 scale_x_continuous(breaks=c(-6,-4,-2,0,2,4))+
 labs(title='a  Within-country estimates',x='ASMR difference per predictor IQR',y=NULL)+
 theme(axis.text.y=element_text(size=6.5))
b <- ggplot(coverage,aes(year,label,fill=countries))+geom_tile(colour='white',linewidth=.15)+
 scale_fill_gradient(low='#f4f1e7',high='#246676',limits=c(0,201),breaks=c(0,50,100,150,201))+
 scale_x_continuous(breaks=c(1990,2000,2010,2021),expand=c(0,0))+
 labs(title='b  Annual country coverage',x='Year',y=NULL,fill='Countries')+
 theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),legend.position='bottom',
  axis.line.y=element_blank())
c <- ggplot(r,aes(y=label))+
 geom_text(aes(x=0,label=countries),size=2.45)+
 geom_text(aes(x=1,label=format(rows,big.mark=',')),size=2.45)+
 scale_x_continuous(limits=c(-.5,1.5),breaks=c(0,1),labels=c('Countries','Country-years'),position='top')+
 labs(title='c  Model samples',x=NULL,y=NULL)+
 theme(axis.text.y=element_blank(),axis.ticks=element_blank(),axis.line=element_blank())
fig <- (a|b|c)+plot_layout(widths=c(1.55,1.2,.75))+
 plot_annotation(caption='Historical 1990-2021 panel. Points show differences per interquartile range; bars are country-clustered 95% confidence intervals.',
  theme=theme(plot.caption=element_text(size=5.8,hjust=0)))
savef(fig,'Figure_3',98)
cat('Mapped locations:',mapped_count,'of 204')
