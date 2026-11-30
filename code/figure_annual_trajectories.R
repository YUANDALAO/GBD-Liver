# annual changes distinguish offsets from simultaneous increases.
# Quantitative grid, R backend, 183 mm width; all 204 countries retained.
# The offset subset contains all 40 countries identified in 2010–2021.
library(ggplot2)
library(patchwork)
library(scales)
dir.create('outputs/figures',recursive=TRUE,showWarnings=FALSE)
out <- 'outputs/figures/'
p <- read.csv('GBD2023/asmr_panel.csv',encoding='UTF-8')
x <- subset(p,location_name!='Global')
stopifnot(nrow(x)==204*14,!anyDuplicated(x[,c('location_id','year')]),!anyNA(x))
x <- x[order(x$location_id,x$year),]
cols <- c('viral','nonviral','total')
for(k in cols) {
 x[[paste0('d_',k)]] <- ave(x[[k]],x$location_id,FUN=function(z)c(NA,diff(z)))
 x[[paste0('c_',k)]] <- ave(x[[k]],x$location_id,FUN=function(z)z-z[1])
}
state <- function(v,n) ifelse(v<0,ifelse(n>0,'Viral down; nonviral up','Both down or nonviral flat'),
 ifelse(n>0,'Viral not down; nonviral up','Viral not down; nonviral not up'))
lev <- c('Both down or nonviral flat','Viral down; nonviral up','Viral not down; nonviral up','Viral not down; nonviral not up')
pal <- setNames(c('#438A91','#C18A62','#8295B3','#D9DDE1'),lev)
y <- subset(x,year>2010)
y$state <- factor(state(y$d_viral,y$d_nonviral),levels=lev)
baseline <- subset(x,year==2021 & c_viral<0 & c_nonviral>0)$location_id
stopifnot(length(baseline)==40)
follow <- subset(x,year==2023 & location_id %in% baseline)
follow$state <- factor(state(follow$c_viral,follow$c_nonviral),levels=lev)
stopifnot(sum(follow$state==lev[2])==11,sum(follow$state==lev[3])==23)
ord <- follow$location_name[order(follow$state,follow$c_viral)]
z <- subset(y,location_id %in% baseline)
z$country <- factor(z$location_name,levels=rev(ord))
counts <- as.data.frame(table(y$year,y$state));names(counts)<-c('year','state','n')
counts$year <- as.integer(as.character(counts$year))
stopifnot(all(tapply(counts$n,counts$year,sum)==204))
theme_set(theme_classic(base_size=7,base_family='Arial')+theme(
 plot.title=element_text(face='bold',size=8),plot.subtitle=element_text(size=6.5),
 axis.line=element_line(linewidth=.25),axis.ticks=element_line(linewidth=.25),
 legend.text=element_text(size=6),legend.title=element_blank(),
 plot.tag=element_text(face='bold',size=10),plot.margin=margin(6,7,6,6)))
a <- ggplot(counts,aes(year,n,fill=state))+geom_col(width=.85)+
 scale_fill_manual(values=pal,drop=FALSE)+scale_x_continuous(breaks=c(2011,2014,2017,2020,2023))+
 scale_y_continuous(breaks=c(0,50,100,150,204),expand=expansion(mult=c(0,.03)))+
 labs(title='Annual direction across all countries',subtitle='Each bar contains 204 countries and territories',x='Year ending each one-year interval',y='Countries')+
 theme(legend.position='none')
g <- subset(p,location_name=='Global')
gl <- do.call(rbind,lapply(cols,function(k)data.frame(year=g$year,component=k,value=100*g[[k]]/g[[k]][g$year==2010])))
cp <- c(viral='#438A91',nonviral='#BC7653',total='#323E4D')
b <- ggplot(gl,aes(year,value,colour=component,linetype=component))+geom_hline(yintercept=100,linewidth=.25,colour='#AAAAAA')+
 geom_line(linewidth=.65)+scale_colour_manual(values=cp,labels=c('Nonviral','Total','Viral'))+
 scale_linetype_manual(values=c(viral='solid',nonviral='longdash',total='dotted'),labels=c('Nonviral','Total','Viral'))+
 scale_x_continuous(breaks=c(2010,2014,2018,2023))+
 labs(title='Global components followed\ndifferent paths',subtitle='Official global rates, indexed to 2010 = 100',x='Year',y='ASMR index')+
 theme(legend.position='bottom',legend.key.width=grid::unit(6,'mm'))
c <- ggplot(z,aes(year,country,fill=state))+geom_tile(colour='white',linewidth=.15)+
 scale_fill_manual(values=pal,drop=FALSE)+scale_x_continuous(breaks=2011:2023,expand=expansion(add=.5))+
 scale_y_discrete(labels=function(v)sub('Democratic Republic of the Congo','DR Congo',v))+
 labs(title='Annual paths of the 40 historical offset countries',subtitle='Identified from 2010-2021 endpoints; tiles show year-to-year direction',x='Year ending each one-year interval',y=NULL)+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(size=6),legend.position='bottom',legend.key.size=grid::unit(3,'mm'))+
 guides(fill=guide_legend(ncol=2,byrow=TRUE))
fig <- ((a|b)/c)+plot_layout(heights=c(1,2.3))+plot_annotation(tag_levels='a',
 caption='ASMR: age-standardized mortality rate. Annual classifications use GBD 2023 point estimates.',
 theme=theme(plot.caption=element_text(size=6,hjust=0)))
savefig <- function(f,n,h) {
 svglite::svglite(paste0(out,n,'.svg'),width=183/25.4,height=h/25.4);print(f);dev.off()
 cairo_pdf(paste0(out,n,'.pdf'),width=183/25.4,height=h/25.4,family='Arial');print(f);dev.off()
 ragg::agg_png(paste0(out,n,'.png'),width=183,height=h,units='mm',res=300);print(f);dev.off()
 ragg::agg_tiff(paste0(out,n,'.tiff'),width=183,height=h,units='mm',res=600,compression='lzw');print(f);dev.off()
}
savefig(fig,'Annual_progression',210)
t <- subset(x,location_id %in% baseline)
long <- do.call(rbind,lapply(cols,function(k)data.frame(country=t$location_name,year=t$year,component=k,value=t[[paste0('c_',k)]])))
long$country <- factor(long$country,levels=ord)
s <- ggplot(long,aes(year,value,colour=component,linetype=component))+geom_hline(yintercept=0,linewidth=.2,colour='#BBBBBB')+
 geom_line(linewidth=.45)+facet_wrap(~country,ncol=5,scales='free_y',labeller=labeller(country=function(v) vapply(v,function(q)paste(strwrap(sub("Democratic People's Republic of Korea","North Korea",sub('United Republic of Tanzania','Tanzania',q)),width=24),collapse='\n'),character(1))))+
 scale_colour_manual(values=cp,labels=c('Nonviral','Total','Viral'))+
 scale_linetype_manual(values=c(viral='solid',nonviral='longdash',total='dotted'),labels=c('Nonviral','Total','Viral'))+
 scale_x_continuous(breaks=c(2010,2023))+labs(x='Year',y='Change from 2010 (deaths per 100,000)')+
 theme(strip.background=element_blank(),strip.text=element_text(size=5.8),axis.text=element_text(size=5.5),legend.position='bottom',panel.spacing=grid::unit(3,'mm'))+
 plot_annotation(title='Complete trajectories of the 40 historical offset countries',
 caption='Country panels use different y-axis scales. Lines show annual GBD 2023 point estimates relative to 2010.',
 theme=theme(plot.title=element_text(size=9,face='bold'),plot.caption=element_text(size=6,hjust=0)))
savefig(s,'SI_country_trajectories',230)
write.csv(y,paste0(out,'annual_source_all204.csv'),row.names=FALSE)
write.csv(counts,paste0(out,'annual_counts.csv'),row.names=FALSE)
write.csv(gl,paste0(out,'global_index_source.csv'),row.names=FALSE)
write.csv(long,paste0(out,'historical40_trajectory_source.csv'),row.names=FALSE)
write.csv(follow,paste0(out,'historical40_endpoint_classification.csv'),row.names=FALSE)
print(subset(counts,year %in% c(2021,2022,2023)))
