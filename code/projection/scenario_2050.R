# Figure 7. The global break-even curve, the country distribution, and the
# component pressures among countries with opposing changes in 2010-2023.
# Usage: Rscript scenario_2050.R asmr_panel.csv output_directory
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
library(ggplot2)
library(patchwork)
library(scales)

p <- read.csv(args[1],encoding='UTF-8')
stopifnot(!anyDuplicated(p[c('location_id','year')]),
          all(abs(p$total-p$viral-p$nonviral)<1e-8),
          all(abs(p$viral-p$hbv-p$hcv)<1e-8),
          all(abs(p$nonviral-rowSums(p[c('alcohol','nash','other','hepatoblastoma')]))<1e-8))
baseline <- subset(p,year==2023)
stopifnot(nrow(baseline)==205,sum(baseline$location_name=='Global')==1,
          all(baseline$viral>0),all(baseline$nonviral>0))
get_year <- function(y) {
  z <- subset(p,year==y)
  m <- match(baseline$location_id,z$location_id)
  stopifnot(!anyNA(m))
  z[m,]
}
earlier <- get_year(2010)
baseline$offset <- baseline$viral < earlier$viral & baseline$nonviral > earlier$nonviral
stopifnot(sum(baseline$offset & baseline$location_name!='Global')==20)
breakeven <- function(v,n,excess,years) {
  retained <- (v+n-excess)/v
  ifelse(retained>0,-expm1(log(pmax(retained,.Machine$double.xmin))/years),NA_real_)
}
gN <- c(0,.005,.01,.015)
gV <- c(-.005,0,.0065,.015)
years <- 27
thresholds <- do.call(rbind,lapply(gN,function(g) {
  nv <- baseline$nonviral*(1+g)^years
  data.frame(baseline[c('location_id','location_name','offset','total','viral','nonviral')],
             nonviral_growth=g,required_viral_decline=breakeven(baseline$viral,baseline$nonviral,nv,years),
             nonviral_2050=nv)
}))
scenarios <- merge(thresholds,data.frame(viral_decline=gV))
scenarios$viral_2050 <- scenarios$viral*(1-scenarios$viral_decline)^years
scenarios$total_2050 <- scenarios$viral_2050+scenarios$nonviral_2050
scenarios$change_asmr <- scenarios$total_2050-scenarios$total
scenarios$change_pct <- 100*scenarios$change_asmr/scenarios$total
country_scenarios <- subset(scenarios,location_name!='Global')
summary <- aggregate(I(change_asmr<=1e-10)~nonviral_growth+viral_decline,country_scenarios,sum)
names(summary)[3]<-'countries_no_increase'
country <- subset(thresholds,location_name!='Global' & nonviral_growth==.01)
g <- subset(thresholds,location_name=='Global' & nonviral_growth==.01)
balance <- subset(thresholds,is.finite(required_viral_decline))
stopifnot(max(abs(balance$viral*(1-balance$required_viral_decline)^years+
                  balance$nonviral_2050-balance$total))<1e-8)
stopifnot(abs(g$required_viral_decline-.005864694420134597)<1e-12)

# At the same 1% annual rate, vary the component allowed to rise.
components <- c('alcohol','nash','other','hepatoblastoma')
cause <- do.call(rbind,lapply(components,function(k)
 data.frame(baseline[c('location_id','location_name','offset')],
            cause=k,baseline_asmr=baseline[[k]],extra_asmr=baseline[[k]]*((1.01)^years-1),
            required_viral_decline=breakeven(baseline$viral,baseline$nonviral,
                  baseline$nonviral+baseline[[k]]*((1.01)^years-1),years))))
sensitivity <- do.call(rbind,lapply(2021:2023,function(y) {
  z <- get_year(y)
  do.call(rbind,lapply(c(2040L,2050L),function(h)
    data.frame(z[c('location_id','location_name')],baseline=y,horizon=h,
    required_viral_decline=breakeven(z$viral,z$nonviral,z$nonviral*(1.01)^(h-y),h-y))))
}))
for(n in c('thresholds','scenarios','summary','cause','sensitivity')) {
 write.csv(get(n),file.path(args[2],paste0(n,'.csv')),row.names=FALSE,na='')
}
for(y in c(2019,2020,2023)){
 z<-get_year(y)
 cat('Global viral ',y,': ',z$viral[z$location_name=='Global'],'\n',sep='')
}
cat('Global thresholds (%)\n')
print(subset(thresholds,location_name=='Global')[c('nonviral_growth','required_viral_decline')])
cat('Country thresholds under 1% nonviral growth (%)\n')
print(quantile(100*country$required_viral_decline,c(.1,.25,.5,.75,.9),na.rm=TRUE))
cat('Infeasible counts by scenario\n')
print(with(subset(thresholds,location_name!='Global'),tapply(is.na(required_viral_decline),nonviral_growth,sum)))
print(summary)
print(subset(scenarios,location_name=='Global' & nonviral_growth==.01)[c('viral_decline','total_2050','change_pct')])
print(subset(sensitivity,location_name=='Global'))

theme_set(theme_minimal(base_family='Arial',base_size=8.5)+theme(
 panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#e8edf0',linewidth=.25),
 plot.title=element_text(face='bold',colour='#223644',size=9.1),
 plot.subtitle=element_text(colour='#5d6c76',size=7.4,margin=margin(b=5)),
 axis.title=element_text(size=7.8),axis.text=element_text(colour='#334654',size=7.5),
 plot.margin=margin(7,10,6,7),legend.position='bottom',
 legend.text=element_text(size=7.2),legend.key.width=grid::unit(4,'mm')))
scenario_levels <- c('0%','0.5%','1.0%','1.5%')
cols <- setNames(c('#84939e','#628d8b','#165f72','#b36f40'),scenario_levels)
grid <- merge(data.frame(decline=seq(-.6,2,length.out=300)),
              data.frame(growth=gN))
grid$label <- factor(scenario_levels[match(grid$growth,gN)],levels=scenario_levels)
grid$end <- (g$viral*(1-grid$decline/100)^years + g$nonviral*(1+grid$growth)^years)
global_threshold <- subset(thresholds,location_name=='Global')
global_threshold$label <- factor(scenario_levels,levels=scenario_levels)
ends <- subset(grid,decline==max(decline))
a <- ggplot(grid,aes(decline,end,colour=label))+
 geom_hline(yintercept=g$total,colour='#647986',linewidth=.45,linetype=2)+
 geom_line(linewidth=.8)+
 geom_point(data=global_threshold,aes(x=100*required_viral_decline,y=total),size=1.8)+
 geom_text(data=ends,aes(label=label),hjust=-.18,size=2.7,show.legend=FALSE)+
 annotate('text',x=-.61,y=g$total-.1,label='2023 global rate',colour='#4f6371',hjust=0,size=2.55)+
 annotate('segment',x=.586,y=g$total-.08,xend=.586,yend=4.93,colour='#165f72',linewidth=.35)+
 annotate('label',x=.586,y=4.84,label='0.59% annual decline',colour='#165f72',size=2.6,fill='white')+
 scale_colour_manual(values=cols)+scale_x_continuous(limits=c(-.65,2.22),breaks=c(-.5,0,.5,1,1.5,2))+
 labs(title='A  The global break-even threshold',subtitle='Lines show annual nonviral growth. Dots mark no net change.',
 x='Annual viral decline (%)',y='2050 total ASMR per 100,000')+theme(legend.position='none')

z <- subset(thresholds,location_name!='Global' & nonviral_growth>0)
z$label<-factor(scenario_levels[match(z$nonviral_growth,gN)],levels=scenario_levels)
curve <- do.call(rbind,lapply(split(z,z$label,drop=TRUE),function(a) {
 x<-seq(0,3.1,length.out=401)
 data.frame(label=a$label[1],decline=x,share=sapply(x,function(t)
  sum(is.finite(a$required_viral_decline)&100*a$required_viral_decline<=t)/nrow(a)))
}))
b <- ggplot(curve,aes(decline,share,colour=label))+
 geom_hline(yintercept=.5,colour='#a0adb4',linetype=2,linewidth=.35)+
 geom_vline(xintercept=100*g$required_viral_decline,colour='#a0adb4',linetype=3,linewidth=.4)+
 geom_step(linewidth=.7)+scale_colour_manual(values=cols,drop=TRUE,guide=guide_legend(title.position='top'))+
 scale_y_continuous(labels=label_percent(accuracy=1),limits=c(0,1),expand=expansion(mult=c(.02,.035)))+
 scale_x_continuous(breaks=0:3)+
 labs(title='B  How many locations break even?',subtitle='Share of 204 locations that reach or beat break-even',
 x='Annual viral decline (%)',y='Locations',colour='Annual nonviral growth')

focus<-subset(cause,location_name!='Global' & offset & cause %in% c('alcohol','nash'))
focus$location_name<-sub('Democratic Republic of the Congo','DR Congo',focus$location_name,fixed=TRUE)
focus$location_name<-sub('United Republic of Tanzania','Tanzania',focus$location_name,fixed=TRUE)
focus$location_name<-sub('Saint Vincent and the Grenadines','St Vincent & Grenadines',focus$location_name,fixed=TRUE)
tot<-subset(country,offset)
tot$location_name<-sub('Democratic Republic of the Congo','DR Congo',tot$location_name,fixed=TRUE)
tot$location_name<-sub('United Republic of Tanzania','Tanzania',tot$location_name,fixed=TRUE)
tot$location_name<-sub('Saint Vincent and the Grenadines','St Vincent & Grenadines',tot$location_name,fixed=TRUE)
tot<-tot[order(tot$required_viral_decline),]
stopifnot(all(is.finite(tot$required_viral_decline)))
focus$location_name<-factor(focus$location_name,levels=tot$location_name)
tot$location_name<-factor(tot$location_name,levels=levels(focus$location_name))
tot$cause<-'all'
combined<-rbind(focus[c('location_name','cause','required_viral_decline')],
                      tot[c('location_name','cause','required_viral_decline')])
combined$cause<-factor(combined$cause,levels=c('all','alcohol','nash'))
c <- ggplot(combined,aes(100*required_viral_decline, location_name))+
 geom_segment(data=tot,aes(x=0,xend=100*required_viral_decline,yend=location_name),colour='#d3dde2',linewidth=.4)+
 geom_point(aes(colour=cause,shape=cause),size=1.8,stroke=.4)+
 scale_colour_manual(values=c(all='#243746',alcohol='#b36f40',nash='#327b84'),
                    labels=c('All nonviral causes','Alcohol only','NASH only'))+
 scale_shape_manual(values=c(all=18,alcohol=19,nash=17),
                    labels=c('All nonviral causes','Alcohol only','NASH only'))+
 scale_x_continuous(expand=expansion(mult=c(.01,.08)))+
 labs(title='C  Which components put earlier gains under pressure?',
      subtitle='20 locations with 2010-2023 offsets. Named components grow by 1% annually.',
      x='Annual viral decline required to hold the 2023 total (%)',y=NULL,colour=NULL,shape=NULL)+
 theme(panel.grid.major.y=element_line(colour='#f0f3f4',linewidth=.2))
fig <- (a|b)/c + plot_layout(heights=c(1,1.29),widths=c(1.12,1))+
 plot_annotation(theme=theme(plot.background=element_rect(fill='white',colour=NA)))
path <- file.path(args[2],'Figure_7')
ggsave(paste0(path,'.png'),fig,device=ragg::agg_png,width=183,height=184,units='mm',dpi=300,bg='white')
ggsave(paste0(path,'.tiff'),fig,device=ragg::agg_tiff,width=183,height=184,units='mm',dpi=600,compression='lzw',bg='white')
ggsave(paste0(path,'.pdf'),fig,device=cairo_pdf,width=183,height=184,units='mm',bg='white')
ggsave(paste0(path,'.svg'),fig,device=svglite::svglite,width=183,height=184,units='mm',bg='white')
ggsave(file.path(args[2],'figure7_preview.png'),fig,device=ragg::agg_png,width=183,height=184,units='mm',dpi=150,bg='white')

