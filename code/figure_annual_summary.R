# connect global trajectories, annual direction and endpoint persistence.
# R evidence composite, 183 x 210 mm; all 204 countries and all 40 historical offsets.
library(ggplot2);library(patchwork);library(scales)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out<-file.path(root,'outputs/figures')
counts<-read.csv(file.path(out,'annual_counts.csv'))
gl<-read.csv(file.path(out,'global_index_source.csv'))
follow<-read.csv(file.path(out,'historical40_endpoint_classification.csv'))
y<-read.csv(file.path(out,'annual_source_all204.csv'))
lev<-c('Both down or nonviral flat','Viral down; nonviral up','Viral not down; nonviral up','Viral not down; nonviral not up')
labels<-c('Viral down / nonviral not up','Viral down / nonviral up','Viral not down / nonviral up','Neither direction')
pal<-setNames(c('#327b84','#b98346','#788fa9','#e0e4e8'),lev)
cp<-c(viral='#327b84',nonviral='#b98346',total='#334654')
theme_set(theme_minimal(base_size=6.5,base_family='Arial')+theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#e5e9ec',linewidth=.2),plot.title=element_text(face='bold',size=7.5,colour='#253744'),plot.subtitle=element_text(size=6,colour='#62717b'),axis.text=element_text(size=6,colour='#39444c'),axis.title=element_text(size=6.5),legend.title=element_blank(),plot.margin=margin(4,4,4,3)))
end<-gl[gl$year==2023,];end$label<-paste0(c(viral='Viral',nonviral='Nonviral',total='Total')[end$component],'  ',sprintf('%.1f',end$value))
a<-ggplot(gl,aes(year,value,colour=component))+geom_hline(yintercept=100,linewidth=.25,colour='#a4adb4')+geom_line(linewidth=.55)+
 geom_point(data=end,size=1.2)+geom_text(data=end,aes(label=label),hjust=-.1,size=2)+scale_colour_manual(values=cp)+
 scale_x_continuous(breaks=c(2010,2014,2018,2023),limits=c(2010,2027),expand=c(0,0))+
 labs(title='a  Global decline followed by a rebound',subtitle='Official global ASMR; 2010 = 100',x=NULL,y='Index')+theme(legend.position='none')
counts$state<-factor(counts$state,levels=rev(lev))
b<-ggplot(counts,aes(year,state))+geom_tile(aes(fill=state,alpha=n/204),colour='white',linewidth=.4)+geom_text(aes(label=n),size=2,colour='#23333e')+
 scale_fill_manual(values=pal)+scale_alpha_continuous(range=c(.12,1),limits=c(0,1))+scale_y_discrete(labels=setNames(labels,lev))+
 scale_x_continuous(breaks=2011:2023,expand=c(0,0))+labs(title='b  Annual directions across 204 countries',subtitle='Numbers are countries; each year totals 204',x='Year ending each one-year interval',y=NULL)+
 theme(legend.position='none',panel.grid=element_blank(),axis.text.x=element_text(angle=90,hjust=1,vjust=.5),axis.text.y=element_text(size=5.5))
follow$state<-factor(follow$state,levels=lev)
follow<-follow[order(follow$state,follow$c_viral),]
ord<-follow$location_name
stopifnot(nrow(follow)==40,sum(follow$state==lev[1])==6,sum(follow$state==lev[2])==11,sum(follow$state==lev[3])==23)
# Ribbon widths are proportional to country counts; endpoint windows overlap.
flow<-data.frame(state=lev[1:3],n=c(6,11,23),dest=c(0,10,25))
flow$lo<-c(0,6,17);flow$hi<-flow$lo+flow$n
ribbons<-do.call(rbind,lapply(1:3,function(i){t<-seq(0,1,length.out=100);s<-3*t^2-2*t^3;data.frame(x=t,lo=(1-s)*flow$lo[i]+s*flow$dest[i],hi=(1-s)*flow$hi[i]+s*(flow$dest[i]+flow$n[i]),state=flow$state[i])}))
c<-ggplot(ribbons,aes(x=x,ymin=lo,ymax=hi,fill=state,group=state))+geom_ribbon(alpha=.75,colour=NA)+
 geom_rect(data=flow,aes(xmin=.99,xmax=1.015,ymin=dest,ymax=dest+n,fill=state),inherit.aes=FALSE)+
 annotate('rect',xmin=-.015,xmax=0,ymin=0,ymax=40,fill=pal[2])+
 annotate('text',x=-.04,y=20,label='40 countries\nwith opposing changes\nin 2010-2021',hjust=1,size=2.3,colour='#344653')+
 geom_text(data=flow,aes(x=1.04,y=dest+n/2,label=c('6  Viral down; nonviral not up','11  Opposing changes persist','23  Viral not down; nonviral up')),inherit.aes=FALSE,hjust=0,size=2.3,colour='#344653')+
 scale_fill_manual(values=pal)+coord_cartesian(xlim=c(-.6,2),clip='off')+labs(title='c  Only 11 of the original 40 retain opposing endpoint changes',subtitle='Classification in 2010-2021 compared with 2010-2023; overlapping windows')+
 theme_void(base_family='Arial')+theme(legend.position='none',plot.title=element_text(size=7.5,face='bold',colour='#253744'),plot.subtitle=element_text(size=6,colour='#62717b'),plot.margin=margin(3,5,3,5))
short<-function(v)sub("Democratic People's Republic of Korea",'North Korea',sub('United Republic of Tanzania','Tanzania',sub('Democratic Republic of the Congo','DR Congo',sub('Bosnia and Herzegovina','Bosnia & Herzegovina',v))))
z<-y[y$location_id %in% follow$location_id,];z$country<-factor(z$location_name,levels=rev(ord))
z$state<-factor(z$state,levels=lev)
d<-ggplot(z,aes(year,country,fill=state))+geom_tile(colour='white',linewidth=.16)+scale_fill_manual(values=pal)+
 scale_x_continuous(breaks=2011:2023,expand=c(0,0))+scale_y_discrete(labels=short,expand=expansion(add=.5))+
 labs(title='d  Annual paths of every historical offset country',subtitle='One row per country; cells encode year-to-year directions',x='Year ending each one-year interval',y=NULL)+theme(panel.grid=element_blank(),legend.position='none',axis.text.y=element_text(size=5.6))
el<-do.call(rbind,lapply(c('viral','nonviral','total'),function(k)data.frame(country=factor(follow$location_name,levels=rev(ord)),component=k,value=follow[[paste0('c_',k)]])))
el$component<-factor(el$component,levels=c('viral','nonviral','total'))
lim<-max(abs(el$value))
e<-ggplot(el,aes(component,country,fill=value))+geom_tile(colour='white',linewidth=.18)+geom_text(aes(label=ifelse(abs(value)<.0005,formatC(value,digits=2,format='g',flag='+'),ifelse(abs(value)<.01,sprintf('%+.3f',value),sprintf('%+.2f',value)))),size=1.8)+
 scale_fill_gradient2(low='#327b84',mid='#fafafa',high='#b66f4a',limits=c(-lim,lim),trans=pseudo_log_trans(sigma=.1),name='ASMR change')+
 scale_x_discrete(labels=c(viral='Viral',nonviral='Nonviral',total='Total'))+scale_y_discrete(expand=expansion(add=.5))+
 labs(title='e  Endpoint balance',subtitle='Absolute change, 2010-2023',x=NULL,y=NULL)+theme(panel.grid=element_blank(),axis.text.y=element_blank(),legend.position='none')
p<-((a|b)/c/(d|e))+plot_layout(heights=c(.85,.6,2.3))+plot_annotation(caption='GBD 2023 point estimates. Panel b counts annual directions in all 204 countries; panels c-e retain all 40 historical offset countries.\nPanel e: deaths per 100,000; teal = decline, ochre = increase, with a signed pseudo-log colour scale. No joint change uncertainty is implied.',theme=theme(plot.caption=element_text(size=5.6,hjust=0,colour='#5c6972')))
# Keep the country matrix dominant and align row positions in the two lower panels.
p<-((a|b)/c/((d|e)+plot_layout(widths=c(2.4,1))))+plot_layout(heights=c(.85,.6,2.3))+plot_annotation(caption='GBD 2023 point estimates. Panel b counts annual directions in all 204 countries; panels c-e retain all 40 historical offset countries.\nPanel e: deaths per 100,000; teal = decline, ochre = increase, with a signed pseudo-log colour scale. No joint change uncertainty is implied.',theme=theme(plot.caption=element_text(size=5.6,hjust=0,colour='#5c6972')))
name<-file.path(out,'Figure_5')
svglite::svglite(paste0(name,'.svg'),width=183/25.4,height=210/25.4);print(p);dev.off()
cairo_pdf(paste0(name,'.pdf'),width=183/25.4,height=210/25.4,family='Arial');print(p);dev.off()
ragg::agg_png(paste0(name,'.png'),width=183,height=210,units='mm',res=300);print(p);dev.off()
ragg::agg_tiff(paste0(name,'.tiff'),width=183,height=210,units='mm',res=600,compression='lzw');print(p);dev.off()


