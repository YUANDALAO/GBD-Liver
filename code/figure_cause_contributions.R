# locate opposing changes, align their components, expose hidden rises.
# R asymmetric evidence composite, 183 x 220 mm; all 204 / 20 / 54 countries retained.
library(ggplot2);library(patchwork);library(scales);library(sf);library(rnaturalearth)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out <- file.path(root,'outputs/figures')
d <- read.csv(file.path(root,'GBD2023/hidden_increases_country.csv'))
d <- subset(d,start==2010 & end==2023)
stopifnot(nrow(d)==204)
d$state <- ifelse(d$viral<0 & d$nonviral>0,ifelse(d$total<0,'Partial offset','Full offset'),ifelse(d$viral<0,'Both components decline','No viral decline'))
pal <- c('Partial offset'='#b98346','Full offset'='#a84d40','Both components decline'='#327b84','No viral decline'='#b8c2cb')
cpal <- c(Alcohol='#b6814f',NASH='#6689ad',Other='#8e9b98',Hepatoblastoma='#a393b2')
short <- function(x) {
 replacements <- c('Democratic Republic of the Congo'='DR Congo','Republic of Korea'='South Korea','United Republic of Tanzania'='Tanzania','Micronesia (Federated States of)'='Micronesia','Saint Vincent and the Grenadines'='St Vincent & Grenadines','Iran (Islamic Republic of)'='Iran','Sao Tome and Principe'='Sao Tome & Principe','Bosnia and Herzegovina'='Bosnia & Herzegovina','Antigua and Barbuda'='Antigua & Barbuda')
 z<-unname(replacements[x]);ifelse(is.na(z),x,z)
}
theme_set(theme_minimal(base_size=6.5,base_family='Arial')+theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#e7eaed',linewidth=.18),axis.text=element_text(colour='#333b42',size=6),axis.title=element_text(size=6.5),plot.title=element_text(size=7.5,face='bold',colour='#243443'),plot.subtitle=element_text(size=6,colour='#65717a'),plot.margin=margin(3,4,3,3),legend.title=element_blank(),legend.text=element_text(size=6),legend.key.height=grid::unit(2,'mm'),legend.key.width=grid::unit(3,'mm')))
a <- ggplot(d,aes(viral,nonviral))+geom_hline(yintercept=0,colour='#67727c',linewidth=.25)+geom_vline(xintercept=0,colour='#67727c',linewidth=.25)+
 geom_abline(slope=-1,intercept=0,linetype=3,colour='#81909b',linewidth=.25)+geom_point(aes(colour=state,shape=state),size=1.25,stroke=.25,alpha=.85)+
 scale_colour_manual(values=pal)+scale_shape_manual(values=c('Partial offset'=17,'Full offset'=17,'Both components decline'=16,'No viral decline'=1))+
 scale_x_continuous(trans=pseudo_log_trans(sigma=.1),breaks=c(-30,-3,0,3))+scale_y_continuous(trans=pseudo_log_trans(sigma=.1),breaks=c(-10,-1,0,1,3))+
 labs(title='a  Opposing changes in 20 of 204 countries',subtitle='2010-2023; axes use signed pseudo-log scales',x='Change in viral ASMR',y='Change in nonviral ASMR')+theme(legend.position='none')
world <- ne_countries(scale=110,returnclass='sf');world<-world[world$adm0_a3!='ATA',]
world$joincode<-world$adm0_a3;world$joincode[world$joincode=='KOS']<-'XKX';world$joincode[world$joincode=='SDS']<-'SSD';world$joincode[world$joincode=='PSX']<-'PSE'
link<-read.csv(file.path(root,'integration/location_crosswalk.csv'))
d$country<-link$country[match(d$location_name,link$location_name)]
world$state<-d$state[match(world$joincode,d$country)]
b<-ggplot(world)+geom_sf(aes(fill=state),colour='white',linewidth=.08)+coord_sf(crs='+proj=robin',datum=NA)+scale_fill_manual(values=pal,na.value='#eeeeee',drop=FALSE,breaks=names(pal))+
 labs(title='b  Eleven partial and nine full offsets',subtitle='Full offset: nonviral growth exceeds the viral decline')+theme_void(base_family='Arial')+
 theme(plot.title=element_text(size=7.5,face='bold',colour='#243443'),plot.subtitle=element_text(size=6,colour='#65717a'),legend.position='bottom',legend.text=element_text(size=5.8),legend.title=element_blank(),legend.key.size=grid::unit(2,'mm'),plot.margin=margin(3,3,3,3))+guides(fill=guide_legend(nrow=2,byrow=TRUE))
o<-d[d$viral<0 & d$nonviral>0,];o<-o[order(o$total),];stopifnot(nrow(o)==20)
lev<-rev(o$location_name);o$label<-factor(o$location_name,levels=lev)
stripe<-data.frame(label=factor(lev[seq(1,20,2)],levels=lev))
base_rows<-function(p) p+scale_y_discrete(drop=FALSE,labels=short,expand=expansion(add=.65))+theme(panel.grid.major.y=element_blank(),axis.title.y=element_blank())
c<-base_rows(ggplot(o,aes(y=label))+geom_hline(yintercept=seq(2,20,2),colour='#f2f4f5',linewidth=3)+geom_vline(xintercept=0,colour='#85919a',linewidth=.25)+
 geom_segment(aes(x=viral,xend=nonviral,yend=label),colour='#c5cdd3',linewidth=.5)+geom_point(aes(x=viral),colour='#327b84',size=1.4)+geom_point(aes(x=nonviral),colour='#b98346',size=1.4)+
 labs(title='c  Decline versus growth',subtitle='Viral (teal) and nonviral (ochre)',x='Change per 100,000'))
cols<-c('alcohol','nash','other','hepatoblastoma')
long<-do.call(rbind,lapply(seq_along(cols),function(i)data.frame(label=factor(o$location_name,levels=lev),cause=names(cpal)[i],value=o[[cols[i]]])))
e<-base_rows(ggplot(long,aes(value,label,fill=cause))+geom_col(width=.62)+geom_vline(xintercept=0,colour='#85919a',linewidth=.25)+
 geom_point(data=o,aes(x=nonviral,y=label),inherit.aes=FALSE,shape=21,size=1,fill='white',stroke=.3)+scale_fill_manual(values=cpal)+labs(title='d  Sources of nonviral growth',subtitle='Signed components; circle = net change',x='Change per 100,000'))+
 theme(axis.text.y=element_blank(),legend.position='bottom')+guides(fill=guide_legend(nrow=1))
f<-base_rows(ggplot(o,aes(total,label,colour=state))+geom_vline(xintercept=0,colour='#85919a',linewidth=.25)+geom_segment(aes(x=0,xend=total,yend=label),linewidth=.4)+geom_point(size=1.5)+
 geom_text(aes(label=ifelse(abs(total)<.0005,formatC(total,digits=2,format='g',flag='+'),ifelse(abs(total)<.01,sprintf('%+.3f',total),sprintf('%+.2f',total)))),hjust=ifelse(o$total<0,1.25,-.25),size=1.8,colour='#34424b')+scale_colour_manual(values=pal)+
 scale_x_continuous(expand=expansion(mult=c(.35,.4)))+labs(title='e  Net outcome',subtitle='Total ASMR change',x='Change per 100,000'))+theme(axis.text.y=element_blank(),legend.position='none')
q<-d[d$total<0,];q<-q[order(q$total),];stopifnot(nrow(q)==54)
fields<-c('total','viral','alcohol','nash','other','hepatoblastoma')
hl<-do.call(rbind,lapply(seq_along(fields),function(i)data.frame(country=factor(q$location_name,levels=q$location_name),cause=factor(fields[i],levels=rev(fields)),value=q[[fields[i]]])))
lim<-max(abs(hl$value))
h<-ggplot(hl,aes(country,cause,fill=value))+geom_tile(colour='white',linewidth=.15)+geom_point(data=hl[hl$value>0,],shape=3,size=.75,stroke=.25)+
 scale_fill_gradient2(low='#327b84',mid='#fafafa',high='#b66f4a',limits=c(-lim,lim),trans=pseudo_log_trans(sigma=.02),breaks=c(-20,-1,0,1,20),name='Absolute change')+
 scale_x_discrete(labels=short,expand=c(0,0))+scale_y_discrete(labels=c(total='Total',viral='Viral',alcohol='Alcohol',nash='NASH',other='Other',hepatoblastoma='Hepatoblastoma'),expand=c(0,0))+
 labs(title='f  Improving totals can conceal rising components',subtitle='All 54 countries with falling total ASMR, ordered by total decline; + marks an increasing component',x=NULL,y=NULL)+
 theme(panel.grid=element_blank(),axis.text.x=element_text(angle=65,hjust=1,vjust=1,size=5),axis.text.y=element_text(size=6),legend.position='bottom',legend.title=element_text(size=6),legend.key.width=grid::unit(9,'mm'))
p<-((a|b)/(c|e|f)/h)+plot_layout(heights=c(.9,1.4,.82))+plot_annotation(caption='GBD 2023, 2010-2023. All changes are deaths per 100,000. Map grey: missing polygon/data; small territories may not appear.\nDirectional classifications use point estimates. Heatmap colour uses a signed pseudo-log scale; underlying values accompany the figure.',theme=theme(plot.caption=element_text(size=5.5,hjust=0,colour='#58636d')))
name<-file.path(out,'Figure_4')
svglite::svglite(paste0(name,'.svg'),width=183/25.4,height=220/25.4);print(p);dev.off()
cairo_pdf(paste0(name,'.pdf'),width=183/25.4,height=220/25.4,family='Arial');print(p);dev.off()
ragg::agg_png(paste0(name,'.png'),width=183,height=220,units='mm',res=300);print(p);dev.off()
ragg::agg_tiff(paste0(name,'.tiff'),width=183,height=220,units='mm',res=600,compression='lzw');print(p);dev.off()
