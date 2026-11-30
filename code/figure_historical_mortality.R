# connect regional histories, country dispersion and global age/sex patterns.
# R, 183 x 215 mm. All 201 countries, 32 years, 21 regions and 18 ages retained.
library(ggplot2);library(patchwork);library(scales)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out<-file.path(root,'outputs/figures')
p<-read.csv(file.path(root,'GBD2021/liver_mortality_1990_2021.csv'))
g<-p[p$country=='Global',];q<-p[p$country!='Global',];q$rate<-q$Death*1e5
stopifnot(nrow(q)==201*32,nrow(g)==32)
r<-aggregate(rate~region+year,q,mean)
last<-r[r$year==2021,];lev<-last$region[order(last$rate)]
r$region<-factor(r$region,levels=lev)
q$region<-factor(q$region,levels=lev)
sp<-c(Male='#527d9e',Female='#bd8275',Both='#344956')
theme_set(theme_minimal(base_size=6.5,base_family='Arial')+theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#e7eaed',linewidth=.18),axis.text=element_text(size=6,colour='#35434d'),axis.title=element_text(size=6.5),plot.title=element_text(size=7.5,face='bold',colour='#263d4b'),plot.subtitle=element_text(size=6,colour='#63737d'),plot.margin=margin(4,5,4,3),legend.title=element_blank(),legend.text=element_text(size=5.8)))
a<-ggplot(r,aes(year,region,fill=rate))+geom_tile()+scale_fill_gradient(low='#eef3f1',high='#23596b',trans='sqrt',name='Deaths per 100,000')+
 scale_x_continuous(breaks=c(1990,2000,2010,2021),expand=c(0,0))+scale_y_discrete(labels=function(v)gsub('_',' ',v),expand=expansion(add=.5))+
 labs(title='a  Regional histories across three decades',subtitle='Unweighted means of country ASMRs',x=NULL,y=NULL)+theme(panel.grid=element_blank(),axis.text.y=element_text(size=5.6),legend.position='bottom',legend.key.height=grid::unit(2,'mm'),legend.key.width=grid::unit(8,'mm'),legend.title=element_text(size=5.8))
q21<-q[q$year==2021,]
b<-ggplot(q21,aes(rate,region))+geom_boxplot(outlier.shape=NA,width=.55,fill='#e1eaed',colour='#698593',linewidth=.25)+
 geom_point(position=position_jitter(width=0,height=.15,seed=1721),size=.75,alpha=.6,colour='#337d87')+
 scale_x_continuous(trans=pseudo_log_trans(sigma=.5),breaks=c(1,5,10,30,60))+scale_y_discrete(expand=expansion(add=.5))+
 labs(title='b  Country variation within regions',subtitle='All 201 countries, 2021; pseudo-log axis',x='ASMR per 100,000',y=NULL)+theme(axis.text.y=element_blank(),panel.grid.major.y=element_blank())
gl<-do.call(rbind,lapply(c('Male','Female','Both'),function(s)data.frame(year=g$year,sex=s,rate=g[[if(s=='Both')'Death' else paste0(s,'Death')]]*1e5)))
end<-gl[gl$year==2021,];end$label<-paste0(end$sex,'  ',sprintf('%.2f',end$rate))
c<-ggplot(gl,aes(year,rate,colour=sex))+geom_line(linewidth=.5)+geom_point(data=end,size=1)+geom_text(data=end,aes(label=label),hjust=-.15,size=2)+scale_colour_manual(values=sp)+
 scale_x_continuous(limits=c(1990,2030),breaks=c(1990,2000,2010,2021),expand=c(0,0))+
 labs(title='c  Global sex-specific trajectories',subtitle='Archived global age-standardized mortality',x=NULL,y='ASMR per 100,000')+theme(legend.position='none')
g$ratio<-g$MaleDeath/g$FemaleDeath
d<-ggplot(g,aes(year,ratio))+geom_area(fill='#edf1f3')+geom_line(colour='#5f7c8e',linewidth=.5)+geom_point(data=g[g$year==2021,],size=1.3,colour='#344956')+
 geom_text(data=g[g$year==2021,],aes(label=sprintf('%.2f',ratio)),hjust=-.3,size=2.2)+
 coord_cartesian(ylim=c(min(g$ratio)-.1,max(g$ratio)+.1))+scale_x_continuous(limits=c(1990,2026),breaks=c(1990,2000,2010,2021),expand=c(0,0))+
 labs(title='d  Male-to-female mortality ratio',subtitle='Calculated from global ASMRs',x=NULL,y='Rate ratio')
age<-c('0_4','5_9','10_14','15_19','20_24','25_29','30_34','35_39','40_44','45_49','50_54','55_59','60_64','65_69','70_74','75_79','80_84','85')
ag<-do.call(rbind,lapply(c(1990,2021),function(y)do.call(rbind,lapply(c('Male','Female'),function(s)data.frame(year=y,sex=s,age=age,rate=as.numeric(g[g$year==y,paste0(s,'Death_',age)])*1e5)))))
ag$age<-factor(ag$age,levels=age,labels=c(gsub('_','-',age[-18]),'85+'));ag$signed<-ifelse(ag$sex=='Male',-ag$rate,ag$rate)
e<-ggplot(ag,aes(signed,age,fill=sex))+geom_col(data=ag[ag$year==2021,],width=.76,alpha=.8)+
 geom_col(data=ag[ag$year==1990,],aes(colour=sex),fill=NA,width=.42,linewidth=.3)+geom_vline(xintercept=0,linewidth=.2,colour='#87939c')+
 scale_fill_manual(values=sp)+scale_colour_manual(values=sp)+scale_x_continuous(labels=abs)+
 labs(title='e  Age profiles changed unevenly',subtitle='Male left / female right; fill 2021, outline 1990',x='Age-specific deaths per 100,000',y='Age (years)')+theme(legend.position='none',panel.grid.major.y=element_blank())
chg<-merge(ag[ag$year==1990,c('age','sex','rate')],ag[ag$year==2021,c('age','sex','rate')],by=c('age','sex'),suffixes=c('_1990','_2021'))
chg$delta<-chg$rate_2021-chg$rate_1990
f<-ggplot(chg,aes(delta,age,colour=sex))+geom_vline(xintercept=0,colour='#87939c',linewidth=.25)+geom_segment(aes(x=0,xend=delta,yend=age),position=position_dodge(width=.4),linewidth=.4)+geom_point(position=position_dodge(width=.4),size=1.1)+
 scale_colour_manual(values=sp)+labs(title='f  Absolute change by age and sex',subtitle='2021 minus 1990; male and female rates',x='Change in deaths per 100,000',y=NULL)+theme(axis.text.y=element_blank(),panel.grid.major.y=element_blank(),legend.position='bottom',legend.key.height=grid::unit(2,'mm'))
fig<-((a|b)/(c|d)/(e|f))+plot_layout(heights=c(1.35,.68,1.05),widths=c(1.35,1))+
 plot_annotation(caption='Historical GBD 2021-release database, 1990-2021; separate from the GBD 2023 etiological analysis.\nPanel b: country observations; boxes show median/IQR, whiskers extend to 1.5 IQR. Regional country means are not population-weighted estimates.',theme=theme(plot.caption=element_text(size=5.6,hjust=0,colour='#5b6b75')))
name<-file.path(out,'Figure_1')
svglite::svglite(paste0(name,'.svg'),width=183/25.4,height=215/25.4);print(fig);dev.off()
cairo_pdf(paste0(name,'.pdf'),width=183/25.4,height=215/25.4,family='Arial');print(fig);dev.off()
ragg::agg_png(paste0(name,'.png'),width=183,height=215,units='mm',res=300);print(fig);dev.off()
ragg::agg_tiff(paste0(name,'.tiff'),width=183,height=215,units='mm',res=600,compression='lzw');print(fig);dev.off()
write.csv(r,file.path(out,'regional_annual_means_source.csv'),row.names=FALSE)
write.csv(chg,file.path(out,'global_age_changes_source.csv'),row.names=FALSE)

write.csv(q21[c('country','region','rate')],file.path(out,'regional_country_rates_2021.csv'),row.names=FALSE)
write.csv(gl,file.path(out,'global_annual_sex_rates_source.csv'),row.names=FALSE)
write.csv(ag,file.path(out,'global_age_sex_profiles_source.csv'),row.names=FALSE)
