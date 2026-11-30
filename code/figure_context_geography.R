# map eight contextual indicators and report coverage.
# Cross-country relative position, not an exposure-effect estimate; 183 x 230 mm.
library(ggplot2);library(patchwork);library(sf);library(rnaturalearth)
root <- normalizePath('.',winslash='/',mustWork=TRUE)
out <- file.path(root,'outputs/figures')
d <- read.csv(file.path(root,'GBD2021/context_endpoints_all_domains.csv'))
keys <- c('MinimumTemperature','UnsafeWaterSource','SeaSaltAerosol','UniversalThermalClimateIndex','GenderInequalityIdx','InequalityAdjustedHDI','IodizedSalt','LowTemperatureExposure')
titles <- c('Minimum temperature','Unsafe water source','Sea-salt aerosol','Universal thermal climate index','Gender inequality index','Inequality-adjusted HDI','Iodized salt','Low-temperature exposure')
world <- ne_countries(scale=110,returnclass='sf')
world <- world[world$adm0_a3!='ATA',]
world$joincode <- world$adm0_a3
world$joincode[world$joincode=='KOS'] <- 'XKX'
world$joincode[world$joincode=='SDS'] <- 'SSD'
world$joincode[world$joincode=='PSX'] <- 'PSE'
panels <- list();sources <- list()
for(i in seq_along(keys)) {
 year <- if(keys[i]=='IodizedSalt')2010 else 2021
 x <- d[d$predictor==keys[i] & d$year==year,]
 stopifnot(nrow(x)==201,!anyDuplicated(x$country))
 x$value[!is.finite(x$value)] <- NA
 n <- sum(!is.na(x$value))
 x$percentile <- 100*(rank(x$value,na.last='keep',ties.method='average')-.5)/n
 x$mapped_110m <- x$country %in% world$joincode
 sources[[i]] <- x
 world$percentile <- x$percentile[match(world$joincode,x$country)]
 panels[[i]] <- ggplot(world)+geom_sf(aes(fill=percentile),colour='#888888',linewidth=.08)+
  coord_sf(crs='+proj=robin',datum=NA)+
  scale_fill_gradientn(colours=c('#eef3ef','#aecdc4','#5d9ca1','#24566d'),limits=c(0,100),breaks=c(0,25,50,75,100),na.value='#dddddd',name='Country percentile')+
  labs(title=titles[i],subtitle=sprintf('%d: %d countries with values; %d mapped',year,n,sum(x$mapped_110m & !is.na(x$value))))+
  theme_void(base_family='Arial')+theme(plot.title=element_text(size=8,face='bold'),plot.subtitle=element_text(size=6),legend.position='bottom',legend.title=element_text(size=7),legend.text=element_text(size=6))
}
p <- wrap_plots(panels,ncol=2,guides='collect')+plot_annotation(tag_levels='a',caption='Ranks describe relative positions among countries with data; higher does not necessarily mean worse.\nGrey: no value or unmatched polygon. Iodized salt uses 2010 because no 2021 values are available.\nMidrank percentile = 100 x (rank - 0.5) / n. Original stored values and missing entries accompany the figure.',theme=theme(plot.caption=element_text(size=6,hjust=0),plot.tag=element_text(size=10,face='bold'))) & theme(legend.position='bottom')
name <- file.path(out,'SI_context_geography')
svglite::svglite(paste0(name,'.svg'),width=183/25.4,height=230/25.4);print(p);dev.off()
cairo_pdf(paste0(name,'.pdf'),width=183/25.4,height=230/25.4,family='Arial');print(p);dev.off()
ragg::agg_png(paste0(name,'.png'),width=183,height=230,units='mm',res=300);print(p);dev.off()
ragg::agg_tiff(paste0(name,'.tiff'),width=183,height=230,units='mm',res=600,compression='lzw');print(p);dev.off()
write.csv(do.call(rbind,sources),file.path(out,'context_geography_source.csv'),row.names=FALSE)
