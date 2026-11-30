library(fixest)
p<-read.csv('GBD2021/mortality_association_panel.csv')
vars<-c('UnsafeSanitation','UnsafeWaterSource','NoHandwashFacility','Asian','VitA','SocioDemographicIdx','HumanDevelopmentIdx','InequalityAdjustedHDI')
results<-list()
for(k in vars){
 q<-p[is.finite(p[[k]]) & is.finite(p$ASMR),]
 iq<-IQR(q[[k]]); nc<-length(unique(q$country))
 varying<-sum(tapply(q[[k]],q$country,function(z)diff(range(z))>1e-10))
 row<-data.frame(predictor=k,rows=nrow(q),countries=nc,years=length(unique(q$year)),within_varying_countries=varying,iqr=iq,beta=NA_real_,se=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,status='not estimable')
 if(is.finite(iq) && iq>0 && varying>0){
  q$exposure<-q[[k]]/iq
  fit<-tryCatch(feols(ASMR~exposure|country+year,data=q,vcov=~country,notes=FALSE),error=function(e)e)
  if(inherits(fit,'fixest') && 'exposure' %in% names(coef(fit))){
   row$beta<-unname(coef(fit)['exposure']);row$se<-unname(se(fit)['exposure'])
   row$lower<-row$beta-qt(.975,nc-1)*row$se;row$upper<-row$beta+qt(.975,nc-1)*row$se
   row$p<-2*pt(abs(row$beta/row$se),df=nc-1,lower.tail=FALSE);row$status<-'estimated'
  }
 }
 results[[k]]<-row
}
r<-do.call(rbind,results)
r$q_BH<-p.adjust(r$p,method='BH',n=length(vars))
write.csv(r,'GBD2021/mortality_within_country_results.csv',row.names=FALSE)
print(r,row.names=FALSE)
capture.output(sessionInfo(),file='GBD2021/association_R_session.txt')
