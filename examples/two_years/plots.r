setwd('/home/george/GitHub/hydraulic_bayesian_mortality/examples/two_years/')

rt<-readFile("risk_timeseries.csv",col_type=c(case_id="c",inference="c",.default="n"))

pp<-readFile("parameter_particles.csv",col_type=c(.default="n"))

pp%>%
    ggplot(aes(particle,P50_MPa))+
    geom_line()

pp%>%
    ggplot(aes(x=P50_MPa))+
    geom_histogram(bins=50)

rt%>%
    ggplot(aes(elapsed_days,mean_Pdeath))+
    geom_line()

ht<-readFile("hydraulic_trajectories.csv",col_type=c(case_id="c",.default="n"))

ht%>%names

ht%>%
    filter(p50_member==2)%>%
    pivot_longer(c(T_C,VPD_kPa,PLC_percent,gsw_mol_m2_s,E_L_h),
                 names_to="variables",values_to="values")%>%
    ggplot(aes(time_h,values,colour=factor(p50_member)))+
    geom_line()+
    facet_wrap(.~variables,nrow=5,ncol=1,scales="free")
