load(fl$harwood)

harwood%>%
    mutate(swc.f=coalesce(approx(x=rH_f,y=swc,xout=rH_f,method="linear",ties=mean)$y,swc))%>%
    ungroup()%>%
    select(hour,Tair_f,swc.f,VPD_f,daytime)%>%
    mutate(swc.f=swc.f/100,
           time_h = cumsum(hour))%>%
    view

    write_csv(file="harwood_f.csv")

