# Run from the project root with the R figure environment. Text and geometry only.
source("analysis/jmcc_revision9/other/theme.R")
e=read.delim("analysis/jmcc_revision9/stats/correlations.tsv")
f=read.delim("analysis/jmcc_fig5_final/forest/plot.tsv")
stopifnot(all(e$n==c(177,22,136,95,82)),all(f$n==c(26,313,105)))
neutral="#1C3443"; grey="#435A68"; rv="#076D97";lv="#A74810"; sea="#006A64"; line="#B3C4CA"
dot=function(x,y,str,col=neutral,pt=8.3,face=1,h=.5){
 annotate("text",x=x,y=y,label=str,colour=col,size=pt/2.8453,fontface=face,family="Arial",hjust=h,lineheight=1.16)
}
bar=function(x,y,u,v,col=line,lw=.35,arrow=FALSE){
 if(arrow) annotate("segment",x=x,y=y,xend=u,yend=v,linewidth=lw,colour=col,arrow=grid::arrow(type="closed",length=unit(1.45,"mm"))) else annotate("segment",x=x,y=y,xend=u,yend=v,linewidth=lw,colour=col)
}
plate=function(a,b,c,d,fill) annotate("rect",xmin=a,xmax=c,ymin=b,ymax=d,fill=fill)
# Schematic short-axis section with a crescent RV and circular LV, not to scale.
vent=function(x,y,right){
  theta=seq(0,2*pi,length.out=181)
  band=function(a,b,r1,r2,colour){
    data.frame(x=a+r1*cos(theta),y=b+r2*sin(theta)) |>
      geom_polygon(mapping=aes(x,y),data=_,inherit.aes=FALSE,fill=colour,colour=NA)
  }
  rcol=if(right) rv else "#B6C7CE"; lcol=if(right) "#B6C7CE" else lv
  list(band(x-1.8,y+.7,9.9,7.2,rcol),band(x-1.7,y+.7,8.2,5.55,"white"),
       band(x+3.0,y,8.05,8.05,lcol),band(x+3.0,y,4.8,4.8,"white"),
       dot(x+3.0,y,"LV",if(right) grey else lv,6.7,2),dot(x-7.2,y+.6,"RV",if(right) rv else grey,6.4,2))
}
fmt=function(v)sub("-","−",sprintf("%.3f",v),fixed=T)
p=ggplot()+theme_void()+theme(plot.margin=margin(0,0,0,0))+
  coord_fixed(xlim=c(0,180),ylim=c(0,139),expand=F)+
  dot(3,133.5,"Myocardial C1QTNF9 and extracellular matrix gene expression",neutral,12,2,0)+
  bar(3,129,177,129,neutral,.42)+
  vent(17,115,TRUE)+vent(107,115,FALSE)+
  dot(32,122,"Tetralogy of Fallot (TOF)",rv,9.6,2,0)+dot(32,115.4,"22 children and 4 adult donors",neutral,8.7,1,0)+
  dot(32,109,"26 right ventricular samples",grey,8.2,1,0)+
  dot(122,122,"End-stage left heart failure",lv,9.6,2,0)+dot(122,115.4,"95 ICM and 82 DCM patients",neutral,8.7,1,0)+
  dot(122,109,"136 donors, 313 left ventricles total",grey,8.2,1,0)+
  bar(90,126,90,105,"#D6E1E4")+
  bar(46,104,46,99,rv,.43)+bar(46,99,89.9,99,rv,.43)+
  bar(134,104,134,99,lv,.43)+bar(134,99,89.9,99,lv,.43)+
  bar(90,99,90,95,sea,.45,TRUE)+
  plate(3,78,177,94,"#E6F3F1")+
  dot(90,89.5,"11 genes shared by two matrix-enriched modules",sea,10.3,2)+
  dot(90,82.7,"Mean expression of 10 genes was higher in all three disease groups than in their respective controls.",neutral,8.25)+
  dot(3,71.5,"Does C1QTNF9 track the 11-gene score among patients?",neutral,10.3,2,0)+
  dot(176,71.5,"Pearson r   [95% CI]",grey,8.2,2,1)+
  bar(3,67.5,177,67.5)+
  bar(3,56,177,56,"#DCE4E7",.23)+bar(3,44.5,177,44.5,"#DCE4E7",.23)+bar(3,33,177,33)+
  dot(4,61.7,"TOF right ventricle",rv,8.6,2,0)+dot(4,50.2,"Failing left ventricle",lv,8.6,2,0)+
  dot(4,38.7,"Adult right ventricle",rv,8.6,2,0)+
  dot(46,61.7,"22 children",neutral,8.45,1,0)+dot(46,50.2,"177 patients",neutral,8.45,1,0)+
  dot(46,38.7,"105 transplant recipients",neutral,8.45,1,0)+
  dot(86.5,61.7,"Unadjusted",grey,7.9,1,0)+dot(86.5,50.2,"Adjusted for etiology",grey,7.9,1,0)+
  dot(86.5,38.7,"RV function group + 21 SVs",grey,7.9,1,0)+
  dot(4,26.3,"Rat right ventricular pressure overload",neutral,8.8,2,0)+
  dot(4,19.9,"Banding (6) and monocrotaline (11)",grey,8.1,1,0)+
  dot(4,11.1,"No marker correlation passed correction\nafter adjustment for experimental group.",neutral,8.35,1,0)+
  bar(90,28,90,6,"#CBD8DC")+
  dot(95,26.3,"CTRP9 perturbation in mice",neutral,8.8,2,0)+
  dot(95,19.9,"Overexpression and deletion (4 vs 3 per comparison)",grey,8.1,1,0)+
  dot(95,11.1,"Three collagen transcripts fell after overexpression.\nNone rose significantly after deletion.",neutral,8.35,1,0)
est=rbind(e[c(2,1),c("r","lo","hi")],f[3,c("r","lo","hi")])
for(i in 1:3) p=p+dot(176,73.2-i*11.5,paste0(fmt(est$r[i]),"   [",fmt(est$lo[i]),", ",fmt(est$hi[i]),"]"),neutral,8.3,2,1)
render_plot(p,"Figure_1",139)
print(sessionInfo())
