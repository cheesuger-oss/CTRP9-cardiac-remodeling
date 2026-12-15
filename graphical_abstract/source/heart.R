# R grid vectors. Coordinates use a 1200-unit design width, with y increasing down.
xy <- function(x,y) cbind(x,y)
curve3 <- function(x0,y0,...,n=17){
 g <- matrix(c(...),ncol=6,byrow=TRUE)
 t <- seq(0,1,length.out=n)[-1]
 result <- matrix(c(x0,y0),nrow=1)
 for(i in seq_len(nrow(g))){
  points <- rbind(tail(result,1), matrix(g[i,],ncol=2,byrow=TRUE))
  result <- rbind(result,cbind((1-t)^3,3*(1-t)^2*t,3*(1-t)*t^2,t^3)%*%points)
 }
 result
}
rot <- function(p,ang=0,x=0,y=0){
 a <- ang*pi/180
 sweep(p%*%matrix(c(cos(a),-sin(a),sin(a),cos(a)),2),2,c(x,y),"+")
}
ln <- function(p,col=ink,w=1.75,dash=1,end="round"){
 grid.lines(p[,1]/W, 1-p[,2]/H,gp=gpar(col=col,lwd=w*mm/25.4*96/W,lty=dash,lineend=end,linejoin="round"))
}
poly <- function(p,fill,col=NA,w=1.5){
 grid.polygon(p[,1]/W,1-p[,2]/H,gp=gpar(fill=fill,col=col,lwd=w*mm/25.4*96/W,linejoin="round"))
}
seg <- function(x,y,x1,y1,...) ln(xy(c(x,x1),c(y,y1)),...)
ring <- function(x,y,rx,ry=rx,ang=0){
 t <- seq(0,2*pi,length.out=55)
 rot(xy(rx*cos(t),ry*sin(t)),ang,x,y)
}
el <- function(x,y,rx,ry=rx,fill,col=NA,w=1.5,ang=0){
 poly(ring(x,y,rx,ry,ang),fill,col,w)
}
box <- function(x,y,x1,y1,fill) poly(xy(c(x,x1,x1,x),c(y,y,y1,y1)),fill)
# Original spot illustrations. Heart shown in frontal section.
chamber_heart <- function(x,y,side) {
  stopifnot(side %in% c("RV","LV"))
  loc <- function(p) rot(p,0,x,y)
  P <- function(f,b,w,...)poly(loc(curve3(...)),f,b,w)
  C <- function(f,w,...)ln(loc(curve3(...)),f,w)
  E <- function(a,b,r,h,f,k=NA,w=1,g=0)el(x+a,y+b,r,h,f,k,w,g)
  red <- "#B95F63"; pink <- "#EC938C"; light <- "#FFD2C3"
  navy <- "#466987"; sky <- "#80B2CE"
  tube <- function(ven,w,...) {
    C(if(ven)navy else red,w+2.5,...)
    C(if(ven)sky else pink,w,...)
  }
  # Posterior great vessels, vena cava and entries of the pulmonary veins.
  tube(FALSE,11,19,-36,27,-28,26,-20,34,-10)
  tube(TRUE,9,-5,-28,-21,-32,-36,-27,-47,-25)
  tube(TRUE,12,-32,23,-33,7,-31,-28,-33,-39)
  E(-33,-39,6,2,"#476283","#C0DEEB",1)
  C("#BDE2EA",2,-36,-35,-35,-31,-35,-25,-35,-21)
  for(j in 0:1) {
    tube(FALSE,5.5,28,-12+j*9,35,-15+j*9,42,-20+j*9,47,-20+j*9)
    E(47,-20+j*9,1.8,3.2,"#8A4856",light,.9,67)
  }
  # Aortic arch and branches.
  for(i in 0:2){
    a <- -12+i*12
    b <- -54+abs(i-1)*3
    tube(FALSE,5.8,a+2-i,-36,a+1,-40,a-4+i*5,-47,a-4+i*4,b)
    E(a-4+i*4,b,3.2,1.4,"#914257",light,.75)
  }
  tube(FALSE,13,-6,-8,-15,-32,-9,-43,5,-42,17,-42,20,-37,23,-27)
  C("#FFD0B4",3,-13,-23,-18,-42,6,-52,16,-40)
  C("#E97C76",3,-5,-18,-9,-32,-5,-39,6,-37)
  # Atria
  P("#E6A39D","#96595D",1.4,1,-12,13,-26,34,-28,40,-9,46,1,42,12,41,14,32,10,3,9,1,-12)
  P("#AE646D",NA,1,6,-12,12,-23,35,-24,37,-4,39,5,33,7,17,7,11,6,7,-1,6,-12)
  C("#F3B9AE",1.6,19,-17,26,-21,32,-15,33,-10)
  P("#DFA09D","#9E6067",1.5,-42,15,-55,0,-47,-20,-36,-23,-23,-27,-11,-21,-6,1,-19,11,-29,10,-42,15)
  P("#A9606B",NA,1,-40,9,-48,-3,-43,-18,-33,-19,-24,-22,-17,-15,-14,2,-23,8,-30,9,-40,9)
  C("#EDB2AD",1.5,-41,-3,-38,-12,-39,-15,-33,-16)
  # Pulmonary artery crosses the arch anteriorly
  tube(TRUE,11,-10,2,-1,-28,4,-29,32,-34)
  C("#BFE1EC",2.2,-11,-10,0,-29,8,-28,31,-35)
  E(32,-34,3.1,5.8,"#426484","#C9E6ED",1.1,62)
  # LV mural section and septum. The LV wraps around the apex.
  l <- if(side=="LV")c("#D46A63","#963F4E","#823244","#F2AB96","#FFD3BE") else
    c("#E99890","#AB5D64","#984E59","#F8BCAF","#FFDAC3")
  r <- if(side=="RV")c("#299D90","#146660","#145C61","#82D4C0","#D1F0D9") else
    c("#EA9289","#AB5F64","#984E59","#F5BAAC","#FFD4BF")
  P(l[1],l[2],1.65,-6,-1,2,-10,14,-7,19,-4,25,-2,34,-3,39,0,
    50,5,51,30,39,49,34,59,24,59,13,53,-1,46,-13,12,-6,-1)
  P(l[2],NA,1,22,51,40,54,47,16,41,5,50,12,46,38,38,49,32,58,27,56,22,51)
  C(l[4],2.7,11,1,1,10,13,30,22,40)
  C(l[4],1.8,39,8,45,21,39,37,36,40)
  C(l[4],2.3,20,47,24,51,31,51,35,45)
  P(l[3],l[5],1.35,7,-1,18,0,28,0,34,2,38,9,37,29,33,37,
    30,46,28,46,24,40,17,31,5,13,7,-1)
  # LV papillary contours
  P(l[1],l[5],1.15,16,28,14,20,10,14,14,14,19,14,21,28,26,35,25,37,19,32,16,28)
  P(l[1],l[5],1.1,33,37,32,26,26,17,30,16,34,15,34,27,36,29)
  # RV has a thinner free wall and a shorter cavity
  P(r[1],r[2],1.55,-45,2,-35,-1,-19,0,-12,-7,-7,-10,1,-7,1,-1,
    -2,14,9,33,19,46,24,53,20,56,11,52,-14,43,-46,31,-45,2)
  P(r[3],r[5],1.3,-40,7,-31,4,-17,4,-12,-1,-6,-6,-4,5,-4,10,
    -3,22,6,35,11,44,-8,37,-36,28,-40,7)
  C(r[4],2.4,-38,21,-28,37,4,45,13,49)
  P(r[1],r[5],1.05,-29,25,-27,21,-27,14,-23,15,-21,16,-22,27,-17,32)
  P(r[1],r[5],1.05,-9,36,-10,26,-19,19,-14,16,-9,16,-8,28,-3,33)
  # Valve leaflets and chordae
  for(z in list(c(-37,3,-25,18),c(-13,0,-14,17),c(9,-1,15,16),c(34,0,31,18))){
    a<-z[1];b<-z[2];u<-z[3];v<-z[4]
    k<-if(a %in% c(-37,9)) 1 else -1
    C("#FFE0BC",1.1,a+6*k,b+6,u,v-7,u,v-4,u,v)
    P("#FFEFCC","#986A5D",.75,a,b-2,a+1*k,b+6,a+5*k,b+8,a+9*k,b+10,a+5*k,b+3,a+7*k,b,a,b-2)
  }
}

