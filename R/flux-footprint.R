#' Flux-Footprint Parametrization (FFP) according to Kljun et al., 2015
#'
#'@description Calculates the Flux-Footprint Parametrization (FFP) according to Kljun et al., 2015
#'@param zm measurement height [m] (effective height above displacement height)
#'@param ws_mean mean horizontal wind speed [m/s] (alternatively you can also use \code{z0})
#'@param wd_mean mean wind direction [deg] (meteorological convention: direction the wind comes from, clockwise from north; x=east, y=north; used to rotate flux footprint, optional). The footprint then extends from the station towards the bearing \code{wd_mean} (unrotated, i.e. along +x, if not given)
#'@param L Obukhov length [m]
#'@param v_sd standard deviation of crosswind [m/s]
#'@param ustar friction velocity [m/s]
#'@param z0 roughness length [m] (either \code{ws_mean} or \code{z0} have to be given; if both are given \code{ws_mean} is used)
#'@param blh boundary-layer height [m]
#'@param contours which contour lines should be calculated? default: \code{contours=seq(0.9,0.1,-0.1)}
#'@param nres number of grid cells used to discretize the flux footprint (integer, default: \code{nres=1000}); the grid spacing follows from the scaling and is not 1 m in general
#'@param plot logical, should the flux footprint be plotted? default \code{plot=TRUE}
#'
#'@return list containing all relevant flux footprint information: \code{x}, \code{y} [m] (distance from the station, x=east, y=north), \code{f2d} [1/m^2] (matrix, \code{f2d[i,j]} belongs to \code{(x[i],y[j])}, integrates to 1), \code{xcontour}, \code{ycontour} [m] (list, one vector per contour level; several pieces are separated by NA), \code{contour_levels}, \code{crosswind_integrated} [1/m] (unrotated, as function of \code{x}) and \code{xmax} [m] (analytical peak location of the unrotated crosswind-integrated footprint)
#'@export
#'
#'@importFrom omnibus rotateMatrix
#'
#'@examples
#'#unrotated (i.e. if wind direction not given):
#'ffp=calc_flux_footprint_Kljun2015(zm=20,ws_mean=2,blh=200,L=-1.5,
#'      v_sd=0.6,ustar=0.4,contours=0.8)
#'#rotated (i.e. given wind direction):
#'ffp=calc_flux_footprint_Kljun2015(zm=20,ws_mean=2,wd_mean=80,blh=200,L=-1.5,
#'      v_sd=0.6,ustar=0.4,contours=0.8)
#'
calc_flux_footprint_Kljun2015 = function(zm,ws_mean=NA,wd_mean=NA,L,v_sd,ustar,z0=NA,blh,contours=seq(0.9,0.1,-0.1),nres=1000,plot=TRUE) {
    #print("Given parameters for flux footprint calculation:")
    #print(list(zm = zm,ws_mean = ws_mean,wd_mean = wd_mean,L = L,v_sd = v_sd,ustar = ustar,z0 = z0,blh = blh,contours = contours,nres = nres,plot = plot))
    #print("----------------------------\n")
    if (nres%%2 != 0) {
        nres=nres+1
        warning("`nres` has been changed to `nres + 1` as an even grid cell number is required. FFP calculation continues.")
    }
    #if (zm<=0 || ustar<=0 || v_sd<=0) {
    #    stop("Check input parameters: `zm, ustar, v_sd` have all to be positive.")
    #}
    #fitting parameters for crosswind-integrated footprint, see (Kljun et al., 2015) eq. 17
    a=1.452
    b=-1.991
    c=1.462
    d=0.136
    xstarmax=-c/b+d #eq. 20
    #fitting parameters for crosswind footprint, see (Kljun et al., 2015) eq. 19
    ac=2.17
    bc=1.66
    cc=20
    #prepare non-dimensional upwind distance
    xstar=seq(d,30,length=nres+1)[-1]
    #calculate crosswind-integrated footprint
    fstar=a*(xstar-d)^b*exp(-c/(xstar-d)) #eq. 14
    #calculate standard deviation of crosswind distance
    sigmay_star=ac*sqrt(bc*xstar^2/(1+cc*xstar)) #eq. 18
    #calculate real scale footprint and maximum location
    if (!is.na(ws_mean)) { #use ws_mean if given
        aux1=zm/(1-zm/blh)*ws_mean/ustar*karman()
        x=xstar*aux1 #eq. 21 for all xstar
        fy_mean=fstar/aux1 #eq. 8 inverted
        xmax=xstarmax*aux1
    } else if (!is.na(z0)) {
        #uses eq. 5, stability correction function for diabatic wind profiles following Hogstroem, 1996
        if (L<=0) { #unstable or neutral conditions
            xi=(1-19*zm/L)^0.25
            psim=log((1+xi^2)/2) + 2*log((1+xi)/2) - 2*atan(xi)+pi/2 
        } else { #stable conditions
            psim=-5.3*zm/L
        }
        aux2=zm/(1-zm/blh)*(log(zm/z0)-psim)
        x=xstar*aux2 #eq. 22
        xmax=xstarmax*aux2
        if ((log(zm/z0)-psim)>0) {
            fy_mean=fstar/aux2 #eq. 9
        }
    } else {
        stop("You have to know either ws_mean or z0.")
    }
    #real-scale, coordinates, 2d footprint
    ps1=min(1,abs(1/(zm/L))*1E-5 + ifelse(L<=0,0.8,0.55))
    sigmay=sigmay_star/ps1*zm*v_sd/ustar #eq. 13 inverted
    npos=nres/2
    x_pos=x[seq_len(npos)]
    fy_pos=fy_mean[seq_len(npos)]
    sigmay_pos=sigmay[seq_len(npos)]
    dx=median(diff(x_pos),na.rm=TRUE)
    y=seq(-(nres/2)*dx,(nres/2-1)*dx,dx)
    dy=median(diff(y),na.rm=TRUE)
    fmat_pos=matrix(NA_real_,nrow=npos,ncol=length(y))
    for (i in seq_len(npos)) {
        fmat_pos[i,]=fy_pos[i]/(sqrt(2*pi)*sigmay_pos[i])*exp(-y^2/(2*sigmay_pos[i]^2)) #eq. 10
    }
    fmat=rbind(matrix(0,nrow=npos,ncol=length(y)),fmat_pos)
    x=c(-rev(x_pos),x_pos)
    #normalize for calculating crosswind-integated flux footprint
    fmat=fmat/sum(fmat*dx*dy,na.rm=TRUE)
    crosswind_integrated=rowSums(fmat,na.rm=TRUE)*dy
    #rotate flux footprint
    if (!is.na(wd_mean)) {
        #rotate area (2d data) using polar coordinates
        #angle=atan2(ymat,xmat)
        #dist=sqrt(xmat^2+ymat^2)
        #xmat_rot=dist*sin(wd-angle)
        #ymat_rot=dist*cos(wd-angle)
        #rotate ffp directly using omnibus package
        wd_mean=ifelse(wd_mean<180,wd_mean+180,wd_mean-180)
        fmat=omnibus::rotateMatrix(fmat,wd_mean+90)
        fmat[which(is.na(fmat),arr.ind=TRUE)]=0
        fmat=fmat/sum(fmat*dx*dy,na.rm=TRUE) #renormalize after rotation
        #rotate contours
        #for (i in 1:length(contours)) {  
        #    wd=wd_mean*pi/180
        #    angle=atan2(ffp_cont$ycont[[i]],ffp_cont$xcont[[i]])
        #    dist=sqrt(ffp_cont$xcont[[i]]^2+ffp_cont$ycont[[i]]^2)
        #    xcont_rot[[i]]=dist*sin(wd-angle)
        #    ycont_rot[[i]]=dist*cos(wd-angle)
        #}
    }
    #footprint contours
    fcont=get_contours_from_f2d(x,y,fmat,contours=contours)
    xcont=fcont$xcont
    ycont=fcont$ycont
    #output
    ffp=list()
    ffp$x=x
    ffp$y=y
    ffp$f2d=fmat
    ffp$xcontour=xcont
    ffp$ycontour=ycont
    ffp$contour_levels=contours
    ffp$crosswind_integrated=crosswind_integrated
    ffp$xmax=xmax #x[which(crosswind_integrated==max(crosswind_integrated,na.rm=TRUE))] #use analytical xmax instead of numerical
    tryCatch({
        if (plot==TRUE) plot_flux_footprint(ffp)
    }, error = function(w) {
        message("An error occurred when plotting the flux footprint.")
    })
    return(ffp)
}


#' Flux-Footprint Calculation according to Kormann and Meixner, 2001
#'
#'@description Calculates the Flux-Footprint Parametrization (FFP) according to Kormann and Meixner, 2001
#'@param zm measurement height [m]
#'@param ws_mean mean horizontal wind speed [m/s] (alternatively you can also use \code{z0})
#'@param wd_mean mean wind direction [deg] (meteorological convention: direction the wind comes from, clockwise from north; x=east, y=north; used to rotate flux footprint, optional). The footprint then extends from the station towards the bearing \code{wd_mean} (default: along +x, i.e. like \code{wd_mean=90})
#'@param L Obukhov length [m]
#'@param v_sd standard deviation of crosswind [m/s]
#'@param ustar friction velocity [m/s]
#'@param z0 roughness length [m] (either \code{ws_mean} or \code{z0} have to be given; if both are given \code{ws_mean} is used)
#'@param contours which contour lines should be calculated? default: \code{contours=seq(0.9,0.1,-0.1)}
#'@param nres number of grid cells used to discretize the flux footprint (integer, default: \code{nres=1000} to get a domain ranging from -500 to 500)
#'@param dx resolution [m] (default: \code{dx=1})
#'@param plot logical, should the flux footprint be plotted? default \code{plot=TRUE}
#'
#'@return list containing all relevant flux footprint information: \code{x}, \code{y} [m] (distance from the station, x=east, y=north), \code{f2d} [1/m^2] (matrix, \code{f2d[i,j]} belongs to \code{(x[i],y[j])}, integrates to 1), \code{xcontour}, \code{ycontour} [m], \code{contour_levels}, \code{crosswind_integrated} [1/m] (unrotated) and \code{xmax} [m] (location of the maximum of the crosswind-integrated footprint)
#'@export
#'
#'@examples
#'#unrotated (i.e. if wind direction not given):
#'ffp=calc_flux_footprint_KM2001(zm=20,ws_mean=2,L=-1.5,
#'      v_sd=0.6,ustar=0.4,z0=0.1,contours=0.8)
#'#rotated (i.e. given wind direction):
#'ffp=calc_flux_footprint_KM2001(zm=20,ws_mean=2,wd_mean=80,L=-1.5,
#'      v_sd=0.6,ustar=0.4,z0=0.1,contours=0.8)
#'
calc_flux_footprint_KM2001 = function(zm,ws_mean=NA,wd_mean=NA,L,v_sd,ustar,z0=NA,contours=seq(0.9,0.1,-0.1),nres=1000,dx=1,plot=TRUE) {
    #print("Given parameters for flux footprint calculation:")
    #print(list(zm = zm,ws_mean = ws_mean,wd_mean = wd_mean,L = L,v_sd = v_sd,ustar = ustar,z0 = z0,contours = contours,nres = nres,dx = dx, plot = plot))
    #print("----------------------------\n")
    #if (zm<=0 || ustar<=0 || v_sd<=0) {
    #    stop("Check input parameters: `zm, ustar, v_sd` have all to be positive.")
    #}
    if (is.na(ws_mean) && is.na(z0)) stop("You have to know either ws_mean or z0.")
    #init + create domain
    if (nres%%2 != 0) {
        nres=nres+1
        warning("`nres` has been changed to `nres + 1` as an even grid cell number is required. FFP calculations continues.")
    }
    x=seq(-nres/2*dx,nres/2*dx,dx)
    y=x
    nx=length(x)
    grid=expand.grid(x,y)
    x2d=matrix(grid[,1],nrow=nx,byrow=TRUE)
    y2d=matrix(grid[,2],nrow=nx,byrow=TRUE)
    f2d=array(NA,dim=c(nx,nx))
    zeta=zm/L
    if (zeta>0) { #stable
        phi=1+5*zeta #eq 33
        if (!is.na(ws_mean)) { #real wind
            u=ws_mean
        } else { #MOST windprofile
            u=ustar/karman()*(log(zm/z0)+5*zeta) #eq 31 with 35 for psi
        }
        m=ustar/karman()*phi/u #eq 36
        n=1/phi #eq 36
    } else if (zeta==0) { #neutral
        phi=1
        if (!is.na(ws_mean)) { #real wind
            u=ws_mean
        } else { #MOST windprofile
            u=ustar/karman()*log(zm/z0)
        }
        m=ustar/karman()/u
        n=1
    } else { #unstable
        zeta2=(1-16*zeta)^0.25 #eq 35 below
        psi=-2*log((1+zeta2)/2)-log((1+zeta2^2)/2)+2*atan(zeta2)-pi/2 #eq 35
        phi=(1-16*zeta)^(-0.25) #eq 33
        if (!is.na(ws_mean)) { #real wind
            u=ws_mean
        } else { #MOST windprofile
            u=ustar/karman()*(log(zm/z0)+psi) #eq 31
        }
        m=ustar/karman()*phi/u
        n=(1-24*zeta)/(1-16*zeta) #eq 36
    }
    r=2+m-n #table 1 / shape factor
    mu=(1+m)/r #table 1 continued
    U=u/(zm^m) #eq 11 / A1
    K=karman()*ustar*zm/phi/zm^n #A2
    xi=U*zm^r/(r^2*K) #eq 19 / flux length scale
    gamma_mu=ifelse(mu==0,0,gamma(mu))
    gamma_1r=ifelse(1/r==0,0,gamma(1/r))      
    #parameters from ART footprint tool from Neftel et al, 2007
    A=1+mu #A9
    B=U*(zm^r)/(r^2*K) #A10
    C=(B^mu)/gamma_mu #A11
    D=v_sd*gamma_1r*(r^2*K/U)^(m/r)/(gamma_mu*U) #A12
    E=(r-m)/r #A13
    #crosswind-integrated flux footprint (unrotated)
    h0=D*x2d^E
    crosswind_integrated=apply(1/(sqrt(2*pi)*h0)*exp(-y2d^2/(2*h0^2))*C*x2d^(-A)*exp(-B/x2d),2,sum,na.rm=TRUE)*dx #integral over y [1/m] (was: mean over y)
    #wind direction
    wd=ifelse(!is.na(wd_mean),wd_mean,90) #default 90: footprint along +x as in Kljun2015 (was 0, i.e. along +y)
    x_tmp=x2d*cos(wd*pi/180)+y2d*sin(wd*pi/180)
    y_tmp=-x2d*sin(wd*pi/180)+y2d*cos(wd*pi/180)
    x_mask=(x_tmp>0)
    x_masked=x_mask*x_tmp
    #calculation        
    h0=D*x_masked^E
    f2d=1/(sqrt(2*pi)*h0)*exp(-y_tmp^2/(2*h0^2))*C*x_masked^(-A)*exp(-B/x_masked) #eq 2 in Neftel et al, 2007
    f2d[which(is.na(f2d))]=0
    #normalize
    f2d=f2d/(sum(f2d*dx^2,na.rm=T))
    #output
    ffp=list()
    ffp$x=x
    ffp$y=y
    ffp$f2d=f2d
    tryCatch({
        #get contours
        fcont=get_contours_from_f2d(x,y,f2d,contours=contours)
        ffp$xcontour=fcont$xcont
        ffp$ycontour=fcont$ycont
        ffp$contour_levels=contours
    }, error = function(w) {
        message("An error occurred when calculating the contours.")
    })
    ffp$crosswind_integrated=crosswind_integrated
    ffp$xmax=x[which(crosswind_integrated==max(crosswind_integrated,na.rm=TRUE))]
    tryCatch({
        if (plot==TRUE) plot_flux_footprint(ffp)
    }, error = function(w) {
        message("An error occurred when plotting the flux footprint.")
    })
    return(ffp)
}


#' Get contours from 2D flux footprint matrix
#'
#'@description Calculates contours for given flux footprint
#'@param x x-coordinate (vector)
#'@param y y-coordinate (vector)
#'@param fmat 2D flux footprint (matrix/array with the dimensions matching nx x ny) 
#'@param contours which contours (fractions of the total footprint)? default \code{contours=seq(0.9,0.1,-0.1)}. The contour level of fraction p is the footprint value for which the cumulative sum of the sorted footprint (times cell area) is closest to p
#' 
#'@return list with \code{xcont}, \code{ycont} (lists with the x- and y-coordinates of the contours, one vector per level, several pieces separated by NA) and \code{contour_levels}
#'@export
#' 
get_contours_from_f2d=function(x,y,fmat,contours=seq(0.9,0.1,-0.1)) {
    #footprint contours
    nc=length(contours)
    fsort=rev(sort(c(fmat)))
    fsort=fsort[!is.na(fsort)]
    dx=median(diff(x))
    dy=median(diff(y))
    fint=cumsum(fsort)*dx*dy
    xcont=list()
    ycont=list()
    for (i in 1:nc) {
        fdiff=abs(fint-contours[i])
        ind=which.min(fdiff)
        fr=fsort[ind]
        cont=contourLines(x,y,fmat,levels=fr)
        #all pieces of the contour, separated by NA (was: only the first piece)
        xcont[[i]]=head(unlist(lapply(cont,function(p) c(p$x,NA))),-1)
        ycont[[i]]=head(unlist(lapply(cont,function(p) c(p$y,NA))),-1)
    }
    return(list("xcont"=xcont,"ycont"=ycont,"contour_levels"=contours))
}


#' Get flux footprint area from f2d
#'
#'@description Calculates flux footprint area
#'@param fmat 2D flux footprint (matrix/array from one of the \code{calc_flux_footprint()} functions) 
#'@param alpha threshold for area calculation, default \code{alpha=0.8} for taking the 80 percent contour line as boundary for flux footprint area
#'@param dx x-resolution [m] (grid spacing of \code{fmat}; the Kljun2015 grid is not 1 m, use e.g. \code{median(diff(ffp$x))})
#'@param dy y-resolution [m]
#' 
#'@return flux footprint area [m^2] (NA if \code{alpha} is not reached); NA values of \code{fmat} are treated as 0
#'@export
#'
get_ffp_area=function(fmat,alpha=0.8,dx=1,dy=1) {
    gridcell_area=dx*dy
    vals=as.vector(fmat)
    vals[is.na(vals)]=0 #NA carries no flux
    order_idx=order(vals,decreasing=T)
    vals_sorted=vals[order_idx]
    f_norm=vals_sorted/sum(vals_sorted*gridcell_area)
    cum_contrib=cumsum(f_norm*gridcell_area)
    k=which(cum_contrib>=alpha)[1]
    return(k*gridcell_area)
}


#' Plot flux footprint
#'
#'@description Plots Flux-Footprint Parametrization (FFP)
#'@param ffp an object returned from \code{calc_flux_footprint_[method]}
#'@param levels currently not used (kept for compatibility)
#'@param mode can be either \code{mode="distance"} for plotting footprint relative to station location in cartesian coordinates or \code{mode="lonlat"} for plotting in (lon,lat)-coordinates
#'@param version plot 2d or 1d flux footprint? default \code{version="2d"}
#'@param xlim range of x-axis in plot (default for the 2d distance plot: c(-200,200))
#'@param ylim range of y-axis in plot (default for the 2d distance plot: c(-200,200))
#'@param ... parameters passed to \code{plot} (1d version only)
#'
#'@return no return
#'@importFrom grDevices colorRampPalette contourLines rgb
#'@importFrom graphics .filled.contour abline arrows axis
#'@importFrom stats approx ccf cor cov lm median quantile sd
#'@importFrom fields image.plot
#'@export
#'
#'@examples
#'ffp=calc_flux_footprint_Kljun2015(zm=5,ws_mean=5,blh=700,L=-1.3,v_sd=1.2,ustar=0.35)
#'plot_flux_footprint(ffp)
#' 
plot_flux_footprint = function(ffp,levels=c(0,10^seq(-6,-3,0.1)),mode="distance",version="2d",xlim=NULL,ylim=NULL,...) {
    #filled contour plot with contour lines
    #lab=colorRampPalette(c("white","blue3","yellow","orange","red3"), space = "Lab")
    #nlev=length(levels)
    #plot(NA,xlim=xlim,ylim=ylim,main="2D Flux Footprint",xlab="x [m]",ylab="y [m]")
    #.filled.contour(ffp$x2d[1,],ffp$y2d[,1],ffp$f2d,levels=levels,col=lab(nlev))
    if (version == "2d" | version == "2D" | version == 2) { #2d flux footprint
    if (mode=="distance") {
        if (is.null(xlim)) xlim=c(-200,200)
        if (is.null(ylim)) ylim=c(-200,200)
        #plot crosswind-integrated footprint
        #tryCatch({
        #    plot(ffp$x,ffp$fy_mean,type="l",xlim=xlim,lwd=2,xlab="x [m]",ylab="crosswind-integrated footprint",main="Crosswind-Integrated Flux Footprint")
        #    abline(v=ffp$xmax,col=2,lwd=2,lty=2)
        #    legend("topright",legend="footprint peak location",col=2,lwd=2,lty=2)
        #})
        #fields::image.plot(ffp$x2d,ffp$y2d,ffp$f2d*100,xlim=xlim,ylim=ylim,xlab="x [m]",ylab="y [m]",main="Flux Footprint")
        collab=colorRampPalette(c("white","cornflowerblue","blue3","red3"), space = "Lab")
        fields::image.plot(ffp$x,ffp$y,ffp$f2d*100,xlim=xlim,ylim=ylim,xlab="x [m]",ylab="y [m]",main="Flux Footprint",col=collab(64))
        points(0,0,pch=20)
        tryCatch({
            for (i in 1:length(ffp$xcontour)) {
                lines(ffp$xcontour[[i]],ffp$ycontour[[i]],type="l",lwd=1)
            }
        })
    } else if (mode=="lonlat") {
        if (is.null(ffp$x_earth)) {
            message("The flux footprint has so far been calculated only in cartesian coordinates --
            you need to use locate_flux_footprint to transform it to (lon,lat)-coordinates")
        } else {
            if (is.null(xlim)) xlim=range(ffp$x_earth)
            if (is.null(ylim)) ylim=range(ffp$y_earth)
            fields::image.plot(ffp$x_earth,ffp$y_earth,ffp$f2d*100,xlab="lon",ylab="lat",main="Flux Footprint",xlim=xlim,ylim=ylim)
            tryCatch({
                for (i in 1:length(ffp$xcontour)) {
                    lines(ffp$xcontour_earth[[i]],ffp$ycontour_earth[[i]],type="l",lwd=1)
                }
            })
        }
    }
    } else if (version=="1d" | version=="1D" | version==1) {
        plot(ffp$x,ffp$crosswind_integrated,type="l",lwd=1.5,xlim=xlim,ylim=ylim,main="1d flux footprint (crosswind-integrated)",xlab="x [m]",
            ylab="crosswind-integrated flux footprint",...)
        abline(v=ffp$xmax,col="red3")
    } else {
        warning("You have selected a plot version that is not available: It has to be either version='2d' or version='1d'.")
    }
    #3d perspective plot
    #nmid=as.integer(length(ffp$x2d[,1])/2)
    #xselect=(nmid-200):(nmid+200)
    #persp(ffp$x2d[1,xselect],ffp$y2d[xselect,1],ffp$f2d[xselect,xselect],main="2d flux footprint as 3d plot",xlab=xlab,ylab=ylab,zlab="footprint",theta = 30, phi = 30, expand = 0.5, col = "lightblue",ltheta = 120, shade = 0.2,nticks=5)
}



#' Transform flux footprint from (x,y)-coordinates to (lon,lat)-coordinates through given station location
#'
#'@description Transform flux footprint from (x,y)-coordinates to (lon,lat)-coordinates through given station location (geo-reference)
#'@param ffp ffp object returned by \code{calc_flux_footprint_[method]}
#'@param lon_station lon of station location [deg]
#'@param lat_station lat of station location [deg]
#'
#'@return ffp object which contains ffp also in lon-lat coordinates [deg] (with extension _earth: \code{x_earth}, \code{y_earth}, \code{xcontour_earth}, \code{ycontour_earth}). The x-/y-distances [m] (x=east, y=north) are converted on a sphere with radius \code{R_earth()}
#'@export
#'
#'@examples
#'lon1=7.527061462
#'lat1=60.59384155
#'ffp=calc_flux_footprint_Kljun2015(zm=20,ws_mean=2,blh=200,L=-1.5,v_sd=0.6,ustar=0.4,contours=0.8)
#'ffp=locate_flux_footprint(ffp,lon1,lat1)
#'
locate_flux_footprint = function(ffp,lon_station,lat_station) {
    x2lon=function(xmat,lon_s=lon_station,lat_s=lat_station) {
        return(lon_s + xmat/(R_earth()*cos(lat_s*pi/180))*180/pi)
    }
    y2lat=function(ymat,lat_s=lat_station) {
        return(lat_s + ymat/R_earth()*180/pi)
    }
    ffp$x_earth = x2lon(ffp$x)
    ffp$y_earth = y2lat(ffp$y)
    #ffp$x2d_earth = x2lon(ffp$x2d)
    #ffp$y2d_earth = y2lat(ffp$y2d)
    ffp$xcontour_earth = lapply(ffp$xcontour,x2lon)
    ffp$ycontour_earth = lapply(ffp$ycontour,y2lat)
    return(ffp)
}

#' Calculate Flux Footprint Climatology
#'
#'@description Calculates the climatology of the Flux-Footprint Parametrization (FFP), i.e. the average of the footprints of all records, according to Kljun et al., 2015 or Kormann and Meixner, 2001
#'@param zm measurement height [m]
#'@param ws_mean mean horizontal wind speed [m/s], timeseries (alternatively you can also use \code{z0}); scalars are recycled
#'@param wd_mean mean wind direction [deg] (meteorological convention, see \code{calc_flux_footprint_Kljun2015}), timeseries (used to rotate flux footprint, optional)
#'@param blh boundary-layer height [m]
#'@param L Obukhov length [m]
#'@param v_sd standard deviation of crosswind [m/s]
#'@param ustar friction velocity [m/s]
#'@param z0 roughness length [m] (either \code{ws_mean} or \code{z0} have to be given)
#'@param contours which contour lines should be calculated? default: \code{contours=seq(0.9,0.1,-0.1)}
#'@param nres number of grid cells (scalar, even) of the common grid (default: \code{nres=1000}); the grid ranges from \code{-nres/2*dx} to \code{nres/2*dx}
#'@param dx horizontal resolution [m] (dx = dy) of the common grid (default: \code{dx=1})
#'@param method method used to calculate FFP: can be either \code{method="Kljun2015"} (default) or \code{method="KM2001"}
#'@param plot logical, should the flux footprint be plotted? default \code{plot=TRUE}
#'@param ... parameters passed to \code{plot_flux_footprint}
#'
#'@return list containing the flux footprint climatology: \code{x}, \code{y} [m], \code{f2d} [1/m^2] (mean of the normalized record footprints, \code{f2d[i,j]} belongs to \code{(x[i],y[j])}), \code{xcontour}, \code{ycontour}, \code{contour_levels}
#'@export
#'
#'@examples
#'nit=2
#'ffp=calc_flux_footprint_climatology(zm=20,ws_mean=rep(2,nit),blh=rep(200,nit),L=rep(-1.5,nit),
#'          v_sd=rep(0.6,nit),ustar=rep(0.4,nit),contours=0.8,wd_mean=c(50,240),plot=FALSE)
#'
calc_flux_footprint_climatology = function(zm,ws_mean=NA,wd_mean=NA,L,v_sd,ustar,z0=NA,blh=NA,contours=seq(0.9,0.1,-0.1),nres=1000,method="Kljun2015",dx=1,plot=TRUE,...) {
    if (nres%%2 != 0) {
        nres=nres+1
        warning("`nres` has been changed to `nres + 1` as an even grid cell number is required. FFP calculation continues.")
    }
    n=length(ustar) #number of records (ws_mean may be NA when z0 is used)
    ffp_clim=array(0,dim=c(nres+1,nres+1))
    ncount=0
    #recycle scalar inputs to all records
    ws_mean=rep_len(ws_mean,n)
    wd_mean=rep_len(wd_mean,n)
    L=rep_len(L,n)
    v_sd=rep_len(v_sd,n)
    z0=rep_len(z0,n)
    blh=rep_len(blh,n)
    #for Kljun2015: define common grid first, as grid is adapted to wind speed, stability etc.
    xcommon=seq(-nres/2*dx,nres/2*dx,dx) #symmetric for x and y
    for (i in 1:n) {
        #cat("progress: ",round(i/n*100))
        ws_tmp=ws_mean[i]
        wd_tmp=wd_mean[i]
        L_tmp=L[i]
        v_sd_tmp=v_sd[i]
        ustar_tmp=ustar[i]
        z0_tmp=z0[i]
        blh_tmp=blh[i]
        tryCatch({
            if (method=="Kljun2015") {
                ffp_tmp=calc_flux_footprint_Kljun2015(zm=zm,ws_mean=ws_tmp,wd_mean=wd_tmp,blh=blh_tmp,L=L_tmp,v_sd=v_sd_tmp,ustar=ustar_tmp,z0=z0_tmp,nres=nres,plot=FALSE)
                f2d_tmp=ffp_tmp$f2d
                f2d_tmp[which(is.na(f2d_tmp),arr.ind=TRUE)]=0
                f2d_tmp=fields::interp.surface.grid(list(x=ffp_tmp$x,y=ffp_tmp$y,z=f2d_tmp),list(x=xcommon,y=xcommon))$z #interpolate to common grid
                f2d_tmp[which(is.na(f2d_tmp),arr.ind=TRUE)]=0
            } else if (method=="KM2001") {
                ffp_tmp=calc_flux_footprint_KM2001(zm=zm,ws_mean=ws_tmp,wd_mean=wd_tmp,L=L_tmp,v_sd=v_sd_tmp,ustar=ustar_tmp,z0=z0_tmp,nres=nres,dx=dx,plot=FALSE)
                f2d_tmp=ffp_tmp$f2d
                f2d_tmp[which(is.na(f2d_tmp),arr.ind=TRUE)]=0
            } else {
                stop("The requested flux footprint calculation method is not implemented: method has to be either Kljun2015 or KM2001.")
            }
            f2d_tmp=f2d_tmp/(sum(f2d_tmp,na.rm=TRUE)*dx^2)
            if (!all(is.finite(f2d_tmp))) stop("footprint of the record is not finite")
            ffp_clim=ffp_clim+f2d_tmp
            ncount=ncount+1
        },
        error = function(e) {
            message(sprintf("An error occurred in the flux footprint climatology calculation for record %d: %s",i,conditionMessage(e)))
        })
    }
    if (ncount==0) warning("The flux footprint could not be calculated for any record.")
    x=xcommon
    y=x
    fmat=ffp_clim/ncount
    #output
    ffp=list()
    #ffp$xmax=xmax
    ffp$x=x
    ffp$y=y
    ffp$f2d=fmat
    tryCatch({
        #get contours
        fcont=get_contours_from_f2d(x,y,fmat,contours=contours)
        xcont=fcont$xcont
        ycont=fcont$ycont
        ffp$xcontour=xcont
        ffp$ycontour=ycont
        ffp$contour_levels=contours
    }, error = function(w) {
        message("An error occurred when calculating the contours.")
    })
    tryCatch({
        if (plot==TRUE) plot_flux_footprint(ffp,...)
    }, error = function(w) {
        message("An error occurred when plotting the flux footprint.")
    })
    return(ffp)
}
