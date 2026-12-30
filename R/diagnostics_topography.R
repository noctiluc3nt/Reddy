
#' Calculates surface roughness length z0 from friction velocity using the simple estimate from Charnock, 1955
#'
#'@description Calculates surface roughness z0 from friction velocity using the simple estimate from Charnock, 1955: z0 = alpha*ustar^2/g with alpha=0.016 and g=9.8062 m/s^2 (see \code{g()})
#'@param ustar friction velocity [m/s]
#'
#'@return surface roughness length [m]
#'@export
#'
#'@examples
#'ustar2z0(0.2)
#'
ustar2z0 = function(ustar) {
	return(alpha()*ustar^2/g())
}


#' Calculates the slope-based direction-dependent terrain parameter Sx that indicates the degree of shelter or exposure of a point of interest from a given digital elevation model, according to Winstral and Marks, 2002
#'
#'@description Calculates the slope-based direction-dependent terrain parameter Sx from a digital elevation model
#'@param xi x-coordinate of point of interest
#'@param yi y-coordinate of point of interest
#'@param elevi elevation of point of interest
#'@param x x-coordinates (2-dimensional field)
#'@param y y-coordinates (2-dimensional field)
#'@param elev elevations (2-dimensional field)
#'@param wd wind direction [deg] (meteorological convention: direction the wind is coming from, clockwise from north)
#'@param dmax maximum fetch distance considered (same unit as x, y in cartesian mode, [m] in lonlat mode)
#'@param mode either \code{mode="cartesian"} (default) or \code{mode="lonlat"} depending on whether (x, y) are in cartesian coordinates or representing longitude, latitude 
#'@param dwd half-width of the upwind sector [deg] around \code{wd} in which grid points are considered, default \code{dwd=15}
#'
#'@return Sx (with Sx>0 indicating shelter and Sx<0 exposure; NA if no grid point lies in the upwind sector)
#'@export
#'
#'
calc_Sx = function(xi,yi,elevi,x,y,elev,wd,dmax=1000,mode="cartesian",dwd=15) {
	if (mode=="cartesian") {
        angles=(atan2(x-xi,y-yi)*180/pi)%%360 #compass bearing from the point of interest to the grid points (north = 0, clockwise)
        dists=sqrt((x-xi)^2+(y-yi)^2)
    } else if (mode=="lonlat") {
        dists=calc_distance(x,y,xi,yi)
        dlon=(x-xi)*pi/180
        lat1=yi*pi/180
        lat2=y*pi/180
        angles=(atan2(sin(dlon)*cos(lat2),cos(lat1)*sin(lat2)-sin(lat1)*cos(lat2)*cos(dlon))*180/pi)%%360 #initial great-circle bearing
    } else {
        stop("The mode has to be either cartesian or lonlat.")
    }
    #upwind sector around wd (angular difference wrapped to [-180,180]), excluding the point itself
    cond=(dists<dmax & dists>0 & abs(((angles-wd+180)%%360)-180)<=dwd)
    vals=atan2(elev[cond]-elevi,dists[cond])
    if (all(is.na(vals))) return(NA_real_)
    Sx=max(vals,na.rm=TRUE)
    return(Sx)
}


#' Calculates the topographic position index TPI
#'
#'@description Calculates the topographic position index TPI (direction-independent)
#'@param xi x-coordinate of point of interest
#'@param yi y-coordinate of point of interest
#'@param elevi elevation of point of interest
#'@param x x-coordinates (2-dimensional field)
#'@param y y-coordinates (2-dimensional field)
#'@param elev elevations (2-dimensional field)
#'@param dmax maximum fetch distance considered (same unit as x, y in cartesian mode, [m] in lonlat mode)
#'@param mode either \code{mode="cartesian"} (default) or \code{mode="lonlat"} depending on whether (x, y) are in cartesian coordinates or representing longitude, latitude 
#'
#'@return TPI (with TPI>0 indicating exposure and TPI<0 shelter, i.e. elevation lower than average)
#'@export
#'
#'
calc_TPI = function(xi,yi,elevi,x,y,elev,dmax=1000,mode="cartesian") {
	if (mode=="cartesian") {
        dists=sqrt((x-xi)^2+(y-yi)^2)
    } else if (mode=="lonlat") {
        dists=calc_distance(x,y,xi,yi)
    } else {
        stop("The mode has to be either cartesian or lonlat.")
    }
    cond=(dists<dmax)
    TPI=elevi-mean(elev[cond],na.rm=T)
    return(TPI)
}


#' Calculates the 'deviation from mean elevation' (DEV)
#'
#'@description Calculates the 'deviation from mean elevation' (DEV) (direction-independent) as TPI/SD (normalized)
#'@param xi x-coordinate of point of interest
#'@param yi y-coordinate of point of interest
#'@param elevi elevation of point of interest
#'@param x x-coordinates (2-dimensional field)
#'@param y y-coordinates (2-dimensional field)
#'@param elev elevations (2-dimensional field)
#'@param dmax maximum fetch distance considered (same unit as x, y in cartesian mode, [m] in lonlat mode)
#'@param mode either \code{mode="cartesian"} (default) or \code{mode="lonlat"} depending on whether (x, y) are in cartesian coordinates or representing longitude, latitude 
#'
#'@return DEV (with DEV>0 indicating exposure and DEV<0 shelter, i.e. elevation lower than average)
#'@export
#'
#'
calc_DEV = function(xi,yi,elevi,x,y,elev,dmax=1000,mode="cartesian") {
    TPI=calc_TPI(xi,yi,elevi,x,y,elev,dmax=dmax,mode=mode)
    if (mode=="cartesian") {
        dists=sqrt((x-xi)^2+(y-yi)^2)
    } else if (mode=="lonlat") {
        dists=calc_distance(x,y,xi,yi)
    } else {
        stop("The mode has to be either cartesian or lonlat.")
    }
    cond=(dists<dmax)
    SD=sd(elev[cond],na.rm=T)
    DEV=TPI/SD
    return(DEV)
}
