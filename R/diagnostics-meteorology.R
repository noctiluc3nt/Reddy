#' Saturation vapor pressure over water
#'
#'@description Calculates the saturation vapor pressure over water for given temperature (Magnus-type formula, Alduchov and Eskridge, 1996)
#'@param temp temperature [K]
#'@return E_s, saturation vapor pressure over water [Pa]
#'@export
#'
#'@examples
#'calc_satvaporpressure(273)
#'
calc_satvaporpressure = function(temp) {
    a=0.61094
    b=17.625
    c=243.04
    temp=temp-273.15 #K to deg C
    return(a*exp(b*temp/(temp+c))*1000)
}

#' Vapor pressure deficit (VPD)
#'
#'@description Calculates vapor pressure deficit (VPD) from temperature and relative humidity using the saturation vapor pressure formula from Hyland and Wexler, 1983 (valid for 273.15 K to 473.15 K)
#'@param temp temperature [K]
#'@param rh relative humidity [percent]
#'@return VPD, vapor pressure deficit [Pa]
#'@export
#'
#'@examples
#'calc_vpd(273,70)
#'
calc_vpd = function(temp,rh) {
    #calculate saturation pressure here using the formula from Hyland and Wexler, 1983 (over liquid water)
    a=-5.8002206*10^3
    b=1.3914993
    c=-4.8640239*10^-2
    d=4.1764768*10^-5
    e=-1.4452093*10^-8
    f=6.5459673
    es=exp(a/temp+b+c*temp+d*temp^2+e*temp^3+f*log(temp))
    return(es*(1-rh/100))
}

#' Potential temperature
#'
#'@description Calculates potential temperature for given temperature and pressure
#'@param temp temperature [K]
#'@param pres pressure [Pa]
#'@return potential temperature [K]
#'@export
#'
#'@examples
#'calc_theta(273,70000)
#'
calc_theta = function(temp,pres) {
    return(temp*(100000/pres)^(Rd()/cp()))
}

#' Virtual temperature
#'
#'@description Calculates virtual temperature for given temperature and specific humidity (mixing ratio)
#'@param temp temperature [K]
#'@param q specific humidity [kg/kg]
#'@return virtual temperature [K]
#'@export
#'
#'@examples
#'calc_Tv(273,0) #no difference
#'calc_Tv(273,0.1)
#'
calc_Tv = function(temp,q) {
    return(temp*(1+(Rv()/Rd()-1)*q))
}

#' Converts pressure to height (using barometric formula)
#'
#'@description Calculates height from pressure
#'@param pres pressure [Pa]
#'@param pres0 reference pressure, scalar [Pa], default \code{pres0=101325}
#'@param temp0 reference temperature, scalar [K], default \code{temp0=288.15}
#'@return height [m]
#'@export
#'
#'@examples
#'pres2height(60000) #using default surface values
#'pres2height(60000,95000,265) #adapted surface values
#'
pres2height = function(pres,pres0=101325,temp0=288.15) {
    return(temp0/0.0065*(1-(pres/pres0)^(1/5.255)))
}

#' Converts relative humidity to specific humidity
#'
#'@description Calculates specific humidity from relative humidity, temperature and pressure
#'@param rh relative humidity [percent]
#'@param temp temperature [K]
#'@param pres pressure [Pa]
#'@return specific humidity [kg/kg]
#'@export
#'
#'@examples
#'rh2q(70,273,101300)
#'
rh2q = function(rh,temp,pres) {
    es=calc_satvaporpressure(temp) #saturation vapor pressure [Pa]
    e=rh*es/100 #vapor pressure [Pa]
    w=e*Rd()/(Rv()*(pres-e))
    return(w/(w+1))
}

#' Converts relative humidity to absolute humidity
#'
#'@description Calculates absolute humidity from relative humidity and temperature
#'@param rh relative humidity [percent]
#'@param temp temperature [K]
#'@return absolute humidity [kg/m^3]
#'@export
#'
#'@examples
#'rh2ah(70,273)
#'
rh2ah = function(rh,temp) {
    es=calc_satvaporpressure(temp)/100 #saturation vapor pressure [hPa, here]
    return(es*rh*2.1674/temp/1000)
}

#' Converts absolute humidity to relative humidity
#'
#'@description Calculates relative humidity from absolute humidity and temperature
#'@param ah absolute humidity [kg/m^3]
#'@param temp temperature [K]
#'@return relative humidity [percent]
#'@export
#'
#'@examples
#'ah2rh(0.005,273)
#'
ah2rh = function(ah,temp) {
    es=calc_satvaporpressure(temp)/100 #saturation vapor pressure [hPa, here]
    return(ah/(2.1674*es)*temp*1000)
}

#' Clear Sky Index (CSI)
#'
#'@description Calculates clear sky index
#'@param temp temperature [K]
#'@param lw_in longwave incoming radiation [W/m^2]
#'@param rh relative humidity [percent]
#'@param e vapor pressure [Pa] (either rh or e have to be given)
#'@return CSI, clear sky index
#'@export
#'
#'@examples
#'calc_csi(273,230,70) #with relative humidity
#'
calc_csi = function(temp,lw_in,rh=NULL,e=NULL) {
    if (is.null(rh) & is.null(e)) {
        stop("Either relative humidity rh or vapor pressure e have to be given.")
    }
    if (!is.null(rh)) { #calculate vapor pressure
        es = calc_satvaporpressure(temp)
        e = rh * es/100
    }
    epsilon_A = lw_in/(sigma()*temp^4) #actual atmospheric emissivity
    epsilon = 0.23 + 0.47*(e/temp)^(1/8) #(theoretical) clear sky emissivity, Marty and Philipona, 2000 (e in Pa, temp in K)
    return(epsilon_A/epsilon)
}


### wind basics ###
#' Wind Direction
#'
#'@description Calculates (horizontal) wind direction
#'@param u u-wind [m/s]
#'@param v v-wind [m/s]
#'
#'@return wind direction [deg]
#'@export
#'
#'@examples
#'calc_windDirection(3,3)
#'
calc_windDirection = function(u,v) {
	return((180+180/pi*atan2(u,v))%%360) #from ERA5 doc: https://confluence.ecmwf.int/pages/viewpage.action?pageId=133262398
}

#' Wind Speed
#'
#'@description Calculates wind speed (2D or 3D)
#'@param u u-wind [m/s]
#'@param v v-wind [m/s]
#'@param w w-wind [m/s] (optional), default \code{w=NULL} for horizontal wind speed
#'
#'@return wind speed [m/s]
#'@export
#'
#'@examples
#'calc_windspeed(3,3,0.1)
#'
calc_windspeed = function(u,v,w=NULL) {
    if (is.null(w)) {
        return(sqrt(u^2+v^2))
    } else {
        return(sqrt(u^2+v^2+w^2))
    }
}

#' Gust Factor
#'
#'@description Calculates gust factor G := ws_max/ws_mean
#'@param ws_max wind speed [m/s]
#'@param ws_mean wind speed maximum [m/s]
#'
#'@return gust factor [-]
#'@export
#'
#'@examples
#'calc_gustfactor(6,3)
#'
calc_gustfactor = function(ws_max,ws_mean) {
	return(ws_max/ws_mean)
}
