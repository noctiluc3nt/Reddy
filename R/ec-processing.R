#' Despiking
#'
#'@description Applies (up to) three despiking methods based on (1) pre-defined thresholds, (2) median absolute deviation (MAD) test and (3) skewness and kurtosis
#'@param ts timeseries that shall be despiked
#'@param thresholds vector with two elements representing lower and upper bounds for despiking (pre-defined thresholds), \code{NA} means that the respective bound is not used
#'@param mad_factor factor for the MAD test, default \code{mad_factor = 10}
#'@param threshold_skewness threshold for skewness test, default \code{threshold_skewness = 2}
#'@param threshold_kurtosis threshold for kurtosis test, default \code{threshold_kurtosis = 8}
#'@param remove_block logical, should the entire time series be set to \code{NA} if the skewness/kurtosis test fails? default \code{TRUE}; if \code{FALSE} the data are kept and only a message is given (the point-wise tests (1) and (2) are applied anyway)
#'
#'@return despiked timeseries
#'@export
#'
#'@importFrom pracma detrend
#'
#'@examples
#'set.seed(5)
#'ts1=rnorm(100)
#'despiking(ts1,thresholds=c(-1,1))
#'
#'ts2=rexp(1000)
#'despiking(ts2)
#'
despiking = function(ts,thresholds=c(NA,NA),mad_factor=10,threshold_skewness=2,threshold_kurtosis=8,remove_block=TRUE) {
	#despiking based on predefined limits
    if (sum(is.na(thresholds))==0) {
        pass = (ts>thresholds[1] & ts<thresholds[2])
	    ts[!pass] = NA
    } else if (is.na(thresholds[1])) {
        pass = (ts<thresholds[2])
	    ts[!pass] = NA
    } else if (is.na(thresholds[2])) {
        pass = (ts>thresholds[1])
	    ts[!pass] = NA
    }
    #despiking based on median absolute deviation test
    med=median(ts,na.rm=TRUE)
    mad=median(abs(ts-med),na.rm=TRUE)
    pass=(abs(ts-med) <= mad_factor*mad) #pass criterion
    ts[!pass] = NA
    #despiking based on skewness and kurtosis for entire block
    tryCatch({
        seriesLDT=as.numeric(ts)
        ok=!is.na(ts)
        if (sum(ok)>=3) seriesLDT[ok]=residuals(lm(ts[ok]~which(ok))) #NA-safe linear detrending (pracma::detrend does not handle NA) to eliminate trends (departures from stationarity) -> would influence higher moments
        skewness=mean(seriesLDT^3,na.rm=T)/sd(seriesLDT,na.rm=T)^3
        kurtosis=mean(seriesLDT^4,na.rm=T)/sd(seriesLDT,na.rm=T)^4
        pass=(abs(skewness)<threshold_skewness & kurtosis<threshold_kurtosis)
        if (is.null(pass) || is.na(pass)) pass=FALSE
        if (pass==FALSE) {
            if (remove_block) ts = ts*NA else message("The skewness/kurtosis test failed, the data are kept (remove_block=FALSE).")
        }
    }, warning=function(e){
        message("Not all despiking methods could be applied.")
    })
    return(ts)
}


#' Count spikes
#'
#'@description Counts spikes in timeseries
#'
#'@param ts time series
#'@param thresholds vector with lower and upper threshold, e.g. c(0,10), \code{NA} means that the respective bound is not used
#'
#'@return number of spikes in timeseries (i.e. values lower than lower threshold and higher than upper threshold)
#'@export
#'
count_spikes = function(ts,thresholds=c(NA,NA)) {  
    below=if (is.na(thresholds[1])) FALSE else ts<thresholds[1]
    above=if (is.na(thresholds[2])) FALSE else ts>thresholds[2]
    return(sum(below | above,na.rm=TRUE))
}


#' Amplitude resolution
#'
#'@description Gives amplitude resolution of time series (i.e. number of different non-missing values in time series)
#'
#'@param ts time series
#'
#'@return number of different non-missing values in time series (\code{NA} values are not counted)
#'@export
#'
get_amplitude_resolution = function(ts) {  
    return(length(unique(ts[!is.na(ts)])))
}

#' Linear detrending that keeps the mean
#'
#'@description Removes a linear trend (NA-safe) but keeps the mean of the series, i.e. only the fluctuations are detrended (\code{pracma::detrend} would also remove the mean and does not work with NA).
#'@param x time series
#'@return detrended time series with unchanged mean
#'
detrend_keep_mean = function(x) {
    idx=seq_along(x)
    ok=!is.na(x)
    if (sum(ok)<3) return(x)
    fit=lm(x[ok]~idx[ok])
    return(x-(fit$coefficients[1]+fit$coefficients[2]*idx)+mean(fit$fitted.values))
}


#' Double rotation
#'
#'@description Double rotation (i.e., sonic coordinate system will be aligned with streamlines)
#'@param u u-wind (levelled sonic)
#'@param v v-wind (levelled sonic)
#'@param w w-wind (levelled sonic)
#'
#'@return list containing the wind in a natural coordinate system (streamwise, crosswise, vertical) and the two rotation angles theta and phi
#'@export
#'
#'@examples
#'wind_rotated=rotate_double(4,3,1) #double rotation can be applied instantaneously
#'
rotate_double = function(u,v,w) {
    #horizontal
    theta=atan2(mean(v,na.rm=T),mean(u,na.rm=T))
    u1=u*cos(theta) + v*sin(theta)
    v1=-u*sin(theta) + v*cos(theta)
    w1=w
    #vertical
    phi=atan2(mean(w1,na.rm=T),mean(u1,na.rm=T))
    u2=u1*cos(phi) + w1*sin(phi)
    v2=v1
    w2=-u1*sin(phi)+w1*cos(phi)
    return(list("u"=u2,"v"=smaller_than_machine_epsilon(v2),"w"=smaller_than_machine_epsilon(w2),
        "theta"=(theta*180/pi+360)%%360,"phi"=(phi*180/pi+360)%%360))
}


#' Planar fit rotation
#'
#'@description Planar fit rotation (i.e., sonic coordinate system will be aligned with the mean streamlines resulting in vanishing of w_mean) 
#'@param u u-wind (levelled sonic)
#'@param v v-wind (levelled sonic)
#'@param w w-wind (levelled sonic)
#'@param bias a three-dimensional correction vector containing the offsets of u-, v-, w-wind
#'
#'@return list containing u, v, w after planar fit rotation as well as the rotation angles alpha, beta and gamma and the fitted offset c3
#'@export
#'
#'@examples
#'u=rnorm(1000)
#'v=rnorm(1000)
#'w=rnorm(1000)
#'wind_rotated=rotate_planar(u,v,w) #for planar fit a timeseries is required
#'
rotate_planar = function(u,v,w,bias=c(0,0,0)) {
    if (length(u) != length(v) || length(u) != length(w)) {
        stop("u, v, w have to be of same length.")
    }
    #linear regression
    fit=lm(w ~ u + v)
    c3=fit$coefficients[1]
    b1=fit$coefficients[2]
    b2=fit$coefficients[3]
    #angles
    alpha=atan(-b1)
    beta=atan(b2)
    sin_alpha=-b1/(sqrt(1+b1^2))
    cos_alpha=1/(sqrt(1+b1^2))
    sin_beta=b2/(sqrt(1+b2^2))
    cos_beta=1/(sqrt(1+b2^2))
    #rotation matrix P
    P=matrix(c(cos_alpha,sin_alpha*sin_beta,-sin_alpha*cos_beta,0,cos_beta,sin_beta,sin_alpha,-sin_beta*cos_alpha,cos_alpha*cos_beta),nrow=3,byrow=T)
    upf=P[1,1]*(u-bias[1]) + P[1,2]*(v-bias[2]) + P[1,3]*(w-bias[3])
    vpf=P[2,1]*(u-bias[1]) + P[2,2]*(v-bias[2]) + P[2,3]*(w-bias[3])
    wpf=P[3,1]*(u-bias[1]) + P[3,2]*(v-bias[2]) + P[3,3]*(w-bias[3])
    #gamma angle for rotation around z-axis
    gamma=atan2(mean(vpf,na.rm=T),mean(upf,na.rm=T))
    ur=upf*cos(gamma) + vpf*sin(gamma)
    vr=-upf*sin(gamma) + vpf*cos(gamma)
    return(list("u"=ur,"v"=vr,"w"=wpf,"alpha"=(alpha*180/pi+360)%%360,"beta"=(beta*180/pi+360)%%360,"gamma"=(gamma*180/pi+360)%%360,"c3"=c3))
}


#' Stationarity Flag
#'
#'@description Stationarity Flag according to Foken and Wichura, 1996 based on the assumption that the covariance of two variables (\code{var1} and \code{var2}, one usually representing vertical velocity) calculated for blocks (of length \code{nsub}) does not differ too much from the total covariance
#'@param var1 variable 1 
#'@param var2 variable 2 (same length as \code{var1}, usually either \code{var1} or \code{var2} represents vertical velocity)
#'@param nsub number of elements used for subsampling (\code{nsub < length(var1)}) 
#'@param thresholds_stationarity vector containing 2 elements to distinguish between flag=0 and flag=1, as well as flag=1 and flag=2, default: \code{c(0.3,1)}
#'
#'@return stationarity flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'set.seed(5)
#'ts1=rnorm(30)
#'ts2=rnorm(30)
#'flag_stationarity(ts1,ts2,nsub=6)
#'
flag_stationarity = function(var1,var2,nsub=3000,thresholds_stationarity=c(0.3,1)) {
    if (length(var1) != length(var2)) {
        stop("var1 and var2 have to be of equal length.")
    }
    if (length(thresholds_stationarity)!=2) {
        stop("thresholds_stationarity has to be a vector of length 2.")
    }
    nint=length(var1)%/%nsub
    if (nint<=1) {
        stop("nsub is chosen too large.")
    }
    rnfs=array(NA,dim=nint)
    cov_complete=cov(var1,var2,use="pairwise.complete.obs")
    if (cov_complete==0 || is.na(cov_complete)) {
        warning("The total covariance is NA or 0, flag set to 2.")
        return(2)
    }
    for (i in 1:nint) {
        isub=((i-1)*nsub+1):(i*nsub)
        cov_sub=cov(var1[isub],var2[isub],use="pairwise.complete.obs")
        rnfs[i]=abs((cov_complete-cov_sub)/cov_complete)
    }
    rnf=mean(rnfs,na.rm=T)
    flag=ifelse(rnf<thresholds_stationarity[1],0,ifelse(rnf<thresholds_stationarity[2],1,2))
    return(flag)
}


#' Vertical Velocity Flag
#'
#'@description Vertical velocity flag according to Mauder et al., 2013: After rotation the vertical velocity should vanish, this flag flags high remaining vertical velocities.
#'@param w vertical velocity
#'@param thresholds_w vector containing 2 elements to distinguish between flag=0 and flag=1, as well as flag=1 and flag=2, default: \code{c(0.1,0.15)}
#'
#'@return vertical velocity flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'flag_w(0.01)
#'
flag_w = function(w,thresholds_w=c(0.1,0.15)) {
    if (length(thresholds_w)!=2) {
        stop("thresholds_w has to be a vector of length 2.")
    }
    w=abs(w)
    flag=ifelse(w<thresholds_w[1],0,ifelse(w<thresholds_w[2],1,2))
    return(flag)
}

#' Flow Distortion Flag and Wind Constancy Ratio
#'
#'@description Flow Distortion Flag according to Mauder et al., 2013: Wind coming from (pre-defined) directions blocked by the measurement device is flagged with 2 (for wind speeds greater than 0.1 assuming that during calm wind the wind direction is not well-defined). The wind constancy ratio is calculated to quantify the variability of horizontal wind direction according to Mahrt, 1999.
#'@param u u-wind (levelled sonic)
#'@param v v-wind (levelled sonic)
#'@param dir_blocked vector containing the lower and upper bound of the blocked wind sector in degrees (e.g., \code{dir_blocked = c(30,60)})
#'@param threshold_cr threshold for constancy ratio (default \code{threshold_cr = 0.9}, may be adapted to used data set)
#'
#'@return distortion flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'flag_distortion(1,1,dir_blocked=c(30,60))
#'flag_distortion(1,1,dir_blocked=c(180,360))
#'
flag_distortion = function(u,v,dir_blocked,threshold_cr=0.9) {
    if (length(u) != length(v)) {
        stop("u and v have to be of equal length.")
    }
    #horizontal wind speed
    ws=sqrt(mean(u,na.rm=TRUE)^2+mean(v,na.rm=TRUE)^2)
    #constancy ratio cr
    cr=ws/mean(sqrt(u^2+v^2),na.rm=TRUE)
    #flow distortion flag considering cr
    if (!is.na(ws) & !is.na(cr)) {
        if (ws>0.1 & cr>threshold_cr) {
            wd=calc_windDirection(mean(u,na.rm=TRUE),mean(v,na.rm=TRUE)) #direction of the mean wind (a median of directions fails around north)
            flag=ifelse(wd>=dir_blocked[1] & wd<=dir_blocked[2],2,0)
        } else {
            flag=0
        }
    } else {
        flag=2
    }   
    return(flag)
}

#' Integral Turbulence Characteristics Flag 
#'
#'@description Integral Turbulence Characteristics Flag: Tests the consistency with Monin-Obukhov similarity theory using the scaling functions from Panofsky and Dutton, 1984.
#'@param w_sd standard deviation of vertical velocity
#'@param ustar friction velocity
#'@param zeta stability parameter \code{zeta = z/L}
#'@param thresholds_most vector containing 2 elements to distinguish between flag=0 and flag=1, as well as flag=1 and flag=2, default: \code{c(0.3,0.8)}
#'
#'@return integral turbulence characteristics flags (0: in full agreement with the criterion ... 2: does not fulfill the criterion)
#'@export
#'
#'@examples
#'itc_flag=flag_most(0.2,0.4,-0.3)
#'
flag_most = function(w_sd,ustar,zeta,thresholds_most=c(0.3,0.8)) {
    if (is.na(ustar)) {
        warning("ustar is NA, flag is set to 2.")
        return(2)
    }
    if (length(thresholds_most)!=2) {
        stop("thresholds_most has to be a vector of length 2.")
    }
    parameterized=1.3*(1+3*abs(zeta))^(1/3) #w_sd/ustar parametrized according to scaling function based on zeta (increases with instability, cf. scale_phiw)
    itc=abs((w_sd/ustar-parameterized)/parameterized)
    flag=ifelse(itc<thresholds_most[1],0,ifelse(itc<thresholds_most[2],1,2))
    return(flag)
}

#' Ts2T
#'
#'@description Converts sonic temperature Ts to temperature T: \code{T = Ts/(1+0.51*q)}
#'
#'@param Ts sonic temperature [K] (similar as virtual temperature)
#'@param q specific humidity [kg/kg]
#'
#'@return temperature [K]
#'@export
#'
Ts2T = function(Ts,q) {  
    return(Ts/(1+0.51*q)) #same humidity factor as used in the SND correction (SNDcorrection)
}

#' SND and cross-wind correction of sensible heat flux
#'
#'@description SND and cross-wind correction of sensible heat flux: converts the buoyancy flux cov(w,Ts) (based on sonic temperature Ts) to sensible heat flux
#'@param Ts_mean sonic temperature [K] (averaged)
#'@param u_mean u-wind [m/s] (averaged)
#'@param v_mean v-wind [m/s] (averaged)
#'@param cov_uw cov(u,w) [m^2/s^2]
#'@param cov_vw cov(v,w) [m^2/s^2]
#'@param cov_wTs cov(w,Ts) [K*m/s] (buoyancy flux)
#'@param cov_qw cov(q,w) [kg/kg*m/s] (optional)
#'@param A constant used in cross-wind correction, default \code{A = 7/8} for CSAT3
#'@param B constant used in cross-wind correction, default \code{B = 7/8} for CSAT3
#'
#'@return SND correction of sensible heat flux
#'@export
#'
SNDcorrection = function(Ts_mean,u_mean,v_mean,cov_uw,cov_vw,cov_wTs,cov_qw=NULL,A=7/8,B=7/8) {
    if (!is.null(cov_qw)) { #considering q
        #second term: SND correction (Schotanus et al., 1983), third term: cross-wind correction
        return(cov_wTs - 0.51*Ts_mean*cov_qw + 2*Ts_mean/csound()^2*(A*u_mean*cov_uw + B*v_mean*cov_vw))
    }
    #without q: only cross-wind correction
    return(cov_wTs + 2*Ts_mean/csound()^2*(A*u_mean*cov_uw + B*v_mean*cov_vw))
}

#' WPL correction
#'
#'@description WPL correction (Webb et al., 1980): density correction for trace gas fluxes (i.e., converts volume- to mass-related quantity). The returned flux is a mass flux [kg/(m^2*s)], i.e. it must not be multiplied by the air density again (e.g., via \code{cov2cf} or \code{cov2lh}); the latent heat flux follows from multiplication with \code{Lv()}.
#'@param Ts_mean air temperature [K] (the actual temperature, e.g. from \code{Ts2T}, is preferable to the sonic temperature)
#'@param q_mean mass mixing ratio of water vapor rhow/rhod [kg/kg] (\code{sigma} in Webb et al., 1980; specific humidity is a close approximation)
#'@param cov_wTs covariance cov(w,T) [m/s*K] (preferably the SND-corrected sensible heat covariance)
#'@param rhow_mean measured water vapor density [kg/m^3]
#'@param cov_wrhow covariance cov (w,rhow) [m/s*kg/m^3]
#'@param rhoc_mean measured trace gas density [kg/m^3] (only if WPL-correction should be applied to another flux, e.g. CO2 flux, default \code{NULL})
#'@param cov_wrhoc covariance cov (w,rhoc) [m/s*kg/m^3] (only if WPL-correction should be applied to another flux, e.g. CO2 flux, default \code{NULL})
#'@param rhod_mean dry air density [kg/m^3] (only used for the trace gas flux), default \code{NULL} for using \code{rhoAir()-rhow_mean}
#'
#'@return WPL correction of respective flux [kg/(m^2*s)]
#'@export
#'
WPLcorrection = function(Ts_mean,q_mean,cov_wTs,rhow_mean,cov_wrhow,rhoc_mean=NULL,cov_wrhoc=NULL,rhod_mean=NULL) {
    mu=Runiversal()/Rd()/M_H2O() #molar mass ratio dry air / water vapor (= 1.607, "1.61" in Webb et al., 1980)
    if (is.null(rhoc_mean)) { #water vapor flux
        return((1+mu*q_mean)*(cov_wrhow+rhow_mean/Ts_mean*cov_wTs)) #with mu = M_d/M_w
    } else { #other trace gas flux
        if (is.null(rhod_mean)) rhod_mean=rhoAir()-rhow_mean
        r_mean=rhow_mean/rhod_mean #mixing ratio of water vapor
        return(cov_wrhoc+mu*rhoc_mean/rhod_mean*cov_wrhow+(1+mu*r_mean)*rhoc_mean/Ts_mean*cov_wTs)
    }
}


#' Unit conversion of "parts-per" (molar mixing ratio) to density (for closed-path gas analyzer)
#'
#'@description Unit conversion of "parts-per" to density (for closed-path gas analyzer)
#'@param ppt measurement in parts per thousand [ppt]
#'@param T_mean temperature [K]
#'@param pres pressure [Pa]
#'@param e water vapor pressure [Pa]
#'@param gas which gas? can be either \code{H2O}, \code{CO2}, \code{CH4} (if \code{CO2}/\code{CH4} is selected, make sure that it's still in ppt and not ppm as usual)
#'
#'@return density of the gas [kg/m^3]
#'@export
#'
ppt2rho = function(ppt,T_mean=288.15, pres = 101325, e = 0, gas="H2O") {
    Vd=Runiversal()*T_mean/(pres-e) #volume of dry air [m^3/mol]
    if (gas == "H2O") {
        return(ppt/1000*M_H2O()/Vd)
    } else if (gas == "CO2") {
        return(ppt/1000*M_CO2()/Vd)
    } else if (gas == "CH4") {
        return(ppt/1000*M_CH4()/Vd)
    } else {
        warning("You selected a gas which is not available for the conversion here.")
    } 
}

#' Conversion of molar concentration to density
#'
#'@description Conversion of molar concentration to density
#'@param c molar concentration in mol/m^3
#'@param gas which gas? can be either \code{H2O}, \code{CO2}, \code{CH4}
#'
#'@return density of the gas [kg/m^3]
#'@export
#'
molarconcentration2density = function(c, gas="H2O") {
    if (gas == "H2O") {
        return(c*M_H2O())
    } else if (gas == "CO2") {
        return(c*M_CO2())
    } else if (gas == "CH4") {
        return(c*M_CH4())
    } else {
        warning("You selected a gas which is not available for the conversion here.")
    } 
}

#' Conversion of density to mixing ratio
#'
#'@description Conversion of density to mixing ratio
#'@param rho density [kg/m^3]
#'
#'@return mixing ratio of the gas [kg/kg]
#'@export
#'
density2mixingratio = function(rho) {
    return(rho/rhoAir())
}


### speed of sound to sonic temperature ###
#' Converts speed of sound (sos) to sonic temperature
#'
#'@description Converts speed of sound (sos) to sonic temperature
#'@param sos speed of sound [m/s]
#'
#'@return sonic temperature (virtual temperature) [K]
#'@export
#'
sos2Ts = function(sos) {
	return(sos^2/(cpcv()*Rd()))
}


### fluxes (unit conversion) ###
#' Converts cov(w,T) to sensible heat flux SH
#'
#'@description Converts cov(w,T) to sensible heat flux SH
#'@param cov_wT covariance cov(w,T) [K m/s]
#'@param rho density of air [kg/m^3] (optional)
#'
#'@return sensible heat flux [W/m^2]
#'@export
#'
cov2sh = function(cov_wT,rho=NULL) {
	if (is.null(rho)) {
		rho = rhoAir()
	}
	return(rho*cp()*cov_wT)
}

#' Converts cov(w,q) to latent heat flux LH
#'
#'@description Converts cov(w,q) to latent heat flux LH
#'@param cov_wq covariance cov(w,q) [kg/kg*m/s]
#'@param rho density of air [kg/m^3] (optional)
#'
#'@return latent heat flux [W/m^2]
#'@export
#'
cov2lh = function(cov_wq,rho=NULL) {
	if (is.null(rho)) {
		rho = rhoAir()
	}
	return(rho*Lv()*cov_wq)
}

#' Converts cov(co2,w) to CO2 flux
#'
#'@description Converts cov(co2,w) to CO2 flux
#'@param cov_co2w covariance cov(co2,w) of the CO2 mixing ratio [kg/kg*m/s]
#'@param rho density of air [kg/m^3] (optional)
#'
#'@return CO2 flux [kg/(m^2*s)]
#'@export
#'
cov2cf = function(cov_co2w,rho=NULL) {
	if (is.null(rho)) {
		rho = rhoAir()
	}
	return(rho*cov_co2w)
}


#' Calculates covariance and maximized covariance of two timeseries using pair-wise complete observations
#'
#'@description Calculates the covariance cov(x,y) and the covariance maximized with respect to the time lag between x and y
#'@param x timeseries 1
#'@param y timeseries 2
#'@param maxlag maximum lag for shifting the timeseries (in records), default \code{maxlag=120} (= 6 s for 20 Hz sampling frequency), optional
#'
#'@return list containing the covariance cov(x,y), the maximized covariance and the lag
#'@export
#'
#'@examples
#'set.seed(5)
#'x=rnorm(100)
#'y=rnorm(100)
#'y[1:10]=NA
#'cov_xy=calc_cov(x,y)
#'
calc_cov = function(x,y,maxlag=120) {
    mat=shift2maxccf(x,y,maxlag=maxlag)
    return(list("cov"=cov(x,y,use="pairwise.complete.obs"),
            "cov_maximized"=cov(mat$var1_shifted,mat$var2_shifted,use="pairwise.complete.obs"),
            "lag"=mat$lag))

}


#' Response-time correction factor (spectral correction)
#'
#'@description Calculates the response-time correction factor from cospectrum, e.g. Peltola et al., 2021
#'@param cospectrum cospectrum
#'@param freq frequency [Hz], corresponding to the cospectrum, i.e. same length
#'@param tau response time of the instrument [s] (has to be determined first by comparison with another instrument, that samples faster)
#'
#'@return response-time correction factor (which then can be used to correct the covariance and fluxes by multiplication)
#'@export
#'
RTcorrection = function(cospectrum,freq,tau=1) {
    tf=(1+(2*pi*tau*freq)^2) #transfer function that accounts for high-frequency loss due to the limited response time of the instrument
    cospectrum_cor=cospectrum*sqrt(tf) #note: there is a discussion whether sqrt(tf) or tf should be applied in the correction
    rt_factor=sum(cospectrum_cor)/sum(cospectrum)
	return(rt_factor)
}


#' Set everything smaller than machine epsilon to zero
#'
#'@description Calculates machine epsilon (machine-dependent) and sets everything smaller to exactly zero
#'@param vec vector/time series
#'
#'@return vector of same length, just all values smaller than machine epsilon are set to exactly zero
#'@export
#'
#'@examples
#'ts=c(1,0.1,1e-15,1e-16,1e-17,1e-18,1e-19)
#'ts=smaller_than_machine_epsilon(ts)
#'
smaller_than_machine_epsilon = function(vec) {
    epsilon=.Machine$double.eps
    vec[abs(vec)<epsilon]=0
    return(vec)
}


#' Shifting two timeseries to match maximum cross-correlation
#'
#'@description Shifts two timeseries to match their maximum (absolute) cross-correlation (can be used e.g. for lag-time correction). A negative lag means that \code{var1} leads \code{var2} (i.e. \code{var2} is delayed), a positive lag means that \code{var2} leads \code{var1}. Only lags with \code{abs(lag) <= maxlag} are considered; if the lengths differ, the shorter series is padded with \code{NA}.
#'@param var1 vector, first timeseries
#'@param var2 vector, second timeseries
#'@param maxlag maximum number of lags to be shifted (number of samples, not time), default \code{maxlag=0} (no shift)
#'@param plot logical, should the cross-correlation be plotted? default \code{plot = FALSE}
#'@return a list containing the timeseries \code{var1_shifted} and \code{var2_shifted} (both of length \code{n+abs(lag)}, padded with \code{NA}) after shifting to the maximum cross-correlation and the \code{lag} [samples]
#'@export
#'
#'@examples
#'ts1=runif(10)
#'ts2=c(1,1,ts1)
#'shifted=shift2maxccf(ts1,ts2,maxlag=5) #lag = -2 (ts1 leads ts2)
#'
shift2maxccf=function(var1,var2,maxlag=0,plot=FALSE) {
	#equalize lengths of timeseries
	n1=length(var1)
	n2=length(var2)
	if (n1<n2) {
		var1=c(var1,rep(NA,n2-n1))
	} else if (n2<n1) {
		var2=c(var2,rep(NA,n1-n2))
	}
	n=max(n1,n2)
	#calc cross-correlation
	cc=ccf(var1,var2,lag.max=min(maxlag,n-1),plot=FALSE,na.action=na.pass) #NAs are kept in place so that the time alignment of the samples is preserved
	allowed=which(abs(cc$lag)<=maxlag) #only lags up to maxlag are searched (as in the Python version; ccf() alone would stop at 10*log10(n) lags)
	imax=allowed[which.max(abs(cc$acf[allowed]))] #position of the maximum absolute cross-correlation (positive or negative)
	maxcc=cc$acf[imax] #respective (signed) cross-correlation
	lag=cc$lag[imax] #respective time lag
	if (plot == TRUE) {
		plot(cc)
		points(lag,maxcc,col=2,lwd=2,cex=2)
		message(paste("lag:",lag," maximum cross-correlation:",maxcc))
	}
	message(paste0("time lag for maximizing cross-correlation: ", lag))
	#shift timeseries
	mat=array(NA,dim=c(n+abs(lag),2))
	if (lag>0) { #positive lag = var2 leads var1
		mat[,1]=c(var1,rep(NA,lag))
		mat[,2]=c(rep(NA,lag),var2[1:n])
	} else { #negative lag = var1 leads var2
		mat[,1]=c(rep(NA,abs(lag)),var1[1:n])
		mat[,2]=c(var2,rep(NA,abs(lag)))
	}
	return(list("var1_shifted"=mat[,1],"var2_shifted"=mat[,2],"lag"=lag))
}