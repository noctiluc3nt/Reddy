#' Discrete binning
#'
#'@description discrete binning of a variable \code{var1} based on another variable \code{var2} (e.g., the stability parameter \code{zeta})
#'@param var1 vector, variable that should be binned
#'@param var2 vector, variable used for the binning
#'@param bins vector, providing the intervals of the bins of \code{var2} (a bin includes its lower and excludes its upper edge)
#'@return matrix of dimension (\code{length(bins)-1,4}) with columns representing mean, median, q25, q75
#'@export
#'
#'@examples
#'zeta_bins=c(-10^(3:-3),10^(-3:3))
#'zeta_vals=rnorm(1000)
#'vals=runif(1000)
#'binned=binning(vals,zeta_vals,zeta_bins)
#'
binning=function(var1,var2,bins) {
    if (length(var1)!=length(var2)) {
        stop("var1 and var2 have to have the same length.")
    } else {
        nbins=length(bins)
	    out=array(NA,dim=c(nbins-1,4))
	    for (i in 2:nbins) {
		    sub=var1[var2>=bins[i-1] & var2<bins[i]] #lower bin edge is included, upper bin edge is excluded
		    if (any(!is.na(sub))) {
			    out[i-1,1]=mean(sub,na.rm=TRUE)
			    out[i-1,2]=median(sub,na.rm=TRUE)
			    #nm=length(sub)
			    #out[i-1,3]=median(sub,na.rm=T)+sd(sub,na.rm=T)/sqrt(nm) #using the estimation uncertainty
			    #out[i-1,4]=median(sub,na.rm=T)-sd(sub,na.rm=T)/sqrt(nm)
			    out[i-1,3]=quantile(sub,0.25,na.rm=TRUE)
			    out[i-1,4]=quantile(sub,0.75,na.rm=TRUE)
	    	}
	    }
	    return(out)
    }
}


#' Very basic constant/linear gap-filling
#'
#'@description gap-filling of a timeseries based on linear or constant interpolation
#'@param var timeseries, where NA indicates missing values that should be filled
#'@param method interpolation method, can be either \code{method = "linear"} for linear interpolation (default) or \code{method = "constant"} for constant interpolation
#'@param nmissing number of allowed missing values, default \code{nmissing = 4}
#'@return gap-filled timeseries
#'@export
#'
#'@examples
#'ts1=c(1,2,NA,0)
#'gapfilling(ts1) #1,2,1,0
#'gapfilling(ts1,method="constant") #1,2,2,0
#'gapfilling(ts1,nmissing=0) #too many missing values
#'
gapfilling=function(var,nmissing=4,method="linear") {
    n=length(var)
	nm=sum(is.na(var))
	if (nm <= nmissing) {
		var_interpolated = approx(1:n,var,xout=1:n,method=method)
		return(var_interpolated$y)
	} else {
		warning("The timeseries contains more missing values than desired (specified in nmissing).")
	}
}


#' Accumulating / Averaging
#'
#'@description accumulating/averaging of a timeseries
#'@param var timeseries
#'@param tres1 time resolution [s] of the given timeseries \code{var}, default \code{tres1 = 0.05} (for 20 Hz)
#'@param tres2 desired time resolution(s) [s] of the averaged timeseries (scalar or vector), default \code{tres2 = c(1,10,30)*60} (for 1, 10 and 30 minutes)
#'@return list containing mean, sd, max, min, median and sum of the timeseries for the desired time interval(s) (one element per interval), the averaging time in minutes and the number of averaged values
#'@export
#'@importFrom RcppRoll roll_mean roll_sd roll_max roll_min roll_median roll_sum
#'
#'@examples
#'ts=rnorm(10*60*20) #10 minutes of 20 Hz measurements
#'accumulate_timeseries(ts,0.05,10*60)
#'
accumulate_timeseries=function(var,tres1=0.05,tres2=c(1,10,30)*60) {
	n=length(var)
	nt=length(tres2)
    maxt=max(tres2)
	if (n<(maxt/tres1)) warning("The timeseries is not long enough for the desired (maximum) averaging time.")
	nav=round(tres2/tres1) #number of values to be averaged
	averaged_mean=list()
	averaged_sd=list()
	averaged_max=list()
	averaged_min=list()
	averaged_median=list()
	averaged_sum=list()
	for (i in 1:nt) {
		vari=RcppRoll::roll_mean(var,nav[i],na.rm=TRUE)[seq(1,n,nav[i])]
		averaged_mean[[i]]=vari
		vari=RcppRoll::roll_sd(var,nav[i],na.rm=TRUE)[seq(1,n,nav[i])]
		averaged_sd[[i]]=vari
		vari=RcppRoll::roll_max(var,nav[i],na.rm=TRUE)[seq(1,n,nav[i])]
		averaged_max[[i]]=vari
		vari=RcppRoll::roll_min(var,nav[i],na.rm=TRUE)[seq(1,n,nav[i])]
		averaged_min[[i]]=vari
		vari=RcppRoll::roll_median(var,nav[i],na.rm=TRUE)[seq(1,n,nav[i])]
		averaged_median[[i]]=vari
		vari=RcppRoll::roll_sum(var,nav[i],na.rm=TRUE)[seq(1,n,nav[i])]
		averaged_sum[[i]]=vari
	}
	averaged=list("mean"=averaged_mean,"sd"=averaged_sd,"max"=averaged_max,"min"=averaged_min,"median"=averaged_median,"sum"=averaged_sum)
	averaged$averaging_time_min=tres2/60
	averaged$number_of_averaged_values=nav
	return(averaged)
}


#' Calculates circular mean
#'
#'@description calculates circular mean
#'@param x input vector, e.g. wind directions [degree]
#'@param na.rm should NA values be removed? default \code{TRUE}
#'@return circular mean of x values
#'@export
#'
#'@examples
#'wd=c(280,90)
#'calc_circular_mean(wd)
#'
calc_circular_mean=function(x,na.rm=TRUE) {
	x=x*pi/180
	if (na.rm==TRUE) return((atan2(sum(sin(x),na.rm=TRUE),sum(cos(x),na.rm=TRUE))*180/pi)%%360)
	if (na.rm==FALSE) return((atan2(sum(sin(x)),sum(cos(x)))*180/pi)%%360)
}


#' Shades area between two functions
#'
#'@description Shades area between two functions given in form of x1, x2, f1, f2 
#'@param x1 x-coordinates of f1
#'@param x2 x-coordinates of f2
#'@param f1 y-coordinates of f1
#'@param f2 y-coordinates of f2
#'@param ... arguments passed to plot function
#'@return no return
#'@export
#'
shade_between = function(x1, x2, f1, f2, ...) { 
    polygon(c(x1, rev(x2)), c(f1, rev(f2)), ...)
}
