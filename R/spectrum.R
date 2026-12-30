#' Spectrum of timeseries by wrapping stats::spectrum()
#'
#'@description Calculates and plots the averaged turbulence spectrum (as wrapper of stats::spectrum)
#'@param ts timeseries
#'@param nbins number of bins used to average the spectrum, default \code{nbins=100}
#'@param plot should the spectrum be plotted? default \code{plot=TRUE}
#'@param na.rm should NA values be removed from the timeseries? default \code{na.rm=TRUE}
#'
#'@return matrix with two columns: log10 of the (upper) bin edges of the frequency [log10(1/sample), i.e. cycles per sample, no time resolution is used] and the binned (median) spectrum (periodogram as returned by \code{stats::spectrum})
#'@export
#'
#'@examples
#'set.seed(5)
#'ts=rnorm(1000)
#'calc_spectrum(ts,nbins=100,plot=FALSE)
#'
calc_spectrum = function(ts,nbins=100,plot=TRUE,na.rm=TRUE) {
	s=spectrum(ts[!is.na(ts)],plot=FALSE)
    bins=seq(log10(min(s$freq,na.rm=na.rm)),log10(max(s$freq,na.rm=na.rm)),length.out=nbins) #log10 of frequency bin edges
    sbin=binning(s$spec,s$freq,10^bins)
    if (plot==TRUE) {
        plot(bins[2:nbins],log10(sbin[,2]),pch=20,main="Spectrum",xlab="frequency",ylab="spectrum",xlim=range(bins[2:nbins][!is.na(sbin[,2])],na.rm=na.rm),xaxt="n",yaxt="n")
        axis(1,at=(-10):0,10^(-10:0))
        axis(2,at=(-10):10,10^(-10:10))
        fit=lm(log10(sbin[,2]) ~ bins[2:nbins])
        print(summary(fit))
        #par(new=TRUE)
        #plot(bins,bins*(-5/3),type="l",col=4,lwd=2,lty=2,xlab="",ylab="",xaxt="n",yaxt="n",ylim=range(log(sbin[,2]),na.rm=TRUE))
        #legend("bottomleft",legend="-5/3 slope",col=4,lwd=2,lty=2)
    }
    return(cbind(bins[2:nbins],sbin[,2]))
}


#' Frequency spectrum (1D)
#'
#'@description Calculates and plots turbulence spectrum (in time) calculated using FFT (and optionally bins it)
#'@param ts timeseries of the variable for which the spectrum should be calculated
#'@param tres time resolution [s] of the given timeseries, default \code{tres=0.05} for 20 Hz
#'@param nbins number of bins used to average the spectrum, default \code{nbins=NULL}, i.e. no further binning is applied (means that no binning is applied and the number of bins equals the number of unbinned spectral estimates)
#'@param method method used to calculate the spectrum, can be either FFT (fast Fourier transform) or DCT (discrete cosine transform), default FFT
#'@param na.rm should NA values be removed from the timeseries? default \code{na.rm=TRUE}
#'@param plot should the spectrum be plotted? default \code{plot=TRUE}
#'@param ... further arguments passed to plot function
#'
#'@importFrom gsignal dct
#'
#'@return data frame with columns frequency [1/s] and spectrum (amplitude spectrum in units of ts, binned if \code{nbins} is given); note that the FFT amplitudes are normalised by the series length whereas the DCT coefficients are orthonormal (not comparable in magnitude)
#'@export
#'
#'@examples
#'set.seed(5)
#'ts=rnorm(1000)
#'calc_spectrum1D(ts) #no binning
#'calc_spectrum1D(ts,nbins=100) #binning
#'
calc_spectrum1D = function(ts,tres=0.05,nbins=NULL,method="fft",na.rm=TRUE,plot=TRUE,...) {
    if (na.rm==TRUE) ts=ts[!is.na(ts)]
    nt=length(ts) #length of time series
    #sr=1/tres #sampling rate
    #t=seq(0,(nt-1)*tres,tres) #time vector
    if (method=="fft" | method=="FFT") {  #fft and frequencies
        spec=fft(ts)
        ssb=spec[1:(nt/2)] #single side band
        ssb[2:(nt/2)]=2*ssb[2:(nt/2)] #fold the negative frequencies onto the positive ones
        spec=abs(ssb)/nt #normalization (peak amplitude of a sine wave equals its amplitude)
        freq=seq(0,(nt/2)-1)/(tres*nt) #frequencies
        out=data.frame("frequency"=freq,"spectrum"=spec)
    } else if (method=="dct" | method=="DCT") { #dct and frequencies
        spec=abs(dct(ts))
        freq=seq(0,(nt)-1)/(2*tres*nt) #frequencies (DCT index k corresponds to frequency k/(2*N*dt))
        out=data.frame("frequency"=freq,"spectrum"=spec)
    }
    #binning
    #if (nbins>nt) warning("You request more bins than there are measurements available.")
    if (!is.null(nbins)) {  
        fbins=exp(seq(log(min(freq[-1])),log(max(freq)),length.out=nbins))
        xbinned=binning(spec,freq,fbins)
        fmid=(fbins[2:nbins]+fbins[1:(nbins-1)])/2
        out=data.frame("frequency"=fmid,"spectrum"=xbinned[,2])
    }
    if (plot==TRUE) {
        plot(out$frequency,out$spectrum,log="xy",xlab="frequency [1/s]",...)
        abline(v=1/(2*tres),lty=3,col=4) #nyquist frequency
        #points(out$frequency,out$frequency^(-5/3),type="l",lty=2)
        #fit=lm(log(out$spectrum) ~ log(out$frequency))
        #print(summary(fit))
        #abline(exp(fit$coefficients[1]),exp(fit$coefficients[2]),col=2,lwd=2)
        #points(freq,freq^fit$coefficients[2]+exp(fit$coefficients[1]),col=2,type="l")
    }
    return(out)
}


#' Spatial spectrum (2D)
#'
#'@description Calculates and plots turbulence spectrum (in space) calculated using FFT or DCT (and optionally bins it)
#'@param field two-dimensional input field
#'@param xres spatial resolution in x-direction [m]
#'@param yres spatial resolution in y-direction [m], default \code{yres=NULL} meaning that the field is equidistant and \code{yres=xres} is used
#'@param method method used to calculate the spectrum, can be either FFT (fast Fourier transform) or DCT (discrete cosine transform), default FFT
#'@param nbins number of bins used to average the spectrum, default \code{nbins=NULL}, i.e. \code{nbins=min(nx,ny)} is used
#'@param plot should the spectrum be plotted? default \code{plot=TRUE}
#'@param ... further arguments passed to plot function
#'
#'@importFrom gsignal dct2 fftshift
#'
#'@return data frame with columns wavenumber [1/m] and spectrum (binned median of the absolute value of the 2D transform)
#'@export
#'
#'@examples
#'set.seed(5)
#'field=matrix(rnorm(10000),nrow=100)
#'calc_spectrum2D(field,xres=100) #equidistant grid, no binning, fft
#'calc_spectrum2D(field,xres=100,yres=200) #non-equidistant grid, no binning, fft
#'calc_spectrum2D(field,xres=100,nbins=1000) #equidistant grid, binning, fft
#'calc_spectrum2D(field,xres=100,nbins=1000,method="dct") #equidistant grid, binning, dct
#'
calc_spectrum2D = function(field,xres=1000,yres=NULL,nbins=NULL,method="fft",plot=TRUE,...) {
    nx=dim(field)[1]
    ny=dim(field)[2]
    if (is.null(yres)) yres=xres
    #calc 2D spectrum
    if (method=="fft" | method=="FFT") {
        kx=sort(fftfreq(nx,xres)) #fftshift(fftfreq(nx,xres)); (also correct for odd nx)
        ky=sort(fftfreq(ny,yres))
        k=calc_k2d(kx,ky)
        spec=abs(fft(field)) #fft() automatically calculates 2D fft for 2D input array
        spec=gsignal::fftshift(spec,MARGIN=c(1,2)) #fftshift
    } else if (method=="dct" | method=="DCT") {
        kx=seq(0,nx-1)/(2*nx*xres) #DCT index k corresponds to wavenumber k/(2*N*dx)
        ky=seq(0,ny-1)/(2*ny*yres)
        k=calc_k2d(kx,ky)
        spec=abs(gsignal::dct2(field))
    }
    #binning
    if (is.null(nbins)) nbins=min(nx,ny)
    kbins=exp(seq(log(min(k[which(k>0,arr.ind=TRUE)])),log(max(k[which(is.finite(k),arr.ind=TRUE)])),length.out=nbins))
    xbinned=binning(c(spec),c(k),kbins)
    kmid=(kbins[2:nbins]+kbins[1:(nbins-1)])/2
    out=data.frame("wavenumber"=kmid,"spectrum"=xbinned[,2]) 
    if (plot==TRUE) {
        plot(out$wavenumber,out$spectrum,pch=16,log="xy",xlab="wavenumber [1/m]",ylab="spectrum",...)
    }
    return(out)
}


#' FFT frequency
#'
#'@description Returns FFT sampling frequencies (R version of the function fft.fftfreq in numpy)
#'@param n length
#'@param res resolution (sample spacing, default: \code{res=1})
#'
#'@return vector of length n containing FFT frequencies [1/res]
#'@export
#'
#'@examples
#'fftfreq(10)
#'
fftfreq=function(n,res=1) {
    npos=(n+1)%/%2 #number of non-negative frequencies
    nneg=n%/%2 #number of negative frequencies
    freq=c(seq_len(npos)-1,-rev(seq_len(nneg)))/(res*n)
    return(freq)
}

#' Calculates 2d (horizontal) wavenumber matrix from kx, ky
#'
#'@description Calculates 2d (horizontal) wavenumber matrix from kx, ky
#'@param kx wavenumber in x-direction
#'@param ky wavenumber in y-direction
#'
#'@return matrix (length(kx) x length(ky)) with the total spatial (horizontal) wavenumber k
#'@export
#'
#'@examples
#'kx=c(1:10)/10
#'ky=c(1:8)/8
#'k=calc_k2d(kx,ky)
#'
calc_k2d=function(kx,ky) {
    nx=length(kx)
    ny=length(ky)
    mat=array(NA,dim=c(nx,ny))
    for (i in 1:nx) {
        for (j in 1:ny) {
            mat[i,j]=(kx[i])^2+(ky[j])^2
        }
    }
    return(sqrt(mat))
}
