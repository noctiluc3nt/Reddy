#' Turbulent fluxes from averaged data and covariances (internal)
#'
#'@description Converts the averaged data and covariances (columns of the output data frame of the EC processing functions) to fluxes. Units: H2O and CO2 are dry mole fractions, i.e. their covariances with w directly give the (WPL-free) fluxes when multiplied with the dry air density; CH4 is a density (measured as in open-path analyzers), so the WPL correction (Webb et al., 1980) is needed for the CH4 flux.
#'@param out data frame with the columns \code{Ts_mean,u_mean,v_mean,h2o_mean,co2_mean,ch4_mean,cov_uw,cov_vw,cov_wTs,cov_h2ow,cov_co2w,cov_ch4w}
#'@param do_h2o,do_co2,do_ch4 logical, which gases are available
#'@param pressure air pressure [Pa]
#'@param do_SNDcorrection logical, apply SND and cross-wind correction
#'@param do_WPLcorrection logical, apply WPL correction to the CH4 density flux
#'@param A,B constants of the cross-wind correction
#'@return list with the filled data frame \code{out} (columns \code{cov_wT_snd, sh, lh, co2_flux, ch4_flux}), the virtual temperature \code{Tv} [K] and the buoyancy flux \code{cov_wTb} [K m/s] (cov(w,Ts) with cross-wind correction only, used for the Obukhov length)
#'@keywords internal
calc_ec_fluxes = function(out,do_h2o,do_co2,do_ch4,pressure=101325,do_SNDcorrection=TRUE,do_WPLcorrection=TRUE,A=7/8,B=7/8) {
    Md=Runiversal()/Rd() #molar mass of dry air [kg/mol]
    Mw=M_H2O()
    mu=Md/Mw #as used in WPLcorrection
    if (do_h2o) {
        r_w=out$h2o_mean*1e-3 #dry mole fraction [mmol/mol] -> [mol/mol]
        cov_rw=out$cov_h2ow*1e-3*Mw/Md #cov(w,r) with the mass mixing ratio r [kg/kg * m/s]
    } else {
        r_w=0 #dry air assumed
        cov_rw=NULL
    }
    r=r_w*Mw/Md #mass mixing ratio [kg/kg]
    q=r/(1+r) #specific humidity [kg/kg]
    Tair=Ts2T(out$Ts_mean,q) #air temperature [K]
    Tv=Tair*(1+0.61*q) #virtual temperature [K]
    n_d=pressure/(Runiversal()*Tair)/(1+r_w) #molar density of dry air [mol/m^3]
    rho_d=n_d*Md #density of dry air [kg/m^3]
    rho_air=rho_d*(1+r) #density of moist air [kg/m^3]
    #buoyancy flux (sonic temperature flux with cross-wind correction) and sensible heat (SND corrected)
    if (do_SNDcorrection==TRUE) {
        cov_wTb=SNDcorrection(out$Ts_mean,out$u_mean,out$v_mean,out$cov_uw,out$cov_vw,out$cov_wTs,NULL,A,B)
        cov_qw=if (do_h2o) cov_rw/(1+r)^2 else NULL #cov(w,q) [kg/kg * m/s]
        out$cov_wT_snd=SNDcorrection(out$Ts_mean,out$u_mean,out$v_mean,out$cov_uw,out$cov_vw,out$cov_wTs,cov_qw,A,B)
        cov_wT=out$cov_wT_snd
    } else {
        cov_wTb=out$cov_wTs
        cov_wT=out$cov_wTs
    }
    out$sh=cov2sh(cov_wT,rho_air) #[W/m^2]
    #H2O and CO2: dry mole fractions, no WPL correction necessary
    if (do_h2o) out$lh=Lv(Tair)*rho_d*cov_rw #[W/m^2], temperature dependent latent heat of vaporization
    if (do_co2) out$co2_flux=n_d*out$cov_co2w #[umol/(m^2 s)] for co2 in [umol/mol]
    #CH4: density [mg/m^3], flux in [mg/(m^2 s)]
    if (do_ch4) {
        if (do_WPLcorrection==TRUE) {
            if (!do_h2o) warning("No H2O data given: the WPL correction of the CH4 flux assumes dry air.")
            rho_w=rho_d*r #water vapor density [kg/m^3]
            E=if (do_h2o) rho_d*cov_rw else 0 #evaporation [kg/(m^2 s)] (already density-corrected since derived from dry mole fractions)
            cov_wrhow=E/(1+mu*r)-rho_w/Tair*cov_wT #measured cov(w,rho_w), inverse of the WPL correction of the H2O flux
            out$ch4_flux=WPLcorrection(Tair,r,cov_wT,rho_w,cov_wrhow,out$ch4_mean*1e-6,out$cov_ch4w*1e-6,rho_d)*1e6
        } else {
            out$ch4_flux=out$cov_ch4w
        }
    }
    return(list(out=out,cov_wTb=cov_wTb,Tv=Tv))
}


#' Eddy-covariance post-processing for near-real-time analysis
#'
#'@description An example for an eddy-covariance post-processing routine utilizing the functions from ec_processing.R. Units of the gas data: H2O and CO2 have to be given as \bold{dry mole fractions} (H2O in mmol/mol, CO2 in umol/mol = ppm; e.g. from a closed-path analyzer or already converted), so that no WPL correction is needed; CH4 has to be given as \bold{density} (mg/m^3), for which the WPL correction is applied (default). The fluxes are returned as: sensible and latent heat flux in W/m^2, CO2 flux in umol/(m^2 s), CH4 flux in mg/(m^2 s). The covariances are calculated per averaging interval (sample covariance, pairwise complete observations) in the units of the input data.
#'@param u u-wind [m/s] (sonic)
#'@param v v-wind [m/s] (sonic)
#'@param w w-wind [m/s] (sonic)
#'@param temp sonic temperature [K] (sonic)
#'@param h2o H2O dry mole fraction [mmol/mol] (gas analyzer, optional)
#'@param co2 CO2 dry mole fraction [umol/mol] (gas analyzer, optional)
#'@param ch4 CH4 density [mg/m^3] (gas analyzer, optional)
#'@param time_resolution time resolution of the measurements [s], default 20 Hz = 0.05 s
#'@param time_averaging desired time averaging for flux calculations [min], default 30 minutes
#'@param measurement_height measurement height [m], only used for calculation of the stability parameter \code{zeta}
#'@param do_despiking logical, should the data be despiked (separately for each averaging interval)? default \code{TRUE}. Values failing the limits/MAD tests are set to \code{NA}; a failed skewness/kurtosis test of an interval only gives a message (data are kept, \code{remove_block=FALSE})
#'@param despike_u vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_u=c(-15,15,10,2,8)}
#'@param despike_v vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_v=c(-15,15,10,2,8)}
#'@param despike_w vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_w=c(-4,4,10,2,8)}
#'@param despike_temp vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_temp=c(230,300,10,2,8)}
#'@param despike_h2o as above for H2O [mmol/mol]. Default \code{despike_h2o=c(0,70,10,2,8)}, \code{NULL} for no despiking
#'@param despike_co2 as above for CO2 [umol/mol]. Default \code{despike_co2=c(300,600,10,4,10)}, \code{NULL} for no despiking
#'@param despike_ch4 as above for CH4 [mg/m^3]. Default \code{despike_ch4=c(0,12,10,2,8)}, \code{NULL} for no despiking
#'@param do_detrending logical, should the data be linearly detrended (per averaging interval, the mean is kept)? default \code{FALSE}
#'@param do_double_rotation logical, should the wind data be double rotated? default \code{TRUE}
#'@param do_flagging logical, should the data be flagged? default \code{TRUE}, i.e. several flags are calculated, but no data is removed, can be used for quality analysis. The vertical velocity flag \code{flag_w} is based on the mean vertical velocity before rotation.
#'@param dir_blocked vector containing 2 elements: wind directions blocked through mast or tower, used in flow distortion flag only, default \code{NULL} (no blocked sector, the flag is then 0)
#'@param do_SNDcorrection logical, should SND correction be applied to the buoyancy flux? default \code{TRUE}. The Obukhov length is calculated from the buoyancy flux (i.e. cov(w,Ts) with cross-wind correction, but without humidity correction); the sensible heat flux uses the SND corrected flux.
#'@param A constant used in SND correction, default \code{A=7/8} for CSAT3 sonic
#'@param B constant used in SND correction, default \code{B=7/8} for CSAT3 sonic
#'@param do_WPLcorrection logical, should the WPL correction be applied to the CH4 density flux? default \code{TRUE}. H2O and CO2 are dry mole fractions and are never WPL corrected.
#'@param store logical, should the output be stored? default \code{TRUE}
#'@param format_out file format of the output, can be either \code{txt}, \code{dat}, \code{csv} or \code{rds} (for netcdf, see separate function), only used if \code{store=TRUE}
#'@param filename desired output filename, default \code{NULL}, the date and time of the run will be used to create a filename, only used if \code{store=TRUE}
#'@param meta logical, should meta data be printed (and stored next to the output file if \code{store=TRUE})? default \code{FALSE}
#'@param pressure air pressure [Pa] used for the conversion to air densities, default \code{101325}
#'@param nsub_stationarity length of the sub-intervals [number of samples] for the stationarity flag, default \code{NULL} for 1/6 of the averaging interval (5 min for 30 min)
#'
#'@importFrom pracma detrend
#'
#'@return data frame of post-processed eddy-covariance data (that is also stored in the output file by default). Means are in the units of the input data.
#'@export
#'
#'
EC_processing_realtime = function(u,v,w,temp,h2o=NULL,co2=NULL,ch4=NULL,
    time_resolution=0.05, #s
    time_averaging=30, #mins
    measurement_height=1, #m
    do_despiking=TRUE,despike_u=c(-15,15,10,2,8),despike_v=c(-15,15,10,2,8),despike_w=c(-4,4,10,2,8),despike_temp=c(230,300,10,2,8),despike_h2o=c(0,70,10,2,8),despike_co2=c(300,600,10,4,10),despike_ch4=c(0,12,10,2,8),
    do_detrending=FALSE,
    do_double_rotation=TRUE,
    do_flagging=TRUE, dir_blocked=NULL,
    do_SNDcorrection=TRUE,A=7/8,B=7/8,
    do_WPLcorrection=TRUE,
    store=TRUE,format_out="txt",filename=NULL,
    meta=FALSE,
    pressure=101325, #Pa
    nsub_stationarity=NULL
    ) {
    #given data
    do_h2o=!(is.null(h2o))
    do_co2=!(is.null(co2))
    do_ch4=!(is.null(ch4))
    #check length of data, time resolution, desired averaging time and their consistence
    ndata=length(u)
    meas_time=ndata*time_resolution #total measurement time [s]
    nint=meas_time/(time_averaging*60) #number of output values
    if (nint<1) stop("The measurement time is too short for the desired averaging time -- check time resolution and desired averaging time.")
    nint=floor(nint+1e-9) #only complete averaging intervals are processed
    lint=round(max(time_averaging)*60/(time_resolution)) #length of averaging interval, i.e. number of measurements to be averaged
    if (is.null(nsub_stationarity)) nsub_stationarity=lint%/%6
    interval_index=function(i) ((i-1)*lint+1):(i*lint)
    per_interval=function(x,f) sapply(seq_len(nint),function(i) f(x[interval_index(i)])) #apply f to each averaging interval
    #prepare output data
    cat("\n... allocate storage for output data ...")
    column_names=c("u_mean","v_mean","w_mean","Ts_mean","h2o_mean","co2_mean","ch4_mean",
                    "u_sd","v_sd","w_sd","Ts_sd","h2o_sd","co2_sd","ch4_sd",
                    "wd","ws",
                    "tke","ustar","L","zeta",
                    "cov_uw","cov_vw","cov_uv","cov_wTs","cov_vTs","cov_h2ow","cov_co2w","cov_ch4w",
                    "cov_wT_snd",
                    "sh","lh","co2_flux","ch4_flux",
                    "flag_all","flag_stationarity","flag_distortion","flag_w","flag_itc",
                    "rotation_angle1","rotation_angle2",
                    "nr_spikes_u","nr_spikes_v","nr_spikes_w","nr_spikes_Ts","nr_spikes_h2o","nr_spikes_co2","nr_spikes_ch4",
                    "ampl_res_u","ampl_res_v","ampl_res_w","ampl_res_Ts","ampl_res_h2o","ampl_res_co2","ampl_res_ch4")
    out=array(NA,dim=c(nint,length(column_names)))
    out=as.data.frame(out)
    colnames(out)=column_names
    #despiking (spikes are counted per interval before they are removed; despiking is done separately for each interval)
    if (do_despiking==TRUE) {
        cat("\n... do despiking ...")
        despike_each=function(x,th) {
            for (i in seq_len(nint)) {
                ii=interval_index(i)
                x[ii]=despiking(x[ii],c(th[1],th[2]),th[3],th[4],th[5],remove_block=FALSE)
            }
            return(x)
        }
        count_each=function(x,th) per_interval(x,function(xi) count_spikes(xi,c(th[1],th[2])))
        out$nr_spikes_u=count_each(u,despike_u)
        out$nr_spikes_v=count_each(v,despike_v)
        out$nr_spikes_w=count_each(w,despike_w)
        out$nr_spikes_Ts=count_each(temp,despike_temp)
        if (do_h2o & !is.null(despike_h2o)) out$nr_spikes_h2o=count_each(h2o,despike_h2o)
        if (do_co2 & !is.null(despike_co2)) out$nr_spikes_co2=count_each(co2,despike_co2)
        if (do_ch4 & !is.null(despike_ch4)) out$nr_spikes_ch4=count_each(ch4,despike_ch4)
        u=despike_each(u,despike_u)
        v=despike_each(v,despike_v)
        w=despike_each(w,despike_w)
        temp=despike_each(temp,despike_temp)
        if (do_h2o & !is.null(despike_h2o)) h2o=despike_each(h2o,despike_h2o)
        if (do_co2 & !is.null(despike_co2)) co2=despike_each(co2,despike_co2)
        if (do_ch4 & !is.null(despike_ch4)) ch4=despike_each(ch4,despike_ch4)
    }
    #amplitude resolution (per interval)
    ampl_res=function(x) get_amplitude_resolution(x[!is.na(x)])
    out$ampl_res_u=per_interval(u,ampl_res)
    out$ampl_res_v=per_interval(v,ampl_res)
    out$ampl_res_w=per_interval(w,ampl_res)
    out$ampl_res_Ts=per_interval(temp,ampl_res)
    if (do_h2o) out$ampl_res_h2o=per_interval(h2o,ampl_res)
    if (do_co2) out$ampl_res_co2=per_interval(co2,ampl_res)
    if (do_ch4) out$ampl_res_ch4=per_interval(ch4,ampl_res)
    cat("\n... start loop over data: do double rotation and stationarity flagging (if requested) ...")
    w_mean_raw=numeric(nint) #mean vertical velocity before rotation
    for (i in 1:nint) {
        iselect=interval_index(i)
        #wind (before rotation, assumes that the sonic is oriented towards north as indicated on the instrument)
        out$ws[i]=mean(calc_windspeed(u[iselect],v[iselect]),na.rm=TRUE)
        out$wd[i]=calc_circular_mean(calc_windDirection(u[iselect],v[iselect]))
        w_mean_raw[i]=mean(w[iselect],na.rm=TRUE)
        if (do_flagging) out$flag_distortion[i]=if (is.null(dir_blocked)) 0 else flag_distortion(u[iselect],v[iselect],dir_blocked)
        #double rotation
        if (do_double_rotation==TRUE) {
            wind_rotated=rotate_double(u[iselect],v[iselect],w[iselect])
            out$rotation_angle1[i]=wind_rotated$theta
            out$rotation_angle2[i]=wind_rotated$phi
            u[iselect]=wind_rotated$u
            v[iselect]=wind_rotated$v
            w[iselect]=wind_rotated$w
        } 
        #flagging: stationarity
        if (do_flagging) out$flag_stationarity[i]=flag_stationarity(temp[iselect],w[iselect],nsub=nsub_stationarity)
        #detrending (per averaging interval, mean is kept)
        if (do_detrending == TRUE) {
            u[iselect]=detrend_keep_mean(u[iselect])
            v[iselect]=detrend_keep_mean(v[iselect])
            w[iselect]=detrend_keep_mean(w[iselect])
            temp[iselect]=detrend_keep_mean(temp[iselect])
            if (do_h2o) h2o[iselect]=detrend_keep_mean(h2o[iselect])
            if (do_co2) co2[iselect]=detrend_keep_mean(co2[iselect])
            if (do_ch4) ch4[iselect]=detrend_keep_mean(ch4[iselect])
        }
    }
    #averaging (only complete intervals)
    cat("\n... do time averaging ...")
    acc=function(x) accumulate_timeseries(x,time_resolution,time_averaging*60)$mean[[1]][seq_len(nint)]
    acc_sd=function(x) accumulate_timeseries(x,time_resolution,time_averaging*60)$sd[[1]][seq_len(nint)]
    out$u_mean=acc(u)
    out$u_sd=acc_sd(u)
    out$v_mean=acc(v)
    out$v_sd=acc_sd(v)
    out$w_mean=acc(w)
    out$w_sd=acc_sd(w)
    out$Ts_mean=acc(temp)
    out$Ts_sd=acc_sd(temp)
    if (do_h2o) {
        out$h2o_mean=acc(h2o)
        out$h2o_sd=acc_sd(h2o)
    }
    if (do_co2) {
        out$co2_mean=acc(co2)
        out$co2_sd=acc_sd(co2)
    }
    if (do_ch4) {
        out$ch4_mean=acc(ch4)
        out$ch4_sd=acc_sd(ch4)
    }
    #flux calculation (sample covariances per interval using pairwise complete observations)
    cat("\n... do flux calculation ...")
    cov_int=function(x,y) per_interval(seq_len(ndata),function(ii) cov(x[ii],y[ii],use="pairwise.complete.obs"))
    out$cov_uw=cov_int(u,w)
    out$cov_uv=cov_int(u,v)
    out$cov_vw=cov_int(v,w)
    out$cov_wTs=cov_int(w,temp)
    out$cov_vTs=cov_int(v,temp)
    if (do_h2o) out$cov_h2ow=cov_int(w,h2o)
    if (do_co2) out$cov_co2w=cov_int(w,co2)
    if (do_ch4) out$cov_ch4w=cov_int(w,ch4)
    fluxes=calc_ec_fluxes(out,do_h2o,do_co2,do_ch4,pressure,do_SNDcorrection,do_WPLcorrection,A,B)
    out=fluxes$out
    #calculate turbulence statistics
    out$tke=calc_tke(out$u_sd,out$v_sd,out$w_sd)
    out$ustar=calc_ustar(out$cov_uw,out$cov_vw)
    out$L=calc_L(out$ustar,fluxes$Tv,fluxes$cov_wTb)
    out$zeta=calc_zeta(measurement_height,out$L)
    #flagging: the other flags
    if (do_flagging==TRUE) {
        out$flag_itc=mapply(flag_most,out$w_sd,out$ustar,out$zeta) #flag_most is not vectorized
        out$flag_w=flag_w(w_mean_raw)
        out$flag_all=pmax(out$flag_stationarity,out$flag_distortion,out$flag_itc,out$flag_w,na.rm=TRUE)
    }
    #------------------------------------------------
    #store post-processed data
    systime=Sys.time()
    systime_string=format(systime,"%F_%H%M%S",tz="utc")
    if (is.null(filename)) {
        filename=paste0("ec-processing_Reddy_",systime_string,".",format_out)
    }
    #out=out[,colSums(is.na(out))<nint] #remove columns that contain only NA
    if (store == TRUE) {    
        if (format_out=="txt" | format_out=="dat") {
            cat("\n... store output as .dat file ...")
            write.table(out,file=filename,quote=FALSE,row.names=FALSE,col.names=TRUE)
        } else if (format_out=="csv") {
            cat("\n... store output as .csv file ...")
            write.csv(out,file=filename,quote=FALSE,row.names=FALSE)
        } else if (format_out=="rds") {
            cat("\n... store output as .rds file ...")
            saveRDS(out,file=filename)
        #} else if (format_out=="nc" | format_out=="netcdf") {
        #   #see separate function in data_handling directory: the storage as netcdf is not available here, since installing the ncdf4 package sometimes causes problems, but the respective function ECprocessing_nc can be found in the directory data_handling
        } else {
            warning("You chose an output format that is not available by default in this function. But you can store the returned data frame in the desired format yourself.")
        }
    }
    #write metadata file
    if (meta) {
        meta=paste0("--------------------------------------------------\nEddy-covariance post-processing with Reddy package\n--------------------------------------------------
             \ndate: ",format(systime,"%F %T",tz="utc")," UTC",
            "\noutput filename: ", filename,
            "\ntime resolution of input data: ", time_resolution, " s",
            "\naveraging time: ", time_averaging, " min",
            "\ndo_h2o: ", do_h2o, " (dry mole fraction, mmol/mol)",
            "\ndo_co2: ", do_co2, " (dry mole fraction, umol/mol)",
            "\ndo_ch4: ", do_ch4, " (density, mg/m^3)",
            "\npressure: ", pressure, " Pa",
            "\ndo_despiking: ", do_despiking,
            "\ndo_detrending: ", do_detrending,
            "\ndo_double_rotation: ", do_double_rotation,
            #"\ndo_planar_fit: ", do_planar_fit,
            "\ndo_flagging: ", do_flagging,
            "\ndo_SNDcorrection: ", do_SNDcorrection,
            "\ndo_WPLcorrection (CH4 only): ", do_WPLcorrection
        )
        cat(paste0("\n\n",meta,"\n\n"))
        if (store==TRUE) writeLines(meta,file.path(dirname(filename),paste0("metadata_ec-processing_Reddy_",systime_string,".txt")))
    }
    return(out)
}


#' Apply quality control on high-frequency data (e.g. as post-processing for MRD or quadrant analysis)
#'
#'@description Applies quality control and rotation to high-frequency data (and outputs the high-frequency data). The gas data are only despiked/detrended and returned in the units of the input (see \code{?EC_processing_realtime}: H2O in mmol/mol and CO2 in umol/mol dry mole fraction, CH4 density in mg/m^3 are assumed for the default despiking bounds).
#'@param u u-wind [m/s] (sonic)
#'@param v v-wind [m/s] (sonic)
#'@param w w-wind [m/s] (sonic)
#'@param temp temperature [K] (sonic)
#'@param h2o H2O dry mole fraction [mmol/mol] (gas analyzer, optional)
#'@param co2 CO2 dry mole fraction [umol/mol] (gas analyzer, optional)
#'@param ch4 CH4 density [mg/m^3] (gas analyzer, optional)
#'@param do_despiking logical, should the data be despiked? default \code{TRUE}
#'@param despike_u vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_u=c(-15,15,10,2,8)}
#'@param despike_v vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_v=c(-15,15,10,2,8)}
#'@param despike_w vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_w=c(-4,4,10,2,8)}
#'@param despike_temp vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_temp=c(230,300,10,2,8)}
#'@param despike_h2o as above for H2O [mmol/mol]. Default \code{despike_h2o=c(0,70,10,2,8)}, \code{NULL} for no despiking
#'@param despike_co2 as above for CO2 [umol/mol]. Default \code{despike_co2=c(300,600,10,4,10)}, \code{NULL} for no despiking
#'@param despike_ch4 as above for CH4 [mg/m^3]. Default \code{despike_ch4=c(0,12,10,2,8)}, \code{NULL} for no despiking
#'@param do_double_rotation logical, should the wind data be double rotated? default \code{TRUE}
#'@param do_planar_fit logical, should the data be rotated with planar fit? default \code{FALSE} (either double rotation or planar fit can be \code{TRUE})
#'@param do_detrending logical, should the data be linearly detrended (mean is kept)? default \code{FALSE}
#'
#'@importFrom pracma detrend
#'
#'@return list with the quality checked time series \code{u, v, w, Ts} (and \code{h2o, co2, ch4} if given), each of the same length as the input
#'@export
#'
#'
apply_quality_control = function(u,v,w,temp,h2o=NULL,co2=NULL,ch4=NULL,
    do_despiking=TRUE,despike_u=c(-15,15,10,2,8),despike_v=c(-15,15,10,2,8),despike_w=c(-4,4,10,2,8),despike_temp=c(230,300,10,2,8),despike_h2o=c(0,70,10,2,8),despike_co2=c(300,600,10,4,10),despike_ch4=c(0,12,10,2,8),
    do_double_rotation=TRUE,
    do_planar_fit=FALSE,
    do_detrending=FALSE
    ) {
    #given data
    do_h2o=!(is.null(h2o))
    do_co2=!(is.null(co2))
    do_ch4=!(is.null(ch4))
    if (do_double_rotation==TRUE & do_planar_fit==TRUE) stop("Either double rotation or planar fit can be applied, not both.")
    #despiking
    if (do_despiking==TRUE) {
        cat("\n... do despiking ...")
        u=despiking(u,c(despike_u[1],despike_u[2]),despike_u[3],despike_u[4],despike_u[5],remove_block=FALSE)
        v=despiking(v,c(despike_v[1],despike_v[2]),despike_v[3],despike_v[4],despike_v[5],remove_block=FALSE)
        w=despiking(w,c(despike_w[1],despike_w[2]),despike_w[3],despike_w[4],despike_w[5],remove_block=FALSE)
        temp=despiking(temp,c(despike_temp[1],despike_temp[2]),despike_temp[3],despike_temp[4],despike_temp[5],remove_block=FALSE)
        if (do_h2o & !is.null(despike_h2o)) h2o=despiking(h2o,c(despike_h2o[1],despike_h2o[2]),despike_h2o[3],despike_h2o[4],despike_h2o[5],remove_block=FALSE)
        if (do_co2 & !is.null(despike_co2)) co2=despiking(co2,c(despike_co2[1],despike_co2[2]),despike_co2[3],despike_co2[4],despike_co2[5],remove_block=FALSE)
        if (do_ch4 & !is.null(despike_ch4)) ch4=despiking(ch4,c(despike_ch4[1],despike_ch4[2]),despike_ch4[3],despike_ch4[4],despike_ch4[5],remove_block=FALSE)
    }
    #rotation
    if (do_double_rotation == TRUE) {
        wind_rotated=rotate_double(u,v,w)
        u=wind_rotated$u
        v=wind_rotated$v
        w=wind_rotated$w
    }
    if (do_planar_fit == TRUE) {
        wind_rotated=rotate_planar(u,v,w)
        u=wind_rotated$u
        v=wind_rotated$v
        w=wind_rotated$w    
    }
    #detrending
    if (do_detrending == TRUE) {
        u=detrend_keep_mean(u)
        v=detrend_keep_mean(v)
        w=detrend_keep_mean(w)
        temp=detrend_keep_mean(temp)
        if (do_h2o) h2o=detrend_keep_mean(h2o)
        if (do_co2) co2=detrend_keep_mean(co2)
        if (do_ch4) ch4=detrend_keep_mean(ch4)
    }
    #------------------------------------------------
    # prepare return 
    out=list(u=u,v=v,w=w,Ts=temp)
    if(do_h2o) out$h2o=h2o
    if(do_co2) out$co2=co2
    if(do_ch4) out$ch4=ch4
    return(out)
}


########################################################3

#' Eddy-covariance post-processing of one data file (one averaging interval)
#'
#'@description An example for an eddy-covariance post-processing routine utilizing the functions from ec_processing.R, applied to one file/interval. Units of the gas data as in \code{EC_processing_realtime}: H2O and CO2 as \bold{dry mole fractions} (mmol/mol and umol/mol, no WPL correction), CH4 as \bold{density} (mg/m^3, WPL corrected by default). Fluxes: sensible and latent heat flux in W/m^2, CO2 flux in umol/(m^2 s), CH4 flux in mg/(m^2 s). Nothing is stored by this function.
#'@param u u-wind [m/s] (sonic)
#'@param v v-wind [m/s] (sonic)
#'@param w w-wind [m/s] (sonic)
#'@param temp sonic temperature [K] (sonic)
#'@param h2o H2O dry mole fraction [mmol/mol] (gas analyzer, optional)
#'@param co2 CO2 dry mole fraction [umol/mol] (gas analyzer, optional)
#'@param ch4 CH4 density [mg/m^3] (gas analyzer, optional)
#'@param measurement_height measurement height [m], only used for calculation of the stability parameter \code{zeta}
#'@param do_despiking logical, should the data be despiked? default \code{TRUE}
#'@param despike_u vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_u=c(-15,15,10,2,8)}
#'@param despike_v vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_v=c(-15,15,10,2,8)}
#'@param despike_w vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_w=c(-4,4,10,2,8)}
#'@param despike_temp vector containing 5 elements: lower and upper bound, MAD factor, threshold skewness, threshold kurtosis. Details see \code{?despiking}. Default \code{despike_temp=c(230,300,10,2,8)}
#'@param despike_h2o as above for H2O [mmol/mol]. Default \code{despike_h2o=c(0,70,10,2,8)}, \code{NULL} for no despiking
#'@param despike_co2 as above for CO2 [umol/mol]. Default \code{despike_co2=c(300,600,10,4,10)}, \code{NULL} for no despiking
#'@param despike_ch4 as above for CH4 [mg/m^3]. Default \code{despike_ch4=c(0,12,10,2,8)}, \code{NULL} for no despiking
#'@param do_detrending logical, should the data be linearly detrended (mean is kept)? default \code{FALSE}
#'@param do_double_rotation logical, should the wind data be double rotated? default \code{TRUE}
#'@param do_flagging logical, should the data be flagged? default \code{TRUE}, i.e. several flags are calculated, but no data is removed, can be used for quality analysis. The vertical velocity flag \code{flag_w} is based on the mean vertical velocity before rotation.
#'@param dir_blocked vector containing 2 elements: wind directions blocked through mast or tower, used in flow distortion flag only, default \code{NULL} (no blocked sector, the flag is then 0)
#'@param do_SNDcorrection logical, should SND correction be applied to the buoyancy flux? default \code{TRUE}
#'@param A constant used in SND correction, default \code{A=7/8} for CSAT3 sonic
#'@param B constant used in SND correction, default \code{B=7/8} for CSAT3 sonic
#'@param do_WPLcorrection logical, should the WPL correction be applied to the CH4 density flux? default \code{TRUE}. H2O and CO2 are dry mole fractions and are never WPL corrected.
#'@param do_shift2maxccf logical, should the time series be shifted to maximize their cross-correlation? default \code{TRUE}
#'@param maxlag maximum lag used in \code{shift2maxccf()} [number of samples], default 20 (i.e. 1 s when sampling in 20 Hz)
#'@param pressure air pressure [Pa] used for the conversion to air densities, default \code{101325}
#'@param nsub_stationarity length of the sub-intervals [number of samples] for the stationarity flag, default \code{NULL} for 1/6 of the data
#'
#'@importFrom pracma detrend
#'
#'@return data frame (one row) of post-processed eddy-covariance data
#'@export
#'
#'
EC_processing_per_file = function(u,v,w,temp,h2o=NULL,co2=NULL,ch4=NULL,
    measurement_height=1, #m
    do_despiking=TRUE,despike_u=c(-15,15,10,2,8),despike_v=c(-15,15,10,2,8),despike_w=c(-4,4,10,2,8),despike_temp=c(230,300,10,2,8),despike_h2o=c(0,70,10,2,8),despike_co2=c(300,600,10,4,10),despike_ch4=c(0,12,10,2,8),
    do_detrending=FALSE,
    do_double_rotation=TRUE,
    do_flagging=TRUE, dir_blocked=NULL,
    do_SNDcorrection=TRUE,A=7/8,B=7/8,
    do_WPLcorrection=TRUE,
    do_shift2maxccf=TRUE,maxlag=20,
    pressure=101325, #Pa
    nsub_stationarity=NULL
    ) {
    #given data
    do_h2o=!(is.null(h2o))
    do_co2=!(is.null(co2))
    do_ch4=!(is.null(ch4))
    if (is.null(nsub_stationarity)) nsub_stationarity=length(u)%/%6
    #prepare output data
    cat("\n... allocate storage for output data ...")
    column_names=c("u_mean","v_mean","w_mean","Ts_mean","h2o_mean","co2_mean","ch4_mean",
                    "u_sd","v_sd","w_sd","Ts_sd","h2o_sd","co2_sd","ch4_sd",
                    "wd","ws",
                    "tke","ustar","L","zeta",
                    "cov_uw","cov_vw","cov_uv","cov_wTs","cov_vTs","cov_h2ow","cov_co2w","cov_ch4w",
                    "cov_wT_snd",
                    "sh","lh","co2_flux","ch4_flux",
                    "flag_all","flag_stationarity","flag_distortion","flag_w","flag_itc",
                    "rotation_angle1","rotation_angle2",
                    "nr_spikes_u","nr_spikes_v","nr_spikes_w","nr_spikes_Ts","nr_spikes_h2o","nr_spikes_co2","nr_spikes_ch4",
                    "ampl_res_u","ampl_res_v","ampl_res_w","ampl_res_Ts","ampl_res_h2o","ampl_res_co2","ampl_res_ch4")
    out=array(NA,dim=c(1,length(column_names)))
    out=as.data.frame(out)
    colnames(out)=column_names
    #despiking (spikes are counted before they are removed)
    if (do_despiking==TRUE) {
        cat("\n... do despiking ...")
        out$nr_spikes_u=count_spikes(u,c(despike_u[1],despike_u[2]))
        out$nr_spikes_v=count_spikes(v,c(despike_v[1],despike_v[2]))
        out$nr_spikes_w=count_spikes(w,c(despike_w[1],despike_w[2]))
        out$nr_spikes_Ts=count_spikes(temp,c(despike_temp[1],despike_temp[2]))
        if (do_h2o & !is.null(despike_h2o)) out$nr_spikes_h2o=count_spikes(h2o,c(despike_h2o[1],despike_h2o[2]))
        if (do_co2 & !is.null(despike_co2)) out$nr_spikes_co2=count_spikes(co2,c(despike_co2[1],despike_co2[2]))
        if (do_ch4 & !is.null(despike_ch4)) out$nr_spikes_ch4=count_spikes(ch4,c(despike_ch4[1],despike_ch4[2]))
        u=despiking(u,c(despike_u[1],despike_u[2]),despike_u[3],despike_u[4],despike_u[5],remove_block=FALSE)
        v=despiking(v,c(despike_v[1],despike_v[2]),despike_v[3],despike_v[4],despike_v[5],remove_block=FALSE)
        w=despiking(w,c(despike_w[1],despike_w[2]),despike_w[3],despike_w[4],despike_w[5],remove_block=FALSE)
        temp=despiking(temp,c(despike_temp[1],despike_temp[2]),despike_temp[3],despike_temp[4],despike_temp[5],remove_block=FALSE)
        if (do_h2o & !is.null(despike_h2o)) h2o=despiking(h2o,c(despike_h2o[1],despike_h2o[2]),despike_h2o[3],despike_h2o[4],despike_h2o[5],remove_block=FALSE)
        if (do_co2 & !is.null(despike_co2)) co2=despiking(co2,c(despike_co2[1],despike_co2[2]),despike_co2[3],despike_co2[4],despike_co2[5],remove_block=FALSE)
        if (do_ch4 & !is.null(despike_ch4)) ch4=despiking(ch4,c(despike_ch4[1],despike_ch4[2]),despike_ch4[3],despike_ch4[4],despike_ch4[5],remove_block=FALSE)
    }
    #amplitude resolution
    ampl_res=function(x) get_amplitude_resolution(x[!is.na(x)])
    out$ampl_res_u=ampl_res(u)
    out$ampl_res_v=ampl_res(v)
    out$ampl_res_w=ampl_res(w)
    out$ampl_res_Ts=ampl_res(temp)
    if (do_h2o) out$ampl_res_h2o=ampl_res(h2o)
    if (do_co2) out$ampl_res_co2=ampl_res(co2)
    if (do_ch4) out$ampl_res_ch4=ampl_res(ch4)
    #wind (before rotation, assumes that the sonic is oriented towards north as indicated on the instrument)
    out$ws=mean(calc_windspeed(u,v),na.rm=TRUE)
    out$wd=calc_circular_mean(calc_windDirection(u,v))
    w_mean_raw=mean(w,na.rm=TRUE) #mean vertical velocity before rotation
    if (do_flagging) out$flag_distortion=if (is.null(dir_blocked)) 0 else flag_distortion(u,v,dir_blocked)
    #double rotation
    if (do_double_rotation==TRUE) {
        wind_rotated=rotate_double(u,v,w)
        out$rotation_angle1=wind_rotated$theta
        out$rotation_angle2=wind_rotated$phi
        u=wind_rotated$u
        v=wind_rotated$v
        w=wind_rotated$w
    } 
    #flagging: stationarity
    if (do_flagging) out$flag_stationarity=flag_stationarity(temp,w,nsub=nsub_stationarity)
    #detrending
    if (do_detrending == TRUE) {
        u=detrend_keep_mean(u)
        v=detrend_keep_mean(v)
        w=detrend_keep_mean(w)
        temp=detrend_keep_mean(temp)
        if (do_h2o) h2o=detrend_keep_mean(h2o)
        if (do_co2) co2=detrend_keep_mean(co2)
        if (do_ch4) ch4=detrend_keep_mean(ch4)
    }
    #averaging
    cat("\n... do time averaging ...")
    out$u_mean=mean(u,na.rm=T)
    out$u_sd=sd(u,na.rm=T)
    out$v_mean=mean(v,na.rm=T)
    out$v_sd=sd(v,na.rm=T)
    out$w_mean=mean(w,na.rm=T)
    out$w_sd=sd(w,na.rm=T)
    out$Ts_mean=mean(temp,na.rm=T)
    out$Ts_sd=sd(temp,na.rm=T)
    if (do_h2o) {
        out$h2o_mean=mean(h2o,na.rm=T)
        out$h2o_sd=sd(h2o,na.rm=T)
    }
    if (do_co2) {
        out$co2_mean=mean(co2,na.rm=T)
        out$co2_sd=sd(co2,na.rm=T)
    }
    if (do_ch4) {
        out$ch4_mean=mean(ch4,na.rm=T)
        out$ch4_sd=sd(ch4,na.rm=T)
    }
    #flux calculation
    cat("\n... do flux calculation ...")
    if (do_shift2maxccf==TRUE) {
        cov_shifted=function(x,y) {
            shifted=shift2maxccf(x,y,maxlag=maxlag)
            return(cov(shifted$var1_shifted,shifted$var2_shifted,use="pairwise.complete.obs"))
        }
        out$cov_uw=cov_shifted(u,w)
        out$cov_uv=cov_shifted(u,v)
        out$cov_vw=cov_shifted(v,w)
        out$cov_wTs=cov_shifted(temp,w)
        out$cov_vTs=cov_shifted(temp,v)
        if (do_h2o) out$cov_h2ow=cov_shifted(h2o,w)
        if (do_co2) out$cov_co2w=cov_shifted(co2,w)
        if (do_ch4) out$cov_ch4w=cov_shifted(ch4,w)
    } else {
        out$cov_uw=cov(u,w,use="pairwise.complete.obs")
        out$cov_uv=cov(u,v,use="pairwise.complete.obs")
        out$cov_vw=cov(v,w,use="pairwise.complete.obs")
        out$cov_wTs=cov(w,temp,use="pairwise.complete.obs")
        out$cov_vTs=cov(v,temp,use="pairwise.complete.obs")
        if (do_h2o) out$cov_h2ow=cov(h2o,w,use="pairwise.complete.obs")
        if (do_co2) out$cov_co2w=cov(co2,w,use="pairwise.complete.obs")
        if (do_ch4) out$cov_ch4w=cov(ch4,w,use="pairwise.complete.obs")
    }
    fluxes=calc_ec_fluxes(out,do_h2o,do_co2,do_ch4,pressure,do_SNDcorrection,do_WPLcorrection,A,B)
    out=fluxes$out
    #calculate turbulence statistics
    out$tke=calc_tke(out$u_sd,out$v_sd,out$w_sd)
    out$ustar=calc_ustar(out$cov_uw,out$cov_vw)
    out$L=calc_L(out$ustar,fluxes$Tv,fluxes$cov_wTb)
    out$zeta=calc_zeta(measurement_height,out$L)
    #flagging: the other flags
    if (do_flagging==TRUE) {
        out$flag_itc=flag_most(out$w_sd,out$ustar,out$zeta)
        out$flag_w=flag_w(w_mean_raw)
        out$flag_all=pmax(out$flag_stationarity,out$flag_distortion,out$flag_itc,out$flag_w,na.rm=TRUE)
    }
    return(out)
}
