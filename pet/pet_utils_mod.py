'''
######################################################################
## BUREAU OF METEOROLOGY
## AUSTRALIAN CLIMATE SERVICE
## DROUGHT HAZARD TEAM
##
## DATE:         March-2025
## SCRIPT:       pet_utils.py
## AUTHOR:       david.hoffmann@bom.gov.au
##
## PURPOSE:      Core functions and dictionaries for calculating PET.
##               Ref: Allen et al 2005: https://www.mesonet.org/images/site/ASCE_Evapotranspiration_Formula.pdf
##
######################################################################
'''
import numpy as np
import time
import os
import pandas as pd
import datetime
import cf_units as unit
import matplotlib as plt
import sys
import xarray as xr
import math

sys.path.append('/home/565/dh4185/mn51-dh4185/repos_collab/dataset_finder/')
from dataset_finder import *

def normalize_daily_time(da):
    """
    Normalize time coordinate to daily resolution by removing time-of-day.
    Works for CFTimeIndex, pandas DatetimeIndex, and object time arrays.
    """
    time = da.time

    # CFTimeIndex (common for climate model output)
    if isinstance(time.to_index(), xr.coding.cftimeindex.CFTimeIndex):
        new_time = [
            t.replace(hour=0, minute=0, second=0, microsecond=0)
            for t in time.values
        ]

    # pandas DatetimeIndex
    else:
        new_time = time.to_index().floor("D")

    return da.assign_coords(time=("time", new_time))


def get_file_wrapper(variable, bcIO):
    file = get_datasets(bcIO, 
                        rcm = _rcm,
                        gcm= _gcm,
                        mdl_run = run,
                        scenario = scenario,
                        org = institute,
                        bc_org = _bc_org, #f"{None if bcIO == 'ACS_DD' else _bc_org}",
                        bc = _bc_method, #f"{None if bcIO == 'ACS_DD' else _bc_method}",
                        ref = _bc_source, #f"{None if bcIO == 'ACS_DD' else _bc_source}",
                        timescale = "day",
                        year = year_range(year,year)).select(var = variable,exact_match=True).get_files()
    if len(file) > 1 and "BARRA" not in _rcm:
        print("Multiple files detected! Check compatibility.")
        for f in file:
            print(f)
    elif len(file) > 1 and "BARRA" in _rcm:
        print(f"Multiple files detected for {_rcm}. Reading them.")
        for f in file:
            print(f)
        return file
    elif len(file) == 0:
        print(f"No files found for {variable} from {institute} {_gcm} {_rcm} {run} with {_bc_org} {_bc_method} {_bc_source} for {year}.")
    else:
        print(file)
        return file[0]


def extraTerrRadiation(tasmax, lat_name='lat'):
    # Day of year
    jday = rsds['time'].dt.dayofyear.rename({'time': 'day'})
    jday = jday.assign_coords(day=rsds['time'].dt.dayofyear.values)
      
    # Declination, decl [rad] = f(pi [-], jday [-])
    # Allen et al 2005 equation 51 solar declination
    decl = 0.409 * np.sin((2. * np.pi * jday / 365) - 1.39)
        
    # Sunset hour angle, ws [rad] = f(Lat [rad], decl [rad])
    # Allen et al 2005 equation 59 - is this correct? should it be tan of lat???
    Lat_rad = np.deg2rad(tasmax['lat'])
    arg = -np.tan(Lat_rad) * np.tan(decl)
    arg = arg.clip(-1.0, 1.0)
    ws = np.arccos(arg)
        
    # Inverse relative distance of earth from sun, dr [-] = f(pi [-], jday [-]), Allen et al 2005 equation 50
    dr = 1. + 0.033 * np.cos(2. * np.pi * jday / 365)

    # Solar constant, Gsc [MJ/m2/hour]
    # 1.366 kW m^-2 * 1000 = 1366 W m^-2 = 1366 J s^-1 m^-2 * 10e6 * 3600 s hr^-1 = 4.9176 MJ m^-2 hr^-1
    Gsc = 4.92

    # Extra-terrestrial (TOA) SW radiation, Ra [MJ/m2/day] = f(Gsc [MJ/m2/hour],
    # dr [-], ws [rad], Lat [rad], decl [rad]), Allen et al 2005 equation 48. SW solar radiation in the absence of an atmosphere. Well-behaved function of the day of the year, time of day, lat and lon.
    Ra = ((24. / np.pi) * Gsc * dr * (ws * np.sin(Lat_rad) * np.sin(decl) + np.cos(Lat_rad) * np.cos(decl) * np.sin(ws)))
    Ra = Ra.rename({'day': 'time'}) if 'day' in Ra.dims else Ra
    Ra = Ra.assign_coords(time=tasmax['time'])

    return Ra

def netRadiation(rsds, elev, tasmax, tasmin, ea, lat_name='lat'):
    # Net SW radiation downward, Rns [MJ/m2/day] = f(alb [-], Rs [MJ/m2/day]), Allen et al 2005 equaton 43
    # Albedo of reference crop, alb [-]
    # Allen et al 205 equation 43 - constant value for daily and hourly.
    alb = 0.23

    # Stefan-Boltzmann constant, sigma [MJ/K4/m2/day]
    # SB constant = 5.67*10^-8 J s^-1 m^-2 K^-4 J->J * 10e6 * 86400 s day^-1 = 4.8988 MJ K^-4 m^-2 day^-1
    # Allen et al 2005 equation 44 sigma = 2.42 * 10^-10 MJ K^-4 m^-2 h^-1
    sigma = 4.901e-9

    jday = rsds['time'].dt.dayofyear.rename({'time': 'day'})
    jday = jday.assign_coords(day=rsds['time'].dt.dayofyear.values)
    
    # Downwelling SW radiation Rs [MJ/m2/day] = f(rsds [W/m2])
    # 24 hrs/day * 60 mins/hr * 60 sec/min = 86400 sec/day
    # rsds  = W m^-2 = J m^-2 s^-1 * 86400 / 1e6 s day^-1 J^-1 = J m^-2 day^-1
    Rs = (rsds * 86400. / 1.e6)
    Rns = (1. - alb) * Rs
                
    # Declination, decl [rad] = f(pi [-], jday [-])
    # Allen et al 2005 equation 51 solar declination
    decl = 0.409 * np.sin((2. * np.pi * jday / 365) - 1.39)
        
    # Sunset hour angle, ws [rad] = f(Lat [rad], decl [rad])
    # Allen et al 2005 equation 59 - is this correct? should it be tan of lat???
    Lat_rad = np.deg2rad(tasmax['lat'])
    arg = -np.tan(Lat_rad) * np.tan(decl)
    arg = arg.clip(-1.0, 1.0)
    ws = np.arccos(arg)
        
    # Inverse relative distance of earth from sun, dr [-] = f(pi [-], jday [-]), Allen et al 2005 equation 50
    dr = 1. + 0.033 * np.cos(2. * np.pi * jday / 365)

    # Solar constant, Gsc [J/m2/hour]
    # 1.366 kW m^-2 * 1000 = 1366 W m^-2 = 1366 J s^-1 m^-2 * 3600 s hr^-1 = 4.9176 J m^-2 hr^-1
    Gsc = 4.92

    # Extra-terrestrial (TOA) SW radiation, Ra [J/m2/day] = f(Gsc [J/m2/hour],
    # dr [-], ws [rad], Lat [rad], decl [rad]), Allen et al 2005 equation 48. SW solar radiation in the absence of an atmosphere. Well-behaved function of the day of the year, time of day, lat and lon.
    Ra = ((24. / np.pi) * Gsc * dr * (ws * np.sin(Lat_rad) * np.sin(decl) + np.cos(Lat_rad) * np.cos(decl) * np.sin(ws)))
    
    # Clear-sky SW radiation at surface, Rso [J/m2/day] = f(Ra [J/m2/day], Elev [m]), Allen et al 2005 equation 47
    Rso = Ra * (0.75 + 2e-5 * elev)
    
    # Relative shortwave radiation, RsRso = f(Rs [J/m2/day], Rso [J/m2/day])
    # Allen et al 2005 limited to between 0.3 and 1.0
    # Resolve misaligned units 'day' and 'time'. Align Rso using the 'time' dimension from Rs.
    Rso = Rso.rename({'day':'time'})
    Rso_al = Rso.reindex_like(Rs)
    
    # Perform the computation of RsRso
    Rso_safe = Rso_al.where(Rso_al > 0, np.nan)
    RsRso = (Rs / Rso_safe).fillna(0.0)
    
    # Clip values between 0.3 and 1.0
    RsRso = RsRso.clip(min=0.3, max=1.0)

    # Cloudiness function, fcd [-] = f(swratio [-]), See Allen et al 2005 equation 17/1 - limited to between 0.05 and 1.0, dimensionless
    fcd = 1.35 * RsRso - 0.35
    # Clip values between 0.05 and 1.0
    fcd = fcd.clip(min=0.05, max=1.0)
        
    # Net LW radiation upward, Rnl [MJ/m2/day] = f(sigma [MJ/K4/m2/day],
    # fcd [-], ea [Pa], Tmx [degC], Tmn [degC])
    # Net LW radiation is the difference between the LW radiation radiated upward from the standardised surface and LW radiation radiated downward from the atmospere. This method was introduced by Brunt (1932, 1952) and uses near surface vapour pressure to predict net surface emissivity. Allen et al 2005 equation 17
    Rnl = sigma * fcd * (0.34 - 0.14 * ea**0.5) * (0.5 * ((tasmax+273.16)**4. + (tasmin+273.16)**4.))
    
    # Net radiation, Rn [MJ/m2/day] = f(Rns [MJ/m2/day], Rnl [MJ/m2/day])
    # Allen et al 2005 equation 42
    Rn = Rns - Rnl
    return Rn
    
def wind2m(sfcWind,scaling_factor="log_wind"):
    # Wind speed at 2 m, u2 [m/sec] = f(sfcWind [m/sec])
    if scaling_factor == "factor":
        # Use scaling factors from gridded roughness map for Australia based on observational station data (Zhang et al., 2022) to convert 10m wind speed datasets to 2m
        idir = '/g/data/mn51/projects/work_package_4/climate_hazard_indices/drought/'
        scaling_factor = xr.open_dataset(f'{idir}ratio_10mto2m_AUST-05i.nc').ratio
        u2 = sfcWind * scaling_factor
    elif scaling_factor == "log_wind":
        # Log wind profile to 2 m from 10 m uses Allen et al 2005 equation 33, which is for wind measurements taken above a short grass or similar surface. Eqn B.14 in Appendix B is given for wind measured above alfalfa or similar vegetation having about 0.5 m height. Wind speed data collected above 2m are acceptable for use following adjustment to 2 m, and may be preferred if vegetation commonly exceeds 0.5 m. Measurement at a greater height reduces the influence of the taller vegetation.
        u2 = sfcWind * 4.87 / np.log(67.8 * 10. - 5.42) 
    return u2


def meanVar(varmax,varmin):        
    # Air temperature at 2 m, T [degC] = f(Tmx [degC], Tmn [degC])
    # This gives approximation of daily mean 2 m T. As stated by Allen et al 2005, this is the preferred method to calculate the mean, rather than an average of hourly T measurements, to provide consistency across all data sets.
    varmean = (varmax + varmin) / 2.
    
    return varmean

def satVapourPressure(tasmax=None, tasmin=None, tas=None):
    # Saturated vapor pressure, esat [kPa] = f(Tmx [degC], Tmn [degC])
    # See Chapter 3 - Meteorological Data for formulae, Allen 2005, Equations 6 and 7
    if tasmax is not None and tasmin is not None:
        e0_tmax = 0.6108 * np.exp(17.27 * tasmax / (tasmax + 237.3))
        e0_tmin = 0.6108 * np.exp(17.27 * tasmin / (tasmin + 237.3))
        esat = (e0_tmax + e0_tmin) / 2.0
    elif tas is not None:
        esat = 0.6108 * np.exp(17.27 * tas / (tas + 237.3))
    else:
        raise ValueError("Provide either (tasmax and tasmin) or tas")
    return esat

def actVapourPressure(esat, psl=None, huss=None, hurs=None, hursmax=None, hursmin=None, tasmax=None, tasmin=None):
    # Check that either 'hurs' is provided or both 'psl' and 'huss' are provided
    # if (hurs is None and (psl is None or huss is None)):
    #     raise ValueError("Provide either 'hurs', or both 'psl' and 'huss'.")

    if hurs is not None:
        hurs_al = hurs.reindex_like(esat)
        ea = (hurs_al / 100.0) * esat # Convert hurs from percentage to fraction and calculate ea

    elif (hursmax is not None) and (hursmin is not None):
        hursmax_al = hursmax.reindex_like(tasmin)
        hursmin_al = hursmin.reindex_like(tasmax)
        e0_tmin = satVapourPressure(tas=tasmin)
        e0_tmax = satVapourPressure(tas=tasmax)
        ea = 0.5 * (e0_tmin * (hursmax_al / 100.0) + e0_tmax * (hursmin_al / 100.0))
        
    elif (psl is not None) and (huss is not None):
        # Specific humidity at 2 m (huss)
        w = huss / (1. - huss)
        psl_kPa = psl/1000
        # Actual vapor pressure (ea) = f(psl [Pa], w [kg/kg])
        ea = (psl_kPa * w) / (0.622 + w)  # Convert psl from Pa to kPa

    else:
        raise ValueError("Provide hurs OR (hursmax and hursmin) OR (psl and huss)")
        
    # Clip ea values to below or equal to esat
    ea = ea.clip(max=esat)
    
    return ea 

def calculate_FAO56_pmpet(Rn,t,u2,esat,ea,ps,crop,co2=None):
    # Cn: numerator crop constant [K.m.s3/(kg.day)]
    Cn = 1600 if crop == 'tall' else 900
    # Cd: denominator crop constant [s/m]
    Cd = 0.38 if crop == 'tall' else 0.34
    
    # Define physical parameter constants:
    # See Allen at el 2005 for details of the parameters needed for this calculation
    print("Files read. Start calculation...")
        
    # Psychometric constant, gamma [Pa/degC] = f(Pa [kPa])
    gamma = 0.000665 * ps * 10**(-3)

    # Ground heat flux, G [MJ/m2/day], assumed to be zero at the daily time-step
    G = 0.
        
    # Slope of the saturated vapor pressure curve at T,
    # delta [kPa/degC] = f(T [degC])
    # See Chapter 3 - Meteorological Data for formulae, Allen 2005, Equation 5    
    delta = 2503. * np.exp(17.27 * t / (t + 237.3)) / (t + 237.3)**2.

    # ASCE-EWRI ET0 [mm/day] = f(0.408 [mm.m2/J], delta [kPa/K],
    # gamma [Pa/K], u2 [m/sec], Rn [J/m2/day], G [J/m2/day], T [degC],
    # esat [Pa], ea [Pa], Cn_alf [K.mm.sec3/Mg/day], Cd_alf [sec/m])
    if co2 is not None:
        Cd_eff = Cd + 0.00024 * (co2 - 300.0)
    else:
        Cd_eff = Cd
        
    ET0 = (0.408 * delta * (Rn - G) + gamma * (Cn / (t + 273.)) * u2 * (esat - ea)) / (delta + gamma * (1.0 + Cd_eff * u2))

    # Attributes
    ET0.attrs['units'] = 'mm day-1'
    ET0.attrs['long_name'] = f"FAO-56 {crop} reference crop ET [mm/day]"
    
    # List of coordinates to drop    
    coords_to_drop = ['height', 'crs', 'level_height', 'model_level_number', 'sigma']
    # Drop coordinates only if they are present in the dataset
    ET0 = ET0.drop([coord for coord in coords_to_drop if coord in ET0.coords]).rename('ET0').to_dataset()
        
    return ET0

def convertTemperature(temp):
    if temp.attrs['units'] not in ('degC', 'K'):
        raise ValueError("The 'unit' argument for tasmax and tasmin is neither 'C' (Celsius) or 'K' (Kelvin).")
    if temp.attrs['units'] == 'K':
        temp = temp - 273.16
        temp.attrs['units'] = 'degC'
    return temp

def hargreaves_pet(tmin, tmax, tmean, ra):
    """
    Calculate Potential Evapotranspiration (PET) using the Hargreaves equation.

    Parameters:
    -----------
    tmin : float or array-like
        Minimum temperature (°C)
    tmax : float or array-like
        Maximum temperature (°C)
    tmean : float or array-like
        Mean temperature (°C)
    ra : float or array-like
        Extraterrestrial radiation (MJ/m²/day)

    Returns:
    --------
    pet : float or array-like
        Potential Evapotranspiration (mm/day)
    """
    pet = 0.0023 * (tmean + 17.8) * ((tmax - tmin) ** 0.5) * ra
    pet.attrs['units'] = 'mm'
    pet.attrs['long_name'] = 'Temperature-based Hargraves PET [mm/day]'
    return pet.rename('pet_hargraves').to_dataset()


def get_file_paths(root_directory, file_extension,include=None,exclude=None):
    '''
    Collects files names recursively and uses file extension and list of custom terms to narrow search.
    In:
        root_directory: string of directory pointing to the desired files
        file_extension: Usually .nc
        include: list of strings to include in the search
        exclude: list of strings to exclude in the search

    Out:
        file_paths: list of file paths including files names.
    '''
    file_paths = []  # List to store file paths

    # Traverse through the directory structure recursively
    for root, directories, files in os.walk(root_directory):
        for filename in files:
            # Check if the file has the desired file extension
            if filename.endswith(file_extension):
                # Construct the full path to the file by joining the directory path and file name
                file_path = os.path.join(root, filename)
                if include:
                    if all(term in filename for term in include):
                        if exclude:
                            if all (term not in filename for term in exclude):
                                file_paths.append(file_path)
                        else:
                            file_paths.append(file_path)
                else:
                    file_path = os.path.join(root, filename)
                    file_paths.append(file_path)

    return file_paths

def convert_sea_level_pressure_to_station_pressure(mslp_kpa, h_m):
    """Return the atmospheric station pressure in Pa given sea level pressure in hPa*10 and station elevation in m.
    https://www.weather.gov/media/epz/wxcalc/stationPressure.pdf
    https://www.weather.gov/media/epz/wxcalc/pressureConversion.pdf
    From Surendra's script
    """
    # # convert from kPa to inHg
    Pa_inHg = mslp_kpa * 0.29529983071445
    
    # # calculate station pressure according to formula from https://www.weather.gov/epz/wxcalc_stationpressure
    Pstn_inHg = Pa_inHg * ((288 - 0.0065*h_m)/288)**5.2561
    
    # # convert from inHg to Pa
    Pstn_kpa = 3.3863886666666714 * Pstn_inHg
    
    # Pstn_kpa = mslp_kpa *((288 - 0.0065*h_m)/288)**5.2561
    Pstn_kpa.attrs = mslp_kpa.attrs.copy()
    return Pstn_kpa
    
# Dictionary that contains the CMIP6 model metadata. 
data_source = {
    'ERA5':{'var_p':'tp', 'var_sm':'swvl{}', 'var_pet':'evspsblpot','var_lat':'lat','var_lon':'lon'},
    'AGCD':{'var_p':'precip', 'var_lat':'latitude','var_lon':'longitude'},
    'AWRA':{'var_sm':'s{}', 'var_pet':'e0','var_lat':'latitude','var_lon':'longitude'}, 
    'BARRA-R2':{'var_p':'pr', 'var_tasmax':'tasmax', 'var_tasmin':'tasmin','var_rsds':'rsds','var_wind':'sfcWind','var_pressure':'psl',
             'var_hursmax':'hursmax','var_hursmin':'hursmin','var_huss':'huss',
             'var_lat':'lat','var_lon':'lon',
             'var_orog':'orog'},
    'CMIP6':{'var_p':'pr', 'var_tasmax':'tasmax', 'var_tasmin':'tasmin','var_rsds':'rsds','var_wind':'sfcWind','var_pressure':'psl',
             'var_hursmax':'hursmax','var_hursmin':'hursmin','var_huss':'huss',
             'var_lat':'lat','var_lon':'lon',
             'var_orog':'orog',
             'ACCESS-CM2': {'variant-id':'r4i1p1f1', 'UQ-DEC':'CCAMoc-v2112'},
             'ACCESS-ESM1-5': {'variant-id':'r6i1p1f1', 'UQ-DEC':'CCAM-v2105'},
             'CMCC-ESM2': {'variant-id':'r1i1p1f1', 'UQ-DEC':'CCAM-v2105'}, 
             'CESM2':{'variant-id':'r11i1p1f1'},
             'CNRM-CM6-1-HR': {'variant-id':'r1i1p1f2', 'UQ-DEC':'CCAM-v2112'},
             'CNRM-ESM2-1': {'variant-id':'r1i1p1f2'},
             'EC-Earth3': {'variant-id':'r1i1p1f1', 'UQ-DEC':'CCAM-v2105'},
             'EC-Earth3-Veg': {'variant-id':'r1i1p1f1'},
             'FGOALS-g3': {'variant-id':'r4i1p1f1', 'UQ-DEC':'CCAM-v2105'},
             'GFDL-ESM4': {'variant-id':'r1i1p1f1', 'UQ-DEC':'CCAM-v2105'},
             'GISS-E2-1-G': {'variant-id':'r2i1p1f2', 'UQ-DEC':'CCAM-v2105'},
             'MPI-ESM1-2-HR': {'variant-id':'r1i1p1f1',}, 
             'MPI-ESM1-2-LR': {'variant-id':'r9i1p1f1', 'UQ-DEC':'CCAM-v2105'}, 
             'MRI-ESM2-0': {'variant-id':'r1i1p1f1', 'UQ-DEC':'CCAM-v2105'}, 
             'NorESM2-MM': {'variant-id':'r1i1p1f1', 'UQ-DEC':'CCAM-v2112'},
             'UKESM1-0-LL': {'variant-id':'r1i1p1f2'}
        }
    }

# Dictionary that contains GADI project file path bases for relevant datasets. 
file_paths = {'AGCD': "/g/data/zv2/agcd/v2-0-1/precip/total/r005/01month",
              'AWRA': "/g/data/iu04/australian-water-outlook/historical/v1/AWRALv7",
              'ERA5': "/g/data/zz93/era5-land/reanalysis/{}/{}", #variable #year
              'BARRA-R2':"/g/data/ia39/australian-climate-service/release/CORDEX/output-Adjust/CMIP6/bias-adjusted-input/AUST-05i/BOM/ERA5/historical/hres/BARRAR2/v1/{}/{}/{}/", #field #variable # version
              'BARPA-R': "/g/data/py18/BARPA/output/CMIP6/DD/AUS-15/BOM/{}/{}/{}/BARPA-R/v1-r1/mon/{}/v20231001", #model #hist/ssp #variantid #variable
              'CCAM-v2203-SN': "/g/data/hq89/CCAM/output/CMIP6/DD/AUS-10i/CSIRO/{}/{}/{}/CCAM-v2203-SN/v1-r1/mon/{}/v20231206", #model #hist/ssp #variantid #variable
              'NARCliM': "/g/data/zz63/NARCliM2-0/output/CMIP6/DD/AUS-18/NSW-Government/{}/{}/{}/{}/v1-r1/mon/{}/v20240312", #model #hist/ssp #variantid #NARCliM configuration #variable
              'UQ-DEC': "/g/data/ig45/QldFCP-2/output/CMIP6/DD/AUS-10i/UQ-DEC/{}/{}/{}/{}/v1-r1/mon/{}/v20240709", #model #hist/ssp #variantid #UQ-DEC downscaling RCM #variable
              'bias-correction': "/g/data/ia39/australian-climate-service/release/CORDEX/output-Adjust/CMIP6/bias-adjusted-{}/AUST-05i/{}/{}/{}/{}/{}/{}/{}/{}/{}" #output/input #RCM #model #hist/ssp #variantid #RCM #BCdetails #field #variable #version
             }



def load_target_variable(dataset_source, target_variable, RCM=None, model=None, ssp=None, bc=False, bc_method=None, bc_source= None):
    """
    Function to create dictionaries with tree structure of period/RCMs/models with relevant target variable grids as dictionary values.

    Parameters:
    - target_variable: string from ['var_p', 'var_sm', 'var_pet'] 
    - RCM: string from ['BARPA-R', 'CCAM-v2203-SN'] 
        (BARPA/CCAM RCM choice.)
    - model: string of relevant GCM 
        (CMIP6 Global Climate Model)
    - bc: string from ['input', 'output', 'raw'] 
        (string switch to access raw (hq89/py18/zz63/ig45) or bc input/output data (ia39)
    - bc_method: string from ['QME', MRNBC'] 
    - bc_source: string from ['AGCD', 'BARRA'] 
        (bias correction source)

    Returns:
    - output_xr: xarray of target variable for specified model and RCM
    """
    import xarray as xr
    import glob
    import logging
    (logging.getLogger('flox')).setLevel(logging.WARNING)

    if target_variable in ['var_wind','var_pressure','var_orog']:
        version = 'v20250311'
    else:
        version = 'v20241216'

    if target_variable == 'var_orog':
        field = 'fx'
    else:
        field = 'day'
    
    climstart = 1960
    climend = 2100
    data_source['CMIP6']['ACCESS-CM2']['variant-id']='r2i1p1f1' if RCM=='UQ-DEC' else data_source['CMIP6']['ACCESS-CM2']['variant-id']
    if dataset_source =='AGCD':
        climstart = 1901
        climend = 2022
        file_path_base = file_paths['AGCD']
        files = [file_path_base + "/agcd_v2-0-1_precip_total_r005_monthly_{}.nc".format(i) for i in range(climstart-1,climend+1)] 
    
    elif dataset_source =='BARRA-R2':
        files=[]
        climstart = 1960
        climend = 2022
        file_path_base = file_paths['BARRA-R2'].format(field,data_source[dataset_source][target_variable],version)
        print(file_path_base)
        for i in range(climstart,climend+1):
            files.extend(sorted(glob.glob("{}/*{}1231.nc".format(file_path_base, i))))
            
    elif dataset_source =='CMIP6' and bc == 'raw':
        file_path_base = file_paths[RCM]
        files=[]
        cmip6_hist = file_path_base.format(model,'historical',data_source['CMIP6'][model]['variant-id'], field, data_source['CMIP6'][target_variable],version)
        cmip6_ssp = file_path_base.format(model, ssp, data_source['CMIP6'][model]['variant-id'], field, data_source['CMIP6'][target_variable],version)
        for i in range(climstart,climend+1):
            files.extend(sorted(glob.glob("{}/*{}12.nc".format(cmip6_hist, i))))
            files.extend(sorted(glob.glob("{}/*{}12.nc".format(cmip6_ssp, i))))
        
    elif dataset_source =='CMIP6' and bc in ['input', 'output']:
        target_variable_key = data_source['CMIP6'][target_variable] if bc == 'input' else data_source['CMIP6'][target_variable]+'Adjust'
        file_path_base = file_paths['bias-correction']
        files=[]
        cmip6_hist = file_path_base.format(bc,\
                                            'CSIRO' if 'CCAM-v2203-SN' in RCM else 'NSW-Government' if 'NARCliM' in RCM else 'UQ-DEC' if 'CCAMoc-v2112' or 'CCAM-v2105' in RCM else 'BOM',\
                                            model,\
                                            'historical',\
                                            data_source['CMIP6'][model]['variant-id'],\
                                            data_source['CMIP6'][model][RCM] if RCM=='UQ-DEC' else RCM,\
                                            'v1-r1' if bc == 'input' else 'v1-r1-ACS-{}-{}-{}-2022'.format(bc_method, bc_source, '1960' if bc_source == 'AGCDv1' else '1980'),
                                            field,target_variable_key,version)
        cmip6_ssp = cmip6_hist.replace('historical', ssp)
        print(cmip6_hist,cmip6_ssp)

        if target_variable == 'var_orog':
            files.extend(sorted(glob.glob("{}/*".format(cmip6_hist))))
        else:
            for i in range(climstart,climend+1):
                files.extend(sorted(glob.glob("{}/*{}".format(cmip6_hist, str(i)+'12.nc' if bc == 'raw' else str(i)+'1231.nc'))))
                files.extend(sorted(glob.glob("{}/*{}".format(cmip6_ssp, str(i)+'12.nc' if bc == 'raw' else str(i)+'1231.nc'))))
    
    return files

def get_file_paths(root_directory, file_extension,include=None,exclude=None):
    '''
    Collects files names recursively and uses file extension and list of custom terms to narrow search.
    In:
        root_directory: string of directory pointing to the desired files
        file_extension: Usually .nc
        include: list of strings to include in the search
        exclude: list of strings to exclude in the search

    Out:
        file_paths: list of file paths including files names.
    '''
    file_paths = []  # List to store file paths

    # Traverse through the directory structure recursively
    for root, directories, files in os.walk(root_directory):
        for filename in files:
            # Check if the file has the desired file extension
            if filename.endswith(file_extension):
                # Construct the full path to the file by joining the directory path and file name
                file_path = os.path.join(root, filename)
                if include:
                    if all(term in filename for term in include):
                        if exclude:
                            if all (term not in filename for term in exclude):
                                file_paths.append(file_path)
                        else:
                            file_paths.append(file_path)
                else:
                    file_path = os.path.join(root, filename)
                    file_paths.append(file_path)

    return file_paths