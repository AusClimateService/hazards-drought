#< import modules
import xarray as xr
import numpy as np
import cmdline_provenance as cmdprov
import git
import dask.distributed
from dask.distributed import Client
import tempfile
from dask.diagnostics import ProgressBar
import argparse
import os
import sys
import time
import datetime

sys.path.append('/g/data/mn51/users/jb6465/code/drought-github/submodules/gwls')
from gwl import get_GWL_timeslice

sys.path.append('/home/565/dh4185/mn51-dh4185/repos_collab/dataset_finder/')
from dataset_finder import *

sys.path.append('/g/data/mn51/users/dh4185/hazard-drought-exp/pet')
import pet_utils_mod as pet_utils

# Ignore warnings
import warnings
import logging
warnings.filterwarnings('ignore') 
logging.getLogger("distributed.worker.memory").setLevel(logging.ERROR)
logging.getLogger('flox').setLevel(logging.ERROR)


#################< Functions ########################
enc = {"ET0": {
        "zlib": True,
        "complevel": 1,
        "shuffle": True
        }
      }
enc_H = {"pet_hargraves": {
        "zlib": True,
        "complevel": 1,
        "shuffle": True
            }
        }

def get_git_hash():
    """Returns the git hash for the working repository"""
    git_repo = git.Repo(sys.argv[0], search_parent_directories=True)
    git_root = git_repo.git.rev_parse("--show-toplevel")
    git_hash = git.Repo(git_root).heads[0].commit
    git_text = " (Git hash: %s)" %(str(git_hash)[0:7])
    return git_text

def print_file(files):
    for file in files:
        print(file.split("/")[-1])

def str2bool(v):
    if isinstance(v, bool):
        return v
    if v.lower() in ("true", "t", "yes", "y", "1"):
        return True
    if v.lower() in ("false", "f", "no", "n", "0"):
        return False
    raise argparse.ArgumentTypeError("Boolean value expected.")
    
################< Main ###############################

def main(inargs):
    """Calculate the PET from gridded data"""
    #-------------------------------------------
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

        print("DEBUG get_file_wrapper")
        print("bcIO:", bcIO)
        print("rcm:", _rcm)
        print("gcm:", _gcm)
        print("scenario:", scenario)
        print("mdl_run:", run)
        print("org:", institute)
        print("bc_org:", _bc_org)
        print("bc:", _bc_method)
        print("ref:", _bc_source)
        print("var:", variable)
        print("year:", year)
        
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
    
    #-------------------------------------------
    print("Starting...")
    
    dask.config.set({
        "distributed.scheduler.worker-saturation": 1, #< This should use the new behaviour which helps with memory pile up
        })
    client = Client(n_workers=inargs.nworkers, threads_per_worker=1, local_directory = tempfile.mkdtemp()) #need to make this dynamic depending on cpus/memory requested

    #< Keep attributes from input datasets
    xr.set_options(keep_attrs = True)

    ###########< Parameters >###########
    startY = inargs.startYear
    endY = inargs.endYear
    pet_method = inargs.pet_method
    freq = inargs.out_freq
    _rcms = inargs.RCM
    _ssp = inargs.ssp
    _bc = inargs.bc
    _bc_method = inargs.bcMethod
    _bc_org = inargs.bcOrg
    _bc_source = inargs.bcSource
    _grid = inargs.grid
    _scaling_method = inargs.scaling_method
    out_dir = inargs.outputDir
    short_tall_crop_switch = inargs.crop_type
    _psl_input = inargs.psl_input
    co2_input = inargs.co2

    ####################################

    if _bc == 'input':
        bc_IO = "ACS_DD"
        variables = {'Hargreaves':['tasmax','tasmin'],
             'FAO56':['tasmax','tasmin','hursmax','hursmin','psl','sfcWind','rsds']}
        bc_file_string = ""
        out_subdir = "acs_downscaled_notBC_5km"
        orog_dir = '/g/data/ia39/australian-climate-service/release/CORDEX/output-CMIP6/DD/AUST-05i/'
    elif _bc == 'output':
        bc_IO = "ACS_BC"
        variables = {'Hargreaves':['tasmaxAdjust','tasminAdjust'],
             'FAO56':['tasmaxAdjust','tasminAdjust','hursmaxAdjust','hursminAdjust','pslAdjust','sfcWindAdjust','rsdsAdjust']}
        bc_file_string = f"_{_bc_org}-{_bc_method}-{_bc_source}-{'1980-2022' if _bc_source == 'BARRAR2' else '1960-2022'}"
        out_subdir = f"acs_downscaled_BC_5km/{_bc_method}-{_bc_source}"
        orog_dir = '/g/data/ia39/australian-climate-service/release/CORDEX/output-CMIP6/DD/AUST-05i/'
    elif _bc == 'BARRA':
        bc_IO = "ACS_DS"
        variables = {'Hargreaves':['tasmax','tasmin'],
             'FAO56':['tasmax','tasmin','hurs','psl','sfcWind','rsds']}
        bc_file_string = ""
        out_subdir = "native"
        barra_v = "BARRA-R2" if "11" in _grid else "BARRA-C2"
        orog_dir = f"/g/data/ob53/BARRA2/output/reanalysis/{_grid}/BOM/ERA5/historical/hres/{barra_v}/v1/fx/orog/"

    chunking = {
        "time": 30,
        "lat": 200,
        "lon": 200
    }
        
    for _rcm in _rcms:

        institute = (
            'CSIRO' if 'CCAM-v2203-SN' in _rcm else
            'NSW-Government' if 'NARCliM' in _rcm else
            'UQ-DEC' if 'CCAMoc-v2112' in _rcm or 'CCAM-v2105' in _rcm else
            'BOM'
            )
        
        #< Get all RCM file information with datafinder
        all_data = get_datasets(bc_IO, 
                                rcm = _rcm,
                                timescale = "day")
        print(all_data)
        multi_dataset = all_data.select(var = variables[pet_method])#,exact_match = True)
        print(multi_dataset)
        gcm_list = multi_dataset.get_all("gcm")
        print("Getting in the weeds...")
        
        if co2_input:
            print("Using dymanic CO2 concentration input.")
            co2_nametag = "_dynCO2"
            co2_dir = "/g/data/mn51/projects/work_package_4/climate_hazard_indices/drought/"
        else:
            co2_nametag = ""
            
        parent_dir = out_dir.format(out_subdir,inargs.pet_method+co2_nametag)
        
        #< Variable for (P)ET method
        if inargs.pet_method == 'FAO56':
            print("Selected FAO56 method.")
    
            for _gcm in gcm_list:
                print(f"Running {_rcm}-{_gcm}...")
                gcm_filtered = multi_dataset.filter(gcm = _gcm)

                #< Read orography file
                orog_file = pet_utils.get_file_paths(orog_dir, ".nc" ,include=["orog",_rcm, _gcm, "historical"])#exclude=None)
                print(f"Using orog file {orog_file[0].split('/')[-1]}")
                elev = xr.open_dataset(orog_file[0]).orog

                if _gcm == "ERA5":
                    time_range = range(max(startY, 1979), min(endY, 2023) + 1)  # up to and including 2014
                elif institute == "CSIRO":
                    time_range = range(startY, min(endY, 2099) + 1)  # CSIRO does not have 2100
                else:
                    time_range = range(startY, endY+1)               

                for run in gcm_filtered.get_all("mdl_run"):
                    for year in time_range:
                        print(f'#################### Processing year {year} for {institute}-{_rcm}-{_gcm} {run}... ####################')


                        # Start the lap timer
                        start_time = time.time()
                        scenario = 'historical' if year <= 2014 or _gcm == "ERA5" else _ssp

                        target_dir = f"{parent_dir}{institute}/{_gcm}/{scenario}/"
                        os.makedirs(target_dir, exist_ok=True)
                        print(f"Output directory: {target_dir}")

                        crop = "ETrs" if short_tall_crop_switch == 'tall' else "ETos"
                        
                        co2 = None
                        if co2_input:
                            if scenario == "historical" and year <= 2014:
                                ds_co2 = xr.open_dataset(f"{co2_dir}co2_concentrations_1900-2014.nc")
                                co2_attrs_description = ds_co2.attrs.get("description", "")
                                co2 = (
                                    ds_co2["co2"]
                                    .sel(time=str(year), region="Southern Hemisphere", period="historical")
                                    .squeeze()
                                )
                            elif scenario != "historical" or _gcm == "ERA5":
                                ds_co2 = xr.open_dataset(f"{co2_dir}co2_concentrations_2015-2100.nc")
                                co2_attrs_description = ds_co2.attrs.get("description", "")
                                co2 = (
                                    ds_co2["co2"]
                                    .sel(time=str(year), region="Southern Hemisphere", ssp=_ssp)
                                    .squeeze()
                                )
                        else:
                            co2 = None
                            co2_attrs_description = ""


                        et_filename = f'{target_dir}{crop}_FAO_{_grid}_{_gcm}_{scenario}_{run}_{institute}_{_rcm}_v1-r1{bc_file_string}_{freq}_{year}0101-{year}1231.nc'
                        print(et_filename)

                        if os.path.exists(et_filename)==False:
                            print(f"Creating {et_filename}...")

                            #< Read input data
                            print(f'----- Reading files ... -----')
                            tasmax = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                    variable = f"{'tasmaxAdjust' if _bc_method else 'tasmax'}",
                                    bcIO = bc_IO), parallel=True)[f"{'tasmaxAdjust' if _bc_method else 'tasmax'}"].chunk(chunking))
                            print("tasmax chunks:", tasmax.chunks)
                            
                            tasmin = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                    variable = f"{'tasminAdjust' if _bc_method else 'tasmin'}",
                                    bcIO = bc_IO), parallel=True)[f"{'tasminAdjust' if _bc_method else 'tasmin'}"].chunk(chunking))
                            print("tasmin chunks:", tasmax.chunks)
                            
                            rsds = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                    variable = f"{'rsdsAdjust' if _bc_method else 'rsds'}",
                                    bcIO = bc_IO), parallel=True)[f"{'rsdsAdjust' if _bc_method else 'rsds'}"].chunk(chunking))
                            print("rsds chunks:", tasmax.chunks)
                            
                            if "BARRA" in _rcm or "NHP" in _bc_org:
                                hurs = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                        variable = f"{'hursAdjust' if _bc_method else 'hurs'}",
                                        bcIO = bc_IO), parallel=True)[f"{'hursAdjust' if _bc_method else 'hurs'}"].chunk(chunking))
                                print("hurs chunks:", tasmax.chunks)
                            else:
                                hursmax = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                    variable = f"{'hursmaxAdjust' if _bc_method else 'hursmax'}",
                                    bcIO = bc_IO), parallel=True)[f"{'hursmaxAdjust' if _bc_method else 'hursmax'}"].chunk(chunking))
                                print("hursmax chunks:", tasmax.chunks)
                                
                                hursmin = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                        variable = f"{'hursminAdjust' if _bc_method else 'hursmin'}",
                                        bcIO = bc_IO), parallel=True)[f"{'hursminAdjust' if _bc_method else 'hursmin'}"])
                                print("hursmin chunks:", tasmax.chunks)
                                
                            if _psl_input == True:
                                psl = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                    variable = f"{'pslAdjust' if _bc_method else 'psl'}",
                                    bcIO = bc_IO), parallel=True)[f"{'pslAdjust' if _bc_method else 'psl'}"].chunk(chunking))
                                print("psl chunks:", tasmax.chunks)
                            elif _psl_input == False:
                                psl = (101300 * ((293. - 0.0065 * elev) / 293.)**5.26)
                            
                            sfcWind = pet_utils.normalize_daily_time(xr.open_mfdataset(get_file_wrapper(
                                    variable = f"{'sfcWindAdjust' if _bc_method else 'sfcWind'}",
                                    bcIO = bc_IO), parallel=True)[f"{'sfcWindAdjust' if _bc_method else 'sfcWind'}"].chunk(chunking))
                            print("sfcWind chunks:", tasmax.chunks)
                            
                            print(f'----- Start calculation ... -----')            
                            #< Calculate PET input variables
                            Cn_alf = 1600
                            Cn_grs = 900
                            Cd_alf = 0.38
                            Cd_grs = 0.38

                            # Gsc: solar constant 
                            Gsc = 4.92 #[MJ/(m2.hr)]
                            
                            # sigma: Stefan-Boltzmann constant 
                            sigma = 4.901e-9  #[MJ/(K4.m2.day)]
                            
                            # albedo [unitless]
                            albedo = 0.23
                            
                            if tasmax.attrs['units'] == 'K':
                                tasmax = pet_utils.convertTemperature(tasmax)
                            if tasmin.attrs['units'] == 'K':
                                tasmin = pet_utils.convertTemperature(tasmin)
                            t = pet_utils.meanVar(tasmax,tasmin)
                            esat = pet_utils.satVapourPressure(tasmax=tasmax, tasmin=tasmin)
                            
                            if "BARRA" in _rcm or "NHP" in _bc_org:
                                ea = pet_utils.actVapourPressure(esat, hurs=hurs)
                            else:
                                hurs = pet_utils.meanVar(hursmax,hursmin)
                                ea = pet_utils.actVapourPressure(esat, hursmax=hursmax, hursmin=hursmin, tasmax=tasmax, tasmin=tasmin)

                            ps = (pet_utils.convert_sea_level_pressure_to_station_pressure(psl/1000, elev)*1000)
                            gamma = 0.665e-3 * ps * 10**(-3) #[kPa/°C]
                            delta = 2503. * np.exp(17.27 * t / (t + 237.3)) / (t + 237.3)**2.
                        
                            # Rs: downwelling short wave radiation [J/(m2.day)]
                            Rs = (rsds * 86400. / 1.e6) #[MJ/(m2.day)]
                            u2 = pet_utils.wind2m(sfcWind,scaling_factor=_scaling_method)

                            # G: ground heat flux  [MJ/(m2.day)], on daily time scales, G ≈ 0 [FAO56 Eq. 42]
                            G = 0

                            # decl: declination [radians] = f(pi[unitless], jday[unitless]) [FAO56 Eq. 42]
                            jday = xr.DataArray(rsds.time.dt.dayofyear.values, coords=[('day', rsds.time.dt.dayofyear.values)], dims=["day"])
                            decl = 0.409 * np.sin((2. * np.pi * jday / 365) - 1.39)
                            
                            # ws: sunset hour angle ws[radians] = f(latitude[rad], dec[rad]) [FAO56 Eq. 25]
                            Lat_rad = np.deg2rad(tasmax['lat'])
                            arg = -np.tan(Lat_rad) * np.tan(decl)
                            arg = arg.clip(-1.0, 1.0)
                            ws = np.arccos(arg)
                            # dr: inverse relative distance of earth from sun [unitless] [FAO56 Eq. 23]
                            dr = 1. + 0.033 * np.cos(2. * np.pi * jday / 365)

                            # Ra: extra-terrestrial (TOA) SW radiation [J/(m2.day)] = 
                            #f(Gsc [J/m2/hour], dr [unitless], ws [rad], Lat [rad], decl [rad]) 
                            Ra = ((24. / np.pi) * Gsc * dr * (ws * np.sin(Lat_rad) * np.sin(decl) + np.cos(Lat_rad) * np.cos(decl) * np.sin(ws)))
                            Ra = Ra.rename({'day': 'time'}) if 'day' in Ra.dims else Ra
                            Ra = (Ra.assign_coords(time=tasmax['time']))
                            
                            # Rso: clear-sky SW radiation at surface [J/m2/day] = f(Ra[J/(m2.day)], elev[m])          [FAO56 Eq. 37]
                            Rso = Ra * (0.75 + 2e-5 * elev)  # [MJ/m2/day]
                            Rso = Rso.rename({'day': 'time'}) if 'day' in Rso.dims else Rso
                            # Rso_al = Rso.reindex_like(Rs)
                            # Rso_safe = Rso_al.where(Rso_al > 0, np.nan)
                            Rso_safe = Rso.where(Rso > 0, np.nan)
                            Rso_safe = Rso_safe.where(Rso_safe > 0, np.nan)
                            RsRso = (Rs / Rso_safe).fillna(0.0)
                            RsRso = RsRso.clip(min=0.3, max=1.0)

                            # fcd: cloudiness function [unitless] [FAO56 pg. 79]
                            fcd = 1.35 * RsRso - 0.35
                            fcd = fcd.clip(min=0.05, max=1.0)

                            # Rns: Net shortwave radiation 
                            Rns = ((1 - albedo) * Rs)

                            # Rnl: net LW radiation upward[J/(m2.day)] = f(sigma [J/(K4.m2.day)], eact[Pa], T[°C])   [FAO56 Eq. 39]
                            Rnl = (sigma * fcd * (0.34 - 0.14 * (ea)**0.5) * (0.5 * ((tasmax+273.16)**4. + (tasmin+273.16)**4.))) #[MJ/(m2.day)]

                            # Rn: net radiation [J/(m2.day)]
                            Rn = (Rns - Rnl)
                            
                            #< Calculate PET
                            ET = pet_utils.calculate_FAO56_pmpet(
                                    Rn, t, u2, esat, ea, ps,
                                    short_tall_crop_switch,
                                    co2
                                ).astype(np.float32)
                            
                            if freq == 'month':
                                ET = ET.chunk({"time": -1})
                                ET = ET.resample(time='ME').mean() # use mean to keep mm day-1
                                                        
                            # ----------------- Meta data ----------------------
                            ET.attrs.update({
                                'standard_name': 'potential_evapotranspiration',
                                'long_name': f"{short_tall_crop_switch} crop FAO-56 Penman–Monteith Reference Evapotranspiration",
                                'description': f"Mean daily {crop} following FAO-56 (Allen et al., 1998).{co2_attrs_description}",
                                'method': 'FAO56_PM',
                                'source': 'Derived from tasmax, tasmin, rsds, hursmax, hursmin, sfcWind, psl',
                                'elevation_correction': 'Assumes standard atmospheric pressure; adjust psl if necessary',
                            })
                            
                            if _scaling_method == "factor":
                                ET.attrs['2mwind_approximation'] = (
                                    'Scaling factors from gridded roughness map for Australia (Zhang et al., 2022) '
                                    'used to convert 10m wind speed to 2m.'
                                )
                            elif _scaling_method == "log_wind":
                                ET.attrs['2mwind_approximation'] = (
                                    'Log wind profile to 2m from 10m using Allen et al. (2005) Equation 33.'
                                )

                            print("tasmax chunks:", tasmax.chunks)
                            print("ET chunks:", ET.chunks)
                            
                            saver = ET.to_netcdf(et_filename,encoding=enc,compute=False)
                            future = client.persist(saver)
                            dask.distributed.progress(future)
                            future.compute()
                            # with ProgressBar():
                            #     ET.to_netcdf(
                            #         et_filename,
                            #         encoding=enc
                            #     )
                            # ET.to_netcdf(et_filename,encoding=enc)
                        
                        else:
                            print(f'PET_FAO56 file for year {year} exists in output directory.')
    
                        # End the timer
                        print(f"Time taken: {(time.time()- start_time):.2f} seconds")
                        print(f'----- Done -----')
    
        elif inargs.pet_method == 'Hargreaves':
            print("Selected Hargreaves method.")
    
            for _gcm in gcm_list:
                print(f"Running {_gcm}...")
                gcm_filtered = multi_dataset.filter(gcm = _gcm)

                if _gcm == "ERA5":
                    time_range = range(max(startY, 1979), min(endY, 2023) + 1)  # up to and including 2014
                elif institute == "CSIRO":
                    time_range = range(startY, min(endY, 2099) + 1)  # CSIRO does not have 2100
                else:
                    time_range = range(startY, endY+1)
                        
                for run in gcm_filtered.get_all("mdl_run"):
                    for year in time_range:
                        print(f'#################### Processing year {year} for {institute}-{_rcm}-{_gcm} {run}... ####################')
                        # Start the lap timer
                        start_time = time.time()
                        scenario = 'historical' if year <= 2014 else "hres" if _gcm == "ERA5" else _ssp

                        target_dir = f"{parent_dir}{institute}/{_gcm}/{scenario}/"
                        os.makedirs(target_dir, exist_ok=True)
                        print(f"Output directory: {target_dir}")
                            
                        et_filename = f'{target_dir}PET_Hargreaves_AUST-05i_{_gcm}_{scenario}_{run}_{institute}_{_rcm}_v1-r1{bc_file_string}_{freq}_{year}0101-{year}1231.nc'
                        print(et_filename)
                        
                        if os.path.exists(et_filename)==False:
                        
                            #< Read input data
                            print(f'----- Reading files ... -----')
                            year_filtered = gcm_filtered.select(year = year_range(year,year)).filter(mdl_run = run,scenario = scenario)
                            print(year_filtered)
                            print_file(year_filtered.get_files())
                
                            tasmax = xr.open_mfdataset(get_file_wrapper(variable = f"{'tasmaxAdjust' if _bc_method else 'tasmax'}",bcIO = bc_IO), parallel=True)[f"{'tasmaxAdjust' if _bc_method else 'tasmax'}"]
                            tasmin = xr.open_mfdataset(get_file_wrapper(variable = f"{'tasminAdjust' if _bc_method else 'tasmin'}",bcIO = bc_IO), parallel=True)[f"{'tasminAdjust' if _bc_method else 'tasmin'}"]
                            # tasmax = xr.open_mfdataset(year_filtered.select(var = "tasmax").get_files()).tasmax
                            # tasmin = xr.open_mfdataset(year_filtered.select(var = "tasmin").get_files()).tasmin
                        
                            #< Calculate PET input variables        
                            if tasmax.attrs['units'] == 'K':
                                tasmax = convertTemperature(tasmax)
                            if tasmin.attrs['units'] == 'K':
                                tasmin = convertTemperature(tasmin)
                            t = pet_utils.meanVar(tasmax,tasmin)
                            
                            Ra = pet_utils.extraTerrRadiation(tasmax)        
                
                            #< Calculate PET
                            ET = pet_utils.hargreaves_pet(tasmin, tasmax, t, Ra).astype(np.float32)
                    
                            if freq == 'month':
                                ET = ET.resample(time='ME').sum() 
                                
                            #< Write to file
                            ET.attrs['description'] = 'Mean daily PET using the Hargreaves method (Hargreaves and Samani, 1985).'
                            saver = ET.to_netcdf(et_filename,encoding=enc_H,compute=False)
                            future = client.persist(saver)
                            dask.distributed.progress(future)
                            future.compute()
                            # ET.to_netcdf(et_filename,encoding=enc_H)
                        
                        else:
                            print(f'PET_Hargreaves file for year {year} exists in output directory.')
                    
                        
                        # End the timer
                        print(f"Time taken: {(time.time()- start_time):.2f} seconds")
                        print(f'----- Done -----')
    
        else:
            print("No appropriate PET method selected. Typo?")    


                        

    #< Close the client
    client.close()


if __name__ == '__main__':
    extra_info =""" 
author:
    David Hoffmann, david.hoffmann@bom.gov.au
    Created: 29/05/2024
    Modified: 17/06/2024
"""
    description = """
    Calculate the potential evapotranspiration from gridded data. Written for ACS downscaled CMIP6 and BARRA-R2.
        """    
    parser = argparse.ArgumentParser(description=description,
                                     epilog=extra_info,
                                     argument_default=argparse.SUPPRESS,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)

    parser.add_argument("--RCM", type=str, choices=['BARRAR2','BARPA-R', 'CCAM-v2203-SN', 'NARCliM2-0-WRF412R3', 'NARCliM2-0-WRF412R5', 'CCAMoc-v2112','CCAM-v2105'], nargs='+', help="Choose one or more RCMs from the list: 'BARPA-R', 'CCAM-v2203-SN', 'NARCliM2-0-WRF412R3', 'NARCliM2-0-WRF412R5', 'CCAMoc-v2112','CCAM-v2105'")
    parser.add_argument("--ssp", type=str, default='ssp370',choices=['historical','ssp126','ssp245','ssp370','ssp585'], help="Choose RCM from 'ssp126','ssp245','ssp370','ssp585'")
    parser.add_argument("--out_freq", type=str, default='month', choices=['month','day'], help="Choose daily or monthly output freqency")
    parser.add_argument("--bc", type=str, choices=['input','output','BARRA'], help="Choose either 'input' (ia39 bc input, 5km) or 'output' (ia39 bc output, 5km).")
    parser.add_argument("--bcSource", type=str, default=None, choices=[None,'AGCD', 'BARRAR2'], help="Choose either 'AGCD', 'BARRAR2'. Default is 'None'")
    parser.add_argument("--bcMethod", type=str, default=None, choices=[None,'QME', 'MRNBC'], help="Choose either 'MRNBC', 'QME'. Default is 'None'")
    parser.add_argument("--grid", type=str, default='AUST-05i', choices=[None,'AUST-04','AUS-11'], help="Choose either 'None','AUST-04','AUS-11'. Default is 'AUST-05i'")
    parser.add_argument("--pet_method", type=str, choices=['FAO56','Hargreaves'], help="Choose either 'FAO56' or 'Hargreaves' PET method.")
    parser.add_argument("--crop_type", type=str, default=None, choices=['short','tall'], help="Choose either 'short' or 'tall' crop for reference method.")
    parser.add_argument("--bcOrg", type=str, default=None, choices=[None,'ACS', 'NHP'], help="Choose either 'ACS' or 'NHP'. Default is 'None'")
    parser.add_argument("--psl_input",type=str2bool,default=True,choices=[True, False],help="Use psl input if True; estimate pressure from elevation if False.")
    parser.add_argument("--scaling_method", type=str, default="log_wind", choices=["log_wind","factor"], help="Enable scaling factor for 2m wind adjustment by Zhang et al 2022. Default: log_wind")
    parser.add_argument("--co2",action="store_true",default=False,help="Enable dynamic CO2 concentrations.")
    parser.add_argument("--outputDir", type=str, default="/g/data/ia39/ncra/drought_aridity/ai/{}/pet_{}/", help="Output directory on Gadi. Default is'/g/data/ia39/ncra/drought_aridity/ai/{BC_input/output}/{pet_method}'")
    parser.add_argument("--startYear", type=int, default=1960, help="Start year of calculation.")
    parser.add_argument("--endYear", type=int, default=2100, help="End year of calculation.")
    parser.add_argument("--nworkers", type=int, default=15, help="Number of workers in dask distributed client.")

    args = parser.parse_args()
    main(args)
    

