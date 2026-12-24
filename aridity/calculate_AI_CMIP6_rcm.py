#< import modules
import xarray as xr
import numpy as np
import cmdline_provenance as cmdprov
import git
import dask.distributed
from dask.distributed import Client
import tempfile
from dask.diagnostics import ProgressBar
import lib_david
import pickle
import argparse
import os
import sys
import time

# sys.path.append('/g/data/mn51/users/jb6465/drought-github/submodules/gwls')
# from gwl import get_GWL_timeslice
sys.path.append('/home/565/dh4185/mn51-dh4185/repos_collab/dataset_finder/')
from dataset_finder import *

# Ignore warnings
import warnings
import logging
# warnings.filterwarnings("ignore")
logging.getLogger("distributed.worker.memory").setLevel(logging.WARNING)
# logging.getLogger("distributed.worker.memory").setLevel(logging.ERROR)

keep_attrs = [
    "axiom_version",
    "axiom_schemas_version",
    "axiom_schema",
    "productive_version",
    "variable_version",
    "Conventions",
    "activity_id",
    "title",
    "source",
    "project",
    "program",
    "summary",
    "publisher_institution",
    "processing_level",
    "version_realisation",
    "institution_id",
    "source_id",
    "driving_variant_label",
    "driving_experiment_id",
    "driving_institution_id",
    "driving_experiment",
    "driving_source_id",
    "nesting_source_id",
    "project_id",
    "domain",
    "domain_id",
    "standard_name_vocabulary",
    "tracking_id",
    "history"
]

master_dict = {
    "BOM":{
        "BARPA-R":{
            "ACCESS-CM2":{"r4i1p1f1"},
            "ACCESS-ESM1-5":{"r6i1p1f1"},
            "CESM2":{"r11i1p1f1"},
            "CMCC-ESM2":{"r1i1p1f1"},
            "EC-Earth3":{"r1i1p1f1"},
            "MPI-ESM1-2-HR":{"r1i1p1f1"},
            "NorESM2-MM":{"r1i1p1f1"}
            }
        },
    "CSIRO":{
        "CCAM-v2203-SN":{
            "ACCESS-CM2":{"r4i1p1f1"},
            "ACCESS-ESM1-5":{"r6i1p1f1"},
            "CESM2":{"r11i1p1f1"},
            "CMCC-ESM2":{"r1i1p1f1"},
            "CNRM-ESM2-1":{"r1i1p1f2"},
            "EC-Earth3":{"r1i1p1f1"},
            "NorESM2-MM":{"r1i1p1f1"}
            }
        },
    "NSW-Government":{
        "NARCliM2-0-WRF412R3":{
            "ACCESS-ESM1-5":{"r6i1p1f1"},
            "EC-Earth3-Veg":{"r1i1p1f1"},
            "MPI-ESM1-2-HR":{"r1i1p1f1"},
            "NorESM2-MM":{"r1i1p1f1"},
            "UKESM1-0-LL":{"r1i1p1f2"}
            },
        "NARCliM2-0-WRF412R5":{
            "ACCESS-ESM1-5":{"r6i1p1f1"},
            "EC-Earth3-Veg":{"r1i1p1f1"},
            "MPI-ESM1-2-HR":{"r1i1p1f1"},
            "NorESM2-MM":{"r1i1p1f1"},
            "UKESM1-0-LL":{"r1i1p1f2"}
            }
        },
    "UQ-DEC":{
        "CCAMoc-v2112":{
            "ACCESS-CM2":{"r2i1p1f1"},
            "ACCESS-ESM1-5":{"r20i1p1f1","r40i1p1f1"},
            "CNRM-CM6-1-HR":{"r1i1p1f2"},
            "NorESM2-MM":{"r1i1p1f1"}
            },
        "CCAM-v2105":{
            "ACCESS-ESM1-5":{"r6i1p1f1"},
            "CMCC-ESM2":{"r1i1p1f1"},
            "EC-Earth3":{"r1i1p1f1"},
            "FGOALS-g3":{"r4i1p1f1"},
            "GFDL-ESM4":{"r1i1p1f1"},
            "GISS-E2-1-G":{"r2i1p1f2"},
            "MPI-ESM1-2-LR":{"r9i1p1f1"},
            "MRI-ESM2-0":{"r1i1p1f1"}
            }
        }
    }

    
#################< Functions ########################
from pathlib import Path
from collections import defaultdict

# ROOT = Path("/g/data/ia39/ncra/drought_aridity/ai/acs_downscaled_BC_5km/QME-BARRAR2/pet_FAO56")

SCENARIOS = {
    "historical": range(1980, 2015),
    "ssp126": range(2015, 2101),
    "ssp370": range(2015, 2101),
}

FILENAME_TEMPLATE = (
    "ETos_FAO_AUST-05i_{gcm}_{scenario}_{run}_{institute}_{rcm}_v1-r1_"
    "{bc_org}-{bc_method}-{bc_source}-1980-2022_month_{year}0101-{year}1231.nc"
)
def expected_file(
    *,
    root: Path,
    institute: str,
    rcm: str,
    gcm: str,
    run: str,
    scenario: str,
    year: int,
    bc_org: str,
    bc_method: str,
    bc_source: str,
) -> Path:
    return (
        root
        / institute
        / gcm
        / scenario
        / FILENAME_TEMPLATE.format(
            gcm=gcm,
            scenario=scenario,
            run=run,
            institute=institute,
            rcm=rcm,
            bc_org=bc_org,
            bc_method=bc_method,
            bc_source=bc_source,
            year=year,
        )
    )
def print_example_paths(
    *,
    root: Path,
    master_dict: dict,
    bc_org: str,
    bc_method: str,
    bc_source: str,
):
    print("\n=== Example expected paths (one per RCM) ===\n")

    for institute, rcms in master_dict.items():
        for rcm, gcms in rcms.items():
            # just grab the first GCM / run
            gcm = next(iter(gcms))
            run = next(iter(gcms[gcm]))

            path = expected_file(
                root=root,
                institute=institute,
                rcm=rcm,
                gcm=gcm,
                run=run,
                scenario="historical",
                year=1980,
                bc_org=bc_org,
                bc_method=bc_method,
                bc_source=bc_source,
            )

            print(f"{institute} | {rcm}")
            print(f"  {path}")
            print()

def check_file_completeness(
    *,
    root: Path,
    master_dict: dict,
    scenarios: dict,
    bc_org: str,
    bc_method: str,
    bc_source: str,
):
    missing = defaultdict(list)

    for institute, rcms in master_dict.items():
        for rcm, gcms in rcms.items():
            for gcm, runs in gcms.items():
                for run in runs:
                    for scenario, years in scenarios.items():
                        for year in years:
                            path = expected_file(
                                root=root,
                                institute=institute,
                                rcm=rcm,
                                gcm=gcm,
                                run=run,
                                scenario=scenario,
                                year=year,
                                bc_org=bc_org,
                                bc_method=bc_method,
                                bc_source=bc_source,
                            )

                            if not path.exists():
                                missing[(institute, rcm, gcm, run, scenario)].append(year)

    return missing
    
def print_missing_files(
    *,
    root: Path,
    missing: dict,
    bc_org: str,
    bc_method: str,
    bc_source: str,
):
    print("\n=== Missing files ===\n")

    for (institute, rcm, gcm, run, scenario), years in missing.items():
        for year in years:
            path = expected_file(
                root=root,
                institute=institute,
                rcm=rcm,
                gcm=gcm,
                run=run,
                scenario=scenario,
                year=year,
                bc_org=bc_org,
                bc_method=bc_method,
                bc_source=bc_source,
            )
            print(path)

def build_existing_files_dict(
    *,
    root: Path,
    master_dict: dict,
    scenarios: dict,
    bc_org: str,
    bc_method: str,
    bc_source: str,
):
    availability = defaultdict(
        lambda: defaultdict(
            lambda: defaultdict(
                lambda: defaultdict(
                    lambda: defaultdict(dict)
                )
            )
        )
    )

    for institute, rcms in master_dict.items():
        for rcm, gcms in rcms.items():
            for gcm, runs in gcms.items():
                for run in runs:
                    for scenario, years in scenarios.items():
                        for year in years:
                            path = expected_file(
                                root=root,
                                institute=institute,
                                rcm=rcm,
                                gcm=gcm,
                                run=run,
                                scenario=scenario,
                                year=year,
                                bc_org=bc_org,
                                bc_method=bc_method,
                                bc_source=bc_source,
                            )

                            if path.exists():
                                availability[institute][rcm][gcm][run][scenario][year] = path

    return availability

def summarize_missing(missing):
    for key, years in missing.items():
        institute, rcm, gcm, run, scenario = key
        print(
            f"{institute} | {rcm} | {gcm} | {run} | {scenario}: "
            f"{len(years)} missing years "
            f"(e.g. {years[:5]}{'...' if len(years) > 5 else ''})"
        )

def get_git_hash():
    """Returns the git hash for the working repository"""
    git_repo = git.Repo(sys.argv[0], search_parent_directories=True)
    git_root = git_repo.git.rev_parse("--show-toplevel")
    git_hash = git.Repo(git_root).heads[0].commit
    git_text = " (Git hash: %s)" %(str(git_hash)[0:7])
    return git_text

################< Main ###############################

def main(inargs):
    dask.config.set({
        "distributed.scheduler.worker-saturation": 1, #< This should use the new behaviour which helps with memory pile up
        })
    client = Client(
        n_workers=4,
        threads_per_worker=1,
        memory_limit="3GB",
        local_directory=os.environ["PBS_JOBFS"],
        # local_directory=tempfile.mkdtemp(),
    )
    #< Keep attributes from input datasets
    xr.set_options(keep_attrs = True)

    ######################################################
    pet_method = inargs.pet_method # Hargreaves or FAO56
    _bc = inargs.bc
    variables = {'Hargreaves':'pet_hargraves',
             'FAO56':'ET0'}

    institute_filter = getattr(inargs, "institute", None)
    rcm_filter = getattr(inargs, "rcm", None)
    gcm_filter = getattr(inargs, "gcm", None)
    scenario = inargs.scenario
    bc_method = inargs.bc_method
    bc_org = inargs.bcOrg #"NHP" #"ACS"
    bc_source = inargs.bc_source 
    bc_IO = "ACS_BC" #"ACS_BC"
    co2_nametag = "_dynCO2" if inargs.co2 else ""
    root = Path(
        f"/g/data/ia39/ncra/drought_aridity/ai/"
        f"acs_downscaled_BC_5km/{bc_method}-{bc_source}/pet_{pet_method}{co2_nametag}/"
    )
    print(root)

    ###############################################################

    # --- Make local copy of global master_dict ---
    master_dict_local = master_dict.copy()
    
    # --- Filter depending on BC method ---
    if bc_method == "MRNBC":
        master_dict_local = {
            k: v for k, v in master_dict_local.items()
            if k in ["BOM", "CSIRO"]
        }

    # --- Put available files in dictionary ---
    availability = build_existing_files_dict(
        root=root,
        master_dict=master_dict_local,
        scenarios=SCENARIOS,
        bc_org=bc_org,
        bc_method=bc_method,
        bc_source=bc_source,
    )

    """Calculate the aridity index from gridded CMIP6 RCM data"""
    print("Starting...")

    for institute in master_dict_local:
        if institute_filter is not None and institute != institute_filter:
            continue
        for rcm in master_dict_local[institute]:
            if rcm_filter is not None and rcm != rcm_filter:
                continue
            for gcm in master_dict_local[institute][rcm]:
                if gcm_filter is not None and gcm != gcm_filter:
                    continue
                for run in master_dict_local[institute][rcm][gcm]:

                    print(f"================ Institute: {institute} - RCM: {rcm} - GCM: {gcm} - Run: {run} - Scenario: {scenario} ================")
                    
                    paths = availability[institute][rcm][gcm][run][scenario]
                    files_et0 = [paths[y] for y in sorted(paths)]

                    if not files_et0:
                        print(
                            f"⚠️ No ET0 files found for "
                            f"{institute} | {rcm} | {gcm} | {run} | {scenario}. Skipping."
                        )
                        continue
                    
                    for f in files_et0:
                        print(f.name)
                    
                    start_year = int(str(files_et0[0]).split("_")[-1][:4])
                    end_year = int(str(files_et0[-1]).split("_")[-1][:4])
                    period = np.arange(start_year,end_year+1,1)
                    
                    files_pr = get_datasets(bc_IO, 
                            rcm = rcm,
                            gcm = gcm,
                            scenario = scenario,
                            mdl_run = run,
                            org = institute,
                            bc_org = f"{None if bc_IO == 'ACS_DD' else bc_org}",
                            bc = f"{None if bc_IO == 'ACS_DD' else bc_method}",
                            ref = f"{None if bc_IO == 'ACS_DD' else bc_source}",
                            timescale = "day",
                            year = year_range(start_year,end_year)).select(var = 'prAdjust',exact_match=True).get_files()
                    
                    for f in files_pr:
                        print(f.split("/")[-1])
    

                    for y in period:
                        print(f"=====================================================================")
                        print(f"================================== {y} =============================")
                        print(f"=====================================================================")
                        
                        # Start the lap timer
                        start_time = time.time()
                    
                        pattern = f"_{y}0101-{y}1231.nc"
                    
                        # --- Check and get ET0 file for year y ---
                        matches_et0 = [
                            f for f in files_et0
                            if pattern in f.name
                        ]
                        if not matches_et0:
                            print(f"⚠️  No file found for ET0 for year {y}")
                            continue
                        if len(matches_et0) > 1:
                            print(f"⚠️  Multiple files found for ET0 for year {y}, using the first one")
                        file_et0 = matches_et0[0]
                        print(f"File for ET0: {file_et0.name}")
                    
                        # --- Check and get pr file for year y ---
                        matches_pr = [
                            f for f in files_pr
                            if pattern in f
                        ]
                        if not matches_pr:
                            print(f"⚠️  No file found for pr for year {y}")
                            continue
                        if len(matches_pr) > 1:
                            print(f"⚠️  Multiple files found for pr for year {y}, using the first one")
                        file_pr = matches_pr[0]
                        print(f"File for precipitation: {file_pr}")
                    
                        # -- Output directory and filename ---
                        new_filename = str(matches_et0[0]).split('/')[-1].replace("ETos","AI")
                        base_dir = "/g/data/ia39/ncra/drought_aridity/ai/acs_downscaled_BC_5km/"
                        out_dir = (
                                f"/g/data/ia39/ncra/drought_aridity/ai/acs_downscaled_BC_5km/"
                                f"{bc_method}-{bc_source}/"
                                f"ai_{pet_method}{co2_nametag}/"
                                f"{institute}/"
                                f"{gcm}/"
                                f"{scenario}/"
                            )
                        full_path = f"{out_dir}{new_filename}"
                        print(f"Output AI file: {full_path}")
                    
                        if os.path.exists(full_path)==False:
                            
                            os.makedirs(out_dir, exist_ok=True)
                    
                            # Open ET0 file
                            ds_et0 = xr.open_dataset(file_et0)
                            ds_et0 = ds_et0.chunk(
                                {"time": -1,
                                 "lat": 200,
                                 "lon": 200,
                                }
                            )
                                    
                            # Open PR (daily) and resample to monthly mean
                            ds_pr = xr.open_dataset(file_pr).chunk(
                                {"time": 31, "lat":200, "lon": 200}
                            )

                            # Number of valid daily fields in each month
                            valid_day = ds_pr.prAdjust.notnull().any(("lat", "lon"))
                            
                            valid_days = (
                                valid_day
                                .resample(time="ME")
                                .sum()
                            )
                            
                            # Monthly mean daily precipitation
                            da_pr_p = (
                                ds_pr.prAdjust
                                .resample(time="ME")
                                .mean(skipna=True) #engine="flox", 
                            )
                            
                            # Expected number of days in each month
                            expected_days = da_pr_p.time.dt.days_in_month
                            
                            # Fraction of daily fields available
                            coverage = valid_days / expected_days

                            print(f"Data coverage for p: {coverage*100}%")
                            
                            # # Example quality flag
                            # pr_monthly = da_pr_p.where(
                            #     coverage >= 0.90
                            # )
                            
                            # ds_monthly = xr.Dataset({
                            #     "pr": da_pr_p,
                            #     "pr_valid_days": valid_days,
                            #     "pr_coverage": coverage,
                            # })
                        

                            # da_pr_p = da_pr_mon.persist()
                            # print(da_pr_p)
                        
                            # Calcualte AI
                            da_et0_mon = ds_et0.ET0

                            da_ai = da_pr_p / da_et0_mon
                            
                            da_ai.attrs["long_name"] = (
                                "Monthly Aridity Index based on FAO-56 short reference crop ET"
                            )
                            da_ai.attrs["standard_name"] = "aridity_index"
                            da_ai.attrs["units"] = "1"
                            
                            da_pr_p.attrs["long_name"] = "Monthly mean daily precipitation"
                            da_pr_p.attrs["units"] = "mm day-1"
                            
                            da_et0_mon.attrs["long_name"] = (
                                "Monthly mean daily FAO-56 short reference crop evapotranspiration"
                            )
                            da_et0_mon.attrs.pop("standard_name", None)
                            da_et0_mon.attrs["units"] = "mm day-1"
                            
                            ds_ai = xr.Dataset(
                                {
                                    "AI": da_ai,
                                    "pr": da_pr_p,
                                    "ET0": da_et0_mon,
                                }
                            )
                            # ds_ai = da_ai.to_dataset(name="AI")
                            
                            ds_ai.attrs.update(
                                {k: ds_pr.attrs[k] for k in keep_attrs if k in ds_pr.attrs}
                            )
                            
                            ds_ai.attrs.update({
                                "title": "Aridity Index derived from precipitation and reference evapotranspiration",
                                "processing_level": "derived",
                                "AI_method": "P / ET0",
                                "precipitation_source": "prAdjust",
                                "PET_method": pet_method,
                                "bias_adjustment_method": bc_method,
                                "bias_adjustment_source": bc_source,
                                "CO2_adjustment": str(inargs.co2),
                            })
                            print(ds_ai)
                            
                            # --- Encoding: keep chunks consistent with dask chunks to avoid rewrite thrash ---
                            enc = {}
                            
                            for var in ["AI", "pr", "ET0"]:
                                enc[var] = {
                                    "dtype": "float32",
                                    "_FillValue": np.nan,
                                    "zlib": True,
                                    "complevel": 1,
                                    "shuffle": True,
                                    "chunksizes": (
                                        ds_ai.sizes.get("time", 1),
                                        100,
                                        100,
                                    ),
                                }
                    
                            # Compute the full output before touching the NetCDF file
                            print(f"Computing dataset for {y}...")
                            ds_ai_computed = ds_ai.compute()
                            print(f"Computation complete for {y}.")

                            # Source datasets can now be closed
                            ds_et0.close()
                            ds_pr.close()
                            
                            # Write to a temporary file first
                            tmp_path = full_path + ".tmp"
                            
                            if os.path.exists(tmp_path):
                                os.remove(tmp_path)

                            print(f"Write NetCDF for {y}...")
                            ds_ai_computed.to_netcdf(
                                tmp_path,
                                encoding=enc,
                            )
                            print(f"NetCDF write complete for {y}.")
                            # Only expose final filename after successful write
                            os.replace(tmp_path, full_path)
                            
                            ds_ai_computed.close()
                            
                            # Explicitly drop references from this yearly iteration
                            del ds_ai_computed
                            del ds_ai
                            del da_ai
                            del da_pr_p
                            del da_et0_mon
                            del ds_et0
                            del ds_pr
                            
                        else:
                            print(f"AI file for year {y} exists in output directory.")
                    
                        # Stop timer
                        print(f"Time taken: {(time.time()- start_time):.2f} seconds")
                        print(f"-------------------------- Done --------------------------")
                        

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
    Calculate the aridity index from gridded CMIP6 RCM data from '/g/data/ia39/ncra/'.     
        """    
    parser = argparse.ArgumentParser(description=description,
                                     epilog=extra_info,
                                     argument_default=argparse.SUPPRESS,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)

    parser.add_argument("--bc", type=str, default='output', choices=['raw','input','output'], help="Choose either 'raw' (py18/hq89 raw BARPA/CCAM), 'input' (ia39 bc input, 5km) or 'output' (ia39 bc output, 5km).")
    parser.add_argument("--bc_source", type=str, default='BARRAR2', choices=['AGCD', 'BARRAR2'], help="Choose either 'AGCD', 'BARRAR2'. Default is 'BARRAR2'")
    parser.add_argument("--bc_method",type=str,default="QME",choices=["QME", "MRNBC"],help="Choose either 'MRNBC' or 'QME'. Default is 'QME'")
    parser.add_argument("--bcOrg", type=str, default=None, choices=[None,'ACS', 'NHP'], help="Choose either 'ACS' or 'NHP'. Default is 'None'")
    parser.add_argument("--scenario", type=str, choices=['historical', 'ssp126','ssp370'], help="Choose either 'historical', 'ssp126','ssp370'")
    parser.add_argument("--pet_method", type=str, choices=['FAO56','Hargreaves'], help="Choose either 'FAO56' or 'Hargreaves' aridity index.")
    parser.add_argument("--institute", type=str)
    parser.add_argument("--rcm", type=str)
    parser.add_argument("--gcm", type=str)
    parser.add_argument("--co2",action="store_true",default=False,help="Enable dynamic CO2 concentrations.")
    # parser.add_argument("--run", type=str)

    args = parser.parse_args()
    main(args)