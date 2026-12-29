from ast import Tuple
import copy
import json
import logging
import os
import pickle
import re
import math
from dataclasses import InitVar, dataclass, field
from types import NoneType
from typing import Any, Literal, Mapping, Optional, List, Union
from webbrowser import get
import matplotlib as mpl
import matplotlib.pyplot as plt
from typing import get_args
from inspect import signature, getsource
import inspect
import functools as ft

import numpy as np
import pandas as pd
from traitlets import signature_has_traits
import pint_pandas
from pathlib import Path

import pint
from pint import DimensionalityError
ureg = pint.get_application_registry()
import scipy as sp
from scipy.signal import savgol_filter
from scipy.cluster.hierarchy import fcluster,linkage, dendrogram
from scipy.spatial.distance import pdist

from ..config import DEFAULTS, PATHS, SAVGOL, UNITS, update_config
from ..input_output import (FTIR, TGA, corrections, general, mass_step,
                            read_data, samplelog, read_profile_json)
from ..plotting import plot_dweight, plot_mass_steps, plot_calibration_single, plot_residuals_single, plot_calibration_combined, plot_results
from ..utils import select_import_profile, check_profile_exists
from .info import SampleInfo

WINDOW_LENGTH_REL = SAVGOL.getfloat("window_length_rel")
POLYORDER = int(SAVGOL.getfloat("polyorder"))


logger = logging.getLogger(__name__)


@dataclass
class Sample:
    name: str = field(default=None)
    # ega: Optional[pd.DataFrame] = field(default=None)
    # tga: Optional[pd.DataFrame] = field(default=None)
    linreg: Optional[pd.DataFrame] = field(default=None)
    calibrated: bool = field(default=False)
    alias: str = field(default=None)
    reference: str = field(default=None)
    sample: str = field(default=None) 
    run: str = field(default=None)
    baseline = None
    _info:dict =field(default_factory=dict) 
    results: dict = field(default_factory=lambda: {"fit": {}, "robustness": {}})
    profile: str = DEFAULTS["profile"]

    def __post_init__(self, **kwargs):
        if self.name:
            self.init(**kwargs)

    def init(self, **kwargs) -> NoneType:
        # check and get import profile
        self.check_profile()
        self.profile_data = read_profile_json(self.profile)
        logger.info(f"Initializing {self.name!r} using profile {self.profile!r}.")

        # load data
        try:
            self.__dict__.update(read_data(self.name, profile=self.profile))
        except Exception as e:
            logger.error(f"Could not read any data for {self.name!r}. Have you specified the right {self.profile=}")
            return
        self._info = SampleInfo(self.name, info=self._info, profile=self.profile)

        if "tga" in self:
            self.post_init_tga()
        if "ega" in self:
            self.post_init_ega(**kwargs)

        if self.ega is None and self.tga is None:
            logger.error(f"Failed to initialize '{self.name}'.")
            return
        else:
            logger.info(f"'{self.name}' successfully initialiazed.")

        # assigning alias, sample, run from samplelog
        log = samplelog(create=False)
        self.alias = log.get("alias", {}).get(self.name, self.name) if not self.alias else str(self.alias)
        self.sample = log.get("sample", {}).get(self.name, "unknown") if not self.sample else str(self.sample)
        self.run = log.get("run", {}).get(self.name, 0) if not self.run else self.run
        self.raw = copy.deepcopy(self)

        if corrs:=self.info.get("corrections"):
            self.baseline = Baseline().from_sample(self, corrs=corrs)
            self.__dict__.update(corrections.corr_baseline(self.raw, self.baseline))
            self.reference = self.baseline.name

    def post_init_tga(self) -> NoneType:
        if self.tga is None:
            logger.error(f"No TGA data found for {self.name!r}.")
            self._info = SampleInfo(name=self.name, alias=self.alias, profile=self.profile)
            return
        else:
            logger.info("TGA data found.")

        logger.debug("Checking required columns in TGA data.")
        

        # calculate sample mass with mass loss or percentage mass and initial mass
        try:
            if "sample_mass" not in self.tga.columns and "mass_loss" in self.tga.columns:
                if "initial_mass" in self.info:
                    self.data[("tga", "sample_mass")] =  self.tga["mass_loss"] + self.info["initial_mass"]

            elif "sample_mass" in self.tga.columns and self.tga.sample_mass.dtype == "pint[%]":
                if "initial_mass" in self.info:
                    self.data[("tga", "sample_mass")] = self.info["initial_mass"] * (self.tga["sample_mass"].astype("pint[dimensionless]"))
        except DimensionalityError as e:
            logger.error(f"Failed. {e}")
        self._info.steps_idx.update({})
        
        # deriving TG info
        if not self._info["initial_mass"] and "sample_mass" in self.tga.columns:
            self._info["initial_mass"]=self.tga["sample_mass"].iloc[0]
        if not self._info["final_mass"] and "sample_mass" in self.tga.columns:
            self._info["final_mass"]=self.tga["sample_mass"].iloc[-1]

        # check required columns
        if missing:=self.missing_tga_columns():
            logger.error(f"Required column(s) {missing} not found in TGA data of {self.name!r}")
        else:   
            try:
                window_length = int(self.tga.index.size * WINDOW_LENGTH_REL/2)*2 + 1
                delta = self.tga["time"].diff().median().magnitude
                dtg = savgol_filter(
                    self.tga["sample_mass"].values._data, window_length, POLYORDER, deriv=1, delta=delta
                )
                dtype =  (self.tga["sample_mass"] / self.tga["time"]).dtype
                self.data[("tga", "dtg")] = -pd.Series(dtg).astype(dtype)
            except ValueError as e:
                print(e)
            except AttributeError as e:
                print(e)

    def post_init_ega(self, **kwargs) -> NoneType:
        if self.ega is None:
            logger.error(f"No EGA data found for {self.name!r}.")
            return
        
        self._info["gases"] = self.data.ega.columns.to_list()
        
        # load calibration
        self.calibrate(mode="load", profile=self.profile)
        
        gases = self._info["gases"]
        if self.linreg is not None:
            self.calibrated = True
            calibrated_gases = self.linreg.index 
            gases_annotated = [gas+ ("*"if  gas in calibrated_gases else "")
                        for gas in gases
                    ]
            cali_msg = " (* and calibrated) "
        else:
            gases_annotated = gases
            cali_msg = ""
        logger.info(
            "EGA data found{} for {}.".format(cali_msg,", ".join(gases_annotated))
        )

        if "sample_temp" not in self.ega and "time" in self.ega:
            self.ega.time = self.ega.time.pint.to(self.tga.time.pint.units)
            self.ega = self.ega.set_index("time").reindex(self.tga.time, method="nearest", limit=1).reset_index()
            try:
                self.ega = pd.merge(
                    self.ega,
                    self.tga.filter(
                        ["time", "sample_temp", "reference_temp", "sample_mass"], axis=1
                    ),
                    how="left",
                    on="time",
                )#.dropna(axis=0)
            except Exception as e:
                logger.debug(f"Unable to merge temperature data. {e}")
        try:
            self.dry_weight(plot=False, **kwargs)
        except KeyError as e:
            logger.warning(f"Failed to derive dry weight: {e}")
                    
    # initialize object from pickle file
    def from_pickle(name: str):
        if (p:= PATHS["output"] / f"{name}.pkl").exists():
            with open(p , "rb") as inp:
                obj = pickle.load(inp)
            if isinstance(obj, Sample):
                return obj
        else:
            logger.error(f"{p.as_posix()!r} does not exist!")

    def __repr__(self) -> str:
        attr_names = ["name", "alias", "profile","sample", "reference", "run"]
        attr_vals = ", ".join(
            [f"{key}={repr(self[key])}" for key in attr_names]
        )
        return f"Sample({attr_vals})"

    def __add__(self, other):
        from .worklist import Worklist
        if isinstance(other, Sample):
            return Worklist([self, other], name=f"{self.name}+{other.name}")
        elif isinstance(other, Worklist):
            return other + self
        else:
            logger.debug("Can only add to Sample- or Worklist-type")

    def get(self, key:str, default=None) -> Any:
        return self.__dict__.get(key, default)
    
    @property
    def info(self):
        self._info.alias = self.alias
        # deriving IR info
        # try:
        #     self._info.update(FTIR.FTIR_info(self))
        # except Exception as e:
        #     logger.debug(f"Unable to derive EGA-info. {e}")
        #     #raise e

        return self._info

    @property
    def reference_mass(self):
        ref_mass_name=self.info.reference_mass_name
        step_data = self.step_data()
        return step_data[step_data.step == ref_mass_name].sample_mass.values[0]

    def step_data(self, ref_mass_name:Literal["initial_mass", "final_mass", "dry_mass"]=None)-> pd.DataFrame:
        idxs = self.info.steps_idx
        step_data = self.tga.iloc[list(idxs.values()),:].assign(step= idxs.keys()).sort_index()
        step_data["mass_loss"] = step_data.sample_mass.diff()
        
        # calc relative mass loss 
        if not ref_mass_name:
            ref_mass_name=self.info.reference_mass_name
        if ref_mass_name in step_data.step:
            ref_mass = step_data[step_data.step==ref_mass_name].sample_mass
            step_data["mass_loss_rel"] = step_data.mass_loss / ref_mass

        return step_data

    def check_profile(self) -> NoneType:
        # check if profile is supplied
        if not check_profile_exists(self.profile):
            self.profile = select_import_profile()
            update_config(section="defaults",key="profile", value=self.profile)
            logger.info(f"Updated profile in {PATHS["ini"].name!r} to {self.profile!r}.")
        

    def missing_tga_columns(self) -> list | None:
        "check if required columns are present in TGA data"
        required_columns = [
            "sample_mass",
            "sample_temp",
            "time"
        ]
        missing = [col for col in required_columns if col not in self.data.columns.get_level_values(1)]
        return missing if missing else None

    def corr(self, baseline, corrs: dict, **kwargs) -> NoneType:
        """_summary_

        Args:
            baseline (Baseline | Sample): Initialized Baseline used for correction.
            corrs (dict): Dict of structure {"ega": {signal: fun}, "tga": ...}
            fun is function with signature fun(x, y, **kwargs) -> z that takes in numeric vectors of same length and returns one vector of same length. 
            x and y are the respective signal column for the sample to be corrected and the associated baseline data respectively.
        """        
        if not self.baseline:
            self.baseline = Baseline(name="from baseline")

        for data, traces in corrs.items():
            to_corr = self.get(data)
            use_to_corr = baseline.get(data)
            if not isinstance(to_corr, pd.DataFrame) and not isinstance(use_to_corr, pd.DataFrame):
                logger.warning(f"{data!r} not in sample or baseline or not of the correct type (required: pandas.DataFrame). Skipping.")
                continue
            
            to_update = pd.DataFrame()
            for signal, fun in traces.items():
                if signal not in to_corr or signal not in use_to_corr:
                    logger.warning(f"{signal!r} not in sample or baseline. Skipping.")
                    continue
                to_update[signal] = fun(to_corr[signal], use_to_corr[signal], **kwargs)

            self[data].update(to_update)
            index_cols = self[data].filter(items=['time', 'sample_temp', 'reference_temp', 'sample_mass'])
            self.baseline[data] = pd.concat([index_cols, to_update], axis=1)
            self.baseline.info["gases"] = to_update.columns.to_list()
            

    def get_value(self, *values, which="sample_mass", at="sample_temp", data="tga", steps = False, ref_start=False, normalize=True,return_all = False, info_update=False) -> pd.DataFrame:
        "extract values from TG data at e.g. certain temperatures"
        # check input data
        if not isinstance(which, list):
            which = [which]

        if data not in self:
            logger.warning(f"{data=!r} not in {self.name}.")
            return

        if self[data].columns.intersection([at]+which).size !=1+len(which):
            logger.warning(f"One of {at!r} and {which!r} was not found in {data.upper()}-data.")
            return

        # request data
        new_idx = pd.Series(*values if isinstance(values[0], list) else [values], dtype=np.float64, name=at).sort_values()

        # setup data to merge
        tmp = self[data].copy().sort_values(at)
        tmp[at] = tmp[at].astype(np.float64)
        if data == "ega":
            logger.info(f"For {data.upper()}, instead of point values, cumulated values are considered for computation.")
            tmp.update(self.data.ega.cumsum().apply(lambda x: x*tmp.time.pint.magnitude.diff()))
            tmp = tmp.rename({gas:f"cumsum_{gas}"for gas in self.data.ega.columns}, axis=1)
            which = [f"cumsum_{name}" for name in which]

        # merge 
        tmp = pd.merge_asof(new_idx, tmp, on=at)
        tmp[at] = tmp[at].astype(self[data][at].dtype)

        # setup columns to return
        ret_cols = [at] + which + tmp.columns.difference([at]+which).to_list() if return_all else [at]+which
        ret = tmp.loc[:, ret_cols].set_index(at)
        cols = ret.columns

        # add differences of variables between specified points
        if steps:
            ret = ret.assign(**{f"{col}_diff": lambda x, y=col: x[y].diff() for col in cols})

        # add differences to initial value
        if ref_start:
            ret = ret.assign(**{f"{col}_diff_0": lambda x, y=col: x[y]-x[y].iloc[0] for col in cols})

        # normalize values with reference mass if dimensionality is [mass], else initial value
        if normalize:
            ret = ret.assign(**{f"rel_{col}": lambda x, y=col: x[y] / self.info[self.info.reference_mass_name] if x[col].pint.check("[mass]") else x[y] / x[y].iloc[0] for col in ret.columns} )

        ret = ret.reset_index()

        # update Sample.info and respectively samplelog columns
        if info_update:
            ret_wide = (ret
                        .assign(idx=0, at_shift = lambda x: x[at].shift())
                        .pivot_table(values=ret.columns, index="idx", columns=[at, "at_shift"]))

            # construct names for fields depending on whether its a difference or point value
            def make_names(df):
                new_colnames = []
                for var, at_0, at_shift in df.columns.to_list():
                    if var.endswith("_diff"):
                        new_name = f"{var}_{at_shift.magnitude}-{str(at_0)}"
                    else:
                        new_name = f"{var}_{str(at_0)}"

                    new_colnames.append(new_name.replace(" ", ""))
                return new_colnames
            
            # override column names
            ret_wide.columns = make_names(ret_wide)
            self.info.update(ret_wide.T.squeeze().to_dict())

        return ret

    def integrate(self, which, start=0, end=-1, at="sample_temp", quantify=False):
        end = end if end > 0 else self.data[("env", at)].max().magnitude 

        # subset data
        sub = self.ega.query("sample_temp.pint.magnitude.between(@start, @end)")

        # integrate, weighed by time
        area = (sub[which] * sub.time.pint.magnitude.diff()).sum()

        # quantify if possible
        if quantify and self.calibrated and (which in self.linreg.index):
            return ((area.magnitude - self.linreg["intercept"][which]) / self.linreg["slope"][which]).to(UNITS["molar_amount"])

        return area

    def dry_weight(self, plot:bool=False, **kwargs) -> NoneType:
        "determine dry point and mass of sample"

        try:
            TGA.dry_weight(self, **kwargs)
            logger.info(
                "'.info' was updated. To store these in Samplelog.xlsx run '.save()'"
            )
            if plot:
                plot_dweight(self, **kwargs)

        except KeyError as e:
            logger.error(f"Failed to derive dry weight. {e}")

    def mass_step(
        self, ax:Union[None, plt.Axes]=None, plot:bool=True, min_rel_height:float=0.2, width_T:np.array=np.array([0, np.inf]),**kwargs
    ) -> Tuple:
        #calculate width in terms of indices from supplied temperature width
        step_height, rel_step_height, step_starts_idx, step_ends_idx, peaks_idx = mass_step(
            self,
            min_rel_height=min_rel_height,
            width_T=width_T,
            rel_height=.7,
            **kwargs,
        )
        steps = {f"Step {i}": idx for i, idx in enumerate(step_ends_idx, start=1)}
        self._info.steps_idx.update(steps)
        if plot:
            self.plot(
                "mass_steps",
                ax=ax,
                steps=self.step_data().sample_temp.astype(np.float64),
                y_axis="orig",
            )
        return step_height, rel_step_height, step_starts_idx, step_ends_idx, peaks_idx

    def plot(self, plot:Literal["TG","mass_steps","heat_flow","EGA", "cumsum","EGA_to_DTG","fit", "calibration", "results"], ax:Union[None, plt.Axes]=None, save:bool=False, save_dir:str=None,reference_name:str=None, **kwargs) -> plt.Axes | None:
        from ..plotting import FTIR_to_DTG, plot_fit, plot_FTIR, plot_TGA
        "plotting TG and or IR data"
        options = [
            "TG",
            "mass_steps",
            "heat_flow",
            "EGA",
            
            "cumsum",
            "EGA_to_DTG",
            "fit",
            "calibration",
            "results"
        ]
        if plot not in options:
            logger.warning(f"{plot} not in supported {options=}.")
            return
        needs_tg = ["TG", "heat_flow", "EGA_to_DTG", "mass_steps"]
        needs_ega = ["EGA",  "cumsum", "EGA_to_DTG"]
        needs_cali = [ "EGA_to_DTG","calibration"]
        
        # check requisites
        if (self.tga is None) and (plot in needs_tg):
            logger.warning("Option unavailable without TGA data.")
            return
        if self.ega is None and (plot in needs_ega):
            logger.warning("Option unavailable without EGA data.")
            return
        if self.linreg is None and (plot in needs_cali):
            logger.warning("Option unavailable without calibration.")
            return

        if plot == "EGA_to_DTG":
            return FTIR_to_DTG(self, save=save, save_dir=save_dir, **kwargs)

        if not isinstance(ax, plt.Axes) or (plot in ["calibration", "fit", "results"]):
            fig, ax = plt.subplots()

        match plot:
            case "EGA":
                if "cluster" in kwargs:
                    match args:=kwargs.get("cluster"):
                        case dict():
                            cluster, clusterargs = True, args
        
                        case bool():
                            cluster, clusterargs = args, {}

                        case _:
                            cluster, clusterargs = False, {}        
                    kwargs.pop("cluster")
                else:
                    cluster, clusterargs = True, {}

                # cluster traces if no gases were supplied
                cluster = cluster and (kwargs.get("gases") is None)

                if cluster:
                    logger.info("Clustering gases, as no 'gases=' were supplied and 'cluster' was not explicitly set to 'False'.")
                    # make cluster 
                    clusters = self.cluster(**clusterargs)
                    
                    # setup figure
                    ncols = 3
                    nrows = math.ceil(len(clusters)/ncols)
                    basew, baseh = mpl.rcParams["figure.figsize"]
                    fig, axs = plt.subplots(nrows = nrows, ncols = ncols, gridspec_kw={"hspace":.3, "wspace":.5}, figsize=[basew *ncols, baseh*nrows])

                    # iterate over clusters
                    for (clustid, gases), ax in zip(clusters.items(), axs.flatten()):
                        self.plot("EGA", gases=gases, ax=ax, title=False, y_axis="rel", **kwargs)
                        ax.set_title(f"Cluster: {clustid}") 

                else:
                    plot_FTIR(self, ax, **kwargs)

            case "cumsum":
                temp = copy.deepcopy(self)
                temp.ega.update(self.ega.filter(self._info["gases"], axis=1).cumsum())
                plot_FTIR(temp, ax, **kwargs)

            case "TG":
                plot_TGA(self,"sample_mass", ax, **kwargs)

            case"heat_flow":
                if "heat_flow" in self.tga.columns:
                    plot_TGA(self, plot, ax, **kwargs)
                else:
                    logger.warning("No heat flow data available!")

            case"mass_steps":
                if "steps" not in kwargs:
                    self.mass_step(plot=False)
                    kwargs["steps"] = self.step_data().sample_temp.astype(np.float64)
                plot_mass_steps(self,ax,**kwargs)

            case "fit":
                if self.results["fit"] == {}:
                    logger.warning(
                        'No fitting results available for plotting. Run ".fit()" first.'
                    )
                    return
                if reference_name not in self.results["fit"]:
                    logger.warning(
                        f"No fit performed with {reference_name}. Available options are {[self.results['fit'].keys()]}"
                    )
                    return
                else:
                    if len(self.results["fit"].keys()) == 1:
                        reference_name = list(self.results["fit"].keys())[0]
                    else:
                        avail_refs = [self.results['fit'].keys()]
                        warn_msg = f"Multiple fitting results available. Specify with keyword 'reference'= one of {avail_refs}"
                        logger.warning(warn_msg)
                        return
                fig, ax = plot_fit(self, reference_name, **kwargs)
                    
            case "calibration":
                if (gas := kwargs.get("gas")) and kwargs.get("gas") in self._info["gases"]:
                    x = self.xcali.get(gas)
                    y = self.ycali.get(gas)
                    linreg = self.linreg.loc[gas, :]

                    fig, ax = plt.subplots(1,2)
                    plot_calibration_single(x, y, linreg, ax[0])
                    plot_residuals_single(x, y, linreg, ax[1])
                else:
                    plot_calibration_combined(self.xcali, self.ycali, self.linreg, self.linreg.index)
            case "results":
                restype = kwargs.get("type", "fit")
                results = self.results[restype]
                if results:
                    results = pd.concat([
                        res
                        for res in results.values()
                        if isinstance(res, pd.DataFrame)
                    ])

                results = results.pint.convert_object_dtype().astype(np.float64).reset_index()
                avail_gases = results.gas.unique()
                avail_references = results.reference.unique()
                
                # validate inputs
                references = kwargs.get("references", avail_references)
                references = [ref for ref in references if ref in avail_references]
                gases = kwargs.get("gases", avail_gases)
                gases = [g for g in gases if g in avail_gases]
                if not references or not gases:
                    logger.error(f"There are no valid references or gases to plot.\nValid references are {avail_references!r}\nValid gases are {avail_gases!r}")
                    return
                # subset dataset
                data = results.query("gas in @gases & reference in @references")
                
                # validate plot arguments
                sig = signature(plot_results).parameters
                args = {key: kwargs.get(key) if kwargs.get(key) in get_args(sig[key].annotation)  else sig[key].default for key in sig.keys() if key!="data"} 
                fig, ax = plot_results(data, **args)

        if save:
            path_plots = PATHS["plots"]/ plot if not save_dir else save_dir
            if not path_plots.exists():
                path_plots.mkdir(parents=True)

            match fig:
                case dict():
                    for key, plot in fig.items():
                        path_pic = path_plots / f"{self.name}_{key}_{'_'.join(kwargs.keys())}"
                        plot.savefig(path_pic)
                case plt.Figure():
                    path_pic = path_plots / f"{self.name}_{'_'.join(kwargs.keys())}"
                    ax.get_figure().savefig(path_pic)
                case _:
                    print("no match")

            
        return ax

    def fit(
        self,
        reference_name:str,
        T_max:float=None,
        T_max_tol:float=50,
        save:bool=True,
        save_dir:str=None,
        plot:bool=True,
        presets:dict[pd.DataFrame]=None,
        mod_sample:bool=True,
        overwrite:bool=False,
        **kwargs,
    ) -> pd.DataFrame:
        "deconvolution of IR data"
        from ..fitting import fitting, get_presets
        
        if self.ega is None:
            logger.error("No EGA data to fit available.")
            return

        if (reference_name in self.results["fit"]) and mod_sample:
            if not overwrite:
                logger.warning(f"Fitting with{reference_name!r} already in results! Pass overwrite=True to redo fit.")
                results = self.results["fit"][reference_name]
            else:
                logger.warning(f"Fitting with{reference_name!r} was already in results! Overwriting.")
        
        # setting up potential output directory
        if save:
            path = (
                    PATHS["fitting"] / f'{general.time()}{reference_name}_{self._info["name"]}'
                ) if not save_dir else Path(save_dir)
            
            if not path.exists():
                path.mkdir(parents=True)
        else: 
            path = None

        if (reference_name not in self.results["fit"] or overwrite) or not mod_sample:
            # setting upper limit for data
            if T_max is None:
                T_max = self.tga["sample_temp"].max().magnitude
            elif T_max > (T_max_data := self.tga["sample_temp"].max().magnitude):
                logger.warning(f"{T_max=} exceeds maximum temperature of data ({T_max_data}).")
                T_max = self.tga["sample_temp"].max().magnitude
                logger.info(f'"T_max" has been set to {T_max_data}.')

            # load presets for deconvolution
            if presets is None:
                presets = get_presets(reference_name)

            if presets is None:
                logger.warning(f"Unable to load presets for {reference_name=}.")
                return

            for gas in presets:
                presets[gas] = presets[gas].drop(
                    presets[gas].index[presets[gas].loc[:, "center_0"] > T_max + T_max_tol]
                )

            # fitting
            if save:
                os.chdir(path)

            logger.info(
                f'Fitting of "{self.name}" according to "{reference_name}" in Fitting_parameters.xlsx is in progress ...'
            )
            temp = copy.deepcopy(self)
            temp.data = temp.data[temp.data[("env", "sample_temp")].pint.magnitude < T_max]
            peaks, profiles = fitting(temp, presets, save=save, **kwargs)
            
            logger.info("Fitting finished!")

            results = pd.concat(
                [peaks],
                keys=[(reference_name, self.name, self.sample, self.alias, self.run)],
                names=["reference", "name", "sample", "alias", "run"],
            ).pint.convert_object_dtype()
            if mod_sample:
                self.results["fit"].update({reference_name: results})
            
            if save:
                logger.info(f"Plots and results are saved.\n'{path.as_posix()=}'.")

        # plotting
        if plot:
            kwargs["save"]=save
            self.plot("fit", reference_name=reference_name, save_dir=path, **kwargs)

        if save_dir is None:
            os.chdir(PATHS["home"])

        return results

    def robustness(self, reference_name:str, plot:bool=True,**kwargs) -> tuple[pd.DataFrame, pd.DataFrame]:
        from ..fitting import robustness
        from ..classes import Worklist
        temp_wl = Worklist(self)
        data, summary = temp_wl.robustness(reference_name, plot=plot, **kwargs)
        if plot:
            temp_wl.plot("robustness")
        self.results["robustness"].update({reference_name: {"data":data,"summary":summary}})
        return data, summary

    def save(self, how: Literal["samplelog", "excel", "pickle"]="samplelog", **kwargs) -> NoneType:
        "save object or its contents as pickle file or excel"
        options = ["samplelog", "excel", "pickle"]
        if how not in options:
            logger.warning(f"{how=} not in {options=}")
            return

        # update samplelog
        samplelog(self.info.to_row(), create=True, **kwargs)
        match how:
            case "pickle":
                self.to_pickle()
            case "excel":
                self.to_excel() 
            case _:
                pass

    def to_pickle(self) -> NoneType:
        if not PATHS["output"].exists():
            os.makedirs(PATHS["output"])
        with open(PATHS["output"] / f"{self.name}.pkl", "wb") as output:
            pickle.dump(self, output, pickle.HIGHEST_PROTOCOL)

    def to_excel(self)-> NoneType:
        if not PATHS["output"].exists():
            os.makedirs(PATHS["output"])

        path = PATHS["output"] / f'{self._info["name"]}.xlsx'
        with pd.ExcelWriter(path) as writer:
            try:
                pd.DataFrame.from_dict(
                    self._info.__dict__, orient="index"
                ).to_excel(writer, sheet_name="info")
            except PermissionError:
                logger.warning(
                    f"Unable to write on {path=} as the file is opened by another program."
                )
            for key in ["tga", 'ega']:
                try:
                    if self[key] is not None:
                        self[key].pint.dequantify().rename({"":"No Unit"}).to_excel(writer, sheet_name=key)
                except PermissionError:
                    logger.warning(
                        f"Unable to write on {path=} as the file is opened by another program."
                    )
    def calibrate(self, profile:str=None,**kwargs)-> tuple[pd.DataFrame, pd.DataFrame,pd.DataFrame, pd.DataFrame] |None:
        "calibrate object"
        from ..calibration import calibrate
        if not profile:
            profile=self.profile

        self.linreg, self.stats, self.xcali, self.ycali = calibrate(profile=profile, **kwargs)

    def cluster(self, dist_metric = "correlation", clust_method = "complete", clust_crit = "distance", clust_dist_thres = .13):
        logger.info(f"Clustering EGA data using {dist_metric=}, {clust_method=}, {clust_crit=} and {clust_dist_thres=}.")
        # get ega cols
        data = self.data.ega.pint.dequantify()

        # calculate distance matrix r
        r = pdist(data.to_numpy().T, metric=dist_metric)  

        # hierarchal clustering, scale r to [0,1]
        Z = linkage(r/2, method=clust_method)                     

        # make cluster
        clusts = fcluster(Z, t=clust_dist_thres, criterion=clust_crit)  

        # make dict with {cluster id: [gases]}
        clust_cols = {i: self.data.ega.columns[clusts==i].to_list() for i in range(1, clusts.max()+1)}
        return clust_cols

    def __len__(self) -> int:
        return 1

    def __iter__(self):
        yield self

    def __getitem__(self, key):
        if key in dir(self):
            return self.__getattribute__(key)
        elif key in self.data:
            cols = self.data.columns.get_level_values(0).intersection(["env", key, "misc"])
            return self.data[cols].droplevel(0, axis=1)
        
    # def __getattr__(self, attr):
    #     if attr == "__setstate__":
    #         raise AttributeError(attr)

    #     if attr in self.data:
    #         cols = self.data.columns.get_level_values(0).intersection(["env", attr, "misc"])
    #         return self.data[cols].droplevel(0, axis=1)

    @property
    def ega(self):
        if "ega" in self.data:
            cols = self.data.columns.get_level_values(0).intersection(["env", "ega", "misc"])
            return self.data[cols].droplevel(0, axis=1)

    @property
    def tga(self):
        if "tga" in self.data:
            cols = self.data.columns.get_level_values(0).intersection(["env", "tga", "misc"])
            return self.data[cols].droplevel(0, axis=1)


    def __setitem__(self, key, value):
        self.__dict__[key] = value

    def __contains__(self, item):
        return (item in dir(self)) or (item in self.data)



class Baseline(Sample):
    def __init_subclass__(cls) -> NoneType:
        return super().__init_subclass__()

    def __repr__(self):
        attrs = ["name"]
        return f'Baseline({", ".join([f"{key}={repr(value)}" for key, value in self.__dict__.items() if key in attrs])})'

    def from_sample(self, sample:Sample, corrs: dict):
        self.name = "from data"
        self._info = SampleInfo(self.name, reference = None, alias = "Baseline", profile="from_sample", initial_mass = ureg.Quantity(0, "mg"), final_mass = ureg.Quantity(0, "mg")) 
        self._info["gases"] = []
        for name, methods in corrs.items():
            if not (sample.get(name) is not None and isinstance(sample.get(name), pd.DataFrame)):
                logger.warning(f"{name} is no correctable attribute of {sample.name}.")
                continue
            else:
                data = sample[name].copy()
                logger.debug(f"Correcting {name} data of shape {data.shape}")
                if name == "ega":
                    self._info["gases"] = sample.info["gases"]
            all_signals = data.columns
            
            # nomatch = list(set(signal for pattern in methods.keys() for signal in all_signals if not re.match(pattern, signal)))
            nomatches = [{signal for signal in all_signals if not re.match(pattern, signal)} for pattern in methods.keys()]
            nomatch = list(ft.reduce(lambda x,y: x&y, nomatches))
            logger.debug(f"Ignore columns: {nomatch!r} from {data.columns!r}")
            data.update(data.loc[:, nomatch].apply(lambda x: np.zeros_like(x)))

            for pattern, method in methods.items():
                signals = [signal for signal in all_signals if re.match(pattern, signal)]
                if not signals:
                    logger.debug(f"{pattern!r} did not match any signal!")
                    continue

                kwargs = method.get("kwargs", {})
                match method.get("method", "none"):
                    case "als":
                        fn = lambda x: corrections.baseline_als(x.astype(np.float64), **kwargs)
                    case "arpls":
                        fn = lambda x: corrections.baseline_arpls(x.astype(np.float64), **kwargs)
                    case "min":
                        fn = lambda x: np.ones_like(x) * x.min()
                    case "const":
                        fn= lambda x: corrections.baseline_const(x.astype(np.float64), **kwargs)
                    case "debug":
                        fn = lambda x: print(x)
                    case "none":
                        fn = lambda x: np.zeros_like(x)
                    case _:
                        fn = lambda x: np.zeros_like(x)
                
                logger.debug(f"Correcting {signals=!r}")
                logger.debug(f"...with {method=!r}, using function {getsource(fn).strip()!r}")
                data.update(data[signals].apply(fn))
            idx_colnames = ['time', 'sample_temp', 'reference_temp', 'sample_mass']
            index_cols = sample[name].filter(items=idx_colnames)
            self[name] = pd.concat([index_cols, data.drop(idx_colnames, axis=1, errors="ignore")], axis=1)
        return self