import copy
from pathlib import Path
from turtle import color

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter, ScalarFormatter
import numpy as np
import pandas as pd
import scipy as sp
import pint
from itertools import cycle

from ..config import MERGE_CELLS, PATHS, SEP, UNITS
from .utils import get_label, make_title, ylim_auto

import logging

logger = logging.getLogger(__name__)
ureg = pint.get_application_registry()


def plot_TGA(
    sample,
    plot,
    ax,
    x_axis="sample_temp",
    y_axis="orig",
    ylim="auto",
    xlim=(None, None),
    legend=True,
    title=True,
):
    "plot TG data"

    ax_dtg = ax.twinx()
    x = copy.deepcopy(sample.tga[x_axis])
    lines = []

    # adjusting y data
    time_unit = UNITS.get("time", "min")
    temp_unit = sample.tga.sample_temp.pint.units

    if y_axis == "rel":
        y = (sample.tga[plot] / sample.reference_mass).pint.to("percent")
        y_dtg = (sample.tga["dtg"] / sample.reference_mass).pint.to(f"percent/{time_unit}")     
    elif y_axis == "orig":
        y = sample.tga[plot]
        y_dtg = sample.tga["dtg"].pint.to(UNITS.get("dtg","mg/min")) #* dtg_time_factor  # turning dtg from mg/s in mg/min
    
    # adjusting x data if x_axis == time and constructing y-axis for temperature
    if x_axis == "time":
        x = x.pint.to(time_unit)
        ax_temp = ax.twinx()
        (l_temp, ) = ax_temp.plot(
            x,
            sample.tga["sample_temp"],
            label=get_label('sample_temp'),
            ls="dashdot",
            color="black",
        )
        ax_temp.spines["right"].set_position(("axes", 1.2))
        ax_temp.set_ylabel(f"{get_label('sample_temp')} {SEP} {temp_unit}")
        lines.append(l_temp)

    if ylim == "auto":  # only select relevant range of x data, to auto-scale the y axis
        x, y, ylim = ylim_auto(x, y, xlim)
        x, y_dtg, ylim = ylim_auto(x, y_dtg, xlim)

    # actual plotting
    ## setting axis labels according to y_axis
    ylabel_dtg = f"{get_label('dtg')} {SEP} {y_dtg.pint.units}"
    ylabel = f"{get_label(plot)} {SEP} {y.pint.units}"
    (l_y,) = ax.plot(x, y, ls="-", color="C0", label=get_label(plot))
    (l_dtg,) = ax_dtg.plot(x, y_dtg, ls="--", color="C1", label=get_label("dtg"))
    lines = [l_y, l_dtg] + lines

    ## setting labels
    ax.set_xlabel(f"{get_label(x_axis.lower())} {SEP} {x.pint.units}")
    ax.set_ylabel(ylabel)
    ax.set_ylim(ylim)
    ax.set_xlim(xlim)
    ax_dtg.set_ylabel(ylabel_dtg)

    ## adjust color of axis labels
    ax.yaxis.label.set_color(l_y.get_color())
    ax_dtg.yaxis.label.set_color(l_dtg.get_color())

    ## set ticks
    ax_dtg.set_yticks(
        np.linspace(ax_dtg.get_yticks()[0], ax_dtg.get_yticks()[-1], len(ax.get_yticks()))
    )
    ax.set_yticks(
        np.linspace(ax.get_yticks()[0], ax.get_yticks()[-1], len(ax_dtg.get_yticks()))
    )

    ## optional title and legend
    if title == True:
        ax.set_title(make_title(sample))
    elif isinstance(title, str):
        ax.set_title(title)
    
    if legend:
        ax.legend(lines, [l.get_label() for l in lines])


def plot_FTIR(
    sample,
    ax,
    gases=[],
    x_axis="sample_temp",
    y_axis="orig",
    xlim=[None, None],
    legend=True,
    title=True,
    merge_log=1
):
    "plot IR data"
    # gases = set([gas.upper() for gas in gases])
    colors = cycle(plt.rcParams["axes.prop_cycle"].by_key()["color"])

    x = copy.deepcopy(sample.ega[x_axis])

    # catching possible input errors
    if sample.linreg is not None:
        calibrated = set(sample.linreg.index)
    else:
        calibrated = set()
    on_axis = set(sample.info["gases"])
    if len(gases) == 0:
        match y_axis:
            case "rel_mol":
                intersection = calibrated & on_axis
                if len(on_axis - calibrated) != 0:
                    logger.info(
                        f"{', '.join([gas for gas in list(on_axis - calibrated)])} not calibrated. Proceeding with {', '.join([gas for gas in intersection])}."
                    )
                gases = intersection
            case "orig" | "rel":
                gases = on_axis

    else:
        match y_axis:
            case "rel_mol":
                gases = set(gases)
                intersection = calibrated & on_axis & gases
                if len(gases - calibrated) != 0:
                    logger.warning(
                        f"{', '.join([gas for gas in gases - calibrated])} not calibrated."
                    )
                if len(intersection) != 0:
                    logger.debug(
                        f"Proceeding with {', '.join([gas for gas in intersection])}."
                    )
                    gases = intersection
                else:
                    logger.error(
                        "None of supplied gases was found in IR data and calibrated."
                    )
                    return
            case "orig" | "rel":
                gases = set(gases)
                intersection = on_axis & gases
                if len(gases - on_axis) != 0:
                    logger.warning(
                        f"{', '.join([gas for gas in gases - on_axis])} not found in IR data."
                    )
                if len(intersection) != 0:
                    logger.debug(
                        f"Proceeding with {', '.join([gas for gas in intersection])}."
                    )
                    gases = intersection
                else:
                    logger.error("None of supplied gases was found in IR data.")
                    return
    gases = list(gases)

    # sort gases by rounded log maximum intensity
    gases = (
        sample.ega[gases]
        .abs()
        .apply(["max"])
        .pint.convert_object_dtype()
        .astype(np.float64)
        .replace(0, pd.NA)
        .dropna(axis=1)
        .apply(lambda x: np.log10(x))
        .astype(int)
        .T.sort_values("max")
        .transform(lambda x: x-np.mod(x, merge_log))
    )

    # setup figure
    graphs = []
    graphs.append(ax)
    graphs[0].set_xlabel(f"{get_label(x_axis.lower())} {SEP} ${UNITS.get(x_axis.lower(), '?')}$")
    color = next(colors)
    if x_axis == "time":
        x = x.pint.to(UNITS.get("time", "min"))
    match y_axis:
        case "orig":
            #graphs[0].set_ylabel(f"{get_label(gases[0])} {SEP} ${UNITS.get('int_ega', '?')}$")
            graphs[0].yaxis.label.set_color(color)
        case "rel_mol":
            graphs[0].set_ylabel(
                f"${UNITS.get('molar_amount', '?')}\\,{UNITS.get('sample_mass', '?')}^{{-1}}\\,{UNITS.get('time', '?')}^{{-1}}$"
            )
        case "rel":
            graphs[0].set_ylabel("relative intensity")
            graphs[0].yaxis.set_major_formatter(PercentFormatter(xmax=1))

    # plot data and append secondary, third... y-axis on right side if necessary
    oldlog = gases.iloc[0].values
    i = 0
    gases_axes = {}
    axlocx = -.25
    for k, (gas, logscale) in enumerate(gases.iterrows()):
        gases_axes.update({gas:color})
        newlog = logscale.values[0]
        match y_axis:
            case "orig":
                y = sample.ega[gas].astype(np.float64)
                graphs[i].plot(x, y, color=color, label=gas)
                color = next(colors)
                if oldlog != newlog or k==len(gases)-1:
                    # finish previous axis
                    ngases = len(gases_axes)
                    dy = 1 / ngases
                    for j, (gas_axes, col_gas) in enumerate(gases_axes.items()):
                        yoff = 1-dy*(j+.5)
                        graphs[i].text(axlocx+.1, yoff, get_label(gas_axes), transform = ax.transAxes, color=col_gas)#, bbox={"edgecolor":"grey","facecolor":"white","boxstyle":"round"})
                    
                    # nticks = max(2, 12-(ngases+ngases%2)) 
                    # ticks = np.linspace(
                    #         graphs[i].get_yticks()[0],
                    #         graphs[i].get_yticks()[-1],
                    #         nticks,
                    #     )
                    # graphs[i].set_yticks(ticks)
                    graphs[i].yaxis.set_major_formatter(ScalarFormatter())
                    graphs[i].yaxis.get_major_formatter().set_powerlimits((newlog, newlog+1))
                    gases_axes = {}

                    # add new axis on the side
                    if k>0 and k!=len(gases)-1:
                        i+=1
                        axlocx = 1 + (i - 1) * .25
                        graphs.append(graphs[0].twinx())
                        graphs[i].spines["right"].set_position(("axes", axlocx))
                        graphs[i].yaxis.get_offset_text().set_x(axlocx)
                     
                oldlog = newlog
                
                
                
            case "rel_mol":
                tot_area = sample.ega[gas].sum().magnitude
                tot_mol = (
                    (tot_area - sample.linreg["intercept"][gas])
                    / sample.linreg["slope"][gas]
                    / sample.reference_mass
                )
                y = sample.ega[gas] / tot_area * tot_mol
                graphs[0].plot(x, y, label=get_label(gas))
            case "rel":
                y = sample.ega[gas] / sample.ega[gas].max()
                graphs[0].plot(x, y, label=get_label(gas))

    if legend:
        if y_axis.startswith("rel"):
            ax.legend(
                loc="center left",
                bbox_to_anchor=(1, 0.5),
                frameon=False,
                ncols=divmod(len(gases), 15)[0] + 1,
            )

    if title == True:
        graphs[0].set_title(make_title(sample))

    graphs[0].set_xlim(xlim)


def FTIR_to_DTG(
    sample,
    x_axis="sample_temp",
    save=False,
    gases=[],
    legend=True,
    y_axis=None,
    xlim=[None, None],
    title=True,
    ylim=None,
    save_dir=None,
):
    """Reconstruct DTG from IR data calibrated at the same sampling interval."""
    gases_temp = set(gases)

    # catching possible input errors
    try:
        calibrated = set(sample.linreg.index)
    except AttributeError:
        calibrated = set()
    on_axis = set(sample.info["gases"])
    if len(gases) == 0:
        intersection = calibrated & on_axis
        if calibrated != on_axis:
            logger.warning(
                f"{', '.join([gas for gas in list(on_axis - calibrated)])} not calibrated. "
            )
            logger.info(f'Proceeding with {", ".join([gas for gas in intersection])}.')
        gases_temp = list(intersection)

    else:
        intersection = calibrated & on_axis & gases_temp
        if len(gases_temp - calibrated) != 0:
            logger.warning(
                "{} not calibrated.".format(
                    ", ".join([gas for gas in (gases_temp - calibrated)])
                )
            )
        if len(intersection) != 0:
            logger.info(f"Proceeding with {', '.join([gas for gas in intersection])}.")
            gases_temp = list(intersection)
            gases_temp.sort(key=lambda i: gases.index(i) if i in gases else len(gases))
        else:
            logger.error("None of supplied gases was found in IR data and calibrated.")
            return

    gases = gases_temp
    if not gases:
        logger.error("No calibrated gases found in IR data.")
        return

    # The two views share their index. Only drop rows missing a plotted channel.
    tga = sample.tga
    data = pd.concat([tga[["time", "sample_temp", "dtg"]], sample.ega[gases]], axis=1).dropna()
    if len(data) < 2:
        logger.error("Not enough data to reconstruct DTG.")
        return

    # integrate_peaks uses sample indices. Convert each reading's share of the
    # calibrated mass to a rate with the same interval as Sample.post_init_tga.
    interval = tga.time.diff().median()
    if not np.isfinite(interval.magnitude) or interval.magnitude <= 0:
        logger.error("A positive sampling interval is required to reconstruct DTG.")
        return

    dtg = data.dtg.pint.to(UNITS["dtg"])
    time = data.time.pint.to(UNITS["time"])
    temperature = data.sample_temp.pint.to(UNITS["sample_temp"])
    rates = np.zeros((len(gases), len(data)))
    for i, gas in enumerate(gases):
        signal = data[gas].pint.magnitude.to_numpy(dtype=float)
        area = sp.integrate.simpson(signal)
        if area == 0:
            continue
        mass = (
            (area - sample.linreg["intercept"][gas])
            / sample.linreg["slope"][gas]
            * sample.linreg["molmass"][gas]
        )
        rates[i] = signal / area * (mass / interval).to(dtg.pint.units).magnitude

    fig = plt.figure(constrained_layout=True)
    gs = fig.add_gridspec(8, 1)
    stack = fig.add_subplot(gs[:-1, 0])
    error = fig.add_subplot(gs[-1, 0], sharex=stack)
    if title is True:
        stack.set_title(make_title(sample))

    x = {"time": time, "sample_temp": temperature}[x_axis]
    stack.stackplot(x.pint.magnitude, rates, labels=[get_label(gas) for gas in gases])
    stack.plot(x.pint.magnitude, dtg.pint.magnitude, label=get_label("dtg"))
    stack.set_ylabel(f"{get_label('dtg')} {SEP} {dtg.pint.units}")
    stack.tick_params(labelbottom=False)
    stack.set_xlim(xlim)
    if ylim is not None:
        stack.set_ylim(ylim)

    if x_axis == "time":
        temp = stack.twinx()
        temp.plot(
            x.pint.magnitude, temperature.pint.magnitude,
            ls="dashed", color="black", label=get_label("sample_temp"),
        )
        temp.set_ylabel(f"{get_label('sample_temp')} {SEP} {temperature.pint.units}")

    if legend:
        fig.legend(loc="outside right center", frameon=False)

    error.plot(x.pint.magnitude, dtg.pint.magnitude - rates.sum(axis=0))
    error.axhline(0, ls="dashed")
    error.set_ylabel(rf"$\Delta$ {SEP} {dtg.pint.units}")
    error.set_xlabel(f"{get_label(x_axis)} {SEP} {x.pint.units}")

    if save:
        plot_dir = Path(save_dir) if save_dir else PATHS["plots"] / "IRDTG"
        output_dir = Path(save_dir) if save_dir else PATHS["output"]
        plot_dir.mkdir(parents=True, exist_ok=True)
        output_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(plot_dir / f"{sample.name}_IRDTG.png")
        out = pd.DataFrame({
            "time": time.pint.magnitude,
            "sample_temp": temperature.pint.magnitude,
        })
        out[gases] = rates.T
        out["dtg"] = dtg.pint.magnitude
        out.to_excel(output_dir / f"{sample.name}_IRDTG.xlsx", merge_cells=MERGE_CELLS)

    return stack
