# Script to replicate experiments of paper
# "Improving Directions in Mixed Integer Bilevel Linear Optimization"
# Battista F. & Ted K. Ralphs
# Last edited 2026
#
# Same figures as make_plots_id_paper.py, drawn as ECDFs instead of
# performance and baseline profiles. The data are processed exactly as in
# that script: the same summary CSV files, the same processTable, and the
# same dropFilter with the same scenario sets.

import os
import sys
import pandas as pd

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
from performance_plots import *


def plotECDF(
        df, versions, plotname="ecdf_profile",
        plottitle="ECDF",
        xlabel="Value", xmin=None, xmax=None, logx=True, censor=1e10,
        legendnames={}, versionlegend=False
):
    """
    Generate an ECDF plot for the given dataframe.
    Assume data given are in number types.
    x-axis label: the measure itself, on its own scale;
    y-axis label: fraction of instances.
    Input:
        df: instances as index, field-to-plot as columns
        plotname: name of the plot
        xlabel: label of the measure on the x-axis
        xmin: the smallest x-ticker to display; set by xlim
        xmax: the largest x-ticker to display; set by xlim
        logx: use a logarithmic x-axis
        censor: values at or above this are treated as "not reached", so the
            curve plateaus at the fraction of instances with a value
        legendnames: a dictionary contains legend name; using df col name if not given
    """

    fig, ax = plt.subplots(1, 1)

    # if given legend name len != col #, use defualt column name
    if legendnames and (len(legendnames) != len(df.columns)):
        legendnames = {}

    col_list = [
        col for col in df.columns.values.tolist() if col[0] != "virtual_best"
    ]
    colors = get_plot_colors(len(col_list))

    # every curve is drawn over the same instance set, so unsolved instances
    # are kept in the denominator and each curve plateaus at the fraction of
    # instances that method actually reached
    num_inst = len(df)

    # collect the values once, to fix a common x-range for all the curves
    values = {}
    for col in col_list:
        val = pd.to_numeric(df[col], errors="coerce").dropna()
        values[col] = val[val < censor]

    observed = pd.concat(values.values()) if values else pd.Series(dtype=float)

    if xmin is None:
        xmin = float(observed.min()) if len(observed) else 0.0
    if xmax is None:
        xmax = float(observed.max()) if len(observed) else 1.0
    if logx and xmin <= 0:
        # a logarithmic axis cannot show 0; start at the smallest value that
        # is actually in the data instead
        positive = observed[observed > 0]
        xmin = float(positive.min()) if len(positive) else 0.01
    if xmax <= xmin:
        xmax = xmin * 10 if logx else xmin + 1

    for i, col in enumerate(col_list):
        val = values[col].clip(lower=xmin, upper=xmax)

        # the ECDF itself: sorted values against the fraction at or below each
        x_val = np.sort(val.values)
        y_val = np.arange(1, len(x_val) + 1) / num_inst

        # start on the left edge and hold the plateau out to the right edge
        plateau = y_val[-1] if len(y_val) else 0.0
        x_val = np.concatenate(([xmin], x_val, [xmax]))
        y_val = np.concatenate(([0.0], y_val, [plateau]))

        if legendnames:
            ax.step(
                x_val, y_val, where="post", label=legendnames[col], color=colors[i]
            )
        elif versionlegend:
            ax.step(
                x_val, y_val, where="post", label=col[0]+':'+versions[col[1]],
                color=colors[i]
            )
        else:
            ax.step(x_val, y_val, where="post", label=col[0], color=colors[i])

    # set plot properties
    if logx:
        ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-0.02, 1.05)
    ax.tick_params(axis="both", direction="in", right=True)

    # set other figure elements
    ax.set_title(plottitle)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Fraction of instances")
    ax.legend(
        loc="upper left",
        markerscale=1.25,
        frameon=True,
        labelspacing=0.35,
        fontsize="small",
    )

    fig.tight_layout()
    fig.savefig(plotname, dpi=fig.dpi)
    plt.close(fig)


# Per-measure axis settings.
#   censor: values at or above this are not reached. dropFilter already puts
#     1e11 where a run did not solve, so the default covers cpu and the
#     counts; the gap needs its own, since 1e6 marks "no feasible solution".
ecdfCols = {
    "cpu":               {"label": "CPU Time (s)",                      "logx": True,
                          "xmin": 0.01, "xmax": 3600},
    "nodes":             {"label": "Nodes Processed",                   "logx": True,
                          "xmin": 1,    "xmax": None},
    "idic_ifd_time":     {"label": "Finding IFDs total CPU Time (s)",   "logx": True,
                          "xmin": 0.01, "xmax": None},
    "idic_ifd_avg_time": {"label": "Finding IFDs average CPU Time (s)", "logx": True,
                          "xmin": None, "xmax": None},
    "gap":               {"label": "Gap (%)",                           "logx": False,
                          "xmin": 0,    "xmax": 100,  "censor": 1e6},
}


def makeECDF(df_src, ds, col, versions, figuresDir, figname, versionlegend):
    """
    Take one measure out of a filtered frame and draw its ECDF.
    """
    cfg = ecdfCols[col]

    df_sub = df_src.xs(
                    (ds, col), level=["datasets", "fields"], axis=1, drop_level=True
                ).copy()

    plotfilepath = os.path.join(figuresDir, figname + ".pdf")

    # runs that did not solve the instance are censored, so each curve
    # plateaus at the fraction of instances that method actually solved
    plotECDF(
        df_sub, versions,
        plotname=plotfilepath,
        plottitle = "ECDF: "+cfg["label"]+" ("+ds+")",
        xlabel=cfg["label"], xmin=cfg["xmin"], xmax=cfg["xmax"], logx=cfg["logx"],
        censor=cfg.get("censor", 1e10),
        versionlegend = versionlegend
    )


def make_plots_improving_directions_ecdf(params):
    """
        Make ECDF plots for improving directions paper BatRalImproving25.
    """

    versions = {
        'idbc':'idBC',
    }

    scenarios = {
        #### BatRalImproving25 (ID paper)
        'idBC-LS-k_2-dBnd_Inf_fracB'   : "idB&C-LS-k_2 (frac)",
        'idBC-LS-k_3-dBnd_Inf_fracB'   : "idB&C-LS-k_3 (frac)",
        'idBC-LS-k_2-dBnd_10_Inf_fracB': 'idB&C-LS-k_2-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_0_10_fracB'  : 'idB&C-LS-k_3-dBnd_0_10 (frac)',
        'idBC-LS-k_3-dBnd_10_Inf_fracB': 'idB&C-LS-k_3-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_8_Inf_fracB' : 'idB&C-LS-k_3-dBnd_8_Inf (frac)',
        'idBC-LS-k_3-dBnd_12_Inf_fracB': 'idB&C-LS-k_3-dBnd_12_Inf (frac)',
        'idBC-LS-k_4-dBnd_10_Inf_fracB': 'idB&C-LS-k_4-dBnd_10_Inf (frac)',
        'idBC-LS-k_5-dBnd_10_Inf_fracB': 'idB&C-LS-k_5-dBnd_10_Inf (frac)',
        "idBC-MILP_fracB"              : "idB&C-MILP (frac)",
        'idBC-k_2-MILP_fracB'          : 'idB&C-MILP-k_2 (frac)',
        'idBC-k_4-MILP_fracB'          : 'idB&C-MILP-k_4 (frac)',
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
        "MibS_1_2_defaultB"            : "MibS (default)",
        "MibS_1_2_IDIC_defaultB"       : "MibS IDIC-MILP (default)",
        "MibS_1_2-LS-k_2_defaultB"     : "MibS IDIC-LS-k_2 (default)",
    }

    displayCols = {
        'cpu': 'CPU Search Time',
        'nodes': 'Number of Processed Nodes',
        'gap': 'Final Gap',
        'root_gap': 'Root Gap',
        '100_gap': 'Gap After 100 Nodes',
        'solved': 'Solved',
        'vf_solved': 'Number of VF problem solved',
        'ub_solved': 'Number of UB problem solved',
        'objval': 'Object Value',
        'cg_called': 'CG Calls',
        'num_cuts': 'Number of Cuts',
        'cut_time': 'Cut Generation Time',
        'time_per_cg_call': 'Time Per CG Call',
        'idic_ifd_time': "Finding IFDs CPU Time",
        'idic_ifd_avg_time': "Finding IFDs Average CPU Time",
    }

    versionlegend = False

    plotDir = os.path.join(params['outputDir'], "figures_ecdf")

    os.makedirs(plotDir, exist_ok=True)

    ################################################################################################
    #            IBLP DATASET                                                                      #
    ################################################################################################
    aggrDataSName = "IBLP"

    dataSets = [
        "iblpDen",
        "iblpDen2",
        "iblpZhang",
        "iblpZhang2",
        'iblpFis'
    ]

    print("Dataset: "+aggrDataSName)

    file_csv_in = os.path.join(params['outputDir'], "summary_" + aggrDataSName + ".csv")

    try:
        df_r = pd.read_csv(file_csv_in)
    except FileNotFoundError:
        print("{} does not exist.".format(file_csv_in))
        print("Run make_plots.py --makePlotsImprovingDirectionsPaper first "
              "to produce the summary files.")
        return
    else:
        print("Reading from", file_csv_in)
        set_cond = df_r["scenario"].isin(scenarios.values())
        try:
            set_cond |= df_r["dataset"].isin(dataSets)
        except:
            pass
        df_r = df_r[set_cond]

    df_proc = processTable(df_r, displayCols, writeLTX=False)

    # =============================================================================================
    #   Figures 8 and 9
    # =============================================================================================

    scenariosToPlot = {
        'idBC-LS-k_2-dBnd_Inf_fracB'   : "idB&C-LS-k_2 (frac)",
        "idBC-LS-k_3-dBnd_Inf_fracB"   : "idB&C-LS-k_3 (frac)",
        'idBC-LS-k_2-dBnd_10_Inf_fracB': 'idB&C-LS-k_2-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_10_Inf_fracB': 'idB&C-LS-k_3-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_8_Inf_fracB' : 'idB&C-LS-k_3-dBnd_8_Inf (frac)',
        'idBC-LS-k_3-dBnd_12_Inf_fracB': 'idB&C-LS-k_3-dBnd_12_Inf (frac)',
        'idBC-LS-k_4-dBnd_10_Inf_fracB': 'idB&C-LS-k_4-dBnd_10_Inf (frac)',
        "idBC-MILP_fracB"              : "idB&C-MILP (frac)",
        'idBC-k_2-MILP_fracB'          : 'idB&C-MILP-k_2 (frac)',
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
    }

    figuresDir = os.path.join(plotDir, "figures_8")
    os.makedirs(figuresDir, exist_ok=True)

    print("   Figure 8")

    dataSets = [aggrDataSName]
    ds = dataSets[0]

    df_all_solved, df_solved, df_has_soln = dropFilter(df_proc, scenariosToPlot, ds)

    # CPU Time
    # =============================================================================================
    col = 'cpu'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_8_a_ecdf_"+col+"_"+ds, versionlegend)

    # Nodes
    # =============================================================================================
    col = 'nodes'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_8_b_ecdf_"+col+"_"+ds, versionlegend)

    figuresDir = os.path.join(plotDir, "figures_9")
    os.makedirs(figuresDir, exist_ok=True)

    print("   Figure 9")

    # IFD Time
    # =============================================================================================
    col = 'idic_ifd_time'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_9_a_ecdf_"+col+"_"+ds, versionlegend)

    # Avg IFD Time
    # =============================================================================================
    col = 'idic_ifd_avg_time'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_9_b_ecdf_"+col+"_"+ds, versionlegend)

    # =============================================================================================
    #   Figures 12 (a)---(d)
    # =============================================================================================
    scenariosToPlot = {
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
        "MibS_1_2_defaultB"            : "MibS (default)",
        "MibS_1_2_IDIC_defaultB"       : "MibS IDIC-MILP (default)",
        "MibS_1_2-LS-k_2_defaultB"     : "MibS IDIC-LS-k_2 (default)"
    }

    figuresDir = os.path.join(plotDir, "figures_12")
    os.makedirs(figuresDir, exist_ok=True)

    print("   Figure 12")

    dataSets = [aggrDataSName]
    ds = dataSets[0]

    df_all_solved, df_solved, df_has_soln = dropFilter(df_proc, scenariosToPlot, ds)

    # CPU Time
    # =============================================================================================
    col = 'cpu'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_12_a_ecdf_"+col+"_"+ds, versionlegend)

    # Gap, on the same instance set the cumulative profile used
    # =============================================================================================
    col = 'gap'
    print("      Creating ECDF for "+col)
    makeECDF(df_has_soln, ds, col, versions, figuresDir,
             "figure_12_b_ecdf_"+col+"_"+ds, versionlegend)

    # =============================================================================================
    #   Figures 13 (a) and (b)
    # =============================================================================================
    scenariosToPlot = {
        'idBC-LS-k_2-dBnd_Inf_fracB'   : "idB&C-LS-k_2 (frac)",
        "idBC-LS-k_3-dBnd_Inf_fracB"   : "idB&C-LS-k_3 (frac)",
        'idBC-LS-k_2-dBnd_10_Inf_fracB': 'idB&C-LS-k_2-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_0_10_fracB'  : 'idB&C-LS-k_3-dBnd_0_10 (frac)',
        'idBC-LS-k_3-dBnd_10_Inf_fracB': 'idB&C-LS-k_3-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_12_Inf_fracB': 'idB&C-LS-k_3-dBnd_12_Inf (frac)',
        'idBC-LS-k_4-dBnd_10_Inf_fracB': 'idB&C-LS-k_4-dBnd_10_Inf (frac)',
        'idBC-LS-k_5-dBnd_10_Inf_fracB': 'idB&C-LS-k_5-dBnd_10_Inf (frac)',
        "idBC-MILP_fracB"              : "idB&C-MILP (frac)",
        'idBC-k_2-MILP_fracB'          : 'idB&C-MILP-k_2 (frac)',
        'idBC-k_4-MILP_fracB'          : 'idB&C-MILP-k_4 (frac)',
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
        "MibS_1_2_defaultB"            : "MibS (default)",
        "MibS_1_2_IDIC_defaultB"       : "MibS IDIC-MILP (default)",
        "MibS_1_2-LS-k_2_defaultB"     : "MibS IDIC-LS-k_2 (default)"
    }

    figuresDir = os.path.join(plotDir, "figures_13")
    os.makedirs(figuresDir, exist_ok=True)

    print("   Figure 13")

    dataSets = [aggrDataSName]
    ds = dataSets[0]

    df_all_solved, df_solved, df_has_soln = dropFilter(df_proc, scenariosToPlot, ds)

    # CPU Time
    # =============================================================================================
    col = 'cpu'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_13_a_ecdf_"+col+"_"+ds, versionlegend)

    ################################################################################################
    #            INTERDICTION DATASET                                                              #
    ################################################################################################
    aggrDataSName = "Interdiction"

    dataSets = [
        "interKpShi",
        "interDen"
    ]

    print("Dataset: "+aggrDataSName)

    file_csv_in = os.path.join(params['outputDir'], "summary_" + aggrDataSName + ".csv")

    try:
        df_r = pd.read_csv(file_csv_in)
    except FileNotFoundError:
        print("{} does not exist.".format(file_csv_in))
        print("Run make_plots.py --makePlotsImprovingDirectionsPaper first "
              "to produce the summary files.")
        return
    else:
        print("Reading from", file_csv_in)
        set_cond = df_r["scenario"].isin(scenarios.values())
        try:
            set_cond |= df_r["dataset"].isin(dataSets)
        except:
            pass
        df_r = df_r[set_cond]

    df_proc = processTable(df_r, displayCols, writeLTX=False)

    # ===============================
    #   Figures 10 and 11
    # ===============================
    scenariosToPlot = {
        'idBC-LS-k_2-dBnd_Inf_fracB'   : "idB&C-LS-k_2 (frac)",
        "idBC-LS-k_3-dBnd_Inf_fracB"   : "idB&C-LS-k_3 (frac)",
        'idBC-LS-k_2-dBnd_10_Inf_fracB': 'idB&C-LS-k_2-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_10_Inf_fracB': 'idB&C-LS-k_3-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_8_Inf_fracB' : 'idB&C-LS-k_3-dBnd_8_Inf (frac)',
        'idBC-LS-k_3-dBnd_12_Inf_fracB': 'idB&C-LS-k_3-dBnd_12_Inf (frac)',
        'idBC-LS-k_4-dBnd_10_Inf_fracB': 'idB&C-LS-k_4-dBnd_10_Inf (frac)',
        "idBC-MILP_fracB"              : "idB&C-MILP (frac)",
        'idBC-k_2-MILP_fracB'          : 'idB&C-MILP-k_2 (frac)',
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
    }

    figuresDir = os.path.join(plotDir, "figures_10")
    os.makedirs(figuresDir, exist_ok=True)

    print("   Figure 10")

    dataSets = [aggrDataSName]
    ds = dataSets[0]

    df_all_solved, df_solved, df_has_soln = dropFilter(df_proc, scenariosToPlot, ds)

    # CPU Time
    # =============================================================================================
    col = 'cpu'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_10_a_ecdf_"+col+"_"+ds, versionlegend)

    # Nodes
    # =============================================================================================
    col = 'nodes'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_10_b_ecdf_"+col+"_"+ds, versionlegend)

    figuresDir = os.path.join(plotDir, "figures_11")
    os.makedirs(figuresDir, exist_ok=True)

    print("   Figure 11")

    # IFD Time
    # =============================================================================================
    col = 'idic_ifd_time'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_11_a_ecdf_"+col+"_"+ds, versionlegend)

    # Avg IFD Time
    # =============================================================================================
    col = 'idic_ifd_avg_time'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_11_b_ecdf_"+col+"_"+ds, versionlegend)

    # ===============================
    #   Figures 12 (e) and (f)
    # ===============================
    scenariosToPlot = {
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
        "MibS_1_2_defaultB"            : "MibS (default)",
        "MibS_1_2_IDIC_defaultB"       : "MibS IDIC-MILP (default)",
        "MibS_1_2-LS-k_2_defaultB"     : "MibS IDIC-LS-k_2 (default)"
    }

    figuresDir = os.path.join(plotDir, "figures_12")

    print("   Figure 12")

    dataSets = [aggrDataSName]
    ds = dataSets[0]

    df_all_solved, df_solved, df_has_soln = dropFilter(df_proc, scenariosToPlot, ds)

    # CPU Time
    # =============================================================================================
    col = 'cpu'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_12_c_ecdf_"+col+"_"+ds, versionlegend)

    # ===============================
    #   Figures 13 (c) and (d)
    # ===============================
    scenariosToPlot = {
        'idBC-LS-k_2-dBnd_Inf_fracB'   : "idB&C-LS-k_2 (frac)",
        "idBC-LS-k_3-dBnd_Inf_fracB"   : "idB&C-LS-k_3 (frac)",
        'idBC-LS-k_2-dBnd_10_Inf_fracB': 'idB&C-LS-k_2-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_0_10_fracB'  : 'idB&C-LS-k_3-dBnd_0_10 (frac)',
        'idBC-LS-k_3-dBnd_10_Inf_fracB': 'idB&C-LS-k_3-dBnd_10_Inf (frac)',
        'idBC-LS-k_3-dBnd_12_Inf_fracB': 'idB&C-LS-k_3-dBnd_12_Inf (frac)',
        'idBC-LS-k_4-dBnd_10_Inf_fracB': 'idB&C-LS-k_4-dBnd_10_Inf (frac)',
        'idBC-LS-k_5-dBnd_10_Inf_fracB': 'idB&C-LS-k_5-dBnd_10_Inf (frac)',
        "idBC-MILP_fracB"              : "idB&C-MILP (frac)",
        'idBC-k_2-MILP_fracB'          : 'idB&C-MILP-k_2 (frac)',
        'idBC-k_4-MILP_fracB'          : 'idB&C-MILP-k_4 (frac)',
        "MibS_onlyIDIC_fracB"          : "MibS only IDICs (frac)",
        "MibS_1_2_defaultB"            : "MibS (default)",
        "MibS_1_2_IDIC_defaultB"       : "MibS IDIC-MILP (default)",
        "MibS_1_2-LS-k_2_defaultB"     : "MibS IDIC-LS-k_2 (default)"
    }

    figuresDir = os.path.join(plotDir, "figures_13")

    print("   Figure 13")

    dataSets = [aggrDataSName]
    ds = dataSets[0]

    df_all_solved, df_solved, df_has_soln = dropFilter(df_proc, scenariosToPlot, ds)

    # CPU Time
    # =============================================================================================
    col = 'cpu'
    print("      Creating ECDF for "+col)
    makeECDF(df_solved, ds, col, versions, figuresDir,
             "figure_13_b_ecdf_"+col+"_"+ds, versionlegend)


if __name__ == "__main__":

    from parameters import Parameters

    params = Parameters()
    params.parse()

    make_plots_improving_directions_ecdf(params)

    print("")
    print("ECDF plots written to",
          os.path.join(params['outputDir'], "figures_ecdf"))
