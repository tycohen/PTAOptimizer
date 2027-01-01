from os import path
import math
import numpy as np
import matplotlib.pyplot as plt

def passband_shapes(telnoise, instr_name, lower_max=None, upper_min=None,
                    show_gain=True, figsize=(12, 6),
                    fontsize=12,
                    ylim=None, grid=False,
                    show_title=False, dashed_gain=False,
                    save=False, savedir="."):
    """
    Inputs: FrequencyOptimizer.TelescopeNoise instance, maximum of lower
    band (optional), minimum of upper band (optional)
    """
    if not path.isdir(savedir):
        raise FileNotFoundError("savedir '{}' does not exist.".format(savedir))
    trx = telnoise.T_rx
    gain = telnoise.gain
    nus = telnoise.rx_nu
    gaincol = "#1b9e77"
    if show_gain:
        trxcol = "#d95f02"
    else:
        trxcol = "black"

    with plt.rc_context({
            "font.size": fontsize,
            "axes.labelsize": fontsize,
            "axes.titlesize": fontsize,
            "xtick.labelsize": fontsize,
            "ytick.labelsize": fontsize,
    }):
        fig, ax1 = plt.subplots(figsize=figsize)
        if ylim is not None:
            ax1.set_ylim(*ylim)
        if grid:
            ax1.grid()
        # left axis
        ax1.plot(nus, trx, color=trxcol, linewidth=2)
        ax1.set_xlabel(r"$\nu$ (GHz)")
        ax1.set_ylabel(r"$T_\mathrm{rcvr}$ (K)", color=trxcol)
        ax1.tick_params(axis='y', labelcolor=trxcol)

        if show_gain:
            #right axis
            if dashed_gain:
                gain_ls = "--"
            else:
                gain_ls = "-"
            ax2 = ax1.twinx()
            ax2.plot(nus, gain, color=gaincol, linewidth=2, ls=gain_ls)
            ax2.set_ylabel("$G$ (K/Jy)", color=gaincol)
            ax2.tick_params(axis='y', labelcolor=gaincol)

        if show_title:
            ax1.set_title(instr_name)

        plt.tight_layout()
        if save:
            fname = "{}_passband.png".format(instr_name)
            plt.savefig(path.join(savedir, fname))
        else:
            plt.show()

def plot_multistart_hists(ot, x_bests, snr_bests,
                          nbins=None,
                          plot_gridopt=False,
                          alt_answers=None,
                          alt_str=None,
                          figsize=None, save=False, savedir=".",
                          fontsize=10):
    """
    Plot histograms for the optimal t_int for each pulsar and the optimal S/N 

    Parameters
    ----------
    ot : optimize.OptimizeTime instance
    x_bests : list of 1D np.ndarray optimal integration time vectors
    alt_answers : np.ndarray containing N alternative t* and \sqrt{F*}
          to plot vertical lines for comparison
    """
    if not path.isdir(savedir):
        raise FileNotFoundError("'savedir' {} does not exist.".format(savedir))
    if nbins is None:
        nbins = "fd"
    xbest_perpsr = np.array(x_bests).T
    n = xbest_perpsr.shape[0] + 1
    # As square as possible
    n_cols = math.ceil(math.sqrt(n))
    n_rows = math.ceil(n / n_cols)

    if figsize is None:
        figsize = (4 * n_cols, 3 * n_rows)
        
    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=figsize,
        squeeze=False,
        layout="constrained"
    )
    axes_flat = axes.ravel()

    if plot_gridopt and ot.snr_grid_from_lut is not None:
        xbest_grid = np.concatenate([ot.optimum_tint_grid(), 0])
    else:
        xbest_grid = np.full(n, None)
        plot_gridopt = False
    if alt_answers is None:
        alt_answers = np.full(n, np.nan)
    titles = [p.name for p in ot.pta.psrlist] + ["GWB S/N"]
    arrays = np.vstack([xbest_perpsr,
                        snr_bests])
    for (i, arr), title, xgrid, alt in zip(enumerate(arrays),
                                           titles,
                                           xbest_grid,
                                           alt_answers):
        ax = axes_flat[i]
        ax.hist(arr, bins=nbins)
        if plot_gridopt:
            ax.axvline(xgrid)
        if alt_answers is not None:
            ax.axvline(alt, color="red", label=alt_str)
        ax.set_title(title, fontsize=fontsize)
        if i == (n - 1):
            ax.set_xlabel(r"$\rho$", fontsize=fontsize)
        else:
            ax.set_xlabel("$t_\mathrm{int}^*$ (s)", fontsize=fontsize)
        ax.tick_params(axis="both", labelsize=fontsize)
        ax.xaxis.get_offset_text().set_fontsize(fontsize)
        ax.yaxis.get_offset_text().set_fontsize(fontsize)
        ax.xaxis.get_offset_text().set_fontsize(fontsize)
        if alt_str is not None and i == (n - 1):
            ax.legend(loc="best")
    # Hide any unused axes
    for j in range(n, n_rows * n_cols):
        axes_flat[j].set_visible(False)
    plt.rcParams.update({"font.size": fontsize})        
    if save:
        fname = "multistart_t_opt_snr_opt_hist.png"
        plt.savefig(path.join(savedir, fname))
    else:
        plt.show()
    return
