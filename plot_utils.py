"""
extra plotting functions to visualize genes
after spatialDE analysis

nigel 18 sep 2020
"""

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import seaborn as sns

import warnings

def plot_genes(genes: list,
               df: pd.DataFrame,
               results_df: pd.DataFrame = None,
               x_colname: str = "X",
               y_colname: str = "  Y",
               plots_per_row: int = 4,
               colormap: str = "Blues",
               vmin=None,
               vmax=None,
               take_log: bool = False,
               main_title: str = None,
               verbose:bool = True,
               ):
    """
    Plot the count distributions of a list of genes
    """

    num_genes = len(genes)
    num_rows = len(genes) // plots_per_row + 1

    """
	print(
        f"Number of genes: {num_genes}\n"
        f"Plots per row: {plots_per_row}\n"
        f"Number of rows: {num_rows}"
    )
    """
    fig = plt.figure(figsize=(6 * plots_per_row, 4 * num_rows))
    fig.subplots_adjust(hspace=0.4, wspace=0.4)

    df_columns = df.columns

    sns.set_style("white")

    for gene_index, gene in enumerate(genes):

        if gene not in df_columns:
            warnings.warn(f"Gene {gene} not found in dataframe!")
            continue

        ax = fig.add_subplot(num_rows, plots_per_row, gene_index + 1)
        x = df[x_colname].values
        y = df[y_colname].values
        counts = df[gene].values

        if take_log:
            counts = np.log10(counts + 1)
        ax.scatter(
            x, y, s=1, c=counts,
            cmap=colormap,
            vmin=vmin, vmax=vmax,
            alpha=0.9,
        )
        df.plot.scatter(
            x=x_colname, y=y_colname, s=1, c=gene,
            colormap=colormap,
            vmin=vmin, vmax=vmax, alpha=0.9,
            ax=ax
        )

        if results_df is not None:
	    
            # Get the set of p-values (1 for each length)
            # -------------------------------------------

            gene_results = results_df.loc[results_df["g"]==gene,["l","pval"]]
            gene_results.sort_values(by="l", inplace=True)

            pvals = -1 * np.log10(gene_results["pval"].values)
            #pvals = gene_results["pval"].values
            # normalize to the highest p-value
            pvals /= np.max(pvals)
            num_boxes = len(pvals)

            y_lower, y_upper = ax.get_ylim()
            x_lower, x_upper = ax.get_xlim()
            y_span = np.abs(y_upper - y_lower)
            x_span = np.abs(x_upper - x_lower)
            y_step = y_span / num_boxes
            x_step = x_span / 20

            if verbose:
                print(f"{gene_results}\n"
                      f"P-values:\n{pvals}"
                      f"\n y lower limit : {y_lower}, y upper limit : {y_upper}"
                      f"\n x lower limit : {x_lower}, x upper limit : {x_upper}")

            cmap = plt.cm.get_cmap('viridis')

            for box_num in range(num_boxes):
                rect = Rectangle((x_upper, y_lower + y_step * box_num), x_step, y_step,
                                 linewidth=1, facecolor=cmap(pvals[box_num]), edgecolor="gray",
                                 clip_on=False, )
                ax.add_patch(rect)

        # Title
        # -----

        if "blank" in gene or "Blank" in gene:
            title_colour = "r"
        else:
            title_colour = "b"

        ax.set_title(gene,
                     fontdict={'fontsize': 20,
                               'fontweight': 'bold',
                               'color': title_colour, }
                     )
        # plt.gca().invert_yaxis()
        ax.axis('equal')

    if main_title is not None:
        fig.suptitle(main_title, fontsize = 25,
                     # fontproperties={'fontsize': 25,
                     #                 'fontweight': 'bold',
                     #                 }
                     )

    plt.show()
