from __future__ import annotations

import logging
import os
import sys
import warnings
from pathlib import Path
from typing import Annotated

import anndata as ad
import h5py
import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import torch
import typer

from sincei.tools.ExponentialFamily import GLMFamily
from sincei.tools.GLMPCA import DEPTH_CORRECTION_FAMILIES, GLMPCA
from sincei.tools.TopicModels import LDA, LSA
from sincei.utils import depth_components

from ._common_args import (
    CM_PER_INCH,
    INPUT_OUTPUT_OPTS,
    OTHER_OPTS,
    PLOT_OPTS,
    DimRed,
    PlotFileFormat,
    configure_logging,
    log_parameters,
    override,
    preprocess_args,
)
from ._parsers import validate_anndata

DEPTH_CORRELATION_CUTOFF = 0.8


def x_nbytes(path: str) -> int:
    "Check in-memory size of X from metadata."
    with h5py.File(path, "r") as f:
        X = f["X"]
        if isinstance(X, h5py.Dataset):
            return X.size * X.dtype.itemsize
        return sum(
            X[k].size * X[k].dtype.itemsize for k in ("data", "indices", "indptr")
        )


def _parse_family_params(raw: str | None) -> dict[str, float | str] | None:
    """Parse ``'<param>:value;<param>:value'`` into a ``family_params`` dict."""
    if not raw:
        return None
    params: dict[str, float | str] = {}
    for raw_entry in raw.split(";"):
        entry = raw_entry.strip()
        if not entry:
            continue
        if ":" not in entry:
            msg = f"Invalid parameter entry {entry!r}; expected '<param>:value'."
            raise typer.BadParameter(msg)
        key, val = (part.strip() for part in entry.split(":", 1))
        if not key or not val:
            msg = f"Invalid parameter entry {entry!r}; expected '<param>:value'."
            raise typer.BadParameter(msg)
        try:
            params[key] = float(val)
        except ValueError:
            params[key] = val
    return params or None


DESCRIPTION = (
    "Cluster cells from a cell-by-feature matrix.\n\n"
    "``scClusterCells`` performs dimensionality reduction, Leiden clustering and "
    "2D projection (UMAP) on the input count matrix (output of ``scCountReads``). "
    "The result is an updated h5ad object, and (optionally) a plot file and a .tsv "
    "file with UMAP coordinates and the corresponding cluster id for each barcode.\n\n"
    "``scClusterCells`` provides the two kinds of dimensionality reduction methods:\n"
    "1. glmPCA: generalized PCA, with an exponential family distribution. "
    "(choose based on assay-type).\n"
    "2. topic models : LSA (Latent Schemantic Analysis), LDA (Latent Dirichlet "
    "Allocation) \n"
    "Scores (cell-level) and Loadings (region-level) obtained from the methods "
    'are stored in ``obsm["X_<method>"]`` and ``varm["X_<method>"]``, with the '
    'method name in lowercase (for example ``obsm["X_glmpca"]``). '
    "If the input AnnData object already contains a reduction of the requested "
    "method, the existing reduction is used instead of computing a new one, "
    "unless ``--recomputeDimRed`` is given. \n\n"
)


app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    rich_markup_mode="rich",
    help=DESCRIPTION,
    context_settings={"help_option_names": []},
)

_REDUCTION = "Dimensionality reduction options"
_LDA = "LDA-specific options"
_GLMPCA = "glmPCA-specific options"
_CLUSTERING = "Clustering options"


@app.callback(invoke_without_command=True)
def main(
    # Input / Output options
    input: Annotated[str, INPUT_OUTPUT_OPTS["h5ad_file"]],
    out_file: Annotated[
        str,
        override(
            INPUT_OUTPUT_OPTS["out_file"],
            metavar=".h5ad",
            help=(
                "The .h5ad file to write the AnnData to, with the reduction and, if "
                "``--op`` is also given, the Leiden clusters and UMAP coordinates."
            ),
        ),
    ],
    # Dimensionality reduction options
    method: Annotated[
        DimRed,
        typer.Option(
            "-m",
            "--method",
            metavar="METHOD",
            rich_help_panel=_REDUCTION,
            help=(
                "The dimensionality reduction method to use before clustering cells."
                "\n\n"
                "One of: "
                "[bold yellow]glmPCA[/bold yellow], "
                "[bold yellow]PCA[/bold yellow], "
                "[bold yellow]LSA[/bold yellow], "
                "[bold yellow]LDA[/bold yellow]. "
            ),
        ),
    ] = DimRed.LSA,
    n_prin_comps: Annotated[
        int,
        typer.Option(
            "-n",
            "--nPrinComps",
            rich_help_panel=_REDUCTION,
            help=(
                "Number of principal components or topics to reduce the dimensionality "
                "to. Use a higher number for samples with more expected heterogeneity."
            ),
        ),
    ] = 20,
    n_neighbors: Annotated[
        int,
        typer.Option(
            "-nk",
            "--nNeighbors",
            rich_help_panel=_REDUCTION,
            help=(
                "Number of nearest neighbours to consider for clustering and UMAP. "
                "Choose this considering the total number of cells and the expected "
                "number of clusters; smaller numbers lead to more fragmented clusters."
            ),
        ),
    ] = 30,
    binarize: Annotated[
        bool,
        typer.Option(
            "--binarize",
            rich_help_panel=_REDUCTION,
            help=(
                "Binarize the counts per region before dimensionality reduction. Only "
                "used with [bold yellow]LSA[/bold yellow] and "
                "[bold yellow]LDA[/bold yellow]."
            ),
        ),
    ] = False,
    depth_correction: Annotated[
        str | None,
        typer.Option(
            "--depthCorrection",
            rich_help_panel=_REDUCTION,
            help=(
                "Strategy to correct for differences in total counts across cells "
                "during dimentionality reduction."
                "Default: auto - selects the most appropriate strategy based on the "
                "selected --method. Options are: [bold yellow]none, drop, "
                "lognormalize, normalize, offset[/bold yellow], "
            ),
        ),
    ] = "auto",
    recompute_dim_red: Annotated[
        bool,
        typer.Option(
            "--recomputeDimRed",
            rich_help_panel=_REDUCTION,
            help=(
                "Recompute the dimensionality reduction even if a precomputed version "
                "exists."
            ),
        ),
    ] = False,
    # glmPCA options
    glmpca_family: Annotated[
        GLMFamily,
        typer.Option(
            "-gf",
            "--glmPCAfamily",
            metavar="FAMILY",
            rich_help_panel=_GLMPCA,
            help=(
                "The choice of exponential family distribution to use for the glmPCA "
                "method. Only used with [bold yellow]glmPCA[/bold yellow].\n\n"
                "One of: [bold yellow]gaussian[/bold yellow], "
                "[bold yellow]poisson[/bold yellow], "
                "[bold yellow]negative_binomial[/bold yellow], "
                "[bold yellow]bernoulli[/bold yellow], "
                "[bold yellow]lognormal[/bold yellow], "
                "[bold yellow]beta_sigmoid[/bold yellow], "
                "[bold yellow]gamma_logshape[/bold yellow]."
            ),
        ),
    ] = GLMFamily.poisson,
    glmpca_family_params: Annotated[
        str | None,
        typer.Option(
            "--glmPCAfamilyParams",
            metavar="PARAMS",
            rich_help_panel=_GLMPCA,
            help=(
                "Override default family parameters for glmPCA using the format "
                "'<param>:value;<param>:value' (e.g. 'r:10.0;min_val:0.01')."
            ),
        ),
    ] = None,
    glmpca_optimizer: Annotated[
        str,
        typer.Option(
            "--glmPCAoptimizer",
            rich_help_panel=_GLMPCA,
            help=(
                "Optimizer for glmPCA: [bold yellow]geoopt[/bold yellow] or "
                "[bold yellow]lbfgs[/bold yellow]."
            ),
        ),
    ] = "geoopt",
    glmpca_subsample_ncells: Annotated[
        int | None,
        typer.Option(
            "--glmPCAsubsample",
            rich_help_panel=_GLMPCA,
            help=(
                "Number of cells to subsample for glmPCA fitting step. "
                "If provided, the model is fit on this many cells, and "
                "all input cells are transformed via out-of-sample projection. "
                "By default, all input cells are used."
            ),
        ),
    ] = None,
    # LDA options
    n_iterations: Annotated[
        int,
        typer.Option(
            "--nIterations",
            rich_help_panel=_LDA,
            help=(
                "Number of Gibbs sampling iterations over all the counts. Only used "
                "with [bold yellow]LDA[/bold yellow]."
            ),
        ),
    ] = 1000,
    alpha: Annotated[
        float | None,
        typer.Option(
            "--alpha",
            rich_help_panel=_LDA,
            help=(
                "Prior of the topic proportions of a cell, the same for every topic. "
                "If not given, 1/nPrinComps is used. Only used with "
                "[bold yellow]LDA[/bold yellow]."
            ),
        ),
    ] = None,
    eta: Annotated[
        float,
        typer.Option(
            "--eta",
            rich_help_panel=_LDA,
            help=(
                "Prior of the region weights of a topic. Only used with "
                "[bold yellow]LDA[/bold yellow]."
            ),
        ),
    ] = 0.1,
    # Clustering options
    out_file_umap: Annotated[
        str | None,
        typer.Option(
            "-op",
            "--outFileUMAP",
            rich_help_panel=_CLUSTERING,
            help=(
                "The output plot file (for UMAP). If specified, a 4-column .tsv file "
                "with the same prefix is also created with the cell IDs, raw UMAP "
                "coordinates (UMAP1 and UMAP2) and Leiden cluster number."
            ),
        ),
    ] = None,
    umap_params: Annotated[
        str,
        typer.Option(
            "--UMAPparams",
            metavar="PARAMS_UMAP",
            rich_help_panel=_CLUSTERING,
            help=(
                "Override default parameters for preparing UMAP, using the format "
                "'<param>:value;<param>:value' (e.g. 'min_dist:1.0;spread:1')."
            ),
        ),
    ] = "min_dist:0.1;spread:5",
    cluster_resolution: Annotated[
        float,
        typer.Option(
            "-cr",
            "--clusterResolution",
            rich_help_panel=_CLUSTERING,
            help=(
                "Resolution parameter for Leiden clustering. Values lower than 1.0 "
                "result in fewer clusters, while higher values lead to splitting of "
                "clusters. In most cases the optimum is between 0.8 and 1.2."
            ),
        ),
    ] = 1.0,
    # Plot options
    plot_width: Annotated[float, PLOT_OPTS["plot_width"]] = 25.0,
    plot_height: Annotated[float, PLOT_OPTS["plot_height"]] = 25.0,
    plot_file_format: Annotated[
        PlotFileFormat, PLOT_OPTS["plot_file_format"]
    ] = PlotFileFormat.png,
    dpi: Annotated[int, PLOT_OPTS["dpi"]] = 300,
    # Other options
    verbose: Annotated[bool, OTHER_OPTS["verbose"]] = False,
    help: Annotated[bool, OTHER_OPTS["help"]] = False,
) -> int:
    if verbose:
        log_parameters(
            input=input,
            out_file=out_file,
            method=method,
            n_prin_comps=n_prin_comps,
            n_neighbors=n_neighbors,
            binarize=binarize,
            depth_correction=depth_correction,
            recompute_dim_red=recompute_dim_red,
            n_iterations=n_iterations,
            alpha=alpha,
            eta=eta,
            glmpca_family=glmpca_family,
            out_file_umap=out_file_umap,
            cluster_resolution=cluster_resolution,
            plot_width=plot_width,
            plot_height=plot_height,
            plot_file_format=plot_file_format,
            dpi=dpi,
        )
    else:
        warnings.filterwarnings("ignore")

    try:
        method = DimRed(method)
    except ValueError:
        choices = ", ".join(member.value for member in DimRed)
        sys.stderr.write(f"{method!r} is not a valid method. Use one of {choices}.\n")
        raise typer.Exit(code=1) from None

    # handle backed 'r' for glmPCA
    ram = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    backed = method is DimRed.glmPCA and x_nbytes(input) > 0.3 * ram
    adata = validate_anndata(ad.read_h5ad(input, backed="r" if backed else None), input)

    # handle depth correction
    depth_correction = (
        depth_correction.lower() if depth_correction is not None else None
    )
    if depth_correction == "none":
        depth_correction = None
    if depth_correction == "auto":
        if method in {DimRed.LSA, DimRed.LDA}:
            depth_correction = "drop"
        if method is DimRed.PCA:
            depth_correction = "lognormalize"
        if method is DimRed.glmPCA:
            if glmpca_family in DEPTH_CORRECTION_FAMILIES["offset"]:
                depth_correction = "offset"
            elif glmpca_family in DEPTH_CORRECTION_FAMILIES["normalize"]:
                depth_correction = "normalize"
            else:
                depth_correction = None
    else:
        if depth_correction not in {"drop", None} and method in {
            DimRed.LSA,
            DimRed.LDA,
        }:
            logging.warning(
                "--depthCorrection %s is incompatible with %s. Ignored..",
                depth_correction,
                method.value,
            )
            depth_correction = None
        if depth_correction not in {"lognormalize", None} and method in {DimRed.PCA}:
            logging.warning(
                "--depthCorrection %s is incompatible with %s. Ignored..",
                depth_correction,
                method.value,
            )
            depth_correction = None
        if depth_correction not in {"offset", "normalize", None} and method in {
            DimRed.glmPCA
        }:
            logging.warning(
                "--depthCorrection %s is incompatible with %s. Ignored..",
                depth_correction,
                method.value,
            )
            depth_correction = None

    reduction = f"X_{method.value.lower()}"
    if reduction in adata.obsm and not recompute_dim_red:
        logging.info("Using the existing reduction in obsm[%r].", reduction)
    else:
        matrix = adata
        if method is DimRed.PCA:
            if depth_correction == "lognormalize":
                # return normalized but keep original counts in-place
                X = sc.pp.normalize_total(adata, target_sum=1e4, inplace=False)["X"]
                matrix = ad.AnnData(sc.pp.log1p(X))
            sc.pp.pca(matrix, n_comps=n_prin_comps)
            adata.obsm[reduction] = matrix.obsm["X_pca"]
            adata.varm["PCs"] = matrix.varm["PCs"]
            adata.uns["pca"] = matrix.uns["pca"]
        elif method is DimRed.glmPCA:
            device = "cuda" if torch.cuda.is_available() else "cpu"
            logging.info("Running glmPCA on device: %s", device)
            if glmpca_subsample_ncells is not None:
                glmpca_fit_mode = "subsample"
            else:
                glmpca_fit_mode = (
                    "exact" if glmpca_optimizer == "lbfgs" else "minibatch"
                )
                glmpca_subsample_ncells = None
            glmpca = GLMPCA(
                n_pc=n_prin_comps,
                family=glmpca_family,
                family_params=_parse_family_params(glmpca_family_params),
                optimizer=glmpca_optimizer,  # type: ignore[arg-type]
                fit_mode=glmpca_fit_mode,  # type: ignore[arg-type]
                n_cells_fit=glmpca_subsample_ncells,
                device=device,
                depth_correction=depth_correction,
            )
            adata.obsm[reduction] = glmpca.fit_transform(matrix).numpy()
            assert glmpca.saturated_loadings_ is not None
            assert glmpca.saturated_intercept_ is not None
            adata.varm[reduction] = glmpca.saturated_loadings_.cpu().numpy()
            adata.uns["glmpca"] = {
                "family": glmpca_family.value,
                "family_params": {
                    k: v.cpu().numpy() if isinstance(v, torch.Tensor) else v
                    for k, v in glmpca.exponential_family.family_params.items()
                },
                "saturated_intercept": glmpca.saturated_intercept_.cpu().numpy(),
                "singular_values": (
                    glmpca.singular_values_.cpu().numpy()
                    if glmpca.singular_values_ is not None
                    else None
                ),
                "training_cost": glmpca.training_cost_,
                "depth_correction": depth_correction,
            }
        elif method is DimRed.LSA:
            lsa = LSA(
                n_pc=n_prin_comps + int(depth_correction == "drop"),
                binarize=binarize,
            )
            scores = lsa.fit_transform(matrix)
            assert lsa._components is not None
            assert lsa._singular_values is not None
            if depth_correction == "drop":
                depth = np.asarray(adata.X.sum(axis=1), dtype=np.float32).ravel()
                keep = depth_components(scores, depth, DEPTH_CORRELATION_CUTOFF)
            else:
                keep = slice(None)
            adata.obsm[reduction] = scores[:, keep]
            adata.varm[reduction] = lsa._components[:, keep]
            adata.var["lsa_idf"] = lsa._idf
            adata.uns["lsa"] = {
                "pivot": lsa._pivot,
                "singular_values": lsa._singular_values[keep],
                "binarize": binarize,
            }
        elif method is DimRed.LDA:
            lda = LDA(
                n_topics=n_prin_comps,
                alpha=alpha,
                eta=eta,
                iterations=n_iterations,
                binarize=binarize,
            )
            adata.obsm[reduction] = lda.fit_transform(matrix)
            assert lda._topics is not None
            adata.varm[reduction] = lda._topics.T
            adata.uns["lda"] = {
                "alpha": 1.0 / n_prin_comps if alpha is None else alpha,
                "eta": eta,
                "binarize": binarize,
            }

    sc.pp.neighbors(adata, use_rep=reduction, n_neighbors=n_neighbors)
    sc.tl.leiden(adata, resolution=cluster_resolution)

    if out_file_umap is not None:
        umap_params_dict = _parse_family_params(umap_params)
        PAGA_THRESHOLD = 0.1
        logging.info(
            r"Computing UMAP using PAGA-initialization (threshold=%s) "
            "and parameters: %s",
            str(PAGA_THRESHOLD),
            umap_params,
        )
        sc.tl.paga(adata)
        sc.pl.paga(adata, plot=False, threshold=PAGA_THRESHOLD)
        sc.tl.umap(
            adata,
            min_dist=float(umap_params_dict["min_dist"]),
            spread=float(umap_params_dict["spread"]),
            init_pos="paga",
        )
        umap = pd.DataFrame(
            adata.obsm["X_umap"],
            index=adata.obs_names,
            columns=pd.Index(["UMAP1", "UMAP2"]),
        )
        umap["cluster"] = adata.obs["leiden"]
        # write .png output
        figure, axes = plt.subplots(
            figsize=(plot_width / CM_PER_INCH, plot_height / CM_PER_INCH)
        )
        sc.pl.umap(adata, color="leiden", legend_loc="on data", ax=axes, show=False)

        umap_title = (
            f"Leiden clusters; resolution : {cluster_resolution}\n"
            f"{n_prin_comps} components | {n_neighbors} neighbors"
        )
        axes.set_title(umap_title, fontsize=18)
        axes.set_xlabel("UMAP1", fontsize=16, fontweight="bold")
        axes.set_ylabel("UMAP2", fontsize=16, fontweight="bold")

        figure.savefig(
            out_file_umap,
            dpi=dpi,
            format=plot_file_format.value,
        )
        plt.close(figure)
        # write .tsv output
        umap.to_csv(
            Path(out_file_umap).with_suffix(".tsv"), sep="\t", index_label="Cell_ID"
        )

    # write outuput
    adata.write_h5ad(out_file)
    return 0


def cli() -> None:
    configure_logging()
    preprocess_args()
    app()


if __name__ == "__main__":
    cli()
