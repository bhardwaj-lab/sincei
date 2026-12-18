  [![PyPI Version](https://img.shields.io/pypi/v/sincei.svg?style=plastic)](https://pypi.org/project/sincei/) [![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/sincei/README.html) ![test](https://github.com/vivekbhr/sincei/actions/workflows/test.yml/badge.svg) [![Documentation Status](https://readthedocs.org/projects/sincei/badge/?version=latest)](https://sincei.readthedocs.io/en/latest/?badge=latest) [![codecov](https://codecov.io/gh/vivekbhr/sincei/graph/badge.svg?token=VRTMITHHBI)](https://codecov.io/gh/vivekbhr/sincei) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="./docs/content/images/sincei-logo-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="./docs/content/images/sincei-logo-light.png">
  <img alt="Sincei logo" src="./docs/content/images/sincei-logo-light.png">
</picture>

## Scalable cross-assay single-cell genomics analysis on a terminal

> This is a pre-release version of sincei, which is much faster and memory efficient
> than the original Python implementation, but still under active development.
> If you are curious to try it out, you can install it by cloning this repository
> and build sincei using [maturin](https://github.com/pyo3/maturin):
> ```
> git clone -b develop https://github.com/bhardwaj-lab/sincei.git
> conda create -n sincei -c conda-forge python=3.12 uv maturin
> conda activate sincei
> maturin develop --release
> ```
> **See you in v1.0!**

## Features

sincei provides a flexible, easy-to-use command-line interface to work with single-cell data directly from BAM files. It can:

 - Aggregate signal in bins, genes or any feature of interest from single-cells.
 - Perform read-level and count-level quality control.
 - Perform dimensionality reduction and clustering of all kinds of single-cell data (open chromatin, histone marks, methylation, gene expression etc.).
 - Create coverage files (bigwigs) for visualization.
 - Along with additional tools for visualization, and interpretation/annotation of cells.

sincei is also part of the [scVerse ecosystem](https://scverse.org/), and it's command-line tools can easily be combined with other Python or R packages for further analysis, and we also provide a python API to create and work with `anndata` objects using sincei.

## [Full Documentation](http://sincei.rtfd.io/)

Please browse the full documentation for tutorials on how to use sincei on the command line, as well as details of our python API.

## Installation

sincei is a command line toolkit written in Python and Rust, and can be installed using [conda](https://conda.io/projects/conda/en/latest/user-guide/install/index.html).

The recommended way to install sincei is via bioconda:

```bash
conda create -n sincei -c bioconda -c conda-forge sincei
```

### Building from source

Alternatively, a development version can be built from source. 
First, setup some standard [build tools](https://packages.debian.org/sid/build-essential) and [Rust](https://rust-lang.org/tools/install/):

```bash
sudo apt install build-essential cmake
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

Now, build and install the development branch:

```bash
conda create -n sincei -c conda-forge python=3.12 uv
conda activate sincei
pip install --editable=git+https://github.com/bhardwaj-lab/sincei.git@develop#egg=sincei
```

Or create a copy of this repository for local development:

```bash
git clone -b develop https://github.com/bhardwaj-lab/sincei.git
uv pip install -e ./sincei
```

## Usage

**Get the tool list with `sincei --help`**

Each tool begins with the prefix sc<tool_name>, such as:

```bash
scBulkCoverage -b file1.bam -g groupinfo.txt -o coverage
```

## Citation

For details, please [**read our preprint**](https://www.biorxiv.org/content/10.1101/2024.07.27.605424v1) describing sincei.

Please cite sincei as: "Bhardwaj V. , Mourragui, S. (2024) User-friendly exploration of epigenomic data in single cells using sincei. biorXiv. [doi: 10.1101/2024.07.27.605424](https://www.biorxiv.org/content/10.1101/2024.07.27.605424v1.full)"

## Questions and discussions

To ask  a question related to sincei or start a new discussion, please use our [github discussions](https://github.com/bhardwaj-lab/sincei/discussions).
