<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/_static/gPlace-stacked-dark.svg">
    <img src="https://raw.githubusercontent.com/cmc-aau/gPlace/main/docs/src/_static/gPlace-stacked.svg" alt="gPlace" width="220">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/cmc-aau/gPlace/actions/workflows/tests.yml"><img alt="Unit tests" src="https://img.shields.io/endpoint?url=https://gist.githubusercontent.com/pchaumeil/08bdf557b640135e66112abccdc87bcc/raw/gplace-tests.json"></a>
  <a href="https://github.com/cmc-aau/gPlace/actions/workflows/tests.yml"><img alt="pplacer parity" src="https://img.shields.io/endpoint?url=https://gist.githubusercontent.com/pchaumeil/08bdf557b640135e66112abccdc87bcc/raw/gplace-parity.json"></a>
  <br>
  <a href="https://anaconda.org/bioconda/gtdb-gplace"><img alt="Bioconda" src="https://img.shields.io/conda/vn/bioconda/gtdb-gplace?label=bioconda"></a>
  <a href="https://anaconda.org/bioconda/gtdb-gplace"><img alt="Bioconda downloads" src="https://img.shields.io/conda/dn/bioconda/gtdb-gplace?label=bioconda%20downloads"></a>
  <a href="https://pypi.org/project/gtdb-gplace/"><img alt="PyPI" src="https://img.shields.io/pypi/v/gtdb-gplace?label=PyPI"></a>
  <a href="https://pepy.tech/projects/gtdb-gplace"><img alt="PyPI downloads" src="https://img.shields.io/pepy/dt/gtdb-gplace?label=PyPI%20downloads"></a>
</p>

> [!NOTE]
> gPlace is in active development, and all feedback is welcome on the [issue tracker](https://github.com/cmc-aau/gPlace/issues).

**gPlace** is a drop-in replacement for [pplacer](https://github.com/matsen/pplacer). It places aligned sequences on a fixed reference tree and gives identical results to pplacer (v1.1-alpha19) using a fraction of its memory and time. It replicates pplacer's command line interface so simply replace `pplacer` with `gplace place`.

## Documentation

The documentation is at **[cmc-aau.github.io/gPlace](https://cmc-aau.github.io/gPlace/)**. Good places to start are [Installing gPlace](https://cmc-aau.github.io/gPlace/installing/index.html) and the [Quick start](https://cmc-aau.github.io/gPlace/quickstart.html).

## Citing

If you use gPlace, please cite the [gPlace preprint](https://doi.org/10.64898/2026.11.23.768714) and pplacer; see the documentation's [References](https://cmc-aau.github.io/gPlace/references.html) page.

## License

gPlace is released under the GNU General Public License (Version 3). It includes code from CORE-MATH (MIT license) and from the GNU C Library 2.19 (`e_hypot.c`, `s_log1p.c`, fdlibm notices preserved); see `gplace/engine/csrc/`.
