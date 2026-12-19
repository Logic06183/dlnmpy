# dlnmpy

Distributed lag non-linear models (DLNMs) in Python.

dlnmpy is a port of the R package [`dlnm`](https://github.com/gasparrini/dlnm) by Antonio Gasparrini and Ben Armstrong. It is checked number for number against R, and it adds the parts of a temperature-mortality analysis that R leaves to separate scripts: the minimum mortality temperature, attributable fractions, two-stage designs and the figures.

```bash
pip install "dlnmpy[models,plot]"
```

<div class="grid cards" markdown>

-   **[Quickstart](quickstart.md)**

    Install, load the Chicago data and get a heat-mortality curve on screen in a few lines.

-   **[Coming from R](coming-from-r.md)**

    The same analysis in R's `dlnm` and in dlnmpy, side by side.

-   **[Validation against R](validation.md)**

    How closely dlnmpy reproduces R, and six published analyses rerun from their authors' own code.

-   **[API reference](api/index.md)**

    Every function and class, generated from the docstrings.

</div>

## Does it give the same answer as R?

Yes, to the precision below. Every number comes from the test suite or from a script in the repository that you can run yourself.

| What | Agreement with R |
|---|---|
| Basis and cross-basis matrices, `crosspred` and `crossreduce` | 1e-12 |
| Five complete analyses end to end (GLM, OLS, logistic, conditional logistic) | better than 1e-8, most 1e-12 |
| `attrdl.R` and `findmin.R` (attributable risk, MMT) | 1e-8 |
| Gasparrini et al. 2015 *Lancet*, England and Wales | identical MMT percentiles, attributable fractions to 4e-5 points |

The full table, including the penalised models and the six published reproductions, is on the [validation](validation.md) page. If you find a number that differs from R, please [open an issue](https://github.com/Logic06183/dlnmpy/issues) with the R and Python code side by side.

## How to cite

The software paper, with Geir Kjetil Sandve, is published in the Journal of Reproducible Statistics:

> Parker C, Sandve GK. dlnmpy: distributed lag non-linear models in Python, checked against R and against the authors' published code. *Journal of Reproducible Statistics* 2026;1:21. doi:10.68365/jrepstat.2026.21

[Read the article](https://jrepstat.fairpressjournals.com/articles/dlnmpy-distributed-lag-non-linear-models-in-python-checked-against-r-and-against-the-authors-published-code/){ .md-button }

```bibtex
@article{parker2026dlnmpy,
  author  = {Parker, Craig and Sandve, Geir Kjetil},
  title   = {dlnmpy: distributed lag non-linear models in {Python}, checked against {R}
             and against the authors' published code},
  journal = {Journal of Reproducible Statistics},
  volume  = {1},
  pages   = {21},
  year    = {2026},
  doi     = {10.68365/jrepstat.2026.21}
}
```

To pin the exact release you ran, the software itself has a Zenodo DOI, [10.5281/zenodo.22876735](https://doi.org/10.5281/zenodo.22876735), which always resolves to the latest version. Please also cite the methods papers for the models you use (Gasparrini, Armstrong and Kenward 2010; Gasparrini 2011, 2014; and Gasparrini and Leone 2014 for attributable risk). The full list is in the [README](https://github.com/Logic06183/dlnmpy#references).

## About

dlnmpy is not affiliated with the authors of `dlnm`. The method is theirs, and this project makes it usable from Python. It is in alpha: the numerical results are pinned by fixtures generated from R, while the API of `dlnm()` and the plotting functions is newer and may still change. Licence GPL-2.0-or-later.
