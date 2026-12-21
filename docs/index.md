---
description: Distributed lag non-linear models (DLNMs) in Python, checked against R's dlnm
---

# dlnmpy

Distributed lag non-linear models (DLNMs) in Python.

dlnmpy is a port of the R package [`dlnm`](https://github.com/gasparrini/dlnm) by Antonio Gasparrini and Ben Armstrong. It is checked number for number against R, and it adds the parts of a temperature-mortality analysis that R leaves to separate scripts: the minimum mortality temperature, attributable fractions, two-stage designs and the figures.

It suits time series of daily counts, case-crossover and matched case-control designs, cohorts with exposure histories, and studies of several places pooled by meta-analysis, for temperature, air pollution or any other exposure with delayed effects.

```bash
pip install "dlnmpy[models,plot]"
```

<div class="grid cards" markdown>

-   **[Quickstart](quickstart.md)**

    Install, load the Chicago data and get a heat-mortality curve on screen in a few lines.

-   **[Your own data](your-data.md)**

    What the table should look like, and the choices to make.

-   **[Recipes](recipes.md)**

    Heat only, several cities, case-crossover, gridded exposures.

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

The software paper, with Geir Kjetil Sandve, is in the Journal of Reproducible Statistics:

> Parker C, Sandve GK. dlnmpy: distributed lag non-linear models in Python, checked against R and against the authors' published code. *Journal of Reproducible Statistics* 2026;1:21. doi:[10.68365/jrepstat.2026.21](https://doi.org/10.68365/jrepstat.2026.21)

[Read the article](https://jrepstat.fairpressjournals.com/articles/dlnmpy-distributed-lag-non-linear-models-in-python-checked-against-r-and-against-the-authors-published-code/){ .md-button }

Please also cite the methods papers for the models you use. [How to cite](references.md) has the BibTeX and the full list.

## Using it with an AI assistant

Give the assistant [llms-full.txt](https://logic06183.github.io/dlnmpy/llms-full.txt), which has the guides and the whole API reference in one Markdown file. [llms.txt](https://logic06183.github.io/dlnmpy/llms.txt) is the short index, and every page is also available as Markdown: `quickstart.md` in place of `quickstart/`.

An assistant can write a model that runs and is still wrong. [Reading the results](reading-results.md) lists what to check.

## About

dlnmpy is not affiliated with the authors of `dlnm`. The method is theirs, and this project makes it usable from Python. It is in alpha: the numerical results are pinned by fixtures generated from R, while the API of `dlnm()` and the plotting functions is newer and may still change. Licence GPL-2.0-or-later.
