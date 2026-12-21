---
description: The software paper, the methods papers and the BibTeX
---

# How to cite

If you use dlnmpy, cite the software paper:

> Parker C, Sandve GK. dlnmpy: distributed lag non-linear models in Python, checked against R and against the authors' published code. *Journal of Reproducible Statistics* 2026;1:21. doi:[10.68365/jrepstat.2026.21](https://doi.org/10.68365/jrepstat.2026.21)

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

To pin the exact release you used, add its own Zenodo DOI, listed on [the Zenodo page](https://doi.org/10.5281/zenodo.22876735). The DOI of that page, 10.5281/zenodo.22876735, always leads to the latest version.

## The methods

The methods are the work of Antonio Gasparrini, Ben Armstrong and their co-authors. Please cite the papers for what you use.

| If you used | Cite |
|---|---|
| Any DLNM | Gasparrini A, Armstrong B, Kenward MG. Distributed lag non-linear models. *Statistics in Medicine* 2010;29(21):2224-2234. |
| The design of the R package that dlnmpy follows | Gasparrini A. Distributed lag linear and non-linear models in R: the package dlnm. *Journal of Statistical Software* 2011;43(8):1-20. |
| `crossreduce` and two-stage designs | Gasparrini A, Armstrong B. Reducing and meta-analysing estimates from distributed lag non-linear models. *BMC Medical Research Methodology* 2013;13:1. |
| Exposure histories (`exphist`) | Gasparrini A. Modeling exposure-lag-response associations with distributed lag non-linear models. *Statistics in Medicine* 2014;33(5):881-899. |
| `attrdl`, `attributable()` | Gasparrini A, Leone M. Attributable risk from distributed lag models. *BMC Medical Research Methodology* 2014;14:55. |
| Penalised DLNMs (`fit_pgam`, `cbpen`) | Gasparrini A, Scheipl F, Armstrong B, Kenward MG. A penalized framework for distributed lag non-linear models. *Biometrics* 2017;73(3):938-948. Wood SN. Fast stable restricted maximum likelihood and marginal likelihood estimation of semiparametric generalized linear models. *JRSS B* 2011;73(1):3-36. |
| Pooling with mixmetapy | Gasparrini A, Armstrong B, Kenward MG. Multivariate meta-analysis for non-linear and other multi-parameter associations. *Statistics in Medicine* 2012;31(29):3821-3839. Sera F, Armstrong B, Blangiardo M, Gasparrini A. An extended mixed-effects framework for meta-analysis. *Statistics in Medicine* 2019;38(29):5429-5444. |
| The interval of the MMT | Tobías A, Armstrong B, Gasparrini A. Investigating uncertainty in the minimum mortality temperature. *Epidemiology* 2017;28(1):72-76. |

## Other Python work

Two earlier Python efforts exist: [aedessler/pydlnm](https://github.com/aedessler/pydlnm) (with meta-analysis and BLUPs, validated on multi-city data) and [`crossbasis`](https://pypi.org/project/crossbasis/) on PyPI. This repository differs in aiming for a literal, attribute-for-attribute port of the R algorithms (including R's own `pretty`, quantile and spline routines so defaults match), in shipping the R-generated fixtures as a language-neutral test oracle, and in documenting the method as a specification for further ports.
