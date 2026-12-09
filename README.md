# ridgeShift

**Model Updating, Selection and Target-Sample Allocation in R**

Silas Bambil, Shudeshna Nandy and Yasmeen Babagana

Version: 0.4.2

## Overview

ridgeShift implements regularized model updating under distribution
shift, with candidate comparison, validation-based selection and
target-sample allocation. It supports Gaussian and binomial models,
ridge regression, LASSO and fixed-alpha elastic net.

## Installation

Clone this repository and run the following commands from its root.
The package dependencies must already be installed.

```sh
R CMD INSTALL publication/ridgeShift_0.4.2_RJournal/ridgeShift_0.4.2.tar.gz
```

The source archive is the authenticated version 0.4.2 release.

## Worked example

```r
library(ridgeShift)
set.seed(2001)

sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5

fit <- rs_update(
  sx, sy, tx, ty,
  allocation = 0.5,
  lambda = c(0.001, 0.01, 0.1, 1),
  target_order = 1:40
)

summary(fit)
predict(fit, tx[1:3, , drop = FALSE], rule = 'G')
```

## Package tests

Run the package checks from the repository root:

```sh
R CMD check --no-manual publication/ridgeShift_0.4.2_RJournal/ridgeShift_0.4.2.tar.gz
```

## Documentation

- [Function documentation](man/)
- [Vignettes](vignettes/)
- [Release history](NEWS.md)

## Research manuscript

[ridgeShift: Model Updating, Selection and Target-Sample Allocation in R](publication/ridgeShift_0.4.2_RJournal/ridgeShift-Model-Updating-Selection-and-Target-Sample-Allocation-in-R.pdf)

[Manuscript source](publication/ridgeShift_0.4.2_RJournal/ridgeShift-Model-Updating-Selection-and-Target-Sample-Allocation-in-R.Rmd)

The manuscript is a working research paper.

## Experiment code and reproducibility

The [experiments directory](experiments/) contains numerical
verification, computational benchmarking, simulation-result
verification, application verification and report-rendering code.

The authenticated research evidence and report source bundle are
available through the authorized private research repository:

https://github.com/sdbambil1/ridgeShift

To reproduce the report, extract Project_Report_Group6_Source.zip
into a fresh directory, install ridgeShift 0.4.2 and the required
rendering dependencies, and run from the extracted directory:

```sh
Rscript --vanilla render_report.R
```

The expected output is Project_Report_Group6.pdf.

Rendering requires rmarkdown, rjtools, knitr, digest, tinytex,
Pandoc and a working LaTeX installation.

The original December 3 Track 1 simulation-generation driver
has not been recovered. Retained simulation results and subsequent
verification code are preserved. Full regeneration of that
simulation study has not been established.

## Citation

Bambil, S., Nandy, S., and Babagana, Y. (2026).
ridgeShift: Model Updating, Selection and Target-Sample Allocation
in R. Working manuscript. Software version 0.4.2.

## License

[MIT](LICENSE)
