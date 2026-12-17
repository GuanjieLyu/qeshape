# qeshape

**Test symmetry about an unknown center in R.** A distribution can be
asymmetric even when its mean and median coincide. The projected
quantile–expectile (QE) test compares complementary percentiles, such as
the 10th and 90th, to detect differences across the distribution.

[Reference manual, version 0.1.7 (PDF)](https://github.com/GuanjieLyu/qeshape/blob/main/qeshape-manual_version0.1.7.pdf) · [R source archive](https://raw.githubusercontent.com/GuanjieLyu/qeshape/main/qeshape_0.1.7.tar.gz) · R ≥ 4.1.0 · MIT

| Function | What it does |
| --- | --- |
| `qe_symmetry_test()` | Tests symmetry using a weighted projection and a sign bootstrap. |
| `qe_asymmetry()` | Shows where the two sides of the distribution differ. |
| `qe_curve()` | Estimates the expectile level that matches each quantile. |

## Installation

The three functions use only packages supplied with R. The body mass
index example also uses the recommended package **MASS**.

```r
install.packages(
  "https://raw.githubusercontent.com/GuanjieLyu/qeshape/main/qeshape_0.1.7.tar.gz",
  repos = NULL, type = "source"
)
```

If you have already downloaded the archive, run
`install.packages("qeshape_0.1.7.tar.gz", repos = NULL, type = "source")`
from the directory containing it.

## Quick start

Test a sample from a right-skewed lognormal distribution.

```r
library(qeshape)

set.seed(2026)
x <- rlnorm(150)
fit <- qe_symmetry_test(x, seed = 7)
fit
```

With R's default random-number settings, the statistic is **40.972**.
None of the 499 sign draws reaches it. The resulting **p = 0.002** gives
strong evidence against symmetry. This is the smallest possible p-value
with 499 draws. Increase `B` for finer resolution.

The test squares a weighted sum of signed differences across percentile
pairs. Opposite signs can cancel in this sum, so the statistic also
includes a weighted sum of squared differences.

## What can the median miss?

In the paper's sample of 532 body mass index (BMI) measurements, the
mean (**32.89**) and median (**32.80**) nearly coincide. To see how the
two tails differ, compare the discrepancy at the quartiles with the
discrepancy at the median.

```r
library(qeshape)

bmi <- c(MASS::Pima.tr$bmi, MASS::Pima.te$bmi)
d <- qe_asymmetry(bmi, probs = (1:50) / 100)
plot(d)
round(predict(d, probs = c(0.25, 0.50)), 3)
# [1] -0.071 -0.017
```

Observations below the first quartile account for **11.84%** of the total
absolute deviation from that quartile. Observations above the third
quartile account for **18.95%** of the corresponding total. The difference
is **−0.071**, over four times the magnitude of the discrepancy at the median.

| Test on the same BMI sample | Bootstrap p-value |
| --- | ---: |
| Projected QE across complementary percentiles | 0.00020 |
| Median discrepancy alone | 0.69112 |

Both calculations use the same fitted center and 99,999 sets of random
signs. The evidence against symmetry comes from percentiles away from
the median. The BMI measurements are rounded to tenths, so the continuous
model is an approximation.

<details>
<summary>Reproduce the projected QE result from Section 6</summary>

Run this example in a fresh R session to match the paper's random-number
generator and seed.

```r
library(qeshape)

bmi <- c(MASS::Pima.tr$bmi, MASS::Pima.te$bmi)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
fit <- qe_symmetry_test(bmi, B = 99999L, seed = 14206L)
c(fit$statistic, exceedances = fit$exceedances, p = fit$p.value)
```

The statistic is **4.37551**. Exactly 19 draws reach or exceed it,
giving a corrected p-value of (1 + 19) / 100,000 = 0.00020.

</details>

## Estimate a calibration curve

Which expectile has the same value as the 90th percentile? Use
`qe_curve()` to estimate the matching level at any probability in (0, 1).

```r
library(qeshape)

set.seed(2026)
x <- rlnorm(150)
cal <- qe_curve(x, probs = c(0.1, 0.5, 0.9))
as.data.frame(cal)
plot(cal)
predict(cal, probs = 0.75)
```

In this sample, the 90th percentile is **3.846** and its estimated
expectile level is **0.887**. `qe_curve()` averages transformed levels
over neighboring ranks. The symmetry test and `qe_asymmetry()` use the
empirical levels before averaging.

## Choosing the test settings

- **Sample.** The test requires at least five finite observations with
  at least two distinct values. Use `na.rm = TRUE` to omit missing values.
- **Percentiles.** Choose `trim` before examining the results. With the
  default `trim = 0.01`, the outermost pair is the 1st and 99th
  percentiles. Some changes in the excluded tails can go undetected.
  A large p-value does not establish symmetry.
- **Bootstrap.** Each draw assigns independent random signs to distances
  from the 5% trimmed mean. This center uses a separate, fixed trim.
  The p-value is `(1 + exceedances) / (B + 1)`. Ties count as exceedances.
- **Assumptions.** The large-sample calibration assumes independent,
  identically distributed observations, a finite second moment and a
  continuous positive density near the tested quantiles. Interpret
  results cautiously with small samples, ties or rounding.

## Citation

Guanjie Lyu (2026). *Symmetry testing and distributional shape ordering
via quantile–expectile calibration curves*. Unpublished manuscript.

Run `citation("qeshape")` for citation details and `help(package = "qeshape")`
for the function reference.
