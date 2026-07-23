# 02 - Multivariate Scalar Analysis (Hotelling's T-squared, MANOVA, Normality & Outliers)

## Question
When gait variables are analyzed jointly (as a multivariate profile) rather than
one at a time, do the Conservative and TKR-planned groups still differ - and does
this hold after rigorous data cleaning and when a second factor (Age) is added?

## Data used
The same clinical gait dataset as folder `01` for the initial Hotelling's T-squared
(five kinematic variables), and an extended version (`01_FunctionAnalysis_v3`,
with `ID`, `Gender`, `AgeGroup`, `BMI_Value`) for the cleaning, normality, and
MANOVA analysis. The raw data is **not published** in this repository.

## Method and code
- [`hotelling_t2_kinematics.m`](hotelling_t2_kinematics.m) - first-pass two-sample Hotelling's T-squared on the five kinematic variables, computed inline via the pooled covariance matrix and validated against `manova1`.
- [`hotellingT2.m`](hotellingT2.m) - reusable Hotelling's T-squared function (T-squared -> F conversion, numerically stable solve).
- [`normality_outliers_manova.m`](normality_outliers_manova.m) - full pipeline: iterative IQR outlier removal, Mahalanobis-distance multivariate outlier detection, univariate (Q-Q correlation) and multivariate (chi-square Q-Q) normality checks, a refined Hotelling's T-squared on the two most-normal variables, and a two-way MANOVA.
- [`manova_manual.m`](manova_manual.m) - two-way MANOVA from scratch (Wilks' Lambda for Treatment, Age, and their interaction).

## Results
Output in [`results/`](results/).

- Hotelling's T-squared on the five kinematic variables: **T-squared = 25.33, F = 4.81, df = (5, 75), p = 7.22e-04** - a highly significant joint difference (matches the `manova1` cross-check).
- After cleaning, the refined Hotelling's T-squared (two variables) stayed significant (T-squared = 14.63, F = 7.21, p < 0.05), with a higher F thanks to better variable selection.
- Two-way MANOVA: significant multivariate effect of **Clinical Treatment** (Wilks' Lambda = 0.822, p = 0.00116); **Age** not significant (p = 0.059); **Treatment x Age** interaction not significant (p = 0.158).

## Conclusion
The two groups are clearly separated when gait variables are considered jointly,
and this multivariate difference is robust to data cleaning and is driven by
clinical treatment, not age. Accounting for inter-variable correlation (via the
covariance matrix) is what distinguishes this from the univariate analysis in
folder `01`.

## How to run (MATLAB)
Requires the Statistics and Machine Learning Toolbox. Place the datasets next to
the scripts and run `hotelling_t2_kinematics.m` or `normality_outliers_manova.m`.
