# 01 - Univariate Scalar Analysis (ANOVA, Linear Regression, ANCOVA)

## Question
Do individual gait parameters differ between clinical treatment groups
(Conservative vs. Total Knee Replacement-planned), and does patient height
confound these differences?

## Data used
A clinical gait dataset (`01_FunctionAnalysis`, ~81 subjects) with spatiotemporal
gait parameters (`tSTRIDE`, `tSTANCE`, `tSWING`, `tDBLSTANCE`, `velMEAN`),
`Total_Height`, and a `Clinical Treatment` group label. The raw data is **not
published** in this repository.

## Method and code
- [`anova.m`](anova.m) - one-way ANOVA implemented from scratch (SS decomposition, F-test).
- [`ancova_manual.m`](ancova_manual.m) - one-way ANCOVA from scratch (OLS reduced vs. full model, adjusting the treatment effect for the height covariate).
- [`anova_regression_ancova.m`](anova_regression_ancova.m) - driver script: runs the custom ANOVA on all six variables (with Bonferroni correction and Q-Q residual checks), a manual simple linear regression of each variable on `Total_Height`, and the manual ANCOVA, each validated against MATLAB built-ins (`anova1`, `fitlm`, `anovan`).

## Results
One-way ANOVA (output in [`results/`](results/)):

| Variable | F | p-value | Significant (alpha = 0.05) |
|----------|------:|--------:|:---:|
| tSTRIDE | 13.76 | 0.0004 | yes |
| tSTANCE | 17.12 | 0.0001 | yes |
| tSWING | 3.34 | 0.0714 | no |
| tDBLSTANCE | 19.14 | <0.0001 | yes |
| velMEAN | 19.02 | <0.0001 | yes |
| Total_Height | 2.00 | 0.1614 | no |

Regression showed `tSTANCE`, `tDBLSTANCE`, and `velMEAN` are linearly related to
height. ANCOVA confirmed the treatment effect remained significant after
adjusting for height (e.g. `velMEAN`: F drops only from 19.0 to 16.7).

## Conclusion
Most gait parameters differ significantly between groups, and these differences
are driven by the clinical condition rather than by body height. The limitation
is that treating each variable independently ignores their physiological
correlation - which motivates the multivariate analyses in the next folders.

## How to run (MATLAB)
Requires the Statistics and Machine Learning Toolbox. Place the dataset next to
the scripts, then run `anova_regression_ancova.m`.
