# 03 - Repeated-Measures / Mixed ANOVA (Force-Time Data)

## Question
Does the *temporal pattern* of ground reaction forces during the stance phase
differ between groups - information that a simple per-subject average would hide?

## Data used
A repeated-measures ground reaction force dataset (`02_ForceAnalysis_data_Repeated`)
in long format: `PatientID`, `GroupName` (Conservative / TKR-planned), `Sample`
(three stance-phase time points), and multiple force variables (prefixed `fR`).
The raw data is **not published** in this repository.

## Method and code
- [`oneway_and_mixed_anova.m`](oneway_and_mixed_anova.m) - driver: (1) a one-way ANOVA on each subject's time-averaged force as a univariate baseline, then (2) a mixed (split-plot) ANOVA with a between factor (Group) and a within factor (Time), reshaping long -> wide and validating against MATLAB's `fitrm`/`ranova`.
- [`mixed_anova_manual.m`](mixed_anova_manual.m) - mixed ANOVA from scratch: full between/within sum-of-squares decomposition, degrees of freedom, and F-tests for Group, Time, and Group x Time.
- [`anova.m`](anova.m) - one-way ANOVA helper used for the baseline.

## Results
- The one-way ANOVA on averaged force and the between-subjects term of the mixed ANOVA give **identical group p-values** (e.g. `fRGRAPM` p = 0.0035, `fRHPIEM` p = 0.0435), confirming they test the same thing.
- The **Time** factor is highly significant for almost all variables (forces change sharply across stance).
- Crucially, several variables with no group difference in *average* (e.g. `fRGRVEM`, `fRKAPM`) show a highly significant **Group x Time interaction**.

## Conclusion
The interaction term is the key insight: two groups can apply the *same average*
force yet with opposite timing strategies that cancel out when averaged. The mixed
ANOVA shows that clinical treatment affects the *strategy* of force application
over time, not merely its magnitude - something the univariate average cannot
reveal.

## How to run (MATLAB)
Requires the Statistics and Machine Learning Toolbox. Place the dataset next to
the scripts and run `oneway_and_mixed_anova.m`.
