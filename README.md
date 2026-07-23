# Biomechanics of Gait - Statistical Analysis of Total Knee Replacement Patients

Statistical and time-series analysis of human walking, comparing patients managed
**conservatively** with those **planned for Total Knee Replacement (TKR)**. The
work spans classical univariate statistics through multivariate and continuous
(waveform) methods, with the core algorithms implemented **from scratch in MATLAB**
and validated against established toolboxes.

> **Central question:** Do patients with different clinical conditions
> (Conservative vs. TKR-planned) exhibit significantly different biomechanical
> profiles during gait, and what is the most appropriate statistical framework to
> detect such differences?

Originally developed for the *Advanced Biosignal Analysis* course at Universitat
Pompeu Fabra (UPF). Each analysis tackles a different question with a different
methodology; together they form a progression from the simplest scalar comparison
to full multivariate waveform analysis.

## Analyses

Each folder is a self-contained analysis with its own README (question, methods,
results, and conclusions).

| # | Analysis | Question it answers | Core method | Key finding |
|---|----------|---------------------|-------------|-------------|
| [01](analyses/01-univariate-scalar/) | Univariate scalar | Do single gait parameters differ; does height confound? | ANOVA, linear regression, ANCOVA | Most parameters differ by group; effect is not explained by height |
| [02](analyses/02-multivariate-scalar/) | Multivariate scalar | Do groups differ when variables are analyzed jointly? | Hotelling's T-squared, MANOVA, normality/outlier screening | Significant joint difference (T-squared = 25.33, p = 7.2e-04), robust to cleaning; driven by treatment, not age |
| [03](analyses/03-repeated-measures-mixed-anova/) | Repeated-measures | Does the *timing* of forces differ, not just the average? | Mixed (split-plot) ANOVA | Significant Group x Time interaction hidden by averaging |
| [04](analyses/04-continuous-waveform-spm1d/) | Continuous waveforms | *Where* in the gait cycle do groups differ? | Statistical Parametric Mapping (SPM1D) | Significant clusters in stance and swing; multivariate SPM is the most complete test |
| [05](analyses/05-phase-synchronization/) | Phase synchronization | Does training change hip-trunk coordination? | Hilbert transform + RMRL + mixed ANOVA | Meaningful negative result: no significant training or gender effect |

The progression in analytical complexity:

| Level | Analysis | Scope |
|-------|----------|-------|
| Univariate, scalar | 01 | Single variables, single time point |
| Multivariate, scalar | 02 | Multiple variables jointly, scalar summary |
| Repeated-measures, scalar | 03 | Between + within (time) factors |
| Continuous (uni/multivariate) | 04 | Full gait-cycle waveforms |
| Phase-domain, mixed design | 05 | Synchronization metric, pre/post design |

## Methods and tools
- **Language:** MATLAB.
- **From-scratch implementations:** one-way ANOVA, ANCOVA, mixed/split-plot ANOVA, two-sample Hotelling's T-squared, two-way MANOVA (Wilks' Lambda), Mahalanobis outlier detection, Q-Q normality tests, and the Hilbert-transform-based synchronization metric (MRL / renormalized MRL).
- **Validation:** custom results are cross-checked against MATLAB built-ins (`anova1`, `anovan`, `fitlm`, `fitrm`/`ranova`, `manova1`).
- **Specialized toolbox:** [spm1d](https://spm1d.org/) for continuous waveform (Statistical Parametric Mapping) analysis in folder `04`.

## Repository structure
```
README.md                         Project overview (this file)
Report.pdf                        Final written report
analyses/
  01-univariate-scalar/           ANOVA / regression / ANCOVA
  02-multivariate-scalar/         Hotelling's T-squared / MANOVA / normality
  03-repeated-measures-mixed-anova/  Mixed ANOVA on force-time data
  04-continuous-waveform-spm1d/   SPM1D waveform analysis
  05-phase-synchronization/       Hilbert transform + RMRL
```
Selected analyses include a `results/` folder with saved output.

## Data availability
The clinical and sensor datasets used in this course are **not published** in this
repository for privacy reasons. Each analysis README describes the dataset it used
(variables and structure) so the code and results can be understood without the
raw data. The scripts reference dataset filenames and, in folders `04`/`05`, local
paths that should be repointed to your own data before running.

## Documents
- [Final report (PDF)](Report.pdf) - complete written synthesis of all analyses.

## Author
Jan Regla - *Advanced Biosignal Analysis*, Universitat Pompeu Fabra.
