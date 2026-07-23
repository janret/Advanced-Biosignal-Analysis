# 04 - Continuous Waveform Analysis (Statistical Parametric Mapping, SPM1D)

## Question
At which *specific phases of the gait cycle* do the groups differ, and does a
multivariate waveform test add value over separate per-signal waveform tests?

## Data used
Time-normalized gait-cycle waveforms: vertical ground reaction force
(`GRF_Gait_Cycle`) and knee flexion-extension angle (`KFE_Gait_Cycle`), each with
a `GroupName` and `Age` label, plus cortical bone mineral density profiles
(`ControlCort_00`, `FractCort_00`) for the BMD analysis. The raw data is **not
published** in this repository.

## Method and code
- [`spm_grf_kfe.m`](spm_grf_kfe.m) - the main SPM1D analysis: mean +/- SD waveform plots, two-sample SPM t-tests on GRF and KFE, a balanced two-way SPM ANOVA (Group x Age), and a multivariate SPM Hotelling's T-squared combining GRF + KFE.
- [`spm_bmd.m`](spm_bmd.m) - SPM1D two-sample t-test on cortical BMD profiles (Control vs. Fracture).

## Results
- **GRF t-test:** significant clusters during early stance and around the second (push-off) peak (p < 0.001).
- **KFE t-test:** significant difference during the swing phase (~60-75% of the cycle, p = 0.004).
- **Two-way ANOVA:** significant main effect of Group; no significant Age effect or Group x Age interaction.
- **Multivariate Hotelling's T-squared (GRF + KFE):** significant clusters during early stance, mid-stance, and late stance/swing (p from 0.035 to 0.004).

## Conclusion
SPM1D preserves the full temporal structure of the gait cycle and pinpoints
*where* the groups differ, not just *whether* they differ. The multivariate
SPM Hotelling's T-squared is the most complete analysis in this project: it keeps
the time information, combines multiple signals, and avoids the multiple-comparison
inflation of separate tests.

## How to run (MATLAB)
Requires the **[spm1d](https://spm1d.org/) MATLAB toolbox** (not bundled here) on
the path, plus the Statistics Toolbox. Set the `spm1dRoot` path at the top of
`spm_grf_kfe.m`, place the datasets next to the scripts, and run.

> Note: set the `spm1dRoot` variable near the top of `spm_grf_kfe.m` and
> `spm_bmd.m` to your local `spm1d` installation before running.

## Outputs
This analysis is inherently figure-based (SPM t/F/T-squared curves with shaded
significant clusters). Add the exported figures to a `results/` folder here when
you run it locally in MATLAB.
