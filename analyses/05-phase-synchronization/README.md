# 05 - Phase Synchronization & Movement Coordination

## Question
Does a training intervention improve inter-segmental movement synchronization
(hip vs. trunk rotation), and does gender modulate this effect?

## Data used
Raw inertial/motion sensor recordings for each subject before and after a
training intervention (time series of joint angles including right hip rotation
and lumbar rotation), plus a `Gender` lookup table. These recordings are large
raw signals and are **not published** in this repository.

## Method and code
[`phase_synchronization.m`](phase_synchronization.m) covers the full analysis:
- Signal inspection (vertical GRF, right vs. left knee flexion).
- **Hilbert transform** of detrended right-hip-rotation and lumbar-rotation signals to extract instantaneous phase.
- **Mean Resultant Length (MRL)** and its bias-corrected **Renormalized MRL (RMRL)** as the phase-synchronization metric.
- Batch computation of RMRL before/after for every subject.
- A two-way **mixed ANOVA** (within factor: Training; between factor: Gender) on the RMRL values, implemented from scratch.

## Results
- Training: F(1,18) = 0.852, p = 0.368 - not significant.
- Gender: F(1,18) = 1.019, p = 0.326 - not significant.
- Training x Gender interaction: F(1,18) = 1.280, p = 0.273 - not significant.

## Conclusion
A meaningful **negative result**: hip-trunk phase synchronization did not change
significantly after training and did not differ by gender. The Hilbert transform
combined with RMRL is the appropriate tool for quantifying phase coupling between
oscillatory biomechanical signals, and the mixed ANOVA correctly handles the
pre/post design with a between-subjects factor.

## How to run (MATLAB)
Requires the Signal Processing Toolbox (`hilbert`, `detrend`). Point the
`filePath` / `rootFolder` variables at your local copy of the sensor recordings
and run `phase_synchronization.m`.

> Note: set the `filePath`, `rootFolder`, and `Gender.xlsx` paths in
> `phase_synchronization.m` to your local data before running.

## Outputs
The script produces per-subject RMRL tables and time-series/phase figures, plus
the mixed-ANOVA table. Add exported figures/tables to a `results/` folder here
when you run it locally.
