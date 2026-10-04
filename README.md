# B-ISAC: Backscatter Integrated Sensing and Communication

MATLAB implementations and simulation plots for a final-year project on
Integrated Sensing and Communication (ISAC). The repository is organized into
two independent tracks:

1. A terrestrial implementation of the B-ISAC paper.
2. A UAV/NTN extension of its Stage 2 least-squares (LS) estimation problem.

The baseline paper is Z. Zhao et al., [“B-ISAC: Backscatter Integrated
Sensing and Communication for IoE Applications”](https://arxiv.org/abs/2407.19235).
The UAV/NTN channel model follows P. Kanani et al., “HAPS-ISAC: Enhancing
Sensing and Communication in 6G Networks With Advanced MIMO Beamforming”
(IEEE Open Journal of the Communications Society, 2025).

## Repository layout

```text
B-ISAC-Plots/
├── B-ISAC-Paper/                 # Terrestrial paper implementation scripts
│   └── plots/                    # Plots for the terrestrial implementation
├── UAV-NTN/                      # UAV/NTN extension and validation scripts
│   ├── plots/                    # UAV/NTN plots and diagnostic history
│   └── results/                  # Saved MATLAB result/workspace files
└── README.md
```

## Terrestrial B-ISAC paper implementation

The MATLAB scripts in [`B-ISAC-Paper/`](B-ISAC-Paper/) reproduce the paper's
terrestrial simulations:

| Stage | Scripts | Purpose |
|---|---|---|
| Tag detection | `TagDetection_fig3.m`, `TagDetection_Fig4a.m`, `TagDetection_Fig4b.m` | Joint-beamforming beampattern and detection-probability plots |
| LS tag estimation | `TagEstimation_Fig5.m`, `fig6a_updated.m`, `fig6b_updated.m` | LS beampattern and estimation-error plots |
| LMMSE tag estimation | `fig7_updated.m`, `fig8_updated.m`, `fig9.m`, `fig9b.m` | LMMSE beampattern, estimation error, and comparison plots |
| Communication enhancement | `fig10a.m`, `fig10b.m`, `fig11.m`, `fig12.m` | SCA/alternating-optimization convergence, beampattern, and rate plots |

The Stage 3 scripts use `runAlgorithm2Only.m` and `runStage3Alg.m`. The
available terrestrial plot files are in
[`B-ISAC-Paper/plots/`](B-ISAC-Paper/plots/).

## UAV/NTN concept and validated P2 pipeline

The extension moves the access point to an aerial platform serving a ground
backscatter tag and a ground UE. Current validated simulations use UAV
altitudes of 50 m and 100 m, a 4×4 UPA at 3 GHz, and a Rician channel with
free-space path loss. These results are not HAPS-altitude simulations.

Use the **validated** channel generator and P2 solver for new Stage 2 runs:

- `generate_NTN_channel_v2.m` — corrected UPA angle convention and tag-link
  geometry; models tag-to-UE interference as a scalar SISO channel.
- `solve_P2_reduced.m` — normalized, numerically robust LS solver with an
  analytic feasibility test and validation against the original SINR
  constraint.
- `p2_scaling_check.m` — compares the original and normalized formulations
  against the closed-form reference.
- `step2_control_retest.m` — checks the robust solver against the terrestrial
  paper control case and an NTN regression case.
- `step3_generator_check.m` — validates the channel-generator corrections.
- `step4_montecarlo_p2.m` — validated LS error versus transmit power.
- `step5_montecarlo_gamma.m` — validated LS error versus UE SINR threshold.

The Step 4 and Step 5 scripts compare each solve with a closed-form optimum,
check feasibility and residuals, and only average points where all channel
realizations are feasible. Their saved data files are in
[`UAV-NTN/results/`](UAV-NTN/results/). The measured maximum
relative errors against the closed form were `1.27e-6` over 1,167 solves for
Step 4 and `1.37e-5` over 1,707 solves for Step 5.

### Plot previews

Terrestrial plots are stored separately in
[`B-ISAC-Paper/plots/`](B-ISAC-Paper/plots/):

![Terrestrial LS estimation error versus UE SINR threshold](B-ISAC-Paper/plots/fig6a.png)

UAV/NTN plots are stored in
[`UAV-NTN/plots/`](UAV-NTN/plots/). These are the validated Monte Carlo
results for the transmit-power and SINR-threshold sweeps:

![Validated UAV/NTN LS estimation error versus transmit power](UAV-NTN/plots/step4_validated_power_sweep.png)

![Validated UAV/NTN LS estimation error versus UE SINR threshold](UAV-NTN/plots/step5_validated_gamma_sweep.png)

### Diagnostic history

Earlier iterations are retained under [`UAV-NTN/`](UAV-NTN/) for
reproducibility, but are **not** the recommended pipeline:

- `generate_NTN_channel.m` is the superseded channel-generator version. It is
  retained for regression checks in `step3_generator_check.m`.
- `run_P2_MonteCarlo_fig1.m`, `run_P2_MonteCarlo_fig2.m`,
  `run_P2_MonteCarlo_v1.m`, and `run_P2_MonteCarlo_v5.m` record earlier
  simulation/diagnostic attempts. In particular, the v5 isotropic-gap plot is
  solver noise and should not be interpreted as a physical result.
- The original terrestrial control-test scripts are retained to document the
  debugging history; use `step2_control_retest.m` for the validated control.

The UAV/NTN figures are in [`UAV-NTN/plots/`](UAV-NTN/plots/). The historical
v1 power sweep is valid in its isotropic high-power region; its overlapping
altitude curves there are expected. The validated Step 4 and Step 5 plots
show the low-power/SINR regimes where the UE constraint binds.

## Requirements

- MATLAB (the project was exercised with MATLAB R2025b).
- CVX for MATLAB, configured with an SDP solver.
- SDPT3 is the default solver in the validated pipeline; SeDuMi is used as
  the alternate solver by the retry ladder in `solve_P2_reduced.m`.

Install and configure CVX before running the optimization scripts. The
validated Monte Carlo scripts use 30 channel realizations and can take
several minutes; runtime depends on the machine and solver configuration.

## Running the scripts

Run each script from its project folder so MATLAB can resolve the local
functions and helper scripts:

```matlab
cd('B-ISAC-Paper')
run('TagDetection_fig3.m')
```

For the UAV/NTN validation sequence:

```matlab
cd('UAV-NTN')
run('p2_scaling_check.m')
run('step2_control_retest.m')
run('step3_generator_check.m')
run('step4_montecarlo_p2.m')
run('step5_montecarlo_gamma.m')
```

The Step 4 and Step 5 Monte Carlo runs are the longest. They save
`step4_results.mat` and `step5_results.mat` under `UAV-NTN/results/`.

## Numerical and modeling notes

- Do not rely on a CVX status flag alone. Check the original physical SINR
  constraint residual after every solve; the NTN-scale coefficients can be
  smaller than solver feasibility tolerances.
- The reduced P2 formulation removes cancellation from the original SINR
  constraint. Its numerical result is checked against that original
  constraint and against a closed-form reference.
- The NTN channel uses the array-normal angle convention from the channel
  model paper: a ground user directly below the platform is broadside.
- The current NTN trade-off is dominated by the noise-limited UE link. The
  tag-to-UE reflected-interference term is negligible under the modeled
  double-path-loss geometry.

## Contributors

Mohammed Aaquibuddin and Swaraj Baswade

Electronics and Communication Engineering, VNIT Nagpur

Final-year project: Integrated Sensing and Communication for Next-Generation
Networks
