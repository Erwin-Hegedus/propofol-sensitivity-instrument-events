# Code for "Propofol Sensitivity Estimation Under Surgical Stimulation Using Instrument Events in Offset-Free Predictive Control"

Requirements: MATLAB (tested on R2024b) with the Optimization Toolbox (fmincon)
and the Statistics and Machine Learning Toolbox (prctile).

```matlab
run_paper      % every simulated case, 93 per patient, about 4 min per patient; traces in results/pid_NNN.mat
make_numbers   % every number of the paper from the model and the simulations -> results/numbers.txt
make_figures   % Fig. 1 to 3 -> figures/
```

`run_paper(pids)` runs a subset of patients; patients already saved are skipped.
Fig. 1 and 2 need patient 41; Fig. 3 and `make_numbers` use all saved patients.

| File | Content |
|---|---|
| `cohort.mat` | the 50 synthetic patients: VitalDB demographics, drawn PD parameters, MAP response ratio |
| `config.m` | all constants; `config('population')` or `config('personalized')` |
| `pk.m`, `pkstep.m` | Schnider / Minto PK with effect site, exact discretization |
| `model.m` | BIS, MAP and HR outputs |
| `stimulation.m` | Struys stimulation profile (realistic, varied) and instrument events |
| `Estimator.m` | EKF, information-subspace projection, disturbance models without and with events |
| `NMPC.m` | cost, soft constraints, fmincon SQP |
| `simulate_case.m` | one closed-loop case with a prescribed true C50P path, NMPC solved by the trigger rule |
| `run_paper.m` | the cases of Sec. 3.3: 3 scenarios x 2 profiles x 3 estimators x 4 amplitudes, and the checks |
| `make_numbers.m`, `make_figures.m` | the numbers and figures from the saved traces |
| `pick_case.m`, `c50_error.m` | one case from a patient file; the estimation error in percent |

All BIS metrics use the noise-free BIS of the virtual patient; the controllers see the
noisy measurement. Each case uses the noise seed 1701 + patient id, so results are
reproducible.

Not reproduced here, since they need VitalDB data: the population PD values and the
cohort draws (provided as `config.m` constants and `cohort.mat`), and the BIS change
after skin incision in 798 records (Sec. 2.2).

## License

The code is under the MIT License (`LICENSE`). The age, weight, height and sex in
`cohort.mat` come from the VitalDB open dataset (Lee et al., Sci Data 9:279, 2022,
doi:10.1038/s41597-022-01411-5) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/);
the PD and haemodynamic parameters next to them are synthetic draws.
