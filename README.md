# Propofol sensitivity estimation with instrument events

Simulation code for "Propofol Sensitivity Estimation Under Surgical Stimulation Using Instrument Events in Offset-Free Predictive Control".

Requirements: MATLAB with the Optimization Toolbox and the Statistics and Machine Learning Toolbox.

```matlab
run_paper      % simulate all cases, traces in results/
make_numbers   % summary numbers in results/numbers.txt
make_figures   % figures in figures/
```

## License

MIT (`LICENSE`). The demographics in `cohort.mat` come from the VitalDB open dataset (Lee et al., Sci Data 9:279, 2022, doi:10.1038/s41597-022-01411-5) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the PD and haemodynamic parameters are synthetic draws.
