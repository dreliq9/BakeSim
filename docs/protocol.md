# Evaluation contract

Retrospective cross-validation after inspecting the publication and plots. Lock the design before computing scores. No independent confirmatory cohort is available. Seven groups, one per flour. No splitting time points or counting five replicates as independent cases. Predict 30 to 240 seconds at 30 s intervals using the same recipe proportions, mass and pan protocol. Exclude the trivial initial condition. Targets are experimental mean upper surface temperature and cumulative mass loss as a percentage of poured mass.

* Fit independent positive transport parameters from training curves only, then use ridge regression on log parameters with fixed penalty equal to the number of training groups. Features are wet batter fractions of water, fat, protein, fiber and carbohydrate, standardized on training groups. No sample IDs or published inverse estimates. Predict an entire held-out curve from the composition and the common protocol.
* Compare with the training mean at each time, and direct ridge prediction from the same fractions with the same penalty.
* Separately evaluate a measured-batter variant using only log initial viscosity as the feature for parameter transfer, with the same ingredient heat capacities. This requires a rheometer result on the unseen batter. Include a direct viscosity regression control.
* Report pooled RMSE and MAE for both outputs, endpoint errors and every fold, including failures. No picking the best method and relabeling it as the primary. Report leave-legumes-out transfer as a small stress test.
* Freeze settings before scoring. Later changes to the evaluation or calibration should be documented. Do not treat repeated fits on this suite as independent discoveries.
