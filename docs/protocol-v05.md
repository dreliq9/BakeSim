# v0.5 frozen retrospective validation protocol

Compare existing v0.4 measured+lumped model against the full v0.5
coupled model and four full-minus-one ablations. Same recipes, ingredient
catalog, mass/volume and boundary assumptions. v0.4 cannot model flipping
and separate whipping; for that baseline use identical mixing seconds.
v0.5 uses 1 s steps, 7 layers; v0.4 existing 2 s default. No endpoint
fitting for raw forward or control-relative results. Prior coefficient
calibration uses the old BS25 K/n data only. Recipe labels not supplied to
readout features. New targets are a separate file, known retrospectively
from the literature; no claims of blinding.

Primary: case- and study-balanced mean absolute percentage error (MAPE)
over raw measured height, diameter, volume/mass, loss, moisture, batter
density, K and n when available (16 recipes). Also evaluate 13 noncontrol
formulations with one measured control endpoint per study; predict
control_obs * physics_candidate / physics_control. Compare with
control-only predictor (no formulation effect). Pore area fraction from
images is a separate proxy diagnostic; no exact conversion of texture N,
G' or G'' from constitutive proxies is claimed. Every prediction scored
against the same row for every arm. Secondary leave-one-formulation-out
same-study ridge readout, control retained (for cricket, level held out;
muffins family held out; maize wheat-EWP reference treated as distinct
recipe family, not independent in inference). Compare mean, composition+
assay ridge and same readout feature sets from v4/v5 and ablations.
Ridge scaling is training-fold-only with fixed regularization. Report
the separate study results, every formulation, the leave-one-case-out
range in aggregate gain and case wins. No model selection or tuning after
score inspection; ablations are descriptive. Reliability requires a gain
over v4 on each independent study, robustness to case removal, and
beating the control-only predictor on the control-relative test. Small
n, dependent treatments and shared process assumptions mean this cannot
establish statistical or prospective reliability.

Numerical checks: energy residual and positive mass in spatial solver,
gas source ledger, HB monotonic stress and yield arrest, species gel
response, grid/time refinement on synthetic input. These verify
implementation, not real-world validity. Commit protocol and code before
running benchmark; preserve even negative results.
