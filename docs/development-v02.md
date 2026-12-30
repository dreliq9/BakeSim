# Development results — v0.2

See [the frozen protocol](protocol-v02.md) and [raw predictions](../results/v02/).
The original model and benchmark remain unchanged. v2 is an experimental
secondary solver. These are retrospective, group-held-out scores on published
data; no new physical experiments were performed.

## Formulation prediction

All values are pooled RMSE, in degrees Celsius and percentage points of
initial batter mass, respectively.

| Method | Seven-flour holdout temp | Seven-flour holdout loss | Both legumes temp | Both legumes loss |
|---|---:|---:|---:|---:|
| Mean curve | 0.87 | 2.85 | 1.08 | 1.81 |
| Recipe ridge | 0.92 | 2.32 | 1.52 | 2.51 |
| v1 recipe | 1.92 | 2.38 | 2.05 | 2.57 |
| Estimated-viscosity ridge | 0.88 | 2.34 | 1.13 | 0.90 |
| v1 estimated viscosity | 1.89 | 2.37 | 1.95 | 1.27 |
| v2 recipe | 1.39 | 2.46 | 2.39 | 2.69 |
| v2 estimated viscosity | 1.40 | 2.47 | 1.95 | 1.42 |
| Measured-viscosity ridge | 0.90 | 1.64 | 1.09 | 1.23 |
| v1 measured viscosity | 1.91 | 1.66 | 2.05 | 0.74 |
| v2 measured viscosity | 1.39 | 1.79 | 1.68 | 0.57 |

All training-only transformations use the same standardized ridge scheme,
penalty and split as v1. All-data exploration fits are separate from scoring.
Viscosity estimation uses log Pa·s at the study's 25°C, 200/s protocol.
Its LOO log RMSE is 0.531 (geometric mean baseline 0.794), but group holdout
log RMSE is 0.897 (baseline 0.415). Both legume viscosities are overestimated.
Oats are still a failure (0.304 Pa·s predicted, 0.984 measured).
An estimated viscosity is neither a new independent observation nor a
substitute for a characterized rheological curve.

v2 improves temperature against v1 in several arms but loses against simple
curve regression, and moisture predictions degrade in most LOO arms.
The grouped measured-viscosity result is promising but only two recipes.
Six out of seven v2 exploration fits approach the conductivity upper bound
(1.2 W/m K); the transport coefficients are effective fitted parameters,
not reliable estimates of intrinsic conductivity. This is an identifiability
warning, not grounds for widening the bound after looking at the scores.

## Additional independent observations: aqueous starch/protein responses

Conditional on a measured starch-only control at the corresponding starch
loading. All four blends at a given protein level are absent from training.
The protein-specific model fits a line to log ratios for peak viscosity and
enthalpy and a line to the onset difference, as a function of protein fraction.
The pooled model averages the effects across all training proteins at each
level. This illustrates an ingredient interaction rather than a universal
protein coefficient.

| Holdout | Method | Peak (cP) | Enthalpy (J/g starch) | Onset (°C) |
|---|---|---:|---:|---:|
| 20%, interpolate | No interaction | 411.31 | 1.58 | 2.29 |
| | Pooled | 404.09 | 0.78 | 0.81 |
| | Protein-specific | 146.12 | 0.57 | 0.58 |
| 30%, extrapolate | No interaction | 587.34 | 1.45 | 2.70 |
| | Pooled | 549.05 | 1.19 | 1.01 |
| | Protein-specific | 216.34 | 0.96 | 1.15 |

These responses are not used to fit the pancake transport model.
RVA peak viscosity under heating and shear is distinct from initial cold
batter viscosity; DSC onset and enthalpy do not establish degree of pancake
gelatinization. The dry blend percentages are not flour replacement percentages.
The module requires an explicit measured control and supports 10–30% only.
Extrapolation beyond the training range within that window is not guaranteed.

## External transfer: a different cooking rig

Fit only the 2021 wheat recipe then predict Sanz-Serrano et al.'s raw 2017
experimental curves at five temperatures (180–260°C). No 2017 outcome was
used for the fit. The model does not consume observed disk temperatures.
The published geometry and missing poured mass motivate two pre-specified
scenarios. Using a 90 mm disk with 3 mm thickness yields 21.18 g; 3.5 mm
yields 24.72 g. Power density is assumed equal to the training study, and
the plate setpoint is held constant despite the measured disk cooling.

| Thickness assumption | Predictor | Probe RMSE °C | Loss RMSE pp |
|---|---|---:|---:|
| 3 mm | 2021 wheat curve | 9.19 | 3.97 |
| | v1 | 9.49 | 5.31 |
| | v2 | 5.97 | 5.19 |
| 3.5 mm | 2021 wheat curve | 9.19 | 3.97 |
| | v1 | 10.19 | 3.50 |
| | v2 | 7.47 | 2.96 |

Mass uncertainty matters; do not choose the best scenario by score. These
tests demonstrate transfer under changed geometry, rig, and conditions,
not independent replication by an unrelated research group. The upper
sensor is fixed at 3.5 mm and not necessarily the area-averaged free surface.

## Physical model and remaining limitations

The v2 state tracks two temperature nodes, loss, independent starch
gelatinization and protein denaturation proxies, and an energy ledger.
Flour starch is approximated as 90% of its nonfiber carbohydrates.
Only responsive protein is included in the setting mixture; different
thermal response classes for egg, whey and plant protein are assigned broad
midpoints (65, 75, 85°C). Wheat starch midpoint 65°C is a broad placeholder.
These are **not** ingredient-specific measurements or a fitted kinetic library.
Hydration factor = remaining water / (remaining water + proxy binding
capacity). Capacity is an assumed linear combination of crude protein,
fiber and converted starch. It is not measured bound water or water activity.
Starch's 7.4 kJ/kg heat sink is an order-of-magnitude prior from the 2025
pure starch DSC observations. Protein transition enthalpies are omitted.
Both reaction proxies use the bottom temperature and 15 s characteristic
time. The v2 evaporation term uses top saturation-vapor-pressure proxy,
fixed 50% ambient RH, hydration factor and remaining water fraction. It
does not track local vapor transport or separate liquid and vapor phases.
Latent heat is removed at the hot node as in v1. All retained equations
are lumped approximations.

Next: measure independent whey / gluten pancake substitution series
at fixed water and adjusted water, record pour mass and layer dimensions,
initial viscosity or spread under a defined test, surface temperature, loss,
and final thickness/texture. Collect ingredient-specific starch, water
absorption, shear-rate and transition measurements. Fit these independently
rather than adding unconstrained parameters to the seven-flour series.
