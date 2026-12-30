# Model and calibration

## Inputs

The JSON key `grams` maps ingredient names to nonnegative weights. Only ratios matter. Optional `process` keys and defaults are listed in the Process dataclass. Mass is in grams, thickness and pan diameter in mm, temperatures in °C and power in W. Treat mass and geometry as independent inputs. Optional `seconds` must increase. Set `viscosity_Pa_s` only for a measured uncooked batter using the study protocol. This replaces the composition predictors for transport, while heat capacity and water still come from ingredients.

## Equations

BakeSim uses two thermal control volumes connected by conduction. One reservoir tracks lost water. A setting variable reduces contact as the hot face cooks. This is an empirical reduction of transport and setting, distinct from the paper's finite-element implementation.

Let B and U be lower and upper temperatures, M the cumulative mass lost in kg and s a dimensionless setting proxy. A is the circular footprint, d the thickness in meters, m the initial mass in kg, w its water fraction, c the mass-weighted specific heat and S the logistic function. Initial B and U equal the batter temperature. Initial M and s are zero.

```text
C = (m c − M c_water) / 2
Q_in = min(power, A [h_late + h_extra (1 − s)] [T_plate − B])
Q_link = 2 k A (B − U) / d
Q_air = 12 A (U − T_air)
dM/dt = A flux S((U − 61)/8) max(0, 1 − M/(m w))
ds/dt = S((B − 72)/5) (1 − s) / 15
C dB/dt = Q_in − Q_link − 2257000 dM/dt
C dU/dt = Q_link − Q_air
```

The plate is a constant effective boundary with capped input. Actual pan temperature can vary. Evaporation removes latent heat at the lower node, with vapor escape controlled by upper temperature and remaining water. A single setting rate approximates the combined transition during pasting and protein coagulation. Its thresholds, time scale, air coefficient and evaporation sigmoid are engineering assumptions. They are not independently measured reaction constants. Net incoming heat is integrated for a numerical balance check. Local temperatures can exceed 100 °C because no explicit boiling constraint or phase boundary is imposed. The upper temperature and loss are the only scored states.

## Inverse problem and prediction

SciPy DOP853 integrates the equations. Each training curve independently identifies four effective parameters using bounded nonlinear least squares in log coordinates. Residuals are divided by 2 °C and 1 pp respectively and augmented by 0.25 times the log deviation from START. Bounds and starting estimates are in model.py. Independent fits are cached by the full composition and observations, never by name. Parameters can compensate for each other and should not be interpreted as measured properties.

For each unseen group the transfer model predicts log parameters from training-standardized composition or initial log viscosity. Ridge penalty equals the number of training flours and the intercept is unpenalized. Predictions are constrained to the same parameter bounds. Direct regressions use identical features and predict all time points at once. The mean baseline takes the training average at each time. The saved CSV lists the training names for each prediction.

The CLI uses exploration.json, the independent log fits on all seven flours, to support fast sweeps. Regenerate with `python -m bakesim calibrate > bakesim/exploration.json`. Benchmarking always refits from the training observations and never loads that file. The exploration flags check marginal ranges and exact composition matches. They are warnings, not uncertainty bounds.

Reference run used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, PyMuPDF 1.26.6 and Pillow 13.0.0. Floating-point optimizers can vary across platforms. The regression test allows 0.02 in each aggregate RMSE.
