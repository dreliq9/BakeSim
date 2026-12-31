# v0.6 development: vented pores and oven transport

**Result:** large improvement in absolute endpoint accuracy, no reliable
substitution-transfer advantage. Experimental opt-in only. Frozen source
and protocol were committed before computing any cooked endpoint errors
(local tree `847fa9a9b656a601af16687c79ad22b24364d3ad`, remote freeze
`aadac3c033e0d47089a8be78ccdb886adde0ee17`). The source studies were read
during data assembly: retrospective, not prospective blind testing.

## Model changes

* Three-class source gas population balance: smooth yield-dependent mobility,
  coalescence, crowding- and modulus-dependent opening hazard, escape of
  labeled air/CO2 separately from collapse of ambient-filled open pores.
  Pre-pour mixing release reduces available hot CO2.
* Measured cold Herschel–Bulkley K/n, yield, G' and temperature-dependent
  assay curves can replace or offset proxies. Only K/n and density were
  available for the actual fresh recipes. No independently measured rupture
  rate, hot yield curve or G' data used.
* Axial implicit heat transport with porosity-dependent effective
  conductivity, radiation, mold-bottom and distributed side conduction,
  surface activity and drying-dependent crust vapor resistance. Seven
  axial layers; side heating is an approximation, not a 2D solver.
* Constituent specific volumes, fat-dependent aeration and optional measured
  batter/degassed densities. Raw density above estimated degassed density
  gives a flagged zero-air bound (two egg cases).
  
See [the source ledger](data-v06.md) for measured properties vs priors.
The v6 mechanisms are not individually identified by these endpoints.
The venting ablation also removes the pre-pour release correction; it
does NOT isolate the pore-opening rate from the chemistry.

## Frozen fresh formulation benchmark

23 formulations, four published study groups, 50 primary cooked scalar
endpoints per recipe-only arm. Equal endpoint within case, case within
study, and study weight overall. Lower MAPE is better.

| Model | Chickpea (10) | Egg (4) | Black rice (5) | Sorghum (4) | Overall |
|---|---:|---:|---:|---:|---:|
| v4 | 48.97 | 68.97 | 56.16 | 48.11 | 55.55 |
| v5 | 94.63 | 60.65 | 42.26 | 25.88 | 55.86 |
| v5 minus bubbles | 49.91 | 70.05 | 57.73 | 32.41 | 52.53 |
| v6 | 22.70 | 36.24 | 13.96 | 37.98 | 27.72 |
| v6 minus venting/mix release | 115.50 | 31.16 | 12.78 | 25.80 | 46.31 |
| v6 minus thermal | 48.22 | 65.87 | 51.97 | 42.64 | 52.17 |

Raw errors fall 50.4% vs v5, 47.2% vs the stronger prior
v5-minus-bubbles. v6 wins on 19/23 cases against each. Dropping any single
case leaves gains of 49.7–51.3% and 46.6–48.1% respectively; not a
confidence interval. Three oven studies improve; sorghum degrades. The
mandatory per-study improvement criterion is not met.

## Substitution transfer is not solved

Scale each raw simulated candidate/control ratio by the actual measured
control endpoint. This tests changes due to formulation, not absolute
scale. 17 candidates, 36 primary scalars.

| Model | Chickpea | Egg | Black rice | Sorghum | Overall MAPE (%) |
|---|---:|---:|---:|---:|---:|
| Control-only (no predicted change) | 6.72 | 8.19 | 13.44 | 11.46 | 9.95 |
| v4 | 5.94 | 8.10 | 13.23 | 11.38 | 9.66 |
| v5 | 169.55 | 7.53 | 13.14 | 11.42 | 50.41 |
| v5 minus bubbles | 6.31 | 8.02 | 13.21 | 11.42 | 9.74 |
| v6 | 9.79 | 8.14 | 13.26 | 8.23 | 9.86 |
| v6 minus venting/mix release | 6.23 | 7.87 | 13.25 | 11.43 | 9.69 |
| v6 minus thermal | 11.82 | 8.01 | 13.42 | 11.47 | 11.18 |

v6 beats control-only by just 0.09 percentage points and loses to v4
and v5-minus-bubbles. It wins 13/17 vs v5 but only 4/17 vs
v5-minus-bubbles; removing individual cases gives -8.6% to +5.0%
gain relative to the latter. The 80% relative improvement vs full v5
is dominated by the chickpea failure in v5, not proof of predictive
substitution sensitivity.

## Independent batter measurements (conditional arm)

Compare identical 19 oven formulations and 38 cooked endpoints.
Cold K/n measured for chickpea; density measured for egg/black rice.
Those input measurements are NOT scored as outcomes in this arm.

| Model | Raw MAPE (%) | Control-relative MAPE (%) |
|---|---:|---:|
| v5 | 65.85 | 63.40 |
| v5 minus bubbles | 59.23 | 9.18 |
| v6 | 24.30 | 10.40 |
| v6 with assays | 25.30 | 10.81 |
| Control-only | — | 9.45 |

These measurements do not improve cooked predictions yet. In particular,
room-temperature steady flow is not enough to identify how structure
forms and holds gas during heating. Density alone is insufficient to
infer initial voids when condensed mixing volume is unknown. Do not
interpret this as a rejection of measured rheology generally.

## Diagnostics, failures and next work

* Thermal boundary is the strongest change: disabling it raises raw MAPE
  from 27.72 to 52.17%. v5 underestimated mass loss by 65% (chickpea),
  75% (black rice), 79% (egg); v6's signed biases are +13%, -0.85%, -21%.
  Black-rice mass-loss MAPE is 1.03%. Actual heat-transfer coefficients
  and surface/mold geometry remain uncertain; cancellation is possible.
* Venting/mix-release fixes the catastrophic chickpea volume
  overprediction (v5 124% absolute error -> v6 32%), but v6 now
  underpredicts all three oven studies' volumes by 27–51% on average.
  Fresh pore-volume and gas-release traces, dissolution and steam growth,
  deformation and post-bake shrinkage measurements are needed. There is
  no reason to globally increase a pore-opening/permeability coefficient.
* Recipe-only sorghum still spreads too far (40% diameter error) and is
  too thin (58% height error). Protein-body morphology and starch class
  are not described by proximate protein percentage, and model does not
  have their measured thermal rheology. Improve spread/setting closures.
* Post-freeze numerical refinement (`tools/v06_resolution.py`):
  2 s -> 0.5 s changes oven control volumes by <0.08% and losses by
  <0.47%; 7 -> 13 cells (1 s) shifts oven losses by about 3–4%.
  Sorghum normal control has ~19% volume/height sensitivity at 2 s;
  1 s -> 0.5 s at 7 cells changes volume by <0.02%. On all four
  sorghum formulations with 0.5 s for every arm, v4 47.54, v5 25.92,
  v5-minus-bubbles 32.89, v6 32.64% MAPE: v6 still loses to v5.
  This is a diagnostic, not a replacement for the frozen 2 s scores.
  Smaller time steps/adaptive control and grid convergence are needed
  before predictions can be called reliable.
* Thermal ledger maximum absolute numerical residual for all 23
  recipe-only v6 cases is 7.1e-11 J. Discrete conservation is not
  evidence of accurate constitutive physics.
* Next prioritize independently measured thermal setting / gel and
  yield curves, retained/dissolved CO2 + vapor pressure and pore
  connectivity, measured aeration and heat/mass/mold geometry, plus
  adaptive time stepping. Freeze then test new ingredient families
  with a control-only benchmark and separate absolute/relative scores.
  Retain v5 or older arms for pancake benchmarking.

All 46 tests pass; CLI smoke tests and Ruff pass. Reproduce:
```sh
python -m bakesim benchmark-v06 --out results/v06
PYTHONPATH=. python tools/v06_resolution.py
python -m unittest discover -s tests -v
```

[Protocol](protocol-v06.md) · [Provenance](data-v06.md) ·
[Predictions](../results/v06/predictions.csv) ·
[Metrics and ledgers](../results/v06/metrics.json) ·
[Resolution diagnostics](../results/v06/resolution.json)
