# v0.7: multiphase thermomechanics

Experimental opt-in solver. Source, ingredient assay tables, fresh recipes,
labels, and validation protocol frozen before scoring in GitHub commit
`17ca315f4f3ff145470749562099eb6317f7be43` (tree
`3ea480000bb2934f368ec93215af129016ec3709`). Source endpoints were
visible during extraction; retrospective evaluation is not a prospective
blind trial.

## Four changes

1. **Multiphase partition and gas escape.** Physical dissolved CO2 and
   three bubble populations (air, CO2, steam); temperature-dependent
   Henry and saturation pressures, finite exchange, capillary and
   elastic-pressure closure, open-pore tracking and separate exhaust
   ledgers. Steam vaporization transfers sensible/latent enthalpy rather
   than creating mass or heat. No pH-dependent carbonate speciation,
   spatially resolved gas transport, steam superheat or mechanical-work
   ledger. Pressure and finite transfer are uncalibrated scenario priors.
2. **Temperature-dependent gelation.** Ingredient-specific DSC
   onset, peak and conclusion, hydration-dependent progress, and
   gelatinization enthalpy sink; protein gel onset and relative terminal
   stiffness anchors for pea/whey/egg. Assay-condition transfer and sugar
   shift remain approximate; this does not solve the hot viscoelastic
   constitutive law.
3. **Ingredient microstructure.** Granule D50 and swelling alter starch
   hydration time and effective swelling; damaged starch input supported.
   Same-lot blend DSC, RVA and apparent amylose added to seven legume
   mixes. Flour particle size is not substituted for starch granule
   size; many formulations lack lot-specific granule or composition data.
4. **Adaptive integration.** Compare one full versus two half steps for
   temperatures, phase, water, setting, volume and spread; accept the
   two-half-step state, land on flip/end events and flag excess local
   error at the floor. This is not a proof of global error or spatial
   resolution. No-adaptive ablation uses one 4 s step; the adaptive
   arm also has finer effective steps, so its effect includes that cost.

See [data provenance](data-v07.md) and [frozen protocol](protocol-v07.md).
The models share the same catalog input; granule and full DSC fields are
used only when the relevant new module supports them. The old solver
remains unchanged.

## Numerical checks

All 50 unit tests pass, including phase exchange, event timing,
independent CO2, air, water and energy ledgers, starch assays and module
switches. Ruff check passes. Timestep refinement on the two predeclared
controls yields at most 0.15% change in scored endpoints (legume volume
+0.076%, loss +0.081%, moisture −0.013%; pancake height −0.088%, diameter
−0.142%). Unscored pancake mass loss changes 1.81%; refined pancake
has one step exceeding the local tolerance at the floor. These are two
examples only, not a grid or global convergence test. The resolution
script tightens the exposed relative tolerance, not the fixed absolute
0.5°C temperature error gate (clarification to the freeze protocol).

Replay:

```sh
python -m bakesim materials-v7
python -m bakesim simulate-v7 examples/multiphase-batter-v7.json --trace
python -m bakesim simulate-v7 examples/multiphase-batter-v7.json --disable multiphase
python -m bakesim benchmark-v07 --out results/v07 --workers 5
python -m tools.v07_resolution
python -m unittest discover -s tests -v
```

## Fresh formulation benchmark

20 formulations, 47 primary cooked endpoints, 15 non-control formulations
with 36 primary endpoints. Study-balanced mean absolute percentage error
(MAPE, smaller is better). The earlier solver scores below were rerun on
this fresh dataset, not copied from previous studies.

### Absolute endpoint prediction

| Arm | Bran (5) | Thistle (6) | Legume (7) | Millet (2) | Overall |
|---|---:|---:|---:|---:|---:|
| v4 | 63.34 | 59.37 | 47.36 | 54.67 | 56.19 |
| v5 | 44.74 | 46.41 | 31.93 | 12.36 | 33.86 |
| v5 minus bubbles | 64.35 | 62.15 | 47.40 | 15.13 | 47.26 |
| v6 | 33.64 | 35.06 | 36.84 | 18.56 | 31.02 |
| v7 | 29.10 | 30.76 | 36.21 | 14.55 | 27.65 |
| v7 minus multiphase | 34.35 | 36.24 | 39.79 | 20.81 | 32.80 |
| v7 minus gelation | 28.97 | 30.22 | 33.73 | 16.33 | 27.31 |
| v7 minus microstructure | 29.10 | 31.02 | 36.21 | 14.55 | 27.72 |
| v7 minus adaptive | 29.25 | 30.65 | 36.78 | 13.99 | 27.67 |

v7 lowers raw error 10.9% versus v6 and wins 18/20 paired cases. All
four group means improve versus v6. Remove-one-case gain remains
8.9–13.1%; not a confidence interval. Versus v5, gain is 18.3%
(12/20 wins); v5 remains better on legume and millet groups. Relative
to v4 the gain is 50.8%, and relative to v5-minus-bubbles 41.5%.

### Transfer of formulation changes

Anchor the prediction to the measured control: measured control multiplied
by the simulated candidate/control ratio. No-change predicts the measured
control for every candidate. This tests sensitivity to substitution itself.

| Arm | Bran (4) | Thistle (4) | Legume (6) | Millet (1) | Overall |
|---|---:|---:|---:|---:|---:|
| No change | 17.57 | 6.71 | 14.15 | 1.55 | 9.99 |
| v4 | 16.63 | 7.00 | 15.07 | 1.61 | 10.08 |
| v5 | 15.90 | 7.61 | 15.48 | 19.38 | 14.59 |
| v5 minus bubbles | 16.91 | 7.05 | 13.77 | 19.58 | 14.33 |
| v6 | 19.18 | 7.56 | 14.10 | 19.40 | 15.06 |
| v7 | 20.37 | 7.72 | 14.80 | 21.20 | 16.03 |
| v7 minus multiphase | 18.68 | 7.03 | 15.58 | 22.42 | 15.93 |
| v7 minus gelation | 20.33 | 8.10 | 14.30 | 19.08 | 15.45 |
| v7 minus microstructure | 20.37 | 7.65 | 14.80 | 21.20 | 16.01 |
| v7 minus adaptive | 20.36 | 7.72 | 16.03 | 20.24 | 16.09 |

Relative error **increases 6.4%** versus v6 and **60.3%** versus
no-change. v7 wins just 3/15 against either; relative deterioration
persists against v6 even when dropping any one case (4.9–7.3% worse).
The single millet candidate has high group leverage, but removing it
still leaves a deterioration against no-change and v6. The protocol's
criterion for reliable transfer is not met.

### Independent pre-cook batter measurements

Same 11 raw and 8 candidate formulations (22 and 16 primary endpoint
means). Bran density; thistle cold viscosity power law and elastic
modulus at 1 rad/s.

| Arm | Raw | Control-relative |
|---|---:|---:|
| v6 | 34.35 | 13.37 |
| v6 + assays | 34.05 | 13.30 |
| v7 | 29.93 | 14.05 |
| v7 + assays | 29.49 | 14.00 |
| No change | — | 12.14 |

Cold assays help slightly on average, but do not establish a benefit in
substitution transfer. No measured hot rheology curves were supplied for
these cases.

## What earned its complexity?

* **Multiphase**: clearest absolute benefit; disabling it increases raw
  MAPE by 5.14 points, across all four groups. It does not improve
  relative transfer overall (0.10 points worse with it).
* **Gelation**: current closure regresses both pooled metrics versus
  its ablation, although it helps millet absolute endpoint prediction.
  Removing it lowers legume volume MAPE from 47.60 to 39.80%.
* **Microstructure**: tiny absolute effect (0.07 points overall);
  same-lot blend DSC is part of thermal gelation, whereas this ablation
  targets granule swelling, uptake kinetics and damage correction.
  This is not a test of the value of all microstructure measurements.
* **Adaptive stepping**: similar overall MAPE, but separately supports
  numerical robustness. All 18 muffin cases accept 4 s outer steps;
  both pancakes reject some. FOS60 has one minimum-step warning.
  Accuracy of fixed 4 s is not automatically comparable to step doubling.

Maximum absolute full-v7 ledger residuals: 6.73e-11 J thermal,
2.13e-17 mol CO2, 5.15e-19 mol air, 1.09e-13 g water.
These are numerical accounting checks, not experimental accuracy.

## Recommended next experiment

The primary remaining gap is predicting *changes* from substitutions,
not merely moving absolute estimates toward typical volume. Prioritize
independent high-temperature batter measurements and validation of
coupled water binding/drying, gel network dynamics, pH/leavening and
air incorporation. Legume mass-loss MAPE remains 52.07%; legume
volume MAPE 47.60%. Millet control height/diameter are within 5%,
while FOS60 errors are 28.57% and 21.53% respectively despite the
measured endpoint changes being small. No FOS-specific rheology is
known; two formulation changes co-occur. Do not fit these labels or
choose an ablation as a replacement based on this same holdout. Obtain
fresh independent measurements before proposing another closure.

Full [predictions](../results/v07/predictions.csv),
[metrics and conservation ledgers](../results/v07/metrics.json), and
[resolution diagnostic](../results/v07/resolution.json) are committed.
