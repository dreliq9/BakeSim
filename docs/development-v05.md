# v0.5 spatially resolved physical modeling: benchmark report

PR #3 was independently replayed (36 tests, benchmark and sensitivity
outputs) and merged at 35230d3d36a63cffa8ae47789420a337756b8b29.
The v0.5 model/protocol/data were frozen at GitHub commit
080878aa8bbdaebff17fd3b60222005a9060af7d before scoring. No endpoint
outcome parameter adjustment after scoring. See [data](data-v05.md)
and [protocol](protocol-v05.md).

## Implementation

* Herschel–Bulkley with K scale and n offset calibrated against the older
  ten BS25 batters, prior cold yield 0.1 K and set-dependent yield, implicit
  shallow-film gravitational radius update. Measured yield stress not available.
* Three bubble populations, ideal gas with Laplace correction, seed air
  and CO2 ledgers, within-class coalescence preserving gas while reducing
  count, Stokes rise/yield arrest and loss. No cell-wall rupture, gas
  diffusion or pressure-dependent network fracture. Air incorporation
  and surface tension are prior estimates.
* Seven moving finite volumes through product thickness, implicit
  conduction, water diffusion and sensible-energy advection, exposed-face
  evaporation and local boiling, griddle flip. Mass/energy closure
  verified; no actual measured crust permeability or sidewall/radiation.
* Species-specific denaturation with multiple transition populations,
  local thermal history and concentration-gated gel contribution. Casein
  does not undergo globular-protein heat gelation in this model; acid/ionic,
  cold-set and protein-starch interactions are unmodeled. DSC peak is
  not a calibrated kinetic rate.

## Fresh source-formulation evidence

All scores are case-balanced within study and study-balanced MAPE (%);
smaller is better. Each arm has identical endpoint observations.
There are 16 cases and 62 raw comparisons per arm; 13 candidate
formulations and 50 control-relative comparisons; 99 fitted readout
comparisons. Main experimental data are in endpoints_v5.csv.

| Raw forward | Cricket pancakes (4) | Rice muffins (6) | Maize muffins (6) | Overall |
|---|---:|---:|---:|---:|
| v4 | 138.04 | 39.10 | 57.56 | 78.23 |
| v5 | 53.39 | 81.71 | 65.72 | 66.94 |
| v5 minus rheology | 140.40 | 48.21 | 68.84 | 85.81 |
| v5 minus bubbles | 51.39 | 39.17 | 56.78 | 49.11 |
| v5 minus spatial | 52.35 | 64.00 | 51.56 | 55.97 |
| v5 minus proteins | 53.52 | 81.95 | 66.56 | 67.35 |

14.4% aggregate raw error reduction, but only 6/16 case wins, and
both muffin studies deteriorate. Influence removal gives 12.4–16.0%
aggregate raw gain, so it is not due to one case; it is largely a
single-study/endpoint gain. Pancake diameter MAPE improves from 54.74%
to 4.31%; cold K from 546.35% to 222.14% (still unusably high). Moisture
9.51% to 6.54%. Muffin specific volume 42.72% to 80.85%, across all cases.
Height across all studies worsens 44.60% to 75.71%.

| Control-anchored response | Cricket | Rice | Maize | Overall |
|---|---:|---:|---:|---:|
| control only | 8.87 | 4.56 | 15.10 | 9.51 |
| v4 | 7.42 | 6.53 | 13.98 | 9.31 |
| v5 | 8.34 | 7.93 | 202.97 | 73.08 |
| v5 minus rheology | 11.36 | 4.37 | 14.51 | 10.08 |
| v5 minus bubbles | 8.58 | 5.79 | 15.07 | 9.81 |
| v5 minus spatial | 8.84 | 148.63 | 163.19 | 106.89 |
| v5 minus proteins | 8.27 | 7.93 | 205.59 | 73.93 |

Only 2/13 v5 case wins; removing any one case does not reverse
the failure. The QPM control's predicted volume is 0.802 mL/g compared
with measured 2.35; QPM+EWP predicts 3.677 vs measured 2.85.
Thus v5 predicts a 4.59x specific-volume increase rather than measured
1.21x. Removing bubble dynamics largely eliminates this discontinuity,
as does removing rheology/yield coupling. This points to overly abrupt
buoyancy arrest/trapping in the coupled yield/air model, NOT evidence
that a specific true physical rate has been identified. Both muffin
engines also badly underpredict evaporation (e.g. QPM 3.79/3.84% vs 19.21%).
No fitted readout should obscure these raw failures.

| Held-out fitted readout | Cricket | Rice | Maize | Overall |
|---|---:|---:|---:|---:|
| mean | 11.33 | 37.57 | 21.53 | 23.48 |
| recipe+assay ridge | 7.81 | 75.31 | 15.38 | 32.83 |
| v4 | 8.43 | 41.53 | 18.82 | 22.93 |
| v5 | 9.48 | 41.46 | 16.90 | 22.61 |
| v5 minus rheology | 8.47 | 42.29 | 23.44 | 24.74 |
| v5 minus bubbles | 8.29 | 42.26 | 14.78 | 21.78 |
| v5 minus spatial | 9.71 | 41.73 | 15.30 | 22.25 |
| v5 minus proteins | 9.05 | 41.73 | 20.07 | 23.62 |

The 1.4% relative v5 fitted gain over v4 flips sign when individual
cases are removed (-1.94 to +3.08%); only 3/13 case wins.
The minus-bubbles arm is promising but selected retrospectively;
it is not validated on another dataset. None of the variants meets the
predeclared reliability requirement. Pore sectional fraction is a
separate non-equivalent proxy (absolute errors 637% v4, 822% v5);
do not use as validated porosity.

## Ingredient measurement sensitivity (post-freeze, separate)

B24 Table 8 actual AP composition became accessible in a later source
lookup. Use protein 50.89%, fat 23.66%, fiber 8.64%, and moisture
9.62% by difference from all reported constituents; leave all other
inputs and coefficients unchanged. Its same-source moisture is not
directly measured. The wheat table lists ambiguous ash so retain the
prior wheat moisture. The primary run stays frozen and the alternative
is replayable via python -m tools.v05_cricket_lot_sensitivity.
Raw cricket error v4 133.81%, v5 51.35%; control-relative 7.36% vs 8.02%
(control only 8.87%). Same conclusion; better absolute predictions do
not imply better substitution effects.

## Verification, limits and next steps

42 unittest tests pass, Ruff check/format pass. Max absolute thermal
ledger residual in new benchmark 3.02e-6 J, but low residual tests
conservation, not agreement with lab temperatures or evaporation.
The stable numerical synthetic grid/time refinement test is not a
comprehensive convergence study.

Retain all four modules as experimental options; do not promote v5 to
the default or claim improved predictive formulation transfer.
Prioritize measured batter density/air volume, heating-stage bubble
size distributions, temperature-dependent yield and gel modulus;
add a smooth bubble-network rupture/permeability mechanism and
independently estimated oven radiation/contact/moisture flux before
another fresh-study test. Treat absolute spread success as encouraging,
not proof of extrapolative viscosity accuracy. Real formulations often
lack lot assays, exact cooking temperatures and boundary coefficients;
no validation for food safety, nutritional or sensory predictions.

Replay:
```sh
python -m bakesim benchmark-v05 --out results/v05
python -m tools.v05_cricket_lot_sensitivity
python -m unittest discover -s tests -v
```
