# v0.4 — measured material properties and thermal transport

PR #2 baseline was reviewed and merged after lint, 24 unit tests and
byte-identical v0.2/v0.3 benchmark replay. This experimental iteration
preserves old solver paths and adds opt-in measured material properties.

## Changes

1. **Ingredient assays:** 15 named wheat cultivars with independent
   dry gluten, SDS sedimentation, SRC, Mixograph data, amylose and RVA
   properties; six measured pea milling lots plus a P20 yellow-pea
   cross-lot proxy. Measurement types remain separate; unknowns remain
   explicit. See [source ledger](data.md).
2. **Hydration and gluten:** use measured dry gluten capped by measured
   protein (washed gluten may include nonprotein residues). Scale
   hydration demand by water SRC/60 rather than interpreting SRC as
   centrifuged WHC. Map Mixograph time into a mixing time constant
   (20 s per reported minute) and SDS volume/35 mL into a relative
   network-strength factor. Both mappings are engineering priors, not
   direct constitutive measurements. Measured WAC influences flour
   hydration, and whole-flour gel concentration is handled on a flour
   rather than a protein basis. Damaged starch is recorded separately
   but not double counted in SRC; the measured damage fraction does
   not independently alter the equations yet.
3. **Temperature-dependent paste:** relative RVA peak and holding
   viscosity (normalized to 250 and 150 RVU) alter hot starch network
   strength as starch sets. Relative final RVA (280 RVU anchor) and
   amylose (28% anchor) scale the starch share of the cooled hardness
   proxy; these are protocol-specific relative proxies, not exact
   batter viscosity or measured compression force. No independent
   cooling kinetics are solved. Starch-gel and protein-denaturation
   kinetics otherwise retain v3 priors.
4. **Energy and moisture balance:** replace prescribed core temperature
   in the optional thermal branch with composition/temperature-dependent
   Choi–Okos cp and conductivity. Integrate sensible enthalpy, vapor
   loss from saturation density and a Lewis-analogy mass-transfer proxy,
   and wet boiling energy limitation. Geometry affects conductance and
   exposed area. Contact 100 W/m²/K, air 12 W/m²/K, relative humidity
   50%, no measured interface conductance; use a wet core and an
   effective conduction resistance, not spatial heat flow, crust drying,
   Maillard chemistry or food safety predictions. Gas sensible enthalpy
   and gelatinization heat are neglected in this ledger. Energy closure
   is a numerical test of this approximate model, not empirical accuracy.
   The thermal option is separate so it cannot be silently promoted.
   No thermal parameters tuned to these endpoints. In this branch
   `heating_tau_s` and `wet_peak_C` are unused; the CLI adds a warning
   when a recipe supplies either. With `oven` set, both faces exchange
   heat with air at `air_C` using `air_W_m2K`; `plate_C` and
   `contact_W_m2K` are unused, and the CLI rejects a `plate_C` that
   differs from `air_C`.

## Fresh formulations

Two new source sets contain 21 formulation means: 13 Korean cultivar
holdouts, 2 US cultivar transfer cases, and 5 pea substitution holdouts
(plus one pea control available only for training). Same recipes,
composition, training targets, folds and fixed ridge penalty for every
fitted model. Purely published retrospective outcomes, not prospective
laboratory tests. Train-only endpoint readout converts simulator proxies
to the observed response units; raw forward results separately scored.

[Protocol](protocol-v04.md) · [per-prediction CSV](../results/v04/predictions.csv)
· [metrics](../results/v04/metrics.json) · [splits](../results/v04/splits.csv)

### Normalized RMSE (lower is better)

Mean of five target-specific RMSEs scaled by test-set SD (US transfer:
by Korean training SD). Scores are **not percent accuracy**.

| Arm | Korean cultivar holdout (13) | US origin transfer (2) | Pea substitution holdout (5) |
| --- | ---: | ---: | ---: |
| Training mean | 1.083 | 1.876 | **1.241** |
| Composition ridge | 1.164 | 1.479 | 1.668 |
| v3 mechanics + ridge | 1.346 | 1.344 | 1.262 |
| Assays directly + ridge | 1.145 | **0.968** | 1.682 |
| v4 measured + ridge | **1.037** | 1.488 | 1.547 |
| v4 measured + thermal + ridge | 1.056 | 1.540 | 1.631 |

v4 measured improves Korean within-population aggregate error by **23.0%**
relative to v3 and 9.4% relative to direct assay regression. However,
it degrades the US-transfer error by 10.7% and the pea substitution
error by 22.6% vs v3. Neither variant has a universal advantage.
US transfer n=2 and pea n=5 make these estimates fragile.

| Korean endpoint | v3 RMSE | v4 measured RMSE |
| --- | ---: | ---: |
| Diameter (mm) | 6.877 | 4.717 |
| Stack height (mm) | 7.091 | 5.595 |
| Hardness (N) | 0.664 | 0.691 |
| Springiness (ratio) | 0.070 | 0.048 |
| Cohesiveness (ratio) | 0.057 | 0.042 |

### Post hoc sensitivity checks

These checks were made after the results were seen. They qualify the
scores above; they were not used to retune the model, and the frozen
results in `results/v04` are unchanged. Reproduce with
`python tools/sensitivity_v4.py`; see
[the supplemental diagnostics](../results/v04-review/sensitivity.json).

**One cultivar drives the Korean gain.** Joongmo2008 has 15.84% protein;
no other Korean cultivar exceeds 10.88%. v3's features all follow protein,
so its readout extrapolates far for this case (predicted diameter 74.3 mm,
observed 93.7 mm). The table rescores the same predictions without that
case, keeping the original normalization.

| Arm | All 13 cultivars | Without Joongmo2008 |
| --- | ---: | ---: |
| Training mean | 1.083 | 1.088 |
| Composition ridge | 1.164 | 1.008 |
| v3 mechanics + ridge | 1.346 | 0.986 |
| Assays directly + ridge | 1.145 | 0.921 |
| v4 measured + ridge | 1.037 | 1.003 |
| v4 measured + thermal + ridge | 1.056 | 1.013 |

**The margin over the mean is within noise.** A paired bootstrap over the
13 cultivars (10,000 resamples, seed 0, fixed normalization) gives 95%
intervals for v4 measured minus each comparison: training mean −0.15 to
+0.05, v3 −0.81 to +0.08, direct assay ridge −0.45 to +0.16. All include
zero. Resampling fixed leave-one-out errors ignores dependence between
folds, so treat these intervals as rough.

**Pea differences sit at the 20% extrapolation.** Without that case the
six arms fall between 1.10 and 1.14. The thesis reports no significant
difference from the control for mass, stack height or specific volume.
Its control SDs (2.77 g, 0.07 mL/g) exceed the spread across the five
scored levels (0.94 g, 0.028 mL/g), which is the normalizer used here.
In the Cho data, Korean hardness spans 1.94 N against a reported least
significant difference of 1.79 N.

**The pea assay control is not independent.** Its three extra features
are constant multiples of the substitution level, which composition ridge
already has. After standardization they only reduce effective shrinkage.
The arm is kept as specified in the protocol.

### Raw forward reality check

The original spreading/gas/stiffness machinery is still an approximate
framework. Raw Korean diameter RMSE is 63.6 mm v3, 63.6 mm v4 measured,
67.1 mm v4 thermal: unacceptable for quantitative prediction. The large
improvement above comes from the held-out **trained readout**, not from
an accurate zero-calibration bake prediction. For pea, direct four-pancake
mass RMSE improves from 12.2 g v3 to 7.5 g thermal and raw specific-volume
RMSE from 0.037 to 0.032 mL/g; raw diameter worsens from 34.6 mm to 41.4 mm.
The mass gain is a shift in level: mean bias falls from +12.1 g to +7.4 g,
while the correlation with observed mass across the five levels drops from
0.62 to 0.04. Raw Korean diameter from v4 measured correlates 0.05 with
observations.
Small study variance makes normalized raw errors especially large.
Energy ledger closure maximum absolute residual 1.25e-6 J across 21
formulations; numerical correctness alone does not validate boundary
coefficients or temperature predictions.

### Next physical bottlenecks

Measure cold batter stress vs shear rate and yield stress (rather than
infer spreading from an arbitrary viscosity normalization); measure
contact angle, initial deposition geometry, and time-resolved spread.
Separately identify griddle-to-batter heat transfer from wet-core/
surface thermocouples and gravimetric evaporation. Measure protein
denaturation and gel modulus versus concentration and water chemistry,
plus cooling and gas-pore retention. A blinded protein-powder blend
design with fixed water, isolated ingredient assays, and across-lab
transfer would be stronger than the retrospective same-protocol tests.
Do not select v4 over v3 across all products until independent validation
supports it.

## Replay

```sh
python -m bakesim materials-v4
python -m bakesim simulate-v4 examples/measured-pancake-v4.json
python -m bakesim simulate-v4 examples/measured-pancake-v4.json --thermal --trace
python -m bakesim benchmark-v04 --out results/v04
python -m unittest discover -s tests -v
```
