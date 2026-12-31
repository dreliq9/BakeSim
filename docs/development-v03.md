# v0.3 formulation mechanics: evidence and limitations

Four new studies contribute **53 formulations** (49 non-control formulations
and four controls) excluded from earlier BakeSim development. These are
published means, not 53 newly cooked samples. All splits, feature selections,
and model priors were fixed before scoring, with knowledge of the source
papers and their qualitative conclusions. This is retrospective held-out
validation, not a prospective blind trial. The code retains the original v1
and v2 pipelines and does not route default simulations to v3.

## Capabilities

1. A lot-qualified material library with WHC, DSC peak, MGC, foam capacity
   and stability, and particle sizes when measured. Missing values are
   explicit priors; the ingredients retain provenance.
2. Water uptake and shear/temperature rheology. A saturating hydration
   reservoir maps assay-based uptake to an effective solids fraction.
   A power law (K, n) returns apparent viscosity, and a single-mode Maxwell
   element gives positive G′ and G″ proxies versus angular frequency.
   Reactive gel fractions and temperature affect the viscosity.
3. Gluten network. Gluten-capable wheat/spelt/gluten supplies an effective
   network mass, scaled by hydration, mixing duration, and other-protein
   dilution/interference. Starch and protein heat-setting are distinct;
   other plant proteins do not get counted as gluten.
4. Leavening. Finite baking-powder CO2 potential (assumed 0.12 g/g), cumulative
   thermal release, seed air, retained and escaped gas, volume using ideal
   gas scaling, and gravity-driven spread arrested by setting. Balances
   track generated vs retained+escaped CO2 and water loss. Seed air mass
   is neglected. Evaporation is a heuristic flux, not a coupled heat
   equation; pore pressure, bubble size, vapor generation and collapse
   are not resolved. Geometry is a lumped approximation.
5. A source-specific endpoint readout and benchmark harness. Training-only
   standardized ridge predictions use fixed physics descriptors. These
   readouts do not change the physical solver coefficients. No measured
   test viscosity, cooked dimensions, water demand, or other target fed
   into any fold. Same-split statistical and physics controls, all failures
   and ablations recorded.

The API `mechanics.simulate` is a forward simulation conditional on a
prescribed wet-product temperature ramp and declared process. `rheology_curve`
samples this transient state at given temperatures, shear rates and oscillation
frequency. Absolute modulus, apparent viscosity, hardness and gas volume values
are **engineering proxies**, not validated material constitutive predictions.
`benchmark-v03` is the calibrated endpoint research harness. It cannot be
used as evidence that raw `simulate-v3` predicts a recipe's texture exactly.

## Grouped benchmark results

Metric = arithmetic mean across the study's targets of RMSE relative to
the training-mean predictor for that target (1.00 = mean baseline; lower
is better). Different instruments are scored separately, never pooled as
common units. Endpoint count is not an independent sample count.

| Study and split | Held-out cases | Recipe ridge | Assay ridge | v2-style | v3 full |
|---|---:|---:|---:|---:|---:|
| Protein pancakes, entire species | 9 | .901 | .906 | .997 | .938 |
| Protein pancakes, all isolates | 3 | 1.610 | 2.197 | 5.036 | 1.938 |
| Grain pancakes, entire flour | 16 | .813 | 1.032 | .904 | 1.366 |
| Protein cakes, entire protein | 12 | 1.014 | .989 | .948 | 1.018 |
| Protein cakes, 30% withheld | 4 | 1.031 | .633 | .886 | .585 |
| Whey/soy dough, entire level | 12 | .949 | .419 | .757 | .485 |
| Whey/soy dough, entire protein | 12 | 1.121 | .999 | 1.234 | 1.005 |

v2-style is a new endpoint readout using generic binding/setting assumptions
with no gluten dynamics, measured functional assays, shear-thinning or gas.
It is **not** a historical v2 texture prediction (v2 had none). The new model
improves interpolation for known protein families by 34% (cakes) and 36%
(dough) over this control, but direct assay ridge beats it in dough.
For entirely unfamiliar flour families, v3 is 51% worse than v2-style and
68% worse than recipe ridge. No blanket improvement claim.

### Example errors (RMSE)

| Endpoint and split | Recipe ridge | Assay ridge | v2-style | v3 full |
|---|---:|---:|---:|---:|
| Protein pancakes, diameter cm, species | .206 | .146 | .182 | .116 |
| Protein pancakes, loss pp, species | 3.352 | 3.306 | 4.066 | 3.155 |
| Protein pancakes, volume mL, species | 7.05 | 8.23 | 7.33 | 8.76 |
| Grain pancakes, height mm, family | 2.60 | 3.35 | 2.92 | 5.58 |
| Grain pancakes, hardness N, family | 6.03 | 5.92 | 5.78 | 5.43 |
| Cake, RVA viscosity Pa·s, 30% | 1.166 | .634 | 1.216 | .394 |
| Cake, hardness N, 30% | 10.87 | 3.44 | 6.83 | 3.23 |
| Cake, specific volume mL/g, 30% | .180 | .076 | .176 | .067 |
| Dough, Mixolab water absorption pp, level | 16.91 | 6.24 | 13.05 | 7.13 |
| Dough, minimum torque N·m, level | .191 | .070 | .150 | .091 |

### Ablations (normalized RMSE)

| Split | Full | No functional assays | No gluten | No variable rheology | No gas |
|---|---:|---:|---:|---:|---:|
| Protein pancakes, species | .938 | .853 | .911 | .914 | .945 |
| Grain pancakes, family | 1.366 | 1.163 | 1.296 | 1.104 | 1.035 |
| Cake, 30% | .585 | .735 | .585 | .622 | .619 |
| Dough, level | .485 | .476 | .497 | .453 | .485 |
| Dough, family | 1.005 | .983 | 1.071 | .907 | 1.005 |

Functional assays help cake interpolation but not every family holdout.
Gluten model helps dough held-out protein predictions relative to its removal,
but the effect is modest and the benchmark measures torque/stability rather
than absolute G′ and G″. Adding ambitious mechanics without measurements
does not ensure more accurate extrapolation. Gas improves cake interpolation
somewhat, but degrades the grain-family geometry predictions. The dough
proxy has no gas and the gluten-free cake has no gluten, as expected.

### Actual v2 zero-shot transfer (common mass loss endpoint)

Use frozen 2021 v2 coefficient transfer from recipe features, then predict
all ten new BS25 formulations without fitting their outcomes. V3 runs its
prescribed temperature history, same assumed 44 g, 100 mm footprint.
The original one-sided v2 and v3 thermal/evaporation assumptions do not
represent the flipped slab protocol exactly. Results:

| Raw model | Loss RMSE (pp) | Loss MAE (pp) |
|---|---:|---:|
| v2 | 8.36 | 7.54 |
| v3 | 13.53 | 12.52 |

V3 underestimates evaporation dramatically (5.43–5.58% for all ten, observed
6.21–23.87%). This is an important negative result: the calibrated
endpoint readout should never be mistaken for the uncalibrated solver.
The fixed-temperature vapor flux cannot replace the earlier heat/moisture
model. Keep v3 experimental; do not promote it to the default. Next
prioritize measuring true pour mass, local temperature, evaporative flux,
spread, foam growth, and thermal/mechanical response for each ingredient
lot and connecting the validated v2 energy solver to measured geometry
rather than fitting additional arbitrary coefficients.

[Protocol](protocol-v03.md) · [Sources](data.md) ·
[Metrics](../results/v03/metrics.json) ·
[Predictions](../results/v03/predictions.csv) ·
[Fold manifest](../results/v03/splits.csv) ·
[Zero-shot predictions](../results/v03/zero_shot_loss.csv)
