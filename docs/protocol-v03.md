# v0.3 protocol (fixed before model scoring)

All evaluation is retrospective on published experimental means. Sources and
qualitative conclusions were inspected when selecting the studies. This is
not a blinded prospective trial. Do not tune coefficients or select features
from held-out errors; preserve all arms and per-case predictions.

Fresh data, not used in v0.1/v0.2:
* Bianchi & Simonato (2025): 9 protein substitutions for egg powder in
  pancakes + 1 control. Hold out each whole plant species (concentrates and
  isolates together); control always available. Additional all-isolates stress
  split. Ingredient assays Tables 1,3,4,5 and recipe Supplement S1 are inputs;
  Tables 6–8 are outputs. K,n, height, diameter, volume, moisture, loss, hardness
  are scored. The omitted lentil supplement formula is reconstructed by
  protein-equivalent substitution and proportional normalization.
* Nalbandian et al. (2025): 16 ordinary flour substitutions + 1 control.
  Hold out whole flour families (4 groups); exclude pregelatinized millet
  because its separate ingredient measurements are not given. Table 1/2
  ingredient assays inputs; Table 3 spread-distance (not Pa.s), height,
  diameter, hardness outputs. Approximate common recipe and preparation from
  published implementation of AACC 10-80.01 (PMC6423256).
* Sahagún et al. (2018): 12 rice-flour substitutions (whey, rice, pea, egg
  white) + 1 control. Hold out entire protein families; also hide all 30%
  substitutions as interpolation test. Ingredients / recipe from methods;
  Table 1/2 density, RVA viscosity, specific volume, weight loss, hardness
  and springiness targets. Independent WHC proxy from 10.1186/s43014-021-00074-w
  for whey and pea, not these lots. No target batter density used as input.
* Tang et al. (2017): 12 whey/soy flour replacements + 1 control. Hold out a
  complete replacement percentage at a time (both proteins); additionally
  each entire protein type. Mixolab water absorption, development/stability,
  minimum torque and cookie spread and hardness. Missing torque values during
  heated high-soy runs are not imputed. No measured water absorption used as
  feature; reference water for mechanical proxy is fixed 54 g/100 g dry blend.
  Dough assay and cookie product are distinct; no claim that their absolute
  stiffness/dimensions are equivalent.

Methods: training mean, composition-only ridge, ingredient-assay ridge (same
assays available to model), generic v2-style physics descriptors (fixed
generic binding and setting, no gluten/gas dynamics), v3 full mechanistic
descriptors with measured ingredient traits, and v3 ablations leaving out
assays, network, shear/temperature rheology, or leavening/foam.
Fit only the endpoint readout from training rows, using the fixed existing
standardized ridge with penalty n. Each method uses same fold and target
values. Physical forward model parameters fixed independently of scores;
unknown assay values are declared priors, not estimates learned from outcomes.
Separate instrument protocols per study; no pooled targets across studies.
For each method report RMSE, MAE per target and mean normalized RMSE relative
to training mean method (equal weight per endpoint). Raw forward predictions
are engineering proxies, not absolutely calibrated. v0.2 has no volume or
texture endpoint; comparison is to its general descriptor assumptions
with the same readout, not claimed as a historical texture score.
Retain v0.1/v0.2 regression/replay unchanged.

## Supplementary zero-shot loss test (before scoring)

The original v2 solver did not contain lot-specific pulse ingredients; expose
its existing equations on a precomputed profile and transfer its unchanged
2021 fit using recipe composition only. On the nine pulse-pancake substitutes
and egg control compare raw v2 and raw v3 mass-loss estimates without any
2025 outcome fitting. Assume 44 g pour (40 mL × 1.1 g/mL), 100 mm footprint,
5.09 mm initial thickness from volume/area, 200°C plate, 300 s, area-scaled
power. v2's one-sided boundary is an approximation to the flipped experiment;
v3 uses the prescribed wet temperature ramp and the same fixed area/mass.
Mass and area are assumed, not derived from observed finished dimensions.
This tests uncalibrated transfer on the one common endpoint, not the ability
of the new model to predict the measured temperature trace (no trace given).
