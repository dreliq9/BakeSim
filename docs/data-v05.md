# v0.5 data provenance

The published study means below are numerical measurements, not simulated
labels. The experimental recipes were not used in v0.1–v0.4. This is a
retrospective holdout: the developer inspected source tables while assembling
the dataset, so it is not a genuinely blinded prospective experiment.

* B24: Bruttomesso et al., LWT 199 (2024), 116073,
  https://doi.org/10.1016/j.lwt.2024.116073. Table 1 recipes (exact grams,
  not rounded nominal percentages), Table 2 neat wheat and cricket WAC,
  Table 3 K and n (reported mPa s, divided by 1000; power-law K convention
  Pa s^n), Table 4 hardness/cohesiveness, Table 5 sectional pore area fraction,
  Table 6 diameter, height (cm converted to mm) and water content. 40 mL,
  6 min (3 per face), separately whisked egg whites (2+7 min). Plate
  temperature not specified: 190 C assumed. The measured wheat composition
  from Table 8 is used where available. The cricket composition is an
  alternate-lot proxy from https://doi.org/10.3390/foods11142142 (reported
  dry-basis protein/fat adjusted for moisture; fiber 10% prior).
  Liquid egg white is a generic composition prior. Density not tabulated in
  accessible text; omitted. Sectional pore area is not whole-product porosity;
  reported separately as a proxy, not part of primary score.
* M14: Matos, Sanz & Rosell, Food Hydrocolloids 35 (2014), 150–158,
  https://doi.org/10.1016/j.foodhyd.2013.05.007, author manuscript
  https://files01.core.ac.uk/download/36164957.pdf. Methods pp. 4–6:
  actual ingredient protein and moisture; other fractions estimated.
  17.3 g protein powder added to 100 g rice flour (the control adds none),
  65 g pour, 60 mm cups, 20 min at 180 C. Table 1 SG and G'/G'' at 25 C,
  1 Hz, after 60 min rest; Table 2 height, weight loss g divided by 65 g,
  specific volume; Table 4 texture. Do not identify oscillatory modulus
  from steady-shear viscosity. Height is maximum muffin height, not flat
  slab height; a geometry proxy with model-form error.
* Q19: Bala et al., Journal of Food Science and Technology (2019),
  https://doi.org/10.1007/s13197-018-3529-8, https://pmc.ncbi.nlm.nih.gov/articles/PMC6400775/.
  Table 1 exact grams (8.12 g protein added to 50 g flour; 80–81% purity,
  midpoint used); Methods gives QPM proximate analysis; Table 2 neat QPM
  WAC 1.184 g/g (RVA pasting onset NOT a DSC peak, omitted from peak_C).
  Table 4 endpoints. 30 g pour, 50 mm cups, 190 C, 15–20 min (1050 s
  midpoint) and at least 240 s mixing. Wheat-EWP reference uses ordinary
  wheat proxy and is a two-factor change, not another independent egg
  protein replicate. Margarine assumed 80% fat, xanthan composition prior
  with no rheometer data. Both muffin experiments use acid/bicarbonate
  expressed as equivalent leavener mass and stoichiometric acid-limited
  CO2 yield; release timing is not measured. Cooling, paper cup, mold,
  evaporative crust resistance, oven radiation and muffin dome geometry
  are unmodeled.

## Constitutive source anchors

* Choi & Okos (1986), ASHRAE food thermal property correlations (as v0.4).
  Refined grid uses their cp at 65 C and harmonic/parallel k mixture
  bounds, clipped correlation input to 0–150 C. Liquid water diffusivity
  3e-9 m²/s is a scenario prior, not a measured batter value.
* Ingredient Functionality of Soy, Chickpea, and Pea Protein before and after
  Dry Heat Pretreatment and Low Moisture Extrusion,
  https://doi.org/10.3390/foods13142168, Table 3: pea concentrate DSC peak
  85.9–87.8 C; soy isolate had no observable peak in tested pre-denatured
  lot. This does not establish universal kinetics; pea midpoint 86 C used.
* Plant Proteins for Future Foods: A Roadmap,
  https://pmc.ncbi.nlm.nih.gov/articles/PMC8391319/: soy glycinin around
  90 C; egg protein transitions span 63–93 C. Species mixture midpoints
  representative, not lot-specific. Whey 76 C and earlier soy fraction
  73 C are approximate literature-range priors; casein is not modeled
  as heat-denaturing globular protein. Cricket transition is unknown.
  All reaction times, efficiencies, population fractions, MGC-to-batter
  transfer and foam/coalescence coefficients are engineering priors.
* Old BS25 pulse recipes and endpoints (see data.md): geometric mean
  K_obs/K_v4 across the ten older batters = 0.49840513591594626, mean
  n_obs-n_v4 = 0.0051338991514546465. No new outcome enters these two
  calibrations. Yield stress and spreading mobility remain assumptions.
