# Data provenance

## Pancake experiments

S. Lorente-Bailo et al., *Modeling domestic pancake cooking incorporating the rheological properties of the batter. Application to seven batter recipes*, Journal of Food Engineering (2021), [DOI](https://doi.org/10.1016/j.jfoodeng.2020.110261), [author manuscript](https://zaguan.unizar.es/record/106619/files/texto_completo.pdf). No paper or original figures are bundled.

* LB1 in ingredients.csv denotes Table 1 means in g/100 g. Whole spelt, whole rice and whole oats use short names. The authors measured flour composition and obtained egg and milk values from suppliers. Salt is grouped with ash. The milk row sums to 100.75. We keep the printed numbers and normalize each row in memory. Using the formula in §2.1 gives 65.74% water for wheat after normalization, compared with 68.12% in Table 6. We use the reproducible recipe mixture throughout. Table 6 and the paper's Table 7 inverse estimates are excluded from fitting.
* Table 4 supplies rheology.csv. Only the viscosity at 25 °C from the temperature ramp at 200 per second is used in the optional measurement arm. It is a property of a particular batter with a particular history. Never assign it to dry flour.
* §2.1 and §2.3 supply the common recipe and cooking conditions. The reported 110 g, nominal 3 mm and 180 mm pan do not exactly reconcile with the reported densities. The simulator uses the mass for capacity, the pan footprint for exchange area and the nominal thickness for the conduction length. No extra geometry was inferred from outcomes.
* Figures 6 and 7 show separate experimental mean curves for each flour over five replicates. The extractor samples the red centerlines at 30 s intervals. Pixel mappings are recorded in tools/extract.py. Approximate resolutions are 0.117 °C and 0.040 pp per vertical pixel. Stroke width, interpolation and horizontal offsets add uncertainty. Decimals aid replay and should not be interpreted as instrument precision. For four endpoints the exact means printed in the text take precedence. Negative early apparent losses are retained as plotted. No simulated curve or standard deviation band is a target.
* Extraction needs the exact PDF named above. SHA-256 is checked before the page-specific code runs. With the file saved locally as study.pdf, run

```sh
python -m pip install -e '.[extract,plots]'
python tools/extract.py study.pdf > reconstructed.csv
diff -u bakesim/observations.csv reconstructed.csv
python tools/plot.py
```

## Additional ingredient records

* USDA48052 is USDA SR28 [NDB 48052, Vital wheat gluten](https://www.ars.usda.gov/ARSUserFiles/80400535/Data/SR/SR28/reports/sr28fg20.pdf#page=420). The 0.60 g dietary fiber is subtracted from 13.79 g total carbohydrate to avoid counting it twice.
* TP18.4 and TP18.5 refer to the [Tetra Pak Dairy Processing Handbook](https://dairyprocessinghandbook.tetrapak.com/chapter/whey-processing), tables 18.4 and 18.5, typical powder compositions. Combine casein and whey plus non-protein nitrogen as a crude protein proxy. For WPC80 use the reported 81% crude protein, not the 75% true protein. Combine ash and acid in the residual ash column. We normalize rounding discrepancies including WPI90 (99%) and MPC85 (99.5%). Grade names are not wet-basis guarantees. Replace with lot analyses when available.
* Pure denotes idealized water, salt, sugar or oil. The model treats all nonfiber carbohydrates as a single heat-capacity class. It does not infer starch content from sugars.
* Room-temperature heat capacities use rounded constants informed by Choi and Okos (1986), reproduced in [ASHRAE, Thermal Properties of Foods, chapter 19](https://handbook.ashrae.org/Handbooks/R18/SI/r18_ch19/r18_ch19_si.aspx). Constant heat capacity and the effective transport model are approximations.

These tables contain factual values with transformations documented here. Cite the original sources when using their data. MIT covers the project software and grants no additional rights to upstream publications.

## v0.2 additional research datasets

* `starch_protein.csv`: experimental means from Tables 1 and 4 of [Effect of Food Proteins on Wheat Starch Pasting and Thermal Properties](https://doi.org/10.3390/foods14223865) (Foods, 2025). Matched controls S90/S80/S70 and blends with gluten, soy protein, whey protein or ovalbumin. Percent is protein ingredient's share of dry starch–protein blend. Peak viscosity (cP), gelatinization enthalpy (J/g starch) and onset (°C) are kept separately with the matching controls. These are aqueous RVA and DSC tests, not pancake assays. The table uses study means only, not replicate observations. The reported precision and variability differ by measurement.
* `transfer2017.csv`: vector digitization of Figs. 4 and 5 in Sanz-Serrano et al., [Modeling of pancake frying with non-uniform heating source applied to domestic cookers](https://doi.org/10.1016/j.jfoodeng.2016.09.027), [author manuscript](https://webdiis.unizar.es/~csagues/publicaciones/sideral/sideral_articulo-96679.pdf). The 66-segment paths in PDF pages 14–15 (one-indexed) are mapped by color, line style and axis endpoints; 30 s sampling intervals. From the normalized mass graph, loss = 100 × (1 − normalized mass). The disk temperature is retained for diagnostics, not treated as batter temperature or passed to the solver. No model-fit plots are used. Exact PDF checksum, mapping and extraction appear in `tools/extract2017.py`. Geometry and recipe conditions are from §3.1. The mass measured in the experiment is not reported.
* Temperature-class assumptions are informed qualitatively by [Donovan, 1977](https://doi.org/10.1002/jsfa.2740280616) (thermal transitions in cake batter); they are deliberately broad fixed model choices rather than transferred measurements. See [development results](development-v02.md) for all assumptions, including the unmeasured hydration factors.

Reconstruct the 2017 targets using the original PDF (not redistributed):

```sh
python tools/extract2017.py study2017.pdf > reconstructed2017.csv
diff -u bakesim/transfer2017.csv reconstructed2017.csv
```

## v0.3 datasets and functional material records

The new tables separate formulation inputs from recorded outcomes. Study-specific
ingredient identifiers avoid treating assays of a particular powder as universal
constants. Full articles/supplements are not redistributed.

* **BS25** — Bianchi and Simonato, [Pulses Protein Concentrates and Isolates as
  Stand-Alone Plant-Based Egg Replacers](https://doi.org/10.1007/s11947-025-03810-z)
  (2025). Table 1: proximate means (protein, fat, starch, fiber). Table 3:
  WHC g water/g sample after 30 min agitation, 1500g centrifugation at 25°C.
  Table 4: minimum gelation concentration (percent w/v, 90°C/30 min then
  cooled overnight). Table 5: foam capacity (volume increase %) and foam
  stability (remaining foam volume ratio % after 30 min). These measured
  input assays are independent of the cooked pancake outputs. `pulse_recipes_v3.csv`
  transcribes the recipe amounts in supplementary Table S1, except LC,
  which is omitted from S1: use Eq. 8, 3.9 × 46.1/55.2 = 3.2571 g,
  preserve other EP controls and normalize recipe proportions in the solver.
  Source [supplement](https://static-content.springer.com/esm/art%3A10.1007%2Fs11947-025-03810-z/MediaObjects/11947_2025_3810_MOESM1_ESM.docx).
  Table 6 gives K (numerical values in milli-units, divide by 1000;
  units printed in the article are inconsistent with power-law
  dimensions, interpret as Pa·s^n), n; Tables 7–8 supply height (cm → mm),
  diameter, volume, moisture, baking loss, hardness. Ten formulations.
  No use of article correlation tables in the fit.
* **N25** — Nalbandian et al., [Value-added pancakes](https://doi.org/10.1002/cche.10858)
  (2025). Table 1 nonwater solids labeled dry basis; use reported water and
  convert dry solids to wet basis. Table 2 WHC (1:1 mixture, 1000g centrifuge)
  and DSC peak temperature (20% w/v, heating 5°C/min). Table 3 outcomes
  are batter flow distance (cm, not Pa·s), baked diameter, height and
  hardness. 17 ordinary-flour formulations. Omit PMG25 (partially
  pregelatinized, no separately characterized ingredients). Common AACC
  formulation and processing estimated from the [2019 AACC 10-80.01
  implementation](https://pmc.ncbi.nlm.nih.gov/articles/PMC6423256/),
  which uses 175 g flour, 22.5 g sugars, 7.46 g combined leavening
  salts, 2.6 g salt, 11 g oil, 242 mL water per 210 g dry mixture,
  44 mL pour and 90 s/side bake. This is a protocol approximation, not
  a report that N25 weighed those exact ingredients.
* **S18** — Sahagún et al., [Influence of protein source on the characteristics
  of gluten-free layer cakes](https://doi.org/10.1016/j.lwt.2018.04.014),
  [author manuscript](https://uvadoc.uva.es/handle/10324/29450) (2018).
  Materials/methods supply powder protein and particle size, recipe and
  mold, 185 g pour, 190°C oven, 25 min. Flour/protein blend adjusted to
  13% moisture. Tables 1–2 supply density, viscosity (multiply mPa·s by
  .001), specific volume, loss, hardness and springiness. 13 formulations.
  The RVA uses 160 rpm/30°C; do not infer a shear rate from rpm.
* **T17** — Tang, [Comparative Study of Partial Replacement of Wheat Flour
  with Whey and Soy Protein](https://doi.org/10.1155/2017/2618020)
  (2017). Methods specify wheat dry-basis protein/fat and powder
  moisture/protein. Table 1 gives Mixolab water absorption, development
  and stability minutes, minimum torque (not G′); Table 2 gives cookie
  spread and three-point breaking force (grams-force as printed).
  Thirteen formulations. Cookies and Mixolab samples use different
  protocols. Cookie endpoint readout from a fixed-hydration dough
  proxy is empirical, not a full cookie baking simulation. No measured
  test water demand or dough torque is supplied to descriptors.
* **A21** — [Effects of Aronia polyphenols on the physico-chemical properties
  of whey, soy, and pea protein isolate dispersions](https://doi.org/10.1186/s43014-021-00074-w)
  (2021), unmodified control powders: WPI 0 g/g detectable pellet WHC
  (solubilized completely; not zero hydration), soy isolate about 1.4 g/g,
  pea isolate about 2.9 g/g. Used as explicitly cross-lot proxies for
  chemically similar ingredients when no matching assay is available.
  WPI is a poor substitute for WPC lot characterization.

Raw known measurements in `materials_v3.csv` are separate from the
missing-field priors in `mechanics.py`; `materials-v3` reports both
converted composition and the unresolved assay fields. For imperfect
compositions, residual solids remain in an unspecified category; if
reported fractions sum slightly above 100% they are normalized. The pulse
study does not supply a moisture row in Table 1; assume the smaller of 5%
and available residual. Unknown fat/fiber/starch are marked as priors;
no unmeasured values are passed off as research. Temperature history,
gas yield and mixing/gel kinetics are engineering assumptions, not assays.
