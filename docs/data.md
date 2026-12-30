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
