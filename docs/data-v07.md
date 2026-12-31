# v0.7 data provenance

Frozen retrospective holdout: four study groups not used in v0.2–v0.6
benchmark development. All extracted finished-product means are in
`bakesim/endpoints_v7.csv`; recipe and pre-bake measurements are separately
encoded in `bakesim/formulations_v7.py`. No cooked endpoints entered the
constitutive parameters. These are published studies, not a prospective blind
experiment; outcomes were visible during extraction.

| Group | Source and table | Independent input / assumptions |
|---|---|---|
| Bran concentrate muffins (5) | [CM25](https://doi.org/10.12982/CMJS.2025.089), Tables 1 and 3 | Published formulation, 50 g portions, 180°C/25 min; measured dry protein and water holding capacity; 3.6% moisture midpoint and remaining proximate composition priors. 55 mm cup assumed. Batter density only in conditional assay arm. |
| Milk thistle protein muffins (6) | [MTP24](https://doi.org/10.3390/foods13162542), methods, physicochemical results and batter rheology | 84.9% isolate; proportional starch/rice replacement assumed from main method (supplement not independently retrieved), vanillin sugar proxy, approximate 50 g portions, assumed 55 mm cup; 180°C/30 min. Measured power-law viscosity and elastic modulus at 1 rad/s used only in conditional arm. Separate controls for gluten-free and wheat formulations. |
| Mungbean/cowpea–waxy-rice muffins (7) | [LW18](https://pmc.ncbi.nlm.nih.gov/articles/PMC6365341/), Tables 1–3 | 60 g portions, 55 mm cups, 170°C/25 min; dry blend DSC, apparent amylose, RVA peak/hold/final (mPa·s divided by 12 to RVU). Blend is an equivalent ingredient with generic proximate composition, not inferred from baked composition. Loss = 60 g minus final mass. Height diagnostic only. |
| Millet/FOS pancakes (2) | [MF25](https://doi.org/10.1002/fpf2.70004), recipe and Table 5 | 50 g, 90 s per face; medium flame modeled as assumed 190°C. 120 mL milk modeled as 123.6 g; mixing 60 s assumed. Soda/baking-powder combination represented by effective 0.191 g CO2/g leavener; acid availability assumed 50% for soda. FOS and flour change together; cannot isolate their effects. |

Independent constitutive measurements:
- [Pure starch DSC / swelling, Foods 2023](https://doi.org/10.3390/foods12122281)
  (see per-material source labels in gel_v7.py; values are assay-condition
  dependent, not measurements of these batters).
- Published wheat, maize and cassava granule median diameters (see source
  labels in gel_v7.py). Flour particle diameter is not starch granule diameter.
- [Kornet et al., Food Hydrocolloids](https://www.sciencedirect.com/science/article/pii/S0268005X21003076):
  whey and pea protein gel onsets and terminal firmness measured during
  heating/cooling of 15% protein dispersions at pH 7. Terminal firmness is
  only a weak relative scaling prior, not the hot modulus.
- Egg and egg-white onset literature anchors (25% solids assay), not
  formulation-specific kinetics.
- [NIST CO2 aqueous Henry data](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Mask=10):
  kH near 0.035 mol/(kg·bar) at room temperature, temperature coefficient
  2400 K. Pure water extrapolation at cooking temperatures; no carbonate
  speciation, salts or pH adjustment.

See the source strings in the actual material/assay tables for finer-grained
provenance. Generic settings (transfer rates, pressure closure, thermal
boundary, sugar shift, granule-size scaling and mechanical thresholds) are
model priors, not claimed material measurements.
