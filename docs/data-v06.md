# v0.6 sources and assumptions

* S25: Cold Plasma-Treated Chickpea Protein Isolate: Effects on Rheological
  Behavior and Quality Characteristics of Allergen-Free Rice Muffins,
  Foods 14(21), 3635 (2025), https://doi.org/10.3390/foods14213635.
  Tables 1–3: exact recipe weights and same-lot CPI protein (83.57%,
  85.26%, 81.97%), K and n at 25 C, volume, loss g and maximum height.
  Methods 60 g portion, 180 C 30 min, 3+3+1 min mixing; assumed 60 mm
  diameter (not specified); acid/bicarbonate stoichiometry as v5,
  prior 70% fast/cold reaction, 60 s time constant. No cold-plasma
  functional measurements of yield or gel modulus in numerical table;
  exact source identity only affects composition and measured K/n when
  supplied. CMC rheology unmodeled; assumed residual protein powder
  composition, generic rice. Do not misinterpret absence of data as
  identical functionality across treated powders.
* A23: Akdağ et al., GIDA 48(5) 963–971
  https://doi.org/10.15237/gida.GD23069. Four equal-parts cake formulas
  with whole/white egg dry powders reconstituted at 25:75 or 12:88,
  equal parts flour/egg/oil/sugar and 0.6% each vanilla and BP;
  vanilla treated as carbohydrate (2.4 g per 400 g base).
  50 g portion 200 C 20 min, 10 min mixing, 55 mm cup diameter assumed.
  Table 1 density 1.05,1.16,1.29,1.24; measured volume/mass, loss and
  height. Generic egg composition and powder foam prior rather than
  measured processing effects; actual density may exceed additive
  condensed volume estimate, flagged and treated as zero-gas bound.
* OA26: Öztürk and Acun, Effects of Black Rice Flour Substitution on
  Gluten-Free Cake Quality and Functional Properties
  https://doi.org/10.54975/isubuzfd.2009098.
  Methods 100 g white/black rice flour, 40 g sugar, 60 g egg, 50 g
  margarine, 35 g water, 7.5 g skim milk powder, 3 g baking powder,
  1 g xanthan, 0.5 g salt; 35 g portions, 20 min 200 C. Assumed
  50 mm cup diameter, 6 min mixing. Table 1 density, loss % and specific
  volume. Black-rice composition prior; study does not specify flour
  proximate measurements. No claim this is a protein isolate study.
* TAMU thesis, sorghum mutant protein bodies, Ch. 3 Tables 1 and 3,
  https://oaktrust.library.tamu.edu/server/api/core/bitstreams/6df1ab1a-edde-4f16-bd20-06968c0ec5b5/content
  Endosperm dry-basis measured protein (normal SPB 7.8%, normal MPB
  10.1%, waxy SPB 8.58%, heterowaxy MPB 10.6%); 12% moisture assumed;
  other proximate fractions estimated. Exact recipe and 45 g approx
  pour, 204 C griddle, 150 s each face, 1 min whisking. Heterowaxy
  vs waxy confounds protein-body trait with starch; not independent
  replicates and no waxy-dependent starch gel constants are asserted.
  Viscosity measured at unknown effective shear rate (Brookfield
  20 RPM); omit absolute viscosity scoring. Moisture, height, diameter
  are primary; calculated specific volume is redundant.

Constitutive literature anchors (not target calibration):
* Baik et al., Food Research International 33 (2000), 587–598,
  https://doi.org/10.1016/S0963996900000958 — measured convective
  h 5.7–7.4 W/m2K in industrial tunnel ovens, distinct from radiation.
* Baik et al., J Food Sci 64 (1999), 688–694,
  https://doi.org/10.1111/j.1365-2621.1999.tb15111.x — total effective
  h 20–48 W/m2K, substantial radiation contribution. Independent
  electric convective oven heat-flux study:
  https://doi.org/10.1016/j.jfoodeng.2010.07.003.
* Heat and mass transfer and deformation during chiffon cake baking,
  https://www.sciencedirect.com/science/article/abs/pii/S0260877424004278
  — distinguishes convection, radiation, mold conduction and
  evaporative heat loss. v6 assumes effective oven mold h 25 W/m2K
  (includes unmeasured mold/air resistance, NOT direct-contact h),
  emissivity .90 and crust vapor diffusivity 8e-6 m2/s; no source
  gives these actual kitchen boundary measurements. Porosity affects
  conductivity by Maxwell–Eucken and side heating approximates a
  radial thermal resistance, not a 2-D solved field.
* Gas model uses a smooth buoyancy/yield mobility and pressure/load
  proxy from capillary tension and G'. Opening threshold .54,
  width .08, maximum hazard .04/s, hot-set pore-support square and
  collapse time constant 100 s are explicit uncalibrated scenario priors.
  Pre-pour released CO2 is unavailable for hot release; volume estimate
  already includes any surviving seed gas labeled air, so no double
  count. Dry gas ledger tracks source gas and ambient-filled open
  void does not count as retained CO2. No steam-expansion/dissolved
  CO2, measured fracture, true pressure-dependent permeability or
  post-bake cooling model. Those remain gaps, not claimed solved.
