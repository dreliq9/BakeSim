# v0.4 retrospective holdout protocol (frozen before running)

New endpoint data were not included in v0.1–3. They are published and their
qualitative conclusions were visible during sourcing; this is **not blind**
or a registered prospective experiment. No endpoint is an input property.
Freeze mechanics, features, split and ridge penalty before computing metrics;
retain unfavorable arms.

* Cho et al. (2019), DOI 10.1007/s13197-019-03607-x: 15 wheat cultivars,
  same recipe, different independently characterized flour lots. Table 1–2
  are input properties, Table 3 endpoints. Primary leave-one-cultivar-out
  among 13 Korean cultivars; separate train-Korea/test-two-US transfer
  (no US outcomes fitted). Diameter, four-pancake stack height (Fig. 1),
  hardness, springiness and cohesiveness. The printed specific volume
  (near 100 mL/g) is dimensionally implausible; archive but do not score.
  Published source does not tabulate numerical Bostwick readings.
* Paladugula thesis (2019), Chapter 2, Table 2.1 and Figs. 2.1–2.5:
  untreated pea flour blends 1/2/5/10/20%, with control always training.
  Endpoint means digitized from vector bar heights, rounded according to
  chart resolution. Water was adjusted by authors to match batter viscosity;
  use reported water input, not viscosity as target or predictor. Independent
  Eze et al. (2024) whole pea flour assay proxy, not the thesis's same lot.
  Leave-one-level-out (including 20% extrapolation); score diameter,
  stack height, hardness, specific volume, stack mass. No SMB-treated
  cases: chemistry not represented.
* Arms: training mean, recipe/composition ridge, legacy v3 physical-feature
  ridge, full independent-assay ridge, v4 measured-material mechanics
  ridge (same fixed ridge penalty), and v4 measured plus coupled energy
  balance ridge. Include separate raw forward diameter, height, mass, and
  where available specific volume, without readout fit. Raw texture proxies
  are not N or gf and will not be compared as such. No fitted coefficients
  cross bake protocols. Score RMSE in source units and mean target-wise
  RMSE divided by within-test-set population SD; for the two US cases
  normalize by Korean training SD instead. Report MAE and bias as well.
* No assay source study regressions (e.g. Cho Table 4) imported: those
  would learn from the held-out labels. Equal data and ridge regularization
  across fitted arms. Full assay ridge is an important strong control;
  v4 does not earn complexity by beating just the older model.
* Same lot-specific proximate composition and recipes for all arms.
  Additional measurements allowed to v4/assay arms only (v3 can use generic
  fallback, not new independent assay fields). No retuning on results.
