# v0.2 experiment protocol (before scoring)

Freeze v0.1 unchanged. Evaluate the following additions without tuning after
scores are seen. Reuse the seven-flour leave-one-out and both-legumes-out
splits, all eight time points. No test recipe outcomes or measured test
viscosity in recipe-only arms. Measured-viscosity arms remain oracle controls.

* Estimate log viscosity from training-only compositions using the existing ridge
  regularization, clipped to the training range. Compare to geometric mean.
  Use estimated viscosity for direct curve ridge and transport coefficient
  transfer, with actual viscosities for training samples.
* Experimental v2: two thermal nodes, separate irreversible starch/protein
  setting proxies, hydration inhibition, a saturation-vapor-pressure-driven
  evaporation term. Use the same four transport coefficients, bounds,
  objective and regularization as v1. Fixed engineering priors are not
  measured ingredient properties. Test recipe, estimated-viscosity and
  measured-viscosity arms. Preserve all v1 controls and report failures.
* Starch/protein module: Tables 1 and 4 of DOI 10.3390/foods14223865. Predict
  peak viscosity, gelatinization enthalpy and onset by estimating effects
  relative to the measured starch-only control. Hide all 20% blends for
  interpolation, all 30% blends for extrapolation. Compare no effect,
  pooled-protein and protein-specific linear predictions of log ratios
  (peak, enthalpy) and onset difference. These are conditional on a measured
  control, not predictions of whole pancake texture.
* Cross-protocol stress test: figures 4 and 5 of DOI
  10.1016/j.jfoodeng.2016.09.027, five setpoints; train v1 and v2 on
  2021 wheat only. Use only recipe and process as inputs. Compare 2021 wheat
  curve as constant baseline. Estimate poured mass from 90 mm diameter,
  density 1110 kg/m³ and thickness 3 and 3.5 mm separately; scale power
  ceiling by area (not measured). Use initial and ambient 25°C. The upper
  fixed probe is not necessarily equivalent to the free surface; report
  mismatch and both mass assumptions. No fit to 2017 outcomes.
