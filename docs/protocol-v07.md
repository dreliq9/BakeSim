# Frozen v0.7 validation protocol

Compare the full four-module v7 solver with v4, v5, v5 without bubbles,
v6 at 1 s, and leave-one-module-out v7 (multiphase, temperature-dependent
gelation, microstructure, and adaptive time integration). Same raw recipe
inputs, boundary assumptions and ingredient catalog across arms, except
newly supported assay fields are physically available only to appropriate
models. Adaptive max step 4 s, min 0.125 s, accepted step-doubling solution
using temperature and phase/volume/water tolerances specified in the code;
no adaptive arm uses fixed 4 s. Older arms at 1 s to avoid the previously
reported v6 2 s sensitivity.

20 formulations in four independent study groups (15 non-controls),
47 primary endpoint means (36 non-control endpoints). Primary endpoints:
bran and thistle specific volume and loss; legume volume, mass loss and
moisture; millet height and diameter. Other labels are diagnostic only.
Report raw and measured-control-relative MAPE, equally weighted within
case, cases within study and studies overall. Relative baseline predicts
no change from measured matched control. Report paired case wins and
remove-one-case gain range; these are influence checks, not independent
confidence intervals. Conditional pre-bake batter assays (11 cases) scored
separately, not as recipe-only predictions.

Success is a reduction in raw and relative error versus v6, with relative
error also below the no-change baseline and older arms; require improvement
across study groups to claim reliable transfer, not just pooled improvement.
Four ablations are diagnostic, not tuned or used to select a new winner.
No parameters will be changed after observing benchmark scores; any later
changes require another fresh external validation set. Since labels were
visible while sourcing published tables, this is retrospective unseen
formulations, not a blind prospective study.

Resolution diagnostic (not used for selection): compare v7 baseline settings
against max step 2 s and half the relative tolerance (the fixed 0.5°C temperature gate is unchanged) for legume Con and millet
Control; compare endpoints, accepted/rejected steps and conservation.
Report limitations including missing lot-specific chemistry, geometry
assumptions and lack of spatial-grid convergence.
