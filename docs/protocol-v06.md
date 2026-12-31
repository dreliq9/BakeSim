# v0.6 frozen retrospective validation

Primary question: does model v6 predict cooked endpoints on new recipes
more accurately than v5 and the previous stronger v5-minus-bubbles
configuration? We preserve v4, v5, v5-minus-bubbles, v6, v6 without
venting/mixing release, and v6 without new thermal boundary as fixed arms.
All use identical weights and process boundary assumptions; 2 s outer
step for all, seven layers for spatial arms. No fresh cooked endpoint
fitting. v6 contains qualitative priors motivated by earlier v5 failures,
not measured or trained rupture rates. No prospective blinding: source
tables were inspected during dataset construction.

Four unrelated studies: 10 chickpea isolate muffin recipes, 4 egg-form
cakes, 5 black-rice replacement cakes, 4 sorghum pancakes. Recipe-only
primary cooked errors: chickpea volume and weight loss g; egg/black-rice
specific volume and loss %; sorghum diameter, height, moisture. Exclude
oven maximum height from primary because pan size was not reported and
flat-layer mean height is not a dome height. Do not score mathematically
derived redundant sorghum specific volume or approximate 45 g mass-loss.
Use study-balanced/case-balanced MAPE matching v5 weighting. Raw all
23; control-relative 17 candidates with paired reference available
(chickpea NP, egg paired liquid controls, black-rice control, sorghum
same starch class reference except heterowaxy vs waxy). Control-only
comparator. Primary reliability requires gain on each study against
v5 AND v5-minus-bubbles, and control-relative gain over control-only;
report case-removal ranges and all failures. Tiny samples, shared
processes and retrospective nature limit generalization.

Separate conditional arm uses independent pre-bake measurements on
19 recipes: chickpea K,n at 25 C (not yield/G'), egg and black-rice batter
density. Source measurements must NOT be scored as outcomes in assay
arm. Compare the same cooked endpoints and same cases against all
recipe-only arms; no assay benefit inferred just from additional data.
Diagnostic recipe-only errors: cold K/n, density, oven maximum height
separately from primary. Do not infer viscosity at 50 s^-1 from sorghum
Brookfield RPM. Input curve API accepts thermal K/n, yield, G' if
measured later, not claimed available here. No tweaking after scoring.
