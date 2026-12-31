# BakeSim

A small, open-source simulator for thin pancakes cooked on one side. Give it a recipe in grams and a cooking setup. It predicts the upper surface temperature and mass lost over time. Run substitutions by weight or replay the seven-flour benchmark offline.

**What can a recipe alone tell us?** On seven published batters, composition helped predict moisture loss relative to an average curve. A linear regression was slightly more accurate than our thermal model. Measuring batter viscosity before cooking was more useful than switching solvers.

![Experimental and held-out mass losses by flour](results/holdouts.svg)

## Run locally

Python 3.10 or newer. From the project root in a virtual environment, run

```sh
python -m pip install -e .
python -m bakesim ingredients
python -m bakesim simulate examples/wheat.json
python -m bakesim simulate examples/wheat.json --swap wheat wpc80 --percent 0 5 10 20 > sweep.csv
python -m bakesim benchmark --out replay
python -m unittest discover -s tests -v
```

The sweep replaces a percentage of the original wheat weight. A 10% swap changes 26.77 g wheat to 24.093 g wheat and 2.677 g whey concentrate. All other weights stay fixed. The engine rescales each formula to the specified pour mass. Protein is reported on the wet batter basis. The flags column warns when a mixture is outside the study. See [a blended recipe](examples/blend.json) and the [model guide](docs/model.md) for inputs and assumptions.

## Experimental development (v0.7)

Conservative dissolved CO2/steam partitioning and escape, ingredient-specific
DSC/protein gelation, starch granule hydration and swelling, and adaptive
step-doubling integration. On 20 new published formulations (four independent
study groups), absolute endpoint MAPE improves from 31.02% to 27.65% versus
v6, with 18/20 case wins. However, substitution-transfer error worsens from
15.06% to 16.03%; a no-change control reaches 9.99%. Multiphase accounting
is the strongest absolute improvement; other modules have mixed results.
v7 is opt-in and is not a validated replacement for earlier solvers.

```sh
python -m bakesim materials-v7
python -m bakesim simulate-v7 examples/multiphase-batter-v7.json --trace
python -m bakesim simulate-v7 examples/multiphase-batter-v7.json --disable multiphase
python -m bakesim benchmark-v07 --out results/v07 --workers 5
```

[Results, ablations and numerical diagnostics](docs/development-v07.md) ·
[Protocol](docs/protocol-v07.md) · [Data provenance](docs/data-v07.md)

## Experimental development (v0.6)

Vented gas populations preserve open pores after setting. The oven solver
adds radiation, mold conduction, porosity and crust resistance;
optional measured batter density and temperature-dependent rheology
can be supplied. On 23 fresh-formulation means from four published
studies, absolute cooked endpoint MAPE falls from 55.9% to 27.7%.
However, control-relative error (9.86%) is not reliably better than
the no-change control (9.95%); pancake accuracy regresses, even with
a smaller timestep. The measured-batter arm does not improve accuracy.
These are retrospective, not blinded results; v6 remains experimental.

```sh
python -m bakesim materials-v6
python -m bakesim simulate-v6 examples/vented-batter-v6.json --trace
python -m bakesim simulate-v6 examples/vented-batter-v6.json --disable venting
python -m bakesim benchmark-v06 --out results/v06
```

[Full results and numerical diagnostics](docs/development-v06.md) ·
[Protocol](docs/protocol-v06.md) · [Data provenance](docs/data-v06.md)

## Experimental development (v0.5)

Four independently switchable physical modules: Herschel–Bulkley yield and
spread, bubble population balance, finite-volume heat/moisture transport, and
species-specific thermal setting. On 16 new published recipes, raw error
falls 14.4% overall (pancake diameter error drops from 54.7% to 4.3%), but
both muffin studies worsen and control-relative transfer fails. The main
failure is excessive gas trapping with coupled yield arrest. v5 is opt-in,
not a validated replacement for v4.

```sh
python -m bakesim materials-v5
python -m bakesim simulate-v5 examples/spatial-batter-v5.json --trace
python -m bakesim simulate-v5 examples/spatial-batter-v5.json --disable bubbles
python -m bakesim benchmark-v05 --out results/v05
```

[Results and limitations](docs/development-v05.md) · [Frozen protocol](docs/protocol-v05.md) · [Data provenance](docs/data-v05.md)

## Experimental development (v0.4)

Published flour-lot assays now inform hydration, gluten development, hot
starch rheology and cooling stiffness. An optional wet-core enthalpy/
evaporation model uses composition-dependent food thermal properties.

```sh
python -m bakesim materials-v4
python -m bakesim simulate-v4 examples/measured-pancake-v4.json
python -m bakesim simulate-v4 examples/measured-pancake-v4.json --thermal --trace
python -m bakesim benchmark-v04 --out results/v04
```

On the fresh 20-holdout benchmark, v4 shows no reliable advantage. With a
fitted endpoint readout, its error on 13 Korean cultivars is 23% lower than
v3's, but that gap depends on a single high-protein cultivar (Joongmo2008);
on the other 12, v4 is slightly worse than v3. Its 4% edge over simply
predicting the training mean is within noise. v4 is worse than v3 on US
cultivar transfer and pea flour substitution. The thermal branch lowers the
average bias in raw pea mass but does not track differences between blends,
and it worsens raw spread. Neither solver is validated for absolute pancake
quality without calibration. See
[full results](docs/development-v04.md), [protocol](docs/protocol-v04.md)
and [data sources](docs/data.md).

## Experimental development (v0.3)

A functional ingredient library, hydration and shear/temperature rheology,
gluten network, and gas release/retention and expansion are available as
experimental components. Four fresh published studies (53 formulation
means) benchmark the new endpoint readout and ablations.

```sh
python -m bakesim materials-v3
python -m bakesim simulate-v3 examples/batter-v3.json --swap wheat wpi90 --percent 0 10 20
python -m bakesim rheology-v3 examples/batter-v3.json --shear 10 50 200
python -m bakesim predict-endpoints-v3 examples/batter-v3.json --study pulse --replacement 0
python -m bakesim benchmark-v03 --out results/v03
```

The endpoint prediction command fits all data in the selected study for
exploration; only use it with a matching process. The endpoint readout improves interpolation of known proteins but not
unseen flour groups; raw zero-shot moisture transfer degrades. The new
solver uses prescribed wet-product temperatures and engineering priors,
and remains opt-in. See [v0.3 results](docs/development-v03.md) and
[the source/limitations ledger](docs/data.md).

## Experimental development (v0.2)

The original commands above remain unchanged. New commands expose a second
solver and a separate protein-specific wheat-starch model.

```sh
python -m bakesim simulate-v2 examples/blend.json
python -m bakesim starch-response whey 20 --control 1803 7.88 55.3
python -m bakesim benchmark-v02 --out results/v02
```

Recipe-based viscosity, separate starch and protein setting proxies, and
a second cooking-study transfer test are included. The v2 solver is
experimental; it does not consistently beat the original solver or
regression controls. See the [full v0.2 results and limitations](docs/development-v02.md),
[protocol](docs/protocol-v02.md), and [prediction CSVs](results/v02/).

## Unseen flour results

Each test excludes one entire flour from fitting. Errors are pooled over eight times per flour. Mass loss uses percentage points of initial mass. Smaller values are better.

| Predictor | Surface RMSE (°C) | Loss RMSE (pp) | Final loss MAE (pp) |
|---|---:|---:|---:|
| Training mean at each time | 0.87 | 2.85 | 3.37 |
| Recipe regression | 0.92 | 2.32 | 2.78 |
| Recipe simulation | 1.92 | 2.38 | 2.97 |
| Measured viscosity regression | 0.90 | 1.64 | 1.82 |
| Measured viscosity simulation | 1.91 | 1.66 | 1.80 |

These are retrospective results on digitized experimental means from [Lorente-Bailo et al.](https://doi.org/10.1016/j.jfoodeng.2020.110261). All seven formulas used the same proportions of milk, egg, salt and one flour. The recipe prediction uses measured raw ingredient composition. The viscosity variant additionally requires a measurement of the mixed, uncooked batter. The original study calibrated its own simulation to each batter. Its fitted errors and these holdout errors answer different questions.

Oats were hardest for the recipe simulator. It forecast 17.44% mass loss against 9.71% observed. With viscosity, it forecast 14.76%. The average temperature curve was difficult to beat because the seven recipes had similar temperatures. The seven groups are too few to draw strong conclusions from small differences.

A second test withheld both legumes together. Recipe simulation had 2.57 pp loss RMSE versus 1.81 for the mean. With measured viscosity the simulation reached 0.74 pp, versus 1.23 for direct viscosity regression. This is a two-case stress test.

[Scoring plan](docs/protocol.md) · [All predictions](results/predictions.csv) · [Per-flour scores](results/metrics.json) · [Sources and digitization](docs/data.md)

## Scope and contributions

Version 0.1 models heat, evaporation and an effective setting process. The ingredient library includes dairy concentrates and gluten for exploration. Their cooking behavior has **no validation in this benchmark**. The model cannot determine food safety, texture, rise, browning, doneness, taste or the best whey ratio. The most useful next experiment is an independent whey series with recorded masses and batter flow.

See [CONTRIBUTING.md](CONTRIBUTING.md) for first projects, measurement fields and review checks. Software is released under the [MIT license](LICENSE). The publication and its figures remain with their rightsholders.
