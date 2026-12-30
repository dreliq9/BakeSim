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
