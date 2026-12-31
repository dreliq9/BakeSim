# Contributing to BakeSim

Fork the repository, make a branch and open a pull request. Include the hypothesis, commands run, full score changes and known failure cases. Please keep changes to the test data separate from model changes.

## Good first projects

1. Independently check one flour's plotted means. Compare them with observations.csv, including the endpoint overrides. Record uncertainty and the page and panel used.
2. Add an ingredient with a citable compositional analysis. Track as-sold versus dry basis, avoid double-counting fiber, document units and explain any normalization. A composition record alone does not validate a transport coefficient.
3. Collect a prospective whey substitution series. Start with examples/wheat.json and replace 0, 5, 10 and 20 percent of wheat by weight with one WPC80 lot. Keep proportions, poured mass, vessel and cooking procedure consistent. Record any changes explicitly. Use independent batches, randomize order, and save failures. A measured spread diameter is worth recording as a low-cost viscosity proxy. Never enter a diameter as a rheometer reading.
4. Investigate the oat residual using independent measurements of water binding. Compare against both ridge and the mean. Preserve the original results as a reference.

## Protect the holdout

Save the input recipes, code version and predictions before inspecting the new outcomes. Keep all time points and replicates of a formulation together. For prediction without batter testing, exclude all mixed-batter measurements from features. Preserve raw replicate rows and keep missing values blank. Record total poured mass and measurement time for each weight. Use [the collection template](examples/measurements.csv). Do not commit identifying information or third-party papers.

Before scoring a new holdout, push the protocol together with the exact
model code and coefficients (or their commit hash) to a public branch, so
that others can confirm what was fixed in advance. Report how much each
headline result depends on its most influential case, and compare against
the training mean as well as the previous model.

## Check a change

```sh
python -m pip install -e .
python -m unittest discover -s tests -v
python -m bakesim benchmark --out replay
```

Keep benchmark data accessible offline. Document units, source, assumptions and limits for any new model. Contributions are under the MIT license.
