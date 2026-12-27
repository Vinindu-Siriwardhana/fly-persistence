# Does the choice of brain map matter more than the side of the brain? Written 27 December 2026, before these runs

**Where this comes from.** In the smell runs (`results/fix-topk/`), the 20 leading cell types were shared 0.70 between sides of one brain and 0.34 between maps. That was noticed after seeing the data. This file tests it on other senses.

**Prediction.** For taste and touch input with no fix applied, the leading cell types differ more between maps than between the left and right sides of the same brain.

**Inputs.** All 19 taste and touch types that pass the stimulus-strength rule in `results/pilot/design.md`. Ten were used in the pilot, but this comparison was never computed from the pilot. Nine are new; they are also reported alone.

**Runs.** Three maps, gain 1.0 (equal mean input per neuron), glutamate inhibitory, every connection, raw counts, both sides stimulated, 10 trials of 1 s, first 50 ms dropped. Gain 1.4 is secondary.

**Measure.** Strictly matched cell types, stimulated type excluded, antennal-lobe local types excluded, ranked by mean rate. Share of the top 10 in common (top 20 secondary; fewer types respond than for smell).
- repeat: 5 trials against the other 5
- other side: left cells against right cells of the same map
- other map: whole map against whole map
- An input counts in a comparison if at least 10 types reach 5 Hz in both lists and no trial runs away. Only inputs with all three kinds of comparison are used.

**Pass mark.** Mean (other side - other map) at least 0.20 with the lower 95% bound (resampling inputs) above 0.10, on at least 8 inputs. Fewer than 8: inconclusive.

**Known weaknesses.** Both sides are simulated together and share midline cells, which makes them more alike. Cell-type labels are transferred between maps, and label errors lower map agreement. Three animals only, so animal, sex and reconstruction method cannot be separated.
