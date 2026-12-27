# Corrected fix and brain-map comparison (27 December 2026)

This replaces [the first version](fix-topk.md). An independent audit found that the first runaway rule missed a self-sustaining state in the male connectome. Runaway now means activity that outlasts its input. Rules: [design](fix-topk-v2/design.md). They were written after seeing the first results.

## Main test: inconclusive

Removing outputs against matched tiring synapses, 20 leading cells:

| Map | Gain | Usable inputs | Extra change beyond repeats | On the 8 shared inputs |
|---|---|---|---|---|
| FlyWire | 0.7 | 19 | -0.001 [-0.003, 0.001] | -0.002 |
| BANC | 0.6 | 13 | 0.004 [-0.002, 0.012] | 0.007 |
| Male CNS | 1.2 | 18 | 0.003 [-0.001, 0.007] | 0.000 |

- **Only 8 inputs were usable in all three maps; the rule needed 14.** So there is no verdict across maps, although each map alone shows almost no difference.
- Activity matched within 1.5x for all 8 shared inputs in every map.
- **Making cells inhibitory differs more**: 0.09 (FlyWire), 0.05 (BANC) and 0.07 (male) against removal, with single inputs up to 0.76.

## Withdrawn

- **"An unmatched dose changes a third of the list."** It was 0.34 in the male; with the corrected rule it is 0.016 [0.003, 0.032]. The first figure compared quiet runs with undetected runaway. Direct test at the old gain, 17 inputs: 0.178 [0.078, 0.294] across all trials, 0.021 [0.003, 0.052] across quiet trials only. So persistent trials caused most of it. Ten inputs had too few quiet trials to test, one too few active cells.
- **"Every fix worked for all 28 inputs in FlyWire and the male."** See the next table.

## Fixes at a common gain of 1.0: inputs with runaway, of 28

| Fix | FlyWire | BANC | Male |
|---|---|---|---|
| Tiring, standard | 4 | 28 | 1 |
| Outputs removed | 8 | 16 | 1 |
| Made inhibitory | 2 | 15 | 1 |

Three trials per input, so rare runaway can be missed. BANC's counts are solid. The others depend on the limit: at 10,000 spikes/s FlyWire falls to 1, 3 and 1, and the male to 0.

## Brain map against brain side (10 leading cell types)

| | Repeat | Other fix | Other side | Other map | Side minus map |
|---|---|---|---|---|---|
| Smell, 11 inputs, exploratory | 0.99 | 0.89 | 0.75 | 0.59 | 0.16 [0.11, 0.22], 11 of 11 |
| Taste and touch, 11 inputs | 0.98 | - | 0.76 | 0.57 | 0.19 [0.06, 0.34], 9 of 11 |

- **Taste and touch missed its mark again** (needed 0.20 and a lower bound above 0.10).
- **It depends on the runaway limit.** At 1,000 instead of 2,000 spikes/s the difference is 0.12 [0.03, 0.22]. One BANC input with weak lingering activity drives this.
- On the 5 inputs not used in the pilot the difference is 0.09 [-0.03, 0.18], so zero is not excluded.
- Only 3 smell inputs could be compared at 20 types: 0.74 against 0.62.
- Smell ran at different gains per map (0.6 to 1.2), which may add to map differences.

## Checks

A second version of the analysis with fixed tie-breaking and a different way of splitting trials gives the same picture. It shares the file loading and cell selection with the first. The independent agent then audited this rerun with its own code and reproduced the numbers. Its corrections are included here.

## Later checks of the quiet-trial result

- A separate script gives 0.15 (all trials) and 0.02 (quiet trials). Limits of 500 and 10,000 spikes/s give the same quiet value.
- With 2 s of no input, all 21 trials in the high state (of 30) were still in it at the end. Not pre-specified.
- Detecting runaway by persistence is not new: the GitHub project dnz-c/flybrain already does it. The paper cites it.
- Paired drop across the 17 inputs: 0.157 [0.053, 0.274]. It is uneven: median 0.008, and 0.033 without the four largest (VM7v, VM3, VA4, DL5).
- Other list sizes and persistence limits (added afterwards): results/fix-topk-v2/sensitivity.csv. The paired drop is above zero for k = 5 to 50 and for limits of 500 to 50,000; k = 100 leaves 6 inputs and is inconclusive.
