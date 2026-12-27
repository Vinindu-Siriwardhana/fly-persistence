> **Superseded, 27 December 2026.** An independent audit found that the runaway rule used here (more than 100,000 spikes/s) missed a self-sustaining state in the male connectome. The comparison was rerun with a corrected rule: see `fix-topk-v2/`. Do not quote the numbers below.

# Do different runaway fixes point to different neurons? (27 December 2026)

**No, once they are matched for activity. The leading cells are stable.** What does change them is an unmatched dose, and above all the brain map.

Rules written before the test runs: [design](fix-topk/design.md), fingerprint in `fix-topk/design.sha256`. 28 smell types not used in earlier fix comparisons, 10 trials of 1 s, three maps.

## Primary test: outputs removed against activity-matched tiring synapses

17 inputs are countable in all three maps (14 needed).

| Map | Shared on repeat (each fix) | Shared between fixes | Extra change [95% interval] | Activity match (within 1.5x) |
|---|---|---|---|---|
| FlyWire | 0.97 / 0.96 | 0.93 | 0.039 [0.008, 0.089] | 71% of inputs |
| BANC | 0.99 / 0.96 | 0.97 | 0.002 [-0.001, 0.007] | 100% |
| Male CNS | 0.97 / 0.96 | 0.96 | 0.003 [-0.002, 0.008] | 88% |

- **Verdict: stable.** Every upper bound is below 0.10 and repeatability is above 0.60, as the rule requires.
- **One condition failed.** FlyWire missed the 75% activity-match rule (71%), so there the claim is "calibrated on eight inputs", not "activity controlled".
- Averages hide exceptions: one FlyWire input changed by 0.39, and one male input outside the common set by 0.86.
- A separately written script gives 0.026, 0.001 and 0.009.

## Secondary results (all countable inputs per map)

- **Dose matters.** Tiring synapses at the standard dose changed the male list by 0.34 [0.21, 0.47]; median activity was 7 times that of removal. At the matched dose: 0.05 [0.00, 0.13].
- **Making the cells inhibitory is not quite equivalent**: 0.05 to 0.15 extra change against the other fixes, driven by a few inputs that changed by up to 0.84.
- **Fixes do not carry over.** At equal mean input per neuron, every fix worked for all 28 inputs in FlyWire and the male. In BANC they failed for 28 (tiring), 16 (removed) and 15 (inhibitory) of 28. No input was countable in all three maps at that setting, so the primary test cannot be repeated there. FlyWire (0.060 [0.016, 0.129], upper bound above 0.10) and the male (0.004) were computed alone.

## Brain map against brain side

Share of the 20 leading cell types in common, smell, 16 inputs. **Noticed after seeing the data.**

| Repeat | Other fix | Other side of the same brain | Other map |
|---|---|---|---|
| 0.95 | 0.84 | 0.70 | **0.34 [0.27, 0.41]** |

Other map was lowest for 16 of 16 inputs. FlyWire and male ran at the same gain and shared 0.35, so differing gain is not the whole explanation. At the common gain of 1.0 the gap is smaller: 0.65 against 0.49 on 8 inputs, lower in 6 of 8.

**Test on taste and touch, prediction written first** ([design](map-test/design.md)): 0.74 for the other side, 0.56 for another map, difference 0.18 [0.08, 0.29], map lower in 12 of 14. **This misses the pass mark** (0.20, lower bound above 0.10). The direction is supported; the required size is not. The top-20 version gave 0.25 [0.17, 0.33] on 7 inputs, but it was secondary.

## Extra: fraction weights (exploratory)

With each connection expressed as a fraction of the target's input, at gain 1.0 and with no fix, none of 37 smell types ran away in any map (0 of 111). At 1.4: 0, 3 and 2 of 37. At 2.0 most did (22 to 26 of 37). It delays runaway; it does not abolish it.

## Limits

- Three animals. Animal, sex, imaging and reconstruction cannot be told apart.
- Cell-type labels are shared between maps by matching; label errors would lower map agreement but not side agreement.
- Both sides are simulated together and share midline cells, which raises side agreement.
- Inputs share downstream circuits, so they are not fully independent.
- No comparison with real flies. Agreement is not correctness.

Scripts: `scripts/topk_*.py`, `map_test.py`, `maps_verify.py`. Outputs: `results/fix-topk/`, `results/map-test/`.
