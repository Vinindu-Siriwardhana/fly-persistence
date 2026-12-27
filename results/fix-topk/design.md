# Do different runaway fixes point to different neurons? Design, written before the test runs (27 December 2026)

**Question.** Does changing the fix reshuffle the leading downstream cells more than repeating the same fix does, in all three wiring maps?

**Maps.** FlyWire v783, BANC v888, male CNS v1.0. Every connection kept, glutamate inhibitory, raw counts, rescaled so mean absolute input per neuron equals FlyWire's.

**Inputs.** All 28 smell-receptor types that are strictly matched, pass the stimulus-strength rule (`results/pilot/design.md`) and were *not* used in earlier fix comparisons. Both sides stimulated, Poisson, strength matched across maps and sides.

**Fixes**, all applied to the excitatory antennal-lobe local neurons (ALLN) only:
1. outputs removed
2. made inhibitory
3. tiring synapses, standard dose (U 0.5, recovery 500 ms)
4. tiring synapses, activity-matched dose: of six settings, the one whose median downstream spike count is closest to fix 1. Chosen per map on 4 already-seen inputs, never on the 28 test inputs. The remaining mismatch is reported.

**Runs.** 10 trials of 1 s per input, fix and map, independent random numbers in every run; first 50 ms dropped.

**Lists.** Stimulated cells and all ALLN excluded. Cells ranked by mean rate over 5 trials; ties broken at random.

**Measure.** Share of the top 20 in common.
- *Between*: 5 trials of fix A against 5 trials of fix B.
- *Within*: 5 trials against the other 5 of the same fix, averaged over A and B.
- *Excess reshuffling* = within - between, averaged over 50 random splits. Same trial count on both sides.
- An input counts if at least 20 cells reach 5 Hz under both fixes.

**Primary test.** Fix 1 against fix 4 (matched activity). Mean excess over inputs, 95% interval by resampling inputs, per map.
- **Reshuffles:** mean at least 0.20 and lower bound above 0.10 in all three maps.
- **Stable:** upper bound below 0.10 in all three maps.
- **Mixed:** anything else, reported as mixed.
- A map with fewer than 14 countable inputs is inconclusive.

**Secondary, reported whatever they show.** All other pairs; top 10 and 50; excluding cells that receive 5 or more synapses from the stimulated cells; descending and motor neurons only (top 10); share of the smaller responding set contained in the larger; the same comparison between maps at cell-type level.

**Limits.** Inputs share the same downstream circuit, so they are not fully independent. One set of maps, one neuron model, fixes are stand-ins. No comparison with real flies.

## Revision 1 (27 December 2026, still before any run on the 28 test inputs)

Prompted by a review of this file by ChatGPT, and by an aborted first calibration (`early/`) in which BANC still ran away under some fixes at equalised strength. Where this conflicts with the text above, this applies.

- **Operating point.** Each map is run at the highest gain of 0.6, 0.7, 0.85, 1.0, 1.2, 1.4 (relative to equalised strength) at which no trial runs away under fixes 1-3 on the 8 already-seen smell types. Comparing saturated networks would say nothing. The common gain 1.0 is reported as a secondary result. Maps therefore differ in gain, so response sizes are not compared between maps.
- **Calibration** uses all 8 seen types, not 4.
- **Runaway.** More than 100,000 downstream spikes/s in any trial. An input is not countable in a map if either fix runs away. How often each fix fails is reported.
- **Same inputs across maps.** The primary test uses only inputs countable in all three maps; at least 14 are needed, otherwise the result is inconclusive. Per-map results on all countable inputs are secondary.
- **Activity match.** Fix 4 counts as matched in a map if its downstream spike count is within a factor of 1.5 of fix 1 for at least 75% of the primary inputs. If not, the claim is "calibrated on eight inputs", not "activity controlled". The dose is not changed afterwards.
- **Repeatability.** Within-fix overlap is reported for each fix. "Stable" also needs a mean within-fix overlap of at least 0.60 for both fixes; otherwise the lists are too noisy to call.
- **Why 0.20 and 0.10.** At top 20 they mean four and two fewer shared cells. Four changed cells in a 20-cell shortlist would change what an experimenter orders; two would be easy to miss. These are practical choices, not derived values. Passing supports "an estimated loss of at least four cells, confidently more than two".
- **Interval.** Inputs are resampled. Each input's score comes from its own independent trials, so this spread already includes trial noise. The suggestion to resample trials was not adopted, because repeated trials would land in both halves and inflate the within-fix overlap. The 50 splits only reduce split noise; they are not extra data.
