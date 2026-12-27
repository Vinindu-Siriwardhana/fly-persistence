# Revision 2: rerun with a corrected runaway rule (27 December 2026, before any run described here)

**Why.** An independent audit (`results/audit/`) showed that the male connectome at gain 1.4 enters a self-sustaining state at about 60,000-95,000 spikes/s. The old rule (more than 100,000) missed it. The first results are kept in `results/fix-topk/` and are superseded.

**This revision was written after seeing the first results.** The rerun is therefore a corrected replication with new random numbers, not a blind test.

**New rule.** Runaway means activity that outlasts its input. Input is on for 1.05 s, then off for 0.3 s. A trial is in runaway if downstream activity (stimulated cells and all antennal-lobe local neurons excluded) exceeds 2,000 spikes/s in the last 100 ms, that is 200-300 ms after input stops. That is ten synaptic decay times or more, so ordinary responses should have ended. An input is not countable if any of its 10 trials, under either fix, is in runaway.

**Operating point, per map.** Highest gain of 0.6, 0.7, 0.85, 1.0, 1.2, 1.4 at which no trial is in runaway on the 8 calibration inputs under fixes 1-3 (3 trials each). Checked downwards from the previously chosen gain.

**Dose.** Rechosen by the same rule at the final gain, from the same six settings.

**Everything else is unchanged**: 28 test inputs, 10 trials, top 20, first 50 ms dropped, rates from the 1 s with input on, pass marks (reshuffles / stable / mixed), 14-input minimum, 75% activity match, repeatability 0.60. No-fix runs are not repeated.

**Map comparison.** Smell: same measure, paired so that side and map averages use the same maps for each input. Reported as exploratory. Taste and touch are rerun at gain 1.0 with the new rule and the same measure and pass mark.

## Amendment for BANC (written after its calibration failed, before any BANC test run in this revision)

No gain passed in BANC, because the standard tiring dose left activity running after input ORN_DM1 at both 0.7 and 0.6. For BANC only, the operating point is chosen on fixes 1 and 2, which have no adjustable dose, and the tiring dose is then chosen among settings with no runaway on the calibration inputs. If none qualifies, BANC is reported as having no usable setting. FlyWire (0.7) and male (1.2) passed the original rule. Their test runs had started, but no result had been looked at.

## Addition: transfer check at the common gain (written before these runs)

The first count of failures at gain 1.0 used the old rule. It is repeated here with the new rule: 28 test inputs, gain 1.0, removed / flipped / standard tiring, 3 trials, new random numbers. Outcome: number of inputs with any trial in runaway, per map and fix. Descriptive, no pass mark. With 3 trials instead of 10, rare runaway can be missed.

## Addition: direct test of the withdrawn dose effect (suggested by ChatGPT; written before these runs)

Male, gain 1.4, 28 test inputs, outputs removed against standard tiring, 10 new trials each with the input-off period. A trial is quiet if late activity is at most 2,000 spikes/s. For inputs with at least 4 quiet trials under both fixes and at least 20 cells at 5 Hz, compute the extra change in the top 20 twice with the same number of trials n per fix: (a) n trials drawn from all trials, (b) n quiet trials. n is the smaller quiet count. Averaged over 200 draws. If (b) is near zero and (a) is not, the false effect came from persistent trials. Inputs with too few quiet trials are counted and reported. Explanatory, no pass mark.
