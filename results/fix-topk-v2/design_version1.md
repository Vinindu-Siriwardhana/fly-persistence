# Revision 2: rerun with a corrected runaway rule (27 December 2026, before any run described here)

**Why.** An independent audit (`results/audit/`) showed that the male connectome at gain 1.4 enters a self-sustaining state at about 60,000-95,000 spikes/s. The old rule (more than 100,000) missed it. The first results are kept in `results/fix-topk/` and are superseded.

**This revision was written after seeing the first results.** The rerun is therefore a corrected replication with new random numbers, not a blind test.

**New rule.** Runaway means activity that outlasts its input. Input is on for 1.05 s, then off for 0.3 s. A trial is in runaway if downstream activity (stimulated cells and all antennal-lobe local neurons excluded) exceeds 2,000 spikes/s in the last 100 ms, that is 200-300 ms after input stops. That is ten synaptic decay times or more, so ordinary responses should have ended. An input is not countable if any of its 10 trials, under either fix, is in runaway.

**Operating point, per map.** Highest gain of 0.6, 0.7, 0.85, 1.0, 1.2, 1.4 at which no trial is in runaway on the 8 calibration inputs under fixes 1-3 (3 trials each). Checked downwards from the previously chosen gain.

**Dose.** Rechosen by the same rule at the final gain, from the same six settings.

**Everything else is unchanged**: 28 test inputs, 10 trials, top 20, first 50 ms dropped, rates from the 1 s with input on, pass marks (reshuffles / stable / mixed), 14-input minimum, 75% activity match, repeatability 0.60. No-fix runs are not repeated.

**Map comparison.** Smell: same measure, paired so that side and map averages use the same maps for each input. Reported as exploratory. Taste and touch are rerun at gain 1.0 with the new rule and the same measure and pass mark.
