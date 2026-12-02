# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cookie1122357/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cookie1122357/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, closes 2026-12-06 22:00 Beijing).

`main.py` (Python 3.13, standard library only) reads one JSON line per
`.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) — `timestamps` and
`values`, equal-length arrays — and writes one JSON line per matching
`.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`) with `label`
and `onset_time`.

## Labels

- `sustained_rise` — the baseline keeps rising through the end
- `step_stable` — the baseline moves to a persistent higher plateau
- `spike_recovery` — a multi-reading, multi-day elevation that recovers
  toward the earlier baseline
- `no_change` — the baseline stays essentially unchanged
- `insufficient_data` — fewer than 15 active readings, an active span
  under 14 days, or a clear upward departure only at the very end that
  cannot be confirmed

## Method

All analysis is in log space, because the changes are multiplicative
(a step can be x1.25 or x4; a rise can be x8) while the noise is roughly
proportional to the level.

1. **Floor / active split.** Inactive periods log a very low floor
   (e.g. 0.03–0.1) next to the active level (0.3–15). The sorted
   log-values are tried at their largest gaps first; a gap splits off
   the floor only when the lower cluster is much lower (median ratio
   < 0.30) and the split looks like a floor — low readings interleaved
   with active ones, a low block flanked by similar active levels, or
   an active part too short to judge — so a genuine low baseline that
   later steps up is not mistaken for the floor.
2. **Glitch removal.** Isolated single readings far from both
   neighbours (in log space) are dropped from the analysis. They still
   count for the insufficient-data rules, as the rules require.
3. **Changepoint scan.** The best upward split by 15-reading window
   medians anchors the change. The anchor is the start of a rise, never
   a spike's recovery edge. A shift only counts if it clears
   max(0.15 log, 2.5× the robust noise level) and persists — the level
   in the week after the split, or after that, must stay above the old
   one, which is what stops a weekly cycle's crest from counting.
4. **Onset.** Steps and spikes use a half-height crossing anchored at
   the changepoint (first reading above the midpoint between the old and
   new levels, with persistence). Rises walk back from the anchor while
   the 5-reading rolling median stays above the baseline band, because
   a half-height crossing is far too late for a gradual rise.
5. **Label.** From the pre-change level, the early-post level (just
   after the transition, not inside a ramp), the peak (7-reading
   rolling medians, so a weekly cycle averages out) and the end level:
   the end recovering to under half the peak rise means
   `spike_recovery`; the end still climbing well past the early-post
   level means `sustained_rise` (this also catches two-stage rises,
   whose biggest split is the second stage); otherwise `step_stable`.
   A change with fewer than 6 readings spanning 10 days before the
   onset, or fewer than 7 spanning 14 days after it, is unconfirmed
   and reported as `insufficient_data`.

## Dev-example results

8/8 on the kit's public examples, checked with the kit's own checker:

| case | reference | output |
| ---- | --------- | ------ |
| dev-1 | sustained_rise, 42.09 | sustained_rise, 39.09 |
| dev-2 | no_change | no_change |
| dev-3 | insufficient_data | insufficient_data |
| dev-4 | step_stable, 74.09 | step_stable, 74.09 |
| dev-5 | no_change | no_change |
| dev-6 | step_stable, 50.99 | step_stable, 50.99 |
| dev-7 | spike_recovery, 38.99 | spike_recovery, 38.71 |
| dev-8 | no_change | no_change |

Also validated on 22 synthetic hidden-like cases (steps with and
without floor readings, spikes, linear/accelerating/two-stage rises,
rule A/B/C insufficiency, glitches, restart transients, two operating
levels, weekly cycles, steps across inactive gaps, ramps): 22/22.

Worst case (30,000 readings, the rules' maximum) runs in ~0.5 s,
inside the 1.2 s per-case cap.
