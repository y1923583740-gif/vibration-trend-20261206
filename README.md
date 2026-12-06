# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, 1 place, closes 2026-12-06 22:00 CST / 14:00 UTC).

## What it does

`main.py` (Python 3.13, standard library only) reads one irregularly
sampled vibration series per case — `{"timestamps": [...], "values": [...]}`,
4–30000 readings, times in elapsed days — and writes
`{"label": ..., "onset_time": ...}`:

- `sustained_rise` — baseline keeps rising through the end
- `step_stable` — baseline moves to a persistent higher plateau
- `spike_recovery` — a multi-reading, multi-day elevation that recovers
- `no_change` — baseline essentially unchanged
- `insufficient_data` — rules A/B/C (too few active readings, active span
  under 14 days, or a departure confined to the last 2–5 readings inside
  a window under 7 days)

For a change, `onset_time` is the midpoint of the active readings
bracketing the departure; otherwise it is `null`.

## Method (all levels compared in log space)

1. **Floor removal** — inactive periods log low floor readings. The floor
   cluster is split off at the largest multiplicative gap in the sorted
   values, accepted only when the lower side is small (≤ 0.2), so a
   genuine low regime of a step is never chopped off.
2. **Rules A/B** — fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data`. (A series with no floor gap at all
   whose every reading is ≤ 0.15 is a machine that never ran.)
3. **Glitch removal** — a reading far from its neighbours' median in log
   space is a glitch, unless it belongs to a run of ≥ 2 same-direction
   outliers (a real short event).
4. **Change scan** — a CUSUM scan (prefix sums, O(n)) over splits that
   satisfy the confirmation counts/spans (≥ 6 readings spanning ≥ 10 days
   before, ≥ 7 spanning ≥ 14 days after). A split counts when the
   log-level shift is ≥ 0.16 with z ≥ 4 (robust sigma from successive
   differences, variance inflated ×1.5 for autocorrelation), re-validated
   with medians.
5. **Onset** — walk to the first reading whose rolling-median-smoothed
   value departs from the pre-change baseline and stays departed (guards
   against restart transients and lone spikes); the reported onset is the
   midpoint of the bracketing active readings.
6. **Shape** — a peak followed by a return toward baseline is a spike; a
   level that keeps climbing to the end is a rise; a flat new plateau is
   a step. (The shape is judged on the settled part of the post segment,
   skipping the first two post-onset readings.)
7. **Spike fallback** — a bump whose post-onset median stays near baseline
   is invisible to the split scan, so a dedicated bump scan looks for a
   multi-reading, multi-day elevation that recovers.
8. **Rule C** — with no confirmed change, a departure confined to the
   last 2–5 elevated readings inside a window under 7 days is
   `insufficient_data`. A restart transient, a return to an earlier high
   regime, or a lone glitch does not trigger it.

## Verification (2026-12-06)

- Official kit dev examples: **8/8 pass** the kit's own reference checker
  (`examples/reference/checker/main.ts`), onsets within 0.8 days of the
  reference on every change case.
- 27 self-built synthetic cases (all five labels; rises linear /
  accelerating / two-stage / slowing; steps abrupt / ramped / across gaps;
  spikes 1.8–5×; drift, cycles, transients, floor stretches; rules A/B/C):
  **25/27 pass** the same checker. The 2 misses are slow-start rises
  (2.5× linear, accelerating from zero slope) where the label is right
  but the onset lands ~5 days late.
- Worst-case runtime: **0.27 s** for a 29,990-reading case (cap is 1.2 s
  per case, 1 CPU / 1024 MB, no network).
- Edge cases: 4-reading input → `insufficient_data`; all-floor input →
  `insufficient_data`; constant input → `no_change`.

## Submission (not done — needs the user)

1. Create a public GitHub repo **after the competition opened
   (2026-11-29 00:28 UTC)** with `main.py` at the root, this `LICENSE`,
   and `.makefun/owner.json` holding `{"wallet": "<the user's Solana
   wallet address>"}` (needed because the make.fun account was made with
   Google login, so no GitHub login is linked to it).
2. Set the repo's GitHub About: website `https://make.fun`, topic
   `makefun`.
3. Bundle the build transcripts (`makefun.mjs bundle`) and run the
   pre-submit check (`makefun.mjs check --kit <kit> --repo <repo>
   --transcripts transcripts.tar.gz`).
4. Submit (repo URL + commit SHA + title + transcripts bundle) and sign
   with the user's wallet. The signature step must be done by the user
   (Phantom) — never by the agent.
5. Deadline: **2026-12-06 22:00 CST**. Max 5 submissions/day, latest
   entry counts.

Official kit (downloaded 2026-12-06, kept out of this repo):
`~/workspace/goals/make-fun/hidden_files/vibration-kit-20261206/`
Full rules summary (kept out of the repo to keep its compressed size
small for tie-breaking):
`~/workspace/goals/make-fun/hidden_files/vibration-rules-20261206.md`
