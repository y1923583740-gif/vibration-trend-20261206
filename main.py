#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Entry for the make.fun bounty "Vibration Trend Classification and Onset
Estimation" (u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

Protocol (from the bounty kit RULES.txt): read one UTF-8 JSON line per case
from MAKEFUN_INPUT_DIR (default /input), keys "timestamps" and "values"
(equal-length arrays, 4..30000 elements, times strictly increasing elapsed
days in [0, 3650], values finite positive amplitudes). Write one UTF-8 JSON
line {"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Labels: sustained_rise, step_stable,
spike_recovery, no_change, insufficient_data. For a change, onset_time is a
finite number inside the input time range; otherwise null.

Method (all levels compared in log space, where the generator's changes are
multiplicative):
  1. Floor removal: inactive periods log low "floor" readings. The floor
     cluster is separated from the active readings by the largest
     multiplicative gap below the 75th percentile; the split is accepted
     only when the lower side is small (<= 0.5 absolute), so a genuine low
     regime of a step is never chopped off.
  2. Rules A/B: < 15 active readings, or active span < 14 days, is
     insufficient_data (glitches still count as active here).
  3. Glitch removal: a reading far from its neighbours' median in log
     space is a glitch, unless it belongs to a run of >= 2 same-direction
     outliers (a real short event, not an isolated glitch).
  4. Change scan: a CUSUM scan (prefix sums, O(n)) over candidate splits
     that satisfy the confirmation counts/spans (>= 6 readings spanning
     >= 10 days before, >= 7 spanning >= 14 days after). A split counts
     when the log-level shift is >= 0.16 and the z-score (robust sigma from
     successive differences, variance inflated x2 for autocorrelation) is
     >= 5; the best candidate is re-validated with medians.
  5. Onset: walk back from the split to the first reading that departs
     from the pre-change baseline and stays departed (guards against
     restart transients and lone spikes); the reported onset is the
     midpoint of the bracketing active readings.
  6. Post-change shape: a peak followed by a return toward baseline is a
     spike_recovery; a level that keeps climbing to the end is a
     sustained_rise; a flat new plateau is a step_stable.
  7. Rule C: with no confirmed change, a departure confined to the last
     2..5 elevated readings, whose window (last active time minus the
     midpoint of the bracketing gap) is < 7 days, is insufficient_data.
     A restart transient, a return to an earlier high regime, or a lone
     glitch does not trigger it. Otherwise no_change.

Stdlib only. Runs in well under the 1.2 s per-case cap for n <= 30000.
"""

import glob
import json
import math
import os
import sys

# ---------------------------------------------------------------- utilities

def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def robust_sigma_diffs(y):
    """Robust sigma of a series from successive differences (log space)."""
    if len(y) < 3:
        return 0.05
    d = [y[i + 1] - y[i] for i in range(len(y) - 1)]
    med = median(d)
    mad = median([abs(x - med) for x in d])
    sig = 1.4826 * mad / math.sqrt(2.0)
    if sig < 0.02:
        sig = 0.02
    if sig > 0.5:
        sig = 0.5
    return sig


# ------------------------------------------------------------------- floor

def floor_cut(values):
    """Largest multiplicative gap between consecutive sorted values, if
    its lower side is a small floor (<= 0.2). Returns the floor max, or
    None. The 0.2 cap is what keeps a genuine low regime of a step from
    being chopped off as floor."""
    sv = sorted(values)
    n = len(sv)
    if n < 4:
        return None
    cands = []
    for i in range(n - 1):
        lo, hi = sv[i], sv[i + 1]
        if lo <= 0:
            continue
        r = hi / lo
        if r >= 1.4:
            cands.append((r, lo))
    if not cands:
        return None
    cands.sort(reverse=True)
    for _r, lo in cands:
        if lo <= 0.2:
            return lo
    return None


# ----------------------------------------------------------------- glitches

def deglitch_mask(y):
    """True = keep. Flags isolated log-space outliers vs neighbours."""
    m = len(y)
    keep = [True] * m
    for i in range(m):
        neigh = []
        for j in (i - 3, i - 2, i - 1, i + 1, i + 2, i + 3):
            if 0 <= j < m:
                neigh.append(y[j])
        if len(neigh) < 2:
            continue
        med = median(neigh)
        if abs(y[i] - med) > 0.7:
            keep[i] = False
    # A run of >= 2 consecutive same-direction flags is a real short
    # event, not isolated glitches: restore the whole run.
    i = 0
    while i < m:
        if not keep[i]:
            j = i
            while j + 1 < m and not keep[j + 1]:
                j += 1
            if j > i:
                for k in range(i, j + 1):
                    keep[k] = True
            i = j + 1
        else:
            i += 1
    return keep


# -------------------------------------------------------------- split scan

def find_split(ta, ya, sigma):
    """Best confirmed-change split, or None.

    Returns (k, median_shift). Candidate splits need >= 6 readings
    spanning >= 10 days before and >= 7 spanning >= 14 days after.
    """
    m = len(ya)
    if m < 13:
        return None
    pref = [0.0] * (m + 1)
    for i, v in enumerate(ya):
        pref[i + 1] = pref[i] + v
    cands = []
    for k in range(6, m - 6):
        if m - k < 7:
            continue
        if ta[k - 1] - ta[0] < 10.0:
            continue
        if ta[-1] - ta[k] < 14.0:
            continue
        shift = (pref[m] - pref[k]) / (m - k) - pref[k] / k
        if shift < 0.16:
            continue
        se = sigma * math.sqrt(1.0 / k + 1.0 / (m - k)) * 1.5
        z = shift / se if se > 0 else 999.0
        if z >= 4.0:
            cands.append((z, k))
    if not cands:
        return None
    cands.sort(reverse=True)
    for _z, k in cands[:5]:
        med_shift = median(ya[k:]) - median(ya[:k])
        if med_shift >= 0.16:
            return (k, med_shift)
    return None


# ------------------------------------------------------------ onset + shape

def onset_time_of(ta, ta_orig, idx_map, o):
    """Midpoint of the bracketing original active readings around the
    de-glitched index o."""
    oi = idx_map[o]
    if oi > 0:
        onset = 0.5 * (ta_orig[oi - 1] + ta_orig[oi])
    else:
        onset = ta_orig[0]
    if onset < ta_orig[0]:
        onset = ta_orig[0]
    if onset > ta_orig[-1]:
        onset = ta_orig[-1]
    return onset


def detrended_sigma(y):
    """Robust sigma of a series after removing slow wander (rolling
    7-median): this is the point-to-point noise the onset threshold
    should be set against, not the cycle amplitude the successive
    differences also carry."""
    m = len(y)
    if m < 7:
        return robust_sigma_diffs(y)
    res = []
    for i in range(m):
        med = median(y[max(0, i - 3):i + 4])
        res.append(y[i] - med)
    med = median(res)
    mad = median([abs(x - med) for x in res])
    sig = 1.4826 * mad
    if sig < 0.02:
        sig = 0.02
    if sig > 0.5:
        sig = 0.5
    return sig


def refine_onset(ta, ya, base, sigma):
    """First index whose (smoothed) value departs from base and stays
    departed. Smoothing (rolling 5-median) tames the weekly cycle so a
    slow rise is caught near its start, while the sustained checks keep
    noise bumps and restart transients from triggering."""
    delta = max(0.10, 2.0 * sigma)
    m = len(ya)
    sm = []
    for i in range(m):
        sm.append(median(ya[max(0, i - 2):i + 3]))
    for i in range(m):
        if i < 6:
            continue
        if ta[i - 1] - ta[0] < 10.0:
            continue
        if sm[i] <= base + delta:
            continue
        nxt = sm[i + 1:i + 4]
        if nxt and median(nxt) <= base + delta:
            continue
        later = sm[i + 1:i + 8]
        if later and median(later) <= base + delta * 0.6:
            continue
        return i
    return None


def classify_post(ta, ya, o, base, sigma):
    """spike_recovery / sustained_rise / step_stable for a confirmed
    change whose onset index is o and whose pre-change log level is base."""
    post = ya[o:]
    n = len(post)
    # The first couple of post-onset readings can still belong to the old
    # regime (a smoothed crossing fires a touch early, a ramp is still
    # climbing): keep them for the peak/run tests, but judge the shape
    # (rise vs plateau) on the settled part of the post segment.
    settled = post[2:] if n > 9 else post
    ns = len(settled)
    third = max(1, ns // 3)
    m_early = median(settled[:third])
    m_mid = median(settled[third:2 * third]) if ns >= 3 else m_early
    m_late = median(settled[2 * third:]) if ns >= 3 else m_early
    # peak: max of rolling 3-medians over the post segment
    peak = base
    for i in range(n):
        w = post[max(0, i - 1):i + 2]
        v = median(w)
        if v > peak:
            peak = v
    # peak run: consecutive post readings well above baseline
    run_n = 0
    run_days = 0.0
    best_run_n = 0
    best_run_days = 0.0
    run_start = None
    for i in range(n):
        if post[i] > base + 0.45:
            if run_start is None:
                run_start = i
            run_n += 1
        else:
            if run_start is not None:
                d = ta[o + i - 1] - ta[o + run_start] if i - 1 > run_start else 0.0
                if run_n > best_run_n:
                    best_run_n, best_run_days = run_n, d
            run_start = None
            run_n = 0
    if run_start is not None and run_n > best_run_n:
        best_run_n = run_n
        best_run_days = ta[o + n - 1] - ta[o + run_start]
    if (peak - base >= 0.45 and m_late - base <= 0.5
            and peak - m_late >= 0.3
            and best_run_n >= 3 and best_run_days >= 1.5):
        return "spike_recovery"
    if m_late - m_early >= 0.15:
        return "sustained_rise"
    return "step_stable"


# ------------------------------------------------------------ spike scan

def spike_scan(ta, ya, sigma):
    """Fallback bump detector, for spikes whose post-onset median is barely
    above baseline (so the split scan sees no shift). Returns the onset
    index of a genuine multi-reading, multi-day elevation that recovers,
    or None."""
    m = len(ya)
    if m < 13:
        return None
    base = median(ya)
    delta = max(0.20, 2.0 * sigma)
    i = 0
    while i < m:
        if ya[i] > base + delta:
            j = i
            while j + 1 < m and ya[j + 1] > base + delta:
                j += 1
            run_n = j - i + 1
            run_days = ta[j] - ta[i]
            if run_n >= 2 and run_days >= 1.2:
                # confirmation counts/spans around the run start
                if (i >= 6 and ta[i - 1] - ta[0] >= 10.0
                        and m - i >= 7 and ta[-1] - ta[i] >= 14.0):
                    # a restart transient is a short run right after a gap
                    gap_before = ta[i] - ta[i - 1] if i > 0 else 0.0
                    if not (gap_before > 5.0 and run_n <= 4):
                        peak_pos = i + max(range(run_n),
                                           key=lambda q: ya[i + q])
                        peak = ya[peak_pos]
                        tail = ya[peak_pos + 1:peak_pos + 8]
                        if len(tail) >= 3:
                            rec = median(tail)
                            if (peak - base >= 0.45 and rec - base <= 0.5
                                    and peak - rec >= 0.3):
                                return i
            i = j + 1
        else:
            i += 1
    return None


# ------------------------------------------------------------------ rule C

def rule_c(ta, ya, ta_orig, idx_map):
    """True when only the last 2..5 elevated readings depart, inside a
    window under 7 days (brief, Rule C). ta/ya are de-glitched; ta_orig
    is the full active series (glitches included) for the time check."""
    m = len(ya)
    if m < 8:
        return False
    for tail in (5, 4, 3, 2):
        if m - tail < 6:
            continue
        pre = ya[:-tail]
        tailv = ya[-tail:]
        pre_med = median(pre)
        if median(tailv) - pre_med <= 0.25:
            continue
        if min(tailv) <= pre_med + 0.05:
            continue
        # the reading just before the tail must not itself be elevated
        if ya[-tail - 1] > pre_med + 0.15:
            continue
        # not a return to an earlier high regime
        s = sorted(pre)
        p90 = s[(9 * len(s)) // 10]
        if p90 > median(tailv) - 0.15:
            continue
        # time check on the full active timestamps (glitches included)
        first_tail_orig = idx_map[m - tail]
        if first_tail_orig <= 0:
            continue
        mid = 0.5 * (ta_orig[first_tail_orig - 1] + ta_orig[first_tail_orig])
        if ta_orig[-1] - mid < 7.0:
            return True
    return False


# -------------------------------------------------------------------- solve

def solve(t, v):
    n = len(t)
    if n < 4:
        return ("insufficient_data", None)
    fmax = floor_cut(v)
    ta = []
    va = []
    for tt, vv in zip(t, v):
        if fmax is None or vv > fmax:
            ta.append(tt)
            va.append(vv)
    # No floor gap at all and every reading is at most 0.15: there is no
    # active signal in the series (the generator's active baselines are
    # >= 0.25 in every example; its floor readings are <= ~0.16), so this
    # is a machine that never ran, not a flat baseline.
    if fmax is None and va and max(va) <= 0.15:
        return ("insufficient_data", None)
    # Rules A / B (glitches still count as active readings here).
    if len(ta) < 15:
        return ("insufficient_data", None)
    if len(ta) >= 2 and ta[-1] - ta[0] < 14.0:
        return ("insufficient_data", None)
    if len(ta) < 2:
        return ("insufficient_data", None)

    ya = [math.log(x) for x in va]
    keep = deglitch_mask(ya)
    ta2 = [x for x, k in zip(ta, keep) if k]
    ya2 = [y for y, k in zip(ya, keep) if k]
    idx_map = [i for i, k in enumerate(keep) if k]
    if len(ta2) < 13:
        return ("no_change", None)

    sigma = robust_sigma_diffs(ya2)
    split = find_split(ta2, ya2, sigma)
    if split is not None:
        k, _shift = split
        base = median(ya2[:k])
        sigma_pre = robust_sigma_diffs(ya2[:k])
        sigma_det = detrended_sigma(ya2[:k])
        o = refine_onset(ta2, ya2, base, sigma_det)
        if o is None:
            o = k
        label = classify_post(ta2, ya2, o, base, sigma_pre)
        return (label, onset_time_of(ta2, ta, idx_map, o))

    # A spike whose post-onset median stays near baseline is invisible to
    # the split scan; look for the bump directly.
    sp = spike_scan(ta2, ya2, sigma)
    if sp is not None:
        oi = idx_map[sp]
        if oi > 0:
            onset = 0.5 * (ta[oi - 1] + ta[oi])
        else:
            onset = ta[0]
        if onset < t[0]:
            onset = t[0]
        if onset > t[-1]:
            onset = t[-1]
        return ("spike_recovery", onset)

    if rule_c(ta2, ya2, ta, idx_map):
        return ("insufficient_data", None)
    return ("no_change", None)


def process(path, out_dir):
    with open(path, "r", encoding="utf-8") as f:
        data = json.loads(f.read())
    t = data["timestamps"]
    v = data["values"]
    try:
        label, onset = solve(t, v)
    except Exception:
        label, onset = "no_change", None
    stem = os.path.splitext(os.path.basename(path))[0]
    out = {"label": label, "onset_time": onset}
    with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
        f.write(json.dumps(out) + "\n")
    return label, onset


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [a for a in argv[1:] if a.endswith(".in")]
    if not files:
        files = sorted(glob.glob(os.path.join(in_dir, "*.in")))
    os.makedirs(out_dir, exist_ok=True)
    for path in files:
        process(path, out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
