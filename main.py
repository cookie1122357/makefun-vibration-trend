"""Vibration trend classification and onset estimation (make.fun).

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR, writes one JSON
line per matching .out file in MAKEFUN_OUTPUT_DIR. Stdlib only.

Method (all analysis in log space; changes are multiplicative):
 floor/active split by the largest gap in sorted log-values, guarded so
 a genuine pre-step low level is not mistaken for the inactive floor;
 isolated glitches removed by a neighbour-median test; a changepoint
 scan (15-reading window medians either side) anchors the change;
 onset is refined from the anchor (half-height crossing for steps and
 spikes, walk-back to the baseline band for rises); the label follows
 from pre / early-post / peak / end levels.
"""
import bisect
import json
import math
import os

CHANGES = ("sustained_rise", "step_stable", "spike_recovery")

GAP = 0.4        # log gap that can separate the inactive floor
RATIO = 0.30     # floor median must be < RATIO * active median
SIG = 0.15       # log shift that counts as a real change
WALK = 0.20      # log rise over baseline used when walking back (rise)
WIN = 15         # readings per side in the changepoint scan


def med(a):
    s = sorted(a)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def split_floor(t, y):
    """Return (active_times, active_logvals) with floor readings removed.

    y is log(values). Tries the sorted log-value gaps largest first:
    a gap splits off the floor when the lower cluster is much lower
    and the split looks like a floor (interleaved with active readings,
    or flanked by similar active levels, or the active part is too short
    to judge) rather than a genuine low baseline that later steps up.
    """
    n = len(y)
    s = sorted(y)
    cands = []
    for i in range(n - 1):
        g = s[i + 1] - s[i]
        if g >= GAP and i + 1 >= 2 and n - i - 1 >= 2:
            cands.append((g, i))
    cands.sort(reverse=True)
    for bg, bi in cands:
        lo = s[:bi + 1]
        hi = s[bi + 1:]
        if med(lo) > med(hi) + math.log(RATIO):
            continue
        thr = (s[bi] + s[bi + 1]) / 2.0
        is_lo = [v <= thr for v in y]
        if sum(is_lo) == 0 or sum(is_lo) == n:
            continue
        at = [tt for tt, f in zip(t, is_lo) if not f]
        av = [vv for vv, f in zip(y, is_lo) if not f]
        gaps = [b - a for a, b in zip(at, at[1:])] or [1.0]
        w = max(5.0, 3.0 * med(gaps))
        near = tot = 0
        for tt, f in zip(t, is_lo):
            if not f:
                continue
            tot += 1
            i = bisect.bisect_left(at, tt)
            close = (i < len(at) and at[i] - tt <= w) or \
                    (i > 0 and tt - at[i - 1] <= w)
            if close:
                near += 1
        if tot and near / tot > 0.4:
            return at, av
        lt = [tt for tt, f in zip(t, is_lo) if f]
        before = [vv for tt, vv in zip(at, av) if tt < lt[0]]
        after = [vv for tt, vv in zip(at, av) if tt > lt[-1]]
        if before and after and abs(med(before) - med(after)) < 0.35:
            return at, av
        if len(at) < 15 or at[-1] - at[0] < 14.0:
            return at, av
    return t, y


def deglitch(t, y):
    """Drop isolated single readings far from both neighbours."""
    n = len(y)
    if n < 5:
        return t, y
    kt, ky = [], []
    for i in range(n):
        nb = [y[j] for j in (i - 2, i - 1, i + 1, i + 2) if 0 <= j < n]
        m = med(nb)
        if abs(y[i] - m) > 0.7 and max(nb) - min(nb) < 0.4:
            continue
        kt.append(t[i])
        ky.append(y[i])
    if len(kt) < 4:
        return t, y
    return kt, ky


def roll_med(y, k=5):
    return [med(y[i:i + k]) for i in range(len(y) - k + 1)]


def classify(t, v):
    y = [math.log(x) for x in v]
    at, ay = split_floor(t, y)
    if len(at) < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    ct, cy = deglitch(at, ay)
    if len(ct) < 15:
        return "insufficient_data", None
    n = len(ct)
    span = ct[-1] - ct[0]
    # noise level from successive differences (robust to the trend)
    diffs = [cy[i + 1] - cy[i] for i in range(n - 1)]
    dm = med(diffs)
    sigma = 1.4826 * med([abs(x - dm) for x in diffs]) / math.sqrt(2)
    thresh = max(SIG, 2.5 * sigma)
    # baseline: first quarter of the active span
    cut = ct[0] + 0.25 * span
    base_pts = [vv for tt, vv in zip(ct, cy) if tt <= cut] or cy[:10]
    base0 = med(base_pts)
    # --- changepoint scan: best UPWARD split by window medians. The
    # anchor must be the start of a rise, never a spike's recovery edge.
    best = None  # (shift, k, pre_med, post_med)
    for k in range(6, n - 6):
        if ct[k - 1] - ct[0] < 10.0 or ct[-1] - ct[k] < 14.0:
            continue
        if ct[k] - ct[k - 1] > 60.0:
            continue
        pre = med(cy[max(0, k - WIN):k])
        post = med(cy[k:min(n, k + WIN)])
        d = post - pre
        if d > 0 and (best is None or d > best[0]):
            best = (d, k, pre, post)
    end_pts = [vv for tt, vv in zip(ct, cy) if tt >= ct[-1] - 0.15 * span]
    end = med(end_pts if len(end_pts) >= 5 else cy[-10:])
    change = best is not None and best[0] >= thresh
    if change:
        # confirm the shift persists: the level in the week after the
        # split, or the level after that, must stay above the old one
        # (a weekly cycle's crest passes neither test)
        _, k0, pre0, _ = best
        wk = [vv for tt, vv in zip(ct, cy)
              if ct[k0] <= tt <= ct[k0] + 7.0]
        late = [vv for tt, vv in zip(ct, cy) if tt > ct[k0] + 7.0]
        ok = (len(wk) >= 4 and med(wk) - pre0 > SIG) or \
             (len(late) >= 4 and med(late) - pre0 > SIG)
        change = bool(ok)
    slow_rise = (end - base0 > 0.35)
    if not change and not slow_rise:
        return "no_change", None
    if change:
        _, k, pre_k, post_k = best
        shift = post_k - pre_k
    else:  # slow linear rise with no sharp split: anchor at the end
        k = n - 7
        pre_k = med(cy[max(0, k - WIN):k])
        post_k = end
        shift = post_k - pre_k
    if shift < 0:
        return "no_change", None
    base = min(base0, pre_k)
    rm = roll_med(cy)
    # --- onset refinement
    half = pre_k + 0.5 * shift
    for j in range(max(1, k - 3), min(n - 1, k + 12)):
        if cy[j] <= half:
            continue
        nxt = cy[j + 1:j + 5]
        if sum(1 for x in nxt if x > half) >= 3 or len(nxt) < 3:
            onset = 0.5 * (ct[j - 1] + ct[j])
            break
    if onset is None:
        onset = 0.5 * (ct[k - 1] + ct[k])
    # rise: walk back from the anchor while the rolling median stays
    # above the baseline band; the half-height crossing is too late
    # for a gradual rise.
    walk_thr = base + min(WALK, 0.6 * shift) if shift > 0 else base + WALK
    j = k
    while j > 0 and j - 1 < len(rm) and rm[j - 1] > walk_thr:
        j -= 1
    walk_onset = 0.5 * (ct[j - 1] + ct[j]) if 0 < j < n else None
    # decide which onset to use once the label is known (below)
    # --- levels for the label decision (early-post measured just after
    # the transition, not inside a ramp)
    early = [vv for tt, vv in zip(ct, cy)
             if ct[k] + 4.0 <= tt <= ct[k] + 14.0]
    if len(early) < 4:
        early = cy[k:k + 7]
    early = med(early)
    # peak over 7-reading medians: a weekly cycle averages out, a real
    # spike lasting several readings does not
    rm7 = roll_med(cy, 7)
    peak = max(rm7[k:]) if k < len(rm7) else post_k
    d_end = end - base
    d_peak = peak - base
    d_early = early - base
    if d_peak > SIG and d_end < 0.5 * d_peak:
        label = "spike_recovery"
    elif d_end - d_early > 0.30:
        label = "sustained_rise"
    else:
        label = "step_stable"
    if label == "sustained_rise" and walk_onset is not None:
        onset = walk_onset
    # A two-stage rise anchors on its biggest split, which can be the
    # second stage: if the level is still climbing well after the
    # walk-back onset, the change is a rise starting there, not a step.
    if label != "spike_recovery" and walk_onset is not None \
            and walk_onset < onset:
        mid = [vv for tt, vv in zip(ct, cy)
               if walk_onset + 10.0 <= tt <= walk_onset + 20.0]
        if len(mid) < 4:
            after = [vv for tt, vv in zip(ct, cy) if tt > walk_onset + 10.0]
            mid = after[:7]
        if len(mid) >= 4 and end - med(mid) > 0.30:
            label = "sustained_rise"
            onset = walk_onset
    # --- confirmation: enough readings on both sides of the onset
    pre = [tt for tt in ct if tt < onset]
    post = [tt for tt in ct if tt >= onset]
    if (len(pre) < 6 or (pre and pre[-1] - pre[0] < 10.0)
            or len(post) < 7 or (post and post[-1] - post[0] < 14.0)):
        return "insufficient_data", None
    return label, onset


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(inp, name), encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        if label in CHANGES and onset is not None:
            onset = min(max(onset, data["timestamps"][0]),
                        data["timestamps"][-1])
        else:
            onset = None
        with open(os.path.join(outp, name[:-3] + ".out"),
                  "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
