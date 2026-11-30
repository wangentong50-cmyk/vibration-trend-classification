#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one JSON line per
matching .out file in MAKEFUN_OUTPUT_DIR (default /output):
{"label": <one of the five labels>, "onset_time": <number or null>}.

Method, in log10 space (amplitudes are positive and span orders of
magnitude, so changes are multiplicative):
  1. Split off low "floor" readings logged during inactive periods.
  2. Drop isolated single-reading glitches (kept for the count rules).
  3. Apply the insufficient-data rules A (too few active readings) and
     B (active span too short).
  4. Search for the change point that best separates the series into a
     flat baseline and a changed tail; classify the tail shape as a
     sustained rise, a stable step, or a spike that recovers.
  5. If no confirmed change exists, check rule C (a departure only in
     the last few readings) and otherwise answer no_change.
"""

import json
import math
import os
import sys

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

# Longest a rise_onset fit may move the onset back from the first
# low-threshold crossing, in days.  The move is also capped by the
# lag the fitted curve itself implies (lag + 4 days); this ceiling
# only bites when the fitted early slope is so slow that the implied
# lag exceeds it.  It was 12 days, then 15: 12 rejected a genuine
# move of 12.04 days on the slowest accelerating rise in the probe
# set, and 15 rejected a genuine move of 15.95 days on a fresh-seed
# accel rise (initial slope 0.002 dex/day, onset 45, crossing 56.45,
# flat-pre fit 40.5).  18 days keeps ~2 days of headroom over the
# slowest genuine move observed while still bounding pathological
# fits; the lag cap is the binding guard for fast rises, and the
# 20-day root guard in crossing_onset bounds degenerate fits.
RISE_MOVE_CAP_DAYS = 18.0


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    if n % 2:
        return s[n // 2]
    return 0.5 * (s[n // 2 - 1] + s[n // 2])


def quantile(xs, q):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    if n == 1:
        return s[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def level(ys):
    """Robust segment level: 70th percentile of log values.

    The 70th percentile stays inside the active cluster even when up
    to ~30% of a segment are low floor readings the split missed.
    """
    return quantile(ys, 0.70)


def floor_split(values, times=None):
    """Return a mask of active (non floor) readings.

    Floor readings form a tight cluster far below the active baseline.
    In sorted order the gap between the floor cluster and the active
    readings is a large multiplicative gap low in the value range, so
    scan all the gaps and take the largest one that looks like a floor
    gap.  The scan must cover the full range, not just the bottom 75%
    by count: in a rule-A case the floor can be ~90% of the readings,
    so the floor->active gap sits near the top of the sorted list.
    A gap counts as a floor gap when it is wider than 1.5x and either
    the lower group is a small absolute floor (its largest value under
    0.15 while the active median is over 2.5x that) or it is wider
    than 3x with a small lower group (under 40% of the readings,
    largest value under half the active median).  The second condition
    is scale-free on purpose: the dev floor sits at ~0.02-0.12
    against active ~0.4-15, but a floor at 0.28 against active 1.0
    must split the same way.  A real step's pre-change level is ~half
    the readings, not a small minority, so it is never split off; and
    the scale-free condition additionally requires the two groups to
    interleave in time (floor readings recur through the series,
    dev-3/5/6/7/8), while a step's lower group is a contiguous time
    prefix.  A tiny absolute floor is split regardless of timing.
    When no gap qualifies there is no inactive period and all readings
    are active.
    """
    n = len(values)
    if n < 3:
        return [True] * n
    sv = sorted(values)
    gaps = []
    for i in range(n - 1):
        lo = sv[i]
        hi = sv[i + 1]
        if lo > 0 and hi / lo > 1.5:
            gaps.append((hi / lo, i))
    # Largest gap first: a floor cluster can hold a small gap inside
    # itself, and the gap that matters is the wide one above it.
    gaps.sort(reverse=True)
    for ratio, i in gaps:
        lo = sv[i]
        hi = sv[i + 1]
        lower = sv[: i + 1]
        upper = sv[i + 1 :]
        thr = math.sqrt(lo * hi)
        if lower[-1] < 0.15 and median(upper) > 2.5 * lower[-1]:
            return [v > thr for v in values]
        if ratio > 3.0 and len(lower) < 0.4 * n and lower[-1] < 0.5 * median(upper):
            if times is not None:
                lt = [times[j] for j in range(n) if values[j] <= thr]
                ut = [times[j] for j in range(n) if values[j] > thr]
                if lt and ut and (max(lt) < min(ut) or min(lt) > max(ut)):
                    continue  # time-separated groups: a level shift, not a floor
            return [v > thr for v in values]
    return [True] * n


def remove_glitches(ts, ys):
    """Drop isolated single-reading outliers, in log space.

    A glitch is one reading far (>0.45 dex) from the median of its
    four neighbours (two on each side) while at least three of those
    four agree with that median within 0.25 dex.  Counting agreeing
    neighbours instead of the neighbours' max-min spread means two
    glitches one reading apart cannot protect each other.  A genuine
    level shift is supported by its neighbours and is not removed.
    A brief 2-reading restart transient (~0.4 dex) stays below the
    0.45 threshold on purpose; it is rejected later by the spike
    episode test.  Returns the kept indices.
    """
    n = len(ys)
    keep = []
    for i in range(n):
        neigh = []
        for j in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= j < n and j != i:
                neigh.append(ys[j])
        if len(neigh) < 2:
            keep.append(i)
            continue
        med = median(neigh)
        agree = sum(1 for x in neigh if abs(x - med) < 0.25)
        if abs(ys[i] - med) > 0.45 and agree >= 3:
            continue
        keep.append(i)
    return keep


def noise_sigma(ys):
    """Robust noise scale from successive differences, in dex."""
    if len(ys) < 3:
        return 0.02
    diffs = [abs(ys[i + 1] - ys[i]) for i in range(len(ys) - 1)]
    return max(0.005, 1.4826 * median(diffs) / math.sqrt(2.0))


def theil_sen_slope(ts, ys):
    """Median pairwise slope, on a subsample when the series is long."""
    n = len(ts)
    if n < 2:
        return 0.0
    if n > 150:
        step = n / 150.0
        idx = [int(k * step) for k in range(150)]
        ts = [ts[k] for k in idx]
        ys = [ys[k] for k in idx]
        n = len(ts)
    slopes = []
    for i in range(n):
        for j in range(i + 1, n):
            dt = ts[j] - ts[i]
            if dt > 0:
                slopes.append((ys[j] - ys[i]) / dt)
    return median(slopes) if slopes else 0.0


def cap_sample(xs, cap):
    """Evenly spaced subsample, at most cap points, for fast scoring."""
    n = len(xs)
    if n <= cap:
        return xs
    step = n / cap
    return [xs[int(i * step)] for i in range(cap)]


def baseline_anchor(t, y, k, l_pre, thresh, sigma):
    """Index of the last reading before k that still sat at the baseline.

    The reference is the local pre level l_pre (70th pct of the pre),
    not the first readings' median: a baseline that wanders slowly
    (dev-1 drifts 10 -> 14 before its rise) sits well above the
    series' starting level, and an anchor against the starting level
    would fire on the wander, 12 days early.  The wobble comes from
    the whole pre's interquartile range, which captures that wander.
    The anchor is the last index whose 3-reading rolling median is
    within half the departure threshold of the pre level.  Returns 0
    if the series never sat at the baseline.
    """
    sm = [median(y[max(0, i - 1):i + 2]) for i in range(len(y))]
    pre = y[:k]
    if len(pre) >= 6:
        iqr = quantile(pre, 0.75) - quantile(pre, 0.25)
    else:
        iqr = 0.0
    delta = max(thresh, 3.5 * sigma, iqr)
    anchor = 0
    for i in range(min(k, len(y))):
        if sm[i] <= l_pre + 0.5 * delta:
            anchor = i
    return anchor


def refine_split(t, y, k, thresh, sigma):
    """Move the split back to just after the baseline anchor, so a
    gradual rise is measured from where it actually started.  Only
    moves the split earlier, and only when at least 6 readings remain
    in the pre (the confirmation requirement)."""
    l_pre = level(y[:k])
    anchor = baseline_anchor(t, y, k, l_pre, thresh, sigma)
    if anchor + 1 >= 6 and anchor + 1 < k:
        return anchor + 1
    return k


def classify(t, v):
    n = len(t)
    if n == 0:
        return ("insufficient_data", None)
    # Log space; values are positive amplitudes.
    y = [math.log10(x) if x > 0 else -6.0 for x in v]

    active = floor_split(v, t)
    at = [t[i] for i in range(n) if active[i]]
    ay = [y[i] for i in range(n) if active[i]]
    # Rule A: fewer than 15 active readings.  Glitches count, so this
    # uses the active list before glitch removal.
    if len(at) < 15:
        return ("insufficient_data", None)
    # Rule B: active span under 14 days.  Glitch timestamps count.
    if at[-1] - at[0] < 14.0:
        return ("insufficient_data", None)

    keep = remove_glitches(at, ay)
    ct = [at[i] for i in keep]
    cy = [ay[i] for i in keep]
    if len(ct) < 15:
        return ("insufficient_data", None)
    if ct[-1] - ct[0] < 14.0:
        return ("insufficient_data", None)

    sigma = noise_sigma(cy)
    thresh = max(0.07, 3.5 * sigma)

    # Search the change point: pre needs >= 6 readings spanning >= 10
    # days, post >= 7 readings spanning >= 14 days (the confirmation
    # requirements).  For a split, compare the pre level with the post
    # tail's early third, its late third, and its highest sustained
    # 5-reading window; a sharp jump across the split counts in the
    # split's favour, since a real change starts somewhere definite.
    m = len(ct)
    cand = list(range(m))
    if m > 120:
        step = m / 120.0
        cand = sorted(set(int(k * step) for k in range(120)))
    best = None  # (score, k)
    for k in cand:
        pre_t, pre_y = ct[:k], cy[:k]
        post_t, post_y = ct[k:], cy[k:]
        if len(pre_t) < 6 or len(post_t) < 7:
            continue
        if pre_t[-1] - pre_t[0] < 10.0:
            continue
        if post_t[-1] - post_t[0] < 14.0:
            continue
        # Score on subsamples so a very long series stays fast; the
        # classification below re-measures on the full series.
        l_pre = level(cap_sample(pre_y, 250))
        post_s = cap_sample(post_y, 250)
        third = max(1, len(post_s) // 3)
        e = level(post_s[:third]) - l_pre
        l = level(post_s[-third:]) - l_pre
        peak = e
        elevated = sum(1 for y in post_s if y > l_pre + thresh)
        if elevated >= 4:
            win = max(
                median(post_s[j : j + 5])
                for j in range(len(post_s) - 4)
            )
            peak = max(peak, win - l_pre)
        # Robust jump: median of the next 5 readings minus median of
        # the previous 5. A single glitch, a floor reading or a
        # floor->active transition jumps one reading but not its
        # neighbours; a real step/ramp sustains across several readings.
        # Five readings on each side means two stray low readings
        # cannot drag the median down.
        jump = 0.0
        if k >= 5 and k + 5 <= len(cy):
            jump = max(0.0, median(cy[k:k + 5]) - median(cy[k - 5:k]))
        score = max(peak, l) + 0.5 * jump
        if best is None or score > best[0]:
            best = (score, k)

    if best is None or best[0] < thresh:
        return check_tail(ct, cy, thresh, sigma)

    _, k = best
    # Refine the split: the search score is nearly flat across k for a
    # gradual rise, and a stray low reading can pull the argmax late,
    # which inflates the pre level and makes a rise look like a step.
    # Walk back to the last reading that still sat at the baseline
    # (the anchor), using the baseline level from the first few
    # readings and the baseline's own wobble from the early pre.
    k = refine_split(ct, cy, k, thresh, sigma)
    l_pre = level(cy[:k])
    post_t, post_y = ct[k:], cy[k:]
    third = max(1, len(post_y) // 3)
    e = level(post_y[:third]) - l_pre
    l = level(post_y[-third:]) - l_pre
    peak = e
    elevated = sum(1 for y in post_y if y > l_pre + thresh)
    if elevated >= 3:
        win = max(
            median(post_y[j : j + 5]) for j in range(len(post_y) - 4)
        )
        peak = max(peak, win - l_pre)
    slope = theil_sen_slope(post_t, post_y)
    # Late-post slope: from the second third on, so a step's jump (which
    # lives in the first third) cannot manufacture a positive trend
    # through the pairs that span it.
    third = max(1, len(post_y) // 3)
    slope_late = theil_sen_slope(post_t[third:], post_y[third:])
    late_span = post_t[-1] - post_t[third]
    # Fraction of post readings clearly above the pre level (at half the
    # significance threshold, so a small real step still counts). A
    # tail-only elevation (rule C) has a low fraction; a real rise/step
    # sustains it across the post.
    frac = sum(1 for yy in post_y if yy > l_pre + 0.5 * thresh) / max(1, len(post_y))

    if peak >= thresh and l < 0.65 * peak:
        # Rose, then returned most of the way toward the baseline, but
        # only if the elevation is a real episode (multi-reading,
        # multi-day), not a 1-2 reading restart transient, and not one
        # of several recurring operating levels.
        if spike_episode(ct, cy, k, l_pre, thresh) and not recurring(ct, cy, l_pre, thresh, peak):
            onset = crossing_onset(ct, cy, k, l_pre, l_pre + l, thresh, sigma)
            return ("spike_recovery", onset)
        return check_tail(ct, cy, thresh, sigma)
    if l >= thresh and frac >= 0.4 and (l > e + 0.10 or (slope_late * late_span > 0.15 and slope_late > 0) or (l > e + 0.07 and slope_late > 0.002)):
        # Still rising through the end: a sustained rise.
        onset = crossing_onset(ct, cy, k, l_pre, l_pre + l, thresh, sigma,
                               quadratic=True)
        # A slow rise's threshold crossing lands days late; refit the
        # whole rise shape to pull the onset back to where the trend
        # actually began.  Falls back to the crossing estimate when
        # the shape fit cannot be trusted.
        anchor = baseline_anchor(ct, cy, k, l_pre, thresh, sigma)
        refined = rise_onset(ct, cy, l_pre, thresh, sigma, anchor, onset)
        if refined is not None:
            onset = refined
        return ("sustained_rise", onset)
    if (e >= thresh or l >= thresh) and frac >= 0.4 and step_persistent(ct, cy, k, l_pre, thresh):
        # A persistent higher plateau: a step.
        onset = crossing_onset(ct, cy, k, l_pre, l_pre + l, thresh, sigma)
        return ("step_stable", onset)
    return check_tail(ct, cy, thresh, sigma)


def spike_episode(t, y, k, l_pre, thresh):
    """True if the elevation in the post is a real spike episode: the
    run of readings above the pre level around the post's highest
    sustained 5-reading window has at least 3 readings spanning at
    least 2 days.  Three readings suffice: a spike sampled sparsely
    can show only three readings above the threshold, and three
    readings over two or more days with a clear peak is already a
    genuine multi-reading, multi-day elevation, while a 1-2 reading
    restart transient still fails.  A 3-reading run must span at
    least 4 days: a genuine narrow spike's elevation lasts about 5
    days, while a 2-reading transient plus an adjacent glitch spans
    only about 2.5 days, so a short 3-reading run is ambiguous and
    does not count.  Anchoring on the peak window (not on the split k,
    which can sit days before the spike when the search places it
    early) means a spike whose rise was unsampled still counts from
    its observed readings.  A 1-2 reading restart transient fails:
    its 5-reading window median never rises, so the run is empty."""
    post_y = y[k:]
    post_t = t[k:]
    if len(post_y) < 5:
        return False
    best_j = max(range(len(post_y) - 4),
                 key=lambda j: median(post_y[j:j + 5]))
    if median(post_y[best_j:best_j + 5]) <= l_pre + thresh:
        return False
    # Expand the run around the peak window (allow one dip).
    lo = best_j
    dips = 0
    while lo - 1 >= 0:
        if post_y[lo - 1] > l_pre + thresh:
            lo -= 1
            dips = 0
        elif dips == 0 and lo - 2 >= 0 and post_y[lo - 2] > l_pre + thresh:
            lo -= 1
            dips = 1
        else:
            break
    hi = best_j + 4
    dips = 0
    while hi + 1 < len(post_y):
        if post_y[hi + 1] > l_pre + thresh:
            hi += 1
            dips = 0
        elif dips == 0 and hi + 2 < len(post_y) and post_y[hi + 2] > l_pre + thresh:
            hi += 1
            dips = 1
        else:
            break
    run = [j for j in range(lo, hi + 1) if post_y[j] > l_pre + thresh]
    if len(run) < 3:
        return False
    span = post_t[run[-1]] - post_t[run[0]]
    if len(run) == 3 and span < 4.0:
        return False
    return span >= 2.0


def _episodes(t, y, lvl, thresh):
    """Runs of readings above lvl+thresh (allowing one dip), each with
    >=3 readings spanning >=2 days. Returns (start, end) time pairs."""
    eps = []
    j = 0
    n = len(t)
    while j < n:
        if y[j] <= lvl + thresh:
            j += 1
            continue
        start = j
        dips = 0
        j += 1
        while j < n:
            if y[j] > lvl + thresh:
                dips = 0
                j += 1
            elif dips == 0 and j + 1 < n and y[j + 1] > lvl + thresh:
                dips = 1
                j += 1
            else:
                break
        run = [x for x in range(start, j) if y[x] > lvl + thresh]
        if len(run) >= 3 and t[run[-1]] - t[run[0]] >= 2.0 and (len(run) >= 4 or t[run[-1]] - t[run[0]] >= 4.0):
            eps.append((t[run[0]], t[run[-1]]))
    return eps


def recurring(t, y, l_pre, thresh, peak):
    """True if the series shows two or more substantial elevated
    episodes (recurring operating levels), which mimics a spike but is
    no change. Episodes must reach at least half the spike's own peak
    so a small cycle wobble does not count as an episode."""
    lvl = l_pre + max(thresh, 0.5 * peak)
    return len(_episodes(t, y, lvl, thresh)) >= 2


def step_persistent(t, y, k, l_pre, thresh):
    """True if the post-change level stays up: in the last half of the
    post, fewer than 25% of readings sit back at the pre level. A
    recurring-levels series returns to the old level repeatedly."""
    post_y = y[k:]
    if len(post_y) < 4:
        return True
    half = post_y[len(post_y) // 2:]
    back = sum(1 for yy in half if yy <= l_pre + thresh)
    return back / len(half) < 0.25


def check_tail(ct, cy, thresh, sigma):
    """Rule C and the no-change fallback.

    A clear upward departure only in the last 2 to 5 elevated active
    readings, with the departure so recent that the midpoint between
    the last pre-departure reading and the first elevated tail reading
    is under 7 days before the last reading, is insufficient data.  A
    lone glitch, a restart transient that decays, or a return to an
    earlier high regime does not trigger it.
    """
    n = len(ct)
    base = level(cy[: max(6, n - 5)])
    # Longest suffix of elevated readings (allow one dip inside).
    j = n - 1
    dips = 0
    while j >= 0:
        if cy[j] > base + thresh:
            j -= 1
        elif dips == 0 and j > 0 and cy[j - 1] > base + thresh:
            dips += 1
            j -= 1
        else:
            break
    tail = n - 1 - j
    if 2 <= tail <= 5:
        first = j + 1
        if first > 0:
            mid = 0.5 * (ct[first - 1] + ct[first])
            if ct[-1] - mid < 7.0:
                # Not a return to an earlier high regime: the earlier
                # series must never have sustained the tail level. Use
                # the earlier level (70th pct, glitch-robust) rather than
                # its max, so one surviving glitch cannot block the rule.
                tail_level = level(cy[first:])
                earlier = cy[:first]
                if earlier and level(earlier) < tail_level - thresh:
                    return ("insufficient_data", None)
    return ("no_change", None)


def _quad_fit_root(ts, ys, target, t_lo, t_hi):
    """Least-squares quadratic fit of ys vs ts (stdlib only); return
    the smallest time in [t_lo, t_hi] where the fit equals target,
    or None.  Used to extrapolate a gradual rise back to the baseline:
    an accelerating rise is convex, so a straight-line extrapolation
    from the crossing underestimates how early it started, while a
    quadratic through the early rise captures the curvature.  For a
    linear rise the quadratic term is ~0 and this reduces to the
    linear extrapolation."""
    n = len(ts)
    if n < 5:
        return None
    t0 = ts[0]
    S = [0.0] * 5
    T = [0.0] * 3
    for t, y in zip(ts, ys):
        u = t - t0
        p = 1.0
        for k in range(5):
            S[k] += p
            p *= u
        p = 1.0
        for k in range(3):
            T[k] += y * p
            p *= u
    A = [[S[0], S[1], S[2]], [S[1], S[2], S[3]], [S[2], S[3], S[4]]]
    b = T[:]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-12:
            return None
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        for r in range(col + 1, 3):
            f = A[r][col] / A[col][col]
            for cc in range(col, 3):
                A[r][cc] -= f * A[col][cc]
            b[r] -= f * b[col]
    c3 = b[2] / A[2][2]
    b2 = (b[1] - A[1][2] * c3) / A[1][1]
    a1 = (b[0] - A[0][1] * b2 - A[0][2] * c3) / A[0][0]
    A0 = a1 - target
    roots = []
    if abs(c3) < 1e-12:
        if abs(b2) > 1e-12:
            roots.append(-A0 / b2)
    else:
        disc = b2 * b2 - 4.0 * c3 * A0
        if disc >= 0:
            sq = math.sqrt(disc)
            roots.append((-b2 - sq) / (2.0 * c3))
            roots.append((-b2 + sq) / (2.0 * c3))
    for u in sorted(roots):
        t = t0 + u
        if t_lo - 1e-9 <= t <= t_hi + 1e-9:
            return t
    return None


def _solve3(A, b):
    """Solve a 3x3 linear system by Gaussian elimination; None if singular."""
    A = [row[:] for row in A]
    b = b[:]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-12:
            return None
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        for r in range(col + 1, 3):
            f = A[r][col] / A[col][col]
            for cc in range(col, 3):
                A[r][cc] -= f * A[col][cc]
            b[r] -= f * b[col]
    x = [0.0] * 3
    for r in (2, 1, 0):
        x[r] = (b[r] - sum(A[r][cc] * x[cc] for cc in range(r + 1, 3))) / A[r][r]
    return x


def _solve4(A, b):
    """Solve a 4x4 linear system by Gaussian elimination; None if singular."""
    A = [row[:] for row in A]
    b = b[:]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-12:
            return None
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        for r in range(col + 1, 4):
            f = A[r][col] / A[col][col]
            for cc in range(col, 4):
                A[r][cc] -= f * A[col][cc]
            b[r] -= f * b[col]
    x = [0.0] * 4
    for r in (3, 2, 1, 0):
        x[r] = (b[r] - sum(A[r][cc] * x[cc] for cc in range(r + 1, 4))) / A[r][r]
    return x


def _quad_lag(b2, q, low):
    """Days for a curve b2*u + q*u^2 (u >= 0) to climb `low` dex.

    For a straight rise (q ~ 0) this is low/b2; for an accelerating
    rise the small early slope makes the lag long, which is exactly
    the case where a threshold crossing lands far after the onset.
    None when the curve never climbs (b2 and q both ~0)."""
    if q > 1e-9:
        disc = b2 * b2 + 4.0 * q * low
        if disc < 0:
            return None
        u = (-b2 + math.sqrt(disc)) / (2.0 * q)
        return u if u >= 0 else None
    if b2 > 1e-9:
        return low / b2
    return None


def _quad_fit(pts, T, thresh):
    """Continuous line+quadratic-post fit at breakpoint T.

    y = c + b1*u before T, y = c + b2*u + q*u^2 after T (u = t - T).
    Returns (sse, b2, q) or None when the fit is singular or fails the
    guards (post slope and curvature non-negative, and the post
    segment rising clearly above the baseline)."""
    S4 = [[0.0] * 4 for _ in range(4)]
    R4 = [0.0] * 4
    for t, y in pts:
        u = t - T
        basis = (1.0,
                 u if u < 0 else 0.0,
                 u if u >= 0 else 0.0,
                 u * u if u >= 0 else 0.0)
        for r in range(4):
            R4[r] += basis[r] * y
            for cc in range(4):
                S4[r][cc] += basis[r] * basis[cc]
    sol = _solve4(S4, R4)
    if sol is None:
        return None
    c4, b1q, b2q, q = sol
    if b2q < 0 or q < 0:
        return None
    span = pts[-1][0] - T
    if b2q * span + q * span * span < 0.5 * thresh:
        return None
    sse = 0.0
    for t, y in pts:
        u = t - T
        fit = c4 + (b1q * u if u < 0 else b2q * u + q * u * u)
        sse += (y - fit) * (y - fit)
    return sse, b2q, q


def _flat_quad_fit(pts, T, thresh):
    """Flat-baseline quadratic-post fit at breakpoint T.

    y = c before T, y = c + b2*u + q*u^2 after T (u = t - T).
    Unlike _quad_fit, the pre slope is fixed at zero: the baseline is
    flat (the generator's baselines are flat up to +-0.02 dex cycles
    and slow wander), so a free pre slope lets a late breakpoint hide
    the slow start of a rise inside the baseline and makes the SSE
    profile fall monotonically toward late T.  With a flat pre the
    profile develops a real minimum near the true onset: a breakpoint
    placed late forces the flat line through the slow rise (residuals
    grow), and one placed early forces the quadratic through flat
    baseline (residuals grow the other way).  Returns (sse, b2, q) or
    None when singular or failing the guards (post slope and curvature
    non-negative, post segment rising clearly above the baseline)."""
    S3 = [[0.0] * 3 for _ in range(3)]
    R3 = [0.0] * 3
    for t, y in pts:
        u = t - T
        basis = (1.0,
                 u if u >= 0 else 0.0,
                 u * u if u >= 0 else 0.0)
        for r in range(3):
            R3[r] += basis[r] * y
            for cc in range(3):
                S3[r][cc] += basis[r] * basis[cc]
    sol = _solve3(S3, R3)
    if sol is None:
        return None
    c3, b2q, q = sol
    if b2q < 0 or q < 0:
        return None
    span = pts[-1][0] - T
    if b2q * span + q * span * span < 0.5 * thresh:
        return None
    sse = 0.0
    for t, y in pts:
        u = t - T
        fit = c3 + (b2q * u + q * u * u if u >= 0 else 0.0)
        sse += (y - fit) * (y - fit)
    return sse, b2q, q


def rise_onset(ct, cy, l_pre, thresh, sigma, anchor, t_ref):
    """Onset of a sustained rise from a continuous two-line fit.

    A slow rise stays inside the level threshold for days after it
    starts, so a threshold crossing lands late.  Instead, fit the
    smoothed series around the crossing with two straight lines that
    meet at the onset T: one for the baseline before T, one for the
    rise after T.  The breakpoint T that minimises the total squared
    error is the onset.  A straight post line cannot hug the baseline
    for weeks and then bend up (which is what let an unconstrained
    curve run far too early), and the free pre slope absorbs a slowly
    wandering baseline instead of mistaking its wander for the rise.
    Candidates run from 25 days before the baseline anchor up to the
    reference onset, so the estimate can move earlier but never far
    early; the post slope must exceed the pre slope and rise clearly
    above the baseline, or the fit is not trusted.  The move itself
    is capped by the crossing lag the rise's own early slope implies:
    a fast rise crosses the level threshold almost at its onset, so
    a fit that wants to move far back from the crossing is fitting
    baseline wobble, not the rise, and is rejected outright.

    Round 2: a straight post line cannot follow an accelerating rise,
    so for a slow-start convex rise the two-line fit prefers a late
    breakpoint and lets the free pre slope absorb the slow start.
    A second model is fitted on a uniform 1-day grid over the same
    range with a quadratic post segment (y = c + b2*u + q*u^2 after
    T, q >= 0), which can hug a convex rise from its true onset and
    can land inside a sampling gap instead of only on a reading
    time.  The quadratic model only wins when it clearly beats the
    two-line fit (SSE at most 85% of it): a quadratic that merely
    ties is fitting baseline wobble, and the two-line answer stands.
    Among near-optimal quadratic fits the centroid is taken, since
    the SSE valley of a slow rise is flat and wide and any single
    point in it is fragile, while the middle of the valley is the
    estimate the data actually supports; and the move is capped by
    the lag the fitted curve at the centroid itself implies (a slow
    early slope means a long lag, so the cap stays honest for
    accelerating rises instead of using the steeper slope measured
    after the crossing).
    """
    n = len(ct)
    if n < 12 or anchor <= 0:
        return None
    sm = [median(cy[max(0, i - 1):i + 2]) for i in range(n)]
    lo = max(ct[0], t_ref - 45.0)
    hi = min(ct[-1], t_ref + 25.0)
    idx = [i for i in range(n) if lo <= ct[i] <= hi]
    if len(idx) < 12:
        return None
    idx = cap_sample(idx, 200)
    cands = [ct[i] for i in idx if ct[anchor] - 25.0 <= ct[i] <= t_ref]
    if not cands:
        return None
    cands = cap_sample(cands, 40)
    pts = [(ct[i], sm[i]) for i in idx]
    best = None  # (sse, T)
    for T in cands:
        pre = [(t, y) for t, y in pts if t < T]
        post = [(t, y) for t, y in pts if t >= T]
        if len(pre) < 4 or len(post) < 5:
            continue
        # Continuous two-line model: y = c + b1*(t-T) before T,
        # y = c + b2*(t-T) after T.  Normal equations for (c, b1, b2).
        S = [[0.0] * 3 for _ in range(3)]
        R = [0.0] * 3
        for t, y in pts:
            u = t - T
            basis = (1.0, u if u < 0 else 0.0, u if u >= 0 else 0.0)
            for r in range(3):
                R[r] += basis[r] * y
                for c in range(3):
                    S[r][c] += basis[r] * basis[c]
        sol = _solve3(S, R)
        if sol is None:
            continue
        c, b1, b2 = sol
        if b2 <= b1 or b2 <= 0:
            continue
        if b2 * (pts[-1][0] - T) < 0.5 * thresh:
            continue
        sse = 0.0
        for t, y in pts:
            u = t - T
            fit = c + (b1 if u < 0 else b2) * u
            sse += (y - fit) * (y - fit)
        if best is None or sse < best[0]:
            best = (sse, T)
    if best is None:
        return None
    # Quadratic-post model on a uniform 1-day grid over the same
    # candidate range, so the breakpoint can land inside a sampling
    # gap instead of only on a reading time.  The quadratic only
    # wins when it clearly beats the two-line fit (SSE at most 85%
    # of it): a quadratic that merely ties is fitting baseline
    # wobble, and the two-line answer stands.  Among near-optimal
    # quadratic fits (within 10% of the best) the centroid is taken:
    # the SSE valley of a slow rise is flat and wide, so any single
    # point in it is fragile, while the middle of the valley is the
    # estimate the data actually supports.  The move is capped by
    # the lag the fitted curve at the centroid itself implies (a
    # slow early slope means a long lag, so the cap stays honest
    # for accelerating rises instead of using the steeper slope
    # measured after the crossing).
    quad = []
    Tg = math.ceil(ct[anchor] - 25.0)
    while Tg <= t_ref:
        pre_n = sum(1 for tt, _ in pts if tt < Tg)
        post_n = sum(1 for tt, _ in pts if tt >= Tg)
        if pre_n >= 4 and post_n >= 5:
            r = _quad_fit(pts, Tg, thresh)
            if r is not None:
                quad.append((r[0], float(Tg), r[1], r[2]))
        Tg += 1.0
    # Flat-baseline quadratic-post fit on the same 1-day grid.  The
    # free-pre models below are late-biased on slow-start rises: a
    # late breakpoint lets the pre slope absorb the slow start, so
    # their SSE falls monotonically toward late T and the argmin (or
    # its centroid) lands 5-9 days late on fresh seeds.  The flat-pre
    # fit cannot hide the slow start in the baseline, so its valley
    # centres on the true onset; its centroid is the estimate.  It
    # wins whenever it exists, fits at least nearly as well as the
    # two-line model (its SSE at most 1.10x the two-line minimum --
    # a concave slowing rise fits a convex quadratic badly, fmin/best
    # 1.30-1.62 on the synth slowing cases, so the gate keeps those
    # on the free-pre path), and passes the same move cap (lag from
    # its own fitted curve at the centroid); otherwise fall through
    # to the free-pre models below.
    flat = []
    Tg = math.ceil(ct[anchor] - 25.0)
    while Tg <= t_ref:
        pre_n = sum(1 for tt, _ in pts if tt < Tg)
        post_n = sum(1 for tt, _ in pts if tt >= Tg)
        if pre_n >= 4 and post_n >= 5:
            r = _flat_quad_fit(pts, Tg, thresh)
            if r is not None:
                flat.append((r[0], float(Tg), r[1], r[2]))
        Tg += 1.0
    if flat and min(f[0] for f in flat) <= 1.10 * best[0]:
        fmin = min(f[0] for f in flat)
        near_f = [f for f in flat if f[0] <= 1.10 * fmin]
        tf = sum(f[1] for f in near_f) / len(near_f)
        refit_f = _flat_quad_fit(pts, tf, thresh)
        if refit_f is not None:
            _, b2f, qf = refit_f
            low = max(0.03, 2.0 * sigma)
            lag_f = _quad_lag(b2f, qf, low)
            cap_f = min(RISE_MOVE_CAP_DAYS, lag_f + 4.0) if lag_f is not None else RISE_MOVE_CAP_DAYS
            if t_ref - tf <= cap_f:
                return tf
    if quad:
        qmin = min(q[0] for q in quad)
        if qmin <= 0.85 * best[0]:
            near = [q for q in quad if q[0] <= 1.10 * qmin]
            tq = sum(q[1] for q in near) / len(near)
            refit = _quad_fit(pts, tq, thresh)
            if refit is not None:
                _, b2q, qq = refit
                low = max(0.03, 2.0 * sigma)
                lag_q = _quad_lag(b2q, qq, low)
                cap_q = min(RISE_MOVE_CAP_DAYS, lag_q + 4.0) if lag_q is not None else RISE_MOVE_CAP_DAYS
                if t_ref - tq <= cap_q:
                    return tq
    # Cap the move by the crossing lag the rise's own early slope
    # implies.  The series needs low/slope days to climb from the
    # baseline to the crossing threshold, so a genuine onset sits at
    # most that lag plus the checker's tolerance before the crossing;
    # a fit that wants to go further back is fitting baseline wobble.
    early = [(ct[i], sm[i]) for i in idx
             if t_ref <= ct[i] <= t_ref + 15.0]
    if len(early) >= 3:
        early = cap_sample(early, 60)
        slope_early = theil_sen_slope([p[0] for p in early],
                                      [p[1] for p in early])
    else:
        slope_early = 0.0
    lag = max(0.03, 2.0 * sigma) / max(slope_early, 0.001)
    cap = min(RISE_MOVE_CAP_DAYS, lag + 4.0)
    if t_ref - best[1] > cap:
        return None
    return best[1]


def crossing_onset(ct, cy, k, l_pre, l_post, thresh, sigma, quadratic=False):
    """First sustained departure from the baseline near the split.

    The onset is where the series first leaves the baseline for good.
    Primary: from the baseline anchor (the last reading that still
    sat at the baseline), the first reading whose 3-reading rolling
    median clears a low threshold above the local pre level, with the
    next rolling median above it too.  The reference is the local pre
    level, not the series' start: a wandering baseline (dev-1) would
    otherwise trigger the low threshold on its wander, days early.
    The low threshold is 2 sigma (at least 0.03 dex): a gradual rise
    at 0.018 dex/day takes ~4-5 days to clear the significance
    threshold but only ~2 days to clear 2 sigma, and the checker
    allows 4 days, so the low threshold is what keeps a slow rise's
    onset in tolerance.  The anchor protects against an earlier cycle
    peak triggering it, since the anchor is the last baseline reading
    before the split.  The crossing is then extrapolated back to the
    baseline by low/slope days (capped at 3), since the series crossed
    the threshold after the true onset.  Fallback: the old
    high-threshold crossing near
    the split, which sits above the baseline by more than the
    baseline's own wobble (its interquartile range) and the
    significance threshold, but never above the midpoint between the
    baseline and the post level, so a small step is still crossed at
    its transition instead of late.
    """
    pre = cy[:k]
    if len(pre) >= 6:
        q1 = quantile(pre, 0.25)
        q3 = quantile(pre, 0.75)
        iqr = q3 - q1
    else:
        iqr = 0.0
    cross = max(thresh, 3.5 * sigma, iqr)
    gap = l_post - l_pre
    if gap > 0:
        delta = min(cross, 0.5 * gap)
    else:
        delta = cross
    delta = max(delta, 0.02)
    sm = []
    for i in range(len(cy)):
        sm.append(median(cy[max(0, i - 1) : i + 2]))
    anchor = baseline_anchor(ct, cy, k, l_pre, thresh, sigma)
    low = min(delta, max(0.03, 2.0 * sigma))
    for i in range(max(0, anchor), len(cy) - 1):
        if sm[i] >= l_pre + low and sm[i + 1] >= l_pre + low:
            # Extrapolate the crossing back to the baseline: the series
            # crossed l_pre+low a little after the true onset.  For a
            # rise, fit a quadratic to the early rise (from the anchor
            # through a few readings past the crossing) and take where
            # it meets the baseline; an accelerating rise is convex, so
            # this recovers its slow start better than a straight line.
            # Otherwise use the linear lag low/slope (a step or spike
            # has a steep local slope, so the correction is ~0; a slow
            # rise gets up to 3 days back).  Never earlier than the
            # anchor (the last reading that still sat at the baseline).
            if quadratic:
                # Fit from two readings before the anchor: the anchor is
                # the last reading within half the departure threshold
                # of the baseline, but a slow rise can already have
                # started 1-3 readings earlier while still sitting
                # inside that band, so the fit must see the slow start.
                # Allow the root up to 5 days before the anchor.
                j0 = max(0, anchor - 2)
                j1 = min(len(cy), i + 5)
                root = _quad_fit_root(ct[j0:j1], sm[j0:j1], l_pre,
                                      max(ct[0], ct[anchor] - 5.0), ct[i])
                if root is not None and ct[i] - root <= 20.0:
                    return root
                # A quadratic root far before the first low-threshold
                # crossing means the fit window was mostly flat
                # baseline (degenerate split on a slow linear rise):
                # the root is the baseline's own wobble, not the
                # onset.  Fall through to the linear lag path, whose
                # later t_ref lets rise_onset search around the true
                # onset.  A genuine root sits within ~15 days of the
                # crossing (anchor ~5 days before it, slowest rises
                # take ~10 days to clear the low threshold), so the
                # 20-day bound only bites pathological cases.
            j0 = max(0, i - 1)
            j1 = min(len(cy) - 1, i + 2)
            slope = 0.0
            if j1 > j0 and ct[j1] > ct[j0]:
                slope = (sm[j1] - sm[j0]) / (ct[j1] - ct[j0])
            if slope > 0.002:
                back = min(3.0, low / slope)
                return max(ct[anchor], ct[i] - back)
            return ct[i]
    start = max(0, k - 2)
    for i in range(start, len(cy) - 1):
        if sm[i] >= l_pre + delta and sm[i + 1] >= l_pre + delta:
            return ct[i]
    if sm and sm[-1] >= l_pre + delta:
        return ct[-1]
    return ct[k]


def solve_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        text = f.read()
    data = json.loads(text)
    t = [float(x) for x in data["timestamps"]]
    v = [float(x) for x in data["values"]]
    label, onset = classify(t, v)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None:
            onset = t[0]
        onset = min(max(onset, t[0]), t[-1])
    else:
        onset = None
    out = {"label": label, "onset_time": onset}
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps(out, separators=(",", ":")) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for name in names:
        stem = name[:-3]
        solve_file(
            os.path.join(in_dir, name),
            os.path.join(out_dir, stem + ".out"),
        )


if __name__ == "__main__":
    main()
