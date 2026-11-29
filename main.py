"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} per .in file in
MAKEFUN_INPUT_DIR (default /input) and writes {"label", "onset_time"} per
matching .out file in MAKEFUN_OUTPUT_DIR (default /output).
Standard library only; deterministic; no network.
"""
import json
import math
import os

CHANGE = ("sustained_rise", "step_stable", "spike_recovery")
LN14 = math.log(1.4)
LN25 = math.log(2.5)


def med(a):
    b = sorted(a)
    n = len(b)
    return b[n // 2] if n % 2 else 0.5 * (b[n // 2 - 1] + b[n // 2])


def pct(a, q):
    b = sorted(a)
    if not b:
        return 0.0
    i = q * (len(b) - 1)
    lo = int(i)
    hi = min(lo + 1, len(b) - 1)
    return b[lo] + (b[hi] - b[lo]) * (i - lo)


def runs_of(mask):
    out = []
    i, c = 0, len(mask)
    while i < c:
        if mask[i]:
            j = i
            while j + 1 < c and mask[j + 1]:
                j += 1
            out.append([i, j])
            i = j + 1
        else:
            i += 1
    merged = []
    for r in out:
        if merged and r[0] - merged[-1][1] <= 2:
            merged[-1][1] = r[1]
        else:
            merged.append(r)
    return merged


def changepoint(tt, ss):
    """Best flat-pre + linear-post breakpoint; returns (idx, pre, end, slope)."""
    m = len(tt)
    Pt = [0.0] * (m + 1)
    Ps = [0.0] * (m + 1)
    Pt2 = [0.0] * (m + 1)
    Pts = [0.0] * (m + 1)
    Ps2 = [0.0] * (m + 1)
    for i in range(m):
        Pt[i + 1] = Pt[i] + tt[i]
        Ps[i + 1] = Ps[i] + ss[i]
        Pt2[i + 1] = Pt2[i] + tt[i] * tt[i]
        Pts[i + 1] = Pts[i] + tt[i] * ss[i]
        Ps2[i + 1] = Ps2[i] + ss[i] * ss[i]

    def sse(b):
        n1 = b
        s1 = Ps[b]
        sse1 = Ps2[b] - s1 * s1 / n1 if n1 else 0.0
        n2 = m - b
        st = Pt[m] - Pt[b]
        ssx = Ps[m] - Ps[b]
        stt = Pt2[m] - Pt2[b]
        sts = Pts[m] - Pts[b]
        ss2 = Ps2[m] - Ps2[b]
        den = n2 * stt - st * st
        if den <= 0 or n2 < 2:
            slope, icept = 0.0, ssx / n2
        else:
            slope = (n2 * sts - st * ssx) / den
            icept = (ssx - slope * st) / n2
        sse2 = (ss2 - 2.0 * icept * ssx - 2.0 * slope * sts
                + n2 * icept * icept + 2.0 * slope * icept * st
                + slope * slope * stt)
        return sse1 + sse2, slope, icept

    step = max(1, m // 400)
    best = None
    b = 6
    while b <= m - 7:
        e, _, _ = sse(b)
        if best is None or e < best[0]:
            best = (e, b)
        b += step
    _, b0 = best
    for b in range(max(6, b0 - 2 * step), min(m - 7, b0 + 2 * step) + 1):
        e, _, _ = sse(b)
        if e < best[0]:
            best = (e, b)
    _, b = best
    _, slope, icept = sse(b)
    pre = Ps[b] / b if b else ss[0]
    return b, pre, icept + slope * tt[-1], slope


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    y = [math.log(x) for x in v]

    # ---- inactive floor: lowest cluster separated by a large log gap.
    order = sorted(range(n), key=lambda i: y[i])
    ys = [y[i] for i in order]
    bg, bk = 0.0, -1
    for k in range(n - 1):
        if k + 1 > 0.8 * n:
            break
        g = ys[k + 1] - ys[k]
        if g > bg:
            bg, bk = g, k
    floor = [False] * n
    if bk >= 0 and bg >= LN14:
        low, high = order[:bk + 1], order[bk + 1:]
        spread = ys[bk] - ys[0]
        t_first_high = min(t[i] for i in high)
        recur = any(t[i] > t_first_high for i in low)
        ratio = med([y[i] for i in high]) - med([y[i] for i in low])
        if spread >= LN25 or (recur and ratio >= LN25):
            for i in low:
                floor[i] = True

    # ---- active readings (floor excluded; glitches kept for rules A/B).
    act = [i for i in range(n) if not floor[i]]
    if len(act) < 15 or t[act[-1]] - t[act[0]] < 14.0:
        return "insufficient_data", None
    at = [t[i] for i in act]
    ay = [y[i] for i in act]
    m = len(act)

    # ---- isolated glitches: far from the rolling median of active log values.
    gl = [False] * m
    for i in range(m):
        lo = max(0, i - 4)
        hi = min(m, i + 5)
        w = sorted(ay[lo:i] + ay[i + 1:hi])
        if w and abs(ay[i] - med(w)) > LN25:
            gl[i] = True
    ci = [j for j in range(m) if not gl[j]]
    if len(ci) < 8:
        return "insufficient_data", None
    ct = [at[j] for j in ci]
    cy = [ay[j] for j in ci]
    c = len(ci)

    # ---- narrow rolling-median curve (log space) and noise scale.
    S = [med(cy[max(0, i - 5):min(c, i + 6)]) for i in range(c)]
    sig = 1.4826 * med([abs(cy[i] - S[i]) for i in range(c)])
    sig_s = 0.35 * sig
    dlo = max(0.12, 4.0 * sig_s)
    dhi = max(0.20, 5.0 * sig_s)
    K = max(6, min(15, c // 6))
    B0 = pct(S[:max(K, c // 4)], 0.25)  # low quantile: resists transients
    Bend = med(S[-K:])

    # ---- wide curve: 2-day bins, rolling median over ~21 days (kills cycles).
    bw = 2.0
    bins = {}
    for i in range(c):
        bins.setdefault(int((ct[i] - ct[0]) // bw), []).append(i)
    bt, bs = [], []
    for k in sorted(bins):
        idx = bins[k]
        bt.append(med([ct[i] for i in idx]))
        bs.append(med([cy[i] for i in idx]))
    nb = len(bt)
    S2 = [med(bs[max(0, j - 5):min(nb, j + 6)]) for j in range(nb)]

    def confirm(onset):
        pre = [i for i in range(m) if at[i] < onset]
        post = [i for i in range(m) if at[i] >= onset]
        if len(pre) < 6 or len(post) < 7:
            return False
        if at[pre[-1]] - at[pre[0]] < 10.0:
            return False
        if at[post[-1]] - onset < 14.0:
            return False
        return True

    def abrupt(i0):
        # S climbs by >= dlo within some 3-day window around i0
        lo = i0
        while lo > 0 and ct[i0] - ct[lo - 1] <= 3.0:
            lo -= 1
        hi = i0
        while hi + 1 < c and ct[hi + 1] - ct[i0] <= 3.0:
            hi += 1
        return max(S[lo:hi + 1]) - min(S[lo:hi + 1]) >= dlo

    def first_run(pre_level):
        for (i0, j0) in runs_of([s > pre_level + dlo for s in S]):
            if j0 - i0 + 1 >= 4 and ct[j0] - ct[i0] >= 2.0:
                if max(S[i0:j0 + 1]) > pre_level + dhi or abrupt(i0):
                    return i0
        return None

    def shape(i0, pre_level):
        """step / rise / spike for a departure starting at clean index i0."""
        post = S[i0:]
        top = sorted(post)[-5:]
        mx = max(post)
        high = pre_level + 0.5 * (mx - pre_level)
        peak = None
        k = i0
        while k < c:
            if S[k] > high:
                j = k
                while j + 1 < c and S[j + 1] > high:
                    j += 1
                if j - k + 1 >= 4 and ct[j] - ct[k] >= 2.0:
                    p = med(S[k:j + 1])
                    peak = p if peak is None or p > peak else peak
                k = j + 1
            else:
                k += 1
        if peak is None:
            peak = med(top)
        span = ct[-1] - ct[i0]
        lo_t = ct[i0] + 0.8 * span
        end = med([S[q] for q in range(i0, c) if ct[q] >= lo_t] or [S[-1]])
        if end - pre_level < 0.45 * (peak - pre_level):
            return "spike_recovery"
        if span <= 0:
            return "step_stable"
        lvl90 = pre_level + 0.9 * (Bend - pre_level)
        t90 = None
        for q in range(i0, c):
            if S[q] >= lvl90:
                t90 = ct[q]
                break
        if t90 is None:
            return "step_stable"
        if (t90 - ct[i0]) / span > 0.4:
            return "sustained_rise"
        l1 = med([S[q] for q in range(i0, c)
                  if t90 <= ct[q] <= t90 + 0.2 * (ct[-1] - t90)] or [S[-1]])
        l2 = med([S[q] for q in range(i0, c)
                  if ct[q] >= ct[-1] - 0.2 * (ct[-1] - t90)] or [S[-1]])
        return "sustained_rise" if l2 - l1 > 0.15 else "step_stable"

    def cross_near(level, anchor):
        """Interpolated crossing of level on S nearest to anchor time."""
        best = None
        for q in range(1, c):
            if (S[q - 1] - level) * (S[q] - level) <= 0 and S[q] != S[q - 1]:
                f = (level - S[q - 1]) / (S[q] - S[q - 1])
                tt = ct[q - 1] + f * (ct[q] - ct[q - 1])
                if best is None or abs(tt - anchor) < abs(best - anchor):
                    best = tt
        return best

    def walkback(i0, pre_level):
        local = pct(S[max(0, i0 - 10):i0], 0.75) if i0 > 0 else pre_level
        dl = max(0.03, 1.5 * sig_s)
        lvl = local + dl
        j = i0
        while j > 0 and S[j - 1] > lvl:
            j -= 1
        if j == 0:
            return ct[i0]
        s0, s1 = S[j - 1], S[j]
        if s1 <= s0:
            return ct[j]
        f = (lvl - s0) / (s1 - s0)
        f = 0.0 if f < 0.0 else (1.0 if f > 1.0 else f)
        return ct[j - 1] + f * (ct[j] - ct[j - 1])

    total = Bend - B0
    fit_time = None
    pre_level = B0
    if total >= dlo and nb >= 13:
        b, pre_level, end_level, slope = changepoint(bt, S2)
        fit_time = bt[b]
        if end_level - pre_level >= dlo and (
                end_level - pre_level >= dhi or abrupt(
                    min(range(c), key=lambda q: abs(ct[q] - fit_time)))):
            i0 = first_run(pre_level)
            if i0 is not None:
                kind = shape(i0, pre_level)
                if kind == "spike_recovery":
                    onset = walkback(i0, pre_level)
                elif kind == "sustained_rise":
                    lvl = B0 + 0.15 * (Bend - B0)
                    onset = cross_near(lvl, fit_time)
                    if onset is None:
                        onset = ct[i0]
                else:
                    lvl = B0 + 0.5 * (Bend - B0)
                    onset = cross_near(lvl, fit_time)
                    if onset is None:
                        onset = ct[i0]
                if confirm(onset):
                    return kind, onset
                return "insufficient_data", None

    # ---- bump path: a spike whose end level sits near the baseline.
    i0 = first_run(B0)
    if i0 is not None:
        rec = any(S[q] <= B0 + dlo for q in range(i0, c))
        if rec:
            onset = walkback(i0, B0)
            if confirm(onset):
                return "spike_recovery", onset

    # ---- rule C: a clear upward departure only at the very end, 2-5 readings.
    tail = []
    i = c - 1
    while i >= 0 and cy[i] > B0 + dhi:
        tail.append(i)
        i -= 1
    tail.reverse()
    if 2 <= len(tail) <= 5:
        first_e = ct[tail[0]]
        pre_act = [a for a in at if a < first_e]
        if pre_act:
            mid = 0.5 * (pre_act[-1] + first_e)
            if t[-1] - mid < 7.0:
                tmed = med([cy[q] for q in tail])
                decaying = cy[tail[-1]] < tmed - 0.15
                ret = False
                for a in range(0, max(0, i - 3)):
                    w = S[a:a + 5]
                    if len(w) == 5 and abs(med(w) - tmed) < 0.15:
                        ret = True
                        break
                if not decaying and not ret:
                    return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        try:
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "no_change", None
        if label in CHANGE:
            if onset is None:
                onset = data["timestamps"][0]
            onset = min(max(onset, data["timestamps"][0]),
                        data["timestamps"][-1])
            onset = round(float(onset), 4)
        else:
            onset = None
        out = json.dumps({"label": label, "onset_time": onset},
                         separators=(",", ":")) + "\n"
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(out)


if __name__ == "__main__":
    main()
