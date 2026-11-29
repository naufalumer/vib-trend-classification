import json, math, os, statistics as st

L = math.log

def med(a):
    return st.median(a)

def solve(t, v):
    n = len(t)
    y = [L(x) for x in v]
    # --- floor (inactive) readings: local rule OR global+run rule ---
    loc = []
    for i in range(n):
        a = max(0, i - 7); b = min(n, i + 8)
        s = sorted(y[a:b])
        loc.append(s[int(0.8 * (len(s) - 1))])
    sy = sorted(y)
    g90 = sy[int(0.9 * (n - 1))]
    low = [y[i] < g90 - L(8) for i in range(n)]
    run = [False] * n
    i = 0
    while i < n:
        if low[i]:
            j = i
            while j < n and low[j]:
                j += 1
            if j - i >= 2:
                for k in range(i, j):
                    run[k] = True
            i = j
        else:
            i += 1
    # isolated non-low reading flanked by floor readings = glitched floor
    for i in range(1, n - 1):
        if not low[i] and low[i - 1] and low[i + 1]:
            run[i] = True
    at, ay = [], []
    for i in range(n):
        if y[i] < loc[i] - L(8) or run[i]:
            continue
        at.append(t[i]); ay.append(y[i])
    m = len(at)
    if m < 15 or at[-1] - at[0] < 14:
        return "insufficient_data", None
    # --- level series: 80th pct of nearest 21 active readings ---
    u = []
    for i in range(m):
        a = min(max(0, i - 10), max(0, m - 21)); b = min(m, a + 21)
        s = sorted(ay[a:b])
        u.append(s[int(0.8 * (len(s) - 1))])
    early = med(u[:max(5, m // 10)])
    late = med(u[-max(5, m // 5):])

    def classify(k):
        pm = med(u[max(0, k - 20):k]) if k > 0 else u[0]
        j = None
        for i in range(max(0, k - 3), m):
            if ay[i] > pm + L(1.16):
                j = i
                break
        if j is None:
            j = k
        i = j
        while i > 0 and ay[i - 1] > pm + L(1.16):
            i -= 1
        j = i
        onset = (at[j - 1] + at[j]) / 2 if j > 0 else at[0]
        if j < 6 or at[j - 1] - at[0] < 10 or m - j < 7 or at[-1] - at[j] < 14:
            return None
        el = [at[q] for q in range(j, m) if at[q] <= at[j] + 10 and ay[q] > pm + L(1.15)]
        if len(el) < 6 or el[-1] - el[0] < 2:
            return None
        post = u[j:]
        peak = max(med(post[q:q + 5]) for q in range(max(1, len(post) - 4)))
        elev = [at[j + q] for q in range(len(post)) if post[q] > late + L(1.15)]
        espan = (elev[-1] - elev[0]) if elev else 0
        if (peak >= pm + L(1.4) and late <= pm + L(1.35)
                and peak - late >= L(1.3) and len(elev) >= 4 and espan >= 2):
            return "spike_recovery", onset
        if abs(late - pm) < L(1.12):
            return "no_change", None
        # rise vs step: is the level still climbing in the last stretch?
        # line fit over the last 25% of post-onset readings (log level vs time)
        nn = len(post)
        q0 = max(0, nn - max(5, nn // 4))
        xs = at[j + q0:j + nn]
        ys = post[q0:]
        xm = sum(xs) / len(xs)
        ym = sum(ys) / len(ys)
        den = sum((x - xm) ** 2 for x in xs)
        slope = sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / den if den else 0.0
        gain = slope * (xs[-1] - xs[0]) if len(xs) > 1 else 0.0
        t0, t1 = at[j], at[-1]
        mid = [z for tt, z in zip(at, u) if t0 + 0.55 * (t1 - t0) <= tt <= t0 + 0.85 * (t1 - t0)]
        midlev = med(mid) if mid else late
        if gain > L(1.08) or late > midlev + L(1.06):
            return "sustained_rise", onset
        return "step_stable", onset

    for i in range(m):
        pre = u[max(0, i - 25):i]
        if len(pre) < 10 or u[i] <= med(pre) + L(1.14):
            continue
        nxt = u[i + 1:i + 9]
        if len(nxt) >= 4 and med(nxt) > med(pre) + L(1.10):
            r = classify(i)
            if r is not None:
                return r
    if late >= early + L(1.25):
        for i in range(m):
            if u[i] > early + L(1.10) and len(u[i + 1:i + 9]) >= 4 and med(u[i + 1:i + 9]) > early + L(1.10):
                r = classify(i)
                if r is not None:
                    return r
    pre = med(u[max(0, m - 21):max(1, m - 6)])
    tail = [i for i in range(max(0, m - 6), m) if ay[i] > pre + L(1.2)]
    if len(tail) >= 2 and ay[-1] > pre + L(1.2):
        return "insufficient_data", None
    return "no_change", None

def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for fn in os.listdir(ind):
        if not fn.endswith(".in"):
            continue
        with open(os.path.join(ind, fn)) as f:
            d = json.load(f)
        lab, on = solve(d["timestamps"], d["values"])
        os.makedirs(outd, exist_ok=True)
        with open(os.path.join(outd, fn[:-3] + ".out"), "w") as f:
            f.write(json.dumps({"label": lab, "onset_time": on}) + "\n")

if __name__ == "__main__":
    main()
