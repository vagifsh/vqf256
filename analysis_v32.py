"""VQF-256 cəbri dərəcə və diferensial analiz (sabit parametrlərlə nüvə)."""
import random, sys, json

def make_params(rng, p, d, rounds):
    out = []
    for _ in range(rounds):
        while True:
            n = [rng.randrange(p) for _ in range(d)]
            nn = sum(v * v for v in n) % p
            if nn: break
        sh = [(rng.randrange(p), rng.randrange(p), rng.randrange(p)) for _ in range(d)]
        k = [rng.randrange(p) for _ in range(d)]
        out.append((n, pow(nn, p - 2, p), sh, k))
    return out

def enc(x, prm, p):
    d = len(x)
    for n, ni, sh, k in prm:
        t = 2 * sum(a * b for a, b in zip(n, x)) * ni % p
        x = [(xi - t * v) % p for xi, v in zip(x, n)]
        for i, (a, b, c) in enumerate(sh):
            xj = x[(i + 1) % d]
            x[i] = (x[i] + a * xj * xj + b * xj + c) % p
        x = [(u + v) % p for u, v in zip(x, k)]
    return x

def uni_degree(vals, p):
    """F_p üzərində f-in (bütün p nöqtədə verilmiş) dərəcəsi: c_j = -Σ f(x)·x^(p-1-j)."""
    for j in range(p - 1, 0, -1):
        s = sum(f * pow(x, p - 1 - j, p) for x, f in enumerate(vals)) % p
        if s: return j
    return 0

def degree_experiment(p=257, d=18, max_r=10, trials=4, seed=1):
    rng = random.Random(seed)
    res = {}
    for R in range(1, max_r + 1):
        degs = []
        for _ in range(trials):
            prm = make_params(rng, p, d, R)
            base = [rng.randrange(p) for _ in range(d)]
            var = rng.randrange(d)
            outs = []
            for v in range(p):
                x = list(base); x[var] = v
                outs.append(enc(x, prm, p))
            for k in range(0, d, 3):  # 6 çıxış koordinatı
                degs.append(uni_degree([o[k] for o in outs], p))
        res[R] = (min(degs), max(degs))
        print(f"raund {R:2d}: univariant dərəcə min={min(degs)} max={max(degs)}", flush=True)
    return res

def differential_experiment(p=17, d=3, max_r=5, trials=3, seed=2):
    rng = random.Random(seed)
    N = p ** d
    pts = [[(i // p ** j) % p for j in range(d)] for i in range(N)]
    idx = lambda v: sum(c * p ** j for j, c in enumerate(v))
    res = {}
    for R in range(1, max_r + 1):
        worst = 0
        for _ in range(trials):
            prm = make_params(rng, p, d, R)
            table = [idx(enc(x, prm, p)) for x in pts]
            for _ in range(20):  # 20 təsadüfi giriş fərqi
                delta = [rng.randrange(p) for _ in range(d)]
                if not any(delta): continue
                cnt = {}
                for i, x in enumerate(pts):
                    y = [(a + b) % p for a, b in zip(x, delta)]
                    a, b = pts[table[i]], pts[table[idx(y)]]
                    od = idx([(u - v) % p for u, v in zip(b, a)])
                    cnt[od] = cnt.get(od, 0) + 1
                worst = max(worst, max(cnt.values()))
        res[R] = worst
        print(f"raund {R}: max diferensial sayı {worst}/{N}  (DP = 2^{__import__('math').log2(worst / N):.1f})", flush=True)
    # təsadüfi permutasiya ilə müqayisə
    rp = list(range(N)); worst = 0
    for _ in range(trials * 20):
        rng.shuffle(rp)
        delta = [rng.randrange(1, p)] + [rng.randrange(p) for _ in range(d - 1)]
        cnt = {}
        for i, x in enumerate(pts):
            y = idx([(a + b) % p for a, b in zip(x, delta)])
            a, b = pts[rp[i]], pts[rp[y]]
            od = idx([(u - v) % p for u, v in zip(b, a)])
            cnt[od] = cnt.get(od, 0) + 1
        worst = max(worst, max(cnt.values()))
    res["random"] = worst
    print(f"təsadüfi permutasiya: max {worst}/{N}", flush=True)
    return res

if __name__ == "__main__":
    out = {"degree": degree_experiment(), "diff": differential_experiment()}
    json.dump(out, open("analysis_results.json", "w"), indent=1)
