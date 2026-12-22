"""Benchmark / evidence tables for colorchan-lab (arXiv:2612.29650).

Run:  python3 benchmarks/bench_colorchan.py
Exact comparisons use Fraction/Sturm machinery from the core module;
floats are printed approximations only.
"""

import sys
import time
from decimal import Decimal, getcontext
from itertools import combinations
from math import log, log2
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from colorchan_lab.core import (
    book,
    growth_bracket,
    brute_output_count,
    brute_trace_classes,
    census,
    compare_growth,
    cycle_family,
    fano_family,
    family_coeffs,
    growth_float,
    independence_coeffs,
    local_search,
    matching_family,
    pairs_edges,
    path_family,
    sunflower,
    sunflower_coeffs,
    top_orbits,
    trace_coeffs,
    trace_counts,
)
from colorchan_lab.core import _growth_float_fast


def lam(coeffs):
    return _growth_float_fast(coeffs)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Trace recurrence vs brute-force outputs/classes")
    for name, (q, ch) in [
        ("sunflower t=3,k=3", sunflower(3, 3)),
        ("cycle C5 channels", cycle_family(5)),
        ("book t=3,k=3,core=2", book(3, 3, 2)),
        ("matching t=3", matching_family(3)),
    ]:
        coeffs = trace_coeffs(q, ch)
        counts = trace_counts(coeffs, 7)
        brute = [brute_output_count(q, ch, n) for n in range(8)]
        classes = [brute_trace_classes(q, ch, n) for n in range(7)]
        print(name, "coeffs", coeffs, "a_n", counts,
              "outputs match:", counts == brute,
              "classes match:", classes == counts[:7])

    table("2. Sunflower growth lambda(t,k), capacity log2 lambda")
    for k in (2, 3, 4, 5):
        row = []
        for t in (2, 3, 4, 5, 6, 8, 10, 16, 32):
            v = lam(sunflower_coeffs(t, k))
            row.append(f"t={t}:{v:.4f}/{log2(v):.3f}b")
        print(f"k={k}", " ".join(row))

    table("3. Census t=3,k=2 (star vs triangle vs disjoint edge)")
    for q in (4, 5, 6):
        ranked = census(q, 3, 2)
        print(f"q={q}", [(c, round(lam(cf), 6), ex) for cf, c, ex in ranked[:3]],
              "coeff groups:", len(ranked))

    table("4. Census t=3,k=3 by alphabet size q")
    for q in (5, 6, 7, 8):
        ranked = census(q, 3, 3)
        print(f"q={q}", [(c, round(lam(cf), 6), ex) for cf, c, ex in ranked[:3]],
              "coeff groups:", len(ranked))

    table("5. Census t=3,k=4 by alphabet size q")
    for q in (6, 7, 8):
        ranked = census(q, 3, 4)
        print(f"q={q}", [(c, round(lam(cf), 6), ex) for cf, c, ex in ranked[:3]],
              "coeff groups:", len(ranked),
              "sunflower(q=10) lambda:", round(lam(sunflower_coeffs(3, 4)), 6))

    table("6. Census k=2, q=t+1: star unique optimal")
    for t in (3, 4, 5, 6):
        ranked, orbits = top_orbits(t + 1, t, 2)
        print(f"t={t} q={t+1} top count={ranked[0][1]} orbits={len(orbits)} "
              f"lambda={lam(ranked[0][0]):.6f} runner-up={lam(ranked[1][0]):.6f} "
              f"(count {ranked[1][1]}) coeff groups={len(ranked)}")

    table("7. Census t=4,k=3, q=6,7 (alphabet too small for sunflower q=9)")
    for q in (6, 7):
        ranked, orbits = top_orbits(q, 4, 3)
        print(f"q={q}", [(c, round(lam(cf), 6), ex) for cf, c, ex in ranked[:3]],
              "top orbits:", len(orbits), list(orbits.values()))

    table("8. Optimal orbits: uniqueness checks")
    for (q, t, k) in [(7, 3, 3), (6, 3, 3), (5, 3, 3), (6, 4, 3), (6, 3, 4)]:
        ranked, orbits = top_orbits(q, t, k)
        print(f"q={q} t={t} k={k} lambda={lam(ranked[0][0]):.6f} "
              f"labelled optimal={ranked[0][1]} orbits={len(orbits)} "
              f"sizes={sorted(orbits.values())} example={ranked[0][2]}")

    table("9. Sunflower single-letter moves (exact comparison)")
    for (t, k) in [(3, 3), (4, 3), (5, 3), (6, 3), (3, 4), (4, 4), (5, 4)]:
        q, ch = sunflower(t, k)
        base = family_coeffs(q, ch)
        cache = {}
        worse = tie = better = 0
        for i in range(t):
            for j in range(k):
                for new in range(q):
                    if new in ch[i]:
                        continue
                    cand = list(ch)
                    chan = list(ch[i])
                    chan[j] = new
                    cand[i] = tuple(sorted(chan))
                    cf = family_coeffs(q, cand)
                    if cf not in cache:
                        cache[cf] = compare_growth(cf, base)
                    c = cache[cf]
                    worse += c < 0
                    tie += c == 0
                    better += c > 0
        print(f"t={t} k={k} q={q} moves worse/tie/better={worse}/{tie}/{better} "
              f"distinct move coeffs={len(cache)}")

    table("10. Local search from random families vs sunflower")
    for k in (3, 4):
        for t in (4, 6, 8, 12):
            q, _ = sunflower(t, k)
            sun = sunflower_coeffs(t, k)
            best = max(
                (local_search(t, k, q, iters=1200, seed=s) for s in range(3)),
                key=lambda x: x[0],
            )
            verdict = compare_growth(family_coeffs(q, best[1]), sun)
            print(f"k={k} t={t} q={q} sunflower={lam(sun):.6f} "
                  f"best local={best[0]:.6f} exact verdict={verdict}")

    table("11. Structured competitors at fixed t,k")
    for (t, k) in [(7, 3), (12, 3), (6, 4)]:
        sun = lam(sunflower_coeffs(t, k))
        bk2 = lam(family_coeffs(*book(t, k, 2)))
        bk3 = lam(family_coeffs(*book(t, k, 3))) if k > 3 else float("nan")
        print(f"t={t} k={k} sunflower={sun:.6f} book core2={bk2:.6f} "
              f"book core3={bk3:.6f}")
    q, ch = fano_family()
    print("Fano t=7,k=3,q=7 pairs edges:", len(pairs_edges(q, ch)),
          "lambda:", lam(family_coeffs(q, ch)),
          "sunflower t=7,k=3 (q=15):", round(lam(sunflower_coeffs(7, 3)), 6))
    print("matching t=6 lambda (exact bracket):",
          [round(float(x), 6) for x in growth_bracket(family_coeffs(*matching_family(6)))],
          "path q=13 lambda:", round(lam(family_coeffs(*path_family(13))), 6))

    table("12. Cycle channels C_q: lambda increases to 4")
    getcontext().prec = 60

    def cycle_lambda_decimal(q):
        from colorchan_lab.core import cycle_coeffs

        coeffs = cycle_coeffs(q)

        def f(z):
            acc = Decimal(0)
            for j in range(len(coeffs) - 1, -1, -1):
                acc = acc * z + Decimal(((-1) ** j) * coeffs[j])
            return acc

        # I_Cq(-1/4) = 2^(1-q) > 0 and lambda < 4, so the first root
        # lies right of 1/4; scan for the first sign change.
        lo = hi = None
        prev_z, prev_f = Decimal(0), f(Decimal(0))
        for i in range(1, 2001):
            z = Decimal(i) / 2000
            fz = f(z)
            if prev_f > 0 and fz <= 0:
                lo, hi = prev_z, z
                break
            prev_z, prev_f = z, fz
        assert lo is not None
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        return float(2 / (lo + hi))

    for q in (3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100):
        print(f"C{q} lambda={cycle_lambda_decimal(q):.6f}")

    table("13. Complete pairs graph: lambda = q (PBD-type families)")
    examples = [
        ("q=6,k=4,t=3 pairwise core-2", 6, [(0, 1, 2, 3), (0, 1, 4, 5), (2, 3, 4, 5)]),
        ("Fano q=7,k=3,t=7",) + fano_family(),
        ("affine plane q=9,k=3,t=12", 9,
         [tuple(sorted((a, b, c))) for a in range(3) for b in range(3)
          for c in []]),
    ]
    # affine plane of order 3: lines of F3^2
    pts = [(x, y) for x in range(3) for y in range(3)]
    lines = []
    for a in range(3):
        for b in range(3):
            lines.append(tuple(sorted(pts.index((x, (a * x + b) % 3)) for x in range(3))))
    for b in range(3):
        lines.append(tuple(sorted(pts.index((b, y)) for y in range(3))))
    examples[2] = ("affine plane q=9,k=3,t=12", 9, lines)
    for name, q, ch in examples:
        cf = family_coeffs(q, ch)
        print(name, "pairs edges:", len(pairs_edges(q, ch)), "/", q * (q - 1) // 2,
              "coeffs:", cf, "lambda:", lam(cf))

    table("14. Covered-pairs bound: best lambda per edge count, all graphs q=6")
    edges = list(combinations(range(6), 2))
    best = {}
    lam_cache = {}
    for mask in range(1 << 15):
        adj = [0] * 6
        e = bin(mask).count("1")
        for i, (a, b) in enumerate(edges):
            if mask >> i & 1:
                adj[a] |= 1 << b
                adj[b] |= 1 << a
        cf = independence_coeffs(6, adj)
        if cf not in lam_cache:
            lam_cache[cf] = lam(cf)
        v = lam_cache[cf]
        if e not in best or v > best[e][0] + 1e-12:
            best[e] = (v, cf, 1)
        elif abs(v - best[e][0]) <= 1e-12:
            best[e] = (best[e][0], best[e][1], best[e][2] + 1)
    for e in sorted(best):
        v, cf, ties = best[e]
        exact = growth_float(cf)  # exact Sturm bracket; float scan
        # misreads multiple roots (e=0, matching-like graphs)
        print(f"edges={e} max lambda={exact:.6f} coeffs={cf} labelled ties~{ties}")

    table("15. Sunflower asymptotics: lambda*log(lambda)/((k-1)t) -> 1")
    for k in (2, 3, 4):
        row = []
        for t in (8, 16, 32, 64, 128, 256):
            v = lam(sunflower_coeffs(t, k))
            row.append(f"t={t}:{v * log(v) / ((k - 1) * t):.4f}")
        print(f"k={k}", " ".join(row))

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
