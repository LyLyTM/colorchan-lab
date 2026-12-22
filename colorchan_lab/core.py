"""Exact laboratory for coloring-channel capacity (arXiv:2612.29650).

Definitions reconstructed from the abstract (the full-text link did not
open when this lab was built):

* Alphabet of ``q`` letters.  A family of ``t`` coloring channels is a
  list of subsets ``S_i`` of the alphabet, each of size ``k``.  A
  transmitted sequence is seen through the ``t`` projections that keep
  only the letters of ``S_i`` (in order) and delete the rest.
* The *pairs graph* has the letters as vertices; ``{a, b}`` is an edge
  when some channel contains both letters.  Two adjacent letters in a
  sequence can be swapped without changing any projection iff they are
  non-adjacent in the pairs graph, so distinguishable outputs are the
  traces of the trace monoid whose dependence graph is the pairs graph.
* If ``I_G(x) = sum_j i_j x^j`` is the independence polynomial of the
  pairs graph (``i_j`` = number of independent sets of size ``j``), the
  number ``a_n`` of distinguishable outputs of length ``n`` (over the
  letters that occur in some channel) satisfies

      a_n = sum_{j>=1} (-1)^(j+1) i_j a_{n-j},

  i.e. the generating function is ``1 / I_G(-z)``.  The growth rate
  ``lam`` (capacity ``log2(lam)`` bits per letter) is ``1 / r`` where
  ``r`` is the smallest positive root of ``I_G(-z)``.

Everything is exact: integer independence coefficients, ``Fraction``
polynomial arithmetic, Sturm sequences for root isolation and exact
comparison of growth rates.  Floats appear only as display/search
approximations, never in a verification.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
import random

# ----------------------------------------------------------------------
# Pairs graph and independence polynomial
# ----------------------------------------------------------------------


def pairs_adjacency(q, channels):
    """Adjacency bitmasks of the pairs graph of a channel family."""
    adj = [0] * q
    for chan in channels:
        for a, b in combinations(sorted(chan), 2):
            adj[a] |= 1 << b
            adj[b] |= 1 << a
    return adj


def pairs_edges(q, channels):
    adj = pairs_adjacency(q, channels)
    return tuple(
        (a, b) for a in range(q) for b in range(a + 1, q) if adj[a] >> b & 1
    )


def independence_coeffs(q, adj):
    """Coefficients of the independence polynomial, by branch recursion.

    ``I(G) = I(G - v) + x * I(G - v - N(v))`` memoised on vertex masks;
    fast for the sparse pairs graphs of channel families.  For
    ``q <= 10`` a subset DP over masks is faster in census loops.
    """
    if q <= 10:
        coeffs = [0] * (q + 1)
        independent = bytearray(1 << q)
        independent[0] = 1
        coeffs[0] = 1
        for mask in range(1, 1 << q):
            low = mask & -mask
            v = low.bit_length() - 1
            rest = mask ^ low
            if independent[rest] and not (adj[v] & rest):
                independent[mask] = 1
                coeffs[bin(mask).count("1")] += 1
        while len(coeffs) > 1 and coeffs[-1] == 0:
            coeffs.pop()
        return tuple(coeffs)

    @lru_cache(maxsize=None)
    def rec(mask):
        if mask == 0:
            return (1,)
        # branch on a highest-degree vertex of the induced subgraph
        best_v, best_d = -1, -1
        m = mask
        while m:
            v = (m & -m).bit_length() - 1
            d = bin(adj[v] & mask).count("1")
            if d > best_d:
                best_v, best_d = v, d
            m &= m - 1
        v = best_v
        without = rec(mask & ~(1 << v))
        withv = rec(mask & ~(1 << v) & ~adj[v])
        out = list(without) + [0] * max(0, len(withv) + 1 - len(without))
        for i, c in enumerate(withv):
            out[i + 1] += c
        return tuple(out)

    return rec((1 << q) - 1)


def family_coeffs(q, channels):
    """Independence coefficients of the pairs graph of a family."""
    return independence_coeffs(q, pairs_adjacency(q, channels))


def used_letters(channels):
    used = set()
    for chan in channels:
        used.update(chan)
    return sorted(used)


def trace_coeffs(q, channels):
    """Independence coefficients restricted to letters in some channel.

    Letters in no channel are deleted by every projection.  They
    multiply the full independence polynomial by ``(1 + x)`` each and
    never change the smallest positive root of ``I(-z)`` (that factor
    contributes the root ``z = 1``), so growth rates may be computed
    from either polynomial.  Output counts differ by convention:
    restricted coefficients count sequences over used letters, full
    coefficients count sequences over the whole alphabet (unused
    letters only shorten projections, giving partial sums).
    """
    used = used_letters(channels)
    remap = {v: i for i, v in enumerate(used)}
    sub = [tuple(sorted(remap[v] for v in chan)) for chan in channels]
    return family_coeffs(len(used), sub)


# ----------------------------------------------------------------------
# Exact polynomial arithmetic over Fraction (coeffs low -> high)
# ----------------------------------------------------------------------


def _trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return tuple(p)


def poly_eval(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_deriv(p):
    if len(p) <= 1:
        return (Fraction(0),)
    return _trim([Fraction(i) * p[i] for i in range(1, len(p))])


def poly_divmod(a, b):
    a = [Fraction(c) for c in a]
    b = [Fraction(c) for c in b]
    if all(c == 0 for c in b):
        raise ZeroDivisionError("polynomial division by zero")
    quot = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(c != 0 for c in a):
        coeff = a[-1] / b[-1]
        pos = len(a) - len(b)
        quot[pos] = coeff
        for i in range(len(b)):
            a[pos + i] -= coeff * b[i]
        a = list(_trim(a))
        if len(a) == 1 and a[0] == 0:
            break
    return _trim(quot), _trim(a)


def poly_gcd(a, b):
    a = _trim([Fraction(c) for c in a])
    b = _trim([Fraction(c) for c in b])
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod(a, b)
        a, b = b, r
    if a[-1] != 0:
        a = tuple(c / a[-1] for c in a)
    return a


def _sturm_sequence(p):
    p = _trim([Fraction(c) for c in p])
    # squarefree part first so every root is simple
    g = poly_gcd(p, poly_deriv(p))
    if len(g) > 1:
        p, _ = poly_divmod(p, g)
    seq = [p, poly_deriv(p)]
    while True:
        _, r = poly_divmod(seq[-2], seq[-1])
        r = _trim([-c for c in r])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(r)
        if len(r) == 1:
            break
    return seq


def _variations(seq, x):
    signs = []
    for p in seq:
        v = poly_eval(p, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def count_roots(p, a, b):
    """Number of distinct roots of ``p`` in the interval ``(a, b]``."""
    seq = _sturm_sequence(p)
    return _variations(seq, Fraction(a)) - _variations(seq, Fraction(b))


def alternating_poly(coeffs):
    """``I(-z)`` for independence coefficients ``coeffs``."""
    return tuple(Fraction(((-1) ** j) * c) for j, c in enumerate(coeffs))


def isolate_first_root(p, eps=Fraction(1, 2**50)):
    """Bracket ``(lo, hi]`` of width ``<= eps`` for the smallest
    positive root of ``p``, assuming ``p(0) > 0`` and a root in
    ``(0, 1]``.  Invariant: no root in ``(0, lo]``, a root in
    ``(0, hi]`` (Sturm counts, exact)."""
    lo, hi = Fraction(0), Fraction(1)
    if count_roots(p, 0, 1) == 0:
        raise ValueError("no root in (0, 1]")
    while hi - lo > eps:
        mid = (lo + hi) / 2
        if count_roots(p, 0, mid) >= 1:
            hi = mid
        else:
            lo = mid
    return lo, hi


def compare_first_roots(p, q):
    """Exact sign of ``r_p - r_q`` for smallest positive roots.

    Isolating intervals decide unless they overlap; overlapping
    intervals with a common root are resolved through ``gcd(p, q)``:
    the first roots coincide iff the first root of the gcd is the
    first root of both (no root of either lies before it).
    """
    eps = Fraction(1, 2**40)
    for _ in range(12):
        lo_p, hi_p = isolate_first_root(p, eps)
        lo_q, hi_q = isolate_first_root(q, eps)
        if hi_p <= lo_q:
            return -1
        if hi_q <= lo_p:
            return 1
        g = poly_gcd(p, q)
        if len(g) > 1:
            lo_g, hi_g = isolate_first_root(g, eps)
            # first root of p (resp. q) equals first root of g iff no
            # root lies in (0, lo_g] while one lies in (0, hi_g]
            p_eq = count_roots(p, 0, lo_g) == 0 and count_roots(p, 0, hi_g) >= 1
            q_eq = count_roots(q, 0, lo_g) == 0 and count_roots(q, 0, hi_g) >= 1
            if p_eq and q_eq:
                return 0
            if p_eq and not q_eq:
                # r_p = r_g; r_q is either before lo_g or after hi_g
                return 1 if count_roots(q, 0, lo_g) >= 1 else -1
            if q_eq and not p_eq:
                return -1 if count_roots(p, 0, lo_g) >= 1 else 1
        eps /= 2**40
    raise ArithmeticError("root comparison did not resolve")


def compare_growth(coeffs_a, coeffs_b):
    """Exact sign of ``lam_a - lam_b`` (growth rates).  Larger growth
    means smaller first root of ``I(-z)``."""
    return -compare_first_roots(
        alternating_poly(coeffs_a), alternating_poly(coeffs_b)
    )


def growth_bracket(coeffs, eps=Fraction(1, 2**50)):
    """Exact bracket ``(lo, hi)`` with ``lo < lam <= hi``... in fact
    ``1/hi_r <= lam < 1/lo_r`` for the root bracket ``(lo_r, hi_r]``;
    returned as ``(Fraction, Fraction)`` lower/upper bounds."""
    lo_r, hi_r = isolate_first_root(alternating_poly(coeffs), eps)
    return Fraction(1, 1) / hi_r, Fraction(1, 1) / lo_r


def growth_float(coeffs):
    """Float approximation of the growth rate (display/search only)."""
    lo, hi = growth_bracket(coeffs, Fraction(1, 2**40))
    return float((lo + hi) / 2)


def _growth_float_fast(coeffs):
    """Float bisection on the sign of I(-z) (search heuristic only;
    the first sign change from z=0 brackets the first root)."""

    def f(z):
        acc = 0.0
        for j in range(len(coeffs) - 1, -1, -1):
            acc = acc * z + ((-1) ** j) * coeffs[j]
        return acc

    prev = 0.0
    lo = hi = None
    for i in range(1, 4001):
        z = i / 4000
        if f(z) <= 0:
            lo, hi = prev, z
            break
        prev = z
    if lo is None:
        return 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 2.0 / (lo + hi)


# ----------------------------------------------------------------------
# Trace / output counting: recurrence vs brute force
# ----------------------------------------------------------------------


def trace_counts(coeffs, n_max):
    """``a_n`` for n = 0..n_max from ``1 / I(-z)`` (exact integers)."""
    a = [0] * (n_max + 1)
    a[0] = 1
    for n in range(1, n_max + 1):
        total = 0
        for j in range(1, min(n, len(coeffs) - 1) + 1):
            total += ((-1) ** (j + 1)) * coeffs[j] * a[n - j]
        a[n] = total
    return a


def brute_output_count(q, channels, n):
    """Distinct projection tuples over all length-``n`` sequences."""
    chan_sets = [frozenset(c) for c in channels]
    seen = set()
    for seq in product(range(q), repeat=n):
        seen.add(
            tuple(tuple(x for x in seq if x in s) for s in chan_sets)
        )
    return len(seen)


def brute_trace_classes(q, channels, n):
    """Equivalence classes of length-``n`` sequences under swapping
    adjacent letters that share no channel (union-find, exact)."""
    adj = pairs_adjacency(q, channels)
    seqs = list(product(range(q), repeat=n))
    index = {s: i for i, s in enumerate(seqs)}
    parent = list(range(len(seqs)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for s in seqs:
        for i in range(n - 1):
            a, b = s[i], s[i + 1]
            if a != b and not (adj[a] >> b & 1):
                t = s[:i] + (b, a) + s[i + 2:]
                ra, rb = find(index[s]), find(index[t])
                if ra != rb:
                    parent[ra] = rb
    return len({find(i) for i in range(len(seqs))})


# ----------------------------------------------------------------------
# Structured families
# ----------------------------------------------------------------------


def sunflower(t, k):
    """Core of size 1, ``t`` disjoint petals of size ``k-1``."""
    channels = []
    nxt = 1
    for _ in range(t):
        channels.append(tuple([0] + list(range(nxt, nxt + k - 1))))
        nxt += k - 1
    return nxt, channels


def sunflower_coeffs(t, k):
    """Closed form: ``I(x) = x + (1 + (k-1) x)^t`` (no unused letters).

    Independent sets either contain the core (then nothing else, since
    the core is adjacent to every petal letter) or choose at most one
    letter from each petal clique.
    """
    from math import comb

    coeffs = [comb(t, j) * (k - 1) ** j for j in range(t + 1)]
    coeffs[1] += 1
    return tuple(coeffs)


def book(t, k, core):
    """Common core of ``core`` letters, disjoint petals of ``k-core``."""
    channels = []
    nxt = core
    for _ in range(t):
        channels.append(
            tuple(list(range(core)) + list(range(nxt, nxt + k - core)))
        )
        nxt += k - core
    return nxt, channels


def cycle_family(q):
    """Channels = edges of the cycle C_q (t = q, k = 2)."""
    return q, [tuple(sorted((i, (i + 1) % q))) for i in range(q)]


def path_family(q):
    return q, [(i, i + 1) for i in range(q - 1)]


def path_coeffs(q):
    """Independence coefficients of the path P_q (Fibonacci DP)."""
    if q == 0:
        return (1,)
    prev2, prev1 = (1,), (1, 1)  # P_0, P_1
    if q == 1:
        return prev1
    for _ in range(2, q + 1):
        out = list(prev1) + [0] * max(0, len(prev2) + 1 - len(prev1))
        for i, c in enumerate(prev2):
            out[i + 1] += c
        prev2, prev1 = prev1, tuple(out)
    return prev1


def cycle_coeffs(q):
    """Independence coefficients of the cycle C_q:
    ``I(C_q) = I(P_{q-1}) + x * I(P_{q-3})`` (vertex 0 out / in)."""
    a = path_coeffs(q - 1)
    b = path_coeffs(q - 3)
    out = list(a) + [0] * max(0, len(b) + 1 - len(a))
    for i, c in enumerate(b):
        out[i + 1] += c
    return tuple(out)


def matching_family(t):
    return 2 * t, [(2 * i, 2 * i + 1) for i in range(t)]


def fano_family():
    lines = [
        (0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6),
        (4, 5, 0), (5, 6, 1), (6, 0, 2),
    ]
    return 7, [tuple(sorted(s)) for s in lines]


def cyclic_family(q, starts, k):
    return q, [
        tuple(sorted((s + i) % q for i in range(k))) for s in starts
    ]


# ----------------------------------------------------------------------
# Census and search
# ----------------------------------------------------------------------


def census(q, t, k):
    """All families of ``t`` distinct ``k``-subsets of a ``q``-alphabet,
    grouped by independence coefficients of the pairs graph.

    Returns a list of ``(coeffs, count, example_family)`` sorted by
    exact growth rate, best first.
    """
    groups = {}
    subsets = list(combinations(range(q), k))
    for channels in combinations(subsets, t):
        coeffs = family_coeffs(q, channels)
        entry = groups.get(coeffs)
        if entry is None:
            groups[coeffs] = [1, channels]
        else:
            entry[0] += 1
    ranked = sorted(
        groups.items(),
        key=lambda kv: _GrowthKey(kv[0]),
        reverse=True,
    )
    return [(coeffs, cnt, ex) for coeffs, (cnt, ex) in ranked]


class _GrowthKey:
    """Sort key comparing growth rates exactly (Fraction brackets
    first, exact root comparison only when brackets overlap)."""

    __slots__ = ("coeffs", "lo", "hi")

    def __init__(self, coeffs):
        self.coeffs = coeffs
        self.lo, self.hi = growth_bracket(coeffs, Fraction(1, 2**45))

    def __lt__(self, other):
        if self.hi <= other.lo:
            return True
        if other.hi <= self.lo:
            return False
        return compare_growth(self.coeffs, other.coeffs) < 0

    def __eq__(self, other):
        return compare_growth(self.coeffs, other.coeffs) == 0


def canonical_family(q, channels):
    """Canonical form under alphabet permutations (q <= 8)."""
    best = None
    for perm in permutations(range(q)):
        image = tuple(
            sorted(tuple(sorted(perm[v] for v in chan)) for chan in channels)
        )
        if best is None or image < best:
            best = image
    return best


def top_orbits(q, t, k):
    """Orbits (under alphabet permutations) of optimal families in the
    census, with the number of labelled families in each orbit."""
    ranked = census(q, t, k)
    best_coeffs = ranked[0][0]
    # collect every optimal family again (census grouped by coeffs;
    # distinct coeffs can share the same growth rate)
    optimal = [
        coeffs
        for coeffs, _, _ in ranked
        if compare_growth(coeffs, best_coeffs) == 0
    ]
    orbits = {}
    subsets = list(combinations(range(q), k))
    for channels in combinations(subsets, t):
        if family_coeffs(q, channels) in optimal:
            canon = canonical_family(q, channels)
            orbits[canon] = orbits.get(canon, 0) + 1
    return ranked, orbits


def local_search(t, k, q, iters=2000, seed=1):
    """Deterministic hill climbing over families (float guide; the
    result is meant to be re-checked exactly by the caller)."""
    rng = random.Random(seed)
    channels = [tuple(sorted(rng.sample(range(q), k))) for _ in range(t)]

    def value(ch):
        return _growth_float_fast(family_coeffs(q, ch))

    cur = value(channels)
    for _ in range(iters):
        i = rng.randrange(t)
        chan = list(channels[i])
        j = rng.randrange(k)
        new = rng.randrange(q)
        if new in chan:
            continue
        chan[j] = new
        cand = channels[:i] + [tuple(sorted(chan))] + channels[i + 1:]
        v = value(cand)
        if v > cur + 1e-12:
            channels, cur = cand, v
    return cur, channels
