"""Finite, exact checks of T7. Run with python3 -IB check.py."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


counts = Counter()


def check(name, condition, *details):
    if not condition:
        raise AssertionError((name, *details))
    counts[name] += 1


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mv(a, x):
    return tuple(dot(row, x) for row in a)


def diag_product(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))  # symmetric matrices


def add(a, b, sign=1):
    return tuple(tuple(x + sign*y for x, y in zip(r, s)) for r, s in zip(a, b))


def vsub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def scale(a, v):
    return tuple(tuple(v*x for x in row) for row in a)


def outer(x):
    return tuple(tuple(a*b for b in x) for a in x)


def principal(a, ids):
    return tuple(tuple(a[i][j] for j in ids) for i in ids)


def basis(a):
    """Select a maximum invertible principal submatrix of a PSD matrix."""
    schur = [list(row) for row in a]
    rest = list(range(len(a)))
    ids = []
    while rest:
        i = rest.pop(0)
        p = schur[i][i]
        if p == 0:
            assert all(schur[i][j] == 0 for j in rest)
            continue
        assert p > 0
        ids.append(i)
        for j in rest:
            for k in rest:
                schur[j][k] -= schur[j][i] * schur[i][k] / p
    return tuple(ids)


def inverse(a):
    n = len(a)
    rows = [list(row) + [Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        p = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[p] = rows[p], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                t = rows[j][i]
                rows[j] = [x-t*y for x, y in zip(rows[j], rows[i])]
    return tuple(tuple(row[n:]) for row in rows)


def quad_min(a):
    d = len(a)-1
    ids = basis(tuple(row[:d] for row in a[:d]))
    c = tuple(a[i][d] for i in ids)
    z = [Q(0)] * d
    for i, value in zip(ids, mv(inverse(principal(a, ids)), c)):
        z[i] = -value
    return (a[d][d] + dot(tuple(row[d] for row in a[:d]), z))/2, tuple(z)


def cost(a, b):
    return quad_min(add(a, b))[0]


def psi(a, b):
    total = add(a, b)
    ids = basis(total)
    return diag_product(principal(add(a, b, -1), ids), inverse(principal(total, ids)))


def xi(a, b):
    ids = range(len(a)-1)
    return psi(principal(a, ids), principal(b, ids)) + psi(a, b)


def band(a, b):
    value = xi(a, b)
    radius = 2*len(a)-1
    assert -radius <= value <= radius
    # Linear scan over fixed-dimensional, half-open bands. Include the last endpoint.
    for k in range(4*radius):
        if value < -radius + Q(k+1, 2):
            return k
    assert value == radius
    return 4*radius-1


def observation(phi, y, w=1):
    return tuple(map(Q, phi)), Q(y), Q(w)


def cumulative(d, groups):
    out = [tuple((Q(0),)*(d+1) for _ in range(d+1))]
    for rows in groups:
        a = out[-1]
        for phi, y, w in rows:
            a = add(a, scale(outer(phi + (-y,)), 2*w))
        out.append(a)
    return out


def residual(rows, z):
    return sum(w*(y-dot(phi, z))**2 for phi, y, w in rows)


def oracle(rows, d):
    """Project the raw response vector in observation space by weighted Gram–Schmidt."""
    weights = [w for _, _, w in rows]
    y = tuple(y for _, y, _ in rows)

    def inner(a, b):
        return sum(w*x*z for w, x, z in zip(weights, a, b))

    orthogonal = []
    for k in range(d):
        v = tuple(phi[k] for phi, _, _ in rows)
        for u, norm in orthogonal:
            t = inner(u, v)/norm
            v = tuple(x-t*z for x, z in zip(v, u))
        norm = inner(v, v)
        if norm:
            orthogonal.append((v, norm))
    for u, norm in orthogonal:
        t = inner(u, y)/norm
        y = tuple(x-t*z for x, z in zip(y, u))
    return inner(y, y)


@dataclass
class State:
    value: Q
    center: tuple
    inv: tuple
    trace: Q
    norm: Q


class Base:
    def __init__(self, a, b):
        self.a, self.b = a, b
        d = len(a)-1
        self.ids = basis(principal(add(a, b), range(d)))
        self.s = principal(add(a, b), self.ids)
        self.value, z = quad_min(add(a, b))
        self.z = tuple(z[i] for i in self.ids)
        self.aug_ids = self.ids + (d,)

    def state(self, a, ref):
        delta = principal(add(a, ref, -1), self.aug_ids)
        d = principal(delta, range(len(self.ids)))
        z1 = self.z + (Q(1),)
        shifted = mv(delta, z1)
        p = inverse(add(d, scale(self.s, Q(1, 2))))
        r = tuple(-x for x in mv(p, shifted[:-1]))
        val = (dot(z1, shifted) + dot(shifted[:-1], r))/2
        return State(val, r, p, diag_product(self.s, p), dot(r, mv(self.s, r)))


def small(s, t):
    return -s.trace + (s.value/t if t else 0)


def big(s, t, tau):
    gamma = s.value + tau
    return -9*s.trace - (2*(t+s.norm)/gamma if gamma else 0)


def step(eps):
    eta = Q(1)
    while 16800*eta**2 > eps:
        eta /= 2
    return eta


def bucket(x, eta):
    """Binary search grid endpoints without rounding or applying floor to a real."""
    lo, hi = 0, 1
    while hi*eta <= x:
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*eta <= x:
            lo = mid
        else:
            hi = mid
    return lo


@dataclass
class Record:
    l: int
    r: int  # exclusive
    start: int
    end: int  # inclusive, updated as columns arrive
    band: int
    mode: str


class Box:
    def __init__(self, left, h, rec, eta):
        self.left, self.rec, self.eta = left, rec, eta
        self.base = Base(left[rec.l], h)
        self.t = 7*self.base.value
        if self.base.value == 0:
            rec.mode = "zero"
            return
        rec.mode = "right" if cost(left[rec.r-1], h) <= 8*self.base.value else "left"
        self.origin_l = self.left_coordinate(left[rec.l])
        self.origin_r = self.right_coordinate(h)

    def left_coordinate(self, a):
        s = self.base.state(a, self.base.a)
        return small(s, self.t) if self.rec.mode == "right" else big(s, self.t, self.t)

    def right_coordinate(self, b):
        s = self.base.state(b, self.base.b)
        return big(s, self.t, self.t) if self.rec.mode == "right" else small(s, self.t)

    def correction(self, a, b):
        if self.rec.mode == "right":
            s = self.base.state(b, self.base.b)
        else:
            s = self.base.state(a, self.base.a)
        return 1200*self.eta**2*(s.value+self.t)


class LiveBox(Box):
    def __init__(self, left, h, rec, eta, u):
        super().__init__(left, h, rec, eta)
        self.u = u
        if rec.mode == "zero":
            self.best = min((u[i], i) for i in range(rec.l, rec.r))
            return
        self.groups = []
        for i in range(rec.l, rec.r):
            coord = self.left_coordinate(left[i])-self.origin_l
            k = bucket(coord, eta)
            if not self.groups or self.groups[-1][0] != k:
                self.groups.append((k, []))
            self.groups[-1][1].append(i)
        self.right_group = None

    def arrive(self, h):
        if self.rec.mode == "zero":
            return self.best
        k = bucket(self.right_coordinate(h)-self.origin_r, self.eta)
        if k != self.right_group:
            assert self.right_group is None or k > self.right_group
            self.right_group = k
            self.saved = []
            for _, indices in self.groups:
                candidates = []
                for i in indices:
                    value = self.u[i]+cost(self.left[i], h)
                    if self.rec.mode == "left":
                        value += self.correction(self.left[i], h)
                    candidates.append((value, i))
                anchor = indices[0]
                self.saved.append((anchor, cost(self.left[anchor], h), min(candidates)))
            counts["検索で生成した右ブロック"] += 1
        common = self.correction(None, h) if self.rec.mode == "right" else 0
        return min((v + cost(self.left[a], h) - anchor_cost + common, i)
                   for a, anchor_cost, (v, i) in self.saved)


def cover(left, h, cutoff):
    def visit(l, r):
        if r-l <= cutoff:
            yield l, r, None
            return
        first, last = band(left[l], h), band(left[r-1], h)
        if first == last:
            yield l, r, first
        else:
            mid = (l+r)//2
            yield from visit(l, mid)
            yield from visit(mid, r)

    return visit(0, len(left))


def search(left, right, u, eps, cutoff=0):
    """Stream columns. Retain flat box records separately for offline verification."""
    records, outputs = [], []
    active = {}
    eta = step(eps)
    for j, h in enumerate(right):
        now, answers = {}, []
        for l, r, k in cover(left, h, cutoff):
            if k is None:
                answers.append(min((u[i]+cost(left[i], h), i) for i in range(l, r)))
                counts["打切り節点での直接評価成分"] += r-l
                continue
            key = l, r, k
            if key not in active:
                record = Record(l, r, j, j, k, "")
                records.append(record)
                now[key] = LiveBox(left, h, record, eta, u)
                counts["活動箱の向き " + record.mode] += 1
            else:
                now[key] = active[key]
                now[key].rec.end = j
                counts["活動箱の継続"] += 1
            answers.append(now[key].arrive(h))
        outputs.append(min(answers))
        active = now
    return outputs, records


def first_in_group(coordinate, lo, index, eta):
    start = bucket(coordinate(index), eta)*eta
    hi = index
    while lo < hi:
        m = (lo+hi)//2
        if coordinate(m) >= start:
            hi = m
        else:
            lo = m+1
    return lo


def reconstruct(left, right, records, i, j, eps, cutoff):
    """Read one term using only the input and the records, without live group data."""
    l, r = 0, len(left)
    while r-l > cutoff and band(left[l], right[j]) != band(left[r-1], right[j]):
        mid = (l+r)//2
        if i < mid:
            r = mid
        else:
            l = mid
    if r-l <= cutoff:
        return cost(left[i], right[j])
    key = l, r, band(left[l], right[j])
    [rec] = [rec for rec in records[key] if rec.start <= j <= rec.end]
    if rec.mode == "zero":
        return Q(0)
    eta = step(eps)
    box = Box(left, right[rec.start], Record(l, r, rec.start, rec.end, rec.band, ""), eta)
    assert rec.mode == box.rec.mode
    i0 = first_in_group(lambda k: box.left_coordinate(left[k])-box.origin_l, l, i, eta)
    j0 = first_in_group(lambda k: box.right_coordinate(right[k])-box.origin_r, rec.start, j, eta)
    return (cost(left[i], right[j0]) + cost(left[i0], right[j]) - cost(left[i0], right[j0])
            + box.correction(left[i], right[j]))


def audit_box(left, right, matrix, t, tau, base, label):
    """Check (13), (15), (26), (32), and (44) against independent cell costs."""
    ls = [base.state(a, base.a) for a in left]
    rs = [base.state(b, base.b) for b in right]
    assert all(s.value <= t for s in ls) and all(t <= s.value+tau for s in rs)
    for states in (ls, rs):
        for a, b in combinations(states, 2):
            dr = vsub(b.center, a.center)
            p = add(a.inv, b.inv, -1)
            inequality = add(scale(p, 2*(b.value-a.value)), outer(dr), -1)
            basis(inequality)
            check("中心移動の半正定値評価 (15)", a.value <= b.value and a.trace >= b.trace, label)
    for a, b in combinations(rs, 2):
        gamma = b.value+tau
        q = a.trace-b.trace
        h = q+((t+b.norm)*(b.value-a.value)/gamma**2 if gamma else 0)
        w = big(b, t, tau)-big(a, t, tau)
        check("右重みと加法上界 (26)", 0 <= h <= w, label)
        if a.value+tau == 0:
            counts["右重みの零分母端点"] += 1
    hsum = Q(0)
    for a, b in zip(rs, rs[1:]):
        g = b.value+tau
        hsum += a.trace-b.trace + ((t+b.norm)*(b.value-a.value)/g**2 if g else 0)
    r = len(base.ids)
    check("重みの総和 (23),(27)", 0 <= hsum <= big(rs[-1], t, tau)-big(rs[0], t, tau)
          <= 18*r+10 and 0 <= small(ls[-1], t)-small(ls[0], t) <= 2*r+1, label)
    vs = {}
    for i, j in product(range(len(ls)), range(len(rs))):
        a, b = ls[i], rs[j]
        dr = vsub(a.center, b.center)
        v = mv(inverse(add(a.inv, b.inv)), dr)
        vs[i, j] = v
        check("平方完成と独立な区間費用 (13)", matrix[i][j] ==
              base.value+a.value+b.value+dot(dr, v)/2, label, i, j)
    for (i, k), (j, l) in product(combinations(range(len(ls)), 2), combinations(range(len(rs)), 2)):
        a, b, c, d = ls[i], ls[k], rs[j], rs[l]
        gamma = d.value+tau
        h = c.trace-d.trace + ((t+d.norm)*(d.value-c.value)/gamma**2 if gamma else 0)
        ell = small(b, t)-small(a, t)
        mixed = matrix[k][l]-matrix[k][j]-matrix[i][l]+matrix[i][j]
        dr, p = vsub(b.center, a.center), add(b.inv, a.inv, -1)
        x, y, z, w = vs[i, j], vs[k, j], vs[i, l], vs[k, l]
        rhs = dot(vsub(w, y), vsub(dr, mv(p, z))) + dot(vsub(z, x), vsub(dr, mv(p, y)))
        check("独立費用の四隅恒等式 (32)", 2*mixed == rhs, label, i, k, j, l)
        check("混合差の1156評価 (44)", abs(mixed) <= 1156*gamma*ell*h, label, i, k, j, l)
        if mixed:
            counts["非零の混合差"] += 1


def audit_search(label, d, left_groups, right_groups, eps, cutoff=0):
    left, right = cumulative(d, left_groups), cumulative(d, right_groups)
    raw_l = [sum(left_groups[:i], []) for i in range(len(left))]
    raw_r = [sum(right_groups[:j], []) for j in range(len(right))]
    truth = [[oracle(a+b, d) for b in raw_r] for a in raw_l]
    u = [Q((i*11)%7-5, 3) for i in range(len(left))]
    u2 = [Q((i*31)%12-15, 5) for i in range(len(left))]
    answers, records = search(left, right, u, eps, cutoff)
    answers2, records2 = search(left, right, u2, eps, cutoff)
    check("ポテンシャル非依存の活動記録", records == records2, label)
    record_index = defaultdict(list)
    for rec in records:
        record_index[rec.l, rec.r, rec.band].append(rec)
    check("一節点・一帯の活動は高々二回", all(len(v) <= 2 for v in record_index.values()), label)
    for j, h in enumerate(right):
        column = []
        for i, a in enumerate(left):
            m = truth[i][j]
            value, z = quad_min(add(a, h))
            check("独立な観測空間射影との費用照合", m == value == residual(raw_l[i]+raw_r[j], z),
                  label, i, j)
            approx = reconstruct(left, right, record_index, i, j, eps, cutoff)
            check("活動記録からの再構築と片側相対保証", m <= approx <= (1+eps)*m,
                  label, i, j, m, approx)
            if m < approx:
                counts["真の費用より大きい再構築値"] += 1
            column.append(approx)
        for v, answer in ((u, answers[j]), (u2, answers2[j])):
            expected = min((v[i]+a, i) for i, a in enumerate(column))
            check("逐次検索の値と同率規則を全行走査と照合", answer == expected, label, j)
            true_min = min(v[i]+a[j] for i, a in enumerate(truth))
            upper = min(v[i]+(1+eps)*a[j] for i, a in enumerate(truth))
            check("負のポテンシャルを許した最小値保証", true_min <= answer[0] <= upper, label, j)
            if sum(v[i]+a == expected[0] for i, a in enumerate(column)) > 1:
                counts["逐次検索で実際に同率だった列"] += 1
    for rec in records:
        l, r, j, k = rec.l, rec.r, rec.start, rec.end
        a, b = left[l], right[j]
        base = Base(a, b)
        t = 7*base.value
        check("帯の端点振幅", 0 <= xi(left[r-1], b)-xi(a, right[k]) <= Q(1, 2), label, rec)
        first, last = add(a, b), add(left[r-1], right[k])
        check("箱のヘッセ行列と斉次化行列の共通核 (5)",
              len(basis(first)) == len(basis(last)) and
              len(basis(principal(last, range(d)))) == len(base.ids), label, rec)
        m = [row[j:k+1] for row in truth[l:r]]
        if rec.mode == "zero":
            check("基準零から箱全体が零 (56)", not any(map(any, m)), label)
            continue
        check("両端費用の逆数不等式 (58)", 1/m[-1][0]+1/m[0][-1] >= 1/(4*m[0][0]), label)
        if len(m) > 1 and len(m[0]) > 1:
            if rec.mode == "right":
                audit_box(left[l:r], right[j:k+1], m, t, t, base, label)
            else:
                audit_box(right[j:k+1], left[l:r], tuple(zip(*m)), t, t, Base(b, a), label)
                counts["左右を交換して混合差を検査した活動箱"] += 1


def exhaustive(c, j, lam):
    if j == 0:
        return Q(0)
    answer = None
    for flags in product((False, True), repeat=j-1):
        cuts = [0] + [i for i, flag in enumerate(flags, 1) if flag] + [j]
        value = sum(lam+c[i, k] for i, k in zip(cuts, cuts[1:]))
        answer = value if answer is None else min(answer, value)
    return answer


def audit_dp(label, rows, d, lam, eps):
    n = len(rows)
    prefix = cumulative(d, [[row] for row in rows])
    ref = {(i, j): oracle(rows[i:j], d) for j in range(1, n+1) for i in range(j)}
    for (i, j), m in ref.items():
        v, z = quad_min(add(prefix[j], prefix[i], -1))
        check("全実区間の費用と係数を独立射影で照合", v == m == residual(rows[i:j], z), label, i, j)
    f = [(Q(0), -1)] + [None]*n

    def solve(a, b):
        if a == b:
            assert f[a] is not None
            return
        mid = (a+b)//2
        solve(a, mid)
        indices = list(range(mid, a-1, -1))
        left = [add(prefix[mid], prefix[i], -1) for i in indices]
        right = [add(prefix[j], prefix[mid], -1) for j in range(mid+1, b+1)]
        u = [f[i][0]+lam for i in indices]
        answers, _ = search(left, right, u, eps)
        for j, (_, index) in enumerate(answers, mid+1):
            i = indices[index]
            c = quad_min(add(prefix[j], prefix[i], -1))[0]
            proposal = f[i][0]+lam+c, i
            f[j] = proposal if f[j] is None else min(proposal, f[j])
        solve(mid+1, b)

    solve(0, n)
    for j, (value, _) in enumerate(f):
        exact = exhaustive(ref, j, lam)
        check("全接頭辞DPを全区切り列挙と照合", exact <= value <= (1+eps)*exact, label, j, value, exact)
        realized, k = Q(0), j
        while k:
            i = f[k][1]
            assert 0 <= i < k
            _, z = quad_min(add(prefix[k], prefix[i], -1))
            realized += lam+residual(rows[i:k], z)
            k = i
        check("親と回帰係数からの実現費用", realized == value, label, j)
        if value > exact:
            counts["近似費用が厳密最適を上回った接頭辞"] += 1
    if label == "同率":
        check("区間を切る解と切らない解の厳密な同率", ref[0, 2]+lam == 2*lam == f[2][0])
    if label == "近似親の切替":
        check("近似が別の親を選ぶ例", ref[0, 2]+lam < 2*lam == f[2][0] and f[2][1] == 1)


def scalar(h, center=0, value=0):
    h, center, value = map(Q, (h, center, value))
    return ((h, -h*center), (-h*center, h*center**2+2*value))


def scalar_oracle(a, b):
    # Independent scalar optimization by completing the square as an explicit formula.
    den = a[0][0]+b[0][0]
    lin = a[1][0]+b[1][0]
    return (a[1][1]+b[1][1]-(lin**2/den if den else 0))/2


def incompatible(a, b, c, d, eps):
    diag, off = a+d, b+c
    return max(diag, off) > (1+eps)*min(diag, off)


def examples():
    a = ((Q(1), Q(0)), (Q(0), Q(0)))
    for t in (Q(0), Q(1), Q(-1, 10**4), Q(1, 10**40)):
        ap = add(a, outer((Q(1), t)))
        check("斜交増分の階数跳躍 (10.1)", psi(a, a) == 0 and
              psi(ap, a) == (1 if t else Q(1, 3)), t)
    for k in (8, 100, 10000, 1000000):
        t = Q(1, 2*k*k)
        left = [add(scalar(1/p), scalar(Q(1, 10))) for p in (Q(2), 2-t)]
        right = [add(scalar(1/p, r, beta), scalar(Q(-1, 10), value=t))
                 for p, r, beta in ((Q(2), 0, 0), (Q(3, 2), 1, 1),
                                    (Q(3, 2)-t, 1+Q(1, k), 2))]
        for seq in (left, right):
            for a, b in zip(seq, seq[1:]):
                basis(add(b, a, -1))
        check("中心項反例が斉次化後も単一帯 (10.2)", len({band(a, b) for a, b in product(left, right)}) == 1)
        m = [[scalar_oracle(a, b) for b in right] for a in left]
        base = Base(left[0], right[0])
        audit_box(left, right, m, Q(0), Q(0), base, "中心項反例")
        audit_box(left, right, m, 7*t, 7*t, base, "中心項反例のシフト")
        audit_box(left, [right[0]] + right[:2], [[row[0]] + row[:2] for row in m],
                  Q(0), Q(0), base, "右重みの零から零・正")
        mixed = m[1][2]-m[1][1]-m[0][2]+m[0][1]
        r = Q(7, 2)
        exact = t/2*((1+Q(1, k))**2/((r-2*t)*(r-t))-1/(r*(r-t)))
        check("中心項反例の混合差の明示式 (71)", mixed == exact and exact > 0, k)
        if k == 1000000:
            for tau in (0, 7*t):
                gamma = 2+tau
                h0 = t+tau/gamma**2
                check("中心項を外すと定数1200でも破綻", mixed > 1200*gamma*t*h0, k, tau)
    for s in (3, 7, 13):
        p = [2-Q(i, 2*s) for i in range(s+1)]
        g = [scalar(1/p[i], 2**i-1, Q(s*(4**i-1), 3)) for i in range(s+1)]
        for a, b in zip(g, g[1:]):
            delta = add(b, a, -1)
            basis(delta)
            check("指数的中心列の増分最小値は零 (72)", scalar_oracle(delta, scale(delta, 0)) == 0)
        left = [add(a, scalar(Q(1, 10))) for a in g]
        right = [add(a, scalar(Q(-1, 10))) for a in g]
        check("通常ヘッセ行列だけの単一帯 (11.1)",
              all(0 <= psi(principal(a, (0,)), principal(b, (0,))) < Q(1, 2)
                  for a, b in product(left, right)), s)
        base = Base(left[0], right[0])
        rs = [base.state(b, right[0]) for b in right]
        a, b = rs[0], rs[-1]
        hsum = sum(x.trace-y.trace+y.norm*(y.value-x.value)/y.value**2 for x, y in zip(rs, rs[1:]))
        check("指数的中心列の重み総和 (74)", hsum <= big(b, 0, 0)-big(a, 0, 0) <= Q(9, 2), s)
        m = [[scalar_oracle(a, b) for b in right] for a in left]
        for i in range(1, s+1):
            for k, l in product(range(i), repeat=2):
                check("通常箱の禁止四隅 (77)–(80)", m[i][l]+m[k][i]-m[i][i]-m[k][l] >= Q(4**(i-1), 12)
                      and m[i][i]+m[k][l] <= Q(7*s*4**(i-1), 2)
                      and incompatible(m[i][i], m[i][l], m[k][i], m[k][l], Q(1, 64*s)), s, i, k, l)
    ds = [Q(3, 2)+Q(i, 32) for i in range(9)]
    es = [Q(6, 5)+Q(i, 160) for i in range(9)]
    left, right = [scalar(d) for d in ds], [scalar(e, 1) for e in [Q(1)]+es]
    base = Base(left[0], right[0])
    t = max(base.state(a, left[0]).value for a in left)
    check("局所下界例の斉次化帯と大小分離 (11.3)",
          len({band(a, b) for a, b in product(left, right)}) == 1 and
          0 < t <= min(base.state(b, right[0]).value for b in right[1:]))
    m = [[scalar_oracle(a, b) for b in right[1:]] for a in left]
    audit_box(left, right[1:], m, t, Q(0), base, "シフトなしの正の閾値")
    for (i, k), (j, l) in product(combinations(range(9), 2), repeat=2):
        area = (ds[k]-ds[i])*(es[l]-es[j])
        check("局所下界例の有限混合差 (83)–(84)",
              m[k][l]-m[k][j]-m[i][l]+m[i][j] >= area/18)
        eps = Q(1, 4096)
        if area > Q(27, 2)*eps:
            check("局所下界例の禁止四隅", incompatible(m[i][j], m[i][l], m[k][j], m[k][l], eps))
    m = [[scalar_oracle(scalar(2*8**i), scalar(2*8**j, 1)) for j in range(9)] for i in range(9)]
    for i in range(1, 9):
        for k, l in product(range(i), repeat=2):
            check("全体行列の尺度分離による禁止四隅 (12)",
                  incompatible(m[i][i], m[i][l], m[k][i], m[k][l], Q(99, 100)), i, k, l)


def main():
    rng = Random(701)
    eps = Q(1, 8)
    eta = step(eps)
    for k in (1, 4, 16):
        check("半開区間の境界と等号", bucket((k-Q(1, 2))*eta, eta) == k-1
              and bucket(k*eta, eta) == k and bucket((k+Q(1, 2))*eta, eta) == k, k)
    # Includes empty initial sums, exact fits, changing rank, and an explicit tie.
    audit_search("零と同率", 2, [[observation((1, 0), 2)] for _ in range(12)],
                 [[observation((1, i % 3), 2)] for i in range(12)], eps)
    audit_search("直接評価への切替", 1, [[observation((1,), i % 2)] for i in range(7)],
                 [[observation((1,), -i % 3)] for i in range(6)], Q(1, 1024), 3)
    audit_search("曲率が両側とも零", 2, [[observation((0, 0), 3)] for _ in range(5)],
                 [[observation((0, 0), i)] for i in range(6)], eps)
    audit_search("左補正の長い活動箱", 2,
                 [[observation((0, 0), 1, Q(8**i, 10**5)),
                   observation((1, 0), 0, Q(1, 100))] for i in range(8)],
                 [[observation((1, 0), 1, Q(1, 10**10))] for _ in range(7)], eps)
    tiny = Q(1, 10**25)
    audit_search("ほぼ共線な特徴量", 3,
                 [[observation((1, 1+i*tiny, 0), i % 3)] for i in range(6)],
                 [[observation((1, 1-i*tiny, 0), i % 2, Q(i+1, 3))] for i in range(6)], eps)
    for flip in (False, True):
        a = [[]] + [[observation((1, 0), 0, Q(1, 50))] for _ in range(6)]
        b = [[observation((1, 0), 1, Q(1, 10**3))]] + [[observation((1, 0), 1, Q(1, 10**4))] for _ in range(8)]
        small_side, large_side = a, b
        if flip:
            small_side = [[observation((1, 0), 1, Q(1, 10**5))] for _ in range(8)]
            large_side = [[observation((1, 0), 0, Q(1, 10**7))]] + [
                [observation((0, 0), 1, Q(1, 10**3))] for _ in range(7)]
        audit_search("偏った尺度 "+str(flip), 2, small_side, large_side, eps)
    for d in (1, 2, 3, 4):
        for k in range(2):
            def groups():
                return [[observation(tuple(rng.randint(-2, 2) for _ in range(d)),
                                     rng.randint(-3, 3), Q(rng.randint(1, 5), rng.randint(1, 5)))
                         for _ in range(1+i % 3)] for i in range(7+k)]
            audit_search("一般特徴量 "+str((d, k)), d, groups(), groups(), Q(1, 8+k), k*2)
    audit_dp("同率", [observation((1,), y) for y in (0, 2)], 1, Q(2), eps)
    audit_dp("近似親の切替", [observation((1,), y) for y in (0, 2)], 1, Q(201, 100), eps)
    for g in range(4):
        for trial in range(3):
            xs = [Q(i*i+3*i-16, 3) for i in range(8)]
            ys = ([sum(x**k for k in range(g+1)) for x in xs] if trial == 0 else
                  [Q(rng.randint(-12, 12), 3) for _ in xs])
            rows = [observation(tuple(x**k for k in range(g+1)), y,
                                1 if trial == 0 else Q(rng.randint(1, 9), rng.randint(1, 7)))
                    for x, y in zip(xs, ys)]
            audit_dp("次数 "+str((g, trial)), rows, g+1, Q(1+trial, 3), eps)
    examples()
    for key in ("活動箱の向き zero", "活動箱の向き left", "活動箱の向き right",
                "活動箱の継続", "右重みの零分母端点", "非零の混合差",
                "真の費用より大きい再構築値", "逐次検索で実際に同率だった列",
                "左右を交換して混合差を検査した活動箱", "打切り節点での直接評価成分"):
        assert counts[key] > 0, key
    observations = {
        "活動箱の向き zero", "活動箱の向き left", "活動箱の向き right", "活動箱の継続",
        "右重みの零分母端点", "非零の混合差", "真の費用より大きい再構築値",
        "逐次検索で実際に同率だった列", "検索で生成した右ブロック", "打切り節点での直接評価成分",
        "近似費用が厳密最適を上回った接頭辞", "左右を交換して混合差を検査した活動箱"}
    assertions = sum(v for k, v in counts.items() if k not in observations)
    print(f"T7 有限例の検算完了。検査 {assertions} 件。")
    print("検査件数")
    for key in sorted(counts):
        if key not in observations:
            print(f"{key} {counts[key]}")
    print("実行中の観測件数")
    for key in sorted(observations):
        print(f"{key} {counts[key]}")


if __name__ == "__main__":
    main()
