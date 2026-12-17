#!/usr/bin/env python3
"""Standalone zero-float exact rational/integer verifier for C_98a.

Certifies a strict lower bound on the asymptotic lower density C_98 in the
no-three-in-line problem using:
  - Kawane's pinned 96x96 symmetric height table and clock (v96_c98a_record.dat),
  - Inherited Alswek123 (6-level) and Kawane (5-level) exterior angular maxima,
  - A 107-group symmetric multi-cell graded final patch (194 subcells at G=32
    across cells (90,90), (91,91), (90,91), (91,90)) with exact subtraction of
    later patch base mass,
  - Outward-rounded exact integer convex-majorant angular enclosure (Gu 2026 s.5),
  - Exact line-load verification for primitive heights 1..4 plus height >= 5 tail,
  - Exact Machin rational pi bounds and global rescaling s (Prellberg 2026a Thm 2).

Zero third-party dependencies, zero floating-point arithmetic, zero warnings under
`python3 -W error verify_c98a.py`.
"""
import json
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from math import floor, gcd

N = 96
D = 256
SIDE = N * D
LAM = Q(100000073, 10**8)
SC = 10**13
S_SCALE = Q(100000000942659, 10**14)

EXPECTED_TABLE_SHA256 = (
    "f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c"
)

# Inherited exterior angular maxima (Alswek123 6-level + Kawane 5-level).
EXT = [
    (2560, 8422049967282687),
    (5120, 16844099800291015),
    (10240, 33688198666096682),
    (16384, 53901104058291237),
    (16384, 53901094566748863),
    (16384, 53881984410588252),
    (2560, 8422049506752382),
    (5120, 16844099228711172),
    (10240, 33688197573709737),
    (16384, 53900938126127996),
    (16384, 53872652149808660),
]

ALLOWED_CELLS = {(90, 90), (91, 91), (90, 91)}


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def fmt_frac(q, digits=15):
    """Exact decimal truncation of a nonnegative Fraction using integer math."""
    need(q >= 0, "fmt_frac expects nonnegative Fraction")
    scale = 10**digits
    scaled = (q.numerator * scale) // q.denominator
    whole, frac = divmod(scaled, scale)
    return f"{whole}.{frac:0{digits}d}"


def fmt_ns(ns):
    """Format integer nanoseconds as seconds with 2 decimal places."""
    cs = ns // 10**7
    return f"{cs // 100}.{cs % 100:02d}s"


def atan_sum(q, n):
    """Alternating Taylor partial sum for arctan(1/q)."""
    return sum(Q((-1) ** j, (2 * j + 1) * (q ** (2 * j + 1))) for j in range(n))


def machin_pi_bounds():
    """Exact rational enclosure lo < pi < hi via Machin's identity."""
    lo = 16 * atan_sum(5, 16) - 4 * atan_sum(239, 7)
    hi = 16 * atan_sum(5, 17) - 4 * atan_sum(239, 8)
    need(
        Q(3141592653589793, 10**15) < lo < hi < Q(3141592653589794, 10**15),
        "Machin pi bounds failed sanity check",
    )
    return lo, hi


def load_table(table_path, expected_sha=EXPECTED_TABLE_SHA256):
    with open(table_path, "rb") as f:
        data = f.read()
    if expected_sha is not None:
        need(sha256(data).hexdigest() == expected_sha, "table SHA-256 mismatch")
    vals = [int(tok) for tok in data.split()]
    need(vals[0] == N and len(vals) == 1 + N * N + (N + 1) ** 2, "table size mismatch")
    h = [vals[1 + i * N : 1 + (i + 1) * N] for i in range(N)]
    need(h == [list(r) for r in zip(*h)], "table not symmetric")
    need(min(min(r) for r in h) >= 0, "negative table entry")
    need(sum(sum(r) for r in h) == 1445165795, "table mass mismatch")
    need(
        h[90][90] == 6065 and h[91][91] == 67247 and h[90][91] == 219631,
        "patch cell base heights mismatch",
    )
    return h


def load_patch(patch_path):
    with open(patch_path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    G = int(obj["G"])
    need(G > 0 and D % G == 0, "grid G must divide D=256")
    groups = []
    for row in obj["groups"]:
        need(len(row) == 5, "group row must have 5 integers")
        ci, cj, a, b, e = (int(x) for x in row)
        groups.append((ci, cj, a, b, e))
    return G, groups


def validate_patch_structure(G, groups):
    seen = set()
    for idx, (ci, cj, a, b, e) in enumerate(groups):
        need((ci, cj) in ALLOWED_CELLS, f"group {idx}: disallowed cell {(ci, cj)}")
        need(0 <= a < G and 0 <= b < G, f"group {idx}: subcell out of range")
        if ci == cj:
            need(a <= b, f"group {idx}: diagonal cell must satisfy a <= b")
        need(e > 0, f"group {idx}: excess must be strictly positive")
        key1 = (ci, cj, a, b)
        need(key1 not in seen, f"group {idx}: duplicate subcell {key1}")
        seen.add(key1)
        if ci != cj or a != b:
            key2 = (cj, ci, b, a)
            need(key2 not in seen, f"group {idx}: duplicate mirror subcell {key2}")
            seen.add(key2)
    return len(seen)


# --- Exact line loads (primitive heights 1..4 + height >= 5 tail) ---


def line_load(h, a, b, t):
    if abs(a) < abs(b):
        return line_load([list(r) for r in zip(*h)], b, a, -t)
    if b < 0:
        a, b, t = -a, -b, -t
    # |a| >= b >= 0, a != 0. Compute exact integral against x using integers.
    if b == 0:
        # y = t / a (with t half-integer Q(2k+1, 2) and a = 1)
        y = t / a
        j = floor(y)
        if y == j or y == j + 1:
            raise ValueError("axis line on grid edge")
        if 0 <= j < N:
            tot = sum(h[i][j] for i in range(N))
            return Q(tot, abs(a) * N * 10**5)
        return Q(0)
    # Non-axis: a, b, t are integers, b > 0 (from primitive_directions), a != 0.
    # For each cell column i, y(x) = (t + b*x) / a.
    # Scale x by b (b > 0) so x1 = a*j - t, x2 = a*(j+1) - t are integers!
    tot_num = 0
    a_abs = abs(a)
    for i in range(N):
        y0_num = t + b * i
        y1_num = y0_num + b
        if a > 0:
            j_lo = y0_num // a
            j_hi = y1_num // a
        else:
            j_lo = (-y1_num) // a_abs
            j_hi = (-y0_num) // a_abs
        if j_lo < 0:
            j_lo = 0
        if j_hi >= N:
            j_hi = N - 1
        row = h[i]
        ib = i * b
        ib1 = ib + b
        for j in range(j_lo, j_hi + 1):
            hij = row[j]
            if not hij:
                continue
            x1 = a * j - t
            x2 = x1 + a
            if x1 > x2:
                x1, x2 = x2, x1
            left = ib if ib > x1 else x1
            right = ib1 if ib1 < x2 else x2
            if right > left:
                tot_num += hij * (right - left)
    return Q(tot_num, b * a_abs * N * 10**5)


def primitive_directions(H=4):
    return [
        (a, b)
        for a in range(-H, H + 1)
        for b in range(0, H + 1)
        if (a, b) != (0, 0)
        and gcd(abs(a), b) == 1
        and max(abs(a), b) <= H
        and (b > 0 or a > 0)
    ]


def intercept_values(a, b, box=None):
    if box is None:
        box = (0, N, 0, N)
    i0, i1, j0, j1 = box
    ts = [-b * x + a * y for x in (i0, i1) for y in (j0, j1)]
    lo, hi = min(ts), max(ts)
    if a == 0 or b == 0:
        return [Q(2 * k + 1, 2) for k in range(lo, hi)]
    return list(range(lo, hi + 1))


def check_line_loads(h, groups, s_scale, base_loads=None):
    if base_loads is None:
        dirs = primitive_directions(4)
        glob = max(max(line_load(h, a, b, t) for t in intercept_values(a, b)) for a, b in dirs)
        near_2x2 = max(
            max(line_load(h, a, b, t) for t in intercept_values(a, b, (90, 92, 90, 92)))
            for a, b in dirs
        )
    else:
        glob, near_2x2 = base_loads
    emax = Q(max(e for _, _, _, _, e in groups), 10**5)
    # Any line has dominant-coordinate span <= 2 inside [90, 92] x [90, 92],
    # contributing at most 2 * emax / (N * max(|a|,|b|)) <= 2 * emax / N.
    patch_line_bound = LAM * near_2x2 + Q(2) * emax / N
    # Primitive heights >= 5: load <= max_height / 5.
    max_base_h = LAM * Q(max(max(r) for r in h), 10**5)
    max_patch_h = max(
        LAM * Q(h[ci][cj], 10**5) + Q(e, 10**5) for ci, cj, _, _, e in groups
    )
    tail = max(max_base_h, max_patch_h) / 5
    A = max(LAM * glob, patch_line_bound, tail)
    need(s_scale * A < 2, f"line load bound violated: s*A = {fmt_frac(s_scale * A, 12)}")
    return glob, near_2x2, emax, tail, A


# --- Exact zero-float integer convex-majorant angular enclosure ---


def chart_transform(k, x, y, side):
    if k == 0:
        return x, y
    if k == 1:
        return y, x
    if k == 2:
        return x, side - y
    return side - y, x


def corners_of_rects(rects):
    out = defaultdict(int)
    for x0, x1, y0, y1, v in rects:
        if not v:
            continue
        out[(x0, y0)] -= v
        out[(x1, y1)] -= v
        out[(x1, y0)] += v
        out[(x0, y1)] += v
    return [(x, y, c) for (x, y), c in out.items() if c]


def chart_rects(rects, k):
    out = []
    for x0, x1, y0, y1, v in rects:
        ax, ay = chart_transform(k, x0, y0, SIDE)
        bx, by = chart_transform(k, x1, y1, SIDE)
        out.append(
            (
                ax if ax < bx else bx,
                bx if ax < bx else ax,
                ay if ay < by else by,
                by if ay < by else ay,
                v,
            )
        )
    return out


def sq_int_up_int(a, b, p, q, s_, t):
    """Exact integer upper bound for int_{p/q}^{s_/t} (a + b/m)^2 dm."""
    w = s_ * q - p * t
    e = s_ * q + p * t
    need(w > 0, "slope interval order error")
    tot = -((-a * a * w) // (q * t))
    if b:
        need(p > 0, "pole at m=0")
        tot += -((-b * b * w) // (p * s_))
        cr = 4 * a * b
        wj = w
        ej = e
        w2 = w * w
        e2 = e * e
        for j in (1, 3, 5, 7, 9, 11):
            tot += -((-cr * wj) // (j * ej))
            wj *= w2
            ej *= e2
        if cr > 0:
            tot += -((-cr * wj) // (13 * (ej // e2) * (e2 - w2)))
    return tot


def chart_integral_int(cs, Px, Py, Cx, Cy):
    """Upper bound of int_0^1 g(m)^2 dm using pure integer arithmetic."""
    ch = {}
    a = 0
    b = 0
    for x, y, c in cs:
        if c > 0:
            dx = x - Px
            dy = Py - y
            da = c * dx
            db = c * dy
        else:
            dx = x - Cx
            dy = Cy - y
            da = c * (x - Px)
            db = c * (Py - y)
        if dy == 0:
            need(c > 0, "box centre on a grid line")
            if dx > 0:
                a += da
            continue
        if dy > 0:
            a += da
            b += db
        if dy * (dx + dy) < 0:
            if dx > 0:
                num = -dy
                den = dx
                sda = da
                sdb = db
            else:
                num = dy
                den = -dx
                sda = -da
                sdb = -db
            g = gcd(num, den)
            num //= g
            den //= g
            # 0 < num < den <= 2 * SIDE = 49152 < 2^16, so den1 * den2 < 2^32.
            # Shifting by 40 bits makes (num << 40) // den strictly order-preserving
            # and injective on all distinct reduced fractions in (0, 1).
            key = (num << 40) // den
            ent = ch.get(key)
            if ent is None:
                ch[key] = [num, den, sda, sdb]
            else:
                need(ent[0] == num and ent[1] == den, "sort key collision")
                ent[2] += sda
                ent[3] += sdb
    need(b == 0, "nonzero pole at m=0")
    p, q = 0, 1
    tot = 0
    for key in sorted(ch):
        s_, t, da, db = ch[key]
        tot += sq_int_up_int(a, b, p, q, s_, t)
        a += da
        b += db
        p, q = s_, t
    return tot + sq_int_up_int(a, b, p, q, 1, 1)


def box_bound_int(cc, x0, x1, y0, y1, diag=False):
    if ((x0 + x1) & 1) or ((y0 + y1) & 1):
        scale = 2
        side_s = SIDE * 2
        x0s, x1s, y0s, y1s = x0 * 2, x1 * 2, y0 * 2, y1 * 2
        ccs = [[(x * 2, y * 2, c) for x, y, c in cs] for cs in cc]
    else:
        scale = 1
        side_s = SIDE
        x0s, x1s, y0s, y1s = x0, x1, y0, y1
        ccs = cc
    cx = (x0s + x1s) // 2
    cy = (y0s + y1s) // 2
    verts = (
        [(x0s, y0s), (x0s, y1s), (x1s, y1s)]
        if diag
        else [(x0s, y0s), (x0s, y1s), (x1s, y0s), (x1s, y1s)]
    )
    best = 0
    for Px, Py in verts:
        tot = 0
        for k in range(4):
            px, py = chart_transform(k, Px, Py, side_s)
            ccx, ccy = chart_transform(k, cx, cy, side_s)
            tot += chart_integral_int(ccs[k], px, py, ccx, ccy)
        if tot > best:
            best = tot
    return best, scale


# --- Parallel worker state ---

_W_H = None
_W_BASE = None
_W_GROUPS = None
_W_G = None
_W_PI_LO_SQ = None
_W_LIM = None


def init_worker(h_in, groups_in, G_in, pi_lo_sq_in, lim_in):
    global _W_H, _W_BASE, _W_GROUPS, _W_G, _W_PI_LO_SQ, _W_LIM
    _W_H = h_in
    _W_GROUPS = groups_in
    _W_G = G_in
    _W_PI_LO_SQ = pi_lo_sq_in
    _W_LIM = lim_in
    _W_BASE = [
        (D * i, D * (i + 1), D * j, D * (j + 1), h_in[i][j] * 100000073)
        for i in range(N)
        for j in range(N)
        if h_in[i][j]
    ]


def sub_rect(ci, cj, a, b, G):
    step = D // G
    return (ci * D + step * a, ci * D + step * (a + 1), cj * D + step * b, cj * D + step * (b + 1))


def check_group(k):
    """Verify symmetric group k under table T_k (subtracting later patch base mass)."""
    rects = list(_W_BASE)
    for j, (ci, cj, a, b, e_int) in enumerate(_W_GROUPS):
        if j <= k:
            v = e_int * 10**8
        else:
            v = -_W_H[ci][cj] * 100000073
        if not v:
            continue
        x0, x1, y0, y1 = sub_rect(ci, cj, a, b, _W_G)
        rects.append((x0, x1, y0, y1, v))
        if ci != cj or a != b:
            rx0, rx1, ry0, ry1 = sub_rect(cj, ci, b, a, _W_G)
            rects.append((rx0, rx1, ry0, ry1, v))
    cc = [corners_of_rects(chart_rects(rects, c)) for c in range(4)]
    ci, cj, a, b, _ = _W_GROUPS[k]
    x0, x1, y0, y1 = sub_rect(ci, cj, a, b, _W_G)
    todo = [(x0, x1, y0, y1)]
    worst = Q(0)
    nbox = 0
    denom_base = (SIDE * SC) ** 2
    while todo:
        bx0, bx1, by0, by1 = todo.pop()
        is_diag = bx0 == by0 and bx1 == by1
        val, scale = box_bound_int(cc, bx0, bx1, by0, by1, diag=is_diag)
        nbox += 1
        r = Q(3 * val, denom_base * (scale * scale)) / _W_PI_LO_SQ
        if r < _W_LIM:
            if r > worst:
                worst = r
            continue
        if bx1 - bx0 <= 1:
            return k, r, nbox, False
        mx = (bx0 + bx1) // 2
        my = (by0 + by1) // 2
        todo.append((bx0, mx, by0, my))
        todo.append((bx0, mx, my, by1))
        if not is_diag:
            todo.append((mx, bx1, by0, my))
        todo.append((mx, bx1, my, by1))
    return k, worst, nbox, True


def verify_exterior(pi_lo, s_scale):
    k_max = max(Q(v, b * 10**12) for b, v in EXT)
    lhs = 3 * (s_scale * LAM) ** 2 * k_max
    need(lhs < pi_lo * pi_lo, f"exterior angular bound violated: {fmt_frac(lhs / (pi_lo * pi_lo), 12)}")
    return k_max, lhs / (pi_lo * pi_lo)


def run_negative_controls(h, G, groups, pi_lo, table_path, base_loads):
    """Run 7 planted negative controls and verify every single one is rejected."""
    pi_lo_sq = pi_lo * pi_lo
    lim = Q(1) / (S_SCALE * S_SCALE)
    controls = []

    def expect_reject(name, fn):
        try:
            fn()
        except ValueError as exc:
            controls.append((name, True, str(exc)))
            return
        raise RuntimeError(f"NEGATIVE CONTROL {name} WAS NOT REJECTED!")

    # 1. Over-scaling s past exterior limit
    expect_reject(
        "ctrl_1_over_scale",
        lambda: verify_exterior(pi_lo, Q(10000000095, 10**10)),
    )

    # 2. Excessive patch height violating line load A < 2
    bad_load_groups = list(groups)
    ci, cj, a, b, _ = bad_load_groups[0]
    bad_load_groups[0] = (ci, cj, a, b, 1000000)
    expect_reject(
        "ctrl_2_line_load",
        lambda: check_line_loads(h, bad_load_groups, S_SCALE, base_loads=base_loads),
    )

    # 3. Raise group k=81 excess from 40000 to 42000 (violates angular enclosure)
    def ctrl_raise_k81():
        bad = list(groups)
        ci_, cj_, a_, b_, _ = bad[81]
        bad[81] = (ci_, cj_, a_, b_, 42000)
        init_worker(h, bad, G, pi_lo_sq, lim)
        _, r, _, ok = check_group(81)
        need(ok, f"group 81 angular enclosure failed: r={fmt_frac(r, 10)}")

    expect_reject("ctrl_3_raise_k81", ctrl_raise_k81)

    # 4. Reverse group order so shallowest boundary group is visited last
    def ctrl_bad_order():
        bad = list(reversed(groups))
        init_worker(h, bad, G, pi_lo_sq, lim)
        _, r, _, ok = check_group(len(bad) - 1)
        need(ok, f"reversed last group angular enclosure failed: r={fmt_frac(r, 10)}")

    expect_reject("ctrl_4_bad_order", ctrl_bad_order)

    # 5. Duplicate subcell in patch
    bad_dup = list(groups) + [groups[0]]
    expect_reject(
        "ctrl_5_duplicate_subcell",
        lambda: validate_patch_structure(G, bad_dup),
    )

    # 6. Nonpositive excess in patch
    bad_zero = list(groups)
    ci_, cj_, a_, b_, _ = bad_zero[0]
    bad_zero[0] = (ci_, cj_, a_, b_, 0)
    expect_reject(
        "ctrl_6_nonpositive_excess",
        lambda: validate_patch_structure(G, bad_zero),
    )

    # 7. Tampered table SHA-256 check
    expect_reject(
        "ctrl_7_bad_table_hash",
        lambda: load_table(table_path, expected_sha="0" * 64),
    )

    return controls


def main():
    t0 = time.monotonic_ns()
    here = os.path.dirname(os.path.abspath(__file__))
    table_path = os.path.join(here, "v96_c98a_record.dat")
    patch_path = os.path.join(here, "patch_c98a.json")
    run_controls = "--no-controls" not in sys.argv
    workers = os.cpu_count() or 4

    pi_lo, pi_hi = machin_pi_bounds()
    pi_lo_sq = pi_lo * pi_lo
    h = load_table(table_path)
    G, groups = load_patch(patch_path)
    total_subcells = validate_patch_structure(G, groups)

    # 1. Exterior angular check with rescaling S_SCALE
    k_max, ext_coeff = verify_exterior(pi_lo, S_SCALE)
    print(f"[1/4] Exterior OK: K={k_max}, 3*(s*lam)^2*K/pi_lo^2 = {fmt_frac(ext_coeff, 12)} < 1")

    # 2. Exact line-load check with rescaling S_SCALE
    glob, near_2x2, emax, tail, A = check_line_loads(h, groups, S_SCALE)
    print(
        f"[2/4] Line loads OK: glob={glob}, near_2x2={near_2x2}, "
        f"emax={emax}, tail={fmt_frac(tail, 8)}, s*A={fmt_frac(S_SCALE * A, 12)} < 2"
    )

    # 3. Exact zero-float angular enclosure for all 107 symmetric groups
    lim = Q(1) / (S_SCALE * S_SCALE)
    worst = Q(0)
    tot_boxes = 0
    with ProcessPoolExecutor(
        max_workers=workers,
        initializer=init_worker,
        initargs=(h, groups, G, pi_lo_sq, lim),
    ) as ex:
        for k, r, nb, ok in ex.map(check_group, range(len(groups))):
            need(ok, f"group {k} failed angular enclosure: r={fmt_frac(r, 12)}")
            tot_boxes += nb
            if r > worst:
                worst = r
    scaled_worst = S_SCALE * S_SCALE * worst
    need(scaled_worst < 1, "scaled patch angular bound >= 1")
    print(
        f"[3/4] Patch OK: {len(groups)} symmetric groups ({total_subcells} subcells), "
        f"{tot_boxes} boxes, s^2*worst = {fmt_frac(scaled_worst, 12)} < 1"
    )

    # 4. Compute exact certified mass and gain over Pre2026d
    esum = sum((1 if (ci == cj and a == b) else 2) * e for ci, cj, a, b, e in groups)
    M = LAM * Q(1445165795, 921600000) + Q(esum, 10**5 * (N * G) ** 2)
    sM = S_SCALE * M
    pre2026d_claimed = Q(15681120125276, 10**13)
    pre2026d_limit_hi = Q(15681120125276186, 10**16)
    need(sM > pre2026d_limit_hi, "bound does not strictly beat Pre2026d limit")
    print(f"      esum   = {esum}")
    print(f"      M      = {M} = {fmt_frac(M, 16)}...")
    print(f"      s*M    = {sM} = {fmt_frac(sM, 16)}...")
    print(f"      gain over Pre2026d (1.5681120125276):    +{fmt_frac(sM - pre2026d_claimed, 15)}")
    print(f"      gain over Pre2026d limit (1.5681120125276186): +{fmt_frac(sM - pre2026d_limit_hi, 15)}")

    # 5. Planted negative controls
    if run_controls:
        ctrls = run_negative_controls(h, G, groups, pi_lo, table_path, (glob, near_2x2))
        print(f"[4/4] Negative controls: {len(ctrls)}/{len(ctrls)} REJECTED")
        for name, _, reason in ctrls:
            print(f"      - {name}: REJECTED ({reason})")

    dt_ns = time.monotonic_ns() - t0
    print(f"PASS in {fmt_ns(dt_ns)} (zero floats, zero warnings).")


if __name__ == "__main__":
    main()
