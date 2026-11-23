"""Tests of the SYNCHALC geometry algorithms (Python reference model).

Run with:  python3 -m pytest tests/      (or: python3 tests/test_synchalc_geom.py)
"""

import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(__file__))
from synchalc_geom import MLC, Layer, EPS  # noqa: E402


def halcyon_like(rtip=8.0, gap=0.01, ipos=0):
    """Illustrative two-layer geometry; NOT vendor data."""
    prox = Layer(nl=29, zmn=27.0, zthick=7.7, wprj=1.0, yoff=-14.5,
                 gap=gap, rtip=rtip, llen=20.0)
    dist = Layer(nl=28, zmn=35.5, zthick=7.7, wprj=1.0, yoff=-14.0,
                 gap=gap, rtip=rtip, llen=20.0)
    return MLC([prox, dist], zfoc=0.0, ziso=100.0, ipos=ipos, rmax=20.0)


def random_positions(mlc, rng, spread=6.0):
    pos = []
    for lay in mlc.layers:
        lp = []
        for _ in range(lay.nl):
            c = rng.uniform(-4, 4)
            h = rng.uniform(0, spread)
            lp.append((c - h, c + h))
        pos.append(lp)
    return pos


def random_unit(rng):
    while True:
        v = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in v))
        if n > 1e-6:
            return [x / n for x in v]


def point_near_leaf(mlc, L, j, ib, rng, spread=1.5):
    """Random point in a box around the tip region of a leaf."""
    lay = mlc.layers[L]
    z = rng.uniform(lay.zmn - spread, mlc.zmx[L] + spread)
    t = z - mlc.zfoc
    b = rng.uniform(mlc.sa[L][j] * t - spread, mlc.sb[L][j] * t + spread)
    apex = mlc.prj[L][j][ib] * (mlc.zmd[L] - mlc.zfoc) / (mlc.ziso - mlc.zfoc)
    a = rng.uniform(apex - 3 * spread, apex + 3 * spread)
    return [a, b, z]


# ---------------------------------------------------------------------------
def check_lfint(mlc, ntrials, seed):
    rng = random.Random(seed)
    leaves = list(mlc.nleaves())
    nhit = 0
    for _ in range(ntrials):
        L, j, ib = rng.choice(leaves)
        p = point_near_leaf(mlc, L, j, ib, rng)
        u = random_unit(rng)
        iv = mlc.lfint(L, j, ib, p, u)
        # sample the ray densely and compare with direct membership
        tmax = 12.0
        n = 600
        for k in range(n + 1):
            t = -tmax + 2 * tmax * k / n
            q = [p[i] + t * u[i] for i in range(3)]
            ins = mlc.inside(L, j, ib, q)
            if iv is None:
                assert not ins, (L, j, ib, p, u, t)
            else:
                tlo, thi = iv
                if tlo + 1e-7 < t < thi - 1e-7:
                    assert ins, ("expected inside", L, j, ib, p, u, t, iv)
                elif t < tlo - 1e-7 or t > thi + 1e-7:
                    assert not ins, ("expected outside", L, j, ib, p, u,
                                     t, iv)
        if iv is not None:
            nhit += 1
    assert nhit > ntrials // 10  # the test actually exercises hits


def test_lfint_rounded():
    mlc = halcyon_like(rtip=8.0)
    mlc.set_positions(random_positions(mlc, random.Random(1)))
    check_lfint(mlc, 3000, seed=11)


def test_lfint_rounded_minimum_radius():
    # RTIP exactly half the height: the most "pointed" convex tip allowed
    mlc = halcyon_like(rtip=3.85)
    mlc.set_positions(random_positions(mlc, random.Random(2)))
    check_lfint(mlc, 3000, seed=12)


def test_lfint_flat_focused():
    mlc = halcyon_like(rtip=0.0)
    mlc.set_positions(random_positions(mlc, random.Random(3)))
    check_lfint(mlc, 3000, seed=13)


def test_lfint_axis_parallel_rays():
    # rays with zero components (exercise the DN = 0 branches)
    mlc = halcyon_like()
    mlc.set_positions(random_positions(mlc, random.Random(4)))
    rng = random.Random(14)
    leaves = list(mlc.nleaves())
    for _ in range(2000):
        L, j, ib = rng.choice(leaves)
        p = point_near_leaf(mlc, L, j, ib, rng)
        axis = rng.randrange(3)
        u = [0.0, 0.0, 0.0]
        u[axis] = rng.choice([-1.0, 1.0])
        iv = mlc.lfint(L, j, ib, p, u)
        for k in range(401):
            t = -15 + 30 * k / 400
            q = [p[i] + t * u[i] for i in range(3)]
            ins = mlc.inside(L, j, ib, q)
            if iv is None:
                assert not ins
            elif iv[0] + 1e-7 < t < iv[1] - 1e-7:
                assert ins
            elif t < iv[0] - 1e-7 or t > iv[1] + 1e-7:
                assert not ins


# ---------------------------------------------------------------------------
def check_lfnear(mlc, ntrials, seed):
    """GMAX must be a valid bound: a ball of radius |GMAX| about the
    point must lie entirely inside (GMAX<0) or outside (GMAX>0)."""
    rng = random.Random(seed)
    leaves = list(mlc.nleaves())
    n_in = n_out = 0
    for _ in range(ntrials):
        L, j, ib = rng.choice(leaves)
        p = point_near_leaf(mlc, L, j, ib, rng, spread=0.8)
        g = mlc.lfnear(L, j, ib, p)
        ins = mlc.inside(L, j, ib, p)
        assert ins == (g <= 0) or abs(g) < 1e-9, (p, g, ins)
        r = abs(g) * (1 - 1e-9)
        for _ in range(60):
            d = random_unit(rng)
            s = r * rng.random() ** (1 / 3)
            q = [p[i] + s * d[i] for i in range(3)]
            assert mlc.inside(L, j, ib, q) == ins, (p, g, q)
        if ins:
            n_in += 1
        else:
            n_out += 1
    assert n_in > ntrials // 20 and n_out > ntrials // 20


def test_lfnear_rounded():
    mlc = halcyon_like(rtip=8.0)
    mlc.set_positions(random_positions(mlc, random.Random(5)))
    check_lfnear(mlc, 3000, seed=15)


def test_lfnear_flat():
    mlc = halcyon_like(rtip=0.0)
    mlc.set_positions(random_positions(mlc, random.Random(6)))
    check_lfnear(mlc, 3000, seed=16)


def test_lfnear_not_too_pessimistic():
    # deep inside a wide closed leaf, the bound should be close to the
    # true distance to the nearest face (half the leaf width here)
    mlc = halcyon_like(rtip=8.0, gap=0.0)
    mlc.set_positions([[(-10.0, 10.0)] * 29, [(-10.0, 10.0)] * 28])
    L, j, ib = 1, 14, 0     # distal layer, leaf centred near b=0.5 (proj)
    z = mlc.zmd[L]
    t = z - mlc.zfoc
    b = 0.5 * (mlc.sa[L][j] + mlc.sb[L][j]) * t
    g = mlc.lfnear(L, j, ib, [-15.0, b, z])
    half_width = 0.5 * (mlc.sb[L][j] - mlc.sa[L][j]) * t
    assert -g > 0.95 * half_width


# ---------------------------------------------------------------------------
def test_tangent_projection_defines_field_edge():
    """With IPOS=0 the ray from the focus to the requested projected
    position just grazes the rounded tip (light-field convention)."""
    for ipos_rtip in (8.0, 3.85, 0.0):
        mlc = halcyon_like(rtip=ipos_rtip, ipos=0)
        rng = random.Random(7)
        pos = random_positions(mlc, rng, spread=8.0)
        mlc.set_positions(pos)
        for L, j, ib in mlc.nleaves():
            xiso = pos[L][j][ib]
            # aim at the leaf centre line in b
            biso = 0.5 * (mlc.sa[L][j] + mlc.sb[L][j]) * (mlc.ziso
                                                          - mlc.zfoc)
            sgn = 1.0 if ib == 0 else -1.0   # open side of the tip
            for delta, should_hit in ((+1e-4, False), (-1e-4, True)):
                x = xiso + sgn * delta
                d = [x, biso, mlc.ziso - mlc.zfoc]
                n = math.sqrt(sum(c * c for c in d))
                u = [c / n for c in d]
                iv = mlc.lfint(L, j, ib, [0.0, 0.0, mlc.zfoc], u)
                hit = iv is not None and iv[1] - iv[0] > 0
                assert hit == should_hit, (ipos_rtip, L, j, ib, delta, iv)


def test_physical_positions_ipos1():
    mlc = halcyon_like(rtip=8.0, ipos=1)
    mlc.set_positions([[(-2.0, 3.0)] * 29, [(-2.0, 3.0)] * 28])
    for L, j, ib in mlc.nleaves():
        z = mlc.zmd[L]
        b = 0.5 * (mlc.sa[L][j] + mlc.sb[L][j]) * (z - mlc.zfoc)
        a = -2.0 if ib == 0 else 3.0
        inward = -1e-6 if ib == 0 else 1e-6
        assert mlc.inside(L, j, ib, [a + inward, b, z])
        assert not mlc.inside(L, j, ib, [a - inward, b, z])


# ---------------------------------------------------------------------------
def test_candidate_search_finds_first_hit():
    """HOWFAR only tests leaves near the projected track; it must find
    the same first intersection as a search over every leaf."""
    mlc = halcyon_like()
    rng = random.Random(8)
    mlc.set_positions(random_positions(mlc, rng))
    zfront, zback = 25.0, mlc.zmx[1]
    for _ in range(4000):
        # start in air, above, between or beside the layers
        p = [rng.uniform(-12, 12), rng.uniform(-14, 14),
             rng.uniform(zfront, zback)]
        u = random_unit(rng)
        if rng.random() < 0.5:   # mostly forward-going, like a beam
            u = [0.3 * u[0], 0.3 * u[1], abs(u[2]) + 0.5]
            n = math.sqrt(sum(c * c for c in u))
            u = [c / n for c in u]
        if any(mlc.inside(L, j, ib, p) for L, j, ib in mlc.nleaves()):
            continue
        ustep = rng.choice([1e10, rng.uniform(0, 5)])
        step, hit = mlc.howfar_air(p, u, ustep, zfront, zback)
        # brute force
        best, bhit = ustep, None
        tz = 1e30
        if u[2] > 0:
            tz = (zback - p[2]) / u[2]
        elif u[2] < 0:
            tz = (zfront - p[2]) / u[2]
        if u[2] != 0 and tz <= 0:
            tz = 1e-16
        if u[2] != 0 and tz <= best:
            best, bhit = tz, "exit"
        for L, j, ib in mlc.nleaves():
            iv = mlc.lfint(L, j, ib, p, u)
            if iv and iv[1] > EPS and iv[0] < best:
                best, bhit = max(iv[0], 0.0), (L, j, ib)
        assert abs(step - best) < 1e-9 and hit == bhit, (p, u, step, hit,
                                                         best, bhit)


# ---------------------------------------------------------------------------
def tungsten_path(mlc, xiso, yiso):
    """Total leaf path length along the ray from the focus to (x,y,ZISO)."""
    d = [xiso, yiso, mlc.ziso - mlc.zfoc]
    n = math.sqrt(sum(c * c for c in d))
    u = [c / n for c in d]
    p = [0.0, 0.0, mlc.zfoc]
    tot = 0.0
    for L, j, ib in mlc.nleaves():
        iv = mlc.lfint(L, j, ib, p, u)
        if iv:
            tot += iv[1] - iv[0]
    return tot


def test_static_field_aperture():
    """Primary-ray transmission map of a static field: open exactly where
    both layers are open, blocked (by at least one full layer) elsewhere.
    """
    mlc = halcyon_like(rtip=8.0, gap=0.01)
    # proximal layer (29 pairs, edges at -14.5..14.5): open |x|<6 for
    # leaves covering -5.5<y<4.5; distal (28 pairs, edges -14..14):
    # open -4<x<5 for leaves covering -4<y<6.  Others closed at x = 0.
    prox = []
    for j in range(29):
        y0 = -14.5 + j
        prox.append((-6.0, 6.0) if -5.5 <= y0 < 4.5 else (0.0, 0.0))
    dist = []
    for j in range(28):
        y0 = -14.0 + j
        dist.append((-4.0, 5.0) if -4.0 <= y0 < 6.0 else (0.0, 0.0))
    mlc.set_positions([prox, dist])

    def is_open(x, y):
        return (-6 < x < 6 and -5.5 < y < 4.5) and \
               (-4 < x < 5 and -4 < y < 6)

    rng = random.Random(9)
    n_open = 0
    for _ in range(4000):
        x, y = rng.uniform(-10, 10), rng.uniform(-10, 10)
        # stay 0.05 cm away from the nominal field edges (penumbra of
        # the tips and gaps is not what this test is about)
        edges_x = (-6, 6, -4, 5, 0)
        edges_y = [k + 0.5 for k in range(-15, 15)] + list(range(-15, 15))
        if min(abs(x - e) for e in edges_x) < 0.05:
            continue
        if min(abs(y - e) for e in edges_y) < 0.05:
            continue
        path = tungsten_path(mlc, x, y)
        if is_open(x, y):
            n_open += 1
            assert path == 0.0, (x, y, path)
        else:
            assert path > 0.0, (x, y, path)
            # away from the tips (a rounded R=8 tip recedes ~1 cm at
            # its faces, i.e. ~3 cm projected) at least one full layer
            if min(abs(x - e) for e in edges_x) > 3.5:
                assert path > 7.6, (x, y, path)
    assert n_open > 100


def test_interleaf_gap_is_covered_by_other_layer():
    """Rays through a proximal interleaf gap hit a distal leaf and vice
    versa, because the layers are offset by half a leaf."""
    mlc = halcyon_like(rtip=8.0, gap=0.05)
    mlc.set_positions([[(0.0, 0.0)] * 29, [(0.0, 0.0)] * 28])
    for k in range(-13, 14):
        for yb in (k + 0.5, float(k)):     # proximal and distal gaps
            path = tungsten_path(mlc, -7.3, yb)
            assert path > 7.0, (yb, path)


if __name__ == "__main__":
    import inspect
    mod = sys.modules[__name__]
    for name, fn in inspect.getmembers(mod, inspect.isfunction):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
