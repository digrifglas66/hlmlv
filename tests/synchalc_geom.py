"""Python reference model of the SYNCHALC geometry routines.

This mirrors, line by line, the algorithms in CMs/SYNCHALC_cm.mortran
(SETLF, LFINT, LFNEAR and the candidate-leaf search used by HOWFAR) so
that the mathematics can be tested without an EGSnrc installation.
Coordinates are (a, b, z): a = leaf travel direction, b = across leaves.
"""

import math
import re
from dataclasses import dataclass, field

HUGE = 1.0e30
EPS = 1.0e-9


@dataclass
class Layer:
    nl: int
    zmn: float
    zthick: float
    wprj: float
    yoff: float | None = None   # None -> centred (input value 0)
    gap: float = 0.0
    rtip: float = 0.0
    llen: float = 0.0           # 0 -> 2*rmax


@dataclass
class MLC:
    layers: list
    zfoc: float = 0.0
    ziso: float = 100.0
    ipos: int = 0
    rmax: float = 20.0
    # derived per layer
    zmx: list = field(default_factory=list)
    zmd: list = field(default_factory=list)
    sa: list = field(default_factory=list)
    sb: list = field(default_factory=list)
    csa: list = field(default_factory=list)
    csb: list = field(default_factory=list)
    prj: list = field(default_factory=list)   # prj[L][j][ib]
    xc: list = field(default_factory=list)
    ts: list = field(default_factory=list)
    cts: list = field(default_factory=list)
    xbk: list = field(default_factory=list)

    def __post_init__(self):
        dproj = self.ziso - self.zfoc
        for lay in self.layers:
            if lay.yoff is None:
                lay.yoff = -0.5 * lay.nl * lay.wprj
            if lay.llen <= 0:
                lay.llen = 2.0 * self.rmax
            if lay.rtip > 0:
                assert lay.rtip >= 0.5 * lay.zthick
            zmx = lay.zmn + lay.zthick
            zmd = lay.zmn + 0.5 * lay.zthick
            self.zmx.append(zmx)
            self.zmd.append(zmd)
            gp = 0.5 * lay.gap * dproj / (zmd - self.zfoc)
            w = lay.wprj
            sa = [(lay.yoff + (j - 1) * w + gp) / dproj
                  for j in range(1, lay.nl + 1)]
            sb = [(lay.yoff + j * w - gp) / dproj
                  for j in range(1, lay.nl + 1)]
            self.sa.append(sa)
            self.sb.append(sb)
            self.csa.append([1 / math.sqrt(1 + s * s) for s in sa])
            self.csb.append([1 / math.sqrt(1 + s * s) for s in sb])
            n = lay.nl
            self.prj.append([[0.0, 0.0] for _ in range(n)])
            self.xc.append([[0.0, 0.0] for _ in range(n)])
            self.ts.append([[0.0, 0.0] for _ in range(n)])
            self.cts.append([[1.0, 1.0] for _ in range(n)])
            self.xbk.append([[0.0, 0.0] for _ in range(n)])

    # ------------------------------------------------------------ SETLF
    def set_positions(self, pos):
        """pos[L] = list of (neg, pos) per leaf pair, in input units."""
        for L, lay in enumerate(self.layers):
            for j in range(lay.nl):
                for ib in range(2):
                    self.prj[L][j][ib] = pos[L][j][ib]
                    self.setlf(L, j, ib)

    def setlf(self, L, j, ib):
        lay = self.layers[L]
        dproj = self.ziso - self.zfoc
        zc = self.zmd[L] - self.zfoc
        xcan = self.prj[L][j][ib] if ib == 0 else -self.prj[L][j][ib]
        r = lay.rtip
        if r > 0:
            if self.ipos == 0:
                m = xcan / dproj
                self.xc[L][j][ib] = m * zc - r * math.sqrt(1 + m * m)
            else:
                self.xc[L][j][ib] = xcan - r
            apex = self.xc[L][j][ib] + r
        else:
            m = xcan / dproj if self.ipos == 0 else xcan / zc
            self.ts[L][j][ib] = m
            self.cts[L][j][ib] = 1 / math.sqrt(1 + m * m)
            apex = m * zc
        self.xbk[L][j][ib] = apex - lay.llen

    # ------------------------------------------------------------ LFINT
    def lfint(self, L, j, ib, p, u):
        """Interval (tlo, thi) of ray p+t*u inside leaf, or None."""
        pa0, pb, pz = p
        ua0, ub, uz = u
        lay = self.layers[L]
        st = {"tlo": -HUGE, "thi": HUGE, "empty": False}

        def clip(dn, dnum):
            if dn > 0:
                t = dnum / dn
                if t < st["thi"]:
                    st["thi"] = t
            elif dn < 0:
                t = dnum / dn
                if t > st["tlo"]:
                    st["tlo"] = t
            elif dnum < 0:
                st["empty"] = True

        pa, ua = (pa0, ua0) if ib == 0 else (-pa0, -ua0)
        clip(-uz, pz - lay.zmn)
        clip(uz, self.zmx[L] - pz)
        s = self.sa[L][j]
        clip(-ub + s * uz, pb - s * (pz - self.zfoc))
        s = self.sb[L][j]
        clip(ub - s * uz, s * (pz - self.zfoc) - pb)
        clip(-ua, pa - self.xbk[L][j][ib])
        if st["empty"] or st["tlo"] >= st["thi"]:
            return None
        r = lay.rtip
        if r <= 0:
            s = self.ts[L][j][ib]
            clip(ua - s * uz, s * (pz - self.zfoc) - pa)
            if st["empty"] or st["tlo"] >= st["thi"]:
                return None
            return st["tlo"], st["thi"]
        tlo, thi = st["tlo"], st["thi"]
        xc = self.xc[L][j][ib]
        ihe = False
        hlo, hhi = tlo, thi
        if ua > 0:
            hhi = min(hhi, (xc - pa) / ua)
        elif ua < 0:
            hlo = max(hlo, (xc - pa) / ua)
        elif pa > xc:
            ihe = True
        if hlo >= hhi:
            ihe = True
        ide = False
        dx = pa - xc
        dz = pz - self.zmd[L]
        aq = ua * ua + uz * uz
        bq = dx * ua + dz * uz
        cq = dx * dx + dz * dz - r * r
        if aq > 0:
            disc = bq * bq - aq * cq
            if disc <= 0:
                ide = True
            else:
                qq = -(bq + math.copysign(math.sqrt(disc), bq))
                t1, t2 = qq / aq, cq / qq
                if t1 > t2:
                    t1, t2 = t2, t1
        else:
            if cq <= 0:
                t1, t2 = -HUGE, HUGE
            else:
                ide = True
        if not ide:
            dlo, dhi = max(tlo, t1), min(thi, t2)
            if dlo >= dhi:
                ide = True
        if not ihe and not ide:
            return min(hlo, dlo), max(hhi, dhi)
        if not ihe:
            return hlo, hhi
        if not ide:
            return dlo, dhi
        return None

    # ----------------------------------------------------------- LFNEAR
    def lfnear(self, L, j, ib, p):
        pa0, pb, pz = p
        lay = self.layers[L]
        pa = pa0 if ib == 0 else -pa0
        g = max(lay.zmn - pz, pz - self.zmx[L])
        s = self.sa[L][j]
        g = max(g, (s * (pz - self.zfoc) - pb) * self.csa[L][j])
        s = self.sb[L][j]
        g = max(g, (pb - s * (pz - self.zfoc)) * self.csb[L][j])
        g = max(g, self.xbk[L][j][ib] - pa)
        r = lay.rtip
        if r <= 0:
            s = self.ts[L][j][ib]
            gt = (pa - s * (pz - self.zfoc)) * self.cts[L][j][ib]
        else:
            xc = self.xc[L][j][ib]
            rho = math.hypot(pa - xc, pz - self.zmd[L])
            if pa <= xc or rho <= r:
                gt = -max(xc - pa, r - rho)
            else:
                gt = min(pa - xc, rho - r)
        return max(g, gt)

    # -------------------------------------------- independent membership
    def inside(self, L, j, ib, p):
        """Direct point-in-leaf test from the geometric description
        (independent of lfint/lfnear)."""
        a, b, z = p
        lay = self.layers[L]
        if not (lay.zmn <= z <= self.zmx[L]):
            return False
        t = z - self.zfoc
        if not (self.sa[L][j] * t <= b <= self.sb[L][j] * t):
            return False
        ac = a if ib == 0 else -a
        if ac < self.xbk[L][j][ib]:
            return False
        if lay.rtip > 0:
            xt = self.xc[L][j][ib] + math.sqrt(
                max(0.0, lay.rtip ** 2 - (z - self.zmd[L]) ** 2))
        else:
            xt = self.ts[L][j][ib] * t
        return ac <= xt

    def nleaves(self):
        for L, lay in enumerate(self.layers):
            for j in range(lay.nl):
                for ib in range(2):
                    yield L, j, ib

    # ------------------------------------------- HOWFAR candidate search
    def candidates(self, L, p, u, best):
        """Leaf indices HOWFAR would test in layer L (0-based j)."""
        pa, pb, pz = p
        ua, ub, uz = u
        lay = self.layers[L]
        if uz > 0:
            ta = (lay.zmn - pz) / uz
            tb = (self.zmx[L] - pz) / uz
        elif uz < 0:
            ta = (self.zmx[L] - pz) / uz
            tb = (lay.zmn - pz) / uz
        else:
            if pz < lay.zmn or pz > self.zmx[L]:
                return []
            ta, tb = 0.0, HUGE
        ta = max(ta, 0.0)
        tb = min(tb, best)
        if ta > tb + EPS:
            return []
        dproj = self.ziso - self.zfoc
        qa = (pb + ta * ub) / (pz + ta * uz - self.zfoc)
        qb = (pb + tb * ub) / (pz + tb * uz - self.zfoc)
        qa = (qa * dproj - lay.yoff) / lay.wprj
        qb = (qb * dproj - lay.yoff) / lay.wprj
        qa = max(-2.0, min(qa, lay.nl + 2.0))
        qb = max(-2.0, min(qb, lay.nl + 2.0))
        ja = math.floor(qa) + 1
        jb = math.floor(qb) + 1
        jlo = max(1, min(ja, jb) - 1)
        jhi = min(lay.nl, max(ja, jb) + 1)
        return list(range(jlo - 1, jhi))

    def howfar_air(self, p, u, ustep, zfront, zback):
        """Air-region HOWFAR: returns (step, leaf or None or 'exit')."""
        best = ustep
        hit = None
        uz = u[2]
        tz = HUGE
        if uz > 0:
            tz = (zback - p[2]) / uz
        elif uz < 0:
            tz = (zfront - p[2]) / uz
        if uz != 0 and tz <= 0:
            tz = 1e-16
        if uz != 0 and tz <= best:
            best, hit = tz, "exit"
        for L in range(len(self.layers)):
            for j in self.candidates(L, p, u, best):
                for ib in range(2):
                    iv = self.lfint(L, j, ib, p, u)
                    if iv and iv[1] > EPS and iv[0] < best:
                        best = max(iv[0], 0.0)
                        hit = (L, j, ib)
        return best, hit


# --------------------------------------------------------------------------
# Sequence files and per-history leaf selection (RDLINE, RDPOS, SETCMP)
# --------------------------------------------------------------------------
def _rdline(lines):
    """Next line that is not blank and not a comment (first non-blank
    character is a hash), like RDLINE."""
    for line in lines:
        s = line.strip()
        if s and not s.startswith("#"):
            return line
    raise EOFError


def _list_read(line, n):
    """Imitates a Fortran list-directed read of n numbers: values are
    separated by commas and/or blanks; reading stops after n values.
    Raises ValueError if fewer than n numbers are available."""
    toks = [t for t in re.split(r"[,\s]+", line.strip()) if t != ""]
    if len(toks) < n:
        raise ValueError
    return [float(t) for t in toks[:n]]


def _rdpos(lines, nls):
    out = []
    for nl in nls:
        lay = []
        while len(lay) < nl:
            line = _rdline(lines)
            try:
                neg, pos, _ = _list_read(line, 3)
                # Fortran list-directed input of an INTEGER rejects 3.0
                tok = [t for t in re.split(r"[,\s]+", line.strip()) if t][2]
                if not re.fullmatch(r"[+-]?\d+", tok):
                    raise ValueError
                num = int(tok)
            except ValueError:
                neg, pos = _list_read(line, 2)
                num = 1
            num = max(num, 1)
            lay.extend([(neg, pos)] * min(num, nl - len(lay)))
        out.append(lay)
    return out


def read_sequence(path, nls):
    """Returns [(fidx, positions)] with positions[L][j] = (neg, pos)."""
    with open(path) as f:
        lines = iter(f.read().splitlines())
    _rdline(lines)                          # title
    nfld = int(_list_read(_rdline(lines), 1)[0])
    fields = []
    for _ in range(nfld):
        fidx = _list_read(_rdline(lines), 1)[0]
        fields.append((fidx, _rdpos(lines, nls)))
    return fields


def select_positions(fields, r, mode):
    """Leaf positions used for a history with MU index r (SETCMP)."""
    fidx = [f[0] for f in fields]
    if r <= fidx[0]:
        i = 0
    else:
        lo, hi = 0, len(fidx) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if fidx[mid] >= r:
                hi = mid
            else:
                lo = mid
        i = hi
    if mode == 2 or i == 0:
        return fields[i][1]
    di = fidx[i] - fidx[i - 1]
    f = (r - fidx[i - 1]) / di if di > 0 else 1.0
    f = max(0.0, min(1.0, f))
    a, b = fields[i - 1][1], fields[i][1]
    return [[(a[L][j][0] + f * (b[L][j][0] - a[L][j][0]),
              a[L][j][1] + f * (b[L][j][1] - a[L][j][1]))
             for j in range(len(a[L]))] for L in range(len(a))]
