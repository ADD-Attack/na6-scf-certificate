"""ivpbe.py (ticket 20261130-producer-es-h1-phase2, bar 2/5): rigorous interval PBE (unpolarized) with first and second
derivatives in (rho, sigma), vectorized over grid points.

Interval arithmetic (class I): arrays lo <= hi of doubles.  + - * / are IEEE correctly rounded, so one nextafter outward
after every operation gives a rigorous enclosure.  Transcendental functions (cbrt, sqrt, log, log1p, exp, expm1) are all
monotone increasing; each endpoint is evaluated in python-flint arb (rigorous ball arithmetic) and the ball's lower/upper
end is rounded outward to a double.  No libm call enters an enclosure.  Constants come from arb (pi, ln 2, cube roots)
or from the decimal literal via exact Fraction comparison (fdown/fup).

Jet2: value, gradient and Hessian with respect to (rho, sigma); f = rho * eps_xc(rho, sigma), the energy density
per volume.  The derivative rules are the chain rule applied to enclosures, so every component is an enclosure of
the true derivative over the input box.

PBE constants (as in libxc gga_x_pbe / gga_c_pbe with lda_c_pw_mod):
  kappa = 0.804, beta = 0.06672455060314922, mu = beta pi^2 / 3, gamma = (1 - ln 2) / pi^2,
  PW92 (modified) unpolarized: A = 0.0310907, alpha1 = 0.21370, beta1..4 = 7.5957, 3.5876, 1.6382, 0.49294.
"""
from fractions import Fraction
import numpy as np
from flint import arb

DN = lambda a: np.nextafter(a, -np.inf)
UP = lambda a: np.nextafter(a, np.inf)


def fdown(c):
    f = float(c); return f if Fraction(f) <= Fraction(c) else float(np.nextafter(f, -np.inf))


def fup(c):
    f = float(c); return f if Fraction(f) >= Fraction(c) else float(np.nextafter(f, np.inf))


def _alo(b): return float(np.nextafter(float(b.lower()), -np.inf))
def _ahi(b): return float(np.nextafter(float(b.upper()), np.inf))


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        lo = np.asarray(lo, dtype=float); hi = lo if hi is None else np.asarray(hi, dtype=float)
        self.lo, self.hi = lo, hi

    @staticmethod
    def const(c):
        """enclosure of a real constant: c is a decimal string, int, Fraction or arb"""
        if isinstance(c, arb): return I(np.array(_alo(c)), np.array(_ahi(c)))
        return I(np.array(fdown(c)), np.array(fup(c)))

    def _c(o): return o if isinstance(o, I) else I.const(o)

    def __add__(a, b): 
        if isinstance(b, Jet2): return NotImplemented
        b = I._c(b); return I(DN(a.lo + b.lo), UP(a.hi + b.hi))
    __radd__ = __add__
    def __neg__(a): return I(-a.hi, -a.lo)
    def __sub__(a, b): 
        if isinstance(b, Jet2): return NotImplemented
        b = I._c(b); return I(DN(a.lo - b.hi), UP(a.hi - b.lo))
    def __rsub__(a, b): return I._c(b) - a

    def __mul__(a, b):
        if isinstance(b, Jet2): return NotImplemented
        b = I._c(b)
        p = np.stack(np.broadcast_arrays(a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi))
        return I(DN(p.min(0)), UP(p.max(0)))
    __rmul__ = __mul__

    def recip(a):
        assert np.all((a.lo > 0) | (a.hi < 0)), 'interval division by a range containing 0'
        return I(DN(1.0 / a.hi), UP(1.0 / a.lo))

    def __truediv__(a, b):
        if isinstance(b, Jet2): return NotImplemented
        return a * I._c(b).recip()
    def __rtruediv__(a, b): return I._c(b) * a.recip()

    def sq(a):
        lo2, hi2 = a.lo * a.lo, a.hi * a.hi
        m = np.maximum(lo2, hi2); z = (a.lo <= 0) & (a.hi >= 0)
        return I(np.where(z, 0.0, DN(np.minimum(lo2, hi2))), UP(m))

    def mag(a): return np.maximum(np.abs(a.lo), np.abs(a.hi))

    def _mono(a, fn, dom_lo=None):
        if dom_lo is not None: assert np.all(a.lo > dom_lo), 'outside domain'
        flo = np.ravel(a.lo); fhi = np.ravel(a.hi)
        lo = np.empty(flo.size); hi = np.empty(fhi.size)
        for k in range(flo.size):
            lo[k] = _alo(fn(arb(float(flo[k]))))
            hi[k] = _ahi(fn(arb(float(fhi[k]))))
        return I(lo.reshape(a.lo.shape), hi.reshape(a.hi.shape))

    def cbrt(a): return a._mono(lambda x: x.root(3), 0.0)
    def sqrt(a): return a._mono(lambda x: x.sqrt(), 0.0)
    def log(a): return a._mono(lambda x: x.log(), 0.0)
    def log1p(a): return a._mono(lambda x: x.log1p(), -1.0)
    def exp(a): return a._mono(lambda x: x.exp())
    def expm1(a): return a._mono(lambda x: x.expm1())

    def contains(a, x, rel=0.0):
        return np.all((a.lo <= x) & (x <= a.hi))


class Jet2:
    """value v, gradient (d0, d1) and Hessian (h00, h01, h11) w.r.t. (rho, sigma); all components are I."""
    __slots__ = ('v', 'd0', 'd1', 'h00', 'h01', 'h11')

    def __init__(self, v, d0, d1, h00, h01, h11):
        self.v, self.d0, self.d1, self.h00, self.h01, self.h11 = v, d0, d1, h00, h01, h11

    @staticmethod
    def var(x, k):
        z = I(np.zeros_like(x.lo)); o = I(np.ones_like(x.lo))
        return Jet2(x, o if k == 0 else z, z if k == 0 else o, z, z, z)

    def _c(o, like):
        if isinstance(o, Jet2): return o
        c = I._c(o); z = I(np.zeros_like(like.v.lo))
        return Jet2(c + z, z, z, z, z, z)

    def __add__(a, b):
        b = Jet2._c(b, a)
        return Jet2(a.v + b.v, a.d0 + b.d0, a.d1 + b.d1, a.h00 + b.h00, a.h01 + b.h01, a.h11 + b.h11)
    __radd__ = __add__

    def __neg__(a): return Jet2(-a.v, -a.d0, -a.d1, -a.h00, -a.h01, -a.h11)
    def __sub__(a, b): return a + (-Jet2._c(b, a))
    def __rsub__(a, b): return Jet2._c(b, a) + (-a)

    def __mul__(a, b):
        if not isinstance(b, Jet2):
            c = I._c(b); return Jet2(a.v * c, a.d0 * c, a.d1 * c, a.h00 * c, a.h01 * c, a.h11 * c)
        return Jet2(a.v * b.v, a.d0 * b.v + a.v * b.d0, a.d1 * b.v + a.v * b.d1,
                    a.h00 * b.v + (a.d0 * b.d0) * 2 + a.v * b.h00,
                    a.h01 * b.v + a.d0 * b.d1 + a.d1 * b.d0 + a.v * b.h01,
                    a.h11 * b.v + (a.d1 * b.d1) * 2 + a.v * b.h11)
    __rmul__ = __mul__

    def unary(a, f0, f1, f2):
        """chain rule with enclosures f0, f1, f2 of f, f', f'' over a.v"""
        return Jet2(f0, f1 * a.d0, f1 * a.d1, f2 * a.d0.sq() + f1 * a.h00, f2 * (a.d0 * a.d1) + f1 * a.h01,
                    f2 * a.d1.sq() + f1 * a.h11)

    def recip(a):
        r = a.v.recip(); return a.unary(r, -(r.sq()), r.sq() * r * 2)

    def __truediv__(a, b):
        if not isinstance(b, Jet2): return a * I._c(b).recip()
        return a * b.recip()

    def __rtruediv__(a, b): return Jet2._c(b, a) * a.recip()

    def cbrt(a):
        c = a.v.cbrt(); r = a.v.recip()
        return a.unary(c, c * r * Fraction(1, 3), c * r.sq() * Fraction(-2, 9))

    def sqrt(a):
        s = a.v.sqrt(); return a.unary(s, s.recip() * Fraction(1, 2), (s * a.v).recip() * Fraction(-1, 4))

    def log(a):
        r = a.v.recip(); return a.unary(a.v.log(), r, -(r.sq()))

    def log1p(a):
        r = (a.v + 1).recip(); return a.unary(a.v.log1p(), r, -(r.sq()))

    def exp(a):
        e = a.v.exp(); return a.unary(e, e, e)

    def expm1(a):
        e = a.v.exp(); return a.unary(a.v.expm1(), e, e)


PI = arb.pi()
C = dict(
    cx=I.const(-arb(3) / 4 * (arb(3) / PI).root(3)),          # rho eps_x^LDA = cx rho^(4/3)
    s2c=I.const(1 / (4 * (3 * PI * PI) ** (arb(2) / 3))),     # s^2 = s2c sigma / rho^(8/3)
    kappa=I.const('0.804'),
    mu=I.const(arb('0.06672455060314922') * PI * PI / 3),
    beta=I.const('0.06672455060314922'),
    gamma=I.const((1 - arb(2).log()) / (PI * PI)),
    rsc=I.const((3 / (4 * PI)).root(3)),                      # rs = rsc rho^(-1/3)
    kfc=I.const((3 * PI * PI).root(3)),                       # kF = kfc rho^(1/3)
    t2c=I.const(PI / 16),                                     # t^2 = t2c sigma / (kF rho^2)
    a=I.const('0.0310907'), a1=I.const('0.21370'),
    b1=I.const('7.5957'), b2=I.const('3.5876'), b3=I.const('1.6382'), b4=I.const('0.49294'))


def pbe(rho, sig):
    """rho, sig: I (rho > 0, sig >= 0).  Returns Jet2 of f = rho*(eps_x + eps_c) w.r.t. (rho, sigma)."""
    r = Jet2.var(rho, 0); s = Jet2.var(sig, 1)
    r13 = r.cbrt(); r43 = r * r13; r83 = r43 * r43
    # exchange
    s2 = s * C['s2c'] / r83
    Fx = (C['kappa'] + 1) - C['kappa'] / (s2 * (C['mu'] / C['kappa']) + 1)
    fx = r43 * C['cx'] * Fx
    # PW92 correlation (modified constants), unpolarized
    rs = r13.recip() * C['rsc']; srs = rs.sqrt()
    den = (srs * C['b1'] + rs * C['b2'] + rs * srs * C['b3'] + rs * rs * C['b4']) * (C['a'] * 2)
    ec = -(rs * C['a1'] + 1) * (C['a'] * 2) * den.recip().log1p()
    # PBE gradient correction H (phi = 1)
    kF = r13 * C['kfc']
    t2 = s * C['t2c'] / (kF * r * r)
    bg = C['beta'] / C['gamma']
    A = bg / (-(ec / C['gamma'])).expm1()
    At2 = A * t2
    H = (t2 * bg * (At2 + 1) / (At2 + At2 * At2 + 1)).log1p() * C['gamma']
    return fx + r * (ec + H)
