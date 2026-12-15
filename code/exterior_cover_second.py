# Second interval cover of the exterior region, written separately from global_exterior_cover.js.
# Statement: for every (rho,t) in [0,.98]x[0,3] outside R=[.280,.288]x[.764,.772],
#   min_v W(rho,t,v) < exp(.571578/2).
# Method: mpmath interval arithmetic (iv: +,-,*,/,sqrt,exp,pi with directed rounding);
# Phi by its alternating Taylor series with explicit remainder; atan by argument halving
# and the alternating series with explicit remainder; Phi_2(t,t;rho) at box centres by
# Owen's T:  Phi_2(t,t;rho) = Phi(t) - 2 T(t,b),  b = sqrt((1-rho)/(1+rho)),
# T by Owen's series with the alternating remainder bound.  On each box the trial v is a
# rational multiple of 1/4000 chosen by floating point at the centre (selection only);
# W(box) <= W(centre) + sup|W_rho| * halfwidth_rho + sup|W_t| * halfwidth_t, the sups
# taken by interval evaluation of the derivative formulas over the whole box, with Phi
# over an interval taken from its monotonicity.  Boxes meeting R are cut along R's edges
# and the part inside R is dropped.  Endpoints are exact Fractions.
import math, time, sys
from fractions import Fraction as F
from mpmath import iv
iv.prec = 96
ONE = iv.mpf(1); TWO = iv.mpf(2); PI = iv.pi
SQ2PI = iv.sqrt(2*PI)

def ivF(q):  # rigorous enclosure of a Fraction
    return iv.mpf(q.numerator)/iv.mpf(q.denominator)

def hull(a, b): return iv.mpf([a.a, b.b])
def lo(x): return iv.mpf(x.a)
def hi(x): return iv.mpf(x.b)

# --- Phi at a point (degenerate or thin interval x, 0 <= x <= 3.2) -----------------
NPHI = 50
def Phi_pt(x):
    assert x.b <= 3.2 and x.a >= -3.2
    x2 = x*x; term = x; s = iv.mpf(0)
    for n in range(NPHI):
        s += term/(2*n+1)
        term = -term*x2/(2*(n+1))
    # remainder: alternating, terms decreasing in modulus from n=NPHI on (x^2 <= 10.24)
    rem = abs(term).b/(2*NPHI+1)
    s += iv.mpf([-rem, rem])
    return iv.mpf(0.5) + s/SQ2PI

def Phi_int(x):  # Phi increasing
    return hull(Phi_pt(lo(x)), Phi_pt(hi(x)))

def phi(x): return iv.exp(-x*x/2)/SQ2PI   # x*x fine for x >= 0

# --- atan for 0 <= x (interval) ------------------------------------------------------
def atan_iv(x):
    assert x.a >= 0
    k = 0
    while x.b > 0.125:
        x = x/(ONE + iv.sqrt(ONE + x*x)); k += 1
    x2 = x*x; term = x; s = iv.mpf(0)
    N = 30
    for n in range(N):
        s += term/(2*n+1); term = -term*x2
    rem = abs(term).b/(2*N+1)
    s += iv.mpf([-rem, rem])
    return s*(2**k)

# --- Owen's T(h,a), 0<=a<=1, h<=3.2 ---------------------------------------------------
def owenT(h, a):
    x = h*h/2; ex = iv.exp(-x)
    s = iv.mpf(0); pois = iv.mpf(0); xi = ONE; ap = a; a2 = a*a
    N = 60
    for j in range(N):
        pois += xi; xi = xi*x/(j+1)           # pois = sum_{i<=j} x^i/i!
        Qj = ONE - ex*pois
        s += (-1)**j * ap*Qj/(2*j+1)
        ap = ap*a2
    # remainder <= a^{2N+1} Q_N/(2N+1) <= x^{N+1}/(N+1)!/(2N+1); xi now = x^N/N!
    rem = (xi*x/(N+1)).b/(2*N+1)
    s += iv.mpf([-rem, rem])
    return (atan_iv(a) - s)/(2*PI)

def P2_pt(r, t):
    b = iv.sqrt((ONE-r)/(ONE+r))
    return Phi_pt(t) - 2*owenT(t, b)

# --- e^{L(v)} for rational v ---------------------------------------------------------
_eL = {}
def eL(vq):
    if vq not in _eL:
        v = ivF(vq); s1 = iv.sqrt(ONE - v*v)
        acosmv = PI/2 + atan_iv(v/s1)        # arccos(-v) = pi/2 + arcsin v
        _eL[vq] = 2*acosmv/(PI*s1)
    return _eL[vq]

def Wparts(r, t, vq, interval):
    v = ivF(vq); eLv = eL(vq)
    E = ONE - r*r; R1 = ONE + r
    b = iv.sqrt((ONE-r)/R1); bt = b*t
    Pb = Phi_int(bt) if interval else Phi_pt(bt)
    q = ONE - v*r
    A = iv.exp(-t*t/2)*iv.sqrt(q)
    B = iv.exp(-t*t/R1)*q*eLv/(4*iv.sqrt(E))
    W1 = A*Pb
    return E, R1, b, bt, Pb, q, A, B, W1, v

def W_centre(r, t, vq):
    E, R1, b, bt, Pb, q, A, B, W1, v = Wparts(r, t, vq, False)
    return P2_pt(r, t) + W1 + B

def grad_box(r, t, vq):
    E, R1, b, bt, Pb, q, A, B, W1, v = Wparts(r, t, vq, True)
    phibt = phi(bt)
    p2r = iv.exp(-t*t/R1)/(2*PI*iv.sqrt(E))
    p2t = 2*phi(t)*Pb
    Wr = p2r - W1*v/(2*q) - A*phibt*bt/E + B*(t*t/(R1*R1) - v/q + r/E)
    Wt = p2t + A*phibt*b - t*W1 - 2*t*B/R1
    return Wr, Wt

# --- float helper for choosing v ------------------------------------------------------
def fPhi(x): return 0.5*(1+math.erf(x/math.sqrt(2)))
def fW(r, t, v):
    b = math.sqrt((1-r)/(1+r)); q = 1-v*r
    return math.exp(-t*t/2)*fPhi(b*t)*math.sqrt(q) + math.exp(-t*t/(1+r))*q*2*math.acos(-v)/(math.pi*math.sqrt(1-v*v))/(4*math.sqrt(1-r*r))
def choose_v(r, t):
    a, b = 0.0, 0.999
    g = (math.sqrt(5)-1)/2
    for _ in range(60):
        c, d = b-g*(b-a), a+g*(b-a)
        if fW(r,t,c) < fW(r,t,d): b = d
        else: a = c
    v = (a+b)/2
    return F(int(round(v*4000)), 4000)

# --- cover ----------------------------------------------------------------------------
Rr = (F(280,1000), F(288,1000)); Rt = (F(764,1000), F(772,1000))
target = iv.exp(iv.mpf(571578)/iv.mpf(2000000))
TLO = target.a

def main():
    t0 = time.time()
    stack = []
    nr, nt = 7, 12
    for i in range(nr):
        for j in range(nt):
            stack.append((F(98,100)*i/nr, F(98,100)*(i+1)/nr, F(3)*j/nt, F(3)*(j+1)/nt, 0))
    stats = dict(tested=0, accepted=0, cut_for_R=0, dropped_inside_R=0, unresolved=0, maxdepth=0)
    worst = None; worst_box = None; unresolved = []
    while stack:
        a, b, c, d, dep = stack.pop()
        stats['tested'] += 1
        # inside R: drop
        if a >= Rr[0] and b <= Rr[1] and c >= Rt[0] and d <= Rt[1]:
            stats['dropped_inside_R'] += 1; continue
        # meets interior of R: cut along R's edges
        if a < Rr[1] and b > Rr[0] and c < Rt[1] and d > Rt[0]:
            xs = sorted(set([a, b] + [z for z in Rr if a < z < b]))
            ys = sorted(set([c, d] + [z for z in Rt if c < z < d]))
            if len(xs) > 2 or len(ys) > 2:
                stats['cut_for_R'] += 1
                for i in range(len(xs)-1):
                    for j in range(len(ys)-1):
                        stack.append((xs[i], xs[i+1], ys[j], ys[j+1], dep+1))
                continue
        stats['maxdepth'] = max(stats['maxdepth'], dep)
        rm, tm = (a+b)/2, (c+d)/2
        vq = choose_v(float(rm), float(tm))
        Wc = W_centre(ivF(rm), ivF(tm), vq)
        rbox = iv.mpf([ivF(a).a, ivF(b).b]); tbox = iv.mpf([ivF(c).a, ivF(d).b])
        Wr, Wt = grad_box(rbox, tbox, vq)
        gr = max(abs(Wr.a), abs(Wr.b)); gt = max(abs(Wt.a), abs(Wt.b))
        hr = ivF((b-a)/2); ht = ivF((d-c)/2)
        U = Wc + iv.mpf(gr)*hr + iv.mpf(gt)*ht
        if U.b < TLO:
            stats['accepted'] += 1
            if worst is None or U.b > worst: worst, worst_box = U.b, (a, b, c, d, vq)
            continue
        if dep >= 60:
            stats['unresolved'] += 1; unresolved.append((a, b, c, d)); continue
        if (iv.mpf(gr)*hr).b >= (iv.mpf(gt)*ht).b:
            m = (a+b)/2; stack += [(a, m, c, d, dep+1), (m, b, c, d, dep+1)]
        else:
            m = (c+d)/2; stack += [(a, b, c, m, dep+1), (a, b, m, d, dep+1)]
    # tails, rigorous
    tTail = ONE + iv.mpf(1.5)*iv.exp(iv.mpf(-4.5))
    tc = ONE/(iv.mpf('0.7')*SQ2PI)   # interval containing the maximiser of Phi(t)+.7exp(-t^2/2)
    rhoTail = Phi_pt(tc) + iv.mpf('0.7')*iv.exp(-tc*tc/2)
    print("stats", stats)
    print("worst accepted upper bound", worst, "box", [str(z) for z in worst_box])
    print("target lower end", TLO)
    print("tail t>=3 upper", tTail.b, " tail rho>=.98 upper", rhoTail.b)
    print("unresolved", unresolved[:10])
    print("time %.1f s" % (time.time()-t0))

def selftest():
    import mpmath
    mpmath.mp.dps = 30
    for (r, t) in [(.283805135, .767949123), (.9, 2.5), (.05, .1), (.5, 0.0), (.98, 3.0)]:
        Pi = P2_pt(ivF(F(r).limit_denominator(10**12)), ivF(F(t).limit_denominator(10**12)))
        # float value via the Plackett integral, for comparison
        A = mpmath.asin(r)
        Pq = mpmath.ncdf(t)**2 + mpmath.quad(lambda th: mpmath.exp(-t*t/(1+mpmath.sin(th))), [0, A])/(2*mpmath.pi)
        print("P2 check", r, t, Pi, Pq)
    # derivative formulas vs finite differences
    r, t, vq = 0.4, 1.1, F(1, 5)
    def Wf(r, t):
        return float(W_centre(ivF(F(r).limit_denominator(10**12)), ivF(F(t).limit_denominator(10**12)), vq).mid)
    h = 1e-6
    Wr, Wt = grad_box(ivF(F(r).limit_denominator(10**9)), ivF(F(t).limit_denominator(10**9)), vq)
    print("Wr", Wr, (Wf(r+h, t)-Wf(r-h, t))/(2*h))
    print("Wt", Wt, (Wf(r, t+h)-Wf(r, t-h))/(2*h))

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test": selftest()
    else: main()
