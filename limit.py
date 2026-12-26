"""Five-part partitions beyond the tetrahedral cone threshold.

Integer bounds for transfers, mixed pairs and witness projections.
See LIMIT.md for the run commands and notation.
"""

from functools import lru_cache
from math import isqrt


def transfers():
    """Two transfers into the same cell. Length scale 10^6."""
    S = 10**6
    R = 317340*S
    D = 182660*S
    B = 534884*S
    P = 380000
    ROOT = 563330

    def cell(low=(0, 0, 0), high=(564000, 326000, 326000)):
        a, b, c = low
        b = max(b, c)
        a = max(a, b)
        A, B1, C = high
        B1 = min(B1, A)
        C = min(C, B1)
        if a > A or b > B1 or c > C:
            return None

        v = a*a + b*b + c*c
        if v > R:
            return None
        # Upper bound on the squared cone projection, followed by bounds on q.
        d = A - b
        if d >= 2*C:
            m = ((d + C)**2 + 2)//3
        else:
            m = (d*d + 1)//2 + C*C
        m = min(m, 106101*S)
        q = (a + b)**2//2
        q += max(a - B1 - 2*C, 0)**2//6
        q = max(q, v - m)
        if q > 212202*S:
            return None

        Q = min(212202*S, ((A + B1)**2 + 1)//2 + (max(A - B1 - 2*c, 0)**2 + 5)//6)
        h = max(45000, isqrt(max(0, (isqrt(S*S - Q) - ROOT)**2 - m)))
        j = isqrt(m) + 1
        if j <= 149367:
            h = max(h, 365320 - (519000*j + S - 1)//S)
        if h*h > R - v or b*S + P*h > B:
            return None
        H = isqrt(R - v) + 1

        if b > C + 50000:
            return None
        widths = (3*(A - a), 2*(B1 - b), 2*(C - c))
        return ((a, b, c), (A, B1, C), h, H, widths)

    def check(x, y):
        if x is None or y is None:
            return 0
        if settled(x, y):
            return 1
        if max(x[-1]) < max(y[-1]):
            x, y = y, x
        low, high = x[:2]
        i = max(range(3), key=x[-1].__getitem__)
        mid = (low[i] + high[i])//2
        if mid <= low[i]:
            raise ValueError((x, y))
        left = high[:i] + (mid,) + high[i + 1:]
        right = low[:i] + (mid,) + low[i + 1:]
        return 1 + check(cell(low, left), y) + check(cell(right, high), y)

    def settled(x, y):
        (a, b, c), (A, B1, C), h, H, _ = x
        (i, j, k), (I, J, K), g, G, _ = y
        if j > 300000:
            A = min(A, (B - P*h + S - 1)//S)
        if b > 300000:
            I = min(I, (B - P*g + S - 1)//S)
        return A*J + B1*I - c*k < D + h*g - S

    # The height g ranges over closed intervals of width 0.0001.
    def near():
        best = 0
        for g in range(0, 153000, 100):
            G = g + 100
            c = 311000
            if g >= 120000:
                c = max(c, isqrt((D - 45000*G)**2//(R - 45000**2) - 50*S))
            if 3*c*c + g*g > R:
                continue
            a = min(332000, isqrt(R - g*g - 2*c*c) + 1)
            b = min((isqrt(3*(R - g*g) - 2*5000**2) + 5000)//3 + 1,
                    isqrt((R - g*g - c*c)//2) + 1)
            lam = min(10000, a - c)
            # After bounding the coefficients the expression is affine in h.
            for lo, hi, e in [
                (45000, 200000, 26000), (200000, 340000, 10000), (340000, 421000, 2000)
            ]:
                for h in (lo, hi):
                    score = b*((B - P*h + S - 1)//S) + a*e + lam*(184000 + e//2) + h*G + 90*S
                    best = max(best, score)
        if best >= D - S:
            raise ValueError(best)
        return best

    print("transfers AA", check(cell(), cell()))
    print("transfers AN", near())


def mixed():
    """One controlled mixed pair. Length scale 10^9."""
    D = 10**9
    Q = D*D

    def val(i):
        return i*(D//100000)

    def sq(x):
        return x*x

    def pos(x):
        return max(x, 0)

    def up(x, y):
        return -((-x)//y)

    def root(x):
        return isqrt(x) + 1

    def ratio(x, y):
        return root(x*Q//y)

    r = val(31734)*D
    P = Q//2 - r
    B = root(Q + val(38000)**2)//2 + 1
    s = val(38000)
    R = root(r)
    d = isqrt(r - Q//4)
    k = isqrt(4*(r - Q//4)//3)

    def plus(p, q):
        n = Q + p*p + q*q
        a = D - p
        if a >= 2*q:
            return ratio(sq(a + q), 3*n)
        return ratio(a*a + 2*q*q, 2*n)

    # Lower bound on absolute height at the upper horizontal length w.
    def height(m, w):
        if m >= 0:
            z0 = isqrt(pos(Q + r - w*w - 2*root(r*(Q*Q - (Q - m*m)*w*w)//Q)))
            if 2*d*z0 <= m*w:
                return z0
        z1 = isqrt(5*Q//4 - r - w*w - up(2*m*w*(d + int(m >= 0)), D)) - D//2
        return min(z1, isqrt(Q - w*w) - D//2) if m < 0 else z1

    # A direction has ordered ratios 0 <= q <= p <= 1.
    @lru_cache(maxsize=1024)
    def patch(sign, p, b, q, c):
        p = max(p, q)
        c = min(c, b)
        if p > b or q > c:
            return
        N, M = isqrt(Q + p*p + q*q), root(Q + b*b + c*c)
        if sign == 1:
            m = max(plus(p, min(c, p)), plus(max(c, p), c))
        else:
            e = D - p - q
            m = ratio(e*e, 3*(Q + p*p + q*q)) if e >= 0 else -isqrt(e*e*Q//(3*(Q + p*p + q*q)))
        hi = min(R, ratio((r - Q//4)*Q, r*(Q - pos(m)**2)))
        for _ in range(5):
            if hi < val(31000):
                return
            h = height(m, hi)
            u = min(hi, root(pos(r - h*h)), up((B*D - s*h)*M, Q))
            if u >= hi:
                break
            hi = u
        if hi < val(31000):
            return
        h = max(val(4500), height(m, hi))
        return (p, b, q, c, N, M), (val(31000), hi, h, D//2)

    def align(X, Y):
        p, b, q, c, _, M = X
        i, j, l, t, _, N = Y
        # Lower bound on the squared norm of the cross product.
        loss = (Q*(sq(max(0, p - j, i - b)) + sq(max(0, q - t, l - c)))
                + sq(max(0, p*l - c*j, q*i - b*t)))
        return min(D, ratio((M*N)**2 - loss, (M*N)**2))

    def tighten(X, w, e, ang, pluspoint):
        p, b, q, c, N, M = X
        lo, hi, h, H = w
        _, W, t, _ = e
        k0 = up(ang*hi*W, D) - P
        if k0 < h*t:
            return
        lo = max(lo, (P + h*t)*D//(ang*W), isqrt(pos(r - H*H - 2*(k0 - h*t))))
        if lo > hi or lo*lo > r:
            return
        H = min(H, root(r - lo*lo), up(k0, t))
        C = up(ang*W, D)
        C2 = C*C + t*t
        H = min(H, up(C*root(pos(C2*r - P*P)) - P*t, C2))
        a, A = lo*D//M, up(hi*D, N)
        # Only this test needs the additional controlled witness.
        if pluspoint and q*a > val(27000)*D and H < val(16000):
            F = up(b*A, D)
            gap = A - q*a//D
            for l in (F, val(31000), val(24000), val(20000)):
                z = (P - l*B)//R
                y = z*z - sq(pos(F - l)) - up(gap*gap, 2)
                if z > 0 and y > 0:
                    h = max(h, s*l//D + isqrt(y))
        hi = min(hi, root(pos(r - h*h)))
        if H >= h and lo <= hi:
            return lo, hi, h, H

    # Bounds for the positive endpoint, including the three norm tests.
    def edge(X, w, gap):
        p, b, q, c, N, M = X
        lo, hi, h, H = w
        a, A = lo*D//M, up(hi*D, N)
        Bx, Cx = up(A*b, D), up(A*c, D)
        delta = min(gap, r - lo*lo - h*h)
        if not (a > val(44000) and A < val(49000)
                and q*a > val(15000)*D and Bx < val(22000)
                and h > val(14500) and H < val(20000)
                and (b - q)*A < val(2600)*D and A*(D + b + c) < val(86000)*D
                and a*(Q + val(21000)*q) + val(55000)*h*D > val(58700)*Q
                and delta < val(1000)*D and a*(D + p + q) + h*D > val(99000)*D
                and h*D + k*(hi*D//M)*(D + p + q)//D - gap - 2*P > val(4900)*D):
            return False
        l, m = val(46000), val(47500)
        z = (sq(pos(A + up((k + 1)*l, D) - m)) + sq(pos(Bx - k*l//D))
             + sq(pos(Cx - k*l//D)) + sq(pos(l - h - s*m//D)))
        if R*root(z) + m*B >= P*(D + 2*l)//D + val(1078)*l:
            return False
        alpha = val(18000)
        u = up(A*(D - q) - alpha*val(4600), D)
        v = Bx - alpha*val(39500)//D
        z = H - alpha*val(30000)//D
        if R*root(up(u*u, 2) + v*v + z*z) + alpha*val(600) >= (D - alpha)*P//D:
            return False
        l = val(10000)
        u = up(A*(D - q), D) - 2*l
        return R*root(up(u*u, 2) + sq(Bx - l) + sq(H - l)) + l*val(106000) < P

    # Bounds for the negative endpoint.
    def flat(X, w, gap):
        p, b, q, c, N, M = X
        lo, hi, h, H = w
        a, A = lo*D//M, up(hi*D, N)
        return (a > val(39500) and A < val(42600) and b*A < val(25000)*D
                and h > val(30000) and H < val(35000)
                and min(gap, r - lo*lo - h*h) < val(1200)*D
                and a*(p + q) > val(21000)*D and a*(D + p + q) + h*D > val(94000)*D
                and a*(D - b) > val(15700)*D
                and a*(D - b - c) > val(1500)*D
                and a*(Q + val(21000)*q) + val(55000)*h*D > val(57500)*Q)

    def check(X0, Y0):
        L = patch(1, *X0)
        G = patch(-1, *Y0)
        if L is None or G is None:
            return 1
        X, w = L
        Y, e = G
        ang = align(X, Y)
        # Alternate tightening, always starting at the positive endpoint.
        for _ in range(2):
            w = tighten(X, w, e, ang, True)
            if w is None:
                return 1
            e = tighten(Y, e, w, ang, False)
            if e is None:
                return 1
        gap = 2*(up(ang*w[1]*e[1], D) - P - w[2]*e[2])
        if gap < 0 or edge(X, w, gap) and flat(Y, e, gap):
            return 1
        z = X[:4] + Y[:4]
        i = max(range(0, 8, 2), key=lambda j: z[j + 1] - z[j])
        m = (z[i + 1] + z[i])//2
        if m <= z[i]:
            raise RuntimeError((X, w, Y, e))
        left = z[:i + 1] + (m,) + z[i + 2:]
        right = z[:i] + (m,) + z[i + 1:]
        return 1 + check(left[:4], left[4:]) + check(right[:4], right[4:])

    print("mixed", check((0, D, 0, D), (0, D, 0, D)))


def projection():
    """A negative endpoint with its original witness. Length scale 10^9."""
    S = 10**9
    Q = S*S
    r = 317340*(Q//10**6)
    P = Q//2 - r
    B = 35*S//100
    C = isqrt((Q + 2*B*B)//4) + 1
    d = isqrt((r - Q//4)//3)
    # Rows (tau, L, U, E, D, lambda) multiplied by 1000.
    ROWS = (
        (1070, 306, 450, 27, -39, 820),
        (1140, 350, 450, 37, -38, 1300),
        (1200, 375, 450, 44, -25, 1350),
        (1250, 390, 452, 50, -15, 1370),
        (1300, 405, 455, 53, -8, 1350),
        (1350, 413, 455, 59, 2, 1375),
        (1400, 421, 462, 62, 0, 1325),
        (1440, 431, 466, 62, 1, 1300),
        (1470, 439, 470, 57, -2, 1225),
        (1500, 445, 473, 55, -2, 1175),
        (1530, 451, 477, 52, -5, 1125),
        (1560, 459, 480, 48, -7, 1075),
        (1600, 467, 483, 45, -5, 1050),
        (1650, 475, 490, 44, -12, 925),
        (1700, 485, 495, 41, -14, 700),
    )
    ALPHA = tuple(x*(S//100) for x in (
        5, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42
    ))

    def psi(q, h):
        """Upper bound on the support with signed coefficient q/sqrt(3)."""
        h = max(0, h)
        if q <= 0 or q*q*Q <= 12*(r - Q//4)*h*h:
            return h*(S//2) + max(q*(d + int(q > 0)), -(r - Q//4)//2)
        return isqrt(r*(3*h*h + q*q)//3) + 1

    def check(row, lo=(0, 0, 45*S//1000), hi=(564*S//1000, 720*S//1000, S//2)):
        i, w, g = lo
        I, W, G = hi
        i = max(i, w//2)
        W = min(W, 2*I)
        v = r - i*i - w*w//2
        if i > I or w > W or v < g*g:
            return 1
        G = min(G, isqrt(v) + 1)
        # The two secondary magnitudes sum to w and differ by at most eta.
        eta = min(W, 2*I - w, isqrt(2*(v - g*g)) + 1)
        lower = max(0, r - I*I - W*W - G*G)
        upper = min(v - g*g, 2*(psi(I - w, G) - P))
        if upper < lower:
            return 1
        t, l, u, e, d0, z = row
        base = (t*W - 1000*g)*S
        f = base + 1400*upper
        if t == 2000:
            good = (1000*I < 530*S or min(9*f, 9*base + 14000*(I - 530*(S//1000))*S) < 0)
        elif t == 1000:
            good = f < 0
        else:
            test = f if t == 1070 else min(f, base + 1650*(I - l*(S//1000))*S)
            good = test < e*Q
            if 1000*I >= u*S:
                good = good and min(9*f, 9*base + 14000*(I - u*(S//1000))*S) < 9*d0*Q
            # A projection bound is needed only on the central interval.
            if good and 1000*I >= l*S and 1000*i*S - 900*upper <= u*Q and f >= -e*Q:
                good = False
                lower = max(lower, (1000*i - u*S)*S//900)
                if 1400*upper - 1000*g*S < -110*Q and f < 110*Q:
                    for a in ALPHA:
                        q = max(I - w - 2*B*a//S, eta - i)
                        cf = 2800*a - z*S
                        # Convexity reduces the height maximum to the two endpoints.
                        mx = max(z*(psi(q, h - a) - P) - 1000*a*h for h in (g, G))
                        if 2*S*(a*(t*W + z*C) + mx) + cf*(upper if cf >= 0 else lower) < 0:
                            good = True
                            break
        if good:
            return 1
        lo = (i, w, g)
        hi = (I, W, G)
        width = (10*(I - i), 10*(W - w), 9*(G - g))
        p = max(range(3), key=width.__getitem__)
        mid = (lo[p] + hi[p])//2
        if mid <= lo[p]:
            raise RuntimeError((row, lo, hi))
        left = hi[:p] + (mid,) + hi[p + 1:]
        right = lo[:p] + (mid,) + lo[p + 1:]
        return 1 + check(row, lo, left) + check(row, right, hi)

    for row in ((1000, 0, 0, 0, 0, 0),) + ROWS + ((2000, 0, 0, 0, 0, 0),):
        print("projection", row[0], check(row))


if __name__ == "__main__":
    transfers()
    mixed()
    projection()
    print("PASS")
