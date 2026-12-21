# <Cext> (azimuthal orders 0 and 1) of the generic EBCM solver in 212-bit arithmetic: tests/reference/highprec_generic.csv (mpmath, numpy)
import mpmath as mp
import numpy as np

def gauss_legendre(n, a, b):
    xs, ws = [], []
    tol = mp.mpf(2)**(-mp.mp.prec + 6)
    for i in range(1, n + 1):
        x = mp.cos(mp.pi*(i - mp.mpf(0.25))/(n + mp.mpf(0.5)))
        for it in range(200):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2*j - 1)*x*p1 - (j - 1)*p0)/j
            dp = n*(x*p1 - p0)/(x*x - 1)
            dx = p1/dp
            x -= dx
            if abs(dx) < tol:
                break
        p0, p1 = mp.mpf(1), x
        for j in range(2, n + 1):
            p0, p1 = p1, ((2*j - 1)*x*p1 - (j - 1)*p0)/j
        dp = n*(x*p1 - p0)/(x*x - 1)
        w = 2/((1 - x*x)*dp*dp)
        xs.append((b - a)/2*x + (a + b)/2)
        ws.append(w*(b - a)/2)
    return xs, ws

class Nanorod:
    def __init__(self, D, L, He):
        self.A, self.H, self.He = mp.mpf(D)/2, mp.mpf(L)/2, mp.mpf(He)
        self.Hc = self.H - self.He
    def breakpoints(self):
        return [] if self.Hc <= 0 else [mp.atan2(self.A, self.Hc)]
    def r(self, t):
        A, Hc, He = self.A, self.Hc, self.He
        co, si = mp.cos(t), mp.sin(t)
        if Hc*si > A*co: return A/si
        if He == 0: return Hc/co
        epse, epsc = He/A, Hc/A
        alpha = mp.sqrt((epse**2 - epsc**2)*si*si + co*co)
        beta = epse**2*si*si + co*co
        return (Hc*co + He*alpha)/beta
    def drdt(self, t):
        A, Hc, He = self.A, self.Hc, self.He
        co, si = mp.cos(t), mp.sin(t)
        rr = self.r(t)
        if Hc*si > A*co:
            dl = -co/si
        elif He == 0:
            dl = si/co
        else:
            epse, epsc = He/A, Hc/A
            alpha = mp.sqrt((epse**2 - epsc**2)*si*si + co*co)
            beta = epse**2*si*si + co*co
            dl = (-alpha*Hc*si + He*(epse**2 - epsc**2 - 1)*si*co)/(He*alpha*alpha + alpha*Hc*co) - 2*(epse**2 - 1)*si*co/beta
        return dl*rr

class Spheroid:
    def __init__(self, D, L):
        self.a, self.c = mp.mpf(D)/2, mp.mpf(L)/2
    def breakpoints(self):
        return []
    def r(self, t):
        return 1/mp.sqrt((mp.sin(t)/self.a)**2 + (mp.cos(t)/self.c)**2)
    def drdt(self, t):
        return (1/self.c**2 - 1/self.a**2)*mp.sin(t)*mp.cos(t)*self.r(t)**3

def geometry(shape, nquad):
    bp = shape.breakpoints()
    if not bp:
        # as THEBES: the positive half of a 2 nquad rule on (-1, 1)
        xs, ws = gauss_legendre(2*nquad, mp.mpf(-1), mp.mpf(1))
        th = [mp.acos(x) for x in xs[:nquad]][::-1]
        wt = [2*w for w in ws[:nquad]][::-1]
        return th, wt, [shape.r(t) for t in th], [shape.drdt(t) for t in th]
    edges = [mp.mpf(0)] + bp + [mp.pi/2]
    nseg = len(edges) - 1
    npts, used = [], 0
    for k in range(nseg):
        share = max(float((edges[k+1] - edges[k])/(mp.pi/2)), 0.5/nseg)
        npts.append(max(4, int(round(nquad*share)))); used += npts[-1]
    npts[-1] = max(4, npts[-1] + nquad - used)
    th, wt = [], []
    for k in range(nseg):
        xs, ws = gauss_legendre(npts[k], mp.cos(edges[k+1]), mp.cos(edges[k]))
        th += [mp.acos(x) for x in xs]; wt += [2*w for w in ws]
    order = sorted(range(len(th)), key=lambda i: th[i])
    th = [th[i] for i in order]; wt = [wt[i] for i in order]
    r = [shape.r(t) for t in th]; dr = [shape.drdt(t) for t in th]
    return th, wt, r, dr

def rb_psi(z, N):
    z = mp.mpc(z)
    nstar = N + 30 + int(2*abs(z)) + mp.mp.prec//3
    d1 = [mp.mpc(0)]*(nstar + 1)
    for n in range(nstar, 0, -1):
        nz = n/z
        d1[n-1] = nz - 1/(d1[n] + nz)
    psi = [mp.sin(z)]
    for n in range(1, N + 1):
        a = n/z - d1[n-1]; b = d1[n] + n/z
        fac = a if abs(a) >= abs(b) else 1/b
        psi.append(psi[-1]*fac)
    return psi

def rb_chi(x, N):
    chi = [-mp.cos(x), -mp.cos(x)/x - mp.sin(x)]
    for n in range(1, N):
        chi.append((2*n + 1)/x*chi[n] - chi[n-1])
    return chi[:N+1]

def angular(theta, nmax, mu):
    c, s = mp.cos(theta), mp.sin(theta)
    Pi, Tau, D = {}, {}, {}
    if mu == 0:
        p0, p1, d0, dd = mp.mpf(1), c, mp.mpf(0), -s
        Pi[1], Tau[1], D[1] = mp.mpf(0), dd, p1
        for n in range(2, nmax + 1):
            p2 = ((2*n - 1)*c*p1 - (n - 1)*p0)/n
            d2 = ((2*n - 1)*(c*dd - s*p1) - (n - 1)*d0)/n
            p0, p1, d0, dd = p1, p2, dd, d2
            Pi[n], Tau[n], D[n] = mp.mpf(0), dd, p1
    else:
        m = mu
        start = mp.sqrt(mp.mpf(2*m - 1)/(2*m))
        pv = {m - 1: mp.mpf(0), m: m*start}
        for n in range(m + 1, nmax + 1):
            pv[n] = ((2*n - 1)*c*pv[n-1] - mp.sqrt((n - 1)**2 - m*m)*pv[n-2])/mp.sqrt(n*n - m*m)
        for n in range(m, nmax + 1):
            Pi[n] = pv[n]
            Tau[n] = (n*c*pv[n] - mp.sqrt(n*n - m*m)*pv[n-1])/m
            D[n] = pv[n]*s/m
    return Pi, Tau, D

def compute_pq(shape, k, m, NMAX, nquad, mus=(0, 1)):
    k = mp.mpf(k); m = mp.mpc(m)
    th, wt, r, dr = geometry(shape, nquad)
    T = len(th)
    x = [k*ri for ri in r]
    xw = [k*dr[i]*wt[i] for i in range(T)]
    N2 = NMAX + 2
    psin = [[v.real for v in rb_psi(xi, NMAX + 1)] for xi in x]
    psik = [rb_psi(m*xi, NMAX + 1) for xi in x]
    chi = [rb_chi(xi, NMAX + 1) for xi in x]
    I = mp.mpc(0, 1)
    prods = {}
    for kind in ("Q", "P"):
        def G(i, n, kk):
            z = psin[i][n] + (I*chi[i][n] if kind == "Q" else 0)
            return z*psik[i][kk]
        zp, zpp, zpps, nn_, kk_ = {}, {}, {}, {}, {}
        for n in range(1, NMAX + 1):
            for kk in range(1, NMAX + 1):
                dn, dk = 2*n + 1, 2*kk + 1
                if (n + kk) % 2:
                    zpp[n, kk] = [((n + 1)*G(i, n-1, kk) - n*G(i, n+1, kk))/dn for i in range(T)]
                    zpps[n, kk] = [((kk + 1)*G(i, n, kk-1) - kk*G(i, n, kk+1))/dk for i in range(T)]
                else:
                    zp[n, kk] = [G(i, n, kk) for i in range(T)]
                    nk = n + kk + 1
                    a_kk, a_nn = [], []
                    for i in range(T):
                        mm_, mp_, pm, pp = G(i, n-1, kk-1), G(i, n-1, kk+1), G(i, n+1, kk-1), G(i, n+1, kk+1)
                        a_kk.append((nk*((kk + 1)*mm_ + kk*pp) + (kk - n)*((kk + 1)*pm + kk*mp_))/(dn*dk))
                        a_nn.append((nk*((n + 1)*mm_ + n*pp) + (n - kk)*((n + 1)*mp_ + n*pm))/(dn*dk))
                    kk_[n, kk] = a_kk; nn_[n, kk] = a_nn
        m2m1om = (m - 1)*(m + 1)/m
        L1, L2, L3 = {}, {}, {}
        for n in range(1, NMAX + 1):
            l1, l2, l3 = [], [], []
            for i in range(T):
                zn = psin[i][n] + (I*chi[i][n] if kind == "Q" else 0)
                zn1 = psin[i][n+1] + (I*chi[i][n+1] if kind == "Q" else 0)
                l1.append(m*zn*psik[i][n+1] - zn1*psik[i][n])
                l2.append(zn*psik[i][n+1] - m*zn1*psik[i][n] + m2m1om*((n + 1)/x[i])*zn*psik[i][n])
                l3.append(zn*psik[i][n]/(m*x[i]*x[i]))
            L1[n], L2[n], L3[n] = l1, l2, l3
        prods[kind] = dict(zetapsi=zp, zetaprimepsi=zpp, zetapsiprime=zpps, nn=nn_, kk=kk_, L1=L1, L2=L2, L3=L3)
    f = (m - 1)*(m + 1)/m
    An = lambda n: mp.sqrt(mp.mpf(2*n + 1)/(2*n*(n + 1)))
    out = {}
    for mu in mus:
        ang = [angular(t, NMAX, mu) for t in th]
        nmin = max(mu, 1)
        Pi = {n: [ang[i][0][n] for i in range(T)] for n in range(nmin, NMAX + 1)}
        Tau = {n: [ang[i][1][n] for i in range(T)] for n in range(nmin, NMAX + 1)}
        Dd = {n: [ang[i][2][n] for i in range(T)] for n in range(nmin, NMAX + 1)}
        for kind in ("Q", "P"):
            B = prods[kind]
            for parity in (0, 1):
                nM = [n for n in range(nmin, NMAX + 1) if (n + mu) % 2 == parity]
                nN = [n for n in range(nmin, NMAX + 1) if (n + mu) % 2 != parity]
                a, b = len(nM), len(nN)
                A = mp.matrix(a + b, a + b)
                def same(n, kk, electric):
                    nn1, kk1 = n*(n + 1), kk*(kk + 1)
                    u = [nn1*Dd[n][i]*Tau[kk][i]*xw[i] for i in range(T)]
                    v = [kk1*Tau[n][i]*Dd[kk][i]*xw[i] for i in range(T)]
                    if electric:
                        L = mp.fdot(u, B["kk"][n, kk]) - mp.fdot(v, B["nn"][n, kk])
                    else:
                        L = mp.fdot([u[i] - v[i] for i in range(T)], B["zetapsi"][n, kk])
                    return I*An(n)*An(kk)*f/(nn1 - kk1)*L
                def diag(n, electric):
                    pt2w = [(Pi[n][i]**2 + Tau[n][i]**2)*wt[i] for i in range(T)]
                    pre = -I/m*An(n)**2
                    if not electric:
                        return pre*mp.fdot(pt2w, B["L1"][n])
                    l3 = mp.fdot([Dd[n][i]*Tau[n][i]*xw[i] for i in range(T)], B["L3"][n])
                    return pre*mp.fdot(pt2w, B["L2"][n]) - I*f/2*(2*n + 1)*l3
                def cross(n, kk, G, sign):
                    u = [Pi[n][i]*Dd[kk][i]*xw[i] for i in range(T)]
                    return sign*An(n)*An(kk)*f*mp.fdot(u, G[n, kk])
                for i in range(a):
                    for j in range(a):
                        A[i, j] = diag(nM[i], False) if i == j else same(nM[i], nM[j], False)
                for i in range(b):
                    for j in range(b):
                        A[a+i, a+j] = diag(nN[i], True) if i == j else same(nN[i], nN[j], True)
                for i in range(a):
                    for j in range(b):
                        A[i, a+j] = cross(nM[i], nN[j], B["zetapsiprime"], 1)
                        A[a+j, i] = cross(nN[j], nM[i], B["zetaprimepsi"], -1)
                out[mu, kind, parity] = (nM + nN, A)
    return out

def to_numpy(A):
    return np.array([[complex(A[i, j]) for j in range(A.cols)] for i in range(A.rows)])

def cext01(pq, k, nmax):
    # T = -P Q^-1 by the equilibrated LU of THEBES (mode_matrix.cpp) on P and Q rounded to double
    ext = 0
    for (mu, kind, parity), (orders, A) in pq.items():
        if kind != "Q":
            continue
        keep = [i for i, n in enumerate(orders) if n <= nmax]
        if not keep:
            continue
        Q = to_numpy(A)[np.ix_(keep, keep)]
        P = to_numpy(pq[mu, "P", parity][1])[np.ix_(keep, keep)]
        r = np.abs(Q).max(axis=1)
        c = np.abs(Q/r[:, None]).max(axis=0)
        T = -np.linalg.solve((Q/r[:, None]/c[None, :]).T, (P/c[None, :]).T).T/r[None, :]
        ext += (0.5 if mu == 0 else 1.0)*np.trace(T)
    return float(-4*np.pi/k**2*np.real(ext))

if __name__ == "__main__":
    mp.mp.prec = 212
    k = 2*mp.pi*mp.mpf("1.33")/800
    m = mp.mpc("0.15", "4.9")/mp.mpf("1.33")
    # gold-like rods of diameter 20 nm with hemispherical caps and a spheroid, in water at 800 nm; nmax where double still holds
    cases = [(0, 20, 80, 10, 240, (8, 10, 12, 14, 16)), (0, 20, 200, 10, 320, (6, 8, 10)), (1, 20, 200, 0, 200, (8, 10))]
    with open("highprec_generic.csv", "w") as f:
        f.write("shape,diameter,length,cap_height,k,m_re,m_im,nmax,nquad,Cext01\n")
        for shape, D, L, cap, nq, nmaxs in cases:
            s = Nanorod(D, L, cap) if shape == 0 else Spheroid(D, L)
            pq = compute_pq(s, k, m, max(nmaxs), nq)
            for n in nmaxs:
                f.write("%d,%g,%g,%g,%.17g,%.17g,%.17g,%d,%d,%.17g\n" % (shape, D, L, cap, float(k), float(m.real), float(m.imag), n, nq,
                                                                        cext01(pq, float(k), n)))
