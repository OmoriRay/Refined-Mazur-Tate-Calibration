"""Reproduce the calibration experiments. Run with Python >= 3.9.

Expected counterexamples and mutation rejections must pass.
The global Sha table uses BSD. The separate rank and normalization
certificates use no BSD data.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, product, permutations, combinations_with_replacement
from math import comb, gcd, prod, isqrt
import json
import time

def check(ok, *details):
    if not ok:
        raise AssertionError(details)


mutations = set()


def reject(name, accepted):
    check(not accepted, "mutation survived", name)
    mutations.add(name)


def show(test, **data):
    print(json.dumps(dict(test=test, **data), default=str), flush=True)


def factors(n):
    result = {}
    for p in range(2, isqrt(n)+1):
        while n % p == 0:
            result[p] = result.get(p, 0)+1
            n //= p
    if n > 1:
        result[n] = 1
    return result


def invariants(E):
    a, b, c, d, e = E
    B, C, H = a*a+4*b, a*c+2*d, c*c+4*e
    K = (B*H-C*C)//4
    delta = -B*B*K-8*C**3-27*H*H+9*B*C*H
    return B, C, H, K, delta


@lru_cache(None)
def ap(E, p):
    a, b, c, d, e = E
    if p == 2:
        return 2-sum((y*y+(a*x+c)*y-((x+b)*x+d)*x-e) % 2 == 0
                     for x, y in product(range(2), repeat=2))
    B, C, H, _, _ = invariants(E)
    chi = [-1]*p
    chi[0] = 0
    for x in range(1, (p+1)//2):
        chi[x*x % p] = 1
    return -sum(chi[(((4*x+B)*x+2*C)*x+H) % p] for x in range(p))


def conductor(E):
    B, C, H, K, delta = invariants(E)
    N = tam = 1
    for p, v in factors(abs(delta)).items():
        if (B*B-24*C) % p:
            N *= p
            local = v if ap(E, p) == 1 else gcd(2, v)
            if E == K4385:
                check(local == {5: 2, 877: 1}[p])
            tam *= local
        else:
            # Tate's algorithm, specific II* branch after y -> y+4.
            a, b, c, d, e = E
            check(p == 2 and v == 12 and a == c == 0 and b % 4 == 0
                  and d % 16 == 0 and e % 32 == 16 and (e-16) % 64 == 32)
            # Exclude a change x=4X+r, y=8Y+4sX+t. Translations
            # of X,Y allow reduction of r,s,t modulo 4,2,8.
            for r, s, t in product(range(4), range(2), range(8)):
                check(any(((b+3*r-s*s) % 4, (2*t) % 8,
                           (d+2*r*b+3*r*r-2*s*t) % 16,
                           (e+d*r+b*r*r+r**3-t*t) % 64)))
            N *= p**(v+1-9)
    return N, tam


def logarithms(q, l):
    check((q-1) % l == 0 and factors(q) == {q: 1})
    g = next(x for x in range(2, q) if all(pow(x, (q-1)//p, q) != 1
                                             for p in factors(q-1)))
    return g, {pow(g, j, q): j % l for j in range(q-1)}


def contact(E, point, q, l):
    a, b, c, d, e = E
    B, C, H, K, delta = invariants(E)
    n = q+1-ap(E, q)
    check(n == 1+sum((y*y+(a*x+c)*y-((x+b)*x+d)*x-e) % q == 0
                     for x, y in product(range(q), repeat=2)))
    g, log = logarithms(q, l)
    check(delta % q and n % l)
    x, y = point
    check(y*y+(a*x+c)*y == ((x+b)*x+d)*x+e)
    x, y = P = x % q, y % q

    # Leading coefficients at P in invariant parameter. A vertical
    # line at a two-torsion point has order two. At O each nonvertical
    # line has leading coefficient -1, killed by the odd-order log.
    h, k = (2*y+a*x+c) % q, (3*x*x+2*b*x+d-a*y) % q
    def vertical(u):
        if (x-u) % q:
            return (x-u) % q
        return h or k

    def step(A, R):
        if A is None or R is None:
            return A or R, 1
        u, v = A
        s, t = R
        if u == s and (v+t+a*u+c) % q == 0:
            return None, vertical(u)
        m = ((3*u*u+2*b*u+d-a*v)*pow(2*v+a*u+c, -1, q) if u == s
             else (t-v)*pow(s-u, -1, q)) % q
        w = (m*m+a*m-b-u-s) % q
        Z = w, (-v-m*(w-u)-a*w-c) % q
        line = (y-v-m*(x-u)) % q or (k-m*h) % q
        if not line:
            # Substitute the tangent into the cubic; flex has order 3.
            line = (3*x+b-m*m-a*m)*h % q or h*h % q
        return Z, -line*pow(vertical(w), -1, q) % q

    def miller(j, A):
        R, f = None, 1
        for _ in range(j):
            R, t = step(R, A)
            f = f*t % q
        return R, f

    U, _ = miller(pow(l, -1, n), P)
    R, f = miller(l, U)
    O, W = miller(n, P)
    check(R == P and O is None)
    u, v = U
    s = (2*v+a*u+c) % q
    t = (3*u**4+B*u**3+3*C*u*u+3*H*u+K) % q
    z = s*(2*u**6+B*u**5+5*C*u**4+10*H*u**3+10*K*u*u
           +(B*K-C*H)*u+C*K-H*H) % q
    @lru_cache(None)
    def division(i):
        if i <= 4:
            return (0, 1, s, t, z)[i]
        m = i//2
        if i % 2:
            return (division(m+2)*division(m)**3-division(m-1)*division(m+1)**3) % q
        return division(m)*pow(s, -1, q)*(
            division(m+2)*division(m-1)**2-division(m-2)*division(m+1)**2) % q

    psi = division(l)
    value = -2*log[psi] % l
    check(valid_contact(value, log[f], log[W], n, l)
          and ((ap(E, q)-2)*value+log[W]) % l == 0, E, P, psi, f, W)
    return dict(U=U, psi=psi, miller=f, W=W, logW=log[W], C=value)


G = (0, 0, 1, 2, 0)
B37 = (0, 1, 1, -23, -50)
A37 = (0, 0, 1, -1, 0)
F1 = (0, -4, 0, -32, -16)
D389 = (0, 1, 1, -2, 0)
J = (0, -1, 1, -929, -10595)
A65 = (1, 0, 0, -1, 0)
K4385 = (0, 0, 1, -7, 0)
KA, KB = (3, 2), (-2, 2)

def heilbronn(p):
    for a in range(1, p+1):
        for b in range(a):
            for d in range(1, p+1):
                for c in range(d):
                    if a*d-b*c == p:
                        yield a, b, c, d


@lru_cache(None)
def manin(E, sign=1):
    """Dual Manin symbols, squarefree level. Kill all but one eigendirection."""
    N, _ = conductor(E)
    primes = list(factors(N))
    check(prod(primes) == N)
    reps = list(product(*(range(p+1) for p in primes)))
    def index(c, d):
        i = 0
        for p in primes:
            i = i*(p+1)+(c*pow(d, -1, p) % p if d % p else p)
        return i

    def lift(row):
        c = d = 0
        for p, x in zip(primes, row):
            h = N//p*pow(N//p, -1, p)
            c += h*(x if x < p else 1)
            d += h*(x < p)
        return c % N, d % N

    points = list(map(lift, reps))
    pivots = {}
    def impose(terms):
        row = {}
        for i, v in terms:
            row[i] = row.get(i, F(0))+v
        while row:
            i = max(row)
            t = row.pop(i)
            if not t:
                continue
            if i not in pivots:
                pivots[i] = {j: v/t for j, v in row.items() if v}
                return
            for j, v in pivots[i].items():
                row[j] = row.get(j, 0)-t*v

    for i, (c, d) in enumerate(points):
        impose([(i, 1), (index(d, -c), 1)])
        impose([(i, 1), (index(-c, d), -sign)])
    for i, (c, d) in enumerate(points):
        impose([(i, 1), (index(d, -c-d), 1), (index(-c-d, c), 1)])
    dim = len(points)-len(pivots)
    used = []
    for p in (2, 3, 5, 7, 11):
        if N % p == 0:
            continue
        matrices = list(heilbronn(p))
        used.append(p)
        for i, (c, d) in enumerate(points):
            impose([(i, -ap(E, p))]+[(index(c*w+d*y, c*x+d*z), 1)
                                      for w, x, y, z in matrices])
        if len(pivots) == len(points)-1:
            break
    check(len(pivots) == len(points)-1, N, len(pivots))
    vector = []
    for i in range(len(points)):
        vector.append(-sum((v*vector[j] for j, v in pivots[i].items()), F(0))
                      if i in pivots else F(1))
    show("Manin", N=N, sign=sign, P1=len(points), dimension=dim, Hecke=used,
         eigendimension=1)

    def path(a, q):
        # Continued-fraction edges from infinity. Negative determinants
        # are corrected by conjugation, up to the overall path sign.
        u, v, total, orientation = 1, 0, F(0), 1
        while q:
            m, t = divmod(a, q)
            a, q = q, t
            u, v = v, u+m*v
            total += orientation*vector[index(v, u)]
            orientation *= sign
            if sign == -1 and u == 0:
                check(total == 0)
        return total
    return path


# Outward-rounded fixed point enclosures. Endpoints are integers / SCALE.
SCALE = 10**48


class Box:
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        other = box(other)
        return Box(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        other = box(other)
        ends = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Box(min(ends)//SCALE, -(-max(ends)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        check(other.lo > 0)
        return self*Box(SCALE**2//other.hi, -(-SCALE**2//other.lo))

    def sqrt(self):
        return Box(isqrt(self.lo*SCALE), isqrt(self.hi*SCALE)+1)

    def midpoint(self):
        return F(self.lo+self.hi, 2*SCALE)


def box(x):
    if isinstance(x, Box):
        return x
    return Box(x*SCALE//1, -(-x*SCALE//1))


def atan_inv(m):
    terms = [F((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(41)]
    return box(sum(terms[:-1]))+Box(0, box(terms[-1]).hi)


PI = 16*atan_inv(5)-4*atan_inv(239)


@lru_cache(None)
def period(E):
    B, C, H, _, delta = invariants(E)
    def cubic(x):
        return ((4*x+B)*x+2*C)*x+H

    # For three real roots start between the two largest roots.
    lo = F(-1024)
    if delta > 0:
        lo = F(-B+isqrt(B*B-24*C), 12)
        check(12*lo+B >= 0)
    hi = F(1024)
    check(cubic(lo) < 0 < cubic(hi))
    for _ in range(180):
        mid = (lo+hi)/2
        if cubic(mid) > 0:
            hi = mid
        else:
            lo = mid
    root = Box(box(lo).lo, box(hi).hi)
    h = (3*root*root+B*root/2+box(F(C, 2))).sqrt()
    x, y = h.sqrt(), (2*h+3*root+box(F(B, 4))).sqrt()/2
    for _ in range(12):
        x, y = (x+y)/2, (x*y).sqrt()
    agm = Box(min(x.lo, y.lo), max(x.hi, y.hi))
    return PI*(1+(delta > 0))/agm


def coefficients(E, N, M):
    spf = list(range(M+1))
    for p in range(2, isqrt(M)+1):
        if spf[p] == p:
            for j in range(p*p, M+1, p):
                spf[j] = min(p, spf[j])
    a = [0, 1]
    for n in range(2, M+1):
        p = spf[n]
        m = n//p
        a.append(ap(E, p)*a[m]-(p*a[m//p] if N % p and m % p == 0 else 0))
    return a


def series(x, cosine=False):
    # Alternating exp(-x) or cos(x), including the next-term remainder.
    check(0 <= x.lo <= x.hi <= 4*SCALE)
    term = total = box(1)
    for i in range(1, 91):
        term = -term*x*x/((2*i-1)*2*i) if cosine else -term*x/i
        if i < 90:
            total += term
    return total+Box(0, term.hi)


def labels(q):
    return [i for i in range(q) if gcd(i, q) == 1]


def root_number(E):
    N, _ = conductor(E)
    root = -1
    for p in factors(N):
        if p != 2:
            root *= -ap(E, p)
    if E == F1:
        # Twist by chi_-4: w(F1)=chi_-4(-389) w(389a1).
        root = -ap(D389, 389)
    return root


def fourier(E, q):
    N, _ = conductor(E)
    root = root_number(E)
    omega = period(E)
    t = series(2*PI/(q*box(N).sqrt()))
    M = (5 if E == K4385 else 7)*q*(isqrt(N)+1)
    a = coefficients(E, N, M)
    sums = [box(0)]*q
    power = box(1)
    for j in range(1, M+1):
        power *= t
        sums[j % q] += power*a[j]/j
    # Hasse and Hecke give |a_n| <= d(n)*sqrt(n) <= 2n.
    tail = 4*power*t/(box(1)-t)
    cos = [series(2*PI*min(j, q-j)/q, True) for j in range(q)]
    S = [sum(sums[j]*cos[i*j % q] for j in range(q)) for i in range(q)]
    return [(S[i]+root*S[(-pow(N*i, -1, q)) % q]+Box(-tail.hi, tail.hi))/omega
            for i in labels(q)]


def residue(x, l):
    return x.numerator*pow(x.denominator, -1, l) % l


def raw_symbols(E, q):
    if E == F1:
        path = manin(D389, -1)
        return [path(4*i+q, 4*q)-path(4*i-q, 4*q) for i in range(1, q)]
    path = manin(E)
    return [path(i, q) for i in labels(q)]


# Rational cusp differences map to torsion. For squarefree level
# use semistable Manin constant one and a cyclic isogeny to E of
# degree <=163 (Mazur-Kenku). Real projection contributes a 2.
# For F1 use the difference of two paths between equivalent cusps
# on 389a1 and omega_D=2i omega_F. Allow an extra factor of two.
BOUND = 4*163*16


@lru_cache(None)
def normalization(E):
    # Fix the single unknown rational scale on a separate denominator.
    for q in (5, 7, 13, 17):
        if conductor(E)[0] % q == 0:
            continue
        raw = raw_symbols(E, q)
        if any(raw):
            approx = fourier(E, q)
            i = max(range(len(raw)), key=lambda j: abs(raw[j]))
            scale = approx[i].midpoint().limit_denominator(BOUND)/raw[i]
            check(scale and matches([scale*x for x in raw], approx, BOUND))
            show("normalization", denominator=q, scale=scale)
            return scale
    raise AssertionError(("No normalization path", E))


def symbols(E, q):
    approx = fourier(E, q)
    if E == K4385:
        # Uniqueness by Farey separation avoids a large Manin system.
        scale = None
        exact = [y.midpoint().limit_denominator(BOUND) for y in approx]
    else:
        scale = normalization(E)
        exact = [scale*x for x in raw_symbols(E, q)]
    widths = [F(y.hi-y.lo, SCALE) for y in approx]
    check(matches(exact, approx, BOUND), E, q, exact)
    check(exact == exact[::-1])
    mutated = exact.copy()
    mutated[0] += 1
    reject("symbol", matches(mutated, approx, BOUND))
    show("symbols", q=q, scale=scale, max_interval_width=float(max(widths)),
         first_half=exact[:max(1, len(exact)//2)])
    return exact


def echelon(rows, p, bound=None):
    basis = {}
    for row in rows:
        v = [x % p for x in row]
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in basis:
                t = pow(v[j], -1, p)
                basis[j] = [x*t % p for x in v]
                if len(basis) == bound:
                    return basis
                break
            t = v[j]
            v[j:] = [(x-t*y) % p for x, y in zip(v[j:], basis[j][j:])]
    return basis


def rank(rows, p, bound=None):
    return len(echelon(rows, p, bound))


def glue(p):
    m = p**3
    def image(v):
        return sum(v) % m, [(x-v[-1]) % m for x in v[:-1]]

    def lift(a, b):
        t, r = divmod(a-sum(b), p)
        if not r:
            return [(x+t) % m for x in b]+[t % m]

    # Unimodular coordinates (v_i-v_last, v_last) give diag(1,...,1,p).
    # Check the linear identities on generators and all scalar fibers.
    for i in range(p):
        v = [int(i == j) for j in range(p)]
        w = lift(*image(v))
        check(len(set((x-y) % m for x, y in zip(w, v))) == 1)
        check(image(w) == image(v))
    for t in range(m):
        check(image([t]*p) == (p*t % m, [0]*(p-1)))
        for r in range(p):
            b = [r]+[0]*(p-2)
            v = lift(t, b)
            check((v is not None) == (t % p == r))
            if v:
                check(image(v) == (t, b))
                # Unit iff multiplication is invertible modulo p.
                check((rank(([v[(j-i) % p] for j in range(p)]
                             for i in range(p)), p) == p) == bool(r))
    reject("gluing", lift(1, [2]+[0]*(p-2)) is not None)
    show("integral gluing", l=p, kernel=p, image=str(m**p//p),
         units=str(m**p*(p-1)//p**2))


def filtration(p, s, limit):
    exps = list(product(range(p), repeat=s))[1:]
    def weight(e, r):
        return max(0, (r-sum(e)+p-2)//(p-1))

    dims = []
    for r in range(1, limit+1):
        # Multiply the proposed lattice by each t_i. Containment plus
        # full rank modulo p in the target lattice proves equality.
        rows = []
        for e in exps:
            for i in range(s):
                row = [0]*len(exps)
                for j in (range(1, p) if e[i] == p-1 else [e[i]+1]):
                    f = e[:i]+(j,)+e[i+1:]
                    c = (-1)**j*comb(p, j) if e[i] == p-1 else 1
                    a, rem = divmod(c*p**weight(e, r), p**weight(f, r+1))
                    check(rem == 0)
                    row[exps.index(f)] = a
                rows.append(row)
        check(rank(rows, p) == len(exps))
        basis = [(e, weight(e, r)) for e in exps if weight(e, r+1) > weight(e, r)]
        mat = [[(-1)**k*prod(a**b for a, b in zip(x, e)) for e, k in basis]
               for x in product(range(p), repeat=s)]
        dims.append(rank(mat, p))
        check(dims[-1] == len(basis))
    show("augmentation filtration", l=p, s=s, ranks=dims)


def determinant(x, r):
    if r == 1:
        return x[0]
    if r == 2:
        a, b, c = x
        return a*c-b*b
    a, b, c, d, e, f = x
    return a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b


def rigidity(p, r, transfer):
    # (C,z) -> (C+zD,z) is invertible for every D. The last
    # variable in the transfer test is the independent direction z.
    n = r*(r+1)//2
    variables = n+int(transfer)
    mon = [m for d in range(r+1)
           for m in combinations_with_replacement(range(variables), d)
           if all(m.count(i) < p for i in m)]
    def rows():
        # Permute the exhaustive order by a unit modulo p**variables.
        for j in range(p**variables):
            t = j*7919 % p**variables
            x = []
            for _ in range(variables):
                t, a = divmod(t, p)
                x.append(a)
            if determinant(x[:n], r) % p == 0:
                yield [prod(x[i] for i in m) for m in mon]

    identity = [int(i == j) for i, j in combinations_with_replacement(range(r), 2)]
    check(determinant(identity, r) == 1)
    # The determinant vanishes by definition and evaluates to 1 at I.
    # Thus finding columns-1 independent rows suffices for the exact rank.
    d = rank(rows(), p, len(mon)-1)
    exceptional = p == 3 and r == 2
    nullity = len(mon)-d
    check(nullity == (2 if exceptional else 1))
    manuscript_pass = nullity == 1
    if exceptional:
        points = list(product(range(p), repeat=3))
        extra = [b*(a-c) % p for a, b, c in points]
        det = [determinant(x, r) % p for x in points]
        check(rank([extra, det], p) == 2)
        check(all(e == 0 for t, e in zip(det, extra) if t == 0))
        accepted = []
        for u, v in product(range(p), repeat=2):
            f = [(u*t+v*e) % p for t, e in zip(det, extra)]
            if transfer:
                # z=0 sees all X. Both kernel generators depend only on X.
                if f == [u*t % p for t in det]:
                    accepted.append((u, v))
            else:
                same = all(bool(x) == bool(y) for x, y in zip(f, det))
                if same:
                    accepted.append((u, v))
        manuscript_pass = accepted == [(u, 0) for u in range(0 if transfer else 1, p)]
        check(manuscript_pass, accepted)
        show("sharpness", counterexample="b*(a-c) on Sym_2(F_3)",
             restriction="F|_{V_0} = u det C" if transfer else "same zero set",
             accepted=accepted)
    if transfer:
        # z*det has a squarefree diagonal term of degree r+1.
        diagonal = [i for i, (a, b) in enumerate(
            combinations_with_replacement(range(r), 2)) if a == b]
        check(tuple(diagonal) in mon)
        reject("degree", tuple(diagonal+[n]) in mon)
    show("finite-field transfer" if transfer else "determinant rigidity", l=p, r=r, columns=len(mon), rank=d,
         vanishing_nullity=nullity, manuscript_pass=manuscript_pass,
         vanishing_only_pass=not exceptional)


def cubic_rigidity():
    points = list(product(range(3), repeat=3))
    det = tuple(determinant(x, 2) % 3 for x in points)
    mon = [e for e in points if sum(e) <= 3]
    rows = [[prod(a**i for a, i in zip(x, e)) % 3 for e in mon] for x in points]
    singular = [row for row, d in zip(rows, det) if not d]
    pivots = echelon(singular, 3)
    free = [i for i in range(len(mon)) if i not in pivots]
    check((len(points), len(singular), len(mon), len(pivots), len(free)) == (27, 9, 17, 9, 8))

    # Back substitute one free coordinate at a time, then evaluate on all matrices.
    basis = []
    for j in free:
        v = [int(i == j) for i in range(len(mon))]
        for i in sorted(pivots, reverse=True):
            v[i] = -sum(a*b for a, b in zip(v, pivots[i])) % 3
        basis.append([sum(a*b for a, b in zip(v, row)) % 3 for row in rows])
    check(rank(basis, 3) == len(free))
    check(all(not x for v in basis for x, d in zip(v, det) if not d))
    exact = set()
    cases = 0
    for coeff in product(range(3), repeat=len(free)):
        cases += 1
        vals = tuple(sum(a*b for a, b in zip(coeff, row)) % 3 for row in zip(*basis))
        if all(bool(x) == bool(d) for x, d in zip(vals, det)):
            exact.add(vals)
    multiples = {det, tuple(-d % 3 for d in det)}
    cubic = tuple((-a*d+b*(a*a-1)) % 3 for (a, b, _), d in zip(points, det))
    other = exact-multiples
    check((cases, len(exact), len(exact & multiples), len(other)) == (6561, 18, 2, 16))
    check(cubic in other)
    lines = [(1, 0), (0, 1), (1, 1), (1, 2)]
    def odd(x, line, sign, orientation):
        a, b, c = x
        u, v = line
        y = a*u*u+2*b*u*v+c*v*v
        z = b+v*c if u else b
        return (-sign*y*determinant(x, 2)+orientation*z*(y*y-1)) % 3

    family = {tuple(odd(x, *args) for x in points)
              for args in product(lines, (1, 2), (1, 2))}
    check(family == other)
    check(all((f[i]+f[points.index(tuple(-a % 3 for a in x))]) % 3 == 0
              for f in other for i, x in enumerate(points)))
    regular = [i for i, d in enumerate(det) if d]
    separating = 0
    for i, j in product(regular, repeat=2):
        separates = all((f[i]*det[j]-f[j]*det[i]) % 3 for f in other)
        check(separates == all((a+b) % 3 == 0 for a, b in zip(points[i], points[j])))
        separating += separates
    check(separating == 18)
    # Interpolate in a kernel coordinate w. Its coefficients of w and w^2
    # must have matrix degrees at most two and one respectively.
    def degree_at_most(values, degree):
        columns = [[row[i] for row in rows] for i, e in enumerate(mon) if sum(e) <= degree]
        return rank(columns+[values], 3) == len(columns)

    triples = 0
    for plus, minus in product(exact, repeat=2):
        if not degree_at_most([x-y for x, y in zip(plus, minus)], 2):
            continue
        for zero in exact:
            if degree_at_most([x+y+z for x, y, z in zip(zero, plus, minus)], 1):
                check(zero == plus == minus)
                triples += 1
    check(triples == 18)
    reject("invisible sign twist", degree_at_most(list(det), 1))
    exceptional_mixed(points, exact, multiples)
    reject("cubic missing linear term", tuple((x+b) % 3 for x, (_, b, _) in zip(cubic, points)) in exact)
    reject("cubic determinant multiple", cubic in multiples)
    show("cubic rigidity", matrices=len(points), singular=len(singular), monomials=len(mon),
         rank=len(pivots), dimension=len(free), cases=cases, exact=len(exact),
         multiples=len(exact & multiples), nonproportional=len(other), witness=cubic,
         odd=len(family), pairs=len(regular)**2, separating=separating, triples=triples)


def exceptional_mixed(points, exact, multiples):
    # Synthetic integral symbols. Expand products of 1-[g] in inverse labels,
    # then use cyclotomic division independently of the polynomial evaluation.
    for p, d in ((3, 1), (5, 1), (7, 1), (3, 2)):
        matrices = points if d == 2 else [(i,) for i in range(p)]
        identity = (1, 0, 1) if d == 2 else (1,)
        n = len(identity)
        r = d+2
        if d == 1:
            # One invisible coordinate, all degree-two functions vanishing at x=0.
            family = set()
            for a, b, c in product(range(p), repeat=3):
                if all((a+b*x+c*w) % p for x in range(1, p) for w in range(p)):
                    check(c == 0)
                    family.add(tuple((a*x+b*x*x) % p for x, in matrices))
            linear = {tuple(a*x % p for x, in matrices) for a in range(1, p)}
            check(len(family) == 2*(p-1) and family == linear | {
                tuple(a*x*x % p for x, in matrices) for a in range(1, p)})
        else:
            family, linear = exact, multiples

        # Recover the coefficients using the reduced monomial evaluation matrix.
        mon = [e for e in product(range(p), repeat=n) if 0 < sum(e) <= d+1]
        rows = [[prod(x**i for x, i in zip(v, e)) for e in mon] for v in matrices]
        shift = (1, 1, 2) if d == 2 else (1,)
        tests = 0
        for f in sorted(family):
            pivots = echelon([row+[y] for row, y in zip(rows, f)], p)
            check(set(pivots) == set(range(len(mon))))
            coeff = [0]*len(mon)
            for i in reversed(range(len(mon))):
                row = pivots[i]
                coeff[i] = (row[-1]-sum(a*b for a, b in zip(row, coeff))) % p
            symbols = {}
            for e, c in zip(mon, coeff):
                if not c:
                    continue
                for powers in product(*(range(i+1) for i in (*e, r-sum(e)))):
                    label = tuple(-a % p for a in powers[:-1])
                    wild = (-powers[-1]+sum(a*b for a, b in zip(label, shift))) % p
                    term = c*(-1)**sum(powers)*prod(comb(i, j) for i, j in
                                                     zip((*e, r-sum(e)), powers))
                    key = (label, wild)
                    symbols[key] = symbols.get(key, 0)+term
            check(sum(symbols.values()) == 0)
            values = {}
            for v, s in product(matrices, range(p)):
                bins = [0]*p
                for (label, wild), c in symbols.items():
                    bins[(sum(a*b for a, b in zip(v, label))+s*wild) % p] += c
                raw = Fcyc(bins, 1, p, r)
                x = tuple((a*pow(s, -1, p)+b) % p for a, b in zip(v, shift)) if s else None
                check(raw == (s**r*f[matrices.index(x)] % p if s else 0))
                # One added Euler factor with a_q=4 and exponent depending on v,s.
                j = (v[0]+s) % p
                extra = [4*b-bins[(i+j) % p]-bins[i-j] for i, b in enumerate(bins)]
                check(Fcyc(extra, 1, p, r) == 2*raw % p)
                values[v, s] = raw
                tests += 1

            def sample(s):
                return values[tuple((a-s*b) % p for a, b in zip(identity, shift)), s % p]

            target = f[matrices.index(identity)] if f in linear else 0
            moment = sum(c*prod(a for a, i in zip(label, identity) if i)
                         *(wild-sum(a*b for a, b in zip(label, shift)))**2
                         for (label, wild), c in symbols.items())
            check((sample(1)+sample(-1)) % p == moment % p == 2*target % p)
            check(moment * pow(2, -1, p) % p == target)
            check((moment % p == target) == (target == 0))
            if f in linear:
                reject("parity difference", (sample(1)-sample(-1)) % p == 2*target % p)
                reject("missing moment half", moment % p == target)
                reject("uncancelled Euler unit", all(2*y % p == y for y in values.values()))
            else:
                reject("one sample decides", bool(sample(1)) == bool(target))
                if d == 1:
                    reject("missing centering", (values[identity, 1]+values[identity, p-1]) % p == 0)
        show("exceptional mixed", p=p, d=d, functions=len(family), tests=tests)

    # The nonsurjective plane contains I and is anisotropic.
    plane = [(x, y, (x*x+y*(1-x*x)) % 3) for x, y in product(range(3), repeat=2)]
    check(all(bool(z) == bool(determinant((x+y, y, x-y), 2) % 3) for x, y, z in plane))
    reject("plane extrapolation", all(z == (x*x+y*y) % 3 for x, y, z in plane))


def ordinary_precision():
    cases = 0
    for p in (3, 5, 7):
        for r in range(1, 3*(p-1)+1):
            m = (r+p-2)//(p-1)
            a = r-(m-1)*(p-1)
            bins = [0]*p
            for i in range(a+1):
                bins[-i] = p**(m-1)*(-1)**i*comb(a, i)
            check(sum(bins) == 0 and all(b % p**(m-1) == 0 for b in bins))
            check(Fcyc(bins, 1, p, r) == (-1)**(m-1) % p)
            check(m*(p-1)+1 > r)
            reject("one fewer digit", Fcyc(bins, 1, p, r) == 0)
            # t_1^(p-1)t_2 has a unit coefficient on g_1^(p-1)g_2.
            check((m-1)*(p-1)+p == m*(p-1)+1)
            coeffs = {(i, j): p**(m-1)*(-1)**(i+j)*comb(p-1, i)
                      for i, j in product(range(p), range(2))}
            check(sum(coeffs.values()) == 0 and coeffs[p-1, 1] == -p**(m-1))
            reject("intersection equality", all(c % p**m == 0 for c in coeffs.values()))
            cases += 1
    show("ordinary precision", witnesses=cases)


def square(p, r):
    # Construct a group-ring test fixture det(1-g_ij) in independent
    # symmetric coordinates. Its coefficients play the role of symbols.
    pairs = list(combinations_with_replacement(range(r), 2))
    n = len(pairs)
    signs = [(perm, (-1)**sum(perm[i] > perm[j] for i in range(r) for j in range(i+1, r)))
             for perm in permutations(range(r))]
    coeff = {}
    b, u = 2, p-2
    for perm, sign in signs:
        for mask in range(1 << r):
            a = [0]*n
            v = b*u*sign
            for i, j in enumerate(perm):
                if mask >> i & 1:
                    a[pairs.index(tuple(sorted((i, j))))] -= 1
                    v = -v
            coeff[tuple(a)] = coeff.get(tuple(a), 0)+v

    def mul(A, B):
        out = [0]*(1 << r)
        for i, x in enumerate(A):
            for j, y in enumerate(B):
                if not i & j:
                    out[i | j] = (out[i | j]+x*y) % p
        return out

    one = [1]+[0]*((1 << r)-1)
    values = []
    for mixed in (False, True):
        L = [[(int(i == j == k)+(i+j+k+1 if mixed else 0)) for i, j in pairs]
             for k in range(r)]
        total = [0]*len(one)
        moment = 0
        for a, w in coeff.items():
            term = one
            for i, row in enumerate(L):
                x = sum(v*y for v, y in zip(a, row))
                factor = one.copy()
                factor[1 << i] = x
                term = mul(term, factor)
            total = [(x+w*y) % p for x, y in zip(total, term)]
            moment += w*prod(sum(v*y for v, y in zip(a, row)) for row in L)
        det = 0
        for perm, sign in signs:
            term = one
            for i, j in enumerate(perm):
                factor = [0]*len(one)
                for k, row in enumerate(L):
                    factor[1 << k] = row[pairs.index(tuple(sorted((i, j))))]
                term = mul(term, factor)
            det += sign*term[-1]
        check(not any(total[:-1]) and total[-1] == moment % p == u*b*det % p)
        if not mixed:
            check(moment*pow(b, -1, p) % p == u)
        if r == 1:
            check(moment*pow(b*L[0][0], -1, p) % p == u)
        if r == 2:
            (a, c, d), (e, f, g) = L
            check(moment % p == u*b*(a*g+d*e-2*c*f) % p)
        values.append((det % p, moment % p))
    show("determinant and mixed moment", l=p, r=r, determinant_and_moment=values)

def matches(exact, approx, bound):
    return len(exact) == len(approx) and all(
        (y.hi-y.lo)*bound**2 < SCALE and x.denominator <= bound
        and y.lo <= x*SCALE <= y.hi for x, y in zip(exact, approx))


def valid_contact(C, logf, logW, n, l):
    return C % l == -logf % l == logW*pow(n, -1, l) % l


def smooth(E, P):
    a, b, c, d, _ = E
    x, y = P
    return gcd(2*y+a*x+c, 3*x*x+2*b*x+d-a*y) == 1


def torsion(E):
    N, _ = conductor(E)
    bound = gcd(*(p+1-ap(E, p) for p in (3, 5, 7, 11, 13, 17, 19, 23) if N % p))
    if bound == 3:
        # The tangent at (8,18) is a flex.
        check(E == B37 and 18**2+18 == 8**3+8**2-23*8-50
              and (3*8**2+2*8-23)**2 == (3*8+1)*37**2)
    elif bound == 2:
        check(E == A65 and E[2] == E[4] == 0)
    else:
        check(bound == 1)
    return bound


def add(E, P, Q):
    if P is None or Q is None:
        return P or Q
    a, b, c, d, _ = E
    x, y = map(F, P)
    X, Y = map(F, Q)
    if x == X:
        if y+Y+a*x+c == 0:
            return None
        m = (3*x*x+2*b*x+d-a*y)/(2*y+a*x+c)
    else:
        m = (Y-y)/(X-x)
    z = m*m+a*m-b-x-X
    return z, m*x-y-c-(m+a)*z


def mul(E, n, P):
    Q = None
    while n:
        if n & 1:
            Q = add(E, Q, P)
        n //= 2
        if n:
            P = add(E, P, P)
    return Q


def fermat(u, p):
    check(u % p)
    return (pow(u, p-1, p*p)-1)//p


def Ddiag(E, P, p, n):
    R = mul(E, n, P)
    if R is None:
        return 0
    x, y = R
    d = isqrt(x.denominator)
    A, B = x.numerator, y*d**3
    check(d*d == x.denominator and B.denominator == 1 and d % p == 0 and n % p)
    w = 2*int(B)+E[0]*A*d+E[2]*d**3
    return 2*fermat(-2*A*pow(w, -1, p*p), p)*pow(n, -2, p) % p


def Fcyc(bins, a, p, r):
    check(len(bins) == p)
    v = [F(bins[-j]) for j in range(p)]
    for _ in range(r):
        # Subtract a multiple of Phi_p, then divide by 1-zeta.
        c = sum(v)/p
        check(c.denominator % p, "nonintegral uniformizer quotient")
        v = list(accumulate(x-c for x in v))
    return residue(sum(v), p)*pow(a, -2, p) % p


def cyclotomic():
    tests = [
        (A37, [(0, 0)], 5, 8, -2, [1, 0, -1, -1, 1],
         ([[1]], 1, 1, 1, 1)),
        (G, [(2, 3)], 5, 14, -1, [0]*5,
         ([[0]], 0, 0, 4, None)),
        (D389, [(0, 0), (1, 0)], 5, 9, -3, [0, -1, -1, 0, 2],
         ([[0, 3], [3, 4]], 1, 4, 4, 1)),
        (K4385, [KB, KA], 7, 18, -1, [-1, -4, 1, 1, -4, -1, 8],
         ([[2, 3], [3, 4]], 6, 6, 4, 2)),
    ]
    for E, pts, p, n, trace, vector, expected in tests:
        N, tam = conductor(E)
        a = ap(E, p)
        check(a == trace and n == (p+1-a)*tam)
        r = len(pts)
        diag = [Ddiag(E, P, p, n) for P in pts]
        D = [[(Ddiag(E, add(E, P, Q), p, n)-diag[i]-diag[j])*pow(2, -1, p) % p
              for j, Q in enumerate(pts)] for i, P in enumerate(pts)]
        check(diag == [D[i][i] for i in range(r)])
        det = determinant([D[i][j] for i, j in combinations_with_replacement(range(r), 2)], r) % p
        bins = [F(0)]*p
        for i, x in zip(labels(p*p), symbols(E, p*p)):
            bins[-fermat(i, p)] += x
        check(bins == vector and sum(bins) == 0, N, bins)
        f = Fcyc(bins, a, p, r)
        moment = sum(x*comb(-j % p, r) for j, x in enumerate(bins))
        check(f == (-1)**r*residue(moment, p)*pow(a, -2, p) % p)
        e = (1-pow(a, -1, p))**2 % p
        u = f*pow(e*det, -1, p) % p if det else None
        check((D, det, f, e, u) == expected, N, D, det, f, e, u)
        A = tam*pow(torsion(E), -2, p) % p  # Sha input one
        check(f == e*A*det % p)
        if E == A37:
            flipped = Fcyc([bins[-j] for j in range(p)], a, p, r)
            reject("Fermat sign", flipped == e*A*det % p)
        if E == K4385:
            reject("missing Euler factor", f == A*det % p)
        show("cyclotomic", N=N, p=p, n=n, basis=pts, bins=bins, D=D,
             det=det, F_cyc=f, euler=e, u=u, A=A)
    for p in (3, 5, 7):
        v = [1]+[0]*(p-1)
        for r in range(4*p+1):
            check(Fcyc(v, 1, p, r) == 1, p, r)
            v = [v[j]-v[(j+1) % p] for j in range(p)]
        show("uniformizer division", p=p, degrees=[0, 4*p], cases=4*p+1)


def singular_tame():
    q, l = 191, 5
    x = contact(F1, (13, 33), q, l)
    aq = ap(F1, q)
    check(q+1-aq == 188 and aq == 4 and (aq-2) % l == 2)
    check(x["U"] == (66, 131) and x["psi"] == 36 and pow(36, 38, q) == 1 and x["C"] == 0)
    # Use the normalized twisted Manin paths directly at large q.
    g, log = logarithms(q, l)
    s = [normalization(F1)*v for v in raw_symbols(F1, q)]
    check(s == s[::-1] and smooth(F1, (13, 33)))
    show("symbols", q=q, scale=normalization(F1), first_half=s[:len(s)//2])
    moment = sum(v*log[i] for i, v in enumerate(s, 1))
    M = residue(moment, l)
    check(sum(s) == M == 0 and all(M == k*(aq-2)*x["C"] % l for k in range(l)))
    show("2.2 singular F1", q=q, l=l, n=q+1-aq, aq=aq, b=(aq-2) % l,
         g=g, moment=moment, leading=M, det=0, u=None, **x)


def log_series(z):
    # 2 atanh(z), 0 <= z <= 1/3. The omitted tail is < 10^-48.
    check(0 <= z.lo <= z.hi <= (SCALE+2)//3)
    term, total = z, box(0)
    for i in range(52):
        total += 2*term/(2*i+1)
        term = term*z*z
    return total+Box(0, 1)


LOG2 = log_series(box(F(1, 3)))


def log_int(n):
    k = n.bit_length()-1
    return k*LOG2+log_series(box(F(n-2**k, n+2**k)))


def lattice(E, pts):
    # For the twist use the rational x-coordinate on 389a1 over Q(i).
    b, c, h, k, delta = invariants(D389 if E == F1 else E)

    def dup(x, z):
        return (x**4-c*x*x*z*z-2*h*x*z**3-k*z**4,
                4*x**3*z+b*x*x*z*z+2*c*x*z**3+h*z**4)

    # On the unit square boundary the derivative in either chart is
    # bounded by four times the coefficient norm. Grid spacing 1/1024.
    norm = max(1+abs(c)+2*abs(h)+abs(k), 4+abs(b)+2*abs(c)+abs(h))
    grid = 1024
    for i in range(-grid, grid+1):
        for x, z in ((i, grid), (grid, i)):
            check(4*max(map(abs, dup(x, z))) >= grid**4+16*norm*grid**3)
    err = log_int(max(norm, 4*delta**2))/3

    def height(u, steps):
        x, z = u.numerator, u.denominator
        for _ in range(steps):
            x, z = dup(x, z)
            g = gcd(x, z)
            x, z = x//g, z//g
        return (log_int(max(abs(x), abs(z)))+Box(-err.hi, err.hi))/4**steps

    scale = F(-4 if E == F1 else 1)
    a = height(pts[0][0]/scale, 7)
    reg, radius = a, a/4
    if len(pts) == 2:
        d = height(pts[1][0]/scale, 7)
        cross = height(add(E, *pts)[0]/scale, 7)-a-d
        reg = a*d-cross*cross/4
        radius = (a+d+Box(0, max(abs(cross.lo), abs(cross.hi))))/4
    check(a.lo > 0 and reg.lo > 0)
    bound = 1
    while log_int(bound).lo <= err.hi+radius.hi:
        bound *= 2
    B, C, H, _, _ = invariants(E)
    for v in range(1, isqrt(bound)+1):
        z = v*v
        for x in range(-bound, bound+1):
            if gcd(x, z) != 1:
                continue
            X = int(scale)*x
            disc = ((4*X+B*z)*X+2*C*z*z)*X+H*z**3
            if disc < 0 or isqrt(disc)**2 != disc:
                continue
            if E == A65 and x == 0:
                continue  # known rational two-torsion
            check(height(F(x, z), 5).lo > radius.hi, E, x, z)
    return reg, bound


def leading(E, N, r):
    # Integrate the split Mellin transform by parts in log(t).
    # Each term exp(-c*n*t) is monotone. Bound on geometric cells.
    c = 2*PI/box(N).sqrt()
    step = log_series(box(F(1, 513)))
    a = coefficients(E, N, 512)
    total, y, j = box(0), c, 0
    while y.lo < 40*SCALE:
        end = y*257/256
        def decay(u):
            t = series(u/16)
            for _ in range(4):
                t = t*t
            return t
        t = Box(decay(end).lo, decay(y).hi)
        m = (40*SCALE+y.lo-1)//y.lo
        check(m <= 512)
        s = box(0)
        for n in range(m, 0, -1):
            s = (s+box(F(a[n], n)))*t
        # t^m <= exp(-40), |a_n/n| <= 2, 1-t > 1/16.
        check(t.hi*16 < 15*SCALE)
        s += Box(-10**33, 10**33)
        total += s*step*(1 if r == 1 else Box(j*step.lo, (j+1)*step.hi))
        y = end
        j += 1
    # log(t) <= c*t here. The remaining integral is < 10^-15.
    return 2*total+Box(-10**33, 10**33)


def global_check(E, N, pts, A):
    reg, bound = lattice(E, pts)
    value = leading(E, N, len(pts))
    ratio = value/(period(E)*reg*box(A))
    check(SCALE//2 < ratio.lo <= ratio.hi < 3*SCALE//2, E, ratio.lo, ratio.hi)

    def enclosure(b):
        return [b.lo*10000//SCALE, -(-b.hi*10000//SCALE)]

    show("global", N=N, search_bound=bound, regulator_1e4=enclosure(reg),
         leading_1e4=enclosure(value), relative_1e4=enclosure(ratio))


def image_check(E, l):
    b, c, _, _, delta = invariants(E)
    bad = next(p for p, v in factors(abs(delta)).items()
               if p != l and v % l and (b*b-24*c) % p)
    good = next(t for t in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
                if t != l and delta % t and
                pow(ap(E, t)**2-4*t, (l-1)//2, l) == l-1)
    show("image", l=l, multiplicative=bad, irreducible=good)
    return bad, good


def calibration(name, E, N, points, tests, sha=1):
    level, tam = conductor(E)
    check(level == N)
    a, b, c, d, e = E
    for x, y in points:
        check(y*y+(a*x+c)*y == ((x+b)*x+d)*x+e, name, x, y)
    t = torsion(E)
    A = F(tam*sha, t*t)
    r = len(points)
    check(root_number(E) == (-1)**r)
    for l in sorted({l for l, _ in tests}):
        image_check(E, l)
    if r:
        check(sha == 1)
        global_check(E, N, points, A)
    show(name, N=N, model=E, basis=points, rank_input=r, delta=invariants(E)[-1], Tamagawa=tam, torsion=t,
         Sha_input=sha, A=A, Omega=float(period(E).midpoint()), a5=ap(E, 5))
    if not r:
        central = symbols(E, 1)[0]
        check(central == A, "CENTRAL VALUE DISCREPANCY", name, central, A)
        if E == B37:
            check(ap(E, 5) == 0)
    for l, q in tests:
        check(N % l and gcd(N, q) == 1)
        if q == 1:
            show(name, l=l, u=residue(central, l), L_over_Omega=central)
            continue
        g, log = logarithms(q, l)
        aq = ap(E, q)
        b = (aq-2) % l
        check(b)
        s = symbols(E, q)
        check(sum(s) == (aq-2)*(central if not r else 0))
        # Coefficients of (1-pi)^(-log(a)) through degree two.
        moments = [sum(x*weight(log[i]) for i, x in enumerate(s, 1))
                   for weight in (lambda j: 1, lambda j: j, lambda j: j*(j+1)//2)]
        check(all(residue(x, l) == 0 for x in moments[:r]))
        M = residue(moments[r], l)
        local = []
        C = []
        det = 1
        if r:
            basis = points
            multiplier = 1
            if E == G:
                # Q is singular at 7. Double using the tangent y=2x-1.
                x, y = points[0]
                slope = F(3*x*x+2, 2*y+1)
                X = slope**2-2*x
                Y = slope*(x-X)-y-1
                check((X, Y) == (0, 0) and not smooth(E, points[0]))
                basis = [(int(X), int(Y))]
                multiplier = 2
                raw = contact(E, points[0], q, l)
                show("G invalid uncorrected frame", q=q, raw=raw,
                     raw_quotient=M*pow(b*raw["C"], -1, l) % l)
            if r == 2:
                if E == K4385:
                    check(points == [KA, KB] and A == 2)
                    check((l, q, g, q+1-aq, aq, b) == (7, 29, 2, 36, -6, 6))
                    check([2*x for x in s[:14]] == [3,-3,-1,3,3,3,2,-1,2,-3,-2,-3,0,-3])
                    # P=A-B, Q=-A-B. Negation sends y to -1-y.
                    negA, negB = [(x, -1-y) for x, y in points]
                    basis = [add(E, KA, negB), add(E, negA, negB)]
                    check(basis == [(0, 0), (-1, 2)])
                    # Columns (1,-1) and (-1,-1) in the supplied basis.
                    multiplier = abs(determinant([1, -1, -1], 2))
                basis = basis+[add(E, *basis)]
                check(basis[-1] == ((5, 9) if E == K4385 else (-2, -1)))
                check(all(x.denominator == y.denominator == 1 for x, y in basis))
                basis = [(int(x), int(y)) for x, y in basis]
            check(all(smooth(E, P) for P in basis))
            local = [contact(E, P, q, l) for P in basis]
            if r == 1:
                det = local[0]["C"]*pow(multiplier**2, -1, l) % l
                C = [[det]]
            else:
                a, d, z = [v["C"] for v in local]
                h = (z-a-d)*pow(2, -1, l) % l
                C = [[a, h], [h, d]]
                det = (a*d-h*h) % l
                if E == K4385:
                    check(C == [[6, 5], [5, 5]] and det == 5 and multiplier == 2)
                    wrong = M*pow(b*det, -1, l) % l
                    check(wrong == 4)
                    reject("missing index", wrong == residue(A, l))
                    show("K sublattice", C=C, det=det, index=multiplier, rejected_u=wrong)
                    inv = pow(multiplier**2, -1, l)
                    det = det*inv % l
                    # A=(P-Q)/2, B=-(P+Q)/2.
                    a, h, d = [(v*inv) % l for v in (a-2*h+d, d-a, a+2*h+d)]
                    C = [[a, h], [h, d]]
                    check(C == [[2, 5], [5, 0]] and (a*d-h*h) % l == det == 3)
                else:
                    check(C == [[0, 3], [3, 0]] and b == M == 2)
            if E == F1:
                check(det == l-1 and b == 2)
        u = M*pow(b*det, -1, l) % l
        show(name, l=l, q=q, g=g, n=q+1-aq, aq=aq, b=b, local=local, C=C,
             det=det, moment=moments[r], leading=M, u=u, expected=residue(A, l))
        check(u == residue(A, l), "CALIBRATION DISCREPANCY - STOP", name, l, q, u, A)
        if r == 2:
            # Repeated direction on actual symbols with L1=L2=log.
            mixed = sum(x*log[i]**2 for i, x in enumerate(s, 1))
            check(residue(mixed, l) == 2*u*b*det % l)
            if E == K4385:
                check(residue(mixed, l) == 2 and residue(mixed, l)*pow(2*b*det, -1, l) % l == u == 2)
                show("K repeated direction", second_moment=residue(mixed, l), u=u)
        if E == G and q == 31:
            vector = [2*s[i-1] for i in (1, 3, 4, 5, 6, 7, 9)]
            check(vector == [-1, 2, 2, 1, 1, 0, -1])
            show("G scaled symbols at q=31", vector=[int(x) for x in vector], local_data_corrected=True)


def fold(v, q):
    return [sum(v[i::q]) for i in range(q)]


def coordinates(v, p):
    """All primitive evaluations, in the power bases of zeta."""
    if len(v) == 1:
        return [v]
    q = len(v)//p
    top = [x-v[-q+i % q] for i, x in enumerate(v[:-q])]
    return coordinates(fold(v, q), p)+[top]


def reconstruct(values, p, divided=False):
    # A tuple without augmentation determines coefficients up to the
    # constant vector. Normalize its last coefficient to zero.
    v = [0] if divided else values[0]
    for top in values[int(not divided):]:
        q = len(v)
        b = fold(top, q)
        shift = b[-1]-v[-1] if divided else 0
        corrections = [divmod(x+shift-y, p) for x, y in zip(v, b)]
        if any(rem for _, rem in corrections):
            return None
        v = [x+corrections[i % q][0] for i, x in enumerate(top+[0]*q)]
    return v


def elementary_divisors(columns, p):
    """Diagonalize the evaluation matrix over Z_(p) by least-valuation pivots."""
    def valuation(x):
        a = x.numerator
        e = 0
        while a % p == 0:
            e += 1
            a //= p
        return e

    rows = [list(map(F, row)) for row in zip(*columns)]
    powers = []
    while rows:
        e, i, j = min((valuation(x), i, j) for i, row in enumerate(rows)
                      for j, x in enumerate(row) if x)
        powers.append(e)
        pivot = rows.pop(i)
        divisor = pivot.pop(j)
        for row in rows:
            multiple = row.pop(j)/divisor
            check(multiple.denominator % p)
            if multiple:
                for k, x in enumerate(pivot):
                    row[k] -= multiple*x
    return powers


def tower(p, n):
    size = p**n
    columns = []
    for i in range(size):
        v = [int(i == j) for j in range(size)]
        coords = coordinates(v, p)
        columns.append(sum(coords, []))
        check(reconstruct(coords, p) == v)
        check(reconstruct(coords[1:], p, True) == [x-v[-1] for x in v])
    # In the divided ring omit augmentation and the last group basis vector.
    powers = [n-j for j in range(n, 0, -1) for _ in range(p**j-p**(j-1))]
    check(elementary_divisors(columns, p) == powers+[n])
    check(elementary_divisors([c[1:] for c in columns[:-1]], p) == powers)
    q = size//p
    one = coordinates([1]+[0]*(size-1), p)
    for j in range(q+1):
        # Add (1-zeta_n)^j. The ordinary and divided overlap
        # thresholds differ by exactly one.
        b = one[-1].copy()
        for i in range(j+1):
            b[i] += (-1)**i*comb(j, i)
        case = one[:-1]+[b]
        full = reconstruct(case, p)
        reduced = reconstruct(case[1:], p, True)
        check((full is not None) == (j >= q))
        check((reduced is not None) == (j >= q-1))
        if j == q-1:
            reject("top overlap digit", full is not None)
            check((sum(reduced)-1) % size != 0)
            reject("constant mod p only", sum(reduced) % size == 1)
            check((sum(reduced)-1) % p == 0)
    for j in (1, q):
        v = [(-1)**i*comb(j, i) for i in range(size)]
        coords = coordinates(v, p)
        bad = [[0]*len(x) for x in coords[:-1]]+[coords[-1]]
        check((reconstruct(bad[1:], p, True) is not None) == (j == q))
        if j == 1:
            reject("separate divisibility", reconstruct(bad[1:], p, True) is not None)
            # Multiplication by X^q gives an integral undivided tuple.
            w = [(-1)**i*comb(q+1, i) for i in range(size)]
            check(reconstruct(bad[:-1]+[coordinates(w, p)[-1]], p) is not None)
    show("tower", p=p, n=n, basis=size, overlap=q, divided_overlap=q-1,
         smith=[powers.count(e) for e in range(n)]+[1])


def jets(p):
    cases = 0
    for m in (1, 2, 3):
        for r in range(2, p*p+3):
            threshold = m+(r > p)+(r > p*p)
            for n in range(6):
                ambiguity = [comb(p**n, i) % p**m for i in range(1, r+1)]
                divisible = not any(ambiguity[:-1])
                check(divisible == (n >= threshold), p, n, m, r)
                through_r = m+(r >= p)+(r >= p*p)
                check((not any(ambiguity)) == (n >= through_r), p, n, m, r)
                check((ambiguity[0] == 0) == (n >= m))
                if n == threshold and through_r > threshold:
                    reject("jet endpoint", not any(ambiguity))
                cases += 1
                if n == threshold-1:
                    reject("one layer too low", divisible)
    show("jet precision", p=p, cases=cases)


@lru_cache(None)
def exact_paths(E, m):
    v = [normalization(E)*x for x in raw_symbols(E, m)]
    check(len(v) == len(labels(m)) and v == v[::-1])
    return v


def wild_bins(E, p, n):
    m = p**(n+1)
    exponents = {pow(1+p, (p-1)*i, m): i for i in range(p**n)}
    check(len(exponents) == p**n)
    bins = [F(0)]*p**n
    for i, x in zip(labels(m), exact_paths(E, m)):
        j = exponents[pow(i, p-1, m)]
        if n:
            check((j+fermat(i, p)) % p == 0)
        bins[j] += x
    check(sum(bins) == 0)
    return bins


def unit_root(a, p, digits):
    alpha = a % p
    for i in range(1, digits):
        step = p**i
        alpha, = (t for t in range(alpha, step*p, step) if (t*t-a*t+p) % (step*p) == 0)
    return alpha


def arithmetic_tower(E, p, r):
    a = ap(E, p)
    low, high = wild_bins(E, p, 1), wild_bins(E, p, 2)
    check(fold(high, p) == [a*x for x in low] and wild_bins(E, p, 0) == [0])
    m = p*p
    if a % p:
        # Hensel lift and stabilize before testing the cyclic quotient.
        alpha = unit_root(a, p, 2)
        high = [(x*pow(alpha, -3, m)-y*pow(alpha, -4, m)) % m
                for x, y in zip(high, low*p)]
        target = [x*pow(alpha, -2, m) % m for x in low]
        check([x % m for x in fold(high, p)] == target)
        reject("missing transfer", [a*x*pow(alpha, -3, m) % m for x in low] == target)
    else:
        check(a == 0)
    # Work with the exact polynomial of these lifts (sum is a
    # multiple of m). Correct augmentation by changing only g^0.
    v = [residue(high[-i], m) for i in range(m)]
    check(sum(v) % m == 0)
    v[0] -= sum(v)
    check(reconstruct(coordinates(v, p), p) == v)
    linear = -sum(i*x for i, x in enumerate(v))
    leading = linear
    if r == 2:
        check(linear % m == 0)
        leading = sum(comb(i, 2)*x for i, x in enumerate(v))+linear//m*comb(m, 2)
    show("arithmetic tower", N=conductor(E)[0], p=p, size=m, r=r,
         stabilized=bool(a % p), leading=leading % m)


def supersingular():
    for E, p, pts, expected in (
            (A37, 17, [(0, 0)], (4, 4)),
            (A37, 19, [(0, 0)], (13, 13)),
            (D389, 107, [(0, 0), (1, 0)], (43, 43))):
        check(image_check(E, p) == {17: (37, 3), 19: (37, 2), 107: (389, 2)}[p], E, p)
        if p == 107:
            reject("square Frobenius discriminant", pow(ap(E, 3)**2-12, 53, p) == p-1)
        N, tam = conductor(E)
        check(N % p and ap(E, p) == 0 and tam == 1)
        bins = wild_bins(E, p, 1)
        r = len(pts)
        diag = [Ddiag(E, P, p, p+1) for P in pts]
        det = diag[0]
        if r == 2:
            diag.append(Ddiag(E, add(E, *pts), p, p+1))
            a, b, c = diag
            det = (a*b-((c-a-b)*pow(2, -1, p))**2) % p
            check(diag == [50, 96, 25])
            reject("unpolarized contact", a*b % p == det)
        value = Fcyc(bins, 1, p, r)
        check((det, value) == expected)
        check(value == residue(sum(x*comb(j+r-1, r) for j, x in enumerate(bins)), p))
        reject("supersingular sign", -value % p == det)
        show("supersingular", N=N, p=p, r=r, diag=diag, det=det, raw=value,
             u=value*pow(det, -1, p) % p, symbols=p*(p-1))


def mixed_supersingular():
    p, q, P = 17, 103, (0, 0)
    g, logs = logarithms(q, p)
    local = contact(A37, P, q, p)
    n, b = q+1-ap(A37, q), (ap(A37, q)-2) % p
    C, D = local["C"], Ddiag(A37, P, p, p+1)
    check((g, n, b, C, D) == (5, 86, 16, 7, 4))
    check((local["U"], local["psi"], local["W"]) == ((26, 64), 38, 80))
    tame = exact_paths(A37, q)
    direct = residue(sum(x*logs[i] for i, x in enumerate(tame, 1)), p)
    check(sum(tame) == 0 and direct == -n*C % p == 10)
    reject("direct label reversal", direct == n*C % p)

    m = q*p*p
    grid = [[F(0)]*p for _ in range(p)]
    for i, x in zip(labels(m), exact_paths(A37, m)):
        grid[logs[i % q]][-fermat(i, p)] += x
    check(sum(map(sum, grid)) == 0)
    moments = [sum(i*sum(row) for i, row in enumerate(rows))
               for rows in (grid, zip(*grid))]
    check(moments == [-160, -2129])
    zeros = []
    for v, z in product(range(p), repeat=2):
        bins = [F(0)]*p
        for i, j in product(range(p), repeat=2):
            bins[(v*i+z*j) % p] += grid[i][j]
        B = Fcyc(bins, 1, p, 1)*pow(b, -1, p) % p
        check(B == (v*C+z*D) % p)
        if not B:
            zeros.append((v, z))
    check(len(zeros) == p and (14, 1) in zeros)
    reject("omitted wild contact", (14*C) % p == 0)
    show("mixed supersingular", p=p, q=q, g=g, n=n, local_data=local,
         direct=direct, inverse=-direct % p, cases=p*p, zeros=len(zeros))


def parity_limits():
    p = 17
    def raw(n):
        v = wild_bins(A37, p, n)
        return [v[-j] for j in range(len(v))]

    def linear(v):
        return -sum(j*x for j, x in enumerate(v))

    previous = [raw(0), raw(1)]
    coefficients = [linear(previous[1])]
    normalized = []
    for n in (2, 3):
        v = raw(n)
        q = p**(n-2)
        check(fold(v, p*q) == [-x for x in previous[n-2]]*p)
        coefficients.append(linear(v))
        # Exact long division in gamma by f_{n-1}, then negate.
        degree = (p-1)*q
        quotient = [F(0)]*(len(v)-degree)
        for j in reversed(range(len(quotient))):
            quotient[j] = -v[j+degree]
            for i in range(p):
                v[j+i*q] += quotient[j]
        check(not any(v) and fold(quotient, q) == previous[n-2])
        normalized.append(linear(quotient))
        if n == 3:
            reject("parity sign", fold(quotient, q) == [-x for x in previous[1]])
            reject("parity factor", linear(quotient) == -coefficients[-1])
    check(coefficients == [-30, -289, -85901] and normalized == [17, 5053])
    show("parity limits", p=p, raw=coefficients, normalized=normalized,
         even=residue(normalized[0], p), odd=residue(normalized[1], p*p))


def projection_costs(p):
    """Measure the two Euler factors in the cyclotomic power basis."""
    def cost(constant, weight, j):
        v = [constant]+[0]*(p-1)
        v[j] -= weight
        v[-j] -= weight
        # The only rational relation is the all-ones vector.
        if len(set(v)) == 1:
            return None
        e = 0
        while sum(v) % p == 0:
            mean = sum(v)//p
            v = list(accumulate(x-mean for x in v))
            e += 1
        return e

    cases = zeros = 0
    bound = isqrt(4*p)
    for a in range(-bound, bound+1):
        if a % p != 1:
            continue
        # The root error has valuation at least 3(p-1), above both costs.
        inv = pow(unit_root(a, p, 3), -1, p**3)
        for j in range(p):
            raw = cost(a*a+1-p, a, j)
            stabilized = cost(1+inv*inv, inv, j)
            check(raw == (p-1 if not j else None if p == 3 else 2), p, a, j)
            check(stabilized == (2*(p-1) if not j else 2), p, a, j)
            if j and p > 3:
                reject("constant raw cost", raw == p-1)
            if not j:
                reject("single stabilized factor", stabilized == p-1)
            cases += 1
            zeros += raw is None
    show("projection costs", p=p, cases=cases, zeros=zeros)


def anomalous(E, pts, primes):
    p, a = 3, ap(E, 3)
    N, tam = conductor(E)
    check(image_check(E, p) == ((5, 2) if E == A65 else (389, 2)))
    check(a == -2 and N % p and tam == 1)
    # The first point reduces to order 3. Its triple generates
    # E_1/E_2, excluding rational local 3-torsion.
    P = pts[0]
    check(mul(E, 3, P)[0].denominator == 9)
    r = len(pts)
    wild_det = 1  # Empty restricted determinant in rank one.
    if r == 2:
        x, y = P
        R = add(E, pts[1], (x, -y-E[0]*x-E[2]))
        check(R == (-1, 1))
        twice = mul(E, 2, R)
        check(twice == (F(10, 9), F(-35, 27)) and Ddiag(E, R, p, 2) == 0)
        T = add(E, twice, mul(E, 6, P))
        check(T == (F(2353, 1296), F(89999, 46656)))
        wild_det = Ddiag(E, T, p, 1)
        check(T[0].denominator % 81 == 0 and wild_det == 1)
        reject("nonformal third part", Ddiag(E, R, p, 2) == wild_det)
    pure = wild_bins(E, p, 1)
    check(pure == ([1, -1, 0] if r == 1 else [-1, -1, 2]))
    scalar = Fcyc(pure, 1, p, r)*pow(wild_det, -1, p) % p
    check(scalar == 2)
    basis = pts if r == 1 else pts+[(-2, -1)]
    if r == 2:
        check(basis[-1] == add(E, *pts))
    check(all(smooth(E, Q) for Q in basis))
    for q in primes:
        g, logs = logarithms(q, p)
        j, b = logs[3], (ap(E, q)-2) % p
        diag = [contact(E, Q, q, p)["C"] for Q in basis]
        det, restricted = diag[0], 0
        if r == 2:
            x, y, s = diag
            det = (x*y-(s-x-y)**2) % p
            restricted = (2*x+2*y-s) % p
        check(det and b)
        levels = []
        for m in (q, 3*q, 9*q):
            data = [[F(0)]*3 for _ in range(3)]
            for i, x in zip(labels(m), exact_paths(E, m)):
                data[logs[i % q]][-fermat(i, p) if m == 9*q else 0] += x
            levels.append(list(map(sum, data)))
        tame, first, raw = levels
        check(sum(tame) == 0)
        U = [a*x-tame[(i-j) % p]-tame[(i+j) % p] for i, x in enumerate(tame)]
        check(first == U and raw == [a*x-2*y for x, y in zip(first, tame)])
        u = Fcyc(tame, 1, p, r)*pow(b*det, -1, p) % p
        check(u == 1 and Fcyc(raw, 1, p, r) == 0)
        # Retain two base-3 digits after removing the Euler factor.
        alpha = unit_root(a, p, 4)
        inv = pow(alpha, -1, 81)
        factor = (1+(1 if j else -2)*inv+inv**2) % 81
        check(gcd(factor, 81) == (3 if j else 9))
        stab = [(inv**2*x-3*inv**3*y) % 81 for x, y in zip(raw, first)]
        check(stab == [factor*x % 81 for x in tame])
        check(Fcyc([x/factor for x in stab], 1, p, r) == u*b*det % p)
        reject("wrong stabilized multiplicity",
               [(inv**2*x-inv**3*y) % 81 for x, y in zip(raw, first)] == stab)
        if r == 2 and not j:
            reject("premature rounding",
                   Fcyc([x % 27/factor for x in stab], 1, p, r) == u*b*det % p)
        if j:
            check(not any(raw))
            reject("raw zero projection", Fcyc(raw, 1, p, r) == u*b*det % p)
        else:
            check(raw == [6*x for x in tame])
            check(raw == ([0, -6, 6] if r == 1 else [-12, 6, 6]))
            recovered = Fcyc([x/6 for x in raw], 1, p, r)*pow(b*det, -1, p) % p
            check(recovered == u)
            reject("wrong anomalous divisor", Fcyc([x/3 for x in raw], 1, p, r) == u*b*det % p)
        values = []
        for z, v in product(range(p), repeat=2):
            bins = [F(0)]*p
            for i, k in product(range(p), repeat=2):
                bins[(v*i+z*k) % p] += data[i][k]
            value = Fcyc(bins, 1, p, r)*pow(b, -1, p) % p
            mixed_det = 1 if r == 1 else v*restricted+z*wild_det
            check(value == scalar*z*mixed_det % p)
            values.append(value)
        reject("wild equals tame", scalar == u)
        show("anomalous", N=N, q=q, g=g, j=j, diag=diag, det=det, b=b, factor=factor,
             restricted=restricted, raw_projection=raw, slice=values, c=scalar, u=u)


def ordinary_coefficients(E, p):
    # Use negative powers directly, independently of arithmetic_tower's
    # polynomial representative. Both coefficients are stable for odd p.
    check(ap(E, p) == -2 and wild_bins(E, p, 0) == [0])
    previous = [0]
    layers = []
    for n in (1, 2):
        m = p**n
        alpha = unit_root(ap(E, p), p, n)
        bins = wild_bins(E, p, n)
        b = [residue(x*pow(alpha, -n-1, m)-y*pow(alpha, -n-2, m), m)
             for x, y in zip(bins, previous*p)]
        check(sum(b) % m == comb(m, 2) % m == 0)
        coeff = [sum(x*comb(j+i-1, i) for j, x in enumerate(b)) % m for i in (1, 2)]
        layers.append(dict(alpha=alpha, raw=bins, stabilized=b, coeff=coeff))
        previous = bins
    return layers


def rank_certificates():
    for E, P, q, expected in (
            (A65, (1, 0), 5, [(4, 4), (6, 3)]),
            (D389, (0, 0), 389, [(5, 5, 5, 5), (6, 3, 6, 2), (9, 9, 3, 9)])):
        points = [P]
        if E == D389:
            Q = (1, 0)
            diff = add(E, Q, (0, -1))
            check(diff == (-1, 1))
            points.extend([Q, diff])
        delta = invariants(E)[-1]
        reductions = []
        for j in (2, 3, 5):
            if not delta % j:
                continue
            size = j+1-ap(E, j)
            def order(R):
                for i in range(1, size+1):
                    T = mul(E, i, R)
                    if T is None or T[0].denominator % j == 0:
                        return i
                raise AssertionError((E, j, R))
            reductions.append((size, *map(order, points)))
        check(reductions == expected and reductions[0][0] % 3)
        # At 3, Q-P has order two. At 5 on 389a1, P generates and Q
        # has order three. These give the rows of reduction modulo triples.
        rows = [[1]] if E == A65 else [[1, 1], [1, 0]]
        lower = rank(rows, 3)
        if E == D389:
            reject("dependent rank witnesses", rank(rows[:1], 3) == lower)

        check(image_check(E, 3) == (q, 2))
        disc = ap(E, 2)**2-8
        def full_inertia(v, discriminant):
            return v % 3 != 0 and discriminant % 3 == 2
        v = factors(abs(delta))[q]
        check(v == 1 and full_inertia(v, disc))
        reject("nonprimitive Tate parameter", full_inertia(3*v, disc))

        paths = symbols(E, 9)
        check(paths == exact_paths(E, 9))
        scaled = [2*x for x in paths]
        check(scaled == ([1, 0, -1, -1, 0, 1] if E == A65 else [-1, 2, -1, -1, 2, -1]))
        first, second = ordinary_coefficients(E, 3)
        check((first["alpha"], second["alpha"]) == (1, 4))
        check(first["coeff"] == ([2, 2] if E == A65 else [0, 2]))
        check(second["stabilized"] == ([1, 8, 8, 2, 7, 1, 1, 8, 0] if E == A65 else
                                       [8, 8, 2, 7, 7, 2, 8, 8, 4]))
        upper = next(i for i, x in enumerate(first["coeff"], 1) if x)
        check(lower == upper and second["coeff"][:lower] == [0]*(lower-1)+[8])
        raw = sum(x*comb(j+lower-1, lower) for j, x in enumerate(second["raw"]))
        reject("unstabilized mod nine", residue(raw, 9) == second["coeff"][lower-1])
        show("ordinary at three", N=conductor(E)[0], reductions=reductions, inertia=[q, v],
             discriminant=disc, doubled=list(map(int, scaled)), first=first, second=second,
             lower=lower, upper=upper, mu=0, lam=upper, unit=second["coeff"][upper-1])


def normalization_37():
    def bounds(x):
        return [x.lo*10**12//SCALE, -(-x.hi*10**12//SCALE)]

    def chi(a, p):
        return (pow(a, (p-1)//2, p)+1) % p-1

    check(root_number(A37) == -1 and torsion(A37) == 1)
    check(image_check(A37, 5) == (37, 3))
    reject("nonsplit twist", chi(-7, 5) == 1)
    reg, bound = lattice(A37, [(0, 0)])
    value = leading(A37, 37, 1)
    ratio = value/(period(A37)*reg)
    check(bound == 32 and bounds(ratio) == [992029429917, 1008351822197])
    check(162**2*SCALE < 163**2*ratio.lo <= 163**2*ratio.hi < 164**2*SCALE)
    aa = coefficients(A37, 37, 1024)
    for d, twist in ((-4, (0, 0, 0, -16, -16)), (-11, (0, 0, 1, -121, -333))):
        check(chi(d, 37) == chi(d, 5) == 1)
        t = series(2*PI/((-d)*box(37).sqrt()))
        x, total = box(1), box(0)
        for j in range(1, 1025):
            x *= t
            character = chi(j, 11) if d == -11 else (0, 1, 0, -1)[j % 4]
            total += 2*x*aa[j]*character/j
        tail = 4*x*t/(box(1)-t)
        L = total+Box(-tail.hi, tail.hi)
        normalized = L/period(twist)
        check(L.lo > 0 and matches([F(1)], [normalized], 326))
        if d == -11:
            check(invariants(twist)[-1] == 37*11**6)
            check(bounds(L) == [1478243417292, 1478243417293])
        show("split twist", d=d, central_1e12=bounds(L), ratio_1e12=bounds(normalized))

    first, second = ordinary_coefficients(A37, 5)
    a1 = second["coeff"][0]
    check((first["coeff"][0], second["alpha"], a1) == (1, 13, 21))
    e = (1-pow(second["alpha"], -1, 25))**2 % 25
    x, y = mul(A37, 8, (0, 0))
    check((x, y) == (F(21, 25), F(-69, 125)))
    T = -x/(y+F(1, 2))
    solutions = [(c, h) for c, h in product(range(5), repeat=2)
                 if (5+12*h-6*c*c) % 5 == (-26+272*c-48*c*h-16*c**3) % 5 == 0]
    check(solutions == [(3, 2)])
    sigma = T/5*(1+solutions[0][0]*T**2)

    def log5(u):
        return residue(sum((-1)**(j+1)*(u**4-1)**j/(4*j) for j in range(1, 8)), 125)

    height = -2*pow(64, -1, 125)*log5(sigma) % 125
    derivative = a1*log5(F(6)) % 125
    check((residue(sigma, 125), log5(sigma), log5(F(6))) == (34, 40, 55))
    check(e == 1 and derivative == e*height % 125 == 30)
    reject("omitted sigma correction", -2*pow(64, -1, 125)*log5(T/5) % 125 == height)
    reject("half height", 2*derivative % 125 == e*height % 125)
    reject("reversed analytic variable", -derivative % 125 == e*height % 125)
    show("rank one normalization", N=37, ratio_1e12=bounds(ratio), sigma=residue(sigma, 125),
         log_gamma=log5(F(6)), alpha=second["alpha"], euler=e, A1=a1, derivative=derivative,
         height=height, unit_ratio=derivative//5*pow(e*height//5, -1, 25) % 25)


def extensions():
    for p in (3, 5, 7):
        jets(p)
        tower(p, 2)
        projection_costs(p)
    tower(3, 3)
    for E, p, r in ((A65, 3, 1), (D389, 3, 2), (A37, 5, 1),
                    (D389, 5, 2), (A37, 17, 1)):
        arithmetic_tower(E, p, r)
    supersingular()
    mixed_supersingular()
    parity_limits()
    anomalous(A65, [(1, 0)], (19, 73))
    anomalous(D389, [(0, 0), (1, 0)], (7, 61))


def main():
    start = time.perf_counter()
    mutations.clear()
    for l, q in ((3, 13), (5, 11), (7, 29)):
        x = contact(A37, (0, 0), q, l)
        show("37a1 contact", l=l, q=q, **x)
        if l == 5:
            n = q+1-ap(A37, q)
            for name, bad in (("sign", -x["C"]), ("missing n", x["logW"])):
                reject(name, valid_contact(bad, -x["C"], x["logW"], n, l))
        glue(l)
    for p in (3, 5):
        for r in (1, 2, 3):
            rigidity(p, r, True)
        rigidity(p, 2, False)
        filtration(p, 2, 5 if p == 3 else 6)
        for r in (1, 2, 3):
            square(p, r)
    calibration("G", G, 77, [(2, 3)], [(5, 31), (5, 41)])
    calibration("B", B37, 37, [], [(5, 11)])
    calibration("37a1", A37, 37, [(0, 0)], [(5, 11), (5, 31), (7, 29), (7, 113)])
    calibration("F1", F1, 6224, [(13, 33)], [(5, 11)])
    singular_tame()
    calibration("389a1", D389, 389, [(0, 0), (1, 0)], [(5, 31)])
    calibration("K", K4385, 4385, [KA, KB], [(7, 29)])
    calibration("J", J, 571, [], [(5, 1), (7, 1)], sha=4)
    calibration("65a1", A65, 65, [(1, 0)], [(7, 43)])
    cyclotomic()
    check(len(mutations) == 8, mutations)
    extensions()
    check(len(mutations) == 29, mutations)
    ordinary_precision()
    cubic_rigidity()
    rank_certificates()
    normalization_37()
    check(len(mutations) == 47, mutations)
    show("mutations caught", count=len(mutations), cases=sorted(mutations))
    show("summary", seconds=round(time.perf_counter()-start, 3), curves_pass=True,
         manuscript_pass=True, sharpness_pass=True, cyclotomic_pass=True, extensions_pass=True,
         cubic_pass=True, iwasawa_pass=True, normalization_pass=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
