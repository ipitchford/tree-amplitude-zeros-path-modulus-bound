#!/usr/bin/env python3
"""Exact checks for the extensions in Sections 3 and 6 of the manuscript.

Run from the package root:  python3 -B code/check_extensions.py [--output results/extensions.json]

Part A (exact, Z[sqrt 3]): the ten-vertex zero with k = Delta-1 collinear children
appended at one leaf has amplitude exactly zero, by enumeration of the original
vertex-permutation / alternating-form definition (Malkoun, arXiv:2508.13472v3,
eqs. (8) and (13)), for Delta = 3, 4, 5.  Also checks Lemma 3.5 (a straight star multiplies the amplitude
by k!) and Lemma 3.6 (a symmetric star gives message lambda*Jz, lambda >= 13/16 k!).
Part B (exact, Gaussian rationals): a rational thirteen-vertex path with
Re A < 1 (Proposition 6.2), by full enumeration of the original definition
(2^11 terms) and independently by the transfer recurrence (5.1).
Part C (exact, rational): the planar path sign induction of Corollary 5.3 on
random rational planar paths (illustration of a proved statement, not a proof).
Standard library only. Every check raises on failure, so it stays active under -O.
"""
from fractions import Fraction as Fr
from itertools import permutations, product
import json, sys, random

class CheckError(RuntimeError):
    pass

N_CHECKS = 0
def check(cond, msg):
    global N_CHECKS
    N_CHECKS += 1
    if not cond:
        raise CheckError(msg)

# ---------- generic exact tree amplitude from the original definition ----------
def tree_amplitude(n_vertices, edges, spinors, ring):
    """edges: list of (source, target); spinors: forward raw spinor of each edge.
    Half-edge at the source carries psi, at the target J psi. Returns
    (numerator, denominator) with the denominator prod omega(psi, J psi)."""
    add, mul, zero, one, Jop, _ = ring
    def om(a, b):
        return add(mul(a[0], b[1]), mul((neg(a[1], ring)), b[0]))
    half = {v: [] for v in range(n_vertices)}
    for e, (s, t) in enumerate(edges):
        half[s].append((e, 0)); half[t].append((e, 1))
    spin = {}
    for e, psi in enumerate(spinors):
        spin[(e, 0)] = psi; spin[(e, 1)] = Jop(psi)
    verts = [v for v in range(n_vertices) if half[v]]
    perms = [list(permutations(half[v])) for v in verts]
    total, count = zero, 0
    for choice in product(*perms):
        slot = {}
        for v, p in zip(verts, choice):
            for h, h2 in zip(half[v], p):
                slot[h] = spin[h2]
        term = one
        for e in range(len(edges)):
            term = mul(term, om(slot[(e, 0)], slot[(e, 1)]))
        total = add(total, term); count += 1
    den = one
    for e in range(len(edges)):
        den = mul(den, om(spin[(e, 0)], spin[(e, 1)]))
    return total, den, count

def neg(x, ring):
    return ring[1](x, ring[5])

# Z[sqrt3]: pairs (a, b) = a + b sqrt3, real spinors, J(x, y) = (-y, x)
def q_add(x, y): return (x[0]+y[0], x[1]+y[1])
def q_mul(x, y): return (x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def q_J(v): return ((-v[1][0], -v[1][1]), v[0])
QRING = (q_add, q_mul, (0, 0), (1, 0), q_J, (-1, 0))

# Gaussian rationals: pairs (re, im) of Fractions, J(x, y) = (-conj y, conj x)
def g_add(x, y): return (x[0]+y[0], x[1]+y[1])
def g_mul(x, y): return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def g_conj(x): return (x[0], -x[1])
def g_J(v): return ((-v[1][0], v[1][1]), g_conj(v[0]))
GRING = (g_add, g_mul, (Fr(0), Fr(0)), (Fr(1), Fr(0)), g_J, (Fr(-1), Fr(0)))

def q_bloch_raw(v):
    """Twice-scaled planar Bloch vector (x, z) of a real raw spinor: (2ab, a^2-b^2)."""
    a, b = v
    return (q_add(q_mul((2, 0), q_mul(a, b)), (0, 0)), q_add(q_mul(a, a), q_mul((-1, 0), q_mul(b, b))))

# ---------- Part A: zeros in every maximum degree ----------
def ten_vertex_data():
    zero = (0, 0)
    z = [((2, 0), zero), ((1, 0), (0, 1)), ((-1, 0), (0, 1))]      # norm 4
    u = [((0, 1), (1, 0)), (zero, (2, 0)), ((0, -1), (1, 0))]      # norm 4
    edges, spin = [], []
    # vertices: 0 root; 1+3j middle; 2+3j, 3+3j leaves at lengths 1, 2
    for j in range(3):
        mid = 1+3*j
        edges += [(0, mid), (mid, mid+1), (mid, mid+2)]
        spin += [z[j], u[j], u[j]]
    # twice (x,z) coordinates; each entry a+b*sqrt3
    pts = [(zero, zero), (zero, (2, 0)), ((0, 1), (3, 0)), ((0, 2), (4, 0)),
           ((0, 1), (-1, 0)), ((0, 1), (-3, 0)), ((0, 1), (-5, 0)),
           ((0, -1), (-1, 0)), ((0, -2), zero), ((0, -3), (1, 0))]
    return edges, spin, pts, u

def degree_zero(delta):
    edges, spin, pts, u = ten_vertex_data()
    edges, spin, pts = list(edges), list(spin), list(pts)
    leaf = 3                      # outer leaf w_{0,2}; reached along spinor u_0
    k = delta-1
    step = ((0, 1), (1, 0))       # twice the unit planar step in direction n(u_0) = (sqrt3/2, 1/2)
    br = q_bloch_raw(u[0])
    check(br == tuple((2*c[0], 2*c[1]) for c in step), 'appended direction disagrees with spinor u_0')
    for i in range(1, k+1):
        edges.append((leaf, len(pts)))
        spin.append(u[0])
        pts.append(tuple(q_add(pts[leaf][c], (i*step[c][0], i*step[c][1])) for c in range(2)))
    num, den, count = tree_amplitude(len(pts), edges, spin, QRING)
    deg = [sum(v in e for e in edges) for v in range(len(pts))]
    check(max(deg) == delta, 'wrong maximum degree')
    check(len(set(pts)) == len(pts), 'vertices not distinct')
    check(num == (0, 0), 'amplitude numerator not zero for Delta=%d' % delta)
    check(den != (0, 0), 'zero denominator')
    return {'max_degree': delta, 'vertices': len(pts), 'edges': len(edges),
            'original_definition_terms': count, 'numerator': list(num),
            'denominator_a_plus_b_sqrt3': list(den)}

def local_star_factor():
    """A leaf reached by spinor z with k children all of spinor z: message k! J z (k=1..4)."""
    out = []
    z = ((1, 0), (1, 1))  # a raw real spinor 1, 1+sqrt3 (any spinor works)
    for k in range(1, 5):
        # star: centre 0 with parent half-edge J z, children 1..k
        # amplitude of the star with an extra parent leaf p (vertex k+1) reached by edge p->0 with spinor z
        edges = [(k+1, 0)] + [(0, i) for i in range(1, k+1)]
        spin = [z]*(k+1)
        num, den, _ = tree_amplitude(k+2, edges, spin, QRING)
        fact = 1
        for i in range(2, k+1): fact *= i
        check(num == q_mul((fact, 0), den), 'star factor is not k! for k=%d' % k)
        out.append({'k': k, 'factor': fact})
    return out

def symmetric_star():
    """Lemma 3.6: with z=(1,0), Jz=(0,1) and children c_i = R_{beta_i} z (rational rotations,
    tan(beta/2) in {+-j/(10k^2)}, plus 0 for odd k), the message of the leaf is lambda*Jz exactly,
    lambda real, lambda >= (13/16) k!."""
    out = []
    for k in range(2, 7):
        ts = []
        for j in range(1, k//2+1):
            ts += [Fr(j, 10*k*k), Fr(-j, 10*k*k)]
        if k % 2:
            ts.append(Fr(0))
        cs = [((1-t*t)/(1+t*t), 2*t/(1+t*t)) for t in ts]      # R_beta (1,0)
        contents = [(Fr(0), Fr(1))] + cs                          # Jz, c_1..c_k
        M = [Fr(0), Fr(0)]
        for p in permutations(range(k+1)):
            term = Fr(1)
            for i in range(k):                                    # child slot i holds contents[p[i+1]]
                s_ = contents[p[i+1]]
                term *= cs[i][0]*s_[0]+cs[i][1]*s_[1]              # <c_i, s> (real)
            M[0] += term*contents[p[0]][0]; M[1] += term*contents[p[0]][1]
        fact = 1
        for i in range(2, k+1): fact *= i
        check(M[0] == 0, 'symmetric star message has a z-component (k=%d)' % k)
        check(M[1] >= Fr(13, 16)*fact, 'lambda below 13/16 k! (k=%d)' % k)
        # angle bound |beta| <= 1/(4k): beta = 2 atan t <= 2t
        check(all(2*abs(t) <= Fr(1, 4*k) for t in ts), 'angle bound violated')
        out.append({'k': k, 'tan_half_angles': [str(t) for t in ts], 'lambda': str(M[1]),
                    'lambda_over_k_factorial': float(M[1]/fact)})
    return out

# ---------- Part B: a thirteen-vertex path with negative real part ----------
def path_original(spinors):
    m = len(spinors)
    edges = [(i, i+1) for i in range(m)]
    return tree_amplitude(m+1, edges, spinors, GRING)

def g_div(x, y):
    d = y[0]*y[0]+y[1]*y[1]
    return ((x[0]*y[0]+x[1]*y[1])/d, (x[1]*y[0]-x[0]*y[1])/d)

def path_transfer(spinors):
    """Recurrence (5.1) with raw spinors: q_{k+1} = om(q,Jz_k) z_{k+1} + om(q,z_{k+1}) Jz_k,
    amplitude <z_m, q_m> / prod |z_k|^2."""
    def om(a, b): return g_add(g_mul(a[0], b[1]), g_mul((Fr(-1), Fr(0)), g_mul(a[1], b[0])))
    q = spinors[0]
    for k in range(len(spinors)-1):
        z, w = spinors[k], spinors[k+1]; Jz = g_J(z)
        c1, c2 = om(q, Jz), om(q, w)
        q = tuple(g_add(g_mul(c1, w[i]), g_mul(c2, Jz[i])) for i in range(2))
    zm = spinors[-1]
    ip = g_add(g_mul(g_conj(zm[0]), q[0]), g_mul(g_conj(zm[1]), q[1]))
    den = (Fr(1), Fr(0))
    for z in spinors:
        den = g_mul(den, (z[0][0]**2+z[0][1]**2+z[1][0]**2+z[1][1]**2, Fr(0)))
    return g_div(ip, den)

# Raw spinors (a, b+ci) as ((a,0),(b,c)); found by local search, rounded to Gaussian integers.
PATH13 = [((16, 0), (11, -46)), ((14, 0), (36, 32)), ((12, 0), (-45, 17)), ((10, 0), (34, -35)),
          ((13, 0), (5, 48)), ((9, 0), (-39, -30)), ((11, 0), (47, 12)), ((12, 0), (-35, 34)),
          ((9, 0), (15, -47)), ((13, 0), (22, 43)), ((12, 0), (-48, -3)), ((17, 0), (31, -36))]

def path13():
    sp = [tuple((Fr(a), Fr(b)) for a, b in s) for s in PATH13]
    num, den, count = path_original(sp)
    a1 = g_div(num, den)
    a2 = path_transfer(sp)
    check(count == 2**11, 'wrong term count for the thirteen-vertex path')
    check(a1 == a2, 'original definition and recurrence disagree')
    check(a1[0] < 1, 'real part is not below one')
    return {'vertices': len(sp)+1, 'raw_spinors': [[[str(c) for c in x] for x in s] for s in sp],
            'original_definition_terms': count,
            'amplitude_real': str(a1[0]), 'amplitude_imag': str(a1[1]),
            'amplitude_real_float': float(a1[0]), 'amplitude_imag_float': float(a1[1])}

# ---------- Part C: planar sign induction on random rational paths ----------
def planar_paths(trials=300, seed=20261125):
    rnd = random.Random(seed)
    for _ in range(trials):
        m = rnd.randint(2, 12)
        sp = [((Fr(rnd.randint(-9, 9)), Fr(0)), (Fr(rnd.randint(-9, 9)), Fr(0))) for _ in range(m)]
        sp = [s if (s[0][0], s[1][0]) != (0, 0) else ((Fr(1), Fr(0)), (Fr(0), Fr(0))) for s in sp]
        a = path_transfer(sp)
        check(a[1] == 0 and a[0] >= 1, 'planar path with amplitude below one')
    return {'random_rational_planar_paths': trials, 'all_real_and_at_least_one': True}

def main():
    out = {'status': 'PASS',
           'local_star_factor': local_star_factor(),
           'zeros_every_max_degree': [degree_zero(d) for d in (3, 4, 5)],
           'symmetric_star_factor': symmetric_star(),
           'thirteen_vertex_path': path13(),
           'planar_path_check': planar_paths()}
    out['checks_passed'] = N_CHECKS
    text = json.dumps(out, indent=2)
    if '--output' in sys.argv:
        with open(sys.argv[sys.argv.index('--output')+1], 'w') as fh:
            fh.write(text+'\n')
    print(text)

if __name__ == '__main__':
    try:
        main()
    except Exception as err:
        print(json.dumps({'status': 'FAIL', 'error_type': type(err).__name__, 'error': str(err),
                          'checks_completed': N_CHECKS}))
        sys.exit(1)
