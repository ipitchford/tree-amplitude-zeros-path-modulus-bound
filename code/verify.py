#!/usr/bin/env python3
"""Exact, independent certificates for the tree-amplitude results.

Run from the package root: python3 -B code/verify.py > results/verification.json

Uses the Python standard library only. Checks remain active under python -O.
The zero is checked both through the nine-edge Gram cross-sum and directly
through the original vertex-permutation / alternating-form definition.
The checks establish finite identities; they do not replace the manuscript's
proof of the universal path lower bound or establish historical priority.
"""
from fractions import Fraction
from itertools import permutations, product
from math import prod
from collections import Counter
import json
import sys


class VerificationError(RuntimeError):
    pass


CHECK_COUNT = 0


def check(condition, message):
    global CHECK_COUNT
    CHECK_COUNT += 1
    if not condition:
        raise VerificationError(message)


def permanent(matrix):
    n = len(matrix)
    return sum(prod(matrix[i][p[i]] for i in range(n))
               for p in permutations(range(n)))


def group_from_blocks(n, blocks):
    """Enumerate the full Young subgroup, with singleton blocks implicit."""
    choices = [list(permutations(block)) for block in blocks]
    result = []
    for selected in product(*choices):
        p = list(range(n))
        for block, image in zip(blocks, selected):
            for i, j in zip(block, image):
                p[i] = j
        result.append(tuple(p))
    check(len(result) == len(set(result)), 'Duplicate Young-group elements')
    return result


def integer_gram_zero():
    base = [[2, 1, -1], [1, 2, 1], [-1, 1, 2]]
    labels = [0, 1, 2, 2, 2, 0, 0, 1, 1]
    h = [[base[a][b] for b in labels] for a in labels]
    n = len(h)
    check(all(h[i][j] == h[j][i] for i in range(n) for j in range(n)),
          'The Gram certificate is not symmetric')
    h2 = [[sum(h[i][k]*h[k][j] for k in range(n))
           for j in range(n)] for i in range(n)]
    check(h2 == [[9*x for x in row] for row in h], 'H^2 != 9 H')
    check(sum(h[i][i] for i in range(n)) == 18, 'Unexpected trace')
    # A real symmetric matrix with H^2=9H has eigenvalues 0 and 9.
    # Trace 18 therefore certifies exactly two positive eigenvalues.
    p = group_from_blocks(n, [[0, 1, 2]])
    q = group_from_blocks(n, [[0, 3, 4], [1, 5, 6], [2, 7, 8]])
    check(len(p) == 6 and len(q) == 216, 'Wrong group sizes')
    intersection = set(p).intersection(q)
    check(intersection == {tuple(range(n))}, 'Nontrivial group intersection')
    histogram = Counter(prod(h[s[i]][t[i]] for i in range(n)) for s in p for t in q)
    expected_histogram = {-64: 368, -16: 384, 8: 128, 32: 288, 128: 120, 512: 8}
    check(dict(histogram) == expected_histogram, 'Incorrect integer-Gram term histogram')
    total = sum(value*count for value, count in histogram.items())
    check(sum(value*count for value, count in histogram.items() if value > 0) == 29696,
          'Wrong positive term subtotal')
    check(sum(value*count for value, count in histogram.items() if value < 0) == -29696,
          'Wrong negative term subtotal')
    diagonal = prod(h[i][i] for i in range(n))
    check(total == 0, 'The nine-edge cross-sum is not zero')
    check(diagonal == 512, 'Unexpected diagonal normalisation')
    positive_definite = [[40*h[i][j]+int(i == j) for j in range(n)]
                         for i in range(n)]
    pd_total = sum(prod(positive_definite[s[i]][t[i]] for i in range(n))
                   for s in p for t in q)
    pd_diagonal = 81**9
    check(pd_total == 141379059631752721, 'Wrong real-positive-definite cross-sum')
    check(pd_diagonal == 150094635296999121, 'Wrong positive-definite diagonal product')
    check(pd_total < pd_diagonal, 'The positive-definite matrix does not refute D')
    return {
        'vertices': 10, 'edges': 9, 'maximum_degree': 3,
        'base_matrix': base, 'labels': labels,
        'gram_matrix': h, 'gram_rank': 2,
        'gram_eigenvalues': {'9': 2, '0': 7},
        'group_sizes': [len(p), len(q)], 'terms': len(p)*len(q),
        'term_histogram': {str(value): count for value, count in sorted(histogram.items())},
        'positive_subtotal': 29696, 'negative_subtotal': -29696,
        'intersection_size': len(intersection), 'cross_sum': total,
        'diagonal_product': diagonal, 'normalised_amplitude': '0',
        'real_positive_definite_extension': {
            'matrix_formula': '40 H + I_9',
            'eigenvalues': {'361': 2, '1': 7},
            'cross_sum': pd_total, 'diagonal_product': pd_diagonal,
            'gap': pd_total-pd_diagonal}
    }


def qadd(x, y):
    return (x[0]+y[0], x[1]+y[1])


def qneg(x):
    return (-x[0], -x[1])


def qsub(x, y):
    return qadd(x, qneg(y))


def qmul(x, y):
    """Exact multiplication in Z[sqrt(3)]."""
    return (x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def qscale(k, x):
    return (k*x[0], k*x[1])


def qj(v):
    return (qneg(v[1]), v[0])


def qwedge(v, w):
    return qsub(qmul(v[0], w[1]), qmul(v[1], w[0]))


def qnorm(v):
    return qadd(qmul(v[0], v[0]), qmul(v[1], v[1]))


def qbloch_raw(v):
    return (qscale(2, qmul(v[0], v[1])),
            qsub(qmul(v[0], v[0]), qmul(v[1], v[1])))


def original_definition_zero():
    """Enumerate all 6^4 original vertex permutations with exact spinors."""
    zero, one = (0, 0), (1, 0)
    z = [((2, 0), zero), ((1, 0), (0, 1)), ((-1, 0), (0, 1))]
    u = [((0, 1), (1, 0)), (zero, (2, 0)), ((0, -1), (1, 0))]
    check(all(qnorm(v) == (4, 0) for v in z+u), 'Incorrect raw-spinor norm')
    s3 = list(permutations(range(3)))
    hub_matrix = []
    for zi in z:
        row = []
        for j in range(3):
            local = [qj(z[j]), u[j], u[j]]
            value = zero
            for p in s3:
                term = qwedge(zi, local[p[0]])
                term = qmul(term, qwedge(local[p[1]], qj(u[j])))
                term = qmul(term, qwedge(local[p[2]], qj(u[j])))
                value = qadd(value, term)
            row.append(value)
        hub_matrix.append(row)
    expected = [[(192, 0), (192, 0), zero],
                [zero, (192, 0), (192, 0)],
                [(-192, 0), zero, (192, 0)]]
    check(hub_matrix == expected, 'The original local contraction disagrees')
    total, count = zero, 0
    for root_p in s3:
        for middle_ps in product(s3, repeat=3):
            term = one
            for j in range(3):
                local = [qj(z[j]), u[j], u[j]]
                p = middle_ps[j]
                term = qmul(term, qwedge(z[root_p[j]], local[p[0]]))
                term = qmul(term, qwedge(local[p[1]], qj(u[j])))
                term = qmul(term, qwedge(local[p[2]], qj(u[j])))
            total = qadd(total, term)
            count += 1
    check(count == 1296, 'Wrong number of original-definition terms')
    check(total == zero, 'The original amplitude numerator is not zero')
    reduced = [[3, 3, 0], [0, 3, 3], [-3, 0, 3]]
    check(permanent(reduced) == 0, 'Reduced hub permanent is not zero')

    # Twice the (x,z) coordinates; every coordinate is a+b*sqrt(3).
    points = [
        (zero, zero),
        (zero, (2, 0)), ((0, 1), (3, 0)), ((0, 2), (4, 0)),
        ((0, 1), (-1, 0)), ((0, 1), (-3, 0)), ((0, 1), (-5, 0)),
        ((0, -1), (-1, 0)), ((0, -2), zero), ((0, -3), (1, 0))
    ]
    check(len(set(points)) == 10, 'Geometric vertices are not all distinct')
    edges = []
    for j in range(3):
        middle = 1+3*j
        edges.extend([[0, middle], [middle, middle+1], [middle, middle+2]])
        inner = tuple(qsub(points[middle][k], points[0][k]) for k in range(2))
        check(tuple(qscale(2, a) for a in inner) == qbloch_raw(z[j]),
              'An inner geometric direction disagrees with its spinor')
        for length in (1, 2):
            delta = tuple(qsub(points[middle+length][k], points[middle][k])
                          for k in range(2))
            check(tuple(qscale(2, a) for a in delta) ==
                  tuple(qscale(length, a) for a in qbloch_raw(u[j])),
                  'An outer geometric direction disagrees with its spinor')
    degrees = [sum(i in e for e in edges) for i in range(10)]
    check(max(degrees) == 3, 'The tree has incorrect maximum degree')
    return {
        'arithmetic': 'Z[sqrt(3)]',
        'original_vertex_permutation_terms': count,
        'raw_amplitude_numerator_a_plus_b_sqrt3': list(total),
        'normalising_denominator': 4**9,
        'normalised_hub_matrix': reduced,
        'normalised_hub_permanent': 0,
        'geometry_coordinate_encoding': 'Twice (x,z), each coordinate [a,b] means a+b*sqrt(3); y=0',
        'twice_planar_coordinates': points,
        'edges': edges, 'degrees': degrees, 'all_vertices_distinct': True
    }


def j(v):
    return (-v[1], v[0])


def dot(v, w):
    return v[0]*w[0]+v[1]*w[1]


def wedge(v, w):
    return v[0]*w[1]-v[1]*w[0]


def rational_tree_witness(a, b, expected):
    roots = [(1, 0), (3, 2), (1, 3), (-1, 3), (-3, 2)]
    outward = [(a*p-b*q, a*q+b*p) for p, q in roots]
    total, count = 0, 0
    for p in permutations(range(5)):
        for swaps in product((False, True), repeat=5):
            term = 1
            for k in range(5):
                incoming, outgoing = ((outward[k], j(roots[k])) if swaps[k]
                                      else (j(roots[k]), outward[k]))
                term *= wedge(roots[p[k]], incoming)*wedge(outgoing, j(outward[k]))
            total += term
            count += 1
    normaliser = prod(dot(r, r)*dot(v, v) for r, v in zip(roots, outward))
    value = Fraction(total, normaliser)
    check(value == expected, 'Wrong rational planar-tree amplitude')
    check(count == 3840, 'Wrong rational-tree permutation count')
    m = [[3*dot(r, s)+wedge(r, s) for s in roots] for r in roots]
    per = permanent(m)
    check(per == -1375920, 'Wrong integer five-by-five permanent')
    coefficient = Fraction(1, 2) if (a, b) == (1, 1) else Fraction(2, 5)
    check(coefficient**5*Fraction(per, prod(dot(r, r) for r in roots)) == value,
          'Direct original contraction and reduced permanent disagree')
    if (a, b) == (2, 1):
        check(0 < abs(value) < 1, 'The rational witness does not violate the modulus bound')
    points = [(0, 0, 0)]
    for r, v in zip(roots, outward):
        middle = (2*r[0]*r[1], 0, r[0]**2-r[1]**2)
        step = (2*v[0]*v[1], 0, v[0]**2-v[1]**2)
        leaf = tuple(middle[k]+step[k] for k in range(3))
        points.extend((middle, leaf))
    check(len(set(points)) == 11, 'The rational witness has coincident vertices')
    return {'outer_spinor_parameters': [a, b], 'vertices': 11,
            'terms': count, 'original_numerator': total,
            'normalising_denominator': normaliser, 'amplitude': str(value),
            'absolute_value_below_one': abs(value) < 1,
            'integer_hub_matrix': m, 'integer_hub_permanent': per,
            'integer_planar_coordinates': points}


def gadd(x, y):
    return (x[0]+y[0], x[1]+y[1])


def gmul(x, y):
    return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def gconj(x):
    return (x[0], -x[1])


def ggram(v, w):
    return gadd(gmul(gconj(v[0]), w[0]), gmul(gconj(v[1]), w[1]))


def gneg(v):
    return (-v[0], -v[1])


def gj(v):
    return (gneg(gconj(v[1])), gconj(v[0]))


def gwedge(v, w):
    return gadd(gmul(v[0], w[1]), gneg(gmul(v[1], w[0])))


def helix():
    """Check a thirteen-edge rational helix by 4096 original contractions."""
    zero, one = (Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))
    q = (Fraction(-3, 5), Fraction(4, 5))
    check(gmul(q, gconj(q)) == one, 'The helix parameter is not on the unit circle')
    powers = [one]
    for _ in range(12):
        powers.append(gmul(powers[-1], q))
    raw = [((Fraction(3), Fraction(0)), power) for power in powers]
    check(all(ggram(v, v) == (10, 0) for v in raw), 'A helix raw spinor has incorrect norm')
    total, count = zero, 0
    n = len(raw)
    for swaps in product((False, True), repeat=n-1):
        term = one
        for edge in range(n):
            source = raw[edge] if edge == 0 or not swaps[edge-1] else gj(raw[edge-1])
            target = gj(raw[edge]) if edge == n-1 or not swaps[edge] else raw[edge+1]
            term = gmul(term, gwedge(source, target))
        total = gadd(total, term)
        count += 1
    direct = tuple(x/(10**n) for x in total)
    trace = (Fraction(8, 5), Fraction(16, 25))
    negative_determinant = (Fraction(-39, 125), Fraction(-16, 25))
    values = [one, one]
    for _ in range(12):
        values.append(gadd(gmul(trace, values[-1]), gmul(negative_determinant, values[-2])))
    expected = (Fraction(-13788765954645623, 59604644775390625),
                Fraction(7794607707712151424, 298023223876953125))
    check(count == 4096, 'Wrong number of original helix terms')
    check(direct == expected, 'The original helix contraction does not have the claimed value')
    check(values[13] == expected, 'The helix recurrence does not match the original contraction')
    directions = [(Fraction(3, 5)*a, Fraction(3, 5)*b, Fraction(4, 5)) for a, b in powers]
    check(all(sum(x*x for x in d) == 1 for d in directions), 'A helix direction is not a unit vector')
    check(all(d[2] > 0 for d in directions), 'The helix does not increase strictly in height')
    return {'vertices': 14, 'edges': 13, 'original_vertex_permutation_terms': count,
            'raw_spinors': '(3,q^k), k=0,...,12, q=(-3+4i)/5',
            'spinor_normalisation_product': 10**13,
            'trace': [str(x) for x in trace],
            'negative_determinant': [str(x) for x in negative_determinant],
            'amplitude_real': str(expected[0]), 'amplitude_imaginary': str(expected[1]),
            'direct_original_definition_equals_recurrence': True,
            'geometry': 'Unit edges, every height increment 4/5; distinct vertices and disjoint nonincident edge height intervals'}


def split_leaf_value():
    c = Fraction(9, 10)
    s = 2+2*c*c-c
    t_squared = 3*c*c
    direct = Fraction(3, 2)*s*(s*s-3*t_squared)
    factored = 6*s*(c-1)**2*(c*c+c+1)
    check(direct == factored == Fraction(13821, 31250), 'Incorrect split-leaf rational amplitude')
    check(0 < direct < 1, 'The split-leaf amplitude does not violate the modulus bound')
    return {'vertices': 10, 'cosine_twice_splitting_angle': str(c),
            's': str(s), 't_squared': str(t_squared), 'amplitude': str(direct),
            'independent_coefficient_check': 'Matches the original-definition F0 computed in verify_nonoverlap.py'}


def path_transfer(word, vectors):
    zero, one = (0, 0), (1, 0)
    spinors = [vectors[i] for i in word]
    n = len(spinors)
    state = [one, zero]
    for i in range(n):
        nxt = [zero, zero]
        for left in (0, 1):
            for right in (0, 1):
                if (i == 0 and left) or (i == n-1 and right):
                    continue
                a, b = ((i+right, i-left) if i % 2 == 0 else (i-left, i+right))
                nxt[right] = gadd(nxt[right], gmul(state[left], ggram(spinors[a], spinors[b])))
        state = nxt
    den = prod(ggram(v, v)[0] for v in spinors)
    return (Fraction(state[0][0], den), Fraction(state[0][1], den))


def staircase():
    zero, one, imag = (0, 0), (1, 0), (0, 1)
    vectors = [(one, zero), (zero, one), (one, one),
               (one, (-1, 0)), (one, imag), (one, (0, -1))]
    period = (0, 2, 4, 1, 3, 5)
    recurrence = [(1, 0), (2, 0)]
    for n in range(2, 61):
        recurrence.append(gadd(gmul((3, -1), recurrence[-1]),
                               gmul((0, 2), recurrence[-2])))
    for n in range(1, 61):
        actual = path_transfer((period*((n+5)//6))[:n], vectors)
        expected = (Fraction(recurrence[n][0], 2**n),
                    Fraction(recurrence[n][1], 2**n))
        check(actual == expected, 'Staircase transfer/recurrence mismatch at n='+str(n))
    value = (Fraction(recurrence[17][0], 2**17),
             Fraction(recurrence[17][1], 2**17))
    check(value == (Fraction(-23997, 512), Fraction(-257547, 512)),
          'Wrong 17-edge staircase cross-sum')
    points = [(-((k+1)//3), k//3, (k+2)//3) for k in range(18)]
    check(len(set(points)) == 18, 'Repeated staircase vertex')
    directions = [(0, 0, 1), (-1, 0, 0), (0, 1, 0)]
    for k in range(17):
        difference = tuple(points[k+1][i]-points[k][i] for i in range(3))
        check(difference == directions[k % 3], 'Incorrect staircase edge')
    return {'vertices': 18, 'edges': 17, 'integer_coordinates': points,
            'real_part': str(value[0]),
            'cross_sum_imaginary_part_conjugate_linear_first': str(value[1]),
            'source_amplitude_convention': 'May conjugate the cross-sum; the stated real part is unchanged',
            'exact_recurrence_checks': 60,
            'gaussian_integer_recurrence': 'p[0]=1, p[1]=2; p[n]=(3-i)p[n-1]+2i p[n-2]; f[n]=p[n]/2^n'}


def main():
    from verify_nonoverlap import certify as certify_nonoverlap
    results = {
        'status': 'PASS',
        'integer_gram_zero': integer_gram_zero(),
        'original_definition_zero': original_definition_zero(),
        'rational_modulus_counterexample': rational_tree_witness(2, 1, Fraction(-169344, 203125)),
        'rational_negative_counterexample': rational_tree_witness(1, 1, Fraction(-1323, 520)),
        'staircase_real_part_counterexample': staircase(),
        'rational_helix_real_part_counterexample': helix(),
        'separated_leaf_ten_vertex_modulus_counterexample': split_leaf_value(),
        'nonoverlapping_planar_zero': certify_nonoverlap(),
    }
    results['explicit_checks_passed'] = CHECK_COUNT
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        print(json.dumps({'status': 'FAIL', 'error_type': type(error).__name__,
                          'error': str(error), 'checks_completed': CHECK_COUNT}, indent=2))
        sys.exit(1)
