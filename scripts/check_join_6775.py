"""Exact terminal equations and zero-bend distance tests for PC-6775."""

from fractions import Fraction as Q
from itertools import product


def square_shift(m, k):
    # (m*kappa + k)^2 / 72 in basis 1,kappa, with kappa^2 = 2 - 4*kappa.
    return (Q(2*m*m+k*k, 72), Q(2*m*k-4*m*m, 72))


def distance_checks():
    lo, hi = Q(44948, 100000), Q(44950, 100000)
    assert lo*lo+4*lo < 2 < hi*hi+4*hi
    p, q = square_shift(1, 0), square_shift(1, -1)
    hits = []
    gaps = []
    for m, k in product(range(3), range(-12, 13)):
        if not (m or k):
            continue
        v, w = (m+k) % 6, k % 4
        f, g = Q(v*(6-v), 5), Q(w*(4-w), 3)
        a, b = square_shift(m, k)
        a += Q(m*m, 6)+Q(m % 2, 3)+f*(Q(1, 2)-p[0])+g*(Q(1, 2)-q[0])
        b -= f*p[1]+g*q[1]
        if a == 1 and not b:
            hits.append((m, k))
        else:
            gaps.append(min(a+lo*b, a+hi*b)-1)
    assert hits == [(1, -1), (1, 0), (2, 4)]
    assert min(gaps) > 0
    print("contact shift pairs", hits, "other squared-distance gaps above", float(min(gaps)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def terminal_check(r, s, u, p, q, lam, mu):
    units = [[Q(i == j) for i in range(10)] for j in range(10)]
    rows = []
    for e, t in product((-1, 1), repeat=2):
        for sign, label, z in ((1, -e*t, p), (-1, e*t, p), (t, e, q)):
            axis = (u*s*label-e*r, t*s-sign*u*r, z, t)
            row = []
            for a, c, C, y, v, b, B, d, w, I in units:
                x_velocity = (-sign*u*y+sign*e*mu*v, b+e*y+e*sign*B,
                              sign*lam*y+sign*e*v, 0)
                y_velocity = (a+t*c+t*label*C, -label*u*c, d+label*w, I)
                row.append(dot(axis, y_velocity) - dot(axis, x_velocity))
            rows.append(row)
    b = (p+q)*lam/(2*r*u)
    C = p*lam/r - u*b
    direction = [0, -s/r, C, 1, 0, b, 0, 0, 0, s*b-s*u*C]
    assert all(not dot(row, direction) for row in rows)
    rank = 0
    for col in range(10):
        for i in range(rank, len(rows)):
            if rows[i][col]:
                rows[i], rows[rank] = rows[rank], rows[i]
                divisor = rows[rank][col]
                rows[rank] = [x/divisor for x in rows[rank]]
                for j in range(rank+1, len(rows)):
                    h = rows[j][col]
                    rows[j] = [x-h*y for x, y in zip(rows[j], rows[rank])]
                rank += 1
                break
    assert rank == 9
    return rank


if __name__ == "__main__":
    distance_checks()
    ranks = [terminal_check(Q(1, 2), Q(2, 5), Q(1, 7*i+10), Q(1, 20), Q(-1, 15),
                            Q(-1, 5*i), Q(-1, 8)) for i in range(1, 11)]
    print("mixed and near equation ranks", ranks, "with null directions checked")
