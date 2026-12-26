"""Finite diagnostics for the entropy and conditional variance arguments.

Only the combinatorial identities use exact arithmetic here. The entropy
comparisons use floats and do not enter the proof or its certificate.
"""
from collections import Counter, defaultdict
from fractions import Fraction as R
from itertools import combinations
from math import fsum, log, sqrt


def check(ok):
    if not ok:
        raise ArithmeticError("Paley diagnostic failed")


def entropy(counts):
    total = sum(counts.values())
    return fsum((v/total)*log(total/v) for v in counts.values() if v)


def F(x):
    return x*log(x)-(x-1)*log(x-1)


def E(x):
    return (x-1)/(2*x)


def fixture(order, n):
    # Cross-edge ties point from the A copy to the B copy.
    # A vertex of B beats a vertex of A exactly when it did so originally.
    squares = {j*j % order for j in range(1, order)}
    vtx = list(range(order))
    pred = {j: {u for u in vtx if (j-u) % order in squares} for j in vtx}
    check(all((u in pred[v]) != (v in pred[u]) for u, v in combinations(vtx, 2)))

    def common(U):
        return set.intersection(*(pred[j] for j in U))

    check(all(common(U) for U in combinations(vtx, n)))
    # Step i=3. In both tests |S| is at most 1, so S attains the minimum.
    ground = set(vtx) if n == 3 else pred[0]
    traces = {}
    widths = Counter()
    for U in combinations(sorted(ground), n):
        p = min(common(U))
        P = frozenset(pred[p] & ground)
        check(P.isdisjoint(U))
        traces[U] = P
        widths[len(P)] += 1
    Y = widths.most_common(1)[0][0]
    us = defaultdict(list)
    for U, P in traces.items():
        if len(P) == Y:
            us[P].append(U)
    all_q = {}
    sizes = Counter()
    for P in us:
        all_q[P] = Counter(traces[V] for V in combinations(sorted(P), n))
        for Q, count in all_q[P].items():
            sizes[len(P & Q)] += len(us[P])*count
    T = sizes.most_common(1)[0][0]
    qs = {P: Counter({Q: m for Q, m in all_q[P].items() if len(P & Q) == T})
          for P in us}
    masses = {P: len(us[P])*sum(row.values()) for P, row in qs.items() if row}
    check(sum(masses.values()) == sizes[T])

    # The retained distribution is uniform on (U,V) pairs, not on U.
    weight = {P: R(m, sizes[T]) for P, m in masses.items()}
    J1 = J2 = Z = UQ = UM = UQQ = QQ = inner = outer = overlap = R(0)
    q_hist = Counter()
    pair_hist = Counter()
    H_u_p = H_v_p = H_v_pq = H_q_p = 0.0
    for P, prob in weight.items():
        row = qs[P]
        H_u_p += float(prob)*log(len(us[P]))
        H_v_p += float(prob)*log(sum(row.values()))
        H_q_p += float(prob)*entropy(row)
        u = Counter(j for U in us[P] for j in U)
        q = Counter()
        for Q, m in row.items():
            f = R(m, sum(row.values()))
            H_v_pq += float(prob*f)*log(m)
            q_hist[Q] += prob*f
            Z += prob*f*len(Q)
            UQ += prob*f*sum(R(u[j], len(us[P])) for j in Q)
            for j in Q:
                q[j] += f
            # Explicitly enumerate every pair of second traces given P.
            for Q2, m2 in row.items():
                joint = prob*f*R(m2, sum(row.values()))
                pair_hist[Q, Q2] += joint
                M = Q ^ Q2
                QQ += joint*len(Q & Q2)
                UQQ += joint*sum(R(u[j], len(us[P])) for j in Q & Q2)
                inner += joint*len(P & M)
                outer += joint*len(M - P)
                UM += joint*sum(R(u[j], len(us[P])) for j in M)
        J1 += prob*sum(q[j]*(1-q[j]) for j in P)
        J2 += prob*sum(q[j]*(1-q[j]) for j in ground-P)
        overlap += prob*sum((R(u[j], len(us[P]))-R(n, len(ground)-Y)) *
                            (q[j]-R(1, 2)) for j in ground-P)

    check(sum(q_hist.values()) == sum(pair_hist.values()) == 1)
    check(inner == 2*J1 and outer == 2*J2)
    check(QQ == Z - J1 - J2)
    check(UQ - UQQ == UM/2)
    check(UQ == (Z-T)*R(n, len(ground)-Y) + overlap)
    tol = 1e-10
    check(abs(H_v_p-H_v_pq-H_q_p) < tol)
    H_u = entropy(masses)+H_u_p
    I = (entropy(q_hist)-H_q_p)/n
    I2 = (entropy(pair_hist)-2*H_q_p)/n
    check(-tol <= I <= I2+tol and I2 <= 2*I+tol)

    X, Y, T, Z = len(ground)/n, Y/n, T/n, float(Z/n)
    W = X-Y
    J1, J2, UM, UQ = [float(t/n) for t in (J1, J2, UM, UQ)]
    # At finite n the first two marginal entropy deficits need not vanish.
    D = F(X)-H_u/n
    G = F(Y)-H_v_p/n
    B = F(W)-H_u_p/n
    C = F(Y-T)-H_v_pq/n
    check(min(D, G, B, C) > 0)
    check(J1+tol >= T*(Y-T)/Y - (Y-T)**2*(sqrt(C)+sqrt(G))**2/2)
    m2 = float(UQQ/n)
    check(abs(m2 - (Z-J1-J2)/X) <= sqrt(E(X)*(D+I2))+tol)
    check(abs(UQ-m2-J2/W) <= sqrt(E(W)*B)/4+tol)
    check(abs(UM-2*(J1+J2)/X) <= sqrt(E(X)*(D+I2))+tol)
    check(abs(UM-2*J2/W) <= sqrt(E(W)*B)/2+tol)
    check(abs(UQ-Z/X) <= sqrt(E(X)*(D+I))+tol)
    check(abs(UQ-(Z-T)/W) <= sqrt((W/8-J2/2)*B)+tol)
    print(f"P_{order}, n={n}: {sizes[round(T*n)]} retained pairs, "
          f"{len(masses)} first traces, {len(q_hist)} second traces")
    print(f"  J1={J1:.8f}, J2={J2:.8f}, I={I:.8f}, I2={I2:.8f}")


if __name__ == "__main__":
    fixture(19, 3)
    fixture(67, 4)
