"""How far off a linear solve is once a part bends a lot: the elastica (the exact large-deflection curve of a thin elastic
line) against the straight-line answer. Shapes: a straight arm clamped at one end, and a bracket, a leg clamped at the bottom with
the arm square to its top. The load hangs on the arm's end and keeps pointing down. The angle is how far the arm's end turns
in the linear answer, which is what layerwise measures as rotation_deg. Run: python validation/large_deflection_check.py  (a few seconds)."""
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.special import ellipe, ellipeinc, ellipk, ellipkinc

def linear(a, leg):
    """(sag, end rotation in radians) at load a = P arm^2 / EI, lengths in arms."""
    return a * (1 / 3 + leg), a * (1 / 2 + leg)

def elastica(a, leg):
    """(sag, end rotation, bending moment at the clamp over the linear one). Along the line d(rotation)/ds = moment / EI, and the
    moment is the load times its sideways distance as bent, so where the arm's end finishes (p) is solved for too."""
    legs = [(leg, np.pi / 2)] * (leg > 0) + [(1.0, 0.0)]; n = len(legs); s = np.linspace(0, 1, 60); x = y = 0.0; guess = []
    for L, d in legs: guess += [x + L * np.cos(d) * s, y + L * np.sin(d) * s, 0 * s]; x += L * np.cos(d); y += L * np.sin(d)
    def slope(t, Y, p): return np.array([v for i, (L, d) in enumerate(legs) for v in (L * np.cos(Y[3 * i + 2] + d), L * np.sin(Y[3 * i + 2] + d), -L * a * (p[0] - Y[3 * i]))])
    def ends(A, B, p): return np.concatenate([A[:3]] + [A[3 * i:3 * i + 3] - B[3 * i - 3:3 * i] for i in range(1, n)] + [[B[3 * n - 3] - p[0]]])
    q = solve_bvp(slope, ends, s, np.array(guess), p=[x], tol=1e-8, max_nodes=20000)
    if not q.success: raise RuntimeError(q.message)
    return y - q.y[-2, -1], -q.y[-1, -1], q.y[-3, -1]

def closed_form(a):
    """(sag, end rotation) of the straight arm from the elliptic integrals: a second way to the same curve."""
    m = lambda t: (1 + np.sin(t)) / 2; phi = lambda t: np.arcsin(1 / np.sqrt(2 * m(t)))
    t = brentq(lambda t: ellipk(m(t)) - ellipkinc(phi(t), m(t)) - np.sqrt(a), 1e-6, 1.5); return 1 - 2 / np.sqrt(a) * (ellipe(m(t)) - ellipeinc(phi(t), m(t))), t

def off(deg, leg):
    """At this much rotation in the linear answer: (true sag over linear, true failure load over linear). Failure is when the
    moment at the clamp reaches a set value."""
    a = np.radians(deg) / linear(1.0, leg)[1]
    return elastica(a, leg)[0] / linear(a, leg)[0], brentq(lambda f: f * elastica(f * a, leg)[2] - 1, 0.5, 2.0)

if __name__ == "__main__":
    s, t, _ = elastica(1.0, 0); c = closed_form(1.0); print(f"straight arm at P L^2 / EI = 1: sag {s:.5f} L, end turned {t:.5f} rad; from elliptic integrals {c[0]:.5f}, {c[1]:.5f}")
    print("true / linear, sag and failure load"); print("degrees  " + "".join(f"{f'leg {g} x arm' if g else 'straight arm':>16s}" for g in (0, 0.5, 1, 1.5)))
    for deg in (5, 10, 15, 20, 30, 40): print(f"{deg:7d}  " + "".join(f"{'%.3f  %.3f' % off(deg, g):>16s}" for g in (0, 0.5, 1, 1.5)))
