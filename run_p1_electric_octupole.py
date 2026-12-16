"""Reference electric octupolar tidal Love number of the p=1 Lü black hole.

Place this file beside numerics.py in QuadraticTLN_alpha_scan and run
    python run_p1_electric_octupole.py
Use --help for convergence and background controls. The default run saves
benchmark_runs/p1_electric_octupole/<run-id>/, including convergence.csv,
summary.json and one checkpoint per matching calculation. No existing tidal
results are modified. Internal units are m2=r_h=1, alpha/r_h^2=1/2.

The metric convention is h_tt=A*U*P3(cos theta). At infinity U is expanded
in the exact Schwarzschild massless columns with leading terms a*r^3 and
b*r^-4. We report b/a/r_h^7, lambda_E3/r_h^7=(b/a/r_h^7)/15, and
k3=(b/a/r_h^7)/2. The last two use Q_L=-lambda_E3 E_L and the usual STF
multipole convention. Massive decaying columns are retained in matching.

The exact rational coefficients printed below were obtained by projecting
the covariant linearized Einstein-Weyl equations with P3 and imposing
delta R=0. The reduction uses the state (U,W,P2,eta,Gamma,Gamma').
"""
from __future__ import annotations

import argparse
from bisect import bisect_right
import csv
from dataclasses import asdict, dataclass, replace
from decimal import Decimal, getcontext
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import mpmath as mp


ROOT = Path(__file__).resolve().parent
BG_FIELDS = ("A_normalized", "B", "Ricci_t_t", "d_Ricci_t_t_dr", "Ricci_r_r")
ONE = mp.mpf(1)

# BEGIN GENERATED RATIONAL COEFFICIENTS
def _operator_values(r, B, u, d, c, mu, unit):
    x0 = r*u
    x1 = 2*B
    x2 = x0*x1
    x3 = r**2
    x4 = u**2
    x5 = x3*x4
    x6 = B*x5
    x7 = 1/x3
    x8 = 1/B
    x9 = 1/u
    x10 = x8*x9
    x11 = x10*x7
    x12 = 10*x11
    x13 = 2*x10
    x14 = 1/r
    x15 = x14*x9
    x16 = 4*B
    x17 = x0*x16
    x18 = B*x0
    x19 = B**2
    x20 = d**2
    x21 = x20*x3
    x22 = d*r
    x23 = r**3
    x24 = u**3
    x25 = x23*x24
    x26 = x19*x25
    x27 = x19*x5
    x28 = B**3
    x29 = r**4
    x30 = u**4
    x31 = x29*x30
    x32 = x28*x31
    x33 = r**5
    x34 = u**5*x28*x33
    x35 = x25*x28
    x36 = 40*B
    x37 = c*x3
    x38 = x0*x19
    x39 = B*u
    x40 = x23*x39
    x41 = c*x40
    x42 = 6*c
    x43 = x19*x33
    x44 = x24*x43
    x45 = d*x30*x43
    x46 = B*x4
    x47 = x29*x46
    x48 = x20*x47
    x49 = 12*x19
    x50 = c*x29*x4
    x51 = d*x23
    x52 = x4*x51
    x53 = x20*x40
    x54 = d*x3
    x55 = u*x54
    x56 = 24*x19
    x57 = 32*B
    x58 = x39*x54
    x59 = d*x24*x29
    x60 = -280*x18 - 6*x19*x59
    x61 = 1/(3*x18 + 3*x22 + 10)
    x62 = x10*x61
    x63 = x62/x29
    x64 = x46*x51
    x65 = x26 - 2*x27
    x66 = 8*x19
    x67 = 28*B
    x68 = 10*x0
    x69 = u*x23
    x70 = c*x69
    x71 = -x1*x70
    x72 = 6*x22
    x73 = B*x72 - 20
    x74 = x16*x37 + x19*x68 + 6*x21 + 14*x22 - x66 + x67 + x71 + x73
    x75 = 2*x26
    x76 = x5*x66
    x77 = mu*x69
    x78 = x11*x61
    x79 = x19*x31
    x80 = 8*B
    x81 = x0*x80
    x82 = mu*x29*x4
    x83 = B*x59
    x84 = 12*x64 + 3*x83 + 80
    x85 = x1*x50 + x16*x70
    x86 = 24*x21
    x87 = 16*B
    x88 = -56*x22 - x37*x87 - x86
    x89 = 1/x23
    x90 = x89*x9
    x91 = x61*x90
    x92 = ((1 * unit / 2))*x91
    x93 = 16*x19
    x94 = 6*x58
    x95 = 6*x27 + x94
    x96 = 2*x61
    x97 = 3*x26
    x98 = x20*x69
    x99 = -80*B - 40*r*u + x0*x36 - 3*x19*x29*x30 + 40*x37 + x42*x47 + 12*x58 + x84
    x100 = -28*x55 - x97 - 9*x98 - x99
    x101 = x62*x89
    x102 = -x6
    x103 = -x16 + 2*x37 + 4
    x104 = -x102 - x103 - x55
    x105 = 3*x55 + x68
    x106 = x103 + x105 + x6 + x77
    x107 = x14*x62
    x108 = 3*x98
    x109 = x37*x80
    x110 = -x17 - x87
    x111 = -20*x0
    x112 = 16*x55
    x113 = 8*x37
    x114 = -8*r*u*x19 + x109 - x113 - 16*x19 + x57 - x79 + x83 + x85 - 16
    x115 = 10*x61
    x116 = r*(x0 - 2)
    x117 = x115*x116
    x118 = ((1 * unit / 2))*x8
    x119 = x15*x61
    x120 = B*x61
    x121 = x120*x7*x9*(-B*x25 + 2*B*x3*x4 + 2*mu*x29*x4 - 44*x0 - x110 - x113 - 3*x52 - 6*x55 - 2*x70 - 4*x77 - 16)
    x122 = x108 + x114
    return (
        -x11*(x2 + x6 + 10),
        x12,
        x13,
        2*x15*(x0 + 2),
        x13*(x16 + x17 + x6 - 4),
        0,
        -x13*x7*(x18 + 5),
        x12,
        x13,
        4*x15,
        4*x10*(x1 + x18 - 2),
        0,
        ((1 * unit / 4))*x63*(120*B*x22 + 80*B*x37 + 560*B - 160*x19 + 120*x21 + 280*x22 - 60*x26 - 40*x27 - 27*x32 + 3*x34 + 6*x35 + x36*x5 + 280*x38 - 40*x41 - x42*x44 - 3*x45 + 9*x48 + x49*x50 + x49*x52 + x52*x57 + 18*x53 + x55*x56 + 176*x58 + x60 - 400),
        -5*x63*(-10*x18 + 8*x58 - x64 + x65 + x74),
        x78*(B*mu*x29*x4 - x1*x77 - 30*x18 - 18*x58 - x74 - x75 - x76),
        -x92*(24*B*d*r + 24*B*d*u*x3 + 8*B*mu*u*x23 + 2*B*mu*x24*x33 + 112*B + 32*r*u*x19 + 6*u*x20*x23 - 200*x0 - 32*x19 - 14*x26 - 12*x27 - 40*x55 - 164*x6 - x79 - x80*x82 + x81 - x84 - x85 - x88),
        -x78*(B*x86 - 192*B - 2*c*x44 + 24*x0*x28 + x0*x93 + 18*x19*x52 + 56*x19*x55 + 144*x19 + x22*x56 + x22*x57 - 52*x26 + 24*x27 + 16*x28*x5 - 32*x28 - 12*x32 + x34 + 10*x35 + x36*x52 + x37*x93 + 8*x41 - x45 + 6*x48 + 12*x53 - 36*x58 + 140*x6 + x60 + x88 + 80),
        -x96*(34*x18 + 6*x38 - 5*x6 - x72 + x73 + x95),
        ((1 * unit / 4))*x100*x101,
        -5*x101*x104,
        x106*x107,
        -(1 * unit / 2)*x78*(x1*x82 + x108 - x109 + x110 - x16*x77 + 14*x27 + 4*x38 + 10*x55 + 10*x6 + 3*x64 + x71 + x75 + x93 + x94),
        -x107*(-x1*x52 - x111 - x112 - x114 - x16*x55 - 48*x6 + x75 + x76 - x81),
        x117,
        0,
        0,
        0,
        0,
        0,
        1,
        x118*x89*(-d + x39),
        0,
        0,
        -2*x89,
        x7*x8*(mu*x3 - x1 - x2 + 12),
        -x118*x14*(x16 + x18 + x22),
        -x100*x92,
        x104*x115*x90,
        -x119*(x102 + x105 + 4*x37 + 2*x77 - x80 + 8),
        x121,
        x15*x96*(10*d*u*x3 + 140*r*u - x0*x67 - x122 - x52*x80 - 10*x58 - 22*x6 - x65),
        -20*x116*x120,
        -(1 * unit / 4)*x91*(-x108 - 9*x26 - 8*x55 - 20*x6 - x99),
        -x92*(x108 + x111 + 20*x18 - x36 + 20*x37 + 14*x55 - 6*x6 + 6*x64 + x95 + x97 + 40),
        -x106*x119,
        ((1 * unit / 2))*x121,
        x119*(160*r*u + x112 - x122 - 48*x18 - 7*x26 - 4*x27 - x55*x87 - 36*x6 - 14*x64),
        -B*x117,
    )

def _schwarzschild_map(r, M, unit):
    x0 = M*r
    x1 = M**2
    x2 = 6*x1
    x3 = r**2
    x4 = 30*x3
    x5 = r**4
    x6 = r**3
    x7 = 10*x6
    x8 = x1*x3
    x9 = r**6
    x10 = M*x6
    x11 = r**5
    x12 = M*x11
    x13 = 2*x12
    x14 = 5*x3
    x15 = 1/(-80*x0 + x1*x14 + 38*x1 - 22*x10 - x13 + x4 + 10*x5 + x9)
    x16 = M*x3
    x17 = 5*x5
    x18 = r*x1
    x19 = 240*r
    x20 = 4*M
    x21 = 1/(-160*x0 + 76*x1 - 44*x10 - x11*x20 + 60*x3 + 20*x5 + 10*x8 + 2*x9)
    x22 = 8*M
    x23 = 6*M
    x24 = 1/(5*r + x23)
    x25 = 10*r
    x26 = 1/(x23*x3 + 5*x6)
    x27 = -40*x3
    x28 = 24*x1 + x27
    x29 = 48*x1 + x27
    x30 = 2*x1
    return (
        x15*(M*x7 + 64*x0 - x2 - x4 - 6*x5 + 3*x8),
        x15*(-M*x17 + x11 - 38*x16 + 36*x18 + x2*x6 + x7),
        x15*(-960*x0 - 240*x10 + 480*x3 + 120*x5),
        x15*(360*M*x3 - x1*x19 - 120*x6),
        x21*(-3*M*x5 + x11 + 12*x18 - x20*x3),
        x21*(x13 - x17 + x22*x6 + 4*x8 - x9),
        x15*(-180*x16 + 60*x6),
        x15*(-140*x10 - 20*x12 + 60*x5 + 50*x8 + 10*x9),
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        1,
        x24*(x20 + x25 + 2*x6),
        x26*(-92*x0 - 12*x10 - x28 + 4*x5),
        -x19*x24,
        x24*(140*x0 + x28),
        x24*(x22 + x25 + x6),
        x26*(-52*x0 - x23*x6 - x29 + 2*x5),
        x24*(-144*M - x19),
        x24*(76*x0 + x29),
        (r*x22 - x14 + x30)/(M*x3 - r*x30),
        5/M,
    )

def _asymptotic_rational_coefficients(M, unit):
    return (
        ((0, -2, 6*M, -4*M**2 - 20, 70*M, -82*M**2 - 60, 40*M**3 + 280*M, -444*M**2, 256*M**3,), (-1, 4*M, -4*M**2 - 10, 42*M, -49*M**2 - 30, 10*M**3 + 140*M, -198*M**2, 76*M**3,)),
        ((0, 0, 0, 0, 0, 0, -720*M, 1920*M**2, -1200*M**3,), (-1, 4*M, -4*M**2 - 10, 42*M, -49*M**2 - 30, 10*M**3 + 140*M, -198*M**2, 76*M**3,)),
        ((0, 0, 0, -1, 2*M, -5, 8*M, 4*M**2,), (1, -2*M, 10, -22*M, 5*M**2 + 30, -80*M, 38*M**2,)),
        ((0, -2, 6*M, -4*M**2 - 40, 144*M, -134*M**2 - 180, 10*M**3 + 740*M, -896*M**2, 276*M**3,), (-1, 4*M, -4*M**2 - 10, 42*M, -49*M**2 - 30, 10*M**3 + 140*M, -198*M**2, 76*M**3,)),
        ((1, -2*M, 22, -48*M, 11*M**2 + 150, -400*M, 210*M**2 + 360, -1200*M, 1000*M**2, -144*M**3,), (-1, 4*M, -4*M**2 - 10, 42*M, -49*M**2 - 30, 10*M**3 + 140*M, -198*M**2, 76*M**3,)),
        ((0, 0, 0, 0, 0, 720*M, -1200*M**2, 2880*M, -4800*M**2,), (-1, 4*M, -4*M**2 - 10, 42*M, -49*M**2 - 30, 10*M**3 + 140*M, -198*M**2, 76*M**3,)),
        ((0, 0, 0, 0, 1, -3*M, 0, -4*M, 12*M**2,), (1, -2*M, 10, -22*M, 5*M**2 + 30, -80*M, 38*M**2,)),
        ((1, -2*M, 20, -42*M, 5*M**2 + 130, -300*M, 88*M**2 + 180, -200*M, -340*M**2,), (-1, 4*M, -4*M**2 - 10, 42*M, -49*M**2 - 30, 10*M**3 + 140*M, -198*M**2, 76*M**3,)),
    )

# END GENERATED RATIONAL COEFFICIENTS


@dataclass(frozen=True)
class Settings:
    digits: int
    epsilon: str
    horizon_order: int
    asymptotic_order: int
    integration_order: int
    max_step: str
    horizon_step_fraction: str
    match_radius: str


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def atomic_csv(path, rows):
    temp = path.with_suffix(".csv.tmp")
    with temp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def magnitude(matrix):
    return max(map(abs, matrix), default=mp.mpf(0))


def serialize(matrix):
    return [[str(entry) for entry in row] for row in matrix.tolist()]


def evaluate_matrix_series(coefficients, value):
    out = coefficients[0] * 0
    for matrix in reversed(coefficients):
        out = out * value + matrix
    return out


def taylor_solution(coefficients, initial, order, h):
    solution = [initial]
    for n in range(order):
        rhs = mp.zeros(initial.rows, initial.cols)
        for k in range(n + 1):
            rhs += coefficients[k] * solution[n - k]
        solution.append(rhs / (n + 1))
    return evaluate_matrix_series(solution, h)


class Background:
    """Re-expand the scan background ODE from the preceding saved sample."""

    def __init__(self, records, metadata, archived, endpoints, max_horizon_order):
        self.records = records
        self.metadata = metadata
        self.archived = archived
        self.normalization = Decimal(metadata["A_infinity_estimate"])
        self.nodes = [Decimal(row["r"]) for row in records]
        if not self.nodes or any(x >= y for x, y in zip(self.nodes, self.nodes[1:])):
            raise ValueError("Background radii must be strictly increasing.")
        if self.nodes[0] <= 1 or self.nodes[-1] < Decimal(metadata["outer_radius"]):
            raise ValueError("Background CSV does not cover its declared outer endpoint.")
        archived.metadata = metadata
        archived.bg.RH = Decimal(1)
        # The original horizon series uses raw A. A constant normalization
        # drops out of u=A'/A, but the nonlinear background continuation uses A.
        a, b = endpoints.horizon_polys(max_horizon_order + 12)
        self.a = tuple(Decimal(str(value)) for value in a)
        self.b = tuple(Decimal(str(value)) for value in b)

    @lru_cache(maxsize=64)
    def background_series(self, index, order):
        row = self.records[index]
        return self.archived.bg.step_series(
            self.nodes[index], [Decimal(row[name]) for name in BG_FIELDS], order=order
        )

    def row(self, radius):
        if radius < self.nodes[0]:
            x = radius - 1
            a, b = self.a, self.b
            def poly(values, order=0):
                result = Decimal(0)
                for k in range(len(values) - 1, order - 1, -1):
                    factor = 1 if order == 0 else k if order == 1 else k * (k - 1)
                    result = result * x + factor * values[k]
                return result
            av, bv = poly(a), poly(b)
            ap, bp, bpp = poly(a, 1), poly(b, 1), poly(b, 2)
            rt = (bv - 1 + radius * bp) / radius**2
            rr = (bv - 1 + radius * bv * ap / av) / radius**2
            zt = bpp / radius - 2 * (bv - 1) / radius**3
            return [av / self.normalization, bv, rt, zt, rr]
        index = bisect_right(self.nodes, radius) - 1
        delta = radius - self.nodes[index]
        if not delta:
            return [Decimal(self.records[index][name]) for name in BG_FIELDS]
        result = []
        for pol in self.background_series(index, 30):
            value = Decimal(0)
            for coefficient in reversed(pol.c):
                value = value * delta + coefficient
            result.append(value)
        return result

    @lru_cache(maxsize=300)
    def operator_series(self, radius, order, digits):
        bg = self.archived.bg
        a, b = bg.step_series(radius, self.row(radius), order=order+3)[:2]
        r = bg.P([radius, 1])
        unit = Decimal(1)
        values = _operator_values(r, b, a.diff()/a, b.diff(), b.diff().diff(), unit, unit)
        jets = [value if isinstance(value, bg.P) else bg.P(value) for value in values[:36]]
        return tuple(
            mp.matrix([[mp.mpf(str(jets[6*i+j].c[k])) for j in range(6)] for i in range(6)])
            for k in range(order)
        )



def integrate(background, start, end, initial, settings, progress, name):
    radius = Decimal(start)
    end = Decimal(end)
    direction = 1 if end > radius else -1
    maxstep = Decimal(settings.max_step)
    fraction = Decimal(settings.horizon_step_fraction)
    state = initial
    origin = radius
    steps = 0
    while radius != end:
        remaining = abs(end - radius)
        step = min(maxstep, fraction * (radius - 1), remaining)
        if step <= 0:
            raise ValueError("Integration requires r > r_h.")
        signed = direction * step
        series = background.operator_series(radius, settings.integration_order, settings.digits)
        state = taylor_solution(series, state, settings.integration_order, mp.mpf(str(signed)))
        radius = end if step == remaining else radius + signed
        steps += 1
        if steps % 25 == 0 or radius == end:
            percent = 100 * float((radius - origin) / (end - origin))
            progress(name, percent, radius, steps)
    return state, steps


def horizon_basis(background, series_tools, order, epsilon):
    series_tools.N = order + 10
    series_tools.TOL = mp.power(10, -mp.mp.dps + 12)
    laurent = series_tools.Laurent
    r = laurent({0: ONE, 1: ONE})
    a = laurent({k: mp.mpf(str(value)) for k, value in enumerate(background.a)})
    b = laurent({k: mp.mpf(str(value)) for k, value in enumerate(background.b)})
    values = _operator_values(r, b, a.d() / a, b.d(), b.d().d(), ONE, ONE)
    entries = [laurent(value).c for value in values]
    matrices = [mp.matrix([[entries[6*i+j].get(k, 0) for j in range(6)] for i in range(6)])
                for k in range(-1, order)]
    residue = matrices[0]
    tol = mp.power(10, -mp.mp.dps + 23)
    poles = max((abs(value) for entry in entries[:36] for power, value in entry.items()
                 if power < -1), default=0)
    if poles > tol:
        raise RuntimeError("The octupole system did not have a regular singular horizon.")
    if max(abs(sum((residue**k)[i, i] for i in range(6)) - 3*(-1)**k) for k in range(1, 7)) > tol:
        raise RuntimeError("The horizon indicial roots differ from (0,0,0,-1,-1,-1).")
    rows = (0, 2, 5)
    free = (1, 2, 4)
    dependent = (0, 3, 5)
    sub = lambda columns: mp.matrix([[residue[i, j] for j in columns] for i in rows])
    dep = -(sub(dependent)**-1) * sub(free)
    leading = mp.zeros(6, 3)
    for col, index in enumerate(free):
        leading[index, col] = 1
    for i, index in enumerate(dependent):
        leading[index, :] = dep[i, :]
    if magnitude(residue * leading) > tol:
        raise RuntimeError("The horizon residue does not annihilate all three regular columns.")
    coefficients = [leading]
    for k in range(1, order + 1):
        forcing = sum((matrices[j] * coefficients[k-j] for j in range(1, k+1)), mp.zeros(6, 3))
        coefficients.append((k*mp.eye(6) - residue)**-1 * forcing)
    metric_error = magnitude(2*leading[0, :] - 4*leading[4, :])
    ricci_error = mp.mpf(0)
    for col in range(3):
        q0 = sum(value * coefficients[-n][i, col]
                 for i in range(6) for n, value in entries[36+i].items() if -order <= n <= 0)
        ricci_error = max(ricci_error, abs(q0 + leading[2, col]))
    if max(metric_error, ricci_error) > tol:
        raise RuntimeError("The metric or Ricci horizon basis failed the ingoing-coordinate check.")
    return evaluate_matrix_series(coefficients, mp.mpf(epsilon)), {
        "horizon_EF_metric_residual": str(metric_error),
        "horizon_EF_ricci_residual": str(ricci_error),
        "horizon_indicial_roots": [0, 0, 0, -1, -1, -1],
    }


def power_coefficients(rationals, order):
    series = []
    for numerator, denominator in rationals:
        coefficients = []
        for index in range(order + 1):
            value = mp.mpf(numerator[index]) if index < len(numerator) else mp.mpf(0)
            value -= sum(denominator[j] * coefficients[index-j]
                         for j in range(1, min(index+1, len(denominator))))
            coefficients.append(value / denominator[0])
        series.append(coefficients)
    return [mp.matrix([[series[2*i+j][k] for j in range(2)] for i in range(2)])
            for k in range(order+1)]


def massive_series(mass, order):
    rational = _asymptotic_rational_coefficients(mass, ONE)
    pc = power_coefficients(rational[:4], order+1)
    qc = power_coefficients(rational[4:], order+1)
    identity = mp.eye(2)
    sigma = -1
    power = -1 - mass
    pa = [matrix.copy() for matrix in pc]
    pa[0] += 2*sigma*identity
    pa[1] += 2*power*identity
    qb = [q + sigma*p for q, p in zip(qc, pc)]
    qb[0] += identity
    qb[1] += 2*sigma*power*identity
    qb[2] += (power**2-power)*identity
    for k in range(1, len(qb)):
        qb[k] += power * pc[k-1]
    if max(magnitude(qb[0]), magnitude(qb[1]), magnitude(pa[0]+2*identity)) > mp.eps*64:
        raise RuntimeError("The massive infinity recurrence failed at leading order.")
    coefficients = [identity]
    for n in range(1, order+1):
        forcing = mp.zeros(2)
        degree = n+1
        for j, column in enumerate(coefficients):
            if degree == j+2:
                forcing += j*(j+1)*column
            if degree-j-1 >= 0:
                forcing -= j*pa[degree-j-1]*column
            if degree-j >= 0:
                forcing += qb[degree-j]*column
        coefficients.append(forcing/(2*sigma*n))
    return coefficients, power


def schwarzschild_response(radius, mass):
    # Q_3(z)=(2/35) z^-4 2F1(2,5/2;9/2;z^-2). This form avoids
    # a cancellation among logarithm and polynomial terms at large z.
    def legendre_q(z):
        return (2*ONE/35) * z**-4 * mp.hyp2f1(2, 5*ONE/2, 9*ONE/2, z**-2)
    def response(r):
        z = r/mass - 1
        return 7*(z*z-1)*mp.diff(legendre_q, z, 2)/(8*mass**4)
    return response(radius), mp.diff(response, radius)


def outer_basis(radius, mass, coefficients, power):
    r = mp.mpf(radius)
    maps = _schwarzschild_map(r, mass, ONE)
    inverse_T = mp.matrix([maps[i:i+4] for i in range(0, 16, 4)])
    metric_map = mp.matrix([maps[i:i+4] for i in (16, 20)])
    l00, l01 = maps[24:]
    w = evaluate_matrix_series(coefficients, 1/r)
    derivative_coefficients = [-(n+1)*value for n, value in enumerate(coefficients[1:])]
    wp = (-1 + power/r)*w + evaluate_matrix_series(derivative_coefficients, 1/r)/r**2
    q = inverse_T * mp.matrix([list(w[0, :]), list(wp[0, :]), list(w[1, :]), list(wp[1, :])])
    h = metric_map * q
    source = [r*(r-2*mass)*(r-mass), r**3-2*mass*r*r+4*mass**3/5, 0, 0, 0, 0]
    response, response_d = schwarzschild_response(r, mass)
    response_state = [response, (response_d-l00*response)/l01, 0, 0, 0, 0]
    outer = mp.matrix([source, response_state, list(h[:, 0])+list(q[:, 0]),
                       list(h[:, 1])+list(q[:, 1])]).T
    last_term = magnitude(coefficients[-1]) / r**(len(coefficients)-1)
    return outer, last_term


def compute_case(background, series_tools, radius, settings, progress, cache):
    mp.mp.dps = settings.digits
    getcontext().prec = max(int(background.metadata["working_digits"]), settings.digits)+10
    key = (settings.digits, settings.horizon_order, settings.epsilon)
    if key not in cache["horizon"]:
        cache["horizon"][key] = horizon_basis(background, series_tools, settings.horizon_order,
                                               settings.epsilon)
    h0, hor_checks = cache["horizon"][key]
    hkey = (key, settings.match_radius, settings.integration_order, settings.max_step, settings.horizon_step_fraction)
    if hkey not in cache["inside"]:
        start = str(Decimal(1) + Decimal(settings.epsilon))
        cache["inside"][hkey] = integrate(background, start, settings.match_radius, h0,
                                           settings, progress, "horizon → match")
    inside, inner_steps = cache["inside"][hkey]
    mass = mp.mpf(background.metadata["finite_radius_mass"])
    akey = (settings.digits, settings.asymptotic_order)
    if akey not in cache["asymptotic"]:
        cache["asymptotic"][akey] = massive_series(mass, settings.asymptotic_order)
    series, power = cache["asymptotic"][akey]
    start, last_term = outer_basis(radius, mass, series, power)
    outside, outer_steps = integrate(background, radius, settings.match_radius, start,
                                     settings, progress, "outer endpoint → match")
    matrix = mp.matrix([
        list(inside[i, :]) + [-outside[i, j] for j in range(1, 4)] for i in range(6)
    ])
    column_norms = [mp.norm(matrix[:, j], 2) for j in range(6)]
    if min(column_norms) == 0:
        raise RuntimeError("A homogeneous basis column vanished.")
    normalized = mp.matrix([[matrix[i, j]/column_norms[j] for j in range(6)] for i in range(6)])
    singular = list(mp.svd(normalized, compute_uv=False))
    if singular[-1] <= mp.eps * 128:
        raise RuntimeError("The homogeneous matching matrix is numerically rank deficient.")
    scaled = mp.lu_solve(normalized, outside[:, 0])
    coeff = mp.matrix([scaled[j]/column_norms[j] for j in range(6)])
    left = inside * coeff[:3, :]
    outer_coeff = mp.matrix([1, *list(coeff[3:, :])])
    right = outside * outer_coeff
    residual = magnitude(left-right)/(1+magnitude(left))
    if residual > mp.power(10, -settings.digits//2):
        raise RuntimeError(f"Matching residual is too large: {mp.nstr(residual)}")
    response = coeff[3]
    return {
        "outer_radius_over_rh": radius, "settings": asdict(settings),
        "b_over_a_rh7": str(response), "lambda_E3_over_rh7": str(response/15),
        "k3_horizon": str(response/2), "Lambda_E3": str(response/(15*mass**7)),
        "matching_residual": str(residual), "sigma_min_over_sigma_max": str(singular[-1]/singular[0]),
        "column_normalized_singular_values": [str(value) for value in singular],
        "massive_asymptotic_last_term_size": str(last_term),
        "inner_steps": inner_steps, "outer_steps": outer_steps,
        "horizon_coefficients": list(map(str, coeff[:3, :])),
        "outer_coefficients_unit_source": list(map(str, outer_coeff)),
        "matched_state": serialize(left), **hor_checks,
    }


def self_test():
    mp.mp.dps = 65
    r, mass = mp.mpf(5), ONE
    f, fp, fpp = 1-2*mass/r, 2*mass/r**2, -4*mass/r**3
    values = _operator_values(r, f, fp/f, fp, fpp, ONE, ONE)
    operator = mp.matrix([values[i:i+6] for i in range(0, 36, 6)])
    schwarzschild = mp.matrix([60, mp.mpf("75.8"), 0, 0, 0, 0])
    expected = mp.matrix([47, 55, 0, 0, 0, 0])
    if magnitude(operator*schwarzschild - expected) > mp.mpf("1e-58"):
        raise RuntimeError("Analytic Schwarzschild massless octupole control failed.")
    coeff, power = massive_series(mass, 32)
    basis, last = outer_basis("36", mass, coeff, power)
    r = mp.mpf(36)
    f, fp, fpp = 1-2*mass/r, 2*mass/r**2, -4*mass/r**3
    values = _operator_values(r, f, fp/f, fp, fpp, ONE, ONE)
    op = mp.matrix([values[i:i+6] for i in range(0, 36, 6)])
    for col in range(4):
        # The massive basis omits its overall exp(-r)*r**(-1-M) at the
        # evaluation radius. Restore its logarithmic derivative in this check.
        derivative = mp.matrix([
            mp.diff(lambda rr: outer_basis(rr, mass, coeff, power)[0][i, col], r)
            for i in range(6)
        ])
        if col >= 2:
            derivative += (-1+power/r)*basis[:, col]
        residual = magnitude(derivative-op*basis[:, col])/(1+magnitude(derivative))
        tolerance = max(mp.mpf("1e-58"), 100*last) if col >= 2 else mp.mpf("1e-58")
        if residual > tolerance:
            raise RuntimeError(f"Schwarzschild endpoint column {col} failed: {residual}")
    scalar = [mp.mpf(s) for s in ("5", ".7", ".1125", ".065", "-.20715125194099356", "1")]
    values = _operator_values(*scalar, ONE)
    checked = {12: "-.07463747315817848", 21: "-.17750087153447525",
               34: "1.989285714285714"}
    if any(abs(values[i]-mp.mpf(v)) > mp.mpf("3e-12") for i, v in checked.items()):
        raise RuntimeError("The independent finite-jet octupole matrix check failed.")
    print("PASS: Schwarzschild growing, response and decaying columns; independent octupole matrix sample.")


def args_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scan-root", type=Path, default=ROOT,
                        help="Path to the alpha-scan folder, normally the script directory.")
    parser.add_argument("--background-dir", type=Path,
                        help="Reuse an archived p=1 directory containing background.csv and background_metadata.json.")
    parser.add_argument("--background-outer", default="56")
    parser.add_argument("--radii", nargs="+", default=["40", "44", "48", "52"],
                        help="Outer tidal radii in r_h units on the common background.")
    parser.add_argument("--match-radius", default="6")
    parser.add_argument("--digits", type=int, default=90)
    parser.add_argument("--epsilon", default="0.0004")
    parser.add_argument("--horizon-order", type=int, default=16)
    parser.add_argument("--asymptotic-order", type=int, default=28)
    parser.add_argument("--integration-order", type=int, default=22)
    parser.add_argument("--max-step", default="0.20")
    parser.add_argument("--horizon-step-fraction", default="0.10")
    parser.add_argument("--absolute-tolerance", default="1e-7")
    parser.add_argument("--relative-tolerance", default="1e-5")
    parser.add_argument("--endpoint-only", action="store_true",
                        help="Run the cutoff sweep only and mark the uncertainty assessment incomplete.")
    parser.add_argument("--self-test", action="store_true", help="Run algebraic controls without background shooting.")
    return parser


def background_input(args, root, run_dir, numerics, op, progress):
    if args.background_dir:
        path = args.background_dir.resolve()
    else:
        path = run_dir
    csv_path = path/"background.csv"
    meta_path = path/"background_metadata.json"
    if csv_path.exists() and meta_path.exists():
        metadata = load_json(meta_path)
        with csv_path.open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
    elif args.background_dir:
        raise FileNotFoundError(f"Missing background.csv or background_metadata.json in {path}")
    else:
        checkpoint = path/"background_checkpoint.json"
        baseline = root/"validation/baseline/background_checkpoint.json"
        if not checkpoint.exists() and baseline.exists():
            seed = load_json(baseline)
            if Decimal(seed["p"]) == 1 and Decimal(seed["outer"]) <= Decimal(args.background_outer):
                numerics.atomic_json(checkpoint, seed)
        config = {"digits": args.digits+10, "epsilon_background": "0.001", "continuation_step": "0.01"}
        progress.set("p=1 nonlinear background", .02)
        rows, metadata = numerics.solve_background(op, "1", args.background_outer, config, path, progress)
    if Decimal(metadata["horizon_radius"]) != 1 or Decimal(str(metadata["mu"])) != 1:
        raise ValueError("The background must use p=m2*r_h=1 in units m2=1.")
    if (Decimal(metadata["delta"]) <= Decimal("1e-8")
            or Decimal(metadata["finite_radius_mass"]) <= 0):
        raise ValueError("A positive-mass p=1 non-Schwarzschild background is required.")
    if abs(Decimal(metadata["boundary_residual"])) > Decimal("1e-30"):
        raise ValueError("The archived background has an unresolved endpoint shooting residual.")
    if abs(Decimal(metadata["maximum_background_residual"])) > Decimal("1e-24"):
        raise ValueError("The archived background failed the field-equation residual check.")
    if Decimal(metadata["outer_radius"]) < Decimal(args.radii[-1]):
        raise ValueError("The background must extend to at least the largest tidal endpoint.")
    if int(metadata["working_digits"]) < 60:
        raise ValueError("Supply a background computed with at least 60 working digits.")
    return rows, metadata, path, digest(csv_path), digest(meta_path)


def validation_cases(args, settings):
    cases = [(f"cutoff_{i+1}", radius, settings) for i, radius in enumerate(args.radii)]
    if not args.endpoint_only:
        final = args.radii[-1]
        alternate_match = Decimal(settings.match_radius) * Decimal("1.18")
        if alternate_match >= Decimal(args.radii[0]):
            alternate_match = (Decimal(settings.match_radius) + Decimal(args.radii[0]))/2
        cases += [
            ("check_matching_radius", final, replace(settings, match_radius=str(alternate_match))),
            ("check_horizon_series", final, replace(settings,
                    horizon_order=settings.horizon_order+4, epsilon=str(Decimal(settings.epsilon)/2))),
            ("check_asymptotic_series", final, replace(settings, asymptotic_order=settings.asymptotic_order+4)),
            ("check_propagation", final, replace(settings, integration_order=settings.integration_order+4,
                    max_step=str(Decimal(settings.max_step)*Decimal(".75")),
                    horizon_step_fraction=str(Decimal(settings.horizon_step_fraction)*Decimal(".75")))),
            ("check_arithmetic", final, replace(settings, digits=settings.digits+10)),
        ]
    return cases


def summarize(results, args, metadata, run_dir, numerics):
    endpoints = [row for row in results if row["case"].startswith("cutoff_")]
    reference = endpoints[-1]
    current = Decimal(reference["k3_horizon"])
    final_cutoff_change = abs(Decimal(endpoints[-2]["k3_horizon"]) - current)
    sensitivities = {"final_outer_radius_step": str(final_cutoff_change)}
    output_rows = []
    previous_cutoff = None
    for row in results:
        delta = abs(Decimal(row["k3_horizon"])-current)
        cutoff_change = ""
        if row["case"].startswith("cutoff_"):
            k3 = Decimal(row["k3_horizon"])
            if previous_cutoff is not None:
                cutoff_change = str(abs(k3-previous_cutoff))
            previous_cutoff = k3
        else:
            sensitivities[row["case"]] = str(delta)
        output_rows.append({
            "case": row["case"], "outer_radius_over_rh": row["outer_radius_over_rh"],
            "background_outer_radius_over_rh": metadata["outer_radius"],
            **row["settings"],
            **{key: row[key] for key in (
                "b_over_a_rh7", "lambda_E3_over_rh7", "k3_horizon", "Lambda_E3",
                "matching_residual", "sigma_min_over_sigma_max", "massive_asymptotic_last_term_size",
                "horizon_EF_metric_residual", "horizon_EF_ricci_residual", "inner_steps", "outer_steps")},
            "abs_change_k3_from_previous_cutoff": cutoff_change,
            "abs_change_k3_vs_largest_cutoff": str(delta),
        })
    sensitivity_max = max(Decimal(value) for value in sensitivities.values())
    tolerance = max(Decimal(args.absolute_tolerance), Decimal(args.relative_tolerance)*abs(current))
    if args.endpoint_only:
        status = "endpoint_sweep_only"
    elif sensitivity_max > tolerance:
        status = "sensitivity_exceeds_requested_tolerance"
    else:
        status = "tested_sensitivities_within_tolerance"
    summary = {
        "status": status, "ell": 3, "parity": "static electric", "p": "1", "alpha_hat": "0.5",
        "references": "Schwarzschild massless source/response and two decaying massive columns",
        "background": metadata, "reference_case": reference,
        "absolute_k3_sensitivities": sensitivities,
        "empirical_maximum_k3_sensitivity": str(sensitivity_max),
        "k3_comparison_tolerance": str(tolerance),
        "sensitivity_scope": (
            "Maximum observed shift on this common background. It is an empirical diagnostic, "
            "not a rigorous error bound or a background-radius uncertainty estimate."
        ),
        "normalization": {"k3_horizon": "(b/a)/(2*r_h^7)",
                          "lambda_E3_over_rh7": "(b/a)/(15*r_h^7)"},
    }
    atomic_csv(run_dir/"convergence.csv", output_rows)
    numerics.atomic_json(run_dir/"summary.json", summary)
    return summary


def main():
    parser = args_parser()
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return 0
    try:
        radii = tuple(Decimal(value) for value in args.radii)
        match = Decimal(args.match_radius)
        scalars = [*radii, match, Decimal(args.background_outer), Decimal(args.epsilon),
                   Decimal(args.max_step), Decimal(args.horizon_step_fraction),
                   Decimal(args.absolute_tolerance), Decimal(args.relative_tolerance)]
        if not all(x.is_finite() and x > 0 for x in scalars):
            raise ValueError
        if len(radii) < 2 or tuple(sorted(set(radii))) != radii or not 1 < match < radii[0]:
            raise ValueError
        if not args.background_dir and radii[-1] > Decimal(args.background_outer):
            raise ValueError
        if Decimal(1)+Decimal(args.epsilon) >= match or Decimal(args.horizon_step_fraction) >= 1:
            raise ValueError
        if args.digits < 60 or min(args.horizon_order,args.asymptotic_order,args.integration_order) < 8:
            raise ValueError
    except (ArithmeticError, ValueError):
        parser.error("Use increasing tidal radii above the match radius, positive finite settings, "
                     "at least 60 digits, and series orders of at least 8.")
    root = args.scan_root.resolve()
    if not (root/"numerics.py").is_file() or not (root/"vendor/step6_9/endpoints.py").is_file():
        parser.error("Put the script beside numerics.py in QuadraticTLN_alpha_scan, or supply --scan-root.")
    settings = Settings(args.digits, args.epsilon, args.horizon_order, args.asymptotic_order,
                        args.integration_order, args.max_step, args.horizon_step_fraction, args.match_radius)
    external = None
    if args.background_dir:
        try:
            external = {name: digest(args.background_dir/name)
                        for name in ("background.csv", "background_metadata.json")}
        except OSError as exc:
            parser.error(str(exc))
    identity = {
        "script_sha256": digest(Path(__file__)), "settings": asdict(settings), "radii": args.radii,
        "background_outer_requested": args.background_outer, "external_background_digests": external,
        "endpoint_only": args.endpoint_only, "absolute_tolerance": args.absolute_tolerance,
        "relative_tolerance": args.relative_tolerance,
        "background_code_sha256": digest(root/"vendor/prior_calculations/hairy_background_calculation/hairy_background/hairy_background.py"),
        "numerics_sha256": digest(root/"numerics.py"),
    }
    tag = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:12]
    run_dir = root/"benchmark_runs"/"p1_electric_octupole"/tag
    run_dir.mkdir(parents=True, exist_ok=True)
    lock = run_dir/".running"
    try:
        with lock.open("x", encoding="utf-8") as stream:
            stream.write(f"pid={os.getpid()}\n")
    except FileExistsError:
        parser.error(f"Run is locked at {lock}. An identical run may already be active.")
    try:
        return run(args, root, run_dir, settings, identity)
    finally:
        lock.unlink(missing_ok=True)


def run(args, root, run_dir, settings, identity):
    print(f"Saving p=1 electric octupole run to {run_dir}", flush=True)
    sys.path[:0] = [str(root), str(root/"vendor/step6_9")]
    os.environ["TLN_WORKDIR"] = str(run_dir)
    import numerics
    import endpoints
    import series_tools

    progress = numerics.Progress(run_dir/"progress.json")
    progress.set("loading reference background", 0)
    metadata_digits = args.digits+10
    mp.mp.dps = metadata_digits
    getcontext().prec = metadata_digits+10
    rows, metadata, path, csv_sha, meta_sha = background_input(args, root, run_dir, numerics,
                                                                 endpoints.op, progress)
    # Importing the archived modules may reset mp.mp.dps.
    mp.mp.dps = max(metadata_digits, int(metadata["working_digits"]))
    getcontext().prec = mp.mp.dps+10
    cases = validation_cases(args, settings)
    background = Background(rows, metadata, endpoints.q, endpoints,
                            max(config.horizon_order for _,_,config in cases))
    manifest = dict(identity, background_directory=str(path), background_csv_sha256=csv_sha,
                    background_metadata_sha256=meta_sha)
    numerics.atomic_json(run_dir/"run_manifest.json", manifest)
    cache = {"horizon": {}, "inside": {}, "asymptotic": {}}
    results = []
    for index, (label, radius, config) in enumerate(cases):
        path = run_dir/f"{label}.json"
        started = time.monotonic()
        print(f"[{index+1}/{len(cases)}] {label}: R={radius}, r_match={config.match_radius}", flush=True)
        def report(phase, percent, current, steps):
            offset = .5*percent/100 if phase.startswith("horizon") else .5+.5*percent/100
            progress.set(phase, (index+offset)/len(cases), case=label, radius=str(current), steps=steps)
            print(f"  {phase} {percent:5.1f}%  r={float(current):.6g}  steps={steps}", flush=True)
        previous = load_json(path) if path.exists() else None
        if (previous and previous["background_csv_sha256"] == csv_sha
                and previous["background_metadata_sha256"] == meta_sha):
            row = previous
            print("  Reusing validated case checkpoint.", flush=True)
        else:
            row = compute_case(background, series_tools, radius, config, report, cache)
            row.update(case=label, background_csv_sha256=csv_sha, background_metadata_sha256=meta_sha,
                       elapsed_seconds=time.monotonic()-started)
            numerics.atomic_json(path, row)
        results.append(row)
        print(f"  k3={mp.nstr(mp.mpf(row['k3_horizon']), 14)}  "
              f"matching residual={mp.nstr(mp.mpf(row['matching_residual']), 4)}", flush=True)
    summary = summarize(results, args, metadata, run_dir, numerics)
    progress.set("complete", 1, status=summary["status"])
    print(f"{summary['status']}\n{run_dir/'summary.json'}", flush=True)
    return 2 if summary["status"] == "sensitivity_exceeds_requested_tolerance" else 0


if __name__ == "__main__":
    raise SystemExit(main())
