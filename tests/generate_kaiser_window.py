#!/usr/bin/env python3
"""Regenerate the read-only HQ Kaiser window table in sonic.c (Apache-2.0).

Use the convergent I0 series; the last guard value is the analytic
extension of that series beyond |x|=1 solely for cubic interpolation.
No coefficients from a third-party library. Python standard library only.
"""
import math

GRID = 1024
BETA = 14.0

def series(v):
    terms = [1.0]
    for k in range(1, 40):
        terms.append(terms[-1] * v / (k*k))
    return math.fsum(terms)

def table():
    norm = series(BETA*BETA/4)
    for k in range(GRID+2):
        x = k/GRID
        yield series((BETA*BETA/4)*(1-x*x))/norm

if __name__ == "__main__":
    a = list(table())
    for i in range(0,len(a),4):
        print("    "+", ".join(format(v,".17g") for v in a[i:i+4])+",")
