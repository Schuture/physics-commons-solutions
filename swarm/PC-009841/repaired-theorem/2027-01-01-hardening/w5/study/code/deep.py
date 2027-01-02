"""Repeat the physical polynomial-history diagnostic at larger dimensions
with smaller fixed bit fractions, to separate finite-degree effects."""
from regression import sample

def design():
    for m,n in ((100,1800),(200,1600),(400,1400),(800,1000),(1600,640),(3200,320)):
        yield n,(.1,1.,m,.02,.3)
    for m,n in ((200,1800),(400,1600),(800,1400),(1600,1000),(3200,640),(6400,320)):
        yield n,(.05,4.,m,.01,.35)
