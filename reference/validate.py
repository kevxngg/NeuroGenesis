"""Independent numerical reference; does not execute or validate Rust compilation."""
import math

A0 = 5.29177210544e-11

def radial_density(r):
    x = r / A0
    return 4*x*x*math.exp(-2*x)/A0

assert [(z-e) for z,e in [(1,1),(1,0),(11,10),(19,18),(20,18),(17,18)]] == [0,1,1,1,2,-1]
dr = A0/1000
integral = math.fsum(radial_density((i+0.5)*dr)*dr for i in range(20000))
assert abs(integral-1)<1e-7
assert radial_density(A0)>max(radial_density(.9*A0),radial_density(1.1*A0))
print(f"Reference checks passed. Radial integral: {integral:.12f}")
