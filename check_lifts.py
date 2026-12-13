"""Deterministic spot checks of the proof, using no elliptic curves or keys."""
from itertools import product
from random import Random

digits = list(product(range(2), repeat=4))
def defect(m):
    a,b,c,d = m
    return a*d-b*c+1

def check(depth):
    rng = Random(depth)
    tested = 0
    for base in digits:
        if defect(base)%2:
            continue
        a,b,c,d = base
        m = base
        for k in range(1,depth):
            q = 1 << k
            t, rem = divmod(defect(m), q)
            assert not rem
            children = []
            for h in digits:
                x,y,z,w = h
                child = tuple(v+q*bit for v,bit in zip(m,h))
                direct = defect(child) % (2*q) == 0
                assert direct == ((t+d*x-c*y-b*z+a*w)%2 == 0)
                tested += 1
                if direct:
                    children.append(child)
            assert len(children) == 8
            m = rng.choice(children)
        assert defect(m) % (1 << depth) == 0
    print(depth, tested, "OK")

if __name__ == "__main__":
    for depth in (430,600,740):
        check(depth)
