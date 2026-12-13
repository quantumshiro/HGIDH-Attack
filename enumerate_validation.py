"""Exhaustive finite-module tests, independent of the mod-2 proof."""
from itertools import product

def counts(n):
    pairs = list(product(range(n), repeat=2))
    total = orders = passed = 0
    for a,b,c,d in product(range(n), repeat=4):
        if (a*d-b*c+1) % n:
            continue
        total += 1
        # Diagonal classes represented by the two columns of I-M.
        u,v = (1-a,-c), (-b,1-d)
        if any(any((k*x)%n == (k*y)%n == 0 for k in range(1,n))
               for x,y in (u,v)):
            continue
        orders += 1
        if not any((i*u[0]+j*v[0])%n == (i*u[1]+j*v[1])%n == 0
                   for i,j in pairs[1:]):
            passed += 1
    return total, orders, passed

if __name__ == "__main__":
    print("a,N,det_minus_one,both_exact_order,independent")
    for a in range(1,6):
        result = counts(2**a)
        assert result == tuple(k*8**(a-1) for k in (6,3,2))
        print(a,2**a,*result,sep=",")
