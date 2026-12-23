"""Exact upper rounding of the three angles, using Machin's formula."""
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path

def partial(d,n):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))

# Alternating series bracket arctan(1/d). The formula for pi follows from
# tan(4 arctan(1/5) - arctan(1/239))=1 and the quadrant.
pi_lo = 16*partial(5,18) - 4*partial(239,19)
pi_hi = 16*partial(5,19) - 4*partial(239,18)
for n,bound in [(41,'61.094266'),(42,'60.828854'),(43,'60.568675')]:
    s = F(json.loads(Path(__file__).with_name(str(n)+'.json').read_text())['upper'])
    x = F(bound)*pi_lo/180
    y = (F(bound)-F(1,10**6))*pi_hi/180
    def cosine(v,m):
        return sum((-1)**j*v**(2*j)/factorial(2*j) for j in range(m+1))
    if not (0<y<x<2 and cosine(x,10)<s<cosine(y,11)):
        raise ValueError(n)
    print(n,'arccos',s,'in degrees is strictly between',float(F(bound)-F(1,10**6)),'and',bound)
