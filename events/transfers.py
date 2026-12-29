"""Compatibility of two transfers. Lengths use scale S."""
from math import isqrt

S = 10**6
R = 318000*S
D = 182000*S
B = 534884*S
P = 380000
ROOT = 563915

def cell(low=(0,0,0), high=(564000,327000,327000)):
    a,b,c = low
    b = max(b,c)
    a = max(a,b)
    A,B1,C = high
    B1 = min(B1,A)
    C = min(C,B1)
    if a>A or b>B1 or c>C:
        return None

    v = a*a+b*b+c*c
    if v>R:
        return None
    d = A-b
    if d>=2*C:
        m = ((d+C)**2+2)//3
    else:
        m = (d*d+1)//2+C*C
    m = min(m,106919*S)
    q = (a+b)**2//2
    q += max(a-B1-2*C,0)**2//6
    q = max(q,v-m)
    if q>213837*S:
        return None

    Q=min(213837*S, ((A+B1)**2+1)//2+(max(A-B1-2*c,0)**2+5)//6)
    h = max(45000,isqrt(max(0,(isqrt(S*S-Q)-ROOT)**2-m)))
    j = isqrt(m)+1
    if j<=149244:
        h = max(h,364000-(521537*j+S-1)//S)
    if h*h>R-v or b*S+P*h>B:
        return None
    H = isqrt(R-v)+1

    if b>C+50000:return None
    widths = (3*(A-a),2*(B1-b),2*(C-c))
    return ((a,b,c),(A,B1,C),h,H,widths)

def check(x,y):
    if x is None or y is None:
        return 0
    if settled(x,y):
        return 1
    if max(x[-1])<max(y[-1]):
        x,y = y,x
    low,high = x[:2]
    i = max(range(3),key=x[-1].__getitem__)
    mid = (low[i]+high[i])//2
    if mid<=low[i]:
        raise ValueError((x,y))
    left = high[:i]+(mid,)+high[i+1:]
    right = low[:i]+(mid,)+low[i+1:]
    return 1+check(cell(low,left),y)+check(cell(right,high),y)

def settled(x,y):
    (a,b,c),(A,B1,C),h,H,_=x
    (i,j,k),(I,J,K),g,G,_=y
    f=C>270000 and h<160000
    r=K>270000 and g<160000
    U=min(A,(B-P*h+S-1)//S)
    V=min(I,(B-P*g+S-1)//S)
    if U<a: U=B1;f=False
    if V<i: V=J;r=False
    rhs=D+h*g+c*k-S
    return ((U if j>300000 else A)*J+B1*(V if b>300000 else I)<rhs
        and (not (f or r) or U*V+B1*J<rhs)
        and (not(f and r) or U*J+B1*V<rhs))
print(check(cell(),cell()))
