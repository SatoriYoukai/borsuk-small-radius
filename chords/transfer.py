"""Compatibility of two transfers, using the relaxed squared radius .320."""
import sys
if len(sys.argv) != 1: raise SystemExit("No arguments expected.")
if not __debug__:raise RuntimeError("Run without -O")
from math import isqrt
S=10**6
R=320000*S
D=180000*S
B=534884*S
P=380000
ROOT=565686
def near(side):
    count=0
    T=28000 if side<0 else 10000
    for g in range(0,180000,100):
        G=g+100
        m=D*D//R-G*G if G<=28000 else (D-T*G)**2//(R-T*T)
        for w in range(0,32000,250):
            W=w+250
            c=isqrt(m-(W*W+1)//2)
            J=R-g*g-c*c
            if J<c*c+(c+w)**2: continue
            count+=1
            a=isqrt(J-c*c)+1
            b=isqrt(min(J//2,J-(c+w)**2))+1
            assert c>=309000 and a<=346000 and W<=30000 and b<=331100,(side,g,w,c,a,b)
            if G<=60000:
                assert c>=314800,(side,g,w,c)
            else:
                assert 3*c+g>1004000
            assert 3*R*((b+W)**2+3*G**2)<(3*(D-2*S)-60000*(3*a+b+W))**2
            if side>0:
                q=280000
                assert R*(2*max(b-q,0)**2+2*max(G-q*P//S,0)**2+W*W)<2*(D-q*B//S)**2,(side,g,w,b)
                continue
            assert (b*b+G*G)*(R-2*187000**2)<(D-400000*W)**2,(g,w,b)
            for h,j in [(0,0),(230000,0),(250000,6000),(426000,44000)]:
                assert b*(B-P*h)+S*(G*h+W*187000-D-c*j)<0,(g,w,a,b,c,h)
    return count
for side in [1,-1]:print('near',side,near(side))

def cell(low=(0,0,0), high=(566000,331000,331000)):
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
    m = min(m,109375*S)
    q = (a+b)**2//2
    q += max(a-B1-2*C,0)**2//6
    q = max(q,v-m)
    if q>218750*S:
        return None

    Q=min(218750*S, ((A+B1)**2+1)//2+(max(A-B1-2*c,0)**2+5)//6)
    h = max(28000,isqrt(max(0,(isqrt(S*S-Q)-ROOT)**2-m)))
    j = isqrt(m)+1
    if j<=148000:
        h = max(h,360000-(529151*j+S-1)//S)
    if h*h>R-v or b*S+P*h>B:
        return None
    H = isqrt(R-v)+1

    if b>C+60000:return None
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
def alternate(x):
    if x is None:return 0
    (a,b,c),(A,E,C),h,H,widths=x
    U=min(A,(B-P*h+S-1)//S)
    t=min(H,(B-S*a+P-1)//P)
    if U<a or (331100*(U+E)-309000*c<D-S and max(331100*(U+E)+27000*t,314600*(U+E)+60000*t)-314800*c<D-S):return 1
    low,high=x[:2]
    i=max(range(3),key=widths.__getitem__)
    mid=(low[i]+high[i])//2
    if mid<=low[i]: raise ValueError(x)
    left=high[:i]+(mid,)+high[i+1:]
    right=low[:i]+(mid,)+low[i+1:]
    return 1+alternate(cell(low,left))+alternate(cell(right,high))

print('AA',check(cell(),cell()))
print('alternate',alternate(cell()))



def fifth(sig,u,t0,w,q,lo=(0,0,0),hi=(566000,331000,331000)):
    a,b,c=lo; A,E,C=hi
    b=max(b,c);a=max(a,b);E=min(E,A);C=min(C,E)
    if a>A or b>E or c>C:return 0
    v=a*a+b*b+c*c
    if v>R:return 0
    d=A-b
    if sig==1:
        m=((d+C)**2+2)//3 if d>=2*C else (d*d+1)//2+C*C
    else:m=(max(d-c,0)**2+2)//3
    m=min(m,109375*S)
    if max(v-m,(a+b)**2//2)>218750*S:return 0
    t=max(28000,isqrt(max(0,D*D//R-m)))
    if v+t*t>R or t>500000:return 0

    a0=min(A,(B-P*t+S-1)//S)
    k=C if sig<0 else -c
    if ((a0<a or u*a0+w*(E+k)+q*(E+C)-t0*t<D)
    and u*E+w*(A+k)+q*(A+E)-t0*t<D):
        return 1
    lo=(a,b,c);hi=(A,E,C)
    j=max(range(3),key=lambda i:hi[i]-lo[i])
    mid=(lo[j]+hi[j])//2
    if mid==lo[j]:raise ValueError((lo,hi,t))
    return 1+fifth(sig,u,t0,w,q,lo,hi[:j]+(mid,)+hi[j+1:])+fifth(sig,u,t0,w,q,lo[:j]+(mid,)+lo[j+1:],hi)

for case in [(448000,230000,187000,3000),(440000,250000,187000,22000)]:
    print('fifth',*[fifth(sig,*case) for sig in [1,-1]])

