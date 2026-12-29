"""Near-corner transfers, six near-axis bounds and the fifth colour for .319."""
import sys
if len(sys.argv) != 1: raise SystemExit("No arguments expected.")
if not __debug__:raise RuntimeError("Run without -O")
from math import isqrt
S=10**6
R=319000*S
D=181000*S
B=534884*S
P=380000

# Lower bounds c, upper bounds a, b, W on gamma, alpha, beta, xi.
def near(side):
    count=0
    T=45000 if side<0 else 10000
    for g in range(0,197000,100):
        G=g+100
        m=D*D//R-G*G if G<=45000 else (D-T*G)**2//(R-T*T)
        for w in range(0,32000,250):
            W=w+250
            c=isqrt(m-(W*W+1)//2)
            J=R-g*g-c*c
            if J<c*c+(c+w)**2: continue
            count+=1
            a=isqrt(J-c*c)+1
            b=isqrt(min(J//2,J-(c+w)**2))+1
            assert J<2*329500**2
            check(a,b,c,W,g,G,side,False)
    return count

def check(a,b,c,W,g,G,side,axis=True):
    key=(a,b,c,W,g,G,side)
    assert c>304000 and a<341000 and W<25000 and b<329500,key
    assert c>306000 or 3*c+g>1004010,key
    assert 3*R*((b+W)**2+3*G**2)<(3*(D-2*S)-60000*(3*a+b+W))**2,key
    if side>0:
        q=280000
        assert c>309000,key
        assert R*(2*max(b-q,0)**2+2*max(G-q*P//S,0)**2+W*W)<2*(D-q*B//S)**2,key
        return
    assert (b*b+G*G)*(R-2*200000**2)<(D-400000*W)**2,key
    for h,j in [(0,0),(208100,0),(208500,150),(209000,400),(210000,800),(215000,2500),(220000,4500),(250000,14000),(426000,70000)]:
        assert b*(B-P*h)+S*(G*h+(W if not axis else (W+1)//2)*200000-D-c*j+S)<0,(key,h,j)
for side in [1,-1]:print('near',side,near(side))

# The near-axis coefficient is rate/10**6. Here D denotes .181*S**2.
def axis(nu,cuts):
    rate=1000000+2*nu*nu
    count=0
    for h,H in zip(cuts,cuts[1:]):
        A=1+isqrt(R-rate*h*h//1000000)
        C=isqrt(R-(rate*H*H+999999)//1000000)
        b0=(nu*H+999)//1000
        L=C-3*b0
        assert L>0
        for g in list(range(10000,200000,50))+list(range(200000,203100,5)):
            G=g+(50 if g<200000 else 5)
            q=isqrt((R-G*G)//3)
            Q=1+isqrt((R-g*g)//3)
            F=1+isqrt(R*(rate*R-(rate-3000000)*g*g)//(3*rate))
            if G*A*1000000 <= rate*h*q:
                F=min(F,A*Q+h*G)
            if g*C*1000000 >= rate*H*Q:
                F=min(F,(C+1)*Q+H*G)
            if F<D:continue
            e=(F-D+L-1)//L
            assert e<10000 and q-e>=290000
            a=Q+2*e
            b=Q+(e+1)//2
            c=q-e
            check(a,b,c,3*e,g,G,-1)
            count+=1
    print('axis',count)
axis(1241,list(range(81000,101001,500)))
axis(1235,list(range(75000,81001,500)))
axis(1215,list(range(70000,75001,500)))
axis(1182,list(range(65000,70001,500)))
axis(1125,list(range(60000,65001,500)))
axis(1030,list(range(45000,60001,500)))

# Fifth colour. Compare Q with W for each of the seven bands.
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
    m=min(m,108151*S)
    if max(v-m,(a+b)**2//2)>216301*S:return 0
    t=max(45000,isqrt(max(0,D*D//R-m)))
    if sig==1:
        Q=min(216301*S,((A+E)**2+1)//2+(max(A-E-2*c,0)**2+5)//6)
        t=max(t,isqrt(max(0,(isqrt(S*S-Q)-564801)**2-m)))
    if sig<0 and A-b-c<=250000:
        t=max(t,362000-(303316*max(0,A-b-c)+S-1)//S)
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

for case in [(455806,208100,200000,75),(455654,208500,200000,200),(455464,209000,200000,400),(455084,210000,200000,1250),(453184,215000,200000,2250),(451284,220000,200000,7000),(439884,250000,200000,35000)]:
    print('fifth',*[fifth(sig,*case) for sig in [1,-1]])

# A against N, unique controlled primary.
ROOT=564801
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
    m = min(m,108151*S)
    q = (a+b)**2//2
    q += max(a-B1-2*C,0)**2//6
    q = max(q,v-m)
    if q>216301*S:
        return None

    Q=min(216301*S, ((A+B1)**2+1)//2+(max(A-B1-2*c,0)**2+5)//6)
    h = max(45000,isqrt(max(0,(isqrt(S*S-Q)-ROOT)**2-m)))
    j = isqrt(m)+1
    if j<=148000:
        h = max(h,362000-(525358*j+S-1)//S)
    if h*h>R-v or b*S+P*h>B:
        return None
    H = isqrt(R-v)+1

    if b>C+60000:return None
    widths = (3*(A-a),2*(B1-b),2*(C-c))
    return ((a,b,c),(A,B1,C),h,H,widths)


def alternate(x):
    if x is None:return 0
    (a,b,c),(A,E,C),h,H,widths=x
    U=min(A,(B-P*h+S-1)//S)
    t=min(H,(B-S*a+P-1)//P)
    if U<a or (329500*(U+E)-309000*c<180000*S-S and max(329500*(U+E)+39000*t,306000*(U+E)+86000*t)-306000*c<D-S):return 1
    low,high=x[:2]
    i=max(range(3),key=widths.__getitem__)
    mid=(low[i]+high[i])//2
    if mid<=low[i]: raise ValueError(x)
    left=high[:i]+(mid,)+high[i+1:]
    right=low[:i]+(mid,)+low[i+1:]
    return 1+alternate(cell(low,left))+alternate(cell(right,high))

print('alternate',alternate(cell()))
