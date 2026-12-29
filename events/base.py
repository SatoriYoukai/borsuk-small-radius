"""Original transfer estimates at squared radius 0.318. Integer scale S."""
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
    (a,b,c),(A,B1,C),h,H,_ = x
    (i,j,k),(I,J,K),g,G,_ = y
    if j>300000: A=min(A,(B-P*h+S-1)//S)
    if b>300000:I=min(I,(B-P*g+S-1)//S)
    return A*J+B1*I-c*k < D+h*g-S

def fifth(sig,lo=(0,0,0),hi=(564000,327000,327000)):
    a,b,c=lo; A,E,C=hi
    b=max(b,c);a=max(a,b);E=min(E,A);C=min(C,E)
    if a>A or b>E or c>C:return 0
    v=a*a+b*b+c*c
    if v>R:return 0
    d=A-b
    if sig==1:
        m=((d+C)**2+2)//3 if d>=2*C else (d*d+1)//2+C*C
    else:m=(max(d-c,0)**2+2)//3
    m=min(m,106919*S)
    if max(v-m,(a+b)**2//2)>213837*S:return 0
    t=max(45000,isqrt(max(0,D*D//R-m)))
    if sig==-1:
        y=A-b-c
        if y<0:t=max(t,min(432000,364000+(-301000*y)//S))
        elif y<=250000:t=max(t,364000-(301110*y+S-1)//S)
    if v+t*t>R or t>500000:return 0

    a0=min(A,(B-P*t+S-1)//S)
    k=C if sig<0 else -c
    if (322000*A+318000*E+(318000*C if sig<0 else -309000*c)-140000*t<D
    and (a0<a or 433000*a0+210000*(E+k)+20000*(E+C)-270000*t<D)
    and 433000*E+210000*(A+k)+20000*(A+E)-270000*t<D):
        return 1
    lo=(a,b,c);hi=(A,E,C)
    j=max(range(3),key=lambda i:hi[i]-lo[i])
    mid=(lo[j]+hi[j])//2
    if mid==lo[j]:raise ValueError((lo,hi,t))
    return 1+fifth(sig,lo,hi[:j]+(mid,)+hi[j+1:])+fifth(sig,lo[:j]+(mid,)+lo[j+1:],hi)
def near():
    count=0
    for g in range(0,173000,100):
        G=g+100
        c=isqrt(D*D//R-G*G-128*S) if g<45000 else isqrt((D-45000*G)**2//(R-45000**2)-128*S)
        if 3*c*c+g*g>R:
            continue
        count += 1
        a=min(336000,isqrt(R-g*g-2*c*c)+1)
        b=isqrt((R-g*g-c*c)//2)+1
        L=min(16000,a-c)
        # If a point in the target blocks the transfer, bound its height and coordinates.
        for t in (0,270000):
            assert b*(B-P*t)+S*(G*t+L*400000-D)<0
        assert b*(B-P*500000)+S*(G*500000+L*400000-D-40000*c)<0
        assert (b*b+G*G)*(R-2*180000**2)<(D-L*400000)**2
        if g<140000:
            assert b*(B-P*500000)+S*(G*500000+L*180000-D)<0
        else:
            assert a<=322000 and b<=318000
        # Interaction with a potential A transfer.
        assert R*((b+L)**2+2*G*G)<2*(D-50000*a-S)**2
        if g<120000:
            for e,lo,hi,cap in ((26000,45000,140000,450000),(26000,140000,200000,S),(10000,200000,500000,S)):
                for t in (lo,hi):
                    assert (b-L)*min(cap*S,B-P*t)+S*(L*654000+e*a+G*t+S-D)<0
        else:
            assert 3*c+g>1060000
    return count

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("AA",check(cell(),cell()))
    print("N",near())
    print("fifth",fifth(1),fifth(-1))
    print("PASS")
