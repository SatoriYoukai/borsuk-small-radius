"""Two height ranges for the fifth part. Lengths use scale S."""
from math import isqrt

S = 10**6
R = 318000*S
D = 182000*S
B = 534884*S
P = 380000


def fifth(sig,u,t0,w,q,lo=(0,0,0),hi=(564000,327000,327000)):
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
    and (a0<a or u*a0+w*(E+k)+q*(E+C)-t0*t<D)
    and u*E+w*(A+k)+q*(A+E)-t0*t<D):
        return 1
    lo=(a,b,c);hi=(A,E,C)
    j=max(range(3),key=lambda i:hi[i]-lo[i])
    mid=(lo[j]+hi[j])//2
    if mid==lo[j]:raise ValueError((lo,hi,t))
    return 1+fifth(sig,u,t0,w,q,lo,hi[:j]+(mid,)+hi[j+1:])+fifth(sig,u,t0,w,q,lo[:j]+(mid,)+lo[j+1:],hi)

def near(rate, cuts):
    visited=[0,0,0]
    k=(R-3*D*D//R+1)//2
    assert 100*k<21*115000**2
    for h,H in zip(cuts,cuts[1:]):
        L=isqrt(R-(rate*H*H+9999)//10000)-3*(1+isqrt(H*H+k))
        assert L>0
        A=1+isqrt(R-rate*h*h//10000)
        C=isqrt(R-(rate*H*H+9999)//10000)
        for g in range(45000,212000,100):
            G=g+100
            q=isqrt((R-G*G)//3)
            Q=1+isqrt((R-g*g)//3)
            # rate = 10000 times the ratio in A(h)
            F=1+isqrt(R*(rate*R-(rate-30000)*g*g)//(3*rate))
            if G*A*10000 <= rate*h*q:
                F=min(F,A*Q+h*G)
            if g*C*10000 >= rate*H*Q:
                F=min(F,(C+1)*Q+H*G)
            if F<D:continue
            visited[0]+=1
            e=(F-D+L-1)//L
            a=Q+2*e
            b=Q+(e+1)//2
            c=q-e
            w=3*e
            assert a<336000 and c>300000 and w<16000, (h,g,a,b,c,w)
            if g<120000:
                assert c>309000
                assert (c*c+128*S)*(R-45000**2)>(D-45000*g)**2, (h,g,a,b,c,w)
                visited[1]+=1
                continue
            visited[2]+=1
            assert 3*c+g>1060100, (h,g,a,b,c,w)
            assert (b*b+G*G)*(R-2*200000**2)<(D-w*400000)**2
            for t,j in [(0,0),(211000,0),(250000,14000),(422000,80000)]:
                assert b*(B-P*t)+S*(G*t+w*200000+S-D-j*c)<0, (h,g,a,b,c,w,t)
            # R^.5 * sqrt((b+w)^2/3+g^2)+.05(a+(b+w)/3)+2e-6 < d
            assert 3*R*((b+w)**2+3*G*G)<(3*(D-2*S)-50000*(3*a+b+w))**2
    return visited

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O")
    print("near",near(34200,[45000,65000,75000,85000,95000,115000]))
    print("low",near(33762,[45000,60000,65000,70000,75000,81000]))
    for case in [(455000,211000,200000,7000),(440000,250000,210000,40000)]:
        print("fifth",*[fifth(sig,*case) for sig in [1,-1]])
    print("PASS")
