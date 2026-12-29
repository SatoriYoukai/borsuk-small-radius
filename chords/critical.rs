//! Different controlled axes, critical mixed chord and signs (-,+,+) for V.
type Z=i64;
const S: Z=1_000_000;
const R: Z=319000*S;
const D: Z=181000*S;
const B: Z=534884*S;
const L: Z=216301*S;
fn constants() {
    let s=i128::from(S);
    let sq=|x:i128| x*x;
    let r=319000_i128;
    let d=s/2-r;
    let m=r*r-d*d;
    assert!(d==181000 && sq(564801)>r*s && 4*sq(534884)>sq(s)+sq(380000));
    assert!(sq(d)>102699*r && m<216301*r);
    assert!(2*m*s<r*sq(657725) && sq(328863)<d*s);
    assert!(sq(148823)*sq(r)<sq(d)*(r-s/4)*s);
    assert!(3*sq(303315)<4*(r-s/4)*s && 4*(r-s/4)*s<sq(525358));
    assert!(2*d==362000 && 3*s/4-r==431000);
    assert!(380000*287500_i128==109250*s && 534884*287500_i128<d*s);
    assert!(386000*418000_i128<d*s);
    println!("constants PASS");
}

fn sq(x: Z) -> Z { x * x }
fn rt(x: Z) -> Z { x.max(0).isqrt() }
fn rup(x: Z) -> Z { rt(x) + 1 }

fn cmax(d: Z, c: Z) -> Z {
    if d >= 2*c {
        (sq((d+c).max(0))+2)/3
    } else {
        (sq(d)+1)/2 + sq(c)
    }
}

#[derive(Debug, Copy, Clone)]
struct Reg {
    lo: [Z; 3],
    hi: [Z; 3],
    h: Z,
    up: Z,
    critical: bool,
}

impl Reg {
    fn root() -> Self {
        Reg {
            lo: [0; 3], hi: [564801, 328863, 328863],
            h: 45000, up: 500000, critical:false,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        self.hi[0]=self.hi[0].min(657725-self.lo[1]);
        self.hi[1]=self.hi[1].min(657725-self.lo[0]);
        self.hi[2] = self.hi[2].min(self.hi[1]);
        let [a,b,c] = self.lo;
        let [aa,bb,cc] = self.hi;
        if a>aa || b>bb || c>cc { return false; }

        let v = sq(a)+sq(b)+sq(c);
        let w = sq(aa)+sq(bb)+sq(cc);
        let m = cmax(aa-b,cc).min(L/2);
        let q = (v-m).max(sq(a+b)/2 + sq((a-bb-2*cc).max(0))/6);
        if v>R || q>L { return false; }

        let mut h = self.h.max(rt(102699*S-m))
        .max(rt(S*S+R-w-2*564801*rup(S*S-q)));
        if rup(m) <= 148823 {
            h = h.max(362000-(525358*rup(m)+S-1)/S);
        }

        let anchor = a;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        if self.critical {
            // In this case X has a controlled second axis and a true target.
            for z in [0,10000,20000,30000,40000,50000,60000,90000,130000,181000] {
                let u=(b-z).max(0);
                if D<=534884*u {continue;}
                let rem=sq((D-534884*u)/564801)-sq(bb-u)-(sq(aa-c)+1)/2;
                if rem>0 { h=h.max(380000*u/S+rt(rem)); }
            }
            if b>=287500 {
                let rem=sq((D-534884*287500)/564801)-sq(bb-287500)-(sq(aa-c)+1)/2;
                if rem>0 { h=h.max(109250+rt(rem)); }
            }
        } else if c>270000 {
            h=h.max(160000);
        }
        if h>f{return false;}
        self.h = h;
        self.up = f;
        true
    }

    fn size(self) -> (Z,usize) {
        (0..3).map(|i| ((self.hi[i]-self.lo[i])*[3,2,2][i],i)).max().unwrap()
    }
}


fn check(x:Reg,tgt:usize,weights:[Z;4],need:Z)->bool{
    let m=3-tgt;
    let d0=x.lo[0]-x.hi[m];
    let d1=x.hi[0]-x.lo[m];
    let k=x.lo[tgt];
    let c=x.hi[tgt];
    let [s,t,u,w]=weights;
    for l in [1,2,3,4,8,12,14,10,6,16,5,7,9,11,13,15,17,18,19,20,22,24,26,28,30] {
        let lam=l*10000;
        let dd=(s+t)*l*100;
        let ko=u*l*100;
        let ho=w*l*100;
        let margin=if s==40{sq((d0-dd-2*c).max(0))/6}else if s==100 && t==100 && u==100 {sq((d0-2*c).max(0))/6}else{0};
        let v=(sq(d0-dd).max(sq(d1-dd))+1)/2+sq(k-ko).max(sq(c-ko))+
        sq(x.h-ho).max(sq(x.up-ho))-margin;
        if 564801*rup(v)+lam*need<D{return true;}
    }
    false
}
// Lower pair U,V. k and j are respectively the shared-sign and opposite-sign axes.
fn subst(x:Reg)->bool{
    let [i,k,_]=x.hi;
    let j=x.lo[2];
    let z0=106039;
    let co=i+k-j;
    let l=(i+k+2*j)*8334;
    if 135*co<300*x.up{return false;}
    if 100*x.up >= 22*co {
        return (co*rup((R-sq(z0)+2)/3)+l+x.up*z0).max((co*(1107020-135*z0/100)+2)/3+l+x.up*z0)<D;
    }
    false
}
fn direct(x:Reg,tgt:usize)->bool{
    let m=3-tgt;
    let p=(x.lo[0]-x.hi[m])/2;
    let q=x.hi[0]-x.lo[m];
    let j=x.lo[tgt];
    if j<p || p<=0{return false;}
    let norm=rup((sq(q)+1)/2+sq(x.hi[tgt])+sq(x.up));
    for (w,v) in [(135,1089000),(150,1164000),(180,1303483),(200,1396472),(300,1800000)]{
        let h=100*x.h-w*p;
        let l=p*v+(j-p)*128000+h*(if h>=0{4649}else{5000});
        if norm*S-l<D{return true;}

    }
    false
}
fn target(x: Reg,tgt: usize)->bool{
    if direct(x,tgt){return true;}
    for (w,cut) in [(135,1089000),(150,1164000),(300,1800000),(200,1396472),(180,1303483)] {
        if check(x,tgt,[100,100,100,w],rup(3*S*S+sq(w*10000))-cut){return true;}
    }
    false
}
// chi, rho, Gamma rounded up to hundredths, sqrt(Gamma) rounded
// up to millionths, required lower bound to millionths.
type Row = [Z;5];
const TABLE: [&[Row];2]=[&[[0,0,100,1000000,115000],[0,8,101,1003656,100000],[0,18,104,1018371,80000],[0,40,119,1087706,28000],[0,4,101,1000916,109000]],
&[[50,0,250,1581139,155000],[50,18,254,1592821,146000],[50,40,269,1638019,136000],[100,0,500,2236068,254000],[100,10,502,2238626,249000],[100,28,510,2256041,239000],[100,5,501,2236708,251000]]];
fn score(z:usize,y:Reg)->bool{
    let v=y.lo[z];
    let o=y.lo[3-z];
    let e=rup((B-y.lo[0]*S-y.h*380000)/534884*S+S);
    TABLE.iter().any(|block|block.iter().all(|&[chi,rho,_,gr,offset]|{
        10000*((100+chi)*v+chi*o)-gr*e-100*rho*(100*y.up-38*y.lo[0])>=offset*S
    }))
}
fn visit_p(x:Reg,y:Reg,cfg:[Z;3],n:&mut i64)->bool{
    *n+=1;
    let [p,t,u]=cfg;
    let (b,c,j,k)=(if t==1 {1} else{2},if t==1{2}else{1},if u==1{1}else{2},if u==1{2}else{1});
    let mut x=x;
    let mut y=y;
    // Keep the local support slack in addition to the global bound.
    let m=x.hi[0]+y.hi[0];
    if m < 934782 {
        let l=rt(S*S+sq(1869564)-2*1869564*m);
        let q=l-S;
        let z=(1869564-m)*S/(1069768*rup(S*S+sq(1869568)-2*1869568*(x.lo[0]+y.lo[0]))/S+1);
        let hh=2*S-2*sq(z)/S;
        let f=sq(q)/(2*hh+2*q);
        let cap=(2*B-(x.lo[0]+y.lo[0])*S-f*1069766)/380000+1;
        x.up=x.up.min(cap-y.h);
        y.up=y.up.min(cap-x.h);
    }
    let minsep=rt(S*S-sq(x.hi[0]+y.hi[0])-sq(x.hi[c]+y.hi[j])-sq(x.hi[b]-y.lo[k]).max(sq(y.hi[k]-x.lo[b])));
    if x.up-y.h<minsep {x.up=x.up.min(y.up-minsep);
        y.h=y.h.max(x.h+minsep);}
    if y.up-x.h<minsep {y.up=y.up.min(x.up-minsep);
        x.h=x.h.max(y.h+minsep);}
    if x.h>x.up||y.h>y.up{return true;}
    let mx=rt(S*S-sq(x.lo[0]+y.lo[0])-sq(x.lo[c]+y.lo[j])-sq((x.lo[b]-y.hi[k]).max(y.lo[k]-x.hi[b]).max(0)))+1;
    x.up=x.up.min(y.up+mx);
    y.up=y.up.min(x.up+mx);
    x.h=x.h.max(y.h-mx);
    y.h=y.h.max(x.h-mx);
    let dot=x.hi[0]*y.hi[0]+x.hi[c]*y.hi[j]-x.lo[b]*y.lo[k];
    if dot<D+x.h*y.h{return true;}
    if x.hi.iter().map(|v|sq(*v)).sum::<Z>()+y.hi.iter().map(|v|sq(*v)).sum::<Z>()
    +2*dot+sq((x.up-y.h).max(y.up-x.h)) < S*S{return true;}
    // z is the axis selected by the upper negative endpoint.
    // If tied on V, use the case with z=1, testing both witness types.
    let z=if p==1{k}else{j};
    if z==1&&y.lo[1]>y.hi[2] {
        for lam in [250000,235000,210000,180000,150000]{
            if y.h<lam||y.lo[0]-y.hi[1]-40*lam/100<2*y.hi[2]{continue;}
            let q=y.hi[0]-y.lo[1]+y.hi[2]-40*lam/100;
            let v=sq((D-538033*lam)/564801)-(sq(q)+2)/3;
            if v>0 {y.h=y.h.max(lam+rt(v));}
        }
        if y.h>y.up{return true;}
        x.up=x.up.min(y.up+mx);
        x.h=x.h.max(y.h-mx);
    }
    if score(z,y){return true;}
    if check(x,b,[100,100,100,30],886000){return true;}
    if z==1&&y.lo[1]>y.hi[2]&&check(y,2,[40,0,0,100],538033){return true;}
    if z==2 && target(y,z) || z==1 && y.hi[z]-y.lo[2]<60000 && subst(y)&&target(y,z) {return true;}
    let (val,i)=x.size();
    let (w,l)=y.size();
    if val.max(w)<4||*n>5000000 {println!("fail {:?} {:?} {:?}",cfg,x,y);return false;}
    let sp=|z:Reg,k:usize| {let mut a=z;
        let mut b=z;a.hi[k]=(z.lo[k]+z.hi[k])/2;b.lo[k]=a.hi[k];(a,b)};
    if val>=w{let(mut a,mut b)=sp(x,i);(!a.trim()||visit_p(a,y,cfg,n))&&(!b.trim()||visit_p(b,y,cfg,n))}
    else{let(mut a,mut b)=sp(y,l);(!a.trim()||visit_p(x,a,cfg,n))&&(!b.trim()||visit_p(x,b,cfg,n))}
}
fn lower(){
    let mut x=Reg::root();
    assert!(x.trim());
    for p in 1..3 {for t in 1..3 {for u in 1..3 {
                let mut n=0;
                let result=visit_p(x,x,[p,t,u],&mut n);
                assert!(result); println!("P {}{}{} PASS n={}",p,t,u,n);
            }}}
}

fn sync(x:Reg, a:usize,b:usize,c:usize,gamma:Z,offset:Z,rho:Z)->bool {
    let [aa,bb,cc]=[x.hi[a],x.hi[b],x.hi[c]];
    let [al,bl,cl]=[x.lo[a],x.lo[b],x.lo[c]];
    let mut e=aa;
    let mut m=cc-bl;
    for i in 0..8 {
        assert!((100000..=450000).contains(&e) && (0..=180000).contains(&m));
        let n0=sq((aa-e+38*rho*m/10000).abs().max((al-e+38*rho*m/10000).abs())+1)+(sq(cc-bl-m).max(sq(cl-bb-m))+1)/2+
        sq((x.up-38*e/100-rho*m/100).abs().max((x.h-38*e/100-rho*m/100).abs())+2);
        let t=21395*e/100;
        let pen=(gamma*sq(m)+t-1)/t;
        if e*534884-offset*m+pen*S+564801*rup(n0)<D+(R-sq(aa)-sq(bb)-sq(cc)-sq(x.up)).max(0)/2 {return true;}
        if i==0 && e*534884-offset*m+pen*S+564801*rup(n0)>D+23000*S{return false;}
        // Propose new parameters only. All pruning takes place above.
        let dp=cc-bl;
        let h=aa+38*x.up/100;
        let t0=x.up-38*aa/100;
        let w=sq(t0-11444*rho*m/S)+5722*sq(dp-m)/10000;
        let l=534883-gamma*sq(m)*10000/(21395*sq(e)/10000);
        let rat=rt(w)*S/rt(319000*1144400-sq(l)).max(1);
        e=((h-l*rat/S)*10000/11444).clamp(100000,450000);
        m=(((dp+2*rho*t0/100+2*offset*rat/S)*S)/(S+22888*sq(rho)/100+gamma*rat*10000/(534883*e/S))).clamp(0,180000);
    }
    false
}
#[allow(non_snake_case)]
fn solve(mut x:Reg, mismatch:bool,n:&mut i64)->bool{
    *n+=1;
    if !x.trim(){return true;}
    let [a,b,c]=x.lo;
    let [aa,bb,cc]=x.hi;
    if cc<=270000||c>307000||aa+bb<=640000||aa+bb+cc<=910000{return true;}
    if mismatch {if bb<=315000||x.h>=155000||aa+bb+cc<=930000{return true;} x.up=x.up.min(155000);}
    let (m,z)=if mismatch{(1,0)}else{(0,1)};
    let (C,A)=(x.hi[m],x.hi[z]);
    let v=4*sq(181000)*S/319000 - sq(C+151658)-sq(A-151657)-sq(cc-151657);
    if v>0{x.up=x.up.min(500000-rt(v));}
    if x.up<x.h{return true;}
    let d=D+(R-sq(aa)-sq(bb)-sq(cc)-sq(x.up)).max(0)/2;
    for t in [0,5000,10000,20000,30000,40000,50000,60000,70000,80000,100000]{
        let l=500000;
        let q=sq((d+362000*l-534884*t)/564801)-sq(C+151658-t)-sq(A-151657)-sq(cc-151657);
        if q>0 {x.up=x.up.min(l-38*t/100-rt(q));}
        if x.up<x.h{return true;}
    }
    if 100*(a+b+c)-30*x.up>=87200000 && TABLE.iter().all(|block|block.iter().any(|&[_,rho,gamma,_,offset]|sync(x,z,2,m,gamma,offset,rho))){return true;}
    let (w,i)=x.size();
    if x.up-x.h>5.max(w/3) {let mut lo=x;
        let mut hi=x;lo.up=(x.h+x.up)/2;hi.h=lo.up;return solve(lo,mismatch,n)&&solve(hi,mismatch,n);}
    if *n>2000000||x.hi[i]-x.lo[i]<=1 {println!("fail {:?} {}",x,n);return false;}
    let mut a=x;
    let mut b=x;
    a.hi[i]=(x.lo[i]+x.hi[i])/2;b.lo[i]=a.hi[i];
    solve(a,mismatch,n)&&solve(b,mismatch,n)
}
fn upper(){
    let mut x=Reg::root();
    x.critical=true;
    x.lo=[320000,270000,270000];
    x.hi=[386000,328863,307000];
    x.h=115000;
    x.up=160000;
    for m in [false,true]{
        let mut n=0;
        let ok=solve(x,m,&mut n);
        assert!(ok);println!("M mismatch={} PASS n={}",m,n);}
}


fn main(){
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

    for block in TABLE{
        for &[chi,rho,gamma,gr,_] in block{
            let raw=(sq(100+chi)+sq(chi))*10000+11444*sq(rho);
            assert!(raw<=gamma*S && raw*10000<=sq(gr) && (0..=100).contains(&chi) && rho>=0);
        }
    }
    constants();upper();lower();
}
