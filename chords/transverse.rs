//! Different controlled axes, ordinary mixed chord and signs (-,+,+) for V.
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
    assert!(2*m*s<r*sq(657726) && sq(328863)<d*s);
    assert!(sq(148823)*sq(r)<sq(d)*(r-s/4)*s);
    assert!(3*sq(303315)<4*(r-s/4)*s && 4*(r-s/4)*s<sq(525358));
    assert!(2*d==362000 && 3*s/4-r==431000);
    assert!(sq(1733)>3*sq(1000) && sq(1521)>sq(1000)+sq(500)+sq(650)+sq(800));
    assert!(sq(2*538517)>sq(s)+sq(400000) && sq(2196020)>3*sq(s)+sq(1350000));
    assert!(4*sq(534883)<sq(s)+sq(380000));
    assert!(sq(11400)>sq(10000)+sq(5000)+sq(1900));
    assert!(sq(1869564)*(sq(s)+sq(380000))<4*sq(s)*sq(s));
    assert!(sq(1869568)*(sq(s)+sq(380000))>4*sq(s)*sq(s));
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
    negative: bool,
}

impl Reg {
    fn root(negative: bool) -> Self {
        Reg {
            lo: [0; 3], hi: [564801, 328863, 328863],
            h: 45000, up: 500000, negative,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        self.hi[0]=self.hi[0].min(657726-self.lo[1]);
        self.hi[1]=self.hi[1].min(657726-self.lo[0]);
        self.hi[2] = self.hi[2].min(self.hi[1]);
        let [a,b,c] = self.lo;
        let [aa,bb,cc] = self.hi;
        if a>aa || b>bb || c>cc { return false; }

        let v = sq(a)+sq(b)+sq(c);
        let w = sq(aa)+sq(bb)+sq(cc);
        let m = (if self.negative {
            (sq((aa-b-c).max(0))+2)/3
        } else {
            cmax(aa-b, cc)
        }).min(L/2);
        let q = (v-m).max(sq(a+b)/2 + sq((a-bb-2*cc).max(0))/6);
        if v>R || q>L { return false; }

        let mut h = self.h.max(rt(102699*S-m))
            .max(rt(S*S+R-w-2*564801*rup(S*S-q)));
        if rup(m) <= 148823 {
            h = h.max(362000-(525358*rup(m)+S-1)/S);
        }
        if self.negative && aa<b+c {
            h=h.max(431000.min(362000+303315*(b+c-aa)/S));
        }
        let anchor = a;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        if !self.negative && c>270000 {
            h=h.max(160000);
        }
        if h>f {return false;}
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
    let d0=x.lo[0]-x.hi[m];let d1=x.hi[0]-x.lo[m];
    let k=x.lo[tgt];let c=x.hi[tgt];
    let [s,t,u,w]=weights;
    for l in [1,2,3,4,8,12,14,10,6,16,5,7,9,11,13,15,17,18,19,20,22,24,26,28,30] {
        let lam=l*10000;
        let dd=(s+t)*l*100;
        let ko=u*l*100;
        let ho=w*l*100;
        if x.lo[0]+x.lo[m]<(s-t)*l*100{continue;}
        let mut v=(sq(d0-dd).max(sq(d1-dd))+1)/2+sq(k-ko).max(sq(c-ko))+
                 sq(x.h-ho).max(sq(x.up-ho));
        if u==0&&d0-dd>2*c{v=(sq(d1-dd+c)+2)/3+sq(x.h-ho).max(sq(x.up-ho));}
        if 564801*rup(v)+lam*need<D{return true;}
    }
    false
}
// Lower pair U,V. k and j are respectively the shared-sign and opposite-sign axes.
fn subst(x:Reg)->bool{
    let [i,k,_]=x.hi;let j=x.lo[2];
    let z0=113000;
    let co=i+k;
    if 100*x.up < 20*co {return false;}
    let l=-304000*j;
    let z1=147500;
    let a=co*rup((R-sq(304000)-sq(z0)+1)/2)+l+x.up*z0;
    let b=|z| co*(807020-135*z/100+1)/2+l+x.up*z;
    a.max(b(z0)).max(b(z1))<D
}
fn direct(x:Reg,tgt:usize)->bool{
    let m=3-tgt;
    let p=(x.lo[0]-x.hi[m])/2;
    let q=x.hi[0]-x.lo[m];
    let j=x.lo[tgt];
    if p<=0{return false;}let (p,j)=if j<p {let r=(2*p+j)/3;(r,r)}else{(p,j)};
    let norm=rup((sq(q)+1)/2+sq(x.hi[tgt])+sq(x.up));
    for (w,v) in [(135,1085000),(150,1157000),(180,1296000),(200,1389000),(300,1853000)]{
        let h=100*x.h-w*p;
        let l=p*v+(j-p)*118000+h*(if h>=0{4642}else{5000});
        if norm*S-l<D{return true;}
    }
    false
}
fn target(x: Reg,tgt: usize)->bool{
    if direct(x,tgt){return true;}
    for (w,cut) in [(135,1085000),(150,1157000),(300,1853000),(200,1389000),(180,1296000)] {
        if check(x,tgt,[100,100,100,w],rup(3*S*S+sq(w*10000))-cut){return true;}
    }
    false
}
fn visit_p(x:Reg,y:Reg,cfg:[Z;3],n:&mut i64)->bool{
    *n+=1;
    let [p,t,u]=cfg;
    let (b,c,j,k)=(if t==1 {1} else{2},if t==1{2}else{1},if u==1{1}else{2},if u==1{2}else{1});
    let mut x=x;let mut y=y;
    // Keep the local support slack in addition to the global bound.
    if x.lo[b]-x.hi[c]>=60000||y.lo[k]-y.hi[j]>=60000{return true;} let m=x.hi[0]+y.hi[0];
    if m < 934782 {
        let l=rt(S*S+sq(1869564)-2*1869564*m);
        let q=l-S;
        let z=(1869564-m)*S/(1069768*rup(S*S+sq(1869568)-2*1869568*(x.lo[0]+y.lo[0]))/S+1);
        let hh=2*S-2*sq(z)/S;
        let f=sq(q)/(2*hh+2*q);
        let cap=(2*B-(x.lo[0]+y.lo[0])*S-f*1069766)/380000+1;
        x.up=x.up.min(cap-y.h);y.up=y.up.min(cap-x.h);
    }
    let minsep=rt(S*S-sq(x.hi[0]+y.hi[0])-sq(x.hi[c]+y.hi[j])-sq(x.hi[b]-y.lo[k]).max(sq(y.hi[k]-x.lo[b])));
    if x.up-y.h<minsep {x.up=x.up.min(y.up-minsep);y.h=y.h.max(x.h+minsep);}
    if y.up-x.h<minsep {y.up=y.up.min(x.up-minsep);x.h=x.h.max(y.h+minsep);}
    if x.h>x.up||y.h>y.up{return true;}
    let dot=x.hi[0]*y.hi[0]+x.hi[c]*y.hi[j]-x.lo[b]*y.lo[k];
    if dot<D+x.h*y.h{return true;}
    if x.hi.iter().map(|v|sq(*v)).sum::<Z>()+y.hi.iter().map(|v|sq(*v)).sum::<Z>()
       +2*dot+sq((x.up-y.h).max(y.up-x.h)) < S*S{return true;}
    // z is the axis selected by the upper negative endpoint.
    // On ties use z=2 if the original witness retains m, otherwise z=1.
    let z=if p==1{k}else{j};
    if z==1&&check(y,3-z,[40,0,0,100],538517){return true;} if z==2 && target(y,z) || z==1 && y.hi[z]-y.lo[2]<60000 && target(y,z)&&subst(y) {return true;}
    let e=rup((B-y.lo[0]*S-380000*y.h)/534884*S+S);
    let de=y.lo[z]-(y.up-38*y.lo[0]/100+1)/2-(114*e+99)/100;
    // Row I uses H_l=(u,v,-s,z). Rows II/III use W=(-u,s,v,z).
    if z==1 && de>30000 && check(y,2,[100,60,80,100],890000){return true;}
    if z==1 && p==2 && de> -10000 && x.hi[c]-x.lo[b]<60000{
        let cut=if de>18000{769000}else{788000};
        if check(x,c,[50,100,65,80],cut) && (t==1||alt_w(x,cut)) &&
           (y.lo.iter().map(|v|sq(*v+304000)).sum::<Z>()>S*S||check(x,c,[100,100,100,100],996000)){return true;}
    }
    let (val,i)=x.size();let (w,l)=y.size();
    if val.max(w)<4 {println!("undecided {:?} {:?} {:?}",cfg,x,y);return false;}
    let sp=|z:Reg,k:usize| {let mut a=z;let mut b=z;a.hi[k]=(z.lo[k]+z.hi[k])/2;b.lo[k]=a.hi[k];(a,b)};
    if val>=w{let(mut a,mut b)=sp(x,i);(!a.trim()||visit_p(a,y,cfg,n))&&(!b.trim()||visit_p(b,y,cfg,n))}
    else{let(mut a,mut b)=sp(y,l);(!a.trim()||visit_p(x,a,cfg,n))&&(!b.trim()||visit_p(x,b,cfg,n))}
}
fn lower(){
    let mut x=Reg::root(false);x.h=45000;x.hi[1]=300000;assert!(x.trim());
    for p in 1..3 {for t in 1..3 {for u in 1..3 {
        let mut n=0;
        let result=visit_p(x,x,[p,t,u],&mut n);
        assert!(result); println!("P {}{}{} PASS n={}",p,t,u,n);
    }}}
}
// Substitutes: U retaining its opposite-sign secondary index.
fn alt_w(x:Reg,cut:Z)->bool{
 let n=x.hi[0]+x.hi[1];let b=x.lo[2];
 for z in (0..203100).step_by(2000){
   let u=341000.min(rup((R-sq(z)-sq(304000)+1)/2)).min((100*(cut-304000)-80*z+114)/115);
   if u>=304000&&n*u-b*304000+x.up*(z+2000)>=D{return false;}
 }
 true
}
fn alt(x:Reg,cut:Z)->bool{
 let n=x.hi[0]+x.hi[1];let b=x.lo[2];
 for z in (0..203100).step_by(2000){
   let u=341000.min(rup((R-sq(z)-sq(304000)+1)/2)).min((5*(cut-z)-4*304000+7)/8);
   if u>=304000&&n*u-b*304000+x.up*(z+2000)>=D{return false;}
 }
 true
}
fn sy(x:Reg,tgt:usize,cut:Z)->bool{
 let m=3-tgt;let d0=x.lo[0]-x.hi[m];let d1=x.hi[0]-x.lo[m];
 for e in [160000,220000,120000,80000,240000,260000,200000,60000,100000,140000,180000]{
 for k in [50000,30000,70000,90000,110000,140000,20000,40000,60000,80000,100000,120000]{
 let dd=k;let ko=e-19*k/100;let ho=k/2+e*38/100;
 let v=(sq(d0-dd).max(sq(d1-dd))+1)/2+sq(x.lo[tgt]-ko).max(sq(x.hi[tgt]-ko))+sq(x.h-ho).max(sq(x.up-ho));
 if 564801*rup(v)+e*534884+((129*sq(k)+213*e-1)/(213*e))*S<D+k*cut{return true;}
 }}false
}
fn sc(x:Reg,tgt:usize,cut:Z)->bool{
 let m=3-tgt;
 let d0=x.lo[0]-x.hi[m];let d1=x.hi[0]-x.lo[m];
 for e in [0,120000,80000,160000,40000,200000,240000,60000,100000,140000,180000]{
 for k in [50000,90000,30000,70000,110000,140000,160000,200000,10000,20000,40000,60000,80000,100000,120000]{
 let dd=k*14/10;let ko=k+e;let ho=k+e*38/100;
 let v=(sq(d0-dd).max(sq(d1-dd))+1)/2+sq(x.lo[tgt]-ko).max(sq(x.hi[tgt]-ko))+sq(x.h-ho).max(sq(x.up-ho));
 if 564801*rup(v)+e*534884+k*cut<D{return true;}
 }}false
}
fn good(x:Reg)->bool{
 if x.lo[1]-x.hi[2]>=40000 {return true;}
 // A<F gives a real Z_A, the tie is assigned to A>=F.
 let row=|delta,cut| (sy(x,2,delta)||check(x,1,[65,50,100,80],cut))&&
   ((sy(x,1,delta)&&alt(x,2000000))||check(x,2,[65,50,100,80],cut));
 row(18000,752000)&&alt(x,843000)&&
   (sc(x,1,843000)||sy(x,1,30000))&&(sc(x,2,843000)||sy(x,2,30000))&&
   row(-10000,733000)
}
fn feasible(x:Reg,y:Reg)->bool{
    let [a,b,c]=x.hi;
    let [i,j,k]=y.hi;
    if a*i+b*j+c*k<D+x.h*y.h ||
       sq(a+i)+sq(b+j)+sq(c+k)+sq((x.up-y.h).max(y.up-x.h))<S*S {return false;}
    // Lower bound the squared discrepancy of the two horizontal
    // triples after multiplying them by 100 and t, respectively.
    let f=R-sq(x.h);
    let g=R-sq(y.h);
    let t=100*rup(f)/rup(g);
    let mut left = 10000*f+sq(t)*g-200*t*(D+x.h*y.h);
    for l in 0..3 {
        left-=sq((100*x.lo[l]-t*y.hi[l]).max(t*y.lo[l]-100*x.hi[l]).max(0));
    }
    left>=0
}
fn visit(mut x: Reg, mut y: Reg, n: &mut u32) -> bool {
    *n+=1;
    let m=x.hi[0]+y.hi[0];
    if m<934782 {
        let l=rt(S*S+sq(1869564)-2*1869564*m);
        let d=1069768*rup(S*S+sq(1869568)-2*1869568*(x.lo[0]+y.lo[0]))/S+1;
        let dz=|u:Z| ( (1869564-m)*S+380000*u )/d;
        let f=|x: Reg,u:Z|{let t=((B-x.lo[0]*S-380000*x.h)/1069766+1).max(0);t+rup(2*t*((S*S-sq(dz(u)))/S+1))};
        if l>S+f(x,y.h-x.up)+f(y,x.h-y.up){return true;}
    }
    if 75*(x.lo[0]+y.lo[0])+38*(x.h+y.h)>84240000{return true;}
    {
        let cap=(84240000-75*(x.lo[0]+y.lo[0])+37)/38;
        x.up=x.up.min(cap-y.h);y.up=y.up.min(cap-x.h);
        if x.lo[0]+y.lo[0]>=820000 && x.hi[0]+y.hi[0]<=901000 && y.h-x.up>=102000 && y.up-x.h<=210000{
           for (a,b,c,d) in [(362715,249542,516709,785208),(551909,345910,536265,895469),(815100,476075,563597,1048950),(1227142,672814,592723,1284238)]{
             let e=d*S-a*x.lo[0]-S*y.lo[0];
             if e<b*x.h+c*y.h{return true;}
             x.up=x.up.min((e-c*y.h)/b+1);y.up=y.up.min((e-b*x.h)/c+1);
           }
        }
    }
 // If h-g cannot reach t, the required vertical separation is g-h >= t.
    let [a,b,c]=x.hi;
    let [i,j,k]=y.hi;
    let t=rt(S*S-sq(a+i)-sq(b+j)-sq(c+k));
    if x.up-y.h<t { x.up=x.up.min(y.up-t); y.h=y.h.max(x.h+t); }
    if x.up<x.h || y.up<y.h || !feasible(x,y) {return true;} x.up=x.up.min((a*i+b*j+c*k-D+y.h-1)/y.h); if good(x) {return true;}
    let first=x.size()>=y.size();
    let z=if first{x}else{y};
    let (_,i)=z.size();
    if z.hi[i]-z.lo[i]<=1 {
        println!("Undecided pair: {:?} {:?} nodes={}",x,y,n);
        return false;
    }
    let mut a = z;
    let mut b = z;
    a.hi[i] = (z.lo[i]+z.hi[i])/2;
    b.lo[i] = a.hi[i];
    let mut recur=|mut z:Reg| !z.trim()|| if first{visit(z,y,n)}else{visit(x,z,n)};
    recur(a)&&recur(b)
}
fn upper() {
    {let mut x=Reg::root(false);let mut y=Reg::root(true);x.lo=[355000,140000,140000];x.hi=[490000,300000,300000];x.h=135000;x.up=205000; y.lo=[360000,90000,0];y.hi=[423000,260000,220000];y.h=295000;y.up=360000;assert!(x.trim()&&y.trim());
       let mut n=0;
       let res=visit(x,y,&mut n);
       assert!(res); println!("M PASS n={}",n);
    }
}
fn main(){
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");
constants(); lower(); upper();}


