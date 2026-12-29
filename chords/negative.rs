//! Different controlled axes and an all-negative choice for V.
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
    assert!(380000*287500_i128==109250*s && 534884*287500_i128<d*s);
    assert!(sq(1869)>3*sq(1000)+sq(700));
    assert!(sq(1595)>sq(1000)+2*sq(700)+sq(750));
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
    negative: bool, critical: bool,
}

impl Reg {
    fn root(negative: bool) -> Self {
        Reg {
            lo: [0; 3], hi: [564801, 328863, 328863],
            h: 28000, up: 500000, negative, critical:false,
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

        if self.critical {
            // In a critical mixed pair, the second-largest coordinate
            // of x is on a controlled axis and has an original target.
            let (low,high,d)=(b,bb,aa-c);
            let mut mx=h;
                for z in [0,10000,20000,30000,40000,50000,60000,90000,130000,181000] {
                    let u = (low-z).max(0); if D<=534884*u {continue;}
                    let rem = sq((D-534884*u)/564801)-sq(high-u)-(sq(d)+1)/2;
                    if rem>0 { mx = mx.max(380000*u/S+rt(rem)); }
                }
                if low>=287500 {
                    let rem=sq((D-534884*287500)/564801)-sq(high-287500)-(sq(d)+1)/2;
                    if rem>0 {mx=mx.max(109250+rt(rem));}
                }
            h=mx;
        } else if !self.negative && c>270000 {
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



// The caller has a target for the chosen secondary coordinate.
// Losing .30 in one horizontal coefficient lowers a substitute's
// guaranteed projection by at most .1026. Test both thresholds with
// this correction whenever the gap allows a substitute.
fn test(x:Reg,cut:Z)->bool{
 let [a,b,c]=x.lo;
 let [aa,bb,cc]=x.hi;
 if b-cc<60000 {
 let t=(aa-x.h).max(0)+(bb-x.h).max(0);
 if 303000*(aa+bb-c)+(cut+102600-909000)*x.up+27000*t+12000*(t-c-x.h).max(0)>=D {return false;}
 }
 // Both possible orderings of the retained and the other secondary axis.
 for (u,uu,v,vv) in [(b,bb,c,cc),(c,cc,b,bb)]{
 let mut ok=false;
 for t in [40000,30000,50000,20000,60000,70000,80000,90000,10000,15000,25000,35000,120000,140000,160000]{
  let w=(sq(a-uu-170*t/100).max(sq(aa-u-170*t/100))+1)/2+sq(v-t).max(sq(vv-t))+sq(x.h-t).max(sq(x.up-t));
  if t*cut+564801*rup(w)<D{ok=true; break;}
 }
 if !ok{return false;}
 }
 true
}


fn done(x:Reg,y:Reg,kind:i32)->bool{
 let [a,b,c]=x.lo; let [aa,bb,cc]=x.hi;
 let [i,j,k]=y.lo; let [ii,jj,kk]=y.hi;
 let f=if kind==0 {aa*ii+bb*jj-c*k} else {aa*ii+bb*jj+cc*kk};
 let diff=(x.up-y.h).max(y.up-x.h);
 if f<D+x.h*y.h || sq(aa)+sq(bb)+sq(cc)+sq(ii)+sq(jj)+sq(kk)+2*f+sq(diff)<S*S {return true;}
 match kind {
0=>100*i+70*(j+k)+75*y.h>78500000 && (100*i+70*(j+k)+75*y.h>84500000 || test(x,945000)),
1=>100*c+70*(a+b)+75*x.h>75000000 && (100*c+70*(a+b)+75*x.h>81000000 || test(x,924000)),
_=>100*b+70*(a+c)+75*x.h>81000000,
 }
}
fn visit(mut x: Reg, mut y: Reg, kind: i32, n: &mut u64) {
    *n+=1;
    let [a,b,c]=x.hi;
    let [i,j,k]=y.hi;
    let t=rt(S*S-sq(a+i)-sq(b+j)-sq(c+k));
    if x.up-y.h<t {x.up=x.up.min(y.up-t); y.h=y.h.max(x.h+t);}
    if x.up<x.h || y.up<y.h {return;}
    let f=R-sq(x.h);let g=R-sq(y.h);
    let t=100*rup(f)/rup(g);
    let mut left=10000*f+sq(t)*g-200*t*(D+x.h*y.h);
    for l in 0..3 {left-=sq((100*x.lo[l]-t*y.hi[l]).max(t*y.lo[l]-100*x.hi[l]).max(0));}
    if left<0{return;}
    if done(x,y,kind) { return; }
    let first=x.size().0*2>=y.size().0;
    let z=if first{x}else{y};
    let (_,t)=z.size();
    assert!(z.hi[t]-z.lo[t]>1,"undecided {kind:?} {x:?} {y:?}");
    let mut l=z; let mut r=z;
    l.hi[t]=(z.lo[t]+z.hi[t])/2;
    r.lo[t]=l.hi[t];
    for mut child in [l,r] {
        if child.trim() {
            if first { visit(child,y,kind,n); } else { visit(x,child,kind,n); }
        }
    }
}

fn main(){
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

 constants();
 for kind in 0..3 {
 let mut x=Reg::root(false); let mut y=Reg::root(kind!=0);
 x.h=45000;y.h=45000;
 if kind==0 {x.hi[1]=300000;y.hi[1]=300000;}
 if kind==1 {
 x.lo=[355000,140000,140000];x.hi=[490000,300000,300000];x.h=135000;x.up=205000;
 y.lo=[360000,90000,0];y.hi=[423000,260000,220000];y.h=295000;y.up=360000;
 }
 if kind==2 {
 x.lo=[320000,270000,270000];x.hi=[386000,328863,307000];x.h=115000;x.up=160000;
 x.critical=true;
 y.lo=[300000,125000,30000];y.hi=[418000,260000,200000];y.h=310000;y.up=385000;
 }
 let mut n=0;
 assert!(x.trim() && y.trim());
 visit(x,y,kind,&mut n);
 println!("{} {} PASS",kind,n);
 }
}
