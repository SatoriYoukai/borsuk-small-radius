//! Single-chord classification at squared radius .319.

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
    assert!(sq(149042)*sq(r)<sq(d)*(r-s/4)*s);
    assert!(3*sq(303315)<4*(r-s/4)*s && 4*(r-s/4)*s<sq(525358));
    assert!(2*d==362000 && 3*s/4-r==431000);
    assert!(380000*287500_i128==109250*s && 534884*287500_i128<d*s);
    assert!(386000*418000_i128<d*s);
    println!("constants PASS");
}

#[derive(Clone,Copy,Debug,PartialEq)]
enum Sel { Either, Second, Last }
use Sel::*;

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
    negative: bool, anchor_main: bool, sel: Sel, critical: bool, near_axis: bool,
}

impl Reg {
    fn root(negative: bool) -> Self {
        Reg {
            lo: [0; 3], hi: [564801, 328863, 328863],
            h: 45000, up: 500000, negative, anchor_main:true, sel: Either, critical:false, near_axis:false,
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
        let m = (if self.negative {
            (sq((aa-b-c).max(0))+2)/3
        } else {
            cmax(aa-b, cc)
        }).min(L/2);
        let q = (v-m).max(sq(a+b)/2 + sq((a-bb-2*cc).max(0))/6);
        if v>R || q>L { return false; }

        let mut h = self.h.max(rt(102699*S-m))
            .max(rt(S*S+R-w-2*564801*rup(S*S-q)));
        if rup(m) <= 149042 {
            h = h.max(362000-(525358*rup(m)+S-1)/S);
        }
        if self.negative && aa<b+c {
            h=h.max(431000.min(362000+303315*(b+c-aa)/S));
        }
        let anchor = if self.anchor_main {a} else {b};
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        if !self.negative && (self.critical || (c>270000 && f<160000)) {
            // At least one of the two secondary axes is controlled.
            let mut vals = [0; 2];
            for (j, (low, high, d)) in [(b,bb,aa-c),(c,cc,aa-b)].into_iter().enumerate() {
                let mut mx = h;
                for z in [0,10000,20000,30000,40000,50000,60000,90000,130000,181000] {
                    let u = (low-z).max(0); if D<=534884*u {continue;}
                    let rem = sq((D-534884*u)/564801)-sq(high-u)-(sq(d)+1)/2;
                    if rem>0 { mx = mx.max(380000*u/S+rt(rem)); }
                }
                if low>=287500 {
                    let rem=sq((D-534884*287500)/564801)-sq(high-287500)-(sq(d)+1)/2;
                    if rem>0 {mx=mx.max(109250+rt(rem));}
                }
                vals[j] = mx;
            }
            h=h.max(match self.sel {Either=>vals[0].min(vals[1]), Second=>vals[0], Last=>vals[1]});
        }
        if h>f { return false; }

        if self.near_axis && a>=bb+2*cc {
            h=h
                 .max(1000*b/1241)
                 .max(81000.min(1000*b/1235))
                 .max(75000.min(1000*b/1215))
                 .max(70000.min(1000*b/1182))
                 .max(65000.min(1000*b/1125))
                 .max(60000.min(1000*b/1030));
        }
        if self.sel==Last && c>90000 {
            // Retained-axis estimate. Only for a controlled original minimum.
            for u in [30000,60000,80000,100000,120000,140000,160000,180000,200000,220000,240000] {
                let rem=sq((D-534884*u)/564801)-cmax(aa-b,cc-u);
                if rem>0 { h=h.max(380000*u/S+rt(rem)); }
            }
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


#[derive(Clone,Copy,Debug,PartialEq)]
enum Kind { M0,M1,M2, C0,C1, P0,P1,P2, S0,S1,S2 }
use Kind::*;

// If X admits its original witness outside the small cap, this returns false.
// Use only for P1. The sign of Z follows from the positive lower bound on u.
fn excluded_witness(x:Reg) -> bool {
    let [a,b,c] = x.lo;
    let [aa,bb,cc] = x.hi;
    let h = x.up;
    if a<bb+3*cc+3 || h>=55000 {return false;}
    let m = aa-b+cc;
    let slope = (a-bb+c)/3-cc;
    assert!(slope>0);
    for low in (10000..500000).step_by(5000) {
        let t = low+5000;
        let av = rup((R-sq(low))/3);
        let e = m*av+h*t-D;
        if e<0 {continue;}
        let gap = e/slope+1;
        if gap>=10000 || t>=145000 {return false;}
        let gam = (D-h*t-cc*gap)/m;
        let al = av+(2*gap+2)/3;
        let be = av+(gap+2)/3;
        if gam<=310000 || al>=331000 || al+be>=658000 {return false;}
    }
    true
}

fn done(x: Reg, y: Reg, kind: Kind) -> bool {
    let [a,b,c]=x.lo; let [aa,bb,cc]=x.hi;
    let [i,j,k]=y.lo; let [ii,jj,kk]=y.hi;
    let f=match kind {
        M0|M1=>aa*jj+bb*ii+cc*kk,
        M2=>aa*jj+bb*kk+cc*ii,
        C0|C1=>aa*ii+bb*jj+cc*kk,
        P0|P1=>aa*jj+bb*ii-c*k,
        P2=>aa*kk+bb*ii+cc*jj-2*c*k,
        S0=>aa*ii+bb*jj-c*k,
        S1=>aa*ii+cc*kk-b*j,
        S2=>aa*ii+cc*jj-b*k,
    };
    let diff=(x.up-y.h).max(y.up-x.h);
    if f<D+x.h*y.h || sq(aa)+sq(bb)+sq(cc)+sq(ii)+sq(jj)+sq(kk)+2*f+sq(diff)<S*S {
        return true;
    }
    match kind {
        M1=> c>270000 && b>315000 && x.up<155000 && cc<307000 &&
             a+b>645000 && a+b+c>930000,
        C1=> b>cc && a+b>640000 && a+b+c>910000 && a>=320000 && aa<=386000 &&
             x.h>=115000 && cc<=307000 && i>=300000 && j>=125000 && kk<=200000 &&
             ii<=418000 && jj<=260000 && y.h>=310000 && y.up<=385000 &&
             k>=30000 && i+j+k>=660000,
        P1=> excluded_witness(x),
        S0=> bb<300000 && jj<300000 && (cc<=270000 || x.h>=160000),
        S1|S2=> bb-c<60000,
        _=>false,
    }
}

fn visit(x: Reg, y: Reg, kind: Kind, n: &mut u64) {
    *n+=1;
    if done(x,y,kind) { return; }
    let first=x.size()>=y.size();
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
fn main() {
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

    constants();
    for kind in [M0,M1,M2,C0,C1,P0,P1,P2,S0,S1,S2] {
        let mut x=Reg::root(false);
        let mut y=Reg::root(matches!(kind,M0|M1|M2|C0|C1));
        match kind {
            M0=>{x.anchor_main=false; y.anchor_main=false; x.sel=Last;}
            M1|M2=>{x.sel=Second; y.anchor_main=kind==M1;}
            C0|C1=>{
                x.lo=[270000;3]; x.up=160000; x.critical=true;
                x.anchor_main=false;
                x.sel=if kind==C0 {Last}else{Second};
            }
            P1|P2=>{
                x.anchor_main=false; x.near_axis=true;
                x.sel=Last;
                y.sel=if kind==P1 {Last}else{Second};
            }
            P0|S0|S1|S2=>{}
        }
        assert!(x.trim() && y.trim());
        let mut n=0;
        visit(x,y,kind,&mut n);
        println!("{kind:?} nodes={n} PASS");
    }
}
