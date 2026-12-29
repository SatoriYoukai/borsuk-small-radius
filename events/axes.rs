//! Axis classification for r = 0.318, p = 0.38 and H = 0.045.

type Z = i64;
const S: Z = 1_000_000;
const R: Z = 318000 * S; // r times S^2
const D: Z = 182000 * S; // d times S^2
const B: Z = 534884 * S; // upper bound for B times S^2
const L: Z = 213838 * S; // upper bound for q times S^2


fn constants() {
    let s = i128::from(S);
    let r = 318000_i128;
    let d = 182000_i128;
    let sq = |x: i128| x*x;
    assert!(r+d == s/2 && r > s/4 && 2*r+s/4 < s);
    assert!(sq(563915) > r*s && 4*sq(534884) > sq(s)+sq(380000));
    assert!(sq(d) > 104163*r && sq(r)-sq(d) < 213838*r);
    assert!(213838*s < 2*sq(327000));
    assert!(2*(sq(r)-sq(d))*s < r*sq(653968));
    assert!(380000*287500_i128 == 109250*s);
    assert!(sq(1073000) > sq(s)+sq(320000)+sq(220000));
    assert!(sq(s)-220000*380000_i128 > 856634*2*534884_i128);
    assert!(251000*380000_i128+50000*220000_i128 == 106380*s);
    assert!(sq(1160440) > sq(s)+sq(210000)+sq(550000));
    assert!(sq(149244)*sq(r) < sq(d)*(r-s/4)*s);
    assert!(3*sq(299600) < 4*(r-s/4)*s && 4*(r-s/4)*s < sq(521537));
    assert!(2*d == 364000 && 3*s/4-r == 432000);
    assert!(534884*327000_i128 < d*s);
    println!("constant checks PASS");
}

mod i06 {
//! Integer enclosures for two endpoints with positive horizontal sign.

use super::{Z,S,R,D,B,L};

fn sq(x: Z) -> Z { x * x }
fn rt(x: Z) -> Z { x.max(0).isqrt() }
fn rup(x: Z) -> Z { rt(x) + 1 }

fn cmax(d: Z, c: Z) -> Z {
    if d >= 2*c {
        (sq(d+c)+2)/3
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
    controlled: bool,
    active: bool,
}

impl Reg {
    fn root(controlled: bool) -> Self {
        Reg {
            lo: [0; 3], hi: [563915, 327000, 327000],
            h: 45000, up: 500000, controlled, active: false,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        self.hi[0]=self.hi[0].min(653968-self.lo[1]);
        self.hi[1]=self.hi[1].min(653968-self.lo[0]);
        self.hi[2] = self.hi[2].min(self.hi[1]);
        let [a,b,c] = self.lo;
        let [aa,bb,cc] = self.hi;
        if a>aa || b>bb || c>cc { return false; }

        let v = sq(a)+sq(b)+sq(c);
        let w = sq(aa)+sq(bb)+sq(cc);
        let m = cmax(aa-b, cc).min(L/2);
        let q = (v-m).max(sq(a+b)/2 + sq((a-bb-2*cc).max(0))/6);
        if v>R || q>L { return false; }

        let mut h = self.h.max(rt(104163*S-m))
            .max(rt(S*S+R-w-2*563915*rup(S*S-q)));
        if rup(m) <= 149244 {
            h = h.max(364000-(521537*rup(m)+S-1)/S);
        }
        let anchor = if self.controlled { a } else { b };
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        self.active = (f<200000 && bb-c<26000)
            || (f<340000 && bb-c<10000) || bb-c<2000;
        if c>270000 && f<160000 {
            // At least one of the two secondary axes is controlled.
            let mut vals = [0; 2];
            for (j, (low, high, d)) in [(b,bb,aa-c),(c,cc,aa-b)].into_iter().enumerate() {
                let mut mx = h;
                for z in [0,20000,40000,50000,90000,130000,180000] {
                    let u = (low-z).max(0);
                    let rem = sq((D-534884*u)/563915)-sq(high-u)-(sq(d)+1)/2;
                    if rem>0 { mx = mx.max(380000*u/S+rt(rem)); }
                }
                if low>=287500 {
                    let rem=sq((D-534884*287500)/563915)-sq(high-287500)-(sq(d)+1)/2;
                    if rem>0 {mx=mx.max(109250+rt(rem));}
                }
                vals[j] = mx;
            }
            h = h.max(vals[0].min(vals[1]));
        }
        if h>f { return false; }
        self.h = h;
        self.up = f;
        true
    }

    fn size(self) -> (Z,usize) {
        (0..3).map(|i| ((self.hi[i]-self.lo[i])*[3,2,2][i],i)).max().unwrap()
    }
}

fn feasible(x: Reg, y: Reg) -> bool {
    let [a,b,c] = x.hi;
    let [i,j,k] = y.hi;
    let q = (if x.controlled { a*i+b*j } else { a*j+b*i })-x.lo[2]*y.lo[2];
    if q < D+x.h*y.h { return false; }
    sq(a)+sq(b)+sq(c)+sq(i)+sq(j)+sq(k)+2*q+sq((x.up-y.h).max(y.up-x.h)) >= S*S
}

// Check a signed projection of the lower witness, using positive multipliers.
fn l1(x: Reg, alt: bool, cut: Z) -> bool {
    let [a,b,c] = x.lo;
    let [aa,bb,cc] = x.hi;
    let (e,ee,f,ff) = if alt { (c,cc,b,bb) } else { (b,bb,c,cc) };
    for t in [70000,100000,120000,140000,150000] {
        let w = (sq(a-ee-2*t).max(sq(aa-e-2*t))+1)/2
            + sq(f-t).max(sq(ff-t)) + sq(x.up-t).max(sq(x.h-t));
        if t*cut+563915*rup(w)<D { return true; }
    }
    false
}

// C+ uses an original witness at each end and a second one on at least one end.
// C- is ordered: x has two strong directions, y contributes via a signed coordinate bound.
fn regular(z: Reg) -> bool {
    z.lo[0] > z.hi[1] && z.lo[2] > 0 && z.hi[1] < 300000 && l1(z,false,1001000)
}

fn special(x: Reg, y: Reg) -> bool {
    let [a,_,c] = x.lo;
    let i = y.lo[0];
    let kk = y.hi[2];
    a > x.hi[1] && c > 0 && x.hi[1] < 300000 && x.active
        && l1(x,false,1010000) && l1(x,true,1010000)
        && 100*(a+i)+21*(c-kk)+55*(x.h+y.h)>116044000
}

fn good(x: Reg, y: Reg) -> bool {
    if !x.controlled { return false; }
    let alt = |z: Reg| z.active && l1(z,true,1001000);
    (regular(x) && regular(y) && (alt(x) || alt(y))) || special(x,y) || special(y,x)
}

fn visit(x: Reg, y: Reg, n: &mut u32) -> bool {
    *n += 1;
    if !feasible(x,y) || good(x,y) { return true; }
    let (x,y) = if x.size()>=y.size() { (x,y) } else { (y,x) };
    let (_,i) = x.size();
    if x.hi[i]-x.lo[i]<=1 {
        println!("Undecided pair: {:?} {:?}",x,y);
        return false;
    }
    let mut a = x;
    let mut b = x;
    a.hi[i] = (x.lo[i]+x.hi[i])/2;
    b.lo[i] = a.hi[i];
    (!a.trim() || visit(a,y,n)) && (!b.trim() || visit(b,y,n))
}

pub fn main() {
    for controlled in [false,true] {
        let mut x = Reg::root(controlled);
        assert!(x.trim());
        let mut n = 0;
        assert!(visit(x,x,&mut n));
        println!("controlled={controlled} nodes={n} PASS");
    }
}

}
mod i07 {
//! Mixed and negative signs.

use super::{Z,S,R,D,B,L};

fn sq(x: Z) -> Z { x * x }
fn rt(x: Z) -> Z { x.max(0).isqrt() }
fn rup(x: Z) -> Z { rt(x) + 1 }

fn cmax(d: Z, c: Z) -> Z {
    if d >= 2*c {
        (sq(d+c)+2)/3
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
    negative: bool, anchor_main:bool, c_control:bool,
}

impl Reg {
    fn root(negative: bool) -> Self {
        Reg {
            lo: [0; 3], hi: [563915, 327000, 327000],
            h: 45000, up: 500000, negative, anchor_main:false,c_control:false,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        self.hi[0]=self.hi[0].min(653968-self.lo[1]);
        self.hi[1]=self.hi[1].min(653968-self.lo[0]);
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

        let mut h = self.h.max(rt(104163*S-m))
            .max(rt(S*S+R-w-2*563915*rup(S*S-q)));
        if rup(m) <= 149244 {
            h = h.max(364000-(521537*rup(m)+S-1)/S);
        }
        if self.negative && aa<b+c {
            h=h.max(432000.min(364000+299600*(b+c-aa)/S));
        }
        let anchor = if self.anchor_main {a} else {b};
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        if !self.negative && c>270000 && f<160000 {
            // At least one of the two secondary axes is controlled.
            let mut vals = [0; 2];
            for (j, (low, high, d)) in [(b,bb,aa-c),(c,cc,aa-b)].into_iter().enumerate() {
                let mut mx = h;
                for z in [0,20000,40000,50000,90000,130000,180000] {
                    let u = (low-z).max(0);
                    let rem = sq((D-534884*u)/563915)-sq(high-u)-(sq(d)+1)/2;
                    if rem>0 { mx = mx.max(380000*u/S+rt(rem)); }
                }
                if low>=287500 {
                    let rem=sq((D-534884*287500)/563915)-sq(high-287500)-(sq(d)+1)/2;
                    if rem>0 {mx=mx.max(109250+rt(rem));}
                }
                vals[j] = mx;
            }
            h = h.max(vals[if self.c_control {1}else{0}]);
        }
        if h>f { return false; }
        self.h = h;
        self.up = f;
        true
    }

    fn size(self) -> (Z,usize) {
        (0..3).map(|i| ((self.hi[i]-self.lo[i])*[3,2,2][i],i)).max().unwrap()
    }
}

// Applies only to the mixed case with c on axis 3, i on a controlled axis.
fn separated(x: Reg, y: Reg) -> bool {
    let (x,y)=if x.negative {(y,x)}else{(x,y)};
    let [a,b,c]=x.lo;
    let [aa,bb,cc]=x.hi;
    let [i,_,k]=y.lo;
    let [ii,jj,kk]=y.hi;
    if c<=270000 || x.up>=160000 {return false;}
    if aa*jj+bb*kk>=D+x.h*y.h || bb*ii>=D+x.h*y.h {return false;}
    let eps=rup(2*(B-i*S-380000*y.h));
    let cap=216366*S+ii*S-320000*k-220000*y.h+1073000*eps;
    let w=sq(b-301000).max(sq(bb-301000))+
       (sq(a-cc-16000).max(sq(aa-c-16000))+1)/2+
       sq(x.h-106380).max(sq(x.up-106380));
    251000*534884+(cap+19)/20 + 563915*rup(w)<D
}

fn feasible(x: Reg, y: Reg, kind: i32) -> bool {
    if kind==3 && separated(x,y) {return false;}
    let [a,b,c] = x.hi;
    let [i,j,k] = y.hi;
    let q = match kind {
        0 | 3 => a*j+b*i+c*k,
        // Axis 3 pairs c of the positive point with i of the negative one.
        4 => if x.negative { a*k+b*i+c*j } else { i*c+j*a+k*b },
        1 => a*j+b*i-x.lo[2]*y.lo[2],
        2 => a*i+b*j-x.lo[2]*y.lo[2],
        _ => unreachable!(),
    };
    if q < D+x.h*y.h { return false; }
    let f = (x.up-y.h).max(y.up-x.h);
    sq(a)+sq(b)+sq(c)+sq(i)+sq(j)+sq(k)+2*q+sq(f) >= S*S
}
fn visit(x: Reg, y: Reg, kind: i32, n: &mut u32) -> bool {
    *n += 1;
    if !feasible(x,y,kind) { return true; }
    let (x,y) = if x.size()>=y.size() { (x,y) } else { (y,x) };
    let (_,i) = x.size();
    if x.hi[i]-x.lo[i]<=1 {
        println!("Undecided pair: {:?} {:?}",x,y);
        return false;
    }
    let mut a = x;
    let mut b = x;
    a.hi[i] = (x.lo[i]+x.hi[i])/2;
    b.lo[i] = a.hi[i];
    (!a.trim() || visit(a,y,kind,n)) && (!b.trim() || visit(b,y,kind,n))
}

pub fn main() {
    // 0,3,4: mixed, arbitrary chosen maxima not opposite on the same axis.
    //   0: c on controlled axis. 3: c on axis 3, i controlled.
    //   4: c and i on axis 3.
    // 1: both negative, chosen maxima not opposite on the same axis.
    // 2: both negative, opposite on one controlled axis.
    for kind in [0,1,2,3,4] {
        let mut x = Reg::root(kind==1||kind==2);
        let mut y = Reg::root(true);
        x.anchor_main=kind==2;
        y.anchor_main=kind==2||kind==3;
        x.c_control=kind==0;
        assert!(x.trim() && y.trim());
        let mut n = 0;
        assert!(visit(x,y,kind,&mut n));
        println!("kind={kind} nodes={n} PASS");
    }
}

}

fn main() {
    constants();
    i06::main();
    i07::main();
}

