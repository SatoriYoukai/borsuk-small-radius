//! Noncritical mixed chord, r=.319 and p=.38, nonnegative heights.
type Z = i64;
const S: Z = 1_000_000;
const R: Z = 319000 * S; // r times S^2
const D: Z = 181000 * S; // d times S^2
const B: Z = 534884 * S; // upper bound for B times S^2
const L: Z = 216301 * S; // upper bound for q times S^2


fn constants(){
 let s=i128::from(S);
 let sq=|x:i128| x*x;
 let r=319000_i128;
 let d=181000_i128;
 assert!(r+d==s/2 && s/4<r && 2*r+s/4<s);
 assert!(sq(564801)>r*s && 4*sq(534884)>s*s+sq(380000));
 assert!(sq(d)>102699*r && sq(r)-sq(d)<216301*r);
 assert!((sq(r)-sq(d))*s<2*sq(328863)*r);
 assert!(sq(149043)*sq(r)<sq(d)*(r-s/4)*s);
 assert!(3*sq(303315)<4*(r-s/4)*s && 4*(r-s/4)*s<3*sq(303316));
 assert!(4*(r-s/4)*s<sq(525358));
 assert!(2*d==362000 && 3*s/4-r==431000);
 
 println!("constants PASS");
}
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
    negative: bool,
}

impl Reg {
    fn root(negative: bool) -> Self {
        Reg {
            lo: [0; 3], hi: [564801, 328863, 328863],
            h: 0, up: 500000, negative,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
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
        if rup(m) <= 149043 {
            h = h.max(362000-(525358*rup(m)+S-1)/S);
        }
        if self.negative && aa<b+c {
            h=h.max(431000.min(362000+303315*(b+c-aa)/S));
        }
        if !self.negative && c>270000 {h=h.max(160000);} let anchor=a;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        self.h = h;
        self.up = f;
        true
    }

    fn size(self) -> (Z,usize) {
        (0..3).map(|i| ((self.hi[i]-self.lo[i])*[3,2,2][i],i)).max().unwrap()
    }
}



// Absolute horizontal coordinates in decreasing order.
// Check the envelope and the three strict inequalities in (3).
fn good(x:Reg,y:Reg)->bool{
 let [a,_,c]=x.lo;
 let [i,j,k]=y.lo;
 let [aa,bb,cc]=x.hi;
 let [ii,jj,kk]=y.hi;
 let d=D+x.h*y.h;
 a>355000 && aa<490000 && x.h>135000 && x.up<205000 &&
 bb<300000 && bb-c<40000 && c>140000 &&
 i>360000 && j>90000 && jj<260000 && kk<220000 &&
 y.h>295000 && y.up<360000 && i>jj+kk+10000 && ii-j-k<240000 &&
 aa*jj+bb*ii+cc*kk<d && bb*(jj+kk)<d && aa*ii<d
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
 // If h-g cannot reach t, the required vertical separation is g-h >= t.
    let [a,b,c]=x.hi;
    let [i,j,k]=y.hi;
    let t=rt(S*S-sq(a+i)-sq(b+j)-sq(c+k));
    if x.up-y.h<t { x.up=x.up.min(y.up-t); y.h=y.h.max(x.h+t); }
    if x.up<x.h || y.up<y.h || !feasible(x,y) || good(x,y) {return true;}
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
fn main(){
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

 constants();
    
    let mut x=Reg::root(false);
    let mut y=Reg::root(true);
    assert!(x.trim()&&y.trim());
    let mut n=0;
    assert!(visit(x,y,&mut n));
    println!("nodes={} PASS",n)
}
