//! Controlled mixed conflicts and the support points of the tilted strips.

type Z = i64;
const S: Z = 1_000_000;
const R: Z = 318000 * S; // r times S^2
const D: Z = 182000 * S; // d times S^2
const B: Z = 534884 * S; // upper bound for B times S^2
const L: Z = 213837 * S; // upper bound for q times S^2


fn constants() {
    let s=i128::from(S);
    let sq=|x:i128| x*x;
    let r=318000_i128;
    let d=182000_i128;
    assert!(r+d==s/2 && s/4<r && 2*r+s/4<s);
    assert!(sq(563915)>r*s && 4*sq(534884)>s*s+sq(380000));
    assert!(sq(d)>104163*r && sq(r)-sq(d)<213837*r);
    assert!(213837*s<2*sq(326984));
    assert!(sq(149244)*sq(r)<sq(d)*(r-s/4)*s);
    assert!(3*sq(301109)<4*(r-s/4)*s && 4*(r-s/4)*s<sq(521537));
    assert!(2*d==364000 && 3*s/4-r==432000);
    assert!(534884*326984_i128<d*s);
    assert!(sq(116044)>sq(100000)+sq(21000)+sq(55000));
    assert!(sq(1073000)>s*s+sq(320000)+sq(220000));
    assert!(sq(916400)*s*s>sq(856634)*(s*s+sq(380000)));
    assert!(sq(250000)<3*sq(149244));
    let at=4*sq(502000)*(r-s/4);
    assert!(3*sq(151156)*s<at && at<3*sq(151157)*s);
    assert!(38*251000/100+11000==106380 && 38*24000/100==9120);
    for (w,c) in [(100,1001),(115,1040),(120,1054)] {
        assert!(4*sq(c)>3_000_000+100*sq(w));
    }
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
            lo: [0; 3], hi: [563915, 326984, 326984],
            h: 45000, up: 500000, negative,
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

        let mut h = self.h.max(rt(104163*S-m))
            .max(rt(S*S+R-w-2*563915*rup(S*S-q)));
        if rup(m) <= 149244 {
            h = h.max(364000-(521537*rup(m)+S-1)/S);
        }
        if self.negative && aa<b+c {
            h=h.max(432000.min(364000+301109*(b+c-aa)/S));
        }
        let anchor = a;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        // Bound -X.V when the chosen target witness is replaced.
        let t=aa+bb-c;
        let alt = 563915*rup((sq(t)+2)/3+sq(f))
           +(16000*((3*aa-t).abs()+(3*bb-t).abs())+2)/3;
        let active = (f<200000 && bb-c<26000) || (f<340000 && bb-c<10000) || bb-c<2000;
        if !self.negative && ((c>270000 && f<160000) || (c>0 && active && alt<D)) {
            // At least one of the two secondary axes is controlled.
            let mut vals = [0; 2];
            for (j, (low, high, d)) in [(b,bb,aa-c),(c,cc,aa-b)].into_iter().enumerate() {
                let mut mx = h;
                for z in [0,10000,20000,30000,40000,50000,70000,90000,130000,180000,210000] {
                    let u = (low-z).max(0);
                    let rem = sq((D-534884*u)/563915)-sq(high-u)-(sq(d)+1)/2;
                    if rem>0 { mx = mx.max(380000*u/S+rt(rem)); }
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


// Simultaneously handle both nonprincipal coordinates of X.
fn l1(x: Reg, wt: Z, cut: Z) -> bool {
    let [a,_,c] = x.lo;
    let [aa,bb,_] = x.hi;
    if c<100000 || x.h<100000 {return false;}
    for t in [50000,70000,30000,90000,10000] {
        let w = (sq(a-bb-2*t).max(sq(aa-c-2*t))+1)/2 + sq(bb-t) + sq(x.up-wt*t/100).max(sq(x.h-wt*t/100));
        if t*cut+563915*rup(w)<D { return true; }
    }
    false
}

fn good(x: Reg,y:Reg) -> bool {
    let [a,_,c] = x.lo;
    let [i,_,k] = y.lo;
    a>x.hi[1] && i>y.hi[1] && x.up<200000 && x.hi[1]<300000 && x.hi[1]-c<26000 && 
    x.hi[1]*(y.hi[1]+y.hi[2])<D+x.h*y.h && x.hi[0]*y.hi[0]<D+x.h*y.h &&
    (100*(a+i)+21*(c+k)+55*(x.h+y.h)>116044000) && l1(x,115,1040000) && l1(x,120,1054000) && l1(x,100,1001000)
}
// Special case: c>.27, h<.16. First test the third-axis case,
// then use a pair of support points if the common main axis is controlled.
fn anchor(x: Reg, y:Reg) -> bool {
    let [a,b,c]=x.lo;
    let [aa,bb,cc]=x.hi;
    let [i,_,k]=y.lo;
    let [ii,jj,kk]=y.hi;
    if c<=270000 || x.up>=160000 || i<=jj ||
       bb*(jj+kk)>=D+x.h*y.h || aa*ii>=D+x.h*y.h {return false;}
    // For main axis 3 the small coordinate is controlled.
    let mut no_c_witness=false;
    for t in [0,50000,100000,150000,200000,250000,290000] {
        let w = (sq(aa-b)+1)/2 + sq((cc-t).max(0)) + sq((x.up-38*t/100).max(0));
        if 534884*t+563915*rup(w)<D {no_c_witness=true; break;}
    }
    if !no_c_witness {return false;}
    let mut gap = B-i*S-380000*y.h;
    if i>=jj+kk && ii-y.lo[1]-k<=250000 {
        // mu=.502, nu=.024
        let rem = sq(aa+151157-24000)+sq((bb-151156).max(0))+sq((cc-151156).max(0))+sq((502000-x.h-9120).max(0));
        let slack=563915*rup(rem) + 24000*534884 - 2004000*182000;
        if slack<0 {return true;}
        gap=gap.min((slack*S+23999)/24000);
    }
    if gap < 0 {return true;}
    // gap bounds .534884-i-.38g from above. Square root rounded up.
    let lag = rup(gap*S/534884);
    let val = 1073000*(S+lag)+(ii-856634)*S-320000*k-220000*y.h;
    let loss = sq(a-301000).max(sq(aa-301000))+
        (sq(b-cc-16000).max(sq(bb-c-16000))+1)/2+
        sq(x.h-106380).max(sq(x.up-106380));
    assert!(val>=0);
    251000*534884 + (val+19)/20 + 563915*rup(loss)<D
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

fn visit(x: Reg, y: Reg, n: &mut u32) -> bool {
    *n += 1;
    if !feasible(x,y) || good(x,y) || anchor(x,y) {return true;}
    let first = if x.lo[2]>270000 && x.up<160000 {x.size().0*16>=y.size().0} else {x.size()>=y.size()};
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
    constants();
    let mut x=Reg::root(false);
    let mut y=Reg::root(true);
    assert!(x.trim()&&y.trim());
    let mut n=0;
    assert!(visit(x,y,&mut n));
    println!("nodes={} PASS",n)
}
