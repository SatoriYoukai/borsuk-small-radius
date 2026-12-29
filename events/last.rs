//! A single mixed conflict and the two-witness estimate.
//! S scales lengths and S^2 scales squares. Table entries are scaled by 1000.
type Z = i128;
const S: Z = 1_000_000;
const R: Z = 318000 * S;
const D: Z = 182000 * S;
const B: Z = 534884 * S;
const L: Z = 213838 * S;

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
}

impl Reg {
    fn root() -> Self {
        Reg {
            lo: [0; 3], hi: [563915, 326984, 326984],
            h: 45000, up: 500000,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        self.hi[0] = self.hi[0].min(653968-self.lo[1]);
        self.hi[1] = self.hi[1].min(653968-self.lo[0]);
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
        if a-bb>=2*cc {h=h.max(25*b/29);}
        let anchor = b;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        if c>90000 {
            for t in [40000,80000,120000,160000,200000,240000] {
                let rem=sq((D-534884*t)/563915)-cmax(aa-b, cc-t);
                if rem>0 {h=h.max(38*t/100+rt(rem));}
            }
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

#[derive(Clone,Copy,Debug)]
struct Neg {
    i: Z, ii: Z, w: Z, ww: Z, g: Z, gg: Z,
    m: Z, // Lower bound on 10 M S^2.
}
impl Neg {
    fn trim(&mut self)->bool {
        self.i=self.i.max(self.w/2); self.ww=self.ww.min(2*self.ii);
        let i=self.i;let ii=self.ii;let w=self.w;let ww=self.ww;
        if i>ii || w>ww{return false;}
        let s=ii-w;
        let q=R-sq(i)-sq(w)/2;
        let gg=rup(q);
        let mut g=45000.max(rt(104163*S-(sq(s.max(0))+2)/3));
        if s<0 {g=g.max(432000.min(364000+301109*(-s)/S));}
        else if s<=258000 {g=g.max(364000-(301110*s+S-1)/S);}
        let support=psi(s,gg);
        let delta=(q-sq(g)).min(2*(support-D));
        if g>gg || delta<0{return false;}
        self.g=g;self.gg=gg;self.m=10*i*S-9*delta;
        true
    }
    fn size(self)->Z {((self.ii-self.i)*3).max((self.ww-self.w)*2)}
}

// A box in (a,b,c,i,w) with induced height intervals. A double letter
// denotes an upper endpoint. dot bounds twice the negated horizontal product.
fn visit(x: Reg, y:Neg,n:&mut u64)->bool {
    *n+=1;
    assert!(*n<30_000_000);
    let [a,_,_]=x.lo;
    let [aa,bb,cc]=x.hi;
    let h=x.h;
    if a+y.i>S {return true;}
    // eta bounds j-k.
    let ny=2*(R-sq(y.i)-sq(y.g))-sq(y.w);
    let eta=y.ww.min(2*y.ii-y.w).min(rup(ny));
    let dot=2*aa*y.ii+(bb+cc)*y.ww+(bb-cc)*eta;
    if dot<2*D+2*h*y.g {return true;}
    let gap=sq(x.up-y.g).max(sq(y.gg-x.h));
    if sq(aa)+sq(bb)+sq(cc)+R-sq(y.g)+dot+gap<S*S {return true;}
    if sq(aa)+sq(bb)+sq(cc)+sq(x.up)+dot-2*h*y.g<2*D+R {return true;}
    let hsum=sq(aa)+sq(bb)+sq(cc)+sq(y.ii)+(sq(y.ww)+sq(eta)+1)/2+dot;
    if hsum+gap<S*S {return true;}
    let gm=rt(S*S-hsum);
    let gmin=if x.up-y.g<gm {y.g.max(x.h+gm)} else {y.g};
    if gmin>y.gg || dot<2*D+2*h*gmin {return true;}
    let my=y.m.max(10*y.i*S-9*(dot-2*h*gmin-2*D)).max(10*y.i*S-9*(R-sq(y.i)-sq(y.w)/2-sq(gmin)));
    if 9*a+14*h>=5*S && 9*aa-14*h<=5*S {
        if bb<=h {return true;}
        // Only b>h remains. A previously matched row can lower hmax:
        // either b <= tau*h is already covered, or h < b/tau.
        let mut hmax=x.up.min(bb).min((dot-2*D+2*gmin-1)/(2*gmin));
        if x.up-y.g<gm {hmax=hmax.min(y.gg-gm);}
        if my>=4950000*S && 10*bb<=17*h {return true;}
        if my>=5300000*S && bb<=2*h {return true;}
        for [t,l,_,_,k,_,_] in TABLE {
            if my<l*10000*S || (k>1000 && 1000*a<k*hmax) {continue;}
            if 1000*bb<=t*h || a-bb>=2*cc {return true;}
            hmax=hmax.min((1000*bb+t-1)/t);
        }
    }
    let (size,axis)=x.size();
    if size.max(y.size())<=3 {println!("undecided x={x:?} y={y:?} n={n}");return false;}
    if size>=y.size() {
        let mut l=x;let mut r=x;
        l.hi[axis]=(x.lo[axis]+x.hi[axis])/2;r.lo[axis]=l.hi[axis];
        (!l.trim()||visit(l,y,n))&&(!r.trim()||visit(r,y,n))
    } else {
        let mut l=y;let mut r=y;
        if 3*(y.ii-y.i)>2*(y.ww-y.w) {l.ii=(y.ii+y.i)/2;r.i=l.ii;}
        else {l.ww=(y.ww+y.w)/2;r.w=l.ww;}
        (!l.trim()||visit(x,l,n))&&(!r.trim()||visit(x,r,n))
    }
}

// All tests concern rational constants. Here Q is the squared-length scale.
fn constants() {
    let s = S;
    let q = s*s;
    let r = R;
    let d = D;
    let b = B;
    let l = L;
    assert_eq!(r,318000*s);
    assert_eq!(d,q/2-r);
    assert_eq!(b,534884*s);
    assert!(563915_i128.pow(2)>r);
    assert!(4*b*b>(q+380000_i128.pow(2))*q);
    assert!(4*r*(q-l)<q*q); // 1-1/(4r) < l
    assert!(4*r*(2*q-653968_i128.pow(2))<2*q*q);
    assert!(2*326984==653968);
    assert!(d*d>104163*s*r);
    assert!(4*(r-q/4)<521537_i128.pow(2));
    assert!(d*d*(r-q/4)>r*r*149244_i128.pow(2));
    assert!(4*(r-q/4)>3*301109_i128.pow(2));
    assert_eq!(2*d,364000*s);
    assert_eq!(3*q/4-r,432000*s);
    assert!(d*s>b*240000);
    assert!(4*(r-q/4)<3*301110_i128.pow(2));
    assert!(258000_i128.pow(2)<3*149244_i128.pow(2));
    assert!(564000_i128.pow(2)>r && 3*720000_i128.pow(2)>4*r);
}


// Rows (tau, L, W, E, kappa, lambda, beta), each scaled by 1000.
const TABLE:[[Z;7];32]=[
    [1160, 320, 360, 56, 1000, 1200, 315],
    [1160, 360, 455, 41, 1000, 1750, 350],
    [1300, 360, 397, 89, 1900, 2625, 350],
    [1300, 397, 460, 62, 1900, 1750, 350],
    [1400, 397, 407, 93, 1900, 2625, 350],
    [1400, 407, 465, 83, 1900, 1750, 350],
    [1440, 407, 438, 94, 1900, 2187, 370],
    [1440, 438, 470, 54, 1900, 1750, 370],
    [1470, 411, 414, 99, 2160, 2625, 380],
    [1500, 414, 417, 104, 2160, 2406, 390],
    [1520, 417, 420, 105, 2160, 2406, 400],
    [1540, 420, 422, 107, 2160, 2406, 410],
    [1550, 422, 423, 107, 2160, 2351, 410],
    [1555, 423, 425, 107, 2160, 2337, 410],
    [1560, 425, 426, 105, 2160, 2406, 420],
    [1565, 426, 427, 105, 2160, 2351, 420],
    [1570, 427, 428, 105, 2160, 2406, 430],
    [1575, 428, 430, 104, 2160, 2351, 430],
    [1580, 430, 431, 103, 2160, 2323, 430],
    [1585, 431, 433, 102, 2160, 2351, 440],
    [1590, 433, 435, 100, 2160, 2296, 440],
    [1595, 435, 437, 98, 2160, 2296, 440],
    [1600, 437, 439, 96, 2160, 2241, 440],
    [1605, 439, 442, 94, 2160, 2187, 440],
    [1610, 442, 446, 91, 2160, 2077, 440],
    [1620, 446, 451, 87, 2160, 1968, 440],
    [1640, 451, 456, 84, 1900, 1859, 440],
    [1660, 456, 460, 81, 1900, 1750, 440],
    [1680, 460, 466, 80, 1900, 1585, 440],
    [1700, 466, 470, 75, 1900, 1421, 440],
    [1700, 470, 483, 69, 1900, 1312, 440],
    [1700, 483, 495, 47, 1900, 875, 440]
];
const TAILS: [(Z,Z);7]=[(1000,0),(1160,455),(1300,460),(1400,465),(1440,470),(1700,495),(2000,530)];
const Q:Z=S*S;
const P:Z=D;
const DD:Z=R-Q/4;
// Global support for (q,rho) and the nonnegative part of the height coefficient.
fn psi(q:Z,h:Z)->Z {
    let h=h.max(0);
    if q<=0 || q*q*Q<=12*DD*h*h {
        let c= (DD/3).isqrt()+if q>0 {1} else {0};
        h*(S/2)+(q*c).max(-DD/2)
    } else {
        (R*(3*h*h+q*q)/3).isqrt()+1
    }
}

// On each closed witness-height interval retain the signed height term.
fn local(q:Z,h:Z,lo:Z,hi:Z)->Z {
    if hi==0 {return psi(q,h);}
    if q>0 && h>=0 {
        let t=3*R*h*h;
        let d=3*h*h+q*q;
        if lo*lo*d<=t && t<=hi*hi*d {return psi(q,h);}
    }
    [lo,hi].into_iter().map(|x|{
        let r=R-x*x;
        let d=(r/3).isqrt()+if q>0{1}else{0};
        h*x+(q*d).max(-(r/2))
    }).max().unwrap()
}
// Check one tail or one projection row over the entire negative endpoint box.
fn check(row:[Z;7],lo:[Z;3],hi:[Z;3],n:&mut u64)->bool {
    *n+=1;
    assert!(*n<500000);
    let [mut i,w,g]=lo;
    let [ii,mut ww,mut gg]=hi;
    i=i.max(w/2);
    ww=ww.min(2*ii);
    let v=R-i*i-w*w/2;
    if i>ii || w>ww || v<g*g {return true;}
    gg=gg.min(v.isqrt()+1);
    let eta=ww.min(2*ii-w).min((2*(v-g*g)).isqrt()+1);
    let lower=(R-ii*ii-ww*ww-gg*gg).max(0);
    let mut upper=(v-g*g).min(2*(psi(ii-w,gg)-P));
    if upper<lower {return true;}
    let [t,l,u,e,k,z,b]=row;
    let beta=b*(S/1000);
    let c=((Q+2*beta*beta)/4).isqrt()+1;
    if t!=1000 {
        if ii<l*1000 {return true;}
        upper=upper.min(((ii-l*1000)*10*S+8)/9);
        if upper<lower {return true;}
    }
    // cp is a lower bound on 1000 S^2 kappa (M-W)_+.
    let cp=k*((i-u*1000)*S-(9*upper+9)/10).max(0);
    let bound=(t*ww-1000*g)*S+1400*upper-cp;
    if z==0 {
        if bound<0 {return true;}
    } else if bound<e*Q {
        if bound < -e*Q {return true;}
        if 1400*upper-1000*g*S < -110*Q {
            if project(row,i,ii,w,ww,g,gg,eta,lower,upper,cp,beta,c) {return true;}
        }
    }
    let lo=[i,w,g]; let hi=[ii,ww,gg]; 
    let widths=[10*(ii-i),10*(ww-w),9*(gg-g)];
    let p=(0..3).max_by_key(|&j| widths[j]).unwrap();
    let mid=(lo[p]+hi[p])/2;
    if mid<=lo[p] {println!("undecided {row:?} {lo:?} {hi:?}");return false;}
    let mut left=hi;let mut right=lo;
    left[p]=mid;right[p]=mid;
    check(row,lo,left,n) && check(row,right,hi,n)
}


// v=[0,.5] first, with v1==0 denoting use of the unrestricted upper bound.
// If that fails, every interval in WINDOWS must pass for some positive alpha.
const WINDOWS:[Z;8]=[0,300000,350000,380000,410000,440000,470000,500000];
fn project(
    row: [Z;7], i: Z, ii: Z, w: Z, ww: Z, g: Z, gg: Z,
    eta: Z, lower: Z, upper: Z, cp: Z, beta: Z, c: Z
) -> bool {
  let [t,_,_,_,_,z,_]=row;
  let supported=|v0:Z,v1:Z|{
    for a in [
        g, gg, (g+gg)/2, 300000, 250000, 350000, 200000, 400000,
        50000, 80000, 100000, 120000, 140000, 160000, 180000,
        220000, 240000, 260000, 280000, 320000, 340000, 360000,
        380000, 420000, 440000, 480000, 520000, 600000, 750000
    ] {
        let q=(ii-w-2*beta*a/S).max(eta-i);
        let cf=2800*a-z*S;
        let mx=[g,gg].into_iter().map(|h| z*(local(q,h-a,v0,v1)-P)-1000*a*h).max().unwrap();
        if 2*S*(a*(t*ww+z*c)+mx)+cf*(if cf>=0 {upper} else {lower})<2*a*cp {return true;}
    }
    false
  };
  supported(0,0) || WINDOWS.windows(2).all(|v|supported(v[0],v[1]))
}

fn check_row(row:[Z;7])->u64{
    let mut n=0;
    assert!(check(row,[0,0,45000],[564000,720000,500000],&mut n));
    n
}

fn main(){
    constants();
    let mut x = Reg::root();
    let mut y=Neg{i:0,ii:564000,w:0,ww:720000,g:0,gg:0,m:0};
    assert!(x.trim() && y.trim());
    let mut n = 0;
    assert!(visit(x,y,&mut n));
    println!("mixed {n}");
    assert!(TAILS.contains(&(1000,0)) && TAILS.contains(&(1700,495)) && TAILS.contains(&(2000,530)));
    for (t,l) in TAILS {
        println!("tail {t} {l} {}",check_row([t,l,0,0,0,0,0]));
    }
    for (p,row) in TABLE.into_iter().enumerate() {
        let [t,l,w,e,k,z,b]=row;
        assert!(t>=1160 && l<w && 0<e && e<=110 && k>=1000 && z>0 && b>0);
        // For M>W we can pass to a tail or to the next row.
        if !TAILS.contains(&(t,w)) {
            let [tt,ll,_,_,kk,_,_]=TABLE[p+1];
            assert!(tt>=t && ll==w && kk<=k);
        }
        println!("row {t} {l} {}",check_row(row));
    }
    println!("PASS");
}
