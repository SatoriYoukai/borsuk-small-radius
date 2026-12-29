//! Common product bounds for third-axis chords.
// Lengths and ratios use S, squared quantities use S^2.
// Compile with "-C overflow-checks=yes".
type I = i64;
const S: I = 1_000_000;
const R: I = 319000*S;
const D: I = 181000*S;
const L: I = 216301*S;
const B: I = 534884*S;
const H: I = 45000;
const P: I = 380000;

fn sq(x: I) -> I { x*x }
fn root(x: I) -> I { x.max(0).isqrt() }

#[derive(Clone, Copy, Debug)]
enum Row { Base, Wide, MidSign, MidCap, High, HighSign, HighCap }

#[derive(Clone, Copy, Debug)]
struct Cell {
    row:Row,
    second:bool,
    l: [I;3],
    u: [I;3],
    s: I,
    h: I,
    delta: I,
}

impl Cell {
    fn new(s: I,second: bool,row:Row) -> Self {
        Self { row,second,l: [0;3], u: [570000,336000,336000], s, h: 0, delta: 0 }
    }

    // For a negative point store a,(b+c)/2,(b-c)/2 in place of a,b,c.
    fn sqnorm(&self,upper:bool) -> I {
        let [a,b,c]=if upper {self.u} else {self.l};
        sq(a)+(if self.s>0 {1} else {2})*(sq(b)+sq(c))
    }
    fn trim(&mut self) -> bool {
        for j in (0..2).rev() { self.l[j] = self.l[j].max(self.l[j+1]); }
        for j in 1..3 { self.u[j] = self.u[j].min(self.u[j-1]); }
        if (0..3).any(|j| self.l[j] > self.u[j]) { return false }
        let [a,b,c] = self.l;
        let [aa,bb,cc] = self.u;
        match self.row {
            Row::Wide if bb-c<80000 => return false,
            Row::MidSign|Row::MidCap if !self.second && b-cc>80000 => return false,
            Row::High|Row::HighSign|Row::HighCap if !self.second && aa<498000 => return false,
            _=>{}
        }
        let bmin=if self.s>0 {b} else {b+c};
        if bmin>aa {return false}
        let v = self.sqnorm(false);
        if v > R { return false }

        let m = if self.s > 0 {
            if aa-b >= 2*cc { (sq(aa-b+cc)+2)/3 } else { (sq(aa-b)+1)/2+sq(cc) }
        } else {
            (sq((aa-2*b).max(0))+2)/3
        };
        let m = m.min(108151*S);
        let q = (v-m).max(sq(a+bmin)/2 + if self.s>0 { sq((a-bb-2*cc).max(0))/6 } else { 0 });
        if q > L { return false }

        let mut h = H.max(root(102699*S-m));
        let w = self.sqnorm(true);
        h = h.max(root(S*S+R-w-1129602*(root(S*S-q)+1)));
        if self.s > 0 {
            for tt in [10000,20000,30000,40000,45000,50000,60000,70000,80000,100000,120000,150000,200000,250000,280000,300000,310000,320000,330000] {
                if a >= 515000 { break; }
                let th = (D-B/S*tt)/564801;
                let j = (sq(aa-b)+1)/2+sq((cc-tt).max(tt-c));
                if th > 0 && sq(th) > j { h = h.max(P*tt/S+root(sq(th)-j)); }
            }
            if a-bb >= 2*cc {
                h = h.max(root(sq(b)-5452*S));
                h=h.max(1000*b/1241)
                    .max(60000.min(1000*b/1030)).max(65000.min(1000*b/1125))
                    .max(70000.min(1000*b/1182)).max(75000.min(1000*b/1215))
                    .max(81000.min(1000*b/1235));
            }
        }

        if self.second && matches!(self.row,Row::MidCap|Row::HighCap) {
            // Original-witness cap t+alpha(v+w)<=cap. No primary term.
            let high=matches!(self.row,Row::HighCap);
            let cap=if high {521585} else {574457};
            for z in [20000,40000,60000,80000,100000,120000,150000,180000,200000,220000,240000,260000,280000,300000,320000,345000,350000,360000,370000,380000,390000,400000] {
                if !high && z>320000 { break }
                let dz=D-cap*z;
                let p=if high {21*z/100} else {40*z/100};
                let e=aa-b+cc-2*p;
                let f=bb+cc-a;
                let k=(-e).min(-f);
                if k>0 {
                    let d1=750000-R/S+z-2*((z*cap+S-1)/S);
                    let d2=z+2*dz.div_euclid(S)+303000*k/S;
                    if d2>z { h=h.max(d1.min(d2)); }
                }
                if dz<=0 {continue}
                let proj=if a-bb+p>=2*cc && a-bb>=cc {
                    (sq(e.max(0))+2)/3
                } else if f>0 && 3*e<= -f && 3*(-a-b-c)<= -f {
                    (sq(f)+2)/3
                } else {
                    (sq((aa-b-p).max(p+bb-a))+1)/2+sq((cc-p).max(p-c))
                };
                let rem=sq(dz/564801)-proj;
                if rem>0 {h=h.max(z+root(rem));}
                let upper=root(proj)+1;
                if upper*(R/S)<=(dz/S)*260700 {
                    h=h.max(z+2*(dz/S)-(525358*upper+S-1)/S);
                }
            }
        }
        let j = root(m)+1;
        if j <= 149043 { h = h.max(362000-(525358*j+S-1)/S); }
        if self.s < 0 && 2*b > aa {
            h = h.max((750000-R/S).min(2*D/S+303315*(2*b-aa)/S));
        }
        if sq(h) > R-v || bmin*S+P*h > B { return false }
        self.h = h;
        self.delta = R-v-sq(h);
        true
    }
}

// For PN use upper D and lower E, and reverse them in NN.
fn basic(y: Cell, pn: bool) -> (I,I) {
    let (m,n)=if pn {(y.u,y.l)} else {(y.l,y.u)};
    let d=if m[0]<=495000 && n[0]>=370000 && m[2]<=55000 && n[1]>=78000 {815000}
        else if m[0]<=495000 && n[0]>=365000 && m[2]<=81000 && n[1]>=86000 {852000}
        else if m[0]<=500000 && n[0]>=370000 && n[1]>=78000 {916000}
        else if m[0]<=500000 && n[0]>=300000 && n[1]>=130000 && m[2]<=100000 {944000}
        else if m[0]<=370000 && n[1]>=140000 {964000}
        else if m[0]>535000 {S} else {975000};
    let e=if m[0]<=505000 && n[0]>=370000 && n[1]>=85000 {1046000}
        else if m[0]<=505000 && n[1]>=125000 && m[2]<=80000 {1046000}
        else if m[0]<=505000 && n[1]>=120000 {1031000}
        else if m[0]<=505000 {1020000}
        else if m[0]<=535000 {1001000}
        else {991000};
    (d,e)
}

// Outward corrections for the two product tests.
fn corrections(x:Cell,y:Cell)->(I,I){
    if y.s>0 {
        return match x.row {
            Row::Base=>(-14500,-6900),
            Row::Wide=>(29000,36000),
            Row::MidSign|Row::MidCap=>(7200,14600),
            Row::High=>(-8500,-6900),
            Row::HighSign|Row::HighCap=>(7000,8500),
        }
    }
    let (dy,ey)=basic(y,x.s>0);
    if x.s>0 {return (dy-S,S-ey)}
    let (dx,ex)=basic(x,false);
    ((ex*ey+985499)/985500-S,S-dx*dy/1006900)
}

fn settled(first: Cell,second: Cell) -> bool {
    let (x,y)=if first.second {(second,first)} else {(first,second)};
    let [a,b,c]=x.u;
    let [v,w,z]=y.u;
    let h=x.h*y.h;
    let t=match (x.s,y.s) {
        (1,1) if matches!(x.row,Row::MidSign|Row::HighSign)=>(b-x.l[2])*z,
        (1,1)=>b*w-x.l[2]*y.l[2],
        (1,-1)=>(b+c)*w+(b-c)*z,
        (-1,-1)=>2*(b*z+c*w),
        _=>unreachable!()
    };
    let mut need=0;
    if matches!(x.row,Row::Wide|Row::MidSign|Row::MidCap) {
        let nx=(x.l[0]-510000).max(0)*(2*D/510000);
        let ny=(y.l[0]-510000).max(0)*(2*D/510000);
        if nx>x.delta || ny>y.delta {return true}
        need=nx+ny;
    }
    let sx = x.sqnorm(false);
    let sy = y.sqnorm(false);
    let ux = x.sqnorm(true);
    let uy = y.sqnorm(true);
    let dist = sq((root(R-sx)+1-y.h).max(root(R-sy)+1-x.h));
    let d = D.max((S*S-ux-uy-dist)/2-h);
    let f = a*v+t-h;
    let (ep,ec)=corrections(x,y);
    // Retain potential failures of either the same-side or opposite-side test.
    let q = h-t;
    let p = (x.delta as i128*y.delta as i128/(4*D) as i128) as i64+1;
    let dv = (x.delta+y.delta+1)/2;
    if f >= d.max(D+need/2) && q <= p+ep*(D/S)+ep.max(0)*((dv+p+S-1)/S)
        && x.l[0]*y.l[0] <= ((D+dv+p+S-1)/S)*(S+ep) {
        return false
    }

    let cut = (D/S)*(S-ec);
    if a*v >= cut+(S-ec)*(need/(2*S)) && x.l[0]*y.l[0] <= D+dv-q {
        let ad = (a*v/(S-ec)+1)*S-D;
        let maxdel = dv.min(ad);
        let nt = (2*R-ux-uy-2*maxdel).max(0);
        let eh = |h:I| h*root(nt-sq(h));
        let qq = q.max(eh(x.h).min(eh(y.h))-t);
        if qq <= ec*(D/S)+ec.max(0)*((maxdel+S-1)/S) { return false }
    }
    true
}

fn count(x: Cell,y: Cell) -> u64 {
    if settled(x,y) { return 1 }
    let width = |q:Cell,i:usize| (q.u[i]-q.l[i])*[3,2,2][i];
    let axis = |q:Cell| (0..3).max_by_key(|&i| width(q,i)).unwrap();
    let (mut u,v) = if width(y,axis(y)) > width(x,axis(x)) { (y,x) } else { (x,y) };
    let i = axis(u);
    assert!(u.u[i]-u.l[i]>1, "inconclusive {:?} {:?}",u,v);
    let mut b = u;
    b.l[i] = (u.l[i]+u.u[i])/2;
    u.u[i] = b.l[i];
    let mut n = 1;
    if u.trim() { n += count(u,v) }
    if b.trim() { n += count(b,v) }
    n
}

// Verify all rounded constants by squaring or cross multiplication.
// Small r,d below are in units of 1/S, unlike R,D above.
fn constants() {
    assert_eq!((R,D,H,P,B), (319000*S,181000*S,45000,380000,534884*S));
    assert_eq!(R+D, S*S/2);
    let (r,d)=(R/S,D/S);
    assert!(R < sq(564801) && 2*564801 == 1129602);
    assert!(S*S + sq(P) < 4*sq(B/S));
    assert!(sq(d) > r*102699 && (r-102699)*S == L);
    assert!(L <= 2*108151*S && L < 2*sq(336000));
    assert!(2*5452*r > sq(r)-3*sq(d));
    assert!(2*L < sq(657725));
    let u = r - S/4;
    assert!(sq(149043) as i128 * (sq(r) as i128)
            < sq(d) as i128 * (u as i128) * (S as i128));
    assert!(2*d == 362000 && 4*u*S < sq(525358));
    assert!(3*sq(303315) < 4*u*S);
    assert!((R as i128)*(R as i128)/(4*D) as i128 + 1 < 141000*S as i128);
}

fn main() {
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

    constants();
    assert!(4*sq(521585)>S*S+2*sq(210000));
    assert!(4*sq(574457)>S*S+2*sq(400000));
    assert!(sq(260700)<R-S*S/4 && 303000<303315);
    assert!(510000_i64*985500>498000_i64*1006900);
    assert!(1029000_i64*985500>sq(1006900));
    assert!(964000_i64*1006900<sq(985500));
    assert!(sq(991000)*1006900>sq(S)*985500);
    use Row::*;
    for (row,s,t) in [
        (Base,1,1),(Base,1,-1),(Base,-1,-1),
        (Wide,1,1),(MidSign,1,1),(MidCap,1,1),
        (High,1,1),(HighSign,1,1),(HighCap,1,1)
    ] {
        let mut x=Cell::new(s,false,row);
        let mut y=Cell::new(t,true,row);
        assert!(x.trim() && y.trim());
        let n=count(x,y);
        println!("{row:?} {s} {t} {n} PASS");
    }
}
