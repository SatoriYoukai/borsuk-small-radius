//! Comparing the two sides. S scales lengths and S^2 scales squares.
//! Invoke all four checks separately with arguments basic, A, B and sign.
type I = i64;
const S: I = 1_000_000;
const R: I = 318000*S;
const D: I = 182000*S;
const L: I = 213837*S;
const B: I = 534884*S;
const H: I = 45000;
const P: I = 380000;

fn sq(x: I) -> I { x*x }
fn root(x: I) -> I { x.max(0).isqrt() }

#[derive(Clone, Copy, Debug)]
enum Rule { Basic, A, B, PPsign, PNsign }

#[derive(Clone, Copy, Debug)]
struct Cell {
    rule:Rule,
    second:bool,
    l: [I;3],
    u: [I;3],
    s: I,
    h: I,
    delta: I,
}

impl Cell {
    fn new(s: I,second: bool,rule:Rule) -> Self {
        Self { rule,second,l: [0;3], u: [570000,336000,336000], s, h: 0, delta: 0 }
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
        let bmin=if self.s>0 {b} else {b+c};
        if bmin>aa {return false}
        let v = self.sqnorm(false);
        if v > R { return false }

        let m = if self.s > 0 {
            if aa-b >= 2*cc { (sq(aa-b+cc)+2)/3 } else { (sq(aa-b)+1)/2+sq(cc) }
        } else {
            (sq((aa-2*b).max(0))+2)/3
        };
        let m = m.min(106919*S);
        let q = (v-m).max(sq(a+bmin)/2 + if self.s>0 { sq((a-bb-2*cc).max(0))/6 } else { 0 });
        if q > L { return false }

        let mut h = H.max(root(104163*S-m));
        let w = self.sqnorm(true);
        h = h.max(root(S*S+R-w-1127830*(root(S*S-q)+1)));
        if self.s > 0 {
            for tt in [10000,20000,30000,40000,45000,50000,60000,70000,80000,100000,120000,150000,200000,250000,280000,300000,310000,320000,330000] {
                if a >= 515000 { break; }
                let th = (D-B/S*tt)/563915;
                let j = (sq(aa-b)+1)/2+sq((cc-tt).max(tt-c));
                if th > 0 && sq(th) > j { h = h.max(P*tt/S+root(sq(th)-j)); }
            }
            if a-bb >= 2*cc {
                h = h.max(root(sq(b)-2755*S));
                h = h.max(10*b/11).max(80000.min(100*b/109));
            }
        }

        // Bound t + .4(v+w) for the original witness at the second point.
        if self.second && matches!((self.rule,self.s),(Rule::B,1)|(Rule::A,-1)) {
            let cap=if self.s>0 {546000} else {603000};
            // Extra multiplier rounding (a-b-c)_+/.8 upwards.
            if self.s<0 {
                let lam=(5*(aa-2*b).max(0)+3)/4;
                let dz=D-lam*cap;
                if dz>0 {h=h.max(lam+2*(dz/S));}
            }
            for z in [20000,40000,60000,80000,100000,120000,150000,180000,200000,220000,240000,260000,280000,300000,320000] {
                let dz=D-cap*z;
                if dz<=0 {continue}
                let p=40*z/100;
                let proj=if self.s<0 {
                    (sq((aa-2*b-2*p).max(0))+2)/3
                } else {
                    if a-bb<2*cc {continue}
                    (sq((aa-b+cc-2*p).max(0))+2)/3
                };
                let rem=sq(dz/563915)-proj;
                if rem>0 { h=h.max(z+root(rem)); }
                let upper=root(proj)+1;
                if upper*(R/S)<=(dz/S)*260700 {
                    // derivative estimate (also when a shifted height is negative, by dz > R sqrt(proj))
                    h=h.max(z+2*(dz/S)-(521537*upper+S-1)/S);
                }
            }
        }
        let j = root(m)+1;
        if j <= 149244 { h = h.max(364000-(521537*j+S-1)/S); }
        if self.s < 0 && 2*b > aa {
            h = h.max((750000-R/S).min(2*D/S+301109*(2*b-aa)/S));
        }
        if sq(h) > R-v || bmin*S+P*h > B { return false }
        self.h = h;
        self.delta = R-v-sq(h);
        true
    }
}

// For sigma=-1, enclose gamma by scanning all bins meeting the box.
fn gamma(z: Cell) -> (I,I) {
    let (mut lo,mut hi)=(S,0);
    let base=if matches!(z.rule, Rule::A) {974000} else {950000};
    for (a,b,g) in [(0,394000,S),(394000,407000,base.max(980000)),
                    (407000,450000,base),(450000,459000,base.max(955000)),
                    (459000,465000,base.max(965000)),(465000,470000,base.max(975000)),(470000,600000,990000)] {
        if z.u[0] >= a && z.l[0] <= b { lo=lo.min(g); hi=hi.max(g); }
    }
    assert!(0<lo && lo<=hi && hi<=S);
    (lo,hi)
}

// For sigma=+1, bound k and l from above (PP) or below (PN).
fn weights(z: Cell, upper: bool) -> (I,I) {
    let height=root(R-z.sqnorm(false))+1;
    let hit_low=z.l[0]<515000 && z.u[2]*5>=4*z.h && z.l[1]-z.u[2]<=70000;
    let hit_high=z.u[0]>=515000 && z.u[2]>=30000;
    if upper && !hit_low && !hit_high {return (0,0)}
    if !upper && (
        (z.l[0]<515000 && (z.l[2]*5<4*height || z.u[1]-z.l[2]>70000)) ||
        (z.u[0]>=515000 && z.l[2]<30000)
    ) {return (0,0)}
    let last=if upper {(152*z.u[1]+999)/1000} else {152*z.l[1]/1000};
    let mut eps = [
        (0,355000,11000,25000), (355000,380000,11000,29000),
        (380000,428000,10500,32500), (428000,456000,15000,42000),
        (456000,484000,16000,26500), (484000,515000,14500,16000),
        (515000,600000,last,last)
    ];
    if !matches!(z.rule,Rule::A) {
        eps[0]=(0,355000,14000,18000);
        eps[1]=(355000,380000,39000,52000);
        eps[2]=(380000,428000,47000,73000);
        eps[3]=(428000,456000,26000,69500);
        eps[4]=(456000,484000,21000,55000);
        eps[5]=(484000,515000,17000,20000);
    }
    let mut k = if upper {0} else {S};
    let mut l = k;
    for (a,b,u,v) in eps {
        if z.u[0]>=a && z.l[0]<=b {
            if upper {k=k.max(u); l=l.max(v)}
            else {k=k.min(u); l=l.min(v)}
        }
    }
    let hlim=if upper {z.h} else {height};
    let a=if upper {z.u[0]} else {z.l[0]};
    if a<405000 {l=l.min(68500);}
    if a<368000 {k=k.min(30000);}
    if a<389000 {l=l.min(53000);}
    if hlim>=210000 {l=l.min(40000);}
    if hlim>=240000 {l=l.min(29000);}
    if a<397000 {l=l.min(60500);}
    if a<370000 {l=l.min(29500);}
    if (if upper {z.u[2]} else {z.l[2]})<191000 {l=l.min(30000);}
    assert!(k<S && l<S);
    (k,l)
}

// Upper bounds on the two corrections e,f of the pairing test.
fn basic(y:Cell)->(I,I){
    if y.l[0] <=490000 && y.u[0]>=385000 {(900000,1022000)} else {(971000,1022000)}
}
fn corrections(z: Cell,w: Cell) -> (I,I) {
    if matches!(z.rule,Rule::Basic) {
        let (lo2,hi2)=basic(w);
        if z.s<0 {
            let (lo1,hi1)=basic(z);
            return ((hi1*hi2+S-1)/S-S,S-lo1*lo2/S)
        }
        // PN needs an upper bound on D_Y, unlike NN which needs lower bounds.
        let upper_d=if w.l[0]>=385000 && w.u[0]<=490000 {900000} else {971000};
        return (upper_d-S,S-hi2)
    }

    let (k,l)=if matches!(z.rule,Rule::PNsign) {(0,0)} else {weights(z,w.s>0)};
    if w.s>0 {return (l,k)}
    let (lo,hi)=gamma(w);
    (((S-k)*hi+S-1)/S-S, S-(S+l)*lo/S)
}

fn settled(first: Cell,second: Cell) -> bool {
    let (x,y)=if first.second {(second,first)} else {(first,second)};
    let [a,b,c]=x.u;
    let [v,w,z]=y.u;
    let h=x.h*y.h;
    // Here T is one-sided for the two sign rows.
    let t=match (x.rule,x.s,y.s) {
        (Rule::PPsign,1,1)=>(b-x.l[2])*z,
        (Rule::PNsign,1,-1)=>0,
        (_,1,1)=>b*w-x.l[2]*y.l[2],
        (_,1,-1)=>(b+c)*w+(b-c)*z,
        (_,-1,-1)=>2*(b*z+c*w),
        _=>unreachable!()
    };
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
    if f >= d && q <= p+ep*(D/S)+ep.max(0)*((dv+p+S-1)/S)
        && x.l[0]*y.l[0] <= ((D+dv+p+S-1)/S)*(S+ep) {
        return false
    }

    let cut = (D/S)*(S-ec);
    if a*v >= cut && x.l[0]*y.l[0] <= D+dv-q {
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
    assert_eq!((R,D,H,P,B), (318000*S,182000*S,45000,380000,534884*S));
    assert_eq!(R+D, S*S/2);
    let (r,d)=(R/S,D/S);
    assert!(R < sq(563915) && 2*563915 == 1127830);
    assert!(S*S + sq(P) < 4*sq(B/S));
    assert!(sq(d) > r*104163 && (r-104163)*S == L);
    assert!(L <= 2*106919*S && L < 2*sq(336000));
    assert!(2*2755*r > sq(r)-3*sq(d));
    assert!(2*L < sq(653969));
    assert!(sq(260700)<R-S*S/4);
    assert!(sq(603000+546000)>S*S+2*sq(400000));
    let u = r - S/4;
    assert!(sq(149244) as i128 * (sq(r) as i128)
            < sq(d) as i128 * (u as i128) * (S as i128));
    assert!(2*d == 364000 && 4*u*S < sq(521537));
    assert!(3*sq(301109) < 4*u*S);
    assert!((R as i128)*(R as i128)/(4*D) as i128 + 1 < 140000*S as i128);
}

fn main() {
    constants();
    let batch=std::env::args().nth(1).expect("one of basic, A, B, sign");
    let plan:&[(Rule,I,I)]=match batch.as_str() {
        "basic"=>&[(Rule::Basic,1,-1),(Rule::Basic,-1,-1)],
        "A"=>&[(Rule::A,1,1),(Rule::A,1,-1)],
        "B"=>&[(Rule::B,1,1),(Rule::B,1,-1)],
        "sign"=>&[(Rule::PPsign,1,1),(Rule::PNsign,1,-1)],
        _=>panic!("one of basic, A, B, sign")
    };
    for &(rule,s,t) in plan {
        let mut x=Cell::new(s,false,rule);
        let mut y=Cell::new(t,true,rule);
        assert!(x.trim() && y.trim());
        let n=count(x,y);
        println!("{rule:?} {s} {t} {n} PASS");
    }
}
