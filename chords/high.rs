//! Third-axis mixed and double-positive chords with high negative score.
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

// Groups 1,2 respectively impose the cap on Y,V. 3 is the reduced PP bound,
// 4 is the zero PN bound. Slots X and U refer to the weakened first point.
// For ordinary rows the weak subcase is encoded in the role.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Slot { X, U, MX, MU }

impl Slot {
    // alpha, theta in hundredths, caps and times in units of 1/S.
    fn data(self)->[I;6] {
        match self {
            Self::X => [40, 4,563000,586700,380000,388000],
            Self::U => [40,12,590000,565200,464000,318000],
            Self::MX=> [40, 8,578000,573800,422000,348000],
            Self::MU=> [46,10,596000,601200,415000,333000],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Role { Free, Ordered, Swapped, Mean, Gap }
#[derive(Clone, Copy, Debug)]
struct Rule {slot:Slot, group:I, role:Role, same:bool, u:bool}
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

        let Rule {slot, group, role, ..}=self.rule;

        if !self.second && matches!(slot,Slot::MX|Slot::MU) && b-cc>=60000 {return false}
        if !self.second && role!=Role::Free {
            if role==Role::Gap && bb-c<60000 {return false}
            if role!=Role::Gap && b-cc>=60000 {return false}
            if role!=Role::Gap && a<515000 && cc>120000 && h<250000 {
                let (v,vv,z,zz,extra)=match role {
                    Role::Ordered=>(b,bb,c,cc,0),
                    Role::Swapped=>(c,cc,b,bb,0),
                    Role::Mean=>{
                        let lo=(b+c)/2;
                        let hi=(bb+cc+1)/2;
                        (lo,hi,lo,hi,(3*sq(bb-c)+7)/8)
                    }
                    _=>unreachable!()
                };
                let (theta,cut)=if !self.rule.u {(-10,839000)} else {(10,820100)};
                // Secondary target witness has signed height t, not necessarily t>=0.
                for lam in [20000,35000,50000,65000,80000,100000,120000,140000,160000,180000] {
                    for mu in [0,50000,100000,150000,200000,240000] {
                        let dz=D-cut*lam-B/S*mu;
                        if dz<=0 {continue}
                        let k=(55+theta)*lam/100;
                        let e=120*lam/100+mu;
                        let rem=sq(dz/564801)-extra-(sq((aa-v-k).max(vv+k-a))+1)/2-sq((zz-e).max(e-z));
                        let l=lam+38*mu/100;
                        if rem>0 && h+root(rem)>l {h=h.max(l+root(rem));}
                    }
                }
            }
        }
        // Keep the deficit of the endpoint in the projection bounds.
        let lift=|t:I| if t<=0{t}else{t.max(root(R-w+t*S+S*S/4)-500000)};
        if self.second && (if self.s>0 {group==2} else {group==1}) {
            let [alpha,theta,cap_y,cap_v,t_y,t_v]=slot.data();
            let p0=2*alpha+self.s*theta;
            let (cap,t0)=if self.s<0 {(cap_y,t_y)} else {(cap_v,t_v)};
            if self.s<0 || a-bb>=2*cc {
                let tau=if self.s<0 {aa-2*b} else {aa-b+cc};
                let eta=if self.s<0 {a-2*cc} else {a-bb-cc};
                let tau0=if self.s<0 {a-2*bb} else {a-bb+c};
                let k=(p0*eta-theta*self.s*if self.s>0 {tau} else {tau0}).div_euclid(p0+theta*self.s);
                let n=root(R-sq(t0));
                let m0=(1000000*tau.max(0)+1732049)/1732050;
                if k>=0 && m0*(R/S)<=(D/S)*n {
                    let v=(100*(cap-500000)+p0-1)/p0;
                    let c0=(D-m0*(n+1))/t0;
                    let c1=431000-(3*sq(v)+2*tau.max(0)*v+S-1)/S;
                    let c2=362000+2*(k*(151650-v)-tau.max(0)*v).div_euclid(S);
                    h=h.max((root(R-w+2*t0*c0+sq(t0))-t0).max(c0).min(lift(c1.min(c2))));
                }
            }
            if self.s<0 {
                let lam=(100*(aa-2*b).max(0)+p0-1)/p0;
                let dz=D-lam*cap;
                if dz>0 {h=h.max(lam+2*(dz/S));}
            }
            for z in [20000,40000,60000,80000,100000,120000,150000,180000,200000,220000,240000,260000,280000,300000,320000] {
                let dz=D-cap*z;
                let t=self.s*theta*z/100;
                let w=alpha*z/100;
                // e, f, g are upper bounds on the three ray evaluations.
                let (e,f,g)=if self.s<0 {(aa-2*b-2*w-t, 2*cc-a+t,-a-2*c+t)}
                    else {(aa-b+cc-2*w-t,bb+cc-a+t,-a-b-c+t)};
                let k=(-e).min(-f);
                if k>0 {
                    let d1=750000-R/S+z-2*((z*cap+S-1)/S);
                    let d2=z+2*dz.div_euclid(S)+302000*k/S;
                    if d2>z { h=h.max(lift(d1.min(d2))); }
                }
                if dz<=0 {continue}
                let proj=if self.s<0 || (a-bb+w-t>=2*cc && a-bb>=cc+t) {
                    (sq(e.max(0))+2)/3
                } else if f>0 && 3*e<= -f && 3*g<= -f {
                    (sq(f)+2)/3
                } else {
                    let l=t+w;
                    (sq((aa-b-l).max(l+bb-a))+1)/2+sq((cc-w).max(w-c))
                };
                let rem=sq(dz/564801)-proj;
                if rem>0 { h=h.max(lift(z+root(rem))); }
                let upper=root(proj)+1;
                if upper*(R/S)<=(dz/S)*260700 {
                    h=h.max(lift(z+2*(dz/S)-(525358*upper+S-1)/S));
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
        if self.second && self.s<0 {
            if aa<387000 {return false}
            self.delta=self.delta.min(((aa-387000)*(2*D)+386999)/387000);
            self.h=self.h.max(root(R-w-self.delta));
        }
        true
    }
}

// gamma interval. All values are in units of 1/S.

fn gamma(y:Cell)->(I,I) {
   if y.rule.slot==Slot::MX {return gamma_mx(y)}
   if y.rule.slot==Slot::MU {return gamma_mu(y)}
   if y.rule.slot==Slot::U && y.rule.group!=1 {return gamma_u2(y)}
   let first=y.rule.group==1;
   let fun=|i:I| if y.rule.slot==Slot::X {
      if first {1022000} else if i<420000 {985000} else if i<445000 {997000} else {1020000}
   } else {
      if i<407000 {948000} else if i<416000 {921000} else if i<446000 {903000} else if i<456000 {909000} else if i<465000 {915000} else if i<475000 {923000} else if i<488000 {937000} else if i<500000 {950000} else if i<509000 {970000} else if i<528000 {981000} else {998000}
   };
   let (a,b)= (y.l[0],y.u[0]);
   let mut l=fun(a).min(fun(b)); let mut h=fun(a).max(fun(b));
   for z in [420000,450000] {
       if a<=z&&z<=b {l=l.min(fun(z));h=h.max(fun(z));}
   }
   if y.rule.slot==Slot::U {
        if y.l[2]>=71000 {l=l.max(944000);}
        if y.u[2]>=71000 {h=h.max(944000);}
   }
   (l,h)
}
fn weights(x:Cell,y:Cell) -> (I,I) {
   if x.rule.slot==Slot::MX {return weights_mx(x,y)}
   if x.rule.slot==Slot::MU {return weights_mu(x,y)}
   if x.rule.slot==Slot::U && x.rule.group!=1 {return weights_u2(x,y)}
   let upper=y.s>0;
   let first=x.rule.group==1;
   let (m,n)=if upper {(x.u,x.l)}else{(x.l,x.u)};
   let [a,_,c]=m;

   if c<87000 || n[1]-c>=172000 {return (-6900,-14500)}
   let (mut k,mut l)=if x.rule.slot==Slot::X {
       if first {(11000,-14500)}
       else { ((if a<360000 {23000} else if a<378000 {40000} else {52000}).min(if n[0]>=480000 {30000} else if n[0]>=450000 {44500} else {52000}),
        if a<397000 {15000} else if a<409000 {26000} else if a<422000 {39500} else {51500})}
   } else {
       (if n[0]>=376000 || c<160000 {-6900} else if n[0]>=367000 {2000} else {8500}, if n[0]>=485000 {18000} else if n[0]>=465000 {27000} else if n[0]>=450000 {40500} else if n[0]>=435000 {57000} else {85000})
   };
   if c<150000 {l=l.min(78500); k=k.min(22000)}
   if c<130000 {l=l.min(47000); k=k.min(11000)}
   if x.rule.slot==Slot::U && c<150000 {l=l.min(30000);}
   if x.rule.slot==Slot::U && c<130000 {l=l.min(15000);}
   if a<352000 {k=k.min(8500)}
   if a<352000 {l=l.min(40000)}
   if a<366000 {l=l.min(68000)}
   if x.rule.slot==Slot::U {
       let l0=l;
       let mut score=if upper {x.u[0]} else {x.l[0]*(2*D)/(2*D+x.delta)};
       if !upper {l=-14500;}
       for _ in 0..5 {
         if upper {
            if y.l[0]>=100000 {score=score.min((2*D+y.delta)*(S+l)/y.l[0]/2/S+2);}
         } else {
            score=score.max((D/S)*gamma(y).0/y.u[0]*(S+l)/S);
         }
         let bound=if score<=337000 {4000} else if score<=347000 {14000}
            else if score<=355000 {28500}
            else if score<=365000 {45000} else if score<=375000 {57500}
            else if score<=385000 {69000} else if score<=395000 {69500}
            else if score<=405000 {85000} else if score<=415000 {100000}
            else if score<=425000 {118000} else {139000};
         l=l0.min(bound);
       }
   }
   (k,l)
}
fn gamma_mx(y:Cell)->(I,I) {
    let f=|i:I|if i<466000 {965000} else if i<486000 {970000} else {998000};
    let (l,h)=if y.rule.group==1 {(999000,999000)} else {
        let a=f(y.l[0]); let b=f(y.u[0]);
        (if y.l[0]<=420000&&420000<=y.u[0]{965000} else {a.min(b)},a.max(b))
    };
    (l,h)
}
fn weights_mx(x:Cell,y:Cell)->(I,I){
    let upper=y.s>0;
    let (m,n)=if upper {(x.u,x.l)} else {(x.l,x.u)};
    if x.rule.group==1 {(5000,if m[0]<342000 {-8500} else {7500})}
    else {((if m[0]<338000 {-6900} else if m[0]<362000 {18000} else if m[0]<381000 {31000} else {48000}).min(if n[0]>=470000 {22000} else if n[0]>=440000 {36000} else {48000}),
    if m[2]<120000 {-14500} else if m[0]<345000 {-8500} else if m[0]<378000 {24000} else if m[0]<395000 {34000} else if m[0]<410000 {50000} else if m[0]<430000 {60000} else {68000})}
}

fn gamma_mu(y:Cell)->(I,I) {
    let f=|i:I|if i<393000 {946000} else if i<405000 {934000} else if i<444000 {924000} else if i<454000 {935000} else if i<469000 {948000} else if i<486000 {970000} else {998000};
    let (l,h)=if y.rule.group==1 {
        (if y.l[0]>=510000 {997000} else {978000},if y.u[0]>=510000 {997000}else{978000})
    } else {
        let a=f(y.l[0]); let b=f(y.u[0]);
        (if y.l[0]<=420000&&420000<=y.u[0]{924000} else {a.min(b)},a.max(b))
    };
    (l,h)
}
fn weights_mu(x:Cell,y:Cell)->(I,I){
    let upper=y.s>0;
    let (m,n)=if upper {(x.u,x.l)} else {(x.l,x.u)};
    if x.rule.group==1 {(-3500,if m[0]<347000 {-3500} else {20500})}
    else {
    let mut l=if m[2]<120000 {-14500} else if m[2]<160000 {40500} else {84000};
    let l0=l;
    let mut score=if upper {x.u[0]} else {x.l[0]*(2*D)/(2*D+x.delta)};
    if !upper {l=-14500;}
    for _ in 0..5 {
        if upper {
            if y.l[0]>=100000 {score=score.min((2*D+y.delta)*(S+l)/y.l[0]/2/S+2);}
        } else {
            score=score.max((D/S)*gamma(y).0/y.u[0]*(S+l)/S);
        }
        let bound=if score<=340000 {0} else if score<=350000 {13500}
        else if score<=360000 {24000} else if score<=370000 {36500}
        else if score<=380000 {52500} else if score<=390000 {62000}
        else if score<=400000 {72000} else {84000};
        l=l0.min(bound);
    }
    ((if m[0]<338000 {-6900} else if m[0]<354000 {17000} else if m[0]<380000 {(((m[0]-336000)*14+if upper {9}else{0})/10).min(59000)} else {59000}).min(if n[0]>=470000 {22000} else if n[0]>=440000 {36000} else if n[0]>=407000 {51500} else {59000}),
    l)}
}

// Weights for column U, group 2.
fn gamma_u2(y:Cell)->(I,I) {
   let fun=|i:I| {
      if i<401000 {881000+(401000-i)*18/10} else if i<405000 {875000+(405000-i)*15/10} else if i<420000 {865000+(420000-i)*65/100} else if i<456000 {865000+(i-420000)*99/100} else if i<482000 {900640+(i-456000)*16/10} else if i<500000 {968000} else {990000}
   };
   let (a,b)= (y.l[0],y.u[0]);
   let mut l=fun(a).min(fun(b)); let mut h=fun(a).max(fun(b));
   for z in [420000,450000] {
       if a<=z&&z<=b {l=l.min(fun(z));h=h.max(fun(z));}
   }
   (l+(34*sq(y.l[2])/(10*S)).min(39000),h+(34*sq(y.u[2])/(10*S)+1).min(39000))
}
fn weights_u2(x:Cell,y:Cell) -> (I,I) {
   let upper=y.s>0;
   let (m,n)=if upper {(x.u,x.l)}else{(x.l,x.u)};
   let [a,_,c]=m;
   if c<100000 || n[1]-c>=170000 {return (-6900,-14500)}
   let (mut k,mut l)={
       ((if a<356000{28700} else if a<362000 {30000+(a-356000)*15/10}else{40000+(a-362000)*10/10}).min(if n[0]>=489000{34000}else if n[0]>=480000{43000}else if n[0]>=460000{49000}else{65100}),
        (if a<391000 {106000} else if a<414000 {127000} else {139000}).min(if n[0]>=480000{117000} else{139000}))
   };
   if n[1]-c>=55000{l=l.min(110000)}
   if c<170000 {l=l.min(89000)} if c<150000 {l=l.min(78500); k=k.min(22000)}
   if c<130000 {l=l.min(46000); k=k.min(11000)}
   if a<352000 {l=l.min(22000); k=k.min(8500)}
   if a<364000 {l=l.min(72500)}
   let mut s=if upper{a}else{a*(2*D)/(2*D+x.delta)};
   for _ in 0..4{
   l=l.min(if s<335000{0}else if s<395000{(s-335000)*16/10}else if s<420000{96000+(s-395000)*16/10}else{145000});
    if upper && y.l[0]>=100000{s=s.min((S+l)*(2*D+y.delta)/(2*y.l[0]*S)+2);}
    if !upper{s=s.max((S+l)*(D/S)/(y.u[0].max(1))*gamma(y).0/S);}
   }
   (k,l)
}

fn corrections(x:Cell,y:Cell) -> (I,I) {
    let (k,l)=if x.rule.group==4 {(-6900,-14500)} else {weights(x,y)};
    if y.s>0 {return (l,k)}
    let (mut lo,mut hi)=gamma(y);
    if x.rule.group==4 {
        let mut y1=y; y1.rule.group=1;
        let (l1,h1)=gamma(y1); lo=lo.min(l1); hi=hi.max(h1);
    }
    (((S-k)*hi+S-1)/S-S, S-(S+l)*lo/S)
}

fn settled(first: Cell,second: Cell) -> bool {
    let (x,y)=if first.second {(second,first)} else {(first,second)};
    let [a,b,c]=x.u;
    let [v,w,z]=y.u;
    let h=x.h*y.h;
    let t=if x.rule.group==4 {0}
        else if x.rule.group==3 {(b-x.l[2])*z}
        else if y.s<0 {(b+c)*w+(b-c)*z}
        else {b*w-x.l[2]*y.l[2]};
    let cap=if x.rule.u {490000}else{500000};
    let need=(x.l[0]-cap).max(0)*(2*D/cap);
    if need>x.delta {return true}
    let sx = x.sqnorm(false);
    let sy = y.sqnorm(false);
    let ux = x.sqnorm(true);
    let uy = y.sqnorm(true);
    let dist = sq((root(R-sx)+1-y.h).max(root(R-sy)+1-x.h));
    let d = D.max((S*S-ux-uy-dist)/2-h);
    let f = a*v+t-h;
    let (ep,ec)=corrections(x,y);
    // Keep every possible failure of the side of the table selected by rule.same.
    let q = h-t;
    let p = (x.delta as i128*y.delta as i128/(4*D) as i128) as i64+1;
    let dv = (x.delta+y.delta+1)/2;
    if x.rule.same && f >= d.max(D+need/2) && q <= p+ep*(D/S)+ep.max(0)*((dv+p+S-1)/S)
        && x.l[0]*y.l[0] <= ((D+dv+p+S-1)/S)*(S+ep) {
        return false
    }

    let cut = (D/S)*(S-ec);
    if !x.rule.same && a*v >= cut+(S-ec)*(need/(2*S)) && x.l[0]*y.l[0] <= D+dv-q {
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
    if u.trim() { n+=count(u,v) }
    if b.trim() { n+=count(b,v) }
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


fn verify(rule:Rule,pn:bool,range:(I,I))->u64 {
    let mut x=Cell::new(1,false,rule);
    let mut y=Cell::new(if pn {-1} else {1},true,rule);
    x.l[0]=range.0; x.u[0]=range.1;
    assert_eq!(rule.same,rule.u!=pn);
    assert!(x.trim() && y.trim());
    count(x,y)
}


fn main() {
    constants();
    assert!(sq(839000+820100)>S*S+sq(550000)+sq(1200000)+sq(100000));
    assert!(sq(260700)<R-S*S/4 && 302000<303315);
    assert!(490000_i64*387000>181000_i64*1046000);
    assert!(500000_i64*985500*387000>181000_i64*1046000*1006900);
    assert!(sq(1732050)<3*sq(S) && 3*sq(151650)<R-sq(S/2));
    let args:Vec<_>=std::env::args().collect();
    assert_eq!(args.len(),4,"expected SLOT GROUP KEY");
    let slot=match args[1].as_str() {
        "X"=>Slot::X,"U"=>Slot::U,"MX"=>Slot::MX,"MU"=>Slot::MU,_=>panic!("slot")
    };
    let [alpha,theta,cy,cv,ty,tv]=slot.data();
    assert!(sq(cy+cv)>S*S+2*sq(alpha*10000)+sq(theta*10000));
    for (c,p,t) in [(cy,2*alpha-theta,ty),(cv,2*alpha+theta,tv)] {
        assert!(c>=500000 && c<=602000 && p>theta && t>0 && t<=500000);
        for z in [t,500000] {
            assert!(3*sq(100*(c-z))<=sq(p)*(R-sq(z)));
        }
    }
    let group:I=args[2].parse().unwrap();
    assert!((1..=3).contains(&group) && args[2]==group.to_string());
    if group==3 {assert_eq!(args[3],"sign");}
    let plan:&[(Role,bool)]=match slot {
        Slot::X=>&[(Role::Free,true),(Role::Ordered,false),(Role::Gap,false)],
        Slot::U=>&[(Role::Free,false),(Role::Ordered,true),(Role::Gap,true)],
        Slot::MX=>&[(Role::Mean,false),(Role::Swapped,true)],
        Slot::MU=>&[(Role::Swapped,false),(Role::Mean,true)],
    };
    if group==3 {
        let mut n=0;
        for u in [true,false] {
            if u && slot==Slot::U {
                for role in [Role::Ordered,Role::Gap] {
                    n+=verify(Rule {slot,group,role,same:u,u},false,(0,570000));
                }
            } else {
                n+=verify(Rule {slot,group,role:Role::Free,same:u,u},false,(0,570000));
            }
            if matches!(slot,Slot::X|Slot::U) {
                n+=verify(Rule {slot,group:4,role:Role::Free,same:!u,u},true,(0,570000));
            }
        }
        println!("{slot:?} sign {n} PASS");
        return;
    }
    let mut hits=0;
    for &(role,u) in plan {
        for pn in [false,true] {
            let split:&[I]=match (slot,group,role,pn) {
                (Slot::U,2,Role::Free,true)=>&[0,375000,379000,386000,570000],
                (Slot::U,2,Role::Ordered,false)=>&[0,430000,450000,496000,570000],
                _=>&[0,570000]
            };
            for e in split.windows(2) {
                let key=format!("{role:?}{}{}",if pn {"n"}else{"p"},e[0]);
                if args[3]=="list" {println!("{key}"); hits+=1; continue}
                if args[3]!=key {continue}
                hits+=1;
                let n=verify(Rule{slot,group,role,same:u!=pn,u},pn,(e[0],e[1]));
                println!("{slot:?} {group} {key} {n} PASS");
            }
        }
    }
    assert!(hits>0, "unknown job");
    if args[3]!="list" {assert_eq!(hits,1);}
}
