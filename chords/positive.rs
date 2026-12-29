//! Two positive chords on controlled axes. Includes a separate example.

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
    assert!(4*(r-s/4)*s<sq(525358) && 2*d==362000);
    assert!(sq(112805142)>12725*sq(s) && sq(110363038)>12180*sq(s));
    assert!(sq(1869567)*11444<40000*sq(s) && sq(1869568)*11444>40000*sq(s));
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
    active: bool,
}

impl Reg {
    fn root() -> Self {
        Reg {
            lo: [0; 3], hi: [564801, 300000, 300000],
            h: 45000, up: 500000, active: false,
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
        let m = cmax(aa-b, cc).min(L/2);
        let q = (v-m).max(sq(a+b)/2 + sq((a-bb-2*cc).max(0))/6);
        if v>R || q>L { return false; }

        let mut h = self.h.max(rt(102699*S-m))
            .max(rt(S*S+R-w-2*564801*rup(S*S-q)));
        if rup(m) <= 149042 {
            h = h.max(362000-(525358*rup(m)+S-1)/S);
        }
        let anchor = a;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        self.active=bb-c<60000;
        if c>270000 && f<160000 {return false;}
        self.h = h;
        self.up = f;
        true
    }

    fn size(self) -> (Z,usize) {
        (0..3).map(|i| ((self.hi[i]-self.lo[i])*[3,2,2][i],i)).max().unwrap()
    }
}

// Signed common main coordinate, with both unit directions centered.
// J is the length of the corrected chord.
fn strip_ok(x:Reg,y:Reg) -> bool {
    let lo=x.lo[0]+y.lo[0];
    let hi=x.hi[0]+y.hi[0];
    if hi>=934783 {return true;}
    let jm=rt(S*S+1869567*(1869567-2*hi))-S;
    if jm<=0 {return true;}
    let jp=rup(S*S+1869568*(1869568-2*lo));
    let z=(1869567-hi)*S*S/(1069768*jp);
    let hh=2*S-2*sq(z)/S;
    assert!(hh>=0);
    let t=sq(jm)/(2*hh+2*jm);
    lo*S+380000*(x.h+y.h)<=1069768*(S-t)
}

fn feasible(x:&mut Reg,y:&mut Reg) -> bool {
    let [a,b,c] = x.hi;
    let [i,j,k] = y.hi;
    let q = a*i+b*j-x.lo[2]*y.lo[2];
    if !strip_ok(*x,*y) || q<D+x.h*y.h {return false;}
    let diff=rt(S*S-sq(a+i)-sq(b+j)-sq((c-y.lo[2]).max(k-x.lo[2])));
    if x.up-y.h<diff {
        y.h=y.h.max(x.h+diff);
        x.up=x.up.min(y.up-diff);
    }
    if y.up-x.h<diff {
        x.h=x.h.max(y.h+diff);
        y.up=y.up.min(x.up-diff);
    }
    if q<D+x.h*y.h || x.h>x.up || y.h>y.up {return false;}
    x.up=x.up.min((q-D+y.h-1)/y.h);
    y.up=y.up.min((q-D+x.h-1)/x.h);
    sq(a)+sq(b)+sq(c)+sq(i)+sq(j)+sq(k)+2*q+sq((x.up-y.h).max(y.up-x.h)) >= S*S
}

// Zero means there is no positive lower bound. Never use a zero in a sum.
fn score(x: Reg, alt: bool) -> Z {
    if alt && !x.active {return 0;}
    let [a,b,c]=x.lo;
    let [aa,bb,cc]=x.hi;
    let (u,uu,v,vv)=if alt {(c,cc,b,bb)}else{(b,bb,c,cc)};
    let mut best=0;
    for z in [5000,10000,15000,20000,25000,30000,40000,50000,60000,70000,80000,
              90000,100000,110000,120000,130000,140000,150000,160000] {
       let e=(sq(a-uu-2*z).max(sq(aa-u-2*z))+1)/2+
          sq(v-z).max(sq(vv-z))+sq(x.up-z).max(sq(x.h-z));
       best=best.max((D-564801*rup(e))/z);
    }
    if alt {
       let t=(aa-x.h).max(0)+(bb-x.h).max(0);
       let left=D-303000*(aa+bb-c)-27000*t-12000*(t-c-x.h).max(0);
       best=best.min(1004000.max(909000+left.max(0)/x.up));
    }
    best
}
fn good(x:Reg,y:Reg)->bool {
    let (p,r,u,w)=(score(x,false),score(x,true),score(y,false),score(y,true));
    let mut ranks=[p,r,u,w];
    ranks.sort_unstable();
    let [d,c,b,_]=ranks;
    if c>=1000010 || (c>0 && b+c>2000000 && (c>=985000 || (d>0 && c+d>=1910000))) {
        return true;
    }
    let spec=|z:Reg,t:Reg,x1:Z,x2:Z| ->bool {
        if x1.min(x2)<1015010 || x1+x2<2090010 {return false;}
        let ps=100*z.lo[0]+8*z.lo[2]+46*z.h;
        let qs=100*t.lo[0]-8*t.hi[2]+46*t.h;
        let large=100*(z.lo[0]+t.lo[0])+15*(z.lo[2]-t.hi[2])+50*(z.h+t.h);
        (ps+qs>110363038 && ps>=55700000) || (qs>54663038 && large>112805142)
    };
    spec(x,y,p,r)||spec(y,x,u,w)
}
fn visit(mut x:Reg,mut y:Reg,n:&mut u64) {
    *n += 1;
    if !feasible(&mut x,&mut y) || good(x,y) {return;}
    let (mut a,mut b,other);
    if x.size().0.max(y.size().0)<(x.up-x.h).max(y.up-y.h) {
        let (z,t)=if x.up-x.h>=y.up-y.h {(x,y)}else{(y,x)};
        assert!(z.up-z.h>1,"undecided {z:?} {t:?}");
        a=z; b=z; other=t;
        a.up=(z.up+z.h)/2;
        b.h=a.up;
    } else {
        let (z,t)=if x.size()>=y.size() {(x,y)}else{(y,x)};
        let (_,i)=z.size();
        assert!(z.hi[i]-z.lo[i]>1,"undecided {z:?} {t:?}");
        a=z; b=z; other=t;
        a.hi[i]=(z.lo[i]+z.hi[i])/2;
        b.lo[i]=a.hi[i];
    }
    if a.trim() {visit(a,other,n);}
    if b.trim() {visit(b,other,n);}
}

// Separate example. Coordinates stored at scale 1e8, tests at 1e10.
fn example() {
    let v:[[i128;4];5]=[
        [46416251,19112619,19056206,17362579],
        [-41185470,-23098660,56413,30896028],
        [-23890649,23947062,-33387679,-30420334],
        [-22986212,-35547347,23049406,-29324041],
        [15186617,-15243030,-15243030,-49890134]
    ];
    let centers:[[i128;3];5]=[
        [12086382,15709768,-4651799],
        [-17626621,2490861,5881740],
        [-512624,511158,-316811],
        [0,0,0],
        [11855943,-13730083,-13529142]
    ];
    let s=10000000000_i128;
    let u=s*s;
    let sq=|x:i128| x*x;
    let w=4673917900_i128;
    assert!(4*11444*sq(w-100)<10000*u && 4*11444*sq(w+100)>10000*u);
    let mut p:Vec<[i128;4]>=v.map(|a|a.map(|t|t*100)).to_vec();
    for (l,[x,y,z]) in centers.into_iter().enumerate() {
        let sign=if l%2==0 {1}else{-1};
        for t in [-1_i128,1] {
            if l==4 {
                p.push([100*x,100*y,100*z,t*s/2]);
            } else {
                let a=t*w-sign*38*z;
                let h=100*z+sign*t*38*(w/100);
                if l<2 {p.push([a,100*x,100*y,h]);}
                else {p.push([100*x,a,100*y,h]);}
            }
        }
    }
    let mut other=0;
    for (i,x) in p.iter().enumerate() {
        assert!(x.iter().map(|&a|sq(a)).sum::<i128>()<3185*u/10000);
        assert!(x[0]+x[1]+x[2]-x[3]<6725*s/10000);
        assert!(x[0]-x[1]-x[2]-x[3]<96*s/100);
        for (j,y) in p.iter().enumerate().take(i) {
            let dist=(0..4).map(|k|sq(x[k]-y[k])).sum::<i128>();
            if (j==0 && i<=3) || (j==1 && i==4) {
                assert!((x[3]-y[3]).abs()>13*s/100 && (u-dist).abs()<u/10000000);
            } else if !(j>=5 && j%2==1 && i==j+1) {
                assert!(dist<9995*u/10000);
                other+=1;
            }
        }
    }
    assert!(p.len()==15 && other==96);
    println!("example PASS");
}
fn main() {
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

    constants();
    example();
    let mut x=Reg::root();
    assert!(x.trim());
    let mut n=0;
    visit(x,x,&mut n);
    println!("nodes={n} PASS");
}
