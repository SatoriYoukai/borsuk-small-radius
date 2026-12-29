//! Mixed chords with aligned negative endpoints. Coordinates use S, squares Q, row parameters 1000.
type Z = i128;
const S: Z = 1_000_000;
const R: Z = 319000 * S;
const D: Z = 181000 * S;
const B: Z = 534884 * S;
const L: Z = 216302 * S;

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
        let mut g=45000.max(rt(102699*S-(sq(s.max(0))+2)/3));
        if s<0 {g=g.max(431000.min(362000+303315*(-s)/S));}
        else if s<=250000 {g=g.max(362000-(303316*s+S-1)/S);}
        let support=psi(s,gg);
        let delta=(q-sq(g)).min(2*(support-D));
        if g>gg || delta<0{return false;}
        self.g=g;self.gg=gg;self.m=10*i*S-9*delta;
        true
    }
    fn size(self)->Z {((self.ii-self.i)*3).max((self.ww-self.w)*2)}
}

#[derive(Debug, Copy, Clone)]
struct Axis {
    lo: [Z; 3],
    hi: [Z; 3],
    h: Z,
    up: Z,
}

impl Axis {
    fn root() -> Self {
        Axis {
            lo: [0; 3], hi: [564801, 328863, 328863],
            h: 45000, up: 500000,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        self.hi[0] = self.hi[0].min(657725-self.lo[1]);
        self.hi[1] = self.hi[1].min(657725-self.lo[0]);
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
        if rup(m) <= 149043 {
            h = h.max(362000-(525358*rup(m)+S-1)/S);
        }
        h=h.max(1000*b/1241);
        for (m,n) in [(60000,1030),(65000,1125),(70000,1182),(75000,1215),(81000,1235)]{
          h=h.max(m.min(1000*b/n));
        }
        let anchor = b;
        let f = self.up.min(rup(R-v)).min((B-anchor*S+379999)/380000);
        if h>f { return false; }

        if c>90000 {
            for t in [10000,20000,30000,40000,50000,60000,70000,75000,80000,85000,90000,100000,120000,160000,200000,240000] {
                let rem=sq((D-534884*t)/564801)-cmax(aa-b, cc-t);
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

// A box in (a,b,c,i,w) with induced height intervals. A double letter
// denotes an upper endpoint. dot bounds twice the negated horizontal product.
fn check_axis(x: Axis, y:Neg,n:&mut u64)->bool {
    *n+=1;
    assert!(*n<30_000_000);
    let [a,_,_]=x.lo;
    let [aa,bb,cc]=x.hi;
    let h=x.h;
    if a+y.i>S || aa-x.lo[1]<2*x.lo[2] {return true;}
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
        if my>=4600000*S {return true;} if my>=3170000*S {
         let mut hm=x.up.min((dot-2*D+2*gmin-1)/(2*gmin));

         for &(l,t,k,s,gc) in ABASE {
           if my<l*10000*S || 1000*a<k*hm{continue;}
           if s>0{ if 9*aa>5*S{continue;}
            let mh=y.ii.min(322000);
            let sh=D-aa*mh;
            let lb=t*y.w-1000*y.gg.min((dot-2*D+2*h-1)/(2*h));
            if lb<s*S && 1000*sh+(t*h-1000*bb).max(0)*y.w<s*S*hm{continue;}
           }
           if t==1241 || 1000*bb<=t*h || hm<=gc || 1000*bb<=t*gc{return true;}
           hm=hm.min((1000*bb+t-1)/t);
         }
         if x.size().0.max(y.size())<=3{println!("my {} hm {} gmin {}",my,hm,gmin);}
        }
    }
    let (size,axis)=x.size();
    if size.max(y.size())<=3 {println!("undecided x={x:?} y={y:?} n={n}");return false;}
    if size>=y.size() {
        let mut l=x;let mut r=x;
        l.hi[axis]=(x.lo[axis]+x.hi[axis])/2;r.lo[axis]=l.hi[axis];
        (!l.trim()||check_axis(l,y,n))&&(!r.trim()||check_axis(r,y,n))
    } else {
        let mut l=y;let mut r=y;
        if 3*(y.ii-y.i)>2*(y.ww-y.w) {l.ii=(y.ii+y.i)/2;r.i=l.ii;}
        else {l.ww=(y.ww+y.w)/2;r.w=l.ww;}
        (!l.trim()||check_axis(x,l,n))&&(!r.trim()||check_axis(x,r,n))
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
 fn root()->Self{ Self{lo:[0,0,0],hi:[657725,328863,328863],h:45000,up:500000} }
 fn trim(&mut self)->bool{
    self.lo[1]=self.lo[1].max(self.lo[2]).max((self.lo[0]+2*self.lo[2])/4);
    self.lo[0]=self.lo[0].max(2*self.lo[1]);
    self.hi[1]=self.hi[1].min((self.hi[0]+1)/2);
    self.hi[0]=self.hi[0].min(4*self.hi[1]-2*self.lo[2]);
    self.hi[2]=self.hi[2].min(self.hi[1]).min((4*self.hi[1]-self.lo[0]+1)/2);
    let [a,b,e]=self.lo;let [aa,bb,ee]=self.hi;
    if a>aa||b>bb||e>ee{return false;}
    let q=sq(a)/2;
    if q>L{return false;}
    let proj=|v:Z|[b,bb].into_iter().map(|j|cmax((aa-2*j).max(0),j-e-v)).max().unwrap();
    let m=proj(0).min(L/2);
    let mm=if a<2*ee{0}else if a+ee<3*b{
        sq((a-2*b).max(0))/2+sq(b-ee)
    }else if a+ee>3*bb{
        sq(a-2*bb)/2+sq((bb-ee).max(0))
    }else{sq(a-2*ee)/6};
    let w=(sq(aa)+1)/2+m;
    let mut h=self.h.max(rt(102699*S-m)).max(rt(S*S+R-w-2*564801*rup(S*S-q)));
    if rup(m)<=149043{h=h.max(362000-(525358*rup(m)+S-1)/S);}
    self.up=self.up.min(rup(R-q-mm)).min((B-b*S+379999)/380000);
    if h>self.up{return false;}
    if b-ee>90000{
      for t in [50000,70000,90000,110000,130000,150000,180000,210000,230000,240000,255000,265000]{
        let rem=sq((D-534884*t)/564801)-proj(t);
        if rem>0{h=h.max(38*t/100+rt(rem));}
      }
    }
    if b-ee>90000 {
      for t in [40000,80000,120000,150000,170000,200000,240000]{
         let m=sq((D-534884*t)/564801);
         let qx=R+sq(t)+sq(38*t/100)-m-2*t*(b-ee+38*h/100);
         if qx<q{return false;}
         self.hi[0]=self.hi[0].min(rup(2*qx));
         let bh=(R+sq(t)+sq(38*t/100)-m-q+2*t-1)/(2*t);
         self.lo[2]=self.lo[2].max(b+38*h/100-bh);
         self.hi[1]=self.hi[1].min(bh+ee-38*h/100);
         self.up=self.up.min((100*(bh-b+ee)+37)/38);
      }
      if self.lo[2]>self.hi[1]||self.lo[2]>ee||self.hi[1]<b||self.hi[0]<a{return false;}
    }
    self.h=h;
    h<=self.up
 }
 fn size(self,big:bool)->(Z,usize){
   (0..3).map(|i|(if self.hi[i]-self.lo[i]>1{(self.hi[i]-self.lo[i])*if big{[9,3,5][i]}else{[8,4,4][i]}}else{0},i)).max().unwrap()
 }
 fn unpack(self)->(Z,Z,Z,Z,Z,Z){
   let [a,b,e]=self.lo;let [aa,bb,ee]=self.hi;
   (b.max(a-bb),aa-b,b,bb,(b-ee).max(0),bb-e)
 }
}
fn cost(x:Reg,hm:Z)->Z{
 let [l,b,e]=x.lo;let [_ll,bb,ee]=x.hi;
 if ee>=60000{return 3*S;}
 let (a,aa,_,_,c,cc)=x.unpack();
 let delta=(R-aa*aa-bb*bb-cc*cc-hm*hm).max(0);
 let mut u=-2*S;let mut v=-2*S;
 for f in [40000,60000,30000,80000,20000,100000]{
   if a+c<89*f/100{continue;}
   let calc=|swap:bool|{
     let (m,mh,n,nh) = if swap{(c,cc,b,bb)}else{(b,bb,c,cc)};
     let t=(a-mh-55*f/100).abs().max((aa-m-55*f/100).abs());
     let y=(n-116*f/100).abs().max((nh-116*f/100).abs());
     let z=(hm-f).abs().max((x.h-f).abs());
     // The ball and the sum of unretained coordinates yield a second bound.
     let sum=if swap{(l-ee).max(0)}else{l};
     let fine=R-sq(sum)/2+(sq(55*f/100)+1)/2+sq(116*f/100)+sq(f)
        -f/100*(55*l+122*b+200*x.h+if swap{55*e}else{-232*ee});
     let direct=sq(y)+sq(z)+(sq(t)+1)/2; let d=direct.min(fine);
     let q=if direct<=fine{100*y+38*z}else{100*n+38*x.h-154*f};
     let r=if q>0 && 4*R*sq(q)>11444*Q*d {
       let j=467392*q/100+1;
       let k=rup(DD*(d-sq(q)/11444));
       j+k
     }else{rup(R*d)};
     (D+delta/2-r).div_euclid(f)
   };
   u=u.max(calc(false));v=v.max(calc(true));
 }
 3401706-u-v
}

fn high(x:Reg,hm:Z)->Z{
 let [l,b,e]=x.lo;let [_ll,bb,ee]=x.hi;
 if ee>=60000{return 3*S;}
 let (a,aa,_,_,c,cc)=x.unpack();
 let delta=(R-aa*aa-bb*bb-cc*cc-hm*hm).max(0);
 let mut u=-2*S;let mut v=-2*S;
 for f in [40000,60000,30000,80000,20000,100000,120000]{
   if a+c<36*f/100{continue;}
   let calc=|swap:bool|{
     let (m,mh,n,nh) = if swap{(c,cc,b,bb)}else{(b,bb,c,cc)};
     let t=(a-mh-36*f/100).abs().max((aa-m-36*f/100).abs());
     let y=(n-68*f/100).abs().max((nh-68*f/100).abs());
     let z=(hm-f).abs().max((x.h-f).abs());
     // The ball and the sum of unretained coordinates yield a second bound.
     let sum=if swap{(l-ee).max(0)}else{l};
     let fine=R-sq(sum)/2+(sq(36*f/100)+1)/2+sq(68*f/100)+sq(f)
        -f/100*(36*l+64*b+200*x.h+if swap{36*e}else{-136*ee});
     let direct=sq(y)+sq(z)+(sq(t)+1)/2; let d=direct.min(fine);
     let q=if direct<=fine{100*y+38*z}else{100*n+38*x.h-106*f};
     let r=if q>0 && 4*R*sq(q)>11444*Q*d {
       let j=467392*q/100+1;
       let k=rup(DD*(d-sq(q)/11444));
       j+k
     }else{rup(R*d)};
     (D+delta/2-r).div_euclid(f)
   };
   u=u.max(calc(false));v=v.max(calc(true));
 }
 2523490-u-v
}

// Monotone branch of the squared radius after a lower bound on w.
fn peak(t:Z,l:Z,e:Z)->bool{
  let a=303316;
  let u=1000*t-a;
  let n=(1000*e+361999)*1000-a*l;
  let i=1000*l*u;
  let w=1000*n;
  let g=t*n-1000*e*u;
  u>0 && w>0 && g>0 && 2*sq(i)+sq(w)+2*sq(g)>=2*R*sq(u) && 2000*i*u>=a*(1000*w+2*t*g)
}

// A box in (A,b,e,i,w) with induced height intervals. A double letter
// denotes an upper endpoint. dot bounds twice the negated horizontal product.
fn visit(x: Reg, y:Neg,n:&mut u64,big:bool)->bool {
    *n+=1;
    assert!(*n<6_000_000);
    let (a,aa,b,bb,_c,cc)=x.unpack();
    let h=x.h;
    let mut y=y;
    // Secant bound on g and tangent cuts for the ball.
    if y.ii-y.w<=500000 && y.i>y.ww{
      let (p,c0)=if y.ii-y.w<=250000{(303316,361999)}else{
         let l=y.i-y.ww;let r=y.ii-y.w;
         let g=|s:Z|rt(102699*S-(sq(s)+2)/3);
         let p=((g(l)-g(r))*S+(r-l-1).max(0))/(r-l).max(1);
         (p,g(l)+p*l/S)
      };
      if b*S>p*h{
      let bu=b*S-p*h;
      let au=x.hi[0]*S-bu;
      let d=(D+c0*h)*S;
      for _ in 0..2{
        y.w=y.w.max((d-au*y.ii)/bu);
        if y.ww<y.w{return true;}
        if !y.trim(){return true;}
        // Tangent at (u,q,v) need not touch the feasible set.
        let u=(y.i+y.ii)/2;
        let q=(y.w+y.ww)/2;
        let v=(c0+(p*(q-u))/S).max(0);
        let hi=(R+sq(u)+(sq(q)+1)/2+sq(v)-2*c0*v)*S;
        let di=2*(u*S-v*p);
        let dw=q*S+2*v*p;
        if dw<=0 || di<=0{break;}
        // round to a linear upper bound w <= (c-k i)/S
        let c=(hi*S+dw-1).div_euclid(dw);
        let k=di*S/dw;
        let coef=au*S-k*bu;
        let rhs=d*S-c*bu;
        if coef>0 {y.i=y.i.max(rhs/coef);} else if coef<0 {y.ii=y.ii.min(rhs/coef+1);}
        if y.i>y.ii{return true;}
        y.ww=y.ww.min((c-k*y.i+S-1).div_euclid(S));
        if !y.trim(){return true;}
      }
    }
    }

    if a+y.i>S {return true;}
    // eta bounds j-k.
    let ny=2*(R-sq(y.i)-sq(y.g))-sq(y.w);
    let eta=y.ww.min(2*y.ii-y.w).min(rup(ny));
    let dot=2*x.hi[0]*y.ii+2*(y.ww-y.ii)*if y.ww>=y.ii {bb}else{b}
      -x.lo[2]*(y.ww-eta);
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
        let mut hm=x.up.min((dot-2*D+2*gmin-1)/(2*gmin));
        if x.up-y.g<gm{hm=hm.min(y.gg-gm);}
        for &(t,l,k) in BASE{
          if my<l*10000*S || 1000*a<k*hm{continue;}
          if 1000*bb<=t*h {return true;}
          hm=hm.min((1000*bb+t-1)/t);
        }
        if 18*a+23*h>=10*S && 9*aa<=5*S && my>=3850000*S && 1000*bb<=1810*h && (y.ii<505000 || 1000*a>=1700*hm) {
            let mut cached=(-1,0,0);
            let mut ok=true;
            let gmax=y.gg.min((dot-2*D+2*h-1)/(2*h));
            // Above .505 the base table covers b/h <= 1.81, kappa=1.7.
            let lmin=(((my/(50000*S))-77).max(0)) as usize;
            let lmax=(((y.ii/5000)-77).min(23)) as usize;
            for ind in lmin..=lmax{
              let mut done=false;let mut up=hm;
              for &(t,l,k) in BASE{
                if ((385+5*ind) as Z)<l || 1000*a<k*up{continue;}
                if 1000*bb<=t*h{done=true;break;}
                up=up.min((1000*bb+t-1)/t);
              }
              if done{continue;}
              // Each successful partial row leaves only f_tau < s in this tau group.
              let mut last=0;let mut target=0;
              for &[t,l,w,e,k,s,c,p,c2] in &HOT[INDEX[ind]..INDEX[ind+1]]{
                if t!=last{target=t*y.ww-1000*gmin;last=t;}
                if 1000*a<k*up || 1000*b>t*up || (target>e*S && !(y.ii-y.w<=250000 && y.i-y.ww>=-225000 && peak(t,l,e))){continue;}
                if c>=1200 && gmin<=150000{continue;}
                if cached.0!=up{cached=(up,cost(x,up),0);}
                if cached.1>2*p*1000{continue;}
                if c>=1200{
                   if cached.2==0{cached.2=high(x,up);}
                   if cached.2>2*c2*1000{continue;}
                }
                if c<1200 && t*y.w-1000*gmax<s*S &&
                   1000*(D-aa*y.ii.min(w*1000))+(t*h-1000*bb).max(0)*y.w<s*S*if s>0{up}else{h}{
                   target=target.min(s*S);continue;
                }
                if 1000*bb<=t*h {done=true;break;}
                up=up.min((1000*bb+t-1)/t);
              }
              if !done{
                if x.size(big).0.max(y.size())<=3{println!("fail L={} my={} hm={} a={} t={} g={}..{} cost={} high={}",385+5*ind,my,up,a,1000*bb/h,gmin,gmax,cost(x,up),high(x,up));}
                ok=false;break;
              }
            }
            if ok{return true;}
        }

    }
    let (size,axis)=x.size(big);
    if size.max(y.size())<=3 {println!("undecided x={x:?} y={y:?} n={n}");return false;}
    if size>=y.size() {
        let mut l=x;let mut r=x;
        l.hi[axis]=(x.lo[axis]+x.hi[axis])/2;r.lo[axis]=l.hi[axis];
        (!l.trim()||visit(l,y,n,big))&&(!r.trim()||visit(r,y,n,big))
    } else {
        let mut l=y;let mut r=y;
        if 3*(y.ii-y.i)>2*(y.ww-y.w) {l.ii=(y.ii+y.i)/2;r.i=l.ii;}
        else {l.ww=(y.ww+y.w)/2;r.w=l.ww;}
        (!l.trim()||visit(x,l,n,big))&&(!r.trim()||visit(x,r,n,big))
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
    assert_eq!(r,319000*s);
    assert_eq!(d,q/2-r);
    assert_eq!(b,534884*s);
    assert!(564801_i128.pow(2)>r);
    assert!(4*b*b>(q+380000_i128.pow(2))*q);
    assert!(4*r*(q-l)<q*q); // 1-1/(4r) < l
    assert!(4*r*(2*q-657725_i128.pow(2))<2*q*q);
    assert!(2*328863>=657725);
    assert!(d*d>102699*s*r);
    assert!(4*(r-q/4)<525358_i128.pow(2));
    assert!(d*d*(r-q/4)>r*r*149043_i128.pow(2));
    assert!(4*(r-q/4)>3*303315_i128.pow(2));
    assert_eq!(2*d,362000*s);
    assert_eq!(3*q/4-r,431000*s);
    assert!(d*s>b*265000);
    assert!(361999*S+303316*225000<431000*S);
    assert!(sq(500000)<3*102699*S);
    assert!(4*(r-q/4)<3*303316_i128.pow(2));
    assert!(250000_i128.pow(2)<3*149043_i128.pow(2));
    assert!(565000_i128.pow(2)>r && 3*720000_i128.pow(2)>4*r);
}

// Rows (tau,L,kappa) derivable from TABLE.
const BASE:&[(Z,Z,Z)]=&[
 (1241,326,2200),(1241,360,1000),(1300,375,1700),(1350,390,1700),(1400,400,1700),
 (1420,410,1700),(1450,420,1700),(1480,430,1700),(1510,440,1700),
 (1550,450,1700),(1610,460,1700),(1650,470,1700),(1690,480,1700),
 (1740,490,1700),(1770,495,1700),(1810,500,1700),(1830,505,1700),(1850,508,0),(1900,510,0),(2100,520,0)
];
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
    {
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
        if 1400*upper-1000*g*S < -180*Q {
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

fn triple(row:[Z;9],lo:[Z;3],hi:[Z;3],n:&mut u64)->bool {
    *n+=1;
    assert!(*n<500_000);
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
    let [t,l,u,e,k,s,c,p,c2]=row;
    if ii<l*1000{return true;}
    upper=upper.min(((ii-l*1000)*10*S+8)/9);
    if upper<lower {return true;}
    let cp=k*((i-u*1000)*S-(9*upper+9)/10).max(0);
    let pole=p==0;
    let top=c==1300;
    let mu=if pole{1400}else{1150};
    let cap=if pole{e}else if top{150}else{220};
    let bound=(t*ww-1000*g)*S+mu*upper-cp;
    if bound < -e*Q {return true;}

    if bound<cap*Q && mu*upper-1000*g*S-(if pole{0}else{cp}) < -e*Q {
       let supported=|v0:Z,v1:Z,ys:Z|{
         let gap=1000*S*g-S*t*ww+(if ys==0 {-e} else {s})*Q;
         let lower=lower.max(gap/mu).max((10*gap+10*k*(i-u*1000)*S)/(10*mu+9*k));
         if lower>upper {return true;}
         let eta=eta.min(rt(2*(v-g*g-lower))+1);
         let cases:&[(Z,Z,Z)]=match (pole,ys) {
            (true,0)=>&[(-200,120,c*1000),(0,450,c2*1000)],
            (true,1)=>&[(200,120,1033828-c*1000)],
            (true,_)=>&[(0,450,1185328-c2*1000)],
            (false,0) if top=>&[(720,665,p*1000),(360,340,c2*1000)],
            (false,0)=>&[(145,525,c*1000),(720,665,p*1000),(0,300,c2*1000)],
            (false,1)=>&[(-145,525,1253904-c*1000)],
            (false,_)=>&[(0,300,1086279-c2*1000)]
         };
         for &(gamma,beta,cap) in cases {
           // In the axis case use the lower bound on u from the first U-plane,
           // or a lower bound valid for u<0 together with the endpoint 0.
           if pole && ys==0 && v1>0 && [v0,v1].into_iter().all(|v|5*(v-c*1000)*(2*beta+gamma)>(cap-v)*1000){return true;}
           if pole && ys==0 && v1>0 && [v0,v1].into_iter().all(|v|{
             let l=5*(v-c*1000);
             let h=((cap-v)*1000).div_euclid(2*beta+gamma)+1;
             [l,l+1,h,h-1].into_iter().all(|u|{
               let w0=(cap-v)*1000-(beta+gamma)*u;
               let top=(w0.abs()+beta-1)/beta;
               let excess=(w-eta).max(0)*(w0.div_euclid(beta)-u);
               let tail=sq(u).max(sq(top)-excess);
               2*(((ii-w)*u).max((i-ww)*u)+gg*v)+2*u*u+tail+v*v-R<2*P+lower
             })
           }){return true;}
           if pole && i>eta && v1>0 && [v0,v1].into_iter().all(|v|{
             let l=(P+lower/2-gg*v).div_euclid(i-eta);
             let h=((cap-v)*1000).div_euclid(2*beta+gamma)+1;
             [l,l+1,0,h,h-1].into_iter().all(|u|{
               let w0=(cap-v)*1000-(beta+gamma)*u;
               let top=(w0.abs()+beta-1)/beta;
               let excess=(w-eta).max(0)*(w0.div_euclid(beta)-u);
               let tail=sq(u).max(sq(top)-excess);
               2*(((ii-w)*u).max((i-ww)*u)+gg*v)+2*u*u+tail+v*v-R<2*P+lower
             })
           }){return true;}
           // Positive u from the diameter and q>0.
           if v1>0 && ii>w && P+lower/2>gg*v1 {
             let gap=|v:Z| (P+lower/2-gg*v)*(2*beta+gamma)-(cap-v)*1000*(ii-w);
             if gap(v0)>0 && gap(v1)>0 {return true;}
             if [v0,v1].into_iter().all(|v|{
               let l=(P+lower/2-gg*v)/(ii-w);
               let h=((cap-v)*1000).div_euclid(2*beta+gamma)+1;
               [l,l+1,h,h-1].into_iter().all(|u|{
                 let w0=(cap-v)*1000-(beta+gamma)*u;
                 let top=(w0.abs()+beta-1)/beta;
                 let excess=(w-eta).max(0)*(w0.div_euclid(beta)-u);
                 let tail=sq(u).max(sq(top)-excess);
                 2*((ii-w)*u+gg*v)+2*u*u+tail+v*v-R<2*P+lower
               })
             }){return true;}
           }
           // Try support multipliers for the current cap.
           let cross=if beta+gamma>0{(ii-w+i-eta)*500/(beta+gamma)}else{g};
           let tail=(ii-w)*1000/(2*beta+gamma);
           for a in [cross,tail,g,gg,200000,300000,400000,500000]{
             if a<=0 || gamma*a>1000*i {continue;}
             let q=(ii-w-((2*beta+gamma)*a)/1000).max(eta-i+(gamma*a+999).div_euclid(1000));
             if a*cap+local(q,gg-a,v0,v1)<P+lower/2 {return true;}
           }
         }
         false
       };
       let pass=|ys:Z|{
         if supported(0,0,ys){return true;}
         let mut st=vec![(10000,500000)];
         while let Some((a,b))=st.pop(){
           if !supported(a,b,ys) {
              if b-a<500 {return false;}
              st.push((a,(a+b)/2));st.push(((a+b)/2,b));
           }
         }
         true
       };
       if pass(0) {
         if top || (t*ww-1000*g)*S<s*Q || (i-u*1000)*10*S>9*upper || ((pole || g>220000)&&pass(1)&&pass(2)){return true;}

       }
    }
    let lo=[i,w,g]; let hi=[ii,ww,gg];
    let widths=[10*(ii-i),10*(ww-w),9*(gg-g)];
    let p=(0..3).max_by_key(|&j| widths[j]).unwrap();
    let mid=(lo[p]+hi[p])/2;
    if mid<=lo[p] {return false;}
    let mut left=hi;let mut right=lo;
    left[p]=mid;right[p]=mid;
    triple(row,lo,left,n) && triple(row,right,hi,n)
}

// Axis choices, in units 10^-3 except for the height cutoff in units S^-1.
const ABASE:&[(Z,Z,Z,Z,Z)]=&[
   (360,1241,1000,0,0),(326,1241,2200,0,0),(317,1182,3000,0,70000),
   (319,1215,3000,0,75000),(322,1241,3000,0,0),
   (320,1235,5000,60,81000),(321,1241,5000,63,0)
];
// tau, L, W, E, kappa, s, C1, unused, C2.
const POLE:&[[Z;9]]=&[
    [1235,320,322,95,5000,60,485,0,570],
    [1241,321,322,93,5000,63,485,0,570]
];
fn verify_tables(){
    constants();
    assert!(4*sq(467392)*11444>10000*Q);
    for (n,a,b,c) in [
        (1033828,200,120,120),(1185328,0,450,450),
        (1253904,145,525,525),(1086279,0,300,300),
        (1700853,720,170,1160),(1261745,360,0,680)
    ] {
        assert!(sq(n)>Q+S*(sq(a)+sq(b)+sq(c)));
    }
    let available=|t:Z,l:Z,k:Z|TABLE.iter().any(|&[tt,ll,_,_,kk,_,_]|tt>=t && ll<=l && kk<=k);
    for &[t,l,w,e,k,z,b] in TABLE{
        assert!(t>1000 && l>0 && k>=0);
        if w==0{assert!(e==0 && k==0 && z==0 && b==0);}
        else {
            assert!(w>l && e>0 && e<=180 && z>0 && b>0);
            assert!(TABLE.iter().any(|&[tt,ll,ww,_,kk,_,_]|
               tt>=t && ll<=w && kk<=k && (ww==0 || ww>w)));
        }
    }
    for &(t,l,k) in BASE {assert!(available(t,l,k));}
    assert!(available(1810,505,1700));
    assert!(available(1241,460,0));
    for &(l,t,k,s,gc) in ABASE {
        assert!(matches!((t,gc),(1182,70000)|(1215,75000)|(1235,81000)|(1241,0)));
        if s==0 {assert!(available(t,l,k));}
        else{
            assert!(POLE.iter().any(|&[tt,ll,w,e,kk,ss,c,p,c2]|
                t==tt && l==ll && k==kk && s==ss && w==322 && e>0 && s>0 &&
                p==0 && c<1200 && c2>0));
            assert!(available(t,322,k));
        }
    }
    assert_eq!(INDEX[0],0);
    assert_eq!(INDEX[24],HOT.len());
    for j in 0..24 {
        assert!(INDEX[j]<=INDEX[j+1]);
        for &[t,l,w,e,k,s,c,p,c2] in &HOT[INDEX[j]..INDEX[j+1]]{
            assert!(l==385+5*j as Z && w==l+5 && t>1000 && k>=0 && e>0 && s>=-e);
            assert!(c<1200 || c==1300);
            assert!(p>0 && p<=1000 && c2>0);
        }
    }
}
// The table stages and the single-row interface start at the same root.
fn base_row(row:[Z;7])->u64 {
    let mut m=0;
    assert!(check(row,[0,0,45000],[565000,720000,500000],&mut m),"{row:?}");
    m
}
fn projection_row(row:[Z;9])->u64 {
    let mut m=0;
    assert!(triple(row,[0,0,45000],[565000,720000,500000],&mut m),"{row:?}");
    m
}
fn main(){
    verify_tables();
    let args:Vec<_>=std::env::args().skip(1).collect();
    if let [key,table,num]=&args[..] {
        assert_eq!(key,"row");
        let i:usize=num.parse().expect("row number");
        assert!(i>0 && i.to_string()==*num);
        let (values,n)=match table.as_str(){
            "TABLE"=>(TABLE[i-1].to_vec(),base_row(TABLE[i-1])),
            "POLE"=>(POLE[i-1].to_vec(),projection_row(POLE[i-1])),
            "HOT"=>(HOT[i-1].to_vec(),projection_row(HOT[i-1])),
            _=>panic!("expected TABLE, POLE or HOT")
        };
        assert!(n>0);
        println!("row {table} {i} {values:?} PASS nodes {n}");
        return;
    }
    assert_eq!(args.len(),1,"expected one stage or row TABLE|POLE|HOT NUMBER");
    let key=&args[0];
    let mut n=0;
    match key.as_str(){
        "base"=>{
            for &row in TABLE{
                n+=base_row(row);
            }
            println!("base rows {}",TABLE.len());
        },
        "rates0"|"rates1"=>{
            let j=if key=="rates0"{0}else{1};
            let mut count=0;
            for (i,&row) in POLE.iter().chain(HOT).enumerate(){
                if i%2!=j{continue;}
                count+=1;
                n+=projection_row(row);
            }
            println!("checked {count} of {} pole + {} hot",POLE.len(),HOT.len());
        },
        _=>{
            let (i,ii)=match key.as_str(){
                "axis"=>(0,565000),"low"=>(0,420000),"mid"=>(420000,450000),
                "high"=>(450000,565000),_=>panic!("unknown stage")
            };
            let mut y=Neg{i,ii,w:0,ww:720000,g:0,gg:0,m:0};
            assert!(y.trim());
            if key=="axis" {
                let mut x=Axis::root();
                assert!(x.trim() && check_axis(x,y,&mut n));
            }else{
                let mut x=Reg::root();
                assert!(x.trim() && visit(x,y,&mut n,key=="high"));
            }
        }
    }
    println!("aligned {key} PASS nodes {n}");
}

// tau, L, W, E, kappa, lambda, beta. Tail rows have W=0.
const TABLE:&[[Z;7]]=&[
    [1182, 317, 319, 106, 3000, 2250, 185],
    [1215, 319, 322, 106, 3000, 2200, 180],
    [1241, 322, 323, 106, 3000, 2450, 180],
    [1241, 323, 326, 106, 3000, 2406, 185],
    [1241, 326, 340, 109, 2200, 2406, 200],
    [1241, 340, 360, 109, 2200, 2062, 230],
    [1241, 360, 390, 100, 1000, 1800, 330],
    [1241, 390, 460, 100, 1000, 1900, 350],
    [1241, 460, 0, 0, 0, 0, 0],
    [1300, 375, 390, 100, 1700, 2050, 350],
    [1350, 390, 400, 110, 1700, 2300, 360],
    [1400, 400, 410, 125, 1700, 2500, 380],
    [1420, 410, 420, 130, 1700, 2250, 390],
    [1450, 420, 430, 130, 1700, 2200, 410],
    [1480, 430, 440, 125, 1700, 2080, 430],
    [1510, 440, 450, 123, 1700, 1900, 435],
    [1550, 450, 460, 110, 1700, 1700, 440],
    [1610, 460, 470, 96, 1700, 1500, 440],
    [1650, 470, 480, 90, 1700, 1200, 440],
    [1690, 480, 490, 75, 1700, 980, 440],
    [1740, 490, 495, 60, 1700, 850, 440],
    [1770, 495, 500, 57, 1700, 800, 440],
    [1810, 500, 508, 50, 1700, 690, 440],
    [1830, 505, 508, 40, 1700, 530, 440],
    [1850, 508, 0, 0, 0, 0, 0],
    [1900, 510, 0, 0, 0, 0, 0],
    [2100, 520, 0, 0, 0, 0, 0],
];

// HOT rows are grouped by [L,W]. C1=1300 denotes only two U-planes.
const INDEX:[usize;25]=[0, 14, 36, 79, 150, 226, 299, 369, 440, 510, 581, 655, 719, 784, 825, 868, 912, 949, 977, 1004, 1031, 1048, 1057, 1062, 1062];
const HOT:&[[Z;9]]=&[
    [1375, 385, 390, 103, 2050, 89, 623, 891, 502],
    [1375, 385, 390, 93, 2050, 77, 628, 893, 505],
    [1375, 385, 390, 83, 2050, 64, 632, 894, 510],
    [1445, 385, 390, 126, 2050, 112, 623, 873, 501],
    [1445, 385, 390, 116, 2050, 100, 627, 875, 505],
    [1498, 385, 390, 143, 2150, 129, 623, 859, 501],
    [1498, 385, 390, 133, 2150, 117, 627, 861, 505],
    [1540, 385, 390, 157, 2150, 143, 623, 849, 501],
    [1540, 385, 390, 147, 2150, 131, 627, 851, 505],
    [1560, 385, 390, 163, 2190, 155, 620, 880, 500],
    [1560, 385, 390, 158, 2190, 150, 621, 881, 501],
    [1560, 385, 390, 152, 2190, 144, 623, 882, 503],
    [1560, 385, 390, 144, 2190, 136, 626, 884, 505],
    [1560, 385, 390, 136, 2190, 128, 629, 885, 507],
    [1380, 390, 395, 100, 1910, 86, 623, 896, 502],
    [1380, 390, 395, 90, 1910, 74, 627, 898, 506],
    [1380, 390, 395, 80, 1910, 61, 632, 899, 511],
    [1380, 390, 395, 65, 1910, 41, 639, 902, 519],
    [1455, 390, 395, 124, 2050, 110, 623, 877, 502],
    [1455, 390, 395, 114, 2050, 98, 627, 879, 506],
    [1455, 390, 395, 104, 2050, 85, 631, 880, 510],
    [1455, 390, 395, 89, 2050, 65, 638, 883, 518],
    [1525, 390, 395, 147, 2050, 133, 623, 859, 501],
    [1525, 390, 395, 137, 2050, 121, 626, 861, 505],
    [1525, 390, 395, 127, 2050, 108, 631, 862, 509],
    [1525, 390, 395, 112, 2050, 88, 637, 864, 516],
    [1578, 390, 395, 164, 2150, 150, 622, 855, 501],
    [1578, 390, 395, 154, 2150, 138, 626, 857, 505],
    [1578, 390, 395, 144, 2150, 125, 630, 858, 509],
    [1620, 390, 395, 177, 2150, 163, 622, 845, 501],
    [1620, 390, 395, 167, 2150, 151, 626, 842, 505],
    [1630, 390, 395, 180, 2190, 172, 621, 833, 500],
    [1630, 390, 395, 175, 2190, 167, 622, 834, 501],
    [1630, 390, 395, 169, 2190, 161, 624, 834, 503],
    [1640, 390, 395, 183, 2190, 175, 621, 832, 500],
    [1640, 390, 395, 178, 2190, 170, 622, 832, 501],
    [1335, 395, 400, 82, 1910, 68, 623, 908, 502],
    [1335, 395, 400, 72, 1910, 56, 627, 910, 506],
    [1335, 395, 400, 62, 1910, 43, 632, 911, 512],
    [1335, 395, 400, 47, 1910, 23, 639, 914, 520],
    [1335, 395, 400, 32, 1910, 2, 646, 916, 530],
    [1410, 395, 400, 105, 1910, 91, 623, 889, 502],
    [1410, 395, 400, 95, 1910, 79, 627, 891, 506],
    [1410, 395, 400, 85, 1910, 66, 631, 892, 511],
    [1410, 395, 400, 70, 1910, 46, 638, 895, 519],
    [1485, 395, 400, 129, 2050, 115, 623, 869, 502],
    [1485, 395, 400, 119, 2050, 103, 627, 871, 506],
    [1485, 395, 400, 109, 2050, 90, 631, 872, 510],
    [1485, 395, 400, 94, 2050, 70, 637, 875, 518],
    [1555, 395, 400, 151, 2050, 137, 622, 851, 502],
    [1555, 395, 400, 141, 2050, 125, 626, 853, 505],
    [1555, 395, 400, 131, 2050, 112, 630, 854, 510],
    [1608, 395, 400, 168, 2150, 154, 622, 847, 501],
    [1608, 395, 400, 158, 2150, 142, 626, 849, 505],
    [1608, 395, 400, 148, 2150, 129, 630, 850, 509],
    [1620, 395, 400, 171, 2180, 164, 619, 849, 500],
    [1620, 395, 400, 166, 2180, 159, 621, 850, 501],
    [1620, 395, 400, 161, 2180, 154, 622, 851, 502],
    [1620, 395, 400, 156, 2180, 149, 624, 851, 504],
    [1620, 395, 400, 151, 2180, 144, 625, 855, 506],
    [1620, 395, 400, 146, 2180, 139, 627, 853, 507],
    [1635, 395, 400, 176, 2180, 169, 619, 846, 499],
    [1635, 395, 400, 171, 2180, 164, 621, 847, 501],
    [1635, 395, 400, 166, 2180, 159, 622, 847, 502],
    [1635, 395, 400, 161, 2180, 154, 624, 848, 504],
    [1635, 395, 400, 151, 2180, 144, 627, 850, 507],
    [1650, 395, 400, 181, 2150, 167, 622, 837, 501],
    [1650, 395, 400, 181, 2180, 174, 619, 840, 499],
    [1650, 395, 400, 176, 2180, 169, 621, 841, 501],
    [1650, 395, 400, 171, 2150, 155, 626, 834, 505],
    [1650, 395, 400, 171, 2180, 164, 622, 842, 502],
    [1650, 395, 400, 166, 2180, 159, 624, 842, 504],
    [1665, 395, 400, 185, 2180, 178, 619, 837, 500],
    [1665, 395, 400, 180, 2180, 173, 621, 838, 501],
    [1665, 395, 400, 175, 2180, 168, 622, 838, 502],
    [1665, 395, 400, 170, 2180, 163, 624, 839, 504],
    [1680, 395, 400, 190, 2190, 182, 620, 828, 500],
    [1680, 395, 400, 185, 2190, 177, 622, 828, 501],
    [1680, 395, 400, 179, 2190, 171, 624, 829, 503],
    [1375, 400, 405, 90, 1910, 76, 623, 900, 502],
    [1375, 400, 405, 80, 1910, 64, 627, 902, 507],
    [1375, 400, 405, 70, 1910, 51, 631, 903, 512],
    [1375, 400, 405, 55, 1910, 31, 638, 906, 521],
    [1375, 400, 405, 40, 1910, 10, 644, 908, 531],
    [1450, 400, 405, 113, 1910, 99, 623, 880, 502],
    [1450, 400, 405, 103, 1910, 87, 626, 882, 506],
    [1450, 400, 405, 93, 1910, 74, 631, 883, 511],
    [1450, 400, 405, 78, 1910, 54, 637, 886, 520],
    [1525, 400, 405, 136, 2050, 122, 622, 861, 502],
    [1525, 400, 405, 126, 2050, 110, 626, 863, 506],
    [1525, 400, 405, 116, 2050, 97, 630, 864, 511],
    [1525, 400, 405, 101, 2050, 77, 636, 867, 519],
    [1564, 400, 405, 148, 2120, 137, 621, 867, 501],
    [1564, 400, 405, 140, 2120, 128, 624, 867, 504],
    [1564, 400, 405, 131, 2120, 116, 628, 869, 508],
    [1564, 400, 405, 120, 2120, 102, 632, 870, 513],
    [1564, 400, 405, 106, 2120, 86, 637, 872, 520],
    [1591, 400, 405, 156, 2180, 147, 620, 856, 500],
    [1591, 400, 405, 150, 2180, 141, 622, 857, 502],
    [1591, 400, 405, 144, 2180, 135, 624, 861, 504],
    [1591, 400, 405, 138, 2180, 129, 625, 862, 506],
    [1591, 400, 405, 131, 2180, 122, 627, 869, 509],
    [1595, 400, 405, 158, 2050, 144, 622, 853, 502],
    [1595, 400, 405, 148, 2050, 132, 626, 855, 506],
    [1595, 400, 405, 138, 2050, 119, 630, 856, 510],
    [1595, 400, 405, 123, 2050, 99, 636, 853, 518],
    [1616, 400, 405, 164, 2180, 155, 620, 851, 500],
    [1616, 400, 405, 158, 2180, 149, 622, 852, 502],
    [1616, 400, 405, 152, 2180, 143, 623, 853, 504],
    [1616, 400, 405, 146, 2180, 137, 625, 854, 506],
    [1616, 400, 405, 139, 2180, 130, 627, 858, 508],
    [1623, 400, 405, 166, 2120, 155, 621, 849, 501],
    [1623, 400, 405, 158, 2120, 146, 624, 849, 504],
    [1623, 400, 405, 149, 2120, 134, 628, 846, 508],
    [1623, 400, 405, 138, 2120, 120, 632, 847, 513],
    [1641, 400, 405, 166, 2180, 157, 621, 847, 502],
    [1641, 400, 405, 160, 2180, 151, 623, 848, 504],
    [1641, 400, 405, 154, 2180, 145, 625, 849, 506],
    [1641, 400, 405, 147, 2180, 138, 627, 850, 508],
    [1648, 400, 405, 174, 2150, 160, 622, 839, 502],
    [1648, 400, 405, 164, 2150, 148, 626, 836, 505],
    [1648, 400, 405, 154, 2150, 135, 629, 837, 510],
    [1650, 400, 405, 174, 2180, 167, 619, 843, 500],
    [1650, 400, 405, 169, 2180, 162, 621, 844, 501],
    [1650, 400, 405, 164, 2180, 157, 622, 845, 503],
    [1650, 400, 405, 159, 2180, 152, 624, 845, 504],
    [1650, 400, 405, 154, 2180, 147, 625, 846, 506],
    [1650, 400, 405, 149, 2180, 142, 627, 847, 508],
    [1665, 400, 405, 179, 2180, 172, 619, 840, 500],
    [1665, 400, 405, 174, 2180, 167, 621, 838, 501],
    [1665, 400, 405, 169, 2180, 162, 622, 841, 503],
    [1665, 400, 405, 164, 2180, 157, 624, 842, 504],
    [1665, 400, 405, 159, 2180, 152, 625, 843, 506],
    [1665, 400, 405, 154, 2180, 147, 626, 844, 507],
    [1670, 400, 405, 181, 2120, 170, 621, 833, 501],
    [1670, 400, 405, 173, 2120, 161, 624, 834, 503],
    [1680, 400, 405, 184, 2180, 177, 619, 834, 499],
    [1680, 400, 405, 179, 2180, 172, 620, 838, 501],
    [1680, 400, 405, 174, 2180, 167, 622, 836, 502],
    [1680, 400, 405, 169, 2180, 162, 623, 839, 504],
    [1680, 400, 405, 164, 2180, 157, 625, 837, 506],
    [1690, 400, 405, 187, 2150, 173, 622, 822, 501],
    [1695, 400, 405, 188, 2180, 181, 619, 831, 500],
    [1695, 400, 405, 183, 2180, 176, 621, 829, 502],
    [1695, 400, 405, 178, 2180, 171, 622, 832, 503],
    [1703, 400, 405, 187, 2267, 179, 621, 826, 500],
    [1710, 400, 405, 193, 2190, 185, 620, 823, 500],
    [1710, 400, 405, 188, 2190, 180, 622, 822, 501],
    [1710, 400, 405, 182, 2190, 174, 623, 824, 503],
    [1716, 400, 405, 191, 2266, 184, 621, 820, 500],
    [1405, 405, 410, 94, 1910, 80, 623, 895, 502],
    [1405, 405, 410, 84, 1910, 68, 626, 897, 507],
    [1405, 405, 410, 74, 1910, 55, 631, 898, 513],
    [1405, 405, 410, 59, 1910, 35, 637, 901, 522],
    [1405, 405, 410, 44, 1910, 14, 643, 903, 532],
    [1480, 405, 410, 117, 1910, 103, 622, 876, 502],
    [1480, 405, 410, 107, 1910, 91, 626, 878, 507],
    [1480, 405, 410, 97, 1910, 78, 630, 879, 512],
    [1480, 405, 410, 82, 1910, 58, 636, 882, 521],
    [1480, 405, 410, 67, 1910, 37, 642, 884, 530],
    [1555, 405, 410, 139, 2050, 125, 622, 856, 502],
    [1555, 405, 410, 129, 2050, 113, 626, 858, 506],
    [1555, 405, 410, 119, 2050, 100, 630, 859, 512],
    [1555, 405, 410, 104, 2050, 80, 636, 862, 520],
    [1594, 405, 410, 151, 2120, 140, 621, 853, 501],
    [1594, 405, 410, 143, 2120, 131, 624, 859, 504],
    [1594, 405, 410, 134, 2120, 119, 628, 855, 508],
    [1594, 405, 410, 123, 2120, 105, 632, 861, 514],
    [1594, 405, 410, 109, 2120, 89, 636, 863, 521],
    [1621, 405, 410, 159, 2180, 150, 620, 850, 500],
    [1621, 405, 410, 153, 2180, 144, 621, 854, 502],
    [1621, 405, 410, 147, 2180, 138, 623, 855, 504],
    [1621, 405, 410, 141, 2180, 132, 625, 854, 507],
    [1621, 405, 410, 134, 2180, 125, 627, 858, 509],
    [1625, 405, 410, 160, 2050, 146, 622, 849, 502],
    [1625, 405, 410, 150, 2050, 134, 626, 846, 506],
    [1625, 405, 410, 140, 2050, 121, 629, 847, 511],
    [1625, 405, 410, 125, 2050, 101, 635, 849, 519],
    [1646, 405, 410, 167, 2180, 158, 620, 845, 500],
    [1646, 405, 410, 161, 2180, 152, 621, 846, 502],
    [1646, 405, 410, 155, 2180, 146, 623, 847, 504],
    [1646, 405, 410, 149, 2180, 140, 625, 849, 506],
    [1646, 405, 410, 142, 2180, 133, 627, 850, 509],
    [1653, 405, 410, 169, 2120, 158, 621, 840, 501],
    [1653, 405, 410, 161, 2120, 149, 624, 841, 504],
    [1653, 405, 410, 152, 2120, 137, 627, 842, 508],
    [1653, 405, 410, 141, 2120, 123, 631, 843, 513],
    [1671, 405, 410, 174, 2180, 165, 620, 840, 500],
    [1671, 405, 410, 168, 2180, 159, 621, 841, 502],
    [1671, 405, 410, 162, 2180, 153, 623, 842, 504],
    [1671, 405, 410, 156, 2180, 147, 625, 841, 506],
    [1671, 405, 410, 149, 2180, 140, 627, 842, 509],
    [1675, 405, 410, 176, 2180, 169, 619, 838, 500],
    [1675, 405, 410, 171, 2180, 164, 620, 839, 501],
    [1675, 405, 410, 166, 2180, 159, 622, 839, 503],
    [1675, 405, 410, 161, 2180, 154, 623, 843, 504],
    [1675, 405, 410, 156, 2180, 149, 625, 841, 506],
    [1678, 405, 410, 176, 2150, 162, 622, 831, 502],
    [1678, 405, 410, 166, 2150, 150, 626, 828, 506],
    [1690, 405, 410, 180, 2180, 173, 619, 835, 500],
    [1690, 405, 410, 175, 2180, 168, 620, 836, 501],
    [1690, 405, 410, 170, 2180, 163, 622, 837, 503],
    [1690, 405, 410, 165, 2180, 158, 623, 837, 504],
    [1690, 405, 410, 160, 2180, 153, 625, 838, 506],
    [1694, 405, 410, 181, 2180, 172, 620, 833, 500],
    [1694, 405, 410, 175, 2180, 166, 621, 834, 502],
    [1694, 405, 410, 169, 2180, 160, 623, 835, 504],
    [1694, 405, 410, 163, 2180, 154, 625, 836, 506],
    [1700, 405, 410, 183, 2120, 172, 621, 829, 501],
    [1700, 405, 410, 175, 2120, 163, 624, 825, 504],
    [1700, 405, 410, 166, 2120, 151, 627, 826, 508],
    [1705, 405, 410, 185, 2180, 178, 619, 832, 500],
    [1705, 405, 410, 180, 2180, 173, 620, 833, 501],
    [1705, 405, 410, 175, 2180, 168, 622, 830, 503],
    [1705, 405, 410, 170, 2180, 163, 623, 834, 504],
    [1715, 405, 410, 188, 2180, 179, 619, 828, 500],
    [1720, 405, 410, 189, 2150, 175, 622, 817, 502],
    [1720, 405, 410, 189, 2180, 182, 619, 826, 500],
    [1720, 405, 410, 184, 2180, 177, 620, 827, 501],
    [1720, 405, 410, 179, 2180, 172, 622, 828, 503],
    [1725, 405, 410, 186, 2266, 181, 621, 823, 499],
    [1727, 405, 410, 186, 2251, 179, 621, 821, 500],
    [1733, 405, 410, 188, 2251, 181, 621, 820, 500],
    [1735, 405, 410, 194, 2190, 186, 620, 820, 500],
    [1735, 405, 410, 189, 2190, 181, 622, 817, 501],
    [1735, 405, 410, 183, 2190, 175, 623, 818, 503],
    [1435, 410, 415, 98, 1910, 84, 622, 891, 503],
    [1435, 410, 415, 88, 1910, 72, 626, 893, 507],
    [1435, 410, 415, 78, 1910, 59, 630, 894, 513],
    [1435, 410, 415, 63, 1910, 39, 636, 897, 523],
    [1435, 410, 415, 48, 1910, 18, 642, 899, 533],
    [1510, 410, 415, 120, 1910, 106, 622, 871, 502],
    [1510, 410, 415, 110, 1910, 94, 626, 873, 507],
    [1510, 410, 415, 100, 1910, 81, 630, 874, 513],
    [1510, 410, 415, 85, 1910, 61, 635, 877, 522],
    [1510, 410, 415, 70, 1910, 40, 641, 879, 532],
    [1585, 410, 415, 142, 2050, 128, 622, 857, 502],
    [1585, 410, 415, 132, 2050, 116, 626, 859, 507],
    [1585, 410, 415, 122, 2050, 103, 629, 860, 512],
    [1585, 410, 415, 107, 2050, 83, 635, 863, 521],
    [1624, 410, 415, 153, 2120, 142, 621, 850, 501],
    [1624, 410, 415, 145, 2120, 133, 624, 851, 505],
    [1624, 410, 415, 136, 2120, 121, 627, 852, 509],
    [1624, 410, 415, 125, 2120, 107, 631, 853, 515],
    [1624, 410, 415, 111, 2120, 91, 636, 855, 522],
    [1651, 410, 415, 161, 2180, 152, 620, 846, 501],
    [1651, 410, 415, 155, 2180, 146, 621, 847, 503],
    [1651, 410, 415, 149, 2180, 140, 623, 848, 505],
    [1651, 410, 415, 143, 2180, 134, 625, 849, 507],
    [1651, 410, 415, 136, 2180, 127, 627, 850, 510],
    [1655, 410, 415, 163, 2050, 149, 622, 842, 502],
    [1655, 410, 415, 153, 2050, 137, 625, 844, 506],
    [1655, 410, 415, 143, 2050, 124, 629, 840, 511],
    [1655, 410, 415, 128, 2050, 104, 634, 842, 520],
    [1674, 410, 415, 168, 2190, 161, 620, 841, 499],
    [1674, 410, 415, 162, 2190, 155, 622, 842, 501],
    [1676, 410, 415, 169, 2180, 160, 620, 838, 500],
    [1676, 410, 415, 163, 2180, 154, 621, 842, 502],
    [1676, 410, 415, 157, 2180, 148, 623, 843, 505],
    [1676, 410, 415, 151, 2180, 142, 625, 844, 507],
    [1676, 410, 415, 144, 2180, 135, 626, 845, 509],
    [1683, 410, 415, 171, 2120, 160, 621, 837, 501],
    [1683, 410, 415, 163, 2120, 151, 624, 833, 504],
    [1683, 410, 415, 154, 2120, 139, 627, 834, 509],
    [1683, 410, 415, 143, 2120, 125, 631, 835, 514],
    [1701, 410, 415, 176, 2180, 167, 620, 833, 501],
    [1701, 410, 415, 170, 2180, 161, 621, 837, 503],
    [1701, 410, 415, 164, 2180, 155, 623, 835, 505],
    [1701, 410, 415, 158, 2180, 149, 625, 836, 507],
    [1701, 410, 415, 151, 2180, 142, 626, 840, 509],
    [1708, 410, 415, 178, 2150, 164, 622, 826, 502],
    [1708, 410, 415, 168, 2150, 152, 625, 828, 506],
    [1710, 410, 415, 179, 2190, 172, 620, 832, 499],
    [1710, 410, 415, 173, 2190, 166, 622, 832, 501],
    [1724, 410, 415, 183, 2180, 174, 620, 828, 500],
    [1724, 410, 415, 177, 2180, 168, 621, 829, 502],
    [1724, 410, 415, 171, 2180, 162, 623, 830, 504],
    [1724, 410, 415, 165, 2180, 156, 624, 831, 507],
    [1730, 410, 415, 185, 2120, 174, 621, 821, 501],
    [1730, 410, 415, 177, 2120, 165, 623, 822, 504],
    [1740, 410, 415, 188, 2180, 181, 619, 825, 500],
    [1740, 410, 415, 183, 2180, 176, 620, 826, 501],
    [1740, 410, 415, 178, 2180, 171, 622, 824, 503],
    [1740, 410, 415, 173, 2180, 166, 623, 827, 505],
    [1745, 410, 415, 189, 2180, 180, 620, 821, 500],
    [1745, 410, 415, 183, 2180, 174, 621, 822, 502],
    [1745, 410, 415, 177, 2180, 168, 623, 823, 504],
    [1750, 410, 415, 191, 2150, 177, 622, 812, 502],
    [1750, 410, 415, 191, 2190, 184, 620, 820, 499],
    [1750, 410, 415, 186, 2200, 178, 621, 820, 502],
    [1750, 410, 415, 185, 2190, 178, 621, 822, 501],
    [1755, 410, 415, 192, 2190, 184, 620, 818, 500],
    [1755, 410, 415, 187, 2190, 179, 622, 817, 502],
    [1755, 410, 415, 187, 2200, 181, 620, 820, 501],
    [1755, 410, 415, 181, 2190, 173, 623, 818, 504],
    [1755, 410, 415, 181, 2190, 173, 622, 822, 504],
    [1755, 410, 415, 173, 2190, 165, 625, 818, 507],
    [1755, 410, 415, 173, 2190, 165, 624, 823, 507],
    [1761, 410, 415, 189, 2234, 182, 621, 814, 500],
    [1455, 415, 420, 98, 1910, 84, 622, 888, 503],
    [1455, 415, 420, 88, 1910, 72, 626, 890, 508],
    [1455, 415, 420, 78, 1910, 59, 630, 891, 514],
    [1455, 415, 420, 63, 1910, 39, 635, 894, 524],
    [1455, 415, 420, 48, 1910, 18, 641, 896, 535],
    [1455, 415, 420, 23, 1910, -12, 650, 900, 551],
    [1530, 415, 420, 119, 1910, 105, 622, 868, 503],
    [1530, 415, 420, 109, 1910, 93, 626, 870, 508],
    [1530, 415, 420, 99, 1910, 80, 629, 871, 514],
    [1530, 415, 420, 84, 1910, 60, 635, 874, 523],
    [1530, 415, 420, 69, 1910, 39, 641, 876, 534],
    [1605, 415, 420, 141, 2050, 127, 622, 854, 503],
    [1605, 415, 420, 131, 2050, 115, 625, 856, 507],
    [1605, 415, 420, 121, 2050, 102, 629, 857, 513],
    [1605, 415, 420, 106, 2050, 82, 634, 860, 522],
    [1644, 415, 420, 152, 2120, 141, 621, 845, 502],
    [1644, 415, 420, 144, 2120, 132, 624, 846, 505],
    [1644, 415, 420, 135, 2120, 120, 627, 847, 510],
    [1644, 415, 420, 124, 2120, 106, 631, 849, 516],
    [1644, 415, 420, 110, 2120, 90, 635, 850, 523],
    [1671, 415, 420, 160, 2180, 151, 620, 842, 501],
    [1671, 415, 420, 154, 2180, 145, 621, 846, 503],
    [1671, 415, 420, 148, 2180, 139, 623, 847, 505],
    [1671, 415, 420, 142, 2180, 133, 624, 848, 508],
    [1671, 415, 420, 135, 2180, 126, 626, 849, 510],
    [1674, 415, 420, 161, 2190, 154, 620, 843, 499],
    [1674, 415, 420, 155, 2190, 148, 622, 844, 501],
    [1675, 415, 420, 161, 2050, 147, 622, 837, 503],
    [1675, 415, 420, 151, 2050, 135, 625, 839, 507],
    [1675, 415, 420, 141, 2050, 122, 629, 840, 513],
    [1675, 415, 420, 126, 2050, 102, 634, 842, 521],
    [1696, 415, 420, 167, 2180, 158, 620, 837, 501],
    [1696, 415, 420, 161, 2180, 152, 621, 841, 503],
    [1696, 415, 420, 155, 2180, 146, 623, 839, 505],
    [1696, 415, 420, 149, 2180, 140, 624, 843, 508],
    [1696, 415, 420, 142, 2180, 133, 626, 844, 510],
    [1703, 415, 420, 169, 2120, 158, 621, 832, 501],
    [1703, 415, 420, 161, 2120, 149, 624, 833, 505],
    [1703, 415, 420, 152, 2120, 137, 627, 834, 510],
    [1703, 415, 420, 141, 2120, 123, 630, 836, 515],
    [1710, 415, 420, 171, 2190, 164, 620, 835, 499],
    [1710, 415, 420, 165, 2190, 158, 622, 836, 501],
    [1721, 415, 420, 175, 2180, 166, 619, 832, 500],
    [1721, 415, 420, 169, 2180, 160, 621, 833, 503],
    [1721, 415, 420, 163, 2180, 154, 623, 834, 505],
    [1721, 415, 420, 157, 2180, 148, 624, 835, 507],
    [1721, 415, 420, 150, 2180, 141, 626, 836, 510],
    [1728, 415, 420, 177, 2150, 163, 622, 826, 502],
    [1728, 415, 420, 167, 2150, 151, 625, 823, 507],
    [1728, 415, 420, 157, 2150, 138, 628, 824, 512],
    [1744, 415, 420, 181, 2180, 172, 619, 827, 501],
    [1744, 415, 420, 175, 2180, 166, 621, 828, 503],
    [1744, 415, 420, 169, 2180, 160, 623, 829, 505],
    [1744, 415, 420, 163, 2180, 154, 624, 830, 507],
    [1744, 415, 420, 156, 2180, 147, 626, 829, 510],
    [1750, 415, 420, 183, 2120, 172, 621, 822, 501],
    [1750, 415, 420, 183, 2190, 176, 620, 825, 499],
    [1750, 415, 420, 177, 2190, 170, 621, 827, 501],
    [1750, 415, 420, 175, 2120, 163, 623, 823, 505],
    [1750, 415, 420, 166, 2120, 151, 626, 819, 509],
    [1765, 415, 420, 187, 2180, 178, 619, 823, 501],
    [1765, 415, 420, 181, 2180, 172, 621, 821, 503],
    [1765, 415, 420, 175, 2180, 166, 623, 822, 505],
    [1765, 415, 420, 169, 2180, 160, 624, 823, 507],
    [1765, 415, 420, 162, 2180, 153, 626, 825, 510],
    [1770, 415, 420, 184, 2190, 176, 620, 822, 502],
    [1770, 415, 420, 179, 2150, 163, 625, 804, 507],
    [1770, 415, 420, 178, 2190, 170, 622, 823, 504],
    [1770, 415, 420, 170, 2190, 162, 624, 824, 507],
    [1770, 415, 420, 162, 2190, 154, 626, 824, 510],
    [1475, 420, 425, 97, 1910, 83, 622, 885, 504],
    [1475, 420, 425, 87, 1910, 71, 626, 887, 509],
    [1475, 420, 425, 77, 1910, 58, 629, 888, 516],
    [1475, 420, 425, 62, 1910, 38, 635, 891, 526],
    [1475, 420, 425, 47, 1910, 17, 641, 893, 538],
    [1475, 420, 425, 22, 1910, -13, 650, 897, 555],
    [1550, 420, 425, 118, 1910, 104, 622, 865, 503],
    [1550, 420, 425, 108, 1910, 92, 625, 867, 509],
    [1550, 420, 425, 98, 1910, 79, 629, 868, 515],
    [1550, 420, 425, 83, 1910, 59, 634, 871, 525],
    [1550, 420, 425, 68, 1910, 38, 640, 873, 536],
    [1550, 420, 425, 43, 1910, 8, 648, 877, 552],
    [1625, 420, 425, 140, 2050, 126, 622, 851, 503],
    [1625, 420, 425, 130, 2050, 114, 625, 853, 508],
    [1625, 420, 425, 120, 2050, 101, 628, 859, 514],
    [1625, 420, 425, 105, 2050, 81, 634, 857, 523],
    [1625, 420, 425, 90, 2050, 60, 639, 859, 534],
    [1664, 420, 425, 151, 2120, 140, 621, 841, 502],
    [1664, 420, 425, 143, 2120, 131, 623, 842, 505],
    [1664, 420, 425, 134, 2120, 119, 626, 843, 510],
    [1664, 420, 425, 123, 2120, 105, 630, 844, 517],
    [1664, 420, 425, 109, 2120, 89, 634, 846, 524],
    [1674, 420, 425, 153, 2190, 146, 620, 846, 499],
    [1674, 420, 425, 147, 2190, 140, 622, 847, 502],
    [1691, 420, 425, 158, 2180, 149, 619, 841, 501],
    [1691, 420, 425, 152, 2180, 143, 621, 842, 503],
    [1691, 420, 425, 146, 2180, 137, 623, 843, 506],
    [1691, 420, 425, 140, 2180, 131, 624, 844, 508],
    [1691, 420, 425, 133, 2180, 124, 626, 845, 511],
    [1695, 420, 425, 159, 2050, 145, 622, 837, 503],
    [1695, 420, 425, 149, 2050, 133, 625, 839, 508],
    [1695, 420, 425, 139, 2050, 120, 628, 840, 514],
    [1695, 420, 425, 124, 2050, 100, 633, 842, 523],
    [1710, 420, 425, 164, 2190, 157, 620, 838, 499],
    [1710, 420, 425, 158, 2190, 151, 621, 840, 501],
    [1716, 420, 425, 165, 2180, 156, 619, 836, 501],
    [1716, 420, 425, 159, 2180, 150, 621, 837, 503],
    [1716, 420, 425, 153, 2180, 144, 623, 838, 506],
    [1716, 420, 425, 147, 2180, 138, 624, 839, 508],
    [1716, 420, 425, 140, 2180, 131, 626, 840, 511],
    [1723, 420, 425, 167, 2120, 156, 621, 828, 502],
    [1723, 420, 425, 159, 2120, 147, 623, 829, 505],
    [1723, 420, 425, 150, 2120, 135, 626, 830, 510],
    [1723, 420, 425, 139, 2120, 121, 630, 831, 517],
    [1741, 420, 425, 172, 2180, 163, 619, 831, 501],
    [1741, 420, 425, 166, 2180, 157, 621, 832, 503],
    [1741, 420, 425, 160, 2180, 151, 623, 833, 506],
    [1741, 420, 425, 154, 2180, 145, 624, 834, 508],
    [1741, 420, 425, 147, 2180, 138, 626, 835, 511],
    [1748, 420, 425, 174, 2150, 160, 622, 826, 503],
    [1748, 420, 425, 164, 2150, 148, 625, 823, 508],
    [1748, 420, 425, 154, 2150, 135, 628, 824, 513],
    [1750, 420, 425, 175, 2190, 168, 620, 829, 499],
    [1750, 420, 425, 169, 2190, 162, 621, 831, 501],
    [1764, 420, 425, 179, 2180, 170, 619, 826, 501],
    [1764, 420, 425, 173, 2180, 164, 621, 827, 503],
    [1764, 420, 425, 167, 2180, 158, 622, 828, 505],
    [1764, 420, 425, 161, 2180, 152, 624, 829, 508],
    [1764, 420, 425, 154, 2180, 145, 626, 828, 511],
    [1770, 420, 425, 181, 2120, 170, 621, 818, 501],
    [1770, 420, 425, 173, 2120, 161, 623, 819, 505],
    [1770, 420, 425, 164, 2120, 149, 626, 820, 510],
    [1770, 420, 425, 153, 2120, 135, 629, 821, 516],
    [1780, 420, 425, 183, 2190, 175, 619, 823, 501],
    [1780, 420, 425, 178, 2190, 170, 620, 823, 502],
    [1780, 420, 425, 172, 2190, 164, 622, 825, 505],
    [1780, 420, 425, 164, 2190, 156, 624, 826, 508],
    [1780, 420, 425, 156, 2190, 148, 626, 827, 511],
    [1785, 420, 425, 185, 2180, 176, 619, 822, 501],
    [1785, 420, 425, 179, 2180, 170, 621, 823, 503],
    [1790, 420, 425, 186, 2150, 172, 622, 812, 503],
    [1485, 425, 430, 93, 1910, 79, 622, 883, 504],
    [1485, 425, 430, 83, 1910, 67, 625, 885, 510],
    [1485, 425, 430, 73, 1910, 54, 629, 886, 517],
    [1485, 425, 430, 58, 1910, 34, 635, 889, 528],
    [1485, 425, 430, 43, 1910, 13, 640, 891, 540],
    [1485, 425, 430, 18, 1910, -17, 653, 895, 558],
    [1560, 425, 430, 114, 1910, 100, 622, 864, 504],
    [1560, 425, 430, 104, 1910, 88, 625, 866, 510],
    [1560, 425, 430, 94, 1910, 75, 629, 867, 516],
    [1560, 425, 430, 79, 1910, 55, 634, 870, 527],
    [1560, 425, 430, 64, 1910, 34, 639, 872, 538],
    [1560, 425, 430, 39, 1910, 4, 651, 876, 555],
    [1635, 425, 430, 135, 2050, 121, 622, 849, 503],
    [1635, 425, 430, 125, 2050, 109, 625, 856, 509],
    [1635, 425, 430, 115, 2050, 96, 628, 857, 515],
    [1635, 425, 430, 100, 2050, 76, 633, 860, 526],
    [1635, 425, 430, 85, 2050, 55, 638, 862, 537],
    [1674, 425, 430, 145, 2120, 134, 621, 839, 502],
    [1674, 425, 430, 145, 2190, 138, 620, 848, 500],
    [1674, 425, 430, 139, 2190, 132, 622, 849, 502],
    [1674, 425, 430, 137, 2120, 125, 623, 840, 506],
    [1674, 425, 430, 128, 2120, 113, 626, 841, 512],
    [1674, 425, 430, 117, 2120, 99, 630, 843, 519],
    [1674, 425, 430, 103, 2120, 83, 634, 844, 527],
    [1701, 425, 430, 153, 2180, 144, 619, 839, 501],
    [1701, 425, 430, 147, 2180, 138, 621, 840, 504],
    [1701, 425, 430, 141, 2180, 132, 622, 841, 506],
    [1701, 425, 430, 135, 2180, 126, 624, 843, 509],
    [1701, 425, 430, 128, 2180, 119, 626, 844, 512],
    [1705, 425, 430, 154, 2050, 140, 622, 837, 503],
    [1705, 425, 430, 144, 2050, 128, 625, 839, 509],
    [1705, 425, 430, 134, 2050, 115, 628, 840, 515],
    [1705, 425, 430, 119, 2050, 95, 633, 842, 525],
    [1705, 425, 430, 104, 2050, 74, 638, 845, 535],
    [1710, 425, 430, 155, 2190, 148, 620, 841, 500],
    [1710, 425, 430, 149, 2190, 142, 621, 843, 502],
    [1726, 425, 430, 160, 2180, 151, 619, 834, 501],
    [1726, 425, 430, 154, 2180, 145, 621, 835, 504],
    [1726, 425, 430, 148, 2180, 139, 622, 836, 506],
    [1726, 425, 430, 142, 2180, 133, 624, 838, 509],
    [1726, 425, 430, 135, 2180, 126, 626, 839, 512],
    [1733, 425, 430, 162, 2120, 151, 621, 826, 502],
    [1733, 425, 430, 154, 2120, 142, 623, 827, 506],
    [1733, 425, 430, 145, 2120, 130, 626, 828, 511],
    [1733, 425, 430, 134, 2120, 116, 629, 830, 518],
    [1750, 425, 430, 166, 2190, 159, 620, 833, 500],
    [1750, 425, 430, 160, 2190, 153, 621, 835, 502],
    [1751, 425, 430, 167, 2180, 158, 619, 829, 501],
    [1751, 425, 430, 161, 2180, 152, 621, 830, 504],
    [1751, 425, 430, 155, 2180, 146, 622, 831, 506],
    [1751, 425, 430, 149, 2180, 140, 624, 833, 509],
    [1751, 425, 430, 142, 2180, 133, 625, 834, 512],
    [1758, 425, 430, 169, 2150, 155, 621, 826, 503],
    [1758, 425, 430, 159, 2150, 143, 624, 828, 508],
    [1758, 425, 430, 149, 2150, 130, 628, 829, 514],
    [1774, 425, 430, 173, 2180, 164, 619, 825, 501],
    [1774, 425, 430, 167, 2180, 158, 621, 826, 504],
    [1774, 425, 430, 161, 2180, 152, 622, 827, 506],
    [1774, 425, 430, 155, 2180, 146, 624, 828, 509],
    [1774, 425, 430, 148, 2180, 139, 625, 829, 512],
    [1780, 425, 430, 175, 2120, 164, 621, 816, 502],
    [1780, 425, 430, 167, 2120, 155, 623, 817, 506],
    [1780, 425, 430, 158, 2120, 143, 626, 818, 511],
    [1790, 425, 430, 177, 2190, 169, 619, 821, 501],
    [1790, 425, 430, 172, 2190, 164, 620, 822, 503],
    [1790, 425, 430, 166, 2190, 158, 622, 823, 505],
    [1795, 425, 430, 179, 2180, 170, 619, 821, 501],
    [1795, 425, 430, 173, 2180, 164, 621, 822, 503],
    [1795, 425, 430, 167, 2180, 158, 622, 823, 506],
    [1800, 425, 430, 180, 2150, 166, 622, 817, 503],
    [1495, 430, 435, 89, 1910, 75, 622, 882, 505],
    [1495, 430, 435, 79, 1910, 63, 625, 884, 511],
    [1495, 430, 435, 69, 1910, 50, 629, 885, 519],
    [1495, 430, 435, 54, 1910, 30, 634, 888, 531],
    [1495, 430, 435, 39, 1910, 9, 642, 890, 543],
    [1495, 430, 435, 14, 1910, -14, 652, 894, 558],
    [1570, 430, 435, 109, 1910, 95, 622, 872, 505],
    [1570, 430, 435, 99, 1910, 83, 625, 874, 511],
    [1570, 430, 435, 89, 1910, 70, 628, 875, 518],
    [1570, 430, 435, 74, 1910, 50, 633, 878, 529],
    [1570, 430, 435, 59, 1910, 29, 641, 880, 542],
    [1570, 430, 435, 34, 1910, -1, 654, 884, 559],
    [1645, 430, 435, 129, 2050, 115, 622, 853, 504],
    [1645, 430, 435, 119, 2050, 103, 625, 855, 510],
    [1645, 430, 435, 109, 2050, 90, 628, 856, 517],
    [1645, 430, 435, 94, 2050, 70, 633, 859, 528],
    [1645, 430, 435, 79, 2050, 49, 639, 861, 540],
    [1674, 430, 435, 137, 2190, 130, 620, 850, 500],
    [1674, 430, 435, 131, 2190, 124, 621, 852, 503],
    [1684, 430, 435, 140, 2120, 129, 621, 839, 503],
    [1684, 430, 435, 132, 2120, 120, 623, 840, 507],
    [1684, 430, 435, 123, 2120, 108, 626, 841, 513],
    [1684, 430, 435, 112, 2120, 94, 629, 843, 520],
    [1684, 430, 435, 98, 2120, 78, 633, 844, 529],
    [1710, 430, 435, 147, 2190, 140, 620, 844, 500],
    [1710, 430, 435, 141, 2190, 134, 621, 846, 502],
    [1711, 430, 435, 147, 2180, 138, 619, 840, 502],
    [1711, 430, 435, 141, 2180, 132, 621, 841, 504],
    [1711, 430, 435, 135, 2180, 126, 622, 842, 507],
    [1711, 430, 435, 129, 2180, 120, 624, 843, 510],
    [1711, 430, 435, 122, 2180, 113, 625, 844, 514],
    [1715, 430, 435, 148, 2050, 134, 622, 837, 504],
    [1715, 430, 435, 138, 2050, 122, 625, 839, 510],
    [1715, 430, 435, 128, 2050, 109, 628, 845, 516],
    [1715, 430, 435, 113, 2050, 89, 632, 847, 527],
    [1736, 430, 435, 154, 2180, 145, 619, 835, 501],
    [1736, 430, 435, 148, 2180, 139, 621, 836, 504],
    [1736, 430, 435, 142, 2180, 133, 622, 837, 507],
    [1736, 430, 435, 136, 2180, 127, 624, 838, 510],
    [1736, 430, 435, 129, 2180, 120, 625, 839, 514],
    [1743, 430, 435, 156, 2120, 145, 621, 826, 502],
    [1743, 430, 435, 148, 2120, 136, 623, 827, 507],
    [1743, 430, 435, 139, 2120, 124, 626, 828, 512],
    [1750, 430, 435, 158, 2190, 151, 620, 837, 499],
    [1750, 430, 435, 152, 2190, 145, 621, 838, 502],
    [1761, 430, 435, 161, 2180, 152, 619, 830, 501],
    [1761, 430, 435, 155, 2180, 146, 621, 831, 504],
    [1761, 430, 435, 149, 2180, 140, 622, 832, 507],
    [1761, 430, 435, 143, 2180, 134, 623, 833, 510],
    [1761, 430, 435, 136, 2180, 127, 625, 834, 513],
    [1768, 430, 435, 162, 2150, 148, 622, 831, 504],
    [1768, 430, 435, 152, 2150, 136, 624, 833, 510],
    [1768, 430, 435, 142, 2150, 123, 627, 834, 516],
    [1784, 430, 435, 167, 2180, 158, 619, 825, 501],
    [1784, 430, 435, 161, 2180, 152, 621, 826, 504],
    [1784, 430, 435, 155, 2180, 146, 622, 827, 507],
    [1784, 430, 435, 149, 2180, 140, 623, 828, 510],
    [1784, 430, 435, 142, 2180, 133, 625, 830, 513],
    [1790, 430, 435, 168, 2120, 157, 621, 816, 502],
    [1790, 430, 435, 160, 2120, 148, 623, 817, 507],
    [1790, 430, 435, 151, 2120, 136, 626, 818, 512],
    [1790, 430, 435, 140, 2120, 122, 629, 819, 519],
    [1795, 430, 435, 170, 2190, 162, 619, 822, 501],
    [1795, 430, 435, 165, 2190, 157, 620, 823, 503],
    [1795, 430, 435, 159, 2190, 151, 622, 824, 506],
    [1795, 430, 435, 151, 2190, 143, 623, 826, 510],
    [1805, 430, 435, 172, 2180, 163, 619, 821, 502],
    [1805, 430, 435, 166, 2180, 157, 621, 822, 504],
    [1805, 430, 435, 160, 2180, 151, 622, 823, 507],
    [1810, 430, 435, 174, 2150, 160, 621, 822, 504],
    [1810, 430, 435, 164, 2150, 148, 624, 824, 509],
    [1495, 435, 440, 82, 1910, 68, 622, 884, 505],
    [1495, 435, 440, 72, 1910, 56, 625, 886, 513],
    [1495, 435, 440, 62, 1910, 43, 628, 887, 521],
    [1495, 435, 440, 47, 1910, 23, 635, 890, 533],
    [1495, 435, 440, 32, 1910, 2, 644, 892, 547],
    [1495, 435, 440, 7, 1910, -7, 649, 896, 553],
    [1570, 435, 440, 101, 1910, 87, 622, 874, 505],
    [1570, 435, 440, 91, 1910, 75, 625, 876, 512],
    [1570, 435, 440, 81, 1910, 62, 628, 877, 520],
    [1570, 435, 440, 66, 1910, 42, 634, 880, 532],
    [1570, 435, 440, 51, 1910, 21, 643, 882, 545],
    [1645, 435, 440, 121, 2050, 107, 622, 855, 505],
    [1645, 435, 440, 111, 2050, 95, 624, 857, 512],
    [1645, 435, 440, 101, 2050, 82, 628, 858, 519],
    [1645, 435, 440, 86, 2050, 62, 633, 861, 531],
    [1645, 435, 440, 71, 2050, 41, 642, 863, 543],
    [1674, 435, 440, 128, 2190, 121, 620, 852, 500],
    [1674, 435, 440, 122, 2190, 115, 621, 854, 504],
    [1684, 435, 440, 131, 2120, 120, 621, 841, 503],
    [1684, 435, 440, 123, 2120, 111, 623, 842, 508],
    [1684, 435, 440, 114, 2120, 99, 626, 844, 515],
    [1684, 435, 440, 103, 2120, 85, 629, 845, 523],
    [1684, 435, 440, 89, 2120, 69, 634, 847, 532],
    [1710, 435, 440, 138, 2190, 131, 620, 846, 500],
    [1710, 435, 440, 132, 2190, 125, 621, 848, 503],
    [1711, 435, 440, 138, 2180, 129, 619, 842, 502],
    [1711, 435, 440, 132, 2180, 123, 621, 843, 505],
    [1711, 435, 440, 126, 2180, 117, 622, 844, 509],
    [1711, 435, 440, 120, 2180, 111, 624, 846, 512],
    [1711, 435, 440, 113, 2180, 104, 625, 847, 516],
    [1715, 435, 440, 139, 2050, 125, 621, 844, 505],
    [1715, 435, 440, 129, 2050, 113, 624, 846, 511],
    [1715, 435, 440, 119, 2050, 100, 627, 847, 518],
    [1715, 435, 440, 104, 2050, 80, 633, 849, 530],
    [1715, 435, 440, 89, 2050, 59, 641, 847, 542],
    [1736, 435, 440, 145, 2180, 136, 619, 837, 502],
    [1736, 435, 440, 139, 2180, 130, 621, 838, 505],
    [1736, 435, 440, 133, 2180, 124, 622, 839, 508],
    [1736, 435, 440, 127, 2180, 118, 623, 841, 511],
    [1736, 435, 440, 120, 2180, 111, 625, 842, 515],
    [1743, 435, 440, 147, 2120, 136, 621, 828, 503],
    [1743, 435, 440, 139, 2120, 127, 623, 829, 507],
    [1743, 435, 440, 130, 2120, 115, 625, 831, 514],
    [1743, 435, 440, 119, 2120, 101, 629, 832, 522],
    [1750, 435, 440, 148, 2190, 141, 620, 840, 500],
    [1750, 435, 440, 142, 2190, 135, 621, 842, 503],
    [1761, 435, 440, 151, 2180, 142, 619, 832, 502],
    [1761, 435, 440, 145, 2180, 136, 621, 833, 505],
    [1761, 435, 440, 139, 2180, 130, 622, 834, 508],
    [1761, 435, 440, 133, 2180, 124, 623, 836, 511],
    [1761, 435, 440, 126, 2180, 117, 625, 837, 515],
    [1768, 435, 440, 153, 2150, 139, 621, 833, 505],
    [1768, 435, 440, 143, 2150, 127, 624, 835, 511],
    [1768, 435, 440, 133, 2150, 114, 627, 836, 518],
    [1768, 435, 440, 118, 2150, 94, 632, 839, 529],
    [1784, 435, 440, 157, 2180, 148, 619, 828, 502],
    [1784, 435, 440, 151, 2180, 142, 621, 829, 505],
    [1784, 435, 440, 145, 2180, 136, 622, 830, 508],
    [1784, 435, 440, 139, 2180, 130, 623, 831, 511],
    [1784, 435, 440, 132, 2180, 123, 625, 832, 515],
    [1790, 435, 440, 159, 2120, 148, 621, 818, 503],
    [1790, 435, 440, 151, 2120, 139, 623, 819, 507],
    [1790, 435, 440, 142, 2120, 127, 625, 820, 514],
    [1790, 435, 440, 131, 2120, 113, 629, 822, 521],
    [1800, 435, 440, 161, 2190, 153, 619, 824, 502],
    [1800, 435, 440, 156, 2190, 148, 620, 825, 504],
    [1800, 435, 440, 150, 2190, 142, 622, 826, 507],
    [1800, 435, 440, 142, 2190, 134, 623, 827, 511],
    [1805, 435, 440, 163, 2180, 154, 619, 823, 502],
    [1805, 435, 440, 157, 2180, 148, 620, 825, 505],
    [1805, 435, 440, 151, 2180, 142, 622, 826, 508],
    [1805, 435, 440, 145, 2180, 136, 623, 827, 511],
    [1810, 435, 440, 164, 2150, 150, 621, 824, 504],
    [1810, 435, 440, 154, 2150, 138, 624, 826, 511],
    [1495, 440, 445, 74, 1910, 60, 622, 887, 507],
    [1495, 440, 445, 64, 1910, 48, 625, 889, 515],
    [1495, 440, 445, 54, 1910, 35, 629, 890, 523],
    [1495, 440, 445, 39, 1910, 15, 637, 893, 537],
    [1495, 440, 445, 24, 1910, -6, 648, 895, 551],
    [1570, 440, 445, 93, 1910, 79, 622, 877, 506],
    [1570, 440, 445, 83, 1910, 67, 625, 879, 514],
    [1570, 440, 445, 73, 1910, 54, 628, 880, 522],
    [1570, 440, 445, 58, 1910, 34, 636, 883, 536],
    [1570, 440, 445, 43, 1910, 13, 646, 885, 549],
    [1645, 440, 445, 112, 2050, 98, 621, 858, 506],
    [1645, 440, 445, 102, 2050, 86, 624, 860, 513],
    [1645, 440, 445, 92, 2050, 73, 628, 861, 521],
    [1645, 440, 445, 77, 2050, 53, 636, 864, 534],
    [1645, 440, 445, 62, 2050, 32, 645, 866, 547],
    [1684, 440, 445, 122, 2120, 111, 621, 844, 504],
    [1684, 440, 445, 114, 2120, 102, 623, 845, 509],
    [1684, 440, 445, 105, 2120, 90, 626, 846, 517],
    [1684, 440, 445, 94, 2120, 76, 630, 847, 525],
    [1684, 440, 445, 80, 2120, 60, 636, 849, 535],
    [1711, 440, 445, 129, 2180, 120, 619, 845, 503],
    [1711, 440, 445, 123, 2180, 114, 621, 846, 506],
    [1711, 440, 445, 117, 2180, 108, 622, 847, 510],
    [1711, 440, 445, 111, 2180, 102, 623, 848, 513],
    [1711, 440, 445, 104, 2180, 95, 625, 849, 518],
    [1715, 440, 445, 130, 2050, 116, 621, 847, 506],
    [1715, 440, 445, 120, 2050, 104, 624, 849, 513],
    [1715, 440, 445, 110, 2050, 91, 627, 850, 521],
    [1715, 440, 445, 95, 2050, 71, 635, 852, 533],
    [1715, 440, 445, 80, 2050, 50, 643, 850, 546],
    [1736, 440, 445, 135, 2180, 126, 619, 840, 503],
    [1736, 440, 445, 129, 2180, 120, 621, 841, 506],
    [1736, 440, 445, 123, 2180, 114, 622, 842, 510],
    [1736, 440, 445, 117, 2180, 108, 623, 843, 513],
    [1736, 440, 445, 110, 2180, 101, 625, 844, 517],
    [1743, 440, 445, 137, 2120, 126, 621, 831, 504],
    [1743, 440, 445, 129, 2120, 117, 623, 832, 509],
    [1743, 440, 445, 120, 2120, 105, 625, 833, 516],
    [1743, 440, 445, 109, 2120, 91, 629, 834, 524],
    [1743, 440, 445, 95, 2120, 75, 636, 836, 534],
    [1761, 440, 445, 141, 2180, 132, 619, 835, 503],
    [1761, 440, 445, 135, 2180, 126, 621, 836, 506],
    [1761, 440, 445, 129, 2180, 120, 622, 837, 510],
    [1761, 440, 445, 123, 2180, 114, 623, 838, 513],
    [1761, 440, 445, 116, 2180, 107, 625, 839, 517],
    [1768, 440, 445, 143, 2150, 129, 621, 836, 506],
    [1768, 440, 445, 133, 2150, 117, 624, 838, 513],
    [1768, 440, 445, 123, 2150, 104, 627, 844, 520],
    [1768, 440, 445, 108, 2150, 84, 634, 842, 532],
    [1784, 440, 445, 147, 2180, 138, 619, 830, 503],
    [1784, 440, 445, 141, 2180, 132, 621, 831, 506],
    [1784, 440, 445, 135, 2180, 126, 622, 832, 510],
    [1784, 440, 445, 129, 2180, 120, 623, 833, 513],
    [1784, 440, 445, 122, 2180, 113, 625, 835, 517],
    [1790, 440, 445, 149, 2120, 138, 620, 820, 504],
    [1790, 440, 445, 141, 2120, 129, 623, 821, 509],
    [1790, 440, 445, 132, 2120, 117, 625, 822, 516],
    [1790, 440, 445, 121, 2120, 103, 629, 824, 524],
    [1805, 440, 445, 153, 2180, 144, 619, 826, 502],
    [1805, 440, 445, 147, 2180, 138, 620, 827, 506],
    [1805, 440, 445, 141, 2180, 132, 622, 828, 509],
    [1805, 440, 445, 135, 2180, 126, 623, 829, 513],
    [1810, 440, 445, 154, 2150, 140, 621, 827, 505],
    [1810, 440, 445, 144, 2150, 128, 624, 829, 512],
    [1495, 445, 450, 66, 1910, 52, 622, 889, 508],
    [1495, 445, 450, 56, 1910, 40, 625, 891, 517],
    [1495, 445, 450, 46, 1910, 27, 631, 892, 526],
    [1495, 445, 450, 31, 1910, 7, 640, 895, 541],
    [1495, 445, 450, 16, 1910, -14, 651, 897, 556],
    [1570, 445, 450, 84, 1910, 70, 622, 879, 508],
    [1570, 445, 450, 74, 1910, 58, 625, 881, 516],
    [1570, 445, 450, 64, 1910, 45, 630, 882, 526],
    [1570, 445, 450, 49, 1910, 25, 639, 885, 540],
    [1570, 445, 450, 34, 1910, 4, 650, 887, 554],
    [1570, 445, 450, 9, 1910, -9, 657, 891, 564],
    [1645, 445, 450, 103, 2050, 89, 621, 860, 507],
    [1645, 445, 450, 93, 2050, 77, 624, 862, 515],
    [1645, 445, 450, 83, 2050, 64, 629, 863, 524],
    [1645, 445, 450, 68, 2050, 44, 638, 866, 538],
    [1645, 445, 450, 53, 2050, 23, 648, 863, 552],
    [1684, 445, 450, 112, 2120, 101, 621, 846, 505],
    [1684, 445, 450, 104, 2120, 92, 623, 847, 511],
    [1684, 445, 450, 95, 2120, 80, 626, 848, 519],
    [1684, 445, 450, 84, 2120, 66, 632, 849, 529],
    [1684, 445, 450, 70, 2120, 50, 639, 851, 539],
    [1711, 445, 450, 119, 2180, 110, 619, 847, 504],
    [1711, 445, 450, 113, 2180, 104, 620, 848, 508],
    [1711, 445, 450, 107, 2180, 98, 622, 849, 512],
    [1711, 445, 450, 101, 2180, 92, 623, 851, 516],
    [1711, 445, 450, 94, 2180, 85, 626, 852, 520],
    [1715, 445, 450, 120, 2050, 106, 621, 849, 507],
    [1715, 445, 450, 110, 2050, 94, 624, 851, 515],
    [1715, 445, 450, 100, 2050, 81, 629, 852, 523],
    [1715, 445, 450, 85, 2050, 61, 637, 854, 537],
    [1715, 445, 450, 70, 2050, 40, 647, 847, 550],
    [1736, 445, 450, 125, 2180, 116, 619, 842, 504],
    [1736, 445, 450, 119, 2180, 110, 620, 843, 508],
    [1736, 445, 450, 113, 2180, 104, 622, 844, 511],
    [1736, 445, 450, 107, 2180, 98, 623, 846, 515],
    [1736, 445, 450, 100, 2180, 91, 626, 847, 520],
    [1743, 445, 450, 127, 2120, 116, 620, 833, 505],
    [1743, 445, 450, 119, 2120, 107, 622, 834, 511],
    [1743, 445, 450, 110, 2120, 95, 626, 835, 518],
    [1743, 445, 450, 99, 2120, 81, 631, 836, 528],
    [1743, 445, 450, 85, 2120, 65, 638, 838, 538],
    [1761, 445, 450, 131, 2180, 122, 619, 837, 504],
    [1761, 445, 450, 125, 2180, 116, 620, 838, 507],
    [1761, 445, 450, 119, 2180, 110, 622, 839, 511],
    [1761, 445, 450, 113, 2180, 104, 623, 841, 515],
    [1761, 445, 450, 106, 2180, 97, 626, 842, 520],
    [1768, 445, 450, 133, 2150, 119, 621, 843, 507],
    [1768, 445, 450, 123, 2150, 107, 624, 845, 514],
    [1768, 445, 450, 113, 2150, 94, 628, 846, 523],
    [1768, 445, 450, 98, 2150, 74, 637, 844, 536],
    [1784, 445, 450, 137, 2180, 128, 619, 833, 503],
    [1784, 445, 450, 131, 2180, 122, 620, 834, 507],
    [1784, 445, 450, 125, 2180, 116, 622, 835, 511],
    [1784, 445, 450, 119, 2180, 110, 623, 836, 515],
    [1784, 445, 450, 112, 2180, 103, 625, 837, 519],
    [1790, 445, 450, 138, 2120, 127, 621, 823, 505],
    [1790, 445, 450, 130, 2120, 118, 623, 824, 511],
    [1790, 445, 450, 121, 2120, 106, 626, 825, 518],
    [1790, 445, 450, 110, 2120, 92, 631, 826, 527],
    [1805, 445, 450, 142, 2180, 133, 619, 829, 503],
    [1805, 445, 450, 136, 2180, 127, 620, 830, 507],
    [1805, 445, 450, 130, 2180, 121, 622, 831, 511],
    [1805, 445, 450, 124, 2180, 115, 623, 832, 515],
    [1810, 445, 450, 143, 2150, 129, 621, 829, 507],
    [1810, 445, 450, 133, 2150, 117, 624, 831, 514],
    [1570, 450, 455, 75, 1910, 61, 621, 882, 510],
    [1570, 450, 455, 65, 1910, 49, 626, 884, 519],
    [1570, 450, 455, 55, 1910, 36, 632, 885, 529],
    [1570, 450, 455, 40, 1910, 16, 643, 888, 544],
    [1570, 450, 455, 25, 1910, -5, 654, 890, 560],
    [1645, 450, 455, 93, 2050, 79, 621, 863, 509],
    [1645, 450, 455, 83, 2050, 67, 626, 865, 518],
    [1645, 450, 455, 73, 2050, 54, 631, 866, 528],
    [1645, 450, 455, 58, 2050, 34, 641, 869, 543],
    [1645, 450, 455, 43, 2050, 13, 652, 866, 558],
    [1684, 450, 455, 102, 2120, 91, 621, 848, 507],
    [1684, 450, 455, 94, 2120, 82, 623, 849, 513],
    [1684, 450, 455, 85, 2120, 70, 628, 850, 522],
    [1684, 450, 455, 74, 2120, 56, 635, 852, 533],
    [1684, 450, 455, 60, 2120, 40, 642, 853, 544],
    [1715, 450, 455, 111, 1930, 89, 629, 840, 515],
    [1715, 450, 455, 109, 2050, 95, 621, 852, 509],
    [1715, 450, 455, 99, 2050, 83, 626, 854, 518],
    [1715, 450, 455, 94, 1930, 72, 633, 840, 525],
    [1715, 450, 455, 89, 2050, 70, 631, 855, 527],
    [1715, 450, 455, 77, 1930, 55, 641, 840, 539],
    [1715, 450, 455, 74, 2050, 50, 641, 857, 542],
    [1715, 450, 455, 59, 2050, 29, 651, 850, 556],
    [1743, 450, 455, 116, 2120, 105, 620, 835, 506],
    [1743, 450, 455, 108, 2120, 96, 623, 836, 513],
    [1743, 450, 455, 99, 2120, 84, 628, 837, 522],
    [1743, 450, 455, 88, 2120, 70, 634, 839, 532],
    [1743, 450, 455, 74, 2120, 54, 641, 840, 543],
    [1768, 450, 455, 124, 1930, 102, 629, 840, 514],
    [1768, 450, 455, 122, 2150, 108, 621, 846, 508],
    [1768, 450, 455, 112, 2150, 96, 625, 848, 517],
    [1768, 450, 455, 107, 1930, 85, 632, 840, 524],
    [1768, 450, 455, 102, 2150, 83, 631, 849, 526],
    [1768, 450, 455, 90, 1930, 68, 640, 840, 537],
    [1768, 450, 455, 87, 2150, 63, 640, 847, 540],
    [1790, 450, 455, 127, 2120, 116, 620, 825, 506],
    [1790, 450, 455, 119, 2120, 107, 623, 826, 513],
    [1790, 450, 455, 110, 2120, 95, 628, 827, 521],
    [1810, 450, 455, 134, 1930, 112, 629, 832, 514],
    [1810, 450, 455, 122, 2150, 106, 625, 834, 517],
    [1810, 450, 455, 117, 1930, 95, 631, 840, 524],
    [1570, 455, 460, 65, 1910, 51, 623, 884, 512],
    [1570, 455, 460, 55, 1910, 39, 628, 886, 523],
    [1570, 455, 460, 45, 1910, 26, 635, 887, 534],
    [1570, 455, 460, 30, 1910, 6, 647, 890, 550],
    [1570, 455, 460, 15, 1910, -15, 659, 892, 567],
    [1645, 455, 460, 83, 2050, 69, 622, 865, 511],
    [1645, 455, 460, 73, 2050, 57, 628, 867, 521],
    [1645, 455, 460, 63, 2050, 44, 634, 868, 532],
    [1645, 455, 460, 48, 2050, 24, 645, 871, 548],
    [1645, 455, 460, 33, 2050, 3, 657, 868, 564],
    [1645, 455, 460, 8, 2050, -8, 663, 877, 572],
    [1684, 455, 460, 91, 2120, 80, 621, 850, 509],
    [1684, 455, 460, 83, 2120, 71, 625, 851, 517],
    [1684, 455, 460, 74, 2120, 59, 631, 853, 527],
    [1684, 455, 460, 63, 2120, 45, 638, 854, 538],
    [1684, 455, 460, 49, 2120, 29, 647, 856, 550],
    [1715, 455, 460, 101, 1930, 79, 630, 840, 516],
    [1715, 455, 460, 99, 2050, 85, 622, 854, 511],
    [1715, 455, 460, 89, 2050, 73, 627, 856, 521],
    [1715, 455, 460, 84, 1930, 62, 634, 840, 529],
    [1715, 455, 460, 79, 2050, 60, 633, 857, 531],
    [1715, 455, 460, 67, 1930, 45, 644, 840, 543],
    [1715, 455, 460, 64, 2050, 40, 644, 859, 546],
    [1743, 455, 460, 105, 2120, 94, 621, 837, 508],
    [1743, 455, 460, 97, 2120, 85, 624, 838, 516],
    [1743, 455, 460, 88, 2120, 73, 630, 840, 525],
    [1743, 455, 460, 77, 2120, 59, 637, 841, 536],
    [1743, 455, 460, 63, 2120, 43, 645, 843, 548],
    [1768, 455, 460, 113, 1930, 91, 630, 840, 515],
    [1768, 455, 460, 111, 2150, 97, 622, 848, 510],
    [1768, 455, 460, 101, 2150, 85, 627, 850, 520],
    [1768, 455, 460, 96, 1930, 74, 634, 840, 528],
    [1768, 455, 460, 91, 2150, 72, 633, 851, 530],
    [1768, 455, 460, 79, 1930, 57, 643, 840, 542],
    [1768, 455, 460, 76, 2150, 52, 643, 849, 545],
    [1790, 455, 460, 116, 2120, 105, 621, 827, 508],
    [1790, 455, 460, 108, 2120, 96, 624, 828, 515],
    [1790, 455, 460, 99, 2120, 84, 630, 829, 525],
    [1790, 455, 460, 88, 2120, 70, 636, 831, 535],
    [1810, 455, 460, 122, 1930, 100, 630, 836, 516],
    [1810, 455, 460, 110, 2150, 94, 627, 836, 520],
    [1810, 455, 460, 105, 1930, 83, 634, 840, 527],
    [1810, 455, 460, 85, 2150, 61, 643, 839, 545],
    [1570, 460, 465, 55, 1910, 41, 624, 887, 516],
    [1570, 460, 465, 45, 1910, 29, 631, 889, 527],
    [1570, 460, 465, 35, 1910, 16, 639, 890, 539],
    [1570, 460, 465, 20, 1910, -4, 652, 893, 557],
    [1570, 460, 465, 5, 1910, -5, 652, 895, 558],
    [1645, 460, 465, 72, 2050, 58, 624, 868, 514],
    [1645, 460, 465, 62, 2050, 46, 630, 870, 526],
    [1645, 460, 465, 52, 2050, 33, 638, 871, 538],
    [1645, 460, 465, 37, 2050, 13, 650, 869, 554],
    [1645, 460, 465, 22, 2050, -8, 663, 866, 571],
    [1684, 460, 465, 80, 2120, 69, 622, 853, 512],
    [1684, 460, 465, 72, 2120, 60, 627, 854, 521],
    [1684, 460, 465, 63, 2120, 48, 634, 855, 531],
    [1684, 460, 465, 52, 2120, 34, 642, 856, 543],
    [1684, 460, 465, 38, 2120, 18, 651, 858, 556],
    [1715, 460, 465, 89, 1930, 67, 631, 840, 520],
    [1715, 460, 465, 87, 2050, 73, 624, 857, 514],
    [1715, 460, 465, 77, 2050, 61, 630, 859, 525],
    [1715, 460, 465, 72, 1930, 50, 638, 840, 534],
    [1715, 460, 465, 67, 2050, 48, 637, 860, 537],
    [1715, 460, 465, 55, 1930, 33, 649, 840, 550],
    [1715, 460, 465, 52, 2050, 28, 649, 857, 553],
    [1743, 460, 465, 93, 2120, 82, 622, 840, 511],
    [1743, 460, 465, 85, 2120, 73, 627, 841, 520],
    [1743, 460, 465, 76, 2120, 61, 633, 842, 530],
    [1743, 460, 465, 65, 2120, 47, 641, 843, 542],
    [1743, 460, 465, 51, 2120, 31, 650, 845, 555],
    [1768, 460, 465, 101, 1930, 79, 631, 840, 518],
    [1768, 460, 465, 99, 2150, 85, 623, 851, 514],
    [1768, 460, 465, 89, 2150, 73, 629, 853, 525],
    [1768, 460, 465, 84, 1930, 62, 637, 840, 533],
    [1768, 460, 465, 79, 2150, 60, 636, 854, 536],
    [1768, 460, 465, 67, 1930, 45, 647, 840, 548],
    [1768, 460, 465, 64, 2150, 40, 648, 847, 552],
    [1790, 460, 465, 103, 2120, 92, 622, 829, 511],
    [1790, 460, 465, 95, 2120, 83, 627, 830, 520],
    [1790, 460, 465, 86, 2120, 71, 633, 831, 530],
    [1790, 460, 465, 75, 2120, 57, 641, 833, 542],
    [1790, 460, 465, 61, 2120, 41, 650, 834, 554],
    [1810, 460, 465, 110, 1930, 88, 631, 840, 518],
    [1810, 460, 465, 98, 2150, 82, 629, 839, 524],
    [1810, 460, 465, 93, 1930, 71, 637, 840, 532],
    [1810, 460, 465, 76, 1930, 54, 647, 840, 547],
    [1810, 460, 465, 73, 2150, 49, 647, 842, 551],
    [1570, 465, 470, 45, 1910, 31, 628, 889, 522],
    [1570, 465, 470, 35, 1910, 19, 634, 891, 533],
    [1570, 465, 470, 25, 1910, 6, 643, 892, 545],
    [1570, 465, 470, 10, 1910, -10, 654, 895, 560],
    [1645, 465, 470, 60, 2050, 46, 627, 870, 520],
    [1645, 465, 470, 50, 2050, 34, 634, 872, 532],
    [1645, 465, 470, 40, 2050, 21, 643, 873, 545],
    [1645, 465, 470, 25, 2050, 1, 656, 876, 563],
    [1645, 465, 470, 10, 2050, -10, 663, 878, 572],
    [1685, 465, 470, 85, 2100, -85, 1300, 825, 615],
    [1685, 465, 470, 69, 2100, -69, 1300, 830, 622],
    [1685, 465, 470, 54, 2100, -54, 1300, 835, 629],
    [1715, 465, 470, 77, 1930, 55, 634, 840, 524],
    [1715, 465, 470, 75, 2050, 61, 626, 859, 519],
    [1715, 465, 470, 65, 2050, 49, 633, 861, 531],
    [1715, 465, 470, 60, 1930, 38, 642, 840, 540],
    [1715, 465, 470, 55, 2050, 36, 642, 862, 543],
    [1715, 465, 470, 43, 1930, 21, 654, 840, 557],
    [1715, 465, 470, 40, 2050, 16, 655, 859, 561],
    [1725, 465, 470, 85, 2100, -85, 1300, 825, 615],
    [1725, 465, 470, 69, 2100, -69, 1300, 830, 622],
    [1725, 465, 470, 54, 2100, -54, 1300, 830, 622],
    [1765, 465, 470, 85, 2100, -85, 1300, 825, 615],
    [1768, 465, 470, 88, 1930, 66, 637, 840, 527],
    [1768, 465, 470, 86, 2050, 72, 628, 853, 521],
    [1768, 465, 470, 76, 2050, 60, 633, 855, 530],
    [1768, 465, 470, 71, 1930, 49, 641, 840, 539],
    [1768, 465, 470, 66, 2050, 47, 641, 856, 542],
    [1768, 465, 470, 54, 1930, 32, 653, 840, 556],
    [1768, 465, 470, 51, 2050, 27, 654, 849, 559],
    [1810, 465, 470, 97, 1930, 75, 637, 840, 526],
    [1810, 465, 470, 85, 2100, -85, 1300, 825, 615],
    [1810, 465, 470, 85, 2050, 69, 633, 841, 530],
    [1810, 465, 470, 80, 1930, 58, 641, 840, 538],
    [1810, 465, 470, 75, 2050, 56, 641, 842, 542],
    [1810, 465, 470, 63, 1930, 41, 652, 840, 555],
    [1810, 465, 470, 60, 2050, 36, 653, 839, 558],
    [1645, 470, 475, 48, 2050, 34, 632, 870, 529],
    [1645, 470, 475, 38, 2050, 22, 639, 872, 539],
    [1645, 470, 475, 28, 2050, 9, 649, 873, 553],
    [1645, 470, 475, 13, 2050, -11, 663, 871, 572],
    [1685, 470, 475, 75, 2100, -75, 1300, 830, 622],
    [1685, 470, 475, 59, 2100, -59, 1300, 835, 629],
    [1715, 470, 475, 64, 1930, 42, 642, 840, 535],
    [1715, 470, 475, 62, 2050, 48, 632, 859, 528],
    [1715, 470, 475, 52, 2050, 36, 640, 861, 541],
    [1715, 470, 475, 47, 1930, 25, 648, 840, 549],
    [1715, 470, 475, 42, 2050, 23, 648, 862, 551],
    [1715, 470, 475, 30, 1930, 8, 661, 840, 567],
    [1715, 470, 475, 27, 2050, 3, 662, 859, 570],
    [1725, 470, 475, 75, 2100, -75, 1300, 830, 622],
    [1725, 470, 475, 59, 2100, -59, 1300, 830, 622],
    [1725, 470, 475, 44, 2100, -44, 1300, 835, 629],
    [1765, 470, 475, 75, 2100, -75, 1300, 830, 622],
    [1768, 470, 475, 75, 1930, 53, 640, 840, 533],
    [1768, 470, 475, 73, 2050, 59, 631, 853, 527],
    [1768, 470, 475, 63, 2050, 47, 640, 855, 540],
    [1768, 470, 475, 58, 1930, 36, 647, 840, 547],
    [1768, 470, 475, 53, 2050, 34, 647, 856, 550],
    [1768, 470, 475, 41, 1930, 19, 660, 840, 565],
    [1768, 470, 475, 38, 2050, 14, 660, 849, 568],
    [1810, 470, 475, 83, 1930, 61, 640, 840, 533],
    [1810, 470, 475, 71, 2050, 55, 638, 841, 537],
    [1810, 470, 475, 66, 1930, 44, 650, 840, 550],
    [1810, 470, 475, 49, 1930, 27, 659, 836, 564],
    [1645, 475, 480, 37, 2050, 23, 638, 870, 538],
    [1645, 475, 480, 27, 2050, 11, 646, 872, 550],
    [1645, 475, 480, 17, 2050, -2, 657, 873, 564],
    [1645, 475, 480, 2, 2050, -2, 657, 876, 564],
    [1685, 475, 480, 65, 2100, -65, 1300, 835, 629],
    [1685, 475, 480, 49, 2100, -49, 1300, 835, 629],
    [1685, 475, 480, 34, 2100, -34, 1300, 841, 635],
    [1715, 475, 480, 52, 1930, 30, 650, 840, 546],
    [1715, 475, 480, 50, 2050, 36, 638, 859, 538],
    [1715, 475, 480, 40, 2050, 24, 646, 861, 549],
    [1715, 475, 480, 35, 1930, 13, 658, 840, 561],
    [1715, 475, 480, 30, 2050, 11, 654, 862, 560],
    [1715, 475, 480, 18, 1930, -4, 669, 840, 576],
    [1725, 475, 480, 65, 2100, -65, 1300, 830, 622],
    [1725, 475, 480, 49, 2100, -49, 1300, 835, 629],
    [1725, 475, 480, 34, 2100, -34, 1300, 841, 635],
    [1765, 475, 480, 65, 2100, -65, 1300, 830, 622],
    [1765, 475, 480, 49, 2100, -49, 1300, 835, 629],
    [1768, 475, 480, 62, 1930, 40, 649, 840, 545],
    [1768, 475, 480, 60, 2050, 46, 638, 853, 537],
    [1768, 475, 480, 50, 2050, 34, 645, 855, 548],
    [1768, 475, 480, 45, 1930, 23, 657, 840, 560],
    [1768, 475, 480, 40, 2050, 21, 653, 856, 559],
    [1810, 475, 480, 70, 1930, 48, 648, 840, 544],
    [1810, 475, 480, 58, 2050, 42, 645, 841, 548],
    [1810, 475, 480, 53, 1930, 31, 656, 840, 559],
    [1810, 475, 480, 48, 2050, 29, 653, 842, 558],
    [1685, 480, 485, 55, 2100, -55, 1300, 835, 629],
    [1685, 480, 485, 39, 2100, -39, 1300, 841, 635],
    [1685, 480, 485, 24, 2100, -24, 1300, 841, 635],
    [1715, 480, 485, 38, 2050, 24, 647, 859, 551],
    [1715, 480, 485, 28, 2050, 12, 654, 861, 561],
    [1715, 480, 485, 24, 1930, 2, 664, 840, 570],
    [1715, 480, 485, 18, 2050, -1, 665, 862, 575],
    [1715, 480, 485, 7, 1930, -7, 673, 840, 581],
    [1715, 480, 485, 3, 2050, -3, 667, 864, 577],
    [1725, 480, 485, 55, 2100, -55, 1300, 835, 629],
    [1725, 480, 485, 39, 2100, -39, 1300, 841, 635],
    [1725, 480, 485, 24, 2100, -24, 1300, 841, 635],
    [1740, 480, 485, 47, 2090, -47, 1300, 838, 633],
    [1765, 480, 485, 55, 2100, -55, 1300, 835, 629],
    [1765, 480, 485, 39, 2100, -39, 1300, 835, 629],
    [1765, 480, 485, 24, 2100, -24, 1300, 841, 635],
    [1768, 480, 485, 48, 2050, 34, 646, 853, 550],
    [1768, 480, 485, 38, 2050, 22, 655, 855, 562],
    [1768, 480, 485, 33, 1930, 11, 668, 836, 573],
    [1768, 480, 485, 28, 2050, 9, 664, 856, 574],
    [1778, 480, 485, 56, 2163, -56, 1300, 813, 599],
    [1780, 480, 485, 56, 2160, -56, 1300, 820, 605],
    [1782, 480, 485, 56, 2158, -56, 1300, 824, 612],
    [1810, 480, 485, 55, 2100, -55, 1300, 835, 629],
    [1810, 480, 485, 55, 2050, 41, 646, 839, 550],
    [1810, 480, 485, 45, 2050, 29, 655, 841, 562],
    [1810, 480, 485, 35, 2050, 16, 664, 842, 573],
    [1685, 485, 490, 45, 2100, -45, 1300, 841, 635],
    [1685, 485, 490, 29, 2100, -29, 1300, 841, 635],
    [1685, 485, 490, 14, 2100, -14, 1300, 848, 642],
    [1715, 485, 490, 17, 2050, 1, 664, 861, 575],
    [1715, 485, 490, 7, 2050, -7, 670, 862, 582],
    [1725, 485, 490, 45, 2100, -45, 1300, 841, 635],
    [1725, 485, 490, 29, 2100, -29, 1300, 841, 635],
    [1725, 485, 490, 14, 2100, -14, 1300, 848, 642],
    [1740, 485, 490, 35, 2090, -35, 1300, 838, 640],
    [1765, 485, 490, 45, 2100, -45, 1300, 841, 635],
    [1765, 485, 490, 29, 2100, -29, 1300, 841, 635],
    [1765, 485, 490, 14, 2100, -14, 1300, 848, 642],
    [1768, 485, 490, 26, 2050, 10, 664, 855, 574],
    [1768, 485, 490, 1, 2050, -1, 672, 859, 584],
    [1810, 485, 490, 45, 2100, -45, 1300, 835, 629],
    [1810, 485, 490, 33, 2050, 17, 663, 841, 574],
    [1810, 485, 490, 29, 2100, -29, 1300, 841, 635],
    [1725, 490, 495, 35, 2100, -35, 1300, 841, 635],
    [1725, 490, 495, 19, 2100, -19, 1300, 848, 642],
    [1725, 490, 495, 4, 2100, -4, 1300, 848, 642],
    [1750, 490, 495, 25, 2090, -25, 1300, 850, 641],
    [1765, 490, 495, 35, 2100, -35, 1300, 841, 635],
    [1765, 490, 495, 19, 2100, -19, 1300, 848, 642],
    [1765, 490, 495, 4, 2100, -4, 1300, 848, 642],
    [1780, 490, 495, 30, 2090, -30, 1300, 850, 637],
    [1810, 490, 495, 35, 2100, -35, 1300, 841, 635],
    [1765, 495, 500, 25, 2100, -25, 1300, 848, 642],
    [1765, 495, 500, 9, 2100, -9, 1300, 848, 642],
    [1765, 495, 500, 1, 2100, -1, 1300, 848, 642],
    [1780, 495, 500, 18, 2090, -18, 1300, 860, 638],
    [1810, 495, 500, 25, 2100, -25, 1300, 848, 642],
];
