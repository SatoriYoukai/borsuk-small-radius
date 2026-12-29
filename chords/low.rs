//! Third-axis mixed and double-positive chords with low negative score.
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
// side -1 denotes X; side 1 denotes U. PN has Y second; PP has V second.
struct Row {g:I,side:I}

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

        if self.second {
            let pn=self.s<0;
            let g=self.row.g;
            let tau=if pn {aa-2*b} else {aa-b+cc};
            let eta=if pn {a-2*cc} else {a-bb-cc};
            if g==1&&pn || (g==10 ||g==11)&&!pn {
                let cap=if pn {436000} else {415200};
                let n=root(R-sq(cap))+1;
                let k=root(m)+1;
                if k*(R/S)<=(D/S)*(n-1) { h=h.max((D-k*n)/cap); }
            }
            if g==2 && !pn {
                let cap=386000;
                let n=root(R-sq(cap))+1;
                let k=root(m)+1;
                if k*(R/S)<=(D/S)*(n-1) {
                    let k0=if k<36000 {36000} else {k};
                    h=h.max((D-k0*n)/cap);

                }
            }
            if g==11 && pn {
                let k=root(m)+1;
                h=h.max(391000-(400000*k+S-1)/S);
            }
            let (qy,qv)=match g {
                10 => (800,1000),
                3 => (75,1000),
                4 => (140,129),
                5 => (190,67),
                6 => (250,38),
                7 => (300,15),
                _ => (1000,1000)
            };
            let q=if pn {qy} else {qv};
            if q<1000 {
                let num=q*tau-100*eta;
                if num<=0 && eta>0 {
                    let k=(eta*1000000/1732051).min((-num)*1000/(root((3*sq(q)-200*q+30000)*1000000)+1));
                    h=h.max(431000.min(362000+525350*k/S));
                } else if num>0 && !pn {
                    let k=(num*1000/root((3*sq(q)-200*q+30000)*1000000))+1;
                    if q<=100 && k<=149043 { h=h.max(362000-(525358*k+S-1)/S); }
                }
                if num>0 && eta>0 && (q<=100 || (3*q-100)*eta>=(q-100)*tau) {
                    let k=(num*1000/root((3*sq(q)-200*q+10000)*1000000))+1;
                    if k<=149043 { h=h.max(362000-(525358*k+S-1)/S); }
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
        if self.second && self.s<0 && a*(2*D)>387000*(2*D+self.delta) {return false}
        true
    }
}

fn corrections(x:Cell,y:Cell)->(I,I){
    let g=x.row.g;
    if [1,3,9].contains(&g) && y.s<0 {return if x.l[0]>=498000 {(6900,8500)} else {(6900,14500)}}
    // In these rows use pairing for rows 1, 3 and 9, and row 10 for row 11.

    let coeff=match g {
        10|11=>293,
        2|8=>if x.row.side>0 {365} else {415},
        4=>0,
        5=>57,
        6=>105,
        7=>155,
        _=>unreachable!(),
    };
    let upper=y.s>0;
    let (m,n)=if upper {(x.u,x.l)} else {(x.l,x.u)};
    let (a,b,c)=(m[0],m[1],m[2]);
    let hm=if upper {x.h} else {root(R-x.sqnorm(false))+1};
    let active=(a>=515000 && c>=30000 || a>=440000 && 5*c>=3*hm) && n[1]-c<=65000;
    let coeff=if a<478000 {coeff.min(300)} else if a<503000 {coeff.min(345)} else {coeff};
    let square=if g==2||g==8 {c} else {b};
    let cut=if (g==2||g==8) && x.row.side<0 {(n[1]-c).max(0)*320}else{0};
    let corr=if active {((coeff*square-cut).max(0)).div_euclid(1000)+if y.s>0 {1} else {0}} else {0};
    if y.s>0 && x.l[1]-x.u[2]>=80000 {return (-14500,-6900)}
    if y.s<0 && x.u[1]-x.l[2]>=80000 {return (6900,14500)}
    if y.s<0 {(-corr,-corr)} else {(corr,corr)}
}

fn settled(first: Cell,second: Cell) -> bool {
    let (x,y)=if first.second {(second,first)} else {(first,second)};
    let [a,b,c]=x.u;
    let [v,w,z]=y.u;
    let h=x.h*y.h;
    let t=match (x.s,y.s) {
        (1,-1) if x.row.g==9=>0,
        (1,1) if x.row.g==8=>(b-x.l[2])*z,
        (1,1)=>b*w-x.l[2]*y.l[2],
        (1,-1)=>(b+c)*w+(b-c)*z,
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
    if (x.row.side>0)!=(y.s<0) && f >= d && q <= p+ep*(D/S)+ep.max(0)*((dv+p+S-1)/S)
        && x.l[0]*y.l[0] <= ((D+dv+p+S-1)/S)*(S+ep) {
        return false
    }

    let cut = (D/S)*(S-ec);
    if (x.row.side>0)==(y.s<0) && a*v >= cut && x.l[0]*y.l[0] <= D+dv-q {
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

fn main() {
    constants();
    assert!(sq(1732051)>3*sq(S) && sq(525350)<4*(R-sq(S/2)));
    assert!(436000_i64*415200>D && 391000*S==S*S-R-sq(S/2)-sq(200000));
    for (y,v) in [(75,129),(140,67),(190,38),(250,15)] {
        assert!((100+y)*(100+v)>40000);
    }
    // Theta=(.4152-.386)/sqrt(r-.386^2) < .072 < 2/27.
    assert!(sq(415200-386000)*sq(1000)<sq(72)*(R-sq(386000)));
    assert!(72*27<2000 && 36000_i64*415200>(D/S)*72000);
    assert!(36000_i64*(R/S)<(D/S)*root(R-sq(386000)));
    let args:Vec<_>=std::env::args().skip(1).collect();
    let (list,sides):(Vec<I>,&[I])=match &args[..] {
        [batch]=>match batch.as_str() {
            "a"=>(vec![1,2,3],&[-1,1]),
            "b"=>(vec![4,5,6,7,8,9],&[-1,1]),
            "c"=>(vec![10,11],&[-1,1]),
            _=>panic!("expected a, b or c")
        },
        [key,num,end] if key=="row"=>{
            let g:I=num.parse().expect("row number");
            assert!((1..=11).contains(&g) && g.to_string()==*num);
            let sides:&[I]=match end.as_str() {
                "X"=>&[-1], "U"=>&[1], _=>panic!("expected X or U")
            };
            (vec![g],sides)
        },
        _=>panic!("expected a, b, c or row NUMBER X|U")
    };
    for g in list {
        for &side in sides {
            let row=Row {g,side};
            let mut result=[0,0];
            for pn in [false,true] {
                if (g==8&&pn) || (!pn&&[1,3,9,11].contains(&g)) {continue}
                let mut x=Cell::new(1,false,row);
                let mut y=Cell::new(if pn {-1} else {1},true,row);
                assert!(x.trim() && y.trim());
                result[pn as usize]=count(x,y);
            }
            println!("{g} {side} {} {} PASS",result[0],result[1]);
        }
    }
}