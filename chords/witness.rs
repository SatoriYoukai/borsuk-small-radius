//! Original witness of a negative endpoint. Geometry uses S, multipliers in cs use 1000.
type I=i64;
const S:I=1_000_000;
const B:I=534884;
fn sq(x:I)->I{x*x}
fn rt(x:I)->I{x.max(0).isqrt()}
fn up(x:I)->I{rt(x)+1}
type V=[I;3];
#[derive(Clone,Copy,Debug)]
struct Box3{lo:V,hi:V}
type Q=[I;5]; // (u1,u2,u3,v,penalty) rounded down
type Plane=[I;4]; // a1*a+h1*h+i+g1*g <= w
const BASE:Plane=[0,0,380000,B];
// Cell index = 3 * M-index + G-index. Rows follow the seven parameter choices.
const TABLE:[[Plane;7];6]=[
 [
  [365494, 243470, 519439, 785961],
  [557565, 342707, 547732, 900941],
  [755330, 438644, 566076, 1015080],
  [816268, 465842, 567258, 1048374],
  [1225415, 659003, 596907, 1281755],
  [937049, 492701, 530961, 1097192],
  [676007, 374550, 514953, 950446]],
 [
  [365494, 249492, 513417, 785057],
  [557565, 350180, 540258, 899820],
  [755330, 447192, 557529, 1013798],
  [816268, 474571, 558529, 1047065],
  [1225415, 669507, 586404, 1280179],
  [937049, 500372, 523290, 1096042],
  [676007, 381230, 508273, 949444]],
 [
  [365494, 254684, 508226, 784139],
  [557565, 356623, 533816, 898680],
  [755330, 454561, 550160, 1012494],
  [816268, 482096, 551004, 1045733],
  [1225415, 678562, 577349, 1278576],
  [937049, 506984, 516678, 1094871],
  [676007, 386989, 502514, 948425]],
 [
  [360448, 245407, 523571, 785388],
  [553190, 346096, 553148, 901366],
  [752559, 443613, 572488, 1016860],
  [814143, 471232, 573822, 1050577],
  [1228560, 668200, 605237, 1287668],
  [936410, 497704, 536352, 1099621],
  [673146, 377857, 519500, 951263]],
 [
  [360448, 251477, 517501, 784477],
  [553190, 353644, 545601, 900234],
  [752559, 452258, 563844, 1015563],
  [814143, 480062, 564991, 1049252],
  [1228560, 678850, 594587, 1286071],
  [936410, 505452, 528604, 1098459],
  [673146, 384596, 512761, 950252]],
 [
  [360448, 256710, 512268, 783551],
  [553190, 360150, 539095, 899082],
  [752559, 459710, 556392, 1014244],
  [814143, 487674, 557379, 1047905],
  [1228560, 688031, 585406, 1284446],
  [936410, 512132, 521924, 1097276],
  [673146, 390406, 506951, 949223]]];
#[derive(Clone,Copy)]
struct Case{r:I,near:bool,free:bool}
fn diag(u:I,v:I,e:I)->Q{[u,u,u,v,e]}
impl Case{
fn extra(self,x:Box3,h:I)->I {
 (self.r*S-x.hi.iter().map(|&v|sq(v)).sum::<I>()-sq(h)).max(0)/2
}
fn rows(self)->Vec<(Q,Q)>{
 let (u,v,f,eu,pen)=if self.free{(181139,469644,105250,151657,17883)}
 else if self.near{(185135,464945,97500,151657,20240)}
 else{(185741,464220,96292,151657,20591)};
 let mut pairs=vec![];
 let end=diag(u,v,0);
 if self.near{
   let at=|t|diag(rt((self.r*S-sq(t))/3),t,0);
   let a=at(0);let b=at(300000);let c=at(400000);
   pairs.extend([(a,b),(b,c),(c,end)]);
 }else{pairs.push((end,end));}
 let mut single=vec![[f,f,eu,500000,0],diag(f,500000,pen)];
 if self.near{single.push(diag(0,500000,(self.r-250000)/2));}
 if self.near{
    single.extend([[128000,128000,190347,500000,0],diag(128000,500000,9924)]);
    if self.free{
      single.extend([[128000,128000,206534,469644,11505],diag(154178,469644,13560),
                     [128000,128000,161000,500000,5155],diag(139000,500000,5518)]);
    }else{
      single.extend([[128000,128000,210582,464945,12856],diag(155527,464945,15129),
                     [128000,128000,158000,500000,5634],diag(138000,500000,5934)]);
    }
 }else{
   single.extend([[118000,118000,202859,500000,0],diag(118000,500000,13614),
                   [118000,118000,228170,464220,11795],diag(154723,464220,15840),
                   [118000,118000,174500,500000,5350],diag(136833,500000,6414)]);
 }
 pairs.extend(single.into_iter().map(|q|(q,q)));
 pairs
}
// Cauchy test with the same multipliers at both endpoints.
fn cs(self,x:Box3,h:I,q:Q,l:I,m:I,n:I,p:Plane)->bool{
 let (a,b,c)=if self.free{(2,0,1)}else{(0,1,2)};
 let [a1,h1,g1,w]=p;
 let ms=|x:I,y:I|if self.near{sq(x).max(sq(y))}else{sq(y.max(0))};
 let mut val=ms(x.lo[a]+l*q[0]/1000-m*1000,x.hi[a]+(l*(q[0]+1)+999)/1000-m*1000);
 let j= |t:usize,r:I|ms(x.lo[t]-(l*(r+1)+999)/1000,x.hi[t]-l*r/1000);
 val+=(j(b,q[1])+j(c,q[2])).max(j(b,q[2])+j(c,q[1]));
 val+=ms(-h+l*q[3]/1000-(m*g1+999)/1000+n*1000,
          -h+(l*(q[3]+1)+999)/1000-m*g1/1000+n*1000);
 let d=(500000-self.r)*S;
 let gmin=if self.near{280000}else{295000};
 let lim=w*S-a1*x.lo[0]-h1*h;
 assert!(lim>=0);
 let limit=d+self.extra(x,h)+l*(d+q[4]*S)/1000-m*((lim+999)/1000)+n*gmin*1000;
 up(self.r*S)*up(val)<limit
}
// For ordinary pairs only, cancel j+k and combine the slant and a supporting plane.
fn linear(self,x:Box3,h:I,q:Q,planes:&[Plane],z:usize)->bool{
 assert!(!self.near && q[0]==q[1] && q[0]<=q[2]);
 let u=q[0];
 let l=(x.hi[1]*S+u-1)/u;
 let v=(l*(q[3]+1)+S-1)/S;
 let i=x.hi[0]+(l*(u+1)+S-1)/S;
 let rhs=181000*S+self.extra(x,h)+l*(181000+q[4]);
 let t=v-h-i*380/1000;
 if i*B+t*(if t>0{360000}else{295000})<rhs{return true;}
 if x.lo[0]<440000||planes.is_empty(){return false;}
 let mm=[800000, 858000, 914000];let gg=[90000, 150000, 177000, 225000];
 let a=z/(gg.len()-1);let b=z%(gg.len()-1);
 let mut gl=295000.max(h+gg[b]);let mut gu=360000.min(((B-x.lo[0])*100+37)/38+gg[b+1]);
 if gl>gu||x.hi[0]+B-38*gl/100<mm[a]||x.lo[0]+360000>mm[a+1]{return true;}
 let mt=[S,0,0,mm[a+1]];
 for [a1,h1,g1,w] in planes.iter().copied().chain([BASE,mt]){
   let lim=w*S-x.lo[0]*a1-h*h1;
   assert!(lim>=0);
   let t=v-h-g1*i/S;
   let rem=rhs-i*((lim+S-1)/S);
   if t==0{if rem>0{return true;}continue;}
   if t>0{gl=gl.max(rem.div_euclid(t));}else{gu=gu.min((-rem).div_euclid(-t)+1);}
   if gl>gu{return true;}
 }
 // Last test on the limiting diagonal row, using the deficit at Y.
 if q[0]==185741{
    for g in (gl..=gu).step_by(50){
     let hu=gu.min(g+50);
     let mut i=B-38*g/100;
     for [a1,h1,g1,w] in planes.iter().copied().chain([mt]){
       let lim=w*S-a1*x.lo[0]-h*h1-g*g1;
       assert!(lim>=0);
       i=i.min((lim+S-1)/S);
     }
     if i<360000{continue;}
     let num=(q[3]+1)*hu+(u+1)*i-181000*S;
     if num<0{continue;}
     let jk=(num+u-1)/u;
     let r2=sq(i)+sq(hu)+sq(jk);
     let def=(319000*S-r2).max(0)/2;
     if x.hi[0]*i+x.hi[1]*jk-h*g>=181000*S+self.extra(x,h)+def{return false;}
    }
    return true;
 }
 false
}
// The near arcs must pass cs with the same untruncated norm at both endpoints.
fn exclude(self,x:Box3,h:I,(q,q2):(Q,Q))->bool{

 let cheap=[(1030,165,0),(1040,190,0),(1040,220,0),(1040,250,0),(1050,300,0),
 (1000,0,0),(950,0,50),(900,0,80),(1080,0,0),(1100,80,0),(1100,160,0),
 (1100,250,0),(1100,0,0),(1300,150,0),(1400,100,0),(1000,400,180),
 (900,0,240),(850,0,320),(1000,300,30),(900,0,100),(800,0,180)];
 if cheap.into_iter().any(|(l,m,n)|(!self.free||m==0)&&self.cs(x,h,q,l,m,n,BASE)&&
   (q==q2||self.cs(x,h,q2,l,m,n,BASE))){return true;}
 if self.near{
  return (80..=130).any(|l|(0..=38).any(|m|(!self.free||m==0)&&
   self.cs(x,h,q,10*l,10*m,0,BASE)&&self.cs(x,h,q2,10*l,10*m,0,BASE)));
 }
 assert_eq!(q,q2);
 if self.linear(x,h,q,&[],0){return true;}
 if x.lo[0]>=440000&&TABLE.iter().enumerate().all(|(z,planes)|self.linear(x,h,q,planes,z)||
    planes.iter().copied().any(|p|(960..=1180).step_by(10).any(|l|
     (200..=750).step_by(20).any(|m|self.cs(x,h,q,l,m,0,p))))){return true;}
 if q[0]==118000||x.lo[0]<440000{
  return [800,900,950,1000,1010,1020,1030,1040,1050,1060,1070,1080,1090,1100,1110,1120,1130,1150,1200,1250]
  .into_iter().any(|l|(0..=720).step_by(10).any(|m|self.cs(x,h,q,l,m,0,BASE)));
 }
 false
}
fn visit(self,mut x:Box3,ct:&mut u64,rows:&[(Q,Q)]){
 *ct+=1;
 let r=self.r*S;
 let d=(500000-self.r)*S;
 let ab=657725;
 if !self.near{x.lo[1]=x.lo[1].max(x.lo[2]);}
 x.lo[0]=x.lo[0].max(x.lo[1]);
 x.hi[1]=x.hi[1].min(x.hi[0]);
 if !self.near{x.hi[2]=x.hi[2].min(x.hi[1]);}
 for j in 0..3{x.hi[j]=x.hi[j].min(ab-x.lo[(j+1)%3].max(x.lo[(j+2)%3]));}
 for j in 0..3{if x.lo[j]>x.hi[j]{return;}}
 let rlo=x.lo.iter().map(|&t|sq(t)).sum::<I>();
 let rhi=x.hi.iter().map(|&t|sq(t)).sum::<I>();
 if rlo>r{return;}
 let mut l=x.lo;let mut u=x.hi;l.sort();u.sort();
 let m=sq(u[0])+(sq(u[2]-l[1])+1)/2;
 let q=sq(l[1]+l[2])/2;
 let mut h=rt(S*S+r-rhi-2*up(r)*up(S*S-q)).max(rt(d*(500000-self.r)/self.r-m));
 if self.near{
  for j in 0..2{
    let delta=(x.hi[1-j]-x.lo[2]).max(x.hi[2]-x.lo[1-j]);
    for t in (0..=335000).step_by(5000){
      let rem=sq((d-t*B)/up(r))-sq((x.hi[j]-t).max(0))-(sq(delta)+1)/2;
      if rem>0{h=h.max(t*38/100+rt(rem));}
    }
  }
  if h>160000{return;}
 }else{
  h=h.max(135000);
  if x.lo[2]>=260000{
   let delta=x.hi[0]-x.lo[2];
   for t in (0..=335000).step_by(5000){
    let rem=sq((d-t*B)/up(r))-sq((x.hi[1]-t).max(0))-(sq(delta)+1)/2;
    if rem>0{h=h.max(160000.min(t*38/100+rt(rem)));}
   }
  }
  if l[0]>270000{h=h.max(160000);}
  if h>205000||l[2]*100+h*38>B*100{return;}
  if d+h*295000>up(r-sq(h))*up(r-sq(295000)){return;}
 }
 if sq(h)+rlo>r{return;}
 if rows.iter().all(|&pair|self.exclude(x,h,pair)){return;}
 let (width,j)=(0..3).map(|j|(x.hi[j]-x.lo[j],j)).max().unwrap();
 assert!(width>=2,"unresolved {x:?} height {h}");
 let mid=(x.hi[j]+x.lo[j])/2;
 let mut a=x;a.hi[j]=mid;x.lo[j]=mid;
 self.visit(a,ct,rows);self.visit(x,ct,rows);
}
}
fn main(){
    assert_eq!(std::env::args_os().len(),1,"no arguments expected");

 for (r,near,free) in [(319000,true,false),(319000,true,true),(319000,false,false)]{
  let mode=Case{r,near,free};
  let root=if near{Box3{lo:[270000;3],hi:[388000;3]}}
  else{Box3{lo:[355000,140000,140000],hi:[490000,300000,300000]}};
  let mut ct=0;
  mode.visit(root,&mut ct,&mode.rows());
  println!("PASS near={near} free={free} boxes={ct}");
 }
}
