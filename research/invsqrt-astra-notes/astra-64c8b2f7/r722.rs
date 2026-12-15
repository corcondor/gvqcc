include!("ops720.rs");
fn rnd(r:&mut u64)->u64{*r^=*r<<13;*r^=*r>>7;*r^=*r<<17;*r}
#[inline(always)] fn prd(a:u16,b:u16,p:u16)->u16{(a&b)^((0u16.wrapping_sub(p&1))&a)^((0u16.wrapping_sub(p>>1&1))&b)}
include!("ops722.rs");
type Q=[u16;36];
#[derive(Clone,Copy,Default)]
struct Row{ n:usize,x:[u16;8],y:[u16;8], v:u16}
struct Solver { target:Q,count:[u64;19], choice:[u16;18],r:u64,max:usize,leaves:u64 }
impl Solver{
 #[inline(never)]
 fn dfs(&mut self,q:Q,k:usize)->bool{
   self.count[k]+=1;
   if k>self.max{self.max=k;println!("depth={} spent={:?}",k,self.count);}
   if k==18{return true}
   let mut w=Row::default();fill(&q,&self.target,k,&mut w);
   self.scan(&q,&w,k,w.n,4094,w.v,0)
 }
 fn scan(&mut self,q:&Q,w:&Row,k:usize,h:usize,mask:u16,v:u16,up:u16)->bool{
   if self.leaves==0{return false}
   if h==0{
     if mask&v!=0{return false}
     self.leaves-=1;self.choice[k]=up;
     return self.dfs(step(q,k,w,up),k+1)
   }
   let j=h-1;let a=w.x[j];let b=w.y[j];let order=rnd(&mut self.r)as u16&3;
   for l in 0..4{let d=l^order;let e=v^prd(a,b,d);let f=(a^b)^(0u16.wrapping_sub((d^(d>>1))&1));if e&!f&mask==0&& self.scan(q,w,k,j,mask&f,e,up|(d<<(2*j))){return true}}
   false
 }
}
fn main(){
 let t=std::time::Instant::now();
 let mut sol=Solver{target:GO[0],count:[0;19],choice:[0;18],r:123456721,max:0,leaves:1000000};
 for n in 0..30000{
 let rand=|r:&mut u64|(rnd(r)as u128)<<64|rnd(r)as u128;
 let u=[rand(&mut sol.r),rand(&mut sol.r),rand(&mut sol.r)];
 let k=rnd(&mut sol.r)as usize%(GO.len()-1);
 sol.target=GO[k];sol.leaves=80_000;
 if sol.dfs(prefix(u),0){println!("found {} {:?} {:?}",k,u,sol.choice);break}
 if n%3000==2999{println!("tried {} {:?} {:.3}",n+1,sol.count,t.elapsed().as_secs_f64());if t.elapsed().as_secs_f64()>30.0{break}}
 }
}
