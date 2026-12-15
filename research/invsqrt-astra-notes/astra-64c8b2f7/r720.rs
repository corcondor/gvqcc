include!("ops720.rs");
fn rnd(r:&mut u64)->u64{*r^=*r<<13;*r^=*r>>7;*r^=*r<<17;*r}
#[inline(always)] fn prd(a:u16,b:u16,p:u16)->u16{(a&b)^((0u16.wrapping_sub(p&1))&a)^((0u16.wrapping_sub(p>>1&1))&b)}
fn main(){
 let now=std::time::Instant::now();let mut r=12746389;let mut hits=0;
 for n in 0..100_000_000{
   let k=rnd(&mut r)as usize%TT.len();let u=(rnd(&mut r)as u128)<<64|rnd(&mut r)as u128;let g=(rnd(&mut r)as u16)&4094;
   if let Some(y)=back(&TT[k],u,g){
      hits+=1;println!("hit {} {} {} {} {} {} {:?} {:.3}",n,k,DD[k],u,g,hits,y,now.elapsed().as_secs_f64());
      if hits>=60{break}
   }
 }
 println!("DONE {} {:.3}",hits,now.elapsed().as_secs_f64());
}
