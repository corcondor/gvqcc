use std::time::Instant;
const U:u64=0xffffffffffff;
include!("ops706.rs");
include!("ops708.rs");
#[inline(always)]fn all(z:u64)->bool{let d=z|(z>>1);(d|(d>>2))&0x111111111111==0x111111111111}
#[inline(always)]fn preds(x:u64,a:u64,b:u64)->[u64;8]{let t=x^(a&b);[t,t^a,t^b,t^a^b,t^U,t^U^a,t^U^b,t^U^a^b]}
#[inline(always)]fn index(d:u64)->usize{((d>>1)&1 | (d>>20)&2 | (d>>25)&4 |(d>>4)&8 |(d>>30)&16)as usize}
#[inline(always)]fn ck(ts:usize,d:u64,trace:bool)->bool{
 let mut count=0usize;let mut q=Y[ts];for j in 0..36{q[j]^=((d>>j)&1)*U;}
 let rec=P[ts][index(d)];q[1]=rec[0];q[14]=rec[1];q[15]=rec[2];q[18]=rec[3];q[21]=0;q[27]=0;
 rev(&mut q);let valid=rec[4];
 let l=q[15]^U^q[1];q[15]=l;
 let cc=q[24]^U^q[1]^(q[14]&(l^U^q[1]));
 for (g0,j)in preds(q[1],q[7],q[18]).into_iter().enumerate(){
    q[27]=j;q[24]=cc^(q[14]&l&j);
    let a=preds(q[16]^q[18]^q[23]^q[30]^q[34]^q[35],q[23]^q[24]^q[34],q[23]^q[24]^q[35]);
    for (g1,y)in a.into_iter().enumerate(){
      let ys=y&valid;if !all(ys){continue}
      for (g2,z)in preds(q[1]^q[9]^q[15]^q[16]^q[18]^q[30]^q[34],q[18]^q[24]^q[30],q[16]^q[24]^q[30]).into_iter().enumerate(){
       let zs=ys&z;if !all(zs){continue}
       for (g3,h)in preds(q[1]^q[7]^q[9]^q[14]^q[15]^q[18]^q[24]^q[34],q[1]^q[9]^q[15]^q[24],q[9]^q[24]^q[34]).into_iter().enumerate(){
        let hs=zs&h;if !all(hs){continue}
        for (g4,w)in preds(0,q[8]^q[24]^q[35],q[20]^q[24]^q[35]).into_iter().enumerate(){
         for (g5,u)in preds(q[20]^q[23]^q[34]^q[35]^w,q[16]^q[24]^q[26],q[16]^q[20]^q[24]^w).into_iter().enumerate(){
          if all(hs&u){if trace{println!("hit {} 0x{:x} {} {} {} {} {} {} 0x{:x} {:?}",ts,d,g0,g1,g2,g3,g4,g5,hs&u,export(&q,w));}count+=1;}
         }
        }
       }
      }
    }
 }
 count>0
}
fn main(){
 let t=Instant::now();let mut n=0;
 assert!(ck(0,1<<24,true));
 for ar in [vec![0,3,6,11,19,20],vec![0,2,3,4,6,19,20,22,24,25,29,31,33]]{let d=ar.into_iter().map(|k|1u64<<k).sum();assert!(ck(1,d,true));}
 for ts in [2,3,4,5,1]{
   let mut d=D[ts];let mut hits=0;
   for x in 0u64..1<<R.len(){
     if x!=0{d^=R[x.trailing_zeros()as usize];}
     if d==0{continue}
     if ck(ts,d,true){hits+=1;}n+=1;
     if x%1048576==1048575{println!("time {:?} total {} ts {} hits {}",t.elapsed(),n,ts,hits);}
   }
 }
}

