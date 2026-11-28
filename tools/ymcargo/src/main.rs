use std::fs;
use std::io::Read;
use std::thread;

fn read_i32(p:&str)->Vec<i32>{ let mut b=Vec::new(); fs::File::open(p).unwrap().read_to_end(&mut b).unwrap();
    b.chunks_exact(4).map(|c| i32::from_le_bytes([c[0],c[1],c[2],c[3]])).collect() }
fn read_f64(p:&str)->Vec<f64>{ let mut b=Vec::new(); fs::File::open(p).unwrap().read_to_end(&mut b).unwrap();
    b.chunks_exact(8).map(|c| f64::from_le_bytes([c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7]])).collect() }

struct Sys { dl:i64, indptr:Vec<i32>, indices:Vec<i32>, data:Vec<f64>,
             offset:Vec<i64>, cnt:Vec<i32>, buf:Vec<i16>, n:usize,
             i0:Vec<i16>, i1:Vec<i16>, i2:Vec<i16>, i3:Vec<i16>, kg:Vec<f64>,
             koff:Vec<i8>, kbase:Vec<i32>, klen:Vec<u16>, stride:usize, use_koff:bool, nsplit:usize }

fn build(dir:&str, tj:&[f64], use_koff:bool, nsplit:usize) -> Sys {
    let indptr=read_i32(&format!("{}/indptr.i32",dir));
    let indices=read_i32(&format!("{}/indices.i32",dir));
    let data=read_f64(&format!("{}/data.f64",dir));
    let bflat=read_i32(&format!("{}/B.i32",dir));
    let dl=(bflat.len()/3) as i64;
    let mut jv=vec![0i64;dl as usize]; let mut mv=vec![0i64;dl as usize]; let mut nv=vec![0i64;dl as usize];
    for i in 0..dl as usize { jv[i]=bflat[3*i] as i64; mv[i]=bflat[3*i+1] as i64; nv[i]=bflat[3*i+2] as i64; }
    // map (m,n)->list of i3
    use std::collections::HashMap;
    let mut map:HashMap<(i64,i64),Vec<i16>>=HashMap::new();
    for i in 0..dl as usize { map.entry((mv[i],nv[i])).or_insert_with(Vec::new).push(i as i16); }
    let a3=dl*dl; let nsa=(a3*dl) as usize;
    let mut offset=vec![0i64;nsa]; let mut cnt=vec![0i32;nsa]; let mut buf=vec![0i16;nsa*4];
    let mut cur=0i64;
    for i0 in 0..dl as usize { for i1 in 0..dl as usize { for i2 in 0..dl as usize {
        let a=i0*a3 as usize + i1*dl as usize + i2;
        let key=(-(mv[i0]+mv[i1]+mv[i2]), -(nv[i0]+nv[i1]+nv[i2]));
        offset[a]=cur;
        if let Some(v)=map.get(&key){ cnt[a]=v.len() as i32;
            for (k,&ii) in v.iter().enumerate(){ if k<4 { buf[cur as usize+k]=ii; } }
            cur+=v.len() as i64; }
    }}}
    let n=cur as usize;
    let mut i0v=vec![0i16;n]; let mut i1v=vec![0i16;n]; let mut i2v=vec![0i16;n]; let mut i3v=vec![0i16;n];
    let mut kg=vec![0.0f64;n];
    for a in 0..nsa { let c=cnt[a]; if c==0 { continue; }
        let aa=a as i64; let i0=(aa/(dl*dl)) as usize; let r=(aa%(dl*dl)) as usize; let i1=(r/dl as usize) as usize; let i2=(r%dl as usize) as usize;
        for k in 0..c as usize { let s=(offset[a] as usize)+k;
            i0v[s]=i0 as i16; i1v[s]=i1 as i16; i2v[s]=i2 as i16; i3v[s]=buf[offset[a] as usize+k];
            kg[s]=tj[jv[i0] as usize]*tj[jv[i1] as usize]*tj[jv[i2] as usize]*tj[jv[i3v[s] as usize] as usize]; }
    }
    // precompute koff: for each pair t, for each state s, for each row entry j: index of i3 in target list
    let pairs6:[(usize,usize);6]=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];
    let a3s=dl*dl;
    let mut maxl=0usize; for r in 0..(dl*dl) as usize { let l=(indptr[r+1]-indptr[r]) as usize; if l>maxl { maxl=l; } }
    eprintln!("[maxl(P2 row nnz)={}]",maxl);
    let stride=maxl+1;
    let big = 6usize.saturating_mul(n).saturating_mul(stride);
    let use_koff2 = use_koff && big < 2_000_000_000usize;
    eprintln!("[koff would be {:.2} GB -> use_koff={}]", (big as f64)*1e-9, use_koff2);
    let mut koff:Vec<i8> = if use_koff2 { vec![0i8;6*n*stride] } else { Vec::new() };
    let mut kbase=vec![0i32;6*n]; let mut klen=vec![0u16;6*n];
    for t in 0..6 { let (mu,nu)=pairs6[t];
        for st in 0..n {
            let ii0=i0v[st] as i64; let ii1=i1v[st] as i64; let ii2=i2v[st] as i64; let ii3=i3v[st] as i64;
            let (a1,a2)=match (mu,nu) { (0,1)=>(ii0,ii1),(0,2)=>(ii0,ii2),(0,3)=>(ii0,ii3),(1,2)=>(ii1,ii2),(1,3)=>(ii1,ii3),_=>(ii2,ii3) };
            let row=(a1*dl+a2) as usize;
            let base=kbase[t*n+st];
            let _=base;
            let off0=indptr[row] as usize;
            kbase[t*n+st]=off0 as i32;
            let l=(indptr[row+1]-indptr[row]) as u16;
            klen[t*n+st]=l;
            for j in 0..l as usize {
                let ptr=off0+j;
                let sa=indices[ptr] as i64; let na1=sa/dl; let na2=sa%dl;
                let mut b0=ii0; let mut b1=ii1; let mut b2=ii2; let mut b3=ii3;
                match mu {0=>b0=na1,1=>b1=na1,2=>b2=na1,_=>b3=na1}
                match nu {0=>b0=na2,1=>b1=na2,2=>b2=na2,_=>b3=na2}
                let ap=(b0*a3s+b1*dl+b2) as usize;
                let o=offset[ap] as usize; let c=cnt[ap] as usize;
                let mut kk = -1i8;
                for q in 0..c { if buf[o+q]==b3 as i16 { kk=q as i8; break; } }
                if use_koff2 { koff[(t*n+st)*stride+j]=kk; }
            }
        }
    }
    Sys{dl,indptr,indices,data,offset,cnt,buf,n,i0:i0v,i1:i1v,i2:i2v,i3:i3v,kg,koff,kbase,klen,stride,use_koff:use_koff2,nsplit}
}

fn mv(s:&Sys, x:&[f64], use_koff:bool) -> Vec<f64> {
    let n=s.n; let dl=s.dl; let a3=dl*dl;
    let pairs:[(usize,usize);6]=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];
    let ns=s.nsplit;
    let mut out=vec![0.0f64;n];
    thread::scope(|sc|{
        let mut handles=Vec::new();
        for t in 0..6 {
            let (mu,nu)=pairs[t];
            for chunk in 0..ns {
                let lo = n*chunk/ns; let hi = n*(chunk+1)/ns;
                let xr=x;
                let h=sc.spawn(move||{
                    let mut loc=vec![0.0f64;n];
                    let tn=t*n;
                    for st in lo..hi {
                        let v=xr[st];
                        if v==0.0 { continue; }
                        let ii0=s.i0[st] as i64; let ii1=s.i1[st] as i64; let ii2=s.i2[st] as i64; let ii3=s.i3[st] as i64;
                        let (a1,a2)=match (mu,nu) { (0,1)=>(ii0,ii1),(0,2)=>(ii0,ii2),(0,3)=>(ii0,ii3),(1,2)=>(ii1,ii2),(1,3)=>(ii1,ii3),_=>(ii2,ii3) };
                        let row=(a1*dl+a2) as usize;
                        if use_koff {
                            let off0=s.kbase[tn+st] as usize;
                            let l=s.klen[tn+st] as usize;
                            for j in 0..l {
                                let ptr=off0+j;
                                let sa=s.indices[ptr] as i64; let na1=sa/dl; let na2=sa%dl;
                                let mut b0=ii0; let mut b1=ii1; let mut b2=ii2; let mut b3=ii3;
                                match mu {0=>b0=na1,1=>b1=na1,2=>b2=na1,_=>b3=na1}
                                match nu {0=>b0=na2,1=>b1=na2,2=>b2=na2,_=>b3=na2}
                                let ap=(b0*a3+b1*dl+b2) as usize;
                                let o=s.offset[ap] as usize;
                                let kk=s.koff[(tn+st)*s.stride+j];
                                if kk>=0 { loc[o+(kk as usize)]+=s.data[ptr]*v; }
                            }
                        } else {
                            let off0=s.indptr[row] as usize;
                            let off1=s.indptr[row+1] as usize;
                            for ptr in off0..off1 {
                                let sa=s.indices[ptr] as i64; let na1=sa/dl; let na2=sa%dl;
                                let mut b0=ii0; let mut b1=ii1; let mut b2=ii2; let mut b3=ii3;
                                match mu {0=>b0=na1,1=>b1=na1,2=>b2=na1,_=>b3=na1}
                                match nu {0=>b0=na2,1=>b1=na2,2=>b2=na2,_=>b3=na2}
                                let ap=(b0*a3+b1*dl+b2) as usize;
                                let o=s.offset[ap] as usize; let c=s.cnt[ap] as usize;
                                for q in 0..c { if s.buf[o+q]==b3 as i16 { loc[o+q]+=s.data[ptr]*v; break; } }
                            }
                        }
                    }
                    loc
                });
                handles.push(h);
            }
        }
        let mut acc=vec![0.0f64;n];
        for h in handles { let loc=h.join().unwrap(); for i in 0..n { acc[i]+=loc[i]; } }
        acc
    })
}fn axpy(y:&mut [f64], a:f64, x:&[f64]){ for i in 0..y.len(){ y[i]+=a*x[i]; } }
fn dot(x:&[f64],y:&[f64])->f64{ x.iter().zip(y).map(|(a,b)|a*b).sum() }
fn nrm(x:&[f64])->f64{ dot(x,x).sqrt() }

fn expm_apply(s:&Sys, coeff:f64, v:&[f64]) -> Vec<f64> {
    // exp(coeff*V) v : plain Taylor, K=45 (sufficient: ||coeff*V||<=3*beta_s)
    let mut w=v.to_vec(); let mut term=v.to_vec();
    for k in 1..=36i64 {
        let tv=mv(s,&term,s.use_koff);
        for i in 0..w.len(){ term[i]=coeff*tv[i]/(k as f64); }
        axpy(&mut w,1.0,&term);
    }
    w
}fn expm_taylor_apply(s:&Sys, a2:f64, v:&[f64], kterms:i64) -> Vec<f64> {
    let mut w=v.to_vec(); let mut term=v.to_vec();
    for k in 1..=kterms { let tv=mv(s,&term,s.use_koff); for i in 0..w.len(){ term[i]=a2*tv[i]/(k as f64); } axpy(&mut w,1.0,&term); }
    w
}

fn bessel_i(nu:usize, z:f64) -> f64 {
    // I_nu(z) = sum_{k>=0} (z/2)^{2k+nu} / (k! (k+nu)!)
    let h=z*0.5;
    let mut term = h.powi(nu as i32);
    for k in 1..=nu { term /= k as f64; }   // 1/nu!
    let mut sum = term;
    for k in 1..600 {
        term *= h*h/((k as f64)*((k+nu) as f64));
        sum += term;
        if term.abs() < 1e-300*sum.abs().max(1e-300) { break; }
        if term.abs() < 1e-18*sum.abs() { break; }
    }
    sum
}
fn tj_of(beta_t:f64, jmax:usize) -> Vec<f64> {
    let d=bessel_i(1,beta_t);
    (0..=jmax).map(|j| bessel_i(j+1,beta_t)/d).collect()
}
fn main(){
    let args:Vec<String>=std::env::args().collect();
    let dir=&args[1]; let betas: f64=args[2].parse().unwrap();
    let mode:&str = if args.len()>3 { &args[3] } else { "t" };
    let t0=std::time::Instant::now();
    let mut tj=read_f64(&format!("{}/tj.f64",dir));
    if args.len()>5 { let bt:f64=args[5].parse().unwrap(); let jmax=tj.len()-1; tj=tj_of(bt,jmax); eprintln!("[using beta_t={} (recomputed tj)]",bt); }
    let use_koff = args.len()<=6 || args[6]!="nokoff";
    let nsplit:usize = if args.len()>7 { args[7].parse().unwrap() } else { 1 };
    let s=build(dir,&tj,use_koff,nsplit);
    eprintln!("[dimG={} built {:.1}s]",s.n,t0.elapsed().as_secs_f64());
    if mode=="chk" {
        let mut st2:u64=12345678901234567;
        let mut x=vec![0.0f64;s.n];
        for i in 0..s.n { st2^=st2<<13; st2^=st2>>7; st2^=st2<<17; x[i]=((st2>>11) as f64)/((1u64<<53) as f64)-0.5; }
        eprintln!("[chk: koff avail={} stride={}]", s.use_koff, s.stride);
        let y1=mv(&s,&x,true);
        let y2=mv(&s,&x,false);
        let n1=nrm(&y1); let n2=nrm(&y2);
        let mut d=vec![0.0f64;s.n]; for i in 0..s.n { d[i]=y1[i]-y2[i]; }
        let nd=nrm(&d);
        let mut nn1=0usize; let mut nn2=0usize;
        for i in 0..s.n { if y1[i].abs()>1e-13 { nn1+=1; } if y2[i].abs()>1e-13 { nn2+=1; } }
        eprintln!("[chk koff: norm={:.10e} nnz={}]", n1, nn1);
        eprintln!("[chk srch: norm={:.10e} nnz={}]", n2, nn2);
        eprintln!("[chk DIFF norm={:.10e} reldiff={:.3e}]", nd, nd/n1.max(1e-300));
        return;
    }
    let n=s.n;
    // vacuum state e0
    let mut e0=vec![0.0f64;n];
    // (0,0,0,0) : i0=i1=i2=i3=0 -> a=0,k=0
    e0[0]=1.0;
    // --- diagnostics ---
    {
        let w=mv(&s,&e0,s.use_koff);
        let mut nnz=0usize; for i in 0..n { if w[i].abs()>1e-14 { nnz+=1; } }
        eprintln!("[DIAG norm(Ve0)={:.10e}  <e0,Ve0>={:.10e}  nnz={}]",nrm(&w),dot(&e0,&w),nnz);
        let ones=vec![1.0f64;n];
        let w1=mv(&s,&ones,s.use_koff);
        eprintln!("[DIAG sym <1,Ve0>={:.10e}  <V1,e0>={:.10e}]",dot(&ones,&w),dot(&w1,&e0));
        let mut mx=0.0f64; for i in 0..n { if w[i].abs()>mx { mx=w[i].abs(); } }
        eprintln!("[DIAG max|Ve0|={:.10e}]",mx);
    }    let isV = mode=="v";
    let mk= |v:&[f64]| -> Vec<f64> {
        if isV { return mv(&s,v,s.use_koff); }
        let w=expm_apply(&s,0.5*betas,v); let mut z=vec![0.0;n]; for i in 0..n { z[i]=s.kg[i]*w[i]; } expm_apply(&s,0.5*betas,&z) };
    // scale
    let w0=mk(&e0);
    // <e0| K |e0> * e^{...} : scale = <e0| M K M |e0> evaluated on e0
    let mut mfe0=expm_apply(&s,0.5*betas,&e0);
    let mut z=vec![0.0;n]; for i in 0..n { z[i]=s.kg[i]*mfe0[i]; }
    let mkm=expm_apply(&s,0.5*betas,&z);
    let scale= if isV { 1.0 } else { dot(&e0,&mkm) };
    eprintln!("[beta_s={} scale={:.6e} {:.1}s]",betas,scale,t0.elapsed().as_secs_f64());
    // Lanczos on T (k=2)
    let kv:usize = if isV { 40 } else { if args.len()>4 { args[4].parse().unwrap() } else { 6 } };
    // pseudo-random start (e0 has ZERO overlap with top eigenvectors!)
    let mut st:u64=88172645463325252;
    let mut v0=vec![0.0f64;n];
    for i in 0..n { st^=st<<13; st^=st>>7; st^=st<<17; v0[i]=((st>>11) as f64)/((1u64<<53) as f64)-0.5; }
    let b0n=nrm(&v0); for i in 0..n { v0[i]/=b0n; }
    let mut q:Vec<Vec<f64>>=Vec::new(); let mut qprev=vec![0.0f64;n];
    q.push(v0);
    let mut al=vec![0.0f64;kv+5]; let mut be=vec![0.0f64;kv+5];
    for j in 0..kv {
        let wv=mk(&q[j]); let av:Vec<f64>=wv.iter().map(|x|x/scale).collect();
        let a=dot(&q[j],&av);   // q[j] is orthogonal to qprev, so no correction needed
        al[j]=a;
        let mut r:Vec<f64>=av.iter().enumerate().map(|(i,x)|x-al[j]*q[j][i]-if j>0 {be[j]*qprev[i]} else {0.0}).collect();
        for p in 0..q.len() { let c=dot(&r,&q[p]); if c!=0.0 { for i in 0..n { r[i]-=c*q[p][i]; } } }
        let b=nrm(&r); be[j+1]=b;
        eprintln!("  lanczos {} : alpha={:.10e} beta={:.4e} [{:.1}s]",j,al[j],b,t0.elapsed().as_secs_f64());
        if b<1e-14 { break; }
        qprev=q[j].clone();
        let nv:Vec<f64>=r.iter().map(|x|x/b).collect();
        q.push(nv);
    }
    // tridiagonal eigen
    let m=q.len();
    let mut h=vec![vec![0.0f64;m];m];
    for i in 0..m { h[i][i]=al[i]; if i+1<m { h[i][i+1]=be[i+1]; h[i+1][i]=be[i+1]; } }
    // Jacobi
    let ev=jacobi_eig(h.clone(), m);
    let mut sorted=ev.clone(); sorted.sort_by(|a,b| b.partial_cmp(a).unwrap());
    eprintln!("[lanczos eigenvalues: {:?}]",&sorted[..m.min(6)]);
    let t1=sorted[0]; let t2=if m>1 {sorted[1]} else {0.0};
    println!("beta_s={} t1={:.12e} t2={:.12e} r={:.12} m a={:.10}",betas,t1,t2,t2/t1,-(t2/t1).ln());
    eprintln!("[DONE {:.1}s]",t0.elapsed().as_secs_f64());
}

fn jacobi_eig(mut a:Vec<Vec<f64>>, n:usize)->Vec<f64>{
    for it in 0..100 { 
        let mut off=0.0; for i in 0..n { for j in i+1..n { off+=a[i][j]*a[i][j]; } }
        if off<1e-28 { break; }
        for p in 0..n { for q in p+1..n {
            if a[p][q].abs()<1e-30 { continue; }
            let theta=(a[q][q]-a[p][p])/(2.0*a[p][q]);
            let t=if theta>=0.0 {1.0/(theta+(1.0+theta*theta).sqrt())} else {-1.0/(-theta+(1.0+theta*theta).sqrt())};
            let c=1.0/(1.0+t*t).sqrt(); let s=t*c;
            for k in 0..n { let akp=a[k][p]; let akq=a[k][q]; a[k][p]=c*akp-s*akq; a[k][q]=s*akp+c*akq; }
            for k in 0..n { let apk=a[p][k]; let aqk=a[q][k]; a[p][k]=c*apk-s*aqk; a[q][k]=s*apk+c*aqk; }
        }}
        let _=it;
    }
    (0..n).map(|i|a[i][i]).collect()
}

















