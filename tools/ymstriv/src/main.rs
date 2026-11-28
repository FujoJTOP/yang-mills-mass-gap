use std::fs; use std::io::Read; use std::collections::HashMap;
fn read_i32(p:&str)->Vec<i32>{ let mut b=Vec::new(); fs::File::open(p).unwrap().read_to_end(&mut b).unwrap();
    b.chunks_exact(4).map(|c| i32::from_le_bytes([c[0],c[1],c[2],c[3]])).collect() }
fn read_f64(p:&str)->Vec<f64>{ let mut b=Vec::new(); fs::File::open(p).unwrap().read_to_end(&mut b).unwrap();
    b.chunks_exact(8).map(|c| f64::from_le_bytes([c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7]])).collect() }
fn bessel_i(nu:usize,z:f64)->f64{ let h=z*0.5; let mut t=h.powi(nu as i32); for k in 1..=nu { t/=k as f64; }
    let mut s=t; for k in 1..600 { t*=h*h/((k as f64)*((k+nu) as f64)); s+=t; if t.abs()<1e-18*s.abs() {break;} } s }
fn tj_of(bt:f64,jmax:usize)->Vec<f64>{ let d=bessel_i(1,bt); (0..=jmax).map(|j| bessel_i(j+1,bt)/d).collect() }

fn main(){
    let a:Vec<String>=std::env::args().collect();
    let dir=&a[1]; let beta_s:f64=a[2].parse().unwrap(); let kv:usize=a[3].parse().unwrap();
    let beta_t:f64=a[4].parse().unwrap(); let kexp:i64= if a.len()>5 { a[5].parse().unwrap() } else { 36 };
    let t0=std::time::Instant::now();
    let indptr=read_i32(&format!("{}/indptr.i32",dir));
    let indices=read_i32(&format!("{}/indices.i32",dir));
    let data=read_f64(&format!("{}/data.f64",dir));
    let bf=read_i32(&format!("{}/B.i32",dir));
    let dl=(bf.len()/3) as i64;
    let mut jv=vec![0i64;dl as usize];
    let mut mv_=vec![0i64;dl as usize];
    let mut nv_=vec![0i64;dl as usize];
    for i in 0..dl as usize { jv[i]=bf[3*i] as i64; mv_[i]=bf[3*i+1] as i64; nv_[i]=bf[3*i+2] as i64; }
    let mut map:HashMap<(i64,i64),Vec<i16>>=HashMap::new();
    for i in 0..dl as usize { map.entry((mv_[i],nv_[i])).or_insert_with(Vec::new).push(i as i16); }
    let a3=dl*dl; let nsa=a3*dl;
    // GI states (i0,i1,i2,i3) laid out by (i0,i1,i2)
    let mut offset=vec![0i64;nsa as usize]; let mut cnt=vec![0i32;nsa as usize]; let mut buf=vec![0i16;nsa as usize*4];
    let mut cur=0i64;
    for i0 in 0..dl as usize { for i1 in 0..dl as usize { for i2 in 0..dl as usize {
        let ix=i0*a3 as usize+i1*dl as usize+i2;
        let key=(-(mv_[i0]+mv_[i1]+mv_[i2]), -(nv_[i0]+nv_[i1]+nv_[i2]));
        offset[ix]=cur;
        if let Some(v)=map.get(&key){ cnt[ix]=v.len() as i32;
            for (k,&ii) in v.iter().enumerate(){ if k<4 { buf[cur as usize+k]=ii; } } cur+=v.len() as i64; }
    }}}
    let n=cur as usize;
    eprintln!("[dimG={} {:.1}s]",n,t0.elapsed().as_secs_f64());
    // states arrays
    let mut i0v=vec![0i16;n]; let mut i1v=vec![0i16;n]; let mut i2v=vec![0i16;n]; let mut i3v=vec![0i16;n];
    for ix in 0..nsa as usize { let c=cnt[ix]; if c==0 {continue;}
        let i0=(ix as i64/(a3)) as usize; let r=(ix as i64%(a3)) as usize; let i1=(r/dl as usize) as usize; let i2=(r%dl as usize) as usize;
        for k in 0..c as usize { let s=offset[ix] as usize+k; i0v[s]=i0 as i16; i1v[s]=i1 as i16; i2v[s]=i2 as i16; i3v[s]=buf[offset[ix] as usize+k]; }
    }
    // orbit id: canonical = sorted 4-tuple
    let mut orbit_map:HashMap<(i16,i16,i16,i16),i32>=HashMap::new();
    let mut orbit_of=vec![0i32;n];
    let mut osize:Vec<i64>=Vec::new();
    for s in 0..n {
        let mut t=[i0v[s],i1v[s],i2v[s],i3v[s]]; t.sort();
        let key=(t[0],t[1],t[2],t[3]);
        let id=*orbit_map.entry(key).or_insert_with(||{ osize.push(0); (osize.len()-1) as i32 });
        orbit_of[s]=id; osize[id as usize]+=1;
    }
    let nO=osize.len();
    eprintln!("[#orbits={} (dimG/24={}) {:.1}s]",nO,n/24,t0.elapsed().as_secs_f64());
    // build M = 6 * P_(01) restricted to trivial rep, with 1/sqrt(|O||O'|)
    let mut acc:HashMap<(i32,i32),f64>=HashMap::new();
    let mu=0usize; let nu=1usize;
    for s in 0..n {
        let ii0=i0v[s] as i64; let ii1=i1v[s] as i64; let ii2=i2v[s] as i64; let ii3=i3v[s] as i64;
        let row=(ii0*dl+ii1) as usize;
        let oj=orbit_of[s];
        for ptr in indptr[row] as usize..indptr[row+1] as usize {
            let sa=indices[ptr] as i64; let na1=sa/dl; let na2=sa%dl;
            let b0=na1; let b1=na2; let b2=ii2; let b3=ii3;
            let ap=(b0*a3+b1*dl+b2) as usize; let o=offset[ap] as usize; let c=cnt[ap] as usize;
            for q in 0..c { if buf[o+q]==b3 as i16 {
                let ai=o+q; let oi=orbit_of[ai];
                *acc.entry((oi,oj)).or_insert(0.0)+=data[ptr];
                break; } }
        }
    }
    eprintln!("[acc entries={} {:.1}s]",acc.len(),t0.elapsed().as_secs_f64());
    let mut rowv:Vec<(i32,i32,f64)>=acc.into_iter().map(|((i,j),v)|(i,j,v)).collect();
    rowv.sort_by_key(|t|(t.0,t.1));
    let mut p=vec![0i32;nO+1];
    for t in &rowv { p[t.0 as usize+1]+=1; }
    for i in 0..nO { p[i+1]+=p[i]; }
    let mut ci=vec![0i32;rowv.len()]; let mut cd=vec![0.0f64;rowv.len()];
    for (k,t) in rowv.iter().enumerate(){ ci[k]=t.1 as i32; cd[k]=t.2; }
    // normalize
    let inv:Vec<f64>=osize.iter().map(|&s| 1.0/(s as f64).sqrt()).collect();
    for k in 0..ci.len(){ let i=rowv[k].0 as usize; let j=ci[k] as usize; cd[k]*= 6.0*inv[i]*inv[j]; }
    if a.len()>6 && a[6]=="dump" {
        use std::io::Write;
        let mut f1=std::fs::File::create(format!("{}/M_indptr.i32",dir)).unwrap();
        for v in &p { f1.write_all(&v.to_le_bytes()).unwrap(); }
        let mut f2=std::fs::File::create(format!("{}/M_indices.i32",dir)).unwrap();
        for v in &ci { f2.write_all(&v.to_le_bytes()).unwrap(); }
        let mut f3=std::fs::File::create(format!("{}/M_data.f64",dir)).unwrap();
        for v in &cd { f3.write_all(&v.to_le_bytes()).unwrap(); }
        println!("dumped nO={} nnz={}", nO, ci.len());
        return;
    }
    // KG diagonal per orbit
    let tj=tj_of(beta_t,dl as usize-1);
    let mut kg=vec![0.0f64;nO];
    for s in 0..n { let o=orbit_of[s] as usize;
        if kg[o]==0.0 { kg[o]=tj[jv[i0v[s] as usize] as usize]*tj[jv[i1v[s] as usize] as usize]*tj[jv[i2v[s] as usize] as usize]*tj[jv[i3v[s] as usize] as usize]; } }
    // --- estimate lambda_max of M by power iteration, then use M - lam_max*I to avoid overflow ---
    let mut lam_max = 0.0f64;
    {
        let mut v0=vec![0.0f64;nO];
        let mut st2:u64=99887766554433u64;
        for i in 0..nO { st2^=st2<<13; st2^=st2>>7; st2^=st2<<17; v0[i]=((st2>>11) as f64)/((1u64<<53) as f64)-0.5; }
        let mut nn=(v0.iter().map(|x|x*x).sum::<f64>()).sqrt(); for i in 0..nO { v0[i]/=nn; }
        for _ in 0..200 {
            let mut y=vec![0.0f64;nO];
            for i in 0..nO { let xi=v0[i]; if xi==0.0 {continue;} for k in p[i] as usize..p[i+1] as usize { y[ci[k] as usize]+=cd[k]*xi; } }
            nn=(y.iter().map(|x|x*x).sum::<f64>()).sqrt();
            if nn < 1e-300 { break; }
            for i in 0..nO { v0[i]=y[i]/nn; }
            lam_max=nn;
        }
        // Rayleigh quotient
        let mut y=vec![0.0f64;nO];
        for i in 0..nO { let xi=v0[i]; if xi==0.0 {continue;} for k in p[i] as usize..p[i+1] as usize { y[ci[k] as usize]+=cd[k]*xi; } }
        lam_max=v0.iter().zip(&y).map(|(a,b)|a*b).sum::<f64>();
    }
    eprintln!("[lam_max(M)={:.10}]",lam_max);
    // ---- two-coupling family:  V_t = V + t*V^2  (adjoint-plaquette-like second coupling) ----
    let tw: f64 = if a.len()>7 { a[7].parse().unwrap() } else { 0.0 };
    let mvr_raw = |x:&Vec<f64>| -> Vec<f64> {
        let mut y=vec![0.0f64;nO];
        for i in 0..nO { let xi=x[i]; if xi==0.0 {continue;} for k in p[i] as usize..p[i+1] as usize { y[ci[k] as usize]+=cd[k]*xi; } }
        y
    };
    let mvr_t = |x:&Vec<f64>| -> Vec<f64> {
        let y=mvr_raw(x);
        if tw==0.0 { return y; }
        let z=mvr_raw(&y);
        let mut r=vec![0.0f64;nO];
        for i in 0..nO { r[i]=y[i]+tw*z[i]; }
        r
    };
    eprintln!("[two-coupling t = {}]", tw);    let mvr_s = |x:&Vec<f64>| -> Vec<f64> {
        let mut y=vec![0.0f64;nO];
        for i in 0..nO { let xi=x[i]; if xi==0.0 {continue;} for k in p[i] as usize..p[i+1] as usize { y[ci[k] as usize]+=cd[k]*xi; } }
        for i in 0..nO { y[i]-=lam_max*x[i]; }
        y
    };
    // matvec on reduced space
    let mvr = |x:&[f64]| -> Vec<f64> {
        let mut y=vec![0.0f64;nO];
        for i in 0..nO { let xi=x[i]; if xi==0.0 {continue;} for k in p[i] as usize..p[i+1] as usize { y[ci[k] as usize]+=cd[k]*xi; } }
        y
    };
    let expm_apply = |v:&Vec<f64>, c:f64| -> Vec<f64> {
        let mut w=v.clone(); let mut term=v.clone();
        for k in 1..=kexp { let tv=mvr_s(&term); for i in 0..nO { term[i]=c*tv[i]/(k as f64); } for i in 0..nO { w[i]+=term[i]; } }
        w
    };
    let isV = a.len()>6 && a[6]=="v";
    let mk = |v:&Vec<f64>| -> Vec<f64> {
        if isV { return mvr_t(v); }
        let w=expm_apply(v,0.5*beta_s); let z:Vec<f64>=(0..nO).map(|i|kg[i]*w[i]).collect(); expm_apply(&z,0.5*beta_s) };
    // scale
    let mut e0=vec![0.0f64;nO];
    { let mut best=0usize;
      for s in 0..n { if i0v[s]==0 && i1v[s]==0 && i2v[s]==0 && i3v[s]==0 { best=orbit_of[s] as usize; break; } }
      e0[best]=1.0; }    let w0=mk(&e0); let mut sc=0.0; for i in 0..nO { sc+=w0[i]*kg[i]*w0[i]; } if isV { sc=1.0; }
    eprintln!("[reduced nO={} scale={:.6e} {:.1}s]",nO,sc,t0.elapsed().as_secs_f64());
    // Lanczos
    let mut st:u64=88172645463325252;
    let mut v0=vec![0.0f64;nO];
    for i in 0..nO { st^=st<<13; st^=st>>7; st^=st<<17; v0[i]=((st>>11) as f64)/((1u64<<53) as f64)-0.5; }
    let nn=(v0.iter().map(|x|x*x).sum::<f64>()).sqrt(); for i in 0..nO { v0[i]/=nn; }
    let mut q:Vec<Vec<f64>>=vec![v0];
    let mut al=vec![0.0f64;kv+5]; let mut be=vec![0.0f64;kv+5];
    let dot=|x:&Vec<f64>,y:&Vec<f64>| -> f64 { x.iter().zip(y).map(|(a,b)|a*b).sum() };
    let nrm=|x:&Vec<f64>| -> f64 { dot(x,x).sqrt() };
    for j in 0..kv {
        let wv=mk(&q[j]); let av:Vec<f64>=wv.iter().map(|x|x/sc).collect();
        al[j]=dot(&q[j],&av);
        let mut r:Vec<f64>=av.iter().enumerate().map(|(i,x)| x-al[j]*q[j][i]-if j>0 {be[j]*q[j-1][i]} else {0.0}).collect();
        for pp in 0..q.len() { let c=dot(&r,&q[pp]); if c!=0.0 { for i in 0..nO { r[i]-=c*q[pp][i]; } } }
        let b=nrm(&r); be[j+1]=b;
        if b<1e-14 { break; }
        let nv:Vec<f64>=r.iter().map(|x|x/b).collect(); q.push(nv);
    }
    let m=q.len();
    let mut h=vec![vec![0.0f64;m];m];
    for i in 0..m { h[i][i]=al[i]; if i+1<m { h[i][i+1]=be[i+1]; h[i+1][i]=be[i+1]; } }
    // jacobi
    for _it in 0..200 { let mut off=0.0; for i in 0..m { for j in i+1..m { off+=h[i][j]*h[i][j]; } } if off<1e-28 { break; }
        for pp in 0..m { for qq in pp+1..m { if h[pp][qq].abs()<1e-30 {continue;}
            let th=(h[qq][qq]-h[pp][pp])/(2.0*h[pp][qq]);
            let t=if th>=0.0 {1.0/(th+(1.0+th*th).sqrt())} else {-1.0/(-th+(1.0+th*th).sqrt())};
            let c=1.0/(1.0+t*t).sqrt(); let s=t*c;
            for k in 0..m { let a1=h[k][pp]; let a2=h[k][qq]; h[k][pp]=c*a1-s*a2; h[k][qq]=s*a1+c*a2; }
            for k in 0..m { let a1=h[pp][k]; let a2=h[qq][k]; h[pp][k]=c*a1-s*a2; h[qq][k]=s*a1+c*a2; }
        }}
    }
    let mut ev:Vec<f64>=(0..m).map(|i|h[i][i]).collect(); ev.sort_by(|x,y|y.partial_cmp(x).unwrap());
    eprintln!("[lanczos ev: {:?}]",&ev[..m.min(8)]);
    { let mut dg=Vec::new(); for i in 1..m.min(8) { dg.push(ev[i]-ev[i-1]); } eprintln!("[gaps: {:?}]",dg); }
    // ---- crit mode: top eigenspace of V_G (unshifted), its degeneracy, and K_G matrix on it ----
    if isV {
        let mut w:Vec<Vec<f64>>=q.clone();
        // eigenvectors of tridiagonal h -> Ritz vectors
        let mut h2=vec![vec![0.0f64;m];m];
        for i in 0..m { h2[i][i]=al[i]; if i+1<m { h2[i][i+1]=be[i+1]; h2[i+1][i]=be[i+1]; } }
        let mut vec=vec![vec![0.0f64;m];m];
        for i in 0..m { vec[i][i]=1.0; }
        for _it in 0..300 { let mut off=0.0; for i in 0..m { for j in i+1..m { off+=h2[i][j]*h2[i][j]; } } if off<1e-30 { break; }
            for pp in 0..m { for qq in pp+1..m { if h2[pp][qq].abs()<1e-32 {continue;}
                let th=(h2[qq][qq]-h2[pp][pp])/(2.0*h2[pp][qq]);
                let t=if th>=0.0 {1.0/(th+(1.0+th*th).sqrt())} else {-1.0/(-th+(1.0+th*th).sqrt())};
                let c=1.0/(1.0+t*t).sqrt(); let s=t*c;
                for k in 0..m { let a1=h2[k][pp]; let a2=h2[k][qq]; h2[k][pp]=c*a1-s*a2; h2[k][qq]=s*a1+c*a2; }
                for k in 0..m { let a1=h2[pp][k]; let a2=h2[qq][k]; h2[pp][k]=c*a1-s*a2; h2[qq][k]=s*a1+c*a2; }
                for k in 0..m { let a1=vec[k][pp]; let a2=vec[k][qq]; vec[k][pp]=c*a1-s*a2; vec[k][qq]=s*a1+c*a2; }
            }}
        }
        let mut idx:Vec<usize>=(0..m).collect(); idx.sort_by(|&a,&b| h2[b][b].partial_cmp(&h2[a][a]).unwrap());
        let kk=m.min(8);
        let mut ritz:Vec<Vec<f64>>=Vec::new();
        let mut vals:Vec<f64>=Vec::new();
        for &ii in idx.iter().take(kk) {
            let mut r=vec![0.0f64;nO];
            for j in 0..m { let c=vec[j][ii]; if c==0.0 {continue;} let qj=&w[j]; for a in 0..nO { r[a]+=c*qj[a]; } }
            let nn=(r.iter().map(|x|x*x).sum::<f64>()).sqrt();
            let lam=h2[ii][ii];   // matvec is already the RAW M (mvr_t) -> do NOT add lam_max
            vals.push(lam);
            for a in 0..nO { r[a]/=nn; }
            ritz.push(r);
        }
        println!("V_G top vals (unshifted): {:?}", &vals[..kk.min(vals.len())]);
        // degeneracy of the top
        let mut deg=1usize;
        while deg<kk && (vals[deg]-vals[0]).abs() < 1e-5 { deg+=1; }
        println!("top degeneracy (tol 1e-5) = {}", deg);
        // K_G matrix on the top-degenerate subspace (K_G diagonal with kg[a])
        let mut K=vec![vec![0.0f64;deg];deg];
        for i in 0..deg { for j in 0..deg {
            let mut acc=0.0f64;
            for a in 0..nO { acc+=ritz[i][a]*kg[a]*ritz[j][a]; }
            K[i][j]=acc;
        }}
        println!("K_G matrix on top eigenspace (deg {}):", deg);
        for i in 0..deg { let row:Vec<String>=K[i].iter().map(|x|format!("{:.6}",x)).collect(); println!("  [{}]",row.join(", ")); }
        // is it scalar? ratio of eigenvalues
        let mut km=vec![vec![0.0f64;deg];deg];
        for i in 0..deg { for j in 0..deg { km[i][j]=K[i][j]; } }
        for _it in 0..200 { let mut off=0.0; for i in 0..deg { for j in i+1..deg { off+=km[i][j]*km[i][j]; } } if off<1e-28 { break; }
            for pp in 0..deg { for qq in pp+1..deg { if km[pp][qq].abs()<1e-30 {continue;}
                let th=(km[qq][qq]-km[pp][pp])/(2.0*km[pp][qq]);
                let t=if th>=0.0 {1.0/(th+(1.0+th*th).sqrt())} else {-1.0/(-th+(1.0+th*th).sqrt())};
                let c=1.0/(1.0+t*t).sqrt(); let s=t*c;
                for k2 in 0..deg { let a1=km[k2][pp]; let a2=km[k2][qq]; km[k2][pp]=c*a1-s*a2; km[k2][qq]=s*a1+c*a2; }
                for k2 in 0..deg { let a1=km[pp][k2]; let a2=km[qq][k2]; km[pp][k2]=c*a1-s*a2; km[qq][k2]=s*a1+c*a2; }
            }}
        }
        let mut kv2:Vec<f64>=(0..deg).map(|i|km[i][i]).collect();
        println!("K_G eigenvalues on top eigenspace: {:?}", kv2);
        kv2.sort_by(|a,b|a.partial_cmp(b).unwrap());
        if deg>=2 { println!("K_G ratio max/min = {:.10}", kv2[deg-1]/kv2[0]); }

    }
    let t1=ev[0]; let t2=if m>1 {ev[1]} else {0.0};
    println!("beta_s={} beta_t={} nO={} t1={:.12e} t2={:.12e} r={:.12} ma={:.10}",beta_s,beta_t,nO,t1,t2,t2/t1,-(t2/t1).ln());
    eprintln!("[DONE {:.1}s]",t0.elapsed().as_secs_f64());
}









