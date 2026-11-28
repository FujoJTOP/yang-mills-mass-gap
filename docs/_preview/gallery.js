
/* ============================================================
   工具
   ============================================================ */
const DPR = Math.min(window.devicePixelRatio || 1, 2);
const REDUCE = matchMedia('(prefers-reduced-motion: reduce)').matches;
const TAU = Math.PI*2;

function el(tag, cls){ const e=document.createElement(tag); if(cls) e.className=cls; return e; }
function clamp(x,a,b){ return Math.max(a,Math.min(b,x)); }
function lerp(a,b,t){ return a+(b-a)*t; }

function axes(ctx, b, opts={}){
  ctx.strokeStyle = opts.color || '#1b2431'; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(b.l,b.t); ctx.lineTo(b.l,b.t+b.h); ctx.lineTo(b.l+b.w,b.t+b.h); ctx.stroke();
}
function line(ctx, pts, color, width=1.4){
  ctx.strokeStyle=color; ctx.lineWidth=width; ctx.beginPath();
  pts.forEach((p,i)=> i? ctx.lineTo(p[0],p[1]) : ctx.moveTo(p[0],p[1]));
  ctx.stroke();
}
function dash(ctx, x1,y1,x2,y2, color){
  ctx.save(); ctx.setLineDash([4,4]); ctx.strokeStyle=color; ctx.lineWidth=1;
  ctx.beginPath(); ctx.moveTo(x1,y1); ctx.lineTo(x2,y2); ctx.stroke(); ctx.restore();
}
function dot(ctx, x,y,r,color){ ctx.fillStyle=color; ctx.beginPath(); ctx.arc(x,y,r,0,TAU); ctx.fill(); }
function txt(ctx, s, x, y, color='#8b97a8', size=10, align='left'){
  ctx.fillStyle=color; ctx.font=`${size}px ui-monospace,Consolas,monospace`; ctx.textAlign=align;
  ctx.fillText(s,x,y); ctx.textAlign='left';
}
function glowDot(ctx,x,y,r,color){
  ctx.save(); ctx.shadowColor=color; ctx.shadowBlur=12; dot(ctx,x,y,r,color); ctx.restore();
}

/* Bessel I_n（级数，x 小，足够画图） */
function besselI(n, x){
  let term = Math.pow(x/2, n);
  for (let k=1;k<=n;k++) term /= k;
  let s = term;
  for (let k=1;k<40;k++){
    term *= (x/2)*(x/2) / (k*(k+n));
    s += term;
    if (term < 1e-12) break;
  }
  return s;
}

/* ============================================================
   卡片定义
   ============================================================ */
const CARDS = [

/* ---------- S1 Clay 定义 ---------- */
{code:'S1', title:'Clay 的两个条件', g:'t', f:'Clay := (C1) ∧ (C2)',
 note:'两个灯都要亮；缺一个都不是 Clay。',
 draw(ctx,w,h,t){
   const cx=w/2-18, cy=h/2;
   const a = REDUCE?1:(0.5+0.5*Math.sin(t*1.6));
   const on1 = true, on2 = a>0.25, out = on1 && on2;
   [[cx-58,'C1',on1],[cx-18,'C2',on2]].forEach(([x,s,on])=>{
     ctx.strokeStyle='#2a3543'; ctx.lineWidth=1.4;
     ctx.beginPath(); ctx.arc(x,cy,14,0,TAU); ctx.stroke();
     if(on) glowDot(ctx,x,cy,6,'#7ee787');
     txt(ctx,s,x,cy+27,'#8b97a8',9,'center');
   });
   ctx.strokeStyle='rgba(126,231,135,.4)'; ctx.lineWidth=1.2;
   ctx.beginPath(); ctx.moveTo(cx-4,cy); ctx.lineTo(cx+18,cy); ctx.stroke();
   txt(ctx,'∧',cx+7,cy+4,'#e6edf5',12,'center');
   const ox = cx+48;
   ctx.strokeStyle='#2a3543'; ctx.lineWidth=1.4;
   ctx.beginPath(); ctx.arc(ox,cy,15,0,TAU); ctx.stroke();
   if(out) glowDot(ctx,ox,cy,7,'#7ee787');
   txt(ctx,'Clay',ox,cy+28,'#8b97a8',9,'center');
 }},

/* ---------- S2 测度 ---------- */
{code:'S2', title:'格点测度存在', g:'t', f:'μ = Z⁻¹ e^{−β𝒮} ∏ dU_e',
 note:'每个 plaquette 一个 Boltzmann 权重；Z 把它们加起来。',
 draw(ctx,w,h,t){
   const nx=7, ny=3, pad=16;
   const bw=(w-2*pad)/nx, bh=(h-2*pad-14)/ny;
   for(let j=0;j<ny;j++) for(let i=0;i<nx;i++){
     const ph = Math.sin(t*1.4 + i*0.7 + j*1.1);
     const a = 0.10 + 0.35*(0.5+0.5*ph);
     ctx.fillStyle=`rgba(88,166,255,${a.toFixed(3)})`;
     ctx.fillRect(pad+i*bw+2, pad+j*bh+2, bw-4, bh-4);
   }
   const z = 0.5+0.5*Math.sin(t*1.4);
   ctx.fillStyle='rgba(126,231,135,.25)';
   ctx.fillRect(pad, h-16, (w-2*pad)*z, 6);
   txt(ctx,'Z', w-pad-6, h-20, '#7ee787',10,'right');
 }},

/* ---------- S3 反射正性 ---------- */
{code:'S3', title:'反射正性', g:'e', f:'⟨θF, F⟩ ≥ 0',
 note:'时间反射平面两侧的场，内积非负——OS 重构的入口。',
 draw(ctx,w,h,t){
   const b={l:18,t:12,w:w-36,h:h-30};
   const mx=b.l+b.w/2;
   dash(ctx,mx,b.t,mx,b.t+b.h,'rgba(121,192,255,.5)');
   txt(ctx,'θ',mx+4,b.t+10,'#79c0ff',10);
   for(let k=0;k<5;k++){
     const y=b.t+10+k*((b.h-16)/4);
     const x1=mx-10-Math.abs(Math.sin(t*1.2+k))*26;
     const x2=mx+10+Math.abs(Math.sin(t*1.2+k))*26;
     dot(ctx,x1,y,3,'rgba(255,166,87,.85)');
     dot(ctx,x2,y,3,'rgba(255,166,87,.85)');
     ctx.strokeStyle='rgba(255,166,87,.25)'; ctx.lineWidth=1;
     ctx.beginPath(); ctx.moveTo(x1,y); ctx.lineTo(x2,y); ctx.stroke();
   }
   const g=0.5+0.5*Math.sin(t*1.2);
   ctx.fillStyle=`rgba(126,231,135,${0.15+0.35*g})`;
   ctx.fillRect(b.l, b.t+b.h-8, (b.w)*g, 6);
   txt(ctx,'⟨θF,F⟩', b.l, b.t+b.h-12, '#8b97a8',9);
 }},

/* ---------- S4 转移矩阵谱 ---------- */
{code:'S4', title:'(ℋ, T, H ≥ 0)', g:'t', f:'0 ≤ T = e^{−H} ≤ 1',
 note:'谱从 0 往上排；真空在 1，其余全在 (0,1)。',
 draw(ctx,w,h,t){
   const b={l:16,t:12,w:w-30,h:h-26};
   const n=9;
   for(let i=0;i<n;i++){
     const v = i===0?1:Math.pow(0.78,i) * (0.96+0.04*Math.sin(t*2+i));
     const x=b.l+i*(b.w/n)+3, bh=(b.h-6)*v;
     ctx.fillStyle= i===0? 'rgba(126,231,135,.9)':'rgba(88,166,255,.55)';
     ctx.fillRect(x, b.t+b.h-bh, b.w/n-6, bh);
   }
   dash(ctx,b.l,b.t+b.h,b.l+b.w,b.t+b.h,'#2a3543');
   txt(ctx,'1', b.l+4, b.t+9, '#7ee787',9);
   txt(ctx,'0', b.l+4, b.t+b.h-4, '#5d6878',9);
 }},

/* ---------- S5 m_lat ---------- */
{code:'S5', title:'格点质量 = 衰减率', g:'t', f:'m_lat := −ln λ₁(T)',
 note:'关联按 e^{−m τ} 衰减，斜率就是 m。',
 draw(ctx,w,h,t){
   const b={l:18,t:12,w:w-30,h:h-26};
   axes(ctx,b);
   const m = 0.55 + 0.25*Math.sin(t*0.7);
   const pts=[];
   for(let i=0;i<=80;i++){ const x=i/80; pts.push([b.l+x*b.w, b.t+b.h-(b.h-8)*Math.exp(-m*x*4)*0.92]); }
   line(ctx,pts,'rgba(255,166,87,.9)',1.6);
   const x=0.62;
   dot(ctx,b.l+x*b.w, b.t+b.h-(b.h-8)*Math.exp(-m*x*4)*0.92, 3.2, '#ffa657');
   txt(ctx,'e^{−mτ}', b.l+6, b.t+10, '#8b97a8',9);
 }},

/* ---------- S6 单位换算 ---------- */
{code:'S6', title:'物理质量 = 格点质量 / a', g:'t', f:'m_phys = m_lat / a(β)',
 note:'尺子在缩，比值不动。',
 draw(ctx,w,h,t){
   const cy=h/2;
   const a = 0.35+0.45*(0.5+0.5*Math.sin(t*0.8));
   const x0=18, len=(w-36)*a;
   ctx.fillStyle='rgba(88,166,255,.18)'; ctx.fillRect(x0,cy-8,len,16);
   ctx.strokeStyle='rgba(88,166,255,.8)'; ctx.strokeRect(x0,cy-8,len,16);
   for(let i=0;i<=8;i++){
     const x=x0+len*i/8; ctx.strokeStyle='rgba(88,166,255,.5)';
     ctx.beginPath(); ctx.moveTo(x,cy-8); ctx.lineTo(x,cy-3); ctx.stroke();
   }
   txt(ctx,'a(β) ↓', x0, cy+26, '#8b97a8',9);
   txt(ctx,'m_phys 不变', x0+w-58, cy+26, '#7ee787',9);
 }},

/* ---------- T1 T_β ≥ 0 ---------- */
{code:'T1', title:'转移矩阵正性', g:'t', f:'T_β = M K M ≥ 0',
 note:'特征标展开：每个 I_{2j+1}(β) > 0，故谱全非负。',
 draw(ctx,w,h,t){
   const b={l:16,t:12,w:w-28,h:h-26};
   const n=11;
   for(let i=0;i<n;i++){
     const v=Math.pow(0.82,i)*(0.94+0.06*Math.sin(t*2.2+i*0.8));
     const x=b.l+i*(b.w/n)+2, bh=(b.h-8)*v;
     ctx.fillStyle='rgba(126,231,135,.55)';
     ctx.fillRect(x,b.t+b.h-bh,b.w/n-5,bh);
   }
   dash(ctx,b.l,b.t+b.h,b.l+b.w,b.t+b.h,'rgba(255,255,255,.18)');
   txt(ctx,'λ ≥ 0', b.l+2, b.t+10, '#7ee787',9);
 }},

/* ---------- T2 (Q) ---------- */
{code:'T2', title:'(Q)：零动量取最大', g:'t', f:'Ĉ_L(k) ≤ Ĉ_L(0)  ∀k',
 note:'只需证明峰在 k=0；四维动量空间的问题被消掉。',
 draw(ctx,w,h,t){
   const b={l:18,t:12,w:w-30,h:h-26};
   axes(ctx,b);
   const amp = 0.75+0.15*Math.sin(t*1.1);
   const pts=[];
   for(let i=0;i<=90;i++){
     const k=i/90;
     const v=(1/(1+6*k*k))*amp + 0.06*Math.sin(t*3+k*10)*k;
     pts.push([b.l+k*b.w, b.t+b.h-(b.h-12)*v]);
   }
   line(ctx,pts,'rgba(121,192,255,.9)',1.5);
   const x0=b.l+b.w*(1/(1+6*0));
   dot(ctx,b.l+2, b.t+b.h-(b.h-12)*amp, 3, '#ffa657');
   txt(ctx,'k=0', b.l+6, b.t+10, '#ffa657',9);
   txt(ctx,'k→π', b.l+b.w-18, b.t+b.h+10, '#5d6878',9);
 }},

/* ---------- T3 ‖Γ‖=χ ---------- */
{code:'T3', title:'算子范数 = 易感率', g:'t', f:'‖Γ_L‖_{2→2} = Ĉ_L(0) = χ_L',
 note:'两条柱永远一样高：范数问题化成一个数。',
 draw(ctx,w,h,t){
   const b={l:24,t:14,w:w-40,h:h-30};
   const v = 0.55+0.12*Math.sin(t*0.9);
   const bw=b.w/3;
   ctx.fillStyle='rgba(88,166,255,.55)'; ctx.fillRect(b.l,b.t+b.h-b.h*v,bw,b.h*v);
   ctx.fillStyle='rgba(126,231,135,.55)'; ctx.fillRect(b.l+bw+bw*0.5,b.t+b.h-b.h*v,bw,b.h*v);
   dash(ctx,b.l,b.t+b.h-b.h*v,b.l+b.w,b.t+b.h-b.h*v,'rgba(255,255,255,.25)');
   txt(ctx,'‖Γ‖', b.l+bw/2, b.t+b.h+11, '#8b97a8',9,'center');
   txt(ctx,'χ', b.l+bw*2, b.t+b.h+11, '#8b97a8',9,'center');
 }},

/* ---------- T4 求和规则 ---------- */
{code:'T4', title:'求和规则（面积恒为 1/6）', g:'t', f:'∫₀^∞ χ^clover dβ = 1/6',
 note:'实测点：0, 1.5, 2.0, 2.5, 3.0。面积不是估出来的，是恒等式。',
 draw(ctx,w,h,t){
   const b={l:16,t:10,w:w-26,h:h-24};
   const pts=[[0,1/18],[1.5,0.0389],[2.0,0.0583],[2.5,0.0324],[3.0,0.0164]];
   const X=v=>b.l+(v/3.2)*b.w, Y=v=>b.t+b.h-(v/0.20)*b.h;
   const u = REDUCE?1:(t%6)/6;
   const xmax = 3.2*Math.min(1,u*1.4);
   ctx.beginPath(); ctx.moveTo(X(0),Y(0));
   for(let i=0;i<=80;i++){ const x=3.2*i/80; const y=Math.max(0.002, catmull(pts,x)); ctx.lineTo(X(x),Y(y)); }
   ctx.lineTo(X(3.2),Y(0)); ctx.closePath();
   ctx.fillStyle='rgba(227,179,65,.16)'; ctx.fill();
   ctx.save(); ctx.beginPath(); ctx.rect(b.l,b.t,X(xmax)-b.l,b.h+2); ctx.clip();
   ctx.beginPath(); ctx.moveTo(X(0),Y(0));
   for(let i=0;i<=80;i++){ const x=3.2*i/80; ctx.lineTo(X(x),Y(Math.max(0.002,catmull(pts,x)))); }
   ctx.lineTo(X(3.2),Y(0)); ctx.closePath();
   ctx.fillStyle='rgba(227,179,65,.35)'; ctx.fill(); ctx.restore();
   line(ctx, pts.map(p=>[X(p[0]),Y(p[1])]), 'rgba(255,166,87,.9)',1.3);
   pts.forEach(p=>dot(ctx,X(p[0]),Y(p[1]),2.2,'#ffa657'));
   dash(ctx,b.l,Y(1/6),b.l+b.w,Y(1/6),'rgba(126,231,135,.45)');
   txt(ctx,'1/6',b.l+b.w-22,Y(1/6)-4,'#7ee787',9);
 }},

/* ---------- T5 方向定理 ---------- */
{code:'T5', title:'方向定理', g:'t', f:'λ_min ≤ ‖ν‖ / Ĉ',
 note:'Ĉ 越大，λ_min 的上界越小；这条不等式只能给上界。',
 draw(ctx,w,h,t){
   const b={l:16,t:16,w:w-30,h:h-40};
   const s = REDUCE?0.4:(0.5+0.5*Math.sin(t*0.9));
   const lam = lerp(0.12,0.95,s), norm=1;
   const chat = 1/(1+lam*1.2) + 0.35;
   const bound = Math.min(1.25, norm/chat);
   const base = b.t+b.h;
   ctx.strokeStyle='#1b2431'; ctx.beginPath(); ctx.moveTo(b.l,base); ctx.lineTo(b.l+b.w,base); ctx.stroke();
   // λ_min 柱
   ctx.fillStyle='rgba(255,166,87,.85)';
   ctx.fillRect(b.l+16, base-(b.h)*lam, 16, b.h*lam);
   // 上界柱
   ctx.fillStyle='rgba(88,166,255,.55)';
   ctx.fillRect(b.l+70, base-(b.h)*Math.min(1,bound), 16, b.h*Math.min(1,bound));
   dash(ctx,b.l+70, base-(b.h)*Math.min(1,bound), b.l+b.w-6, base-(b.h)*Math.min(1,bound),'rgba(88,166,255,.35)');
   txt(ctx,'λ_min', b.l+24, base+13, '#ffa657',9,'center');
   txt(ctx,'‖ν‖/Ĉ', b.l+78, base+13, '#58a6ff',9,'center');
   txt(ctx,'≤', b.l+50, base-(b.h)*(lam+0.10), '#8b97a8',11,'center');
 }},

/* ---------- T6 锐性 ---------- */
{code:'T6', title:'锐性例', g:'t', f:'dν = λ·1_{(0,1]}dλ  ⇒  Ĉ = 1, λ_min = 0',
 note:'Ĉ 取到最大，隙恰好为零：χ 与隙完全脱钩。',
 draw(ctx,w,h,t){
   const b={l:16,t:12,w:w-28,h:h-26};
   axes(ctx,b);
   const pts=[];
   for(let i=0;i<=60;i++){ const x=i/60; pts.push([b.l+x*b.w, b.t+b.h-(b.h-10)*x*0.9]); }
   line(ctx,pts,'rgba(210,168,255,.9)',1.6);
   const x=b.l;
   glowDot(ctx,x,b.t+b.h,3.5,'#ff7b72');
   txt(ctx,'λ_min = 0', x+6, b.t+b.h-8, '#ff7b72',9);
   txt(ctx,'Ĉ = ∫λ⁻¹·λ dλ = 1', b.l+6, b.t+10, '#d2a8ff',9);
 }},

/* ---------- T7 Bessel ---------- */
{code:'T7', title:'Bessel 不等式', g:'t', f:'I₁I₃ < I₂²  ∀z>0',
 note:'两条独立路线（级数 + Gosper 证书 / Riccati）；画的是差值 Δ = I₂² − I₁I₃。',
 draw(ctx,w,h,t){
   const b={l:18,t:12,w:w-30,h:h-26};
   axes(ctx,b);
   const pts=[]; let mx=0;
   for(let i=0;i<=90;i++){
     const z=0.001+ (i/90)*9;
     const d=besselI(2,z)**2 - besselI(1,z)*besselI(3,z);
     const v=d/(besselI(2,z)**2 || 1);
     mx=Math.max(mx,v); pts.push([z,Math.max(0,v)]);
   }
   const X=z=>b.l+(z/9)*b.w, Y=v=>b.t+b.h-(v/(mx*1.15||1))*b.h;
   line(ctx, pts.map(p=>[X(p[0]),Y(p[1])]), 'rgba(126,231,135,.9)',1.5);
   const z=9*((t*0.18)%1), d=besselI(2,z)**2-besselI(1,z)*besselI(3,z);
   const v=Math.max(0,d/(besselI(2,z)**2||1));
   dot(ctx,X(z),Y(v),3,'#7ee787');
   txt(ctx,'Δ / I₂² > 0', b.l+4, b.t+10, '#7ee787',9);
 }},

/* ---------- T8 (R) ---------- */
{code:'T8', title:'单链定理 (R)', g:'t', f:'t₂(λ)/t₁(λ) ≤ I₂(β)/I₁(β)',
 note:'上方水平线是 Bessel 比，下方曲线是模型比值——永不相交。',
 draw(ctx,w,h,t){
   const b={l:18,t:14,w:w-30,h:h-28};
   axes(ctx,b);
   const hi=0.72, lo=0.72-0.22-0.06*Math.sin(t*0.9);
   const Y=v=>b.t+b.h-(v/1.0)*b.h;
   dash(ctx,b.l,Y(hi),b.l+b.w,Y(hi),'rgba(88,166,255,.6)');
   const pts=[];
   for(let i=0;i<=80;i++){ const x=i/80; const v=lo + 0.05*x + 0.02*Math.sin(x*6); pts.push([b.l+x*b.w, Y(v)]); }
   line(ctx,pts,'rgba(255,166,87,.9)',1.5);
   txt(ctx,'I₂/I₁', b.l+b.w-36, Y(hi)-5, '#58a6ff',9);
   txt(ctx,'t₂/t₁', b.l+b.w-36, Y(lo)+10, '#ffa657',9);
 }},

/* ---------- T9 瞬态性 ---------- */
{code:'T9', title:'瞬态性', g:'t', f:'r(0) = r(∞) = u',
 note:'V 的效应从 u 出发、回落到 u：可解扇区里没有指数标度。',
 draw(ctx,w,h,t){
   const b={l:18,t:14,w:w-30,h:h-28};
   axes(ctx,b);
   const u=0.45;
   const Y=v=>b.t+b.h-(v/0.8)*b.h;
   dash(ctx,b.l,Y(u),b.l+b.w,Y(u),'rgba(126,231,135,.4)');
   const pts=[];
   for(let i=0;i<=100;i++){
     const x=i/100;
     const v=u + 0.20*Math.exp(-Math.pow((x-0.45)/0.28,2));
     pts.push([b.l+x*b.w, Y(v)]);
   }
   line(ctx,pts,'rgba(210,168,255,.9)',1.5);
   const x=(t*0.22)%1;
   const v=u+0.20*Math.exp(-Math.pow((x-0.45)/0.28,2));
   glowDot(ctx,b.l+x*b.w,Y(v),3,'#d2a8ff');
   txt(ctx,'u', b.l+2, Y(u)-4, '#7ee787',9);
 }},

/* ---------- T10 L_s=1 的隙 ---------- */
{code:'T10', title:'可解扇区的隙', g:'t', f:'1 − r ≥ 1 − u ≈ 3/(2β)',
 note:'幂次律：β 越大隙越小，但永远不会给出 e^{−cβ}。',
 draw(ctx,w,h,t){
   const b={l:18,t:14,w:w-30,h:h-28};
   axes(ctx,b);
   const pts=[];
   for(let i=1;i<=100;i++){
     const x=i/100, v=Math.min(0.95, 0.09/x);
     pts.push([b.l+x*b.w, b.t+b.h-(b.h-10)*v]);
   }
   line(ctx,pts,'rgba(255,166,87,.9)',1.5);
   const x=0.3+0.6*((t*0.15)%1);
   dot(ctx,b.l+x*b.w, b.t+b.h-(b.h-10)*Math.min(0.95,0.09/x), 3,'#ffa657');
   txt(ctx,'3/(2β)', b.l+b.w-42, b.t+12, '#ffa657',9);
 }},

/* ---------- T11 m·a 读数 ---------- */
{code:'T11', title:'首个 4D 环面读数', g:'t', f:'m·a = 0.633, 0.618, 0.648, 0.793, 1.131',
 note:'β_s = 0.25, 0.5, 1, 2, 4；最小值 0.618 不趋于 0 ⇒ 连续极限平凡。',
 draw(ctx,w,h,t){
   const b={l:18,t:14,w:w-30,h:h-28};
   axes(ctx,b);
   const bs=[0.25,0.5,1,2,4], vs=[0.633,0.618,0.648,0.793,1.131];
   const X=i=>b.l+(i/(bs.length-1))*b.w, Y=v=>b.t+b.h-((v-0.5)/0.75)*b.h;
   const pts=bs.map((x,i)=>[X(i),Y(vs[i])]);
   line(ctx,pts,'rgba(121,192,255,.8)',1.3);
   pts.forEach((p,i)=> dot(ctx,p[0],p[1], i===1?4:2.6, i===1?'#ff7b72':'#79c0ff'));
   txt(ctx,'min = 0.618', pts[1][0]-6, pts[1][1]-8, '#ff7b72',9);
 }},

/* ---------- T12 桥反例 ---------- */
{code:'T12', title:'桥的反例（等级冲突）', g:'u', f:'r = 0.692 > 0.507 = I₂/I₁',
 note:'ROUND59 判收敛；第 365 轮判两链截断不收敛 ⇒ 现记 [U]，不是 [F]。',
 draw(ctx,w,h,t){
   const b={l:18,t:16,w:w-30,h:h-30};
   const Y=v=>b.t+b.h-((v-0.4)/0.4)*b.h;
   dash(ctx,b.l,Y(0.692),b.l+b.w,Y(0.692),'rgba(255,123,114,.7)');
   dash(ctx,b.l,Y(0.507),b.l+b.w,Y(0.507),'rgba(126,231,135,.7)');
   const pulse=0.5+0.5*Math.sin(t*2.4);
   txt(ctx,'r = 0.692', b.l+4, Y(0.692)-5, `rgba(255,123,114,${0.6+0.4*pulse})`,9);
   txt(ctx,'I₂/I₁ = 0.507', b.l+4, Y(0.507)+12, '#7ee787',9);
   ctx.strokeStyle=`rgba(255,255,255,${0.15+0.25*pulse})`; ctx.lineWidth=1;
   ctx.beginPath(); ctx.moveTo(b.l+b.w*0.55,Y(0.692)); ctx.lineTo(b.l+b.w*0.55,Y(0.507)); ctx.stroke();
 }},

/* ---------- A1 下界 ---------- */
{code:'A1', title:'下界：隙不消失', g:'u', f:'∃c₁ ∀β∀L : m_lat/a ≥ c₁',
 note:'一整族 β 上都压在地板之上——这正是未证的那一侧。',
 draw(ctx,w,h,t){
   const b={l:16,t:14,w:w-28,h:h-28};
   axes(ctx,b);
   const floorY=b.t+b.h*0.62;
   dash(ctx,b.l,floorY,b.l+b.w,floorY,'rgba(255,166,87,.55)');
   const pts=[];
   for(let i=0;i<=80;i++){
     const x=i/80;
     const v=0.18+0.10*Math.sin(x*9+t*1.3)+0.05*Math.sin(x*23-t*0.7);
     pts.push([b.l+x*b.w, floorY - (b.h*0.30)*v]);
   }
   line(ctx,pts,'rgba(255,166,87,.9)',1.3);
   txt(ctx,'c₁', b.l+2, floorY-4, '#ffa657',9);
   txt(ctx,'[U]', b.l+b.w-18, b.t+10, '#5d6878',9);
 }},

/* ---------- A2 上界 ---------- */
{code:'A2', title:'上界：不平凡', g:'u', f:'∃c₂ ∀β∀L : m_lat/a ≤ c₂',
 note:'冲过天花板 ⇒ 连续极限超局部、理论平凡——也是失败。',
 draw(ctx,w,h,t){
   const b={l:16,t:14,w:w-28,h:h-28};
   axes(ctx,b);
   const ceilY=b.t+b.h*0.30;
   dash(ctx,b.l,ceilY,b.l+b.w,ceilY,'rgba(88,166,255,.55)');
   const pts=[];
   for(let i=0;i<=80;i++){
     const x=i/80;
     const v=0.18+0.10*Math.sin(x*8-t*1.1)+0.05*Math.sin(x*19+t*0.6);
     pts.push([b.l+x*b.w, ceilY + (b.h*0.30)*v]);
   }
   line(ctx,pts,'rgba(88,166,255,.9)',1.3);
   txt(ctx,'c₂', b.l+2, ceilY-4, '#58a6ff',9);
   txt(ctx,'[U]', b.l+b.w-18, b.t+10, '#5d6878',9);
 }},

/* ---------- SCALE ---------- */
{code:'S9', title:'两头夹', g:'t', f:'c₁ ≤ m_lat(β,L)/a(β) ≤ c₂',
 note:'绿带是夹逼区间；标记越界即失败。',
 draw(ctx,w,h,t){
   const b={l:16,t:16,w:w-28,h:h-28};
   const x1=b.l+b.w*0.36, x2=b.l+b.w*0.64;
   ctx.fillStyle='rgba(126,231,135,.14)'; ctx.fillRect(x1,b.t,x2-x1,b.h);
   ctx.strokeStyle='rgba(126,231,135,.45)'; ctx.lineWidth=1;
   ctx.beginPath(); ctx.moveTo(x1,b.t); ctx.lineTo(x1,b.t+b.h); ctx.stroke();
   ctx.beginPath(); ctx.moveTo(x2,b.t); ctx.lineTo(x2,b.t+b.h); ctx.stroke();
   const u=0.5+0.5*Math.sin(t*0.8), drift=0.35*Math.sin(t*0.27);
   const x=clamp(x1+(x2-x1)*u+drift*b.w, b.l, b.l+b.w);
   const inside = x>=x1 && x<=x2;
   glowDot(ctx, x, b.t+b.h*0.55, 5, inside? '#7ee787':'#ff7b72');
   txt(ctx,'(A1)', x1-24, b.t+10, '#7ee787',9);
   txt(ctx,'(A2)', x2+4, b.t+10, '#7ee787',9);
 }},

/* ---------- Clay 判定 ---------- */
{code:'S13', title:'Clay 判定', g:'t', f:'(C1) ∧ (C2) = Clay',
 note:'两个灯同时亮，输出才亮；任一灭，整句不成立。',
 draw(ctx,w,h,t){
   const cy=h/2, cx=w/2;
   const a1=0.5+0.5*Math.sin(t*1.3), a2=0.5+0.5*Math.sin(t*1.3+2.1);
   const on1=a1>0.25, on2=a2>0.25, out=on1&&on2;
   [[cx-60,'C1',on1],[cx-20,'C2',on2]].forEach(([x,s,on])=>{
     ctx.strokeStyle='#2a3543'; ctx.beginPath(); ctx.arc(x,cy,11,0,TAU); ctx.stroke();
     if(on) glowDot(ctx,x,cy,5,'#7ee787');
     txt(ctx,s,x,cy+24,'#8b97a8',9,'center');
   });
   ctx.strokeStyle='rgba(126,231,135,.4)'; ctx.beginPath();
   ctx.moveTo(cx-8,cy); ctx.lineTo(cx+20,cy); ctx.stroke();
   ctx.strokeStyle='#2a3543'; ctx.beginPath(); ctx.arc(cx+42,cy,13,0,TAU); ctx.stroke();
   if(out) glowDot(ctx,cx+42,cy,6,'#7ee787');
   txt(ctx,'Clay',cx+42,cy+26,'#8b97a8',9,'center');
 }},

/* ---------- ⟺ ---------- */
{code:'S16', title:'等价两环', g:'t', f:'Clay ⟺ (A3) ∧ (SCALE)',
 note:'左推右、右推左，两个箭头同时亮才算等价。',
 draw(ctx,w,h,t){
   const cy=h/2, lx=w*0.22, rx=w*0.78;
   const p=0.5+0.5*Math.sin(t*1.5);
   ctx.strokeStyle='#2a3543'; ctx.lineWidth=1.4;
   ctx.beginPath(); ctx.moveTo(lx+16,cy-8); ctx.lineTo(rx-16,cy-8); ctx.stroke();
   ctx.beginPath(); ctx.moveTo(rx-16,cy+8); ctx.lineTo(lx+16,cy+8); ctx.stroke();
   // 箭头
   ctx.fillStyle=`rgba(126,231,135,${0.35+0.65*p})`;
   ctx.beginPath(); ctx.moveTo(rx-10,cy-8); ctx.lineTo(rx-22,cy-14); ctx.lineTo(rx-22,cy-2); ctx.fill();
   ctx.fillStyle=`rgba(88,166,255,${0.35+0.65*(1-p)})`;
   ctx.beginPath(); ctx.moveTo(lx+10,cy+8); ctx.lineTo(lx+22,cy+2); ctx.lineTo(lx+22,cy+14); ctx.fill();
   txt(ctx,'Clay', lx, cy+30, '#e6edf5',10,'center');
   txt(ctx,'(A3)∧(SCALE)', rx, cy+30, '#8b97a8',9,'center');
 }},

/* ---------- OS ---------- */
{code:'S3b', title:'OS 重构', g:'e', f:'{S_n} 满足 OS ⇒ (ℋ, T, Ω)',
 note:'格点关联 → 反射正性 → Hilbert 空间与转移矩阵。',
 draw(ctx,w,h,t){
   const b={l:10,t:12,w:w-20,h:h-26};
   // 格点
   const gx=b.l, gy=b.t, gw=b.w*0.42, gh=b.h;
   ctx.strokeStyle='rgba(88,166,255,.25)';
   for(let i=0;i<=4;i++){ const x=gx+gw*i/4; ctx.beginPath(); ctx.moveTo(x,gy); ctx.lineTo(x,gy+gh); ctx.stroke(); }
   for(let j=0;j<=3;j++){ const y=gy+gh*j/3; ctx.beginPath(); ctx.moveTo(gx,y); ctx.lineTo(gx+gw,y); ctx.stroke(); }
   // 塔
   const tx=b.l+b.w*0.62, tw=b.w*0.32;
   for(let i=0;i<5;i++){
     const y=gy+gh*(i/5), hh=gh/6;
     ctx.fillStyle=`rgba(126,231,135,${0.10+0.30*(0.5+0.5*Math.sin(t*1.2+i))})`;
     ctx.fillRect(tx, y, tw, hh);
   }
   // 箭头
   const ax=gx+gw+6, ay=gy+gh/2;
   const p=(t*0.5)%1;
   ctx.strokeStyle=`rgba(255,166,87,${0.3+0.6*(1-p)})`; ctx.lineWidth=1.4;
   ctx.beginPath(); ctx.moveTo(ax+ (tx-ax-8)*p, ay); ctx.lineTo(ax+ (tx-ax-8)*p+10, ay); ctx.stroke();
   txt(ctx,'OS', gx, gy+gh+12, '#8b97a8',9);
   txt(ctx,'ℋ', tx+tw/2, gy+gh+12, '#7ee787',9,'center');
 }},

/* ---------- 收敛 S_n → S∞ ---------- */
{code:'S12', title:'连续极限（未证）', g:'u', f:'S_n → S_∞ 且满足 OS 公理',
 note:'三条越来越近的曲线；收敛本身是 [U]，在这里用一条未证实的虚线表示。',
 draw(ctx,w,h,t){
   const b={l:16,t:12,w:w-28,h:h-26};
   axes(ctx,b);
   const pts=(shift,amp)=>{
     const q=[];
     for(let i=0;i<=80;i++){
       const x=i/80;
       q.push([b.l+x*b.w, b.t+b.h-(b.h-10)*(0.32+amp*Math.sin(x*6+shift)*Math.exp(-x*1.2))]);
     }
     return q;
   };
   line(ctx,pts(t*0.9,0.22),'rgba(88,166,255,.35)',1.1);
   line(ctx,pts(t*0.9+0.9,0.13),'rgba(88,166,255,.55)',1.2);
   line(ctx,pts(0,0.05),'rgba(126,231,135,.9)',1.6);
   txt(ctx,'S_∞', b.l+b.w-18, b.t+10, '#7ee787',9);
   txt(ctx,'S_n', b.l+b.w-40, b.t+10, '#58a6ff',9);
 }},

/* ---------- 谱表示 ---------- */
{code:'H1', title:'谱表示（HS）', g:'t', f:'Ĉ = ⟨D, ℋ⁻¹D⟩ = ∫ dν(λ)/λ',
 note:'把二次型写成谱积分——方向定理的全部装置。',
 draw(ctx,w,h,t){
   const b={l:16,t:12,w:w-28,h:h-26};
   axes(ctx,b);
   const k=0.55+0.15*Math.sin(t*1.0);
   const pts=[];
   for(let i=0;i<=90;i++){
     const x=0.02+i/90*3;
     const v=k*Math.exp(-x*1.1)+0.03;
     pts.push([b.l+(x/3)*b.w, b.t+b.h-(v/1.0)*b.h]);
   }
   line(ctx,pts,'rgba(121,192,255,.9)',1.5);
   const x=1.2+0.8*Math.sin(t*0.8);
   const v=k*Math.exp(-x*1.1)+0.03;
   dot(ctx,b.l+(x/3)*b.w, b.t+b.h-(v/1.0)*b.h,3,'#ffa657');
   txt(ctx,'1/λ 权重', b.l+4, b.t+10, '#8b97a8',9);
 }},

];

/* 简化版 Catmull-Rom（只对 y 沿 x 插值） */
function catmull(ps, x){
  const n=ps.length;
  let i=0; while(i<n-2 && x>ps[i+1][0]) i++;
  const p0=ps[Math.max(0,i-1)], p1=ps[i], p2=ps[i+1], p3=ps[Math.min(n-1,i+2)];
  const u=clamp((x-p1[0])/(p2[0]-p1[0]||1),0,1), u2=u*u, u3=u2*u;
  const f=(k)=>0.5*((2*p1[k])+(-p0[k]+p2[k])*u+(2*p0[k]-5*p1[k]+4*p2[k]-p3[k])*u2+(-p1[k]+3*p1[k]-3*p2[k]+p3[k])*u3);
  return f(1);
}

/* ============================================================
   构建
   ============================================================ */
const grid = document.getElementById('grid');
const items = [];

CARDS.forEach((spec, i)=>{
  const card = el('div','card');
  const top = el('div','top');
  top.innerHTML = `<span class="code">${spec.code}</span><h3>${spec.title}</h3><span class="g ${spec.g}">${spec.g==='t'?'[T]':spec.g==='e'?'[E]':'[U]'}</span>`;
  card.appendChild(top);

  const cv = el('canvas');
  card.appendChild(cv);

  const f = el('div','f'); f.textContent = spec.f; card.appendChild(f);
  const n = el('div','n'); n.textContent = spec.note; card.appendChild(n);

  grid.appendChild(card);

  const ctx = cv.getContext('2d');
  items.push({spec, cv, ctx, w:0, h:0, visible:false, t0: performance.now(), phase: i*0.37});
});

function resizeAll(){
  items.forEach(it=>{
    const r = it.cv.getBoundingClientRect();
    const w = Math.max(1, Math.round(r.width)), h = Math.max(1, Math.round(r.height));
    if (it.w!==w || it.h!==h){
      it.w=w; it.h=h;
      it.cv.width = w*DPR; it.cv.height = h*DPR;
      it.ctx.setTransform(DPR,0,0,DPR,0,0);
    }
  });
}

const io = new IntersectionObserver(es=>{
  es.forEach(e=>{
    const it = items.find(x=>x.cv===e.target);
    if (it) it.visible = e.isIntersecting;
  });
},{rootMargin:'120px'});
items.forEach(it=> io.observe(it.cv));

/* 帧循环：目标 40fps，只画可见卡片 */
let last = 0;
function frame(now){
  requestAnimationFrame(frame);
  if (document.hidden) return;
  if (now - last < 25) return;
  last = now;
  const T = now/1000;
  resizeAll();
  items.forEach(it=>{
    if (!it.visible) return;
    const t = REDUCE ? 1.2 : T + it.phase;
    it.ctx.clearRect(0,0,it.w,it.h);
    try { it.spec.draw(it.ctx, it.w, it.h, t); }
    catch(err){ /* 单张卡片失败不拖垮整页 */ }
  });
}
requestAnimationFrame(frame);
window.addEventListener('resize', ()=>{ last=0; });

