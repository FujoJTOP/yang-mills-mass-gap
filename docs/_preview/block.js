/* ============================================================
   机器（链上 3 台）与工具（链上 18 件）
   ============================================================ */
function roundRect(ctx,x,y,w,h,r){
  ctx.beginPath(); ctx.moveTo(x+r,y); ctx.arcTo(x+w,y,x+w,y+h,r); ctx.arcTo(x+w,y+h,x,y+h,r);
  ctx.arcTo(x,y+h,x,y,r); ctx.arcTo(x,y,x+w,y,r); ctx.closePath();
}
function arrowFlow(ctx,x0,x1,y,p,color){
  ctx.strokeStyle=color+'55'; ctx.lineWidth=1;
  ctx.beginPath(); ctx.moveTo(x0,y); ctx.lineTo(x1,y); ctx.stroke();
  glowDot(ctx, lerp(x0,x1,p), y, 2.6, color);
  ctx.fillStyle=color+'99';
  ctx.beginPath(); ctx.moveTo(x1,y); ctx.lineTo(x1-6,y-3); ctx.lineTo(x1-6,y+3); ctx.fill();
}
function pipeline(ctx,w,h,t,L,M,R,color){
  const by=h/2, bh=36, bw=Math.min(88,(w-44)/3);
  const x1=12, x2=w/2-bw/2, x3=w-bw-12;
  const box=(x,label,fill)=>{
    ctx.fillStyle=fill; ctx.strokeStyle=color+'66'; ctx.lineWidth=1;
    roundRect(ctx,x,by-bh/2,bw,bh,8); ctx.fill(); ctx.stroke();
    txt(ctx,label, x+bw/2, by+4, '#dbe6f3', 10, 'center');
  };
  box(x1,L,'rgba(88,166,255,.10)');
  box(x2,M,'rgba(126,231,135,.10)');
  box(x3,R,'rgba(255,166,87,.10)');
  arrowFlow(ctx, x1+bw+4, x2-6, by, (t*0.55)%1, color);
  arrowFlow(ctx, x2+bw+4, x3-6, by, (t*0.55+0.5)%1, color);
}

const MACHINES = [
  {code:'M1', title:'HS 机器', g:'t', f:'Ĉ = ⟨D, ℋ⁻¹D⟩ = ∫ dν/λ',
   note:'把二次型写成谱积分；方向定理的全部装置。',
   draw(ctx,w,h,t){ pipeline(ctx,w,h,t,'D_k','ℋ⁻¹','∫dν/λ','#58a6ff'); }},
  {code:'M2', title:'求和规则机器', g:'t', f:'d⟨𝒮⟩/dβ = Var(𝒮) ≥ 0  ⇒  ∫χ dβ = 1/6',
   note:'β-导数恒等式 + 端值：把易感率变成一个守恒量。',
   draw(ctx,w,h,t){ pipeline(ctx,w,h,t,'⟨𝒮⟩','d/dβ','∫χ dβ','#7ee787'); }},
  {code:'M3', title:'转移矩阵机器', g:'t', f:'T = M_{V^{1/2}} K M_{V^{1/2}}',
   note:'单链 (R)、瞬态性、m·a 读数都出自这台机器。',
   draw(ctx,w,h,t){ pipeline(ctx,w,h,t,'V','M K M','t₂/t₁','#ffa657'); }},
];

function micro(kind,color){
  return function(ctx,w,h,t){
    const b={l:14,t:14,w:w-26,h:h-30};
    const X=u=>b.l+u*b.w, Y=v=>b.t+b.h-v*b.h;
    ctx.strokeStyle='#1b2431'; ctx.lineWidth=1;
    ctx.beginPath(); ctx.moveTo(b.l,b.t+b.h); ctx.lineTo(b.l+b.w,b.t+b.h); ctx.stroke();
    if(kind==='bars'){
      for(let i=0;i<9;i++){
        const v=0.25+0.55*Math.abs(Math.sin(t*0.9+i*0.7));
        ctx.fillStyle=color+(i%2?'bb':'88');
        ctx.fillRect(b.l+i*(b.w/9)+1, Y(v), b.w/9-4, b.h*v);
      }
    } else if(kind==='peak'){
      const pts=[];
      for(let i=0;i<=60;i++){ const u=i/60; const v=(1/(1+9*u*u))*0.9+0.03*Math.sin(t*3+u*12)*u; pts.push([X(u),Y(v)]); }
      line(ctx,pts,color,1.6); dot(ctx,X(0.01),Y(0.9),3,'#ffa657');
    } else if(kind==='equal'){
      const v=0.55+0.05*Math.sin(t);
      ctx.fillStyle=color+'99'; ctx.fillRect(b.l+b.w*0.18,Y(v),b.w*0.22,b.h*v);
      ctx.fillStyle='#7ee78799'; ctx.fillRect(b.l+b.w*0.60,Y(v),b.w*0.22,b.h*v);
      dash(ctx,b.l+b.w*0.14,Y(v),b.l+b.w*0.88,Y(v),'rgba(255,255,255,.2)');
    } else if(kind==='area'){
      ctx.beginPath(); ctx.moveTo(X(0),Y(0));
      for(let i=0;i<=60;i++){ const u=i/60; ctx.lineTo(X(u),Y(0.12+0.5*Math.exp(-Math.pow((u-0.35)/0.3,2)))); }
      ctx.lineTo(X(1),Y(0)); ctx.closePath(); ctx.fillStyle=color+'33'; ctx.fill();
      ctx.strokeStyle=color; ctx.lineWidth=1.3; ctx.stroke();
      const u=(t*0.3)%1; dash(ctx,X(u),b.t,X(u),b.t+b.h,'rgba(255,255,255,.35)');
    } else if(kind==='under'){
      const yl=0.72;
      dash(ctx,b.l,Y(yl),b.l+b.w,Y(yl),'rgba(255,166,87,.7)');
      const pts=[];
      for(let i=0;i<=60;i++){ const u=i/60; pts.push([X(u),Y(0.30+0.12*Math.sin(u*7+t))]); }
      line(ctx,pts,color,1.5);
    } else if(kind==='levels'){
      const a=0.35+0.05*Math.sin(t), c=0.72+0.05*Math.sin(t);
      dash(ctx,b.l,Y(a),b.l+b.w,Y(a),'rgba(255,166,87,.7)');
      dash(ctx,b.l,Y(c),b.l+b.w,Y(c),'rgba(88,166,255,.7)');
      const x=b.l+b.w*0.62; ctx.strokeStyle='#8b97a8'; ctx.lineWidth=1;
      ctx.beginPath(); ctx.moveTo(x,Y(a)); ctx.lineTo(x,Y(c)); ctx.stroke();
      ctx.fillStyle='#8b97a8'; ctx.beginPath(); ctx.moveTo(x,Y(c)); ctx.lineTo(x-3,Y(c)+6); ctx.lineTo(x+3,Y(c)+6); ctx.fill();
    } else if(kind==='bump'){
      const pts=[];
      for(let i=0;i<=70;i++){ const u=i/70; const v=0.30+0.22*Math.exp(-Math.pow((u-0.5)/0.22,2)); pts.push([X(u),Y(v)]); }
      dash(ctx,b.l,Y(0.30),b.l+b.w,Y(0.30),'rgba(126,231,135,.4)');
      line(ctx,pts,color,1.5);
      const u=(t*0.25)%1; dot(ctx,X(u),Y(0.30+0.22*Math.exp(-Math.pow((u-0.5)/0.22,2))),3,'#ffa657');
    } else if(kind==='decay'){
      const pts=[];
      for(let i=1;i<=60;i++){ const u=i/60; pts.push([X(u),Y(Math.min(0.9,0.10/u))]); }
      line(ctx,pts,color,1.6);
    } else if(kind==='series'){
      const S=[[0.75,0.55,0.25],[0.55,0.38,0.16],[0.35,0.20,0.08]];
      S.forEach((s,i)=>{
        const c=['#58a6ff','#7ee787','#ffa657'][i];
        line(ctx,[[X(0.1),Y(s[0])],[X(0.5),Y(s[1])],[X(0.9),Y(s[2])]],c,1.4);
      });
    } else if(kind==='arrows'){
      const p=0.5+0.5*Math.sin(t*1.6);
      ctx.strokeStyle='rgba(126,231,135,'+(0.4+0.5*p).toFixed(2)+')'; ctx.lineWidth=1.4;
      ctx.beginPath(); ctx.moveTo(b.l+10,b.t+b.h*0.32); ctx.lineTo(b.l+b.w-10,b.t+b.h*0.32); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(b.l+b.w-10,b.t+b.h*0.68); ctx.lineTo(b.l+10,b.t+b.h*0.68); ctx.stroke();
      ctx.fillStyle='rgba(126,231,135,'+(0.4+0.5*p).toFixed(2)+')';
      ctx.beginPath(); ctx.moveTo(b.l+b.w-6,b.t+b.h*0.32); ctx.lineTo(b.l+b.w-14,b.t+b.h*0.32-4); ctx.lineTo(b.l+b.w-14,b.t+b.h*0.32+4); ctx.fill();
      ctx.fillStyle='rgba(88,166,255,'+(0.4+0.5*(1-p)).toFixed(2)+')';
      ctx.beginPath(); ctx.moveTo(b.l+6,b.t+b.h*0.68); ctx.lineTo(b.l+14,b.t+b.h*0.68-4); ctx.lineTo(b.l+14,b.t+b.h*0.68+4); ctx.fill();
    } else if(kind==='ramp'){
      line(ctx,[[b.l,Y(0.02)],[b.l+b.w,Y(0.92)]],color,1.6);
      dot(ctx,b.l,Y(0.02),3.4,'#ff7b72');
    } else if(kind==='two'){
      line(ctx,[[X(0.02),Y(0.72)],[X(0.98),Y(0.72)]],'rgba(88,166,255,.8)',1.3);
      const pts=[];
      for(let i=0;i<=60;i++){ const u=i/60; pts.push([X(u),Y(0.50+0.04*Math.sin(u*5+t))]); }
      line(ctx,pts,color,1.4);
    }
  };
}

const TOOLS = [
  {code:'I1', title:'T_β ≥ 0', g:'t', f:'T_β = M K M ≥ 0', note:'特征标展开，I_{2j+1}(β) > 0。', draw:micro('bars','#7ee787')},
  {code:'I2', title:'B_κ* = B_{−κ}', g:'t', f:'B_κ* = B_{−κ}', note:'q(g⁻¹)=q(g) ⇒ 插入自伴 ⇒ (TP)。', draw:micro('arrows','#58a6ff')},
  {code:'I3', title:'W_μ ≥ 0', g:'t', f:'W_μ(n;κ) ≥ 0', note:'正定性 ⇒ w(n) ≥ 0，无抵消。', draw:micro('area','#7ee787')},
  {code:'I4', title:'(Q)：零动量最大', g:'t', f:'Ĉ_L(k) ≤ Ĉ_L(0)', note:'全四维动量；四维问题压成零动量。', draw:micro('peak','#79c0ff')},
  {code:'I5', title:'算子范数 = 易感率', g:'t', f:'‖Γ_L‖_{2→2} = Ĉ_L(0)', note:'两条柱永远同高。', draw:micro('equal','#58a6ff')},
  {code:'I6', title:'β-导数恒等式', g:'t', f:'d⟨𝒮⟩/dβ = Var(𝒮) ≥ 0', note:'求和规则的引擎。', draw:micro('bars','#7ee787')},
  {code:'I7', title:'求和规则', g:'t', f:'∫₀^∞ χ^clover dβ = 1/6', note:'无条件；面积由恒等式钉死。', draw:micro('area','#e3b341')},
  {code:'I8', title:'易感率上界', g:'t', f:'χ^clover ≤ 1/6', note:'非负函数的积分上界。', draw:micro('under','#7ee787')},
  {code:'I9', title:'源范数', g:'t', f:'‖D₀‖² ≤ 4', note:'χ ≤ 1/6 + dD₀ = 0 + ‖d‖² ≤ 24。', draw:micro('under','#58a6ff')},
  {code:'I10', title:'方向定理', g:'t', f:'λ_min ≤ ‖ν‖ / Ĉ', note:'只能给上界；见 T5。', draw:micro('levels','#ff7b72')},
  {code:'I11', title:'锐性例', g:'t', f:'dν = λ1_{(0,1]}dλ ⇒ Ĉ=1, λ_min=0', note:'Ĉ 最大时隙为零。', draw:micro('ramp','#d2a8ff')},
  {code:'I12', title:'Bessel 不等式', g:'t', f:'I₁I₃ < I₂²', note:'级数 + Gosper 证书 / Riccati。', draw:micro('decay','#7ee787')},
  {code:'I13', title:'单链定理 (R)', g:'t', f:'t₂/t₁ ≤ I₂/I₁', note:'两条曲线永不相交。', draw:micro('two','#ffa657')},
  {code:'I14', title:'瞬态性', g:'t', f:'r(0) = r(∞) = u', note:'可解扇区没有指数标度。', draw:micro('bump','#d2a8ff')},
  {code:'I15', title:'可解扇区的隙', g:'t', f:'1 − r ≥ 1 − u ≈ 3/(2β)', note:'幂次，V-无关。', draw:micro('decay','#ffa657')},
  {code:'I16', title:'m·a 读数', g:'t', f:'先 jm→∞，再 β_s→∞', note:'第 295 轮；见 T11。', draw:micro('series','#58a6ff')},
  {code:'I17', title:'桥（等级冲突）', g:'u', f:'r = 0.692 vs 0.507', note:'ROUND59 与第 365 轮不一致 ⇒ [U]。', draw:micro('levels','#ff7b72')},
  {code:'I18', title:'等价定理', g:'t', f:'Clay ⟺ (A3) ∧ (SCALE)', note:'链的终点；两个箭头同时亮。', draw:micro('arrows','#7ee787')},
];
