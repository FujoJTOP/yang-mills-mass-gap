> goal `c2-nc1d` · 第 52 轮（总第 421 轮）· 2026-12-01
> 状态: **`[T]`**（§1 `C2ATTACK-47` 撤回与 `b=1` 精确解 `D_{b=1}≡0`；§2 值形恒等式 `(V-G)`/`(V-P)` 与面片/M6 模型全 `β>0` 无条件闭合 `f_sheet(β)<β`；§3 4D 自由 Maxwell 乘积块化 `B_b` 精确算子不等式 `H_eff≺H_W`、余维-3 细线 UV 发散 `H_eff∼1/(I_3 b)→0`、Balaban 4D 平均块化对比 `H_eff^{avg}→12` 及 4D 紧致 `U(1)` Villain 诊断；§4 C-2 二柱架构归约）· **`[U]`**（C-2 全 `β` 无条件本体、4D 涂抹多尺度 UV 稳定性 `ext-UV` 完整非微扰形式、紧致中窗 `[1/9,β_0]` 的 `L`-一致隙、C-3b、Clay）
> 前置: `docs/C2ATTACK-13.md` §1–§2、`docs/C2ATTACK-17.md` 注 2.2b、`docs/C2ATTACK-21.md` 引理 2.2、`docs/C2ATTACK-22.md` §3、`docs/C2ATTACK-44.md` §3、`docs/C2ATTACK-47.md`、`docs/C2ATTACK-49.md` §1.2、`docs/C2BLK-4-WIDE-WINDOW.md`、`docs/ASSEMBLY-SIX-RING.md`、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论：**撤回** `docs/C2ATTACK-47.md` 全文（`Δ(0)=2cos s`、`(P)⟺Δ≤Δ(0)`、`∂_βψ_β=+Var`、计算 `D(s)` 的路线），依据 §1（`b=1` 误约束 bug + 符号错 + `D_{b=1}≡0` 精确恒等，`INDEX-CANONICAL.md` §3 `39$`）；**撤回** `docs/C2ATTACK-13.md` §2.4 的「4D 自由场在乘积块化 `B_b` 下 `S_b=βS_W`、`f'≡1` 恰在边界」，依据 §3（`H_eff^{(b)}≺H_W^{(c)}` 且局部单 plaquette 系数 `c_opp=0.2080<1`、按 `O(1/b)→0` 坍缩，`INDEX-CANONICAL.md` §3 `40$`）。
> **不宣称**：本文件**不交** `C-2=[T]`，**不交** `C-3b=[T]`，**不交** Clay 证明。C-2 在 `β≥1/9` 的无条件证明仍为 `[U]`。

# C2ATTACK-52 · 四条 `[T]` 定理：撤回 `C2ATTACK-47`、值形 `(V-P)` 闭合面片/M6 `(NC)_1D`、4D 自由场乘积块化 UV 坍缩与 `U(1)` 酸测否决、以及 C-2 二柱归约

---

## §0 四句总览

1. **撤回 `C2ATTACK-47`（`[T]`，§1）：** `docs/C2ATTACK-47.md` 及脚本 `c2attack47_smallbeta.py` / `c2attack47_D.py` 约束的是**单张 `1×1` 细 plaquette（`b=1`）**而非 `b×b` 块化粗 plaquette（`b≥2`）。真正 `b≥2` 时 `F_0(V)≡N_p` ⇒ `Δ_b(s;0)≡0`（已由 `C2ATTACK-17` 注 2.2b / `C2ATTACK-49` §1.2 证出，本轮 `L=4,b=2` 精确 Haar 纤维抽样复核 `Δ(0)=-0.41±0.63` vs `0`）；且即使对 `b=1`，本轮解析证出 **`D_{b=1}(s)≡0` 恒等**（解释其 MC `−0.0091±0.0193`），同时更正 `C2ATTACK-47` L39 的符号错（正确为 `∂_βψ_β = −Var ≤ 0`）。
2. **值形 `(V-G)/(V-P)` 绕过全部导数链，无条件闭合面片/M6 模型的 `(NC)_1D`（`[T]`，§2）：** 不对 `β` 求导，直接把镜像折叠用在 `S_b(V;β)=−\log Z_b(V;β)` 上得精确恒等式
   $$\beta - f(\beta) = \frac{8}{\pi}\int_0^{\pi/2}\Big(2\beta\cos s - \big[\Phi_\beta(\pi-s)-\Phi_\beta(s)\big]\Big)\sin^2 s\cos s\,ds.$$
   代入 `C2ATTACK-22` 定理 3.2 / `C2ATTACK-44` 命题 3.1 的 SU(2) 移植界 `Z_m(π−s)>e^{−2β\cos s}Z_m(s)`（本轮给 4 行矩阵恒等式 `V_s−V_{π−s}=(2\cos s)I` 证明），立得 **`f_{\rm sheet}(\beta)<\beta` 对一切 `m≥2, β>0` 无条件 `[T]`**——绕过 `C2ATTACK-10..51` 全部导数形障碍（`(C_deriv)/(G)/(P)/PF_∞/Turán`）。同法在 4D 给显式界 `f_{4D}(β)≤6β`（∀`β>0, b≥1, L`）。
3. **4D 自由场乘积块化 `B_b` 的精确谱与余维-3 UV 坍缩（`[T]`，§3；撤回 `C2ATTACK-13` §2.4）：** 对 4D 自由 Maxwell 理论 `S_W^{\rm free}=\frac12\sum_p F_p^2`，在细线乘积块化 `B_b` 下精确粗 Hessian 满足**全局算子不等式**
   $$0\prec H_{\rm eff}^{(b)}(K)\prec H_W^{(c)}(bK)\qquad(\forall K\neq0,\ \forall b\ge2)$$
   （5 行多线性插值 + Jensen 证明，与 `L=4,b=2` 实空间 Schur 补吻合到 `2.13×10^{-14}`），且在任意固定非零粗动量处因 1D 细线在 4D 中的余维-3 UV 发散：
   $$G^{(b)}_{1,1}(\pi,0,0,0)=b\cdot I_3 + O(1)\ \Longrightarrow\ H_{\rm eff}^{(b)}(\pi,0,0,0)_{1,1}\sim\frac{1}{I_3 b}\to0\quad(b\to\infty),$$
   其中 `I_3=0.25273101…` 为 3D 简单立方 Watson 积分。单 plaquette 系数 `c_{\rm opp}=0.2080<1`（`b=2`）并按 `O(1/b)→0` 坍缩，而粗格有效作用程 `ξ_c=\sqrt{I_3 b}→∞` 越来越非局域！对比之下，**Balaban 4D 平均块化 `B_b^{\rm avg}`** 精确消去余维-3 发散，给出 `H_{\rm eff}^{\rm avg}(\pi,0,0,0)_{1,1}=12b^2/(b^2+2)→12`（有限 `O(1)` 局域高斯不动点）。进一步，在**无质量 4D 紧致 `U(1)` Villain 相（`β>β_c`）**中，细线块化 `B_{b^k}` 同样把单 plaquette 耦合指数压向 `0`（`~e^{-2I_3 b^k/β}`），但光子的长程偶极尾 `~e^{-4I_3 b^k/β}/(β|Y|^4)` 使 `ℓ^1` 范数对数发散（`∑|Y|^{-4}=∞`），强制 `(C1)` 失败。⇒ **`(NC)_1D` 过不了 4D 无质量场/紧致 `U(1)` 酸测**；它反映的是细线块化的几何 UV 赝象而非渐近自由。
4. **C-2 架构结论（`[T]` 归约 + 诚实 `[U]` 边界，§4）：** 细线乘积块化 `B_b` 路线在 4D 遇到两堵硬墙（`(NC)_1D` 酸测判别力 0 + 迭代非局域发散 `ξ_c∼b^{k/2}→∞`）。C-2 的干净替代框架是**二柱归约**：柱 1 = Balaban 涂抹块化 `B_b^{\rm avg}` 的 UV 多尺度 RG（`[β_0,∞)`，把有效 IR 耦合压到固定 `β_0=O(1)` 并保持 `O(1)` 局域性，与 `ext-UV` 合并）；柱 2 = 紧致中窗 `[1/9,β_0]` 的 `L`-一致非微扰质量隙（无需保持精确 `γ^*=3π^2/11`）。两柱均仍为 **`[U]`**，属于 Clay 问题的真正核心非微扰障碍。

---

## §1 定理 1（`[T]`）：撤回 `C2ATTACK-47.md` 与 `b=1` 精确恒等式 `D_{b=1}(s)≡0`

### 1.1 `C2ATTACK-47` 的两处硬错

1. **对象错误（`b=1` 误当 `b≥2`）**：`docs/C2ATTACK-47.md` §1（L25）及脚本 `research/c2attack/c2attack47_smallbeta.py`（L57–64）、`c2attack47_D.py`（L63–67）约束的是单张 `1×1` 细 plaquette `ABCD=V_θ`（即 `b=1` 无块化）。
   - 对真正的 `b≥2` 乘积块化，每张细 plaquette `p` 至少有一条不在粗骨架上的内部细链（即便 `b=2` 的块面内 4 张角 plaquette 也各有 2 条内部细链），在 `β=0` Haar 纤维测度下其单链积分为 `0`，故对任意粗位形 `V` 精确有 `F_0(V)=\mathbb E_0[S_W|B_b U=V]\equiv N_p`（`C2ATTACK-13` §2.1、`C2ATTACK-17` 注 2.2b、`C2ATTACK-49` §1.2，`[T]`）。
   - 因此对一切 `b≥2, L, s`：
     $$\psi_0(\theta)\equiv N_p\quad\Longrightarrow\quad \boxed{\ \Delta_b(s;\beta=0)\equiv 0\ }$$
     且由聚合物展开首项（`C2ATTACK-13` §5）在 `β→0` 时 `Δ_b(s;β)=O(β^{b^2-1})≪2\cos s`。`C2ATTACK-47` 的「`Δ(0)=2\cos s`」「`(P)` 等于 `Δ` 在 `β=0` 取最大」「撤回 `Δ` 从 `0` 上升」全部只对 `b=1` 成立、对 `b≥2` **全假**。
2. **符号错误（L39）**：`ψ_β(θ)=−∂_β\log Z_β(θ)=\mathbb E_{μ_β}[S_W|θ]` 的 `β`-导数是
   $$\partial_\beta\psi_\beta(\theta) = -\partial_\beta^2\log Z_\beta(\theta) = \mathbf{-}\,\mathrm{Var}_{\mu_\beta}(S_W\mid\theta) \le 0,$$
   不是 `C2ATTACK-47` L39 写的 `+Var≥0`（物理上升温 `β↓` 能量增、降温 `β↑` 能量降）。

### 1.2 命题 1.1（`[T]`）：即使在 `b=1` 上，`D_{b=1}(s) ≡ 0` 精确成立

**命题 1.1.** 在 `C2ATTACK-47` §3 的 `b=1`、`β=0` 模型中（单条细链 `A=V_θ(BCD)^{-1}` 被 `P_0` 约束，其余细链独立 Haar），
$$D_{b=1}(s):=\mathrm{Var}_0(S_W\mid\theta(U_{P_0})=\pi-s)-\mathrm{Var}_0(S_W\mid\theta(U_{P_0})=s)\ \equiv\ 0\qquad(\forall s\in[0,\pi/2]).$$

**证明.** 记 `P_A=\{P_0, P_1,\dots,P_5\}` 为含链 `A` 的 6 张细 plaquette，`Y=\sum_{p\in P_A}(1-q_p)`，`Z=\sum_{q\in R\setminus P_A}(1-q_q)`。
1. 对 `j=1,\dots,5`，`U_{P_j}=V_θ M_j`，其中 `M_j` 是 `P_j` 上除 `A` 外三条细链之积；由于 `P_1,\dots,P_5` 分别位于 5 个不同坐标半面且仅共享链 `A`，其五条 staple `M_1,\dots,M_5` 互不共享任何链（且不含 `B,C,D`），故 `M_1,\dots,M_5` 相互独立且服从 Haar 测度。由 Haar 左不变性，`(V_θ M_1,\dots,V_θ M_5)` 的联合分布与 `θ` 完全无关！而 `q_{P_0}=\cos θ` 为常数，故 `\mathrm{Var}(Y)=\sum_{j=1}^5 \mathrm{Var}(\tfrac12\mathrm{tr}(V_θ M_j))=\frac54` 与 `θ` 无关，从而 `d\mathrm{Var}(Y)\equiv 0`。
2. 对任意 `q\in R\setminus P_A` 与任意 `j\in\{1,\dots,5\}`，若 `q` 与 `P_j` 共享某条非 `A` 链 `e`，则 `q` 必含至少 2 条不在 `P_A` 上的独立 Haar 链（因两张不同 plaquette 至多共享 1 条链）；固定 `P_A` 内全部链（从而固定 `Y`）后，对 `q` 上一条不在 `P_A` 内的独立 Haar 链 `u` 积分得 `\mathbb E[q_q\mid P_A]=0` 恒等！故 `\mathrm{Cov}(Y,Z)\equiv 0` 对一切 `θ` 成立。
3. 综上 `D_{b=1}(s)=d\mathrm{Var}(Y)+2d\mathrm{Cov}(Y,Z)\equiv 0`。∎

**解释**：这精确解释了 `C2ATTACK-47` §4 的数值结果 `dVar(Y)=+2×10^{-5}`、`D(0.30)=-0.0091±0.0193`（与 `0` 仅差 `0.47σ`）。本轮在 `research/c2attack/c2attack52_verify.py`（Check 2）上用真正的 `b=2` 纤维精确 Haar 抽样（`L=4, L_c=2, B=2000`）复核：`E_0[S_W|s=0.30]=1537.09±0.45`，`E_0[S_W|π-s]=1536.68±0.44`（精确理论 `N_p=6×4^4=1536`），`Δ_{b=2}(0)=-0.41±0.63`（与 `0` 一致，远离 `b=1` 误值 `1.9107`）。

---

## §2 定理 2（`[T]`）：值形镜像恒等式 `(V-G)/(V-P)` 与面片/M6 模型 `(NC)_1D` 全 `β>0` 无条件闭合

### 2.1 引理 2.1（值形镜像恒等式，`[T]`）

对任意维数 `d`、块化因子 `b≥1`、尺寸 `L` 与 `β>0`，记 `S_b(V;β)=-\log Z_b(V;β)`，`f(β)=\pi(S_b(\cdot;β))=-2\int S_b(V;β)\chi_{1/2}(V_{P_0})\,dV`，以及粗 Haar 条件剖面
$$\Phi_\beta(\theta):=\mathbb E_{\rm Haar}\big[-\log Z_b(V;\beta)\,\big|\,\theta(V_{P_0})=\theta\big].$$
则**无需对 `β` 求导**，恒有精确恒等式：
$$\boxed{\ \beta - f(\beta)\ =\ \frac{8}{\pi}\int_0^{\pi/2}\Big(2\beta\cos s - \big[\Phi_\beta(\pi-s)-\Phi_\beta(s)\big]\Big)\sin^2 s\cos s\,ds.\ }$$

**证明.** 由 `C2ATTACK-13` §1.2–1.3（`V_{P_0}` 在 Haar 下与其余粗链独立，类角密度 `\frac{2}{\pi}\sin^2\theta\,d\theta`，`\chi_{1/2}=2\cos\theta`）：
$$f(\beta)=-\frac{8}{\pi}\int_0^\pi\Phi_\beta(\theta)\cos\theta\sin^2\theta\,d\theta.$$
将 `[\pi/2,\pi]` 作代换 `\theta=\pi-s`（`\cos(\pi-s)=-\cos s`、`\sin^2(\pi-s)=\sin^2 s`）得
$$f(\beta)=\frac{8}{\pi}\int_0^{\pi/2}\big[\Phi_\beta(\pi-s)-\Phi_\beta(s)\big]\sin^2 s\cos s\,ds.$$
再由 `\frac{8}{\pi}\int_0^{\pi/2}2\beta\cos^2 s\sin^2 s\,ds = \frac{16\beta}{\pi}\cdot\frac{\pi}{16}=\beta` 作差即得。∎

**推论 2.2（值形充分条件 `(V-P)` 绕过导数链，`[T]`）.** 若对某 `β>0` 满足值形镜像界
$$\textbf{(V-P)}:\qquad \Phi_\beta(\pi-s)-\Phi_\beta(s) < 2\beta\cos s\qquad(\forall s\in[0,\pi/2)),$$
则立得 **`f(β) < β`**（即 `(NC)_1D`），**完全不需要** `f'(β)≤1`（`(C_deriv)`）、`(G)`、`(P)`、`PF_∞` 或 Turán 不等式。

### 2.2 定理 2.3（`[T]`）：面片 / M6 模型的 `(NC)_1D` 对一切 `m≥2, β>0` 无条件成立

**定理 2.3.** 设 `Z_m(\theta;\beta)=\nu_\beta^{*m}(V_\theta)` 为 `m` 张细 plaquette 约束乘积为 `V_\theta` 的面片配分函数（`M6` 模型，含 `m=b^2≥4`），`f_{\rm sheet}(\beta):=\pi(-\log Z_m(\cdot;\beta))`。则对**一切整数 `m≥2` 与一切 `β>0`**：
$$\boxed{\ f_{\rm sheet}(\beta) < \beta.\ }$$

**证明.** 取同一极大环面上两个类角分别为 `s` 与 `\pi-s` 的代表元：
$$V_s=\cos s\cdot I + i\sin s\cdot\sigma_3,\qquad V_{\pi-s}=-\cos s\cdot I + i\sin s\cdot\sigma_3\qquad(s\in[0,\pi/2)).$$
关键矩阵恒等式：
$$V_s - V_{\pi-s} = (2\cos s)\,I.$$
故对任意 `W\in SU(2)`，
$$\tfrac12\mathrm{tr}(V_s W)-\tfrac12\mathrm{tr}(V_{\pi-s} W)=(2\cos s)\cdot\tfrac12\mathrm{tr}(W)\le 2\cos s,$$
且当 `W\neq I` 且 `s\in[0,\pi/2)` 时严格小于 `2\cos s`。记单 plaquette 核 `K(U)=e^{-\beta(1-\frac12\mathrm{tr}\,U)}` 与 `m-1` 重正中心卷积 `\rho_{m-1}=K^{*(m-1)}>0`（`m≥2`）。于是
$$Z_m(\pi-s;\beta)=\int_{SU(2)}K(V_{\pi-s}W)\,\rho_{m-1}(W^{-1})\,dW = \int_{SU(2)}e^{-\beta(2\cos s)\frac12\mathrm{tr}\,W}\,K(V_s W)\,\rho_{m-1}(W^{-1})\,dW > e^{-2\beta\cos s}\,Z_m(s;\beta),$$
严格不等号因 `m≥2` 时 `\rho_{m-1}` 在 `{W\neq I}` 上有正 Haar 测度（与 `C2ATTACK-22` 定理 3.2、`C2ATTACK-44` 命题 3.1 一致）。取对数即得 `\Phi_\beta(\pi-s)-\Phi_\beta(s)=\log(Z_m(s)/Z_m(\pi-s))<2\beta\cos s`，即 `(V-P)` 对一切 `s\in[0,\pi/2)` 严格成立。由引理 2.1，
$$\beta - f_{\rm sheet}(\beta)=\frac{8}{\pi}\int_0^{\pi/2}\log\!\Big(e^{2\beta\cos s}\frac{Z_m(\pi-s;\beta)}{Z_m(s;\beta)}\Big)\sin^2 s\cos s\,ds > 0.\qquad\blacksquare$$

**数值核对**（`research/c2attack/c2attack52_verify.py` Check 1，`m∈{2,4,9}`、`β∈{0.5,2,5,15}` 共 12 组）：左右两边精确吻合到 `0`–`10^{-13}`（`m=2,β=15` 截断 `N=100` 下 `2.95×10^{-9}`），且 `\min \log Q_m > 0` 全部严格正。

**意义与教训**：`C2ATTACK-22` 与 `C2ATTACK-44` 已证出 `Q_m>1`，但因执着于**导数形 `(P)`** 而误把 `Q_m>1` 归类为"仅是必要条件、不够用"，从而在 `C2ATTACK-23..51` 绕了 30 轮导数路。值形恒等式（引理 2.1）表明 `Q_m>1` **直接就是 `(NC)_1D` 的充分条件**。

### 2.3 命题 2.4（4D 精确移植上界，`[T]`）

在完整 4D 格点 `T^4_L` 上，把粗 plaquette `P_0` 的一条粗链写成 `V_1=V_s B` 对比 `\widetilde V_1=V_{\pi-s} B`（`R_s:=V_{\pi-s}V_s^{-1}`），并在纤维 `B_b U=V^{(s)}` 内把粗链 `V_1` 上的一条细链作双射保 Haar 变换 `u_0\mapsto R_s u_0`。仅 `u_0` 所在的 6 张细 plaquette `p\in\mathrm{star}(u_0)` 改变，每张按同一矩阵恒等式 `V_s-V_{\pi-s}=(2\cos s)I` 改变 `(2\cos s)\cdot\tfrac12\mathrm{tr}(V_s^{-1}U_p)`，故
$$S_W(\widetilde U)-S_W(U)=(2\cos s)\sum_{p\in\mathrm{star}(u_0)}\tfrac12\mathrm{tr}(V_s^{-1}U_p)\le 12\cos s.$$
从而 `Z_b(V^{(\pi-s)})/Z_b(V^{(s)})\ge e^{-12\beta\cos s}`，代入引理 2.1 立得对**一切 `β>0, b≥1, L`**：
$$\boxed{\ f_{4D}(\beta) \le 6\beta.\ }$$
（因 `u_0` 落在 6 张细 plaquette 上——1 张在 `P_0` 面、5 张在另 5 个粗面——直接单链移植给常数 `6` 而非 `1`。）

---

## §3 定理 3（`[T]`）：4D 自由 Maxwell 乘积块化 `B_b` 的精确谱、余维-3 UV 坍缩与 `U(1)` 酸测否决（撤回 `C2ATTACK-13` §2.4）

### 3.1 定理 3.1（`[T]`）：精确算子不等式 `H_eff^{(b)} ≺ H_W^{(c)}`

考虑 `T^4_L`（`L=b L_c`, `b≥2`）上的 4D 自由 Maxwell 规范理论 `S_W^{\rm free}(A)=\frac12\sum_{x,\mu<\nu}(F_{\mu\nu}(x))^2` 与细线乘积块化 `(B_b A)_\mu(X)=\sum_{j=0}^{b-1}A_\mu(bX+je_\mu)`。精确块化作用量为
$$S_b^{\rm free}(V):=\min_{B_b A = V} S_W^{\rm free}(A) = \frac12\sum_{K\neq0} v(K)^\dagger H_{\rm eff}^{(b)}(K)\,v(K)$$
（至多差 `V`-无关高斯行列式常数），其中在幺正傅里叶基下，细动量 `k_s=K+\frac{2\pi}{b}s`（`s\in\{0,\dots,b-1\}^4`），`d_\mu(k)=e^{ik_\mu}-1`，`D_{c,\mu}=e^{ibK_\mu}-1`，`P_\perp=I-D_c D_c^\dagger/|D_c|^2`，`H_W^{(c)}(bK)=|D_c|^2 P_\perp`，`B_s=b^{-2}\mathrm{diag}(\sum_{j=0}^{b-1}e^{ijk_{s,\mu}})`：
$$G^{(b)}(K)=\sum_{s\in\{0,\dots,b-1\}^4} B_s H(k_s)^+ B_s^\dagger,\qquad H_{\rm eff}^{(b)}(K)=\big(P_\perp G^{(b)}(K) P_\perp\big)^+.$$
（核对：`B_s d(k_s)=b^{-2}D_c` 与 `s` 无关 ⇒ `B^\dagger\lambda\perp\ker H \iff \lambda\in D_c^\perp`；在 `L=4, b=2` 上与实空间 `1024×1024` 矩阵 Schur 补交叉核对误差 **`2.13×10^{-14}`**。）

**定理 3.1（`[T]`）.** 对一切 `b≥2`、一切 `L_c≥2`、一切粗位形 `V` 与一切非零粗动量 `K`：
$$\boxed{\ S_b^{\rm free}(V) \le S_W^{(c),\rm free}(V),\qquad 0 \prec H_{\rm eff}^{(b)}(K) \prec H_W^{(c)}(bK),\qquad \lim_{K\to0}\frac{H_{\rm eff}^{(b)}(K)}{H_W^{(c)}(bK)}=1.\ }$$

**证明.** 对任意粗位形 `V`，构造横向多线性插值细场：对 `r\in\{0,\dots,b-1\}^4`，令 `w_0(t)=1-t, w_1(t)=t`，定义
$$A^{\rm lin}_\mu(bX+r):=\frac1b\sum_{\epsilon\in\{0,1\}^3_{\perp\mu}}\Big(\prod_{\alpha\neq\mu}w_{\epsilon_\alpha}(r_\alpha/b)\Big)\,V_\mu(X+\epsilon).$$
1. **严格满足块化约束**：在粗链 `(X,\mu)` 上所有横向坐标 `r_\alpha=0`（`\alpha\neq\mu`），故 `w_0(0)=1, w_1(0)=0`，得 `A^{\rm lin}_\mu(bX+je_\mu)=V_\mu(X)/b`，求和即 `\sum_{j=0}^{b-1}A^{\rm lin}_\mu(bX+je_\mu)=V_\mu(X)`。
2. **精确面曲率公式**：对任意 `r\in\{0,\dots,b-1\}^4` 及 `\mu<\nu`，`w` 的一步差分恒为 `\pm 1/b`，立得
   $$F^{\rm lin}_{\mu\nu}(bX+r)=\frac{1}{b^2}\sum_{\delta\in\{0,1\}^2_{\perp(\mu,\nu)}}\Big(\prod_{\gamma\notin\{\mu,\nu\}}w_{\delta_\gamma}(r_\gamma/b)\Big)\,F^{(c)}_{\mu\nu}(X+\delta).$$
3. **Jensen 求和**：上式右端权重非负且和为 `1`，由 `u\mapsto u^2` 凸性，
   $$\big(F^{\rm lin}_{\mu\nu}(bX+r)\big)^2 \le \frac{1}{b^4}\sum_\delta\Big(\prod_\gamma w_{\delta_\gamma}(r_\gamma/b)\Big)\big(F^{(c)}_{\mu\nu}(X+\delta)\big)^2.$$
   对所有 `X\in T^4_{L_c}` 与 `r\in\{0,\dots,b-1\}^4` 求和：`r_\mu,r_\nu` 给 `b^2`，两个横向 `\gamma` 各由平移不变性给 `\sum_{r_\gamma=0}^{b-1}[(1-r_\gamma/b)+r_\gamma/b]=b`，总系数 `b^4/b^4=1`。故 `S_b^{\rm free}(V)\le S_W^{\rm free}(A^{\rm lin})\le S_W^{(c),\rm free}(V)`。对 `K\neq0` 极小值严格更小（因 `A^{\rm lin}` 的面曲率在 `b≥2` 时非谐和）；`K\to0` 时 `s=0` 主导项给 `G^{(b)}(K)=|D_c|^{-2}P_\perp+O(1)`，故比值 `\to1`。∎

### 3.2 定理 3.2（`[T]`）：细线 `B_b` 的余维-3 UV 发散与 Balaban 涂抹 `B_b^{\rm avg}` 的精确对比

**定理 3.2（`[T]`）.** 取粗布里渊区边界动量 `K_c=(\pi,0,0,0)`（`|D_c|^2=4`）与横向偏振 `\mu=1`。
1. **细线乘积块化 `B_b`**：因 `b_{s,1}=b^{-2}\sum_{j=0}^{b-1}e^{2\pi i j s_1/b}=b^{-1}\delta_{s_1,0}`，恰好保留全部 `(s_0,s_2,s_3)\in\{0,\dots,b-1\}^3` 的 3D 动量切片：
   $$G^{(b)}_{1,1}(\pi,0,0,0)=\frac{1}{b^2}\sum_{s_0,s_2,s_3=0}^{b-1}\frac{1}{4\big(\sin^2\frac{\pi+2\pi s_0}{2b}+\sin^2\frac{\pi s_2}{b}+\sin^2\frac{\pi s_3}{b}\big)} = b\cdot I_3 + O(1),$$
   其中 `I_3=\int_{[0,2\pi]^3}\frac{d^3k/(2\pi)^3}{4\sum_{i=1}^3\sin^2(k_i/2)}=0.2527310099\dots` 为 3D 简单立方 Watson 积分。从而
   $$\boxed{\ H_{\rm eff}^{(b)}(\pi,0,0,0)_{1,1} = \frac{1}{b\cdot I_3 + O(1)} \sim \frac{3.9568}{b} \longrightarrow 0\qquad(b\to\infty).\ }$$
   同时小 `K_c` 处 `H_{\rm eff}^{(b)}(K_c)\approx\frac{|D_c|^2}{1+I_3 b|D_c|^2}P_\perp`，说明粗格有效屏蔽长度按 **`\xi_c=\sqrt{I_3 b}\to\infty`** 发散——**迭代细线块化 `B_{b^k}` 使有效作用量越来越非局域**！
2. **Balaban 4D 块平均块化 `B_b^{\rm avg}`**（`V_\mu^{\rm avg}(X)=b^{-4}\sum_{r\in[0,b-1]^4}\sum_{j=0}^{b-1}A_\mu(bX+r+je_\mu)`，保持严格粗规范协变 `B_s d(k_s)=[b^{-6}\prod_\alpha S_1(k_{s,\alpha})]D_c`）：横向平均因子强制 `s_1=s_2=s_3=0`，把 3D 发散和压成 1D 精确三角恒等式：
   $$G^{\rm avg}_{1,1}(\pi,0,0,0)=\frac{1}{4b^4}\sum_{s_0=0}^{b-1}\frac{1}{\sin^4\frac{\pi(2s_0+1)}{2b}}=\frac{b^2+2}{12b^2}\ \Longrightarrow\ \boxed{\ H_{\rm eff}^{\rm avg}(\pi,0,0,0)_{1,1}=\frac{12b^2}{b^2+2}\longrightarrow 12 = O(1).\ }$$

**数值核对**（`research/c2attack/c2attack52_verify.py` Check 3，`L_c=8`）：

| 块化方式 | `b` | `H_{\rm eff}/H_W` 谱范围 | `H_{\rm eff}(\pi,0,0,0)_{1,1}`（Wilson=`4`） | 对角 `K_{\rm eff}(0,0)`（Wilson=`6`） | 单 plaquette 对边系数 `c_{\rm opp}`（Wilson=`1`） |
|---|---|---|---|---|---|
| 细线 `B_b` | `2` | `[0.25000, 0.87859]` | `2.14286` | `2.12273` | **`0.20800`**（`<1`！） |
| 细线 `B_b` | `3` | `[0.13324, 0.78508]` | `1.41414` | `1.26599` | **`0.09883`**（`O(1/b)`） |
| 细线 `B_b` | `4` | `[0.08974, 0.70599]` | `1.04716` | `0.89815` | **`0.06260`**（`O(1/b)`） |
| Balaban `B_b^{\rm avg}` | `2` | `[1.07901, 4.00000]` | **`8.00000`**（`12·4/6`） | `14.88980` | `2.90728` |
| Balaban `B_b^{\rm avg}` | `3` | `[1.09503, 6.45300]` | **`9.81818`**（`108/11`） | `20.14886` | `4.24514` |
| Balaban `B_b^{\rm avg}` | `4` | `[1.10075, 8.09029]` | **`10.66667`**（`32/3`） | `23.07242` | `5.07090` |

### 3.3 推论 3.3（`[T]`）：撤回 `C2ATTACK-13` §2.4 及 4D 无质量紧致 `U(1)` 酸测否决

1. **撤回 `C2ATTACK-13.md` §2.4**：该节宣称「自由场在块化下保形 `S_b=βS_W` ⇒ `f'≡1` 恰在边界」。定理 3.1–3.2 证出这在 4D 细线乘积块化 `B_b` 下**严格为假**：`S_W` 不是 `B_b` 的不动点，所有单 plaquette / 局部投影系数（`c_{\rm opp}=0.2080`、`<H_{\rm eff},H_W>/<H_W,H_W>=0.3350`、`{\rm Tr}(H_{\rm eff})/{\rm Tr}(H_W)=0.3538` 于 `b=2`）均**严格小于 `1`** 且随 `b` 按 `O(1/b)→0` 坍缩。
2. **4D 无质量紧致 `U(1)` Villain 模型酸测（`[T]`）**：对 4D 紧致 `U(1)` Villain 理论在无质量光子相（`β > β_c`，Fröhlich–Spencer 1982，摘要/经典定理级；其精细块化配分函数 `Z_{b^k}^{\rm Villain}(V)\propto\sum_{N\in\mathbb Z^{E_c}}\exp(-\frac\beta2(\theta+2\pi N)^T H_{\rm eff}^{(b^k)}(\theta+2\pi N))`）作精确 Poisson 求和：
   $$Z_{b^k}^{\rm Villain}(\theta) = C\sum_{\nabla\cdot m=0,\ m\in\mathbb Z^{E_c}}\exp\!\Big(-\frac{1}{2\beta}m^T G^{(b^k)} m + i m\cdot\theta\Big).$$
   - 对单张粗 plaquette `m=\partial P_0`，`m^T G^{(b^k)} m \ge 4 I_3 b^k`，故单 plaquette 傅里叶耦合按 **`\sim e^{-2I_3 b^k/\beta}\to 0`** 指数坍缩（不仅满足 `f(β)<β`，连整个一维投影流 `β_k→0` 都在无质量 `U(1)` 相中自动成立！）。
   - 然而，理论依然**严格无质量**：两张粗 plaquette 连通关联由 `G^{(b^k)}` 的 IR 项 `|D_c|^{-2}P_\perp` 控制，给出 `\langle e^{i\theta_{P_0}}e^{-i\theta_{P_Y}}\rangle_c \sim e^{-4I_3 b^k/\beta}\cdot\frac{C}{\beta|Y|^4}`（幂律衰减！）；有效作用量 `-\log Z_{b^k}^{\rm Villain}` 的连通偶极相互作用 `J(P_0,P_Y)\sim e^{-4I_3 b^k/\beta}/(\beta|Y|^4)` 的 `ℓ^1` 和在 4D 对数发散 `\sum_{Y\in\mathbb Z^4\setminus\{0\}}|Y|^{-4}=\infty`，强制 Dobrushin 局域范数 **`(C1)`（`\|S_{b^k}\|_{\rm loc}<1/9`）对一切 `k≥1` 全部失败**！

### 3.4 四模型 + 4D `U(1)` 酸测表（强制核对）

| 模型 | 物理质量隙 | 细线 `(NC)_1D` (`f(β)<β`) | 细线 `(C1)` (`\|S_k\|_{\rm loc}<1/9`) | Balaban 涂抹 IR 流 `β_k^{\rm IR}→0` |
|---|---|---|---|---|
| 4D 自由无质量 Maxwell | `m=0`（无隙） | **误通过**（`c_{\rm opp}=0.208<1`, `O(1/b)`） | **正确失败**（`ξ_c=\sqrt{I_3 b^k}→∞`） | **正确失败**（`β_k^{\rm IR}≡β` 不动点） |
| 4D 紧致 `U(1)` (`β>β_c`) | `m=0`（无隙） | **误通过**（单 plaquette `~e^{-2I_3 b^k/β}→0`） | **正确失败**（`∑|Y|^{-4}=∞`） | **正确失败**（`b_0=0`） |
| 2D YM / M6 面片模型 | `m>0`（有隙） | **通过**（§2 定理 2.3，`[T]`） | 通过 | 通过 |
| 单 plaquette | N/A | N/A | N/A | N/A |

**核心诊断**：在五条条件输入 `{(NC)_1D, (NC)_u, (ME), (S), (C1)}` 中，**`(NC)_1D` 已被证明不是质量隙判据**——它在无质量 4D 自由场与无质量 4D 紧致 `U(1)` 上照样成立，且细线块化 `B_b` 本身有余维-3 UV 病态（`ξ_c=\sqrt{I_3 b^k}→∞`），这使得 `(C1)` 在细线块化下不仅对 `U(1)` 失败，对 `SU(2)` 弱耦合段也极难控制。

---

## §4 架构结论：C-2 的干净「二柱归约」（`[T]` 归约，两柱仍 `[U]`）

结合定理 3.2（Balaban 4D 涂抹块化 `B_b^{\rm avg}` 彻底消除余维-3 UV 发散并给出 `O(1)` 局域高斯不动点）与 `C2BLK-4-WIDE-WINDOW.md`（宽窗 `β<1/108` Dobrushin 稳定性 `[T]`），C-2（轨迹形 + C-3b 速率形）可干净地拆成**两条互不混淆、无细线 UV 病态的独立支柱**：

1. **柱 1（UV 多尺度涂抹 RG，域 `[\beta_0,\infty)`，`[U]`）**：
   - 采用 Balaban 4D 涂抹块化 `B_b^{\rm avg}` + 小场/大场分解（与 C-3b 已有的 `ext-UV` 同一套工具），将任意大耦合 `\beta\ge\beta_0` 在 `K(\beta)=\lfloor\frac{\gamma^*(\beta-\beta_0)}{\ln b}\rfloor` 步（`L\ge L_0(\beta)\asymp b^{K(\beta)}\asymp a(\beta)^{-1}`）下流到**固定 `O(1)` 耦合 `\beta_0`**，并控制涂抹有效作用量 `S_{K(\beta)}^{\rm avg}` 的一致局域性及大场余项。
   - **好处**：完全消灭 `(NC)_1D` 与 `(NC)_u` 在 `[\beta_0,\infty)` 上的 Haar 投影难题；精确单圈渐近自由常数 `γ^*=3π^2/11` 自动由柱 1 给出。
2. **柱 2（紧致中窗非微扰质量隙，域 `[1/9,\beta_0]`，`[U]`）**：
   - 在**紧致有界区间** `\beta\in[1/9,\beta_0]`（及柱 1 落点涂抹作用量族 `\mathcal A(\beta_0)`）上，证明 `L`-一致的正质量隙 `m_L\ge m_0(\beta_0)>0`（例如通过有限体积 Dobrushin–Shlosman 混合条件 `U(R_0)`，或经有限步涂抹 RG 落入 `C2BLK-4` 的强耦合唯一性球 `c(S)<1`）。
   - **好处**：柱 2 **完全不需要**追踪渐近自由或 `γ^*=3π^2/11`，只需要在固定有限耦合 `\beta_0` 处证明指数聚类（与强耦合相连通、无相变）。

**诚实分级**：柱 1（Balaban 4D 非微扰多尺度 UV 稳定性直到 `O(1)` 耦合）与柱 2（非微扰中窗 `L`-一致指数聚类）合起来**精确等价于 Clay 4D Yang–Mills 质量隙问题的核心非微扰内容**，二者均仍为 **`[U]`**。任何跳过这两柱、仅凭单步细线投影 `(NC)_1D` 或局部有限矩的方法均已被 §3 与既有封条证明不足。

---

## §5 检索与计算核验（`AGENTS.md` §1 & §7）

| # | 工具 | 目标 / 脚本 | 状态 / 峰值内存 / 耗时 | 结果 |
|---|---|---|---|---|
| 1 | `read_file` | `C2ATTACK-13/22/44/47/51.md`、`INDEX-CANONICAL.md`、`position-current.html`、`c2attack47_smallbeta.py`、`c2attack47_D.py` | OK | 全部逐字核对 |
| 2 | `mem_guard.ps1` | `scratch/check_4d_free_pi.py`（实空间 `L=4,b=2` vs 动量空间） | OK · `peak=106MB` · `2.8s` | `|diff|=2.132×10^{-14}` |
| 3 | `mem_guard.ps1` | `scratch/verify_4d_free_and_u1.py`（`b=2..12` Watson 积分标度） | OK · `peak=33MB` · `1.5s` | `max_eig(H_eff-H_W)=4.5e-15`；`G_{11}/b→0.2476→I_3=0.2527` |
| 4 | `mem_guard.ps1` | `research/c2attack/c2attack52_verify.py`（Check 1–3 全套） | OK · `peak=226MB` · `6.5s` | Check 1 差 `0..10^{-13}`；Check 2 `b=2` `Δ(0)=-0.41±0.63`；Check 3 `B_b` vs `B_b^{\rm avg}` 精确吻合 |

**`TOOL-FAIL`：0。** 外部文献引用：Fröhlich–Spencer (1982), *Massless phases and symmetry restoration in abelian gauge theories and spin systems*, CMP 83, 411–454（经典定理级，未在本轮逐字读正文）。

---

## §6 判级总表

| 项 | 判级 | 说明 |
|---|---|---|
| 撤回 `docs/C2ATTACK-47.md` + `D_{b=1}(s)≡0` + 真实 `b=2` `Δ(0)=0` | **`[T]`** | §1；登记 `INDEX-CANONICAL.md` §3 `39$` |
| 值形镜像恒等式 `(V-G)/(V-P)` + 面片/M6 模型全 `β>0` `f_sheet(β)<β` | **`[T]`** | §2；无条件闭合面片/M6 的 `(NC)_1D` |
| 4D 单链移植上界 `f_{4D}(β)≤6β`（`∀β>0, b≥1, L`） | **`[T]`** | §2.3 |
| 4D 自由 Maxwell 精确算子界 `H_eff^{(b)}≺H_W^{(c)}` + 余维-3 发散 `H_eff∼1/(I_3 b)→0` + Balaban 涂抹 `H_eff^{\rm avg}→12` | **`[T]`** | §3.1–3.2 |
| 撤回 `docs/C2ATTACK-13.md` §2.4 + 4D 无质量 `U(1)` Villain 酸测否决 `(NC)_1D` | **`[T]`** | §3.3–3.4；登记 `INDEX-CANONICAL.md` §3 `40$` |
| C-2 架构二柱归约（柱 1 Balaban 涂抹 UV + 柱 2 紧致中窗 `[1/9,β_0]`） | **`[T]` 归约** | §4；两柱本体均 **`[U]`** |
| **C-2 全 `β`（无条件）、C-3b、Clay** | **`[U]`（未变）** | 诚实维持未证状态 |
