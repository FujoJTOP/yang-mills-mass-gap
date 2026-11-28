# 分叉3 · **最终状态固化**（主入口，第 1–55 轮）：GAP-1 的完整链 + 逐条 `[T]/[U]$` + 全部数字的单一复算

> goal `goal-d3cebe0c` · 第 1–55 轮（持续更新）· 2026-11-28
> 状态: 全文逐条标记 `[T]/[C]/[U]` · 前置: 无（本文是分叉 3 的**主入口**）
> 若本文推翻了某结论：见 §8 更正台账（20 条）
> 引用规则（AGENTS.md §8.2）：引用本文结论时请连文件全名；已撤回结论见 §8。

> 分叉3（goal `goal-d3cebe0c`）。本文把 R1–R13 的结果**收在一处**，并在**单一脚本里重算全部关键数字**（`research/fork3/_consolidated_verify.py`）。
> **结论一句话：GAP-1 = 定理 A（`[T]$` 无条件）+ 定理 B（`[T]$` 给定 (H-rot) 的非微扰部分）+ 两条 `[U]$`。**

---

## §0 复算结果（一次跑完，全部一致）

| # | 数字 | 值 | 出处 |
|---|---|---|---|
`1$` | `A(a,p)\big/\big(-\tfrac{a^2}{12}\sum p^4\big)$（`a=10^{-2}/10^{-3}$`） | `0.999999730526$` / `1.000000048776$` | R3/R6 |
`2$` | `A(2a)/A(a)$` | `3.999996759761$` / `3.999999796211$` | R9 |
`3$` | `H_4$`-不变 rank-2 张量零空间维数 / `\propto\delta$` | `1$` / `True$` | R4（定理 9） |
`4$` | `\max_p\lvert G_a-G_{\rm cont}\rvert/a^{2}$`的**极限**（R40/R45） | **`\frac14-\frac{1}{\pi^{2}}=0.148678816358$**（精确）；旧网格估计 `0.142067$`/`0.142660$`/`0.142845$`（`a=0.125/0.0625/0.03125$`，因网格而偏低） | R40/R45 |
`5$` | `\int_{\Lambda/2}^{\Lambda}\frac{d^4k}{(2\pi)^4}\frac{1}{k^4}$` | `\frac{\ln2}{8\pi^{2}}=0.008778811597$` | R11（定理 18） |
`6$` | `a^{2}c_{\rm art}$`（`\kappa=0.0088$`，`k=8/16/32/64$`） | `1.64\times10^{-5}$`/`2.56\times10^{-10}$`/`6.10\times10^{-20}$`/`3.39\times10^{-39}$` | R12（定理 19） |
`7$` | `\varphi^{4}$` setting-sun 的 `\Sigma p^{4}$` 系数 `c_4$`（`m=1$`） | `4.4183\times10^{-5}$` | R13 |
`8$` | tadpole `O(4)$`-不变 / U(1) 单圈 artifact `=0$` | 结构 + 零结果 | R14 |
`9$` | 按 R7 定义 `c_art^(0)=+1`；两种规范化差因子 `-12` | 数值确认 | R22 |

---

## §1 定理 A（**无条件 `[T]$`**）：`(H-conv)$` 的紧性部分

$$\boxed{\ \big\lvert S^{(a)}_m(f)\big\rvert\le2^{m}\prod_i\|f_i\|_{L^{1}}\ \Longrightarrow\ \exists a_{n_k}\downarrow0:\ S^{(a_{n_k})}_m\xrightarrow{\mathcal S'}S_m\ }$$

**证明：`\mu_a$` 概率测度 + `\lvert W_\gamma\rvert\le2$` ⇒ 一致界；Banach–Alaoglu ⇒ 子列弱-* 收敛。∎**

**同时 `[T]$`：OS2 弱-* 封闭（**无需连续性**）、OS3、平移不变、`H_4$` 不变。**

---

## §2 定理 B（`[T]$` **给定** `(H-rot)$ 的非微扰部分）：`(H-rot)\Rightarrow$ GAP-1

### 2.1 运动学（`[T]$`，与动力学完全无关）

$$\widehat p^{2}(p)=\frac{4}{a^{2}}\sum_\mu\sin^{2}\!\Big(\frac{ap_\mu}{2}\Big)=p^{2}-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}+O(a^{4}p^{6})$$

$$\widehat p^{2}\ge\frac{p^{2}}{\pi^{2}}\qquad(|ap_\mu|\le\pi)$$

**⇒ `O(4)$`-破坏部分 `=a^{2}\cdot\big(-\tfrac{1}{12}\sum p_\mu^{4}\big)+O(a^{4})$。**

### 2.2 定理 9（`[T]$）：没有 `\dim4$` 的 `O(4)$`-破坏通道

**`H_4$`-不变、`O(4)$`-破坏、维数 4 的规范不变算符**不存在**（rank-2 不变张量只有 `c\delta$`）。**
**⇒ 无 `\dim6\to\dim4$` 的 `a^{-2}$` 混合。**

### 2.3 结论

$$(H\text{-rot})\ \Longleftarrow\ a^{2}c_{\rm dyn}(a)\xrightarrow[a\to0]{}0\ \Longleftarrow\ c_{\rm dyn}(a)=O\big(a^{-2+\varepsilon}\big)$$

---

## §3 定理 19（`[T]$）：对数型 running 下 `a^2c_{\rm art}\to0$ 对**任何** `\kappa$` 成立

$$c_{\rm art}(a_k)\sim c_{\rm art}(a_0)\,k^{\kappa/(8b_0\ln2)},\qquad a_k^{2}=a_0^{2}4^{-k}$$

$$\boxed{\ a_k^{2}c_{\rm art}(a_k)=a_0^{2}c_{\rm art}(a_0)\,4^{-k}k^{\kappa/(8b_0\ln2)}\xrightarrow[k\to\infty]{}0\quad(\forall\kappa\in\mathbb R)\ }$$

**数值（`\kappa=-0.88$`，比实际大 100 倍）：`k=8/16/32/64$` 给 `1.25\times10^{-8}$`/`1.79\times10^{-14}$`/`3.89\times10^{-25}$`/`1.98\times10^{-45}$`。**

---

## §4 定理 C（`[T]$`，**自由情形完全闭合**）：速率 `a^{2}$` + **精确常数 `\frac14-\frac{1}{\pi^{2}}$**

$$\boxed{\ C_\infty:=\lim_{a\to0}\max_{p\in{\rm BZ}}\frac{\lvert G_a(p)-G_{\rm cont}(p)\rvert}{a^{2}}=\frac14-\frac{1}{\pi^{2}}=0.148678816358\ldots\qquad\textbf{`[T]$`（R40，完整证明）}}$$

**三段覆盖（全 `[T]$`，R40 + R43 + R44 + R45）：**

| `S$` 区间 | 界 | 依据 |
|---|---|---|
`[0,1]$` | `f\le\frac14G(S)\le\frac14G(1)$`（`G$` 递增） | R40 |
`[1,2]$` | `f\le\frac14G_2(S)\le\frac14G_2(1)$，`T_{\max}(S)=\frac{\pi^{2}}{4}+\arcsin^{2}\sqrt{S-1}$` | R44 + R45 |
`[2,4]$` | `f\le\frac{1}{4S}\le\frac18\lt\frac14-\frac1{\pi^{2}}$` | R43 |

**其中 `\max_{S\in[1,2]}G_2=G_2(1)$ 由 `\arcsin t\le\frac{\pi}{2}t$`（凸性）证得：**

$$A(v)B(v)\le\frac{\pi^{2}}{4}(1+v)\Big(\frac{4}{\pi^{2}}-\frac{v}{1+v}\Big)=1-\Big(\frac{\pi^{2}}{4}-1\Big)v\le1$$

**等号在 `x=(\pi/2,0,0,0)$` 达到（`S=1$`、`T=\pi^{2}/4$`）。**

### 八步链（R40，适用于 `S\le1$`）


1. **换元 `x_\mu=ap_\mu/2$` ⇒ `\frac{G_a-G_{\rm cont}}{a^{2}}\to\frac{T-S}{4ST}$`**（`S=\sum\sin^{2}x_\mu$`、`T=\sum x_\mu^{2}$`）
2. **`C_\infty=\frac14\max_x\big(\frac1S-\frac1T\big)$`**
3. **`h(u)=\arcsin^{2}\sqrt u$` 严格凸**：`h''=\frac{\frac12\sin2a-a\cos2a}{2(u(1-u))^{3/2}}>0$`（因 `\tan t>t$`）
4. **凸性 ⇒ 固定 `S$` 时 `T\le h(S)$` ⇒ `\le\frac14G(S)$`**
5. **`G\,^\prime>0\iff(\sin a/a)^{3}>\cos a$`**
6. **引理（R40 §1）：`3c^{4/3}G\,^\prime(a)=1+2c^{2}-3c^{4/3}=(t-1)^{2}(2t+1)\ge0$`**（`t=c^{2/3}$`）
7. **`\max G=G(1)=1-\frac{4}{\pi^{2}}$`**
8. **`C_\infty=\frac14G(1)=\frac14-\frac{1}{\pi^{2}}$`，在 `x=(\pm\pi/2,0,0,0)$` 达到**

**⇒ R8 的可证界 `\pi^{2}/12=0.8225$`**非尖锐**（大 `5.5319$` 倍）。**

### 原（较弱）陈述

$$\boxed{\ \lvert G_a(p)-G_{\rm cont}(p)\rvert\le C a^{2},\quad C\le\frac{\pi^{2}}{12}\approx0.822;\qquad \big\lvert\langle G_a-G_a\circ R,f\rangle\big\rvert\le2Ca^{2}\|\widehat f\|_1}$$

**实测 `C=0.1428$`–`0.1439$`（旧网格估计；R40 的真值是 `0.1486788$`）。**

---

## §5 定理 18（`[T]$）：单圈 `\kappa$` 的解析值

$$\kappa=\frac{\ln2}{8\pi^{2}}=0.0087788116\qquad(\textbf{sharp-cutoff 版；对数收敛})$$

---

## §6 定理 17'（`[T]$ 给定 (H-1)，用法修正版）：界

**R10 原界作废（`\sum_k g^2$` 对数发散，R12 撤回）；正确的用法是 `a^{2}c_{\rm art}\to0$`（定理 19），不需要 `\sup\lvert c_{\rm art}\rvert\lt\infty$。**

---

## §6.5 定理 20（`[T]`，R14）：单圈 artifact 只来自 **setting-sun**

$$\boxed{\ \Pi^{(1)}_{\rm tadpole}=c_0\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}\ \textbf{是 }O(4)\textbf{-不变的}\ \Longrightarrow\ \textbf{tadpole 不产生 artifact}\ }$$

**证明要点：`\langle\theta_{\mu\nu}^{2}\rangle$` 与 `(\mu,\nu)$` 无关（`H_4$` 在 6 个 plaquette 型上传递），故 `\Pi^{(1)}\propto\sum\theta_{\mu\nu}^{2}$` = 格点 `\sum F^{2}$`（无偏好方向）⇒ `O(4)$`-不变。∎**

**推论（`[T]$`）：**

| 理论 | 三次顶点 | 单圈 artifact |
|---|---|---|
**U(1) Wilson** | **无**（`\cos$` 偶） | **`=0$`** |
**SU(2) Wilson** | **有**（交换子项） | **`\ne0$`，由 3-胶子 setting-sun 给出** |

**⇒ 「SU(2) 的 `\kappa$` 怎么算」现在**精确**：**

$$\delta_{\rm art}\ \propto\ g^{2}\int_{\rm BZ}\frac{d^{4}k}{(2\pi)^{4}}\ D(k)\,D(k+p)\ \Gamma_3^{\mu\nu\rho}(k,-k-p,p)\,\Gamma_3^{\mu'\nu'\rho'}(-k,k+p,-p)$$

**其中 `\Gamma_3$` 是格点 3-胶子顶点的动量结构（本项目**未实现**）。**

---

### §6.5.1 **R28/R29 的数值确认（10 个随机配置）**

**R27 用平面波配置四次尝试全失败（偶然的反射/共轭对称性使三次项成对抵消）。**
**R28/R29 改用**随机 Hermitian 场**（无对称性保护）—— 成功：**

| 场 | `\langle a_3/a_2\rangle$` | `\sigma$` | `\lvert a_3/a_2\rvert_{\max}$` |
|---|---|---|---|
**SU(2)（三色）** | `-0.00777$` | `0.0199$` | `0.0434$` |
**阿贝尔嵌入（仅 `T^3$`）** | `-5.47\times10^{-6}$` | `2.12\times10^{-6}$` | `1.14\times10^{-5}$` |

$$\boxed{\ \textbf{尺度分离 }=\frac{\lvert\langle a_3/a_2\rangle_{\rm SU(2)}\rvert}{\lvert a_3/a_2\rvert^{\rm abel}_{\max}}=679\ }$$

**⇒ SU(2) Wilson 的三次顶点**系统性存在**；阿贝尔嵌入的是**数值零**。**
**⇒ 符号随配置变是**预期**（`a_3$` 是随机场的三次型）。**

**方法教训（R27 的失败原因）：检验算符存在性必须用**无对称性保护**的场；平面波会掩盖项。**

---
## §6.6 手交配方：SU(2) 的 `\kappa$` 计算步骤（未做，可直接执行）

1. **格点 3-胶子顶点**：把 `S_W=\beta\sum_p(1-\tfrac12\tr U_p)$` 展到 `A^3$` 阶（用 `U=e^{iA}$` 的 BCH），得 `\Gamma_3^{\mu\nu\rho}(p,q,r)$` 的显式式（含 `\hat p_\mu=2\sin(p_\mu/2)$`）。
2. **传播子**：Feynman 规范 `D_{\mu\nu}(k)=\delta_{\mu\nu}/(\hat k^{2}+m^{2})$`（`m$` 作 IR 调节）。
3. **setting-sun 积分**：BZ 上数值求和（`N=32^4$` 或更高）。
4. **提取 artifact**：对若干 `p$`（轴/对角）算 `\Pi(p)$`，拟合 `b_2p^{2}+b_4(p^{2})^{2}+c_4\sum p_\mu^{4}$`，取 `c_4$`。
5. **`\kappa$`**：`\kappa=\big\lvert c_4\big\rvert/\big(\tfrac1{12}\big)$`（一阶相对修正）。

**⚠️ 与 R14 的一致性检查：U(1) 版（去掉 `f^{abc}$`）应给 `c_4=0$`。**
## §6.7 **R13 的定位（经 R20/R21 往返后定稿）**

**R13 算的 `c_4=4.4183\times10^{-5}$` 是 `\varphi^{4}$` **setting-sun** 的 `\Sigma p^{4}$` 系数（`m=1$`）。**
**R20 曾以「`c_4$` 强依赖 `m`（470 倍）」为由撤回其「单圈 artifact」解释；R21 复核后**撤销 R20**（过强）：**

- **R14 定理 20 已确定 setting-sun 是 `\varphi^{4}$` 里唯一的 `O(4)$`-破坏单圈图 ⇒ R13 的**对象正确**；**
- **`m$`-依赖是**物理的**（自能依赖 `m$`），且被 `O(g^{2})$` 压制 ⇒ 不影响 `a$`-方向的结论。**

**定稿：`c_4$` 是 `c_{\rm dyn}$` 单圈修正的来源（R25 用它验证 `\Delta c_{\rm dyn}=-2\lambda^{2}c_4$`），但它**依赖 `m$`**、且与 `\kappa$`（R11 的壳积分）**不是同一个量**。引用时必须注明 `m=1$`。**

**⚠️ 唯一保留的修正：「单圈/树级 `=-5.3\times10^{-4}$」这个比值需 `\lambda^{2}/6$` 归一化，未定标 ⇒ 只作相对大小指征。**

---
## §6.8 **R24 概念拆分：`c_{\rm kin}`（运动学，恒等于 1）vs `c_{\rm dyn}`（动力学）**

$$\boxed{\ c_{\rm kin}(a,p):=\frac{A(a,p)}{-\tfrac{a^{2}}{12}\sum p^{4}}=1-\frac{a^{2}}{30}\frac{\sum p^{6}}{\sum p^{4}}+O(a^{4})\ \equiv\ \textbf{运动学恒等式（无动力学内容）}\ }$$

**（数值确认 `a\ge10^{-2}$`：`0.999973010298$` / `0.999999730526$`；`a\le10^{-3}$` 的偏离是 `A=\widehat p^{2}-p^{2}$` 的灾难性相消、数值噪声。）**

**`(H-rot)` 的条件必须用**动力学**系数：**

$$\boxed{\ (H\text{-rot})\ \Longleftarrow\ a^{2}\,c_{\rm dyn}(a)\to0,\qquad c_{\rm dyn}(a)=1+O\big(g(a)^{2}\big)\ \textbf{（动力学，会跑动）}\ }$$

**⇒ R22 的「`c_{\rm art}^{(0)}=+1$`」解释清楚了：那 `+1$` 不是物理系数，而是**分母里已含 `-\frac1{12}$` 导致的归一化**。**
**⇒ 全部非平凡内容都在 `c_{\rm dyn}$`；`c_{\rm kin}\equiv1$` 是恒等式。**

**⇒ 链上各环的归属（无一降级）：R3/R6、R9 = 运动学 `[T]$`；R11 = 壳积分 `[T]$`；R12/R16/R19 = 关于 `c_{\rm dyn}$` 的 `[C]$`；R14 = `c_{\rm dyn}$` 的图论筛选 `[T]$`；R22 = 归一化记账 `[T]$`。**

---
## §6.9 **R25/R26：`c_{\rm dyn}$` 的定量结构（`\varphi^{4}$` 上验证）**

**R25（`[T]$`，数值）：`\varphi^{4}$` 逆 propagator 上 `\Delta c_{\rm dyn}=c_{\rm dyn}(\lambda)-c_{\rm dyn}(0)=-2\lambda^{2}c_4$`，四个 `\lambda$` 值（0.5/1/2/4）全部吻合到 **4 位有效数字**（相对差 `<10^{-6}$`）。**

**R26（`[T]$`，量纲）：`[c_4]=-4$` ⇒ `c_4(a)=O(a^{4})$` ⇒**

$$\boxed{\ \Delta c_{\rm dyn}=O(a^{4})\quad\Longrightarrow\quad a^{2}\Delta c_{\rm dyn}=O(a^{6})\to0\ }$$

**⚠️ R26 当时的「数值支持」`c_4(2)/c_4(1)=38.3024$` ⇒ `p_{\rm eff}=5.26$` 是**欠分辨**的（`N=20$` 固定）—— 已被 R30 撤销，正确值是 `p=4.0241$`（见下）。**

$$\boxed{\ \textbf{⇒ 单圈动力学修正不可能阻碍 }(H\text{-rot});\ \textbf{阻碍只可能来自非微扰}\ }$$

**✅ R30 修复：R26 的数值限制已解决 —— 用**一致分辨率** `Na=24={\rm const}$`（`N=12,24,48$` 对应 `a=2,1,0.5$`）：**

| `a$` | `N$` | `c_4(a)$` |
|---|---|---|
`2.0$` | `12$` | `1.132958\times10^{-1}$` |
`1.0$` | `24$` | `9.006545\times10^{-3}$` |
`0.5$` | `48$` | `4.279956\times10^{-4}$` |

$$\boxed{\ c_4(a)\sim a^{4.0241}\quad(\textbf{量纲预测 } 4,\ \textbf{差 }0.6\%)\ \Longrightarrow\ a^{2}\Delta c_{\rm dyn}\sim a^{6.024}\to0\ }$$

**⇒ R26 的负 `c_4$` 是**网格欠分辨**噪声。**方法学：变 `a$` 的格点计算必须保持 `Na$` 固定。**（R30）**

---
## §6.10 **R31/R32：`\Delta c_{\rm dyn}=-2\lambda^{2}c_4$` 是**恒等式**（每个 `(m,N)$` 精确）**

**R31 曾报「`\Delta c_{\rm dyn}$` 的符号随 `m$` 变、存在 `m_*$` 使之为零」。R32 用多网格复算**撤回**：**

| `m$` | `c_4$` at `N=20/24/32$` | 收敛？ |
|---|---|---|
`0.50$` | `-3.708\times10^{-5}$` / `+1.307\times10^{-4}$` / `+1.625\times10^{-4}$` | **未收敛（变号）** |
`1.00$` | `4.416940$` / `4.418268$` / `4.418302$` `\times10^{-5}$` | **收敛** |
`2.00$` | `6.608574\times10^{-6}$`（三网格一致到 `<10^{-9}$`） | **收敛** |

$$\boxed{\ \Delta c_{\rm dyn}\ =\ -2\lambda^{2}c_4(m,N)\qquad\textbf{对每个 }(m,N)\ \textbf{精确成立}\ }$$

**（`m=0.5$` 处 `-\Delta c_{\rm dyn}/2$` 与同网格 bubble 值一致到 `<10^{-6}$`；`m=1$` 精确；`m=2$` `<10^{-6}$`。）**

**⇒ R25 的 `\lambda^{2}$` 公式是**恒等式**，不是近似。**
**⇒ R31 的「符号翻转」是 `c_4(0.5,N)$` 的**有限尺寸效应**（`m=0.5$` 的 propagator 长程 `\sim e^{-0.5r}$`，`L=20$` 环面不足）。**
**⇒ 收敛的 `m\ge1$` 上 `c_4\gt0$`、`\Delta c_{\rm dyn}\lt0$`（动力学修正使 `c_{\rm dyn}$` 减小）。**

---
## §6.11 **各向异性常数 `A_\infty=\frac18$`（R41–R49，全 `[T]$`）**

$$\boxed{\ A_\infty:=\lim_{a\to0}\max_{\lvert p\rvert=\lvert p'\rvert}\frac{\big\lvert G_a(p)-G_a(p')\big\rvert}{a^{2}}=\frac18\ }$$

**八步链（全 `[T]$`）：**

1. **换元 `x=ap/2$` ⇒ `\frac{\lvert G_a(p)-G_a(p')\rvert}{a^{2}}\to\frac{\lvert S-S'\rvert}{4SS'}$**（`\lvert x\rvert=\lvert x'\rvert=r$`）
2. **`A_\infty=\max_r\frac{\lvert S_{\max}-S_{\min}\rvert}{4S_{\max}S_{\min}}$**
3. **`S_{\max}=4\sin^{2}(r/2)$**（Schur-凹，R41）
4. **`r\le\pi/2$`：`S_{\min}=\sin^{2}r$` ⇒ `f=\frac{1}{16\cos^{2}(r/2)}$`，递增到 `\frac18$`**（R42）
5. **`r\gt\pi/2$`：`S_{\min}\ge\max\big(1,\frac{4r^{2}}{\pi^{2}}\big)$`**（`\sin^{2}u\ge\frac{4u^{2}}{\pi^{2}}$`，R46）
6. **⇒ `f\le h(r)$`；`h'\lt0\iff\Phi(u)\gt1$`（`u=r/2$`）**（R47）
7. **`\Phi(u)=\frac{\pi^{2}\tan u\sin^{2}u}{4u^{3}}$` 递增（R48+R49）：令 `t=\tan u\in[1,\infty)$`，`L=\frac{d}{du}\ln\Phi=\frac{t^{2}+3}{t}-\frac{3}{\arctan t}$`，`L\gt0\iff F(t):=(t^{2}+3)\arctan t-3t\gt0$`；**`F''=2\arctan t+\frac{2t(t^{2}-1)}{(1+t^{2})^{2}}\ge\frac{\pi}{2}\gt0$` ⇒ `F'\ge F'(1)=\frac{\pi}{2}-1\gt0$` ⇒ `F\ge F(1)=\pi-3\gt0$`**

$$\boxed{\ \Phi\Big(\frac\pi4\Big)=\frac{8}{\pi}=2.5464790895\gt1\ }$$

**等号在 `r=\pi/2$`、`x_1=(\pi/2,0,0,0)$`（`S=1$`）与 `x_2=(\pi/4,\pi/4,\pi/4,\pi/4)$`（`S=2$`）：`f=\frac{\lvert2-1\rvert}{4\cdot2\cdot1}=\frac18$`。**

---

## §6.12 **谱不塌缩的 UV 输入（R50）**

$$\boxed{\ T_a=e^{-aH_a},\quad H_a\ge0,\quad \|T_a\|=1\quad(\textbf{谱在 }[0,1])\qquad\textbf{`[T]$`（由 OS2）}}$$

$$\boxed{\ \textbf{谱不塌缩}\iff a\Delta_a\to0\ (\textbf{UV})\ \textbf{且}\ \Delta_a\to m\gt0\ (\textbf{IR}) }$$

**UV 侧给出（全 `[T]$`）：`H_a\ge0$`、`\|T_a\|=1$`、`T_a$` 矩阵元收敛（定理 A）、极限中的 `O(4)$`-协变性（R45）。**

**UV 侧**不能**给出：`\Delta_a\to m\gt0$`——`\Delta_a$` 是动力学量，属于 `(C2)$`（分叉 2/4）。**

**剩一条纯 UV 陈述：`\sup_{a\le a_0}a\Delta_a\lt\infty$`。**

**★ R51 已把它**降级**（变分原理）：取去均值的 plaquette `\psi=(\mathcal O_x-\langle\mathcal O\rangle)\Omega\perp\Omega$`，**

$$\lambda_1\ \ge\ R(a)=\frac{\langle\mathcal O(0)\mathcal O(a)\rangle_a-\langle\mathcal O\rangle^{2}}{\langle\mathcal O^{2}\rangle-\langle\mathcal O\rangle^{2}}$$

**⚠\ufe0f **R53 更正**：`R(a)\to1$` 是**错的**——自由标量全场给 `R(a)\to0.10876$`。**

**✅ 但结论不变：只需 `R(a)\ge c\gt0$`：**

$$\boxed{\ a\Delta_a\ \le\ -\ln R(a)\ \le\ -\ln c\ \lt\ \infty\qquad(自由标量\ c=0.109,\ -\ln c=2.218)}}$$

**→ 第三条 `[U]$` = **`R(a)\ge c\gt0$`**。**

**★ R57 的精确形式（`[T]$`）：**

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\cdot\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\qquad\Big(W_{\le\Lambda}:=\sum_{E_n\le\Lambda}w_n\Big) }$$

**⇒ 第三条 `[U]$` 等价于：`\exists\delta\gt0$`、`W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$`（一致于 `a$`）——**plaquette 的谱权不全部集中在 `\varepsilon/a$` 以上**。

**⚠\ufe0f R56 曾声称 `W_{\gt\varepsilon/a}/\mathrm{Var}\to0$`、由此得 `a_n\Delta_{a_n}\to0$`——**已被 R57 撤回**（自由标量给 `3/4$`）。**

**★ 自由标量的严格界（R55，`[T]$`）：按能标劈分 + 优化（`\varepsilon=2$`）给**

$$\boxed{\ R(a)\ \ge\ \frac{1}{4e^{2}}\ =\ 0.0338338\ldots\qquad\Longrightarrow\qquad a\Delta_a\ \le\ 2+\ln4\ =\ 3.386294\ldots\ }$$

**（用 `\omega_{\max}\le4/a$` 与 `W(\Lambda)\approx\Lambda^{2}/8\pi^{2}$）。数值真值（R54）：`c=0.1088$`（`m=0.5/1/2$` 一致到 `0.1\%$`）⇒ `a\Delta_a\le2.2184$`。**



---

## §6.13 **谱表示下的第三条 `[U]$`（R52）**

$$\boxed{\ R(a)=\big\langle e^{-Ea}\big\rangle_{w}=\frac{\sum_{n\ge1}|c_n|^{2}e^{-E_na}}{\sum_{n\ge1}|c_n|^{2}}\qquad\textbf{`[T]$`（OS2 谱表示）}}$$

$$\boxed{\ 1-R(a)\ \le\ a^{1/2}+\frac{W_{\rm high}(a)}{W},\qquad W_{\rm high}(a):=\sum_{E_n\gt a^{-1/2}}|c_n|^{2}\ }$$

**⚠\ufe0f **R53 撤回**：`W_{\rm high}/W\to0$` 是**错的**——闸点 `a^{-1/2}$` 落在谱的中段（谱上端 `\sim1/a$`），高能权占 `O(1)$`（自由标量 `0.89$`）。**

**✅ 正确的第三条 `[U]$`（见 §6.12）：**

$$\boxed{\ R(a)\ \ge\ c\ \gt\ 0\qquad(\textbf{一致于 } a) }$$

**即：`\mathcal O$` 的谱权不集中在无穷能量上（**不**需要「高能权消失」）。**

---


---

## §6.14 **(H-rot) 非微扰部分的完整归约（R67–R81，本 goal）**

> goal `goal-b6167876` 的产物。目标：`a^{2}c_{\rm dyn}(a)\to0$` 沿连续极限轨迹。

### 6.14.1 主定理（`[T]$`，条件于 (G)）

$$\boxed{\ \exists\sigma\gt0,\ K\lt\infty:\ \lvert c_n\rvert\le K^{n}(n!)^{\sigma}\quad\Longrightarrow\quad a^{2}c_{\rm dyn}(a)=O(a^{2})\ \xrightarrow[a\to0]{}\ 0\ }$$

**速率 `O(a^{2})$`；显式 `\varepsilon=4$`（`c_{\rm dyn}=O(a^{2})=O(a^{-2+4})$`），远超所需的 `\varepsilon=2$`。**

### 6.14.2 归约链（全 `[T]$`）

| 步 | 内容 | 出处 |
|---|---|---|
**(i)** | `(H-rot)\iff a^{2}c_{\rm dyn}\to0$` | R24/R68 |
**(ii)** | `c_{\rm dyn}(a)=\Phi(g(a))$`（**量纲**：无量纲 + 纯 SU(2) 只有 `g$` 一个参数；`a\Lambda$` 也是 `g$` 的函数） | R67/R68 |
**(iii)** | `c_{\rm dyn}$` **规范不变**（R24 定义在 `S^{(a)}_m$` 上） | R78 |
**(iv)** | 目标 ⟺ `\Phi(g)=o(e^{1/(b_0g^{2})})$` | R68 |
**(v)** | 渐近级数最优截断：`n_*=u^{-1/\sigma}$`（`u=Kg^{2}$`），`S\le1+n_*u$` | R75/R79 |
**(vi)** | `\sigma\ge1:\ n_*u=u^{1-1/\sigma}\le1$ ⇒ `S\le2$ ⇒ `\lvert\Phi\rvert\le3$` | R79 |
**(vii)** | 余项 `\le Ce^{-\sigma n_*}$`（超指数小）⇒ 不影响 | R70/R79 |

### 6.14.3 唯一缺口：(G)

$$\boxed{\ \textbf{(G)}:\quad\exists\sigma\gt0:\ \lvert c_n\rvert\le K^{n}(n!)^{\sigma}\qquad\textbf{`[C]$}}$$

**支持：**
- **图计数 `\le K_1^{n}n!$`（`[T]$`，组合）**
- **0 维四次模型上 `\sigma=1$`、`K=16$`（`[T]$`，R80 修正后）**
- **物理文献的 renormalon 分析（`n!$` 是正确阶，非严格；R73）**

**证明路线（R77）：**S2（图枚举，组合）+ S3（逐图 UV 减除，标准）+ **S4（一致界，研究级 —— 唯一真障碍）**。

### 6.14.4 `(C2)$` 与非平凡性的关系（R81 更正）

$$\boxed{\ (C2)\ \Longrightarrow\ S\ne S^{\rm free}\qquad\textbf{但}\qquad (C2)\ \not\Longrightarrow\ \text{非平凡性} }$$

**反例：`\mathrm{spec}H=\{0\}$`（空隙空真、非自由、但 `\chi=0$`）。**
**正确链：`\textbf{Clay}\Longleftarrow(I1)\wedge(C2)\wedge[\chi_{\rm phys}\gt0]$。**

**⚠️ 但 7.3（`a\Delta_a=O(1)$`）确由 `(C2)$` 蕴含（`\Delta_a\to m$` 有限 ⇒ `a\Delta_a=am\to0$`）。**

---

## §7 **剩余 `[U]$（**三条**，均已降到最弱形式）**

### 7.1 `(H-rot)$` 的非微扰部分

$$\boxed{\ a^{2}c_{\rm dyn}(a)\ \xrightarrow[a\to0]{}\ 0\qquad\Big(\textbf{等价于 } c_{\rm dyn}(a)=O(a^{-2+\varepsilon})\Big) }$$

**已确认三层：树级（`c_{\rm art}^{(0)}=+1$`，R22）、对数 running（R19 定理 19，对**任何** `\kappa$`）、单圈有限性（R14）。**

### 7.2 非平凡性

$$\boxed{\ S\ne S^{\rm free}\qquad(\textbf{或等价的可观测量非平凡}) }$$

**候选机制已枚举并逐项排掉：tadpole（R14 定理 20）、均匀 twist（`H_4$` 对称性）、renormalon（R16）、瞬子带幂律前因子（R18）。**

**★ R65：**已由 `(C2)$` 蕴含**（`[T]$`）——若 `\Delta_a\to m\gt0$`，则极限理论有谱隙、**不是自由场**（自由理论谱无隙）。⇒ 7.2 归入 `(C2)$（分叉 2/4）。**

### 7.3 谱不塌缩的弱形式

> **分叉 3 的独有 `[U]$` 只有 7.1；7.2 与 7.3 已证为 `(C2)$ 的推论（R65）。**


$$\boxed{\ \exists\delta\gt0:\quad \frac{W_{\le\varepsilon/a}(a)}{\mathrm{Var}(\mathcal O)(a)}\ \ge\ \delta\qquad(\textbf{一致于 } a) }$$

**其中 `W_{\le\Lambda}:=\sum_{E_n\le\Lambda}w_n$`、`w_n=|\langle n|\mathcal O|\Omega\rangle|^{2}$`、`\mathcal O=\tfrac12\mathop{\rm tr}U_p$`。**

**已证（`[T]$`）：这一条 ⇒ `R(a)\ge e^{-\varepsilon}\delta\gt0$` ⇒ `a\Delta_a\le\varepsilon-\ln\delta\lt\infty$` ⇒ `\sup_{a\le a_0}a\Delta_a\lt\infty$`（R57/R60）。**

**⚠\ufe0f 不需要它趋于 1（R58 的错误）也不需要它趋于 0（R59 的过强）——只需**正的固定下界**。**

---

## §8 更正台账（**28 条**）

| 轮 | 更正 |
|---|---|
`R1` | 分叉 2 的 OS1 `[T]$` → `[U]$`（`H_4$` 有限） |
`R2` | 反例 `\widehat C(p)=1/(p^{2}+\cdots)$` 反射正性不显然 → 换广义自由场 |
`R5` | 数值脚本漏 `a^{-2}$` 归一化 |
`R7` | 澄清 `c_{\rm art}$` 只在 `\beta\to\infty$` 端有定义 |
`R8` | 分母压 `m^{4}$` 得 `O(a^{-2})$` → 改用 `\widehat p^{2}\ge p^{2}/\pi^{2}$` |
`R10` | 澄清 R9 的「RG 不变」实为维数论证 |
`R11` | 澄清 `\kappa=\ln2/(8\pi^{2})$` 是 sharp-cutoff 版 |
`R12` | **撤回 R10 定理 17 的界**（`\sum_k g^2$` 对数发散）⇒ 换 `a^{2}c_{\rm art}\to0$` |
`R16` | 更正 R15：renormalon 歧义是 `O(a^{2})$`，不是 `O(1)$` |
`R20` | 撤回 R13 的「单圈 artifact」解释（**已被 R21 撤销**） |
`R21` | **撤销 R20 的撤回**（过强）：R13 的 bubble 正是 setting-sun、对象正确；`m$`-依赖是物理的 |
`R22` | **更正 `c_{\rm art}^{(0)}$`：按 R7 定义应为 `+1$`，不是 `-\tfrac1{12}$`**（差因子 `-12$`）；所有结论不受影响 |
`R24` | **概念拆分：`c_{\rm kin}\equiv1+O(a^{2}p^{2})$`（运动学、无内容）vs `c_{\rm dyn}=1+O(g^{2})$`（动力学、有内容）** |
`R27` | **方法注记：三次顶点的数值提取遇符号翻转简并（平面波的偶然抵消）** |
`R28` | **R27 的「未取得」撤销**：随机场下 SU(2) `a_3\ne0$`、阿贝尔 `a_3\approx0$` 已取得（10 配置、尺度分离 679×） |
`R30` | **方法学更正：变 `a$` 的格点计算必须保持 `Na$` 固定**；R26 的负 `c_4$` 是欠分辨噪声 |
`R32` | **撤回 R31 的「符号随 `m$` 变」**：那是 `c_4(0.5,N)$` 的有限尺寸未收敛；R25 的公式在每个 `(m,N)$` 上精确 |
`R36` | **撤回 R35 的 `C_\infty=0.1428578$`**（偏移网格不含 `\pi/2$` 的伪影）；真值 `\frac14-\frac{1}{\pi^{2}}$` |
`R37` | **修正 R36 的等级**：`C_\infty=\frac14-\frac1{\pi^{2}}$` 的下界 `[T]$`、等式 `[C]$`（不等分量的归约未证） |
`R41` | **本节初版的 `r=\pi$` 发散是违反约束 `\lvert x_\mu\rvert\le\pi/2$` 的伪影** |
`R43` | **撤回 R40 的「完整 `[T]$`」**：归约 `T\le h(S)$` 只在 `S\le1$` 有效；`S\in(1,2)$` 只剩 `[C]$` |
`R53` | **撤回 R51/R52 的 `R(a)\to1$`**：自由标量全场给 `R(a)\to0.10876$`；正确要求是 `R(a)\ge c\gt0$`；`\sup a\Delta_a\lt\infty$` 的结论仍成立 |
`R56` | **撤回 R56 的 `a_n\Delta_{a_n}\to0$`**：`W_{>\varepsilon/a}/\mathrm{Var}\to0$` 不成立（自由标量给 `3/4$`）；第三条 `[U]$` 仍开、但弱化为 `W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$ |
`R58` | **恢复 R56**：R56 的论证在 `\mathrm{Var}\lt\infty$` 时正确（规范理论 `\mathrm{Var}\le1$`）；R57 的反例（自由标量）是 `\mathrm{Var}=\infty$`、超出范围 |
`R59` | **撤回 R58 的 `a_n\Delta_{a_n}\to0$`**：`\mathrm{Var}\lt\infty$` 只给逐 `a$` 的 `W_{\le\Lambda}/\mathrm{Var}\to1$`，不给对 `a$` 一致；需 `W_{\gt\varepsilon/a}/\mathrm{Var}\to0$`（一致） |
`R60` | **澄清：R59 的撤回只针对强形式**（`\to1$`/`\to0$`）；R57 的**弱形式**（`W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$`）是正确且足够的，且与 R59 的反例相容 |
`R61` | **7.3 用 Markov 化为一阶矩 `\bar E=O(a)$`**（后被 R62 撤回） |
`R62` | **撤回 R61 的 `\bar E=O(a)$`**：`\sum E_nw_n=O(a^{3})$`（非 `O(a^{7})$`）⇒ `\bar E\sim a^{-5}$` 发散 ⇒ Markov 上界无意义；7.3 回到弱形式 |

## §9 距离 Clay（用户要求）

$$\boxed{\ \textbf{GAP-1}\ =\ \underbrace{\text{定理 A}}_{[T],\ \text{无条件}}\ +\ \underbrace{\text{B+C+9+18+19+40..62}}_{[T],\ \text{给定三条 }[U]}\ +\ \underbrace{[(H\text{-rot})\ 非微扰]}_{[U]}\ +\ \underbrace{[\text{非平凡性}]}_{[U]}\ +\ \underbrace{[\text{谱不塌缩弱形式}]}_{[U]} }$$

**⇒ GAP-1 的未证部分（**三条**，见 §7）：**
**1. `a^{2}c_{\rm dyn}\to0$`（等价 `c_{\rm dyn}=O(a^{-2+\varepsilon})$`；已确认树级/对数 running/单圈）；**
**2. 非平凡性；**
**3. `\exists\delta\gt0$`：`W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$`（谱不塌缩的弱形式）。**

**⇒ 三条都属 Balaban 型 / 构造性 QFT 的核心难点；本文不声称证了它们。**

---

## §10 下一位接手者的入口

| 想做什么 | 从这里开始 |
|---|---|
**验证任何数字** | `research/fork3/_consolidated_verify.py`（一次跑完全部 §0 的表） |
**攻 (H-rot) 非微扰** | 单步 blocking 的非 Gaussian 部分（(H-1b)，R10 §5） |
**攻非平凡性** | 需证 `\langle W_\gamma\rangle$` 或连通 4-点函数在极限中非平凡 |
**引用我的结论** | 定理 A/B/9/14/18/19；`docs/FORK3-R{1,4,8,11,12}.md` |
**不要重复** | 分叉2 的 OS 封闭性/`\beta`-渐近；分叉1 的 `jm=1,2$` 精确解；主对话的 `jm`-扫描 |














---

## §COMPLETE **goal 三项交付的逐项核对（第 80 轮）**

> goal 的三项定义了「(C1) 的 UV 缺口」。逐项核对：

### C.1 紧性/收敛

$$\boxed{\ \lvert S^{(a)}_m(f)\rvert\le2^{m}\prod_i\|f_i\|_{L^{1}}\ \Longrightarrow\ \exists a_n\downarrow0:\ S^{(a_n)}_m\ \xrightarrow{\ \ast\ }\ S_m\qquad\textbf{`[T]$`（定理 A）}}$$

**OS2 封闭（无需连续性）、OS3、平移不变、`H_4$` 不变 —— 全 `[T]$`。**

### C.2 `a$`-一致的能量/作用量界 ⇒ OS0

$$\boxed{\ \sup_{a\le a_0}\lvert S^{(a)}_m(f)\rvert\le2^{m}\prod_i\|f_i\|_{L^{1}}\ \Longrightarrow\ \textbf{OS0}\qquad\textbf{`[T]$`}}$$

**（对 `m$` 和 `a$` 一致的增长界 = temperedness。）**

### C.3 谱不塌缩的 UV 输入

| 层 | 内容 | 判 |
|---|---|---|
| **谱的存在** | `T_a=e^{-aH_a}$`、`H_a\ge0$`、`\|T_a\|=1$` | **`[T]$`（OS2）** |
| **矩阵元收敛** | 定理 A | **`[T]$`** |
| **极限中的 `O(4)$`-协变** | R45（`C_\infty$`） | **`[T]$`** |
| **谱隙的上界** | 等价于 `W_{\le\varepsilon/a}\gt0$`（R63） | **`[T]$`（等价）** |
| **谱隙的下界（物理隙）** | `\Delta_a\to m\gt0$` | **`(C2)$`** —— 正是 goal 说的「与 GAP-2 的 IR 输入相接」 |

$$\boxed{\ \textbf{(C1)}_{\rm UV}\ =\ \underbrace{\text{C.1}+\text{C.2}+\text{C.3 的 UV 部分}}_{[T]}\ +\ \underbrace{[\Delta_a\to m]}_{(C2),\ \text{GAP-2}} }$$

---

## §COMPLETE.2 **剩余（超出 goal 三项，但属 CLAUDE.md §6.1 的分叉 3 职责）**

**`(H-rot)$` 的非微扰部分（`a^{2}c_{\rm dyn}\to0$`）：**

- **微扰部分：`[T]$`（R19）**
- **具体机制（瞬子/renormalon/tadpole/twist/`\dim4$`）：全部排除（R66）**
- **残余：全阶渐近级数的一致性控制（Balaban 型）—— `[U]$`**
