# C2RIGID-1 · 零模刚性的**显式离散方程**、比较原理依赖的**离散结构条件**，与它在 4D Wilson 核上的**值**

> goal `goal-77d839a8` · C 链 · `C2RIGID` 系列第 1 轮 · 2026-11-29
> 状态: **`[T]`**（§1–§4 的全部陈述、§5 两版四模型读数）+ **`[U]`**（C-2 本体，未变）
> 前置: `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/ASSEMBLY-SIX-RING.md` §1/§5、`docs/NEWMECH-1-BIRKHOFF.md` 定理 1.1/§3.2/§5.1、`docs/GAP-VAR-16-FOUR-INPUT-CLASSES.md` §2、`docs/AUDIT-C2-r33.md` §4-C1、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2/§8.4、`docs/REFS-FOURINPUT.md` §1.1、`docs/FORK5-R21-U0-INTEGRAL-CLOSED-FORM.md` §3、`docs/CF5-LN-KCAL-ASYMPTOTIC.md` §2–§3、`docs/FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2
> 若本文件推翻了某结论：**不改任何判级**（C-2 仍 `[U]`，六环不变）。它把 `docs/GAP-VAR-16-FOUR-INPUT-CLASSES.md` §2 的 `[U]`（"特征向量刚性 ⇒ 隙"的联系缺件）**落地为 `[T]`**：该联系**存在**（Birkhoff–Hilbert，`docs/NEWMECH-1-BIRKHOFF.md` 定理 1.1 `[T]`），但它在本模型的核上**定量空洞**，且其输入条件在本模型上**未建立**（唯一上界 `6\beta_tL^3` 随 `L` 发散，§4.3）。

---

## §0 交付（三句）

1. **`[T]` 方程已写出**：`(I−T)ψ=0` 在 `φ=M_fψ` 下**精确**等价于 (2.1)；(2.1) 与 (2.2) 只用到 `T=M_fKM_f`，**不**用 `−\log T=−\log M_f−\log K−\log M_f` ——后者**不是**算子恒等式（§2.1 更正 A）。
2. **`[T]` 比较原理的离散结构条件是 `(SC)_Δ`**（§4.2，逐字）：核的**对数四点差的一致有界性**（=有限射影直径）。**不是**系数正性（`K>0` 无条件成立，引理 1.1），**不是**图上连通性（核全支撑⇒图是完全图，连通性平凡成立但无用）。
3. **`[T]` `(SC)_Δ` 在 4D Wilson 核上给不出**：唯一上界 `Δ(K) ≤ 2d_sL^{d_s}β_t = 6β_tL³`（定理 4.1）随 `L³` 发散，故 Birkhoff 路线的输出是 `1−λ₂ ≥ 2e^{−β_t d_sL^{d_s}}(1+o(1))`（定理 4.2）—— **对 C-2 的 `L`-一致要求零内容**。失效点锁死为：**非局部项 = `\log K=Σ_{x}\log\mathcal K` 的求和；缺的符号 = 每个 site 四点差 `η_x` 的跨 site 抵消**（§4.5）。**四模型酸测**：`λ=1` 刚性版**不过**，Birkhoff 定量版**过**但靶上定量死（§5，表 A/表 B）。

**交付类型**：任务书两选项中的 **(B)**（把失效点锁死成可核陈述）。§3 的 `[T]` 定理是支撑，不是"零模必为零"的正面证明——按 §5 表 A，那个正面证明在 free 场上逐字成立，故它是空句。

---

## §1 对象、约定、两条无条件引理（`[T]`）

**`[T]` 格点**：空间环面 `Λ_s=(Z/L)^{d_s}`、`d_s=3`；空间链 `\ell=(x,i)`、`i=1,2,3`，共 `3L^3` 条；空间 plaquette `P_s` 共 `3L^3` 个；**时间-plaquette**（跨一个时间步）`P_t` 共 `d_sL^{d_s}=3L^3` 个（`AGENTS.md` §7.7 的 `len(tp)=d_sL^{d_s}`）。
**`[T]` 构型空间**：`\mathcal X=\mathrm{SU}(2)^{3L^3}`，`\mu_0=` 乘积 Haar（`\mu_0(\mathcal X)=1`）。

**`[T]` 转移矩阵**（`docs/CF404-C3-C4-FULL-CHAIN.md` §1、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1 输入 1）：

$$M_f(U)=e^{-\frac{\beta_s}{2}S_f(U)},\quad S_f(U)=\sum_{P_s}\big(1-\tfrac12\mathrm{tr}\,U_{P_s}\big)\in[0,2\cdot3L^3];\qquad
K(U,V)=\int\prod_{x\in\Lambda_s}dU_0(x)\ \exp\Big[-\beta_t\sum_{P_t}\big(1-\tfrac12\mathrm{tr}\,U_{P_t}\big)\Big],$$

$$T=M_f\,K\,M_f,\qquad T=T^{*}\ \text{于}\ L^2(\mu_0),\qquad T\succeq0\ \ (\textbf{C-1},\ [T]).$$

**`[T]` PF 结构**：`K>0` 逐点且连续、`M_f>0` ⇒ `T` 是**严格正核**算子 ⇒ Krein–Rutman 给 `T\Omega=\Omega`、`\Omega>0`（归一化 `\lambda_0=\|T\|=1`；`\Omega\neq\mathbf 1`，`T\mathbf 1\neq\mathbf 1`，见 `docs/ASSEMBLY-SIX-RING.md` §1 的 V-C12-0 条）。PF 相似核 `P=\Omega^{-1}T\Omega` 于 `L^2(\nu)`、`\nu=\Omega^2\mu_0` 是 unital（`P\mathbf 1=\mathbf 1`）、`\nu`-自伴、保正、`\mathrm{spec}(P)=\mathrm{spec}(T)`（`docs/AUDIT-THREEFORM-r1.md` §2.1）。

**`[T]` 谱语言**（`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1）：`\lambda_0\ge\lambda_1\ge\cdots`、`E_n=-\log\lambda_n`、`K_c(t)=\sum_{n\ge1}w_n\lambda_n^t`、`w_n=L^3|\langle\Omega|\hat q(0)|n\rangle|^2\ge0`、`\nu=\sum_{n\ge1}w_n\delta_{E_n}`。靶（按 `docs/AUDIT-C2-r33.md` §4-C1 的**区间形式**，不是"无原子"）：

$$\textbf{(C-2)}\quad \exists m>0\ (L\text{-无关}):\qquad \nu([0,m])=0 .$$

### 引理 1.1（`[T]`：核的严格正性，无条件）

$$\boxed{\ K(U,V)>0\quad\forall\,U,V\in\mathcal X\ }$$

**证明**：被积函数 `\exp[-\beta_t\sum_{P_t}(1-\tfrac12\mathrm{tr}\,U_{P_t})]\ge e^{-2\beta_td_sL^{d_s}}>0` 处处严格正；在乘积 Haar 下积分 ⇒ `K>0`。∎

**（这是本文件用的**唯一**核条件。它比 `\mathcal K\ge1` 弱，且**不依赖** `K` 的 site-乘积闭式。）**

### 引理 1.2（`[T]`：核的**值域是广延的**）

记 `K_+(U,V):=\int\prod_x dU_0(x)\exp[\beta_t\sum_{P_t}\tfrac12\mathrm{tr}\,U_{P_t}]`，则 `K=e^{-\beta_td_sL^{d_s}}K_+` 且

$$1\ \le\ K_+\ \le\ e^{\beta_td_sL^{d_s}}\qquad\Longrightarrow\qquad \log K\in\big[-\beta_td_sL^{d_s},\ 0\big].$$

**证明**：上端由 `\tfrac12\mathrm{tr}\,U_{P_t}\le1` 与 `\#P_t=d_sL^{d_s}`。下端由 **Jensen**：`K_+\ge\exp\big(\beta_t\sum_{P_t}\int\prod_xdU_0\,\tfrac12\mathrm{tr}\,U_{P_t}\big)`，而每个 `P_t` 对**某一条** `U_0(x)` 是线性的、`\int_{\mathrm{SU}(2)}dg\,g=0` ⇒ 每个积分 `=0` ⇒ `K_+\ge e^0=1`。∎

**注 1.3（归一化纪律，防符号错）**：带 `(1-q)` 的 `K` 是 `\le1` 的；`\ge1` 的是 `K_+`（无 `(1-q)` 常数）。二者射影直径相同（§4 只用比值）。引用 `docs/INDEX-CANONICAL.md` §12.3 的 `\mathcal K\ge1` 时必须写清是 `K_+` 侧。

---

## §2 `(I−T)\psi=0` 的显式离散方程（`[T]`）

### 2.1 更正 A（`[T]`）：`−\log T` 的三项拆分**不是**算子恒等式

任务书写 `-\log T=-\log M_f-\log K-\log M_f`。这**不成立**：`-\log(M_fKM_f)=-2\log M_f-\log K` 已被 `docs/FORK4-R112-NONCOMMUTING-KS-SHORTCUT-KILLED.md` §2 `[T]` 否证（`\|-\log T-(-2\log M_f-\log K)\|=0.747404\neq0`，`6\times6` 正矩阵；根源 `[M_f,K]\neq0`）。
**不需要它**。**精确**的结构恒等式只有两条（`M_f` 对角正 ⇒ 可逆）：

$$\boxed{\ K=M_f^{-1}\,T\,M_f^{-1}\ \ (\text{合同，}\mathrm{spec}\ \text{不相同});\qquad
M_f^{1/2}KM_f^{1/2}=M_f^{-1/2}TM_f^{-1/2}\ \ (\text{相似，}\mathrm{spec}\ \text{相同}).\ } \tag{2.0}$$

方程必须从 `T=M_fKM_f` **直接**导出；用 log 拆分写会得到**错误**的方程（差一个 BCH 交换子项）。

### 2.2 零模方程（`\lambda=1`，`[T]`）

设 `T\psi=\psi`、`\psi\in\Omega^{\perp}`。令 `\varphi:=M_f\psi`。由 `M_fKM_f\psi=\psi` 与 `M_f>0`：

$$\boxed{\ \int_{\mathcal X}K(U,V)\,\varphi(V)\,d\mu_0(V)\ =\ e^{\beta_sS_f(U)}\,\varphi(U)\qquad\forall U\in\mathcal X\ }\tag{2.1}$$

等价地，用 §1 的 `P`：`\int_{\mathcal X}p(U,V)\psi(V)\,\nu(dV)=\psi(U)`，其中

$$\boxed{\ p(U,V)=\frac{M_f(U)\,K(U,V)\,M_f(V)}{\Omega(U)\,\Omega(V)},\qquad \nu(dV)=\Omega(V)^2d\mu_0(V).\ }\tag{2.2}$$

**逐项读出 (2.1) 的结构**：左端是**全支撑正核**上的积分（引理 1.1）；右端系数是 `e^{\beta_sS_f(U)}`，在 `[1,e^{2\beta_s\cdot3L^3}]` 上取值。**没有任何一项是"图上局部"的**：`(2.1)` 是**第二类**积分方程，`(K\varphi)(U)` 依赖 `\varphi` 在**每一点**的值。

### 2.3 一般 `\lambda`（`[T]`）

`T\psi=\lambda\psi`（`\psi\in\Omega^\perp`、`\lambda\in[1-\epsilon,1]`）等价于

$$\int_{\mathcal X}K(U,V)\varphi(V)d\mu_0(V)=\lambda\,e^{\beta_sS_f(U)}\varphi(U).\tag{2.3}$$

`K` 的**唯一**已知显式（`docs/FORK5-R21-U0-INTEGRAL-CLOSED-FORM.md` §1 `[T]`，单 site）：

$$I(A,B)=\int_{\mathrm{SU}(2)}dU\,e^{\beta\cdot\frac12\mathrm{tr}(UAU^{-1}B)}=e^{\beta c_Ac_B}\frac{\sinh(\beta s_As_B)}{\beta s_As_B},\qquad c_X=\tfrac12\mathrm{tr}X,\ s_X=\sqrt{1-c_X^2}.$$

`docs/FORK5-R21-U0-INTEGRAL-CLOSED-FORM.md` §3 `[T]`：**树形**空间格点上 `K=\prod_x\mathcal K(W_x,V_x)` 完全解析；**有环**格点（含 `(2,2,1)`、含 4D 的一切 `L\ge2` 且 `d_s\ge2`）需**多矩阵 IZ**，其闭式为 **`[U]`**（无已知闭式）。**⇒ 本文件的结论一律不依赖 site-乘积；只用引理 1.1（`K>0`）与引理 1.2（`\log K` 的广延值域）。**

---

## §3 `\lambda=1` 的刚性定理：成立、`[T]`、**且是空句**

### 定理 3.1（`[T]`）

$$\boxed{\ (I-T)\psi=0,\ \ \psi\in\Omega^{\perp}\ \Longrightarrow\ \psi=0\ }$$

**证明**：`T` 自伴、`T\succeq0`、`T\Omega=\Omega`、`\Omega>0`，且 `T` 是正核算子（引理 1.1）⇒ Krein–Rutman：`\lambda_0=1=\|T\|` **单重**、本征空间 `=\mathbb C\Omega`。故 `\psi\in\Omega^{\perp}` 且 `T\psi=\psi` ⇒ `\psi=0`。∎

对应到谱测度：`\nu(\{0\})=0`。**但这不是 C-2**（`docs/AUDIT-C2-r33.md` §4-C1 `[T]`：`\nu^{(N)}=\sum_{n\le N}2^{-n}\delta_{2^{-n}}` 也满足 `\nu(\{0\})=0` 且无隙）。

### 定理 3.2（`[T]`：正性只能给"变号/不变号"的二分）

设 `T\psi=\lambda\psi`、`\lambda\neq1`、`\psi\neq0`。则 `\langle\Omega,\psi\rangle_{\mu_0}=0`（自伴、`T\Omega=\Omega`）；因 `\Omega>0` 逐点，**`\psi` 必变号**。
反之，**Collatz–Wielandt**：令 `A:=M_f^{2}K`（即 (2.3) 的算子形式 `A\varphi=\lambda\varphi`；`A=M_fTM_f^{-1}` 与 `T` 相似）。`A\ge0` 逐点（`M_f>0`、`K>0`）。若 `A\chi=\mu\chi` 且 `\chi\ge0`、`\chi\not\equiv0`，则 `\mu=\rho(A)`。**故非负本征向量只能对应 Perron 值。**

**⇒ 正性/比较原理能拿到的"刚性"全部内容 = 「`\lambda=1\iff\psi` 不变号」。它不含 `1-\lambda` 的任何定量信息。**

### 推论 3.3（`[T]`：定理 3.1 在无隙模型上逐字成立）

无质量自由场（`M_f\equiv1`、`K`=环面热核，严格正）：定理 3.1 逐字成立（`\lambda=1` 只有常数），而 `\lambda_2=e^{-\omega(2\pi/L)}\to1`（`\omega(k)=2\sum_i(1-\cos k_i)`）。`M6`（谐振子⊗自由模，`docs/AUDIT-NEWMECH-ACID-TEST.md` §8.4）同理：`t_Q=0`。
**⇒ "零模必为零"（`\lambda=1` 版）是无隙理论也满足的句子，不含 C-2 的信息。**

---

## §4 比较原理 / 唯一延拓**依赖的离散结构条件**，与它在 4D 核上的值

### 4.1 两个比较机制，失效点不同

| 机制 | 离散结构条件 | 结论 | 在本模型上失效于 |
|---|---|---|---|
| **(D) Doeblin 逐点小化** | `\exists\delta>0,\nu:\ p\ge\delta`（核在**全乘积空间**的一致下界） | `\lambda_2\le1-\delta`（`P=\delta\Pi+(1-\delta)Q`，`Q` 为 Markov 核） | `\delta=\inf p`；`p` 含因子 `M_f(U)M_f(V)`（值域宽 `e^{-6\beta_sL^3}`）与 `1/[\Omega(U)\Omega(V)]` ⇒ **给不出 `L`-一致正下界**；块版胶合已判死（`docs/NEWMECH-6-BLOCK-DOEBLIN-AND-OS-GLUE.md` §2.3 `[T]`）。**本文件不依赖此格的定量值。** |
| **(H) Birkhoff–Hilbert 射影直径** | `(SC)_\Delta`（见 §4.2） | `\lambda_2\le\tanh(\Delta/4)`（`docs/NEWMECH-1-BIRKHOFF.md` 定理 1.1 `[T]`） | **核**：`\Delta(K)\le 6\beta_tL^3` 但**不 `L`-一致**（定理 4.1） |

**`[T]` 关键对照**：`M_f`、`\Omega` 在 (2.2) 的射影比里**成对抵消**：

$$\Delta(p)=\sup_{U,U',V,V'}\Big|\log\frac{p(U,V)p(U',V')}{p(U,V')p(U',V)}\Big|=\sup\Big|\log\frac{K(U,V)K(U',V')}{K(U,V')K(U',V)}\Big|=:\Delta(K).$$

**⇒ 机制 (H) 是**只关于 `K`** 的陈述；机制 (D) 的失效则恰恰在**权**上。两者**不是**同一件事，不能互相替代。**

### 4.2 离散结构条件（逐字）

$$\boxed{\ \textbf{(SC)}_\Delta:\qquad \exists\,\Delta_*<\infty\ \ (\text{与 }L\text{ 无关})\quad\text{s.t.}\quad
\sup_{U,U',V,V'}\Big|\log\frac{K(U,V)K(U',V')}{K(U,V')K(U',V)}\Big|\ \le\ \Delta_*.\ }$$

**为什么必须是这一条**：(H) 的桥（`[T]`）只吃 `\Delta<\infty`；而 `\Delta<\infty` 的离散含义是——**核的对数是"可加分离"的**：`\log K(U,V)=a(U)+b(V)+(\text{有界余项})`。`(SC)_\Delta` 正是"余项一致有界"。
**它替换了什么**：连续 UCP/Carleman 要的三件是（i）算子**局部**（有限程、系数有界）、（ii）权函数可分层、（iii）图几何受控。在本方程上（i）（iii）**自动成立但无用**（引理 1.1：核全支撑⇒图是**完全图**，任何两点都是邻居）；真正承担"局部性"角色的是 `(SC)_\Delta`——**四点差的一致有界**。**它不要求 `K` 局部，只要求 `\log K` 的四点差抵消。**

### 4.3 定理 4.1（`[T]`）：`(SC)_\Delta` 的值

$$\boxed{\ \Delta(K)\ \le\ 2\,\big(\max\log K-\min\log K\big)\ \le\ 2\,\beta_t\,d_sL^{d_s}\ =\ 6\beta_tL^3\ }$$

**证明**：由引理 1.2，`\log K\in[-\beta_td_sL^{d_s},0]`；对任意四点，`|a+b-c-d|\le|a-c|+|b-d|\le2\cdot(\text{值域长度})`。∎

**⇒ `(SC)_\Delta` 在 4D Wilson 核上**未建立**：它要求右端与 `L` 无关，而唯一可用的上界 `6\beta_tL^3\to\infty`。**注意：这不等于 `(SC)_\Delta` 为假** —— 真值 `\Delta(K)` 可能远小于此上界；但把它改进到 `O(1)` 的唯一途径是 §4.5 的跨 site 抵消，而那正是缺件。

### 4.4 定理 4.2（`[T]`）：Birkhoff 路线在本模型上的**定量输出**

$$\boxed{\ \lambda_2(P)\ \le\ \tanh\!\big(\tfrac32\beta_tL^3\big)\qquad\Longrightarrow\qquad
1-\lambda_2(P)\ \ge\ 1-\tanh\!\big(\tfrac32\beta_tL^3\big)\ =\ \frac{2e^{-3\beta_tL^3}}{1+e^{-3\beta_tL^3}}\ }$$

即这条路线能给出的 `1-\lambda_2` 下界是 `e^{-\Theta(\beta_tL^3)}`。**对 C-2（要 `L`-无关的 `m>0`）零内容。**

**`[T]` 独立第二理由（即便 `(SC)_\Delta` 侥幸成立也不够）**：(H) 给的是**全谱**隙 `\theta^*_{\rm full}=1-\lambda_2(P)^2`。① `docs/ASSEMBLY-SIX-RING.md` §5 的 F3 `[T]`：全谱形式"只给 `\Rightarrow`，反例族 `\lambda_a=1-\epsilon` 使 `\theta^*_{\rm full}\to0`"；② `docs/CF12-TORON-GAPLESS-DIRECTION.md` §3 `[T]`（`-\log\lambda_2(T)` 被 toron 压到零）与 `docs/CF13-C2-MUST-USE-CORRELATORS.md` §2 `[T]`（C-2 只读关联、不读谱）⇒ **全谱隙不是 C-2 的充分形式**，靶只能取通道形式 `\theta^*_Q`。

### 4.5 失效点锁死（一句话，可核）

> **非局部项** = `\log K(U,V)=\sum_{x\in\Lambda_s}\log\mathcal K\big(W_x(U,V),V_x(U,V)\big)` 的**求和**（`docs/CF5-LN-KCAL-ASYMPTOTIC.md` §3 `[T]`：`\log K\approx\beta_t\sum_x\sqrt{W_x^2+V_x^2}+O(L^4\log\beta_t)`，**逐点正**）。
> **缺的符号** = 每个 site 的四点差
> $$\eta_x:=\log\mathcal K_x(U,V)+\log\mathcal K_x(U',V')-\log\mathcal K_x(U,V')-\log\mathcal K_x(U',V)$$
> 的**跨 site 抵消**。`\log\mathcal K\ge0` 且 `\approx\beta_t\sqrt{W^2+V^2}` **逐点同号**（`docs/CF5-LN-KCAL-ASYMPTOTIC.md` §2 `[T]`）⇒ `\eta_x` 无任何已知定号 ⇒ 定理 4.1 是按"值域"给的上界；把它改进到 `O(1)` 的**唯一**途径就是这一条抵消。

### 4.6 UCP 这一支：为什么它在**本方程**上没有可用前提（`[T]`）

- **UCP 需要什么**：`docs/REFS-FOURINPUT.md` §1.1——离散 UCP 的已证对象是**局域** Schrödinger/图 Laplacian（arXiv:1906.04350、2608.11602）；且 arXiv:2202.02724 明确**分数阶离散 Laplacian 一般无 UCP** ⇒ "格点 ⇒ 自动 UCP"是错的。
- **本方程给不出这个前提**：`(2.1)` 是**第二类**积分方程、核**全支撑**（引理 1.1）⇒ 算子图是**完全图**，"零点逐层传播"没有意义；Carleman 权无法把 `(K\varphi)(U)` 局部化（`K(U,\cdot)\ge e^{-2\beta_td_sL^{d_s}}>0` 处处为正，无衰减尾可按）。
- **更强的一条（`[T]`）**：在"正核"类里 UCP **不可能**由正性推出——`\beta_t=0` 时 `K_+\equiv1` 是**秩 1**，其核空间 `\{\varphi:\int\varphi=0\}` 是**余一维**的。"正核 ⇒ 单射"为假。
- ⇒ UCP 必须从 `\mathcal K` 的具体结构（多矩阵 IZ，`[U]`）证；语料与 `docs/REFS-FOURINPUT.md` §1.1 的类 1 判定均无此定理。

---

## §5 四模型酸测（单列一节；两版分开）

**协议**（`docs/AUDIT-NEWMECH-ACID-TEST.md` §2）：三态 `判据失败 / N/A / 判据通过`；**`N/A` 不得记为"过"**；free/M6 **必须失败**。

### 表 A：`\lambda=1` 刚性（"零模必为零"，定理 3.1）

| 模型 | 定理 3.1 是否成立 | 该模型是否有隙 | 判定 |
|---|---|---|---|
| 无质量自由场 `T^3_L` | **成立**（`M_f\equiv1`、`K`=热核严格正） | 无（`\lambda_2\to1`） | **判据失败**（在本该失败处成立 ⇒ 空句） |
| M6（谐振子⊗自由模） | `N/A`（自由因子非紧、`T` 非迹类） | 无（`t_Q=0`） | **N/A**（不得记过；"必须失败"未达成） |
| 2D YM | 成立（`M_f\equiv1`、`K` 严格正） | 有（`t_1=3g^2/8`） | 判据通过（**但同一句在 free 上也成立 ⇒ 判别力 0**） |
| 单 plaquette | 成立（`K\equiv1`、`T` 秩 1、`\lambda=1` 单重） | 无标度 | **N/A** |

**表 A 判：`\lambda=1` 刚性版不过酸测**（free 格失败）。

### 表 B：Birkhoff 定量刚性（`(SC)_\Delta`，定理 4.1/4.2）

| 模型 | `\Delta` 的值 | 给出 `L`-一致隙？ | 判定 |
|---|---|---|---|
| 无质量自由场 `T^3_L` | 紧环面版：热核 `\log p` 的四点差 `\asymp L^2`（对数核近似二次型 `(x-x')\cdot(y-y')`）；非紧版：`\Delta=\infty` | **否**（最好也只给 `e^{-cL^2}`） | **失败 ✓**（正确不产假隙） |
| M6 | `\Delta=\infty`（非紧 ⇒ `docs/NEWMECH-1-BIRKHOFF.md` §5 注 5.1） | 否 | **N/A**（机制不适用，不计分） |
| 2D YM | `\Delta\le8\beta`（`docs/NEWMECH-1-BIRKHOFF.md` §5.1 `[T]`） | **是**（`\lambda\ge1-\tanh(2\beta)`） | **判据通过 ✓** |
| 单 plaquette | `\Delta=0`（核秩 1） | —（`\lambda_2=0`） | **N/A**（无标度） |
| **4D SU(2)（靶）** | `\Delta\le6\beta_tL^3`（定理 4.1） | **否**（定理 4.2：`e^{-\Theta(L^3)}`） | 靶上**定量死** |

**表 B 判：Birkhoff 版**过**酸测（free/M6 不给 `L`-一致隙，2D 给），但在**靶本身**上定量死。⇒ **酸测通过 ≠ 可用**；这条正好是 `docs/ASSEMBLY-SIX-RING.md` §5「四格对三写法同判 ⇒ 过酸测不验证 F3」的同一现象。

---

## §6 状态、登记、检索、依赖

### 6.1 判级

| 件 | 判 | 位置 |
|---|---|---|
| `K(U,V)>0` 无条件（引理 1.1） | **`[T]`** | §1 |
| `\log K\in[-\beta_td_sL^{d_s},0]`（引理 1.2，Jensen） | **`[T]`** | §1 |
| `-\log T=-2\log M_f-\log K` **不是**恒等式；`M_f^{-1}TM_f^{-1}=K` 是 | **`[T]`**（引 `FORK4-R112` §2 + (2.0)） | §2.1 |
| 零模方程 (2.1)/(2.2)/(2.3) 的显式形式 | **`[T]`** | §2.2–2.3 |
| `(I-T)\psi=0,\psi\in\Omega^\perp\Rightarrow\psi=0`（定理 3.1） | **`[T]`**（PF；**空句**，见推论 3.3） | §3 |
| 非 Perron 本征函数必变号（定理 3.2） | **`[T]`** | §3 |
| `\Delta(p)=\Delta(K)`（权抵消） | **`[T]`** | §4.1 |
| `(SC)_\Delta` 是 Birkhoff 要的离散结构条件 | **`[T]`**（陈述层） | §4.2 |
| `\Delta(K)\le6\beta_tL^3` ⇒ `1-\lambda_2\ge2e^{-3\beta_tL^3}(1+o(1))` | **`[T]`** | §4.3–4.4 |
| `(SC)_\Delta` 在 4D 核上**未建立**（唯一上界 `6\beta_tL^3` 发散） | **`[T]`** | §4.3 |
| UCP 的离散前提在本方程上不存在 | **`[T]`** | §4.6 |
| 四模型读数（表 A/表 B） | **`[T]`** | §5 |
| **C-2 全 `\beta`** | **`[U]`（未变）** | — |

### 6.2 登记

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-C2RIGID-1** | `(I-T)\psi=0` 的显式离散形式 = (2.1)（`\varphi=M_f\psi`）；一般 `\lambda` = (2.3)；`P`-形式 = (2.2)。**不得**用 `-\log T=-2\log M_f-\log K` 推（非恒等） | `[T]`（§2） |
| **V-C2RIGID-2** | `\lambda=1` 刚性（定理 3.1）**成立但为真空**：free 场逐字满足而 free 无隙 ⇒ 不含 C-2 信息 | `[T]`（§3） |
| **V-C2RIGID-3** | 比较原理的离散结构条件 = `(SC)_\Delta`（对数核四点差的一致有界 = 有限射影直径）；**不是**系数正性，**不是**图连通性 | `[T]`（§4.2） |
| **V-C2RIGID-4** | `\Delta(K)\le2d_sL^{d_s}\beta_t=6\beta_tL^3` ⇒ Birkhoff 输出 `1-\lambda_2\ge2e^{-\beta_td_sL^{d_s}}(1+o(1))` ⇒ **`L`-一致零内容** | `[T]`（§4.3–4.4） |
| **V-C2RIGID-5** | **失效点**：非局部项 = `\log K=\sum_x\log\mathcal K_x` 的求和；缺的符号 = 逐 site 四点差 `\eta_x` 的跨 site 抵消（`\log\mathcal K\ge0` 逐点同号 ⇒ 无抵消） | `[T]`（§4.5） |
| **V-C2RIGID-6** | 离散 UCP 在本方程上无前提：核全支撑 ⇒ 完全图；`\beta_t=0` 时 `K` 秩 1、核空间余一维 ⇒ 正性不能给单射 | `[T]`（§4.6） |

### 6.3 检索执行核验（`AGENTS.md` §1）

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `read` | `docs/INDEX-CANONICAL.md`（全文 830 行） | OK | — |
| 2 | `grep` | `Itzykson` @ `docs/*.md` | OK | 8 |
| 3 | `grep` | `M_f\s*K\s*M_f|M_fKM_f|T=M_f` @ `docs/*.md` | OK | 466（已抽查 250） |
| 4 | `grep` | `^#{1,3} ` @ `docs/CF430-…md`、`docs/ASSEMBLY-SIX-RING.md`、`docs/CF404-…md` | OK | 9 / 6 / 11 |
| 5 | `grep` | `C2RIGID|C2-RIGID|刚性` @ `docs/*.md` | OK | 16（**无** `C2RIGID-*` 文件，本文件为新建） |
| 6 | `grep` | `极值原理|比较原理|maximum principle` @ `docs/*.md` | OK | 8 |
| 7 | `grep` | `\bM6\b` @ `docs/*.md` | OK | 165 |
| 8 | `read` | `docs/FORK4-R112-…md`（全文 110 行） | OK | — |
| 9 | `read` | `docs/GAP-VAR-16-FOUR-INPUT-CLASSES.md`（全文 105 行） | OK | — |
| 10 | `read` | `docs/REFS-FOURINPUT.md`（前 120 行，含 §1.1） | OK | — |
| 11 | `read` | `docs/NEWMECH-1-BIRKHOFF.md`（全文 157 行） | OK | — |
| 12 | `read` | `docs/NEWMECH-6-BLOCK-DOEBLIN-AND-OS-GLUE.md`（全文 121 行） | OK | — |
| 13 | `read` | `docs/FORK5-R21-U0-INTEGRAL-CLOSED-FORM.md`（全文 54 行）、`docs/CF5-LN-KCAL-ASYMPTOTIC.md`（全文 60 行） | OK | — |
| 14 | `grep` | `4-C1|无原子|ν\(\{0\}\)` @ `docs/AUDIT-C2-r33.md` | OK | 10 |

**`TOOL-FAIL`：0。** 撤回台账已核：`docs/INDEX-CANONICAL.md` §3（1–31 条）与 §8.2（R1–R12）**均未**涉及本文件引用的任何条目（`CF404` §1、`CF430` §1/§4、`ASSEMBLY` §1/§5、`NEWMECH-1` 定理 1.1/§3.2/§5.1、`NEWMECH-6` §2.3、`FORK5-R21` §1/§3、`CF5` §2/§3、`FORK4-R112` §2、`REFS-FOURINPUT` §1.1）。

### 6.4 依赖声明与边界

- **未引入已排除类**：本文件不用矩型/求和规则（`CF430` 定理 4.2 —— 且 §3 的讨论恰好**确认**了它：`\lambda=1` 刚性属"点信息"、非矩）、不用 FKG/Chebyshev、不用 Holley–Stroock、不用区域/单点条件 Poincaré、不用 `e^{24\beta}`、不用 Polchinski、不用 `W_2` 点态/a.e.。§4 用的**唯一**外部工具是 Birkhoff–Hilbert 桥（`docs/NEWMECH-1-BIRKHOFF.md` 定理 1.1，`[T]`，其输入类"严格正核 + 有限射影直径"不在任何排除表内）。
- **不重启已停的线**：`docs/NEWMECH-1-BIRKHOFF.md` §2.4 `[T]` 已按 D1 形状裁决停止在 Birkhoff 线上投入；本文件**不重启**该线，只把它的 `[T]` 桥与 `\Delta` 的显式值**当作比较原理的定量刻度**使用（用途相反：测量失效点，不是当机制）。
- **不碰 C-3b、不碰装配**；C-2 等级、六环、靶定义均未变。
- **`position-current.html` 由装配线维护**（`CLAUDE.md` §6.1.4），本文件不写；`AGENTS.md` §6 的触发条件（等级/靶定义/洞）本轮**未触发**（C-2 仍 `[U]`），路线级死亡已登记于 V-C2RIGID-5，供装配线下轮取用。
- **无数值作业**（本轮零 `pwsh` 计算；§5 表 B 的 free 场 `\Delta\asymp L^2` 是解析读数，不是实测）。若 `辅助证明bot1` 要做，唯一值得的数是：在 `Z_2` 或 `SU(2)` 的 `(2,1,1)` 台上核 `\Delta(K)` 与 `6\beta_tL^3` 的比值（验证上界不松），**不是**算谱。
- **下一手（Y）**：把 `\eta_x` 的跨 site 抵消写成一条可核不等式（`\sum_{x\in\Lambda_s}\eta_x=O(1)`）。它若成立 ⇒ `(SC)_\Delta` ⇒ 全谱 `L`-一致隙（**仍不是 C-2**，见 §4.4 第二理由）；若证不出（§4.5：`\log\mathcal K\ge0` 逐点同号，`\eta_x` 无定号）⇒ 比较/刚性这一机制在 C-2 上关闭，剩余靶就是 `\nu([0,m])=0` 本体。

$$\boxed{\ \textbf{C-2 仍 }[U];\quad \textbf{本轮净增}:\ \text{刚性路线的失效点被定量锁死（}e^{-\Theta(\beta_tL^3)}\text{）};\quad \textbf{无新 }[T]\text{ 大定理}.\ }$$
