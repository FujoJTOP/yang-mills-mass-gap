# C-2 形状 (i) · 第 2 轮：两点预解式 `R₁₂(z)` 的闭式自洽方程与 `(SDC₂*)` 可解性

> goal `goal-77d839a8` · C 链第 55 轮（形状 (i) 第 2 轮）· 2026-11-29
> 状态: **`[T]`**（§1 定义与闭式方程、§2 `(SDC₂*)` 的精确形式、§3 主定理及其完整证明、§4 强度判定、§5 四模型酸测）· **`[U]`**（`(SDC₂*)` 本体 = C-2 本体，未证）
> 前置: `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/AUDIT-THREEFORM-r1.md` §2.1/§3-F1/F2/F3/§9.2、`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1.2/§1.3/§2、`docs/NEWMECH-12-SD-CONTRACTION.md` §3、`docs/NEWMECH-11-ONE-SIDED-DEFECT-GAS.md` §2、`docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md` §2、`docs/C2R-R2-TAIL-STURM-BRIDGE.md` §1、`docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1/§23.4、`docs/INDEX-CANONICAL.md` §3（撤回台账已逐条核，无引用）
> 若本文件推翻了某结论: **修正显示式** `docs/NEWMECH-12-SD-CONTRACTION.md` §3.2 的 `\mathcal C_2=\|(1-T)T^{(t-1)/2}Q\|^2`——4D 正确对象是 `\|(1-P)P^{(t-1)/2}Q_c\|_\nu^2`（按 `docs/AUDIT-THREEFORM-r1.md` §3-F2 与 V-GAPVAR-1）；**钉死** `K_c(0)=\chi_{zm}\le\chi_L` 而非 `=\chi_L`（同文件 §9.2）。不改任何 C-2 判级，不改他人文件。

---

## §0 交付（四件）

1. **定义钉死（`[T]`）**：物理向量 `Q_c=\Pi Q`（零动量、`\Pi=1-|\mathbf 1\rangle\langle\mathbf 1|_\nu`），
   $$K_c(t):=\langle Q_c,P^tQ_c\rangle_\nu=\|P^{t/2}Q_c\|_\nu^2=\sum_{n\ge1}w_n\lambda_n^t,\qquad K_c(0)=\chi_{zm}\le\chi_L:=\|\Gamma_L\|_{2\to2};$$
   能量变量 `E_n=-\ln\lambda_n`、`t_Q:=\inf\operatorname{supp}\nu_Q`（`\nu_Q=\sum_nw_n\delta_{E_n}`）；两点预解式
   $$R_{12}(z):=\int\frac{d\nu_Q(E)}{z-E}=\sum_{n\ge1}\frac{w_n}{z-E_n},\qquad z\in\mathbb C\setminus\operatorname{supp}\nu_Q,\qquad R_{12}(z)=\frac{\chi_{zm}}{z}+O(|z|^{-2}).$$
   下标 `12` 只表示固定的空间取向块 `(1,2)`（`CF430` §2 引理 2.1 的 `\Gamma^{(12)}`），不是第二个变量。
2. **闭式自洽方程（定理 1，`[T]`）**：
   $$R_{12}(z)=\frac{\chi_{zm}}{z-a_0-\dfrac{b_1^2}{z-a_1-\dfrac{b_2^2}{z-a_2-\cdots}}},\qquad\text{等价地 } r(z):=\frac{R_{12}(z)}{\chi_{zm}}=\frac{1}{z-\Sigma(z)},\ \ \Sigma(z)=a_0+\big\langle w,(z-H_Q)^{-1}w\big\rangle,$$
   其中 `(a_n,b_n)` 是 `\widehat\nu_Q:=\nu_Q/\chi_{zm}` 的 Jacobi（Lanczos）系数；极点集 `=\operatorname{supp}\nu_Q`，最小极点 `=t_Q`；C-2 `\iff` 该连分式在 `|z|<m` 内无极点且局部一致收敛（`[T]`，`CF430` 定理 4.1 + 标准预解收敛）。
3. **主定理（定理 2，`[T]`，完整证明在 §3）**：对任意 `c>0`，
   $$\textbf{(SDC}_2^*)_c\ \Longleftrightarrow\ t_Q\ \ge\ \operatorname{arcosh}\Big(1+\frac c2\Big)\ \Longleftrightarrow\ \operatorname{supp}\nu_Q\subset\Big[\operatorname{arcosh}\big(1+\tfrac c2\big),\infty\Big),$$
   且此时 `R_{12}` 在 `|z|<\operatorname{arcosh}(1+c/2)` 内全纯、`K_c(t)\le\chi_{zm}e^{-t\operatorname{arcosh}(1+c/2)}`。等价地 `s_*:=e^{-t_Q}=\max\operatorname{supp}\widehat\nu_s` 满足
   $$s_*(c)=1+\frac c2-\frac12\sqrt{c^2+4c},\qquad c=\frac{(1-s_*)^2}{s_*}.$$
   **链条无缺步**；缺的是 `(SDC₂*)` 这条输入本身（逐字在 §3.4）。
4. **强度判定（§4，`[T]`）**：`(SDC₂*)` 与 C-2 **精确等价**（常数互逆，非"更强/更弱"）；只有**有限 `t` 截断**严格更弱（反例 = `CF430` 尖锐例）。⇒ **形状 (i) = C-2 本体**，不是更弱的输入；其全部价值是把靶写成方向对齐的 Dirichlet 型 `\mathcal C_2(t)=\|(1-P)P^{(t-1)/2}Q_c\|_\nu^2`。

---

## §1 两点预解式 `R₁₂(z)` 与闭式方程

### §1.1 对象、归一化、`\chi_L` 口径

**`[T]` 设定（逐字承 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1 与 `docs/AUDIT-THREEFORM-r1.md` §2.1）.** `T=M_fKM_f` 于 `L^2(\mu_0)` 自伴、`0\preceq T\preceq1`、`T\Omega=\Omega`（`\Omega>0`，PF）、`\|\Omega\|_{\mu_0}=1`；`P=\Omega^{-1}T\Omega` 于 `L^2(\nu)`（`\nu=\Omega^2\mu_0`）unital、保正、`\nu`-自伴、`\operatorname{spec}(P)=\operatorname{spec}(T)\subset[0,1]`。

**`[T]` 对象.** 固定空间取向块 `(1,2)`、零空间动量、单个时间片：
$$Q:=L_s^{-3/2}\sum_{\vec y\in T^3_L}q_{P_{12}(\,\cdot\,,\vec y)},\qquad Q_c:=\Pi Q=Q-E_\nu[Q],\qquad \Pi=1-|\mathbf 1\rangle\langle\mathbf 1|_\nu .$$
（`Q` 的归一化只差一个与 `t` 无关的正常数因子；本文件取 `L_s^{-3/2}` 使下式第二等号成立。）

**`[T]` 引理 1.1（物理协方差 = 单车向量矩阵元）.** 对一切 `t\ge0`，
$$K_c(t):=\sum_{\vec y}\operatorname{Cov}_\mu\big(q_{P_{12}(0,\vec 0)},q_{P_{12}(t,\vec y)}\big)=\langle Q_c,P^tQ_c\rangle_\nu=\|P^{t/2}Q_c\|_\nu^2=\sum_{n\ge1}w_n\lambda_n^t,$$
其中 `w_n=\|\Pi_nQ_c\|_\nu^2\ge0`、`\Pi_n` 为 `P` 在 `\lambda_n` 上的本征投影、`\lambda_n=e^{-E_n}\in[0,1)`。
**证明.** OS 表示 `\operatorname{Cov}_\mu(f_0,g_t)=\langle\Omega,\hat f\,T^t(\hat g\Omega)\rangle_{\mu_0}-\langle f\rangle_\nu\langle g\rangle_\nu`（`CF430` §1）；取 `\hat f=\hat g=Q`，用 `T^t=\Omega P^t\Omega^{-1}` 与 `d\nu=\Omega^2d\mu_0` 得 `\langle Q,P^tQ\rangle_\nu-\langle Q\rangle_\nu^2`；`P` 自伴、`P\succeq0` 给范数平方表示。`w_n` 由谱定理。∎

**`[T]` 归一化口径（与 `docs/AUDIT-THREEFORM-r1.md` §9.2 一致）.** `K_c(0)=\operatorname{Var}_\nu(Q)=\sum_{\vec y}\operatorname{Cov}_\mu(q_{P_{12}(0,\vec 0)},q_{P_{12}(0,\vec y)})=:\chi_{zm}`。这里 `\chi_{zm}` 是**取向块 `(1,2)` 的零动量易感率**（不是 12 个 plaquette 的平均，也不是 `\operatorname{Var}(q_P)`）；不同取向的 `\chi_{zm}` 可以差很多（数值口径见本轮群记录），C-2 固定 `(1,2)`。由 `K_c(t)\ge0` 与单取向块求和规则（`CF430` 引理 2.1）
$$\chi_{zm}=K_c(0)\ \le\ \sum_{t\ge0}K_c(t)\ \le\ \chi_L:=\|\Gamma_L\|_{2\to2}\ \le\ 1 .$$
**⇒ 定义处必须用 `\chi_{zm}`，不是 `\chi_L`。** 若用 `\chi_L` 作前因子，(D) 右端的函数值被乘 `\chi_L/\chi_{zm}\ge1`（极点集与 `t_Q` 不变，但 `R_{12}(z)\sim\chi_{zm}/z` 的归一化错）。`\chi_{zm}\le\chi_L` 是 `[T]`（不等式）；`\chi_{zm}<\chi_L` 的数值见证是 `[C]`（`CF430` §6：`\beta=0.3` 时 `0.2486` vs `0.4007`）。

**`[T]` 有限性.** 物理核 `F>0` ⇒ `T>0`（PF、唯一真空；本轮群内存记录，`research/cf/_C2_mbeta_scan.py` 口径）⇒ `\lambda_n>0`、`E_n=-\ln\lambda_n<\infty`、`\nu_Q` 为 `[0,E_{\max}]` 上有限正测度。若不做 `T>0` 假设，把 `\lambda=0` 的原子从 `\nu_Q` 剔去（只改 `K_c(0)` 的归一化，不改 `t_Q` 与 C-2）。

### §1.2 定义：两点预解式

**`[T]` 定义 1.1.** 令 `\nu_Q:=\sum_{n\ge1}w_n\delta_{E_n}`（能量变量）、`t_Q:=\inf\operatorname{supp}\nu_Q\ge0`、`\chi_{zm}=\nu_Q(\mathbb R)=K_c(0)`。对 `z\in\mathbb C\setminus\operatorname{supp}\nu_Q` 定义
$$R_{12}(z):=\int_{\operatorname{supp}\nu_Q}\frac{d\nu_Q(E)}{z-E}=\sum_{n\ge1}\frac{w_n}{z-E_n}.$$
**点/通道**：`12` = 固定取向块；零空间动量；两点 = 时间方向两点函数。**`z` 变量** = 复能量（极点 `E_n`），不是 `\beta`、不是 `\lambda`。**归一化**：`R_{12}(z)=\chi_{zm}/z+O(|z|^{-2})`。

**`[T]` 注 1.2（与 `\lambda`-变量预解式的关系）.** `r_\lambda(w):=\langle Q_c,(w-P)^{-1}Q_c\rangle_\nu=\int d\nu_Q(\lambda)/(w-\lambda)`，`\nu_Q(\lambda)=\sum w_n\delta_{\lambda_n}`。`R_{12}` 是其在 `\lambda=e^{-E}` 下的推前；`t_Q=-\ln\mu_Q`、`\mu_Q:=\max\operatorname{supp}\nu_Q(\lambda)`。两者极点集互相决定，但自变量变换 `z=-\ln\lambda` 是非线性的，**不是** Möbius 变换。

### §1.3 闭式自洽方程（定理 1，`[T]`）

**`[T]` 定理 1.1（Feshbach 恒等式）.** 在 `L^2(\nu_Q)` 上取乘法算子 `H:E\mapsto E`、循环向量 `\mathbf 1`、`e=\mathbf 1`，`P_e=|\mathbf 1\rangle\langle\mathbf 1|`、`Q_e=1-P_e`、`h_0=\langle\mathbf 1,H\mathbf 1\rangle_{\nu_Q}=M_1/\chi_{zm}`、`w=Q_eH\mathbf 1`、`H_Q=Q_eHQ_e`。则对 `|z|>\|H\|`（其后解析延拓）
$$r(z):=\frac{R_{12}(z)}{\chi_{zm}}=\frac{1}{z-\Sigma(z)},\qquad \Sigma(z)=h_0+\big\langle w,(z-H_Q)^{-1}w\big\rangle .$$
**证明.** 对 `(z-H)` 作 `e\oplus Q_e` 分块求逆，`(e,e)` 元为 `1/(z-h_0-w^\dagger(z-H_Q)^{-1}w)`。∎

**`[T]` 定理 1.2（递归 = 连分式）.** 记 `b_1=\|w\|`、`e_1=w/b_1`（`b_1=0` 时连分式终止）、`H_1=Q_eHQ_e|_{Q_e\mathcal H}`，对 `(H_1,e_1)` 重复定理 1.1；逐层代入得
$$\boxed{\ R_{12}(z)=\frac{\chi_{zm}}{z-a_0-\dfrac{b_1^2}{z-a_1-\dfrac{b_2^2}{z-a_2-\cdots}}}\ }\tag{D}$$
其中 `(a_n,b_n)` 是 `\widehat\nu_Q=\nu_Q/\chi_{zm}` 的 Jacobi 系数（`b_0:=0`），由 `H` 与 `\mathbf 1` 的嵌套压缩唯一给出，且与 `\widehat\nu_Q` 互为双射。`a_0=M_1/\chi_{zm}`、`b_1^2=M_2/\chi_{zm}-a_0^2`（`M_k=\int E^kd\nu_Q`）。**闭式性**：未知量只有 `R_{12}` 与 `(a_n,b_n)`，后者由同一个算子唯一生成——无第二个独立未知函数。

**`[T]` 定理 1.3（极点 = 隙方程的根）.** `\operatorname{spec}(H)=\operatorname{supp}\nu_Q`；`R_{12}` 的极点集 `=\operatorname{supp}\nu_Q`，且对实数 `z`，`R_{12}` 在 `z` 有极点 `\iff z=\Sigma(z)`；最小极点 `=\min\operatorname{supp}\nu_Q=t_Q`。
**证明.** `\mathbf 1` 对 `H` 循环 ⇒ 谱测度的支撑 = 压缩算子谱（标准）；`R_{12}` 是 Stieltjes 变换，极点即原子；由定理 1.1，`z-\Sigma(z)=\chi_{zm}/R_{12}(z)`，故 `R_{12}` 的极点 = `z-\Sigma(z)` 的零点。最小的耦合原子即 `t_Q`。∎

**`[T]` 推论 1.4（C-2 的方程形式）.** 固定 `\beta`。C-2（`t_Q>0` 且 `L`-一致）`\iff\operatorname{supp}\nu_Q\subset[m,\infty)`（`m>0`，`L`-无关）`\iff` (D) 在 `|z|<m` 的紧子集上一致收敛到全纯函数、无极点。
**证明.** `CF430` 定理 4.1（区间形式，按 `docs/AUDIT-C2-r33.md` §4-C1 读）给 C-2 `\iff\nu_Q([0,m])=0`；再用定理 1.3；连分式在谱外局部一致收敛（有限截面强预解收敛，标准）。∎

**`[T]` 注 1.5（两种系数系统，勿混）.** (D) 的 `(a_n,b_n)` 是 **E-矩** `M_k=\int E^kd\nu_Q` 的 Jacobi 系数。E-矩是 `s`-矩 `K_c(t)=\int s^td\nu_s`（`s=e^{-E}`）的**非线性**泛函：完整整数序列 `\{K_c(t)\}_{t\in\mathbb N}` 经 `[0,1]` 上的 Hausdorff 矩问题唯一确定 `\nu_s`（从而确定全部 E-矩），但**有限个** `K_c(t)` 不够。由整数时刻直接经 Hankel 行列式可算的是 **`s`-Jacobi 系数** `(a_n^s,b_n^s)`；`docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md` §4 的 `(E)` 与 `docs/C2R-R2-TAIL-STURM-BRIDGE.md` 的尾 Sturm 都是后者。两者都合法，但**不是同一组系数**；本文件的判据 `(SDC₂*)` 只用 `K_c(t)` 本身，不依赖任何 Jacobi 系数。

---

## §2 `(SDC₂*)` 的精确形式

**`[T]` 定义 2.1（逐字承 `docs/NEWMECH-12-SD-CONTRACTION.md` §3.1，量词不改）.**
$$\textbf{(SDC}_2^*)\qquad \forall\beta\in(0,\infty)\ \exists c(\beta)>0\ \forall L\ \forall t\ge1:\quad \mathcal C_2(t):=K_c(t+1)+K_c(t-1)-2K_c(t)\ \ge\ c(\beta)\,K_c(t).$$
（`t\ge1`；`K_c(t)>0` 对一切 `t`，因 `Q_c\perp\mathbf 1` 且 `T>0` 的 PF 谱。）

**`[T]` 引理 2.2（能量表示与正性）.** 承 C-1（`T\succeq0` ⇒ `\lambda_n\ge0`）：
$$\mathcal C_2(t)=\int 2(\cosh E-1)\,e^{-tE}\,d\nu_Q(E),\qquad K_c(t)=\int e^{-tE}\,d\nu_Q(E),$$
且 `\mathcal C_2(t)=\|(1-P)P^{(t-1)/2}Q_c\|_\nu^2\ge0`。
**证明.** `s^{t+1}+s^{t-1}-2s^t=s^{t-1}(1-s)^2`，`s=e^{-E}`；`\|(1-P)P^{(t-1)/2}Q_c\|^2=\sum w_n\lambda_n^{t-1}(1-\lambda_n)^2=\sum w_n\lambda_n^t(1-\lambda_n)^2/\lambda_n`，而 `(1-\lambda)^2/\lambda=2\cosh E-2`。∎

> **`[T]` 对 `NEWMECH-12` 显示式的更正.** 上一条的范数形式是在 `P`/`Q_c`/`\nu` 图下；`docs/NEWMECH-12-SD-CONTRACTION.md` §3.2 写的 `\|(1-T)T^{(t-1)/2}Q\|^2` 是旧（未中心化、μ0-内积）对象，4D 不等价于 `\mathcal C_2(t)`（差 `\Omega` 权；按 V-GAPVAR-1/`AUDIT-THREEFORM-r1` §3-F2）。`(SDC₂*)` 的**不等式本身不变**，变的是它的范数实现。

---

## §3 主定理：`(SDC₂*)` ⇒ (D) 在 `|z|<\operatorname{arcosh}(1+c/2)` 可解

### §3.1 `[T]` 引理 3.1（倾斜均值单调）

**陈述.** 设 `\nu` 为 `[0,\infty)` 上有限正测度、`K(t)=\int e^{-tE}d\nu>0`、`m:=\min\operatorname{supp}\nu\in[0,\infty)`、`\varphi:[0,\infty)\to\mathbb R` 连续、单调不减、`\varphi(m)<\infty`。则
$$t\longmapsto \mathbb E_{\pi_t}[\varphi],\qquad \pi_t\propto e^{-tE}d\nu,$$
在 `t` 上**单调不增**，且 `\lim_{t\to\infty}\mathbb E_{\pi_t}[\varphi]=\varphi(m)`（`E_{\max}<\infty` 时；否则取 `\liminf`）。

**证明.** 对 `t'>t`，
$$\mathbb E_{\pi_{t'}}[\varphi]-\mathbb E_{\pi_t}[\varphi]=\frac{\operatorname{Cov}_{\pi_t}\big(e^{-(t'-t)E},\varphi(E)\big)}{\mathbb E_{\pi_t}[e^{-(t'-t)E}]}\ \le\ 0,$$
因 `E\mapsto e^{-(t'-t)E}` 单调不增、`\varphi` 单调不减，两个反单调函数在正测度下的协方差 `\le0`（Chebyshev 和不等式）。极限：`\pi_t` 的质量集中到 `\operatorname{supp}\nu` 的最小点 `m`（`\varphi` 在 `m` 连续）。∎

### §3.2 `[T]` 定理 2（主定理）

**陈述.** 固定 `\beta,L`，令 `t_Q=\inf\operatorname{supp}\nu_Q`、`\chi_{zm}=K_c(0)\in(0,\infty)`。对任意 `c>0`：
$$\textbf{(i)}\quad \forall t\ge1:\ \mathcal C_2(t)\ \ge\ c\,K_c(t)\ \Longrightarrow\ t_Q\ \ge\ \operatorname{arcosh}\Big(1+\frac c2\Big)=:m_c\ >\ 0;$$
$$\textbf{(ii)}\quad t_Q\ \ge\ m_c\ \Longrightarrow\ \forall t\ge1:\ \mathcal C_2(t)\ \ge\ c\,K_c(t).$$
因此 `(SDC₂*)_c\iff t_Q\ge\operatorname{arcosh}(1+c/2)`；并且 (i) 成立时
$$\operatorname{supp}\nu_Q\subset[m_c,\infty),\qquad R_{12}\ \text{在 }|z|<m_c\ \text{内全纯},\qquad K_c(t)\le\chi_{zm}\,e^{-m_ct}\quad\forall t\ge0 .$$

**证明.**
1. 由引理 2.2，令 `\varphi(E)=2(\cosh E-1)`（`[0,\infty)` 上连续、单调增、`\varphi(0)=0`），则
$$\rho_c(t):=\frac{\mathcal C_2(t)}{K_c(t)}=\mathbb E_{\pi_t}[\varphi],\qquad \pi_t\propto e^{-tE}\nu_Q .$$
由引理 3.1，`\rho_c(t)` 单调不增，故
$$\inf_{t\ge1}\rho_c(t)=\lim_{t\to\infty}\rho_c(t)=\varphi(t_Q)=2(\cosh t_Q-1).$$
2. (i)：`c\le\inf_{t\ge1}\rho_c(t)=2(\cosh t_Q-1)` ⇒ `\cosh t_Q\ge1+c/2` ⇒ `t_Q\ge\operatorname{arcosh}(1+c/2)=m_c`。若 `t_Q=0` 则 `\varphi(0)=0<c`，矛盾。
3. (ii)：`t_Q\ge m_c` ⇒ 对一切 `t\ge1`，`\rho_c(t)\ge\lim=\varphi(t_Q)\ge\varphi(m_c)=c`（`\varphi` 单调增）。
4. (i) 的后果：`\operatorname{supp}\nu_Q\subset[t_Q,\infty)\subset[m_c,\infty)`。对 `|z|<m_c`，`|z-E|\ge m_c-|z|>0` 且 `\int d\nu_Q/(m_c-|z|)=\chi_{zm}/(m_c-|z|)<\infty`，故 `R_{12}` 由含参积分定义且全纯（控制收敛/Weierstrass）。`K_c(t)=\int e^{-tE}d\nu_Q\le e^{-m_ct}\chi_{zm}`。∎

**`[T]` 注 3.2（常数的最优性）.** `t_Q,m_c` 与 `c` 的关系是精确的：`(SDC₂*)` 的**最大**可用常数是 `c_{\max}=2(\cosh t_Q-1)`，且 `\rho_c(t)\ge c_{\max}` 对一切 `t\ge1`（因 `\rho_c` 单调降到 `c_{\max}`）。⇒ `(SDC₂*)` 不是"更弱的一步"，它把 `t_Q` 的**全部信息**编码进一个数 `c`（`[T]`）。

**`[T]` 注 3.3（与审计 `V-NM12-2` 一致）.** 由 `t_Q\ge m_c` 与 `\cosh x\ge1+x^2/2` 得 `t_Q\ge\operatorname{arcosh}(1+c/2)<\sqrt c`；`NEWMECH-12` 原文的 `t_1\ge\sqrt c` 为假（`docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1 已裁 `[T]`），本文件用 `\operatorname{arcosh}`。

### §3.3 `[T]` `s_*` 的推导（`c` 与 `s_*` 的互逆）

令 `s=e^{-E}`、`\widehat\nu_s` 为 `\widehat\nu_Q` 的 `s`-像、`s_*:=\max\operatorname{supp}\widehat\nu_s=e^{-t_Q}`。由定理 2：
$$c=\frac{(1-s_*)^2}{s_*}\quad\Longleftrightarrow\quad s_*^2-(2+c)s_*+1=0\quad\Longleftrightarrow\quad s_*=1+\frac c2\pm\sqrt{\frac{c^2}{4}+c}.$$
取 `(0,1]` 内的根：
$$\boxed{\ s_*(c)=1+\frac c2-\frac12\sqrt{c^2+4c}=e^{-\operatorname{arcosh}(1+c/2)}\ }.$$
**验证.** `(1-s_*)^2/s_*=c` 由 `s_*^2-(2+c)s_*+1=0` 直接代入；`s_*(0^+)=1`、`s_*(\infty)=0^+`，单调降。⇒ `(SDC₂*)_c` 等价于 `\operatorname{supp}\widehat\nu_s\subset[0,s_*(c)]`，即 `docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md` 的 `(E)` **结论**以 `s_0=s_*(c)` 成立。`(E)` 的**系数条件**是另一条充分条件（充分非必要，见 R1 §5 的永久松弛），与 `(SDC₂*)` **互不蕴含**；两条都给出同一类支撑上界，但 `(SDC₂*)` 与 C-2 精确等价，`(E)` 严格强于 C-2。

### §3.4 `[U]` 缺的那条估计（逐字）

链条（定理 1 + 定理 2）**无一步是 `[C]`/`[U]`**；缺的输入就是 `(SDC₂*)` 本体，逐字为：

> `[U]` **`(SDC₂*)`**：`\forall\beta\in(0,\infty)\ \exists c(\beta)>0\ \forall L\ \forall t\ge1:\ K_c^{(L,\beta)}(t+1)+K_c^{(L,\beta)}(t-1)-2K_c^{(L,\beta)}(t)\ \ge\ c(\beta)\,K_c^{(L,\beta)}(t)`。
> 允许 `c` 依赖 `\beta`，**不**允许依赖 `L`；`t\ge1` 无需 `t_0`（`\rho_c` 单调降，`t_0` 可并入常数重标定）。

由 §4，这条估计与 C-2 **精确等价**；因此**不存在"比 C-2 弱、又能接 (D)"的版本**。若只要求有限个 `t`，见 §4.2 的反例。

---

## §4 强度判定：`(SDC₂*)` = C-2

### §4.1 `[T]` 等价定理

**陈述.** 把 `(SDC₂*)` 与 C-2 都理解为带 `L`-一致常数的 `\exists`-命题：
$$\textbf{(SDC}_2^*)\ \Longleftrightarrow\ \textbf{C-2}\qquad(\text{plaquette 通道}).$$
更精确：若 C-2 以 `m(\beta)>0`（`L`-一致）成立，则 `(SDC₂*)` 以 `c(\beta)=2(\cosh m(\beta)-1)>0` 成立；反之若 `(SDC₂*)` 以 `c(\beta)>0` 成立，则 C-2 以 `m(\beta)=\operatorname{arcosh}(1+c(\beta)/2)>0` 成立。两个常数映射互逆。
**证明.** 定理 2 的 (i)(ii) 逐 `L` 成立；`L`-一致性由 `c(\beta)`、`m(\beta)` 不依赖 `L` 传递。`c=2(\cosh m-1)` 与 `m=\operatorname{arcosh}(1+c/2)` 互逆（`c>0\iff m>0`）。∎

**⇒ 判定**：**等价**（不是更强、不是更弱）。⇒ 形状 (i) **就是 C-2 本体**；在 `G1''` 下不能作输入。它的价值只有**形状**：`\mathcal C_2(t)=\|(1-P)P^{(t-1)/2}Q_c\|_\nu^2\ge0` 是方向对齐的 Dirichlet 型（`NEWMECH-12` §3.2 的观察在 4D 修正向量下仍成立），所以"缺的机制"被钉成**沿 `P`-轨道的 Dirichlet 下界**，不是矩型；这与 `CF430` 定理 4.2 不冲突（`(SDC₂*)` 是 `t`-族，不是固定 `p` 的矩界）。

### §4.2 `[T]` 有限 `t` 截断严格更弱（反例）

**陈述.** 对任意固定 `T_0\ge1` 与常数 `c>0`，条件 `\mathcal C_2(T_0)\ge cK_c(T_0)`（**单个** `t`）**不能**推出 C-2；更强地，对任意有限集 `\{1,\dots,T_0\}`，只要对每个 `t` 取 `c_t=\rho_c(t)>0`（若 `m=0` 则 `\rho_c(t)>0` 对每个有限 `t` 仍成立），也**不能**推出 `t_Q>0`。
**反例（`[T]`，`CF430` §4 的尖锐性例）.** 取 `d\nu_Q(E)=\frac{6}{\pi^2}Ee^{-E}dE`（`E\ge0`，总质量 `6/\pi^2`）。则 `K_c(t)=\frac{6}{\pi^2}(1+t)^{-2}`、`t_Q=0`（无隙），但
$$\rho_c(t)=\frac{K_c(t+1)+K_c(t-1)-2K_c(t)}{K_c(t)}\ \sim\ \frac{6}{t^2}\ \xrightarrow[t\to\infty]{}\ 0,$$
且对每个有限 `t` 有 `\rho_c(t)>0`。⇒ 任何**有限 `t`** 的截断都以正 `c` 成立，而 `t_Q=0`；只有 `\forall t`（或 `t\to\infty` 的极限）才排除它。
**证明.** `K_c(t)=6\pi^{-2}(1+t)^{-2}` 由 `\int_0^\infty Ee^{-(1+t)E}dE=(1+t)^{-2}`；差分 `K_c(t+1)+K_c(t-1)-2K_c(t)=6\pi^{-2}[(t+2)^{-2}-2(t+1)^{-2}+t^{-2}]`，`t\to\infty` 时 `\sim36\pi^{-2}t^{-4}`，除以 `K_c(t)` 得 `\sim6t^{-2}\to0`。∎

**⇒ 结论**：`(SDC₂*)` 的 `\forall t`（无 `t_0` 也可）是**本质的**；有限 `t` 的数值核验**只能证伪、不能认证**（与 `docs/C2R-R2-TAIL-STURM-BRIDGE.md` §4 的有限截面假通过同构）。这条也解释了为什么 `(SDC₂*)` 不能被任何**有限个**矩/求和规则蕴含（`CF430` 定理 4.2 的类别边界）。

### §4.3 结论

- `(SDC₂*)` ⟺ C-2：**这条路 = C-2 本体**，不给"更弱的一步"。
- 唯一增量是**形状**：把"无原子/预解式可解"换成"沿 `P`-轨道的 Dirichlet 型一致下界"；这在 `NEWMECH-12` §3.2/§4 的 IBP 桥里是方向对齐的（`\mathcal C_2\ge0`、不撞方向引理），但桥本身仍缺 `[U]`（`(SD\text{-}bridge)`，见 `docs/NEWMECH-12-SD-CONTRACTION.md` §4.3）。
- 因此本轮的正面结论只有**定理 1/2 的精确桥 + 显式常数**；C-2 仍 `[U]`。

---

## §5 四模型酸测（`(SDC₂*)`）

**`[T]` 判据（`docs/AUDIT-NEWMECH-ACID-TEST.md` §2 规则）**：自由场/M6 **必须失败**；2D YM **必须通过**；单 plaquette 无标度 ⇒ `N/A`（不得记"过"）；正控（有质量自由场）**必须通过**。

| 模型 | 精确事实（出处） | `t_Q` | 应给的 `c_{\max}=2(\cosh t_Q-1)` | 判定 |
|---|---|---|---|---|
| 无质量自由场（非紧/环面） | `m=0`（`docs/AUDIT-THREEFORM-r1.md` §6：`t_1=O(1/L)`；`docs/NEWMECH-12-SD-CONTRACTION.md` §3.3 记 `O(1/L^2)`，两记账不影响判定） | `\to0` | `O(t_Q^2)\to0` | **失败 ✓**（任何 `L`-一致 `c>0` 在 free 上为假） |
| M6（谐振子 ⊗ 自由模） | `G''=2\omega>0` 而 `m=0`（`AUDIT` §6） | `0` | `0` | **失败 ✓** |
| 2D YM | `m=3g^2/8>0`、`L`-一致（`AUDIT` §6） | `3g^2/8` | `2(\cosh(3g^2/8)-1)>0` | **判据通过**（4D `a(\beta)` 标度 `N/A`，不计分） |
| 单 plaquette（4 链 1 plaquette） | 条件律与旧构型无关；无标度（`AUDIT` §6） | — | — | `N/A` |
| 正控：有质量自由场 | `m>0`（`AUDIT` §6） | `m` | `2(\cosh m-1)>0` | **通过 ✓** |

**`[T]` 判别力边界（能否区分全通道与通道）.** **不能。** 理由：
1. `(SDC₂*)` 由 `K_c(t)` 定义，而 `K_c` 是 `Q_c` 通道的谱测度——它**只看通道**；若把 `K_c` 换成全谱迹（全通道），判据变成另一个对象。
2. 四模型表里每个模型都**没有**"另一条更轻且与 `Q_c` 解耦的通道"（`AUDIT-THREEFORM` §6：`\theta^*_Q` 与 `\theta^*_{\rm full}` 在四格上同判）⇒ 通道版与全通道版在四模型上给出**相同**判决；`4/4` 过酸测不能验证通道假设 `(V1)`。
3. 要区分必须用**多通道基准**（`docs/AUDIT-THREEFORM-r1.md` §4 Part 3：`\varepsilon=10^{-3}/10^{-6}/10^{-9}` 使 `\theta^*_{\rm full}\to0` 而 `\theta^*_Q` 不动）或结构（`docs/CF12-TORON-GAPLESS-DIRECTION.md` / `docs/CF13-C2-MUST-USE-CORRELATORS.md`：全谱第二点被 toron 压到零，不是物理质量）。`(V1)` 的经验状态是小格点上**失败**（`AUDIT-THREEFORM` §9.3，`[C]`）。

---

## §6 状态、依赖、证据

| 件 | 判 | 位置 |
|---|---|---|
| `Q_c` 物理向量与 `K_c(t)=\|P^{t/2}Q_c\|_\nu^2` | **`[T]`** | §1.1（引 `AUDIT-THREEFORM` §3-F2 / `GAP-VAR-1` 引理 1.1） |
| `K_c(0)=\chi_{zm}\le\chi_L` 口径 | **`[T]`**（不等式；数值见证 `[C]`） | §1.1（`AUDIT-THREEFORM` §9.2） |
| 两点预解式 `R_{12}(z)` 与闭式方程 (D) | **`[T]`** | §1.2–§1.3（定理 1.1/1.2） |
| 极点 = 隙方程根、最小极点 `=t_Q` | **`[T]`** | §1.3（定理 1.3） |
| C-2 `\iff` (D) 在 `|z|<m` 内可解 | **`[T]`** | §1.3（推论 1.4，`CF430` 定理 4.1） |
| `(SDC₂*)_c\iff t_Q\ge\operatorname{arcosh}(1+c/2)` | **`[T]`** | §3.2（定理 2，完整证明） |
| `s_*(c)=1+c/2-\frac12\sqrt{c^2+4c}` | **`[T]`** | §3.3 |
| `(SDC₂*)` ⟺ C-2（`L`-一致） | **`[T]`** | §4.1 |
| 有限 `t` 截断严格更弱 | **`[T]`**（尖锐性例） | §4.2 |
| 四模型酸测 | **`[T]`**（free/M6 失败、2D/正控通过、单 plaquette `N/A`） | §5 |
| 全通道/通道判别 | **`[T]`：四模型不能判别** | §5（边界） |
| `(SDC₂*)` 本体 / C-2 全 `\beta` | **`[U]`**（未变） | §3.4 |

**依赖声明.** `Q_c`/`P`/`\nu`/`K_c` 与 `K_c(0)=\chi_{zm}` 逐字引自 `docs/AUDIT-THREEFORM-r1.md` §2.1/§3-F2/§9.2 与 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1.2；`(SDC₂*)` 的量词逐字引自 `docs/NEWMECH-12-SD-CONTRACTION.md` §3.1；`t_1\ge\sqrt c` 的更正在 `docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1（`[T]`）；四模型事实引自 `docs/AUDIT-THREEFORM-r1.md` §6 与 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2。**本文件不产生 C-2 的 `[T]`**，产生的是：定义 × 闭式方程 × `(SDC₂*)`-可解性的完整 `[T]` 链、常数互逆、等价判定、以及"有限 `t` 不能认证"的精确反例。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
