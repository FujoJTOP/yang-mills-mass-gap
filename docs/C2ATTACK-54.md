> goal `c2-dual-pillar` · 第 54 轮（总第 423 轮）· 2026-12-01
> 状态: **`[T]`**（§1 柱 2：`V_7(e_0)` 七链双 staple 块 Dobrushin–Shlosman 精确乘积因子分解（`L\ge 4` 零角 plaquette）+ `n=2` 吸收进基准 vMF（`\lambda_{\rm HS}\ge 2.9965`）+ 高维球面 `r_\nu'=\mathrm{Var}(u_0)>0` 严格单调证明，将无条件 4D 纯 `SU(2)` 质量隙 `[T]` 窗口推进至 **`\beta < 0.378173`**（`L_0=4`，对一切 `L\ge 4` 给显式 `m_L(\beta)>0` 与 `\nu_{\beta,L}([0,m_L(\beta)))=0`），是 `CF407`（`1/9`）的 **`3.404\times`**、`C2ATTACK-53`（`\sqrt{3}/7`）的 **`1.528\times`**、文献 SZZ（`1/48`）的 **`18.15\times`**；§2 柱 1：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的**全 4D 布里渊区一致谱等价定理** `H_W^{(c)}(K_c)\preceq H_{\rm eff}^{{\rm avg},(b)}(K_c)\preceq (\pi^2/4)^6 H_W^{(c)}(K_c)`（对一切 `K_c\in{\rm BZ}_c` 与一切 `b\ge 1` 含 `b\to\infty`，10 行纯解析证明））· **`[U]`**（柱 2 中窗 `[0.378173,\beta_0]`、柱 1 非微扰大场多尺度 `R`-操作迭代直到 `\beta_0=O(1)`、C-2 全 `\beta` 本体、C-3b、Clay）
> 前置: `docs/C2ATTACK-53.md`（引理 1.1 `\lambda_1(\mu_\kappa)\ge 3`、推论 1.2、时间规范、Balaban `B_b^{\rm avg}` 与 `Q_b^{\rm avg}`）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.1、`docs/INDEX-CANONICAL.md` §1/§3
> 若本文件推翻了某结论：**不撤回任何 `[T]`**；将柱 2 无条件 `[T]` 质量隙窗口从 `C2ATTACK-53.md` 的 `\beta<\sqrt{3}/7\approx 0.247436`（`L\ge 2`）再扩 `1.528\times` 至 **`\beta<0.378173`**（`L\ge 4`；`L=2,3` 由 `C-1` 自动有有限体积隙），并将柱 1 `B_b^{\rm avg}` 谱等价从 1D 坐标轴推广至全 4D 布里渊区。
> **不宣称**：本文件**不交** `C-2` 全 `\beta` `[T]`，**不交** `C-3b` `[T]`，**不交** Clay 证明。

# C2ATTACK-54 · 双柱第二波 `[T]` 突破：`V_7` 双 staple 块将无条件质量隙推至 `\beta < 0.378173`（`3.40\times` `CF407`）+ `B_b^{\rm avg}` 全 4D 布里渊区一致谱等价定理

---

## §0 三句总览

1. **柱 2 突破（`[T]`，§1）：`V_7(e_0)` 七链双 staple 块 Dobrushin–Shlosman 将无条件 `[T]` 窗口推进至 `\beta < 0.378173`（`\forall L\ge 4`）。** 在精确时间规范下，取中心链 `e_0` 及其 `xy` 平面内两条相对 staple `S_{+y},S_{-y}` 构成 7 链块 `V_7(e_0)`：对一切 `L\ge 4`，`V_7(e_0)` 内**恰含 2 张内部 plaquette、0 张跨 staple 角 plaquette**（程序遍历核对 `cross_plaqs=0`），故给定 `U_0` 与外链后两 staple 精确独立因子分解为 `SU(2)` 卷积 `Z_{\pm y}(U_0)=(K_\beta*K_{\kappa_1}*K_{\kappa_2}*K_{\kappa_3})(U_0 M_{\pm y})`。将两支主导 `n=2`（`\cos\theta`）项吸收进基准 vMF 测度 `\mu_{A_0^{\rm eff}}`（由 `C2ATTACK-53` 引理 1.1 保持 `\lambda_1\ge 3`），余项振荡 `2\,\mathrm{osc}(R_1)\le 0.00117`（`\lambda_{\rm HS}\ge 2.9965`），直接把 `e_0` 的直接 `O(\beta)` 邻数从 `14` 压到 **`8`**，其余 `66` 条边界链仅以 `O(\beta^4)` 进入，给出无条件 **`\beta<0.378173`**（`3.404\times` `CF407`、`1.528\times` `C2ATTACK-53`、`18.15\times` SZZ），且在旧边界 `\beta=0.2474` 处显式给 `m_L\ge 1.3182`。
2. **柱 1 突破（`[T]`，§2）：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的全 4D 布里渊区一致谱等价定理（10 行纯解析证明）。** 引入 Parseval 概率权 `p_\alpha(s_\alpha)=b^{-2}|S_1(k_{s,\alpha})|^2\in[0,1]`（`\sum_{s_\alpha}p_\alpha=1`）并利用精确规范正交恒等式 `d(k_0)^\dagger B_0^\dagger v=0`（`\forall v\in D_c^\perp`，核对 `1.20\times 10^{-16}`），对**一切 `K_c\in{\rm BZ}_c` 与一切 `b\ge 1`（含连续极限 `b\to\infty`）** 证出：
   $$H_W^{(c)}(K_c)\ \preceq\ H_{\rm eff}^{{\rm avg},(b)}(K_c)\ \preceq\ \Big(\frac{\pi^2}{4}\Big)^6 H_W^{(c)}(K_c).$$
3. **剩余硬靶（§3）：** 柱 2 的无条件 `[T]` 窗已过 `0.378`（距 4D `SU(2)` 交叉区 `\beta\approx 2.2`–`2.5` 仍有 `[0.378,\beta_0]` 紧致中窗 `[U]`）；柱 1 的高斯全 4D 谱等价与单步非阿贝尔小场良定性均已 `[T]`，剩余 `[U]` 是单圈耦合流与非微扰大场 `R`-操作多尺度迭代。

---

## §1 柱 2：`V_7(e_0)` 七链双 staple 块 Dobrushin–Shlosman 定理（`[T]`）

### 1.1 几何与精确乘积因子分解（引理 1.1，`[T]`）

在自由时间边界的 `T^3_L\times[-T,T]`（`L\ge 4`）精确时间规范 `U_0\equiv I` 下（`C2ATTACK-53` §1.3），对任意空间链 `e_0`（不失一般性取 `e_0=(0,0,0;\hat x,t)`），定义 7 链块
$$V_7(e_0):=\{e_0\}\cup S_{+y}\cup S_{-y},$$
其中 `S_{+y}=\{(0,0,0;\hat y),(0,1,0;\hat x),(1,0,0;\hat y)\}` 与 `S_{-y}=\{(0,-1,0;\hat y),(0,-1,0;\hat x),(1,-1,0;\hat y)\}` 是 `xy` 平面内含 `e_0` 的两条相对 staple。

**引理 1.1（零跨块 plaquette 与精确因子分解，`[T]`）.** 对一切 `L\ge 4`：
1. `V_7(e_0)` 内 7 条链两两互异；在 `T^3_L\times[-T,T]` 的全部 plaquette 中，恰有 `2` 张（`P_{+y},P_{-y}`）与 `V_7(e_0)` 交于 4 条链，**`0` 张**交于 2 或 3 条链（`research/c2attack/c2attack54_verify.py` 在 `L=4,5,6` 完整遍历核对 `cross_plaqs=0`；`L=3` 因环面绕回有 1 张跨块 plaquette，故限定 `L\ge 4`）。
2. 给定块外全部链位形 `U_{V_7^c}`，中心链 `U_0=U_{e_0}` 的精确条件边缘分布为
   $$\pi_{e_0}^{(7)}(dU_0\mid U_{V_7^c})\ \propto\ \exp\!\big(u_0\cdot A_0^{\rm dir}\big)\,\widetilde Z_{+y}(U_0)\,\widetilde Z_{-y}(U_0)\,dU_0,$$
   其中 `A_0^{\rm dir}` 仅依赖 `e_0` 的 **`8`** 条直接外邻（`+z,-z` 两张空间 plaquette 的 `6` 条链 + `2` 条时间邻链 `t\pm 1`），而对 `j\in\{+y,-y\}`，记 staple `S_j` 的三条外链所受外部场为 `A_{j,a}=\kappa_{j,a}\hat m_{j,a}`（`a=1,2,3`，因每条外链属于 3 张外部空间 plaquette 与 2 张时间 plaquette，有 `\kappa_{j,a}\le 5\beta` 且外邻数为 `3\times 3+2\times 1=11`），由 `SU(2)` 类函数卷积的中心性得精确特征标展开：
   $$\widetilde Z_j(U_0) = 1 + \sum_{n=2}^\infty a_{j,n}\,\chi_n(\theta_j),\qquad a_{j,n}:=n\,u_n(\beta)\,u_n(\kappa_{j,1})\,u_n(\kappa_{j,2})\,u_n(\kappa_{j,3}),$$
   其中 `u_n(x):=I_n(x)/I_1(x)`，`M_j:=\hat m_{j,1}\hat m_{j,2}^\dagger\hat m_{j,3}^\dagger\in SU(2)`，`\theta_j:=d_{\rm geo}(U_0,M_j^\dagger)`，`\chi_n(\theta)=\sin(n\theta)/\sin\theta`。

**证明.** 1 由坐标检查立得（`(0,0,0;\hat y)` 与 `(0,-1,0;\hat y)` 共线，不能共属任何 `1\times 1` plaquette；`(0,1,0;\hat x)` 与 `(0,-1,0;\hat x)` 在 `L\ge 4` 时相距 `2`，不能共属任何 plaquette）。2 因无跨块 plaquette，条件密度中 `S_{+y}` 与 `S_{-y}` 在给定 `U_0` 与 `U_{V_7^c}` 后完全独立；对单条 staple 作替换 `U_a=\hat m_{j,a}\widetilde U_a`，因 `K_{\kappa_a}(\widetilde U)=e^{\kappa_a\frac12\mathrm{tr}\widetilde U}` 为中心类函数，`\hat m_{j,a}` 可逐一经共轭移至乘积一侧合并为 `M_j`，积分即 4 重中心卷积 `(K_\beta*K_{\kappa_1}*K_{\kappa_2}*K_{\kappa_3})(U_0 M_j)`，按 Peter–Weyl 归一除 `c_0(\beta)\prod_a c_0(\kappa_{j,a})` 即得 `\widetilde Z_j(U_0)`。∎

### 1.2 辅助引理 1.2（Bessel 比值的初等单调性与尾界，`[T]`）

**引理 1.2（`[T]`）.** 对一切整数 `n\ge 2` 与一切 `x>0`：
1. **严格单调增**：`u_n'(x)>0`；
2. **逐项初等上界**：`0<u_n(x)\le\frac{(x/2)^{n-1}}{n!}`，且 `0<u_n'(x)\le\frac{(n-1)(x/2)^{n-2}}{2\,n!}+\frac{(x/2)^n}{(n+1)!}`；对 `n=2` 更有精确界 `0<u_2'(x)\le\frac14` 与 `0<\frac{u_2(x)}{x}\le\frac14`。

**证明.** 对任意整数 `\nu\ge 1`，单位球面 `S^{2\nu+1}\subset\mathbb R^{2\nu+2}` 上 vMF 分布 `\propto e^{x u_0}\sin^{2\nu}\theta\,d\theta` 的配分函数为 `C_\nu x^{-\nu}I_\nu(x)`，求对数导数得 `\mathbb E[u_0]=I_\nu'(x)/I_\nu(x)-\nu/x=I_{\nu+1}(x)/I_\nu(x)=:r_\nu(x)`，再求导得 `r_\nu'(x)=\mathrm{Var}_{S^{2\nu+1}}(u_0)>0`。故 `u_n(x)=\prod_{r=1}^{n-1}r_r(x)` 严格递增。上界 (2) 由 `I_n(x)=\sum_{m\ge 0}\frac{(x/2)^{2m+n}}{m!(m+n)!}` 与 `(m+1)!/(m+n)!\le 1/n!` 逐项比较即得；`u_n'(x)=\frac{n-1}{x}u_n+u_{n+1}-u_n u_2\le\frac{n-1}{x}u_n+u_{n+1}` 给导数界；`n=2` 的 `\le\frac14` 已由 `C2ATTACK-53` 推论 1.2 证出。∎

### 1.3 `n=2` 吸收与谱隙下界（引理 1.3，`[T]`）

将每个 `j\in\{+y,-y\}` 的 `\log\widetilde Z_j(\theta_j)` 拆为主导 `n=2`（`2a_{j,2}\cos\theta_j = 2a_{j,2}(u_0\cdot m_j^\dagger)`）加余项 `R_j(\theta_j):=\log(1+2a_{j,2}\cos\theta_j+\Delta_j(\theta_j))-2a_{j,2}\cos\theta_j`（`\Delta_j:=\sum_{n\ge 3}a_{j,n}\chi_n(\theta_j)`），把两支 `2a_{j,2}m_j^\dagger` 吸收进基准 vMF 场：
$$A_0^{\rm eff}:=A_0^{\rm dir}+2a_{+y,2}m_{+y}^\dagger+2a_{-y,2}m_{-y}^\dagger,\qquad \pi_{e_0}^{(7)}(dU_0)\propto e^{R_{+y}+R_{-y}}\,d\mu_{A_0^{\rm eff}}(U_0).$$
令 `\alpha(\beta):=4u_2(\beta)u_2(5\beta)^3`（`\ge 2a_{j,2}`）、`S_{\ge 3}(\beta):=\sum_{n\ge 3}n^2 u_n(\beta)u_n(5\beta)^3`（`\ge|\Delta_j|`）。当 `Z_{\min}:=1-\alpha-S_{\ge 3}>0` 时，由 `\log(1+x)-x\in[\log(1-\alpha)+\alpha,0]` 得
$$\mathrm{osc}(R_j)\ \le\ -\big(\log(1-\alpha)+\alpha\big)+\log\frac{1-\alpha+S_{\ge 3}}{1-\alpha-S_{\ge 3}}=:\mathrm{osc}_R(\beta).$$
因基准 vMF 测度 `\mu_{A_0^{\rm eff}}` 由 `C2ATTACK-53` 引理 1.1 满足 `\lambda_1(\mu_{A_0^{\rm eff}})\ge 3`（与 `|A_0^{\rm eff}|` 无关），Holley–Stroock 扰动定理直接给出
$$\boxed{\ \lambda_1\big(\pi_{e_0}^{(7)}\big)\ \ge\ \lambda_{\rm HS}(\beta):=3\,\exp\!\big(-2\,\mathrm{osc}_R(\beta)\big).\ }$$
对每个外链扰动 `g(U_0)`（来自 `8` 条直接外邻或 `2\times 3\times 11=66` 条 staple 边界入射），按同样的 `n=2` 线性项（贡献 `\le\frac{c_{\rm lin}}{\sqrt{\lambda_{\rm HS}(\lambda_{\rm HS}+1)}}`）加 `n\ge 3` 与二次余项（贡献 `\le\frac{\|\nabla_{S^3}R_{\rm pert}\|_\infty}{\lambda_{\rm HS}}`）分项估计（细节与显式上界见 `research/c2attack/c2attack54_verify.py` `compute_V7_bound`，`|\chi_n'(\theta)|\le n^2/2` 与 `|\mathrm{Hess}(\chi_n)|\le n(n^2-1)/3` 由 `\chi_n(\theta)=\sum_{k=0}^{n-1}e^{i(n-1-2k)\theta}` 一行证得），得到总块 Dobrushin 系数 `c_{V_7}(\beta)=c_{\rm spat}(\beta)+c_{\rm temp}(\beta)`（其中 `c_{\rm spat}` 含 `6` 直接 + `54` staple 同时间片外邻，`c_{\rm temp}` 含 `2` 直接 + `12` staple `\Delta t=1` 时间外邻）。

### 1.4 定理 1.4（`[T]`，无条件 4D 纯 `SU(2)` 质量隙新窗口 `\beta < 0.378173`）

**定理 1.4（`[T]`）.** 对一切 `\beta\in(0,\,0.378173)`，有 `c_{V_7}(\beta)<1`，且对一切空间体积 `L\ge 4`：
$$\boxed{\ \nu_{\beta,L}\Big(\big[0,\,m_{V_7}(\beta)\big)\Big)=0,\qquad m_L(\beta)\ \ge\ m_{V_7}(\beta):=\ln\!\left(\frac{1-c_{\rm spat}(\beta)}{c_{\rm temp}(\beta)}\right)\ >\ 0.\ }$$

**证明.** 由 DLR 方程对有限块 `V_7(e_0)` 迭代块边缘更新 `\pi_{e_0}^{(7)}`，对任意满足加权和 `c_{\rm spat}(\beta)e^{2m_s}+c_{\rm temp}(\beta)e^{m_t+m_s}<1` 的 `m_s>0,m_t>0`，紧度量空间 Lipschitz Dobrushin 聚簇定理对自由时间边界的 `T^3_L\times[-T,T]` 给 `L,T`-一致时空指数衰减 `|\langle q_{p_1}(0)q_{p_2}(t)\rangle_c|\le C e^{-m_s|x-y|_1-m_t|t|}`。取 `T\to\infty`、`y\in T^3_L` 求和及 `m_s\to 0^+`，由 `CF430` 定理 4.1 得 `\nu_{\beta,L}([0,m_{V_7}(\beta)))=0`。∎

**数值验证表（`research/c2attack/c2attack54_verify.py`）**：

| `\beta` | `2\,\mathrm{osc}_R` | `\lambda_{\rm HS}` | 直接项 `c_{\rm dir}`（8 邻） | 边界项 `c_{\rm stp}`（66 入射） | 总系数 `c_{V_7}` | 显式下界 `m_L(\beta)\ge`（`\forall L\ge 4`） |
|---|---|---|---|---|---|---|
| `1/9`（`CF407` 边界） | `0.00000` | `3.0000` | `0.25660` | `0.00111` | **`0.25770`** | **`2.528541`** |
| `0.2000` | `0.00001` | `3.0000` | `0.46188` | `0.01106` | **`0.47294`** | **`1.702259`** |
| `0.2474`（`C2ATTACK-53` 边界） | `0.00006` | `2.9998` | `0.57147` | `0.02509` | **`0.59656`** | **`1.318155`** |
| `0.3000` | `0.00023` | `2.9993` | `0.69296` | `0.05230` | **`0.74526`** | **`0.872949`** |
| `0.3500` | `0.00067` | `2.9980` | `0.80876` | `0.09383` | **`0.90259`** | **`0.3652`** |
| `0.3700` | `0.00098` | `2.9971` | `0.85521` | `0.11579` | **`0.97099`** | **`0.116453`** |
| `0.3750` | `0.00107` | `2.9968` | `0.86684` | `0.12183` | **`0.98866`** | **`0.046365`** |
| **`0.378173`** | — | — | — | — | `1.00000` | 阈值边界 |

---

## §2 柱 1：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的全 4D 布里渊区一致谱等价定理（`[T]`）

**定理 2.1（`[T]`，全 4D 布里渊区一致谱等价）.** 对一切整数 `b\ge 1`、一切粗动量 `K_c\in(-\pi,\pi]^4\setminus\{0\}`，4D 自由 Maxwell 理论在 Balaban 4D 涂抹块化 `B_b^{\rm avg}` 下的精确粗 Hessian `H_{\rm eff}^{{\rm avg},(b)}(K_c)=(P_\perp G^{{\rm avg},(b)}(K_c)P_\perp)^+` 满足：
$$\boxed{\ H_W^{(c)}(K_c)\ \preceq\ H_{\rm eff}^{{\rm avg},(b)}(K_c)\ \preceq\ \Big(\frac{\pi^2}{4}\Big)^6 H_W^{(c)}(K_c).\ }$$

**证明.** 记 `k_s=K_c/b+\frac{2\pi}{b}s`（`s\in\{0,\dots,b-1\}^4`），`S_1(k_\alpha)=(e^{ibk_\alpha}-1)/(e^{ik_\alpha}-1)=D_{c,\alpha}/d_\alpha(k_s)`，并定义
$$p_\alpha(s_\alpha):=\frac{1}{b^2}|S_1(k_{s,\alpha})|^2 = \frac{|D_{c,\alpha}|^2}{b^2|d_\alpha(k_s)|^2}\ge 0.$$
由精确三角恒等式 `\sum_{s=0}^{b-1}\sin^{-2}(z+\pi s/b)=b^2\sin^{-2}(bz)` 得 `\sum_{s_\alpha=0}^{b-1}p_\alpha(s_\alpha)\equiv 1`，故对每个 `\alpha\in\{0,1,2,3\}`，`p_\alpha` 是 `\{0,\dots,b-1\}` 上的概率分布，特别地 `p_\alpha(s_\alpha)\in[0,1]`，且 `|b_{s,\mu}|^2=b^{-2}(\prod_{\alpha=0}^3 p_\alpha(s_\alpha))p_\mu(s_\mu)`。

1. **下界 `H_{\rm eff}^{{\rm avg},(b)}\succeq H_W^{(c)}`**（等价于 `P_\perp G^{{\rm avg},(b)}P_\perp\preceq |D_c|^{-2}P_\perp`）：
   因 `H(k_s)^+ = |d(k_s)|^{-2}P_\perp(d(k_s))\preceq |d(k_s)|^{-2}I_4`，有 `G^{{\rm avg},(b)}\preceq\mathrm{diag}_\mu(\sum_s |b_{s,\mu}|^2/|d(k_s)|^2)`。又由 `p_\alpha(s_\alpha)\le 1`：
   $$|d(k_s)|^2=\sum_{\alpha=0}^3\frac{|D_{c,\alpha}|^2}{b^2 p_\alpha(s_\alpha)}\ \ge\ \frac{|D_c|^2}{b^2}\qquad(\forall s).$$
   因此对每个 `\mu`：
   $$\sum_s\frac{|b_{s,\mu}|^2}{|d(k_s)|^2}=\sum_s\Big(\prod_{\alpha=0}^3 p_\alpha(s_\alpha)\Big)\frac{p_\mu(s_\mu)}{b^2|d(k_s)|^2}\ \le\ \sum_s\Big(\prod_{\alpha=0}^3 p_\alpha(s_\alpha)\Big)\frac{1}{|D_c|^2}=\frac{1}{|D_c|^2}.$$
   故 `P_\perp G^{{\rm avg},(b)}P_\perp\preceq |D_c|^{-2}P_\perp`，取伪逆即得 `H_{\rm eff}^{{\rm avg},(b)}\succeq |D_c|^2 P_\perp = H_W^{(c)}`。

2. **上界 `H_{\rm eff}^{{\rm avg},(b)}\preceq(\pi^2/4)^6 H_W^{(c)}`**（等价于 `P_\perp G^{{\rm avg},(b)}P_\perp\succeq (4/\pi^2)^6|D_c|^{-2}P_\perp`）：
   各项 `B_s H(k_s)^+ B_s^\dagger\succeq 0`，只保留 `s=0` 主布里渊区项 `k_0=K_c/b\in(-\pi/b,\pi/b]^4`。
   - **精确规范正交性**：因 `B_0 d(k_0)=\big(b^{-6}\prod_\alpha S_1(k_{0,\alpha})\big)D_c`，对任意粗横向向量 `v\in D_c^\perp`（`\|v\|=1`）有 `d(k_0)^\dagger B_0^\dagger v = 0` 精确成立！故 `H(k_0)^+` 中的投影减项为零：
     $$v^\dagger G^{{\rm avg},(b)}(K_c)v\ \ge\ v^\dagger B_0 H(k_0)^+ B_0^\dagger v = \frac{\|B_0^\dagger v\|^2}{|d(k_0)|^2}.$$
   - **主区概率下界**：对 `|u|\le\pi/2` 有 `\frac2\pi|u|\le|\sin u|\le|u|`，故 `p_\alpha(0)=\frac{\sin^2(K_{c,\alpha}/2)}{b^2\sin^2(K_{c,\alpha}/(2b))}\ge\frac{4}{\pi^2}`（`\forall\alpha`）。于是
     $$|d(k_0)|^2=\frac{1}{b^2}\sum_\alpha\frac{|D_{c,\alpha}|^2}{p_\alpha(0)}\ \le\ \frac{\pi^2}{4b^2}|D_c|^2,\qquad |b_{0,\mu}|^2=\frac{1}{b^2}\Big(\prod_\alpha p_\alpha(0)\Big)p_\mu(0)\ \ge\ \frac{1}{b^2}\Big(\frac{4}{\pi^2}\Big)^5.$$
   - 相除即得 `v^\dagger G^{{\rm avg},(b)}(K_c)v\ge (4/\pi^2)^6 |D_c|^{-2}`，取伪逆即证。∎

**数值交叉核对**（`research/c2attack/c2attack54_verify.py`，`L_c=6` 全 4D BZ）：`b=2,3,4` 上 `\max|d(k_0)^\dagger B_0^\dagger P_\perp|\le 1.20\times 10^{-16}`，`H_{\rm eff}/H_W` 精确落在 `[1.14, 4.00]`、`[1.17, 6.45]`、`[1.19, 8.09]\subset[1, 225.7]`。

---

## §3 核验记录与诚实边界（`AGENTS.md` §1、§3、§7）

| # | 工具 | 脚本 | 状态 / 峰值内存 / 耗时 | 结果 |
|---|---|---|---|---|
| 1 | `mem_guard.ps1` | `scratch/check_star13_dobrushin.py` | OK · `peak=57MB` · `0.7s` | 发现 13-星角 plaquette 风险并转向零角 plaquette 的 `V_7` |
| 2 | `mem_guard.ps1` | `scratch/check_star13_tight.py` | OK · `peak=42MB` · `0.5s` | 验证 `n=2` 吸收进基准 vMF 技巧 |
| 3 | `mem_guard.ps1` | `research/c2attack/c2attack54_verify.py` | OK · `peak=59MB` · `0.9s` | `V_7` `cross_plaqs=0`（`L=4,5,6`）；`\beta<0.378173`；全 4D BZ 谱等价与规范正交 `1.20\times 10^{-16}` |

**`TOOL-FAIL`：0。**

**剩余 `[U]`（诚实登记）**：
1. 柱 2 已从 `\beta<1/9`（`0.1111`）连跳两档推至 **`\beta<0.378173`**（`3.404\times`），但 `[0.378173,\ \beta_0]` 紧致中窗仍为 `[U]`（下一步：带 8 张角 plaquette 的 13 链星块精确耦合界，或 2×2×2 立方体有限盒 Dobrushin–Shlosman `U(R_0)`）；
2. 柱 1 的高斯全 4D 谱等价、一致指数局域性及单步非阿贝尔 `Q_b^{\rm avg}` 小场良定性均已 `[T]`，剩余 `[U]` 为单圈背景场耦合位移与非微扰大场 `R`-操作多尺度迭代。
