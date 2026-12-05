# 🌉 C2R-R3：`NEWMECH-12/14/16` 残值 → 预解式方程的接口 —— 载体恒等式、常数双射、与"哪条能当输入"的判定

> goal `goal-77d839a8` · C2R 第 4 轮 · 2026-11-29
> 状态: **[T]**（§1 载体恒等式、§2 `\Gamma_P` 轨道恒等式、§3 倾斜单调性与常数双射、§4 上界的变量换算与自由上界）· **[U]**（C-2 未变；`(E)`/`(L1)` 的 `L`-一致估计仍未证）
> 前置: `docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md`（(D)、`(E)`）、`docs/C2R-R2-TAIL-STURM-BRIDGE.md`（尾 Sturm、`(E*)`）、`docs/NEWMECH-12-SD-CONTRACTION.md`、`docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md`、`docs/NEWMECH-16-GLOBAL-ARCH.md`、`docs/AUDIT-NEWMECH-ACID-TEST.md` §20/§21/§23、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4、`docs/C2R-13-NONSYNC-COUPLING.md` §1.1、`docs/INDEX-CANONICAL.md` §3（撤回台账已逐条核，无引用）
> 若本文件推翻了某结论: **更正** `research/cf/_newmech16_upper_bound.md` §2/§3 的读法——"β=4 反而弱"与"唯一增量窗口是 β=1.5"是把 `t^E_1`（E-指数）与 `t^h_1`（h-隙）两个不同变量直接相除造成的；同一变量下 β=4 也更强（§4.4，精确代数）。不改该文件的任何数值。

---

## §0 交付（三句）

1. **载体（唯一可当结构输入的一条，`[T]`）**：`P=\Omega^{-1}T\Omega` 的 unital/自伴/同谱给出
   $$K(t)=\langle h,P^th\rangle_\nu,\qquad h=\frac{q_c}{\sqrt{L^3}}\in\mathbf 1^\perp,\quad q_c=\hat q(0)-\langle\hat q(0)\rangle_\mu .$$
   `R_{12}(z)=K(0)\int d\widehat\nu_h(s)/(z+\ln s)` 就是 `\nu_h` 的 Stieltjes 变换（E-变量）。`P` 的角色是**坐标**，不是**界**：它自动给出的"`s=1` 处无原子"对 C-2 **恒真且无效**（正是 `CF430` 的 `\nu^{(N)}` 陷阱）。
2. **常数双射（`[T]`）**：三个残值的常数不是三个独立参数，而是同一个质量 `m` 的三个坐标：
   $$(\mathrm{SD}_0):\ \theta=1-e^{-m};\qquad\text{曲率}:\ c=2(\cosh m-1)=\frac{(1-e^{-m})^2}{e^{-m}};\qquad(\mathrm{CV}):\ \theta=1-e^{-2m}.$$
   逆变换 `m=-\ln(1-\theta)=\operatorname{arcosh}(1+c/2)=-\frac12\ln(1-\theta_{CV})`。⇒ **曲率残值可以接到 (D) 上，接线是显式的**：
   $$\textbf{(SDC}_2^*)\text{ 以 }c\ \Longrightarrow\ \mathrm{supp}\,\widehat\nu_s\subset[0,s_*(c)],\quad s_*(c)=1+\tfrac c2-\tfrac12\sqrt{c^2+4c}=e^{-\operatorname{arcosh}(1+c/2)}$$
   ⇒ `(D)` 在 `|z|<\operatorname{arcosh}(1+c/2)` 内可解；等价地 C-2 成立、`m=\operatorname{arcosh}(1+c/2)`。
3. **判定（"哪条能当输入"）**：`unital P` = **结构输入**（`[T]`，只给载体，不产生界）；`(SD_0)`/曲率/`(CV)` 都是 **∀t 族 = 靶**（经 §3 双射精确等价于 C-2，不可当输入，但都可经 §3 的显式常数接入 (D)）；`Γ_P` 单点只是**二阶矩恒等式**（对 `s=1` 原子盲），其 ∀t 族就是 `(CV)`（=靶）；**变分上界方向相反**（D1 侧），C-2 侧只能作**证伪闸**：通道假设下 `(E)` 的常数必须 `s_0\ge\sqrt{1-R_f}`。

---

## §1 `[T]` 载体恒等式：`P` 把 `K(t)` 变成轨道矩阵元

**设定（逐字承 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1）.** `T=M_fKM_f` 于 `L^2(\mu_0)` 自伴、`T\succeq0`（C-1）；`\Omega>0` 为 PF 本征向量（`T\Omega=\Omega`）；`\mu=\Omega^2\mu_0` 为 Gibbs 测度；`P=\Omega^{-1}T\Omega`、`P\mathbf 1=\mathbf 1`、`\nu=\mu`、`\mathrm{spec}(P)=\mathrm{spec}(T)`、`P` 于 `L^2(\nu)` 自伴、保正、`\|\cdot\|\le1`。

**`[T]` 引理 1.1（载体恒等式）.** 对单时间片的规范不变函数 `f,g`，令 `f_c=f-\langle f\rangle_\mu`、`g_c=g-\langle g\rangle_\mu`。则
$$\mathrm{Cov}_\mu(f_0,g_t)=\langle f_c,P^tg_c\rangle_\nu . \tag{1.1}$$
取 `f=g=\hat q(0)`（空间零动量 plaquette），由平移不变 `\sum_{\vec y}\mathrm{Cov}(q_{(0,0)},q_{(t,\vec y)})=L^{-3}\mathrm{Cov}(\hat q(0)_0,\hat q(0)_t)`，得
$$\boxed{\ K(t)=\langle h,P^th\rangle_\nu,\qquad h:=\frac{\hat q(0)-\langle\hat q(0)\rangle_\mu}{\sqrt{L^3}}\ } \tag{1.2}$$
且 `\langle h,\mathbf 1\rangle_\nu=0`。

**证明.** (1.1)：`\mathrm{Cov}=\int f_c\Omega\,T^t(g_c\Omega)\,d\mu_0`，而 `T^t(g_c\Omega)=\Omega P^tg_c`，再用 `d\nu=\Omega^2d\mu_0`。`h\perp\mathbf 1` 由 `\langle h,\mathbf 1\rangle_\nu=\langle \hat q(0)-\langle\hat q(0)\rangle_\mu,\mathbf 1\rangle_\mu=0`。∎

**`[T]` 推论 1.2（谱测度即 `CF430` 的 `\widehat\nu_s`）.** 取 `P` 的 `\nu`-正交本征基 `\varphi_n`（`P\varphi_n=\lambda_n\varphi_n`），则
$$K(t)=\sum_n w_n\lambda_n^t,\qquad w_n=L^3\,\big|\langle\hat q(0)\Omega,\psi_n\rangle\big|^2=\big|\langle h,\varphi_n\rangle_\nu\big|^2\ \ge0,$$
即 `\widehat\nu_h:=K(0)^{-1}\sum_n|\langle h,\varphi_n\rangle_\nu|^2\delta_{\lambda_n}` 与 `CF430` §1 的 `\widehat\nu_s` **是同一个测度**（`s=\lambda=e^{-E}`），且
$$R_{12}(z)=K(0)\int\frac{d\widehat\nu_h(s)}{z+\ln s}. \tag{1.3}$$

**`[T]` 注 1.3（自动无原子，但对 C-2 无效）.** `h\perp\mathbf 1` ⇒ `\widehat\nu_h` 在 `\lambda=1`（即 `E=0`）处**权重为 0**，这是恒真的。但 C-2 要的是**区间** `\nu([0,m])=0` 的 `L`-一致版本（`AUDIT-C2-r33.md` §4-C1）；`CF430` 的 `\nu^{(N)}=\sum_{n\le N}2^{-n}\delta_{2^{-n}}` 恰好满足"`0` 处无原子"而**无隙**。⇒ `P` 的 unital 性给出的这一条**不能**当任何量的输入，它只是把"无原子"这条**恒真式**从 `T` 语言搬到 `P` 语言。

---

## §2 `[T]` `\Gamma_P`：精确恒等式，但单点是二阶矩、对原子盲

**`[T]` 恒等式（承 `docs/NEWMECH-14-...md` §1）.** `\Gamma_P(f)=P(f^2)-(Pf)^2\ge0`（Kadison–Schwarz），且
$$E_\nu[\Gamma_P(f)]=E_\nu[f^2]-E_\nu[(Pf)^2]=\int(1-s^2)\,d\nu_f(s),\qquad \nu_f:=\sum_n|\langle f,\varphi_n\rangle|^2\delta_{\lambda_n}. \tag{2.1}$$
**证明.** 展开 `E[f^2]-E[fP^2f]`；`P` 的 `\nu`-自伴给 `E[fP^2f]=E[(Pf)^2]`。∎

**`[T]` 轨道形式.** 取 `f_t=P^{t/2}h`（`h` 如 (1.2)），则 `E_\nu[f_t^2]=K(t)`、`E_\nu[\Gamma_P(f_t)]=K(t)-K(t+2)=\int s^t(1-s^2)\,d\nu_h`。

**`[T]` 注 2.1（盲点）.** 固定 `t` 时，`s=1` 处的原子（权重 `w_*`）对右端贡献 `w_*(1-1)=0`。⇒ `\Gamma_P` 的**任何单点/有限点**陈述都是二阶矩型，不能排除 `\lambda=1` 附近的原子，属 `CF430` 定理 4.2 所排除的矩型类。只有 `t\to\infty` 的**族** `K(t)-K(t+2)\ge\theta K(t)` 才看到原子：此时 `K(t)\to w_*`、差 `\to0` ⇒ 最佳 `\theta=0`。该族正是 `(CV)`，与 C-2 等价（`docs/NEWMECH-14-...md` §1；审计 §21.4 的可见性条件按 `[C]` 读）⇒ **靶，不是输入**。

**`[T]` 注 2.2（无额外约束）.** 对 `\mathrm{spec}(P)\subset[0,1]` 的任意正测度，`\int(1-s^2)d\nu_f\ge0` 自动成立；`\Gamma_P\ge0` 不提供超出 C-1（`T\succeq0`）的任何信息。

---

## §3 `[T]` 常数双射：三个残值是同一个 `m` 的三个坐标

**记号（本文唯一；先钉死两个容易被混用的"t₁"）.** `s=\lambda=e^{-E}`，`m:=E_1=-\ln s_*`、`s_*:=\max\mathrm{supp}\,\widehat\nu_s`。
- `t^E_1:=m`（E-指数；`NEWMECH-16` 的 `\theta^*=1-e^{-2t_1}` 中的 `t_1` 是这个）；
- `t^h_1:=1-s_*=1-e^{-m}`（h-隙；`docs/C2R-R2-...md` §4 表格中的 `t_1` 与 `a_0=1-K(1)/K(0)` 是这个）。
两者满足 `t^E_1=-\ln(1-t^h_1)`，**小 `m` 才近似相等**；本轮的数值在 `0.4`–`1.6`，差别 25%–50%（§4.4）。

**`[T]` 引理 3.1（倾斜单调性）.** 设 `\nu` 为 `[0,1]` 上正测度、`K(t)=\int s^t d\nu>0`，`\varphi` 在 `\mathrm{supp}\,\nu` 上单调不增。则
$$t\longmapsto \mathbb E_{\pi_t}[\varphi],\qquad \pi_t\propto s^t\,d\nu$$
单调不增，且 `\lim_{t\to\infty}\mathbb E_{\pi_t}[\varphi]=\varphi(s_*)`。

**证明.** `t'>t` 时 `\mathbb E_{\pi_{t'}}[\varphi]-\mathbb E_{\pi_t}[\varphi]=\mathrm{Cov}_{\pi_t}(s^{t'-t},\varphi)/\mathbb E_{\pi_t}[s^{t'-t}]\le0`，因 `s^{t'-t}` 与 `\varphi` 反单调（Chebyshev 和不等式，测度正）。极限：`\pi_t` 的质量集中到 `\mathrm{supp}` 的最大点 `s_*`，`\varphi` 在该点连续（`s_*>0` 时；`s_*=0` 平凡）。∎

**`[T]` 定理 3.2（三个常数的精确值）.** 承 `CF430` §1（`T\succeq0` ⇒ `\nu` 正）。则
$$\inf_{t\ge1}\frac{K(t)-K(t+1)}{K(t)}=1-s_*,\qquad
\inf_{t\ge1}\frac{\mathcal C_2(t)}{K(t)}=\frac{(1-s_*)^2}{s_*},\qquad
\inf_{t\ge0}\frac{K(t)-K(t+2)}{K(t)}=1-s_*^2,$$
其中 `\mathcal C_2(t)=K(t+1)-2K(t)+K(t-1)`。⇒ 对任意 `\theta,c>0`：
$$(\mathrm{SD}_0)_\theta\iff\theta\le1-s_*\iff m\ge-\ln(1-\theta);\qquad
(\mathrm{SDC}_2^*)_c\iff c\le\frac{(1-s_*)^2}{s_*}\iff m\ge\operatorname{arcosh}(1+\tfrac c2);$$
$$(\mathrm{CV})_\theta\iff\theta\le1-s_*^2\iff m\ge-\tfrac12\ln(1-\theta).$$
**证明.** 三个比值分别是 `\varphi_{SD}=1-s`、`\varphi_C=(1-s)^2/s`、`\varphi_{CV}=1-s^2` 在 `\pi_t`（`\varphi_C` 用 `\pi_{t-1}`）下的均值；三者都单调不增，故 `\inf=\lim=\varphi(s_*)`。∎

**`[T]` 推论 3.3（接线到 (D)）.** 若 `(\mathrm{SDC}_2^*)_c` 以 `L`-一致 `c>0` 成立，则
$$\mathrm{supp}\,\widehat\nu_s\subset[0,s_*(c)],\qquad s_*(c)=1+\tfrac c2-\tfrac12\sqrt{c^2+4c},$$
从而 `(E)` 的**结论**以 `s_0=s_*(c)` 成立，`(D)` 在 `|z|<\operatorname{arcosh}(1+c/2)` 内可解，C-2 成立。反向：`(E)_{s_0}` ⇒ `(\mathrm{SDC}_2^*)` 以 `c=(1-s_0)^2/s_0` 成立（因 `\varphi_C` 不增）。**这两个方向的常数映射互逆**。

**`[T]` 注 3.4（有限 `t` 陷阱）.** 三个比值都**单调降**到最佳常数，故**有限 `t` 处的值在最佳常数之上**：有限 `t` 的核验只能**否证**一个声称的常数，永远不能**认证**它（与 `docs/C2R-R2-...md` §4 的"触边测度有限截面假通过"同构）。⇒ 这三个残值的验证本质上都需要 `t\to\infty`（或等价的解析 `L`-一致估计），数值只能在证伪侧使用。

---

## §4 `[T]` 变分上界的正确用途（及一处变量换算更正）

### 4.1 方向：它是全局隙的上界，不是 C-2 的下界

`docs/NEWMECH-16-...md` §4.2/审计 §23.4：对任意 `f\perp\mathbf 1`，
$$\theta_f:=\frac{E_\nu[\Gamma_P(f)]}{E_\nu[f^2]}\ \ge\ \theta^*=1-\lambda_2(P)^2\ \Longrightarrow\ t^{E}_1:=-\ln\lambda_2(P)\ \le\ -\tfrac12\log(1-\theta_f).$$
`[T]`，方向是**上界**（D1 侧）。且 `\lambda_2(P)=\max\{\lambda\in\mathrm{spec}(P):\lambda<1\}` 是**全局**第二谱点；plaquette 通道的 `m=-\ln(\max\mathrm{supp}\,\nu_h)` 满足 `m\ge t^E_1`。⇒ **除非**采用"plaquette 通道最轻"的通道假设（审计 §23.1，`[C]`），该上界**不约束** `m`。

### 4.2 在载体 `h` 上退化

取 `f=h`：`\theta_h=1-K(2)/K(0)=1-\mathbb E[s^2]`，上界变为 `t^E_1\le-\tfrac12\ln(K(2)/K(0))`。但由 `\mathbb E[s^2]\le s_*^2` 得 `-\tfrac12\ln\mathbb E[s^2]\ge m\ge t^E_1`，即这条上界**永远不优于**平凡的 `t^E_1\le m`。⇒ `NEWMECH-16` 的变分上界在**唯一与 `K(t)` 直接相通的试验函数上不产生新信息**；它的全部数值增量来自别的试验函数（如 `q_P-\langle q_P\rangle`），那些是 D1 侧的独立测量。

### 4.3 `[T]` 自由的 plaquette 侧上界（只用 `K(0),K(1)`）

由 `\max\mathrm{supp}\ge` 均值（`\mathbb E[s]\le s_*`）：
$$\boxed{\ m\ \le\ -\ln\frac{K(1)}{K(0)}=-\ln\mathbb E_\nu[s]\ } \tag{4.1}$$
这是**plaquette 通道**的无条件上界，只用已测的 `K(0),K(1)`。在 E-变量里它比"均值能量"上界 `m\le-\mathbb E[\ln s]` 更强（Jensen：`-\ln\mathbb E[s]\le-\mathbb E[\ln s]`）。⇒ 项目里称为"初等界"的那个数若是 `-\mathbb E[\ln s]`，可直接换成 (4.1)。

### 4.4 `[T]` 更正：`t^E_1` 与 `t^h_1` 不能直接相除

`research/cf/_newmech16_upper_bound.md` §2 的表把 NEWMECH 上界 `0.624`（这是 `t^E_1`）与"初等界 `a_0=1-K(1)/K(0)`"（这是 `t^h_1` 的均值上界：`t^h_1\le a_0`）直接比较，得出"β=4 更弱 1.68×"。两者不是同一变量：`t^E_1=-\ln(1-t^h_1)`。同一变量下的正确比较（用该文件的 `R` 与 `a_0`，精确代数）：

| β | `R` | NEWMECH `t^E_1` 上界 | 初等 `t^E_1` 上界 `=-\ln(1-a_0)` | 比 | NEWMECH `t^h_1` 上界 `=1-\sqrt{1-R}` | 初等 `t^h_1` 上界 `a_0` | 比 |
|---|---|---|---|---|---|---|---|
| 1.50 | 0.7131 | 0.6243 | 3.7987 | **6.08×** | 0.4644 | 0.9776 | **2.11×** |
| 4.00 | 0.9612 | 1.6247 | 3.5032 | **2.16×** | 0.8030 | 0.9699 | **1.21×** |

⇒ **同一变量下，β=4 也不是"更弱"**；原文的 1.68× 来自 `0.9699/1.6247`（`t^h` 除以 `t^E`）。"唯一增量窗口是 β=1.5"应撤回。**限定**：(i) 表中比较都需通道假设（4.1）；(ii) β=4 的 `R` 误差 `0.062` 使数值本身不可靠（`1σ` 上端顶到 1），但这是**噪声**问题，与上述**变量**问题独立；(iii) 本表只是把该文件的数按两种变量重算，没有新的数值作业。

### 4.5 `[T]` C-2 侧的唯一用途：证伪闸

通道假设下 `m=t^E_1`。若 `(E)` 以常数 `s_0` 成立，则 `m\ge-\ln s_0`，与 4.1 合起来：
$$s_0\ \ge\ \sqrt{1-R_f}\qquad(\text{任何 } L\text{-一致的 }(E)\text{ 证书都必须满足}).$$
β=1.5、`R=0.7131` ⇒ `s_0\ge0.5356`；等价地，任何声称 `(\mathrm{SD}_0)` 常数 `\theta>0.4644` 或曲率常数 `c>0.4026` 的 `L`-一致证书在该点被**否证**。**这是变分上界在 C-2 侧唯一能当输入的方式：不是给下界，而是给上界来杀假证书。**

---

## §5 判定表：哪条能当输入

| 残值 | `[T]` 内容 | 到 (D) 的接口 | 能否当输入 |
|---|---|---|---|
| `unital P`（`NEWMECH-14` §1） | unital/PF/`\nu`-自伴/同谱 | `K(t)=\langle h,P^th\rangle_\nu`，`h\perp\mathbf 1`；`R_{12}` = `\nu_h` 的 Stieltjes（E-变量） | **能，但只是坐标**：不产生任何界；其"`\lambda=1` 无原子"自动且对 C-2 无效（注 1.3） |
| `\Gamma_P`（`NEWMECH-14` §1） | 耗散恒等式、`\Gamma_P\ge0` | `K(t)-K(t+2)=E[\Gamma_P(P^{t/2}h)]`；∀t 族 = `(CV)`，最佳 `\theta=1-e^{-2m}` | **不能**：单点是二阶矩、对原子盲（注 2.1）；∀t 族 = 靶 |
| `(SD_0)`/曲率（`NEWMECH-12/13`） | 精确等价 C-2（审计 §20/§21） | 常数双射（定理 3.2）；`c\Rightarrow m=\operatorname{arcosh}(1+c/2)\Rightarrow` (D) 在 `|z|<m` 可解（推论 3.3） | **不能**（等价于靶），但**可接线**：谁证出 `L`-一致 `c>0`，(D) 立即闭合 |
| 变分上界（`NEWMECH-16` §4.2） | `t^E_1\le-\frac12\log(1-R_f)` | 方向相反；在 `h` 上退化（4.2）；另有自由上界 (4.1) | **不能**给 C-2；仅作证伪闸（4.5）与 D1 上界 |

**结论一句话：`NEWMECH-12/14/16` 的四个残值里，没有一条是"弱于 C-2 的输入"；`P` 只提供坐标，其余三条与 C-2 精确同强（§3 双射）或方向相反（§4）。** 这与审计 `G1''` 一致，不是新 no-go——它是"这四个对象的适用域"的精确刻画。

---

## §6 不变的缺口与对"新架构"的具体建议

**`[U]` 缺口（`docs/C2R-R1-...md` §6 / `docs/C2R-R2-...md` §6，不变）：**
$$\textbf{(E)}\quad \exists s_0<1\ (L\text{-一致}):\ \sup_{n\ge0}\big(a^{(s)}_n+b^{(s)}_n+b^{(s)}_{n+1}\big)\le s_0\quad\text{或}\quad\textbf{(L1)}:\ a^h_n-b^h_n-b^h_{n+1}\ge\lambda\ (n\ge1).$$
四个残值**不供给**它。§3 的双射说明：任何"从 `(SD_0)`/曲率/`(CV)` 造一个更弱输入"的尝试都只会回到同一个 `m`；`G1''` 下不可用。

**具体下一手（按可执行性排序）：**
1. **证曲率 `(\mathrm{SDC}_2^*)_c` 的 `L`-一致 `c>0`**（最直接）：由定理 3.2 它 `\iff m\ge\operatorname{arcosh}(1+c/2)`，且由推论 3.3 直接给 (D) 的可解性；`c=O(a^2)` 与 D1 相容（审计 §20.4）。
2. **证 `(SD_0)_\theta` 的 `L`-一致 `\theta>0`**：`m=-\ln(1-\theta)`；常数 `O(a)`，物理上最自然（一阶 Dirichlet 型）。
3. **证 `(E)`/`(L1)` 本身**：常数 `s_0` 只需 `1-e^{-m}\le1-s_0`，即 `\theta_{SD}\le1-s_0`；比前两条多一层系数估计。
4. **数值只能做证伪**（注 3.4）：有限 `t` 的三个比值都在最佳常数**之上**；`辅助证明bot1` 的数应报成"在 `t=T` 处的值"，并明确它不构成 `L`-一致证书，除非另给单调性/解析下界。

---

## §7 依赖、引用与证据

- **逐字引用的 `[T]`**：`docs/C2R-13-NONSYNC-COUPLING.md` §1.1（`P`、`\nu`、同谱）；`docs/NEWMECH-14-P-UNITAL-CONDITIONAL-VARIANCE.md` §1（KS、耗散）；`docs/NEWMECH-12-SD-CONTRACTION.md`（`\mathcal C_2` 定义）；`docs/NEWMECH-16-GLOBAL-ARCH.md` §4.2（变分上界）；`docs/AUDIT-NEWMECH-ACID-TEST.md` §20.1（`\operatorname{arcosh}`）、§21.2（`t_0` 无关）、§23.4（方向）、§23.5（通道假设）。
- **本文件新增 `[T]`**：引理 1.1/推论 1.2（载体恒等式与谱测度同一）、定理 3.2（三个常数的精确值与双向映射）、推论 3.3（曲率 ⇒ (D) 可解）、(4.1)（自由 plaquette 上界）、§4.4 的变量换算表。
- **本文件不主张**：C-2 的 `[T]`；`(CV)` 与 C-2 的等价（该条按审计 §21.4 是 `[C]`，需可见性引理；本文件 §2 只用其"∀t 族"读法与 §3 的 `(CV)` 常数定义，后者只依赖 `K(t)`，不依赖可见性）。
- **更正登记**：`research/cf/_newmech16_upper_bound.md` §2/§3 的"β=4 更弱"、"唯一增量窗口 β=1.5"（§4.4）；该文件的**数值本身不改**。未改任何人文件；未跑数值作业（§4.4 的表只是把该文件给出的 `R,a_0` 代入两种变量的换算，`pwsh` 一行算术，未触发 §7.5/§7.7）。`TOOL-FAIL` 0。
- **撤回台账**：已核 `docs/INDEX-CANONICAL.md` §3 的 31 条，本文件未引用其中任何一条；未引用 `FORK1` 的 `m_phys` 方向结论。
