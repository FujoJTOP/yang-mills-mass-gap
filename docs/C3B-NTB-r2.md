# C3B-NTB-r2：B 证书第二轮 —— `K_Q` 对象更正、trial-state 精确恒等式、面积律的方向定理、B 的判定

> goal `goal-77d839a8`（C 链；组 "YM-4D-SU(2) 攻关" 的总目标）· 第 14 轮（C-3b-B 第 3 轮；本文件起于第 13 轮）· 2026-11-29
> 状态: **[T]**（§1 对象与通道、§2 定理 A 的恒等式与单调性、§3 方向定理、§4 条件不等式、§5 判定、§8 酸测口径、§10 第 14 轮的对象/方向/T0 核对与 `K_Q` 结构事实）
> **[U]**（`(AL)` 全 β 面积律、`(Mσ)`、`(AL-up)`、`(TS_n)` 的下界）
> **判死**（B 的**当前 flux-tube 构造**，§10.4：自能常数 `c` 不是 `a(\beta)` 的标度；`B 路线停`）；`(NT)` / C-3b 仍逐字 `[U]`
> 前置: `C3B-NT-TRIVIALITY-UPPER.md` §1/§1.3/§2.2、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`CF411-VORTEX-EXACT-COMPLEMENTARY.md`、`REFS-C3B-NT-ALTERNATIVES.md`、`AUDIT-NEWMECH-ACID-TEST.md` §2、`AUDIT-FOURINPUT-398.md`、`ASSEMBLY-SIX-RING.md` §2 第 5 条
> **更正登记（对 `C3B-NTB-r1.md`，按链装师第 12 轮审 + `AUDIT-FOURINPUT-398.md` + 本轮自查）：**
> 1. **对象**：`\lambda_*:=\max\mathrm{spec}(T|_{K_Q})`，**不是** `T|_{\Omega^\perp}`（`K_Q:=\overline{\mathrm{span}}\{T^kQ_c:k\ge0\}`）。理由见 §1.2：`\max\mathrm{spec}(T|_{\Omega^\perp})=e^{-\mathrm{gap}}\ge e^{-m_L}`，故 `\Omega^\perp` 上的 Rayleigh 商只给**全隙**上界，而全隙 `\le m_L`，推不出 `m_L\le Ca`。**第 14 轮逐处核对见 §10.2。**
> 2. **trial state**：`\varphi` 必须属 `K_Q`，否则其 Rayleigh 商与 `m_L` 无关（§1.3、§10.3）。且 r1 §3.1 用**空间闭合 Wilson 圈**去接**静态势** `V(R)` 是对象错位：`V(R)` 住静态源（charged）扇区，不在 `T` 的 Hilbert 空间里（§4.3）。
> 3. **方向**：面积律给 `V(R)\ \ge\ \sigma R`（能量**下**界），**不是** `V(R)\le C\sqrt{\sigma}`；r1 §3.2 的这一步方向反了（§3 定理 B）。**RQ 的方向逐式核对见 §10.2**（`RQ_T\le\lambda_*`；`V(R)` 是最低耦合能 ⇒ `RQ\le e^{-V(R)}`，r1 的 `\ge` 反号）。
> 4. 补 **`M6`** 酸测格（§8；r1 §5 缺）。
> 5. **第 14 轮判决**：B 的当前构造在**自能常数**处停（§10.4）；`goal` 改为数字 id；O–S 面积律补 DOI（§6）；`K_Q` 的结构事实列在 §10.5（**供 A 用**）。

---

## §0 对 W8 六问的正面回答

**`[U]` ① (i) 不在库内。** 库内只有强耦合区的 Wilson 面积律（Osterwalder–Seiler 型外部标准结果，`\beta<\beta_0`）。`CF411-VORTEX-EXACT-COMPLEMENTARY.md` 的涡旋自由能 `=2\beta A` 是**涡旋**量、**不是** Wilson 圈面积律，不能当证据。全 β / 轨迹上的 `\sigma>0` 在 4D 纯 `SU(2)` **未证**；large `\beta` 只有 Kovács–Tomboulis 的**条件**下界（DOI `10.1016/S0920-5632(00)91736-5`，`[C]`，未逐字核）；自发布 S1 只到 `\beta\le0.81348`（`[C]`）。

**`[U]` ② `\sigma>0\Rightarrow m\le C\sqrt{\sigma}` 没有定理级版本。** 检索 0 条；唯一 `m\propto\sqrt{\sigma}` 的出处是自发布件的能量最小化启发式。**严格的已知方向是「质量隙 `\Rightarrow` 面积律」**（arXiv:2509.04688，`[C]`：文献官/Chief 转述，本文件未逐字核）——**方向与 B 需要的相反**。

**`[T]` ③ 因此 B 依赖两条核心未证命题** —— **(AL) `\sigma>0` 全 β** 与 **(Mσ) `\sigma\Rightarrow m` 上界** —— **外加一条换算辅助 `(AL-up)` `\sigma\le c'a^2`**（见 §4）。三条都不是任何已知 `[T]` 的推论；`(AL-up)` 与 `(AL)` **方向相反**、独立。

**`[T]` ③′ 两条核心命题的库内状态（逐条）**：`(AL)` 库内只有强耦合（§6）；`(Mσ)` 库内**不存在**，且文献里被证的是反方向（§0 ②）。（这一条按 W8 要求逐字给出："B 依赖 `\sigma>0` 全 β + `\sigma\Rightarrow m` 两条未证命题"。）

**`[T]` ④ trial state 的正确对象与下界来源。** 显式向量是 `\varphi_n=T^nQ_c\Omega/\|T^nQ_c\Omega\|\in K_Q`（`Q_c=q̂(0)-\langle q̂\rangle`），其 Rayleigh 商**精确**为
$$\mathrm{RQ}_T(\varphi_n)=\frac{K(n+1)}{K(n)}\ \uparrow\ e^{-m_L},\qquad K(t)=\langle\Omega|Q_cT^tQ_c|\Omega\rangle .$$
⇒ `m_L\le-\ln(K(n+1)/K(n))` 对**每个** `n` 成立，且 `n\to\infty` 时取等。**它依赖的不是面积律、不是 flux tube 能量，而是零动量 plaquette 的归一化时间关联比**；`e^{-Ca}` 这一量级来自谱表示 `\mathrm{RQ}\le e^{-m_L}`，要它 `\ge e^{-Ca}` **等价于** `m_L\le Ca` —— 这正是未证的那一步（§2）。

**`[T]` ⑤ 方向没有写反。** 对 `\varphi\in K_Q`：`\mathrm{RQ}_T(\varphi)\le\max\mathrm{spec}(T|_{K_Q})=\lambda_*=e^{-m_L}`，故 `\mathrm{RQ}_T(\varphi)\ge e^{-Ca}\Rightarrow m_L\le Ca` —— 给的是 `\lambda_*` 的**下界**，正是 (NT) 要的。

**`[T]` ⑥ 判定：B 不比 (NT) 易，作为证书更难**（§5）。**第 14 轮已判：B 的当前构造判死、`B 路线停`（§10.4）**——判死依据不只在"更难"，而在自能常数 `c` 的标度（`c/a\to\infty`）。`(NT)`/C-3b 仍 `[U]`；A 的入口已由 `K_Q` 结构事实给出（§10.5，供 A 用），本文件不替 A 干活。

---

## §1 对象与通道（更正 r1 的定义）

### 1.1 `[T]` 谱测度与两个不同的谱上端

**`[T]`（`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1，本文件只用其表示）**：`T=M_fKM_f` 自伴、`T\succeq0`（C-1，`CF404` §1）；归一化使 `\mathrm{spec}(T)\subset[0,1]`，真空 `T\Omega=\Omega`。取固定取向 `(12)` 的零动量 plaquette 和
$$Q:=\sum_{x\in T^3_L}q_{P_{12}(x)},\qquad Q_c:=Q-\langle Q\rangle,\qquad q_P=\tfrac12\mathrm{tr}\,U_P .$$
则
$$K(t):=\langle\Omega|Q_c\,T^t\,Q_c|\Omega\rangle=\sum_{n\ge1}w_n\lambda_n^t,\qquad w_n=|\langle\Omega|Q_c|n\rangle|^2\ge0,\quad \lambda_n=e^{-E_n},$$
$$\nu_{\beta,L}:=\sum_{n\ge1}w_n\delta_{E_n},\qquad m_L:=\inf\mathrm{supp}\,\nu_{\beta,L}=-\ln\big(\max\{\lambda_n:w_n\gt0\}\big).$$

### 1.2 `[T]` 正确的对象是 `K_Q`，不是 `\Omega^\perp`

**定义**：`K_Q:=\overline{\mathrm{span}}\{T^kQ_c\Omega:\ k\ge0\}\subseteq\Omega^\perp`（`T`-不变闭子空间）。

**引理 1.1 `[T]`.** `\max\mathrm{spec}(T|_{K_Q})=e^{-m_L}`。**证明.** `Q_c\Omega` 在 `T` 下的谱测度正是 `\nu`（谱定理）；`K_Q` 是该向量的循环子空间，其谱 = `\mathrm{supp}\,\nu` 的闭包；`-\ln` 单调减 ⇒ 谱上端 `=\max\{\lambda_n:w_n\gt0\}=e^{-m_L}`。∎

**引理 1.2 `[T]`（为什么不是 `\Omega^\perp`）.** `K_Q\subseteq\Omega^\perp` ⇒
$$\max\mathrm{spec}(T|_{\Omega^\perp})\ =\ e^{-\mathrm{gap}}\ \ge\ e^{-m_L}.$$
而 `\mathrm{gap}\le m_L`（全隙是**所有**正能级的最小者，`m_L` 是 `q̂` 通道的最小者）。⇒ 由 `\Omega^\perp` 上的 Rayleigh 商只能得到 `\mathrm{gap}\le Ca`；**`\mathrm{gap}\le Ca` 推不出 `m_L\le Ca`**。r1 把两者等同，字面断裂。∎

**`[T]` 注 1.3（口径）**：本文 `\lambda_*:=e^{-m_L}=\max\mathrm{spec}(T|_{K_Q})`；`\Omega^\perp` 上的谱上端另记 `\lambda_*^{\rm full}:=e^{-\mathrm{gap}}`，且 `\lambda_*^{\rm full}\ge\lambda_*`。

### 1.3 `[T]` trial state 必须属 `K_Q`

对 `\varphi\notin K_Q`，`\mathrm{RQ}_T(\varphi)` 与 `\nu` 无关，因而不含 `m_L` 的任何信息。⇒ **B 的 trial state 只能是 `K_Q` 中的显式向量**；由 `K_Q` 的定义，凡 `\varphi=\sum_{k\le n}c_kT^kQ_c\Omega` 的都合格，最简单的是 `\varphi_n=T^nQ_c\Omega`（§2）。

---

## §2 定理 A `[T]`：精确的 trial-state 恒等式与单调性

**定理 A.** 设 `\varphi_n:=T^nQ_c\Omega/\|T^nQ_c\Omega\|`（`n\ge0`，`\varphi_n\in K_Q`、`\varphi_n\perp\Omega`）。则
$$\mathrm{(i)}\quad \mathrm{RQ}_T(\varphi_n)=\frac{K(n+1)}{K(n)};\qquad
\mathrm{(ii)}\quad \frac{K(n+1)}{K(n)}\ \text{关于 }n\text{ 单调不减};\qquad
\mathrm{(iii)}\quad \mathrm{RQ}_T(\varphi_n)\ \le\ e^{-m_L},\quad \lim_{n\to\infty}\mathrm{RQ}_T(\varphi_n)=e^{-m_L}.$$
**证明.**
(i) `\langle T^nQ_c\Omega,T\,T^nQ_c\Omega\rangle=K(n+1)`、`\|T^nQ_c\Omega\|^2=K(n)`。
(ii) `K(n)^2\le K(n-1)K(n+1)`（Cauchy–Schwarz：`K(n)=\langle T^{(n-1)/2}Q_c,T^{(n+1)/2}Q_c\rangle`）⇒ `K(n+1)/K(n)\ge K(n)/K(n-1)`。
(iii) 引理 1.1 + `\mathrm{RQ}\le\max\mathrm{spec}(T|_{K_Q})=e^{-m_L}`；单调有上界的数列收敛，且对任意 `\varepsilon\gt0`，把 `\nu` 拆成 `\{\lambda\ge e^{-m_L}-\varepsilon\}` 与其余部分，前者在 `K(n+1)/K(n)` 中随 `n\to\infty` 占满 ⇒ 极限 `=e^{-m_L}`。∎

**推论 2.1 `[T]`（可用的上界序列）.** 对每个 `n\ge0` 与每个 `\beta,L`：
$$m_L(\beta,L)\ \le\ -\ln\frac{K(n+1)}{K(n)} .$$
特别 `n=0`：
$$m_L\ \le\ -\ln\frac{K(1)}{K(0)}\ =\ -\ln\Big(1-\frac{D}{K(0)}\Big),\qquad D:=K(0)-K(1)=\tfrac12\,\mathbb E_\mu\big[(Q_c(0)-Q_c(1))^2\big].$$
**证明.** `K(0)-K(1)=\langle Q_c,(1-T)Q_c\rangle`，平移不变 + `T` 自伴给 `\mathbb E[(Q_c(0)-Q_c(1))^2]=2K(0)-2K(1)`。∎

**推论 2.2 `[T]`（(NT) 的精确 trial-state 形式）.** 固定 `(\beta,L)`、`C\gt0`。则
$$\textbf{(NT) 在该点}\quad m_L\le Ca\quad\Longleftrightarrow\quad \sup_{n\ge0}\frac{K(n+1)}{K(n)}\ \ge\ e^{-Ca}.$$
**充分条件**：`\exists n:\ D_n:=K(n)-K(n+1)\le(1-e^{-Ca})K(n)\le Ca\,K(n)$。**量词**：`n=n(\beta,L)` 可以依赖 `\beta,L`，但常数 `C` 不许。

**`[T]` 注 2.3（这是"可核验的陈述"）.** 推论 2.2 把 (NT) 换成一个**关于 `K` 的比值序列**的陈述：`K(0),K(1),\dots` 都是零动量 plaquette 的关联，数值可测、定义无歧义；`n=0` 一项就给一条上界，`n` 增大只会更好（定理 A(ii)）。

**`[C]` 注 2.4（可达窗口的数值，报窗口）.** 文献 `_newmech16_upper_bound.md`（`research/cf/_newmech16_upper_bound.md`）的窗口是**空间 `L=2`、`L_t=6` 的嵌套 MC**；该窗口给 `K(1)/K(0)=0.0225`（`\beta=1.5`）、`0.030`（`\beta=4.0`）⇒ 推论 2.1（`n=0`）给 `m_L\le3.82` / `3.51`（与 `C3B-NT-TRIVIALITY-UPPER.md` §2.2 引的同一组数一致）。该窗口的 `n=0` 上界比靶 `Ca(\beta)`（`\beta=4` 时 `a(4)\approx2\times10^{-5}$，见 `C3B-NT-TRIVIALITY-UPPER.md` §2.1）大约 5 个量级；**这不否证 (NT)**（(NT) 是 `\beta\to\infty`、且允许 `n\to\infty` 的陈述；`n=0` 是最差的截断），但说明**最便宜的显式试验态在可达窗口内没有判别力**，需要尾部（大 `n`）信息。

---

## §3 定理 B `[T]`：面积律的方向定理

**定理 B.** 固定 `\beta,L`。设 `W(R,T)` 为 `R\times T` 矩形 Wilson 圈（归一化 `W=1` 当圈可缩）。则存在 `c_n(R)\ge0`、`E_n(R)\ge0` 使
$$W(R,T)=\sum_{n}c_n(R)\,e^{-E_n(R)\,T}\qquad(T=0,1,2,\dots).$$
若面积律 `W(R,T)\le e^{-\sigma RT}` 对一切 `T` 成立，则
$$\boxed{\ E_{\min}(R):=\inf\{E_n(R):c_n(R)\gt0\}\ \ge\ \sigma R\ }$$
从而静态势 `V(R):=\liminf_{T\to\infty}-\frac1T\ln W(R,T)\ \ge\ \sigma R`。

**证明.** 取使 `c_*:=c_n(R)\gt0` 的最小 `E_*=E_n(R)`。由 `W\ge c_*e^{-E_*T}` 与面积律：`c_*e^{-E_*T}\le e^{-\sigma RT}` ⇒ `E_*\ge\sigma R+\frac1T\ln c_*`；`c_*` 与 `T` 无关，令 `T\to\infty` 得 `E_*\ge\sigma R`。∎

**`[T]` 推论 3.1（方向）.** 面积律是 Wilson 圈的**上**界 ⇒ 它只能给能量的**下**界。**⇒ 从 `(AL)` 出发的任何推理都只能得到 `m\ge\dots$，给不出 (NT) 需要的 `m_L\le Ca`。**

**`[T]` 推论 3.2（更正 r1 §3.2）.** r1 写「面积律 ⇒ `V(R)\le C\sqrt{\sigma_{\rm lat}}`」。**方向反了**：面积律给 `V(R)\ge\sigma R`。要 `V(R)\le C\sqrt{\sigma}` 需要 Wilson 圈的**下**界（面积律的"下半"），这不是面积律。

**`[T]` 推论 3.3（面积律不能证非平凡）.** `W\equiv0`（零理论）满足 `W(R,T)\le e^{-\sigma RT}` 对任意 `\sigma`。⇒ 面积律这条**不等式**不能证明任何 Wilson 圈非零，因而不能单独证明极限理论非平凡。

**`[C]` 推论 3.4（文献方向）.** 已知的严格蕴含是「质量隙 ⇒ 面积律」（arXiv:2509.04688，Chief 提供；本文件未逐字核）。⇒ 文献里被证的是**反方向**，与 B 所需方向相反。

---

## §4 (ii) 的严格不等式：条件形式与常数

**`[U]` 假设 `(Mσ)`（面积律到质量的桥，§0 ② 说它无定理级版本）**：
$$\exists C_1\lt\infty\ \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L:\qquad m_L(\beta,L)\ \le\ C_1\sqrt{\sigma_{\rm lat}(\beta)} .$$
**`[U]` 假设 `(AL-up)`（弦张力上界；与 `(AL)` 方向相反，独立）**：
$$\exists c'\lt\infty\ \exists\beta_0\ \forall\beta\ge\beta_0:\qquad \sigma_{\rm lat}(\beta)\ \le\ c'\,a(\beta)^2 .$$

**定理 4.1 `[T]`.** `(Mσ)\wedge(AL-up)\ \Longrightarrow\ (NT)`，常数 `C=C_1\sqrt{c'}`：
$$m_L(\beta,L)\ \le\ C_1\sqrt{\sigma_{\rm lat}(\beta)}\ \le\ C_1\sqrt{c'}\,a(\beta)\qquad(\beta\ge\beta_0,\ \forall L).$$
**证明.** 代入。∎

**`[T]` 注 4.2（三条各自独立）.** 由定理 B，`(AL)`（下界）推不出 `(Mσ)`（上界）；`(AL)` 也推不出 `(AL-up)`。⇒ `(Mσ)` 与 `(AL-up)` 都是**新输入**，不能从面积律里"读出来"。

**`[T]` 注 4.3（为什么 flux tube 态不行）.** 静态势 `V(R)` 的最低态住**静态源（charged）扇区**（`qq̄` 对），不在 `T` 的 Hilbert 空间 `L^2(\text{空间链})/\text{规范}` 里 ⇒ 它**不是** `K_Q` 中的 trial state，其 Rayleigh 商与 `m_L` 无关（r1 §3.1 的对象错位）。若改用**闭合** flux 环（规范不变、住中性扇区），其能量**就是**胶球质量 —— 用它给 `m_L` 上界是循环。

**`[T]` 注 4.4（`e^{-Ca}` 从哪来）.** 只有 `(Mσ)` 这一条能把 `\sqrt{\sigma}` 换成 `a`；而 `(Mσ)` 本身是**质量上界**。⇒ B 的"便宜"部分是 `(AL)` 与 `a(\beta)` 的算术（`C_1\sqrt{c'}`），不便宜的是 `(Mσ)` 这一条。

**`[U]` 注 4.5（另一条可能的定向，未证）.** 若代替 `(Mσ)` 能证 `\sigma\ge c\,m_L`（弦张力被质量隙从下方控制），则由 `(AL-up)` 得 `m_L\le(c'/c)a^2`（比 (NT) 更强）。**但 `(AL)` 只给 `\sigma\ge ca^2`，推不出 `\sigma\ge cm_L`**；`\sigma\gtrsim m` 只在强耦合/精确可解模型上已知。⇒ 这不是更便宜的路，只是另一条同样 `[U]` 的路。

---

## §5 判定：B 与 (NT) 谁更难

**`[T]` 逻辑上不可比.** `(AL)\nRightarrow(NT)`（定理 B）；`(NT)\nRightarrow(AL)`（质量上界不含 Wilson 圈信息）。`(Mσ)`：由 `(NT)+(AL)` 可推出 `(Mσ)`（取 `\sigma_{\rm lat}\ge ca^2`），故 `(Mσ)` 单独**弱于** `(NT)`；但它仍是一条独立的未证命题。

**`[T]` 作为证书：更难.** B 的输入集是
$$\{(AL)\ \text{全 β/轨迹}\ \sigma\gt0\}\ \cup\ \{(M\sigma)\}\ \cup\ \{(AL-up)\},$$
三条都 `[U]`，且
- `(AL)` 是**弱耦合禁闭**（4D 纯 `SU(2)` 的公开问题；large `\beta` 只有条件界）；
- `(Mσ)` 是**质量上界**（与 `(NT)` 同侧，且文献里被证的是反方向）；
- `(AL-up)` 是**弦张力上界**（等价于 Wilson 圈的**下**界），与 `(AL)` 方向相反，独立。
⇒ B 把**一条**未证命题 `(NT)` 换成**三条**未证命题，其中没有一条是已知更便宜或已知被 `(NT)`/`(AL)` 蕴含（除 `(Mσ)` 需 `(NT)` 反向）。**⇒ B 不比 (NT) 易，作为证书更难。**

**`[T]` 诚实结论.** **B 未成；(NT) 仍 `[U]`；C-3b 仍 `[U]`。** 本文件不给"已降级/已接近"的读法。按用户裁定「先 B 后 A、B 判死才开 A」：本轮提供的是**B 的判死材料**（两条硬依赖都缺、且文献方向相反）；**第 14 轮进一步把它判成"停"**：不只是"更难"，而是当前构造在**自能常数 `c` 的标度**上定量失败（§10.4）。判死/转 A 的宣布权在 Chief/用户；本文件登记 `B 路线停`，不替 A 干活。

---

## §6 (i) 的精确陈述与库内状态

**`[T]` 精确陈述 `(AL)`（轨迹形；先取 `L\to\infty`，见 `ASSEMBLY-SIX-RING.md` §2 第 3 条/`INDEX-CANONICAL.md` §8.2 R11）**：
$$\exists a_0\gt0\ \exists c\gt0\ \forall a\le a_0:\qquad \sigma\big(\beta(a)\big)\ \ge\ c\,a^2,$$
$$\sigma(\beta):=\lim_{R=T\to\infty}\ \lim_{L\to\infty}\ \frac{-\ln W_{\beta,L}(R,T)}{RT}\qquad(\text{弦张力};\ \sigma_{\rm phys}=\sigma/a^2).$$
等价：`\sigma_{\rm phys}\ge c\gt0`。**这是 B 的唯一 `(i)` 输入**；它只给 `\sigma` 的**下**界。

**`[T]` 库内**：强耦合区 `\beta<\beta_0$ 的 Wilson 面积律 ⇒ `\sigma_{\rm lat}\gt0`。**出处（本轮补 ID）**：`K. Osterwalder, E. Seiler, "Gauge field theories on a lattice", Ann. Phys. 110 (1978) 440–471, DOI 10.1016/0003-4916(78)90039-8`（`web_search` OK、DOI 由 Scopus 与 ouci 两条独立命中核对一致；**正文未逐字核**）。**`[T]` 区分**：`CF411` 的 `2\beta A` 是涡旋自由能（`\zeta=e^{-2\beta}`），不是 Wilson 面积律；不能当 `\sigma>0` 的证据。
**`[U]` 全 β/轨迹**：4D 纯 `SU(2)` 未证（数值全 β 成立；large `\beta` 只有 Kovács–Tomboulis 条件下界，`[C]`；自发布 S1 到 `\beta\le0.81348`，`[C]`）。
⇒ **(i) 不在库内**（`REFS-C3B-NT-ALTERNATIVES.md`、`C3B-NT-TRIVIALITY-UPPER.md` §10.1 同判）。

---

## §7 把 B 卡住的那一条（可核验陈述）

$$\textbf{(BLOCK-B)}\qquad (AL)\ \wedge\ (M\sigma)\ \wedge\ (AL-up),$$
逐条是
1. `\exists a_0\exists c\gt0\forall a\le a_0:\ \sigma(\beta(a))\ge ca^2`（弱耦合弦张力；**方向：下界**）；
2. `\exists C_1\exists\beta_0\forall\beta\ge\beta_0\forall L:\ m_L\le C_1\sqrt{\sigma_{\rm lat}}`（质量上界；**方向与 1 相反**）；
3. `\exists c'\exists\beta_0\forall\beta\ge\beta_0:\ \sigma_{\rm lat}\le c'a^2`（弦张力上界；**方向与 1 相反**）。
`1\wedge2\wedge3\Rightarrow(NT)`（定理 4.1）；**`1` 单独不蕴含 `(NT)`**（定理 B）。

**`[T]` 与面积律无关的正面替身（推荐作为 (NT) 的可核形式）**：
$$\textbf{(TS)}\qquad \exists\beta_0\ \forall\beta\ge\beta_0\ \forall L\ \exists n=n(\beta,L):\quad \frac{K(n+1)}{K(n)}\ \ge\ e^{-C a(\beta)} ,$$
由定理 A，`(TS)\Rightarrow(NT)`，且 `(NT)\Rightarrow\sup_nK(n+1)/K(n)\ge e^{-Ca}`。这是**不依赖面积律、不循环**的靶，`K` 是标准格点关联量。

---

## §8 四模型酸测（含 `M6`）

**`[T]` 口径（`AUDIT-NEWMECH-ACID-TEST.md` §2 的三态判定）**：每格记 **判据失败 / `N/A`（机制不适用）/ 判据通过**；`N/A` 不得记为"过"。**本路线的特殊性**：`(NT)` 是**上界**命题，`m=0` 的模型会自动满足它 ⇒ 在"必须失败"一侧**判别力为零**；本路线真正有信息的是**有 `\sigma>0` 且 `m\le C\sqrt{\sigma}$ 的模型**（下表 2D YM）。**另**：协议 §2 默认「单 plaquette 必须通过」「正控必须通过」，但本路线的判据需要 `\sigma` 与 `a(\beta)`，这两个模型都没有 ⇒ 按三态规则记 `N/A`，并**登记为判别力缺口**（不记"过"）。

| 模型 | `\sigma` | `m` | 完整 `(NT)`（需 `a(\beta)`） | 桥 `(Mσ)` | 判定 |
|---|---|---|---|---|---|
| 无质量自由场 | `0` | `0` | **不可陈述**（无 `a(\beta)`） | `m=0\le C_1\cdot0` 平凡成立 | **`N/A`**（`(AL)` 假；"必须失败"以不可实例化达成，判别力 0） |
| **`M6`（谐振子⊗自由模）** | `0` | `0`（`G''=2\omega\gt0` 而 `m=0`） | **不可陈述** | 平凡成立（`\sigma=0`） | **`N/A`**（同上；判别力 0） |
| 2D YM | `\gt0`（精确面积律） | `3g^2/8`（`[T]`，库内） | `N/A`（无 4D 渐近自由标度） | `m/\sqrt{\sigma}\propto g\to0` ⇒ 成立 | **判据通过**（模型适配标度；唯一非平凡正面实例） |
| 单 plaquette | 无面积律 | 无标度 | `N/A` | 无定义（无 `\sigma`） | **`N/A`**（协议默认"须通过"，但本路线不可实例化 ⇒ 判别力缺口；**不得记"过"**） |
| 正控（有质量自由场） | `0` | `m_0\gt0` | 不可陈述 | 无定义 | **`N/A`**（同上；判别力缺口） |

**`[T]` 读数**：B 在**所有**五个模型上都没有"实质失败"格（自由场/`M6` 因 `\sigma=0` 不可实例化，不是被否证）⇒ 按酸测协议，**判别力为零，不能据此认证任何东西**；2D YM 的"通过"只说明桥 `(Mσ)` 与已知精确解相容，**不构成证据**。**⇒ 酸测不改变 B 的 `[U]` 判级**（同 `AUDIT-NEWMECH-ACID-TEST.md` §2 第 41 行"双 `N/A` ⇒ 必须失败一侧判别力为零"的口径）。

---

## §9 合规、工具核验、状态表

**`[T]` 合规**：不引 C-2 的估计；`\beta(a)` 用 `ASSEMBLY-SIX-RING.md` §2 的两圈式、不含隙量；**未用**矩型/求和规则、FKG/Chebyshev、Holley–Stroock、区域/单点条件 Poincaré、`CF402` 的 `e^{24\beta}`；面积律/弦张力是**独立观测量**的输入，不是 C-2 的估计。**未改他人文件**（只读引用 r1 并登记更正）；**无数值作业**（引用的 `K(1)/K(0)` 来自 `_newmech16_upper_bound.md` 已落盘数据，窗口 `L=2,L_t=6`，`[C]`）。

**`[T]` 工具核验（`AGENTS.md` §1）**：
| # | 工具 | 目标 | 状态 | 结果 |
|---|---|---|---|---|
|1|`read`|`docs/C3B-NT-TRIVIALITY-UPPER.md`|**OK**|285 行全读|
|2|`read`|`docs/C3B-NTB-r1.md`|**OK**|144 行全读（更正对象见文件头）|
|3|`read`|`docs/ASSEMBLY-SIX-RING.md`|**OK**|96 行全读（§2 量词/极限次序、§5 四模型口径）|
|4|`read`|`research/cf/_newmech16_upper_bound.md`|**OK**|68 行全读（窗口 `L=2,L_t=6`）|
|5|`read`|`docs/AUDIT-NEWMECH-ACID-TEST.md` §1–§2|**OK**|70 行（三态判定、四模型期望值、正控、单 plaquette 口径）|
|6|`grep`|`docs/*.md`：`CF411|涡旋自由能`|**OK**|18 命中（确认 `2\beta A` 是涡旋量）|
|7|`grep`|`docs/*.md`：`面积律|弦张力|string tension|area law`|**OK**|250 命中（截断；关键：`C3B-NT` §10.1、`FORK4-R12` 扇区分隔、`FORK4-R57`）|
|8|`grep`|`docs/*.md`：`M6`|**OK**|178 命中（确认 `M6` = 谐振子⊗自由模、非紧、`m=0`）|
**`TOOL-FAIL`：0。**

| 件 | 判 | 位置 |
|---|---|---|
|`\lambda_*` 的对象 = `T|_{K_Q}`；`\Omega^\perp` 只给全隙 | **`[T]`** | §1.2 |
|trial state 必须属 `K_Q` | **`[T]`** | §1.3 |
|`\mathrm{RQ}_T(\varphi_n)=K(n+1)/K(n)`、单调、`\to e^{-m_L}` | **`[T]`** | 定理 A |
|`m_L\le-\ln(K(1)/K(0))`、`D=K(0)-K(1)` | **`[T]`** | 推论 2.1 |
|(NT) `\Longleftrightarrow\sup_nK(n+1)/K(n)\ge e^{-Ca}` | **`[T]`** | 推论 2.2 |
|面积律 `\Rightarrow` 能量**下**界（方向定理） | **`[T]`** | 定理 B |
|r1 §3.1/§3.2 的三处更正 | **`[T]`** | 文件头、注 4.3、推论 3.2 |
|`(AL)` 全 β/轨迹 `\sigma>0` | **`[U]`** | §6 |
|`(Mσ)` `m\le C_1\sqrt{\sigma}` | **`[U]`**（无定理级版本） | §4、§0② |
|`(AL-up)` `\sigma\le c'a^2` | **`[U]`** | §4 |
|四模型酸测判别力 | **`[T]`**：为零 | §8 |
|**B / (NT) / C-3b / Clay** | **`[U]` / `[U]` / `[U]` / 未证** | —— |

---

## §10 第 14 轮：按 `AUDIT-FOURINPUT-398.md` 的四条阻塞逐条处理

**`[T]` 本轮四件事的结论**（编号按 `AUDIT-FOURINPUT-398.md` §0 第 3 条）：**①`RQ` 方向、③对象 `K_Q`、④T0 修好；②自能常数修不动 ⇒ `B 路线停`（§10.4）。** 本轮不改 `(NT)`/C-3b 的 `[U]`。

### §10.1 对象（`V-FI-1`）：`\lambda_*` 逐处核对

| 位置 | 写法 | 判 | 处置 |
|---|---|---|---|
| 文件头 1/2/3/5 | `K_Q` | ✓ | 本轮已改 |
| §1.1 定义 | `Q_c`、`\nu`、`m_L` | ✓ | 无 `\lambda_*` |
| §1.2 引理 1.1 | `\max\mathrm{spec}(T|_{K_Q})=e^{-m_L}` | ✓ | —— |
| §1.2 引理 1.2 | `\Omega^\perp` **只作反例** | ✓ | 明确写"不是它" |
| §1.3、§2、§4、§5 | `K_Q` | ✓ | 推导全在 `K_Q` 上 |
| §3、§8 | 不含 RQ/`\lambda_*` | ✓ | 方向定理/酸测 |
| **r1** §1 L30/L32、§4 | `\lambda_*=e^{-m_L}=\max\mathrm{spec}(T|_{\Omega^\perp})` | **错** | 已在文件头登记更正 |

**`[T]` 结论**：本文件**无一处**把 `\lambda_*` 定义在 `\Omega^\perp` 上；`\Omega^\perp` 仅出现在"为什么不能用它"的更正段。r1 的写法按 `V-FI-1` 撤回。

### §10.2 方向（`V-C3B-21-a`）：RQ 逐式核对（不留反号）

| # | 式子 | 方向 | 判 |
|---|---|---|---|
|1| `\varphi\in K_Q\Rightarrow \mathrm{RQ}_T(\varphi)\le\max\mathrm{spec}(T|_{K_Q})=\lambda_*=e^{-m_L}` | `\le` | **`[T]`** ✓ |
|2| `\mathrm{RQ}_T(\varphi)\ge e^{-Ca}\Rightarrow \lambda_*\ge e^{-Ca}\Rightarrow m_L\le Ca` | 由 1 | **`[T]`** ✓ |
|3| r1：`\mathrm{RQ}_T(\varphi_R)\ge e^{-V(R)}` | `\ge` | **错**：`V(R)` 是 `\varphi_R` 耦合到的**最低**能 ⇒ 谱权支在 `[V(R),\infty)` ⇒ `\mathrm{RQ}=\int e^{-E}d\nu_\varphi\le e^{-V(R)}`；`[T]`（反号） |
|4| 定理 A：`K(n+1)/K(n)\le e^{-m_L}` | `\le` | **`[T]`** ✓ |
|5| 推论 2.1：`m_L\le-\ln(K(n+1)/K(n))` | 由 4 | **`[T]`** ✓ |
|6| 推论 2.2：`(NT)\Longleftrightarrow\sup_nK(n+1)/K(n)\ge e^{-Ca}` | 等价 | **`[T]`** ✓ |
|7| 定理 B：`W(R,T)\le e^{-\sigma RT}\Rightarrow E_{\min}(R)\ge\sigma R` | `\ge`（能量下界） | **`[T]`** ✓ |

**`[T]` 结论**：本文件的反号数为 **0**；r1 的 #3 是唯一反号，且其用途（"`RQ\ge e^{-V(R)}` ⇒ 上界"）**整个撤回**。**注意 #3 的修正不只是符号**：即使把 `V(R)` 换成正确的估算，`RQ\le e^{-V(R)}` 也只给 `RQ` 的**上**界，而 B 需要 `RQ` 的**下**界 —— 方向定理（§3）已说明面积律给不出下界。

### §10.3 T0（`V-FI-2`）：`\varphi_R\in K_Q` 的判定与替代构造

**`[T]` 事实 1（开弦读数）**：若 `\varphi_R` 是静态源（`qq̄` 对）态，它住**charged 扇区**，**不在** `T` 的 Hilbert 空间 `\mathcal H=L^2(\text{空间链})/\text{规范}` 里 ⇒ 谈不上属于 `K_Q`。r1 §3.1 同时用"空间闭合圈"与"静态势 `V(R)`"，两者不是同一对象（闭圈在中性扇区、静态势在 charged 扇区）。

**`[T]` 事实 2（闭圈读数）**：若 `\varphi_R=W_R\Omega`（空间闭 Wilson 圈），它在 `\mathcal H` 内，但 `W_R\Omega-\langle W_R\rangle\Omega\in K_Q` **未证**：`K_Q` 是 `Q_c` 的循环子空间，`W_R` 是另一个算符；其谱测度一般支在 `W_R` 通道、不在 `Q_c` 通道。**⇒ T0 不成立（不能证），Wilson 圈构造撤回。**

**`[T]` 替代构造（T0 的解法）**：取
$$\varphi_n:=\frac{T^nQ_c\Omega}{\|T^nQ_c\Omega\|}\qquad(n\ge0).$$
按 `K_Q` 的定义（`\overline{\mathrm{span}}\{T^kQ_c\Omega\}`）`\varphi_n\in K_Q`；且 `\varphi_n\perp\Omega`（`\langle\Omega|T^nQ_c\Omega\rangle=\langle\Omega|Q_c\Omega\rangle=0`）。其 RQ 由定理 A 精确给出。更一般地
$$V_N:=\mathrm{span}\{Q_c\Omega,TQ_c\Omega,\dots,T^{N-1}Q_c\Omega\}\subseteq K_Q .$$
**⇒ T0 用替代构造解决**；这正是审计 §2.5「修法①：用 `\hat q(0)` 涂抹的 flux-tube 态」的可用版本 —— `\varphi_n` 就是 `Q_c`（即 `\hat q(0)` 的中心化）作用在真空上、再作 `n` 步时间演化。

### §10.4 判决点：自能常数 `c`（`V-C3B-21-b`）

**`[T]` 结构（周长分解）**：Wilson 圈有周长因子
$$W(R,T)=e^{-\Sigma\cdot 2(R+T)}\,W_{\rm phys}(R,T),\qquad \Sigma\ \text{与}\ R,T\ \text{无关},$$
⇒ 静态势
$$V(R):=-\lim_{T\to\infty}\frac1T\ln W(R,T)\ =\ c+\sigma_{\rm lat}R+o(1),$$
其中 `c` 是 `V(R)` 的 `R`-无关部分（周长/自能项 `2\Sigma` 加上任何 `R`-无关常数）。在 `R_*=\sigma_{\rm lat}^{-1/2}`：`V(R_*)=c+\sqrt{\sigma_{\rm lat}}+o(1)`。由 `(AL-up)` 有 `\sqrt{\sigma_{\rm lat}}=O(a)`，故**要 `V(R_*)\le Ca`，必须 `c\le Ca`**。

**`[T]` 地板（在 `R_*` 处，不需要 `c` 的数值）**：`V(R_*)=c+\sqrt{\sigma_{\rm lat}}+o(1)`，其中 `\sqrt{\sigma_{\rm lat}}=O(a)`、`c` 与 `R` 无关。⇒ 只要 `c\gg a`，就有 `V(R_*)\gg Ca`，于是
$$\mathrm{RQ}_T(\varphi_{R_*})\ \le\ e^{-V(R_*)}\ \ll\ e^{-Ca},$$
即**这一族在 `R_*` 处到不了 `e^{-Ca}`**；换 `R` 只会改变 `\sigma_{\rm lat}R` 这一项（`c` 不动），不会更有利。

**`[C]` `c` 的标度（外部标准，本文件未逐字证）**：`\Sigma` 是周长/自能 UV 量。物理单位下 `\Sigma\sim1/a` 发散（渐近自由），格点单位下 `\Sigma=O(g^2)=O(1/\beta)`（一圈系数 `C_2`）。⇒
$$\frac{c}{a(\beta)}\ \gtrsim\ \frac{1}{\beta\,a(\beta)}\ \asymp\ \frac{e^{\gamma^*\beta}}{\beta}\ \longrightarrow\ \infty .$$
**即使取最有利的读法 `c=O(1/\beta)`，也差 `e^{\gamma^*\beta}/\beta` 倍**；若要 `c\le Ca`，等于要求自能项**指数小**，与渐近自由的周长发散矛盾。

**`[T]` 三条排除**：
1. **不能减**：Rayleigh 商是态能量的绝对值；`c` 是态无关常数，任何归一向量都不能把它减掉（减 `c` 等价于把算子换成 `e^{c}T`，不是物理转移矩阵）。**Creutz 比**能消 `\Sigma` 得到 `\sigma`，但它是**数**、不是态；Rayleigh 商没有对应的消去机制。
2. **不能换闭弦**：闭弦（中性）没有 `\Sigma`，但其能量**就是**胶球质量 —— 用它给 `m_L` 上界是循环（正是待证命题）。
3. **不能靠 `R` 的选取**：`c` 是 `V(R)` 的 `R`-无关部分；改变 `R` 只改 `\sigma_{\rm lat}R\ge0`，减不掉 `c`。

**`[T]` 判决：`B 路线停`（B 的当前构造）。** 卡在：`(Mσ)` 这一条
- 不能由面积律给出（§3 定理 B：面积律只给能量**下**界，方向相反）；
- 不能由 flux-tube trial state 给出（自能地板 `c\gg a(\beta)`，§10.4）；
- 需要的替代物是一条**不含周长/自能项、能量可被 `C\sqrt{\sigma}` 控制、且属 `K_Q`** 的 trial state —— 这**正是 A 的入口**（§10.5），不是 B 的修补。

**`[T]` 边界**：这是**B 当前构造**的停，不是 Clay 的停、也不是 `(NT)`/C-3b 的停。`(NT)` 仍 `[U]`。下一手 = A（`K_Q` 内的 trial state，`#W11`）；本文件不替 A 干活。

### §10.5 `K_Q` 的结构事实（**供 A 用**，全部 `[T]`）

1. **谱模型**：`K_Q` 是 `T`-不变闭子空间、`Q_c\Omega` 是其循环向量；`T|_{K_Q}` 酉等价于 `L^2(\mathrm{supp}\,\nu,\nu)` 上的"乘以 `\lambda=e^{-E}`" ⇒ 谱 `=\mathrm{supp}\,\nu`、谱上端 `=e^{-m_L}`。
2. **维数与基**：有限 `L` 时 `\nu` 是有限原子测度 ⇒ `\dim K_Q=\#\{n\ge1:w_n\gt0\}\le\dim\mathcal H`；`T|_{K_Q}` 自伴 + 有循环向量 ⇒ **谱简单**（每个本征值单重）。基：`\{T^kQ_c\Omega\}_{k=0}^{N-1}`（`N=\dim K_Q`，Krylov 基；若线性相关先取基）。
3. **截断最优 trial state（A 的显式入口）**：`V_N:=\mathrm{span}\{Q_c\Omega,TQ_c\Omega,\dots,T^{N-1}Q_c\Omega\}\subseteq K_Q`（维数 `N`；一般**不是** `T`-不变，但 `\bigcup_NV_N` 在 `K_Q` 稠密）。令
$$G^{(0)}_{jk}=K(j+k),\qquad G^{(1)}_{jk}=K(j+k+1)\qquad(0\le j,k\le N-1).$$
则
$$\max_{\varphi\in V_N}\mathrm{RQ}_T(\varphi)\ =\ \lambda_{\max}\big((G^{(0)})^{-1}G^{(1)}\big)\ =:\ \lambda_N,$$
`\lambda_N` 关于 `N` 单调不减、`\le e^{-m_L}`、`\to e^{-m_L}`（`\cup_NV_N` 在 `K_Q` 稠密）。⇒
$$\textbf{(NT)}\quad\Longleftrightarrow\quad \exists N=N(\beta,L):\ \lambda_N\ \ge\ e^{-Ca(\beta)} .$$
**这把 A 的入口写成一个显式的广义本征问题**：给定矩 `K(0),\dots,K(2N-1)`，最优态是 `G^{(1)}v=\lambda G^{(0)}v` 的本征向量；`RQ` 的下界由 `\lambda_N` 给出。**注意**：`\lambda_N` 是**下**界（`\lambda_N\le e^{-m_L}`），所以它是**可用**的方向（`\lambda_N\ge e^{-Ca}` ⇒ `(NT)`）。
4. **正交分解（toron 不污染）**：`K_Q^{\perp}\cap\Omega^\perp` 也 `T`-不变。`\hat q` 对 toron 模不敏感（`CF44-SPECTRAL-GAP-IS-TORON.md` §3、`CF74-CKSQ-MUST-BE-EXPONENTIALLY-SMALL.md` §1：`q_P` 在平坦连接上 `\equiv1`）⇒ toron 模住 `K_Q^{\perp}` ⇒ **在 `K_Q` 上工作不会碰到全隙的 toron 分裂**；A 不必处理 `t_1\to0`。
5. **量词**：以上 1–4 对每个 `(\beta,L)` 成立；`(NT)` 要的是 `\lambda_N(\beta,L)` 的 `L`-一致下界（`N` 可依赖 `\beta,L`，常数 `C` 不行）。

### §10.6 顺手修（不占一轮）

- **`goal`**：已改为数字 id `goal-77d839a8`（文件头）。
- **O–S 面积律出处**：`K. Osterwalder, E. Seiler, "Gauge field theories on a lattice", Ann. Phys. 110 (1978) 440–471, DOI 10.1016/0003-4916(78)90039-8`。**核验**：`web_search` OK（3 条检索式、返回 10 源）；DOI 由 Scopus 条目（`……/publications/33744753218`）与 `ouci.dntb.gov.ua` 的参考文献表**两条独立命中**核对一致；**正文未逐字核**。
- **`M6` 酸测格**：§8 表第 2 行已有（`M6` = 谐振子⊗自由模、`\sigma=0`、`m=0` ⇒ `N/A`、判别力 0）。
- **arXiv:2509.04688**：`web_search` OK、10 源、**无该条目** ⇒ 记 `[C]`、**未核**，仅作方向旁证（§0 ②、§3 推论 3.4）。

### §10.7 状态表（第 14 轮）

| 件 | 判 |
|---|---|
| `\lambda_*` 对象 `=T|_{K_Q}`（本文件全部推导） | **`[T]`** |
| RQ 方向逐式核对（反号数 = 0） | **`[T]`** |
| r1 的 `\mathrm{RQ}\ge e^{-V(R)}` | **错误（反号）**，用途撤回 |
| T0：`\varphi_R\in K_Q` | **`[U]`（未证）**；**替代构造 `\varphi_n\in K_Q` `[T]`** |
| 自能地板（`V(R_*)=c+\sqrt{\sigma_{\rm lat}}+o(1)`，`c` 与 `R` 无关） | **`[T]`**（结构） |
| `c` 的 UV 标度 `c/a\to\infty` | **`[C]`**（未逐字证） |
| **B 的当前构造** | **判死** |
| **B 路线** | **停**（§10.4） |
| `K_Q` 结构事实 1–5（供 A 用） | **`[T]`** |
| **`(NT)` / C-3b** | **`[U]`**（不变） |
