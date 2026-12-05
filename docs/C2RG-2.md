# C2RG · 第 2 轮：`(M1'b)` 的**显式**扰动稳定性，与 `(M2a)` 的**精确陈述**（含 Balaban 接口）

> goal `goal-77d839a8`（C 链 · C-2 攻坚 · 有限层尺度归纳）· 第 2 轮 · 2026-11-29
> 状态: **`[T]`**（§1 引理 A：锚的扰动稳定性，显式常数；§2 引理 C：率的端点归约；§3 预算算术；§4 四模型）· **`[U]`**（`(E1)` 可达、`(E2)/(SC)` 端点邻域、`(E3)` 通道恒等；C-2 本体）
> 前置: `docs/C2RG-1.md` §1–§3、`docs/CF407-DOBRUSHIN-2-15.md` §1/§2/§5、`docs/AUDIT-CF407-NADJ.md` §3/§5.2/§5.4、`docs/CF415-BE-THEOREM.md` §1/§4、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/C3B-NT-TRIVIALITY-UPPER.md` §9.2–§9.5、`docs/CF405-CONTINUUM-GAP-QUANTIFIED.md` §1
> 若本文件推翻了某结论：**见 §0.2 更正登记（三条）**。不改任何他人文件；C-2 仍 `[U]`；六环等级不变。
> 正文缩写：`C2RG-1`=`C2RG-1.md`、`CF407`=`CF407-DOBRUSHIN-2-15.md`、`AUDIT-NADJ`=`AUDIT-CF407-NADJ.md`、`CF415`=`CF415-BE-THEOREM.md`、`CF430`=`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`、`C3B-NT`=`C3B-NT-TRIVIALITY-UPPER.md`、`CF405`=`CF405-CONTINUUM-GAP-QUANTIFIED.md`。

---

## §0 本轮的两个可核验句子

### 0.1 句子一（`[T]`，锚的扰动稳定性）

> 设 `S=\beta_*S_W+\delta S`，`\beta_*>0`，定义**局部振荡范数**
> $$\|\delta S\|_{\rm loc}:=\sup_{e}\ \sup_{\xi}\ \operatorname{osc}_{U\in SU(2)}\Big[\sum_{X\ni e}\delta\Phi_X(U;\xi)\Big]$$
> （`X` 跑遍含链 `e` 的连通支撑；`\xi` 为其余链的构形；`\operatorname{osc}=\max-\min`）。则
> $$\boxed{\ c(S)\ \le\ 9\big(\beta_*+\|\delta S\|_{\rm loc}\big)\ },$$
> 其中 `c(S)` 是 Dobrushin 系数；故当 `9(\beta_*+\|\delta S\|_{\rm loc})<1` 时
> $$\boxed{\ m_L(S)\ \ge\ c_0\Big(1-9\big(\beta_*+\|\delta S\|_{\rm loc}\big)\Big)\qquad(\forall L)\ }.$$
> **推论（显式 `(M1'b)`）：** `\beta_*=\frac1{36}`、`\|\delta S\|_{\rm loc}\le\frac1{36}` ⇒ `m_L(S)\ge\frac{c_0}{2}`。若误差只是 plaquette 型（`\delta S=\sum_P\delta\varphi_P`），充分条件是**逐 plaquette 系数误差 `\le\beta_*/12=\frac1{432}`**（因 `\|\delta S\|_{\rm loc}\le12\max_P\|\delta\varphi_P\|_\infty`）。
> **这就是「一步块化的误差 → 锚变差多少」的闭式：锚 `c_*` 的损失恰为 `9c_0\cdot\|\delta S\|_{\rm loc}`，斜率 `9c_0`，与 `L`、与 `k` 都无关。**

### 0.2 句子二（`[T]` 归约 + `[U]` 精确命题：(M2a)）

> **率不需要轨迹一致。** 由 `C2RG-1` §1.2 的换单位恒等式，`m_0=(a(\beta)/a(\beta^{(K)}))m_K`；且 `a(\beta^{(K)})\le a_{\max}:=a(q/\gamma_*)=0.3003\,\Lambda^{-1}` 对一切 `\beta^{(K)}\ge0`。故
> $$\boxed{\ m_L(\beta)\ \ge\ \frac{a(\beta)}{a_{\max}}\cdot m_L(S_K)\ },$$
> ——**强形只需端点** `S_K` 落在锚邻域里，**不需要**沿轨迹的任何一致界，也**不需要** `(M2c')` 的窄落点窗（过冲只会使 `\beta^{(K)}` 更小、锚更强）。
> 于是 `(M2a)`（块化类闭合）的**最小精确内容**是三条，逐字如下（`§2` 给量化形式）：
> $$\textbf{(E1)}\ K(\beta)\le\lfloor\log_bL\rfloor;\qquad \textbf{(E2)}\ \|S_K-\beta^{(K)}S_W\|_{\rm loc}\le\tfrac1{18}-\beta^{(K)};\qquad \textbf{(E3)}\ \inf\operatorname{supp}\nu^{(K)}=b^K\inf\operatorname{supp}\nu .$$
> `(E1)` 是可达性（`\iff L\gtrsim1/a(\beta)`），`(E2)` 是**端点**强耦合邻域（用 `(SC)` 化归），`(E3)` 是通道恒等。**沿轨迹的 ball-invariance（Balaban 意义上的全程一致稳定性）不是 C-2 的必需输入**，只在证 `(E1)` 的耦合轨迹时用，且只在 `\beta_k\ge\beta_0` 段用（§2.5）。

### 0.3 更正登记（三条）

| # | 被更正的对象 | 现文 | 更正 | 依据 |
|---|---|---|---|---|
**R2-1** | 本轮 brief 的 `K\approx\log_2L` | `K` 的上限 `\lfloor\log_bL\rfloor` 被当成 `K` 本身 | **作废**。正确：`K(\beta)=(\beta-\beta_*)\gamma_*/\ln b`，`b=2` 时每步 `\Delta\beta=8b_0\ln2=0.257512`，故 `K(\beta)\asymp3.882\,\beta`；`K\le\lfloor\log_bL\rfloor\iff L\gtrsim1/a(\beta)` 是**同一堵墙**但身份不同：前者是**步数**，后者是**可达性**。本文件追加一条锐化：**率完全不经过 `K`**（§0.2、§2.2） | `C2RG-1` §1.4/§3.2；本轮算术核（§5.2） |
**R2-2** | 本轮 brief 与 `CF407` §5 的 `m_L(\beta_*)\ge c_0(1-7.5\beta_*)`、窗 `\beta_*<2/15` | `7.5\beta_*`、`2/15`、`N_{\rm adj}=15` | **作废**。正确：`N_{\rm adj}=18`、`c(\beta)\le9\beta`、**`\beta_*<1/9`**。`CF407` §4 的 Fisher`=4` 为笔误（应为 `\mathrm{Cov}=I/4`），`H\le\delta^2/8` 终值不变 | `AUDIT-NADJ` §3（组合证明+枚举）、§5.2（修正式）、§5.4（笔误）；同一结论见 `docs/AUDIT-C3B-INTERFACE.md` §15 `V-C3B-16` |
**R2-3** | **我自己** `C2RG-1` §1.2（1.1）的无条件 `[T]` | 「`m_k=b^k m_0` 是恒等式」 | **降为「`[T]` + 旁条件 `(E3)`」**：换单位搬运的是**物理质量**；`m_k` 是**粗格点 plaquette 算符**的谱测度下确界，它在细格点理论里对应 `b\times b` Wilson 圈通道。两者相等当且仅当该通道耦合到**最轻 `0^{++}` 态**（无对称性禁戒，一般成立）。若不成立则只有 `m_K>b^Km_0`，方向错（给上界）。`C2RG-1` 命题 1.1 与 §0 的 `\Longleftrightarrow` 应读作「条件于 `(E3)`」 | 本文件 §2.3。`C2RG-1` 正文不改（`CLAUDE.md` §6.1.2） |

---

## §1 `[T]` 引理 A：锚的扰动稳定性（显式常数）

### 1.1 设定

`\Lambda` 为 `L^4` 环面，链集 `\mathcal E`。作用量 `S=\sum_X\Phi_X`，`X` 跑遍连通链集（`|X|=4` 即 plaquette），规范不变、反射正。对链 `e`：

$$S_e(U;\xi):=\sum_{X\ni e}\Phi_X(U_e{=}U;\ \text{其余链}{=}\xi),\qquad \mu_e^S(dU\,|\,\xi)\ \propto\ e^{-S_e(U;\xi)}dU .$$

`\mu_e^S` 是 `e` 上的单链条件分布（其余链 `\xi` 固定）。`c(S)` 为 Dobrushin 系数：
$$c(S):=\sup_{e}\ \sum_{\ell'\ne e}\ \sup_{\xi,\,\xi'\ \text{仅在}\ \ell'\ \text{不同}}\ \mathrm{TV}\big(\mu_e^S(\cdot|\xi),\mu_e^S(\cdot|\xi')\big).$$

记 `S_0=\beta_*S_W`；`S_W` 用 `\frac12\mathrm{Re\,tr}` 约定（`AUDIT-NADJ` §6 第 1 行，无额外 `N` 因子）。

### 1.2 三个 `[T]` 工具

**(i) 指数族的精确二阶式.** 对势 `f,g`（`\mu_f\propto e^{-f}`），令 `f_t=(1-t)f+tg`、`\varphi(t)=\ln\int e^{-f_t}`。则
$$H(\mu_f\|\mu_g)=\int_0^1(1-t)\,\mathrm{Var}_{\mu_{f_t}}(g-f)\,dt\ \le\ \tfrac12\sup_t\mathrm{Var}_{\mu_{f_t}}(g-f).\tag{1.1}$$
（`H=\varphi(1)-\varphi(0)-\varphi'(0)`，`\varphi''(t)=\mathrm{Var}_{\mu_{f_t}}(g-f)`。此式与 `AUDIT-NADJ` §5.2 的 `H=\int_0^1(1-t)\delta^\top\mathrm{Cov}_{A+t\delta}\delta\,dt` 同一式。）

**(ii) Popoviciu.** `\mathrm{Var}_\mu(h)\le\operatorname{osc}(h)^2/4`（任何概率测度，`\operatorname{osc}=\max-\min`）。

**(iii) vMF 的协方差.** 若 `f=u\cdot A`（`u\in S^3\cong SU(2)`，`|u|=1`），则 `\mathrm{Cov}_{\mu_A}(u)\preceq\frac14 I`（`AUDIT-NADJ` §5.2 的严格步：横 `m(\kappa)/\kappa\le1/4`、纵 `m'(\kappa)\le1/4`，端点 `\kappa\to0` 取等），故
$$\mathrm{Var}_{\mu_{A_t}}(u\cdot\Delta A)\ \le\ |\Delta A|^2/4 .\tag{1.2}$$

**(iv) Pinsker.** `\mathrm{TV}\le\sqrt{H/2}`。

**(v) 邻链计数 `N_{\rm adj}=18`**，且每条邻链与 `e` **恰共一张** plaquette（`AUDIT-NADJ` §3 引理 3.1–3.3，组合证明 + 独立枚举 + 第三路复跑，三路一致）。

### 1.3 证明（五行）

取 `\xi,\xi'` 仅在 `\ell'\ne e` 不同。TV 是度量，插入 `S_0` 的条件分布：

$$\mathrm{TV}\big(\mu_e^S(\cdot|\xi),\mu_e^S(\cdot|\xi')\big)\ \le\ \underbrace{\mathrm{TV}\big(\mu_e^S(\cdot|\xi),\mu_e^{S_0}(\cdot|\xi)\big)}_{(\alpha)}\ +\ \underbrace{\mathrm{TV}\big(\mu_e^{S_0}(\cdot|\xi),\mu_e^{S_0}(\cdot|\xi')\big)}_{(\beta)}\ +\ \underbrace{\mathrm{TV}\big(\mu_e^{S_0}(\cdot|\xi'),\mu_e^S(\cdot|\xi')\big)}_{(\alpha')}.$$

- `(\alpha),(\alpha')`：势差为 `(\delta S)_e(\cdot;\xi)`（差一个常数），`\operatorname{osc}\le\|\delta S\|_{\rm loc}=:\eta`。由 (1.1)+(ii) 得 `H\le\eta^2/8`，Pinsker 给 `\mathrm{TV}\le\eta/4`。
- `(\beta)`：两端都是 vMF，参数 `A(\xi)=\beta_*\sum_{P\ni e}m_P(\xi)`。改 `\xi_{\ell'}` 只改**一张** `m_P`（引理 3.3）⇒ `|\Delta A|\le2\beta_*`。由 (1.1)+(iii) 得 `H\le(2\beta_*)^2/8=\beta_*^2/2`，Pinsker 给 `\mathrm{TV}\le\beta_*/2`。

对 `\ell'` 求和（至多 18 条），再对 `e,\xi` 取上确界：

$$c(S)\ \le\ 18\Big(\frac{\eta}{4}+\frac{\beta_*}{2}+\frac{\eta}{4}\Big)\ =\ 9(\beta_*+\eta).$$

若 `9(\beta_*+\eta)<1`，Dobrushin 唯一性定理（`CF407` §5 步 2 引用的标准 `[T]`）给 `L`-一致指数聚簇，速率 `\ge c_0(1-c(S))\ge c_0(1-9(\beta_*+\eta))`；由 `CF430` §1/§4 定理 4.1，聚簇速率 `m` ⇒ `\nu([0,m])=0` ⇒ `m_L(S)\ge m`。∎

**`L`-一致性：** `c(S)` 是 `\sup_e` 的**局部**量（每个 `e` 至多 18 项），与体积无关；Dobrushin 的聚簇速率对有限体积测度逐字成立（同一耦合论证），故 `\forall L`。**与 `k` 无关**：`c(S_k)\le9(\beta^{(k)}+\eta_k)` 对每个 `k` 独立成立。

### 1.4 常数表与窗口（显式）

| `\beta_*` | `9\beta_*` | `\eta` 上限（保 `m\ge c_0/2`） | 逐 plaquette 误差上限 `\eta/12` |
|---|---|---|---|
`1/36=0.02778` | `0.2500` | `1/36=0.02778` | `1/432=0.002315` |
`1/72=0.01389` | `0.1250` | `1/24=0.04167` | `1/288=0.003472` |
`1/144` | `0.0625` | `7/144=0.04861` | `7/1728=0.004051` |

读法：**允许的一步块化误差与耦合 `\beta_*` 同量级**（表第一行 `\eta\le\beta_*`）。这条要求比"微扰误差 `O(\beta^2)`"宽得多 —— `(M1'b)` 因此确实是这条链上**最便宜**的一环。

**"块化后仍在强耦合区"的显式条件**（任务书要求）：就是 `9(\beta_*+\eta)<1`，即 `c(S)<1`。写成窗口：
$$\beta^{(k)}\ \in\ [0,\ 1/9)\quad\text{且}\quad \eta_k\ <\ \frac{1-9\beta^{(k)}}{9}.\tag{1.3}$$
`(1.3)` 不是"另加前提"，它就是 Dobrushin 区 `c<1` 的定义；`\beta` 窗口上端 `1/9` 是 `[T]`（`AUDIT-NADJ` §5.2），不是 `2/15`。

### 1.5 为什么选 Dobrushin 锚、不选 `CF415` 的 BE 锚

1. **稳定性可得**：引理 A 只需 TV 度量 + (1.1) + Popoviciu + Pinsker，全是初等 `[T]`，**不在禁区**。
2. **BE 锚的扰动稳定性要 `Holley–Stroock`**：`CF415` 是 `\mathrm{Hess}V\succeq-24\beta g` 型 LSI（`CF415` §1），把 LSI 从 `\beta_*S_W` 搬到 `S` 的标准手段正是 Holley–Stroock 扰动引理 —— **本项目禁区**（`CLAUDE.md` §5.1「已耗尽范式」+ 任务书禁区表）。故 BE 路在本项目**没有合法的稳定性证明**，不是"较差"，是"不可用"。
3. 窗口 `1/9>1/12`（`AUDIT-NADJ` §7：`CF415` 的 `1/12` 不受 `N_{\rm adj}` 更正影响，仍为独立第二路），且 `\beta\to0` 时 `m\to c_0>0`（`CF407` §6）。

**⇒ `CF415` 保留为"锚本身"的独立第二证明（`C2RG-1` §2.1(b)），但不承担稳定性。**

---

## §2 `(M2a)` 的精确陈述

### 2.1 耦合空间、范数、以及"截断到几阶"

**空间 `\mathcal A`（不截断）。** 全部规范不变、反射正、支撑连通且有限的作用量
$$S=\sum_{X}\Phi_X,\qquad X\ \text{连通链集},\ |X|\in\{4,6,8,\dots\},$$
即 **Wilson 项 + 一切被规范不变性与格点对称性允许的多 plaquette / 圈项**（`|X|=4` 时除 Wilson 外还含 `q_P^2` 型；`C3B-NT` §9.1 的 `[T]`：单参数 Wilson 族对精确块化**不闭合**，故必须用 `\mathcal A`）。

**两个范数（各有各的用处，不可混）：**
$$\|S\|_{\rm loc}:=\sup_e\sup_\xi\operatorname{osc}_U S_e(U;\xi)\quad(\text{引理 A 消费});\qquad \|S\|_\kappa:=\sup_e\sum_{X\ni e}\|\Phi_X\|_\infty\,e^{\kappa|X|}\quad(\text{聚合物展开消费}).$$
关系：`\|S\|_{\rm loc}\le 2\|S\|_{\kappa=0}\le 2\|S\|_\kappa`。**引理 A 只用 `\|\cdot\|_{\rm loc}`，这是本条链能绕开"全程 `\|S\|_\kappa` 一致界"的原因。**

**截断阶数：`(M2a)` 的命题本身不需要截断。** 精确边缘化 `B_b` 在 `\mathcal A` 上逐点有定义（有限 `L`，积分有限），`\mathcal A` 对 `B_b` **按定义封闭**。所以"类闭合"的**全部内容**是**范数界**，而不是"是否封闭"。任何有限阶截断（`|X|\le N`、或 character 展开到 `j\le J`、或圈展开到 `n` 阶）都只是**估计手段**，只在 `(E2)` 的证明里出现；它的代价在 §2.4 算清。

### 2.2 `[T]` 引理 C：率的端点归约（为什么不需要全程一致）

**`[T]` 引理 C.** 设 `S_K` 是 `\beta S_W` 经 `K` 步精确块化所得，`\beta^{(K)}:=\pi(S_K)`。则对一切 `L`：
$$m_L(\beta)\ \ge\ \frac{a(\beta)}{a_{\max}}\cdot\Big[m_L(S_K)-0\Big],\qquad a_{\max}:=a(q/\gamma_*)=0.300296\,\Lambda^{-1}.$$
**证明.** `C2RG-1` §1.2 的换单位恒等式给 `m_0=(a(\beta)/a(\beta^{(K)}))m_K`（条件于 `(E3)`，§2.3）。`a(\beta)=\Lambda^{-1}e^{-\gamma_*\beta}\beta^{q}` 在 `\beta=q/\gamma_*=0.15659` 取唯一极大 `a_{\max}=0.300296\Lambda^{-1}`（`AUDIT-NADJ` §13.3-1 已记 `a` 在 `\beta<0.157` 非单调）⇒ `1/a(\beta^{(K)})\ge1/a_{\max}` ⇒ 结论。∎

**三条推论（都是 `[T]` 记账，且都改变了依赖图）：**

1. **率不经过 `K`。** `K` 只进 `(E1)`（可达性），不进常数。`K(\beta)\asymp3.882\beta` 是**步数**事实，不是率事实。这也澄清了 brief 的 `K\approx\log_2L`：`\lfloor\log_bL\rfloor` 是 `K` 的**上限**，两者相等只在临界体积；`K\le\lfloor\log_bL\rfloor\iff b^{K(\beta)}\le L\iff L\gtrsim1/a(\beta)`（差 `O(1)` 常数）。
2. **`(M2c')` 的窄落点窗不是质量约束。** 若首次跨越过冲到 `\beta^{(K)}<\beta_*`，则 `m_L(S_K)\ge c_0(1-9\beta^{(K)}-9\eta_K)` **更强**，且 `a(\beta^{(K)})\le a_{\max}` 不变 ⇒ 结论不变差。`(M2c')` 只在"想要 `\beta^{(K)}` 恰为 `\beta_*`、以便把率写成 `a(\beta)` 的精确倍数"时才是必需；本路不需要这个精确倍数。**⇒ `(M2c')` 从 C-2 的依赖表里去掉一项**（它仍属 `(M3-up)`/`(NT)` 的需求，`C3B-NT` §9.5，`[U]`，本文件不动）。
3. **轨迹只在 `(E1)` 里出现，且只以"单调下降 + 有正下界"的形式出现**，不以"步长精确"的形式出现（§2.5）。

### 2.3 三条 `(E1)(E2)(E3)` 的量化形式

**(E1) 可达性 `[U]`.** `\exists L_0(\beta)\ \forall L\ge L_0(\beta)\ \exists k\le\lfloor\log_bL\rfloor:\ \pi(S_k)\le\beta_c`，且 `L_0(\beta)=b^{K(\beta)}\asymp1/a(\beta)`。写成 `C3B-NT` §9.4 的形式：需要（i）`\pi(B_bS)\le\pi(S)`（沿轨迹不增），（ii）在紧区间 `[\beta_c,\beta_0]` 上有正下界（否则可能渐近停住），（iii）无其它不动点。**注意 (ii) 只要求"正下界"，不要求下界等于 `8b_0\ln b`。**

**(E2) 端点强耦合邻域 `[U]`.** 令 `\beta_c` 由 `(SC)` 给出，则
$$\textbf{(E2)}\qquad \|S_K-\beta^{(K)}S_W\|_{\rm loc}\ \le\ C_{SC}\,\beta^{(K)}\quad\text{对}\ \beta^{(K)}\le\beta_c,\qquad 18(1+C_{SC})\beta_c\le1.$$
末式与引理 A 联立：`9(\beta^{(K)}+\eta_K)\le9(1+C_{SC})\beta^{(K)}\le\frac12=\frac{9}{18}` ⇒ `m_L(S_K)\ge c_0/2`。取 `C_{SC}=1` 即 `\beta_c=1/36`；取 `C_{SC}=3` 即 `\beta_c=1/72`。

> **`(E2)` 的可核验性来自它是端点命题，不是轨迹命题。** 它只问：**在 `\beta_c` 处，精确块化像的"非 Wilson 部分"占 plaquette 系数的比例是否 `\le C_{SC}`。** 这是强耦合展开的**一个数**，不是多尺度控制。

**(SC) 把 `(E2)` 化归为一条强耦合收敛命题 `[U]`.** 存在 `\beta_c^{\rm SC}>0` 与 `C_{SC}<\infty`，使对一切由 Wilson 作用量（任意 `\beta`）精确块化所得的 `S`：
$$\pi(S)\le\beta_c^{\rm SC}\ \Longrightarrow\ \Big\|S-\pi(S)S_W\Big\|_{\rm loc}\ \le\ C_{SC}\,\pi(S).\tag{SC}$$
**这是 `(E2)` 的唯一内容，也是"块化把强耦合区映进强耦合区"的精确形式。** 自然的证明路线（供 `辅助证明bot1`/后续轮）：把 `S` 写成连通聚合物的和（`X\ni e` 的聚合物，活度 `\sim\beta^{|X|}`，因数为连通覆盖的计数），得 `\sum_{X\ni e}\|\Phi_X\|_\infty\le C\sum_{n\ge2}c^n\beta^n=O(\beta^2)`，于是 `C_{SC}=\sup_{\beta\le\beta_c^{\rm SC}}O(\beta)=O(1)`。**`C_{SC}` 是与 `\beta` 无关的几何级数常数**，这是它唯一需要的性质。

**(E3) 通道恒等 `[C]`（更正 `C2RG-1` §1.2 的 `[T]`）.** `\inf\operatorname{supp}\nu^{(k)}=b^k\inf\operatorname{supp}\nu^{(0)}`。理由：`m_k` 是**粗格点 plaquette** 的谱测度下确界，在细格点里它是 `b\times b` Wilson 圈算符的通道；换单位恒等式搬的是**物理质量**，故需要该圈与**最轻 `0^{++}` 态**有非零重叠（无对称性禁戒：标量道无选择定则）。若失败，只有 `m_K>b^Km_0`（给上界，方向错）。**判 `[C]`**：一般成立、库内无逐字证明。

### 2.4 截断预算（任务书要求：把 `O(1)` 换成 `C_0`，给 `d` 与 `C_0` 的关系）

设块化被实现为截断映射 `B^{(N)}`（`N`=`|X|` 上限 / character 阶），每步的**乘性质量损失**为 `d_k\in(0,1]`：`m_k=(d_k/b)m_{k+1}`。由 `C2RG-1` (1.5)：

$$\ln m_0=\ln m_K-\gamma_*(\beta-\beta_*)-\sum_{k<K}\ln\frac1{d_k},\qquad \gamma_{\rm eff}=\gamma_*+\frac{\sum_{k<K}\ln(1/d_k)}{\beta-\beta_*}.$$

**预算：** 目标是 `m_0\ge c\,a(\beta)`。由 `m_0\ge(a(\beta)/a_{\max})c_*e^{-\sum\ln(1/d_k)}`，**充分条件是**
$$\boxed{\ C_0:=\sum_{k<K}\ln\frac1{d_k}\ \le\ \ln\frac{c_*}{c\,a_{\max}}\ }$$
最自然的选择「总损失不超过一个因子 2」（`c=c_*/(2a_{\max})`）给
$$\boxed{\ C_0\ \le\ \ln2=0.693147\ }$$
**单步要求：** 若 `d_k\equiv d`，则 `K\ln(1/d)\le\ln2` ⇒
$$\boxed{\ d\ \ge\ e^{-\ln2/K}=2^{-1/K},\qquad 1-d\ \le\ \frac{\ln2}{K}=\frac{\ln2\cdot\ln b}{\gamma_*(\beta-\beta_*)}=\frac{0.17846}{\beta-\beta_*}\ }$$
（`b=2`、`\gamma_*=2.69171`、`\ln2\cdot\ln2=0.48045`；与 §5.2 的 `0.17846` 一致到 5 位）。数值：`\beta=1/2.5/10/20` 给 `1-d\le0.184/0.0722/0.0179/0.0089`。

**两个通道的强弱对比（这是本轮的一个定量结论）：**

| 通道 | 要求 | `\beta=2.5` 时的数值 | 需要 `\beta` 级相对精度 |
|---|---|---|---|
质量通道（本节） | `1-d_k\le0.17846/(\beta-\beta_*)` | `0.0722` | `1/\beta` |
落点通道（若坚持 `(M2c')`） | `\varepsilon_\beta\le\Delta/(4K)`，`\Delta=\beta_*/2` | `8.9\times10^{-4}` | `1/\beta`（系数小 `80\times`） |

**⇒ 质量通道比落点通道宽 `\approx80` 倍。** 而由 §2.2 第 2 条，落点通道本可不进 C-2 的依赖表 ⇒ **截断误差不是本路的约束点**；约束点是 `(E2)`。

### 2.5 与 Balaban 型 UV 控制的**确切接口**

**估计（一条）：** 局域化 `R`-运算的源界。据 `docs/FORK4-R181-BALABAN-MAY-COVER-HUV.md` 的逐字转述（Balaban 原文**未逐字核**，CMP 109/110/119/122 付费墙）：
$$\textbf{(BAL)}\qquad S_k=\beta_kS_W+R_k,\qquad \|R_k(X)\|\ \le\ C_R\,g_k^{\kappa_0}e^{-\kappa\,d_k(X)}\quad(\kappa_0,\kappa>0).$$

**量词序：** `\exists\beta_0\ \exists C_R,\kappa,\kappa_0\ \forall\beta\ge\beta_0\ \forall k\le K_{\rm UV}\ \forall X`（有限体积、对 `L` 一致、对 `k` 一致）。**与 `(E1)` 需要的量词序逐项相同**：`\forall\beta\ge\beta_0\ \forall L\ \forall k`。这是接口成立的全部依据。

**本路从 `(BAL)` 消费什么、不消费什么：**

| 项 | 消费？ | 说明 |
|---|---|---|
`\beta_k` 的标量轨迹（`\beta_k\ge\beta_0` 段） | **是** | 只需单调下降 + 正下界；`(BAL)` 的 `1+O(g_k^2)` 修正足以给 |
`R_k` 的范数 → `\|\cdot\|_{\rm loc}` | **是（一次性）** | `\|R_k\|_{\rm loc}\le2C_Rg_k^{\kappa_0}\sup_e\sum_{X\ni e}e^{-\kappa d_k(X)}=O(g_k^{\kappa_0})`，几何和收敛 |
质量 / `\mathrm{Hess}` / 谱 | **否** | `(BAL)` 不具备质量内容；本文件不用（与 `docs/FORK4S-R235-IDENTITY-AND-TYPE-GAP.md` §3 的"类型鸿沟"一致：本路不跨那个鸿沟，只借 `\beta_k` 的轨迹） |
沿轨迹的 ball-invariance | **否**（§2.2 引理 C） | 这是本文件相对"全套 Balaban"的**减法** |

**残余段（精确计数）：** `(BAL)` 在 `g_k^{\kappa_0}\lesssim1` 时可用，即 `\beta_k\gtrsim\beta_0=O(1)`。取 `\beta_0=1`：
$$N_*=\Big\lceil\frac{\beta_0-\beta_c}{8b_0\ln2}\Big\rceil=\Big\lceil\frac{1-1/36}{0.257512}\Big\rceil=4 .$$
**⇒ 接口缺口 = 有限 4 步、耦合区间 `\beta_k\in[0.0278,\,1]` 的块化。** 这 4 步既不在弱耦合（`g^2=O(1)`）也不在强耦合收敛半径内（`\beta` 不够小），**但按 §2.2/§2.5，它们只需满足 `(E1)` 的"单调下降 + 正下界 + 无其它不动点"，不需要步长精确、不需要范数界。** 这是本轮把"Balaban 全套"压到最小的位置。

### 2.6 若 `(E2)` 成立 / 若不成立

- **成立 ⇒** 本路闭合到：`C-2` 强形对 `L\ge L_0(\beta)\asymp1/a(\beta)`，常数 `c=c_0/(2a_{\max})=1.665\,c_0\Lambda`；字面 `\forall L` 仍需 `C2RG-1` §3.3 的小体积补段（`[U]`，非 `(GLUE)`）。
- **不成立 ⇒** 缺口**只**在 `(SC)`：`\beta_c` 处精确块化像的非 Wilson 部分占 `\pi(S)` 的比例超过 `1/(18\beta_c)-1`。这是**一个可算的数**（强耦合聚合物展开的几何级数常数），不是多尺度困难。**此时不许把缺口改写成"需要 Balaban"**—— Balaban 只覆盖残余段之前的 `\beta_k\ge\beta_0`，覆盖不了 `(SC)`。

---

## §3 `[T]` 四模型试金石（含 M6）

**被测机制 = (A) 引理 A（Dobrushin 系数 `c` 对作用量扰动的连续性）+ (B) 引理 C（端点归约）+ `(E1)(E2)`。**

| 模型 | 已知精确事实 | (A) 的读数 | (B) 的读数 | 判 |
|---|---|---|---|---|
**无质量自由场**（`d=4` 高斯） | `m=0`；`b_0=0`（无渐近自由） | 单点条件分布的 Dobrushin 系数 `c=\sum_{y\sim x}\frac1{2d}=2d\cdot\frac1{2d}=1` **恰为 1** ⇒ 假设 `c<1` **不成立** ⇒ 不产假隙 ✓ | 无 `\beta`-流（高斯不动点，无 `\pi` 下降）⇒ `(E1)` 失败 | **正确沉默 ✓** |
**有质量自由场** `M>0`（正控） | `m=M>0` | `c=2d/(2d+M^2)<1` ⇒ 结论成立、给正下界 ✓ | 同上，无流；但 `(E2)` 的类比"距 Wilson 的偏差 = `M^2` 项"可控 | **通过 ✓** |
**M6**（谐振子 `\otimes` 自由模） | `G''=2\omega>0` 而 `m=0`（自由模连续谱到 0） | 两因子非紧；自由模因子的 `c=1` ⇒ 总 `c\ge1` ⇒ **假设失败**。**关键：机制不读 `G''`**，故不把 `G''>0` 误读成隙 ✓ | 自由模无 `\beta`、无 Wilson 作用量 ⇒ `(E2)` 无定义 | **正确沉默 ✓（缺 M6 视为没做，本行即 M6）** |
**2D YM** | `m=3g^2/8>0`、`L`-一致；超可重整、`b_0=0` | 每链 2 张 plaquette ⇒ 邻链 6 条；`|\Delta A|\le2\beta`（2D 同理）⇒ `c\le6\cdot\frac{2\beta}{4}=3\beta<1`（`\beta<1/3`）⇒ 在其窗口内给正下界 ✓ | `(E2)` **精确成立且 `\eta=0`**：Migdal 的精确解给 `S_k=\beta^{(k)}S_W` **逐字**（2D 类精确闭合）⇒ `C_{SC}=0` ⇒ `(SC)` 成立且不靠任何估计 ✓ | **通过 ✓**（模型适配标度：用 `g^2`、不用 4D `a(\beta)`） |
**单 plaquette**（4 链 1 plaquette） | 0 维，无 `L`、无流；条件律 `q=0` | 无邻链（`N_{\rm adj}=0`）⇒ `c=0`，机制空转 | 无尺度、无 `K` ⇒ `(E1)(E2)` 不适用 | **`N/A`（不得记"过"）** |

**`[T]` 酸测结论：** free(无质量) 与 M6 两格**都失败**（不是 `N/A`）—— 判别力来自"`c=1` 恰在边界、假设不成立"，与 `G''` 无关，故**不与 `C2RG-1` §5 的 `G''` 判据重复、也不冲突**。2D YM 通过且 `\eta=0`（说明 `(E2)` 不是空条件：它在唯一可解规范理论里逐字成立）。单 plaquette 记 `N/A`。**⇒ 过酸测。**

---

## §4 判级表

| 件 | 判 | 位置 |
|---|---|---|
引理 A：`c(S)\le9(\beta_*+\|\delta S\|_{\rm loc})` | **`[T]`** | §1.3（(1.1)+Popoviciu+vMF 协方差+18 邻链） |
显式 `(M1'b)`：`\beta_*,\eta\le1/36\Rightarrow m_L\ge c_0/2` | **`[T]`** | §1.4 |
强耦合区条件写成 `9(\beta_*+\eta_k)<1`、窗 `[0,1/9)` | **`[T]`** | (1.3) |
`CF407` 的 `7.5\beta_*/2/15` 作废、改 `9\beta_*/1/9` | **`[T]`**（引 `AUDIT-NADJ`） | §0.3 R2-2 |
引理 C：率不经过 `K`；`m_0\ge(a(\beta)/a_{\max})m_K` | **`[T]`** | §2.2（+`(E3)`） |
`K(\beta)\asymp3.882\beta`、`K\le\lfloor\log_bL\rfloor\iff L\gtrsim1/a(\beta)` | **`[T]`**（记账） | §0.3 R2-1、§2.2 |
`(M2c')` 的窄落点窗**不是** C-2 的质量约束 | **`[T]`** | §2.2 推论 2 |
截断预算 `C_0\le\ln2`、`1-d\le0.17846/(\beta-\beta_*)` | **`[T]`**（算术） | §2.4 |
`(E1)` 可达性（含残余 4 步） | **`[U]`** | §2.3、§2.5 |
`(E2)` / `(SC)` 端点强耦合邻域 | **`[U]`**（形状已写死，常数为几何级数常数 `C_{SC}`） | §2.3 |
`(E3)` 通道恒等 | **`[C]`**（更正 `C2RG-1` §1.2 的 `[T]`） | §2.3 |
`(BAL)` 接口（一条估计、量词序、消费清单、残余 4 步） | **`[T]`**（记账，引二手） | §2.5 |
四模型酸测（含 M6） | **`[T]`** | §3 |
C-2 全 `\beta` | **`[U]`**（未变） | — |

---

## §5 检索与算术核验（`AGENTS.md` §1 四项）

### 5.1 工具状态表

| # | 工具 | 实际调用/检索式 | 命中 | 判定 |
|---|---|---|---|---|
| 1 | `glob` | `docs/C2RG-*.md`、`docs/CF407*.md`、`docs/CF415*.md`、`docs/CF430*.md` | `1/1/1/1` | OK |
| 2 | `read` | `docs/C2RG-1.md`（257 行全读）、`docs/CF407-DOBRUSHIN-2-15.md`（150 行全读）、`docs/AUDIT-CF407-NADJ.md`（183 行全读） | — | OK |
| 3 | `grep` | `M2a\|M1'a\|M1'b\|M2b\|M2c` @ `docs/*.md` | **65** | OK |
| 4 | `grep` | `Balaban` @ `docs/*.md` | **250/332**（溢出文件已抽查） | OK |
| 5 | `grep` | `^## §3\|撤回台账` @ `docs/INDEX-CANONICAL.md` | 5 | OK |
| 6 | `read` | `docs/INDEX-CANONICAL.md` §3（L86–160 逐字读） | — | OK：**§3 无 `CF407` 条目**（`AUDIT-NADJ` §1 第 2 行复核一致）；`#13`（`\lambda_2\le1-c` 常数版）本文件不用 |
| 7 | `pwsh` | `python -c`（纯算术，无数组、无内存作业；`EST PEAK<1MB`） | — | OK：`b_0=0.04643888`、`\gamma_*=2.6917103=3\pi^2/11`、`\Delta\beta=0.257512`、`q/\gamma_*=0.15659`、`a_{\max}=0.300296\Lambda^{-1}`、`K(\beta)=3.775/9.600/38.725`（`\beta=1/2.5/10`）、`\ln2/K=0.18359/0.07220/0.01790`、`N_*=3.775` |

**`TOOL-FAIL`：0。** 未发生 `ENOENT` / `ripgrep provider failure` / 超时。（`docs/CF407-DOBRUSHIN-2-15.md` 的 `7.5\beta_*`/`2/15` 属**已被审计更正的现文**，按 `AUDIT-NADJ` §8 只登记不改；本文件一律用 `9\beta_*`/`1/9`。）

### 5.2 算术复跑

```powershell
python -c "import math;b0=11/(24*math.pi**2);g=1/(8*b0);q=51/121;d=8*b0*math.log(2);print(b0,g,d,q/g,math.exp(-g*(q/g))*(q/g)**q)"
```
预期：`0.04643888 2.6917103 0.257512 0.15659 0.300296`。

### 5.3 边界与禁区自查

- **不重入禁区：** 不用矩型/求和规则作输入（`CF430` 只用于 `\nu`/`m_L` 的定义与定理 4.1 的等价形式）；不用 FKG/Chebyshev、Holley–Stroock（§1.5 明确排除 BE 路的稳定性）、区域/单点条件 Poincaré（`CF413`/`CF430` §5）、`CF402` 的 `e^{24\beta}`、Polchinski、`W_2` 点态/a.e.；不用 `-\log T=-\log M_f-\log K-\log M_f`（`FORK4-R112` §2 `[T]` 否证）；`\lambda_*` 一律取 `T|_{\mathcal K_Q}`，`RQ_T` 只作下界方向（`C2RG-1` §1.1）。
- **`(GLUE)`/DG-BE：** 不经过。引理 A 是 Dobrushin 区的局部 TV 估计，无条件化 LSI，不对缺陷做条件化。
- **不碰 C-3b / `(NT)` / `(UM)` / 装配。** `(E1)` 与 `(NT)` 的 `(M1)(M2)` 共用只记一次（`C3B-NT` §9.6 纪律），本文件不新增记账节点。
- **数值：** 本文件只有 §5.2 的纯算术；不给 `辅助证明bot1` 派工（本轮无可算的量 —— 若下一轮要攻 `(SC)`，唯一值得算的是"强耦合下 `\sum_{X\ni e}\|\Phi_X\|_\infty/\pi(S)` 的聚合物常数 `C_{SC}`"）。

---

## §6 下一个靶（只写形状，不写评价）

`(SC)` 是唯一同时满足三条的缺口：**形状已写死（§2.3）、常数是几何级数常数、不依赖任何禁区工具**。它的最小可核形式是：`\exists\beta_c^{\rm SC}\ \exists C_{SC}<\infty\ \forall S\in B_b(\mathcal A_{\rm Wilson}):\ \pi(S)\le\beta_c^{\rm SC}\Rightarrow\|S-\pi(S)S_W\|_{\rm loc}\le C_{SC}\pi(S)`，且 `C_{SC}` 只经连通聚合物计数出现。**下一手 = 在 `|X|\le6` 的截断上显式算出 `C_{SC}` 的连通覆盖计数上界，再用 §1.4 的表反解 `\beta_c^{\rm SC}`。**
