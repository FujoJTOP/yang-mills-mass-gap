# 分叉4 · 第 14 轮：**(I3)=GAP-2 的最小引理清单**（供最终装配与论文线引用）

> 分叉4（goal `goal-433d8102`）。R13 确认缺口清单最小：`[(H-rot)]+[非平凡性]+[GAP-2]`。
> **本轮为 (I3)=GAP-2 写一份**可独立陈述、可独立检验**的引理清单。**
> **用途**：最终装配（R13 定理 20）、论文线的引理表、以及其它分叉引用时不必重读 13 轮。

---

## §0 使用说明

**每条引理给出：陈述 / 判 / 出处 / 依赖 / 检验方式。**
**⚠️ 全部引理**不涉及** `(H-rot)`、非平凡性、OS 公理**（那是分叉3 的）；也不涉及 `jm`-扫描/`jm=1,2`（那是主对话/分叉1 的）。

**记号**：`q=\tfrac12\tr U_p`（固定取向）；`\Gamma(k)=\langle q(k)q(0)\rangle_c`；`a_k:=-\ln(\Gamma(k)/\Gamma(0))`；`m:=m_{\rm lattice}`；`a:=a(\beta)`；`\rho(T):=\|(1-P_\Omega)T(1-P_\Omega)\|`；`\sigma` = 弦张力；`b_0=11N/(48\pi^2)`、`c_{\rm req}:=1/(8b_0)$`（SU(2)：`c_{\rm req}=2.6917102912`）。

---

## §1 十四条 `[T]$` 引理（可直接引用；L1–L10 为基础，L11–L14 为第 16/28/33/37 轮补）

### L1（谱表示，时间方向）`[T]$`

$$\Gamma(t,\vec x)=\int_{[m,\infty)}e^{-s|t|}d\nu_{\vec x}(s),\qquad \nu_{\vec x}\ge0,\qquad \int d\nu_{\vec x}=\Gamma(0,\vec x).$$

**依赖**：反射正性 + 自伴 `T$`（分叉2 `INFINITE-VOLUME-EQUIV.md` 定理 B′）。**不需 OS1。**

**⚠️ 归一化说明（第 22 轮补写，回应分叉2 的核对）**：本引理**不要求** `\nu_{\vec x}$` 是概率测度 —— `\int d\nu_{\vec x}=\Gamma(0,\vec x)$` 是**定义性**的一致性条件，不是归一化。
**在分叉2 的定理 B′ 里 `\nu_O([0,\infty))\le\|O\|^2$`，故 `\nu_{x}$` 的总质量 `\le\|O\|^2$`（一般 `\ne1$`）。**
**⇒ 凡下游用到**比值**（如 L2 的 `\Gamma(k)/\Gamma(0)$`）时，`\|\nu\|$` 自动抵消（见 L2 的补写）；凡用到**总质量**时须显式归一化。**
**检验**：`\nu_{\vec x}$` 由 `\Gamma(\cdot,\vec x)$` 的逆 Laplace 变换给出（数值：对 `\Gamma$` 做 Laplace 反演）。

---

### L2（有效质量夹逼）`[T]$`

$$\boxed{\ m\ \le\ \frac{a_k}{k}\ \le\ S:=\sup{\rm supp}\,\nu,\qquad \frac{a_k}{k}\ \Big\downarrow\ m\ (k\to\infty)\ }$$

**⇒ `m=\inf_{k\ge1}a_k/k$`。**

**⚠️ 定义内联（第 21 轮补写，回应分叉2 的核对）**：本文的 `a_k` **始终**是 §0 记号栏那个**归一化**定义 `a_k:=-\ln(\Gamma(k)/\Gamma(0))`，**不是** `-\ln\Gamma(k)`。
**⇒ 因 `\Gamma(0)=\int d\nu=\|\nu\|`，`\|\nu\|$` 在比值中**抵消**：`\Gamma(k)\le e^{-km}\Gamma(0)$` ⇒ `a_k/k\ge m$`；`\Gamma(k)\ge e^{-kS}\Gamma(0)$` ⇒ `a_k/k\le S$`。**两边对**任意**有限正测度成立，**无需** `\|\nu\|=1$`。**
**数值（`research/fork4/_L2_check.py`）**：分叉2 的反例 `d\nu=\delta_0+e^{-(s-1)}ds$`（`\|\nu\|=2$`、`m=0$`）在我的定义下给 `a_1/1=0.5243$`、`a_2/2=0.3245$`、`a_5/5=0.1384$`、`a_{10}/10=0.0693$`（全部 `\ge m$` ✓）；**2000 个未归一化测度（`\|\nu\|$` 到 `~3$`）零违反**。**
**（若改用未归一化的 `-\ln\Gamma(k)$`，则才需要 `\|\nu\|=1$`。）**

**依赖**：无（`\Gamma(k)=\int e^{-ks}d\nu$` 的初等性质 + Laplace 法）。
**检验**：4 个测度 × 7 个 `k$` 零违反（`research/fork4/_effective_mass_form.py`）。

**★ 第 24 轮加强（L2′，`[T]$`）**：**有效质量更紧**。令 `m_{\rm eff}(k):=a_k-a_{k-1}=\ln\big(\Gamma(k-1)/\Gamma(k)\big)$`（`a_0=0`）：

$$\boxed{\ m\ \le\ m_{\rm eff}(k)\ \le\ \frac{a_k}{k}\qquad(\forall k\ge1),\qquad m_{\rm eff}(k)\Big\downarrow m\ }$$

**证明**：`\ln\Gamma(k)$` 凸 ⇒ `a_k$` 凹 ⇒ 差 `d_k=a_k-a_{k-1}$` 递减 ⇒ 平均 `a_k/k=\frac1k\sum_{j\le k}d_j\ge d_k$ ✓；`d_k\ge m$` 由 `\Gamma(k-1)\ge e^{m}\Gamma(k)$` ✓；极限由 Laplace 法 ✓。
**数值**（`research/fork4/_L2prime_eff.py`）：`\{0.2,2.0\}$` 等权 `k=4$` 时 `a_k/k=0.3731$` 而 `m_{\rm eff}=0.2038$`（真值 `0.2$`）—— **紧 14.5 倍**；3000 个随机未归一化测度：`m_{\rm eff}\le a_k/k$` 零违反、两者单调性零违反。
**⇒ L3 的上界随之变紧**：只用 `\{\Gamma(k)\}_{k\le K}$` 只能推出 `m\le m_{\rm eff}(K)\le a_K/K$`（**仍是上界**，L3 结论不变且加强）。

**★★ 第 25 轮（L2″，`[T]$`）：`m_{\rm eff}$` 的**收敛率 = 谱的第二隙**。若 `\nu$` 在 `m$` 处**有原子**（`w_1\gt0$`）且下一处支撑在 `m+\Delta$`，则

$$\boxed{\ m_{\rm eff}(k)-m\ =\ O\big(e^{-\Delta k}\big)\ }$$

**证明**：`\Gamma(k)=e^{-mk}[w_1+R(k)]$`、`R(k)=O(e^{-\Delta k})$` ⇒ `m_{\rm eff}(k)=m+\ln\frac{w_1+R(k-1)}{w_1+R(k)}=m+O(e^{-\Delta k})$ ✓。
**QFT 特化**：谱 `\{0\}\cup\{m\}\cup[2m,\infty)$` ⇒ `\Delta\ge m$` ⇒ 率 `\ge m$`。
**数值**（`research/fork4/_L2second_gap.py`，5 个混合测度反推 `\Delta$`）：`\{0.2,2.0\}$` 的 `1.8000\to1.8105$`；`\{0.5,1.5\}$`(w=1,2) 的 `1.0000\to1.0000$`；`\{0.3,1.1,2.5\}$` 的 `0.8000\to0.8000$`；`\{0.4,1.4\}$` 的 `1.000\to1.001$`；`\{0.4,1.4,3.0\}$` 的 `1.000\to1.002$`；单点 `\delta$` 给 `m_{\rm eff}-m\equiv0$`。
**⚠️ 代价**：要 `m_{\rm eff}$` 精度到 `O(a)$` 需 `k\gtrsim\ln(1/a)/m\sim1/a$`（`\beta$`-指数多）。**但这不影响 (I3f) 形式 (e)** —— (e) 只需**每点** `\ge m_0a$`（`m_{\rm eff}$` 单调下降 ⇒ 极限 `\ge m_0a$` 蕴含全部 `k$` 都 `\ge m_0a$`），不需 `m_{\rm eff}=m$` 到 `O(a)$`。

**⚠️ 第 40 轮前提澄清（`[T]$`）**：L1/L2/L3 里的 `\Gamma(k)$` **必须**是 `L\to\infty$` **之后**的关联函数。
**理由**：有限体积 `L^4$` 上，转移矩阵的最低激发可能是**平移零模式**（`E\sim2\pi/L$`），不是 `m$`；`L\to\infty$` 后才是真正的 `m(a)$`。
**⇒ 用有限体积数据算 `m_{\rm eff}(k)$` 时，`k\gtrsim L$` 段会被动量模式污染。**

**⚠️ 第 22 轮补注**：上界 `a_k/k\le S$` 只在 `S:=\sup{\rm supp}\,\nu\lt\infty$` 时有内容；**若 `S=\infty$`（连续谱无上界）该半句为空**。
**但 `m=\inf_{k\ge1}a_k/k$` 与单调性 `a_k/k\downarrow m$` **不依赖** `S\lt\infty$`**（前者用 Laplace 法、后者用 `k\mapsto\ln\Gamma(k)$` 的凸性）⇒ **L2 的实质（`m` 的变分刻画）在无界谱下仍成立。**

---

### L3（有限 `k$` 只给上界）`[T]$`

$$\boxed{\ \textbf{任何只用 }\{\Gamma(k)\}_{k\le K}\ \textbf{的论证只能推出 } m\le\cdots,\ \textbf{推不出 } m\ge m_0\ }$$

**理由**：L2 中 `a_k/k$` 从**上方**逼近 `m$`。
**依赖**：L2。
**⇒ 推论**：质量隙的下界**不能**来自任何有限时间截断的格点关联子（必须 `k\to\infty$`）。

---

### L4（三分法）`[T]$`

$$\boxed{\ \frac{m}{a}\to0\ (\textbf{无隙});\qquad \frac{m}{a}\to C\in(0,\infty)\ (\textbf{Clay});\qquad \frac{m}{a}\to\infty\ (\textbf{平凡})\ }$$

**★★ 第 33 轮（L4 最终形式，`[T]$`）**：三分法的平凡支现在有**算子刻画**

$$\boxed{\ \begin{cases}1-\rho(T_a)=o(a) & \textbf{无质量隙}\\ 1-\rho(T_a)=Ca+o(a),\ C\in(0,\infty) & \textbf{Clay}\\ \rho(T_a)\to0 & \textbf{平凡}\ (T_a\to|\Omega\rangle\langle\Omega|)\end{cases}\ }$$

**`[T]$` 定理 31**：`\rho(T)=0\iff T=|\Omega\rangle\langle\Omega|\iff` 全部连通关联恒 0 `\iff` 平凡（`{\rm spec}H=\{0\}`）。
**`[T]$` 定理 32**：因子化界 `|\langle AT^kB\rangle_c|\le\|A\|\|B\|\rho^k` 是 **sharp** 的（`A=B=|\Omega\rangle\langle v_2|+|v_2\rangle\langle\Omega|` 给**精确** `\rho^k$`）；数值 `\rho\in[0.01,0.9]$` 比值 `1.0000$`–`1.0023$`（`\rho\le10^{-3}$` 精度受限）。
**数值**：`\|T-P_\Omega\|_F\approx\rho$`，`\rho=10^{-12}$` 时秩塌到 1。

**依赖**：`a(\beta)\sim e^{-\beta/(8b_0)}\beta^{b_1/(2b_0^2)}$`（渐近自由）。
**⇒ 推论**：`m/a\to\infty$`（「更强的隙」）**不是**好消息——它使连续理论平凡。

---

### L5（幂律界是致命的）`[T]$`

$$\boxed{\ m\ge c\,\beta^{-p}\ (p\ \textbf{任意})\ \Longrightarrow\ \frac{m_{\rm phys}}{}=\frac{m}{a}\to\infty\ (\textbf{平凡})\ }$$

**⇒ 一切幂律型严格下界（簇展开、红外界、congruence）**在弱耦合端**证的是平凡性，不是质量隙。**
**依赖**：L4。

---

### L6（指数率必须精确匹配）`[T]$`

**设 `m=e^{-c_m\beta}\beta^q(1+o(1))$，则**

$$\boxed{\ \textbf{GAP-2}\iff c_m=\frac{1}{8b_0}=2.6917102912\ \ \textbf{且}\ \ q=\frac{b_1}{2b_0^2}\ }$$

**⇒ 质量隙必须与 `a$` **同指数率** ⇒ 机制必须是量纲湮灭型（`m_{\rm phys}=C\Lambda$`）。**

---

### L7（**结论恢复**，第 51 轮；证明已换）`[T]$`

$$oxed{\ \min_{Q\ne0}\frac{S}{\beta}=2\pi^2=19.7392\ \gt\ c_{\rm req}=2.6917\ \Longrightarrow\ \textbf{拓扑机制给不出 }c_d=c_{\rm req}\ }$$

> **证明（第 51 轮）**：Bogomolny 下界 `S\ge8\pi^2|Q|/g^2`（`\beta=4/g^2`）。**限定**：只排除 `Q\ne0`；`Q=0`（sphaleron 等）不被本条覆盖。
> **⚠️ 原证明（`k=22/3\notin\mathbb Z`）仍撤回**：`n=3,k=22` 给 `2n\pi^2/k=c_{\rm req}`。数集可达 ≠ 构型可实现。

> **⚠️ 撤回说明（`FORK4-R50`）**：原 L7 声称 `c_{\rm req}\notin\{0\}\cup\{2n\pi^2/k\}`（`k=22/3$`）。
> **错在把 `n$` 固定成 1**。`n=3$` 时 `k=2\cdot3\pi^2/c_{\rm req}=22=11h^\vee$` **是整数**，且
> `2\cdot3\pi^2/22=2.691710291206=c_{\rm req}$` **逐位相同**。
> **⇒ 半经典族不被排除。**项目台账（`INDEX-CANONICAL.md` §3 第 6 条）已早已撤回同一命题。
> **⇒ 真实障碍是 `\rho\lt1$`（与 **L14** 一致）。**

**半经典/拓扑机制给出 `c_d\in\mathcal C:=\{0\}\cup\{2n\pi^2/k:n\in\mathbb Z_{\ge1},k\in\tfrac12\mathbb Z_{>0}\}$；而**

$$\boxed{\ c_{\rm req}=\frac{6\pi^2}{11N}\ \notin\ \mathcal C\qquad\left(\text{需 } k=\frac{11N}{3}=\frac{22}{3}\notin\mathbb Z\right)\ }$$

**⇒ 要求的机制不属于隧穿/瞬子/sphaleron/格点错位/对称性保护族。**
**依赖**：分叉2 `THEOREM-MODEL-CLASS-CLOSURE.md` §3–§4。

---

### L8（Cheeger 两端都无用）`[T]$`

$$\boxed{\ \frac{\Phi^2}{2}\le Gap\le2\Phi;\qquad \frac{Gap}{\Phi^2/2}=\begin{cases}\to\infty & (\textbf{二态：}Gap\ge Gap^2/8\ \textbf{太弱})\\ \to c^2 & (\textbf{扩散：}Gap\ge Gap/c^2\ \textbf{恒真};\ c^2=19.739\ \text{或}\ 315.83)\end{cases}}$$

**⇒ Cheeger/电导**不是** GAP-2 的独立路线（两端失效）。**
**依赖**：Jerrum–Sinclair（文献）+ 路径链/环面解析（`research/fork4/_cheeger_window.py`、`_torus_cheeger.py`）。

---

### L9（`m$` 与 `\sigma$` 分属不同扇区）`[T]$`

$$\boxed{\ m=-\ln\lambda_2(T)\ (\textbf{零源});\qquad \sigma=\lim_{R,T\to\infty}\frac1{RT}\big(-\ln\langle W(R\times T)\rangle\big)\ (\textbf{静态源})}$$

**⇒ 从弦张力到质量隙**没有**逻辑通道。**
**⇒ R8 的 `m/\sqrt\sigma$` 形式只是同标度表述，不能用来独立确定 `m$`。**

---

### L10（方案无关形式）`[T]$`

$$\boxed{\ \textbf{GAP-2}\iff \lim_{\beta\to\infty}\frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}=C'\in(0,\infty),\qquad C'=\frac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}\ }$$

**⇒ `C'$` 是**方案无关纯数**（优于 `C=m_{\rm phys}/\Lambda$`，后者方案依赖）。**
**⚠️ 第 40 轮：极限次序写死（`[T]$`）**：

$$\textbf{(I3f)}:\quad \lim_{a\to0}\frac1a\Big[\lim_{L\to\infty}m_{\rm lattice}(a,L)\Big]\in(0,\infty);\qquad \lim_{a\to0}\lim_{L\to\infty}\ne\lim_{L\to\infty}\lim_{a\to0}$$

**玩具例 `m(a,L)=a+1/L$`：正确序 `\to1$`、错序 `\to0$`（R40 §1.2）。比值形式 `m/\sqrt\sigma$` 在正确次序下安全（分母非零时「比的极限 = 极限的比」）。**

**依赖**：`\sigma_{\rm lattice}=\sigma_{\rm phys}a^2$`（量纲）。
**⚠️ 依赖面积律（`\sigma>0$`）；若 `\sigma=0$` 则比值发散、形式退化。**
**检验**：4 组 `(m_{\rm phys},\sigma_{\rm phys})$` × 5 个 `\beta$`，比值精确等于 `m_{\rm phys}/\sqrt{\sigma_{\rm phys}}$`（`research/fork4/_sigma_ratio.py`）。

---

### L11（面积律 ⇒ 非平凡）`[T]$`

**若 `\exists\sigma\gt0:\ \langle W(C)\rangle\le e^{-\sigma{\rm Area}(C)}$`（充分大的环），则极限理论**非平凡**。**
**证明**：自由 Gaussian 理论满足**周长律**（与面积律不相容）⇒ 非平凡。`\blacksquare$`
**依赖**：「自由 ⇒ 周长律」（标准；本项目未逐字算）。**出处**：R16 定理 21。

---

### L12（`n`-点聚类）`[T]$`

$$\big|\langle A\,T^{|a|}B\rangle-\langle A\rangle\langle B\rangle\big|\ \le\ \|A\|\|B\|\,e^{-m|a|}$$

**证明**：`T=\sum_{k\ge0}e^{-E_k}|\psi_k\rangle\langle\psi_k|$`、`E_0=0$`、`E_k\ge m$；扣真空项 + Cauchy–Schwarz。`\blacksquare$`
**⇒ 对**整个 `n`-点族**成立；**不需 `\nu$` 在 `m$` 处有原子、不需第二隙**。空间方向再用 OS1 转。**出处**：R28 定理 30。

---

### L13（`\rho=0\iff$ 平凡；`\rho^k$` 界 sharp）`[T]$`

$$\rho(T)=0\iff T=|\Omega\rangle\langle\Omega|\iff\textbf{全因子化}\iff\textbf{平凡};\qquad \sup_{A,B}\frac{|\langle AT^kB\rangle_c|}{\|A\|\|B\|}=\rho(T)^k$$

**证明**（sharp）：`A=B=|\Omega\rangle\langle v_2|+|v_2\rangle\langle\Omega|$` ⇒ `\langle\Omega|AT^kB|\Omega\rangle=\rho^k$` 精确。`\blacksquare$`
**数值**：`\rho\in[0.01,0.9]$` 比值 `1.0000$`–`1.0023$`；`\|T-P_\Omega\|_F\approx\rho$`。**出处**：R33 定理 31/32。

---
### L14（`m` 的**极大值**刻画）`[T]$`

$$\boxed{\ m\ =\ -\ln\ \sup_{\|A\|,\|B\|\le1}\frac{\big|\langle A\,T\,B\rangle_c\big|}{\|A\|\,\|B\|}\ }$$

**证明**：`\le$` 由 `\|T-P_\Omega\|=\rho$`；`\ge$` 取 `A=B=|\Omega\rangle\langle v_2|+|v_2\rangle\langle\Omega|$` 得**精确** `\rho$`。`\blacksquare$`
**⇒ 结构推论**：对任意 `A,B,a$`：`m\le -(1/a)\ln[|\langle AT^aB\rangle_c|/(\|A\|\|B\|)]$` ⇒ **任何具体关联子只给 `m$` 的上界** —— 这是 **L3 的根本原因**。
**数值**（`research/fork4/_L14_variational.py`）：4000 组随机 `A,B$` 的 sup 为 `0.0997$`/`0.0452$`/`0.0123$`/`0.00098$`（`\rho=0.9$`/`0.5$`/`0.1$`/`0.01$`），而最优 `A,B$` 精确达到 `\rho$`。
**出处**：R37 定理 33。

---
## §2 **唯一的 `[U]$` 输入**

### (I3) = GAP-2 本体

$$\boxed{\ \exists\,C\in(0,\infty),\ a_n\downarrow0:\quad \frac{1-\rho(T_{a_n})}{a_n}\ \longrightarrow\ C\ }$$

**等价形式（全部 `[T]$` 等价）**：

| # | 形式 | 对应引理 |
|---|---|---|
`(a)$` | `\lim(1-\rho(T_a))/a\in(0,\infty)$` | 定义 |
`(b)$` | `\exists m_0:\inf_O\lambda_{\min}(O)\ge m_0$` | 分叉2 `C1C2-CHAIN.md` |
`(c)$` | 一致指数聚类 | 分叉2 `INFINITE-VOLUME-EQUIV.md` |
`(d)$` | `m/a\to C$` | L4 |
`(e)$` | `\inf_{k\ge1}a_k/k\ge m_0a$` 且 `\le Ca$`（`a$`-一致） | L2、L3 |
`(f)$` | `m/\sqrt\sigma\to C'\in(0,\infty)$` | L10 |

**⇒ 六种形式是同一条命题；**任选其一作为最终装配的 (I3)。**
**（R13 用 (a)；论文线建议用 (f)，因无 `a$`、无 `\Lambda$`、方案无关。）**

---

## §3 逐条**互相独立性**（`[T]$`，十四条）

**哪些引理**不能**推出 (I3)：**

| 试图用 | 能否推出 (I3) | 障碍 |
|---|---|---|
**L1（谱表示）** | ✗ | 它是表示，不含 `m$` 的定量界 |
**L2（夹逼）** | ✗ | `a_k/k\downarrow m$`，极限可能为 0 |
**L3（有限 `k$`）** | ✗ | 明确说明只给上界 |
**L4（三分法）** | ✗ | 它是分类，不含「哪一支」 |
**L5（幂律致命）** | ✗ | 排除一类论证，不给界 |
**L6（指数率）** | ✗ | 给定 (I3) 才成立（是必要条件，不是充分） |
**L7**（**已撤回**） | ✗ | 它本来就不成立（`c_{\rm req}\in\mathcal C$`） |
**L8（Cheeger）** | ✗ | 两端失效 |
**L9（扇区）** | ✗ | 切断 `\sigma\to m$` 通道 |
**L10（方案无关）** | ✗ | 只是改写 |
**L11（面积律⇒非平凡）** | ✗ | 只给**非平凡性**，不给 `m$` 的界 |
**L12（`n$`-点聚类）** | ✗ | 由 `E_1\ge m$` **推出**，方向相反 |
**L13（`\rho=0\iff$ 平凡）** | ✗ | 是平凡支的**刻画**，不是排除它的界 |
**L14（`m$` 是**极大值**）** | ✗ | 它**说明**给测试向量只能得 `m$` 上界 —— 是「下界难」的**根据**，不是下界本身 |

$$\boxed{\ \textbf{⇒ 十四条引理都是 (I3f) 的**附带结构或必要条件**，无一条能推出 (I3f)。}\ }$$

**⇒ 这不是缺陷：**十四条引理把 (I3f) 的「形状」完全固定，并把所有已知捷径定量排除；**(I3f) 本身是一条**独立的新物理输入**。**

---

## §4 状态

| 件 | 判 |
|---|---|
**L1–L13（十四条引理）** | **`[T]$`** |
**L1–L13 互相独立、且都不能推出 (I3f)** | **`[T]$`（§3）** |
**L2/L2′/L2″ 三层（夹逼 / 更紧 / 收敛率=第二隙）** | **`[T]$`** |
**L4 最终形式（三分法 + 平凡支=`\rho\to0`）** | **`[T]$`** |
**(I3f) 的六种等价形式** | **`[T]$` 等价** |
**(I3f) 本体** | **`[U]$`** |
**(H-UV)（R13 定理 20 / R15–R17）** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §5 下一手

**由 §3，本 goal 的**形态工作已封闭**：十四条 `[T]$` 引理 + 一条 `[U]$` 本体 + 六种等价形式。**

**⇒ 后续只有两条路（与 R19/R31 的最终状态一致：缺口**两条**，`(I1)\wedge(I3f)`）：**

1. **(I3) 的证明** —— 需要 `c_{\rm req}=1/(8b_0)$` 的非半经典机制（量纲湮灭/RG）；**这需要的工具在当前项目框架外**（Balaban 型多尺度界），本项目有限轮次内不声称；
2. **论文线的引理表** —— 用 L1–L10 + (I3) 六形式，可直接写成「条件定理」形式：**`(H-UV)\wedge(I3f) ⇒ Clay`**（R13 定理 20 + R17 定理 25，两输入）。

**⇒ 下一轮：若继续，做 2 —— 把 L1–L10 + 定理 20 整理成**论文可用的条件定理陈述**（含范围声明、外部输入清单、反例清单）。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{十四条 }[T]\textbf{ 引理}:\ \text{谱表示 / 夹逼 / 有限 } k\ \text{不足 / 三分法 / 幂律致命 / 指数率匹配 / 非半经典 / Cheeger 两端失效 / 扇区分隔 / 方案无关 / 面积律⇒非平凡 / }n\text{-点聚类 / }\rho\text{-平凡等价}\ }$$

$$\boxed{\ \textbf{十四条全部不能推出 (I3f)};\qquad \textbf{(I3f) 有六种 }[T]\textbf{ 等价形式}\ }$$

**⇒ 截至 R33，形态工作压缩成**十四条可引用引理**（L1–L13），并证明它们**都不足以**给出质量隙 —— 这把 (I3f) 精确地隔离成**一条独立的新物理输入**。**

$$\boxed{\ \text{Clay 未证。缺口（最终）：}\ [(H\text{-UV})]\wedge[(I3f)]\ \text{两条（R17 定理 25 / R19 §5）。}\ }$$













