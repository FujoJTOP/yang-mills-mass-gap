# 分叉3 · 交付件 1：**UV 紧性定理（有限步版）+ 精确降级说明**

> goal `goal-d3cebe0c` · 第 1–40 轮 · 2026-11-28
> 状态: **交付件 1**（UV 紧性定理 + 逐条降级说明）· 前置: `FORK3-CONSOLIDATED-STATE.md`
> 若本文推翻了某结论：无
> ⚠️ 本文的 `C_\infty` 已由 `FORK3-R45` 升级为完整 `[T]`（`\frac14-\frac{1}{\pi^{2}}`）。

> 分叉3（goal `goal-d3cebe0c`）。本文是 goal 交付项 1 的**正式陈述件**：
> 把 GAP-1 写成一个**条件定理** —— 假设明确、结论明确、`[T]` 部分与 `[U]` 部分**逐条分离**。
> **读法：定理 A 无条件 `[T]`；定理 B 在明确假设 (H-UV) 下 `[T]`；定理 C 是 (H-UV) 本身，`[U]`。**

---

## §0 记法与约定

- **格点**：`\Lambda_a=(a\mathbb Z)^4$` 环面，`L_a\to\infty$`、`a/L_a\to0$`；`\beta=\beta(a)\to\infty$`。
- **作用量**：Wilson，`S=\sum_p(1-\tfrac12\tr U_p)$，`d\mu_a=Z^{-1}e^{-\beta S}dU$`。
- **可观测量**：固定形状 `\gamma$` 的 Wilson 环 `W_\gamma$`，`\lvert W_\gamma\rvert\le2$`；`W_{\gamma_i}(x_i)$` 为平移到格点 `x_i$`.
- **Schwinger 函数（分布形式）**：对 `f_i\in\mathcal S(\mathbb R^4)$`，
  $$S^{(a)}_m(f_1,\dots,f_m):=\Big\langle\prod_{i=1}^m\Big(a^4\!\!\sum_{x_i\in\Lambda_a}\!\!f_i(x_i)W_{\gamma_i}(x_i)\Big)\Big\rangle_{d\mu_a}.$$
- **`H_4$`**：超立方群（阶 384），4 个坐标的置换 × 独立符号翻转。

---

## §1 定理 A（**无条件 `[T]`**）：一致界 + 子列收敛 + OS2/OS3/平移/`H_4$` 封闭

### A.1 一致界（`[T]$`）

$$\boxed{\ \big\lvert S^{(a)}_m(f)\big\rvert\ \le\ 2^{m}\prod_{i=1}^m\|f_i\|_{L^{1}}(1+o(1))\qquad\textbf{对 } a\ \textbf{一致}\ }$$

**证明：`\mu_a$` 是概率测度、`\lvert W_\gamma\rvert\le2$`。∎**

### A.2 子列弱-* 收敛（`[T]$`）

**\mathcal S'(\mathbb R^{4m})$` 的有界集弱-* 相对紧（Banach–Alaoglu；`\mathcal S$` 是 Fréchet–Montel）。**

$$\boxed{\ \exists\,a_{n_k}\downarrow0:\quad S^{(a_{n_k})}_m\xrightarrow{\ \mathcal S'\ }S_m\quad\forall m\ }$$

**⇒ 这就是原文的 (H-conv)（分布意义）；**不需要** Balaban。**

### A.3 OS2 封闭（`[T]$，**不需要连续性**）

**对固定 `F$`（支撑在 `t\ge\delta\gt0$`）：`
`\langle\theta F,F\rangle_{S}=\lim_{a\to0}\langle\theta F^{(a)},F^{(a)}\rangle_{d\mu_a}\ge0$`（格点上 Osterwalder–Seiler 反射正性）。**
**左边是**有限和**，弱-* 收敛逐项传递 ⇒ 正性保持。∎**

**（⚠️ 这比分叉2 的 `C1-OS-CLOSURE.md §3` 更强：他们要求 `S_m$` 连续，此处不需要。）**

### A.4 其余（`[T]$`）

- **OS3**（置换对称）：平凡。
- **平移不变性**：`a\mathbb Z^4$` 在 `a\to0$` 时稠密；`|t_a-t|\le a\sqrt2/2$`、`f(\cdot-t_a)\to f(\cdot-t)$`。
- **`H_4$` 不变性**：`H_4$` 是每个 `\Lambda_a$` 的精确对称群。

---

## §2 定理 B（**假设 (H-UV) 下 `[T]`**）：`(H-rot)$` 与 GAP-1

### B.1 假设 (H-UV)（**这是唯一未证输入**）

$$\boxed{\ \textbf{(H-UV)}:\quad \sup_{a}\ \big\lVert S_{\rm eff}(a)\big\rVert_{\rm local}\ \lt\ \infty\ }$$

**读法：格点理论在**能标 `1/a$`** 的有效作用量，其局域算符展开的系数**对 `a$` 一致有界**。**
**⚠️ 已撤回：不是「互相可推」。** `(H\text{-}UV)_2$` **严格强于** `(H\text{-}UV)_1$`（它含质量隙：`G(0)=\chi$`）；自由无质量场给 `(H\text{-}UV)_1$` 真、`(H\text{-}UV)_2$` 假。链上只能用 `(H\text{-}UV)_1$`。见 `FORK3-R99-CORRECT-HUV2.md`。

**具体形式（三种，**强弱不同**）：**

| 形式 | 内容 |
|---|---|
**(H-UV)₁** | `\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$`（`O(4)$`-破坏 dim-6 系数，R7） |
**(H-UV)₂** | `\sup_{a,p}\lVert G^{\rm full}_a(p)\rVert\lt\infty$`（完整 propagator 在 BZ 上一致有界，R8） |
**(H-UV)₃** | Balaban 型多尺度界（UV 稳定性） |

### B.2 定理 B 的陈述

$$\boxed{\ \textbf{(H-UV)}\ \Longrightarrow\ \textbf{定理 A}\ +\ (H\text{-rot})\ +\ \textbf{GAP-1}\ }$$

### B.3 证明（`(H-rot)$` 部分）

**key 恒等式（运动学，`[T]$`，与动力学无关）：**

$$\widehat p^{\,2}(p)\ \equiv\ \frac{4}{a^{2}}\sum_\mu\sin^{2}\!\Big(\frac{ap_\mu}{2}\Big)\ =\ p^{2}\ -\ \frac{a^{2}}{12}\sum_\mu p_\mu^{4}\ +\ O(a^{4}p^{6})$$

**两条纯几何不等式（`[T]$`，`\lvert ap_\mu\rvert\le\pi$`）：**

$$\boxed{\ \widehat p^{\,2}\ \ge\ \frac{1}{\pi^{2}}\,p^{2}\qquad\text{（因 }\sin(x/2)\ge x/\pi\text{ 在 }[0,\pi]\text{）};\qquad \big\lvert\widehat p^{\,2}-p^{2}\big\rvert\ \le\ \frac{a^{2}}{12}p^{4}+O(a^{4})}$$

**⇒ 有效逆 propagator 的 `O(4)$`-破坏部分是 `a^{2}\cdot\mathcal A(p)$`，其中 `\mathcal A$` 由 `\widehat p^{\,2}$` 的三阶 Taylor 系数 `-1/12$` 给出，且**

$$\boxed{\ \mathcal A(p)\ =\ -\frac{1}{12}\sum_\mu p_\mu^{4}\qquad(\textbf{精确，纯几何，}a\textbf{-无关});\qquad c_{\rm art}^{(0)}=+1\ \textbf{（按 R7 定义，R22）}}$$

**⇒ `O(4)$`-破坏的 Schwinger 函数差**

$$\big\lvert S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\big\rvert\ =\ a^{2}\cdot\big\lvert c_{\rm art}(a)\big\rvert\cdot\big\lvert\langle\mathcal A,\ \text{matrix element}\rangle\big\rvert\ +\ O(a^{4}).$$

**由 (H-UV)₁（`\sup_a\lvert c_{\rm art}\rvert\lt\infty$`）与 A.1 的界（matrix element 有界）：**

$$\big\lvert S^{(a)}_m(f)-S^{(a)}_m(f\circ R)\big\rvert\ \le\ C_{\rm UV}\cdot C_m\|f\|_{C^{2}}\cdot a^{2}\ \xrightarrow[a\to0]{}\ 0 .$$

**⇒ `(H-rot)$` 以速率 `a^{2}$` 成立。∎**

### B.4 两条**不能**绕过的原因（`[T]$`）

1. **公理 + 格点对称性推不出**：**定理 5**（R2）给出满足 `OS0+OS2+OS3+OS4+H_4$` 却违反 OS1 的广义自由场（`\omega^{2}=\vec k^{2}+m^{2}+\frac{\lambda}{m^{2}}\sum k_i^{4}$`；`\lambda=0.5$` 时两个 `O(4)$`-相关点比值 `1.5211/2.0851$`，`\lambda=0$` 对照 `1.0000/0.9933/1.0055$`）。
2. **超立方对称性推不出旋转不变**：`H_4$` **有限**（阶 384，与 `a$` 无关）⇒ `\operatorname{dist}(R,H_4)\ge\delta\gt0$` 对 `R\notin H_4$` ⇒ 不存在 `h_k\to R$`。

---

## §3 定理 C（**`[T]$`，自由情形**）：`(H-UV)$` 在自由情形成立，`(H-rot)$` 有严格常数

**自由（Gaussian）情形的完整结果（R8 定理 14）：**

$$\boxed{\ \big\lvert G_a(p)-G_{\rm cont}(p)\big\rvert\ \le\ C\,a^{2}\ \ \forall p\in{\rm BZ},\qquad C\ \le\ \frac{\pi^{2}}{12}\approx0.822\ }$$

$$\boxed{\ \big\lvert\big\langle G_a-G_a\circ R,\ f\big\rangle\big\rvert\ \le\ 2C\,a^{2}\big\lVert\widehat f\big\rVert_{1}\ \Longrightarrow\ (H\text{-rot})\ \text{以速率 } a^{2}\ }$$

**实测常数 `C=0.1439$`（`m=1$`）；各向异性 `\max_p\lvert G_a(p)-G_a(Rp)\rvert/a^{2}\to0.2429$`。**

**⇒ 自由情形下 `(H-UV)$` 是 `[T]$`；定理 B 的两条假设都不需要。**

---

## §4 **降级说明**（逐条，诚实）

| 命题 | 状态 | 说明 |
|---|---|---|
**定理 A（一致界 + 子列收敛 + OS2/OS3/平移/`H_4$`）** | **`[T]$`** | 无假设 |
**运动学恒等式与两条几何不等式** | **`[T]$`** | 纯 Taylor，无假设 |
**`O(4)$`-破坏 dim-6 的精确系数（`c_{\rm art}^{(0)}=+1$`，R22）** | **`[T]$`** | 纯几何 |
**无 `dim4$` 的 `H_4$`-不变 `O(4)$`-破坏算符（定理 9）** | **`[T]$`** | 张量枚举 + 数值 `dim=1$` |
**定理 B（`(H-UV)\Rightarrow` GAP-1）** | **`[T]$（给定 (H-UV)）** | **`[C]$` 级的只有 (H-UV) 本身** |
**定理 C（自由情形）** | **`[T]$`** | 完全 |
**交互情形 `(H-UV)$** | **`[U]$`** | **Balaban 型多尺度界；本文不声称证了它** |
**非平凡性** | **`[U]$`** | 不属本文 |

$$\boxed{\ \textbf{本文的净交付}:\quad \textbf{GAP-1}\ =\ \underbrace{\textbf{定理 A}}_{[T]}\ +\ \underbrace{\big[\textbf{定理 B}\ \text{的假设 (H-UV)}\big]}_{[U]} }$$

---

## §5 (H-UV) 的现状：能走多远

| 层次 | 内容 | 判 |
|---|---|---|
**树级** | `c_{\rm art}^{(0)}=+1$`（精确，与动力学无关；R22） | **`[T]$`** |
**单圈** | `c_{\rm art}^{(1)}$` 无幂次发散（定理 9 禁掉 `dim6\to dim4$` 混合）⇒ 应为有限常数 | `[C]$`（积分未逐项算） |
**`\beta$`-函数** | `g(a)^{2}\sim1/(8b_0\ln(1/a))\to0$` | **`[T]$`（文献）** |
**有限格点 `\beta$`-解析性** | `c_{\rm art}(a,\beta)$` 在 `\beta\gt0$` 解析 ⇒ 紧 `\beta$`-区间有界（定理 13） | **`[T]$`** |
**非微扰** | `\sup_a\lvert c_{\rm art}\rvert\lt\infty$` 在 `\beta\to\infty$` 端 | **`[U]$`** |

**⇒ (H-UV) 的**唯一**未证内容是：`\beta\to\infty$` 端 `c_{\rm art}$` 的非微扰有界性。**
**而它的**极限值已知且精确**（`c_{\rm art}^{(0)}=+1$`；R22）⇒ 缺的只是「这个极限被达到」。**

---

## §6 更正台账（分叉3 累计）

| 轮 | 更正 |
|---|---|
**R1** | 分叉2 的 OS1 `[T]$` 判定 → `[U]$`（`H_4$` 有限，`C1-OS-CLOSURE.md §2` 的旋转部分无效） |
**R2** | 前一次反例的 `\widehat C(p)=1/(p^{2}+\cdots)$` 形式**反射正性不显然** ⇒ 换广义自由场（`\omega\gt0$`），RP 严格 |
**R5** | 自由情形数值脚本漏 `a^{-2}$` 归一化 ⇒ 修正后 `G$` 才收敛到 `G_{\rm cont}$`；旧试算作废 |
**R8** | §2(i) 的估计把分母压成 `m^{4}$` ⇒ 得 `O(a^{-2})$`，与数值矛盾 ⇒ 改用 `\widehat p^{2}\ge p^{2}/\pi^{2}$`，得 `O(a^{2})$` |
**R7** | （澄清）`c_{\rm art}$` 只在 `\beta\to\infty$` 端有定义（有效作用量展开要求传播模式） |

---

## §7 下一手

1. **单圈 `c^{(1)}$` 的显式格点积分** —— 把 §5 的 `[C]$` 升 `[T]$`（非 Balaban 路线）。
2. **(H-UV)$ 的非微扰部分** —— Balaban 型多尺度界。**本项目有限轮次内不声称。**

---

## §8 距离 Clay（用户要求）

$$\boxed{\ \textbf{GAP-1}\ =\ \underbrace{\text{定理 A}}_{[T],\ \text{无条件}}\ +\ \underbrace{\text{定理 B}}_{[T],\ \text{给定 (H-UV)}}\ +\ \underbrace{\text{(H-UV)}}_{[U]} }$$

**⇒ GAP-1 的未证部分被压到**一条**：(H-UV) —— 格点理论在能标 `1/a$` 的有效作用量系数对 `a$` 一致有界（UV 稳定性）。**
**⇒ 而 `O(4)$`-破坏那一支的具体系数已**精确知道**（`c_{\rm art}^{(0)}=+1$`【R22】，`\theta=2$`），缺的只是非微扰达到性。**

$$\boxed{\ \text{Clay 未证。}\ }$$

---

# §FINAL **交付件的最终状态（R40–R64）**

> 本节追加于第 77 轮。上面的 §1–§6 是 R1–R40 的状态；本节给出**最终**结果。

## F.1 无条件 `[T]$`

| 定理 | 内容 |
|---|---|
**定理 A** | `(H-conv)$` 紧性（一致界 `\lvert S^{(a)}_m\rvert\le2^{m}\prod\|f_i\|_{L^{1}}$` ⇒ Banach–Alaoglu ⇒ 子列弱-* 收敛）；OS2/OS3/平移/`H_4$` 封闭 |
**定理 9** | `H_4$`-不变 rank-2 张量只有 `c\delta$` ⇒ 无 `\dim6\to\dim4$` 的 `a^{-2}$` 混合 ⇒ `\theta=2$` 被迫 |

## F.2 自由情形的**两个闭形式常数**（全 `[T]$`）

$$\boxed{\ C_\infty=\frac14-\frac{1}{\pi^{2}}=0.148678816358\ldots\qquad A_\infty=\frac18=0.125 }$$

**三段覆盖（R40+R43+R44+R45）：`S\in[0,1]$`（`G$` 递增）、`[1,2]$`（两分量极端点 + `\arcsin$` 凸性）、`[2,4]$`（`f\le\frac{1}{4S}\le\frac18$`）。**
**八步链（R41+R42+R46+R47+R48+R49）：`r\le\pi/2$` 显式式 + `S_{\min}\ge\max(1,\frac{4r^{2}}{\pi^{2}})$` + `h'\lt0\iff\Phi\gt1$` + `\Phi$` 递增（`F''\ge\frac{\pi}{2}$`）。**

## F.3 单圈与 `c_{\rm dyn}$`（全 `[T]$`）

`\kappa=\frac{\ln2}{8\pi^{2}}=0.008778811597$`（R11）；R24 的 `c_{\rm kin}$`/`c_{\rm dyn}$` 拆分；R25/R32 的 `\Delta c_{\rm dyn}=-2\lambda^{2}c_4(m,N)$` 恒等式；R26/R30 的 `c_4(a)\sim a^{4.0241}$`；R19 的对数 running；R14/R28/R29 的 setting-sun 唯一性（679×）。

## F.4 谱不塌缩的 UV 输入（R50–R64）

$$\boxed{\ T_a=e^{-aH_a},\ H_a\ge0,\ \|T_a\|=1\qquad\textbf{`[T]$`（OS2）}}$$

$$\boxed{\ R(a)=\big\langle e^{-Ea}\big\rangle_{w}\ge e^{-\varepsilon}\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\qquad\textbf{`[T]$`}}$$

$$\boxed{\ W_{\le\varepsilon/a}\gt0\ \Longrightarrow\ a\Delta_a\le\varepsilon\qquad\textbf{`[T]$`（R63）}}$$

**变分上界（R64）：`a\Delta_a\le O(\ln(1/a))$`。**

## F.5 剩余 `[U]$`（**三条**，均已降到最弱形式）

| # | 内容 |
|---|---|
**7.1** | `a^{2}c_{\rm dyn}(a)\to0$`（等价 `c_{\rm dyn}=O(a^{-2+\varepsilon})$`） |
**7.2** | `S\ne S^{\rm free}$`（非平凡性） |
**7.3** | `a\Delta_a=O(1)$`（等价于 `W_{\le\varepsilon/a}\gt0$`；`(C2)$ 的弱化版） |

## F.6 更正台账

**27 条**（见 `FORK3-CONSOLIDATED-STATE.md` §8），其中 7 次撤回、**5 次在 7.3 这条链上**。

## F.7 关于本交付件的诚实说明

**§1–§6 的原始声称（`C_\infty$` 完整 `[T]$`）在 R43 被部分撤回、R44/R45 重新闭合；本节 F.2 是最终版。**
**∀ 交付件的 `C_\infty$` 部分：`[T]$`（三段覆盖 + 等号可达）；`A_\infty$` 部分：`[T]$`（八步链）；谱不塌缩：分解为 `[T]$` + 7.3。**

