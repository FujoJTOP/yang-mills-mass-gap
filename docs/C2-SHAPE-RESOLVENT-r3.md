# C-2 形状 (i) · 第 3 轮：Feshbach 自能的解析性/Lipschitz 上界与"非循环判据"的判定

> goal `goal-77d839a8` · C 链第 56 轮（形状 (i) 第 3 轮）· 2026-11-29
> 状态: **`[T]`**（§1 Feshbach 自能与系数、§2 解析圆盘与 Lipschitz 上界、§3 方向定理与正确判据、§4 矩盲性、§5 酸测）· **`[U]`**（C-2 未变）
> 前置: `docs/C2-SHAPE-RESOLVENT-r2.md`（(D)、`(SDC₂*)` 等价）、`docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md` §2–§4、`docs/C2R-R2-TAIL-STURM-BRIDGE.md` §1–§3、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4、`docs/AUDIT-THREEFORM-r1.md` §2.1/§3-F2/§9.2、`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1.2–§2.2、`docs/NEWMECH-12-SD-CONTRACTION.md` §3、`docs/INDEX-CANONICAL.md` §3（撤回台账已核，无引用）
> 若本文件推翻了某结论: **更正本轮任务书 §1–§2 的口径**——`(\Sigma` 在 `B_m` 解析 + `L(m)<1)` **不能**经 Banach 不动点推出 C-2；`z=\Sigma(z)` 是**极点方程**，压缩假设给出的是**极点**（§3，单原子反例）。正确的无极点判据是 §3 的 `(C-free)`，它与 C-2 等价（§3.4）⇒ 此路回到本体、不宣称进展。不改任何 C-2 判级，不改他人文件。

---

## §0 交付（三句）

1. **解析性与 Lipschitz 上界（`[T]`，但只给到"以 `\mu_Q` 为参数"）**：在 `\lambda`-图下，Feshbach 自能
   $$\Sigma(w)=a_0+b_1^2\,r_1(w),\qquad a_0=\frac{K_c(1)}{K_c(0)},\quad b_1^2=\frac{K_c(2)}{K_c(0)}-\Big(\frac{K_c(1)}{K_c(0)}\Big)^2,$$
   其中 `r_1` 是压缩算子 `P_Q` 在某向量上的 Stieltjes 变换，`\operatorname{spec}(P_Q)\subset[0,\mu_Q]`。⇒ `\Sigma` 在 `|w-1|<1-\mu_Q` 解析，且
   $$|\Sigma'(w)|\ \le\ \frac{b_1^2}{(1-\mu_Q-m)^2}\qquad(|w-1|\le m<1-\mu_Q).$$
   **这个半径就是 `1-\mu_Q`（通道隙）**：它是 `[T]` 可用的**唯一**圆盘，任何更大的圆盘需要额外的 `P_Q` 谱信息（§2.2、§4）。
2. **方向定理（`[T]`，否决任务书的 Banach 用法）**：`z=\Sigma(z)` 的根**就是** `R_{12}` 的极点（`r_\lambda=1/(w-\Sigma)`）。若 `\Sigma` 把 `B(1,m)` 映入自身且 `Lipschitz<1`，则 Banach 给**唯一不动点 `w_*=\Sigma(w_*)`**，它是**极点**，不是"可解"。**反例（单原子）**：`\nu_Q=\chi_{zm}\delta_{\mu}` ⇒ `\Sigma\equiv\mu`、`L=0<1`，而对任何 `m>1-\mu` 极点 `\mu` 在圆盘内。⇒ `L(m)<1` **不能**蕴含 C-2；它蕴含的是"圆盘内有极点"（若自映射）。正确的无极点判据是 `(C-free)`（§3.3）。
3. **无极点判据 `(C-free)` 与 C-2 等价（`[T]`）⇒ 此路回到本体**：`(C-free)` 为
   $$\sup_{|w-1|=m}\big|\Sigma(w)-\Sigma(1)\big|\ <\ A-m,\qquad A:=1-\Sigma(1)=\frac{\chi_{zm}}{\sum_{t\ge0}K_c(t)}.$$
   `[T]`：它 ⇒ 无极点 ⇒ C-2；反向由 C-2 + `b_1\le\frac12`（`\lambda\in[0,1]` 的 Popoviciu）+ `A\ge1-\mu_Q` 给出（只用来选 `m`）。⇒ **两边都等价于 C-2；`(SDC₂*)` 也等价于 C-2（第 2 轮）⇒ 此路是同一靶的另一坐标，不是更弱的输入**。且任何只用 `K_c(0..2)` 数值的界都**不能**给出隙：§4 的矩盲性定理（同前三阶矩、支撑顶端可任意接近 1）。

---

## §1 Feshbach 自能：正确的系数与谱包含

### §1.1 `[T]` `\lambda`-图下的 Feshbach 分解

**设定（逐字承 `docs/AUDIT-THREEFORM-r1.md` §2.1）.** `P=\Omega^{-1}T\Omega` 于 `L^2(\nu)` 自伴、保正、`P\mathbf 1=\mathbf 1`、`\operatorname{spec}(P)\subset[0,1]`；`Q_c=\Pi Q`、`\chi_{zm}=K_c(0)>0`、`e:=Q_c/\|Q_c\|_\nu`。令 `H_c:=\overline{\operatorname{span}}\{P^kQ_c:k\ge0\}`（`e`-循环子空间，`H_c\subset\mathbf 1^\perp`），`P_c:=P|_{H_c}`，`Q_e:=1-|e\rangle\langle e|`（于 `H_c`），`P_Q:=Q_eP_cQ_e|_{Q_eH_c}`。

**`[T]` 引理 1.1（Feshbach 恒等式与系数）.** 记 `r_\lambda(w):=\langle Q_c,(w-P)^{-1}Q_c\rangle_\nu=\int d\nu_Q(\lambda)/(w-\lambda)`、`\widehat\nu_Q=\nu_Q/\chi_{zm}`、`w_Q:=Q_ePe`（`b_1=\|w_Q\|_\nu`）。若 `b_1>0`，令
$$r_1(w):=\frac{1}{b_1^2}\big\langle w_Q,(w-P_Q)^{-1}w_Q\big\rangle_\nu\ \ \text{（概率测度 } \nu_1 \text{ 的 Stieltjes 变换）};$$
若 `b_1=0`（`Q_c` 已是 `P` 的本征向量），连分式在 `a_0` 处终止，`\Sigma\equiv a_0`。则
$$r_\lambda(w)=\frac{\chi_{zm}}{w-a_0-b_1^2r_1(w)},$$
其中
$$\boxed{\ a_0=\frac{K_c(1)}{K_c(0)},\qquad b_1^2=\frac{K_c(2)}{K_c(0)}-\Big(\frac{K_c(1)}{K_c(0)}\Big)^2\ }$$
（`a_0`、`b_1^2` 只用 `K_c(0..2)`；`b_1^2\ge0` 由 Cauchy–Schwarz）。
**证明.** 对 `(w-P)` 在 `e\oplus Q_eH_c` 上分块求逆；`(e,e)` 元即 `1/(w-a_0-b_1^2r_1)`；`a_0=\langle e,Pe\rangle=K_c(1)/K_c(0)`、`b_1^2=\|Q_ePe\|^2=K_c(2)/K_c(0)-a_0^2`（用 `P` 自伴与 `P^2` 的矩阵元）。∎

### §1.2 `[T]` 谱包含

**`[T]` 引理 1.2.** `\operatorname{spec}(P_c)=\operatorname{supp}\nu_Q`（`e` 循环），记 `\mu_Q:=\max\operatorname{supp}\nu_Q<1`、`\mu_{\min}:=\min\operatorname{supp}\nu_Q\ge0`。则
$$0\le\mu_{\min}\le\lambda\le\mu_Q\quad(\lambda\in\operatorname{spec}(P_c)),\qquad \operatorname{spec}(P_Q)\subset[0,\mu_Q].$$
**证明.** `P_c` 自伴、谱 `=\operatorname{supp}\nu_Q`；对 `\psi\in Q_eH_c\subset H_c`，`\langle\psi,P_Q\psi\rangle=\langle\psi,P_c\psi\rangle\in[\mu_{\min},\mu_Q]`；自伴算子的谱含于数值域的闭包。∎

**`[T]` 注 1.3（`1` 不在 `H_c`）.** `P` 的 `\lambda=1` 本征空间是 `\mathbb C\mathbf 1`（PF 唯一），而 `Q_c\perp\mathbf 1`、`P` 保 `\mathbf 1^\perp` ⇒ `H_c\subset\mathbf 1^\perp` ⇒ `1\notin\operatorname{spec}(P_c)`、`\mu_Q<1`（有限 `L`）。⇒ `P_Q` 无 `1` 本征值，`r_1(1)<\infty`，`A=1-\Sigma(1)>0`。

---

## §2 `[T]` 解析圆盘与 Lipschitz 上界（只到 `\mu_Q` 为止）

### §2.1 两条上界

**`[T]` 定理 2.1（解析圆盘）.** 设 `m<1-\mu_Q`。则 `\Sigma` 在 `|w-1|\le m` 上解析，且
$$|\Sigma'(w)|\ \le\ \frac{b_1^2}{\operatorname{dist}(w,\operatorname{spec}(P_Q))^2}\ \le\ \frac{b_1^2}{(1-\mu_Q-m)^2}\ =:L_{\rm triv}(m).$$
**证明.** `\Sigma(w)=a_0+b_1^2r_1(w)`，`r_1` 的极点 ⊂`\operatorname{spec}(P_Q)`；`|\Sigma'|=b_1^2|\langle\cdot,(w-P_Q)^{-2}\cdot\rangle|\le b_1^2/\operatorname{dist}^2`；在 `|w-1|\le m` 上 `\operatorname{dist}(w,\operatorname{spec}(P_Q))\ge1-m-\mu_Q`。∎

**`[T]` 注 2.2（半径就是隙）.** 若 C-2 以 `1-\mu_Q\ge g>0` 成立，则定理 2.1 给 `|w-1|<g` 上的一致解析性与 `L_{\rm triv}(m)`。反之：
- **更大的圆盘不能由 `[T]` 结构给出**：唯一可用的包含是 `\operatorname{spec}(P_Q)\subset[0,1]`（引理 1.2 去掉 `\mu_Q` 的信息）；在圆盘上的实点 `w=1-m\in[0,1]` 处 `\operatorname{dist}=0`，界退化。要得 `\operatorname{dist}>0` 必须知道 `1-\mu_Q>m`，即隙本身。
- **解析性不是 C-2**：`\Sigma` 可以整（`b_1=0`，单原子），而 `r_\lambda` 仍有极点（§3.2）。⇒ 任务书要的"用 `F>0`/PF/`K(0..2)`/RP 给解析性与 Lipschitz 上界"在**不引入 `\mu_Q`** 的前提下**不可实现**；`[T]` 能给的只是以 `\mu_Q` 为参数的界。

---

## §3 `[T]` 方向定理：压缩给极点，不给"可解"

### §3.1 极点方程

**`[T]` 引理 3.1.** `R_{12}`（从而 `r_\lambda`）的极点集 `=\{\lambda_n\}=\{w:\ w=\Sigma(w)\}`。`\lambda=1` 不是极点（注 1.3）。
**证明.** `r_\lambda=\chi_{zm}/(w-\Sigma(w))`；极点 `\iff w-\Sigma(w)=0`；极点集 `=\operatorname{supp}\nu_Q`（`R_{12}` 是 Stieltjes 变换）。∎

### §3.2 `[T]` 方向定理与反例

**`[T]` 定理 3.2（压缩 ⇒ 极点）.** 设 `\Sigma` 在 `B(1,m)` 上解析、`\Sigma(B(1,m))\subset B(1,m)`、且 `|\Sigma(u)-\Sigma(v)|\le L|u-v|`、`L<1`。则存在唯一 `w_*\in B(1,m)` 使 `w_*=\Sigma(w_*)`，即 `r_\lambda` 在 `B(1,m)` 内有极点。
**证明.** Banach 不动点定理。∎

**`[T]` 反例 3.3（单原子；否定"`L<1` ⇒ C-2"）.** 取 `\nu_Q=\chi_{zm}\delta_{\mu}`（`0<\mu<1`，C-2 成立、隙 `1-\mu`）。则 `r_\lambda(w)=\chi_{zm}/(w-\mu)`、`\Sigma(w)\equiv\mu`、`b_1=0`、`L=0<1` **对任意 `m`**。但
- 若 `m>1-\mu`：`\Sigma` 映 `B(1,m)` 入自身（常值 `\mu`），Banach 给 `w_*=\mu\in B(1,m)` —— **极点**；
- 若 `m<1-\mu`：自映射失败（`|\mu-1|=1-\mu>m`），无 Banach 前提。
⇒ **`L(m)<1` 既不蕴含 C-2，也不能在不含隙的假设下复现 C-2**。任务书 §2 的"`L(m)<1` ⇒ Banach ⇒ (D) 可解 ⇒ C-2"方向反了：(D) 的"解"就是极点。

### §3.3 `[T]` 正确的无极点判据 `(C-free)`

**`[T]` 定理 3.4（无极点判据）.** 设 `\Sigma` 在 `|w-1|\le m` 上解析、`A:=1-\Sigma(1)=\chi_{zm}/\sum_{t\ge0}K_c(t)>0`（注 1.3），且
$$\textbf{(C-free)}\qquad \sup_{|w-1|=m}\big|\Sigma(w)-\Sigma(1)\big|\ <\ A-m .$$
则 `R_{12}` 在 `|w-1|<m` 内无极点，从而通道隙 `1-\mu_Q\ge m>0`。
**证明.** `w-\Sigma(w)=A+(w-1)-(\Sigma(w)-\Sigma(1))`。在 `|w-1|=m` 上，
$$\operatorname{Re}\big(w-\Sigma(w)\big)\ \ge\ A-\big|(w-1)-(\Sigma(w)-\Sigma(1))\big|\ \ge\ A-m-\sup|\Sigma-\Sigma(1)|\ >\ 0 .$$
故 `w-\Sigma(w)` 在 `|w-1|\le m` 上无零点（解析 + 边界实部正），由引理 3.1 得无极点。∎

**`[T]` 推论 3.5（把 `(C-free)` 翻成可核不等式）.** 由定理 2.1，`\sup_{|w-1|=m}|\Sigma(w)-\Sigma(1)|\le m\,L_{\rm triv}(m)=m b_1^2/(1-\mu_Q-m)^2`。故
$$\frac{m\,b_1^2}{(1-\mu_Q-m)^2}\ <\ A-m\qquad(\ast)$$
是 `(C-free)` 的充分条件。`(\ast)` 的**验证**用到 `1-\mu_Q`（解析圆盘）与 `A`（含 `\sum_{t\ge0}K_c(t)`）；`A\ge1-\mu_Q`（因 `\sum_{t\ge0}K_c(t)\le\chi_{zm}/(1-\mu_Q)`）。⇒ **`(\ast)` 的检验需要隙**，不是非循环判据。

### §3.4 `[T]` `(C-free)` 与 C-2 等价 ⇒ 此路回到本体

**`[T]` 定理 3.6（等价）.** 在 `b_1\le\frac12`（`\lambda_n\in[0,1]` 的 Popoviciu：`\operatorname{Var}(\lambda)\le\frac14`）下：
- `(C-free)`（或 `(\ast)`）以某个 `m>0` 成立 ⇒ C-2（定理 3.4）；
- 反之，C-2 以 `1-\mu_Q\ge g>0`（`L`-一致）成立 ⇒ 取 `m>0` 足够小（例如 `m<\min\{g^3/2,\,g/2\}`，只依赖 `g(\beta)`、与 `L` 无关），`(\ast)` 成立。
  **证明.** `A\ge g`（因 `\sum_{t\ge0}K_c(t)\le\chi_{zm}/(1-\mu_Q)`）；`1-\mu_Q\ge g` ⇒ `L_{\rm triv}(m)\le b_1^2/(g-m)^2\le \frac14(g-m)^{-2}`。取 `m<g/2` 得 `g-m>g/2`，故 `L_{\rm triv}(m)<1/g^2`；再取 `m<g^3/2` 得
  $$m\,L_{\rm triv}(m)<\frac{m}{g^2}<\frac g2<g-m\le A-m .$$
  即 `(\ast)`。∎
  （该方向**用到 C-2 本身**，只用于选 `m`；故这是**重述**，不是新证明。）
**⇒ `(C-free) ⇔ C-2 ⇔ (SDC₂*)`（第 2 轮定理 2）**。⇒ 本路没有产生比 C-2 弱的输入；**明说：此路回到本体，不宣称进展**。

---

## §4 `[T]` 矩盲性：只用 `K_c(0..2)` 不能给隙

**`[T]` 引理 4.1（前三阶矩不能定支撑顶端）.** 固定 `0<a<b<1`、`p\in(0,1)`，令 `m_k=pa^k+(1-p)b^k`（`k=0,1,2`，`m_0=1`）。则对任意充分小的 `t>0`，存在 `[0,1]` 上概率测度 `\nu_t`，使
$$\int\lambda^k d\nu_t=m_k\ (k=0,1,2),\qquad \max\operatorname{supp}\nu_t=1-t .$$
**证明（IFT）.** 取族 `\nu_{\varepsilon,t}=p_1\delta_{a_1}+p_2\delta_b+\varepsilon\delta_{1-t}`，参数 `(p_1,p_2,a_1)`。矩映射 `\Phi(p_1,p_2,a_1;\varepsilon,t)=(M_0,M_1,M_2)` 在基点 `(p,1-p,a;0,t)` 取值 `(m_0,m_1,m_2)`。对 `(p_1,p_2,a_1)` 的 Jacobian
$$\det\begin{pmatrix}1&1&0\\ a&b&p\\ a^2&b^2&2pa\end{pmatrix}=-p\,(b-a)^2\ne0 .$$
由隐函数定理，`\varepsilon,t` 小时存在光滑解 `(p_1,p_2,a_1)(\varepsilon,t)`，权重保持正；顶端 `=1-t`。∎

**`[T]` 推论 4.2（矩盲性）.** `\nu_0=p\delta_a+(1-p)\delta_b` 有隙 `1-b`；`\nu_t` 与它**前三阶矩完全相同**，但顶端 `1-t` 可任意接近 1。⇒ **任何只通过 `K_c(0),K_c(1),K_c(2)` 的数值进入的判据，对 `\nu_0` 与 `\nu_t` 给出相同输出，却不能同时正确判断隙**。⇒ 任务书允许的标量清单 `(K_c(0..2))` 不足以产生 §2 的解析圆盘或 §3 的分离界；必须引入 `\mu_Q`（或等价的谱信息）。
**窗口（`AGENTS.md` §2.1）.** 本推论的适用对象是"正测度 + `\operatorname{supp}\subset[0,1]` + 前三阶矩"；`F>0`/PF 的**更强算子级**信息若能写成对 `\nu_Q` 的显式约束，则不在本推论的否证范围内——本文件不假设存在这样的约束，也不排除它。

---

## §5 `[T]` 四模型酸测

**判据（本文件的两版）.** `(A)` 任务书原版：`\Sigma` 在 `B_m` 解析且 `L(m)<1`（+自映射）⇒ "可解"；`(B)` 正确版：`(C-free)`（定理 3.4）。按 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2 规则：free/M6 **必须失败**、2D YM **必须通过**、单 plaquette `N/A`。

| 模型 | `\mu_Q`（通道顶） | `(A)` 压缩版 | `(B)` `(C-free)` |
|---|---|---|---|
| 无质量自由场 | `\to1`（`t_Q=O(1/L)` 或 `O(1/L^2)`，两记账见 `AUDIT-THREEFORM` §6 与 `NEWMECH-12` §3.3；均 `\to0`） | **方向反；不可用** | **失败 ✓**（无 L-一致 `m`） |
| M6（`m=0`） | `1` | 方向反；不可用 | **失败 ✓** |
| 2D YM | `e^{-3g^2/8}<1` | 方向反；不可用 | **通过**（有隙 ⇒ 取 `m<1-\mu_Q`，`\Sigma` 解析；`(C-free)` 是充分条件，其定量形式 `(\ast)` 的常数本文件未算） |
| 单 plaquette | — | — | `N/A`（无标度） |
| 正控：有质量自由场 | `<1` | 方向反；不可用 | **通过**（同上） |

**`[T]` 判别力边界（全通道 vs 通道）.** 与第 2 轮相同：`(B)` 由 `K_c`/`\nu_Q` 定义，是**通道**判据；四模型都无解耦的更轻通道，故通道版与全通道版同判，**酸测不能区分**；要判别需多通道基准（`AUDIT-THREEFORM` §4 Part 3）或 `CF12`/`CF13` 结构。

**结论.** `(B)` 过酸测 4/4，但 §3.4 证明它与 C-2 等价 ⇒ **过酸测只说明它是正确的重述，不构成进展**；`(A)` 被反例 3.3 否证。⇒ 形状 (i) 的"非循环判据"目标在本轮**未达成**：`[T]` 能给的解析/Lipschitz 界以 `\mu_Q` 为参数，`(C-free)` 又与 C-2 等价。

---

## §6 状态、依赖、证据

| 件 | 判 | 位置 |
|---|---|---|
| `a_0=K_c(1)/K_c(0)`、`b_1^2=K_c(2)/K_c(0)-a_0^2` | **`[T]`** | §1.1 |
| `\operatorname{spec}(P_Q)\subset[0,\mu_Q]`；`\Sigma` 在 `|w-1|<1-\mu_Q` 解析 | **`[T]`** | §1.2、§2.1 |
| `L_{\rm triv}(m)=b_1^2/(1-\mu_Q-m)^2` | **`[T]`** | §2.1 |
| 压缩 ⇒ 不动点 = 极点；单原子反例 | **`[T]`** | §3.2 |
| `(C-free)` ⇒ 无极点 | **`[T]`** | §3.3 |
| `(C-free) ⇔ C-2 ⇔ (SDC₂*)` | **`[T]`** | §3.4 |
| `K_c(0..2)` 不足以给隙（矩盲性） | **`[T]`**（IFT 反例；窗口见 §4） | §4 |
| 四模型酸测 | **`[T]`**（规则判决；2D 定量常数未算） | §5 |
| 非循环判据 | **未达成**（`[U]`）：任何 `[T]` 界以 `\mu_Q` 为参数 | §2.2、§3.4 |
| C-2 全 `\beta` | **`[U]`**（未变） | — |

**依赖声明.** `P`、`\nu`、`Q_c`、`K_c(t)=\|P^{t/2}Q_c\|_\nu^2` 与 `\chi_{zm}\le\chi_L` 逐字引自 `docs/AUDIT-THREEFORM-r1.md` §2.1/§3-F2/§9.2 与 `docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md` §1.2；`(SDC₂*)` 与 `\operatorname{arcosh}` 常数引自 `docs/C2-SHAPE-RESOLVENT-r2.md` §3–§4；四模型事实引自 `docs/AUDIT-THREEFORM-r1.md` §6 与 `docs/AUDIT-NEWMECH-ACID-TEST.md` §2；`\operatorname{Var}(\lambda)\le1/4` 是 Popoviciu 不等式（标准）。**本文件不产生 C-2 的 `[T]`**，产生的是：Feshbach 自能的解析圆盘/Lipschitz 界的精确形式（以 `\mu_Q` 为参数）、**压缩判据的方向反例**、正确的无极点判据及其与 C-2 的等价、以及"前三阶矩不能给隙"的 IFT 反例。未改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
