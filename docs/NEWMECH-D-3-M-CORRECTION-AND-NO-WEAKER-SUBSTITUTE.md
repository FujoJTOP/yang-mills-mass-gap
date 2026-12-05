# NEWMECH-D · 第 3 轮：**`(M)` 的更正与「不存在更弱充分替代」的证明** —— 行列式线的收束

> goal `goal-77d839a8`（组目标「4D 纯 SU(2) 链收尾」· 阶段 2 · 自主创造）· 装配线 C 链 · 第 3 轮（本线）· 2026-11-29
> 状态: **`[T]`**（(M) 的反例、正确的 (M′)、(M′)⇔判据、无更弱替代、审计判据 A、计数类只给必要条件的见证）+ **`[U]`**（C-2 本身）
> 前置: `NEWMECH-D-1-RATE-MATCHING-AND-SIGN-CRITERION.md`、`NEWMECH-D-2-BRANCH-DECISION.md`、`C2D-1-FREDHOLM-ZERO-ORDER.md` §2–§5、`CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`AUDIT-NEWMECH-ACID-TEST.md`
> 若本文件更正某结论：**自纠** `NEWMECH-D-2-BRANCH-DECISION.md` §3.2 的 `(M)`——`|\log G_L(z)|\le CL^3(z-1)^2/a(\beta)` **是假命题**（`z\to1^+` 时 `\log G_L` 有**非零一阶**项，(M) 的右端却 `\to0`）；更正为 §2 的 `(M′)`。

---

## §0 三句结论（回答 `Chief` 的三问）

1. **`G_L` 与 `(M)`：`(M)` 原式是假的。** `G_L(z)=D_L(z)/(1-z)=\prod_{k\ge1}(1-z\lambda_k)`，`G_L(1)=\prod(1-\lambda_k)\in(0,\infty)`（因 `\sum\lambda_k<\infty`），且
$$(\log G_L)'(1)=-\sum_{k\ge1}\frac{\lambda_k}{1-\lambda_k}=:-S_L\ \ne0 .$$
⇒ `\log G_L(1+\varepsilon)=\log G_L(1)-\varepsilon S_L+O(\varepsilon^2)` 是**线性**的；`(M)` 的右端 `\propto\varepsilon^2\to0` 而左端 `\to|\log G_L(1)|>0` ⇒ **`(M)` 在 `\varepsilon\to0^+` 必假**。正确形状是 `(M′)`（§2）。

2. **`(M′)` 的第一条可核不等式 = 判据本身。** `(M′)`：`|(\log G_L)'(z)|\le CL^3/a(\beta)` 于 `[1,1+ca]`。**`(M′)\iff(I^a_\lambda)`**（§2.2：`(\log G_L)'` 在区间上无界 ⟺ 奇点 `e^{m}` 落在区间内），故它**不是**「更弱的充分条件」，而是判据的另一种写法。**与 T1 的 `N_{\le1}\gtrsim L^3` 不冲突**：T1 是 `n`-方向截断的门槛，`(M′)` 是全求和（`n=\infty`）的估计。

3. **不存在更弱的充分替代（`[T]`，§3）。** 在行列式/解析数据上做的三类「弱化」（单点符号、有限系数、低谱计数）**全部**要么等价于判据、要么只给**必要条件**。**⇒ 本线（det/A2）不产生第二机制；它的作用是（i）等价改写、（ii）必要条件、（iii）审计其他机制。** 这是对 `Chief` 第 3 问的正面回答：不是「还没找到更弱的」，而是**可证明没有**——在这条口径上。

---

## §1 定义与关系（把 `Chief` 第 1 问写全）

`T_L(\beta)` 迹类、自伴、`\succeq0`、归一 `\lambda_0=1>\lambda_1\ge\cdots\ge0`（`C2D-1` 引理 2.0、§3），`E_k=-\log\lambda_k`，`m=E_1`。
$$D_L(z)=\det(1-zT_L)=\prod_{k\ge0}(1-z\lambda_k),\qquad G_L(z):=\frac{D_L(z)}{1-z}=\prod_{k\ge1}(1-z\lambda_k).$$
- **零点**：`D_L` 在 `e^{E_k}`（`k\ge0`；`k=0` 给 `z=1`）；`G_L` 在 `e^{E_k}`（`k\ge1`），最近的是 `e^{m}`。
- **幂级数**：`\log G_L(z)=-\sum_{n\ge1}\frac{z^n}{n}\big(\tilde Z_n-1\big)`，`\tilde Z_n=Z_n/\lambda_0^n`（`C2D-1` §2.4–§2.5）；**系数全非正**，故收敛半径 `=e^{m}`（Cauchy–Hadamard + 正系数）。
- **端点值**：`G_L(1)=\prod_{k\ge1}(1-\lambda_k)\in(0,\infty)`（`\sum\lambda_k=\operatorname{tr}T-1<\infty`）；`\log G_L(1)\in(-\infty,0)`。
- **一阶系数**：`S_L:=\sum_{k\ge1}\frac{\lambda_k}{1-\lambda_k}=\sum_{k\ge1}\frac{1}{e^{E_k}-1}\in(0,\infty)`（`\le\frac{\operatorname{tr}T-1}{1-\lambda_1}`）。
- **判据**：`(I^a_\lambda)` ⟺ `e^{m}>1+c\,a(\beta)` ⟺ `G_L` 在 `[1,1+ca]` 上无零点 ⟺ `D_L<0` 于 `(1,1+ca]`（`C2D-1` §4、`NEWMECH-D-1` D2）。

---

## §2 `[T]` `(M)` 的反例与正确的 `(M′)`

### 2.1 `(M)` 为假（自纠）

**命题 2.1.** 存在 `\beta,L` 与常数，使 `|\log G_L(z)|\le CL^3(z-1)^2/a(\beta)` 在 `z\to1^+` 失败。
**证明.** 由 §1，`\log G_L(1+\varepsilon)=\log G_L(1)-\varepsilon S_L+O(\varepsilon^2)`，`\log G_L(1)\ne0`、`S_L\ne0`。取 `\varepsilon\to0^+`：左端 `\to|\log G_L(1)|>0`，右端 `\to0`。∎
**⇒ 二次消失的形状没有物理依据**：`z` 在 `1` 处的缺陷自由能是**线性**的（`S_L` 就是"缺陷的一阶响应"，即静态磁化率型量）。

### 2.2 `[T]` 正确的 `(M′)` 与其等价性

$$\textbf{(M′)}\qquad \log G_L(1)\ \text{有限}\quad\text{且}\quad \sup_{z\in[1,\,1+ca]}\Big|\sum_{k\ge1}\frac{\lambda_k}{1-z\lambda_k}\Big|\ \le\ \frac{C\,L^3}{a(\beta)} .$$

**定理 2.2.** `(M′)\iff(I^a_\lambda)`（对每个 `\beta`，`L`-一致）。
**证明.** `(\log G_L)'(z)=-\sum_k\frac{\lambda_k}{1-z\lambda_k}` 是 `G_L` 的对数导数，只在 `z=1/\lambda_k` 处有极点。
(⇒) 若 `(M′)` 成立，则 `(\log G_L)'` 在紧区间 `[1,1+ca]` 上有界 ⇒ `\log G_L` 在该区间上 Lipschitz ⇒ 无极点 ⇒ 无零点 ⇒ `e^{m}>1+ca` ⇒ `(I^a_\lambda)`。
(⇐) 若 `(I^a_\lambda)`（即 `e^m>1+ca`），`(\log G_L)'` 在 `[1,1+ca]` 上连续 ⇒ 有界（紧性） ⇒ `(M′)` 的界以某个 `C` 成立（`L`-一致性由判据的 `L`-一致性给）。∎
**⇒ `(M′)` 不是更弱的条件；它是判据的解析重写。** 这也解释了 `NEWMECH-D-2` §3.2 为什么会把 `(M)` 当成"输入"：形状选错时它看起来像一个独立估计，实际不是。

---

## §3 `[T]` 不存在更弱的充分替代（三类尝试逐个关闭）

**要证的目标**：`(I^a_\lambda)`。**"更弱的充分替代"** = 一条条件 `(\mathrm{H})`，`(\mathrm{H})\Rightarrow(I^a_\lambda)` 且 `(I^a_\lambda)\not\Rightarrow(\mathrm{H})`，且 `(\mathrm{H})` 只用行列式/解析数据。

**尝试 1（单点符号）**：`D_L(1+\varepsilon)<0`。它只是「尺度 `\varepsilon` 的隙」的**必要条件**（若 `e^{m}>1+\varepsilon`，则 `D_L<0` 于 `(1,1+\varepsilon]`，故成立），但**不充分**：若 `(1,1+\varepsilon]` 内有两个零点（即 `e^{m},e^{E_2}\le1+\varepsilon`），符号为正、条件失败，而间隙仍可以很小；且由 `C2D-1` §2.3 的奇偶式，单点符号只给零点个数的奇偶。⇒ 关闭。

**尝试 2（有限系数 / 有限个 `Z_n`）**：由 `R1` 反例族 `\nu^{(N)}`（`AUDIT-NEWMECH-ACID-TEST.md` §5），任何只依赖有限个 `K(t)`（等价地有限个 `\tilde Z_n`）的判据在 `\nu^{(N)}` 上失效 ⇒ 只给必要条件。**⇒ 关闭**（与 `T1` 同源：`T1` 是它在 `n`-方向的定量版）。

**尝试 3（低谱计数 `N_{\le\Delta}\le CL^3`）**：**它只是必要条件，不是充分的**——构造：取 `T` 的谱为 `\{1,\,1-\delta,\,0,\dots\}`（`\delta>0` 任意小）。则对 `\Delta<\delta`：`N_{\le\Delta}=0`，对 `\Delta\ge\delta`：`N_{\le\Delta}=1\le L^3`，**计数类全部满足**，但 `m=\delta` 可任意小 ⇒ 无 `L`-一致的 `m`。∎ ⇒ **计数类不能给隙**（这是 `CF430` 定理 4.2 的"支撑类"版本：计数只看见"有多少"，看不见"离 1 多近"）。

**⇒ 结论（`[T]`）：在「行列式/解析数据」这一口径上，任何条件要么等价于 `(I^a_\lambda)`（§2.2 型），要么只给必要条件（尝试 1–3 型）。不存在严格更弱的充分替代。**

---

## §4 `[T]` 行列式侧能给的东西（本线的正面产出：审计判据）

既然不能产生机制，本线把能力转成**审计工具**。对任何送审的新机制 `(\mathrm{H})`：

**审计判据 A（`[T]`，本文件 §2.2 + §3 的直接推论）.** 若 `(\mathrm{H})` 的验证**只用 `D_L`（或 `G_L`）在某个圆/区间上的解析数据**（值、模长、系数、符号、计数），则 `(\mathrm{H})` 要么等价于判据、要么只给必要条件；**它不能是"更弱的充分条件"**。⇒ 送审时必须指明 `(\mathrm{H})` 用到的是**算子层（二次型/谱/耦合）**的量，而不是 `D` 的解析数据。

**审计判据 B（`[T]`，`NEWMECH-D-1` D1 的重述）.** 任何 `L`-一致收缩率必须 `c(\beta)=\Theta(a(\beta))`、`c\le m_\text{phys}`；`\beta`-有界的 `c` 在 `\beta\to\infty` 自相矛盾。⇒ 送审时必须写 `c(\beta)` 的显式 `\beta`-依赖。

**两条的用法**：`H` 若同时过 A（算子层）与 B（速率），才进入四模型酸测；否则退回，不进酸测。**本线不再投第二机制。**

---

## §5 状态与移交

**`[T]`（本轮）**：`(M)` 的反例（§2.1）；`(M′)` 及其与判据的等价（定理 2.2）；无更弱充分替代（§3，三类关闭 + 计数见证）；审计判据 A/B（§4）。
**自纠**：`NEWMECH-D-2` §3.2 的 `(M)` 作废，代以 `(M′)`；`NEWMECH-D-2` 的收条中「`(M)` 是充分条件、酸测有判别力」一句同时作废（`(M′)` 是等价式，酸测对它仍无判别力——与 `NEWMECH-D-1` §5 的注一致）。
**`[U]`**：C-2 本身。
**移交**：det/A2 线的机制产出到此为止；本线转为 `AUDIT-NEWMECH-ACID-TEST` 的判据 A/B 供 `链装师` 使用。**C-2 仍 `[U]`；不宣称任何新机制。**
