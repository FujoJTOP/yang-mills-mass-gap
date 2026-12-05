# 构造性场论 · C2R-19：新机制规格 —— 两级判据、`(E*)` 的结构上限、与三条候选

> goal `goal-77d839a8` · C2R 第 19 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变。本文件只写**规格与候选**：精确要求、现行充分条件的结构上限、2–3 条候选机制各给第一条可核不等式/量词/窗口；不宣称 `[T]`）
> 前置: `docs/C2R-17-A1-FINAL-STATE.md`（A1 缺口）、`docs/C2R-18-KQ-AE-ATTACK.md`（a.e. 等价、A1 无剩余输入类）、`docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md`（自洽方程）、`docs/C2R-R2-TAIL-STURM-BRIDGE.md`（`(E*)`）、`docs/C2R-5-INPUT-SPEC.md` §3（允许类三特征）、`CF426-TOTAL-ACCOUNT.md` §2、`CF430-TOTAL-ACCOUNT.md` §4、`docs/INDEX-CANONICAL.md` §3 第 13 条
> 撤回核对: `INDEX-CANONICAL.md` §3 #13（记录形式 `λ₂≤1−c·a`；`O(a)` 只来自撤回理由 `m=Θ(a)`，本文件标 `[C]`）；#26 只撤 `16`-vs-`2.69` 那一配对（V-C17-2）。
> 若本文件推翻了某结论：无（本文件是规格；对 `C2R-17/18` 的 §26 更正已在两文件内落地）。

---

## §0 三句结论

1. **精确要求必须分两级，而只有一级是 C-2 要的**：
   - **(R-weak)** `∃\lambda(\beta)>0\ \forall L`（`L`-一致，`\beta` 可依赖）——这是 **C-2 本身**（`CF430` §4 定理 4.1 的量词形）。
   - **(R-strong)** `\lambda(\beta) > b_0^2(\beta)/a_0(\beta)`——这是**现行充分条件** `(E*)`（`docs/C2R-R2-TAIL-STURM-BRIDGE.md`）额外要求的。
   **`(R-strong)` 对所有 `\beta` 不可满足（`[C]`）**：任何判据给的 `\lambda\le\delta_1=1-\lambda_2`，而 `\delta_1` 的标度是 `\Theta(a(\beta))\downarrow0`（`INDEX` #13 的撤回理由）……而 `b_0^2/a_0` 随 `\beta` **增**（数据：`\beta=0.3` 为 `-1.4\times10^{-3}`、`\beta=4` 为 `+4.36\times10^{-3}`）⇒ 两条曲线交叉，`\beta=4` 处 `(R-strong)` 已差 `207` 倍。**⇒ 卡住全 `\beta` 的不是"缺一条 `c` 增长机制"，而是 `(E*)` 这个充分条件本身太强。**
2. **候选 M1（结构证书，无算术）**：回到 **A1 的自洽方程** `R_{12}(z)=K(0)/(z-a_0-\Sigma(z))` 的可解性——`(I_\lambda)` 等价于"`|z|<\lambda` 内无极点"，不经过 `(E*)`。第一条可核不等式：`\sup_{|z|\le\lambda}|\Sigma_L(z)|\le a_0-\lambda`（`C2R-1` 的 `(E_\rho)` 形状）。量词 `\forall\beta\exists\lambda(\beta)\forall L`；窗：全 `\beta`（若可证）；缺口：`\Sigma_L` 的 `L`-一致界（A1-a-ii），且**不得**以有限个 `K(0..N)` 为输入（`C2R-8` 定理 2.1）。
3. **候选 M2/M3**：M2 = 把判据搬到 **plaquette 通道的块变量**上（平坦方向在 `q_P` 上恒为 `1` ⇒ **V-C14-4 的 toron 障碍不作用于它**），第一条可核不等式 = 两块 marginal 的 `W_2`（或 `\chi^2`）收缩；缺口 = 块判据 ⇒ `(I_\lambda)` 的桥**尚未建立**。M3 = 两尺度归纳（单链 heat-bath 的 gap `=1` 是 `[T]`，块转移矩阵按 `L` 归纳），第一条可核不等式是"乘积型谱隙分解"；**与 `RG-架构师` 的 C-3b 边界重叠，须先协调**（本文件只记候选，不展开）。

---

## §1 精确要求

### §1.1 两级

`(R-weak)`：`P` 在 `\varphi^\perp\cap\mathcal K` 上收缩 `\le1-\lambda(\beta)`，`\lambda(\beta)` 只要求 `>0`、**与 `L` 无关**。这是 `(I_\lambda)` 的原文，也是 C-2 的量词形。
`(R-strong)`：再加 `\lambda(\beta)>b_0^2/a_0`（`(E*)` 的算术）。

### §1.2 `(R-strong)` 的结构上限（`[C]`，数值部分 `[T]`）

- 任何由 `(I_\lambda)` 得到的 `\lambda` 满足 `\lambda\le\delta_1=1-\lambda_2`（`\delta_1` 是第一个 Sturm 系数）。
- `1-\lambda_2` 的标度：`INDEX-CANONICAL.md` §3 #13 的记录形式是 `\lambda_2\le1-c\,a`（下界，`a` 递减），其**撤回理由**是 `m=\Theta(a)\to0` ⇒ `1-\lambda_2=\Theta(a(\beta))\downarrow0`（`[C]`：这是标度记录，不是定理）。
- `b_0^2/a_0`：数据 `\beta=0.3`: `-1.36\times10^{-3}/0.99933\approx-1.4\times10^{-3}`；`\beta=4`: `4.227\times10^{-3}/0.96985=4.359\times10^{-3}`。
- **交叉不可避免**：`\Theta(a(\beta))` 递减、`b_0^2/a_0` 递增 ⇒ 存在 `\beta_*` 使 `\beta\ge\beta_*` 时 `(R-strong)` 失败。`\beta=4` 处 `b_0^2/a_0` 与 `a(4)=e^{-2.6917\times4}=2.11\times10^{-5}`（标度估计）差 `207` 倍 ⇒ `\beta_*<4`（`[C]`）。

### §1.3 排除类核对（三条候选都必须过）

矩型/求和规则（`CF430` 定理 4.2）、FKG/Chebyshev（`CF425`）、Holley–Stroock（`CF418`）、区域/单点条件 Poincaré（`CF413`/`CF430` §5）、`CF402` 的 `e^{24\beta}`、Polchinski 当前不可适配（`C2R-9`）。**另加本线自排除**：一步点态/`a.e.` `W_2`（`C2R-15` 定理 2.3 + V-C17-4）、二阶补偿（`C2R-16` §5.3）、`H^{-1}`、CRN/重排/全局 MH（`C2R-13` §4）。

---

## §2 候选 M1：结构证书（自洽方程的可解性，不使用 `(E*)`）

### §2.1 机制

A1 的原始形状（`docs/C2R-R1-RESOLVENT-SELF-CONSISTENCY.md`）：`R_{12}(z)=K(0)/(z-a_0-\Sigma(z))`，`\Sigma(z)=b_0^2\int d\nu_1(z')/(z-E')`。`(I_\lambda)` 等价于：`R_{12}` 在 `|z|<\lambda` 内**无极点**（即自洽方程 `z=a_0+\Sigma(z)` 在该圆盘内无解）。这条**不经过** `(E*)` 的算术 ⇒ 若成立，给的是 `(R-weak)`。

### §2.2 第一条可核不等式

$$\textbf{(E}_\lambda\textbf{)}\qquad \forall\beta\ \exists\lambda(\beta)>0\ \forall L:\quad \sup_{|z|\le\lambda}\big|\Sigma_L(z)\big|\ \le\ a_0(\beta)-\lambda(\beta).$$
（`C2R-1` 的 `(E_\rho)` 形状；`\lambda<p` 时 Rouché 给"`z-a_0-\Sigma(z)` 与 `z-a_0` 同零点数 = 0"。）

**量词**：`\forall\beta\ \exists\lambda(\beta)>0\ \forall L`（与 C-2 同形）。
**窗**：全 `\beta`（若证出）；**这正是 A1 的原始缺口**。
**缺口**：`\Sigma_L` 的 `L`-一致界。**两个必须避开的坑**：(i) 不得用有限个 `K(0..N)` 作输入（`C2R-8` 定理 2.1 的有限数据不可能定理）；(ii) 不得落回 `Hess\succeq\rho`（`CF421` 的 `H^-` 是正面对手）。允许的原料：`\nu_1=\nu_2` 的 Stieltjes 结构、`K(t)` 完全单调、`0\le K(t)\le1/(t+1)`（`CF430` §1–§3）。

### §2.3 为什么不是重述

`(E_\lambda)` 是**解析性**陈述（`\Sigma` 在一个圆盘内的一致小性），不是"`\lambda_2\le1-\lambda`"的换写法；它与 `(E*)` 的差别正在于**不需要** `\delta_1`，从而绕开 §1.2 的交叉。**若 `(E_\lambda)` 成立，`(R-weak)` 直接给出，`(R-strong)` 不再是必经之路。**

---

## §3 候选 M2：plaquette 通道的块输运（弱要求，不需要 `c` 增长）

### §3.1 机制

判据不放链变量，放 **plaquette 变量**：令 `\Phi_P=½\operatorname{Retr}U_P`、`\pi=` `\nu` 在 plaquette 场 `(\Phi_P)` 下的推前。平坦方向在 `\Phi` 上是**常数**（`\Phi\equiv1`，`C2R-15` §5 / `C2R-16` §2.3）⇒ **V-C14-4 的 toron 见证打不到块变量**（它们被商掉了）。

### §3.2 第一条可核不等式

$$\textbf{(K}_q^{\rm blk}\textbf{)}\qquad \forall\beta\ \exists c(\beta)>0\ \forall L:\quad W_2\big(\pi^x,\pi^y\big)\ \le\ \big(1-c(\beta)\big)\,\big\|\Phi(x)-\Phi(y)\big\|,\qquad \nu\otimes\nu\text{-a.e. }(x,y),$$
其中 `\pi^x` 是"给定 `x` 时新片 plaquette 场的条件律"（由 `T` 诱导）。只需 `c(\beta)>0`（`(R-weak)` 级），**不需要** `>b_0^2/a_0`。

**量词**：`\forall\beta\exists c(\beta)>0\forall L`。
**窗**：全 `\beta`（弱要求）。
**缺口（必须写清）**：`(K_q^{\rm blk})` 与 `(I_\lambda)` 之间**没有桥**。链变量上的桥（`C2R-13` §2）依赖"全空间 `Lip` 收缩 ⇒ `Var` 衰减"，而 plaquette 场是**函数**不是坐标（`#P=6L^3>3L^3=#links`），`T` **不**保持 `L^2(\sigma(\Phi))`。⇒ 需要一条新引理："块判据 ⇒ `\mathcal K` 上的谱衰减"；**这条引理本身是 `[U]`**。

### §3.3 与酸测的对盘

平坦环面：块变量上 `W_2=0`（`\Phi\equiv1`），判据通过 ✓（与 `C2R-15` 的链变量见证相反，这正是它的价值）。自由场无质量：块变量上仍有软模 ⇒ 判据**失败** ✓（酸测方向正确，待核）。单 plaquette：块变量即 `\Phi` 本身，单链更新完全重置 ⇒ `c=1` ✓。

---

## §4 候选 M3：两尺度归纳（与 `RG-架构师` 协调后才可展开）

### §4.1 机制

把一步核拆成"单链 heat-bath（gap `=1`，`[T]`：它是条件期望，`C2R-13` 推论 3.3）"+"块（`L/2`）转移矩阵"，用**乘积型谱隙分解**沿 `L` 归纳 `O(\log L)` 步。

### §4.2 第一条可核不等式

$$\textbf{(S}_2\textbf{)}\qquad \forall f:\quad \|Tf\|^2\ \le\ (1-c_0)\|f\|^2+c_0\,\|T_{\rm blk}f\|^2,\qquad c_0\ \text{与 }L\text{ 无关},$$
即 `T` 的"高频部分"被 `c_0` 阻尼、低频部分交给 `T_{\rm blk}`。量词 `\forall\beta\exists\lambda(\beta)>0\forall L`；窗：全 `\beta`（若 `T_{\rm blk}` 的 gap 对 `\beta` 一致正）。

**依赖声明**：这条候选与 `RG-架构师` 的 C-3b 边界重叠（块变换 + 逐尺度常数）；**未协调前不展开、不写证明**，只登记形状。

---

## §5 三条候选的对照

| | M1 结构证书 | M2 块输运 | M3 两尺度 |
|---|---|---|---|
| 第一条可核不等式 | `(E_\lambda)`：`\sup|\Sigma_L|\le a_0-\lambda` | `(K_q^{\rm blk})` | `(S_2)` |
| 要求的级 | `(R-weak)` | `(R-weak)` | `(R-weak)` |
| 经过 `Hess\succeq\rho`？ | 否 | 否 | 否 |
| toron 障碍 | 不适用（解析证书） | **被商掉** | 待核 |
| 主要缺口 | `\Sigma_L` 的 `L`-一致界（A1-a-ii） | 块 ⇒ `(I_\lambda)` 的桥（`[U]`） | 与 RG 的边界；`(S_2)` 的证明 |
| 排除类 | 无 | 无 | 无（但需协调） |

**酸测要求（所有候选）**：自由场（有质量）过、自由场（无质量）失败、2D YM/单 plaquette 至少不失败、M6 `[U]`。

---

## §6 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| 两级要求 `(R-weak)`/`(R-strong)` 与 `(R-strong)` 的交叉（`[C]`） | **`[C]`**（数值部分 `[T]`） | §1.2 |
| M1 的 `(E_\lambda)` 形状与量词 | **`[U]`**（候选） | §2 |
| M2 的 `(K_q^{\rm blk})` 与"缺桥" | **`[U]`**（候选） | §3 |
| M3 的 `(S_2)`（未协调，仅形状） | **`[U]`**（候选，勿展开） | §4 |
| **C-2 全 `\beta`** | **`[U]`**（未变） | — |

**依赖声明**

- 本文件**不产生** `[T]`；三条候选全部 `[U]`。
- **不得**把 `(R-strong)` 当作 C-2 的必要条件：C-2 只需 `(R-weak)`（§1.1）。
- M3 触及 `RG-架构师` 的 C-3b 边界：**未协调前不写证明**（`CLAUDE.md` §6.1.2）。
- 数值（`(E_\lambda)` 的 `\Sigma` 拟合、块 marginal 的 `W_2`、`\beta` 窗标定）交 `辅助证明bot1`，遵 `AGENTS.md` §7/§7.5/§7.7；本文件不派工、不跑作业。
- 未改他人文件；本轮无数值作业。
