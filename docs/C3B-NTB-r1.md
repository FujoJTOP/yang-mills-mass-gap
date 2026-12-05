# 构造性场论 · C3B-NTB-r1：NT 证书 B（面积律/弦张力）—— 两件分开写，及「B 是否比 (NT) 更易」的判定

> goal `YM-4D-SU2-C-CHAIN`（组 "YM-4D-SU(2) 攻关" 总目标；无数字 goal-id）· 第 12 轮（C-3b-B 第 1 轮）· 2026-11-29
> 状态: **[T]**（§1 方向、§4 判定、§5 酸测口径、§10 判死）+ **[U]**（(i) 全 β `σ>0`、(ii) trial-state 严格上界）· **r1 末（V-C3B-19 后）：B 当前构造判死，见 §10；本文件结论以 §10 为准。**
> 前置: `C3B-NT-TRIVIALITY-UPPER.md`、`CF411`、`CF430` §1/§4、`C3B-UM-OBJECT-A-r1.md` §1
> 定位: 按用户裁定「先 B 后 A」写 B 的两件，并判 B 是否比 (NT) 更易。**不声称 C-3b 或 (NT) 为 `[T]`。**

---

## §0 结论（四句）

**`[T]` ① 方向是对的。** `\lambda_*=e^{-m_L}=\max\mathrm{spec}(T|_{\Omega^\perp})`；对任何归一 `\varphi\in\Omega^\perp`，`\mathrm{RQ}_T(\varphi)=\langle\varphi,T\varphi\rangle\le\lambda_*`。**⇒ 若能造 trial state 使 `\mathrm{RQ}_T(\varphi)\ge e^{-Ca}`，则 `\lambda_*\ge e^{-Ca}` ⇒ `m_L\le Ca`——这正是 (NT) 要的上界。** 方向没有写反（`\lambda_*` 是 `\Omega^\perp` 上的**最大**特征值）。

**`[U]` ② (i) `\sigma>0` 全 β 不在库内。** 库内只有强耦合区（`CF411` 的涡旋自由能 `=2βA` 是**涡旋**量，不是 Wilson 圈面积律；强耦合 Wilson 面积律是 Osterwalder–Seiler 型外部标准结果 `[T]`，给 `\sigma_{\rm lat}>0` 在 `\beta<\beta_0`）。**全 β 面积律/禁闭在 4D 纯 `SU(2)` 未证**（数值全 β 成立；文献无证明；自发布 S1 只到 `\beta\le0.81348`，`[C]`）。⇒ **B 依赖 `\sigma>0` 的全 β 证明。**

**`[U]` ③ (ii) 从 `\sigma` 到 `m_L` 的严格上界是 trial-state 问题。** 需：`\mathrm{RQ}_T(\varphi_R)\ge e^{-V(R)}`（flux-tube trial state）与 `V(R)\le C\sqrt{\sigma_{\rm lat}}`（`R\sim1/\sqrt{\sigma_{\rm lat}}`）。两步都未证；精确缺失步在 §3。

**`[T]` ④ 判定：B **不比 (NT) 更易**。** `(i)` 的 `\sigma>0` 全 β 是**禁闭**陈述，比「质量隙上界」`(NT)` **更强**；`(ii)` 的 trial-state 步本身也是 `[U]`。**⇒ B 把一个未证命题换成一个更强的未证命题 + 一条新的 trial-state 缺口；它不是更便宜的证书**（这正是「先 B 后 A」要 B 先判死的原因：B 依赖的输入目前不存在）。

---

## §1 定义与方向（`[T]`）

**`[T]` Wilson 圈**：`W(C)=\frac1{\cal N}\langle\mathrm{tr}\prod_{\ell\in C}U_\ell\rangle`（`\cal N` 归一使 `W(\emptyset)=1`）；面积 `A(C)` = 最小生成曲面面积（格点单位）。

**`[T]` 弦张力**：若对 `R,T\to\infty`（`R,T` 为圈的空间/时间边长）
$$-\log W(R,T)\ =\ \sigma_{\rm lat}\,RT\ +\ o(RT),$$
则 `\sigma_{\rm lat}\ge0` 是格点弦张力；物理弦张力 `\sigma_{\rm phys}=\sigma_{\rm lat}/a^2`。

**`[T]` 转移矩阵与质量**：`\lambda_*=e^{-m_L}=\max\mathrm{spec}(T|_{\Omega^\perp})`，`m_L=\inf\mathrm{supp}\,\nu`（`CF430` §4 的零动量 plaquette 谱测度）。

**`[T]` 方向**：对 `\varphi\in\Omega^\perp`、`\|\varphi\|=1`：`\mathrm{RQ}_T(\varphi)=\langle\varphi,T\varphi\rangle\le\lambda_*`。**⇒ `\mathrm{RQ}_T(\varphi)\ge e^{-Ca}` ⇒ `m_L\le Ca`。**（`\lambda_*` 是最大值，不是最小值；这一条是 B 的全部方向依据。）

---

## §2 (i) `\sigma>0` 的下界形式与 β 窗口

### 2.1 强耦合区（`[T]`，外部标准结果）

**`[T]`** `\beta<\beta_0`（强耦合展开收敛半径）时，Wilson 圈满足面积律
$$W(R,T)\ \le\ e^{-\sigma_{\rm lat}RT},\qquad \sigma_{\rm lat}\ge c_0>0\ \ (\beta\le\beta_0),$$
由 Osterwalder–Seiler 型 polymer/character 展开（标准外部定理；本库未逐字重证）。**`\sigma_{\rm lat}` 在 `\beta\to0` 时 `\sim-\log\beta>0`。**
**`[T]` 与 `CF411` 的区别**：`CF411` 的 `2βA` 是**涡旋自由能**（`\zeta=e^{-2\beta}`），**不是** Wilson 圈面积律；不能直接当 `\sigma>0` 的证据。

### 2.2 全 β（`[U]`，B 的硬依赖）

**`[U]`** `\sigma_{\rm lat}(\beta)>0` 对**一切** `\beta`（或至少沿 `\beta(a)` 的轨迹 `\beta\ge\beta_0`）。**4D 纯 `SU(2)` 的全 β 禁闭/面积律未证**：数值全 β 成立；已发表文献无证明；自发布 S1（Rémondière）只到 `\beta\le0.81348`、`[C]`、且证书未独立验证。
**`[T]` 窗口口径**：B 需要的是**轨迹上的** `\sigma_{\rm lat}(\beta(a))\ge c\,a^2`（等价 `\sigma_{\rm phys}\ge c>0`），不是全 β 的格点值；`\beta(a)` 由 U1 给定。

---

## §3 (ii) 从 `\sigma` 到 `m_L\le Ca`：trial-state 严格上界（`[U]`）

### 3.1 构造

**`[U]` trial state**：取空间 Wilson 圈 `W_R`（时间片上的空间环，边长 `R`），
$$\varphi_R:=\frac{W_R-\langle W_R\rangle\Omega}{\|W_R-\langle W_R\rangle\Omega\|}\ \in\ \Omega^\perp .$$
**`[U]` Rayleigh 商**：`\mathrm{RQ}_T(\varphi_R)=\langle\varphi_R,T\varphi_R\rangle`；由谱分解/圈-圈关联
$$\mathrm{RQ}_T(\varphi_R)\ \ge\ e^{-V(R)},$$
`V(R)` 是静态势（`W(R,T)\sim e^{-V(R)T}`，`T\to\infty`）；**等价地**：`W_R` 在谱分解中与能量 `\le V(R)` 的态有非零耦合。

### 3.2 面积律 ⇒ `V(R)\le C\sqrt{\sigma_{\rm lat}}`

**`[U]`** 面积律给 `V(R)=\sigma_{\rm lat}R+O(1)`（`R` 大）；取 `R=R_*:=1/\sqrt{\sigma_{\rm lat}}`（格点单位下 `R_*\sim1/(a\sqrt{\sigma_{\rm phys}})\gg1`，面积律适用）：
$$V(R_*)\ \le\ C\sqrt{\sigma_{\rm lat}}\qquad(C\ \text{绝对}).$$

### 3.3 结论（条件形式）

**`[U]`** 若 (i) `\sigma_{\rm lat}(\beta(a))\ge c\,a^2`（`\sigma_{\rm phys}\ge c>0`）且 (ii) §3.1–§3.2 成立，则
$$m_L\ \le\ V(R_*)\ \le\ C\sqrt{\sigma_{\rm lat}}\ \le\ C'\,a\qquad\Longrightarrow\qquad m_L\le C'a .$$
**⇒ 这就是 (NT) 的轨迹形** `m_L(\beta(a))\le C a`。**两件都 `[U]`；本条不是 `[T]`。**

### 3.4 精确缺失步

1. **(T1)** `\mathrm{RQ}_T(\varphi_R)\ge e^{-V(R)}`：需 `W_R` 与静态势态的耦合 `\ne0` 且该态能量 `\le V(R)`（谱分解 + 静态势极限存在）。
2. **(T2)** `V(R)\le C\sqrt{\sigma_{\rm lat}}` 在 `R=R_*`：需面积律在 `R\sim1/\sqrt{\sigma_{\rm lat}}` 上成立（`R` 大是格点单位意义，`\sigma_{\rm phys}` 固定时成立）。
3. **(T3)** `\sigma_{\rm lat}\ge c a^2`（全 β/轨迹）——即 §2.2。
**三条都未证；T1/T2 是 trial-state 的严格化，T3 是全 β 禁闭。**

---

## §4 判定：B 比 (NT) 更难还是更易？（`[T]`）

**`[T]` B 依赖的输入比 (NT) 更强。**
- `(NT)` = `m_L\le Ca`（质量隙的**上界**，一个谱量）；
- `\sigma>0` 全 β = **禁闭/面积律**（Wilson 圈的**非微扰**行为，对所有大圈）；**它蕴含 `(NT)` 吗？** 数值上 `m\approx c\sqrt{\sigma}`，但**没有已知定理** `\sigma>0\Rightarrow m\le C\sqrt{\sigma}`；反过来 `(NT)` 也不蕴含 `\sigma>0`。**两者是不同观测量，方向不同（`C3B-NT-TRIVIALITY-UPPER.md` §2.2 已 `[T]` 判）。**
- 因此 B 把一个未证的谱上界换成一个**未证的禁闭陈述 + trial-state 缺口**；**B 不比 (NT) 易，严格说更难**（全 β 禁闭在 4D 纯 `SU(2)` 是公开问题）。
**`[T]` 结论（给「先 B 后 A」的口径）**：B 的输入 `\sigma>0` 全 β 目前**不存在**（文献 0 命中；自发布只到 `\beta\le0.81`、`[C]`）。**⇒ B 现在不能给 `[T]`；若按裁定 B 判死，则转 A。** `ASSEMBLY` 的 `(NT)` 在 B 未成前**逐字保留 `[U]`**，不得默认成立。

---

## §5 四模型酸测口径（B 是证书，不是机制；仍记录）

| 模型 | `\sigma` | B 的预期 | 判 |
|---|---|---|---|
| 自由场 | `0` | B **必须失败**（无弦张力，`m` 与 `\sigma` 无关） | ✓（B 依赖 `\sigma>0`） |
| 2D YM | `>0`（精确面积律） | **通过**（`m\sim\sigma\lesssim C\sqrt{\sigma}` 小 `g` 时成立） | ✓ |
| 单 plaquette | 无面积律 | **N/A**（证书不适用，不是失败） | 记 N/A |
| 4D 强耦合 | `>0` | **通过**（§2.1） | ✓ |

**`[T]`** B 在自由场上失败、在 2D YM/强耦合通过——与证书的语义一致；**单 plaquette 记 N/A**（无弦张力），不强行判过/不过。

---

## §6 状态表

| 件 | 判 | 位置 |
|---|---|---|
| 方向 `\mathrm{RQ}_T\le\lambda_*\Rightarrow m_L\le Ca` | **`[T]`** | §1 |
| (i) 强耦合 `\sigma>0`（外部 O–S 型） | **`[T]`**（外部，未逐字重证） | §2.1 |
| (i) 全 β/轨迹 `\sigma>0` | **`[U]`**（4D 纯 SU(2) 未证） | §2.2 |
| (ii) trial-state `\mathrm{RQ}\ge e^{-V(R)}` | **`[U]`**（T1） | §3.1 |
| (ii) `V(R)\le C\sqrt{\sigma}` | **`[U]`**（T2） | §3.2 |
| 条件结论 `m_L\le Ca` | **`[U]`**（条件于 (i)+(ii)） | §3.3 |
| B vs (NT) 更难 | **`[T]`** | §4 |
| **B 整体 / (NT) / C-3b** | **`[U]`** | —— |

---

## §7 I2/I5 合规

**`[T]`** 不引 C-2 的估计（I2）；`\beta(a)` 用 U1 的两圈式、不含隙量（I3）；无 `e^{24\beta}`、区域/单点 Poincaré、矩型/求和规则、FKG/Chebyshev（I5）；面积律/弦张力是**独立观测量的外部输入**，不是 C-2 的估计。

---

## §8 检索 / 工具记录（`AGENTS.md §1`）

| # | 工具 | 目标 / 检索式 | 状态 | 结果 |
|---|---|---|---|---|
| 1 | read | `docs/C3B-NT-TRIVIALITY-UPPER.md` | **OK** | 285 行全读（定义、方向表、§2.2） |
| 2 | read | `docs/CF411`（涡旋自由能） | **OK** | 确认 `2βA` 是涡旋量、非 Wilson 面积律 |
| 3 | read | `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1/§4 | **OK** | `\lambda_*=e^{-m_L}`、`m_L=\inf\mathrm{supp}\,\nu` |
| 4 | read | `docs/C3B-UM-OBJECT-A-r1.md` §1 | **OK** | `\Phi_a` 归一化、`\beta(a)` |
| 5 | read | `docs/REFS-C3B-NT-ALTERNATIVES.md` | **OK** | 87 行全读（S1 `\beta\le0.81348`、`[C]`；无全 β 面积律） |
| 6 | glob | `docs/C3B-NTB-*.md` | **OK** | 命中 **1**（本文件是第一个） |
| 7 | 撤回台账 | `INDEX-CANONICAL.md` §3（#9/#13/#26/#27）、§8.2（R11）、§13（#1）逐条 | **OK** | **0** 条与本文件的面积律/trial-state 陈述冲突 |

**`TOOL-FAIL`：0。** 本文件**无数值作业**（纯解析；未调用 辅助证明bot1）。**未改他人文件。**

---

## §9 一句话

**`[T]`**：方向 `\mathrm{RQ}_T\le\lambda_*` 正确；B 依赖的全 β `\sigma>0` 是比 `(NT)` 更强的未证陈述；**B 不比 (NT) 易**。**`[U]`**：全 β 面积律、trial-state `\mathrm{RQ}\ge e^{-V(R)}`、`V(R)\le C\sqrt{\sigma}`。**B 现在不能给 `[T]`；`(NT)` 保留 `[U]`，不得默认成立。**

---

## §10（r1 末，回应 V-C3B-19 审计）**B 当前构造判死**

### 10.1 `\mathrm{RQ}` 的方向与对象：两处都错（`[T]`）

**`[T]` 方向**：对 `\varphi=\sum c_n\varphi_n`（`T\varphi_n=e^{-E_n}\varphi_n`），`\mathrm{RQ}_T(\varphi)=\sum|c_n|^2e^{-E_n}`；若 `V(R)` 是**最低**耦合能（`E_{\min}=V(R)`），则 `e^{-E_n}\le e^{-V(R)}` ⇒
$$\mathrm{RQ}_T(\varphi)\ \le\ e^{-V(R)} .$$
**§3.1 的 `\ge` 方向反了。** 要得 `\lambda_*\ge e^{-V(R)}`，须用**通道最大特征值**（`W_R`-循环子空间上 `T` 的最大本征值 `=e^{-E_{\min}}`），不是 trial state 的 `\mathrm{RQ}`。
**`[T]` 对象**：空间**闭圈** `W_R` 是**胶球型**算符（其通道基态能量 `\ge m_L`），**不是**静态势 `V(R)` 的算符；静态势来自**开弦/静态源对**（矩形圈的固定时间关联），不在 `K_Q` 内。**⇒ §3.1 的 `\varphi_R` 既方向错、又不在 `K_Q`；给不出 `\lambda_*` 的下界。**

### 10.2 自能常数：结构性阻塞（`[T]`）

**`[T]`** 面积律的精确形式是
$$V(R)=c+\sigma_{\rm lat}R+o(1),\qquad c=O(1)\ \text{（格点单位，静态源自能）}.$$
取 `R_*=1/\sqrt{\sigma_{\rm lat}}`：`V(R_*)=c+\sqrt{\sigma_{\rm lat}}+o(1)=O(1)`（因 `\sqrt{\sigma_{\rm lat}}=a\sqrt{\sigma_{\rm phys}}\to0`、而 `c=O(1)`）。**⇒ 谱界 `m_L\le V(R_*)` 只给 `m_L\le O(1)`，不是 `Ca`。**
**`[T]` 为什么不能简单减除**：`V(R_1)-V(R_0)` 消去 `c`，但**差不是任何态的能量**，`m_L\le(\text{差})` 这条不等式没有来源；`m_L\le V(R)` 用的是**绝对**能量，减除 `c` 就破坏它。**⇒ 即使全 β `\sigma>0` 成立，这条路线也给不出 `Ca`；这是结构性阻塞。**

### 10.3 结论（`[T]`）：**B 当前构造死**

**`[T]`** 两处独立致命：(1) `\mathrm{RQ}` 方向 + 对象错（闭圈≠静态势、不在 `K_Q`）；(2) 自能常数 `c=O(1)` ⇒ 至多 `m_L\le O(1)`。**⇒ `C3B-NTB-r1` 的 B 构造不能给 `(NT)`；按用户裁定「B 判死 → A」应启动 A（宣布权在 Chief/用户）。**
**`[U]` 若要 B 修正后继续**，精确句必须是：
$$\exists\varphi\in K_Q\ (\text{或 }K_Q\text{ 上的通道算符 }\mathcal O),\quad \mathrm{RQ}_T(\varphi)\ \ge\ e^{-Ca}\ \ \big(\text{或 }E_{\min}(\mathcal O)\le Ca\big),$$
且**不含自能常数**。**但任何满足此式的 `K_Q` 算符/态，其能量 `\le Ca` 本身已是对质量隙的 variational 上界——这就是靶，不是更便宜的证书。** ⇒ **B 判死，A 接手**。
**`[T]` `(NT)` 等级**：仍 `[U]`；ASSEMBLY 逐字保留 `[U]`，不得默认成立。

### 10.4 状态表（r1 末）

| 件 | 判 | 位置 |
|---|---|---|
| 10.1 `\mathrm{RQ}\le e^{-V(R)}`（方向更正） | **`[T]`** | §10.1 |
| 10.1 闭圈 ≠ 静态势、不在 `K_Q` | **`[T]`** | §10.1 |
| 10.2 `c=O(1)` ⇒ 至多 `m_L\le O(1)` | **`[T]`** | §10.2 |
| 10.2 减除 `c` 不能救 | **`[T]`** | §10.2 |
| **B 当前构造** | **`[T]` 判死** | §10.3 |
| B 修正后的精确句（需 `K_Q`、无自能） | **`[U]`**（且不更便宜） | §10.3 |
| `(NT)` / C-3b | **`[U]`** | —— |

**`[T]` I2/I5 合规**：本 § 不引 C-2；`\beta(a)` 不含隙量；无 I5 禁入类；审计更正是谱论/量纲算术，不是矩型/求和规则输入。
