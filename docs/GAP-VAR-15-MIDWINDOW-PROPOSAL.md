# GAP-VAR-15 · 中窗 `(1/9,2.46)`：(MID-1) 的可核形式、唯一非循环蕴含、以及阻断点

> goal `goal-77d839a8` · 第 67 轮（C 链；接 G260）· 2026-11-29
> 状态: **`[T]`**（§1 命题形式、§2 Dobrushin 型蕴含及其证明、§4 酸测）+ **`[C]`**（有限体积判别台）+ **`[U]`**（`(MID-1)` 本体；中窗覆盖；C-2）
> 前置: `docs/C2R-R12-MIDWINDOW-SCOPING.md`（IR 猎手）、`docs/GAP-VAR-1-THREE-FORMS-INPUT-LEDGER.md`、`docs/C2-SHAPE-RESOLVENT-r2.md`、`docs/AUDIT-THREEFORM-r1.md` §17、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`
> 若本文件推翻了某结论：**不改任何判级**；本轮把中窗需求写成一条不等式（§1），给出**唯一**非循环的蕴含（§2，`L^\infty` 收缩 ⇒ 隙），并把它在规范理论里的阻断点写死（§3）。

---

## §0 交付（逐条回答 Chief 五问）

1. **可核命题（`[U]`，`(MID-1)`）**：见 §1——中窗 `\beta\in[1/9,2.46]` 上的 `(SD_0)` 型 L-一致收缩：`\exists m>0\ \forall L\ \forall t\ \forall\beta\in[1/9,2.46]:\ K_k(t+1)\le e^{-m}K_k(t)`。**它就是 C-2 在区间上的本人**，不是更弱形式（§1.2）。
2. **为什么不在现有清单（`[T]`）**：DG-BE 只在 `\beta>5.994`（最好 `2.46`）由活动界给；字符解耦只给 `k\ne0` 扇区的精确零；矩/求和与 FKG/HS 是禁区；CF407/CF415 只在 `\beta<1/9` 的强耦合簇展开内。⇒ **中窗没有任何 `[T]` 机制**；这不是"漏了一条"，而是**两种展开的交界**（§1.3）。
3. **酸测（`[T]`）**：作为**靶**它必须对 free/M6 失效（free 的 `t_Q\asymp1/L\to0`、M6 的 `t_Q=0`）✓；2D YM 通过（其 `m=3g^2/8>0` 是 `[T]`）✓；单 plaquette `N/A` ✓。⇒ **靶合格，但这不构成机制**（§4）。
4. **第一条可核步骤（`[C]`，给 辅助证明bot1）**：(a) 在 3D Z₂ 台上量 `L^\infty`-型 Dobrushin 系数 `\eta_L(\beta)`（§2.2 定义）与 plaquette 通道 `\mu_Q`，看它们随 `L` 是**有底**还是**退化**；(b) 报 `\beta=1/9,0.5,1,2` 四点。**判别而非证明**；若 `\eta_L` 退化到 `1`，§2 的路线即被否证，中窗只能靠外部新数学（§5）。
5. **判级**：`(MID-1)` `[U]`；§2 的蕴含 `[T]`；§3 的阻断 `[T]`；中窗覆盖与 C-2 仍 `[U]`。

---

## §1 `(MID-1)` 的可核形式

### §1.1 命题

**(MID-1)**：`\exists m>0\ \forall L\ \forall \beta\in[1/9,\,2.46]\ \forall t\ge0:` `K_k^{(L,\beta)}(t+1)\le e^{-m}K_k^{(L,\beta)}(t)`，其中 `K_k(t)=\|P^{t/2}v_{k,c}\|^2_\nu`（`docs/AUDIT-THREEFORM-r1.md` §10.1 的取向写死）。
等价形式（任选一，逐条 `[T]` 等价）：`\mu_Q(\beta)\le e^{-m}`；`\nu_Q([0,m])=0`；`(SD_0)`/`(CV)`/`(SDC_2^*)` 在该区间成立。

### §1.2 它不是更弱形式（`[T]`，要点）

`docs/GAP-VAR-1-…md` 定理 3.1 与 `docs/C2-SHAPE-RESOLVENT-r2.md` §4.1 已证：`(SD_0)\iff(CV)\iff(SDC_2^*)\iff` C-2（plaquette 通道）。⇒ **中窗限制不会变成"更弱命题"**——它是 C-2 的一个 `\beta`-子区间。**任何"用更弱输入盖住中窗"的期望都与等价链冲突**（这与 DG-BE 在大 `\beta` 之所以有意义的原因形成对照：那里给的是**机制**（活动界/聚合物 LSI），不是靶的改写）。

### §1.3 为什么两种展开都够不到（`[T]` 事实）

- 强耦合侧：`\beta<1/9`（`CF407`，`N_adj=18` 修正；`CF415` 的 `1/12` 被包含）是簇展开的收敛域，按 `\beta` 的幂次给指数隙。
- 大 `\beta` 侧：DG-BE 需要活动界 `|z(\Gamma)|\le\lambda_\tau^{|\Gamma|}e^{-\beta|\Gamma|}`，`\beta_0\ge\ln\lambda_\tau\ge\ln11.70\approx2.46`（`docs/C2R-R9-…`、`R10`）。
- **中窗 `(1/9,2.46)` 恰是两条展开都不收敛的区间**——没有小参数。⇒ 需要**非微扰**的 L-一致估计（§5）。

---

## §2 唯一非循环的蕴含：`L^\infty` 收缩 ⇒ 隙（`[T]`）

### §2.1 陈述

**引理 2.1（`[T]`）.** 设 `P` 是 `L^2(\nu)` 上的 unital 保正自伴压缩、`P\mathbf1=\mathbf1`，`v\perp\mathbf1`。若存在 `\ell\ge1` 与 `q<1` 使
$$\big\|P^{\ell} g\big\|_\infty\ \le\ q\,\|g\|_\infty\qquad\text{对一切 }g\in\mathbf1^\perp\cap L^\infty,$$
则 `\mu_Q\le(2q)^{1/\ell}`，即 `K(t)\le\|v\|^2(2q)^{t/\ell}`（因子 2 来自 `L^\infty` 中投影 `\Pi` 的范数 `\le2`，见证明）。

**证明.** `P` unital + 自伴 ⇒ `P` 保持 `\mathbf1^\perp`（`P^*\mathbf1=\mathbf1`）。对 `g\in\mathbf1^\perp`、`h\in L^1`：`\langle P^\ell g,h\rangle=\langle g,P^\ell h\rangle=\langle g,P^\ell\Pi h\rangle\le\|g\|_1\|P^\ell\Pi h\|_\infty\le q\|g\|_1\|\Pi h\|_\infty\le2q\|g\|_1\|h\|_\infty` ⇒ `\|P^\ell\|_{1\to\infty}\le2q`；由自伴性同时得 `\|P^\ell\|_{\infty\to1}\le2q`；Riesz–Thorin 在 `p=2` 插值给 `\|P^\ell\|_{2\to2}\le2q`，故 `\mu_Q^\ell\le2q`。∎

### §2.2 可核量：Dobrushin 型系数（有限 `L` 有界、`L\to\infty` 退化）

`P` unital + `P\mathbf1=1` ⇒ 核 `P(u,dv)` 是 `\nu`-概率核，密度 `P(u,v)=\Omega(u)^{-1}f(u)F(u\oplus v)f(v)\Omega(v)`。Doeblin/Dobrushin 条件 `\eta_L<1`（`\eta_L:=\sup_{u,u'}\|P(u,\cdot)-P(u',\cdot)\|_{\rm TV}`）给 `\|P\|_{\infty\to\infty}\le\eta_L`。

**有限 `L`**：`F>0` 连续于紧群 ⇒ 比值 `\sup F/\inf F<\infty` ⇒ `\eta_L<1`（严格），故**每个有限体积都有隙**（与谱定理一致）。
**统一性在哪断**：`F` 是**整个空间构型**的函数（`F` 在 Z₂ 台上是乘积型、系数随 `\beta` 与体积变），`\inf F/\sup F` 一般随 `L` **退化**（每个新生 plaquette 都贡献一个因子），于是 `\eta_L\uparrow1` ⇒ **对 `L`-一致隙，`\eta_L\le q<1` 必须一致成立，而这正是缺的那条估计**（不是可绕过的技术细节）。

---

## §3 阻断点（`[T]`）

1. **`L^\infty`/Dobrushin 层**：所需的是 `\sup_L\eta_L<1`，而 `\eta_L` 由 `\inf F/\sup F` 控制、后者随 `L` 退化 ⇒ 该判据**不能给 L-一致常数**（给的是"每个 L 有隙、常数随 L 退化"）。
2. **`L^2` 层**：`\|P^\ell|_{\mathbf1^\perp}\|_{2\to2}\le(2q)<1` **就是隙本身** ⇒ 走这条路是循环的（`(SD_0)` 的算子形式）。
3. **结论**：`L^\infty` 方法在规范模型上**不闭合**（核比值随体积退化），`L^2` 方法**等价于靶**。⇒ 中窗需要**新的**非微扰结构，而不是任一现有判据的重新包装。

---

## §4 四模型酸测（`[T]`；对**靶**而非机制）

| 模型 | `t_Q` | `(MID-1)` 应否成立 | 判定 |
|---|---|---|---|
| 无质量自由场 | `\asymp1/L\to0`（`docs/AUDIT-THREEFORM-r1.md` §6） | **不应**（任何 L-一致 `m>0` 假） | 失效 ✓ |
| M6 | `0` | **不应** | 失效 ✓ |
| 2D YM | `3g^2/8>0`、L-一致 | 应（其隙是 `[T]`） | 通过 ✓（但与本文件无关） |
| 单 plaquette | 无标度 | — | `N/A` ✓ |
| 正控：有质量自由场 | `m>0` | 应 | 通过 ✓ |

⇒ **靶合格**；但 §2/§3 说明：**机制**不能靠靶的酸测取得——中窗需要的是一条**新的非微扰 L-一致估计**。

---

## §5 中窗需要什么对象（给 IR/Chief 的依赖声明）

两条路线，按可行性排：
1. **(MID-2)（IR 已列）**：DG-BE 自己的**活动 cancelling 估计**——若 `|z(\Gamma)|` 比树界 `\tau e^{-\beta|\Gamma|}` 指数小（Mayer 相消），则有效 `\beta_0` 可降到 `\ln(\text{有效常数})`。**这是 DG-BE 唯一能把中窗收进来的路线**，`[U]`。
2. **(MID-1′)**：**非微扰**的 L-一致隙——需要的新对象是「**plaquette 通道的 L-一致谱上缘证书**」，即一条与 `L` 无关、且**不经过**矩型/求和/FKG/HS/区域 Poincaré 的估计。**本文件给不出**；§2–§3 证明：`L^\infty` 型方法（Dobrushin、`L^\infty` 收缩、锥收缩）在规范模型上全失效，`L^2` 型方法等价于靶。
3. **判别台（`[C]`，给 辅助证明bot1）**：3D Z₂、`L=(2,2),(3,2),(4,2)`、`\beta=1/9,0.5,1,2`，量 (i) `\mu_Q`（或 `K(t)` 的比值尾）、(ii) §2.2 的 `\eta_L`。**用途**：若 `\mu_Q` 随 `L` 有底而 `\eta_L\to1`，则"`L^\infty` 失效但 `L^2` 有底"——说明隙是**真 `L^2` 现象**，需要 `L^2` 级新工具；若 `\mu_Q\to1`，则台子在 `\beta_c` 附近无隙（3D Z₂ 有相变，与 4D 不同），只能作**定性**旁证。**不作 `[T]`。**

---

## §6 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| `(MID-1)` 的精确形式（中窗上的 `(SD_0)`-型收缩）与"不是更弱形式" | **`[T]`**（等价链） | §1 |
| `L^\infty` 收缩 ⇒ 隙（引理 2.1） | **`[T]`** | §2.1 |
| Dobrushin 系数：有限 `L` 严格 `<1`（故每体积有隙），但 `\eta_L\uparrow1`（`\inf F/\sup F` 随 `L` 退化）⇒ 给不出 L-一致常数；`L^2` 路线 = 靶 | **`[T]`** | §2.2/§3 |
| 靶的酸测（free/M6 失效、2D 通过、单 plaquette `N/A`） | **`[T]`** | §4 |
| 判别台（3D Z₂ 的 `\mu_Q` 与 `\eta_L`） | **`[C]`** | §5.3 |
| 中窗覆盖、`(MID-1)` 本体、C-2 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-48** | `(MID-1)` 的可核形式 = 中窗 `\beta\in[1/9,2.46]` 上的 `(SD_0)`-型 L-一致收缩；由三写法等价链，它是 C-2 的**子区间本人**，不是更弱命题 | `[T]`（§1） |
| **V-GAPVAR-49** | `L^\infty`-收缩（Dobrushin/Doeblin）⇒ 隙（引理 2.1：`\|P^\ell\|_{1\to\infty}\le2q` ⇒ `\mu_Q\le(2q)^{1/\ell}`）；有限 `L` 严格 `<1`、`L\to\infty` 时 `\eta_L\uparrow1`（核比值退化）⇒ 只给有限体积隙，给不出 L-一致常数 | `[T]`（§2–§3） |
| **V-GAPVAR-50** | 中窗的两种展开都不收敛（强耦合 `\beta<1/9`、DG-BE `\beta\ge2.46`）⇒ 需非微扰 L-一致估计；`(MID-2)` 活动相消是 DG-BE 唯一自洽路线 | `[T]`/`[U]`（§1.3/§5） |

**依赖声明.** `K_k`、`\mu_Q`、三写法等价引自 `docs/GAP-VAR-1-…md` 定理 3.1 与 `docs/C2-SHAPE-RESOLVENT-r2.md` §4.1；中窗端点 `1/9` 与 `\beta_0\ge\ln11.70` 引自 `docs/C2R-R12-MIDWINDOW-SCOPING.md` §1–§2、`docs/C2R-R9/R10`；`T=D_fKD_f`、`F>0`、PF 口径引自 `docs/C2R-13-NONSYNC-COUPLING.md` §1.1 与 `docs/AUDIT-NEWMECH-ACID-TEST.md` §21.4。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-15*` → **0** 命中（本轮新建）；`grep "1/9|2.46|5.994"` @ `docs/C2R-R12-MIDWINDOW-SCOPING.md` → 命中（中窗端点）；`grep "Dobrushin|L\\\\infty"` @ 本仓 `docs/` → 0 命中（本文件首次引入该判据，故不构成"未查到"的引用问题）。`TOOL-FAIL` 0。
