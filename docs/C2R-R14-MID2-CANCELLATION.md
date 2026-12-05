# C2R-R14：`(MID-2)` Mayer 活动相消 —— 命题、前四阶与真实影响

> goal `goal-77d839a8` · C 链第 67 轮 · 2026-11-29
> 状态: **`[T]`**（§1 的对象关系；§2 的 `|Γ|\le4` 累积量公式；§3 的算术）· **`[C]`**（前四阶联合缺陷概率可用数值/小格点给出）· **`[U]`**（联合缺陷上界/负关联不等式；`\lambda_{\rm eff}` 的显式值）
> 前置: `docs/C2R-R13-LAMBDA-TAU-TIGHT.md`、`docs/C2R-R9-G3-ACTIVITY-BOUND.md`、`research/cf/_gapvar_g3_1.out`、`docs/CF416`、`docs/CF421-EXACT-DECOMPOSITION.md`、`docs/CF425`（SU(2) 无乘积序）、`docs/INDEX-CANONICAL.md` §3
> 若本文件推翻了某结论: 无（把 R12 §3 的 `(MID-2)` 写成可核命题并给前四阶；不改任何 C-2 判级，不改他人文件）。

---

## §0 三句

1. **(MID-2) 的准确形式**：`\exists\lambda_{\rm eff}<\infty\ \exists c\ge0\ \forall\beta\ge\beta_1\ \forall\Gamma:\ |z(\Gamma)|\le\lambda_{\rm eff}^{|\Gamma|}e^{-(\beta+c)|\Gamma|}`，目标 `\lambda_{\rm eff}\le12`（`\beta_0\le\ln(2\lambda_{\rm eff})\approx3.18$，领先 `\ln12=2.485`）或更强；与树界的关系是：树界用 `\mu(\eta_P)\le e^{-\beta}` + 树计数（`\lambda\le20`），(MID-2) 用的是**联合缺陷概率的符号相消**（Mayer 系数是**累积量**，不是乘积）。
2. **第一条可核步**：`|z(\Gamma)|` 在 `|\Gamma|\le4` 精确等于**缺陷指示量的累积量**（`z_2=\mathrm{Cov}(\eta_P,\eta_Q)`、`z_3` 三阶、`z_4` 四阶）；用**单 plaquette 权重**（`[T]`）与**联合缺陷概率** `\mu(\eta_B)`（`[C]`，数值/小格点）即可算。**缺的一条**是**联合缺陷概率的严格上界**（或负关联）`\mu(\eta_B)\le c_{|B|}e^{-\beta|B|}`、`|z(\Gamma)|\le\lambda_{\rm eff}^{|\Gamma|}e^{-(\beta+c)|\Gamma|}`；现有语料只有单点 `\mu(\eta_P)\le e^{-\beta}`（`CF416`），**没有**多点。
3. **真实影响**：若相消只把 `\lambda_{\rm eff}` 从 20 降到 ~15，`\beta_0` 从 3.045 只降到 `\ln16\approx2.77`，中窗 `(1/9,2.77)` 仍在；要覆盖到 `1/9` 需 `\lambda_{\rm eff}\approx e^{1/9}\approx1.12`（几乎等于“无熵”，**不现实**）。⇒ **(MID-2) 至多是定量改进，不是中窗解法**。

---

## §1 `[T]` 对象与命题

**缺陷指示量**：`\eta_P:=1_{\{q_P<0\}}`；`w(C)=\mu(\eta_P=1\ \forall P\in C,\ \eta_P=0\ \forall P\notin C)`。Mayer 展开的**活动** `z(\Gamma)` 是 `\log` 型**累积量**：
$$z(\Gamma)=\sum_{\pi\ \text{partition of }\Gamma}(-1)^{|\pi|-1}(|\pi|-1)!\prod_{B\in\pi}\mu(\eta_B),\qquad \mu(\eta_B):=\mu\Big(\bigcap_{P\in B}\eta_P\Big).$$
**树图界**（`C2R-R9` §2）：`|z(\Gamma)|\le\tau(\Gamma)\prod_{P\in\Gamma}\mu(\eta_P)^{?}`——严格写 `|z(\Gamma)|\le\tau(\Gamma)e^{-\beta|\Gamma|}`（用 `\mu(\eta_P)\le e^{-\beta}` 与 `|\eta_P|\le1`）。DFS 给 `\sum_{|\Gamma|=n}\tau(\Gamma)\le20^{n-1}`（`C2R-R13`），故 `\lambda\le20`。
**(MID-2)**：用 `\mu(\eta_B)` 的**联合**结构与**符号**（`z` 是交替和），把有效指数从 `\beta` 提到 `\beta+c`、或把底数从 20 降到 `\lambda_{\rm eff}`。**量词**：`\exists\lambda_{\rm eff}<\infty\ \exists c\ge0\ \forall\beta\ge\beta_1\ \forall` 连通 `\Gamma\ \forall L`；`\lambda_{\rm eff},c` **与 `L` 无关**。

---

## §2 `[T]/[C]` `|\Gamma|\le4` 的精确活动

**`[T]` 公式**（累积量）：
- `z_1=\mu(\eta_P)`；
- `z_2=\mu(\eta_P\eta_Q)-\mu(\eta_P)\mu(\eta_Q)=\mathrm{Cov}(\eta_P,\eta_Q)`；
- `z_3=\mu(\eta_P\eta_Q\eta_R)-\mu(\eta_P\eta_Q)\mu(\eta_R)-\mu(\eta_P\eta_R)\mu(\eta_Q)-\mu(\eta_Q\eta_R)\mu(\eta_P)+2\mu(\eta_P)\mu(\eta_Q)\mu(\eta_R)`；
- `z_4`：四阶累积量（三项展开，15 项）。
**`[C]` 可算**：`\mu(\eta_P)\le e^{-\beta}`（`[T]`，`CF416`）；`\mu(\eta_P\eta_Q)` 等**联合**概率可用**小格点数值**（3D Z2 台已有；4D SU(2) 小格点可测），或对**最近邻对**用单 plaquette 条件律做**近似**（`[C]`）。
**`[U]` 缺件（逐字）**：
> **(JC)** `\exists c_{|B|}<\infty\ \forall B,|B|\le4\ \forall\beta:\ \mu(\eta_B)\le c_{|B|}\,e^{-\beta|B|}\cdot e^{-c|B|}`，且 `c_{|B|}` 与 `L` 无关；或更强：`\mathrm{Cov}(\eta_P,\eta_Q)\le0`（负关联）。
**为什么缺**：SU(2) **无乘积序**（`CF425`），FKG/Lee–Yang 不可用；`\eta_P` 是 `q_P` 的**递减**指示，若 `q` 场**正关联**（Ginibre 型），则 `\mathrm{Cov}(\eta_P,\eta_Q)\ge0`（**正**，不是负）——所以负关联**方向不明**，不能假定。**唯一可用的符号**来自 `z_3,z_4` 的**交替和**：三阶/四阶可能相消，但需 (JC) 或等价的**累积量界**。

---

## §3 `[T]` 算术：相消能走多远

KP 阈值（用 `\lambda_{\rm eff}`）：`\theta\le\sum_n\lambda_{\rm eff}^n e^{-(\beta+c)n}e^{an}<1` ⇔ `\beta>a+\ln(2\lambda_{\rm eff})-c`。令 `\beta_0^{\rm lead}=\ln\lambda_{\rm eff}-c`：
| 目标 | 需要 | 现实性 |
|---|---|---|
| 覆盖中窗左端 `1/9` | `\lambda_{\rm eff}e^{-c}\le e^{1/9}\approx1.117` | **不现实**（`\lambda_{\rm eff}\ge1`，需 `c\ge\ln\lambda_{\rm eff}-0.111`，即 `\lambda_{\rm eff}=20` 时 `c\ge2.88`） |
| `\le12`（任务目标） | `\lambda_{\rm eff}\le12` | 可能：前四阶若显示 `r=|z|/(\tau e^{-\beta|\Gamma|})` 有 `O(1)` 的**统一下降**，`\lambda_{\rm eff}\approx20r^{1/n}` |
| 弱相消 | 20→15 | `\beta_0`: 3.045→`\ln16≈2.77`；**中窗 `(1/9,2.77)` 仍在** |

**结论**：`(MID-2)` 的**最大合理收益**是把 `\beta_0` 从 ~3.0 降到 ~2.5（`\lambda_{\rm eff}\sim12`），**中窗左半 `(1/9,2.5)` 仍在**；除非出现 `c\approx2.9` 的**强相消**（几乎“零熵”），否则**不是中窗解法**。

---

## §4 状态

| 件 | 判 |
|---|---|
| `z(\Gamma)` = 累积量公式（`|Γ|\le4`） | **`[T]`** |
| 树界 `|z|\le\tau e^{-\beta|\Gamma|}`；`\lambda\le20` | **`[T]`**（`C2R-R13`） |
| 联合缺陷概率 `\mu(\eta_B)`（`|B|\le4`）数值/小格点 | **`[C]`**（可算） |
| `(JC)`（联合上界/负关联） | **`[U]`** |
| `(MID-2)` 全阶 | **`[U]`** |
| `\beta_0` 的弱相消影响 | **`[T]`**（算术） |
| C-2 全 `\beta` | **`[U]`** |

**依赖声明**：`\mu(q_P<0)\le e^{-\beta}` 引自 `docs/CF416`；无乘积序引自 `docs/CF425`；`\lambda\le20` 引自 `docs/C2R-R13`。**下一手**：先做 `|\Gamma|\le4` 的**数值** `z(\Gamma)`（`[C]`，小格点/单 plaquette 条件律），看 `r` 是否有 `O(1)` 下降；若 `r` 只在 `|\Gamma|=3,4` 弱相消，`(MID-2)` 记死。不改他人文件；本轮无数值作业；`TOOL-FAIL` 0。
