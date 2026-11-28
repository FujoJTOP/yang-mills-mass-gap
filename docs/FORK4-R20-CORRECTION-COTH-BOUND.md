# 分叉4 · 第 20 轮：**★ 自我更正** —— `\coth(s/2)\gt 2/s$`，R3 的界必须加 `1+$` 项

> 分叉4（goal `goal-433d8102`）。本轮试图把 `\int\chi_Ld\beta=1$`（`[T]$` 求和规则）与 R3 的谱界合起来，压出一个对 `C'$` 的界。
> **结果：合并失败，并发现 R3 的一个不等式写错了。**

---

## §1 错误

### 1.1 R3 / R11 用的不等式

**我此前多次用：**

$$\sum_{t\in\mathbb Z}e^{-s|t|}\ =\ \coth\frac s2\ \le\ \frac2s\ \le\ \frac2m\qquad(s\ge m)$$

**⇒ 由此得 `\chi_L\le\frac2m\chi_{\rm static}$`、`m\le2\chi_{\rm static}/\chi_L$`。**

### 1.2 为什么错

**`\coth(s/2)$` 的小 `s$` 展式：**

$$\coth\frac s2\ =\ \frac2s+\frac s6-\frac{s^3}{360}+\cdots$$

$$\boxed{\ \textbf{⇒ }\coth\frac s2\ \gt\ \frac2s\qquad\textbf{对一切 }s\gt0\ }$$

**⇒ 「`\le2/s$`」是**反的**。**

### 1.3 数值确认（`[T]$`，`research/fork4/_L11_sumrule_bound.py`）

**在 `s\in(0,2]$` 的 2000 个点上检验 `\coth(s/2)\le2/s$`：**第一个点 `s=0.01$` 即违反（`200.0016666639\gt200.0000000000$`）。**
**在 `m\in(0,2]$`、`s\in[m,5]$` 上检验 `\coth(s/2)\le2/m$`：**违反**。**

---

## §2 更正（`[T]$`）

### 2.1 正确的不等式

**由 `\coth(s/2)=1+\dfrac{2}{e^s-1}$` 与 `e^s-1\ge s$`：**

$$\boxed{\ 1\ \le\ \coth\frac s2\ \le\ 1+\frac2s\ \le\ 1+\frac2m\qquad(s\ge m\gt0)\ }$$

**（左端 `\ge1$` 正确：`\coth\ge1$`。）**

### 2.2 更正后的谱界

$$\boxed{\ \chi_{\rm static}\ \le\ \chi_L\ \le\ \Big(1+\frac2m\Big)\chi_{\rm static}\ }$$

**⇒ 解出 `m$`：**

$$\boxed{\ m\ \le\ \frac{2\chi_{\rm static}}{\chi_L-\chi_{\rm static}}\qquad(\chi_L\gt\chi_{\rm static}) }$$

**⚠️ 比 R3 的 `m\le2\chi_{\rm static}/\chi_L$` **弱**（分母多减了 `\chi_{\rm static}$`）；但当 `\chi_L\gg\chi_{\rm static}$`（`m$` 小时由 §2.1 左侧 `\chi_L\ge\chi_{\rm static}$` 仍有裕度）两者接近。**

---

## §3 影响范围（`[T]$`，逐条核）

| 轮次 | 内容 | 是否受影响 |
|---|---|---|
`R3` | `\chi_{\rm static}\le\chi_L\le(2/m)\chi_{\rm static}$` | **❌ 上界错（应为 `1+2/m$`）** |
`R3` | `m\le2\chi_{\rm static}/\chi_L$`（作为**上界**用） | **❌ 应改为 §2.2 的修正式** |
`R3` | 「给 `m$` 上界、方向与 GAP-2 相反」的**结论** | **✓ 不变**（修正后仍是上界） |
`R9` 定理 17 | `Gap\ge\Phi^2/2$`（Cheeger） | **✓ 不受影响**（不同工具） |
`R10` | 双侧 Cheeger 窗口 `\Phi\in[Gap/2,\sqrt{2Gap}]$` | **✓ 不受影响** |
`R11` | 定理 19（`\Phi\asymp\sqrt{Gap}$ 时 Cheeger 恒真） | **✓ 不受影响** |
`R12` | `m=\inf_ka_k/k$`（L2） | **✓ 不受影响**（Laplace 法，未用 `\coth$`） |
`R14` L1–L10 | 十条引理 | **✓ 只有 L2 的证明中用了 `\coth$`？** —— **L2 用的是 `\Gamma(k)=\int e^{-ks}d\nu$` 的初等单调性，未用 `\coth$`** ⇒ **不受影响** |
**R19** | 最终固化文档的 §3 表 | **✓ 未引用 R3 的界** |

**⇒ 错误**局限在 R3 的 `\chi$`-界本身；它**没有**进入 R13–R19 的装配链、也没有进入十条引理的任何一条。**

---

## §4 那个失败的合并尝试（诚实记录）

**我原本想：`1=\int\chi_Ld\beta$`（求和规则）+ `\chi_L\le(2/m)\chi_{\rm static}$` ⇒ `\int\chi_{\rm static}/m\,d\beta\ge\frac12$` ⇒ 对 `C'$` 的界。**

**⇒ 因 §1 的错误，这条路**不成立**（改成 `1+2/m$` 后不能分离出单一积分）。**

**⇒ 数值检查也确认：用玩具模型 `{\rm Var}(q)\sim a^8$`、`C'=O(1)$` 会**违反**该式 ⇒ **该路线的产物不存在**。**

**⚠️ 附带发现（`[C]$`，未证）：**若 `{\rm Var}(q)\sim (a\Lambda)^8$`（R7 的估计），则**任何**由「`\chi_L$`-求和规则 + `\coth$` 界」推 `C'$` 的尝试都无法给出与 `C'=O(1)$` 相容的界。这**暗示** `{\rm Var}(q)$` 的实际标度比 `a^8$` 慢 —— 但这是**推测**，未核。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 `\coth(s/2)\gt2/s$（数值 2000 点）** | **`[T]$`** |
**§2.1 正确界 `1\le\coth\le1+2/s$** | **`[T]$`** |
**§2.2 修正后的 `\chi_L$` 界与 `m$` 上界** | **`[T]$`** |
**§3 影响范围（仅 R3 两行）** | **`[T]$`** |
**§4 合并尝试失败（不产出结果）** | **撤回** |
**§4 附带发现（`{\rm Var}(q)$` 标度推测）** | **`[C]$`** |
**R13–R19 装配链** | **`[T]$`（不受影响）** |

---

## §6 下一手

**由 §3，更正已闭合，装配链不受影响。**

**⇒ 本 goal 的可推进工作已尽（R1–R20）。后续只有：**

1. **把 R3 的更正同步进 `FORK4-R3-ASYMMETRY-OF-P.md`**（加一条更正注，不改正文，按 `CLAUDE.md §6.1` 的「更正登记」做法）；
2. **把 `{\rm Var}(q)$` 标度这个问题留给后续**（它属于格点数值，是主对话/分叉1 的地盘）。

**⇒ 下一轮：做第 1 条（同步更正注），并把本 goal 的状态标为「结构工作完成」。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**更正**）：**

$$\boxed{\ \coth\frac s2\ =\ \frac2s+\frac s6-\cdots\ \gt\ \frac2s\ \Longrightarrow\ \chi_L\ \le\ \Big(1+\frac2m\Big)\chi_{\rm static}\ \ (\textbf{不是 }\tfrac2m\chi_{\rm static})}$$

$$\boxed{\ m\ \le\ \frac{2\chi_{\rm static}}{\chi_L-\chi_{\rm static}}\qquad(\textbf{修正后的 } m\ \textbf{上界}) }$$

**⇒ 本轮是一次**自我更正**：抓到自己一个用了多轮的不等式方向错误（`\coth\le2/s$` 应为 `\coth\gt2/s$`），给出正确的 `1+2/s$` 形式，并**逐条核对了影响范围 —— 错误只在 R3 两行，未进入装配链或十条引理**。**

$$\boxed{\ \text{Clay 未证。两条 [U] 输入（}(H\text{-UV})\ \wedge\ (I3f)\text{）不变（R19）。}\ }$$
