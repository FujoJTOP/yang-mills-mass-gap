# NTA-4 · `(SW)` 的 `α` 一阶匹配（`α_crit=8`）与 `(SW)` 的量词纠正

> goal `goal-77d839a8`（C-3b · NT-A 在 `(SW)` 上重开）· 第 67 轮 · 2026-11-29
> 状态: `[T]`（§1 量词纠正、§2 幂次匹配 `α_crit=8`）+ `[C]`（系数 `f_G` 的量级）+ `[U]`（`(SW)` 本身）
> 前置: `docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`（§3.3 定理 B、§4.2、§6.3）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`（定理 3.1–3.3）、`docs/AUDIT-C3B-INTERFACE.md` §20/§21
> **不宣称**: `(SW)` 未证；`(NT)`、C-3b 仍 `[U]`。

---

## §0 三句

1. **`(SW)` 原句的量词有硬伤**：`\forall\varepsilon\in(0,1]` 在 `\varepsilon<m_L` 时左端 `=0`、右端 `>0` ⇒ 该式**蕴含 `m_L=0`**（比 `(NT)` 强且对有隙理论为假）。定理 B 实际只用 `\varepsilon=Ca`。**⇒ 改为单尺度形式 `(SW_sc)`（§1）**。
2. **`\alpha` 的一阶匹配 = 8（临界）**：`q_c=q-\langle q\rangle=-\frac{a^4}{8}F^2+O(a^8)=-\frac{a^4}{4}\mathrm{tr}F^2+O(a^8)`（约定 `T^c=\sigma^c/2`、`U_P=e^{ia^2F^cT^c}`、`F^2=F^cF^c=2\mathrm{tr}F^2`）；`\langle G|\mathrm{tr}F^2|\Omega\rangle=f_G\,m_G^4` ⇒
   $$w_{\rm IR}=|\langle G|q_c|\Omega\rangle|^2=\frac{f_G^2}{16}\,m_L^{\,8}.$$
   ⇒ **幂次部分 `[T]`**：`q_c` 量纲 4 ⇒ `w_{\rm IR}\propto m_L^8`，**临界指数 `α=8`**；`α=8` 的**可容许性**整体 `[C]`（需 `K(0)` 的 β-一致上界，§2.3）；`α<8` 的"必败"只到 `[C]`（需总谱权上界）；`α>8` 更弱。
3. 结论：**`\alpha` 钉在 8**；`(SW)` 仍是 `[U]`；A 在 `(SW)` 上重开，靶用 `(SW_sc)`（或 `(SW_win)`，§1.2）。

---

## §1 量词纠正（`[T]`）

### §1.1 原句为什么不行

原文（`NTA-1-NT-LOCK` §0/§3.3）：`\forall\varepsilon\in(0,1]:\ \nu([0,\varepsilon])\ge cK(0)\varepsilon^\alpha`。
对任何 `m_L>0` 的测度，取 `\varepsilon<m_L`：`\nu([0,\varepsilon])=0<cK(0)\varepsilon^\alpha` ⇒ 假。反过来，若该式成立，则对每个 `n` 有谱点 `\le1/n` ⇒ `\inf\operatorname{supp}\nu=0` ⇒ **`m_L=0`**。**⇒ 原句不是"更强"，是"自相矛盾的目标"**（它把要证的 `m_L\le Ca` 换成了 `m_L=0`）。

### §1.2 两个正确形式（都够）

> **F5（量词更正，`[T]`）**：`(SW_{sc})`/`(SW_{win})` 的正式量词为**轨迹形** `\exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)`（`L_0(\beta)\to\infty`），与 `\lim_{a\to0}\lim_{L\to\infty}` 一致；`\lambda_N` 只在 `L\ge L_0(\beta)` 上读。依据：`CF56` 墙 + `INDEX-CANONICAL.md` §11.2（两条 `[T]`）；环面率量级那步是 `[C]`；**不写「`\forall L` 已证为假」**。**F5 只改量词，不改等级**：`(SW_{sc})` `[U]`、A `[U]`、`(NT)` `[U]`、C-3b `[U]`。

$$\textbf{(SW}_{sc}\textbf{)}\quad \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)\ (L_0(\beta)\to\infty):\quad \nu_{\beta,L}\big([0,\,Ca(\beta)]\big)\ \ge\ c\,K(0)\,\big(Ca(\beta)\big)^{\alpha}.$$
$$\textbf{(SW}_{win}\textbf{)}\quad \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)\ (L_0(\beta)\to\infty)\ \forall\varepsilon\in[Ca(\beta),1]:\quad \nu([0,\varepsilon])\ \ge\ cK(0)\varepsilon^{\alpha}.$$
两者都在 `\varepsilon=Ca` 处给 `\nu([0,Ca])>0` ⇒ `\exists` 谱点 `\le Ca` ⇒ `m_L\le Ca`，即 `(NT)`。**推荐 `(SW_{sc})`**（单尺度、最省、与定理 B 的用法一致）；`(SW_{win})` 更强（多要求 `\varepsilon>\max(Ca,m_L)` 段），若要写进纲领须注明"它强于 `(SW_{sc})`"。

---

## §2 `[T]` `\alpha` 的一阶算符匹配

### §2.1 `q` 的展开（逐字）

约定：`U_P=\exp(i a^2F^c_{\mu\nu}T^c)`、`T^c=\sigma^c/2`（`\mathrm{tr}T^cT^d=\frac12\delta^{cd}`）、`F^2:=F^c_{\mu\nu}F^c_{\mu\nu}=2\mathrm{tr}F^2`。则
$$A_P:=a^2F^cT^c=\frac{a^2}{2}F^c\sigma^c\quad(\text{本征值 }\pm\tfrac{a^2}{2}|F|),\qquad q=\frac12\mathrm{tr}\,U_P=\cos\Big(\frac{a^2}{2}|F|\Big).$$
$$\Rightarrow\quad q=1-\frac{a^4}{8}F^2+O(a^8),\qquad q_c=q-\langle q\rangle=-\frac{a^4}{8}\big(F^2-\langle F^2\rangle\big)+O(a^8).$$
**与 Chief 的归一一致**：`q_c\approx-\frac{a^4}{4}\mathrm{tr}F^2+O(a^8)`（因 `F^2=2\mathrm{tr}F^2`）。

### §2.2 矩阵元与谱权

设最轻 `0^{++}` 态 `G` 满足 `\langle G|\mathrm{tr}F^2|\Omega\rangle=f_G\,m_G^4`（量纲 4；`f_G` 无量纲、`O(1)`）。格点单位下 `m_G=m_L/a`，故
$$\langle G|q_c|\Omega\rangle=-\frac{a^4}{4}f_G\,m_G^4=-\frac{f_G}{4}\,m_L^4\qquad\Longrightarrow\qquad w_{\rm IR}:=\nu(\{m_L\})\ \ge\ \frac{f_G^2}{16}\,m_L^{\,8}$$
（`\ge` 是因为 `G` 只是最轻态，`\nu(\{m_L\})` 即其谱权；等式在单态贡献时成立）。

### §2.3 定 `\alpha`：临界值 8

在 `(SW_{sc})` 中取 `\varepsilon=Ca`，并设 `m_L\le Ca`（正是要证的 NT；此处只作**一致性核对**，不是证明）：
$$\text{LHS}\ \ge\ \frac{f_G^2}{16}m_L^8\ \gtrsim\ \frac{f_G^2}{16}(c'\,Ca)^8,\qquad \text{RHS}=cK(0)(Ca)^\alpha .$$
- `\alpha=8`：需 `c\le \frac{f_G^2}{16}\cdot\frac{(m_L/Ca)^8}{K(0)}`；**可容许性整体 `[C]`**——`(SW_{sc})` 要求 `c` 与 `\beta,L` 无关 ⇒ 需 `K(0)` 的 `\beta`-一致上界（`c\le f_G^2/(16K(0))`），`K(0)<\infty` 单独不够（`AUDIT` §26）。**幂次部分仍 `[T]`**：`q_c\sim a^4`、`w_{\rm IR}\propto m_L^8`。**（第 78 轮更正：上式分母应写强度量 `\chi_s:=K(0)/L^3`——`\nu` 与 `K(0)` 同乘 `L^3`，否则 `c` 带 `L^3` 而失去 `\beta,L`-无关性；`\chi_s\le\chi_4\le1` 由机器闭包定理给（唯一外部输入 Ginibre；`AUDIT-FOURINPUT-398` §9 现记 `[C]`）⇒ 可容许性不再需要新的 `\beta`-一致输入，只剩 `f_G` 的正下界；见 `docs/NTA-6-MINIMAL-INPUT-AND-PURE-NUMBER.md` §2–§3。）**
- `\alpha<8`：**只到 `[C]`**——要证"必败"需要 `[0,Ca]` 上**总谱权**的上界（`\nu([0,Ca])\lesssim(Ca)^8`）；现有只有单态下界 `w_{\rm IR}`，不够（`AUDIT` §23）。`[T]` 只到 `\alpha<1`（且需 `K(0)` 的正下界，同样受 `\chi` 降级影响，记 `[C]`）。
- `\alpha>8`：右端更小 ⇒ 更容易，但不再是"锐"的匹配。
$$\boxed{\ \alpha_{\rm crit}=8\ }$$

### §2.4 两条诚实注记

1. **`(SW_{sc})` 严格强于 `(NT)`（`[T]`），但理由不是"隐含 `m_L\gtrsim c'\,Ca`"（那句错，`AUDIT` §23/§25）**：LHS 是 `[0,Ca]` 上的**总谱权**，不是单态权。正确的严格性证人：取 `\nu=w\,\delta_{Ca}+(1-w)\,\delta_M`（`M>Ca` 固定、`w\to0`）——底端 `Ca` ⇒ `(NT)` 成立；而 `\nu([0,Ca])=w` 可任意小 ⇒ `(SW_{sc})` 失败。**（原写 `\nu=(1-\delta)\delta_{Ca}+\delta\delta_{Ca+1}` 作废：`Ca` 原子**属于** `[0,Ca]`，故 `\nu([0,Ca])=1-\delta`，它反而**满足** `(SW_{sc})`，不是反例。）** **⇒ `(NT)\nRightarrow(SW_{sc})`：强、但作靶合法**（证出即得 NT）。
2. **约定依赖**：若改用 `\mathrm{tr}` 的其它归一（如 `\frac12F^2` 或 `\frac14F^2`），`q_c` 的**系数**变、`f_G` 的定义变，但 **`a^4` 幂次与 `\alpha=8` 不变**。⇒ "钉在 8" 只依赖 `q_c` 量纲 4，不依赖归一。

---

## §3 与 `NTA-1-NT-LOCK` §4.2/§6.3 的对账

- 该文件 §4.2 的 `\alpha\gtrsim8` 是 `[C]` 量级判断；本文件把它**钉在 8**（幂次 `[T]`）；`<8` 的「必败」只到 `[C]`（需 `[0,Ca]` 总谱权上界；`[T]` 只到 `\alpha<1`）。
- 该文件 §6.3 的任务"把 `\alpha` 钉在 8（或发现需要更小）"：**前半完成，后半不发生**。
- 该文件 §3.3 定理 B（`(SW)\Rightarrow(NT)`）：**证明正确，但前置量词要按 §1 改**；改后定理 B 结论不变。

---

## §4 状态

| 件 | 判 |
|---|---|
| §1 `(SW)` 的量词纠正（`(SW_{sc})`/`(SW_{win})`） | `[T]` |
| §2 `q_c=-\frac{a^4}{8}F^2+O(a^8)`、`w_{\rm IR}=\frac{f_G^2}{16}m_L^8` | `[T]`（幂次）/ `[C]`（`f_G` 量级） |
| §2 `\alpha_{\rm crit}=8`（幂次 `[T]`；`\alpha=8` 的**可容许性** `[C]`、`\alpha<8` 的必败 `[C]`） | `[T]`（幂次）/ `[C]`（可容许性、必败）；第 78 轮：可容许性的 `K(0)` 项按强度 `\chi_s\le1` 读（`NTA-6` §2） |
| `\chi_L\le1` 降级注（`AUDIT-FOURINPUT-398` §9） | `[T]`（记账）：显式常数 `c` 需要 `K(0)` 的 `\beta`-一致上界 → `[C]`；`\alpha=8` 的幂次匹配只用 `K(0)<\infty`，仍 `[T]` |
| §3 与 `NTA-1-NT-LOCK` 的对账 | `[T]`（记账） |
| `(SW)` 本身 | **`[U]`** |
| A（在 `(SW)` 上重开） | **`[U]`** |
| `(NT)`、C-3b、Clay | `[U]` / `[U]` / 未证 |

---

## §5 证据

| # | 操作 | 状态 |
|---|---|---|
| 1 | `read docs/NTA-1-NT-LOCK-SPECTRAL-WEIGHT.md`（222 行全读） | OK |
| 2 | 写本文件（`write`） | OK |
| 3 | `pwsh` 计数 | OK（见交付报告） |
| — | `TOOL-FAIL` | **0** |

**无数值作业**（未调 `辅助证明bot1`）；**未改他人文件**（本文件只登记对 `NTA-1-NT-LOCK` 的更正，不改其正文）。
