# NTA-10 · `ext-blocking`：作为输入可撤（`[T]`），作为路线最强（`[T]` 两侧接口）；真正缺的只有 `(BG1)`（`[U]`）

> goal `goal-77d839a8`（C-3b · NT-A）· 第 82 轮 · 2026-11-30
> 状态: `[T]`（§1 输入可撤；§2 两侧接口定理；§3 强耦合两侧界，上界模 `ext-CE3`）+ `[U]`（`(BG1)` 本身、`(NT)`、`(SW_sc)`、`I1`）
> 前置: `docs/ASSEMBLY-CLAY.md`（§2.3、§2.4、§3 步 5）、`docs/NTA-6`（§1、§3）、`docs/NTA-8`（§2）、`docs/NTA-9`（§3）、`docs/CF407`（Dobrushin 下界，经 `ASSEMBLY-SIX-RING.md` §4 转引）、`ext-CE3`（K–P/B–Z，`ASSEMBLY-CLAY.md` §2.3）
> 撤回台账核验: 已查 `INDEX-CANONICAL.md` §3/§8.2；不引已撤条目；不引入新输入。
> **更正（第 83 轮）**: §2 定理 2.1 的「`(BG1) ⇒` 两半」**收回下半**——只保留「`(BG1) ∧ (m_L≤m_A) ⇒ m_L≤C a`」；下半另需块通道比较 `(E3-dyn)`（`m_A=m_L`）。依据 `docs/NTA-11-BG1-SPLIT-FLOW-STABILITY-WEIGHT.md` §3；先登记见 `docs/C2RG-2.md` R2-3、`docs/C2RG-E3-r3.md` §1.2/§1.3。
> **不宣称**: `(BG1)`、`(NT)`、`(SW_sc)`、`I1` 均 `[U]`；本文件不交 `(BG1)` 的证明。

---

## §0 三句

1. **作为输入：可撤（`[T]`）**。条件句的推导**不用** `ext-blocking`——`ASSEMBLY-CLAY.md` §2.4 把它标为"`(UM-ii)` 的**备用**路线"、§3 步 5 自述"A 路线不需要"。⇒ 五条输入可写四条：`I1`、`ext-UV`、`ext-CE3`、`(SW_sc)`；再把 `(SW_sc)` 弱化为 `(NT)`（`NTA-6` §1）⇒ **`I1`、`ext-UV`、`ext-CE3`、`(NT)`**。（这是记账结论，不是数学进步。）
2. **作为路线：最强（`[T]` 两侧接口）**。若存在**严格 4D 块化**（块因子 `b`）使块理论在 `\beta_b<1/9`，则块理论的**量纲隙** `\tilde m=b\,m_L`（同一物理 `\Delta`、块格距 `ba`）满足 `c_s\le\tilde m\le C_s` ⇒
   $$\frac{c_s}{b}\ \le\ m_L\ \le\ \frac{C_s}{b}.$$
   取 `b(\beta)=1/(c_0a(\beta))` 得 `c\,a\le m_L\le C\,a`（`c=c_sc_0`、`C=C_sc_0`）——**`I1` 与 `(NT)` 同时得到**。⇒ `ext-blocking` 不是"(UM-ii) 备用"，是**唯一一条同时给两半的路线**；装配把它当 UV 备用是**低估**。
3. **真正缺的只有 `(BG1)`**：严格 4D 块化 + 有效作用在指定局部范数下 `\varepsilon`-接近 Wilson 型、`\beta_b<1/9`、`b(\beta)\asymp1/(c_0a(\beta))`（§2）。这是 Bałaban 层，库内 **0 条逐字定理**。**本轮未证。**

---

## §1 输入可撤（`[T]`）

`ASSEMBLY-CLAY.md` §3 的推导链：C-1（`[T]`）→ `I1 ⇒` C-2 → C-2 `⇒` C-3a 唯一性、C-4a-ii 谱条件 → `(SW_{sc}) ⇒ (NT)` → `ext-UV ⇒ (UM-ii)` 胎紧 → `ext-CE3 ⇒` 强耦合锚；`ext-blocking` 只以"备用块化路线"出现（§3 步 5），不被任何一步消费。⇒ **条件结论在去掉 `ext-blocking` 后逐字成立**；五条输入可写四条。∎

---

## §2 两侧接口定理（`[T]`，模 §3 的上界一步）

**(BG1)［`ext-blocking` 的逐字形式］**：对每个 `\beta\ge\beta_0` 存在一个 pushforward 块映射 `U\mapsto V`（4D 块化，块因子 `b=b(\beta)\ge1`），使块测度 `\mu_b` 的有效作用 `S_{\rm eff}` 满足
- (i) `\|S_{\rm eff}-S_{\rm Wilson}(\beta_b)\|_{\rm loc}\le\varepsilon`（Bałaban 型"小场/大场"分解后的局部范数；`\varepsilon` 与 `\beta,L` 无关）；
- (ii) `\beta_b<1/9`；
- (iii) `b(\beta)\asymp1/(c_0a(\beta))`（`c_0` 为固定常数）。

**定理 2.1（`[T]`）.** `(BG1)\Rightarrow` `c\,a(\beta)\le m_L(\beta)\le C\,a(\beta)`（`\beta\ge\beta_0`），`c=c_sc_0`、`C=C_sc_0`，`c_s,C_s` 为强耦合两侧界（§3）。
**证明.** 块化是精确变量替换 ⇒ 块理论与原理论同一物理、同一 `\Delta`；块格距 `ba` ⇒ 块理论的量纲隙 `\tilde m=b\,m_L`。由 (ii)+(§3) 得 `c_s\le\tilde m\le C_s` ⇒ `c_s/b\le m_L\le C_s/b`；由 (iii) `b\,a\asymp c_0` ⇒ 结论。∎
**注（缺口的全部内容）**：`(i)` 是"稳定性"的全部——没有它，`S_{\rm eff}` 非局部，§3 的强耦合两侧界不可用；`(ii)` 是"流到强耦合"；`(iii)` 是"块因子取到物理尺度"。三条合起来就是 `ext-blocking`，也就是**严格 RG 流在物理尺度进入强耦合区**。

---

## §3 强耦合两侧界（`[T]`；上界模 `ext-CE3`）

- **下界**：`\beta<1/9` 时 `\tilde m\ge c_0(1-7.5\beta)\ge c_s>0`（`CF407` Dobrushin 界，`[T]`）。
- **上界**：`\tilde m\le-\log\big(K(1)/K(0)\big)`（`NTA-1` §3.2，`[T]`）；强耦合簇展开（K–P/B–Z，`ASSEMBLY-CLAY.md` §2.3 的 `ext-CE3`）给 `K(1)/K(0)\ge e^{-C_s}` 的 `\beta`-一致下界 ⇒ `\tilde m\le C_s`。记 `[T]` 模 `ext-CE3`。
- ⇒ 块理论在 `\beta_b<1/9` 时 `\tilde m\in[c_s,C_s]`。

---

## §4 状态

| 件 | 判 |
|---|---|
| §1 `ext-blocking` 作为输入可撤（五条→四条；`(SW_sc)`→`(NT)` 后四条） | `[T]`（记账） |
| §2 定理 2.1：`(BG1)⇒ c a≤m_L≤C a` | `[T]` |
| §3 强耦合下界（Dobrushin） | `[T]` |
| §3 强耦合上界（模簇展开） | `[T]` 模 `ext-CE3` |
| `(BG1)`（严格 4D 块化 + 有效作用稳定性 + 流到 `\beta_b<1/9`） | **`[U]`** |
| `(NT)`、`(SW_sc)`、`I1`、C-2、C-3b | `[U]` |
| Clay | 未证 |

**结论（一句话）**：`ext-blocking` **证明不掉**——它不是冗余路线，而是唯一一条同时给两半（`I1` 与 `(NT)`）的路线；能撤的只是它在装配输入表里的**备用条目**。真正缺的 `(BG1)` 本轮未证。

---

## §5 证据

读 `docs/ASSEMBLY-CLAY.md`（§2.3、§2.4、§3）、`docs/NTA-6`（§1、§3）、`docs/NTA-8`（§2）、`docs/NTA-9`（§3）、`docs/CF407`（经 `ASSEMBLY-SIX-RING.md` §4 转引）。**无数值作业**（未调 辅助证明bot1）；**未改他人文件**；`TOOL-FAIL` **0**。
