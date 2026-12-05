# NTA-8 · `(NT)` 缺什么：越过环面墙的“体积单调”（`[T]` 接口 + 墙斜率 = 1/γ*）

> goal `goal-77d839a8`（C-3b · NT-A）· 第 80 轮 · 2026-11-30
> 状态: `[T]`（§1 恒等式与余量、§2 接口定理、§3 到 `(SW_sc)` 的链条）+ `[C]`（`(T)` 的“多项式率”一步；墙 = 轨迹的物理解释）+ `[U]`（`(V)`、`(T)` 本身、`(NT)`、`(SW_sc)`、`I1`、`f_G`）
> 前置: `docs/INDEX-CANONICAL.md` §11.2（有限体积墙；`CF56` 经台账第 77 轮条转引，`[T]`）、`docs/NTA-6-MINIMAL-INPUT-AND-PURE-NUMBER.md`（§1、§3）、`docs/NTA-7-C2-DOES-NOT-GIVE-NT.md`（§1、§3）、`docs/ASSEMBLY-CLAY.md`（§0、§3）、`docs/C3B-SW-LAMBDA-N-INTERFACE.md` §3.3
> 撤回台账核验: 已查 `INDEX-CANONICAL.md` §3/§8.2；不引已撤条目；不用旧 8 路；不引入新物理输入。
> **不宣称**: `(NT)`、`(SW_sc)` 仍 `[U]`；本文件只交“缺口的精确定位 + `[T]` 接口”，不交缺口本身的证明。

---

## §0 三句

1. **`(NT)` 缺什么（本轮答案）**：只缺**体积单调 `(V)`**——固定 `β` 下 `m_L(β)` 关于 `L` 不增（取弱形：`∀L₀≥L_c(β)`、`∀L≥L₀` 有 `m_L≤m_{L₀}`）。环面墙**内侧**由环面谱给出 `m_L≤K_t/L`（墙 `[T]`、率 `[C]`），其**最好（最小）的界在贴墙处**，即 `L≈1/a(β)` 处 `≤K_t·a(β)`；墙**外侧**的唯一缺口就是 `(V)`。
2. **`[T]` 恒等式（新登记）**：墙的斜率**逐字**是 `1/γ*`：`1/2.691710291206 = 0.371511006689`，而语料的墙是 `β_*(L)≈0.3715\ln L`（`INDEX-CANONICAL.md` §11.2；`CF56` 经台账第 77 轮条转引，`[T]`）。⇒ 墙 = 标度轨迹 `L·a(β)=1`（`Λ=1` 单位）。取 `L₀=\lceil K_t/(Ca)\rceil` 得余量
   $$\beta-\beta_*(L_0)=\frac{q}{\gamma^*}\ln\beta+\frac{1}{\gamma^*}\ln\frac{C}{K_t}+O(1)=0.156587\ln\beta+0.371511\ln\frac{C}{K_t}+O(1)>0,$$
   数值：`β=20` 时 `C=10/100/10^4` 给 `1.32/2.18/3.89` ⇒ **边缘不是临界点，有对数余量**。
3. **`[T]` 接口定理（§2）**：`(V)∧(T)⇒(NT)`；再接 `NTA-6` §3：`(NT)∧(I1)∧(f_G≥c_0)⇒(SW_{sc})_{α=8}`。⇒ **`(SW_sc)` 的四条前提被点名：`(V)`、`(T)`（的率）、`I1`、`f_G`。** 逻辑事实（必须写清）：**任何 `L⇒(NT)` 的 `L` 都比 `(NT)` 强**，故“证 `(NT)` 缺的那件”就是“证 `(NT)`”本身，不存在“先证缺件、再推出 `(NT)`”的分解。

---

## §1 恒等式与余量（`[T]`）

**数值核验（`pwsh`，本轮）**：`γ^*=2.691710291206`；`1/γ^*=0.371511006689`；`0.3715·γ^*=0.999970373`；`q/γ^*=0.156587284`。

**命题 1.1（`[T]`）.** `β_*(L)\approx 0.3715\ln L`（语料墙）与 `1/γ^*=0.3715110` 在 4 位有效数字内重合；即墙 = `L\cdot a(\beta)=1`（`Λ=1`；`a(\beta)=e^{-\gamma^*\beta}\beta^{q}`）。
**证明.** 由 `a` 的定义，`L\,a(\beta)=1 \iff \ln L=\gamma^*\beta-q\ln\beta \iff \beta=(\ln L+q\ln\beta)/\gamma^*`；忽略 `\beta`-对数项即 `\beta\approx\ln L/\gamma^*=0.3715110\ln L`。与语料墙 `0.3715\ln L` 的重合就是数值核验那一行。∎
（**物理解释**“墙 = 物理盒尺寸等于 `Λ^{-1}`”是 `[C]`；公式与数值 `[T]`。）

**命题 1.2（余量，`[T]`）.** `L_0=\lceil K_t/(Ca(\beta))\rceil` 时，
$$\beta-\beta_*(L_0)=\frac{q}{\gamma^*}\ln\beta+\frac{1}{\gamma^*}\ln\frac{C}{K_t}+O(1)=0.156587\ln\beta+0.371511\ln\frac{C}{K_t}+O(1).$$
**证明.** `\ln L_0=\ln K_t-\ln C-\ln a=\ln K_t-\ln C+\gamma^*\beta-q\ln\beta+O(1)`；代入 `\beta_*=\ln L_0/\gamma^*` 即得（`O(1)` 吸收 `\lceil\cdot\rceil` 与 `\Lambda` 常数）。∎

---

## §2 接口定理（`[T]`）

**(T)［环面界］**：`∃K_t\ \exists\beta_1\ \forall\beta\ge\beta_1\ \forall L` 满足 `\beta>\beta_*(L)`：`m_L(\beta)\le K_t/L`。
（语料：墙位置 `[T]`（`INDEX-CANONICAL.md` §11.2）；“环面率具多项式量级”一步 `[C]`——`F5` 注，`FORK-COORDINATION.md` 第 77 轮条。）

**(V)［体积单调］**：`\exists\beta_2\ \exists L_c(\cdot)\ \forall\beta\ge\beta_2\ \forall L_0\ge L_c(\beta)\ \forall L\ge L_0:` `m_L(\beta)\le m_{L_0}(\beta)`。

**定理 2.1（`[T]`）.** `(V)\wedge(T)\Rightarrow(NT)`（轨迹量词）。
**证明.** 取 `L_0=\lceil K_t/(Ca(\beta))\rceil`。由命题 1.2，`\beta>\beta_*(L_0)`（`\beta` 大、`C` 取定）；由 `(T)`，`m_{L_0}\le K_t/L_0\le Ca(\beta)`；由 `(V)`（`L_0\ge L_c(\beta)`），`\forall L\ge L_0:` `m_L\le m_{L_0}\le Ca(\beta)`。∎

**注 2.2（为什么缺口不能更小）.** `(V)` 严格强于 `(NT)`：`(V)` 约束**所有体积之间**的关系，`(NT)` 只要一个界。任何 `L\Rightarrow(NT)` 的 `L` 都比 `(NT)` 强 ⇒ “缺件”就是 `(NT)` 本身的一个更强形式。

---

## §3 到 `(SW_sc)` 的链条（`[T]`）

`(V)\wedge(T)\Rightarrow(NT)`（定理 2.1）；`(NT)\wedge(I1)\wedge(f_G\ge c_0)\Rightarrow(SW_{sc})_{\alpha=8}`，常数 `c=c_0^2c_2^8/(16C^8)`（`NTA-6` §3）。⇒ **`(V)` 落地后，`(SW_sc)` 只剩 `I1`（下界，C-2 的 rate）与 `f_G`（纯数）两条。** 并且装配只需要 `(NT)`（`NTA-6` §1），故 `(V)` 落地后 `(SW_sc)` 非必需。

---

## §4 状态

| 件 | 判 |
|---|---|
| 恒等式 `1/γ^*=0.3715110`、余量公式与三个样本值 | `[T]` |
| 墙 = `L·a=1` 的物理解释 | `[C]` |
| 接口定理 `(V)\wedge(T)\Rightarrow(NT)` | `[T]` |
| `(T)`｜墙位置 `[T]`；多项式率 `[C]` | `[T]`/`[C]` |
| `(V)` | **`[U]`** |
| `(NT)`、`(SW_sc)`、`I1`、`f_G`、C-2、C-3b | `[U]` |
| Clay | 未证 |

**精确缺口（一句话）**：`(V)`——固定 `β`、增大空间体积时，`Q_c` 通道的隙不上升。这是现在唯一不需要新物理的缺口；本轮未证。

---

## §5 证据

读 `docs/INDEX-CANONICAL.md` §11.2（`β_*(L)\approx0.3715\ln L`）、`docs/NTA-6`（§1、§3）、`docs/NTA-7`（§1、§3）、`docs/ASSEMBLY-CLAY.md`（§0、§3）、`docs/C3B-SW-LAMBDA-N-INTERFACE.md` §3.3；`pwsh` 算术核验（`γ^*`、`1/γ^*`、`0.3715γ^*`、`q/γ^*`、三个余量样本）。**无数值作业**（未调 辅助证明bot1）；**未改他人文件**；`TOOL-FAIL` **0**。
