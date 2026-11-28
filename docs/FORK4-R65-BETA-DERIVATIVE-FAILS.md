# 分叉4 · 第 65 轮：**第 10 条线（`\beta$`-导数）双向失败** —— 单调性**方向错**；求和规则**两边都未知**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 65 轮 · 2026-11-28
> 状态: `[T]`（两条结构事实）+ `[NG]$`（该路线） · 前置: `FORK4-R64` §6
> 若推翻某结论：**撤回** `FORK4-R64` §6 的乐观（「`\gamma(\beta)$` 单调性可攻」）

---

## §1 本轮试的**新**路线（第 10 条线）：`\beta$`-导数 / `\gamma_n(\beta)$` 的单调性

**定义 `\gamma_n(\beta):=-\frac1n\ln[(Z_n-1)/V]$`（`\to m(\beta)$`，R64）。**

**`[T]$` 求导：`\frac{dZ_n}{d\beta}=-n\langle E'\rangle_nZ_n$`（`E_k$` = 第 `k$` 层能隙），故**

$$\frac{d\gamma_n}{d\beta}\ =\ \langle E'\rangle_n\,\frac{Z_n}{Z_n-1}\ \xrightarrow{\ n\to\infty\ }\ \langle E'\rangle$$

---

## §2 `[NG]$ 单调性**方向错**（本轮的判定之一）

**`E_k'=-\big(P_k-P_1\big)$`（`P_k=-dE_k/d\beta$` = 第 `k$` 层的 plaquette，`P_1$` = 真空）。**

**⇒ `\langle E'\rangle=-\big(\langle P\rangle-P_1\big)\lt0$`（真空主导）⇒ **`\gamma_n$` 递减**：**

$$\boxed{\ m(\beta)\ \textbf{递减}\quad\Longrightarrow\quad m(\beta)\ \le\ m(\beta_{\rm strong})\qquad(\textbf{上界})}$$

**⚠️ 我们要的是**对 `\beta$` 一致的下界** ⇒ **方向错**。**

**⇒ R64 §6 的「强耦合 `\gamma\gt0$` + 不下降 ⇒ 弱耦合也 `\gt0$`」**方向搞反了**：`\gamma$` 恰恰**下降**。**

---

## §3 `[T]$ 求和规则：`m(\beta)=\int_\beta^\infty(P_2-P_1)\,d\beta'`

**由 `E_2=-m$` 与微积分基本定理 + 谱分解：**

$$\boxed{\ m(\beta)\ =\ \int_\beta^\infty\big[P_2(\beta')-P_1(\beta')\big]\,d\beta'\ }$$

**`[T]$` 数值（toy `E_2=2e^{-0.35\beta}$）**：`\beta=0,1,2,4$` 两侧逐位相同 ✓

**⚠️ 但它是 **FTC + 谱分解** ⇒ 给定 `E_2(\beta)$` 时**恒真（tautological）**。**

---

## §4 `[NG]$ 求和规则**不给界**（本轮的判定之二）

$$\boxed{\ \textbf{两边都未知}:\quad P_1=\lim_{\beta\to\infty}\langle P\rangle\ (\textbf{热平均，可算});\quad P_2\ (\textbf{激发态的 plaquette，}\textbf{非}\textbf{热平均，不可直接算})\ }$$

**⇒ 要 `m$` 的下界就要 `P_2-P_1$` 的**下界**，而 `P_2$` 恰恰不可及。**

**⇒ 第 10 条线**双向失败**（单调性方向错 + 求和规则不可算）。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 `d\gamma_n/d\beta=\langle E'\rangle_nZ_n/(Z_n-1)\to\langle E'\rangle$** | **`[T]$`** |
**§2 `m(\beta)$` 递减（`P_2\gt P_1$`）** | **`[T]$`（条件于 `P_2\gt P_1$`）** |
**§2 单调性 ⇒ 只给上界（方向错）** | **`[NG]$`** |
**§3 求和规则 `m=\int_\beta^\infty(P_2-P_1)$** | **`[T]$`（toy 四组）** |
**§4 `P_2$` 不可算 ⇒ 无界** | **`[NG]$`** |
**§4 第 10 条线判死** | **`[T]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §6 下一手（第 11 条线）

**⇒ 10 条线全部归到「控制 `\rho(E)$` 在 `E\to0$` 的行为」。⇒ 换**对象**：**

**`[T]$` 一个**具体可算**的 `Z_n$`：`Z_2={\rm tr}(T^2)=\|T\|_{\rm HS}^2=\int\int|T(g,g')|^2dg\,dg'$`。**

**⇒ 但 `n=2$` 在 R63 的体积修正下只给 `m\ge-\frac12\ln[(Z_2-1)/V]-\frac12\ln V$`，**`\frac12\ln V$` 的体积损失**在热力学极限下致命。**

**⇒ 下一轮（第 11 条线）：造一个**对大 `n$` 可算的 `Z_n$`**。**

**具体候选：`T=M_fKM_f$` 的核是**乘积形式**（`K$` 是每链独立的因子）。⇒ `Z_n$` 是 `n$` 层**柱面**上的配分函数。**

**⇒ 若能对**柱面**做**逐层转移**（把 `n$` 层的自由度逐个积掉），可得到 `Z_n$` 的**递推**。**

**⚠️ 这正是 `research/glue-b-blocking/` 的 GL2b 领域（块化），而 GL2b 说的是「块化抬高隙」——但**这里是 `Z_n$` 不是隙**，可能不受 GL2b 限制。**

**⇒ 下一轮先判：GL2b 是否也阻断 `Z_n$` 的递推。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ m(\beta)\ \textbf{递减}\ (\textbf{条件于 }P_2\gt P_1);\qquad m(\beta)=\int_\beta^\infty(P_2-P_1)d\beta'\ }$$

$$\boxed{\ \textbf{但单调性只给上界（方向错）};\quad \textbf{求和规则两边都未知}\ \Longrightarrow\ \textbf{第 10 条线判死}\ }$$

**⇒ 本轮判掉第 10 条线，并**撤回** R64 §6 的乐观（`\gamma$` 恰恰**下降**）。**

**⇒ 10 条线的共同归宿：控制 `\rho(E)$` 在 `E\to0$`。下一轮换**对象**（可算的 `Z_n$` 递推）。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U].\quad \textbf{下一手}:\ Z_n\ \textbf{的逐层递推（}n\ \textbf{大、可算）}.\ }$$
