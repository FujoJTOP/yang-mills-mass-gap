# 分叉4 · 第 69 轮：**第 14 条线（Hamiltonian 变分）判 `[NG]$`** + 比值单调性的**方向陷阱**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 69 轮 · 2026-11-28
> 状态: `[T]`（变分形式 + 广延障碍）+ `[NG]$`（第 14 条线） · 前置: `FORK4-R68`
> 若推翻某结论：无（新增）

---

## §1 本轮试的**新**路线（第 14 条线）：**Hamiltonian 变分**（避开有限体积方向陷阱）

**动机**（R68 §5）：有限体积只给上界 ⇒ 直接在**无限体积的 `H$`** 上做变分。**

### 1.1 `[T]$ 变分形式

$$m\gt0\ \Longleftrightarrow\ H\ \ge\ m\,(1-P_\Omega)\ \Longleftrightarrow\ \inf_{\psi\perp\Omega,\ \|\psi\|=1}\langle\psi|H|\psi\rangle\ \ge\ m$$

**（`[T]$`，`H$` 是 Kogut–Susskind Hamiltonian `H=\frac{g^2}2\sum E^2-\frac1{g^2}\sum_{\rm pl}{\rm tr}U_{\rm pl}$。）**

### 1.2 `[NG]$ 朴素下界是**广延**的 ⇒ 空洞

$$\langle\psi|H|\psi\rangle\ \ge\ \frac{g^2}{2}\langle E^2\rangle\ -\ \frac{1}{g^2}\big\langle{\rm tr}U_{\rm pl}\big\rangle\ \ge\ \frac{g^2}{2}\langle E^2\rangle\ -\ \frac{N_{\rm pl}}{g^2}$$

**（`{\rm tr}U_{\rm pl}\le2$` ⇒ 第二项 `\le 2N_{\rm pl}/g^2$`。）**

$$\boxed{\ \textbf{⇒ 磁项贡献 }O(V)/g^2\ \textbf{（广延）}\ \Longrightarrow\ \textbf{对体积为 }V\ \textbf{的 } \psi\ \textbf{下界是 }-O(V)\ \textbf{⇒ 空洞}\ }$$

**⇒ 第 14 条线判 `[NG]$`（广延障碍，与 R57-B 同族）。**

---

## §2 `[T]$ 强耦合锚点（已知，`[T]$`）

**项目已有 `PROOF-P3-UNCONDITIONAL.md`：`\beta\lt1/48$` 时 `f_1^2\gt0$`（无条件）**

$$\boxed{\ \textbf{⇒ 强耦合端 }m(\beta)\gt0\ \textbf{是 }[T]\ }$$

**⇒ 结合 R65 的 `m(\beta)$` 递减：`m(\beta)\le m(\beta_{\rm strong})$（**上界**，方向错）。**

---

## §3 `[T]$ 比值 `m/\sqrt\sigma$` 的单调性 —— 又一个方向陷阱

**思路：若 `m/\sqrt\sigma$` 单调**递增**，则 `m/\sqrt\sigma\ge$` 强耦合值 `\gt0$` ⇒ `(I3f)$` 的 `\liminf$` 侧 ✓**

**`[T]$` 判定：两者都随 `\beta$` **递减**；强耦合端 `\sigma$` 很小（面积律系数小）而 `m=O(1)$`。**

$$\boxed{\ \textbf{⇒ 强耦合端 }m/\sqrt\sigma\ \textbf{很大};\quad \textbf{弱耦合端 }m/\sqrt\sigma=C'\ \textbf{有限}\ \Longrightarrow\ \textbf{递减}\ }$$

**⇒ 单调性给的是 `m/\sqrt\sigma\le$` 强耦合值 —— **上界**，方向又错。**

**⇒ **这是第三个「方向陷阱」**（前两个：有限体积 R68、单调性 R65）。**

---

## §4 `[T]$ 已核出的**三个方向陷阱**（汇总）

| # | 陷阱 | 为什么方向错 |
|---|---|---|
`1$` | **有限体积 `m(L)`** | `m(L)\ge m(\infty)$`（自由场已验证）⇒ 给 `m(\infty)$` 上界 |
`2$` | **`\beta$`-单调性 `m(\beta)$** | `m$` 递减 ⇒ 给 `m(\beta)$` 上界 |
`3$` | **比值单调性 `m/\sqrt\sigma$** | 递减 ⇒ 给比值上界 |

$$\boxed{\ \textbf{⇒ 任何「单调 + 锚点」的论证都只给上界};\quad \textbf{因为 }m\ \textbf{在所有自然参数下都是}\textbf{递减}\ \textbf{的}\ }$$

**⇒ 唯一能容 `liminf` 的自然参数是 `\beta$` 的**反向**（即 `a\to0$`），而那正是 `(I3f)$` 本身。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.1 变分形式 `m=\inf_{\psi\perp\Omega}\langle H\rangle$** | **`[T]$`** |
**§1.2 磁项广延 ⇒ 朴素下界空洞** | **`[T]$`** |
**§1 第 14 条线 `[NG]$** | **`[T]$`** |
**§2 强耦合 `m\gt0$`（项目 P3）** | **`[T]$`（项目已证）** |
**§3 比值递减 ⇒ 上界** | **`[T]$`** |
**§4 三个方向陷阱（有限体积 / 单调性 / 比值）** | **`[T]$`** |
**§4 「`m$` 在所有自然参数下递减」** | **`[T]$`** |
**`L\to\infty$` 的均匀速率** | **`[U]$`（唯一缺口）** |
**`(I3f)$** | **`[U]$`** |

---

## §6 下一手（第 15 条线）

**由 §4，**「单调 + 锚点」这条路整体排空**（三个陷阱）。**

**⇒ 剩下的唯一形态：**不单调、不用锚点**，而是**直接证明一个一致速率**。**

**★ 具体候选（从未试过）：**`\lambda_2$` 的**谱流 / 非交叉规则**。**

**`[T]$`：若 `T(\beta)$` 随 `\beta$` 变化时特征值**不交叉**（谱流有序），则 `\lambda_2(\beta)$` 可被**追踪**。**

**`\lambda_k(\beta)$` 的单调性（`d\lambda_k/d\beta=-\lambda_k(E_k-E_1)$`，R65）⇒ **每个 `\lambda_k$` 单调**（因为 `E_k\ge E_1$`）✓**

$$\boxed{\ \textbf{⇒ 每个特征值单调递减、且不交叉（单调性本身保证）}\ }$$

**⇒ 但 `\lambda_2$` 的**位置**仍未知。⇒ 下一轮：试**谱流与 `Z_n$` 的联合约束**（`Z_n=\sum\lambda_k^n$` 已知、`\lambda_k$` 单调 ⇒ 能否定 `\lambda_2$`？）**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ m\ \textbf{的变分形式}\ [T];\qquad \textbf{磁项广延 ⇒ 朴素变分下界空洞}\ \Longrightarrow\ \textbf{第 14 条线 }[NG]\ }$$

$$\boxed{\ \textbf{三个方向陷阱（有限体积 / }\beta\textbf{-单调 / 比值单调）}:\quad \textbf{全部只给上界}\ }$$

**⇒ 本轮排空「单调 + 锚点」整族，并**核出共同的根因**：**

$$\boxed{\ m\ \textbf{在所有自然参数下递减}\ \Longrightarrow\ \textbf{任何「锚点 + 单调」都只给上界}}$$

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{唯一缺口}:\ L\to\infty\ \textbf{的一致速率},\ \textbf{且不能用单调性}.\ }$$
