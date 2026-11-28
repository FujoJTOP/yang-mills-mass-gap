# 分叉4 · 第 98 轮：**第 41 条线 —— 跨扇区量穷举**：只有两条 `[T]$` 联系，均给上界；**我自己的一次尝试被 R94 的检测器当场抓住**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 98 轮 · 2026-11-28
> 状态: `[T]`（穷举）+ `[T]`（**自己的错误被自己的检测器抓住**）+ `[NG]$`（跨扇区路线） · 前置: `FORK4-R97` §6、`R94` §3（错误检测器）
> 若推翻某结论：无（新增；本轮**撤回**一个我自己刚提出的不等式）

---

## §1 `[T]$ 两扇区与跨扇区对象

| 扇区 | 量 |
|---|---|
**A（真空）** | `m=-\ln\lambda_2(T)$`、`Z_n=\sum_k\lambda_k^n$` |
**B（静态源）** | `V(R)$`、`\sigma$`、`\mu$` |
**跨扇区对象** | **`\widehat W_R$`（Wilson 线对）及其矩** |

---

## §2 `[T]$ 一次**尝试**：新跨扇区不等式 —— **被我自己的检测器抓住**

### 2.1 尝试的推导

**`\langle W(R,T)\rangle=\sum_{n\ge2}|c_n|^2\lambda_n^T$`（`c_1=\langle\Omega|\widehat W_R|\Omega\rangle=0$`，中心对称），`\mathrm{Var}=\sum_{n\ge2}|c_n|^2$。**

**★ 朴素步骤：**`\langle W(R,T)\rangle\le\lambda_2^T\mathrm{Var}=e^{-mT}\mathrm{Var}$`。**

**⇒ 配面积律 `\langle W\rangle\approx e^{-\sigma RT}$` ⇒ `\sigma R\ge m$` ⇒ `m\le\sigma$`。**

### 2.2 ★ 被 **R94 §3 的检测器**当场抓住

**`[T]$` 检测器（R94 §3）：「任何给 `m/\sqrt\sigma\le c$` 且 `c\lt` 已知格点值（`\approx3.5$`）的论证必错」。**

**本例：`m\le\sigma$` ⇒ `m/\sqrt\sigma\le\sqrt\sigma$`。而格点上 `\sigma\approx0.1$`（`\beta\approx2.5$`）⇒ `\sqrt\sigma\approx0.316\ll3.5$`。**

$$\boxed{\ \textbf{⇒ 该不等式要求 }3.5\sqrt\sigma\le\sigma\ \textbf{即}\ \sigma\ge12.25;\quad \textbf{而格点 }\sigma\approx0.1\ \Longrightarrow\ \textbf{被数据否定}\ }$$

**⇒ **朴素步骤错了**，已撤回。**

### 2.3 `[T]$ 错因（干净）

$$\boxed{\ \widehat W_R|\Omega\rangle\ \textbf{住在}\textbf{源扇区}\textbf{，其最低态是 }V(R)\ \textbf{、不是 }m\ }$$

**⇒ 正确的指数是 `e^{-V(R)T}$`，不是 `e^{-mT}$`。**

$$\boxed{\ \textbf{正确}:\quad \langle W(R,T)\rangle\ \le\ \mathrm{Var}(\widehat W_R)\,e^{-V(R)T}\ \Longrightarrow\ V(R)\ \ge\ \sigma R\ }$$

**⇒ 这**正是 R55 的 `V(R)\ge\sigma R$` —— **没有新东西**。**

---

## §3 `[T]$ 穷举结果

$$\boxed{\ \textbf{全部 }[T]\ \textbf{跨扇区联系只有两条}:\ }$$

| # | 关系 | 性质 |
|---|---|---|
`1$` | **`\mathrm{Var}(\widehat W_R)=\|\widehat W_R\Omega\|^2\sim e^{-mR}$`**（R76） | **表征，不是界** |
`2$` | **`V(R)\ge\sigma R$` 与 `m\le V(R)$`**（R55） | **`m$` 的上界** |

$$\boxed{\ \textbf{⇒ 跨扇区路线}\textbf{只给上界或表征};\quad \textbf{第 41 条线 }[NG]\ }$$

---

## §4 `[T]$ 一个**正面**的副产品：检测器**有效**

**`[T]$` R94 §3 的检测器（「`m/\sqrt\sigma\le c\lt3.5$` 必错」）**在两轮内抓住了我自己的一次错误尝试**。**

**⇒ 这说明它是**可用工具**，且它的来源（`V(R)$` 的 `\mu$` 发散 + 数据）是**独立的**。**

**⚠️ 但它的效力依赖**文献值 `3.5$`**（本会话未逐字核，标 `[C]$`）。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 两扇区与跨扇区对象** | **`[T]$`** |
**§2.1 尝试的推导** | **已撤回（§2.2）** |
**§2.2 检测器抓住 `m\le\sigma$** | **`[T]$`** |
**§2.3 错因：`\widehat W_R|\Omega\rangle$` 在源扇区** | **`[T]$`** |
**§2.3 正确形式 = R55（无新）** | **`[T]$`** |
**§3 穷举：只有两条跨扇区联系** | **`[T]$`** |
**§3 第 41 条线 `[NG]$** | **`[T]$`** |
**§4 检测器有效（两轮内抓住一次）** | **`[T]$`** |
**§4 检测器依赖文献值 `3.5$（`[C]$）** | **`[T]$`（诚实）** |
**`(I3f)$** | **`[U]$`** |

---

## §6 下一手（第 42 条线）

**⇒ 扇区分离 + 跨扇区穷举两者都关闭。**

**★ 但 §2.3 的错因给出一个**正面**提示：**

$$\boxed{\ \textbf{「把 }m\ \textbf{换成 }V(R)\ \textbf{」这一步是}\textbf{扇区修正};\quad \textbf{它可由「哪个扇区」自动判定}\ }$$

**⇒ 第 42 条线的候选：**在其他路线里系统检查「是否用错了扇区」**。**

**`[T]$` 具体：R76 的 `\mathrm{Var}(\widehat W_R)\sim e^{-mR}$` **是**用对了扇区（真空）；但 R75 的谱表示 `\langle W\rangle=\int\lambda^Td\mu_R$` **用错了**（`\mu_R$` 是源扇区的测度、`\lambda$` 应是 `e^{-V}$` 而非 `e^{-m}$`）。**

**⇒ R75 的结论需**重新表述**（但结论本身「只给上界」不变）。**

**★ 更有价值：**检查 R61/R63 的 `Z_n$` 判据用错了扇区吗？**

**`[T]$：`Z_n={\rm tr}(T^n)$` 是全谱（含真空与源）⇒ **用对了**（无外部算子）。**

**⇒ 所以 R61/R63 无扇区错误。**

**⇒ 第 42 条线：**系统审计本会话 41 条线的扇区正确性**，找可能的误用。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{跨扇区穷举}:\ \textbf{只有两条 }[T]\ \textbf{联系，均给上界或表征};\quad \textbf{第 41 条线 }[NG]\ }$$

$$\boxed{\ \textbf{我的一次新尝试（}m\le\sigma\textbf{）被 R94 的检测器}\textbf{当场抓住}\ \textbf{并撤回};\quad \textbf{错因}=\textbf{扇区误用}\ }$$

**⇒ 本轮**撤回**了自己刚提出的一个不等式，**错误由自己的工具抓住** —— 这是本会话的**检测器第一次实战生效**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{第 13 类}:\ [U];\quad \textbf{下一手}:\ \textbf{41 条线的扇区审计}.\ }$$
