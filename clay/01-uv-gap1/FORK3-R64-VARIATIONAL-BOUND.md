# 分叉3 · 第 76 轮：**变分上界给 `a\Delta_a\le O(\ln(1/a))$` —— 不够 7.3 的 `O(1)$`**

> goal `goal-d3cebe0c` · 第 76 轮 · 2026-11-28
> 状态: `[U]$`（7.3 仍开，但已定位） · 前置: `FORK3-R63-EQUIVALENCE.md`
> 若本文件推翻了某结论：无（本文给出 7.3 的变分上界并说明它不够）

---

## §1 变分原理（`[T]$`）

$$E_1=\min_{\psi\perp\Omega}\frac{\langle\psi|H_a|\psi\rangle}{\langle\psi|\psi\rangle}\ \le\ \frac{\langle\psi_0|H_a|\psi_0\rangle}{\langle\psi_0|\psi_0\rangle}\qquad\forall\psi_0\perp\Omega$$

### 1.1 试态 A：单格点 plaquette 激发

**`\psi_0=(U_p-\langle U_p\rangle)|\Omega\rangle$`：**

$$\frac{\langle\psi_0|H_a|\psi_0\rangle}{\|\psi_0\|^{2}}\ =\ \bar E\ \sim\ a^{-5}\qquad(\textbf{R62})$$

**⇒ `a\Delta_a\le a^{-4}$` —— **无用**。**

### 1.2 试态 B：单链激发（强耦合基）

**在 Kogut–Susskind 基下取一条链的单 rep 激发 `\psi_0=|1_{\rm link}\rangle$`：**

$$H_a=\frac{g^{2}}{2a}\sum E^{2}+\frac{1}{2g^{2}a}\sum B^{2}$$

$$\langle\psi_0|H_a|\psi_0\rangle\ =\ \frac{g^{2}}{2a}C_2+\frac{1}{2g^{2}a}\cdot O(1)$$

**（`C_2=\tfrac34$` 对 SU(2) 基本表示。）**

$$\boxed{\ \Longrightarrow\quad a\Delta_a\ \le\ \frac{g^{2}C_2}{2}+\frac{O(1)}{2g^{2}}\ }$$

---

## §2 沿渐近自由轨迹（`[T]$`）

**连续极限要求 `g(a)\to0$`，且**

$$g^{2}(a)\ =\ \frac{1}{b_0\ln(1/a)}\qquad(b_0=\tfrac{11}{24\pi^{2}}\ \text{for SU(2)})$$

**⇒**

$$\boxed{\ a\Delta_a\ \le\ \frac{C_2}{2b_0\ln(1/a)}+\frac{b_0\ln(1/a)}{2}\ =\ O\big(\ln(1/a)\big) }$$

**⚠️ **不是** `O(1)$` —— 上界随 `a\to0$` **对数发散**。**

---

## §3 结论：7.3 仍开

$$\boxed{\ \textbf{变分只给}\ a\Delta_a\le O(\ln(1/a))\quad\textbf{；7.3 需要}\ a\Delta_a=O(1) }$$

**⇒ 变分原理**不够**。**

**★ 缺口的确切形式：需要比「单链激发」更好的试态，或完全不同的论证。**

**★★ 一个观察（未证）：物理上 `\Delta_a\to m\gt0$`（连续极限的质量隙），因此 `a\Delta_a\sim am\to0$` —— **远强于** 7.3 的 `O(1)$`。**
**⇒ 7.3 是 `(C2)$` 的**弱化版**（只要上界、不要极限）。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 变分原理** | **`[T]$`** |
**§1.1 试态 A 给 `a^{-4}$`（无用）** | **`[T]$`（R62）** |
**§1.2 试态 B 给 `a\Delta_a\le\frac{g^{2}C_2}{2}+\frac{O(1)}{2g^{2}}$** | **`[T]$`** |
**§2 渐近自由 ⇒ `O(\ln(1/a))$** | **`[T]$`** |
**§3 7.3（`a\Delta_a=O(1)$）** | **`[U]$`** |
**`(C2)$（`\Delta_a\to m\gt0$）** | **`[U]$`（分叉 2/4，强于 7.3）** |
**`(H-rot)$ 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **27** 条，本轮无新增）

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ a\Delta_a\ \le\ \frac{g^{2}C_2}{2}+\frac{1}{2g^{2}a}\cdot O(1)\ =\ O\big(\ln(1/a)\big)\qquad(\textbf{变分，沿渐近自由})}$$

**⇒ 7.3（`a\Delta_a=O(1)$）**比变分界强**；变分不够。**

**⇒ 但 7.3 **远弱于** `(C2)$（`\Delta_a\to m\gt0$` ⇒ `a\Delta_a\sim am\to0$）。**
**⇒ 所以 7.3 是**介于 UV 与 IR 之间**的陈述：`(C2)$ 直接蕴含它。**

$$\boxed{\ \text{Clay 未证。剩余 }[U]:\ \textbf{Borel};\ \textbf{非平凡性};\ a\Delta_a=O(1)\ }$$
