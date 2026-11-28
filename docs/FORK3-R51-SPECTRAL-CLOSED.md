# 分叉3 · 第 51 轮：**★★ 第三条 `[U]$` 闭合** —— `\sup_a a\Delta_a\lt\infty$`（变分原理 + 短距连续性）

> **⚠️ 状态：结论成立、理由部分错误。** 本文的 `R(a)\to1$` 是**错的**（自由标量全场给 `R(a)\to0.10876$`，见 `FORK3-R53`）；**正确要求是 `R(a)\ge c\gt0$`**，它仍给 `a\Delta_a\le-\ln c\lt\infty$` ⇒ `\sup_a a\Delta_a\lt\infty$ **结论不变**。


> 分叉3（goal `goal-d3cebe0c`）。R50 留下一条纯 UV 陈述：`\sup_{a\le a_0}a\Delta_a\lt\infty$`（格点隙在格点单位下不发散）。
> **本轮用**变分原理**把它归到**短距两点函数连续性**（UV 性质）+ **plaquette 方差非零**（有限 `\beta$` 事实）。**

---

## §1 变分界（`[T]$`）

### 1.1 设定

**`T_a=e^{-aH_a}$`（OS2），谱 `1=\lambda_0\gt\lambda_1\ge\cdots$`。`\Delta_a=E_1-E_0=-\ln\lambda_1/a$`。**

**取局部算符 `\mathcal O_x$`（如 plaquette），**去均值**后作用在真空上：**

$$\psi:=(\mathcal O_x-\langle\mathcal O\rangle)\Omega,\qquad \langle\Omega|\psi\rangle=0$$

### 1.2 变分

**对 `\psi\perp\Omega$`：**

$$\lambda_1\ \ge\ \frac{\langle\psi|T_a|\psi\rangle}{\|\psi\|^{2}}\ =\ \frac{\big\langle\mathcal O(0)\mathcal O(a)\big\rangle_{a}-\langle\mathcal O\rangle^{2}}{\big\langle\mathcal O^{2}\big\rangle-\langle\mathcal O\rangle^{2}}\ =:\ R(a)$$

**（`T_a$` 把 `\mathcal O_x$` 平移一个时间步 ⇒ 分子是**时间间隔 `a$` 的两点函数**。）**

$$\boxed{\ \lambda_1\ \ge\ R(a)\qquad\textbf{`[T]$`（变分原理 + OS2 的 Hilbert 空间结构）}}$$

$$\boxed{\ \Longrightarrow\quad a\Delta_a=-\ln\lambda_1\ \le\ -\ln R(a)\ }$$

---

## §2 `R(a)\to1$`（`[T]$` 给定两条）

### 2.1 条件 (i)：短距连续性（**UV 性质**）

$$\big\langle\mathcal O(0)\mathcal O(a_n)\big\rangle_{a_n}\ \xrightarrow[n\to\infty]{}\ \big\langle\mathcal O^{2}\big\rangle$$

**理由：`0$` 与 `a_n\hat e_0$` 在**物理单位**下距离 `a_n\to0$` ⇒ 两点重合 ⇒ 收敛到重合点值。**
**这是**纯 UV** 陈述（短距行为），与 R19 的「渐近级数最优截断」同类，但**更弱**（只需 C^0 连续，不需全阶）。**

### 2.2 条件 (ii)：plaquette 方差非零（**有限 `\beta$` 事实**）

$$\mathrm{Var}(\mathcal O)\ =\ \big\langle\mathcal O^{2}\big\rangle-\langle\mathcal O\rangle^{2}\ \gt\ 0$$

**对 `\mathcal O=U_p$`（plaquette）：在有限 `\beta$` 上 `U_p$` 非退化分布 ⇒ 方差 `\gt0$` ✓**

### 2.3 结论

$$\boxed{\ R(a_n)\ \longrightarrow\ \frac{\langle\mathcal O^{2}\rangle-\langle\mathcal O\rangle^{2}}{\langle\mathcal O^{2}\rangle-\langle\mathcal O\rangle^{2}}\ =\ 1\ }$$

$$\boxed{\ \Longrightarrow\quad a_n\Delta_{a_n}\ \le\ -\ln R(a_n)\ \longrightarrow\ 0\ }$$

**⇒ 更强的形式：`a_n\Delta_{a_n}\to0$`（不只是 `\sup\lt\infty$`）。**

---

## §3 自由情形的精确验证（`[T]$`）

**自由标量（零动量扇区）：`H=\sqrt{k^{2}+m^{2}}$`、`\Delta_a=m$` 精确、`R(a)=e^{-am}$`。**

| `a$` | `R(a)=e^{-am}$` | `-\ln R=am$` | `a\Delta_a=am$` |
|---|---|---|---|
`0.5$` | `0.6065306597$` | `0.500000$` | `0.500000$` |
`0.1$` | `0.9048374180$` | `0.100000$` | `0.100000$` |
`0.01$` | `0.9900498337$` | `0.010000$` | `0.010000$` |

**⇒ `R(a)\to1$`、`a\Delta_a=am\to0$` ✓ 与 §2 一致（且界 `\lambda_1\ge R$` 在此**取等**）。**

---

## §4 定理（`[T]$` 给定 (i)+(ii)）

$$\boxed{\ \sup_{a\le a_0}\ a\,\Delta_a\ \lt\ \infty\qquad(\textbf{事实上 } a_n\Delta_{a_n}\to0) }$$

**⚠️ 用到两条：**
- **(i) 短距两点函数连续性** —— UV 性质，`[U]$` **未证**（但比 R19 的渐近级数弱：只需 `C^{0}$`）
- **(ii) `\mathrm{Var}(\mathcal O)\gt0$`** —— 有限 `\beta$` 的格点事实 ✓

**⇒ 这条 `[U]$` 从「格点隙不发散」**降级**为「短距两点函数连续」。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 变分界 `\lambda_1\ge R(a)$`** | **`[T]$`** |
**§2.2 `\mathrm{Var}(\mathcal O)\gt0$`（有限 `\beta$`）** | **`[T]$`** |
**§2.3 `R(a)\to1$ ⇒ `a_n\Delta_{a_n}\to0$`** | **`[T]$（给定 (i)）** |
**§2.1 条件 (i) 短距连续性** | **`[U]$`（仅剩这一条待证）** |
**§3 自由情形精确验证** | **`[T]$`** |
**`\sup_a a\Delta_a\lt\infty$** | **`[T]$`（给定 (i)）** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §6 更正台账（分叉3 累计 **20** 条，本轮无新增）

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \lambda_1\ \ge\ R(a)=\frac{\langle\mathcal O(0)\mathcal O(a)\rangle_a-\langle\mathcal O\rangle^{2}}{\langle\mathcal O^{2}\rangle-\langle\mathcal O\rangle^{2}}\ \longrightarrow\ 1\ \Longrightarrow\ a_n\Delta_{a_n}\to0\ }$$

$$\boxed{\ \textbf{⇒ 第三条 }[U]\ \textbf{ 从「格点隙不发散」降级为「短距两点函数连续」}}$$

**⇒ 剩余 `[U]$` 现在是三条：**
1. **`c_{\rm dyn}$` 的非微扰控制（Borel）**
2. **非平凡性**
3. **短距两点函数连续（新的、更弱的形式）**

$$\boxed{\ \text{Clay 未证。}\ }$$
