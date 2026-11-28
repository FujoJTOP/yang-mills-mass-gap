# 分叉3 · 第 65 轮：**⚠️ 更正 R56** —— `W_{>\varepsilon/a}/\mathrm{Var}\to0$` **不成立**；第三条 `[U]$` 仍开

> **⚠️ 状态：部分失效。** 本文对 R56 的撤回**过度**——R56 的论证在 `\mathrm{Var}\lt\infty$` 时**正确**；本文的反例（自由标量）是 `\mathrm{Var}=\infty$`、**超出适用范围**。见 `FORK3-R58-RESTORE-SPECTRAL.md`。


> goal `goal-d3cebe0c` · 第 65 轮 · 2026-11-28
> 状态: `[U]$`（第三条仍开，但形式更弱） · 前置: `FORK3-R56-SPECTRAL-CLOSED.md`
> **撤回** `FORK3-R56` 的「`a_n\Delta_{a_n}\to0$`」，依据本文 §1

---

## §1 R56 的错误

### 1.1 R56 的论证

**R56 用：`\sum_{n\ge1}w_n=\mathrm{Var}(\mathcal O)\lt\infty$` ⇒ 「`W_{>\Lambda}/\mathrm{Var}\to0$`（收敛级数尾部）」⇒ 取 `\Lambda=\varepsilon/a\to\infty$` ⇒ `W_{>\varepsilon/a}/\mathrm{Var}\to0$`。**

### 1.2 错在哪

**⚠️ `\Lambda=\varepsilon/a$` 随 `a\to0$` 趋于 `\infty$`，但**谱的上端**也随 `a\to0$` 趋于 `\infty$`（`\sim c/a$`）。**

**⇒ 尾部占比 `W_{>\varepsilon/a}/\mathrm{Var}$` 是**固定比例**，不是 `o(1)$`。**

**★ 自由标量的实测（R53/R55）：`\Lambda=2/a$` 时**

$$\frac{W_{>2/a}}{\mathrm{Var}}\ =\ 1-\frac{(2/4)^{2}}{}\ =\ \frac34\qquad(\textbf{不是 }0)$$

**⇒ R56 的「`\to0$`」是**错的**。**

$$\boxed{\ \textbf{⇒ R56 的「}a_n\Delta_{a_n}\to0\textbf{」撤回}}$$

---

## §2 但**弱形式**成立且足够

### 2.1 正确的界（`[T]$`）

**R55 的劈分仍正确：**

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\Big(1-\frac{W_{>\varepsilon/a}}{\mathrm{Var}}\Big)\ =\ e^{-\varepsilon}\cdot\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ }$$

**⇒ 只需「**某个固定比例**的谱权在 `\varepsilon/a$` 以下」：**

$$\boxed{\ \exists\delta\gt0:\quad \frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ \ge\ \delta\quad\Longrightarrow\quad R(a)\ \ge\ e^{-\varepsilon}\delta\ \gt\ 0\ }$$

**⇒ `a\Delta_a\le\varepsilon-\ln\delta\lt\infty$ ✓**

### 2.2 第三条 `[U]$` 的**新（更弱）形式**

$$\boxed{\ \textbf{新第三条 }[U]:\quad \frac{W_{\le\varepsilon/a}(a)}{\mathrm{Var}(a)}\ \ge\ \delta\ \gt\ 0\quad(\textbf{一致于 } a,\ \textbf{某个固定 } \varepsilon) }$$

**即：**plaquette 算符的谱权**不是**全部集中在 `\varepsilon/a$` 以上**。**

**⚠️ 注意 `\mathrm{Var}(a)\to0$`（`a\to0$`，弱耦合下 plaquette 集中）—— 所以这是**归一化**比的陈述，不是绝对权重的陈述。**

---

## §3 数值证据（自由标量）

| `\varepsilon$` | `W_{\le\varepsilon/a}/\mathrm{Var}$`（`\Lambda_{\max}=4/a$`） |
|---|---|
`1$` | `1/16=0.0625$` |
`2$` | `1/4=0.25$` |
`3$` | `9/16=0.5625$` |

**⇒ `\delta=1/4$`（`\varepsilon=2$`）⇒ `R\ge e^{-2}/4=0.0338$ ✓（R55）**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 R56 的「`W_{>\varepsilon/a}/\mathrm{Var}\to0$`」撤回** | **更正** |
**§2.1 `R\ge e^{-\varepsilon}W_{\le\varepsilon/a}/\mathrm{Var}$** | **`[T]$`** |
**§2.1 `W_{\le\cdot}/\mathrm{Var}\ge\delta$ ⇒ `a\Delta_a\le\varepsilon-\ln\delta$** | **`[T]$`** |
**§2.2 新第三条 `[U]$`：`W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$** | **`[U]$`** |
**§3 自由标量 `\delta=1/4$`** | **`[T]$`（数值/解析）** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **23** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R53 共 22 条）…** |
**`R56$`** | **撤回 R56 的「`a_n\Delta_{a_n}\to0$`」：`W_{>\varepsilon/a}/\mathrm{Var}\to0$` 不成立（自由标量给 `3/4$`）；第三条 `[U]$` 仍开，但弱化为 `W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta$** |

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\cdot\frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\qquad\Longrightarrow\qquad \frac{W_{\le\varepsilon/a}}{\mathrm{Var}}\ge\delta\ \text{时}\ a\Delta_a\le\varepsilon-\ln\delta }$$

**⇒ 第三条 `[U]$` 的新形式：`W_{\le\varepsilon/a}/\mathrm{Var}\ge\delta>0$`（**plaquette 谱权不全部集中在 `\varepsilon/a$` 以上**）。**
**⇒ 自由标量：`\delta=1/4$`（`\varepsilon=2$`）✓**

$$\boxed{\ \text{Clay 未证。剩余 }[U]:\ \textbf{Borel};\ \textbf{非平凡性};\ W_{\le\cdot}/\mathrm{Var}\ge\delta\ }$$
