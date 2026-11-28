# 分叉3 · 第 60 轮：**⚠️ 更正 R51/R52** —— `R(a)\to1$` 是**错的**；正确要求是 `R(a)\ge c\gt0$`

> goal `goal-d3cebe0c` · 第 60 轮 · 2026-11-28
> 状态: `[T]$`（更正后的结论） · 前置: `FORK3-R51-SPECTRAL-CLOSED.md`、`FORK3-R52-SPECTRAL-WEIGHT.md`
> **撤回** `FORK3-R51` 的「`R(a)\to1$`」与 `FORK3-R52` 的「`W_{\rm high}/W\to0$`」，依据本文 §1

---

## §1 **错误**：`R(a)\to1$` 不成立（自由标量反例）

### 1.1 我原来的说法

**R51：`\lambda_1\ge R(a)$`、`R(a)\to1$` ⇒ `a\Delta_a\le-\ln R(a)\to0$`。**
**R52：`R(a)=\langle e^{-Ea}\rangle_w$`、`1-R(a)\le a^{1/2}+W_{\rm high}/W$` ⇒ `R(a)\to1$`。**

### 1.2 反例（`[T]$`，数值）

**自由标量、算符 `\varphi$`、`m=1$`、格点 `BZ$`：**

$$R(a)=\frac{\int_{\rm BZ}\frac{d^{3}k}{(2\pi)^{3}}\frac{1}{2\omega_k}e^{-\omega_ka}}{\int_{\rm BZ}\frac{d^{3}k}{(2\pi)^{3}}\frac{1}{2\omega_k}},\qquad \omega_k=\sqrt{\widehat k^{2}+m^{2}}$$

| `a$` | `R(a)$` | `1-R(a)$` |
|---|---|---|
`1.0$` | `0.0844942097$` | `0.9155057903$` |
`0.25$` | `0.1068394921$` | `0.8931605079$` |
`0.0625$` | `0.1086625384$` | `0.8913374616$` |
`0.03125$` | `0.1087565215$` | `0.8912434785$` |

$$\boxed{\ R(a)\ \longrightarrow\ 0.10876\ldots\ \ne\ 1\qquad\textbf{⇒ R51/R52 的「}R(a)\to1\textbf{」是错的}}$$

**机理：`\int_{\rm BZ}d^{3}k/(2\omega_k)$` 在 `a\to0$` 时被 UV（`|\mathbf k|\sim1/a$`）主导，而 `e^{-\omega_ka}$` 在 UV 端 `\sim e^{-c}$` ⇒ 比值趋于常数 `\approx0.109$`，不是 1。**

---

## §2 但**结论不变**：只需 `R(a)\ge c\gt0$`

### 2.1 修正后的要求（`[T]$`）

$$\boxed{\ \lambda_1\ \ge\ R(a)\ \ge\ c\ \gt\ 0\qquad\Longrightarrow\qquad a\Delta_a=-\ln\lambda_1\ \le\ -\ln c\ \lt\ \infty\ }$$

**⇒ `\sup_{a\le a_0}a\Delta_a\le-\ln c\lt\infty$ ✓**（R51 的**结论**成立，只是理由不同。）

**自由标量的 `c$`：`-\ln(0.10876)=2.218$` ⇒ `a\Delta_a\le2.218$` ✓**

### 2.2 新的 `[U]$`（比原来的弱）

$$\boxed{\ \textbf{新第三条 }[U]:\quad R(a)\ \ge\ c\ \gt\ 0\quad(\textbf{一致于 } a)\ }$$

**展开：**

$$R(a)=\frac{\sum_{n\ge1}w_ne^{-E_na}}{\sum_{n\ge1}w_n}\qquad(w_n=|c_n|^{2}=\big\lvert\langle n|\mathcal O|\Omega\rangle\big\rvert^{2})$$

**⇒ 等价于：`\mathcal O$` 的谱权**不**集中在无穷能量上。**

**⚠️ 注意这比 R52 的 `W_{\rm high}/W\to0$` **弱**：不需要「高能权消失」，只需「高能权的 `e^{-Ea}$` 权重不把总和压到 0」。**

---

## §3 为什么 R52 的劈分失败（`[T]$`）

**R52 劈在 `E_{\rm split}=a^{-1/2}$`。但谱的上端是 `\sim1/a$`（格点截断）。**

$$a^{-1/2}\ \ll\ 1/a\qquad(a\to0)$$

**⇒ 劈点在谱的**中段**，高能部分占 `O(1)$` 权重（自由标量：`0.89$`）⇒ `W_{\rm high}/W\not\to0$`。**

**⇒ R52 的 `1-R(a)\le a^{1/2}+W_{\rm high}/W$` 虽然是**正确的界**，但**不够**（右端 `\to0.89$`）。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 自由标量 `R(a)\to0.10876$`** | **`[T]$`（数值）** |
**§1 「`R(a)\to1$`」撤回** | **更正** |
**§2.1 `R(a)\ge c\gt0$ ⇒ `a\Delta_a\le-\ln c$** | **`[T]$`** |
**§2.1 `\sup a\Delta_a\lt\infty$ 仍成立** | **`[T]$`（给定 `R\ge c$`）** |
**§3 R52 的劈分不够** | **`[T]$`（诊断）** |
**§2.2 新第三条 `[U]$`：`R(a)\ge c\gt0$** | **`[U]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **21** 条）

| 轮 | 更正 |
|---|---|
**…（R1–R49 共 20 条）…** |
**`60$`** | **撤回 R51/R52 的「`R(a)\to1$`」：自由标量给 `R(a)\to0.10876$`；正确要求是 `R(a)\ge c\gt0$`；`\sup a\Delta_a\lt\infty$ 的结论仍成立** |

---

## §6 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \lambda_1\ge R(a)\ge c\gt0\ \Longrightarrow\ a\Delta_a\le-\ln c\lt\infty\qquad(\textbf{结论不变，理由修正})}$$

$$\boxed{\ R(a)\ \to\ 0.10876\ldots\ \ne\ 1\qquad(\textbf{自由标量反例})}$$

**⇒ 第三条 `[U]$` 现在是「`R(a)\ge c\gt0$`」（比 R52 的 `W_{\rm high}/W\to0$` **弱**）。**

$$\boxed{\ \text{Clay 未证。}\ }$$
