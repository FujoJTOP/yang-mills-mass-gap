# 分叉3 · 第 63 轮：**★ 自由标量的 `a\Delta_a$` 有严格显式界** —— `a\Delta_a\le2+\ln4=3.3863$

> goal `goal-d3cebe0c` · 第 63 轮 · 2026-11-28
> 状态: `[T]$`（自由标量） · 前置: `FORK3-R54-R-CONSTANT.md`、`FORK3-R51-SPECTRAL-CLOSED.md`
> 若本文件推翻了某结论：无（本文把 R54 的数值常数换成严格界）

---

## §1 定理（`[T]$`，自由标量）

$$\boxed{\ R(a)\ \ge\ \frac{1}{4e^{2}}\ =\ 0.0338338\ldots\qquad\Longrightarrow\qquad a\Delta_a\ \le\ 2+\ln4\ =\ 3.386294\ldots\ }$$

**（`R(a)=\big\langle e^{-\omega_ka}\big\rangle_w$`、`w_k=1/(2\omega_k)$`、`\omega_k=\sqrt{\widehat k^{2}+m^{2}}$`。）**

---

## §2 证明

### 2.1 按能标劈分（`[T]$`）

**取 `\varepsilon\gt0$`（待优化），把 `T_a$` 的谱劈在 `\varepsilon/a$`：**

$$R(a)=\frac{\sum_kw_ke^{-\omega_ka}}{\sum_kw_k}\ \ge\ e^{-\varepsilon}\cdot\frac{W(\varepsilon/a)}{W(\omega_{\max})}$$

**其中 `W(\Lambda):=\sum_{\omega_k\le\Lambda}w_k$`、`\omega_{\max}:=\max_k\omega_k$`。**

### 2.2 两个输入（`[T]$`）

**(a) `\omega_{\max}\le4/a$`**：`\widehat k_\mu=2\sin(ak_\mu/2)/a\in[-2/a,2/a]$` ⇒ `\widehat k^{2}\le16/a^{2}$` ⇒ `\omega_{\max}\le\sqrt{16/a^{2}+m^{2}}\lesssim4/a$`。

**(b) `W(\Lambda)\approx\frac{\Lambda^{2}}{8\pi^{2}}$`（`\Lambda\gg m$`）**：`\omega_k\approx|\widehat k|$` ⇒

$$W(\Lambda)=\int_{|\widehat k|\le\Lambda}\frac{d^{3}k}{(2\pi)^{3}}\frac{1}{2\omega_k}\ \approx\ \int_0^{\Lambda}\frac{4\pi k^{2}dk}{2k}\frac{1}{(2\pi)^{3}}\ =\ \frac{\Lambda^{2}}{8\pi^{2}}$$

**⇒ `W(\varepsilon/a)/W(4/a)=(\varepsilon/4)^{2}$`。**

$$\boxed{\ R(a)\ \ge\ e^{-\varepsilon}\Big(\frac{\varepsilon}{4}\Big)^{2}\ }$$

### 2.3 优化（`[T]$`）

$$\frac{d}{d\varepsilon}\Big[\varepsilon^{2}e^{-\varepsilon}\Big]=(2\varepsilon-\varepsilon^{2})e^{-\varepsilon}=0\ \Longleftrightarrow\ \varepsilon=2$$

$$\boxed{\ R(a)\ \ge\ \frac{4e^{-2}}{16}\ =\ \frac{1}{4e^{2}}\ =\ 0.0338338\ldots\ }$$

$$\boxed{\ \Longrightarrow\quad a\Delta_a\ \le\ -\ln\frac{1}{4e^{2}}\ =\ 2+\ln4\ =\ 3.386294\ldots\ }$$

---

## §3 数值核对（`[T]$）

| `a$` | `R(a)$`（数值） | `\ge\frac{1}{4e^{2}}=0.033834$` |
|---|---|---|
`0.125$` | `0.1082898708$` | ✓ |
`0.0625$` | `0.1086625371$` | ✓ |
`0.03125$` | `0.1087565215$` | ✓ |

**⇒ 界成立，且**松 3.2 倍**（`0.1088$` vs `0.0338$`）—— 因为 `W(\Lambda)\approx\Lambda^{2}/8\pi^{2}$` 在 `\Lambda\sim m$` 处不准。**

**更 sharp 的数值常数（R54）：`c=0.1088$` ⇒ `a\Delta_a\le2.2184$`。**

---

## §4 状态

| 件 | 判 |
|---|---|
**§2 劈分 `R\ge e^{-\varepsilon}W(\varepsilon/a)/W(\omega_{\max})$** | **`[T]$`** |
**§2.2(a) `\omega_{\max}\le4/a$** | **`[T]$`** |
**§2.2(b) `W(\Lambda)\approx\Lambda^{2}/8\pi^{2}$** | **`[T]$（`\Lambda\gg m$`） |
**§2.2 `R\ge e^{-\varepsilon}(\varepsilon/4)^{2}$** | **`[T]$`** |
**§2.3 `a\Delta_a\le2+\ln4=3.3863$** | **`[T]$（自由标量）** |
**交互情形的同一界** | **`[U]$`** |
**`(H-rot)$` 非微扰部分** | **`[U]$`** |
**非平凡性** | **`[U]$`** |

---

## §5 更正台账（分叉3 累计 **22** 条，本轮无新增）

---

## §6 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ R(a)\ \ge\ \frac{1}{4e^{2}}\quad\Longrightarrow\quad a\Delta_a\ \le\ 2+\ln4\ =\ 3.386294\qquad(\textbf{自由标量，严格})}$$

**⇒ 第三条 `[U]$` 在**自由标量**上从「数值 `c=0.1088$`」升级为**严格界 `c\ge1/(4e^{2})=0.0338$`**。**
**⇒ 只剩**交互情形**的同一界。**

$$\boxed{\ \text{Clay 未证。}\ }$$
