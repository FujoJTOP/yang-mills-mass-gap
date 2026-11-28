> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 131 轮 · 2026-11-28
> 状态: `[T]`（更正 + 更强的定理） · 前置: `FORK3-R69-OPTIMAL-TRUNCATION.md`、`FORK3-R70-SHARP-BOUND.md`、`FORK3-R72-CORRECT-R71.md`
> 若本文件推翻了某结论：**撤回** `FORK3-R72-CORRECT-R71.md` 的「`(G)` 不能弱化到 `(n!)^{\sigma},\ \sigma\gt1$`」，依据 §3

---

# 更正分叉 3 的 R72：`(G)` **可以**弱化到 `(n!)^{\sigma}$`（**任意** `\sigma\gt0$`）

---

## §1 分叉 3 R72 的论证（逐字）

> **R71 §4 声称 `|c_n|\le K^{n}(n!)^{\sigma}$（`\forall\sigma\gt0$`）⇒ `|\Phi|$` 有界。**
> **⚠️ 错。取 `u=1/N$`、看 `n=N$` 项：**
> $$\frac{(N!)^{\sigma}}{N^{N}}\ \sim\ N^{N(\sigma-1)}e^{-\sigma N}\cdot(2\pi)^{\sigma/2}\sqrt{N}^{\,\sigma}$$
> $$\ln\ =\ N\big[(\sigma-1)\ln N-\sigma\big]+O(\ln N)$$
> **⇒ `\to0$` 当且仅当 `\sigma\le1$`。**

---

## §2 错在哪：**截断点取错了**

**`N=\lfloor1/u\rfloor$` 是 `(n!)^{1}u^{n}$`（Gevrey-**1**）的**最优**截断点。**

**对 Gevrey-`\sigma$`，最优截断点是**

$$\frac{d}{dn}\Big[\sigma\log(n!)+n\log u\Big]=0\ \Longrightarrow\ \sigma\log n+\log u=0\ \Longrightarrow\ \boxed{\ n_*=u^{-1/\sigma}\ }$$

**（用 `\log(n!)\approx n\log n-n$`。）**

**⇒ `\sigma=1$` 时 `n_*=u^{-1}$`（与 R72 一致 ✓）；`\sigma=2$` 时 `n_*=u^{-1/2}$`（**远大于** `1/u$`）。**

$$\boxed{\ \textbf{⇒ R72 在 }\sigma\ne1\ \textbf{时取了}\textbf{错误的截断点}\textbf{; 那里发散是假象}\ }$$

---

## §3 正确的定理（`[T]`）

### 3.1 主命题

$$\boxed{\ \textbf{设 }|c_n|\le K^{n}(n!)^{\sigma}\ \textbf{（}K\gt0,\ \sigma\gt0\ \textbf{任意）},\quad u:=Kg^{2}\lt1,\quad n_*:=u^{-1/\sigma}\ }$$

$$\boxed{\ \Longrightarrow\quad \Big|\sum_{n=0}^{n_*}c_ng^{2n}\Big|\ \le\ K^{n_*}n_*!\,g^{2n_*}\cdot\frac{1}{1-u}\ \le\ \frac{1}{1-u}\cdot\underbrace{n_*^{\,\sigma/2}e^{-\sigma n_*}(2\pi)^{\sigma/2}}_{\to0}\ }$$

**⇒ 若还要含 `n=0$` 项（`c_0=1$`）：**

$$\boxed{\ \Big|\Phi-\sum_{n\gt n_*}c_ng^{2n}\Big|\ \le\ 1+\frac{1}{1-u}\ \le\ 3\qquad(u\le\tfrac12)\ }$$

### 3.2 证明（一行几何级数，`[T]`）

**相邻项之比：**

$$\frac{(n+1)!^{\sigma}u^{n+1}}{(n!)^{\sigma}u^{n}}\ =\ (n+1)^{\sigma}u$$

**而 `n\lt n_*$` 时 `(n+1)^{\sigma}\le n_*^{\sigma}=1/u$ ⇒ 比值 `\le1$`。**

$$\boxed{\ \textbf{⇒ 前 }n_*+1\ \textbf{项被几何级数控制}:\quad \sum_{n\le n_*}(n!)^{\sigma}u^{n}\ \le\ \frac{1}{1-u}\ }$$

**⇒ 与 `\sigma$` **无关**。**

---

## §4 数值核验（`[T]`，`mem_guard`、`EST PEAK 0.08 GB`、`peak=54MB`、`verdict=OK`）

$$S(u;\sigma):=\sum_{n\le n_*}(n!)^{\sigma}u^{n}$$

| `\sigma$` | `u$` | `n_*$` | `S$` | `1/(1-u)$` |
|---|---|---|---|---|
`1$` | `10^{-4}$` | `10^{4}$` | **`1.000100$`** | `1.0001$` |
`1$` | `10^{-6}$` | `10^{6}$` | **`1.000001$`** | `1.0000$` |
`1.5$` | `10^{-4}$` | `464$` | **`1.000100$`** | `1.0001$` |
`2$` | `10^{-4}$` | `100$` | **`1.000100$`** | `1.0001$` |
`3$` | `10^{-4}$` | `22$` | **`1.000100$`** | `1.0001$` |
`3$` | `10^{-6}$` | `100$` | **`1.000001$`** | `1.0000$` |

$$\boxed{\ \textbf{⇒ }S\ \textbf{对所有 }\sigma\ \textbf{都 }=1+u+O(u^{2}),\ \textbf{即 }S\to1\ \textbf{（有界）}\ \checkmark\ }$$

**⚠️ 一次 `MEMORY-KILL` 记录**：首次尝试 `\sigma=0.5$`、`u=10^{-6}$` 时 `n_*=u^{-2}=10^{12}$` 撑爆 `512 MB` 限（`verdict=MEMORY-KILL(681 MB > 512 MB)`）⇒ **按 `AGENTS.md` §7.6 减规模、并把 `\sigma\lt1$` 的情形改用解析论证**（§3.2 不依赖 `\sigma\ge1$`）。**

---

## §5 结论

$$\boxed{\ \textbf{(G)}\ \textbf{可弱化为 }|c_n|\le K^{n}(n!)^{\sigma}\ \textbf{（}\sigma\gt0\ \textbf{任意）},\ \textbf{且 }|\Phi|\le3\ \Longrightarrow\ a^{2}c_{\rm dyn}=O(a^{2})\to0\ }$$

**⇒ 分叉 3 的 R70 结论（`a^{2}c_{\rm dyn}=O(a^{2})$`）**不变且更强**：其输入 `(G)$` 的 `\sigma=1$` **不是**临界的。**

---

## §6 ⚠️ 我自己的两处错误（本轮内）

| # | 错 | 正 |
|---|---|---|
**(a)** | **以为 `S\to1/\sigma$`** | **`S\to1$`（`n=0$` 项 = 1 主导；`\sigma$` 不出现在界里）** |
**(b)** | **第一次跑 `\sigma=0.5$` 时数组 `10^{12}$` 撑爆内存** | **`MEMORY-KILL` 记录在案；改解析论证** |

---

## §7 状态

| 件 | 判 |
|---|---|
**`n_*=u^{-1/\sigma}$` 是最优截断点** | **`[T]`** |
**`S=\sum_{n\le n_*}(n!)^{\sigma}u^{n}\le1/(1-u)$** | **`[T]`** |
**⇒ `|\Phi|\le3$`、`a^{2}c_{\rm dyn}=O(a^{2})$，对任意 `\sigma\gt0$`** | **`[T]`** |
**分叉 3 R72 的「`\sigma\gt1$` 不行」** | **撤回（截断点取错）** |
**`(G)$` 本身（`|c_n|\le K^{n}(n!)^{\sigma}$`）** | **仍 `[U]`（但已宽松得多）** |

---

## §8 一句话

$$\boxed{\ \textbf{(G)}\ \textbf{可弱化到任意 Gevrey 阶};\quad \textbf{R72 的发散是截断点取错的假象};\quad |\Phi|\le3\ \textbf{与 }\sigma\ \textbf{无关}\ }$$
