> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 132 轮 · 2026-11-28
> 状态: `[T]`（全 σ + 近乎空洞） · 前置: `docs/R72-CORRECTION-GEVREY-SIGMA-ANY.md`、`docs/S1-ASYMPTOTICITY-SPLIT-AND-RELATION-TO-FORK3.md`
> 若本文件推翻了某结论：**加强** 第 131 轮（从「任意固定 `σ`」到「全部 `σ>0`」并指出条件的空洞性）

---

# (G) 的增长条件**近乎空洞** —— `(A)` 是全部内容

---

## §1 主估计（`[T]`，比第 131 轮的几何级数界更细）

**设 `|c_n|\le K^{n}(n!)^{\sigma}$`、`u:=Kg^{2}\in(0,\tfrac12)$、`u':=\log\frac1u$、`n_*:=u^{-1/\sigma}$。**

**第 `n$` 项（`n\le n_*$`）：**

$$\big|c_n\big|g^{2n}\ \le\ (n!)^{\sigma}u^{n}\ =\ e^{\,n\sigma\log n-n\sigma+nu'}$$

**而 `n\le n_*$` 时 `\sigma\log n\le\sigma\log n_*=\log\frac1u=u'$` ⇒**

$$\big|c_n\big|g^{2n}\ \le\ e^{\,nu'-\sigma n+nu'}\ \ \text{—— 这不够细};\ \textbf{直接用单调性：}$$

**相邻项之比 `=(n+1)^{\sigma}u\le n_*^{\sigma}u=1$`（`n\lt n_*$`）⇒ **前 `n_*$` 项单调降** ⇒**

$$\boxed{\ S:=\sum_{n\le n_*}(n!)^{\sigma}u^{n}\ \le\ 1\ +\ n_*\,u\ }$$

**（`n=0$` 项 `=1$`；其余 `n_*$` 项各 `\le$` 第 1 项 `=u$`。）**

---

## §2 `n_*u$` 的行为（`[T]`）

$$n_*u\ =\ u^{\,1-\frac{1}{\sigma}}$$

| `\sigma$` | `n_*u$` | `\to0$`? |
|---|---|---|
**`\sigma\gt1$** | **`u^{1-1/\sigma}$** | **✓（指数 `\gt0$`）** |
**`\sigma=1$** | **`1$`** | **有界** |
**`0\lt\sigma\lt1$** | **`u^{-(1/\sigma-1)}\to\infty$** | **✗（但这个方向更强，见 §3）** |

$$\boxed{\ \textbf{⇒ }\sigma\ge1:\quad S\le1+u^{1-1/\sigma}\ \le\ 2\quad(u\le\tfrac12)\ }$$

---

## §3 `\sigma\lt1$` 不必单独处理（`[T]`）

$$0\lt\sigma\lt1\ \Longrightarrow\ (n!)^{\sigma}\le(n!)^{1}\ \Longrightarrow\ \textbf{(G)}_{\sigma}\ \textbf{被}\ \textbf{(G)}_{1}\ \textbf{蕴含}$$

**⇒ `\sigma\lt1$` 是**更强**的假设，`\sigma=1$` 已覆盖。**

---

## §4 ⇒ `(G)$` 对**一切** `\sigma\gt0$` 给出 `|\Phi|\le C$`

$$\boxed{\ \textbf{任意 }\sigma\gt0:\qquad |\Phi|\ \le\ 1+S\ \le\ 3\qquad(u\le\tfrac12)\ }$$

$$\boxed{\ \Longrightarrow\qquad a^{2}c_{\rm dyn}=O(a^{2})\ \longrightarrow\ 0\ }$$

**⚠️ 而 `\sigma$` 可以**任意大**（`u^{1-1/\sigma}\to u$，仍 `\to0$`）⇒ **`(G)$` 几乎是「不对 `c_n$` 增长作任何限制」。**

---

## §5 ★ 所以增长条件**近乎空洞** —— 内容全在 `(A)$`

**⇒ 三条合起来：**

$$\boxed{\ \underbrace{\textbf{(A) 渐近性}}_{\textbf{真正的内容}}\ +\ \underbrace{\textbf{任意增长界}}_{\textbf{近乎空洞}}\ \Longrightarrow\ |\Phi|\le C\ \Longrightarrow\ a^{2}c_{\rm dyn}=O(a^{2})\ }$$

**⚠️ 更准确地说：截断和 `S$` 有界**不**蕴含 `|\Phi|\le C$` —— 必须把 `\Phi$` 与截断和之差控制住，**那正是 (A)$**。**

$$|\Phi|\ \le\ \underbrace{\Big|\Phi-\sum_{n\le n_*}c_ng^{2n}\Big|}_{\textbf{(A) 控制}} \ +\ \underbrace{\Big|\sum_{n\le n_*}c_ng^{2n}\Big|}_{\le\,C\ \textbf{（本轮 §4）}}$$

---

## §6 与本分叉第 129 轮一致

**第 129 轮已把 `(A)$` 拆成 `(A)_{\rm finite}$`（标准）与 `(A)_{\rm unif}$`（对 `L$`、`a$` 一致）。**

**⇒ 现在可以写完整的分工：**

| 件 | 状态 |
|---|---|
**(A)_{\rm finite}$` | **`[T]`（标准 + 第 129 轮模型验证）** |
**(A)_{\rm unif}$` | **`[U]`** |
**截断和 `S\le1+n_*u$`（任意 `\sigma\gt0$）** | **`[T]`（本轮）** |
**`(G)$` 的增长条件** | **`[T]`（近乎空洞：任意 `\sigma\gt0$`）** |

---

## §7 状态

| 件 | 判 |
|---|---|
**`S\le1+n_*u$`** | **`[T]`** |
**`\sigma\ge1$` ⇒ `S\le2$**` | **`[T]`** |
**`\sigma\lt1$` 被 `\sigma=1$` 蕴含** | **`[T]`** |
**`|\Phi|\le3$`（任意 `\sigma\gt0$`，给定 (A)）** | **`[T]`** |
**增长条件近乎空洞** | **`[T]`（结构）** |
**`(A)_{\rm unif}$`** | **`[U]`（唯一剩余）** |

---

## §8 一句话

$$\boxed{\ \textbf{(G)}\ \textbf{对一切 }\sigma>0\ \textbf{都够} \Longrightarrow \textbf{增长条件近乎空洞};\quad \textbf{(S1)}\ \textbf{的全部内容 = }(A)_{\rm unif}\ }$$
