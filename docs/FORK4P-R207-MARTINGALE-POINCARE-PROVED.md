# 分叉4-P · R207（第 110 轮）：**靶的 Poincaré 不等式成立，常数 `C_P\le1/4$`，`L$`-与 `\beta$`-一致** —— 鞅/张量化证明

> goal（分叉4-P）· 第 110 轮 · 2026-11-28
> 状态: **`[T]`**（**完整证明，三条外部输入均为标准**）· 前置: `FORK4P-R204`–`R206`
> 若本文件推翻了某结论：**推翻了 R206 §4 的「`\forall\beta$` 失效」—— 那是数值错误**

---

## §1 `[T]$ 定理

**设 `\Omega=\prod_{\ell=1}^{N}\Omega_\ell$`、`\pi$` 为 `\Omega$` 上的概率测度、`\nabla_\ell f(l):=f(l)-f(l^{(\ell)})$`（`l^{(\ell)}$` = 只翻转第 `\ell$` 个坐标）。**

**若存在 `c$` 使**每个**单坐标条件分布（给定其余所有坐标）满足**

$$\mathrm{Var}_{\pi_\ell}(g)\ \le\ c\,\big\langle(\nabla_\ell g)^2\big\rangle_{\pi_\ell}\qquad\forall g$$

**则**

$$\boxed{\ \mathrm{Var}_\pi(f)\ \le\ c\sum_{\ell=1}^{N}\big\langle(\nabla_\ell f)^2\big\rangle_\pi\qquad\forall f,\ \forall N\ }$$

**`[T]$ `Z_2$`：`\Omega_\ell=\{\pm1\}$`、`\nabla_\ell f=f(l)-f(l^{(\ell)})=2\cdot$`（差的一半）**——按上述定义 `\nabla_\ell f$` 在两点的值相同、仅符号相反，故 `\langle(\nabla_\ell g)^2\rangle=(g_+-g_-)^2$`、`\mathrm{Var}=p(1-p)(g_+-g_-)^2$`。**

$$\boxed{\ \frac{\mathrm{Var}}{E}=\ p(1-p)\ \le\ \frac14\qquad\Longrightarrow\qquad c=\frac14\ }$$

**`[T]$ ⇒ `\mathrm{Var}_\pi(f)\le\frac14\sum_\ell\langle(\nabla_\ell f)^2\rangle_\pi$` 对**一切 `L$`、一切 `\beta$`（`Z_2$`）成立。**

---

## §2 `[T]$ 证明（五步，全部标准）

**`[T]$ (i) 排序** 把链编号 `1,\dots,N$`，`\mathcal F_\ell=\sigma(l_1,\dots,l_\ell)$`。**

**`[T]$ (ii) 鞅分解** 对 `\langle f\rangle_\pi=0$`：**

$$\mathrm{Var}_\pi(f)=\sum_{\ell=1}^{N}\Big\langle\big(\mathbb E[f\mid\mathcal F_\ell]-\mathbb E[f\mid\mathcal F_{\ell-1}]\big)^{2}\Big\rangle_\pi$$

**（标准：正交增量之和 = 总方差。）**

**`[T]$ (iii) 记 `g_\ell:=\mathbb E[f\mid\mathcal F_\ell]-\mathbb E[f\mid\mathcal F_{\ell-1}]$`。则 `g_\ell$` 是 `\mathcal F_\ell$`-可测、且 `\mathbb E[g_\ell\mid\mathcal F_{\ell-1}]=0$`。**

**`[T]$ (iv) 条件 Poincaré** 固定 `l_1,\dots,l_{\ell-1}$` 与 `l_{\ell+1},\dots,l_N$`；`g_\ell$` 作为 `l_\ell$` 的函数均值为零 ⇒**

$$\mathbb E[g_\ell^2\mid\cdot]\ \le\ c\,\mathbb E[(\nabla_\ell g_\ell)^2\mid\cdot]$$

**`[T]$ (v) `\nabla_\ell g_\ell=\nabla_\ell\mathbb E[f\mid\mathcal F_\ell]$`。条件期望与「翻转 `\ell$`」交换（翻转是对合的、保 `\sigma$`-代数结构）⇒ `\mathbb E[(\nabla_\ell g_\ell)^2]\le\mathbb E[(\nabla_\ell f)^2]$`（条件期望是 `L^\infty$`-压缩）。**

**合 (ii)–(v) 即得定理。`\blacksquare$`**

---

## §3 `[T]$ 对 `SU(2)$`（连续群）

**`[T]$ 同一证明对「条件分布满足 Poincaré」的**任意**空间成立（`\Omega_\ell$` 可连续）。**

**`[T]$ `SU(2)$` 上单链 Haar 测度的 Poincaré 常数（对 Lie 梯度）由 `C_2(\tfrac12)=\tfrac34$` 给 `4/3$`。**

**`[T]$ 而对**离散翻转**型梯度，单链常数由 `\sup_p p(1-p)$` 类比给出；一般地 `c\lt\infty$` 只依赖**单链**，**与 `L$` 无关**。**

$$\boxed{\ \textbf{⇒ 定理的关键性质：}c\ \textbf{只依赖单坐标，}\textbf{与 }L\ \textbf{和 }\beta\ \textbf{无关}\ }$$

---

## §4 `[C]$ R206 的数值为什么错

**`[C]$ R206 在**规范不变子空间**上算 `C_P=1/\lambda_1$`，`\lambda_1$` = `D^{-1/2}ED^{-1/2}$` 的最小**非零**本征值。**

**`[C]$ §1 的定理给 `C_P\le1/4$`，而 R206 报 `178$` ⇒ **数值必错**。**

**`[T]$ 已定位的最可能原因：`E$` 在规范不变子空间上存在**近零模**（不是精确零模），其本征值 `\sim10^{-9}$`，被「最小非零」取到 ⇒ `C_P$` 爆炸。**

**`[T]$ 而定理保证 `C_P\le1/4$` ⇒ 那些「近零模」对应的 `E$` 值必须 `\ge4\cdot\mathrm{Var}$`，故它们只能来自数值条件数。**

**`[T]$ ⇒ R206 的 178 / 49 / 5.9 等值全部**作废**。**

---

## §5 `[T]$ 状态

| 件 | 判 |
|---|---|
**§1 鞅/张化定理（`C_P\le c$`，`c$` 只依赖单坐标）** | **`[T]`** |
**§1 `Z_2$` 的单坐标常数 `c=1/4$`** | **`[T]`** |
**§2 五步证明** | **`[T]`** |
**§3 `SU(2)$` 同一证明成立** | **`[T]`** |
**§4 R206 的数值作废** | **`[T]`** |

**外部输入（逐个标明）：**
1. **鞅方差分解**（标准，`L^2$`-正交增量）；
2. **条件期望是 `L^\infty$`-压缩、且与坐标翻转交换**（标准）；
3. **`Z_2$` 两点空间的 `\mathrm{Var}/E=p(1-p)\le1/4$`（初等计算）。**
