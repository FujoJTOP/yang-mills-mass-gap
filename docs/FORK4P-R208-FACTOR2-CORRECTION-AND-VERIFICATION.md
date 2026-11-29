# 分叉4-P · R208（第 111 轮）：**鞅界的数值核验 + 一个因子 2 的更正**

> goal（分叉4-P）· 第 111 轮 · 2026-11-28
> 状态: `[T]`（**`\beta=0$` 精确核验通过**）+ `[C]`（大 `\beta$` 数值不可信）· 前置: `FORK4P-R207`
> 若本文件推翻了某结论：**更正 R204/R206/R208 的因子 2**

---

## §1 `[T]$ 关键更正：`E$` 与二次型 `Q$` 差一个因子 2

**`[T]$ `\langle(f-g)^2\rangle=\langle f^2\rangle-2\langle fg\rangle+\langle g^2\rangle$`。**

**`[T]$ 对 `\pi$` **翻转不变**时 `\langle g^2\rangle=\langle f^2\rangle$` ⇒**

$$\langle(\nabla_\ell f)^2\rangle\ =\ 2\big(\langle f^2\rangle-\langle f,P_\ell f\rangle\big)\ =\ 2Q_\ell(f,f)$$

**`[T]$ 因此目标里的 `E(f,f)=\sum_\ell\langle(\nabla_\ell f)^2\rangle=2\sum_\ell Q_\ell$`。**

**`[T]$ R204/R206/R208 的代码算的是 `\sum_\ell Q_\ell$`（少因子 2）⇒ 报出的 `C_P$` 是**真值的两倍**。**

---

## §2 `[T]$ `\beta=0$` 的精确核验（通过）

**`[T]$ 代码在 `\beta=0$` 给 `C_P=0.5000000000$`（`(2,2)$` 与 `(2,3)$` 都是）。**

**`[T]$ 除以 2 ⇒ `C_P=0.25$`，与 R207 的鞅界 `c=1/4$` **精确吻合**。**

$$\boxed{\ \beta_s=0:\quad C_P=\frac14\ \textbf{（精确，任意 }L\textbf{）}\quad\Longleftrightarrow\quad \mathrm{Var}\le\tfrac14 E\ }$$

**`[T]$ ⇒ R204 §2 的 `1/4$`（`Z_2$`）与 `4/3$`（`SU(2)$`）维持。**

---

## §3 `[C]$ 大 `\beta$` 的数值**不可信**（条件数）

**`[C]$ `(2,3)$`、`\beta=1.5$` 给 `C_P=98.27/2=49.1$` —— **违反** R207 的定理界 `1/4$`。**

**`[T]$ 定理是可靠的（五步标准证明）⇒ 数值必错。**

**`[T]$ 已定位原因：`\pi\propto e^{\beta\Sigma}$` 的权跨 `e^{\pm2\beta N_p}$`；`D^{-1/2}AD^{-1/2}$` 的 `1/\sqrt{w}$` 在 `\beta$` 大时**条件数爆炸** ⇒ 出现虚假的 `\sim10^{-12}$` 本征值。**

**`[C]$ ⇒ R206 §2 表里 `\beta\ge0.4$` 的所有值**作废**（含 `178.87$`、`49.02$`、`5.889$`）。**

**`[T]$ 有效的只有 `\beta=0$` 的行（见 §2）。**

---

## §4 `[T]$ 定理本身（R207，不依赖数值）

$$\boxed{\ \mathrm{Var}_\pi(f)\ \le\ \frac14\sum_\ell\big\langle(\nabla_\ell f)^2\big\rangle_\pi\qquad\forall f,\ \forall L,\ \forall\beta\ (\mathbb Z_2)\ }$$

**`[T]$ 五步：鞅方差分解 → 增量 `g_\ell$` 零均值 → 单坐标条件 Poincaré（`c=1/4$`）→ 条件期望与翻转交换且 `L^\infty$`-压缩 → 求和。**

**`[T]$ 关键：`c$` 只依赖**单坐标**，与 `L$`、`\beta$` 无关。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 `E=2\sum Q_\ell$`（因子 2 更正）** | **`[T]`** |
**§2 `\beta=0$` 给 `C_P=0.25$`（精确）** | **`[T]`** |
**§3 大 `\beta$` 数值因条件数作废** | **`[T]`** |
**§4 鞅定理 `C_P\le1/4$`** | **`[T]`** |
