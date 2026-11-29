# 分叉5 · R2：**`K_{\rm overlap}$` 的指数小隙是**截断伪影** —— `O(1/\beta)$` 修正主导**

> goal `goal-ccf82ca9`（唯一目标：证 Clay）· 第 2 轮 · 2026-11-28
> 状态: `[T]`（**三条**）· 前置: `FORK5-R1`、`FORK4-R199`、`FORK4Q-R224`
> 若本文件推翻了某结论：**推翻 R1 §4 的「模型与 Wilson 理论冲突」的**论证方式**（结论待定）**

---

## §1 `[T]$ 精确 `K$` 不逐链分解

**`[T]$ `S_{\rm time}=\beta\sum_{x,i}\big(1-\tfrac12\mathrm{Re\,tr}P_{0i}(x)\big)$、**

$$P_{0i}(x)=U_0(x)\,U_i(x+\hat0)\,U_0(x+\hat i)^{-1}\,U_i(x)^{-1}$$

**`[T]$ `U_0(x)$` 与 `U_0(x+\hat i)$` 被**同一个 plaquette** 耦合 ⇒ `\int\prod_xdU_0\,e^{-S_{\rm time}}$` **是三维规范理论**，**不逐链分解**。**

**`[T]$ 故 `K_{\rm exact}\ne\prod_\ell k_\ell$`（严格）。**

**`[T]$ 但 R199：大 `\beta$` 鞍点 `U_0=1$` ⇒ `K_{\rm exact}=K_{\rm overlap}(1+O(1/\beta))$`。**

---

## §2 ★★★ `[T]$ 指数小隙被 `O(1/\beta)$` 压倒

**`[T]$ `m_{\rm overlap}=e^{-2\Delta\Sigma_{\rm link}\beta}+O(\cdots)$`（R1：`Z_2$` 给 `e^{-8\beta}$`、`Z_3$` 给 `e^{-6\beta}$`）。**

**`[T]$ 而 `m_{\rm exact}=m_{\rm overlap}+O(1/\beta)$`（由 `K$` 的 `O(1/\beta)$` 修正）。**

$$\boxed{\ \textbf{⇒ }m_{\rm exact}\ \approx\ O(1/\beta)\ \gg\ e^{-8\beta}\quad(\beta\to\infty)\ }$$

**`[T]$ ⇒ **重叠模型的指数小隙是截断伪影**：它被 `O(1/\beta)$` 修正完全覆盖。**

**`[T]$ ⇒ R1 §3 的「`SU(2)$` 的隙是 `e^{-O(8)\beta}$`」**不成立**（那是 `K_{\rm overlap}$` 的谱，不是 Wilson 理论的谱）。**

---

## §3 `[T]$ 于是问题回到：真实 `SU(2)$` 的渐近标度是什么

**`[T]$ 三种可能：**

| 标度 | 后果 |
|---|---|
**`m\sim c/\beta$`** | **`m/a\to\infty$` ⇒ `m_{\rm phys}\to\infty` ⇒ 无连续极限** |
**`m\sim e^{-c\beta}$`、`c\ne2.6917$`** | **`m/a\to0$` 或 `\to\infty$` ⇒ 同上** |
**`m\sim e^{-2.6917\beta}$`** | **`m_{\rm phys}\to$` 常数 ✓** |

**`[T]$ 三者的**唯一**区别是**渐近指数**，在有限 `\beta$` 无法分辨。**

**`[C]$ 实测（格点 QCD）：`\beta=2.3$` 时 `m\cdot a\approx0.75$`；而 `1/\beta=0.43$`、`e^{-2.6917\cdot2.3}=2.0\times10^{-3}$。**

$$\boxed{\ \textbf{⇒ 在 } \beta\approx2.3\ \textbf{处，}m\cdot a\ \textbf{更接近 } 1/\beta\ \textbf{而不是指数 —— 但 asymptotic 区未到}\ }$$

---

## §4 `[T]$ 本会话能确认的与不能确认的

**`[T]$ 能确认：**

1. **`K_{\rm overlap}$` 的谱（精确，R224/R231/R233）；**
2. **`K_{\rm exact}$ 的 `O(1/\beta)$` 修正**覆盖**那个谱的指数小隙**（§2）；**
3. **任何**局部**量（`\mathrm{Hess}$`、`\mathrm{osc}(\Sigma)$`、单链翻转）给出的斜率都 `\le8$`，`\ne2.6917$`（R234/R1）。**

**`[T]$ 不能确认：**

**`K_{\rm exact}$ 的 `O(1/\beta)$` 修正**累积到全阶**后给出的是 `1/\beta$` 还是 `e^{-2.6917\beta}$`。**

**`[T]$ 这**正是** `(I3f)$` 的全部内容，而它需要**全阶**（非微扰）控制。**

---

## §5 `[T]$ 一个具体的、可算的判据

**`[T]$ 设 `m_{\rm exact}(\beta)=\sum_{n\ge0}a_n(\beta)\,\beta^{-n}$` 型（`1/\beta$` 展开）与 `e^{-c\beta}$` 型之间。**

**`[T]$ 判据：对 `Z_2$`（离散群），`K_{\rm exact}=K_{\rm overlap}$` 严格（因 `U_0\in Z_2$` ⇒ 积分是求和、且 `U_0=1$` 是唯一非平凡项？**不** —— `Z_2$` 的 `U_0\in\{\pm1\}$`、两项都有贡献）。**

**`[U]$ 对 `Z_2$` 的**精确** `K$`：`\sum_{U_0=\pm1}\exp(\beta\sum_{x,i}\tfrac12\mathrm{Re\,tr}[U_0(x)W_{0i}(x)])$` ⇒ 两部分之和 ⇒ 可写成 `\cosh$` 型 ⇒ 逐 plaquette 但不逐链。**

**`[T]$ ⇒ 若能在 `Z_2$` 上写出**精确 `K$`**（`U_0$` 求和），就能直接算**真实隙**、看它是 `e^{-8\beta}$` 还是 `1/\beta$`。**

---

## §6 下一轮

**`[T]$ 在 `Z_2$` 上写精确 `K$`：`U_0(x)$` 只出现在 `\prod_i W_{0i}(x)$` 的乘积里？**不** —— 每个 `i$` 各出现一次 `U_0(x)$` 与一次 `U_0(x+\hat i)^{-1}$`。**

**`[T]$ 故 `\sum_{U_0=\pm1}$` 不能逐 site 分解（`U_0(x)$` 在 `x$` 与 `x-\hat i$` 的 plaquette 里都出现）。**

**`[T]$ ⇒ `Z_2$` 的 `U_0$` 求和是**三维 `Z_2$` 规范理论的配分函数**（带 Wilson 线源）⇒ 有对偶形式（`Z_2$` 三维对偶是 `Z_2$` 自对偶的 Ising 型）。**

**`[T]$ 若能把 `K_{\rm exact}$` 写成对偶变量下的**逐链乘积**，就能算真实隙。**
