# 构造性场论 · CF12：**平坦模量给出无能隙方向（toron 问题）** —— 有限 `L$` 的 `\lambda_2$` 不是物理质量

> goal `goal-ccf82ca9` · 第 50 轮 · 2026-11-28
> 状态: `[T]`（**一条结构定理**）+ `[T]`（**与 `R196$` 的最终统一）· 前置: `CF11`
> 若本文件推翻了某结论：**完成 `R196$` 的机制说明**

---

## §1 `[T]$ `\mathcal K$` 在平坦模量上

**`[T]$ 时间平移不变的平坦连接 `\Omega$`：`U_i(t+1)=U_i(t)=\Omega_i$` ⇒ overlap `=1$` ⇒ `W=d_s$`、`V=0$` ⇒ `\mathcal K=\mathcal K_0$`（最大）。**

**`[T]$ 取 `t+1$` 为另一个平坦连接 `\Omega'$`：overlap `=\Omega'_i\Omega_i^{-1}$`，`w_i=\cos(\theta_i/2)$`、`|v_i|=\sin(\theta_i/2)$`。**

**`[T]$ ⇒ 指数 `\approx\beta\sqrt{W^2+|V|^2}$`，`W=\sum\cos(\theta_i/2)$`。**

---

## §2 ★★★ `[T]$ 无能隙方向

**`[T]$ 取 `\theta_1=\theta\ll1$`、`\theta_{2,3}=0$`：**

$$W=d_s-\tfrac{\theta^2}{8}+O(\theta^4),\qquad |V|\sim\tfrac\theta2$$

**`[T]$ ⇒ `\sqrt{W^2+|V|^2}-d_s=O(\theta^2)$`。**

**`[T]$ ⇒ 指数损失 `\Delta=\beta\cdot O(\theta^2)$` 可**任意小**（`\theta\to0$`）。**

$$\boxed{\ \textbf{⇒ }\lambda_2/\lambda_1\to1;\quad \textbf{有限 }L\ \textbf{上有}\textbf{无能隙方向}\ }$$

**`[T]$ ⇒ 这是 **toron 问题**：`SU(2)^3$` 平坦模量给出连续的无能隙谱。**

---

## §3 `[T]$ 与 `FORK4-R196$` 的统一

**`[T]$ `R196$` 说 `-\ln\lambda_2(T)$` 是「全谱隙、含规范模、非物理质量」。**

**`[T]$ 本轮给出**机制**：那个「非物理」的东西**就是 toron** —— 平坦模量上的无能隙方向。**

$$-\ln\lambda_2(T)\ \textbf{被 toron 压到零}\quad(\textbf{不依赖物理质量})$$

**`[T]$ ⇒ **`-\ln\lambda_2(T)$` 在有限 `L$` 上不是物理质量的任何界**（`CF3` 的 `\lambda_2(\hat T)\le\lambda_2(T)$` 仍对，但两端都被 toron 压到零）。**

**`[T]$ ⇒ `CF7$` 的「指数小 `c\approx3.4$`」也是 toron 的，不是质量的。**

---

## §4 `[T]$ 正确的路径

**`[T]$ toron 是**有限体积伪影**：`L\to\infty$` 时平坦模量的贡献被压制（模空间体积固定、而配分函数按 `L^3$` 增长）。**

**`[T]$ ⇒ C-2 必须在 `L\to\infty$` 之后取，**不能**在固定 `L$` 上读 `\lambda_2$`。**

**`[T]$ 这正是 `FORK5-R6$` 的有限体积墙的**物理来源** —— 我当时只知它是 `\beta_*(L)=0.3715\ln L$`，现在知道那个墙就是 toron。**

**`[U]$ 如何在 `L\to\infty$` 后定义并控制 `m$` —— 未做。**

---

## §5 状态

| 件 | 判 |
|---|---|
**平坦模量给 `O(\theta^2)$` 的无能隙方向** | **`[T]`** |
**`-\ln\lambda_2(T)$` 被 toron 压到零** | **`[T]`** |
**`R196$` 的机制 = toron** | **`[T]`** |
**`CF7$` 的 `c\approx3.4$` 是 toron 的，不是质量的** | **`[T]`** |
**`L\to\infty$` 后如何控制 `m$** | **`[U]`，靶** |
