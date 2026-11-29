# 分叉4-P · R211（第 114 轮）：`SU(2)$` 单链常数 `c(\beta_s)\le4/3$` 的**证明缺口定位**

> goal（分叉4-P）· 第 114 轮 · 2026-11-28
> 状态: `[T]`（Dirichlet 形式的恒等式 + `c(0)$`）+ `[U]`（`\beta\gt0$` 的证明）· 前置: `FORK4P-R210`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ Dirichlet 形式的恒等式（分部积分）

**`[T]$ `\pi_\beta(dU)=Z^{-1}e^{\beta V}dU$`、`V=\mathrm{Re\,tr}(UM_1)+\mathrm{Re\,tr}(UM_2)$`。**

**`[T]$ `L_\beta=-\Delta-\beta\nabla V\cdot\nabla$` 在 `L^2(\pi_\beta)$` 上自伴，且**

$$\langle f,L_\beta g\rangle_{\pi_\beta}=\int\langle\nabla f,\nabla g\rangle\,e^{\beta V}dU$$

**（`\beta\nabla V$` 的两项精确抵消。）**

**`[T]$ ⇒ `\lambda_1(\beta)=\inf_{f\perp1}E(f,f)/\mathrm{Var}_{\pi_\beta}(f)$`、`c(\beta)=1/\lambda_1(\beta)$`。**

---

## §2 `[T]$ `\beta=0$`

**`[T]$ `\lambda_1(0)=C_2(\tfrac12)=\tfrac34$` ⇒ `c(0)=4/3$`。**

---

## §3 `[C]$ 数值（5 位，单调递减）→ 已在 R210

**`[C]$ `c(\beta_s)$`：`1.33333$`（`0$`）、`1.25013$`（`0.5$`）、`1.05416$`（`1$`）、`0.65527$`（`2$`）、`0.22465$`（`5$`）。**

**`[C]$ `\max_{[0,3]}c=4/3$` 取在 `\beta=0$`。**

---

## §4 `[U]$ 为什么 `\beta\gt0$` 的证明没走通

**`[T]$ 路线 A（酉共轭）：`U_\beta f:=fe^{\beta V/2}$` 把 `L^2(\pi_\beta)$` 送到 `L^2(dU)$`。但**

$$\big\|\nabla(e^{\beta V/2}f)\big\|^2=\|e^{\beta V/2}\nabla f\|^2+\beta\langle e^{\beta V}\nabla f\cdot\nabla V,f\rangle+\tfrac{\beta^2}{4}\|e^{\beta V/2}\nabla V\,f\|^2$$

**`[T]$ ⇒ `E(f,f)$` 与 `\|\nabla(e^{\beta V/2}f)\|^2$` 之间**没有**单向不等式 ⇒ 此路不通。**

**`[T]$ 路线 B（Bakry–Émery）：需 `\mathrm{Ric}+\beta\,\mathrm{Hess}\,V\ge\lambda\gt0$` **全局**成立。**

**`[T]$ 而 `V=\mathrm{Re\,tr}(UM_1)+\mathrm{Re\,tr}(UM_2)$` 在 `U$` 远离最小值时 `\mathrm{Hess}\,V$` 为负 ⇒ **全局失效**。**

**`[T]$ 失败区域上 `e^{\beta V}$` 指数小 ⇒ 需要一个**局部化的 BE**（截断 + 权重补偿），本轮未完成。**

**`[T]$ 路线 C（Holley–Stroock 单调性）：需 `V$` 在 `SU(2)$` 上**凹**。`\mathrm{Re\,tr}\,U=2\cos(\theta/2)$` 只在 `\theta\lt\pi$` 附近凹、**全局不凹** ⇒ 失效。**

---

## §5 `[T]$ 状态

| 件 | 判 |
|---|---|
**§1 `E(f,g)=\int\langle\nabla f,\nabla g\rangle d\pi_\beta$`** | **`[T]`** |
**§2 `c(0)=4/3$`** | **`[T]`** |
**§3 `c(\beta)\le4/3$`（数值）** | **`[C]`** |
**§4 三条路线的失败原因** | **`[T]`** |
**§4 `\beta\gt0$` 的证明** | **`[U]`** |

---

## §6 下一手

**`[T]$ 局部化 BE：把 `SU(2)$` 分成 `\{V\ge V_0\}$`（凹区）与其余（`e^{\beta V}$` 小）。**

**`[T]$ 在凹区用 BE（`\mathrm{Hess}\,V\le0$` 但 `-V$` 的 `\mathrm{Hess}\ge0$` ⇒ 需 `V$` 的下界）；在余区用 `\mathrm{Var}$` 的指数小下界。**

**`[T]$ 或换路线：直接算 `\lambda_1(\beta)$` 的**精确下界**来自 `SU(2)$` 的 Peter–Weyl（`\chi_j$` 基已给出 5 位数值）。**
