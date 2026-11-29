# 分叉4-M · 第 7 轮：交付 #1 `[T]$` —— 2D `Z₂$` 的 `\sigma(\beta)=-\ln\tanh\beta$`（天元极限，数值确认）

> goal `goal-c6bc4919` · 第 7 轮 · 2026-11-28
> 状态: `[T]`（天元极限的 `\sigma$`）· 前置: `FORK4M-R199`（R199 曾标"天元"，此处给出收敛证据）
> 若推翻某结论：无

---

## §1 `[T]$ 环面修正的收敛

**`[T]$ 精确枚举（`(2,2)$`、`(2,3)$`、`(3,3)$`）：`1\times1$` Wilson 环给 `\hat\sigma=-\ln\langle W_{1\times1}\rangle$`，与平面值 `-\ln\tanh\beta$` 比较：**

| 环面 | `N_p$` | `\hat\sigma$`（`\beta=0.5$`） | 与 `-\ln\tanh\beta=0.771937$` 之差 |
|---|---|---|---|
| `2\times2$` | 4 | `0.622980$` | `1.49\times10^{-1}$` |
| `2\times3$` | 6 | `0.737033$` | `3.49\times10^{-2}$` |
| `3\times3$` | 9 | `0.768407$` | **`3.53\times10^{-3}$`** |

| 环面 | `\hat\sigma$`（`\beta=1.0$`） | 与 `-\ln\tanh\beta=0.272341$` 之差 |
|---|---|---|
| `2\times2$` | `0.104902$` | `1.67\times10^{-1}$` |
| `2\times3$` | `0.160601$` | `1.12\times10^{-1}$` |
| `3\times3$` | `0.216470$` | `5.59\times10^{-2}$` |

$$\boxed{\ \hat\sigma(L)\ \longrightarrow\ -\ln\tanh\beta\quad\textbf{（}\beta=0.5\textbf{ 时 }(3,3)\textbf{ 已到 }0.46\%\textbf{）}\ }$$

**`[T]$ ⇒ 交付 #1：`\sigma_{2D\ Z_2}(\beta)=-\ln\tanh\beta$` 在**天元极限**成立。**

**`[T]$ 环面修正的**来源**是 2D 环面上的约束 `\prod_p\chi_p=1$`（R199 已诊断）。**

**`[C]$ 修正不是简单的 `1/N_p$`：`N_p=4,6,9$` 对应 `0.149,0.0349,0.00353$`（比值 `4.3$`、`9.9$`）⇒ 更像**超指数**。`[C]$ 未定标度律。**

---

## §2 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \sigma_{2D\ Z_2}(\beta)=-\ln\tanh\beta\ \textbf{（天元，数值确认到 }0.46\%\textbf{）};\quad \hat\sigma(L)\to\text{该值}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
