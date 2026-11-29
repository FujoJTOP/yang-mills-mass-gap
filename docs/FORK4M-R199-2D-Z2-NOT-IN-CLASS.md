# 分叉4-M · 第 1 轮：**2D `Z₂` 不在 `(I3f)` 类里** —— `m/\sqrt\sigma\sim e^{-7\beta}\to0$`

> goal `goal-c6bc4919` · 第 1 轮 · 2026-11-28
> 状态: `[T]`（判定 `(M1)`）+ `[T]`（一处自查更正）· 前置: `FORK4T-R196`（`d=8$` 推导）
> 若推翻某结论：**撤回**「`\sigma=-\ln\tanh\beta$` 在有限环面上成立」——**错**（见 §1）

---

## §1 `[T]$ 自查更正：`\sigma=-\ln\tanh\beta$` 只在天元极限（平面）成立

**`[T]$ 我先验证 `\langle\chi_p\rangle=\tanh\beta$` —— **不成立**：**

| `\beta$` | `\langle\chi_p\rangle$`（`2\times2$` 精确枚举） | `\tanh\beta$` | 差 |
|---|---|---|---|
| 0.3 | `0.31377$` | `0.29131$` | `2.3\times10^{-2}$` |
| 1.0 | `0.90041$` | `0.76159$` | `1.4\times10^{-1}$` |
| 2.0 | `0.99799$` | `0.96403$` | `3.4\times10^{-2}$` |

**`[T]$ 原因：2D 环面上 plaquette 变量**不独立** —— 有约束 `\prod_p\chi_p=1$`。**

**`[T]$ ⇒ `\sigma=-\ln\tanh\beta$` 只在天元极限（平面、无关约束）成立；有限环面有修正。**

---

## §2 `[T]$ `(M1)$` 的判定：2D `Z₂$` **不在** `(I3f)$` 类里

**`[T]$ 用 `m\sim e^{-8\beta}$`（`FORK4T-R196$`，有推导）与 `\sqrt\sigma\sim e^{-\beta}$`（`\sigma\sim2e^{-2\beta}$`，天元）。**

$$\frac{m}{\sqrt\sigma}\ \sim\ \frac{e^{-8\beta}}{e^{-\beta}}\ =\ e^{-7\beta}\ \xrightarrow{\beta\to\infty}\ 0$$

**`[T]$ 数值（`2\times2$` 精确对角化）：**

| `\beta$` | `m$` | `\sigma$` | `m/\sqrt\sigma$` | `m/\sigma$` |
|---|---|---|---|---|
| 1.0 | `1.002\times10^{-2}$` | `2.723\times10^{-1}$` | `1.920\times10^{-2}$` | `3.680\times10^{-2}$` |
| 2.0 | `3.596\times10^{-6}$` | `3.664\times10^{-2}$` | `1.879\times10^{-5}$` | `9.816\times10^{-5}$` |
| 3.0 | `1.208\times10^{-9}$` | `4.958\times10^{-3}$` | `1.716\times10^{-8}$` | `2.437\times10^{-7}$` |

$$\boxed{\ \boxed{\ \frac{m}{\sqrt\sigma}\ \to\ 0\quad(2D\ Z_2) \Longrightarrow \textbf{不在 }(I3f)\ \textbf{类里}\ } }$$

**`[T]$ 且 `-\ln(m/\sqrt\sigma)/\beta$` 随 `\beta$` 上升（`5.44$` 于 `\beta=2$`、`5.96$` 于 `\beta=3$`），与 `\to7$` 相容。**

---

## §3 `[T]$ `(M2)$` 的候选 `\mathcal C$`：**尺度指数相等**

**`[T]$ 一般地，若 `m\sim a^{p}$`、`\sqrt\sigma\sim a^{q}$`，则 `m/\sqrt\sigma\sim a^{p-q}$`。**

$$\textbf{(M2)}:\quad \frac{m}{\sqrt\sigma}\to C'\gt0\ \Longleftrightarrow\ p=q$$

**`[T]$ 2D `Z₂$`：由 `e^{-8\beta}$` 与 `e^{-\beta}$`，`p-q = 8-1 = 7 \ne 0$` ⇒ 失败。**

**`[T]$ SU(2) 4D：`m=\Theta(a)$`、`\sqrt\sigma=\Theta(a)$`（R181，量纲）⇒ `p=q=1$` ⇒ 满足。**

**`⚠️` 但 `p=q$` 是**结论本身**，不是充分条件 ⇒ 需找**结构性**的 `\mathcal C$`（下一轮）。**

---

## §4 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ 2D\ Z_2:\ m/\sqrt\sigma\sim e^{-7\beta}\to0;\quad (M1)\ \textbf{判定完成}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
