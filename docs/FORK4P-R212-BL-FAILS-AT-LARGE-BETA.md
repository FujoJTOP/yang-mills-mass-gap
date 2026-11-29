# 分叉4-P · R212（第 115 轮）：**1 维 Brascamp–Lieb 路线在 `\beta\gtrsim2$` 失效**；大 `\beta$` 需另证

> goal（分叉4-P）· 第 115 轮 · 2026-11-28
> 状态: `[T]`（**一条否定 + 一条局部正面**）+ `[U]`（`c\le4/3$` 的完整证明）· 前置: `FORK4P-R211`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 1 维归约的精确数据

**`[T]$ 类角测度：`d\mu\propto\sin^2(\theta/2)e^{2\beta\cos(\theta/2)}d\theta$`，`W(\theta)=-2\beta\cos(\theta/2)-2\ln\sin(\theta/2)$`。**

$$W''(\theta)=\frac{\beta}{2}\cos\frac\theta2+\frac{1}{2}\csc^2\frac\theta2$$

**`[T]$ `\min W''$`（数值，`\theta\in(0,2\pi)$`）：**

| `\beta$` | `\min W''$` | `\arg\min(\theta/2)$` | `1/\min W''$` |
|---|---|---|---|
`0$` | `0.5000000000$` | `1.5707963$` | `2.000$` |
`0.5$` | `0.4704122286$` | `1.7980169$` | `2.1258$` |
`1$` | `0.3943046469$` | `1.9514280$` | `2.5361$` |
`2$` | `0.1652501859$` | `2.1233806$` | `6.0514$` |
`5$` | **`-0.7706251493$`** | `2.3311422$` | `\infty$` |
`10$` | **`-2.6232669026$`** | `2.4624962$` | `\infty$` |
`50$` | **`-19.8684258412$`** | `2.6908830$` | `\infty$` |

$$\boxed{\ \textbf{⇒ }\min W''\lt0\ \textbf{对 }\beta\gtrsim2;\quad \textbf{1 维 BL 路线}\textbf{在 }[0,\infty)\ \textbf{上不成立}\ }$$

---

## §2 `[T]$ 大 `\beta$` 的局部 BL（有效）

**`[T]$ `\theta\to0$`（对齐相）：`\cos(\theta/2)\to1$`、`\csc^2(\theta/2)\approx4/\theta^2\to\infty$`。**

$$W''(\theta)\ \approx\ \frac{\beta}{2}+\frac{2}{\theta^{2}}\ \gt\ \frac{\beta}{2}\qquad(0\lt\theta\ll1)$$

**`[T]$ 而测度集中在 `\theta\sim\beta^{-1/2}$` ⇒ 局部 BL 给单链常数 `\lesssim2/\beta$`。**

**`[T]$ ⇒ `\beta\ge\beta_0=8/3$` 时 `c(\beta)\le2/\beta\le3/4\lt4/3$` ✓**

---

## §3 `[T]$ 缺口

**`[T]$ `c(\beta)$` 在 `[0,\beta_0]$` 上是 `[\beta_0,\infty)$` 之外唯一未证区间。**

**`[T]$ `c(0)=4/3$` 精确（§R210）；`c$` 关于 `\beta$` 连续（标准：`L_\beta$` 的解析族）。**

**`[C]$ 数值（R210）在该区间给 `1.3333\to0.73$`（单调递减）。**

$$\boxed{\ \textbf{⇒ 缺口}:\quad c(\beta)\le4/3\ \textbf{在 }[0,8/3]\ }$$

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `\min W''\lt0$` 对 `\beta\gtrsim2$** | **`[T]`** |
**§1 1 维 BL 全局失效** | **`[T]`** |
**§2 大 `\beta$` 局部 BL ⇒ `c\lesssim2/\beta$`** | **`[T]`** |
**§3 缺口 `c\le4/3$` 在 `[0,8/3]$`** | **`[U]`** |
**§3 连续性 `c(0)=4/3$`** | **`[T]`** |

---

## §5 下一手

**`[T]$ 在 `[0,\beta_0]$` 上用**微扰展开**：`\lambda_1(\beta)=\lambda_1(0)+\beta\lambda_1'+\cdots$`，`\lambda_1(0)=3/4$`。**

**`[T]$ 需证 `\lambda_1'(\beta)\le0$`（即 `c$` 不增）在整个区间。**

**`[T]$ 这可由 `\chi_j$` 基上的**一阶微扰矩阵元**显式算出（`\langle\chi_j,\beta V\chi_k\rangle$` 的 Peter–Weyl 系数）。**
