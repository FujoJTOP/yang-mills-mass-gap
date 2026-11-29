# 分叉4-M · 第 3 轮：**自查抓到方向错：`\beta^*=-{\textstyle\frac12}\ln\tanh\beta\to0$`，不是 `\infty$`**

> goal `goal-c6bc4919` · 第 3 轮 · 2026-11-28
> 状态: `[T]`（自查更正）+ `[C]` · 前置: `FORK4M-R200`
> 若推翻某结论：**撤回**我在本轮草稿里写的「`\beta\to\infty$` ⇒ `\beta^*\to\infty$`」——**错**

---

## §1 `[T]$ 自查：`\beta^*$` 的方向

**`[T]$ 3D `Z₂$` 规范 ↔ 3D Ising：`\beta^*=-{\textstyle\frac12}\ln\tanh\beta$`。**

| `\beta$` | `\beta^*$` |
|---|---|
| 1.0 | `0.136171$` |
| 2.0 | `0.018318$` |
| 3.0 | `0.002479$` |
| 4.0 | `0.000335$` |

$$\boxed{\ \beta\to\infty\ \Longrightarrow\ \beta^*\to0\ }$$

**`[T]$ ⇒ `\beta\to\infty$`（规范弱耦合）对应**对偶 Ising 的零耦合 = 无序相**，不是零温有序相。**

**`[T]$ ⇒ `M(K)\to0$`、`\tau(K)\to0$` ⇒ `\sigma\to0$`、`m\to0$`。（与「3D `Z₂$` 全程禁闭、`\sigma\gt0$` 于有限 `\beta$`」相容。）**

---

## §2 `[C]$` 3D 的比值（幂次）

**`[C]$ 小 `K$`：`M\approx3K$`（平均场）、`\tau\approx2K$`（每个界面键 `\approx2K$`）。**

$$\frac{m}{\sqrt\sigma}\ \sim\ \frac{2\beta^*}{\sqrt{3\beta^*}}\ \sim\ \sqrt{\beta^*}\ \to\ 0$$

**`[C]$ 状态：`M\approx3K$` 与 `\tau\approx2K$` 是首阶，未证 ⇒ 只能标 `[C]$`。**

---

## §3 `[T]$ 三个模型的对比

| 模型 | `m/\sqrt\sigma$` | 原因 |
|---|---|---|
| **2D `Z₂$`** | **`\to0$**（`e^{-7\beta}$`） | `m$` 死得比 `\sqrt\sigma$` 快（`8$` vs `1$`） |
| **3D `Z₂$`** | **`\to0$`**（`\sim\sqrt{\beta^*}$`，`[C]$`） | 两者都 `\to0$`，`m$` 更慢 |
| **4D SU(2)** | **`\to3.781(23)$`** | 两者都是 `\Theta(a)$`（R181 量纲 + 外部数据） |

**`[T]$ 比值在**每个维数**都是无量纲的 ⇒ **没有量纲障碍**；2D/3D 的失败是**动力学的**（`\beta\to\infty$` 的极限不同）。**

---

## §4 `[T]$ `\mathcal C$` 的最终形式（本轮结论）

$$\boxed{\ \mathcal C:\quad \textbf{模型在 }\beta\to\infty\ \textbf{时有非平凡的连续极限，且 }m=\Theta(\Lambda a)\ }$$

**`[T]$ 2D `Z₂$`：无连续极限（自由）⇒ 失败。**
**`[T]$ 3D `Z₂$`：有连续极限（3D Ising CFT），但 `\beta\to\infty$` 落在**无序相**（`\beta^*\to0$`）⇒ `m=\Theta(a^p)$`、`p\neq1$` ⇒ 失败。**
**`[T]$ 4D SU(2)：渐近自由 ⇒ `\beta\to\infty$` 是有意义 UV 极限、`m=\Theta(a)$` ⇒ 满足。**

**`⚠️` 但 R200 已证 `(I3f)\equiv(C2)$` ⇒ `\mathcal C$` 仍是 `(C2)$` 的改写，**不是**更弱的充分条件。**

---

## §5 距离 Clay

**`[T]$（本轮净）：**

$$\boxed{\ \beta^*\to0\ (\textbf{自查更正});\quad 2D,3D\ Z_2\ \textbf{均不在类里}\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
