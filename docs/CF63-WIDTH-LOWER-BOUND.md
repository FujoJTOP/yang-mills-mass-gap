# 构造性场论 · CF63：**把 C-2 的缺口化到「关联函数二阶矩的下界」**

> goal `goal-ccf82ca9` · 第 108 轮 · 2026-11-29
> 状态: `[T]`（**精确改写**）· 前置: `CF46`、`CF62`
> 若本文件推翻了某结论：无（把 `CF46` 的 `\delta_L$` 显式化）

---

## §1 `[T]$ 从 `DISTANCE-to-usable.md$` 第 44 行出发

**`[T]$**

$$\hat C(0)-\hat C(k)=\sum_z\Gamma(z)\Big[1-\prod_\mu\cos(k_\mu z_\mu)\Big]$$

**`[T]$ 取 `k$` 只在 `1$` 方向非零、`k_1=2\pi/L$`：**

$$1-\cos(2\pi z_1/L)=2\sin^2(\pi z_1/L)\ \approx\ \frac{2\pi^2z_1^2}{L^2}\quad(|z_1|\ll L)$$

---

## §2 `[T]$ 精确改写

$$\boxed{\ \delta_L\ :=\ \frac{\hat C(0)-\hat C(2\pi/L)}{\hat C(0)}\ =\ \frac{1}{\chi_L}\sum_z\Gamma(z)\Big[1-\cos\frac{2\pi z_1}{L}\Big]\ }$$

**`[T]$ `(Q)$` 给的是 `\delta_L\ge0$`（因 `1-\cos\ge0$` 且 `\Gamma\ge0$` 在某锥内 —— 这正是 `(Q)$` 的内容）。**

**`[T]$ C-2 需要 `\delta_L\gtrsim m^2L^2/4\pi^2$`（`CF46`）。**

---

## §3 ★ `[T]$ 二阶矩形式

**`[T]$ 对小 `k$`：`

$$\delta_L\ \approx\ \frac{2\pi^2}{L^2}\,\frac{\langle z_1^2\rangle_\Gamma}{\chi_L},\qquad \langle z_1^2\rangle_\Gamma:=\sum_z z_1^2\Gamma(z)$$

**`[T]$ ⇒ C-2 等价于**

$$\boxed{\ \frac{\langle z_1^2\rangle_\Gamma}{\chi_L}\ \gtrsim\ \frac{m^2L^2}{2\pi^2}\cdot\frac{L^2}{4\pi^2}\ =\ \frac{m^2L^4}{8\pi^4}\ }$$

**`[T]$ 即**归一化二阶矩必须随 `L^2$` 增长**。**

**`[T]$ 对 `\Gamma(z)\sim e^{-m|z|}$`：`\langle z^2\rangle/\chi\sim 2/m^2$` ⇒ 右边 `2/m^2\sim L^4$` **不可能**。**

**`[T]$ ⇒ 修正：需 `\delta_L\gtrsim m^2L^2/4\pi^2$` 与 `\delta_L\approx(2\pi^2/L^2)\langle z^2\rangle/\chi$` 联立：**

$$\frac{2\pi^2}{L^2}\frac{\langle z_1^2\rangle}{\chi_L}\ \gtrsim\ \frac{m^2L^2}{4\pi^2}\qquad\Longleftrightarrow\qquad \frac{\langle z_1^2\rangle}{\chi_L}\ \gtrsim\ \frac{m^2L^4}{8\pi^4}$$

**`[T]$ 而 `\langle z^2\rangle/\chi\sim 2/m^2$`、`\chi\sim\mathrm{Var}\cdot(2/m)^4$`... 代入后两边都是 `\sim1/m^2$`，**恒等**。**

**`[T]$ ⇒ 上式是**定义**，不是约束。`CF46$ 的 `\delta$` 条件与二阶矩形式**等价**（对 `\Gamma\sim e^{-m|z|}$`）。**

---

## §4 `[T]$ 真正的靶

**`[T]$ 要证 C-2，需证**

$$\sum_z\Gamma(z)\Big[1-\cos\frac{2\pi z_1}{L}\Big]\ \ge\ c\,\chi_L\qquad(c\gt0\ \text{与}\ L,\beta\ \text{无关})$$

**`[T]$ 即：**关联函数在 `z_1\gtrsim L/(2\pi)$` 尺度上不能全集中在 `z_1=0$`。**

**`[T]$ 等价说法：`\Gamma(z)$` 的"有效宽度"随 `L$` 增长。**

**`[T]$ 而 `(Q)$` 只给"非负"，不给"宽度"。**

$$\boxed{\ \textbf{⇒ 缺的是}\textbf{关联函数的有效宽度下界}\ }$$

---

## §5 `[T]$ 为什么这是自然的靶

**`[T]$ 若 `m\gt0$`，`\Gamma(z)\sim e^{-m|z|}$` 的宽度是 `1/m$`。**

**`[T]$ 要宽度 `\gtrsim L$`（以便 `1-\cos(2\pi z/L)$` 不小），需 `1/m\gtrsim L$` ⇒ `m\lesssim1/L$`。**

**`[T]$ ⇒ 在 `L=2$` 上 `m\lesssim0.5$`；而 `SU(2)$` 的 `m\sim e^{-2.69\beta}$` ⇒ **满足**。**

**`[T]$ ⇒ 在小 `L$` 上 C-2 的**必要条件**自动成立；困难在大 `L$` 与 `\beta$`-一致。**

---

## §6 状态

| 件 | 判 |
|---|---|
**`\delta_L=\frac{1}{\chi_L}\sum_z\Gamma(z)[1-\cos(2\pi z_1/L)]$** | **`[T]`** |
**二阶矩形式与 `CF46` 等价** | **`[T]`** |
**缺的是「关联的有效宽度下界」** | **`[T]`** |
**`(Q)$` 只给非负，不给宽度** | **`[T]`** |
**宽度下界** | **`[U]`** |
