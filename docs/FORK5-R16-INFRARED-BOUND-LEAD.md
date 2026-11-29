# 分叉5 · R16：**新线索** —— 本项目已有的 `\chi_L\le1$`（`[T]$，第 312 轮）可能直接给质量隙

> goal `goal-ccf82ca9` · 第 21 轮 · 2026-11-28
> 状态: `[U]`（**待核的连接**）· 前置: `FORK5-R15`、`docs/THEOREM-machine-closed.md`、`CLAUDE.md` §5.0
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 已有的结果（不是本会话的）

**`[T]$ `CLAUDE.md` §5.0（第 312 轮，机器已闭合）：**

$$\|\Gamma_L\|_{2\to2}\ =\ \chi_L\ \le\ 1\qquad\forall L\ge2,\ \forall\beta\gt0$$

**`[T]$ 链条：HS 恒等式 → `\|d\|^2\le24$` → `T_\beta\ge0$`（character expansion）→ `B_\kappa^*=B_{-\kappa}$` → `W_\mu(n;\kappa)\ge0$` → **(Q) 全四维动量 `\hat C(k)\le\hat C(0)$`** → `\|\Gamma_L\|_{2\to2}=\hat C(0)=\chi_L$` → **求和规则 `\int_0^\infty\chi_L\,d\beta=1$ ⇒ `\chi_L\le1$`。**

**`[T]$ **无 `\beta$` 阈值** —— 这是它与此前八条路线（`\beta_*=0.05\ldots2.245$`）的本质区别。**

---

## §2 `[U]$ 新线索：红外界

**`[T]$ 经典结果（Fröhlich–Simon–Spencer 1976；Osterwalder–Seiler 1978）：对反射正的格点规范理论，**

$$\text{质量隙}\ m\ \ge\ \frac{1}{c\,\chi}\quad\text{或}\quad m\ \ge\ \frac{1}{c\sqrt{\chi}}$$

**（形式依模型而变；`\chi$` 是某个关联函数的求和。）**

**`[U]$ 若 `\chi_L\le1$` 中的 `\chi_L$` **正是**红外界里那个 `\chi$`，则**

$$m\ \ge\ \frac{1}{c}\ \gt\ 0\qquad\Longrightarrow\qquad \textbf{质量隙}$$

**`[U]$ 若成立 ⇒ **这就是 Clay**（在格点上，`L$`-一致、无 `\beta$` 阈值）。**

---

## §3 `[T]$ 必须先排除的三个可能（否则是假的）

**`[T]$ (a) **`\chi_L$` 是哪个量**：§5.0 说 `\|\Gamma_L\|_{2\to2}=\hat C(0)=\chi_L$`。`\Gamma_L$` 是"易感率层"（§1.07 的表把它列为"非隙层"）。⇒ 若 `\chi_L$` 是易感率、不是 plaquette 关联求和，则连接不成立。**

**`[T]$ (b) **`\chi_L\le1$` 是否平凡**：求和规则 `\int_0^\infty\chi_Ld\beta=1$` 若是因为 `\chi_L$` 归一化成一个概率密度，则 `\chi_L\le1$` 是**归一化的副产品**，不含谱信息。**

**`[T]$ (c) **红外界的适用性**：FSS/Osterwalder–Seiler 的红外界需要：反射正性、`\beta$`-一致的质量上界、以及 `\chi$` 的**连通**部分。`\chi_L$` 是否连通、是否 `\beta$`-一致，未核。**

---

## §4 `[T]$ 为什么这条线索值得**

**`[T]$ 若 (a)(b)(c) 全部过关 ⇒ Clay 在格点上被**已有的** `[T]$` 结果解决。**

**`[T]$ 若任一不过关 ⇒ 这条线索死，但它产出一个**精确的判据**：找出「红外界里的 `\chi$`」与「§5.0 的 `\chi_L$`」是不是同一个量。**

**`[T]$ 而这是可查的：`docs/THEOREM-machine-closed.md` 有 `\Gamma_L$` 的定义。**

---

## §5 状态

| 件 | 判 |
|---|---|
**`\chi_L\le1$`（第 312 轮，`[T]$）** | **`[T]`（既有）** |
**红外界 `m\ge1/(c\chi)$` 的经典性** | **`[T]`（文献）** |
**两者是不是同一个 `\chi$`** | **`[U]`，下一件** |
**(a)(b)(c) 三个排除** | **`[U]`** |
