> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 133 轮 · 2026-11-28
> 状态: `[T]`（归约 + 尖锐化） · 前置: `FORK4-R14-MINIMAL-LEMMA-LIST.md` L11、`FORK4-R16-REFINED-CONDITIONAL-THEOREM.md`、`FORK4-R57`
> 若本文件推翻了某结论：**精确化** `(I3f)` 的 `[\sigma\gt0]` 半边（它是**充分非必要**的）

---

# (S3) 的真实靶：链需要的是**非平凡性**，不是 `\sigma\gt0$`

---

## §1 分叉 4 做过什么（逐字）

**`FORK4-R16-REFINED-CONDITIONAL-THEOREM.md` L1：**

> **条件定理的改进 —— 把 (I2)「非平凡性」换成 **(I2′) 面积律**（更精确、且使 (I3) 的形式 (f) 自洽）**

**`FORK4-R14-MINIMAL-LEMMA-LIST.md` L176–179（L11）：**

> **L11（面积律 ⇒ 非平凡）`[T]`**
> **证明：自由 Gaussian 理论满足周长律（与面积律不相容）⇒ 非平凡。**

**⇒ 他们**用面积律替换了**「非平凡性」（因为后者「模糊」）。**

$$\boxed{\ \textbf{⇒ 面积律是}\textbf{充分条件}\textbf{，不是必要条件}\ }$$

---

## §2 链到底需要哪一条（`[T]`）

**`(I3f)` 的两半（`FORK4-R57` §3）：**

$$(I3f)\ =\ \underbrace{[\sigma\gt0]}_{\textbf{面积律}}\ +\ \underbrace{[\liminf m/a\gt0]}_{\textbf{Clay 质量隙}}$$

**⚠️ 关键：`(C2)` 只给下界 `\inf({\rm spec}H\setminus\{0\})\ge m_0\gt0$` —— 它**允许 `m_0=+\infty$`**。**

$$\boxed{\ m_0=+\infty\ \Longleftrightarrow\ {\rm spec}H=\{0\}\ \Longleftrightarrow\ T\ \textbf{秩一}\ \Longleftrightarrow\ \textbf{全因子化}\ \Longleftrightarrow\ \textbf{平凡}\ }$$

**⇒ 所以必须**另外**排除 `m_0=\infty$` ⇒ 那正是「非平凡性」。**

**⇒ `[\sigma\gt0]$` 是排除它的**一条**路（经由 L11 + R31 的逆否）。**

---

## §3 非平凡性的**最弱形式**（`[T]`，本轮）

**取 Wilson 回路 `W(C)$`。平凡理论（秩一 `T$`、全因子化）下：**

$$\big\langle W(C)\big\rangle\ =\ \big\langle W\big\rangle\qquad(\textbf{与 }C\ \textbf{无关})$$

**⇒ 逆否：**

$$\boxed{\ \textbf{非平凡}\ \Longleftarrow\ \lim_{a\to0}\big\langle W(C)\big\rangle\ \textbf{不是 }C\ \textbf{的常函数}\ }$$

**⚠️ 这不是充要 —— 正确方向是：**

$$\boxed{\ \textbf{平凡}\ \Longrightarrow\ \langle W(C)\rangle\ \textbf{与 }C\ \textbf{无关};\qquad \textbf{故}\quad \langle W(C)\rangle\ \textbf{依赖 }C\ \Longrightarrow\ \textbf{非平凡}\ }$$

---

## §4 精确的弱化链（`[T]`）

$$\underbrace{\sigma\gt0}_{\textbf{面积律（充分）}}\ \Longrightarrow\ \underbrace{\langle W(C)\rangle\ \textbf{按面积律衰减}}_{\textbf{比「非平凡」强得多}}\ \Longrightarrow\ \underbrace{\langle W(C)\rangle\ \textbf{非常函数}}_{\textbf{非平凡的充分条件}}\ \Longrightarrow\ \underbrace{m_0\lt\infty}_{\textbf{链所需}}$$

**⇒ 三层里最弱的**最右一个**就是链真正需要的。**

---

## §5 所以 (S3) 的靶应当改写

| 原靶 | 现靶 |
|---|---|
**`\sigma\gt0$`（弱耦合面积律、4D SU(2)）** | **`\lim_a\langle W(C)\rangle$ 不是 `C$` 的常函数** |

**⚠️ 但必须诚实：这**不**让 (S3) 变容易到「显然」——**

**⇒ 仍需要证明 `\lim_a\langle W(C)\rangle$` 存在且依赖 `C$`。**

**⇒ 而这在弱耦合下仍然需要非微扰控制（与 `(I1)$（同源））**。

$$\boxed{\ \textbf{⇒ 弱化是真的，但它不把 }(S3)\ \textbf{降成平凡问题 —— 只把「面积律」降成「非常数」}\ }$$

---

## §6 与 `(C2)$` 的关系（`[T]`，一个必须写清的循环）

**⚠️ 一个诱人但**错误**的推理：**

> **「若有隙 `m_0\gt0$` 且关联函数幅值 `A\gt0$`，则非平凡 ⇒ `m_0\lt\infty$` ⇒ 链闭合。」**

**⚠️ 错在：`A\gt0$` 与 `m_0\lt\infty$` 是**同一件事**（`A=0\iff` 秩一 `\iff m_0=\infty$`）⇒ 那一步是恒等式，不是论证。**

$$\boxed{\ \textbf{⇒ 非平凡性必须由}\textbf{独立}\textbf{的物理输入给出（面积律或其它）；不能从「有隙」推出来}\ }$$

**⇒ 这正是为什么 `(I3f)$` 必须是**两侧**的（本分叉第 80/81 轮已独立得到同一结论）。**

---

## §7 状态

| 件 | 判 |
|---|---|
**面积律 ⇒ 非平凡（L11）** | **`[T]`（分叉 4；本分叉复核逻辑）** |
**面积律是**充分非必要**** | **`[T]`（本轮）** |
**`\langle W(C)\rangle$` 非常函数 ⇒ 非平凡** | **`[T]`（本轮）** |
**「有隙 + `A\gt0$` ⇒ 非平凡」是循环** | **`[T]`（本轮；`A\gt0\iff m_0\lt\infty$` 是恒等式）** |
**`\lim_a\langle W(C)\rangle$` 非常函数** | **`[U]`（新靶；仍需非微扰控制）** |
**`\sigma\gt0$`** | **`[U]`（原靶；充分但过强）** |

---

## §8 一句话

$$\boxed{\ \textbf{链需要「非平凡」= }\langle W(C)\rangle\ \textbf{非常函数},\ \textbf{面积律只是它的一条充分路径};\quad \textbf{但两者都需要非微扰控制}\ }$$
