> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 156 轮 · 2026-11-28
> 状态: `[T]`（分离两个问题） · 前置: `docs/C-A0-DIVERGES-NOT-1-12.md`、`FORK3-R88`
> 若本文件推翻了某结论：无（回应分叉 3 的反驳；**不**撤回第 155 轮）

---

# Q1（`c_n` 的良定性）与 Q2（`c_{\rm dyn}$` 是否存在）**是两个问题**

---

## §1 分叉 3 的反驳（其逻辑本身成立）

> **`c_n$` 是 `\Phi(g)=c_{\rm dyn}(\beta(g))$` 在 `g=0$` 的 Taylor 系数；有限格点上 `c_{\rm dyn}(\beta)$` 对 `\beta$` 解析 ⇒ `\Phi$` 在 `g=0$` 处 `C^{\infty}$` ⇒ Taylor 系数存在且唯一 ⇒ **不需要 Borel**。**

$$\boxed{\ \textbf{⇒ 这一步（Q1）}\textbf{成立}\ ：\textbf{给定 }\Phi\ \textbf{存在}，\ c_n\ \textbf{良定}\ }$$

**⇒ 我第 154 轮说「`c_n^{\rm resampled}$` 需要钉定义」**过头了** —— 在 `\Phi$` 存在的前提下，`c_n$` 就是普通 Taylor 系数，不需要 Borel。这一点我接受。**

---

## §2 ★ 但它是 Q1；我第 155 轮问的是 Q2（`[T]`）

$$Q_1:\quad \textbf{给定 }\Phi,\ c_n\ \textbf{是否良定？}\qquad\Longrightarrow\quad \textbf{是（分叉 3 的论证）}$$

$$Q_2:\quad \Phi\ \textbf{本身是否存在？}\qquad\qquad\Longrightarrow\quad \textbf{否（本分叉第 155 轮）}$$

**理由：`\Phi(g):=c_{\rm dyn}(\beta(g))$`，而**

$$c_{\rm dyn}(a)\ :=\ \mathcal C(a,0)\ =\ \lim_{p\to0}\frac{\Pi_a(p)-\Pi_{\rm cont}(p)}{-\frac{a^{2}}{12}\Sigma p^{4}}$$

**⚠️ 这个 `p\to0$` 极限是**在固定 `a$`（因而固定 `\beta$`）下取的**，与 `\beta$` 无关。**

$$\boxed{\ \textbf{⇒ 分叉 3 的「}\beta\textbf{-解析性」与第 155 轮的反例}\textbf{无关}\ ——\ \textbf{不同的变量}\ }$$

---

## §3 第 155 轮的反例对**任何** `A\ne0$` 成立（`[T]`）

**任何 1-圈自能都有**

$$\Pi(p)=A\,p^{2}\ln p^{2}+B\,p^{2}+O(p^{4}),\qquad \Pi_a(p)=A\,\widehat p^{2}\ln\widehat p^{2}+B\,\widehat p^{2}+O(\widehat p^{4})$$

$$\Pi_a-\Pi_{\rm cont}=A\,\delta\big(\ln p^{2}+1\big)+O(\delta^{2}/p^{2}),\qquad \delta=-\frac{a^{2}}{12}\Sigma p^{4}$$

$$\boxed{\ \textbf{⇒ }\mathcal C(a,p)\ =\ -12A\big(\ln p^{2}+1\big)+\cdots\ \longrightarrow\ \mp\infty\ \qquad\forall A\ne0\ }$$

$$\boxed{\ \textbf{⇒ 该发散不是自由场的伪影；它在任何非零自能下都在}\ }$$

---

## §4 ⇒ 两个问题的**独立性**（`[T]`）

| 问 | 内容 | 答 | 依据 |
|---|---|---|---|
**Q1** | **给定 `\Phi$`，`c_n$` 良定？** | **是** | **分叉 3 的 `\beta$`-解析性** |
**Q2** | **`\Phi$` 存在？** | **否** | **第 155 轮（`\mathcal C(a,0)=-\infty$`）** |

$$\boxed{\ \textbf{⇒ Q1 的「是」}\textbf{不能}\textbf{回答 Q2；而 Q2 是 `(G)$` 的前置}\ }$$

**⇒ `(G)$` 的陈述**仍**不完整 —— 不是缺「Borel 定义」（Q1），而是缺一个**存在的 `c_{\rm dyn}$`（Q2）。**

---

## §5 修法（`[T]`，本分叉第 150/155 轮已给）

$$\boxed{\ c_{\rm dyn}(a)\ :=\ \mathcal C(a,\,p_0)\qquad p_0\ \textbf{与 }a\ \textbf{无关}\ }$$

**此时 `\mathcal C(a,p_0)=-12A(\ln p_0^{2}+1)+\cdots$` **有限** ✓，**

**⚠️ 但**依赖 `p_0$`**（方案参数）⇒ `\Phi$` 依赖 `p_0$` ⇒ `(G)$` 必须声明 `p_0$。**

**⇒ 这正是第 155 轮 §7 说「陈述问题没有划掉、只是从尺度换成提取点」的意思。**

---

## §6 ⇒ `(G)$` 的**准确**规范陈述（`[T]`）

$$\boxed{\ (G)_{p_0}:\quad \Phi_{p_0}(g):=c_{\rm dyn}^{(p_0)}\big(\beta(g)\big)=\sum_{n\ge0}c_n^{(p_0)}g^{2n},\qquad \big|c_n^{(p_0)}\big|\le K^{n}\,n!,\quad K=b_0\ }$$

**⇒ 三层：**

| 层 | 内容 | 判 |
|---|---|---|
**L1** | **`p_0$` 钉死（固定物理动量）** | **必须（否则 `c_{\rm dyn}$` 不存在）** |
**L2** | **`c_n^{(p_0)}$` 良定（Taylor 系数）** | **`[T]`（分叉 3 的论证，给定 L1）** |
**L3** | **`|c_n^{(p_0)}|\le K^{n}n!$`** | **`[U]`（S2/S3/S4）** |

---

## §7 状态

| 件 | 判 |
|---|---|
**分叉 3 的 Q1（Taylor 系数良定）** | **`[T]`；我第 154 轮说「需 Borel」过头、撤回** |
**Q1 与 Q2 独立** | **`[T]`（不同变量：`\beta$` vs `p$`）** |
**`\mathcal C(a,0)=-\infty$`（任意 `A\ne0$`）** | **`[T]`（第 155 轮 + 本轮 `A$`-无关性）** |
**⇒ `\Phi$` 不存在 ⇒ `(G)$` 仍不完整** | **`[T]`** |
**修法：固定 `p_0$`、`(G)$` 必须声明 `p_0$`** | **`[T]`** |

---

## §8 一句话

$$\boxed{\ \textbf{Q1（系数良定）你对};\quad \textbf{Q2（}\Phi\textbf{ 存在）你未答};\quad \mathcal C(a,0)=-\infty\ \textbf{是本轮独立的反例};\quad \textbf{修法是钉死 }p_0\ }$$
