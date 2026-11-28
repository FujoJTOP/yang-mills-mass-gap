# 分叉4 · RG 阶段**收口**：`(H\text{-UV})_3$` 属分叉3，`(I3f)$` 是 RG-free

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 54 轮 · 2026-11-28
> 状态: `[T]`（收口/边界） · 前置: `FORK4-R46`–`R53`、`docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1、`CLAUDE.md §6.1`/§6.3
> 若推翻某结论：**关闭** 本 goal 第二阶段（RG）—— 其靶 `(H\text{-UV})_3$` 是分叉3 的命题；`(I3f)$` 不经 RG

---

## §0 一句话

$$\boxed{\ \textbf{RG 阶段结束}:\quad \text{非微扰 RG} = (H\text{-UV})_3\ (\textbf{分叉3});\qquad (I3f)\ \textbf{是 RG-free 的}\ }$$

---

## §1 为什么结束（两条 `[T]$`）

### 1.1 边界：RG 就是分叉3 的 `(H\text{-UV})_3$`

**逐字引 `docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1（第 68–70 行）：**

| 形式 | 内容 |
|---|---|
**(H-UV)₁** | `\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$` |
**(H-UV)₂** | `\sup_{a,p}\lVert G^{\rm full}_a(p)\rVert\lt\infty$` |
**(H-UV)₃** | **「Balaban 型多尺度界（UV 稳定性）」** |

**⇒ 「非微扰 RG」= `(H-UV)₃$` = GAP-1 的输入 = **本 goal 明令「不碰」的对象**。**

### 1.2 不相交：`(I3f)$` 不需要 RG

$$(I3f):\quad \frac{m_{\rm lattice}}{\sqrt{\sigma_{\rm lattice}}}\ \longrightarrow\ C'\in(0,\infty)$$

**两量均为格点可测（`m=-\ln\lambda_2(T_a)$`、`\sigma$` 由面积律），比值取 `\beta\to\infty$` 是**对每个 `\beta$` 已定义的量取序极限** ⇒ 不需要 `a(\beta)$` 的非微扰有效性。**

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{是 RG-free 的};\quad \textbf{「用 RG 推出 }(I3f)\textbf{」的前提不成立}\ }$$

---

## §2 交给分叉3 的四件（`[T]$`，已落盘）

| # | 内容 | 文件 |
|---|---|---|
`1$` | **Hessian 恒等式** `G''=\mathbb E[\partial^2_{\Phi\Phi}F]-\mathrm{Var}(\partial_\Phi F)$` + **体积一致性**（分子分母同阶 `\propto N$` ⇒ 比值体积无关） | `FORK4-R46` §1–§2 |
`2$` | **`\Phi=x/b^{d/2}$` 归一化**（保测度）+ **Gaussian 锚点** `G''_\Phi=m^2$`（数值 err `5.5\times10^{-11}$`） | `FORK4-R47` §1、`FORK4-R48` §3 |
`3$` | **输运方程正确形式** `m_j^2=b^2\mathbb E[\partial^2F_j](1-r_j)$`（**两个量一起流**）；`\prod$` 在**分母**；代入 `b^k=1/m_0$` 后 `m_k^2=\prod$`、`m_0$` 恒等消掉（**非自指**） | `FORK4-R48` §2、`FORK4-R49` |
`4$` | **MK 判 `[NG]$**`：`\beta'=\beta/b^2$` ⇒ `g'^2=b^2g^2$`，与一圈要求的 `+6.4\%$`（`b=2$`）差 ~60 倍 ⇒ **MK 不能导出 `b_0$`** | `FORK4-R52` §2 |

**⚠️ 附**三项 bug 记录**（供分叉3 避坑）：`FORK4-R48` §1（log-sum-exp 符号 / `qr$` 秩亏正交基 / 输运式误设 `m_{j-1}^2$`）。**

---

## §3 我自己的六项（`[T]$`，不属分叉3，**保留**）

| # | 内容 | 文件 |
|---|---|---|
`1$` | **`(I3f)$` 六种 `[T]$` 等价形式**（最终用 `m/\sqrt\sigma\to C'$`） | `FORK4-R14` §2 |
`2$` | **两输入条件定理** `(H\text{-UV})\wedge(I3f)\Rightarrow Clay$` + 十步装配链 S1–S9+S5′ | `FORK4-R13`/`R17`/`R19` |
`3$` | **14 条 `[T]$` 引理 L1–L14**（含 L14「`m$` 是极大值」） | `FORK4-R14` |
`4$` | **精确常数** `c_{\rm req}=2.6917102912$`、`A=33$`、`1/(16b_0)=1.3458551456$`、`k=44/3$`、`22/3$` | `FORK4-R30`/`R51` |
`5$` | **L7 的 Bogomolny 形式**（拓扑机制给不出 `c_{\rm req}$`，仅 `Q\ne0$`） | `FORK4-R51` |
`6$` | **极限次序** `\lim_{a\to0}\lim_{L\to\infty}$（两序不可交换） | `FORK4-R40` |

---

## §4 `(I3f)$` 的剩余靶（`[T]$` 结构）

**R1–R45 已把 `(I3f)$` 压到：**

$$\boxed{\ (I3f)\ \Longleftrightarrow\ m_{\rm phys}/\Lambda\ \in\ (0,\infty)\ }$$

**且 L1–L14 证明：**十四条引理都不能推出它**（`FORK4-R14` §3）。**

**⇒ 剩余靶 = **Clay 质量隙本身**，不是 RG 能给的东西。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1.1 `(H\text{-UV})_3$` = 非微扰 RG = 分叉3** | **`[T]$`（逐字引分叉3 §B.1 第 70 行）** |
**§1.2 `(I3f)$` 是 RG-free 的** | **`[T]$`** |
**§2 四件移交** | **`[T]$`** |
**§3 六项保留** | **`[T]$`** |
**§4 `(I3f)\iff m_{\rm phys}/\Lambda\in(0,\infty)$** | **`[T]$`** |
**§4 十四条引理都不足以推出它** | **`[T]$`** |
**`(H\text{-UV})_3$** | **`[U]$`（分叉3）** |
**`(I3f)$** | **`[U]$`** |

---

## §6 距离 Clay（按用户要求）

**`[T]$（本阶段净）：**

$$\boxed{\ \textbf{非微扰 RG}=(H\text{-UV})_3=\textbf{分叉3};\qquad (I3f)\ \textbf{RG-free};\qquad \textbf{两输入不变}\ }$$

$$\boxed{\ \textbf{Clay}(SU(2))\ \Longleftarrow\ (H\text{-UV})_{\text{分叉3}}\ \wedge\ (I3f)_{\text{我}}\qquad(\textbf{两者皆 }[U])\ }$$

**⇒ RG 阶段（R46–R54）的**净产出是边界判定与四件可移交的工具**，**不是** `(I3f)$` 的进展。**

**⚠️ 本 goal 的前提（「用 RG 把 `(I3f)$` 推出」）**被证伪**：RG 与 `(I3f)$` 不相交（UV vs IR）。**

$$\boxed{\ \text{Clay 未证。}\ }$$
