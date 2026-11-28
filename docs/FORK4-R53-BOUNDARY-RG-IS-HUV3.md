# 分叉4 · 第 53 轮：**★★ 边界登记** —— 非微扰 RG **就是** 分叉3 的 `(H\text{-UV})_3$`；RG 阶段**停手**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 53 轮 · 2026-11-28
> 状态: `[T]`（边界判定） · 前置: `docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1、`FORK4-R52`、`CLAUDE.md §6.3`
> 若推翻某结论：**降级** `FORK4-R46`–`R52` 的全部内容——它们落在分叉3 的 `(H\text{-UV})_3$` 上，**不是**我的 `(I3f)$`

---

## §1 `[T]$ `(H\text{-UV})$` 的三分量（**逐字引自分叉3**）

**出处：`docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1（第 61–71 行）。**

$$\textbf{(H-UV)}:\quad \sup_a\big\lVert S_{\rm eff}(a)\big\rVert_{\rm local}\lt\infty$$

| 形式 | 内容 | 行号 |
|---|---|---|
**(H-UV)₁** | `\sup_a\lvert c_{\rm art}(a)\rvert\lt\infty$`（`O(4)$`-破坏 dim-6） | 68 |
**(H-UV)₂** | `\sup_{a,p}\lVert G^{\rm full}_a(p)\rVert\lt\infty$`（完整 propagator 一致有界） | 69 |
**(H-UV)₃** | **「Balaban 型多尺度界（UV 稳定性）」** | **70** |

$$\boxed{\ \textbf{⇒ 我一直叫的「非微扰 RG 流」，在项目里就是 }(H\text{-UV})_3\ }$$

---

## §2 ★ **边界判定**（`[T]$`，`CLAUDE.md §6.1`/`§6.3`）

**`FORK4-R46`–`R52` 我做的事：Hessian 恒等式、体积一致性、`\Phi$`-归一化、Gaussian 锚点、输运方程、MK 数值判定。**

$$\boxed{\ \textbf{⇒ 这些全部落在 }(H\text{-UV})_3\ \textbf{上} = \textbf{分叉3 的命题};\quad \textbf{不是我的 }(I3f)\ }$$

**按 `§6.3`：**

> **「若发现重叠且已经做了：主动停掉自己那份，在 `FORK-COORDINATION.md` 登记，把重复部分降级为「引用」，只保留自己独有的增量。」**

$$\boxed{\ \textbf{⇒ 我从本轮起}\textbf{停掉}\textbf{ RG 构造；R46–R52 降级为「给分叉3 的参考」，不再作为本 goal 的进展}}\ }$$

---

## §3 为什么 `(I3f)$` **不**需要 RG（`[T]$`）

**`(I3f)$`：`m_{\rm lattice}/\sqrt{\sigma_{\rm lattice}}\to C'\in(0,\infty)$`。**

**两量都是**格点可测**、无需 RG：**
- `m_{\rm lattice}=\lim_{L\to\infty}-\ln\lambda_2(T_a)$`；
- `\sigma_{\rm lattice}$` 由 Wilson 环面积律给出。

**⇒ 它们的**比值**的 `\beta\to\infty$` 极限，是对**每个 `\beta$` 已定义的量**取序极限，**不需要**「`a(\beta)$` 的非微扰有效性」。**

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{是 RG-free 的};\quad \textbf{R52 的「RG 属 }(H\text{-UV})_3\textbf{」判断} \textbf{成立}\ }$$

**⚠️ 反过来：`FORK4-R52` §4 说「`a(\beta)$` 的存在性只依赖微扰 `\beta$`-函数」—— 那句**也要修**：`(I3f)$` 里根本没有 `a(\beta)$`（用的是 `\sqrt\sigma$`，见 `FORK4-R8`）。**

---

## §4 交给分叉3 的四件（`[T]$`，全部已落盘、可直接引用）

| # | 内容 | 文件 |
|---|---|---|
`1$` | **Hessian 恒等式** `G''=\mathbb E[\partial^2_{\Phi\Phi}F]-\mathrm{Var}(\partial_\Phi F)$` + **体积一致性**（分子分母同阶 `\propto N$`，比值**体积无关**） | `FORK4-R46-RG-HESSIAN-STEP.md` §1–§2 |
`2$` | **`\Phi=x/b^{d/2}$` 归一化**（R46 缺的那块）+ **Gaussian 锚点** `G''_\Phi=m^2$`（数值 err `5.5\times10^{-11}$`） | `FORK4-R47` §1、`FORK4-R48` §3 |
`3$` | **输运方程的正确形式** `m_j^2=b^2\mathbb E[\partial^2F_j](1-r_j)$`（**两个量一起流**）+ `\prod$` 位置更正 | `FORK4-R48` §2、`FORK4-R49` |
`4$` | **MK 判 `[NG]$`**：`\beta'=\beta/b^2$` ⇒ `g'^2=b^2g^2$`，与一圈要求的 `+6.4\%$`（`b=2$`）差 ~60 倍 | `FORK4-R52` §2 |

**⚠️ 同时登记我的**三项 bug**（供分叉3 避坑）：`FORK4-R48` §1（log-sum-exp 符号 / `qr$` 正交基 / 输运式误设）。**

---

## §5 我**自己的**增量（`[T]$`，不属分叉3）

| # | 内容 | 文件 |
|---|---|---|
`1$` | **`(I3f)$` 的六种 `[T]$` 等价形式**（最终用 `m/\sqrt\sigma\to C'$`） | `FORK4-R14` §2 |
`2$` | **两输入条件定理** `(H\text{-UV})\wedge(I3f)\Rightarrow Clay$` + 十步装配链 | `FORK4-R13`/`R17`/`R19` |
`3$` | **14 条 `[T]$` 引理 L1–L14**（含 L14 的极大值刻画） | `FORK4-R14` |
`4$` | **精确常数** `c_{\rm req}=2.6917102912$`、`A=33$`、`1/(16b_0)=1.3458551456$` | `FORK4-R30` 等 |
`5$` | **L7 的 Bogomolny 形式**（拓扑机制给不出 `c_{\rm req}$`，仅 `Q\ne0$`） | `FORK4-R51` |
`6$` | **极限次序** `\lim_{a\to0}\lim_{L\to\infty}$ | `FORK4-R40` |

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `(H-UV)_3$` = Balaban 多尺度 = 非微扰 RG** | **`[T]$`（逐字引自分叉3 §B.1 第 70 行）** |
**§2 R46–R52 落在 `(H-UV)_3$` 上 ⇒ 停手 + 降级** | **`[T]$`（`§6.3` 执行）** |
**§3 `(I3f)$` 是 RG-free 的** | **`[T]$`** |
**§4 四件交给分叉3 的参考** | **`[T]$`** |
**§5 我自己的六项增量** | **`[T]$`** |
**`(H-UV)_3$** | **`[U]$`（分叉3）** |
**`(I3f)$** | **`[U]$`（我）** |

---

## §7 下一手

**由 §2，RG 阶段**结束**（停手）。**

**⇒ 本 goal 的**剩余靶**回到 `(I3f)$` 本身。而它在 R1–R45 已被压到：**

$$\boxed{\ \sup_j r_j\lt1\ (\textbf{已废，属 }(H\text{-UV})_3)\ \longrightarrow\ \textbf{真正的靶}:\ m_{\rm phys}/\Lambda\in(0,\infty)\ }$$

**⇒ 那是 Clay 质量隙本身，**不是** RG 能给的东西。**

**⇒ 下一轮：把本 goal 的第二阶段（R46–R53）写成一份**收口**（`docs/FORK4-RG-CLOSED.md`），明确「RG 阶段结束、成果移交分叉3、我回到 `(I3f)$`」，并按 `§8.3` 加元数据头。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{(H-UV)}_3=\textbf{Balaban 多尺度界（UV 稳定性）}=\textbf{非微扰 RG}\quad\Longrightarrow\quad \textbf{RG 阶段}\in\textbf{分叉3，非本 goal}\ }$$

$$\boxed{\ \textbf{⇒ 停手 + 登记};\quad (I3f)\ \textbf{是 RG-free 的};\quad \textbf{R46–R52 降级为给分叉3 的参考}\ }$$

**⇒ 本轮是**边界执行**：查明「非微扰 RG」在项目里是分叉3 的 `(H-UV)_3$`，按 `CLAUDE.md §6.3` 停手并登记，把 R46–R52 移交为参考。**

**⚠️ 这也修正了本 goal 的前提：goal 写「用 RG 把 `(I3f)$` 推出」，但 RG 与 `(I3f)$` **不相交**（前者 UV、后者 IR）。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两输入皆 }[U]\text{）。}\ }$$
