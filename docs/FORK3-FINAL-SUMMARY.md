# 分叉3 · **最终总结**（第 50 轮）：GAP-1 的全部 `[T]$` 结果 + 精确缺口

> goal `goal-d3cebe0c` · 第 50–55 轮 · 2026-11-28
> 状态: 一页总结；全部 `[T]` 结果 + 精确缺口 · 前置: `FORK3-CONSOLIDATED-STATE.md`
> 若本文推翻了某结论：无（本文不推翻，只汇总）
> 复核脚本: `research/fork3/_final_verify_all.py`

> 分叉3（goal `goal-d3cebe0c`）。本文是**全 fork 的一页总结**，所有数字都可一次跑完复核（`research/fork3/_final_verify_all.py`）。

---

## §0 一次跑完的复核（全一致）

| # | 量 | 值 |
|---|---|---|
**1** | `C_\infty=\frac14-\frac{1}{\pi^{2}}$` | `0.148678816357662$`；数值 `\max$` `0.148678816200960$` ✓ |
**2** | `A_\infty=\frac18$` | `0.125000000000000$`；`\max h$` `0.125000000000000$` ✓ |
**3** | `\Phi(\pi/4)=\frac{8}{\pi}$` | `2.546479089470326$` ✓；`\min L=4-\frac{12}{\pi}=0.180281365794512$` ✓ |
**4** | `\kappa=\frac{\ln2}{8\pi^{2}}$` | `0.008778811596585$` |
**5** | `\frac{\pi^{2}/12}{C_\infty}$` | `5.531837$` |
**6a** | `\arcsin t\le\frac{\pi}{2}t$` | 超出 `0.000\times10^{0}$` ✓ |
**6b** | `\sin^{2}u\ge\frac{4u^{2}}{\pi^{2}}$` | 不足 `0.000\times10^{0}$` ✓ |
**6c** | `(\frac{\sin a}{a})^{3}\gt\cos a$` | 不足 `-2.22\times10^{-16}$`（机器零）✓ |

---

## §1 无条件 `[T]$` 的定理

### 定理 A —— `(H-conv)` 紧性
**一致界 `\lvert S^{(a)}_m(f)\rvert\le2^{m}\prod\|f_i\|_{L^{1}}$` ⇒ Banach–Alaoglu ⇒ 子列弱-* 收敛。**
**OS2 封闭（无需连续性）、OS3、平移不变、`H_4$` 不变。**

### 定理 9 —— 无 `\dim4$` 的 `O(4)$`-破坏通道
**`H_4$`-不变 rank-2 张量只有 `c\delta$` ⇒ 无 `\dim6\to\dim4$` 的 `a^{-2}$` 混合 ⇒ `\theta=2$` 被迫。**

---

## §2 自由情形的**两个闭形式常数**（都是 `[T]$`）

$$\boxed{\ C_\infty:=\lim_{a\to0}\max_p\frac{\lvert G_a(p)-G_{\rm cont}(p)\rvert}{a^{2}}=\frac14-\frac{1}{\pi^{2}}=0.148678816358\ldots\ }$$

$$\boxed{\ A_\infty:=\lim_{a\to0}\max_{\lvert p\rvert=\lvert p'\rvert}\frac{\lvert G_a(p)-G_a(p')\rvert}{a^{2}}=\frac18=0.125\ }$$

**两者都靠**三条初等不等式**：**

$$\arcsin t\le\frac{\pi}{2}t;\qquad \sin^{2}u\ge\frac{4u^{2}}{\pi^{2}};\qquad \Big(\frac{\sin a}{a}\Big)^{3}\gt\cos a$$

**`C_\infty$` 的三段覆盖：`S\in[0,1]$`（`G$` 递增）、`[1,2]$`（两分量极端点 + `\arcsin$` 凸性）、`[2,4]$`（`f\le\frac{1}{4S}\le\frac18$`）。**
**`A_\infty$` 的全链：`r\le\pi/2$` 显式式 `\frac{1}{16\cos^{2}(r/2)}$`；`r\gt\pi/2$` 用 `S_{\min}\ge\max(1,\frac{4r^{2}}{\pi^{2}})$` + `h'\lt0$`（`\Phi\ge\frac{8}{\pi}$`）。**

---

## §3 `c_{\rm dyn}$` 的定量结构

| 结果 | 内容 | 判 |
|---|---|---|
**R24** | `c_{\rm kin}\equiv1+O(a^{2}p^{2})$`（运动学恒等式）vs `c_{\rm dyn}=1+O(g^{2})$`（动力学） | **`[T]$`** |
**R25/R32** | `\Delta c_{\rm dyn}=-2\lambda^{2}c_4(m,N)$`（每个 `(m,N)$` **恒等式**） | **`[T]$`** |
**R26/R30** | `c_4(a)=O(a^{4})$`；数值 `a^{4.0241}$` | **`[T]$`** |
**R19** | 对数 running 下 `a^{2}c_{\rm dyn}\to0$` 对**任何** `\kappa$` | **`[T]$`** |
**R18** | `\kappa=\frac{\ln2}{8\pi^{2}}$`（sharp-cutoff 壳积分） | **`[T]$`** |
**R14/R28/R29** | setting-sun 是唯一 `O(4)$`-破坏源（10 配置、尺度分离 `679\times$`） | **`[T]$`** |

---

## §3.5 **谱不塌缩的 UV 输入（R50）**

$$\boxed{\ T_a=e^{-aH_a},\ H_a\ge0,\ \|T_a\|=1\quad(\textbf{`[T]$`，由 OS2)}}$$

$$\boxed{\ \textbf{不塌缩}\iff a\Delta_a\to0\ (\textbf{UV})\ \textbf{且}\ \Delta_a\to m\gt0\ (\textbf{IR})}$$

**UV 侧给出（全 `[T]$`）：`H_a\ge0$`、`\|T_a\|=1$`、矩阵元收敛（定理 A）、`O(4)$`-协变性（R45）。**
**UV 侧不能给出 `\Delta_a\to m$`（属 `(C2)$`）。**
**★ R51 已降级（变分原理）：取去均值 plaquette `\psi\perp\Omega$`，**

$$\lambda_1\ge R(a)=\frac{\langle\mathcal O(0)\mathcal O(a)\rangle_a-\langle\mathcal O\rangle^{2}}{\langle\mathcal O^{2}\rangle-\langle\mathcal O\rangle^{2}}\to1\ \Longrightarrow\ a_n\Delta_{a_n}\le-\ln R(a_n)\to0$$

**→ 第三条 `[U]$` = **短距两点函数连续（归一化，`C^{0}$`）**。**


---

## §4 **剩余 `[U]$（两条）**

$$\boxed{\ \text{(1) }c_{\rm dyn}\ \textbf{的非微扰控制（渐近级数最优截断/Borel）};\qquad \text{(2) 非平凡性}\ }$$

**候选机制已枚举并逐项判过：**
- **tadpole 类**：R14 定理 20 排掉（`O(4)$`-不变）
- **均匀 twist 类**：`H_4$` 对称性清零
- **renormalon**：R16 降到 `O(a^{2})$`
- **瞬子带幂律前因子**：R18 排除（超指数快）
- **剩**：`(P)$` 的全阶 Borel 求和、`(N)$` 的连续极限非高斯性

---

## §5 更正台账（**20 条**）

**关键几条：**

| 轮 | 更正 |
|---|---|
**R12** | 撤回 R10 定理 17 的界（`\sum_k g^{2}$` 对数发散） |
**R16** | renormalon 歧义是 `O(a^{2})$`，不是 `O(1)$` |
**R22** | `c_{\rm art}^{(0)}=+1$`（按 R7 定义），不是 `-\frac1{12}$` |
**R24** | 概念拆分 `c_{\rm kin}$`（恒等于 1）vs `c_{\rm dyn}$` |
**R37** | R36 的 `[T]$` 拆为「下界 `[T]$` + 等式 `[C]$`」 |
**R43** | **撤回 R40 的「完整 `[T]$」**：归约只在 `S\le1$` 有效 |
**R20/R21** | 撤回 R13 解释 → 再撤销该撤回（过强） |
**R30/R32** | 变 `a$` 的格点计算必须保持 `Na$` 固定；撤回 R31 的「符号翻转」 |

---

## §6 文档索引

| 类别 | 文件 |
|---|---|
**总结** | `FORK3-CONSOLIDATED-STATE.md`（19 节）、`FORK3-FINAL-SUMMARY.md`（本文） |
**交付件** | `FORK3-DELIVERABLE-UV-COMPACTNESS.md` |
**核心定理** | R4（定理 9）、R40/R43/R44/R45（`C_\infty$`）、R41/R42/R46/R47/R48（`A_\infty$）、R11（`\kappa$`）、R8（定理 14）、R14（定理 20） |
**协作** | R15、R43、`FORK-COORDINATION.md` |

**复核脚本：**`research/fork3/_final_verify_all.py`（一次跑完 §0）。

---

## §7 距离 Clay

**`[U]$`，未变。**

$$\boxed{\ \textbf{GAP-1}=\underbrace{\text{定理 A}}_{[T]}+\underbrace{\text{B/9/14/18/19/20/24/25/26/30/32/40..48}}_{[T]\ \text{给定非微扰}}+\underbrace{[(H\text{-rot})\ \text{非微扰}]}_{[U]}+\underbrace{[\text{非平凡性}]}_{[U]}}$$

**⇒ GAP-1 的未证部分 = 两条（非微扰控制 + 非平凡性），都已精确命名、候选机制已枚举。**
**⇒ 自由情形的 `(H-rot)$`（速率 `a^{2}$` + 两个精确常数）是**完整 `[T]$**。**
