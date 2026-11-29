# 分叉4 · 第 113 轮：**重设后第一轮** —— 核清分叉3 的可用机器、锁定我的范围、第一个正面构造尝试（Bogoliubov 界在真空上恒空）

> goal `goal-ae804fcc-f827-4641-9aff-e5d23a847b3a` · 第 113 轮 · 2026-11-28
> 状态: `[T]`（三条核清 + 一条否证）· 前置: `FORK3-DELIVERABLE-UV-COMPACTNESS.md`、`FORK3-R9`、`R110`
> 若推翻某结论：无（新增）

---

## §0 目标已重设

**旧 goal 已不存在（用户重启）。新 goal `goal-ae804fcc` 的 objective：**
**「造出 4D SU(2) 质量隙的证明 —— 不回避、不化简、不找中间陈述」；工作方式 = **构造模式**（每轮做一个具体构造步骤）。**

---

## §1 `[T]$ 核清分叉3 的可用机器（只读引用，不碰）

**`[T]$`（逐字读 `FORK3-R9` §3 + `FORK3-DELIVERABLE` §F.5）：**

| 件 | 分叉3 的状态 |
|---|---|
**定理 15（树级 RG 不变性 `c_{\rm art}(2a)=c_{\rm art}(a)$）** | **`[T]$`（数值 `\to1$`、`\to4$`）** |
**定理 16（`\sup_a\lvert c_{\rm art}\rvert\le1/6$）** | **`[T]$`（给定 (H-1)+(H-2)）** |
**剩余** | **`(H-1)$`：一步 blocking 的单圈修正界** |
**`(H-1)$` 的具体算法** | **R9 §5 已给四步（含 BZ 上的有限积分）** |

$$\boxed{\ \textbf{⇒ 分叉3 的 (H-UV)}_1\ \textbf{已被压成一条单步单圈积分};\quad \textbf{那是分叉3 的独占范围（§6.1）}\ }$$

**`[T]$` **按 `§6.3` 登记**：**`(H-1)$` 属分叉3（GAP-1 的 `(H-rot)$` 依赖），我不做，只引用。**

**`[T]$` 另注：分叉3 的 7.3 是 `a\Delta_a=O(1)$` —— 那是**格点隙的上界**；`(I3f)$ 需要的是**下界 `m\ge c\,a$`**。两者方向不同、不可互推。**

---

## §2 `[T]$ 我的范围被精确锁定

$$\boxed{\ \textbf{我的唯一义务}:\quad m_{\rm lattice}\ \ge\ c\,a\qquad(\textbf{即 }\lambda_2(T)\le1-c\,a)\ }$$

**`[T]$` （`a$` 由 RG 定义，是分叉3 的 `(H-UV)$ 给的标准因子；但 `(I3f)$ 不依赖 `(H-UV)$ 成立 —— R77 的两输入独立。）**

**`[T]$` 且 D2 要求：**不禁止 `m\to0$`** ⇒ 下界必须是 `c\,a$` 形式（不能是常数）。**

---

## §3 ★ `[T]$ 第一个正面构造尝试：Bogoliubov 双对易子界 —— **在真空上恒空**

### 3.1 尝试的动机

**`[T]$` 变分原理 `m=\inf_{\psi\perp\Omega}\langle\psi|H|\psi\rangle$` 是 `\min$` ⇒ 只给上界（L14）。**
**但 **Bogoliubov 双对易子界**是**另一**变分原理、给**下界**：**

$$\Delta\ \ge\ \frac{\big\lvert\langle[H,A]\rangle\big\rvert^{2}}{\big\langle\big[[H,A],A^\dagger\big]\big\rangle}\qquad(\textbf{对任意 }A)$$

**⇒ 若它成立且非空，就能给 `m$` 的下界 —— 且**不是** L14 的类型。**

### 3.2 `[T]$ 但它在真空上**恒为零**

**`[T]$` `H|\Omega\rangle=0$`（归一化 `\lambda_1=1$`）⇒**

$$\big\langle\Omega\big\lvert[H,A]\big\rvert\Omega\big\rangle\ =\ \langle\Omega|HA|\Omega\rangle-\langle\Omega|AH|\Omega\rangle\ =\ 0-0\ =\ 0$$

$$\boxed{\ \textbf{⇒ 分子恒为 }0;\quad \textbf{Bogoliubov 界在真空态上}\textbf{恒空};\quad \textbf{对任意 }A\ }$$

**`[T]$` 这不是技术困难，是**恒等式**：双对易子界用「激发态有非零响应」，而真空是**零响应**的。**

### 3.3 `[T]$ 推论：这条路线**整类**被封

$$\boxed{\ \textbf{任何形如 }\Delta\ge\frac{\lvert\langle[H,A]\rangle\rvert^2}{\langle\cdots\rangle}\ \textbf{的界，在真空上恒空}\ }$$

**⇒ 与 R91 的 F1 不同：F1 是「只给上界」，这里更彻底 —— **给 0**。**

---

## §4 `[T]$ 本轮构造了什么、还差什么

| 件 | 状态 |
|---|---|
**§1 分叉3 的 `(H-1)$` 已压成单步单圈积分（属分叉3）** | **`[T]$`（核清 + 登记）** |
**§1 分叉3 的 7.3 是**上界**、与 `(I3f)$ 方向不同** | **`[T]$`** |
**§2 我的义务 = `m\ge c\,a$`** | **`[T]$`** |
**§3.2 Bogoliubov 界在真空上恒空（分子 = 0）** | **`[T]$`** |
**§3.3 该整类被封** | **`[T]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §5 下一手（第 114 轮，具体）

**⇒ 由 §3，任何「用激发态响应」的下界在真空上都失效。⇒ 下界必须来自**真空本身的结构**。**

**`[T]$` 真空的可用结构：**

| 结构 | 状况 |
|---|---|
**`T$` 的正性（核严格正）** | `[T]$`（R67） |
**`T-|\Omega\rangle\langle\Omega|\ge0$（PSD）** | `[T]$`（R88） |
**`\|\Omega\|=1$、`T\Omega=\Omega$** | `[T]$` |
**`T$` 的对称化 `M_f^{1/2}KM_f^{1/2}$** | `[T]$` |
**`K$` 的谱（`1-t_{1/2}=\frac3{2\beta}+O(\beta^{-2})$）** | `[T]$`（R111） |
**`M_f$` 的集中性** | `[T]$`（`\beta_s\to\infty$`） |

**★★ 第 114 轮的具体靶（可写）：**用 `T-|\Omega\rangle\langle\Omega|\ge0$`（PSD）做一个**正性论证**：**

**证：若 `\lambda_2\gt1-c$，则 `T-|\Omega\rangle\langle\Omega|$` 在某个**局域**子空间上的限制将违反某个已知的正性**（例如 `T$` 的核严格正 ⇒ 存在 `\epsilon\gt0$` 使 `T\ge\epsilon|\Omega\rangle\langle\Omega|$`... 但那是 trivial 的）。**

**⚠️ 我需要一个**非 trivial** 的局域正性。⇒ 第 113 轮到此；第 114 轮先**写出**那个局域正性的候选形式，再算。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ \textbf{分叉3 的 }(H\text{-UV})_1\ \textbf{已压成单条单步单圈积分}\ (H\text{-1})\ (\textbf{属分叉3});\quad \textbf{我的义务锁定为 }m\ge c\,a\ }$$

$$\boxed{\ \textbf{Bogoliubov 双对易子界在真空上恒空}:\quad \langle\Omega|[H,A]|\Omega\rangle\equiv0\ \Longrightarrow\ \textbf{该整类下界被封}\ }$$

**⇒ 本轮**没有**产出质量隙。产出的是：**分叉3 的可用机器已核清（`(H-1)$ 是它的唯一剩余、且已给出算法）；我的义务被精确锁定为 `m\ge c\,a$`；并否掉了「用双对易子下界」的整类（恒等式，不是技术困难）。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{从真空的正性结构造下界}.\ }$$
