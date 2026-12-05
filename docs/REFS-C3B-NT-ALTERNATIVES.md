# REFS-C3B-NT-ALTERNATIVES：块化稳定性与 `(NT)` 替代证书（文献核验）

> goal `goal-77d839a8` · 文献线第 7 轮 · 2026-11-29
> 状态: **判读稿**（不产生 `[T]`）· 前置: `docs/C3B-NT-TRIVIALITY-UPPER.md`（§1–§3）、`docs/REFS-C3B-UV-STABILITY.md`、`docs/REFS-C3B-KP.md`
> 若本文件推翻了某结论：无；只给两条检索线的判定与自发布件判级。未改他人文件。

---

## §0 任务

两条检索线：**(1) 块化稳定性**——4D 纯 SU(2) Wilson 在块化下的邻域稳定性、流到强耦合，Bałaban 之外有无可引定理；**(2) `(NT)` 的替代证书**——面积律/弦张力、易感率/谱权正性能否支持或替代 `(NT)`。另：自发布件按数学内容判级，不只标「未评审」。

`(NT)` 的精确定义（`docs/C3B-NT-TRIVIALITY-UPPER.md` §1.3，逐字）：`∃C ∃β₀ ∀β≥β₀ ∀L: m_L(β) ≤ C·a(β)`，等价于 `λ_* ≥ e^{−Ca(β)}`（`λ_*` = `T` 在 `Ω^⊥` 上的**最大**特征值）。**方向**：`(NT)` 是 `λ_*` 的**下界**、`m_L` 的**上界**；与 C-2（`λ_*` 上界）独立。

---

## §1 检索执行核验（AGENTS.md §1 四项）

| # | 工具 | 检索式 / 目标 | 状态 | 命中 |
|---|---|---|---|---|
1 | `web_search` | `Dimock "The renormalization group according to Balaban" Reviews in Mathematical Physics DOI` | OK | 相关 3/10（I/II/III 全得） |
2 | `web_search` | `Magnen Rivasseau Seneor construction Yang-Mills four dimensions infrared cutoff DOI` | OK | 相关 2/10（DOI + 摘要） |
3 | `web_search` | `area law string tension four dimensional SU(2) lattice gauge rigorous theorem` | OK | 相关 3/10（自发布面积律 1 条 + 1981 高温展开 + 定性） |
4 | `web_search` | `Dimock "renormalization group according to Balaban" III Convergence arXiv abstract` | OK | 相关 2/10（arXiv:1304.0705 摘要逐字） |
5 | `web_search` | `Borgs Seiler area law lattice gauge theory rigorous string tension` | OK | 相关 2/10（Borgs CMP 116 (1988) 309；Borgs–Seiler 1983 被自发布件转述） |
6 | `web_fetch` | `arxiv.org/abs/1108.1335`（Dimock I） | OK（HTTP 200） | 摘要逐字 |

**⇒ 两条 0 命中按 AGENTS.md §1 记录**：
- 「Bałaban 之外、对 4D 纯 SU(2) Wilson **块化邻域稳定性**的已发表定理」：**0 命中**（检索式 1/2；工具 OK）。
- 「易感率/谱权正性给出 `(NT)` 所需**低能权正下界**的已发表结果」：**0 命中**（检索式 3；工具 OK）。

---

## §2 线一：块化稳定性能否外引

| # | 文献 | ID / 读到层级 | 精确内容 | 对 `(M1'a)/(M1'b)` | 判 |
|---|---|---|---|---|---|
**D1–D3** | Dimock, *The Renormalization Group According to Balaban* I/II/III | I: Rev. Math. Phys. **25** (2013) 1330010, **DOI 10.1142/S0129055X13300100**, **arXiv:1108.1335**；II: J. Math. Phys. **54** (2013) 092301, **DOI 10.1063/1.4821275**, arXiv:1212.5562；III: Ann. Henri Poincaré **15** (2014) 2133–2175, **DOI 10.1007/s00023-013-0303-3**, **arXiv:1304.0705** | I/III **摘要逐字**（II 题录） | **摘要逐字**：方法用「**标量 φ⁴ 模型、环面格点、`d=3`**」演示，III 证「展开收敛 + 稳定性界」 | **不支持** | **不支持**（对象是 φ⁴₃ 标量，不是规范场；`d=3` 也不是 4D） |
**MRS** | Magnen–Rivasseau–Sénéor, *Construction of YM₄ with an infrared cutoff* | CMP **155** (1993) 325–383，**DOI 10.1007/BF02097397** | 摘要（Socolar 转录） | **4D 纯 SU(2)**、固定 IR cutoff、**无 UV cutoff**、正则化轴向规范；大场用轴向规范正性、小场换规范 + 低动量背景场，非微扰控制组合效应 | **部分支持 ext-UV；不支持 `(M1'a)`** | **部分支持**（给了"去掉 UV cutoff"的存在性，但不是块化把 Wilson 邻域映进邻域的估计；RG 方案不同） |
**Balaban** | RG 系列 I–V | 见 `docs/REFS-C3B-UV-STABILITY.md` §2 | 题名/副标题 | 有效作用量/展开收敛（纲领层） | **部分支持（纲领层）** | 同前判 |
**BBS/BBD** | Bauerschmidt–Brydges–Slade；Bauerschmidt–Bodineau–Dagallier | LNM 2242 (2019)，DOI 10.1007/978-981-32-9593-3；arXiv:2307.07619 | 题录/摘要 | 标量 φ⁴ / Polchinski 流 | **不支持**（非规范场） | **不支持** |

**判：Bałaban 之外没有可引定理覆盖 `(M1'a)/(M1'b)`。** 最接近的是 MRS 1993（4D 纯 SU(2) 的 UV 存在性），但它**不是**块化邻域稳定性，不能逐条代入；Dimock 三篇是 φ⁴₃ 标量，**不能**当规范场用（这一点容易误引，必须写明）。

---

## §3 线二：`(NT)` 的替代证书

### §3.1 面积律 / 弦张力

| 件 | ID / 层级 | 内容 | 对 `(NT)` |
|---|---|---|---|
Osterwalder–Seiler 1978 | DOI 10.1016/0003-4916(78)90039-8 | 强耦合面积律（小 `β`） | **不支持**（只在强耦合；且观测量不同） |
Münster 1981 高温展开 | Nucl. Phys. **B180 [FS2]** 23（经 Springer 摘要转述，**未核**） | `σ = −log β + 解析函数`（强耦合） | **不支持**（展开级） |
Rémondière 2026（自发布） | Zenodo **23864025**（2026-11-01） | `0≤β≤0.81348`：`|⟨W⟩| ≤ C·T·θ^{RT}`，`θ=1−7.054×10^{-6}`、`C=5.639×10^{5}`，与 `L,β` 无关 ⇒ `σ>0`；方法承 Borgs–Seiler (1983, App. B) | **不支持 `(NT)`**（见下） |

**方向判定（关键）**：面积律/弦张力说的是 Wilson 圈与静态势（禁闭），`(NT)` 要的是 `λ_* ≥ e^{−Ca}`（低能谱权的**正下界**）。两者是不同观测量，**没有已知蕴含**；面积律成立**不**给 `(NT)`。⇒ 面积律可作**独立的非平凡性/禁闭证据**，**不能替代 `(NT)`**。

### §3.2 易感率 / 谱权正性

- 本项目的 `χ_L ≤ 1`（`CF305`/`CF426`）是 `[T]`，但它是**低能谱权的上界**（`CF430` 定理 3.2：`Σ_{E≤ε}w_n ≤ ε`）。
- `(NT)` 要的是**正下界** `ν([0,Ca])>0`。`docs/C3B-NT-TRIVIALITY-UPPER.md` §2.2 已 `[T]` 判：这类上界**不能**给正值（与 `CF430` 定理 4.2 严格对偶）。
- 定向检索（§1 检索式 3）**0 命中**已发表结果给 4D 纯 SU(2) 的低能权正下界。
⇒ **不支持，且方向相反**；不能替代。

### §3.3 `(NT)` 本身

仍 `[U]`（`docs/C3B-NT-TRIVIALITY-UPPER.md` §0）。替代证书不改变这一点。

---

## §4 自发布件判级（按数学内容，不只标「未评审」）

| 件 | 来源 | 声称 | 可核部分 | 判 |
|---|---|---|---|---|
**S1** 面积律 | Rémondière, Zenodo 23864025（2026-11-01） | `β≤0.81348` 的面积律，显式 `θ,C`，`L`-无关 | 结果与常数写得完整；方法承 Borgs–Seiler (1983, App. B)；更大的证书（4.4 GB）只给 SHA-256、**未提供** | **`[C]`**：若验证，得"面积律到 `β≈0.813`"，仍**远离物理点**且**不给 `(NT)`** |
**S2** 4D YM 质量隙 | Spiecker, Zenodo 17063684 / 17068152（2025-09） | 反射正构造 + 质量隙 + 普适性；含 gauge-invariant Polchinski flow | 摘要级；关键步骤属 **Polchinski/stochastic-localization** 类，本项目已判「当前不可适配」（`docs/REFS-I-LAMBDA-INPUTS.md` §3.2）；无独立核 | **`[U]`**：不能采信；即便正确也在禁入类 |
**S3** Dobrushin 上限 | Bhattacharjee 等, Zenodo 23788087 / 23449466（2026-10） | `β_W≤2/9` 的格点质量隙；Lean 4/Mathlib 证书 | 声称有 Lean 证书（本机未核）；数学内容是**强耦合质量隙**（`m` 的下界） | **`[C]`**：与 `(NT)`（`m` 的上界）**方向不同**，不替代；可作强耦合锚的旁证，但需独立核 |

---

## §5 结论（对 `(NT)` 与 ext-UV）

1. **块化稳定性**：Bałaban 之外**无可引定理**（0 命中）；MRS 1993 只支持"4D 纯 SU(2) 去 UV cutoff 的存在性"，**不是** `(M1'a)/(M1'b)`；Dimock 是 φ⁴₃，**不能误引**。⇒ `(NT)` 的 `(M1'a)+(M1'b)+(M2b)+(M2c')` 仍是**自证或另找**的外部输入，`ext-UV` 保留。
2. **`(NT)` 替代证书**：面积律/弦张力、易感率/谱权正性**都不能替代** `(NT)`——前者观测量不同，后者方向相反（`[T]`，`docs/C3B-NT-TRIVIALITY-UPPER.md` §2.2）。
3. **自发布件**：S1 `[C]`（面积律，显式常数，未验证，不给 `(NT)`）；S2 `[U]`（禁入类）；S3 `[C]`（强耦合 `m` 下界，方向不同）。**没有**任何自发布件可作 `(NT)` 的依据。
4. 本文件不产生 `[T]`；C-3b 仍 `[U]`。未改他人文件、不做数值。
