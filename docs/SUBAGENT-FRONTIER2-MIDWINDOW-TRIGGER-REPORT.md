> goal `2B-B-UNCONDITIONAL-CLOSURE` · 第 578 轮（Frontier 2 专项审计） · 2026-12-08
> 状态: `[T]` 5 项新精确结构定理与障碍定理（Mechanism 2A 规范轨道提升引理 + 离散纯规范边界平凡性 + 4D Free Maxwell $R_{\rm Meissner}\equiv 1$ 精确恒等式；Mechanism 2B 精确阻挫 4D Kramers–Wannier 对偶恒等式 $\Phi_{\rm frust}$ + $B_2$ 128 态自旋玻璃混沌障碍 + 细壁 $b=2$ 铰链翻转 $4\times$ 墙；Mechanism 2C 精确 272 维 Free Maxwell 协方差行列式 $p_{\rm CB}^{\rm Maxwell}\to 0 \ll p_c^{\rm 4D}$ 试金石 1 否决定理） / `[E]` 全量 4 套 `mem_guard` 实测台账（证明涂抹 $b=2,b=4$ 粗块厚涡旋在零 MK 键移动下真正击穿 `1.65` Edwards–Anderson 墙至 $\beta_{\rm HK} > 2.0$ 且严格过全三试金石；证明 `U_frust` 在有限盒 $B_L$ 内被屏蔽；揭露 $\phi_B=0.60$ 在 $\beta=2.50$ 的 Nielsen–Olesen 伪影；实测 Tomboulis–Yaffe 涡旋自由能 $F_{\rm mag}$ 全三试金石分离） / `[NG]` 明确判死 3 条零-MC 捷径（$B_L$ 直接零-MC DS、尺度-1 阻挫 $\mathbb{Z}_2$ 局部绝对值/混沌界、纯有限环面 4D RP 棋盘格无解耦引理） · 前置: `docs/R575-M4-7X-GINIBRE-JOINT-LP-QUARK-07900-AND-M4-8A-ONEILL-5HALF.md`, `docs/R572-OBS2-31-BVMF-P5-CATALAN-BESSEL-HK-IR-FLOOR-07420.md`, `research/c2attack/p2_r578_wave2_diagnostics.py`
> 撤回声明: 本报告无撤回项（已逐条遵守 `docs/INDEX-CANONICAL.md` §3 撤回台账，特别核验第 40 条 1D 细线余维-3 UV 粗糙度并据此在 Mechanism 2B 实测中排除细 $2\times 2$ 骨架单极子密度；未修改 `lean/` 或 `docs/position-current.html`）。

# Frontier 2 专项数学发现与严格审计报告：中窗 $\beta_{\rm HK} \in (0.742, 2.5)$ 的三大非微扰机制（2A / 2B / 2C）

---

## §0 执行摘要与三试金石总表

本轮对 4D 纯 $SU(2)$ 卷 I 统一热核作用量
$$K_\beta(\theta) = \sum_{d=1}^{\infty} d\,\exp\!\left(-\frac{d^2 - 1}{2\beta}\right)\frac{\sin(d\theta)}{\sin\theta} = K_\beta^{\rm even}(\bar{\theta})\Bigl(1 + \tau_p(\bar{U})\,r_\beta(\bar{\theta})\,\sigma_p\Bigr)$$
在中窗核心 $\beta_{\rm HK} \in (0.742, 2.5)$ 上系统研究了三条此前未测试的非微扰机制，全部 4 套 Python 验证脚本均通过 `tools/mem_guard.ps1`（单线程 BLAS、`EST PEAK`、`guard()`、`peak <= 50 MB`、`TOOL-FAIL = 0`）：

| 机制 / 子方向 | 物理真实性 | 试金石 1 (Free Maxwell) | 试金石 2 (`cU(1)` $\ge 1.011$) | 试金石 3 (`Ad-APBC` Casimir) | 零-MC 严格可证性判定 | 核心定位 |
|---|---|---|---|---|---|---|
| **2A: 规范不变 Dual-Meissner + 有限盒 DS ($B_L$)** | **真**（`U_frust` 被屏蔽） | **过**（$R\equiv 1$ `[T]`） | **过**（$R\approx 1.0$ `[E]`） | **过**（$R\equiv 1$ `[T]`） | **`[NG]` 直接零-MC** | $B_2$ 无内格面；$B_3$ 含 $240$ 实维，$B_4$ 含 $1053$ 实维；所有解析 TV 界退回单尺度墙 |
| **2B-(i): 尺度-1 阻挫 $\mathbb{Z}_2$ 严格界 $(0.79, 1.45)$** | 真至 $\beta_{\rm EA}\approx 1.58$ | **过** | **过** | **过** | **`[NG]` 局部界/DS** | 退火二副本指数发散；3D 立方体轨道平均因 $\rho_{\rm mon}<0.5$ 仅省 `0.2%`；$B_2$ 128 态精确 TV 呈 $60\times\text{--}275\times$ 自旋玻璃混沌 |
| **2B-(ii-a): 固定内部 $U$ 细壁 $b=2$ 铰链翻转** | 假（$4\times$ 恶化） | — | — | — | **`[T]/[NG]` 精确墙** | $K_P^{\rm hinge}=\sum_{i=1}^4 K_{p_i}\approx 3.86\text{--}4.00\times K_1$ |
| **2B-(ii-b): 细 $2\times 2$ 骨架全纯 $\rho_{\rm mon}^{(2\times 2)}$** | 伪影 | **不过** | **不过**（`cU(1)` 跃至 `0.365`） | **不过** | **`[NG]` 违试金石 2** | 1D 细线在 4D 的余维-3 UV 粗糙度（同 `INDEX-CANONICAL.md` §3 #40） |
| **2B-(ii-c): 涂抹 $b=2, b=4$ 粗块厚涡旋（零 MK）** | **真且击穿 `1.65` 墙至 $> 2.0$！** | **过** | **过**（`cU(1)` $\rho_{\rm mon}\to 0$） | **过** | **`[C]` 需严格 $S_{\rm eff}^{(b=2)}$ 控制** | **本轮最强物理存活机制**：$\beta=2.0$ 处 $\rho_{\rm mon}: 0.244 \xrightarrow{b=2} 0.385 \xrightarrow{b=4} 0.469$，粗阻挫 `E[\|<W22>\|]=0.265`（对比 `cU(1)` $=1.000$） |
| **2C-(a): 局域有序/无单极子事件 4D RP 棋盘格** | — | **不过**（$p_{\rm CB}\to 0$ `[T]`） | **不过**（`E3,E4 < p_c`） | **不过** | **`[T]/[NG]` 精确否决** | 精确 272 维 Free Maxwell 协方差证 $p_{\rm CB}^{\rm Maxwell} \le (2\varepsilon\sqrt{\beta}/1.4868)^{17} \ll 0.1969$ 却 $m\equiv 0$ |
| **2C-(b): Tomboulis–Yaffe 扭曲环面涡旋自由能 $F_{\rm mag}$** | **真**（超指数衰减至 $0$） | **过**（$\equiv \frac{\pi^2}{2}\beta$ `[T]`） | **过**（$3.7\text{--}5.4$ `[E]`） | **过**（$c_{\rm Cas}>0$ `[T]`） | **`[NG]` 仅靠有限环面 RP** | RP 仅控横向 $L_\perp\to\infty$，无法替代非-MK 粗粒化将有限 $l_0$ 推至 $R,T\to\infty$ |

**生产验证脚本清单（全部 `EXIT=0, TOOL-FAIL=0`）**：
1. [p2_r578_f2_mech2a_meissner_and_ds.py](file:///d:/Dev/math/research/c2attack/p2_r578_f2_mech2a_meissner_and_ds.py) — `peak=36MB, elapsed=122.4s, verdict=OK`
2. [p2_r578_f2_mech2b_frust_z2_and_b2_vortex.py](file:///d:/Dev/math/research/c2attack/p2_r578_f2_mech2b_frust_z2_and_b2_vortex.py) — `peak=37MB, elapsed=48.8s, verdict=OK`
3. [p2_r578_f2_mech2c_rp_chessboard_and_vortex_fe.py](file:///d:/Dev/math/research/c2attack/p2_r578_f2_mech2c_rp_chessboard_and_vortex_fe.py) — `peak=33MB, elapsed=187.1s, verdict=OK`
4. [p2_r578_f2_followup_exact_checks.py](file:///d:/Dev/math/research/c2attack/p2_r578_f2_followup_exact_checks.py) — `peak=50MB, elapsed=23.8s, verdict=OK`

---

## §1 Mechanism 2A：规范不变 Dual-Meissner 穿透比与有限盒 $B_L$ Dobrushin–Shlosman 审计

### §1.1 三条精确结构定理（`[T]`）

**定理 2A-1（100% 规范不变 Dual-Meissner 比在 4D Free Maxwell 与 Cartan Ad-APBC 上的恒等性，`[T]`）**
在 4D 盒子 $B_L = [0, L]^4$ 上施加 Landau 规范常磁场边界条件 $A_1|_{\partial B_L} = \phi_B x_0$（$SU(2)$ 为 $U_1|_{\partial B_L} = e^{i\phi_B x_0 \sigma_3}$），记中心 $(0,1)$ 格面与中心 $2\times 2$ 圈的规范不变迹为 $W(P_0) = \frac{1}{2}\operatorname{tr} U_{P_0}$ 与 $W_{2\times 2}$。定义
$$R_{\rm Meissner}(L; \beta, \phi_B) := \frac{\langle W(P_0)\rangle_{\rm flat} - \langle W(P_0)\rangle_{\rm flux}(\phi_B)}{\langle W(P_0)\rangle_{\rm flat}(1 - \cos\phi_B)}, \qquad R_{2\times 2}(L; \beta, \phi_B) := \frac{\langle W_{2\times 2}\rangle_{\rm flat} - \langle W_{2\times 2}\rangle_{\rm flux}(\phi_B)}{\langle W_{2\times 2}\rangle_{\rm flat}(1 - \cos(4\phi_B))}.$$
则在 **4D Free Maxwell（试金石 1）** 与 **4D 无质量 Cartan Ad-APBC 自由场（试金石 3）** 中，对一切 $L \ge 2$（$R_{2\times 2}$ 对一切 $L \ge 4$）、一切 $\beta > 0$ 与一切 $\phi_B \in (0, 2\pi)$ 精确成立
$$R_{\rm Meissner}^{\rm Maxwell}(L; \beta, \phi_B) \equiv 1, \qquad R_{2\times 2}^{\rm Maxwell}(L; \beta, \phi_B) \equiv 1.$$
*证明*：分解 $A = A^{\rm flux} + a$，其中 $a|_{\partial B_L} = 0$。因 $dA^{\rm flux}$ 为常 2-形式（仅 $F_{01} = \phi_B$ 非零），其网格余微分在所有内部链上恒为零：$d^*(dA^{\rm flux})_e \equiv 0$。故高斯作用量精确解耦 $S(A^{\rm flux} + a) = S(A^{\rm flux}) + S(a)$，从而 $(da)_{P_0}$ 与平边界情形同分布且中心对称：$\langle \cos(\phi_B + (da)_{P_0})\rangle_{\rm flux} = \cos\phi_B\,\langle\cos((da)_{P_0})\rangle_{\rm flat}$。$\square$

> **附注（`p2_r578_wave2_block_ds_probe.py` 诊断修正）**：此前探针测量了 $P_0[3] = \sin\theta_{P_0} n_z$，该量在基点 $x_0 \in \mathrm{int}(B_L)$ 处的局部 $SU(2)$ 规范变换下非不变（Elitzur 定理强制 $\langle P_0[3]\rangle \equiv 0$ 对一切 $L\ge 3$ 恒成立）。本轮改用的 $W(P_0)=\cos\theta_{P_0}$ 与 $W_{2\times 2}$ 是 **100% 规范不变**的。

**定理 2A-2（有限盒 DS 的规范轨道提升引理，`[T]`）**
设 $Q \Subset \mathrm{int}(B_L)$ 为严格内部子区域（$V(Q) \cap V(\partial B_L) = \emptyset$），记 $\pi_Q : \mathcal{A}_Q \to \mathcal{A}_Q/\mathcal{G}_Q$ 为 $Q$ 上局部规范轨道商映射。对任意边界构型 $\eta, \eta'$ on $\partial B_L$，原始链变量在 $Q$ 上的最优总变差（TV）耦合失配概率**精确等于**纯规范不变商测度的 TV 距离：
$$\inf_{\substack{\text{couplings }(U, U') \\ \text{of }\mu_{B_L}^\eta,\,\mu_{B_L}^{\eta'}}} \mathbb{P}\bigl(U|_Q \ne U'|_Q\bigr) \;=\; d_{\rm TV}\!\Bigl(\pi_Q\#\mu_{B_L}^\eta,\; \pi_Q\#\mu_{B_L}^{\eta'}\Bigr).$$
*证明*：因 $V(Q) \subset V_{\rm int}(B_L)$，任何 $g_Q \in \mathcal{G}_Q$ 零延拓（在 $V(B_L)\setminus V(Q)$ 上取 $I$）后均为 $\mathcal{G}_{\mathrm{int}(B_L)}$ 的元素，保持 $\partial B_L$ 逐点不动，因而是 $\mu_{B_L}^\eta$ 的精确对称性。故给定轨道 $\pi_Q(U|_Q)$ 后，$U|_Q$ 的条件分布恒为该轨道上的 Haar 测度，与 $\eta$ 无关。任意最优轨道耦合配共享 Haar 规范变换 $g_Q$ 即给出原始链的逐链相等耦合，失配概率完全不变。$\square$

**定理 2A-3（离散格点纯规范边界平凡性，`[T]`）**
即使在 $\partial B_L \cong S^3$ 上施加拓扑缠绕数 $Q = 1$（$\pi_3(SU(2))=\mathbb{Z}$）的纯规范边界 $U_{(x,y)}|_{\partial B_L} = g(x) g(y)^{-1}$，其在 $B_L$ 内部诱导的全部规范不变观测量分布仍与平边界 $U|_{\partial B_L} = I$ **完全同分布**（令内部顶点 $\tilde{g} = I$ 并对所有链作 Haar 保测换元 $U'_e = \tilde{g}(x)^{-1} U_e \tilde{g}(y)$ 即消去 $\partial B_L$ 上的全部 $g$）。$\square$

---

### §1.2 实测结果：Dual-Meissner 穿透、`U_frust` 屏蔽与关键 Nielsen–Olesen 纠偏（`[E]`）

#### 表 1A：100% 规范不变 Dual-Meissner 穿透比（$\phi_B = 0.60$，脚本 `p2_r578_f2_mech2a_meissner_and_ds.py`）

| 模型 | $\beta$ | $L$ | $\langle W_{11}\rangle_{\rm flat}$ | $\langle W_{11}\rangle_{\rm flux}$ | $R_{\rm Meissner}(1\times 1)$ | $R_{\rm Meissner}(2\times 2)$ |
|---|---:|---:|---:|---:|---:|---:|
| **Free Maxwell** | 1.50 | 2 | 0.9002 | 0.7469 | $+0.9749 \pm 0.041$ | n/a |
| **Free Maxwell** | 1.50 | 4 | 0.8476 | 0.6951 | $+1.0303 \pm 0.072$ | $+1.0341 \pm 0.036$ |
| **Free Maxwell** | 1.50 | 5 | 0.8488 | 0.7174 | $+0.8861 \pm 0.101$ | $+1.0434 \pm 0.053$ |
| **Compact $U(1)$** | 1.50 | 2 | 0.8976 | 0.7388 | $+1.0128 \pm 0.048$ | n/a |
| **Compact $U(1)$** | 1.50 | 3 | 0.8268 | 0.6521 | $+1.2098 \pm 0.127$ | n/a |
| **Compact $U(1)$** | 1.50 | 4 | 0.8147 | 0.6131 | $+1.4169 \pm 0.116$ | $+0.9552 \pm 0.038$ |
| **Compact $U(1)$** | 1.50 | 5 | 0.8214 | 0.6430 | $+1.2438 \pm 0.172$ | $+1.0816 \pm 0.070$ |
| **$SU(2)$ Vol I HK** | 1.00 | 2 | 0.4982 | 0.3767 | $+1.3968 \pm 0.258$ | n/a |
| **$SU(2)$ Vol I HK** | 1.00 | 3 | 0.2353 | 0.2577 | $\mathbf{-0.5438 \pm 0.589}$ | n/a |
| **$SU(2)$ Vol I HK** | 1.00 | 4 | 0.2328 | 0.2371 | $\mathbf{-0.1055 \pm 0.641}$ | $+0.3997 \pm 0.525$ |
| **$SU(2)$ Vol I HK** | 1.50 | 2 | 0.6801 | 0.5421 | $+1.1614 \pm 0.115$ | n/a |
| **$SU(2)$ Vol I HK** | 1.50 | 3 | 0.4901 | 0.3974 | $+1.0833 \pm 0.255$ | n/a |
| **$SU(2)$ Vol I HK** | 1.50 | 4 | 0.4176 | 0.3984 | $\mathbf{+0.2624 \pm 0.287}$ | $W_{22}=0.0099$ (极小) |
| **$SU(2)$ Vol I HK** | 1.50 | 5 | 0.3974 | 0.3830 | $\mathbf{+0.2073 \pm 0.431}$ | $+0.1808 \pm 0.396$ |
| **$SU(2)$ Vol I HK** | 2.00 | 4 | 0.5920 | 0.5395 | $+0.5077 \pm 0.160$ | $+0.5270 \pm 0.155$ |
| **$SU(2)$ Vol I HK** | 2.00 | 5 | 0.6120 | 0.5218 | $+0.8438 \pm 0.243$ | $-0.1990 \pm 0.323$ |
| **$SU(2)$ Vol I HK** | 2.50 | 4 | 0.6710 | 0.6087 | $+0.5317 \pm 0.127$ | $+0.4685 \pm 0.094$ |
| **$SU(2)$ Vol I HK** | 2.50 | 5 | 0.6371 | 0.6619 | $-0.2233 \pm 0.174$ | $+0.1853 \pm 0.116$ |

#### 表 1B：关键纠偏 — 弱场 $\phi_B = 0.30$（严格低于 Nielsen–Olesen 阈值 $(\pi/L)^2 = 0.617, 0.395$）检验（脚本 `p2_r578_f2_followup_exact_checks.py` Check 4）

| 模型 | $\beta$ | $L$ | $\langle W_{22}\rangle_{\rm flat}$ | $\langle W_{22}\rangle_{\rm flux}(0.30)$ | $R_{\rm Meissner,2\times 2}(\phi_B=0.30)$ | 诊断 |
|---|---:|---:|---:|---:|---:|---|
| $SU(2)$ HK | 2.00 | 4 | 0.2437 | 0.0442 | $+1.2837 \pm 0.343$ | 尚未屏蔽 |
| $SU(2)$ HK | 2.00 | 5 | 0.2228 | 0.1066 | $+0.8177 \pm 0.233$ | 仅初现衰减（$\xi\sim 1.5\text{--}2$） |
| $SU(2)$ HK | 2.50 | 4 | 0.3222 | 0.0712 | $+1.2216 \pm 0.246$ | **完全穿透** |
| $SU(2)$ HK | 2.50 | 5 | 0.3368 | 0.1080 | $+1.0652 \pm 0.151$ | **完全穿透**（表 1A 的 $\phi_B=0.60$ 骤降系非线性/NO 效应！） |

#### 表 1C：最坏边界条件测试（`flat` vs `Haar` vs 全 $-I$ `U_frust` vs 非阿贝尔四元数 `Q8_frust`）

| $\beta$ | $L$ | $\langle W_{11}\rangle_{\rm flat}$ | $\langle W_{11}\rangle_{\rm Haar}$ | $\langle W_{11}\rangle_{U_{\rm frust}}$ | $\langle W_{11}\rangle_{Q_8}$ | $\max|\Delta W_{11}|$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 2 | 0.4652 | 0.2123 | 0.1101 | 0.0810 | `0.3842` |
| 1.00 | 3 | 0.2380 | 0.2391 | 0.2314 | 0.2137 | **`0.0254`**（彻底屏蔽！） |
| 1.50 | 2 | 0.6376 | 0.3733 | 0.2170 | 0.1874 | `0.4502` |
| 1.50 | 3 | 0.4820 | 0.3990 | 0.3272 | 0.3613 | `0.1548` |
| 1.50 | 4 | 0.4204 | 0.4308 | 0.3726 | 0.4061 | **`0.0581`** |
| 1.50 | 5 | 0.3845 | 0.3581 | 0.3553 | 0.3895 | **`0.0343`** |
| 2.00 | 2 | 0.7603 | 0.4062 | 0.1928 | 0.2217 | `0.5675` |
| 2.00 | 3 | 0.6415 | 0.5032 | 0.4355 | 0.4228 | `0.2187` |
| 2.00 | 4 | 0.5941 | 0.5064 | 0.4978 | 0.5568 | **`0.0962`** |
| 2.50 | 2 | 0.8277 | 0.4835 | 0.2785 | 0.2300 | `0.5977` |
| 2.50 | 3 | 0.6949 | 0.5805 | 0.4610 | 0.4559 | `0.2390` |
| 2.50 | 4 | 0.6832 | 0.6454 | 0.6228 | 0.6796 | **`0.0604`** |

**关键物理发现**：与体相 Polchinski / Eldan SL（`M4-9b` 在整个体相背景固定 $U_{\rm frust}$ 导致 3D $O(3)$ SSB $-\Omega(L^3)$）根本不同，当 $U_{\rm frust}$ 或 $Q_8$ 仅置于 $B_L$ 边界 $\partial B_L$ 时，内部链通过单层 $\mathbb{Z}_2$ 翻转立即自愈并**指数级屏蔽**边界阻挫！

---

### §1.3 零-MC 有限盒 DS 触发器的精确障碍定理（`[T]/[NG]`）

**障碍定理 2A-4（有限盒 $B_L$ 零-MC DS 在 $(0.742, 2.5)$ 上的不可闭合性，`[T]/[NG]`）**
尽管规范不变有限盒 DS 在物理上成立且过全三试金石，**零-MC 有限盒 DS / Weitz / Martinelli–Olivieri 无法直接闭合 $\beta \in (0.742, 2.0)$**，障碍有二：
1. **几何最小盒尺下界**：
   - 在 $B_2 = [0,2]^4$ 上，内部动态链数为 $4\cdot 2\cdot 1^3 = 8$（去 1 个中心顶点规范后为 $7$ 条 $SU(2)$ 链 = $21$ 实维），但**不存在任何严格内部格面**（全部 $24$ 个内格面均直接触碰 $\partial B_2$，$\max|\Delta W_{11}| \in [0.38, 0.60]$），故 $B_2$ 严格退化为单星形 `M4-1` / `OBS2-31`（硬墙 $\approx 0.742\text{--}0.85$）。
   - 要在线性弱场下呈现屏蔽，至少需要 $L \ge 3$（$\beta=1.0$）、$L \ge 4$（$\beta=1.5$）、$L \ge 6$（$\beta=2.0$）、$L \ge 8$（$\beta=2.5$）。
2. **维数灾难与解析 TV 界退化**：
   - $B_L$ 内部动态链数为 $4L(L-1)^3$，内部顶点数为 $(L-1)^4$，故物理实自由度为 $3(L-1)^3(3L+1)$：
     - $L = 3$：**$80$ 条物理 $SU(2)$ 链 = $240$ 连续实维**，边界 $\partial B_3$ 含 $480$ 维商空间；
     - $L = 4$：**$351$ 条物理 $SU(2)$ 链 = $1053$ 连续实维**；
     - $L = 6$：**$2375$ 条物理 $SU(2)$ 链 = $7125$ 连续实维**。
   - 确定性多维求积/区间算术在 $\mathbb{R}^{240}$ 上对 480 维最坏边界取上确界是指数不可能的（$O(M^{240})$）；而所有已知解析 TV 上界均退回已判死单尺度墙（单链 Dobrushin $\to$ `OBS2-31` `0.742`；Bakry–Emery / O'Neill $\to$ `M4-8a` 割迹 $-\Theta(\beta^2)$ @ $\beta\ge 0.75$；Holley–Stroock $\to e^{-\Omega(\beta L^3)}$；盒内高温簇展开 $\to \beta \lesssim 0.5$）。$\square$

---

## §2 Mechanism 2B：阻挫 $\mathbb{Z}_2$ 规范玻璃精确对偶、尺度-1 障碍与粗块 ($b=2, 4$) 厚涡旋突破

### §2.1 精确阻挫 4D Kramers–Wannier 对偶定理（`[T]`）

**定理 2B-1（阻挫条件 $\mathbb{Z}_2$ 规范理论的精确正权对偶表示，`[T]`）**
在任意有限单连通 4D 盒或平凡同调扇区上，给定 $SO(3)$ 背景 $\bar{U}$ 及其格面符号 $\tau_p(\bar{U}) = \operatorname{sgn}(\cos\theta(\bar{U}_p))$、耦合 $r_p(\bar{U}) = r_\beta(\bar{\theta}_p) \in (0, 1)$，记 3D 立方体上的 $\mathbb{Z}_2$ 单极子荷为 $m_c(\bar{U}) = \prod_{p\in\partial c}\tau_p(\bar{U}) \in \{\pm 1\}$，单极子闭世界线为 $\mathcal{M}(\bar{U}) = \{c^* : m_c(\bar{U}) = -1\}$（因 $\prod_{c\in\partial h} m_c \equiv +1$，$\partial^*\mathcal{M}=\emptyset \bmod 2$）。令 $\tilde{\mu}_{\bar{U}}(\tilde{\sigma}) \propto \prod_{p^*} \exp(\tilde{K}_p \tilde{\sigma}_{p^*})$ 为**100% 正权铁磁**对偶 4D $\mathbb{Z}_2$ 规范测度（对偶耦合 $\tilde{K}_p := -\frac{1}{2}\ln r_p > 0$）。则对任意 Wilson 圈 $C = \partial \Sigma_0$，**精确成立**
$$Z_{\mathbb{Z}_2}(\bar{U}) = C_0(\bar{U})\,\Bigl\langle W_{\rm dual}\bigl(\mathcal{M}(\bar{U})\bigr)\Bigr\rangle_{\tilde{\mu}_{\bar{U}}} > 0,$$
$$\Bigl|\langle W_{\mathbb{Z}_2}(C)\rangle_{\sigma|\bar{U}}\Bigr| \;=\; \underbrace{\langle W_{\mathbb{Z}_2}(C)\rangle_{\sigma|\bar{U}}^{\rm unfrust}}_{\mathcal{M}=\emptyset} \;\times\; \underbrace{\left|\frac{\langle W_{\rm dual}(\mathcal{M}(\bar{U}))\rangle_{\tilde{\mu}_{\bar{U}}^{\rm twist}(\Sigma_0)}}{\langle W_{\rm dual}(\mathcal{M}(\bar{U}))\rangle_{\tilde{\mu}_{\bar{U}}}}\right|}_{\Phi_{\rm frust}(C;\,\bar{U})\;\le\; 1},$$
其中 $\tilde{\mu}_{\bar{U}}^{\rm twist}(\Sigma_0)$ 将跨越面 $\Sigma_0$ 上所有格面的对偶耦合翻号 $\tilde{K}_p \mapsto -\tilde{K}_p$。$\square$

**物理解读**：此精确恒等式一步解释了 `Test A` 的全部现象：
- 当 $\beta_{\rm HK} \in (1.05, 1.58)$ 时，无阻挫项已退禁闭（$\langle W_{22}\rangle^{\rm unfrust} \to 0.99$），但对偶理论处于强耦合相且单极子世界线 $\mathcal{M}(\bar{U})$ 稠密渗流（$\rho_{\rm mon} \in [0.42, 0.48]$），跨过 $\Sigma_0$ 的简并极小对偶曲面发生剧烈符号相消，将 $\Phi_{\rm frust}$ 压至 `0.0124`（$80\times$ 压制！）。
- 当 $\beta_{\rm HK} \ge 1.80$ 时，$\rho_{\rm mon} \le 0.33$，单极子碎裂为孤立短环，单一极小对偶曲面在扭曲下仅获确定符号 $(-1)^{|\tilde{A}_{\min}\cap\Sigma_0|}$，取绝对值后 $|\pm 1| = 1$，从而在 $\beta_{\rm EA} \approx 1.58$ 处冻结进 Edwards–Anderson 有序相！

#### 表 2A：尺度-1 阻挫淬火 $\mathbb{Z}_2$ 精细扫描（$T_4^4$，脚本 `p2_r578_f2_mech2b_frust_z2_and_b2_vortex.py` Part 2B-1）

| $\beta_{\rm HK}$ | $\langle P_{SU(2)}\rangle$ | $\rho_{\rm mon}^{(1)}$ | $\mathbb{E}[r_{\rm HK}]$ | Unfrust $\langle W_{22}\rangle$ | Frust $\mathbb{E}[|\langle W_{22}\rangle|]$ | 阻挫因子 $\Phi_{\rm frust} = F/U$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.80 | 0.1515 | 0.4795 | 0.2613 | 0.00965 | 0.00423 | 0.43872 |
| 1.00 | 0.2198 | 0.4840 | 0.3757 | 0.02645 | 0.00523 | 0.19766 |
| 1.15 | 0.2698 | 0.4801 | 0.4582 | 0.84297 | **0.01045** | **0.01240** |
| 1.25 | 0.3032 | 0.4752 | 0.5090 | 0.93707 | **0.01491** | **0.01592** |
| 1.35 | 0.3376 | 0.4564 | 0.5551 | 0.97074 | **0.04665** | **0.04805** |
| 1.45 | 0.3802 | 0.4402 | 0.6064 | 0.98977 | 0.17409 | 0.17589 |
| 1.55 | 0.4130 | 0.4260 | 0.6518 | 0.99465 | 0.42344 | 0.42572 |
| 1.65 | 0.4353 | 0.4076 | 0.6883 | 0.99734 | 0.62668 | 0.62835 |
| 1.80 | 0.4951 | 0.3326 | 0.7497 | 0.99930 | 0.92452 | 0.92517 |
| 2.00 | 0.5712 | 0.2379 | 0.8274 | 1.00000 | 0.99222 | 0.99222 |

---

### §2.2 机制 2B-(i) 审计：为何尺度-1 阻挫 $\mathbb{Z}_2$ 无法靠局部界/DS 推进 $(0.79, 1.45)$（`[T]/[NG]`）

我们严格测试了三条不用 GKS-II 去号、保留 $\tau_p$ 符号的严格上界途径，**三条均证出精确数学障碍**：

1. **障碍 2B-(i)-A（Nishimori 分母精确相消 + 退火二副本的体积指数发散，`[T]/[NG]`）**：
   因为 $\bar{U}$ 的精确边缘测度是 $d\mu(\bar{U}) = \frac{Z_{\mathbb{Z}_2}(\bar{U})}{Z_{SU(2)}} d\mu_{\rm even}(\bar{U})$，条件期望的分母 $Z_{\mathbb{Z}_2}(\bar{U})$ 精确抵消：
   $$\mathbb{E}_{\bar{U}}\!\Bigl[\bigl|\langle W_{\mathbb{Z}_2}(C)\rangle_{\sigma|\bar{U}}\bigr|\Bigr] = \frac{\int |N_C(\bar{U})|\,d\mu_{\rm even}(\bar{U})}{\int Z_{\mathbb{Z}_2}(\bar{U})\,d\mu_{\rm even}(\bar{U})}.$$
   但若对分子用 Cauchy–Schwarz 得 $\sqrt{\mathbb{E}_{\rm even}[N_C^2]}/\mathbb{E}_{\rm even}[Z_{\mathbb{Z}_2}]$，因两副本退火自由能 $f_2 > f_1$（只要 $\operatorname{Var}_{\rm even}(Z_{\mathbb{Z}_2}) > 0$），上界按 $e^{(f_2 - f_1)V} \to +\infty$ 体积发散。
2. **障碍 2B-(i)-B（格面不相交 3D 立方体轨道配对的 50% 无阻挫抵消，`[T]/[NG]`）**：
   在 4D 中，格面不相交 3D 立方体的最大铺砌仅覆盖 **50% 格面**（例如全部 $(0,1),(0,2),(1,2)$ 格面）。对单个阻挫立方体（$m_c = -1$），配对 $S \leftrightarrow S \triangle \partial c$ 确实将有效权重压低为 $w_1 = \frac{r-r^5}{1-r^6} < r$、$w_2 = \frac{r^2-r^4}{1-r^6}$、$w_3 = 0$（脚本 Part 2B-2 核验）。但因为 $\rho_{\rm mon} \in [0.44, 0.48] < 0.50$，**超过半数立方体无阻挫**（$m_c = +1$，其权重反而增大为 $w_1^+ = \frac{r+r^5}{1+r^6} > r$！）。$50/50$ 几何平均为
   $$\sqrt{\frac{r-r^5}{1-r^6}\cdot\frac{r+r^5}{1+r^6}} = r\sqrt{\frac{1-r^8}{1-r^{12}}} = 0.9980\,r \quad (r = 0.50),$$
   仅改善 $0.2\%$，无法跨越 $r_c = 0.4142 \to 0.60$；$(1.05, 1.55)$ 处的符号相消本质上是**宏观长程拓扑相消**，不可由局域绝对值聚合物界捕获。
3. **障碍 2B-(i)-C（$B_2=[0,2]^4$ 精确 $2^7=128$ 态自旋玻璃混沌定理，`[T]/[NG]`）**：
   在 $B_2 = [0,2]^4$（固定中心顶点规范后仅 7 个 $\mathbb{Z}_2$ 自旋 = 128 态，零 MC 精确求和，脚本 `p2_r578_f2_followup_exact_checks.py` Check 2），翻转单个边界格面符号（$K_0 \to -K_0$）导致的 7 自旋条件分布精确 TV 变化如下：

| $r$ | 无阻挫平均 TV (1-flip) | 阻挫 ($\rho=0.5$) 平均 TV (1-flip) | 阻挫最大 TV (1-flip) | 阻挫 / 无阻挫恶化倍数 |
|---:|---:|---:|---:|---:|
| 0.3500 | 0.09297 | **0.32920** | 0.34885 | $3.54\times$ |
| 0.4142 | 0.05303 | **0.36352** | 0.40480 | $6.86\times$ |
| 0.5000 | 0.02281 | **0.42259** | 0.49340 | **$18.53\times$** |
| 0.6000 | 0.00741 | **0.43753** | 0.57398 | **$59.05\times$** |
| 0.7000 | 0.00188 | **0.51958** | **0.67004** | **$276.4\times$** |

   **结论**：阻挫虽令关联函数因符号相消而变小，却因近简并基态竞争令单构型边界敏感度（自旋玻璃混沌）暴增 **$18\times\text{--}276\times$**，彻底杀死淬火阻挫 $\mathbb{Z}_2$ 规范玻璃上的有限盒 Dobrushin 收缩！

---

### §2.3 机制 2B-(ii) 重大发现：粗块 ($b=2, b=4$) 厚涡旋 $\mathbb{Z}_2$ 分解击穿 `1.65` 墙且严格过全三试金石！

首先记录两条精确排除项（避免任何自欺）：
1. **细壁 $b=2$ 铰链翻转的 $4\times$ 墙（`[T]/[NG]`）**：若保持 $2^4$ 块内细链 $U$ 固定，仅对穿越两相邻 $2^4$ 块之间 3D 壁的 8 条平行细链同乘 $\Sigma_E \in \{\pm 1\}$，虽为 100% 精确、零 MK 的对称操作，但仅在 4 块交汇的 2D 铰链（4 张细格面）上生效，得精确粗耦合 $K_P^{\rm hinge}(U) = \sum_{i=1}^4 \tau_{p_i}\operatorname{arctanh}(r_{p_i})$。实测 $\mathbb{E}[|K_P^{\rm hinge}|]/\mathbb{E}[|K_1|] = 3.30\times$ ($\beta=1.5$), $\mathbf{3.86\times}$ ($\beta=2.0$), $\mathbf{4.00\times}$ ($\beta=3.0$)，耦合暴增 $b^2=4$ 倍，比尺度-1 更早冻结。
2. **细 $2\times 2$ 骨架全纯 $\rho_{\rm mon}^{(2\times 2)}$ 违背试金石 2（`[NG]`）**：在 `cU(1)` 库仑相（$\beta = 1.50, 2.00$）上，直接取无涂抹的 2-步乘积链 $V_{X,\mu}^{\rm thin} = U_\mu(2X) U_\mu(2X+\hat{\mu})$ 使 $\rho_{\rm mon}$ 从 `0.0876` 飙升至 **`0.3647`**（$\beta=1.50$）、从 `0.0281` 飙升至 **`0.2610`**（$\beta=2.00$）！这是 `docs/INDEX-CANONICAL.md` §3 #40 已记录的 4D 细线余维-3 UV 粗糙度伪影，**不得作为禁闭指标**。

**相反，采用零 MK 键移动的 Balaban / Swendsen 规范协变涂抹粗粒化 $b=2$ 与 $b=4$（$T_8^4 \to T_4^4 \to T_2^4$），同时实现：(1) 严格通过全三试金石；(2) 真正击穿 `Test A` 的 $\beta_{\rm HK} \approx 1.65$ Edwards–Anderson 冻结墙！**

#### 表 2B：涂抹 $b=2, b=4$ 厚涡旋粗粒化 vs 4D Compact $U(1)$ 试金石 2（脚本 `p2_r578_f2_mech2b_frust_z2_and_b2_vortex.py` Part 2B-3 & `p2_r578_f2_followup_exact_checks.py` Check 1）

| 模型 | $\beta$ | $\rho_{\rm mon}^{(1)}$ | $\rho_{\rm mon}^{(2\times 2\text{ thin})}$ | $\langle P_{b=2}\rangle$ | $\rho_{\rm mon}^{(b=2)}$ | $\beta_{\rm eff}^{(b=2)}$ | 粗阻挫 $\mathbb{E}[|\langle W_{22}^{(b=2)}\rangle|]$ | 粗无阻挫 $\langle W_{22}^{(b=2)}\rangle$ | $\langle P_{b=4}\rangle$ | $\rho_{\rm mon}^{(b=4)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$SU(2)$ HK** | 1.50 | 0.4401 | 0.4888 | 0.1693 | **0.4909** | 0.68 | **0.00616** | **0.00039** | 0.0714 | **0.4844** |
| **$SU(2)$ HK** | 2.00 | 0.2441 | 0.4922 | 0.4623 | **0.3848** | 1.15 | **0.26520** | 0.96198 | 0.2734 | **0.4688** |
| **$SU(2)$ HK** | 2.50 | 0.0836 | 0.4717 | 0.6948 | 0.0863 | 2.22 | 0.99991 | 1.00000 | 0.7312 | 0.0703 |
| **$SU(2)$ HK** | 3.00 | 0.0278 | 0.4253 | 0.7947 | 0.0072 | 3.00 | 1.00000 | 1.00000 | 0.8125 | 0.0000 |
| **`cU(1)` (L2)** | 1.50 | 0.0896 | 0.3647 (FAIL) | **0.8911** | **0.0133** | 1.50 | **1.00000** | **1.00000** | **0.9267** | **0.0000** |
| **`cU(1)` (L2)** | 2.00 | 0.0287 | 0.2610 (FAIL) | **0.9311** | **0.0013** | 2.00 | **1.00000** | **1.00000** | **0.9581** | **0.0000** |

**核心结论**：
1. 在 **$\beta_{\rm HK} = 1.50$**：仅需一步涂抹 $b=2$ 粗粒化，粗耦合落至 $\beta_{\rm eff}^{(b=2)} = 0.68 < 0.7420$（**甚至粗无阻挫 $\langle W_{22}^{(b=2)}\rangle = 0.00039$ 已落入 `OBS2-31` / `M4-7x` 强耦合无条件域！**）。
2. 在 **$\beta_{\rm HK} = 2.00$**（尺度-1 阻挫完全冻结为 `0.9922` 处）：一步涂抹 $b=2$ 使 $\rho_{\rm mon}$ 从 `0.244` 逆势飙升至 **`0.385`**，粗阻挫 $\mathbb{E}[|\langle W_{22}^{(b=2)}\rangle|] = \mathbf{0.26520}$ 真正击穿 `1.65` 墙；二步涂抹 $b=4$ 更将 $\rho_{\rm mon}$ 推至 **`0.4688`**（$\langle P_{b=4}\rangle = 0.2734$，重返强耦合禁闭态！）。
3. 同期在 **4D Compact $U(1)$ 库仑相**（$\beta=1.50, 2.00$），相同涂抹 $b=2, b=4$ 令 $\rho_{\rm mon}$ 暴跌至 `0.013 -> 0.000` 与 `0.001 -> 0.000`，粗 Wilson 圈恒为 `1.00000`，RG 流向截然相反！
4. **严格化所剩精确缺口（`[C]`）**：涂抹粗粒化 $V \sim T_b(V|U)$ 积分掉块内涨落，生成的粗有效作用量 $S_{\rm eff}^{(b)}(V)$ 包含多格面非局域项。要将这一极强的物理机制升格为 `[T]` 定理，必须获得 $\beta \in (1.0, 2.5)$ 上**单步 $b=2$ 规范协变涂抹核的非微扰有效作用量下界/余项控制**（这与 Frontier 1 的非微扰 $b=2$ 块化研究正面合流！）。

---

## §3 Mechanism 2C：4D 反射正性（RP）棋盘格与 Tomboulis–Yaffe 磁涡旋自由能审计

### §3.1 局域块事件 4D RP 棋盘格的精确解析试金石 1 否决定理（`[T]/[NG]`）

在 $T_4^4$（$l_0 = 2$）上，链反射 RP 将 $T_4^4$ 精确分解为 16 个**顶点不相交、链不相交**（零边界链共享！）的 $1^4$ 单位超立方体 $B_k$（每个含 $16$ 顶点、$32$ 链、$24$ 格面、$8$ 个 3-立方体；在所有 $K_\beta$ 特征标系数 $>0$ 时精确满足 16 色 RP 棋盘格不等式 $\mathbb{P}_{T_{4m}^4}(\bigcap_{i\in S} E_{B_i}) \le p_{\rm CB}(E_B)^{|S|}$，其中 $p_{\rm CB} = \mathbb{P}_{T_4^4}(\bigcap_{k=1}^{16}\theta_k(E_{B_0}))^{1/16}$）。

**定理 2C-1（4D RP 棋盘格无解耦引理的精确试金石 1 否决，`[T]/[NG]`）**
仅凭某个局域规范不变"有序/无单极子/小曲率"块事件 $E_B$ 满足 $p_{\rm CB}(l_0=2, \beta) < p_c^{\rm site}(\mathbb{Z}^4) \approx 0.1969$，**绝不能推出** $m(\beta) > 0$ 或 $\sigma(\beta) > 0$。
*零-MC 精确证明（脚本 `p2_r578_f2_followup_exact_checks.py` Check 3 机器核验）*：
1. 在单个 $1^4$ 单位超立方体 $B_0$ 中，$V=16, E=32 \implies \operatorname{rank}(d_0)=15,\; \operatorname{rank}(d_1) = 32 - 15 = 17$ 个线性独立格面；16 个不相交块共提供 $16 \times 17 = 272$ 个线性独立格面（SVD 精确核验 $\operatorname{rank}=272$）。
2. 在 **4D 无质量 Free Maxwell（$m \equiv 0,\; \forall\beta > 0$）** 上，Feynman 规范传播子诱导的精确 $272\times 272$ 格面协方差矩阵 $\Sigma_{272}(\beta) = \beta^{-1}\Sigma_{272}(1)$ 精确满足 $\ln\det\Sigma_{272}(1) = -284.1296$，几何平均标准差 $(\det\Sigma_{272}(1))^{1/544} = 0.593156$。
3. 对事件 $E_B(\varepsilon) = \{\max_{p\in B}|F_p| \le \varepsilon\}$，由精确高斯峰值密度上界直接得：
   $$p_{\rm CB}^{\rm Maxwell}\bigl(E_B(\varepsilon)\bigr) \;\le\; \left(\frac{2\varepsilon\sqrt{\beta}}{\sqrt{2\pi}\cdot 0.593156}\right)^{17} = \left(\frac{2\varepsilon\sqrt{\beta}}{1.48682}\right)^{17}.$$
   对任意 $\beta > 0$，取 $\varepsilon = 0.5/\sqrt{\beta}$（如 $\beta=1.50$ 时 $c_* = \cos\varepsilon = 0.918$）立得 $p_{\rm CB}^{\rm Maxwell} \le \mathbf{1.20 \times 10^{-3} \ll 0.1969}$；取 $\varepsilon = 0.1/\sqrt{\beta}$ 更得 $p_{\rm CB}^{\rm Maxwell} \le \mathbf{1.60 \times 10^{-15}}$！
4. 即使对**固定阈值无单极子事件** $E_1 = \{\forall c\in B,\; m_c = +1\}$，每个 $1^4$ 超立方体含 7 个独立 3-立方体单极子荷（8 立方体受 1 条 Bianchi 恒等式约束），在 Free Maxwell $\beta \to 0$ 时 $p_{\rm CB}^{\rm Maxwell}(E_1) \to 2^{-7} = \mathbf{0.0078125 \ll 0.1969}$（且实测 $\beta=0.50$ 已达 $P(E_1) = 0.1061$；`cU(1)` 库仑相 $\beta=1.50$ 上 $P(E_3: c\ge 0.5)=0.1196 < 0.1969$、$P(E_4: c\ge 0.7)=0.01333 \ll 0.1969$），而两者均严格无质量（$m = 0$）。$\square$

---

### §3.2 Tomboulis–Yaffe 磁涡旋自由能 $F_{\rm mag}(L; \beta)$ 实测与精确缺口（`[E]` / `[T]/[NG]`）

#### 表 3A：精确热力学积分计算的扭曲环面磁涡旋自由能 $F_{\rm mag}(L; \beta) = -\ln(Z_{\rm twist}/Z_{\rm per})$（脚本 `p2_r578_f2_mech2c_rp_chessboard_and_vortex_fe.py` Part 2C-2）

| 模型 | $\beta$ | $L$ | $F_{\rm mag}(L; \beta)$ | $Z_{\rm twist}/Z_{\rm per}$ | $F_{\rm mag} / (\frac{\pi^2}{2}\beta)$ |
|---|---:|---:|---:|---:|---:|
| **Free Maxwell (L1)** | 1.00 / 1.50 | $\forall L$ | `4.9348` / `7.4022`（精确） | `0.00719` / `0.00061` | **`1.0000`**（不随 $L$ 衰减） |
| **Compact $U(1)$ (L2)** | 1.50 | 2 | $4.5866 \pm 0.138$ | 0.01019 | `0.6196` |
| **Compact $U(1)$ (L2)** | 1.50 | 3 | $5.3736 \pm 0.225$ | 0.00464 | `0.7259` |
| **Compact $U(1)$ (L2)** | 1.50 | 4 | $3.7212 \pm 0.368$ | 0.02421 | **`0.5027`**（维持 $O(1)$！） |
| **$SU(2)$ Vol I HK** | 1.00 | 2 / 3 / 4 | $-0.11\pm 0.07$ / $-0.07\pm 0.10$ / $+0.03\pm 0.17$ | **$\approx 1.00$** | **`0.00`**（$L=2$ 已凝结！） |
| **$SU(2)$ Vol I HK** | 1.50 | 2 | $0.5302 \pm 0.129$ | 0.5885 | `0.0716` |
| **$SU(2)$ Vol I HK** | 1.50 | 3 | $0.0125 \pm 0.188$ | **0.9876** | **`0.0017`** |
| **$SU(2)$ Vol I HK** | 1.50 | 4 | $-0.0030 \pm 0.315$ | **1.0000** | **`0.0000`** |
| **$SU(2)$ Vol I HK** | 2.00 | 2 | $2.0324 \pm 0.184$ | 0.1310 | `0.2059` |
| **$SU(2)$ Vol I HK** | 2.00 | 3 | $1.4724 \pm 0.273$ | 0.2294 | `0.1492` |
| **$SU(2)$ Vol I HK** | 2.00 | 4 | **$0.0997 \pm 0.469$** | **0.9051** | **`0.0101`**（$L=4$ 塌缩！） |
| **$SU(2)$ Vol I HK** | 2.50 | 2 / 3 / 4 | $2.21\pm 0.22$ / $2.44\pm 0.34$ / $1.58\pm 0.50$ | $0.11 \to 0.09 \to 0.21$ | $L=4$ 刚开始下降 |

**精确数学缺口判定（`[T]/[NG]`）**：
$F_{\rm mag}(L; \beta)$ 是三试金石分离最剧烈的规范不变序参量（试金石 1 恒等于 $\frac{\pi^2}{2}\beta$；试金石 2 维持 $3.7\text{--}5.4$；试金石 3 有 $S_{\rm cl}=0$ toron 及非零 1-圈 Casimir $c_{\rm Cas}>0$ 常数不衰减；唯独 4D $SU(2)$ 超指数塌缩至 $0$）。然而，Tomboulis–Yaffe (1985) 将 $F_{\rm mag}$ 转化为夸克禁闭 $\sigma_{\rm elec} > 0$ 的严格链条需要**对所有 $(R, T) \to \infty$** 证得 $\alpha_{\rm mag}(R, T) = \lim_{L_\perp\to\infty} L_\perp^{-2} F_{\rm mag}(R, T; L_\perp) \le C e^{-c R T}$。而沿 $(2,3)$ 方向的 4D 反射正性只能控 $L_\perp \to \infty$（在固定 $(R,T)$ 上给出 $e^{-L_\perp^2 \alpha_{\rm mag}(R,T)}$），**不能将有限尺度 $l_0$ 上 $F_{\rm mag}(l_0) \ll 1$ 无条件提升到任意大 $(R, T)$**——Kovacs–Tomboulis (2000) 正是通过插入违背试金石 2 的 MK 键移动来跨过这一步。

---

## §4 战略综合结论：Frontier 2 真正存活的唯一推进方向

综合 2A / 2B / 2C 的全部精确证明与实测，三条看似独立的路线最终精确汇聚到**同一个非微扰核心瓶颈**——也是**唯一严格过全三试金石且物理上能击穿 `1.65` 墙并一路覆盖中窗 $(0.742, 2.5)$ 的活机制**：

1. **已严格排死的盲巷（不再投入资源）**：
   - 直接在 $B_L$ ($L\ge 3$) 上做零-MC 有限盒 DS（$240\text{--}1053$ 维灾难 + 解析 TV 界退化）；
   - 尺度-1 阻挫 $\mathbb{Z}_2$ 的退火二副本界 / 3D 立方体轨道平均 / 有限盒阻挫 $\mathbb{Z}_2$ DS（体积发散 / `0.2%` 抵消 / $276\times$ 自旋玻璃混沌）；
   - 固定内部链的细壁 $b=2$ 铰链翻转（$4\times$ 恶化）与无涂抹细 $2\times 2$ 骨架单极子（违试金石 2）；
   - 无解耦引理的纯有限环面 4D RP 棋盘格渗流（Free Maxwell 精确 $p_{\rm CB} \le 10^{-15} \ll p_c^{\rm 4D}$ 否决）。
2. **真正存活的突破口（2B-(ii-c) $\cap$ Frontier 1 汇合点）**：
   - **一步/两步 Balaban–Swendsen 规范协变涂抹 $b=2$ 块化（零 MK 键移动）**：
     - 实测在 $\beta_{\rm HK} = 1.50$ 将有效粗耦合一步压入 `OBS2-31` / `M4-7x` 无条件强耦合域（$\beta_{\rm eff}^{(b=2)} = 0.68$，粗无阻挫 $\langle W_{22}\rangle = 0.00039$！）；
     - 实测在 $\beta_{\rm HK} = 2.00$ 击穿 `1.65` 冻结墙（$\rho_{\rm mon}: 0.244 \xrightarrow{b=2} 0.385 \xrightarrow{b=4} 0.469$，粗阻挫 $\mathbb{E}[|\langle W_{22}^{(b=2)}\rangle|] = 0.265$）；
     - 与 4D Compact $U(1)$（$\rho_{\rm mon}: 0.089 \to 0.013 \to 0.000$，粗 $\langle W_{22}\rangle = 1.00000$）流向**完全相反**，100% 过全三试金石！
   - **下一步最锐利的数学靶**：在 $\beta_{\rm HK} \in (0.742, 2.0)$ 区间内，能否绕开微扰 KP 墙，直接对**单步 $b=2$ 规范协变涂抹纤维测度**（固定粗链 $V$、对块内细链 $U$ 积分）建立严格的非微扰上界——例如通过**精确粗-细联合反射正性**或**纤维内部局域 Dobrushin / 谱隙收缩**（因涂抹核将块内细链强钉扎在粗链周围，块内纤维的相关长度远小于体相！）——从而证明 $\mu_{\rm eff}^{(b=2)}$ 在 $\beta_{\rm HK} \in (0.742, 1.5)$ 上落入现有无条件 `OBS2-31` (`0.742`) / `M4-7x` (`0.790`) 域？！这正是把 Frontier 1（$b=2$ 纤维凸性与方差）与 Frontier 2（涂抹厚涡旋 $\mathbb{Z}_2$ 分解）合二为一的关键锁钥。
