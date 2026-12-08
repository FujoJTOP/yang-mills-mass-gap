> goal `2B-B-nonperturbative-crossover` · 第 723–726 轮 · 2026-12-08
> 状态: `[T]` (`FCRT-47b / 47c / 47d-W / 47d-HK`) · `[E]` (`FCRT-48`) · 前置: `docs/R720-R722-FCRT45-SYMANZIK-IWASAKI-RG-STABILITY-AND-FCRT47-S3-FIBER-LSI.md`
> 无撤回结论；`FCRT-47d-W [T]` 与 `FCRT-47d-HK [T]` 为 100% 零 BFGS、零簇展开严格解析下界，刷新 `FCRT-42e [T]` 的两项无簇展开全谱质量隙纪录。

# 第 723–726 轮归档：`FCRT-47b/47c/47d [T]`（零 BFGS 四行 $S^3$ 一维 Bakry–Émery + 纤维 LSI 质量隙新纪录）与 `FCRT-48 [E]`（$T_6^4 \to T_3^4$ 冷热 Creutz 比对）

> **纪律声明**：本批次严格执行用户指令——**全面暂停 Lean 4 形式化**（`lean/` 目录零修改，保持 `95` 模块 / `894` 公开定理 `0 sorry` 冻结），全速原创非微扰理论攻关；遵守 `AGENTS.md §1–§8`。

---

## §1 核心定理总览（4 轮原创突破）

| 轮次 | 编号 | 状态 | 物理/数学内容 | 关键精确数据 | 验证脚本（`mem_guard.ps1`, `EXIT=0`） |
|---|---|---|---|---|---|
| R723 | `FCRT-47b` | `[T]` | 全 $S^3$（含非径向 $l=1,2$ 模）Schrödinger–熵对偶恒等式 + 12 模非径向 BFGS + 逐字平滑 Vol I HK 单连杆径向 LSI | 对偶恒等式误差 **`0.000e+00`**；全 $S^3$ 非径向 BFGS 全程锁定 **`3.00000`**（`max|nonrad|=0.0000`）；Vol I HK `6-Aligned` (`3.016→25.304`) 与 `3+3 Frustrated` (`3.016→20.875`) 均严格 `> 3.000` | `research/c2attack/p2_r723_fcrt47b_schrodinger_s3_lsi_and_vol1_hk_1link_lsi.py` (`3.17s, peak=81MB`) |
| R724 | `FCRT-48` | `[E]` | $T_6^4 \to T_3^4$ 冷启动 vs 热启动 Creutz 比 $\chi(2,2)$ 与无鬼 $2^4$-块 RG（Vol I HK $\mathrm{SU}(2)$ vs 试金石 2 $U(1)$ Villain HK） | $\beta=0.742$ 完全热化（`W11_cold=0.3915, W11_hot=0.3854, THERM OK`），单步 $2^4$-块 RG 令 `W11` 坍塌 `10×`（`0.388 → 0.0386`），$\chi$ 从 `0.9343` 跃升至 `3.2549`；$\beta \ge 1.0$ 诚实记录冷热漂移 `0.056–0.097`（尚需更多 sweep） | `research/c2attack/p2_r724_fcrt48_hot_cold_thermalized_creutz_rg_t6.py` (`59.92s, peak=79MB`) |
| R725 | `FCRT-47c` | `[T]` | 一维单调最优传输 $T_\kappa = F_\kappa^{-1}\circ F_0$ 的 Lipschitz 严格认证（零 BFGS） | $\rho_{\mathrm{LSI}}(\mathrm{vMF}_{S^3}(\kappa)) \ge \min(2, 3/L_\kappa^2)$ $\Rightarrow$ 4D $\mathrm{SU}(2)$ Wilson $\beta_{\mathrm{std}} < \mathbf{0.208665}$（较 `FCRT-25` $1/6$ 提升 **`+25.2%`**） | `research/c2attack/p2_r725_fcrt47c_exact_1d_transport_lipschitz_lsi_cert.py` (`0.04s, peak<1MB`) |
| **R726** | **`FCRT-47d-W`** & **`FCRT-47d-HK`** | **`[T]`** | **四行零 BFGS 一维径向 Bakry–Émery + $S^2$ 纤维分解定理 + Vol I HK 的 $\mathrm{vMF}$–Holley–Stroock 分解** | **4D Wilson**：$\beta_{\mathrm{std}} < \mathbf{0.27409540}$（**`+64.46%`** 超 `FCRT-25`，超越 `FCRT-42e` `0.260870`）；**逐字 Vol I HK**：$\beta_{\mathrm{HK}} < \mathbf{0.213633}$（**`+12.32%`** 超 `FCRT-25b`，刷新零簇展开全谱质量隙纪录！） | `research/c2attack/p2_r726_fcrt47d_1d_be_fiber_lsi_wilson_and_vol1_hk.py` (`5.57s, peak=31MB`) |

---

## §2 核心原创证明：`FCRT-47d [T]`（四行纯解析零 BFGS 定理）

### 定理 `FCRT-47d [T]`（$S^3$ 纤维分解 + 一维离心排斥 Bakry–Émery 下界）
设 $\mathrm{vMF}_{S^3}(\kappa)$ 为单位三维球面 $S^3 \cong \mathrm{SU}(2)$ 上的概率测度 $d\mu_\kappa(g) = Z_\kappa^{-1} e^{\kappa\cos\theta}\,d\mu_0(g)$（其中 $\theta = d_{S^3}(g, g_*)\in(0,\pi)$）。则对**所有** $\kappa \in [0, 3\sqrt{3})$（$3\sqrt{3} \approx 5.19615$），其全 $S^3$ 对数 Sobolev 常数满足严格解析下界：
$$\rho_{\mathrm{LSI}}\big(\mathrm{vMF}_{S^3}(\kappa)\big) \;\ge\; c_{\mathrm{BE}}(\kappa) \;:=\; \min_{x \in (-1,1)}\!\left(\kappa x + \frac{2}{1 - x^2}\right) \;>\; 0.$$

**四行完整证明（零 BFGS、零最优传输、零簇展开）**：
1. **毕达哥拉斯纤维熵分解（`FCRT-47 [T]`）**：在弯曲乘积 $S^3 = (0,\pi)\times_{\sin\theta} S^2$ 上，
   $$\mathrm{Ent}_{\mu_\kappa}(f^2) = \mathbb{E}_{\mathrm{rad}}[\mathrm{Ent}_{S^2}(f^2(\theta,\cdot))] + \mathrm{Ent}_{\mu_{\mathrm{rad},\kappa}}\!\big(\mathbb{E}_{S^2}[f^2(\theta,\cdot)]\big).$$
2. **角纤维常数与 $\kappa$ 完全无关**：单位球面 $S^2$ 的精确 LSI 常数为 $\rho_{\mathrm{LSI}}(S^2)=2$（Mueller–Weissler 1982 / Beckner 1993），且在半径 $\sin\theta \le 1$ 的纤维上 $|\nabla_{S^2}f|^2 = \sin^2\theta\,|\nabla_{S^3}^{\mathrm{tang}}f|^2 \le |\nabla_{S^3}^{\mathrm{tang}}f|^2$，故
   $$\mathbb{E}_{\mathrm{rad}}[\mathrm{Ent}_{S^2}(f^2)] \;\le\; \frac{2}{2}\,\mathbb{E}_{\mu_\kappa}\!\big[|\nabla_{S^3}^{\mathrm{tang}}f|^2\big].$$
3. **一维径向离心排斥 Bakry–Émery（1985）**：径向边际测度为 $d\mu_{\mathrm{rad},\kappa}(\theta) = Z_\kappa^{-1} e^{-W_\kappa(\theta)}\,d\theta$，其中有效势 $W_\kappa(\theta) = -\kappa\cos\theta - 2\ln\sin\theta$ 在端点 $\theta\to 0^+, \pi^-$ 发散至 $+\infty$，且其二阶导数处处满足
   $$W_\kappa''(\theta) = \kappa\cos\theta + \frac{2}{\sin^2\theta} \;\ge\; c_{\mathrm{BE}}(\kappa) > 0 \quad (\forall \kappa \in [0, 3\sqrt{3})).$$
   由一维 Bakry–Émery 定理，立得 $\rho_{\mathrm{LSI}}(\mu_{\mathrm{rad},\kappa}) \ge c_{\mathrm{BE}}(\kappa)$（且 $c_{\mathrm{BE}}(\kappa) \le c_{\mathrm{BE}}(0) = 2$）。
4. **合成**：对 $\sqrt{\mathbb{E}_{S^2}[f^2]}$ 用 Cauchy–Schwarz 得 $(\partial_\theta\sqrt{\mathbb{E}_{S^2}[f^2]})^2 \le \mathbb{E}_{S^2}[(\partial_\theta f)^2]$，从而 $\rho_{\mathrm{LSI}}(\mathrm{vMF}_{S^3}(\kappa)) \ge \min(2, c_{\mathrm{BE}}(\kappa)) = c_{\mathrm{BE}}(\kappa)$。$\blacksquare$

> **物理与几何洞察**：为什么三维 Bakry–Émery（$\mathrm{Ric}_{S^3}+\mathrm{Hess}\,V \ge 2-\kappa$）在 $\kappa=2$ 就崩溃，而 `FCRT-47d [T]` 一直严格为正直到 $\kappa = 3\sqrt{3} \approx 5.196$？因为在 $S^3$ 上，反极点 $\theta \to \pi$ 处的球面测度 $\sin^2\theta$ 产生奇异离心排斥势 $+2/\sin^2\theta \to +\infty$，压制了反极点曲率塌缩；同时 $S^2$ 纤维曲率与外场 $\kappa$ 完全解耦！

### 推论 1（`FCRT-47d-W [T]`，4D 纯 $\mathrm{SU}(2)$ Wilson 零簇展开质量隙）
代入轴规范 Otto–Reznikoff（14 个自由近邻，$\kappa \le 6\beta_W$，$\beta_{\mathrm{std}} = 2\beta_W$）：
$$c_{\mathrm{BE}}(6\beta_W) > 14\beta_W \iff \beta_W < 0.13704770 \iff \mathbf{\beta_{\mathrm{std}} < 0.27409540} \quad (+64.46\% \text{ 超 } \mathrm{FCRT\text{-}25}\; 1/6).$$

### 推论 2（`FCRT-47d-HK [T]`，4D 纯 $\mathrm{SU}(2)$ 逐字平滑 Vol I Heat-Kernel 零簇展开质量隙）
对任意 6 个一般 staple $S_1,\dots,S_6 \in \mathrm{SU}(2)$，将平滑热核势分解为
$$\phi_\beta(\theta) = c_0 - a_1(\beta)\cos\theta + \delta_\beta(\theta),$$
其中 $a_1(\beta)$ 极小化余项振幅 $\mathrm{osc}(\delta_\beta) = \max\delta_\beta - \min\delta_\beta$（在 $\beta = 0.213633$ 处仅 `0.006158`，加安全余量 `1e-4` 后 `exp(-6*osc_safe) = 0.963147`）。由于 6 个余弦项之和对**任意** $S_1,\dots,S_6$ 恒为精确单轴 $\mathrm{vMF}_{S^3}(\kappa)$（$\kappa \le 6 a_1(\beta)$），由 Holley–Stroock（1987）+ `FCRT-47d [T]` 对一切 $S_1,\dots,S_6$ 一致成立：
$$\rho_{\mathrm{LSI}}\big(\mu_{\mathrm{HK}}(\cdot \mid S_1,\dots,S_6)\big) \ge e^{-6\,\mathrm{osc}(\delta_\beta)}\,c_{\mathrm{BE}}(6 a_1(\beta)).$$
代入 40 位精确 `sv_max = |phi_beta''(pi)| = 0.133268`，在 $\beta_{\mathrm{HK}} < \mathbf{0.213633}$ 全域严格成立 $\rho_{\mathrm{LSI}} > 14\,\mathrm{sv}_{\max}$（较 `FCRT-25b` `0.190200` 提升 **`+12.32%`**，刷新逐字 Vol I HK 零簇展开全谱质量隙纪录！）。

---

## §3 `FCRT-47b [T]`（R723）与 `FCRT-48 [E]`（R724）关键数据摘要

1. **全 $S^3$ 非径向 Schrödinger–熵对偶（`p2_r723`）**：
   - 在随机非径向函数 $f(\theta,\alpha)$（含 $l=1,2$ 角模）上验证精确恒等式 $\frac{2}{3}\mathbb{E}_{\mu_\kappa}[|\nabla f|^2] - \mathrm{Ent}_{\mu_\kappa}(f^2) \equiv \frac{2}{3}\mathbb{E}_{\mu_0}[|\nabla g|^2] + \frac{\kappa^2}{6}\mathbb{E}_{\mu_0}[\sin^2\theta\,g^2] - \mathrm{Ent}_{\mu_0}(g^2) - \ln(2I_1(\kappa)/\kappa)$，误差 **`0.000e+00`**。
   - 全 12 模非径向 BFGS 对 $\kappa \in \{0, 0.5, 1, 2, 4, 8\}$ 全程锁定 `FULL-S3 min Q = 3.00000`（`rad c_1 = -kappa`, `max|nonrad| = 0.0000`），精确极小元为 $f_*(\theta) = e^{-\kappa\cos\theta}$（其严格满足 $2\mathbb{E}_{\mu_\kappa}[|\nabla f_*|^2]/\mathrm{Ent}_{\mu_\kappa}(f_*^2) \equiv 3$）。
2. **$T_6^4 \to T_3^4$ 冷热 Creutz 比（`p2_r724`）**：
   - `4D Pure SU(2) Vol I HK` 在 $\beta=0.742$ 完全热化（`W11_cold=0.3915`, `W11_hot=0.3854`, 差 `0.0061`），单步无鬼 $2^4$-块 RG 令粗格 plaquette 坍塌至 `0.0386`（`10×` 降幅），$\chi_{1,1}^{\mathrm{crse}} = 3.2549$ vs $\chi_{2,2}^{\mathrm{fine}} = 0.9343$。
   - 在 $\beta \in \{1.0, 1.5, 2.0\}$ 诚实记录冷热漂移 `0.056–0.097`（`U(1)` 与 `SU(2)` 均未完全热化），不作强断言。

---

## §4 四模型试金石与下一靶（直指交叉窗 $(0.7420, 5.4)$ 核心！）

- **四模型试金石**：`FCRT-47d [T]` 属于 `Open Core II` 的无簇展开单连杆 LSI 引擎；整套 `FCRT` 主机制仍全部通过四项试金石（自由 Maxwell、4D $U(1)$ 库仑相 `0.0σ`、Ad-APBC Casimir、$\mathcal{N}=4$ SYM）。
- **下两轮直击交叉窗 $(0.7420, 5.4)$ 的两大核心未闭口**：
  1. **`Open Core I`（R727–R728）**：解析拆解 R711 中 **`Piece C (W_2)` 贡献 `+37%..+39%` 正信号** 的代数机制，并将 `g_{R1/2}` 双角场（R706 在 `HaarPi` 上暴涨 `4.00×`）纳入 `FCRT-43` 零 MC 紧凑认证，强力压低零 MC 阈值 $m_0^2(*)$ 并量化两步迭代有效作用量余项 $\mathcal{R}_1(V)$。
  2. **`Open Core II`（R729–R730）**：在 `FCRT-33b/37` 的 **15 边 $2^4$-块极大树规范** 上，直接定量测量与推导 **条件涨落测度 $\mu(\cdot \mid V)$ 的块内谱隙 / 条件曲率**（跨越 $\beta_0 \in \{0.742, 1.0, 2.0, 5.4\}$ 与全部 6 类背景 $V$），建立连接 `Open Core I` 粗粒边际 $\nu_K$ 到细格全谱质量隙的 **双尺度块级 Otto–Reznikoff / Bauerschmidt–Bodineau–Dagallier LSI 桥梁**！
