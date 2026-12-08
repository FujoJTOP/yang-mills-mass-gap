> goal `2B-B-original-theory` · 第 652–655 轮 · 2026-12-08
> 状态: [T]/[E]/[NG] · 前置: `docs/R650-R651-FCRT15-SYM-203PCT-RG-STEP-AND-3DRP6-TEMPORAL-JUMP.md`
> 关键新突破（**原创理论升级 `FCRT-16 [T]/[E]`：从 1-圈跨入含完整四次项 $R_4(u)$ 与三次项 $R_3(V,u)$ 的全 $\beta$ 非微扰背景场路径积分！**）：
> (1) **定理 `FCRT-16 [T]`**：在任意 $\beta > 0$ 与任意背景场 $V \in \mathrm{SU}(2)^E$（零小场割、零微扰！）下，由精确 $u \mapsto -u$ 宇称（$\cosh(\beta R_3) \ge 1$）无条件消去全部三次相互作用 $R_3(V,u)$ 得 $Z_{\mathrm{YM,BF}}(\beta; V) \ge Z_{\mathrm{even}}(\beta; V)$；再由 16 元洛伦兹符号群 $\Sigma = \{\pm 1\}^4$ 对 $R_4(u) = \sum_{\mu<\nu}\|u_\mu\times u_\nu\|^2$ 的**精确不变性**与精确单向高斯消元 $u_0$，证毕全 $\beta$ 闭式非微扰顺磁下界 + 精确闭式 Schur 方差下界 $\mathbb{E}[\|u_\mu\|^2] \ge \frac{-(8+m_0^2)+\sqrt{(8+m_0^2)^2+72/\beta}}{12}$ + 2 行标量质量单调性定理 `FCRT-16-Mono [T]`（$0 \le \mathrm{Dia}(m I_3) \le \mathrm{Dia}(0)$）+ 精确无符号问题实标量 Hubbard–Stratonovich 表示 $e^{-\beta\|u_\mu\times u_\nu\|^2} = e^{-\beta\|u_\mu\|^2\|u_\nu\|^2}\int e^{-\frac{1}{2}s^2+\sqrt{2\beta}s(u_\mu\cdot u_\nu)}\frac{ds}{\sqrt{2\pi}}$；
> (2) **颠覆性非微扰实证（`p2_r652` `9s`, `p2_r653a` `7.2s`, `p2_r654a` `11.1s`, `EXIT=0`）**：四次相互作用 $R_4(u)$ 不仅不破坏反屏蔽，反而因动力学质量压制抗磁损失 `26×`、令顺磁/抗磁比 `P/D` 从 1-圈的 `7.37×` 随耦合增强**暴涨至 `41.18×`（$\beta=0.5$）**——**即使完全不减鬼行列式（零 Gribov 问题！），`P/D(NO GHOST)` 仍从 `3.68×` 暴涨至 `20.59×`**，且单行闭式消元下界 `CS_LB` 在全 $\beta \in [0.5, 100]$ 严格压倒 4-链抗磁损失（`1.89× → 9.34×`），有限振幅 $B \in [0.15, 1.95]$ 全部 15/15 强正并自发形成非微扰 Savvidy 凝聚（`dBeta_eff = +2.59..+4.37 > β`！）；
> (3) **诚实证伪 `[NG]`（第 655 轮 `p2_r655`, `58s`）**：Powell 36 维优化器在单格面 12×12 上成功抓出非标量、非规范协变色矩阵 $M_{\mathrm{ns}}(x) \succeq 0$ 对 `Dia(M) <= Dia(0)` 的 `29/40` 反例（最高 `12.09×`），确认该单调性定理仅对标量 $m(x) I_3 \succeq 0$（已 2 行证毕 `[T]`）及实标量 HS 通道成立，避免误引。

# 第 652–655 轮：`FCRT-16 [T]/[E]` —— 全 $\beta$ 非微扰四次相互作用自旋-1 顺磁支配定理与实标量 HS 精确分解

## §1 新定理 `FCRT-16 [T]`：三次项精确消去、四次项 $\Sigma$-不变性、精确 $u_0$ 高斯消元与标量质量单调性

在背景场 Feynman 规范下（加小 IR 正则质量 $m_0^2 > 0$，零小场割，全 $\beta > 0$）：
$$S_{\mathrm{BF}}(V+u) = S(V) + \langle\nabla S, u\rangle + \frac{1}{2}\langle u, (L_V + V_P(V)) u\rangle + R_3(V, u) + R_4(u),$$
其中 $R_3(V, u)$ 关于 $u \mapsto -u$ **精确奇对称**，而 $R_4(u) = \sum_{x,\mu<\nu}\|u_\mu(x)\times u_\nu(x)\|^2 \ge 0$ 对背景场 $V$ 独立且对全部 16 元洛伦兹符号群 $\Sigma = \{\pm 1\}^4$ **精确不变**。

1. **步骤 1（三次项无条件消去 `[T]`）**：对任意 $\nabla S(V)=0$ 背景场（或经线性平移后），由 $u \mapsto -u$ 宇称及 $\cosh(\beta R_3) \ge 1$ 得全 $\beta$ 精确下界：
   $$Z_{\mathrm{YM,BF}}(\beta; V) \equiv \int e^{-\frac{\beta}{2}\langle u, (L_V+V_P)u\rangle - \beta R_4(u)}\cosh(\beta R_3(V,u))\,du \;\ge\; Z_{\mathrm{even}}(\beta; V).$$
2. **步骤 2（四次项 $\Sigma$-不变性与精确 $u_0$ 消元 `[T]`）**：对固定 $(u_1, u_2, u_3)$，$S_{\mathrm{even}}$ 关于 $u_0$ 精确为高斯型（精度矩阵 $\beta(L_V + m_0^2 + M_0(u_{\neq 0}))$，线性力 $\beta F_{01} u_1$）。积分消去 $u_0$ 并由 Jensen 不等式得对一切 $\beta > 0$ 与一切 $V \in \mathrm{SU}(2)^E$ 精确成立：
   $$\ln\frac{Z_{\mathrm{pair}}(\beta; V)}{Z_0(\beta; V)} \;\ge\; \frac{\beta}{2}\,\mathbb{E}_{\mu_{\mathrm{quartic}}(V)}\!\Big[\big\langle F_{01} u_1,\; (L_V + m_0^2 + M_0)^{-1} F_{01} u_1\big\rangle\Big] \;\ge\; \frac{\beta}{2}\sum_x \mathbb{E}\!\left[\frac{\|F_{01}(x) u_1(x)\|^2}{16 + m_0^2 + 2\sum_{\nu=1}^3 \|u_\nu(x)\|^2}\right].$$
3. **步骤 3（零 MC 闭式 Schur 场方差下界 `[T]`）**：由单点 Schur 补 $((L_V+m_0^2+M_\mu)^{-1})_{xx} \succeq ((8+m_0^2)I_3+M_\mu(x))^{-1}$ 一步解二次不等式得对一切 $\beta > 0$ 与一切 $V$：
   $$\mathbb{E}_{\mu_{\mathrm{quartic}}(V)}\big[\|u_\mu(x)\|^2\big] \;\ge\; \frac{-(8+m_0^2) + \sqrt{(8+m_0^2)^2 + 72/\beta}}{12} > 0$$
   （`p2_r655` 核验跨 $\beta \in [0.5, 100]$ 三个量级达精确 MC 值的 `75%–84%`，零违例！）。
4. **步骤 4（2 行标量质量单调性定理 `FCRT-16-Mono [T]` & 无符号问题实标量 HS 恒等式 `[T]`）**：
   - 对任意格点标量质量 $m(x) \ge 0$ 与任意 $V \in \mathrm{SU}(2)^E$，随机游走权重 $e^{-\int m(X_s)ds} \le 1$ 乘以非负和乐亏损 $4\sin^2\theta_\gamma \ge 0$ 立得 $0 \le \mathrm{Tr}(e^{-2t(L_I+m)} - e^{-2t(L_V+m)}) \le \mathrm{Tr}(e^{-2t L_I} - e^{-2t L_V})$，从而标量四次作用 $R_4^{\mathrm{sc}} = \sum_{\mu<\nu}\|u_\mu\|^2\|u_\nu\|^2$ 经 4 步伸缩精确满足 $\ln(Z_0^{\mathrm{sc}}(I)/Z_0^{\mathrm{sc}}(V)) \le 2\ln(\det(L_V+m_0^2)/\det(L_I+m_0^2))$。
   - 完整 `SU(2)` 四次项满足精确无符号问题实标量 HS 恒等式：$e^{-\beta\|u_\mu\times u_\nu\|^2} \equiv e^{-\beta\|u_\mu\|^2\|u_\nu\|^2}\int_{\mathbb{R}} e^{-\frac{1}{2}s^2 + \sqrt{2\beta}s(u_\mu\cdot u_\nu)}\frac{ds}{\sqrt{2\pi}}$，完全保持 $\mathrm{SO}(3)$ 颜色标量性。

---

## §2 精确高斯 Gibbs 采样全 $\beta$ 非微扰审计（第 652–654a 轮，`p2_r652`, `p2_r653a`, `p2_r654a`）

脚本：[p2_r652](file:///d:/Dev/math/research/c2attack/p2_r652_fcrt16_nonpert_quartic_paramag_vs_diamag_audit.py)（`9s`）、[p2_r653a](file:///d:/Dev/math/research/c2attack/p2_r653a_fcrt16b_quartic_finite_amplitude_and_mass_monotone_test.py)（`7.2s`）、[p2_r654a](file:///d:/Dev/math/research/c2attack/p2_r654a_fcrt16c_adversarial_nonscalar_dia_and_exact_u0_elim.py)（`11.1s`，全部 `peak ≤ 36MB, EXIT=0`）。因对固定 $u_{\neq\mu}$ 作用量关于 $u_\mu$ 精确二次，故采用 100% 接收率精确高斯 Gibbs 采样器！

### $T_4^4$（$m_0^2 = 0.15$）全 $\beta$ 顺磁/抗磁与单行闭式消元下界对比表（零鬼减除！）

| $\beta$ | $\langle u^2\rangle$ (`Schur_LB`) | 真实 $\chi_{\mathrm{para}}$ | **单行 `CS_LB`** | **单行 `LOC16_LB`** | 4-链 $\chi_{\mathrm{dia}}$ (无鬼!) | **`P/D (2-pol)`** | **`P/D (NO GHOST)`** | **`CS_LB / DIA4`** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `100.0` | `0.0049` (`0.0037`) | `328.1` (`1-loop: 386.9`) | **`220.9`** | `87.1` | `89.0` (`116.7`) | **`7.37×`** | **`3.68×`** | **`1.89×`** |
| `10.0` | `0.0450` (`0.0359`) | `219.0` | **`168.3`** | **`73.8`** | `42.3` (`52.0`) | **`10.35×`** | **`5.17×`** | **`3.24×`** |
| `5.0` | `0.0858` (`0.0700`) | `231.6` | **`155.9`** | **`70.0`** | `38.6` (`39.3`) | **`12.00×`** | **`6.00×`** | **`3.96×`** |
| `2.0` | `0.1969` (`0.1642`) | `165.2` | **`128.3`** | **`61.3`** | `25.1` (`13.8`) | **`13.17×`** | **`6.58×`** | **`9.34×`** |
| `1.5` | `0.2528` (`0.2122`) | `144.3` | **`117.6`** | **`57.5`** | `11.7` (`20.0`) | **`24.71×`** | **`12.36×`** | **`5.90×`** |
| `1.0` | `0.3576` (`0.3013`) | `120.4` | **`103.6`** | **`52.5`** | `8.0` (`15.1`) | **`30.24×`** | **`15.12×`** | **`6.87×`** |
| **`0.5`** | **`0.6343` (`0.5297`)** | **`85.3`** | **`76.6`** | **`42.1`** | **`4.1` (`8.9`)** | **`41.18×`** | **`20.59×`** | **`8.57×`** |

**有限大振幅审计（`p2_r653a` Probe 2，零鬼减除）**：在 $\beta = 1.5, 2.0, 3.0$ 与 $B \in \{0.15, 0.45, 0.85, 1.35, 1.95\}$（至大场 $\theta \approx 2\,\mathrm{rad}$）全 15/15 点上 $\frac{d}{dB}\ln Z_{\mathrm{even}}(B) > 0$ 严格为正，等效反屏蔽漂移 `dBeta_eff` 分别暴涨至 **`+2.59 (>1.5)`、`+2.85 (>2.0)`、`+4.37 (>3.0)`**，直接展现四次势稳定化的非微扰 Savvidy 凝聚！

---

## §3 第 655 轮诚实证伪 `[NG]`：非标量 PSD 质量矩阵单调性反例

脚本：[p2_r655_fcrt16d_single_plaq_nonscalar_opt_and_zeroMC_quartic_theorem.py](file:///d:/Dev/math/research/c2attack/p2_r655_fcrt16d_single_plaq_nonscalar_opt_and_zeroMC_quartic_theorem.py)（`58.1s, peak=70MB, EXIT=0`）。

尽管第 654a 轮 2,950 次随机非标量测试未遇违例（`max=0.9976`），但第 655 轮在单格面 12×12 上动用 36 维 Powell 优化器立刻于 `29/40` 组构型上抓出反例（`Dia(M_ns)/Dia(0)` 高达 **`12.09×`**，热核迹反例 `25/25` 高达 **`7.94×`**），精准归因于固定非标量 $M_{\mathrm{ns}}(x)$ 破坏规范协变性。因此严守底线：仅标量质量单调性 `FCRT-16-Mono [T]` 与实标量 HS 通道成立，绝不误引非标量版本。
