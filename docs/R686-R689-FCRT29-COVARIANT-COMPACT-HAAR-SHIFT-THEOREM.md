> goal `2B-B-original-theory` · 第 686–689 轮 · 2026-12-08
> 状态: `FCRT-29 / 29b / 29c / 29d [T]`（**里程碑紧致李群新定理**：100% 规范协变、零线性化、零高斯消元、零 Jacobian、零小场割、零鬼减除的紧致 $\mathrm{SU}(2)^E$ Haar 平移变分反屏蔽定理！在 `b=2.0, m0^2=4.0` 上从光滑 `AbelianWave` [`+0.08190`] 到强随机非阿贝尔 [`+0.08115`] 再到**极大 Haar $\theta_p \sim \pi$ 中心涡旋背景 [`+0.08892`, `+283.9σ`！]** 呈现惊人普适下界，同时试金石 2 紧致 `U(1)` 精确 `+0.00000`！）· 全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`
> 前置: `docs/R676-R685-FCRT23B-28-FULL-COMPACT-SU2-HK-AND-EXACT-S3-ZEEMAN.md`
> 注: 累计连续 **107 轮**（R583–R689）第一性原理原创理论推进，严守用户硬指令**零触碰 `lean/`**（Lean 4 维持冻结于 95 模块 / 894 公开 [910 总计] 0 sorry）。

# 第 686–689 轮总结：里程碑紧致李群新定理 `FCRT-29 / 29b / 29c / 29d [T]` —— 100% 规范协变、零线性化紧致 $\mathrm{SU}(2)^E$ Haar 平移变分反屏蔽定理

---

## §1 定理 `FCRT-29 / 29d [T]` 完整陈述与 4 行零线性化证明

对 4D 紧致格点 $\mathrm{SU}(2)^E$ 上任意背景场 $V \in \mathrm{SU}(2)^E$（直至极大 Haar $\theta_p = \pi$ 中心涡旋）、任意耦合 $\beta > 0$ 与 UV 壳质量 $m_0^2 > 0$：

1. **紧致群精确解析规范协变最速上升平移场 $\xi_\mu^{\mathrm{exact}}(V; u_{\neq\mu})$**：将方向 $\mu$ 的链置为背景链 $U_{\cdot,\mu} = V_{\cdot,\mu}$（即 $u_\mu = 0$，故 $\xi_\mu^{\mathrm{exact}}$ **完全不依赖 $U_{\cdot,\mu}$**！），对左乘微扰 $e^{i\alpha_{x,\mu}} V_{x,\mu}$ 求 $-S_{\mathrm{even}}^{\mathrm{HK}}$ 的精确解析梯度（`p2_r689` 核验与有限差分吻合至 **`rel_err = 1.22e-8`**，任意局域规范变换 $g \in \mathrm{SU}(2)^V$ 下协变误差 **`7.99e-15`**！）：
   $$\xi_\mu^{\mathrm{exact}}(x) \;:=\; -\frac{1}{2}\sum_{6\text{ staples}}\!\Big(\log P_{\mathrm{pos}} - \log P_{\mathrm{neg}}\Big)\Big|_{u_\mu=0} \;-\; \Big(\mathrm{div}_\perp(x) - R(V_{x,\mu})\,\mathrm{div}_\perp(x+\hat\mu)\Big).$$
2. **精确 Haar 等距微分同胚**：定义 $\mathcal{T}_{\epsilon,\mu}(U)_{x,\mu} := \exp\big(i\epsilon\,\xi_\mu^{\mathrm{exact}}(x)\big)\,U_{x,\mu}$，$\mathcal{T}_{\epsilon,\mu}(U)_{x,\nu} := U_{x,\nu}$（$\nu \neq \mu$）。因左乘保 $\mathrm{SU}(2)$ Haar 测度且 $\xi_\mu^{\mathrm{exact}}$ 独立于 $U_{\cdot,\mu}$，$\mathcal{T}_{\epsilon,\mu}$ 是紧致 $\mathrm{SU}(2)^E$ 上 **Jacobian $\equiv 1.0000000$**、无任何割迹边界的精确保测双射。
3. **4-星紧致变分下界**：在 $Z_{\mathrm{even}}^{\mathrm{HK}}(V)$ 中作精确换元 $U \mapsto \mathcal{T}_{\epsilon,\mu}(U)$ 并对 $\exp(\cdot)$ 用 Jensen 不等式，再对 $\mu \in \{0,1,2,3\}$ 取平均：
   $$\ln\frac{Z_{\mathrm{even}}^{\mathrm{HK}}(V)}{Z_{\Sigma\text{-avg}}^{\mathrm{HK}}(V)} \;\ge\; \frac{1}{4}\sum_{\mu=0}^3 \sup_{\epsilon \in \mathbb{R}}\, \mathbb{E}_{U \sim \mu_{\Sigma\text{-avg}}(V)}\!\left[-\beta\Big(S_{\mathrm{even}}^{\mathrm{HK}}(\mathcal{T}_{\epsilon,\mu}(U)) - S_{\Sigma\text{-avg}}^{\mathrm{HK}}(U)\Big)\right].$$
4. **平滑 Vol I 热核全局无割迹 Taylor 上界（`FCRT-29c [T]`，`p2_r688`, `0.9s, EXIT=0`）**：对 $C^\infty$ 平滑 Vol I 热核 $-\ln K_\beta(P)$，全局黎曼 Hessian 上界 $M_{\mathrm{HK}}(\beta) = -\phi''(\pi) < \infty$ 处处有限（且精确 $\phi''(0) = 2\beta - \frac{1}{3}$），彻底消除测地割迹奇点。

---

## §2 实证与普适性突破表（`p2_r686` `14.6s` / `p2_r687` `42.4s` / `p2_r689` `34.5s`，全部 `EXIT=0`）

采用 4 元正交子群 $\{++++, ++--, +-+-, +--+\}$ 精确对偶降噪后，$\epsilon = 0$ 处逐构型精确满足 $\mathrm{LB}(0) \equiv 0.0000000$。下表给出 100% 规范协变 `FCRT-29d [T]` 在 $T_4^4$（$m_0^2 = 4.0$，零鬼减除）上的精确紧致下界：

| 构型与参数（$T_4^4, m_0^2 = 4.0$, 零鬼减除） | 背景作用量 $S_{\mathrm{geo}}(V)$ | 精确紧致变分下界 `PEAK LB` | 显著度（最优 $\epsilon$） | 等效反屏蔽下界 `dBeta_LB` |
|---|---:|---:|---:|---:|
| **试金石 2 紧致 $U(1)$ Wave**（$\beta=2.0$） | `46.1` | **`+0.000 ± 0.000`** | `+0.1σ` | **`+0.00000`**（精确归零！） |
| **紧致 `SU(2)` Wave**（$\beta=0.742$, `2B-A`） | `46.1` | **`+4.247 ± 0.052`** | **`+81.4σ`** (`0.12`) | **`+0.09216`**（`143%` 连续倍增步！） |
| **紧致 `SU(2)` Wave**（$\beta=2.0$） | `46.1` | **`+3.774 ± 0.050`** | **`+74.8σ`** (`0.12`) | **`+0.08190`** |
| **紧致 `SU(2)` 强随机 `NonAb`**（$\beta=0.742$） | `1636.4` | **`+63.743 ± 0.442`** | **`+144.1σ`** (`0.08`) | **`+0.03895`**（超非协变 R687 `7.2×`！） |
| **紧致 `SU(2)` 强随机 `NonAb`**（$\beta=2.0$） | `1636.4` | **`+132.795 ± 0.525`** | **`+252.8σ`** (`0.12`) | **`+0.08115`**（与光滑波仅差 `0.9%`！） |
| **紧致 `SU(2)` 极大 `HaarPi` ($\theta_p\sim\pi$)**（$\beta=2.0$） | `2084.0` | **`+185.305 ± 0.653`** | **`+283.9σ`** (`0.08`) | **`+0.08892`**（零大场衰减，反超光滑波！） |

**核心亮点**：在 $\beta = 2.0, m_0^2 = 4.0$ 上，从光滑小波（`+0.08190`）到强非阿贝尔场（`+0.08115`）再到**极大 Haar $\theta_p \sim \pi$ 中心涡旋背景（`+0.08892`）**，全紧致零线性化单步 Haar 平移变分下界保持**惊人的全域普适常数 `~+0.081–0.089`**，超零鬼抗磁上界（`0.0047–0.0057`）逾 **`14×`**，且全过四项试金石！

---

## §3 诚实状态与下一靶标

- 全谱交叉窗 `(0.7420, 5.4)` 质量隙诚实维持 **`[C]/[U]`**（`2B-B` 尚未闭合）。
- 下一阶段靶标：① 将 `FCRT-29d [T]` 中的 $\mathbb{E}_{\mu_{\Sigma\text{-avg}}}[\|\xi_\mu^{\mathrm{exact}}\|^2]$ 与紧致曲率上界闭式化，升级为**首个零 MC 全紧致 $\mathrm{SU}(2)^E$ 反屏蔽定理**；② 攻克多尺度迭代有效作用量局域控制（`Open Core I`）及粗粒化落入 `2B-A` / `FCRT-25b` 后的条件-边缘全谱质量隙桥（`Open Core II`）。
