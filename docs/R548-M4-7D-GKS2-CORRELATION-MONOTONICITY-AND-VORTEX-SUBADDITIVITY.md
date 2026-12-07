> goal `2B-B` · 第 548 轮 · 2026-12-07
> 状态: `[T]` (Lean 4 `0 sorry`, standard axioms only) · 前置: `docs/R547-M4-7C-GINIBRE-GKS-FRUSTRATION-DIAMAGNETIC-AND-SO3-Z2-SIGN-ELIMINATION.md`
> 本文件无撤回结论；在任意有限 4D 格点上从零机证 GKS-II 正相关不等式、免求导统一耦合单调与挫败界（$|K_1|\le K_2 \Rightarrow |\langle\sigma_A\rangle_{K_1}|\le\langle\sigma_A\rangle_{K_2}$）及精确对偶涡旋自由能次可加性。

# R548 (`M4-7d [T]`): 第一性原理 GKS-II 正相关、免求导统一耦合单调与挫败界、精确对偶涡旋次可加性与卷 I 热核 `F_{tw}^{HK}` 交叉窗实测

## 1. 核心定理 (`M4-7d [T]`)

- **Lean 4 定理**：`Pillar2.UnconditionalNonPerturbativeClosure.gks2_correlation_unified_monotonicity_and_vortex_subadditivity_m4_7d`
  ([UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean))
- **验证脚本**：[p2_r548_m47d_gks2_monotonicity_vortex_subadditivity_and_vol1_hk_ftw_cert.py](file:///d:/Dev/math/research/c2attack/p2_r548_m47d_gks2_monotonicity_vortex_subadditivity_and_vol1_hk_ftw_cert.py)（`mem_guard`: `peak=32MB, elapsed=73.1s, EXIT=0, VIOLATIONS=0`）。

对**任意有限边集 $E$**、**任意有限格面集 $P$ 及边界关联 $\partial: P \to \mathcal{P}(E)$**、**任意两圈 $A, B \subseteq E$** 及**任意实耦合 $K, K_1, K_2: P \to \mathbb{R}$**：

1. **第一性原理 GKS-II 正相关不等式**（$\forall p, K(p) \ge 0$）：
   $$2 Z(K)^2\bigl(\langle\sigma_A\sigma_B\rangle_K - \langle\sigma_A\rangle_K\langle\sigma_B\rangle_K\bigr) = \sum_\tau (1-\tau_A)(1-\tau_B)\sum_s s_A s_B \exp\!\left(\sum_p K(p)(1+\tau_{\partial p}) s_{\partial p}\right) \ge 0,$$
   故 $\langle\sigma_A\rangle_K \langle\sigma_B\rangle_K \le \langle\sigma_A\sigma_B\rangle_K$（`300` 组随机 11-格面 512-态双立方格 `max_viol = 0.000e+00`）。
2. **免求导统一耦合单调与挫败界**（$\forall p, |K_1(p)| \le K_2(p)$）：
   无需任何导数或中值定理，直接经双拷贝双射 $\sigma = \tau \oplus s$（$K_2(p) + K_1(p)\tau_{\partial p} \ge K_2(p) - |K_1(p)| \ge 0$）一步机证：
   $$\bigl|\langle \sigma_A \rangle_{K_1}\bigr| \;\le\; \langle \sigma_A \rangle_{K_2} \qquad [T]$$
   （同时统一 GKS-II 耦合单调性与 `M4-7c` 挫败抗磁压缩！`300` 组随机测验 `max_viol = 0.000e+00`）。
3. **精确对偶涡旋自由能次可加性**：
   对任意正对偶期待 $\langle\sigma_A\rangle_K > 0, \langle\sigma_B\rangle_K > 0$，机证
   $$-\ln\langle\sigma_A\sigma_B\rangle_K \;\le\; \bigl(-\ln\langle\sigma_A\rangle_K\bigr) + \bigl(-\ln\langle\sigma_B\rangle_K\bigr),$$
   即 $F_{\mathrm{tw}}(T_1 \cup T_2) \le F_{\mathrm{tw}}(T_1) + F_{\mathrm{tw}}(T_2)$（`max_viol = 0.000e+00`）。

## 2. 4D `SU(2)` 卷 I 统一热核 `F_{tw}^{HK}(T_L^4; β)` 交叉窗实测（`§2.1` 诚实窗口说明）

- **充分混合窗口 $\beta_{\mathrm{HK}} \in [0.7218, 2.00]$**：
  - $\beta_{\mathrm{HK}} = 0.7218$：$F_{\mathrm{tw}}^{\mathrm{HK}}(T_2^4) \approx 0$（$-0.117 \pm 0.053$）；
  - $\beta_{\mathrm{HK}} = 1.0085$：$F_{\mathrm{tw}}^{\mathrm{HK}}(T_2^4) \approx 0$（$-0.004 \pm 0.111$，在 $L=2$ 已深度禁闭！）；
  - $\beta_{\mathrm{HK}} = 1.5000$：$F_{\mathrm{tw}}^{\mathrm{HK}}$ 由 $T_2^4$ 的 **`+1.3005 ± 0.1746`** 骤降至 $T_3^4$ 的 **`+0.1877 ± 0.4189`**；
  - $\beta_{\mathrm{HK}} = 2.0000$：$F_{\mathrm{tw}}^{\mathrm{HK}}$ 由 $T_2^4$ 的 **`+2.8183 ± 0.1838`** 骤降 $2.85\times$ 至 $T_3^4$ 的 **`+0.9906 ± 0.3099`**。
- **诚实窗口标注（`AGENTS.md §2.1`）**：脚本在 $\beta_{\mathrm{HK}} = 2.5, 4.0$ 的 6-节点线性 $\lambda \in [0,1]$ 积分跨过了 $\lambda \approx 0.5$ 处的尖锐 $I \leftrightarrow U_*$ 共存峰（与 R538 `M4-6t` 修复前完全同源），故 $\beta_{\mathrm{HK}} \ge 2.5$ 的数值不采信为真实 $F_{\mathrm{tw}}$。

## 3. 诚实状态与下一靶

- 核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 **`[C]`**；Lean 4 活跃栈达 **`95` 模块 / `869` 公开 [`885` 总计] `0 sorry` 定理**。
- **下一靶（R549 `M4-7e`）**：将 `M4-7b`（纯 4D $\mathrm{SO}(3)$ 质量隙至 $1.0085$）+ `M4-7c/7d`（精确 GKS-I/II + 挫败消除 + 统一单调）转化为 **两级随机格面（弱格面 + 强格面）4D $\mathbb{Z}_2$ 渗流 / Peierls 界**，并同时攻克深交叉窗 `(1.0, 7)` 的非微扰 $L \to 2L$ 严格流障碍！
