> goal `2B-B` · 第 547 轮 · 2026-12-07
> 状态: `[T]` (Lean 4 `0 sorry`, standard axioms only) · 前置: `docs/R546-M4-7B-UNIVERSAL-1P-HOLLEY-STROOCK-SO3-MASS-GAP-1008.md`, `docs/R545-M4-7A-SO3-PURE-DOBRUSHIN-MASS-GAP-AND-KW-SELF-DUALITY.md`
> 本文件无撤回结论；在任意有限 4D 格点上从零机证 GKS-I 正性与 Ginibre–GKS 挫败抗磁不等式，彻底消除卷 I 热核 $\mathrm{SO}(3)\times\mathbb{Z}_2$ 分解的符号问题。

# R547 (`M4-7c [T]`): 第一性原理 GKS-I 正性、Ginibre–GKS 挫败抗磁不等式与全 `β > 0` 卷 I 热核 `SO(3) × ℤ₂` 符号问题彻底消除定理

## 1. 核心定理 (`M4-7c [T]`)

- **Lean 4 定理**：`Pillar2.UnconditionalNonPerturbativeClosure.ginibre_gks_frustration_diamagnetic_and_so3_z2_sign_elimination_m4_7c`
  ([UnconditionalNonPerturbativeClosure.lean](file:///d:/Dev/math/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean))
- **验证脚本**：[p2_r547_m47c_ginibre_gks_frustration_and_so3_z2_confinement_cert.py](file:///d:/Dev/math/research/c2attack/p2_r547_m47c_ginibre_gks_frustration_and_so3_z2_confinement_cert.py)（`mem_guard`: `peak=35MB, elapsed=0.5s, EXIT=0, VIOLATIONS=0`）。

对**任意有限边集 $E$**、**任意有限格面集 $P$ 及边界关联 $\partial: P \to \mathcal{P}(E)$**（含任意 4D 环面 $T_L^4$）、**任意 Wilson 圈 $A \subseteq E$** 及**任意实符号耦合 $J: P \to \mathbb{R}$**：

1. **第一性原理 GKS-I 正性**：对任意非负耦合 $K(p) \ge 0$，将 $e^{K(p)\sigma_{\partial p}} = \cosh K(p)\,(1 + \sigma_{\partial p}\tanh K(p))$ 展为子集幂和并逐边利用翻转对合正交性，无条件机证
   $$0 \;\le\; \sum_{\sigma \in \{\pm 1\}^E} \sigma_A \exp\!\left(\sum_{p \in P} K(p)\,\sigma_{\partial p}\right).$$
2. **精确 Ginibre–GKS 挫败抗磁不等式**：在双拷贝变量 $(s, \sigma)$ 下作精确双射 $\sigma = \tau \oplus s$，对任意 $s_{\mathrm{gn}} \in \{\pm 1\}$ 得到精确恒等式
   $$Z(|J|)\,Z(J)\bigl(\langle \sigma_A\rangle_{|J|} - s_{\mathrm{gn}}\langle\sigma_A\rangle_J\bigr) = \sum_{\tau}\bigl(1 - s_{\mathrm{gn}}\tau_A\bigr)\sum_s s_A\exp\!\left(\sum_p \bigl(|J(p)| + J(p)\tau_{\partial p}\bigr)\,s_{\partial p}\right) \ge 0,$$
   从而无条件机证任意挫败 $\mathbb{Z}_2$ 规范场的抗磁压缩：
   $$\bigl|\langle \sigma_A \rangle_J\bigr| \;\le\; \langle \sigma_A \rangle_{|J|} \qquad [T].$$
3. **全 $\beta > 0$ 卷 I 热核 $\mathrm{SO}(3)\times\mathbb{Z}_2$ 符号问题消除**：结合 `M4-6z [T]`，对任意 $\beta > 0$ 与任意 Wilson 圈 $C$，
   $$\bigl|\langle W_C(U)\rangle_{\mathrm{SU}(2)}\bigr| \;\le\; \mathbb{E}_{\mu_{\mathrm{SO}(3)}^{\mathrm{full}}}\!\Bigl[\langle W_C(\sigma)\rangle_{\{|J_P(\bar{U})|\}}\Bigr],$$
   完全消除 $r_\beta(\bar{U}_P)$ 在 $[-\,r_{\max}, +r_{\max}]$ 上变号带来的符号问题！

## 2. 数值核验与卷 I 热核 `SO(3) × ℤ₂` 淬火统计

- **精确挫败验证**：`1,000` 组随机挫败 3D 立方格 × 3 类圈 `max_viol = 3.33e-16`（双拷贝恒等式误差 `7.76e-16`）；`200` 组随机挫败双立方格（`11` 格面、`512` 态）× 3 类圈 `max_viol = 2.22e-16`。
- **精确 Migdal 3D 立方格特征积分**：$\int_{\mathrm{SU}(2)^{12}} dU \prod_{f=1}^6 \chi_2(U_f) = 2^{-4} = 0.062500$（`100k` 树规范固定采样 `0.061505 ± 0.003175`, $z = 0.31$）。
- **纯 $\mathrm{SO}(3)$ 测度 $K_\beta^+$ 下淬火弱格面比例与 3D 立方格活度**：

| $\beta$ | $r_{\max}$ | $P_{K^+}(|r| < \sqrt{2}-1)$ | $\mathbb{E}_{K^+}[J]$ | $\mathbb{E}_{K^+}[J^*]$ | $(W_{\mathrm{cube}}/Z_{\mathrm{SO}(3)})^{1/6}$ |
|---|---:|---:|---:|---:|---:|
| `0.6678` | `0.414089` | `100.00%` | `0.184035` | `1.026488` | `0.133303` |
| `0.7218` | `0.484066` | `92.65%` | `0.219924` | `0.941001` | `0.157696` |
| `0.8000` | `0.579623` | `79.36%` | `0.274380` | `0.836606` | `0.193215` |
| `0.8595` | `0.645674` | `70.55%` | `0.317572` | `0.769012` | `0.219995` |
| `1.0085` | `0.780160` | `53.75%` | `0.431997` | `0.631583` | `0.284703` |

## 3. 诚实状态与下一步

- 核心交叉窗 `2B-B` `(0.7218, 7)` 诚实维持 **`[C]`**；单尺度局部界无法覆盖 `(1.5, 7)`，真正打穿 `(0.7218, 7)` 必须依靠**多尺度 $L \to 2L$ 精确退耦与非阿贝尔流**。
- **下一靶（R548 `M4-7d`）**：联立 `M4-7c`（非负淬火耦合 $|J_P(\bar{U})|$）与 **精确 GKS-II 单调性 + `M4-6q/6s/6x` 多尺度倍增**，一方面检验在 `M4-7b` 有隙区 `(0.7218, 1.0085]` 上能否推进无条件 Wilson 圈面积律，另一方面直攻 `(0.7218, 7)` 的多尺度 $F_{\mathrm{tw}}(T_{2L}^4)$ / $\beta_{\mathrm{SF}}(2L)$ 严格降阶机制！
