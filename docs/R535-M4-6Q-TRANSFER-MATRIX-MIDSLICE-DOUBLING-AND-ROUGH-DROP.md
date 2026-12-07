> goal `2B-B` · 第 535 轮 · 2026-12-07
> 状态: `[T]`（`p2_r535_m46q_transfer_matrix_midslice_doubling_cert.py` `EXIT=0, 31 MB, 65.8s, 0 VIOLATIONS`；Lean 4 编译核验） · 前置: `docs/R531-M4-6M-SF-GAUGE-INVARIANT-RP-RUNNING-COUPLING.md`
> 无撤回结论。

# 第 535 轮：`M4-6q` — 4D 规范不变 Schrödinger Functional 精确转移矩阵中片倍增恒等式与粗糙中片刚度下降定理

---

## §1 本轮核心定理与发现（`M4-6q [T]`）

在 `M4-6m` 中，`β_{SF}(L) = E_{dia}^{SF} - Var(J_{SF})` 存在 `O(L) - O(L)` 对消。本轮利用 4D 转移矩阵 `T^{2L} = T^L \cdot T^L` 的精确 Markov 分解，在中片构型 `U_{\mathrm{mid}}`（`x_0 = L`，测度 `dμ_{\mathrm{mid}} ∝ Z_L(0, U_{\mathrm{mid}})^2 dU_{\mathrm{mid}}`）上建立**严格 `O(1)`（零 `O(L)` 对消！）的精确转移矩阵中片倍增恒等式**：
$$-\left.\frac{d^2}{d\eta^2} \ln Z_{2L}(\eta)\right|_{\eta=0}
\;=\; \mathbb{E}_{\mu_{\mathrm{mid}}}\!\left[\beta_L(U_{\mathrm{mid}})\right] \;-\; \operatorname{Var}_{\mu_{\mathrm{mid}}}\!\left(J_L^{\mathrm{mid}}(U_{\mathrm{mid}})\right),$$
其中 `β_L(U_{\mathrm{mid}}) := ∂_η^2 S_L(U_{\mathrm{mid}}; 0)`、`J_L^{\mathrm{mid}}(U_{\mathrm{mid}}) := ∂_η S_L(U_{\mathrm{mid}}; 0)`：

1. **精确有限和代数恒等式（`CERT 1`, `err = 0.00e+00`, Lean 4 全机证）**：
   `z_1(u)^2 / Z_{2,0}` 在 `E[B_{\mathrm{mid}}]` 与 `Var(J_{\mathrm{mid}})` 间精确对消，零近似、零小场截断、100% 内部 `SU(2)` 规范不变；
2. **4D 自由 Maxwell 零松弛校准**：
   `β_L(U_{\mathrm{mid}}) ≡ β_0`（常数），`Var(J_L^{\mathrm{mid}}) = β_0/2` ⇒ `2 β_0 - 2(β_0/2) = β_0`（精确零松弛！）；
3. **4D `SU(2)` `[0, 2] × T_2^3`（`L = 1 → 2`）非微扰机制发现（`CERT 2`）**：
   - 在全部四个交叉与紫外耦合 `β_0 = 1.5 / 2.5 / 4.0 / 7.0` 上，**粗糙中片刚度下降 `β_1(I) - E[β_1(U_{\mathrm{mid}})]`** 持续保持严格正 `O(1)` 常数 **`+1.3153 / +1.1413 / +0.6942 / +0.9434 > 0`**（而 4D Free Maxwell 精确为 **`0.0000`**！）；
   - 相比之下 `Var(J_{\mathrm{mid}}) / E[β_1] = 0.16..0.41 < 0.50`，表明倍增屏蔽的核心非阿贝尔驱动力正是**粗糙 3D 中片曲率/Polyakov 环涨落导致的刚度折损 `β_L(I) - E[β_L(U_{\mathrm{mid}})] > 0`**（与 `M4-6b` 全边界 Jensen 收缩一脉相承！）。

---

## §2 工具执行核验（`AGENTS.md §1`）

| 脚本 | 命令 | 峰值内存 | 耗时 | 退出码 | 违例 / `TOOL-FAIL` |
|---|---|---:|---:|---:|---:|
| `research/c2attack/p2_r535_m46q_transfer_matrix_midslice_doubling_cert.py` | `mem_guard.ps1 -MaxMB 256 -TimeoutSec 120` | `31 MB` | `65.8 s` | `0` | `0 / 0` |
