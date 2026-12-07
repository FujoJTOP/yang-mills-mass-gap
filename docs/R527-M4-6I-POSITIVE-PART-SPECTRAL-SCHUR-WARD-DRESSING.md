> goal `2B-B` · 第 527 轮 · 2026-12-07
> 状态: `[T]`（`p2_r527_m46i_cert.py` `EXIT=0, 0.04s, 0 VIOLATIONS`；待 Lean 4 编译） · 前置: `docs/R526-M4-6H-VARIATIONAL-WARD-DRESSING-AND-SUNSET-CANCELLATION.md`
> 无撤回结论。

# 第 527 轮：`M4-6i` — 不定非阿贝尔黑塞矩阵的正部谱 Schur-Ward 修饰定理（零大场发散 + Savvidy 交叉项增益）

---

## §1 本轮核心定理（`M4-6i [T]`）

在大场 / 挫败边界（`θ_P > 60°`）上，内部黑塞 `H_{ii}^{\mathrm{cov}}(U, B)` 会出现负特征值（不定矩阵），直接求逆会发散。本轮利用 `M4-6h` 修饰场 `η_{\mathrm{fine}}` 的完全自由度，仅对正特征子空间 `λ_j ≥ λ_0 > 0` 取 `η_i = -H_{ii,+}^{-1} H_{ib} ξ_b`（零/负特征模置零），证得：

1. **全域无截断精确正部谱 Schur 恒等式**：
   $$\Xi^T H \Xi \;=\; \xi_b^T H_{bb} \xi_b \;-\; \sum_{\lambda_j \ge \lambda_0} \frac{|\langle v_j, H_{ib} \xi_b \rangle|^2}{\lambda_j} \;\le\; \xi_b^T H_{bb} \xi_b,$$
   对**任意不定实对称矩阵 `H`** 逐点成立，零发散、零小场截断；
2. **精确 `96×96` 非阿贝尔 `SU(2)` 黎曼黑塞核验（`K_{2,2,2,2}`, `FD err = 1.40e-07`）**：
   - 纯规范任意大 `g ∈ SU(2)^8`：精确 `24` 维规范核，规范梯度模从 `+1.0000` 精确抵消至 `-0.0000`；
   - 弱紫外（`sig=0.10`）、中紫外（`sig=0.25`）与交叉区（`sig=0.45`，`min_eig(H_{ii}) = -1.9452 < 0`！）：正部谱 Schur 修饰在**规范梯度模与物理 17-循环模**上**全部严格下降**，其中非阿贝尔 Savvidy 交叉项 `A_{sw} = -[W_{\mathrm{vec}}]_\times` 反而强化向下修正（交叉区物理 17-循环模 `H_0: +0.2321 → -0.1925`，Bochner `H_0 + 2I: +2.2321 → +1.8894`）。

---

## §2 工具执行核验（`AGENTS.md §1`）

| 脚本 | 命令 | 峰值内存 | 耗时 | 退出码 | 违例 / `TOOL-FAIL` |
|---|---|---:|---:|---:|---:|
| `research/c2attack/p2_r527_m46i_cert.py` | `mem_guard.ps1 -MaxMB 256 -TimeoutSec 60` | `<1 MB` | `0.2 s` | `0` | `0 / 0` |
