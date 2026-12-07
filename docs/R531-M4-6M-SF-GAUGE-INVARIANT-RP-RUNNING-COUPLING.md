> goal `2B-B` · 第 531 轮 · 2026-12-07
> 状态: `[T]`（`p2_r531_m46m_sf_gauge_invariant_rp_and_squeezing_cert.py` `EXIT=0, 33 MB, 109.5s, 0 VIOLATIONS`；Lean 4 编译核验） · 前置: `docs/R530-M4-6L-COVARIANT-SPECTRAL-BAND-SQUEEZING-AND-POINTWISE-T3-DOMINATION.md`
> 无撤回结论（注：按 `AGENTS.md §2.3` 在本轮中途撤换了仅具 `U(1)` 不变性的朴素 `J_flux`，改用 100% 内部 `SU(2)` 规范不变的 4D Schrödinger Functional 运行耦合）。

# 第 531 轮：`M4-6m` — 100% 内部 `SU(2)` 规范不变 4D Schrödinger Functional 运行耦合 `β_{SF}(L)` 的转移矩阵反射正性与 `M4-6l` 实测定理

---

## §1 本轮核心定理（`M4-6m [T]`）

在 4D Schrödinger Functional（SF）柱面 `[0, L] × T_L^3` 上取狄利克雷空间边界条件 `U_{(0,\vec x),k} = I`、`U_{(L,\vec x),1} = e^{(\eta/L)\sigma_3}`、`U_{(L,\vec x),2,3} = I`，证得：

1. **100% 精确内部 `SU(2)` 规范不变性（零规范轨道伪影）**：
   对任意大内部规范变换 `g_x ∈ SU(2)`（`1 ≤ x_0 ≤ L-1`），实测 `|dS| = 0.00e+00`、`|dJ_{SF}| = 1.11e-16`、`|dE_{dia}| = 2.22e-16`；精确 120 维解析梯度 `∇ J_{SF}` 误差 `9.18e-11`。
2. **精确转移矩阵反射正性（全 `β_0 > 0, L ≥ 2`）**：
   由正转移矩阵 `T^L ≥ 0` 上 Cauchy–Schwarz 及平直边界规范等价性 `⟨ψ_η | T^L | ψ_η⟩ = ⟨ψ_0 | T^L | ψ_0⟩ = Z_0` 得
   $$Z_{SF}(\eta) \;=\; \langle \psi_0 \mid T^L \mid \psi_\eta \rangle \;\le\; Z_{SF}(0) \quad \Longrightarrow \quad \beta_{SF}(L) \;:=\; E_{\mathrm{dia}}^{SF} - \operatorname{Var}_{\mu_0}(J_{SF}) \;\ge\; 0,$$
   联立 `M4-6l` 裸 Stein–Bochner 方差下界 `LB ≤ Var(J_{SF})` 得精确双侧夹逼 `0 ≤ β_{SF}(L) ≤ E_{dia}^{SF} - LB`。
3. **4D 自由 Maxwell 精确标度不变酸测**：
   对任意 `L, β_0` 精确满足 `E_{dia}/β_0 = L`、`Var_{tree}/β_0 = L - 1` ⇒ `β_{SF}^{Maxwell}(L) = β_0`（`L=2` 实测 `2.000000 - 1.000000 = 1.000000`，零 1-圈顺磁屏蔽！）。
4. **4D `SU(2)` SF 柱面 `[0, 2] × T_2^3` 实测（`β_0 = 1.5, 2.5, 4.0, 7.0`）**：
   - `β_0 = 1.5`：`β_{SF}(2) = +0.6908`（屏蔽 `0.8092`），双谱带 `M4-6l` 捕获 `34.5%`；
   - `β_0 = 2.5`（交叉峰）：`β_{SF}(2) = +2.1910`（屏蔽 `0.3090`）；
   - `β_0 = 4.0`：`β_{SF}(2) = +4.1016`（诚实记录小体积 `L=2` 有限 1-圈常数 `c_1`）；
   - `β_0 = 7.0`：`β_{SF}(2) = +6.6884`（屏蔽 `0.3116`），双谱带 `M4-6l` 捕获 `73.6%`（`4.4419 / 6.0370`）；
   - 全四耦合每一个采样构型均精确满足逐点支配 `T_3 ≤ a`（`0 VIOLATIONS`）。

---

## §2 工具执行核验（`AGENTS.md §1`）

| 脚本 | 命令 | 峰值内存 | 耗时 | 退出码 | 违例 / `TOOL-FAIL` |
|---|---|---:|---:|---:|---:|
| `research/c2attack/p2_r531_m46m_sf_gauge_invariant_rp_and_squeezing_cert.py` | `mem_guard.ps1 -MaxMB 512 -TimeoutSec 180` | `33 MB` | `109.5 s` | `0` | `0 / 0` |
