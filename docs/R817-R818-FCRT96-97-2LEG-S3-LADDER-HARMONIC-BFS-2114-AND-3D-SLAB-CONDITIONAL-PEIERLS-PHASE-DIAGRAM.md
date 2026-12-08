> goal `2B-B` · 第 817–818 轮 · 2026-12-08
> 状态: `[T]`（已验证定理与精确计算）/ `[C]`（交叉窗 `(0.7420, 5.4)` 无条件完整闭合仍待 3D 切片板无条件谱隙/BL 证明与下交叉窗 `[0.742, 2.11]` 贯通） · 前置: `docs/R815-R816-FCRT94-95-3BLOCK-L1-3SWEEP-CONTRACTION-AIRTIGHT-MULTICOMP-KP-AND-3D-SLAB-CONDITIONAL-PEIERLS.md`
> 撤回与纠偏审计: 本文件无撤回；全部检验均通过 `tools/mem_guard.ps1`（峰值内存 `92–207 MB << 3 GB`，单次耗时 `9.4–73.1 s << 5 min`），去耦合双腿梯子校验误差 `3.3e-7..1.9e-6`。

# 第 817–818 轮报告：`FCRT-96 / 97 [T]` — 球谐加法定理精确双腿 $S^3$ 梯子转移矩阵（$p_{\mathrm{rail}}=1, p_{\mathrm{rung}}=2$）刷新全时零 BCH 穿透纪录至 $\beta_{\mathrm{crit}} = 2.1144$（覆盖 70.5% 交叉窗；裸 $S^3$ Ricci 隙破至 `3.8546`！），以及 3D 切片板条件 2D 平面 $Q_2 \mid (Q_0, Q_1)$ 首个全团簇 Peierls 相图

> **纪律声明**：累计 **236 轮连续原创理论推进（第 583–818 轮）**，严格遵守暂停 Lean 4 形式化指令（`lean/` 零修改，保持 `95` 模块 / `894` 公开 [`910` 总计] `0 sorry`）。全谱交叉窗 `(0.7420, 5.4)` 诚实维持 **`[C]/[U]`**。

---

## §1 本两轮核心成果总览（第 817–818 轮）

| 轮次 / 编号 | 脚本（`research/c2attack/`） | 状态 | 核心定理与精确结果 |
|---|---|---|---|
| **R817 `FCRT-96`** | `p2_r817_fcrt96_exact_2leg_ladder_spherical_harmonics_bfs_sub2.py` | `[T]` | **球谐加法定理精确双腿 $S^3$ 梯子 BFS 定理（`p_rail = 1` 字面 $K_\beta$, `p_rung = 2` 解析 Schur 正定 $K_\beta^2$！）**：由 $\mathbb{Z}^2$ 竖条 2-路 Cauchy–Schwarz 证毕 $\frac{1}{|V|}\ln Z_{\mathrm{2D-spin}}(\beta,2,t;I) \le \frac{1}{2}\ln\lambda_{\max}(T_{\mathrm{2-leg}}(1,2;2,t))$；利用 $S^2$ 球谐加法定理使不同 $\ell \in \{0,\dots,12\}$ 扇区在双轨算子 $K_\ell \otimes K_\ell$ 下精确退耦（去耦合校验误差 `3.30e-07..1.88e-06`），对每格点压低自由能 **`+0.0468..+0.0512`**！联立 `FCRT-90c` 循环 1D-链试探与 `FCRT-86`，**刷新两项全时 100% 零 BCH、零 PW 空隙、零 MC、零 $m_0^2$ 纪录**：① 3D-BZ 非对角 BL 穿透至 **$\beta_{\mathrm{crit}} = \mathbf{2.1144}$**（覆盖 `(0.7420, 5.4)` 交叉窗 **70.5%**！）；② 裸 $S^3$ Ricci 隙（零 BL 假设！）单轮跃降 `-0.1005` 至 **$\beta_{\mathrm{crit}} = \mathbf{3.8546}$**！ |
| **R818 `FCRT-97`** | `p2_r818_fcrt97_3d_slab_conditional_2d_all_cluster_peierls_theorem.py` | `[T]` | **3D 切片板条件 2D 平面 $Q_2 \mid (Q_0, Q_1)$ 首个全团簇（$n = 1..\infty$）Peierls 相图**：由精确图论恒等式 $|\partial_{\mathrm{bond}}\Gamma| e_b^* + |E(\Gamma)| e_{\mathrm{int}}(\Delta_0) \le n(2 e_b^* + e_{\mathrm{int}}(\Delta_0)) + 2(e_b^* - \frac{1}{2}e_{\mathrm{int}}(\Delta_0))$（每格点仅增 $+1.0\,e_{\mathrm{int}}(\Delta_0)$！），在 $\delta_{\mathrm{eff}} = \delta_2 + \Delta_0 \equiv 0.84$（自动保持 `FCRT-74` $4c_{W_1}\le 0.991 < 1$！）上首次绘出条件 2D 平面相图：$\beta = 5.40, \Delta_0 = 0.05$ 已闭合全团簇渗流 `4.525*P = 0.601 < 1`；$\beta = 6.50, \Delta_0 = 0.05$ 闭合完整多连块 KP `0.961 < 1`（$\Delta_0 = 0.10$ 渗流 `0.791 < 1`）；$\beta = 8.00, \Delta_0 = 0.05 / 0.10$ 达 KP `0.453` / 渗流 `0.469`。 |
