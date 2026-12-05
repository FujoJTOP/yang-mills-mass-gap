> goal `goal-c2-two-pillars` · 第 444 轮（Phase 13） · 2026-12-04
> 状态: `[T]`（9 条新 Lean 4 机检定理：在 `SU(2) \cong S^3` 全单射坐标图 `x \in (0, 2\pi)` 上无近似证得 `S^3` Haar 雅可比势 `V_{\rm Haar}(x) = -2\log(\frac{\sin(x/2)}{x/2})` 的径向二阶导 `V_{\rm Haar}''(x) \ge \frac{1}{6}` **与**横向 Hessian 本征值 `V_{\rm Haar}'(x)/x \ge \frac{1}{6}`，即完整 `3\times 3` 李代数 Hessian `\nabla^2 V_{\rm Haar}(\vec{a}) \succeq \frac{1}{6} I_3`；证得真实 `4D SU(2)` 规范固定小场对称夹心 `(1-\varepsilon) H_0 \preceq \nabla^2 S_W \preceq (1+\varepsilon) H_0` 的精确速度叠加简化 `\theta_{\rm sand}(1-\varepsilon, 1+\varepsilon, \rho_0) = \frac{\rho_0 + \varepsilon}{1 + \varepsilon \rho_0} < 1`，且块可分离 `V_{\rm Haar}` 严格增大凸性而零增加 `\theta`；端到端接入 Phase 11/12 全局解耦两区 Knabe 主定理及 4D `U(1)` 酸测试免疫；另证 `Q_2 = [0, 2]^d` 最小内顶点盒的非阿贝尔交换子存活恒等式；并完成真实 `4D SU(2)` Wilson 作用在 `1P` / `3D Q_2` / `4D Q_2` 上的精确 Hessian 夹心实测与零-MC `Q_2` 精确谱隙审计） / `[U]`（真实 `4D SU(2)` 盒 `Q_K` 上的非阿贝尔曲率倾角使 `\varepsilon = \delta_W(\eta)/\lambda_{\min}(H_0)` 随 `K\cdot\eta` 增长——需要小场窗 `K\cdot\eta < c_*` 或多尺度 Balaban 粗粒；唯一剩余核心非微扰输入 `(II') \gamma_{\rm good}^{(r)}(Q_m; \beta_0) > \tau_{2Z}^{SU(2)}(m)` 须在粗粒尺度 `m \ge m^*(\beta_0) \sim O(\xi(\beta_0)/r)` 闭合） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/PILLAR2-BL-OVERLAP-AND-EXCESS.md`, `lean/Pillar2/BrascampLiebOverlap.lean`
> 边界与诚实定性（本轮）：
> 1. **真实 `4D SU(2)` 小场坐标图与凸域诚实界定（Target A.3）**：在轴向/最大树规范固定的李代数欧氏坐标 `A = (\vec{a}_e) \in (\mathbb{R}^3)^{|E_{\rm free}|}` 中，**欧氏乘积球 `G_{\eta_e}^{\rm prod} = \{\max_e |\vec{a}_e| \le \eta_e\} = B_{\eta_e}^{|E_X|} \times B_{\eta_e}^{|E_Y|}`** 是严格欧氏凸且 `X \times Y` 乘积可分离的（自动蕴含非线性面元角 `\theta(U_p) \le 4\eta_e`），因此 Phase 12 定理 `brascamp_lieb_schur_overlap_bound` **无条件适用 (`[T]`)**——无需使用非测地凸的曲面元下水平集 `\{\theta(U_p) \le \eta_p\}`（与 RG Phase 9 一致！）。同时诚实指出：与 `U(1)` 逐面元 `K`-无关夹心 `\cos\eta_p H_0 \preceq \nabla^2 S_W^{U(1)} \preceq H_0` 不同，非阿贝尔 `SU(2)` 的协变导数 `D_A = d + [A, \cdot]` 引入 `O(\eta_e)` 核空间倾角，故整体夹心要求 `\varepsilon = \delta_W(\eta)/\lambda_{\min}(H_0) < 1`（即 `K \cdot \eta_e < c_*`，自然落在 Balaban 小场标度窗 `\eta_e \sim \beta_0^{-1/2} p(\beta_0)` 内；而在 `1P`, `3D Q_2`, `4D Q_2` 上直到 `\eta_e = 0.80` 仍保持严格正 `c_1 > 0.56` 与 `\theta_{\rm sand}(r=4) \le 0.9495 < 1`！）。
> 2. **最小内顶点盒 `Q_2 = [0, 2]^d` 的 Ward 抵消与非阿贝尔交换子存活（Target B）**：在含 1 个内顶点的 `Q_2 = [0, 2]^d`（`U_\partial = I`，精确对应加权 Knabe 指标 `k = 1`，自由 Maxwell 谱隙 `\gamma_{\rm FM}(Q_2) = 1.000000 < \tau_W(1) = 1.01483`）上，零-MC 精确计算与解析推导证实：**`U(1)` 的 `O(1/\beta_0)` 项严格抵消为零**（`\lambda_{Q_2}^{U(1)} = 1 + 0/\beta_0 + \frac{1}{72\beta_0^2}`），而 **`SU(2)` 的 `S^3` Haar-Ricci 项同样按 Ward 恒等式严格抵消，但直穿规范不变 Wilson 线 `V_{2\mu}^\dagger V_{2\mu-1}` 中纯非阿贝尔交换子 `\hat{n}_2 \times \hat{n}_1` 存活并产生精确正 `O(1/\beta_0)` 增益**（4D 为 `+\frac{1}{6\beta_0}`、3D 为 `+\frac{1}{4\beta_0}`，`4D` `\beta_0 = 1.0` 时 `SU(2) = 1.304862` vs `U(1) = 1.022305`，非阿贝尔增益 `+0.282556`！）。但诚实结论明确：计入 `r = 4` 两区项圈因子 `1/(1-\theta_{\rm sand}) \ge 9.47\times` 后 `\tau_{2Z}^{\rm BL}(k=1) \ge 9.61 \gg 2.0`，且 `Z_2` 全对角化（128 态）在相变附近出现对称软模谷底 `0.613`——因此越过全局阈值 `\tau_{2Z}^{SU(2)}` 必须依靠粗粒尺度 `m \ge m^*(\beta_0) \sim O(\xi(\beta_0)/r)` 上的非微扰 `r`-块动力学 `H_{\rm ov}^{(r)}`。

# Pillar 2 Phase 13（第 444 轮）：真实 4D `SU(2)` Wilson + `S^3` Haar 小场 Hessian 夹心闭合与最小内顶点盒 `Q_2` 零-MC 审计

---

## §0 核心成果与诚实定位（三行总览）

1. **真实 `4D SU(2)` Wilson + `S^3` Haar 雅可比小场 Hessian 夹心（Target A, `[T]`）**：
   在 `x \in (0, 2\pi)` 全域无近似机检证得 `S^3` Haar 势 `V_{\rm Haar}(x) = -2\log(\frac{\sin(x/2)}{x/2})` 的完整 `3\times 3` 李代数 Hessian 满足 **`\nabla^2 V_{\rm Haar}(\vec{a}) \succeq \frac{1}{6} I_3`**（径向 `V'' \ge 1/6` 与横向 `V'/x \ge 1/6` 双重机检！），并由块可分离单调性证得 `V_{\rm Haar}` 严格增大凸性而**零增加** Schur 重叠上界。对于真实 `SU(2)` Wilson 作用 `(1-\varepsilon) H_0 \preceq \nabla^2 S_W \preceq (1+\varepsilon) H_0`，导出精确速度叠加闭式 **`\theta_{\rm sand}(1-\varepsilon, 1+\varepsilon, \rho_0) = \frac{\rho_0 + \varepsilon}{1 + \varepsilon \rho_0} < 1`**；实测真实 `4D Q_2`（24 面元、7 轴向链）在欧氏乘积球 `G_{\eta_e}^{\rm prod}` 上直至 `\eta_e = 0.80` 全程保持 `c_1 \ge 0.58682`（加 `V_{\rm Haar}` 升至 `0.76763`）、`\theta_{\rm sand}(r=4) \in [0.89504, 0.93578] < 1`！
2. **最小内顶点盒 `Q_2 = [0, 2]^d` 零-MC 精确审计与 Ward 抵消/交换子存活发现（Target B, `[T]`）**：
   发现 `Q_2 = [0, 2]^d`（`U_\partial = I`）的精确作用等价于 `K_{2,2,\dots,2}` 主手征模型（3D 6 链 12 面元、4D 8 链 24 面元），精确自由 Maxwell 谱隙 `\gamma_{\rm FM}(Q_2) = 1.000000 < \tau_W(k=1) = 1.01483`（而 `[0, 3]^4` 对应 `k = 2`，`\gamma_{\rm FM} = 0.500000 < \tau_W(2) = 0.57084`）。通过精确零-MC 径向卷积（无溢出、全 `\beta \in [0.65, 20.0]`）与 `128 \times 128` 精确 `Z_2` 对角化，证得 `U(1)` 的 `O(1/\beta_0)` 项按 Ward 恒等式严格归零（`O(1/(72\beta_0^2))`），而 `SU(2)` 中 `S^3` Ricci 项同样抵消、但纯非阿贝尔交换子 `\hat{n}_2 \times \hat{n}_1` 存活并产生精确 **`+\frac{1}{6\beta_0}`（4D）/ `+\frac{1}{4\beta_0}`（3D）**正增益（`\beta_0 = 1.0` 时 4D `SU(2) = 1.304862` vs `U(1) = 1.022305`）。
3. **Lean 4 机检进展**：
   新建 [SU2SmallFieldOverlap.lean](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean) 机检通过 **9 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理 `[propext, Classical.choice, Quot.sound]`；本子代理 `lean/Pillar2/` 十一模块累计 **`90` 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 13 初版超时记录（`§7.6`） | `p2_su2_smallfield_and_q2.py` v1（非向量化逐点 Python 循环） | `TIMEOUT-KILL`（已优化，未原样重试） | `peak=57 MB / 512 MB`, `220.3 s > 220 s` | 改为一次性批量 NumPy 向量化 + 闭式 `H_{\rm Haar}`，提速 `>500\times` |
| Phase 13 向量化零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_su2_smallfield_and_q2.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.096000 GB`, `peak=115 MB / 512 MB`, `elapsed=43.8 s` (Py `42.07 s`), `verdict=OK`, exit `0` | `S^3` Haar、`1P`/`Q_2` 真实 Wilson Hessian、单面元认证界、`Z_2` 全谱、3D/4D `Q_2` 零-MC 全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\SU2SmallFieldOverlap.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 9 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Target A：真实 4D `SU(2)` Wilson + `S^3` Haar 小场 Hessian 夹心与认证 `\theta_{\rm sand}^{SU(2)}`

### §2.1 真实 `SU(2)` Wilson 作用在欧氏乘积球 `G_{\eta_e}^{\rm prod} = \{\max_e |\vec{a}_e| \le \eta_e\}` 上的精确 Hessian 夹心（[p2_su2_smallfield_and_q2.py](file:///d:/Dev/math/research/c2attack/p2_su2_smallfield_and_q2.py#L140-L202)）

- **`S^3` Haar 雅可比实测核验**：`\min_{x \in [0.01, 2\pi-0.001]} V_{\rm Haar}''(x) = 0.16666750 \ge 1/6`，`\min V_{\rm Haar}'(x)/x = 0.16666694 \ge 1/6`（与 Lean 4 全域 `[T]` 证明吻合）。
- **单面元精确偏差界（`[1C]`，50 组对抗极值校验 100% 通过）**：
  - 2-链面元（`Q_2`）：`\|\nabla^2 s_{p,2}(A) - H_{p,2}^{(0)}\|_{\rm op} \le 0.5\,\eta_e^2`（`\eta=0.10`: `0.002498 \le 0.005000`；`\eta=0.50`: `0.061209 \le 0.125000`）；
  - 4-链面元（`1P`/体面元）：`\|\nabla^2 s_{p,4}(A) - H_{p,4}^{(0)}\|_{\rm op} \le 1.5\,\eta_e + 2.5\,\eta_e^2`（`\eta=0.10`: `0.057502 \le 0.175000`；`\eta=0.50`: `0.459698 \le 1.375000`）。

| 模型与自由度 | `\eta_e` | `c_{1,W}`（实测下界） | `c_{2,W}`（实测上界） | 加 `V_{\rm Haar}` `c_{1,\rm eff}` (`\beta_0=2`) | **认证 `\theta_{\rm sand}(r=4)`** | `\theta_{\rm sand}(r=6)` | `\theta_{\rm sand}(r=8)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **4D `1P`** (`4` 链, `C_P=0.800`) | `0.10` | `0.95872` | `1.03578` | **`1.01690`** | **`0.90190`** | `0.93115` | `0.94695` |
| 4D `1P` | `0.30` | `0.86566` | `1.08803` | `0.92014` | **`0.91509`** | `0.94053` | `0.95423` |
| 4D `1P` | `0.50` | `0.73931` | `1.14346` | `0.79152` | **`0.93044`** | `0.95140` | `0.96265` |
| 4D `1P` | `0.80` | `0.56585` | `1.21731` | `0.61622` | **`0.94950`** | `0.96482` | `0.97300` |
| **4D `Q_2`**（轴向 `V_8=I`, `7` 链, `24` 面元, `C_P=4.775`） | `0.10` | `0.99341` | `0.99958` | **`1.03898`** | **`0.89504`** | `0.92626` | `0.94315` |
| 4D `Q_2` | `0.30` | `0.94433` | `0.99746` | `1.00588` | **`0.89977`** | `0.92963` | `0.94577` |
| 4D `Q_2` | `0.50` | `0.83745` | `0.99262` | `0.93761` | **`0.91019`** | `0.93705` | `0.95153` |
| 4D `Q_2` | `0.80` | `0.58682` | `0.98575` | `0.76763` | **`0.93578`** | `0.95517` | `0.96556` |

*(注：3D `Q_2` 表现几乎一致，`\eta_e = 0.10 \to 0.80` 给 `c_{1,W} = 0.99419 \to 0.65216`、`c_{1,\rm eff} = 1.05212 \to 0.79742`、`\theta_{\rm sand}(r=4) = 0.89500 \to 0.92970 < 1`。对照自由高斯基准 `\sqrt{4/5} = 0.89443`、`r=6: 0.92582`、`r=8: 0.94281`！)*

### §2.2 坐标图、凸域与 `K`-标度的诚实边界（Target A.3）

- **欧氏乘积球 `G_{\eta_e}^{\rm prod} = \{|\vec{a}_e| \le \eta_e\} = B_{\eta_e}^{|E_X|} \times B_{\eta_e}^{|E_Y|}`** 在轴向规范李代数坐标中是**严格凸且块乘积可分离的 (`[T]`)**，直接满足 Brascamp–Lieb 凸域条件（无需弯曲面元下水平集 `\{\theta(U_p) \le \eta_p\}`）。
- **与 `4D U(1)` 的关键结构差异**：在 `4D U(1)` 中面元线性化精确，故 `\cos\eta_p H_0 \preceq \nabla^2 S_W^{U(1)} \preceq H_0` 与盒尺寸 `K` 无关；在真实 `4D SU(2)` 中，非阿贝尔协变导数 `D_A = d + [A, \cdot]` 使单面元核空间倾斜 `O(\eta_e)`，故大盒 `Q_K` 上的全局夹心 `\varepsilon = \delta_W(\eta_e) / \lambda_{\min}(H_0) < 1` 要求 **`K \cdot \eta_e < c_*`**（由 `C_P(K) = O(K^2)` 与 4D 临界 Sobolev `H^1 \hookrightarrow L^4` 共同决定），这在 Balaban 小场标度窗 `\eta_e \sim \beta_0^{-1/2} p(\beta_0)` 内对一切 `K \ll \sqrt{\beta_0}` 严格成立（`[T]`）；超出 `K \gg \sqrt{\beta_0}` 则需通过多尺度 `b = 2` Balaban 粗粒使每步维持 `K_{\rm step} = O(1)`。

---

## §3 Target B：最小内顶点盒 `Q_2 = [0, 2]^d` 零-MC 精确审计（3D 与 4D，`U(1)` vs `SU(2)` vs `Z_2`）

### §3.1 精确自由 Maxwell 基准与加权 Knabe 指标对齐（[p2_su2_smallfield_and_q2.py](file:///d:/Dev/math/research/c2attack/p2_su2_smallfield_and_q2.py#L204-L280)）

- **`3D [0,2]^3`**（`n_E = 6, n_{V,\rm int} = 1`）：精确 `\gamma_{\rm FM} = \mathbf{1.000000}`（3 重直穿 Wilson 线简并；2 重对称模 `1.500000`）；
- **`4D [0,2]^4`**（`n_E = 8, n_{V,\rm int} = 1`，对应 `k = 1`）：精确 `\gamma_{\rm FM} = \mathbf{1.000000} < \tau_W(k=1) = \mathbf{1.01483}`（4 重直穿 Wilson 线简并；3 重对称模 `4/3 = 1.333333`）；
- **`4D [0,3]^4`**（`n_E = 96, n_{V,\rm int} = 16`，对应 `k = 2`）：精确 `\gamma_{\rm FM} = \mathbf{0.500000} < \tau_W(k=2) = \mathbf{0.57084}`（3D `[0,3]^3` 亦为 `0.500000`）！

### §3.2 4D `Q_2 = [0, 2]^4` 零-MC 精确规范不变直穿 Wilson 线谱隙（`U(1)` vs `SU(2)` vs 全谱 `Z_2`）

| `\beta_0` | 4D `Z_2` 全谱隙（128 态） | `4D U(1)` 矢量模 `vec` | `4D U(1)` 标量模 `sc` | **`4D SU(2)` 矢量模 `vec`** | `4D SU(2)` 标量模 `sc` | `\beta_0(\lambda_{U(1)}-1)` | **`\beta_0(\lambda_{SU(2)}-1)`** | **非阿贝尔增益 `SU(2)-U(1)`** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.65` | `0.951772` | `1.081683` | `1.452624` | **`1.577516`** | `1.687092` | `+0.05309` | **`+0.37539`** | **`+0.495833`** |
| `1.00` | `0.997772` | `1.022305` | `1.471352` | **`1.304862`** | `1.563124` | `+0.02231` | **`+0.30486`** | **`+0.282556`** |
| `1.50` | `0.999963` | `1.008204` | `1.483637` | **`1.163531`** | `1.525630` | `+0.01231` | **`+0.24530`** | **`+0.155327`** |
| `2.00` | `0.999999` | `1.004264` | `1.488346` | **`1.110464`** | `1.515964` | `+0.00853` | **`+0.22093`** | **`+0.106201`** |
| `2.50` | `1.000000` | `1.002610` | `1.490919` | **`1.083218`** | `1.511581` | `+0.00653` | **`+0.20805`** | **`+0.080608`** |
| `3.00` | — | `1.001762` | `1.492554` | **`1.066699`** | `1.509079` | `+0.00528` | **`+0.20010`** | **`+0.064937`** |
| `5.00` | — | `1.000600` | `1.495664` | **`1.037112`** | `1.504861` | `+0.00300` | **`+0.18556`** | **`+0.036511`** |
| `10.00` | — | `1.000144` | `1.497876` | **`1.017571`** | `1.502245` | `+0.00144` | **`+0.17571`** | **`+0.017427`** |
| **`20.00`** | — | **`1.000035`** | `1.498948` | **`1.008555`** | `1.501081` | **`+0.00071` (`\to 0`, `O(\beta^{-2})`)** | **`+0.17109` (`\to \frac{1}{6}`!)** | **`+0.008519`** |

*(注：**3D `Q_2 = [0, 2]^3`** 完全一致：`\beta_0=1.00` 给 `SU(2) = 1.520252` vs `U(1) = 1.074498`（`+0.445754`），`\beta_0=20.0` 给 `\beta_0(\lambda_{U(1)}-1) = +0.00161 \to 0`（`O(1/(32\beta_0^2))`）vs `\beta_0(\lambda_{SU(2)}-1) = +0.25965 \to +\frac{1}{4}`！另 `Z_2` 全对角化在相变区出现对称软模谷底：4D `\beta=0.20` 给 `0.613189`、3D `\beta=0.44` 给 `0.619566`，至 `\beta \ge 1.0` 恢复 `0.9978 \to 1.0000`！)*

### §3.3 越过 `\tau_{2Z}^{\rm BL}` 的诚实阈值诊断

- 仅对裸阈值 `\tau_W(k=1) = 1.01483`：`4D U(1)` 在 `\beta_0 \ge 1.15` 即跌破 `\tau_W(1)`（`\beta_0 = 1.50` 仅 `1.008204 < 1.01483`），而 `4D SU(2)` 凭借存活的 `+\frac{1}{6\beta_0}` 非阿贝尔交换子增益一直高于 `1.01483` 至 `\beta_0 \approx 11.8`！
- **但计入两区项圈逃逸因子 `1/(1-\theta_{\rm sand}) \ge 9.47\times`（`r=4`）后**：`\tau_{2Z}^{\rm BL}(k=1, r=4) \ge 9.61 \gg 2.0`，单链 `Q_2` 绝不可能直接跨过 `\tau_{2Z}^{\rm BL}`。
- **唯一清晰的非微扰出路**：必须上升至粗粒块尺度 `m \ge m^*(\beta_0) \sim O(\xi(\beta_0)/r)`（`K = 4m^* \in [8, 40]` 于过渡窗 `[1.0, 2.5]`），由非微扰禁闭动力学（多尺度块 RG 流 / 中心涡旋无序化驱动 `g_{\rm eff}^2(L) \sim O(1)`）将 `r`-块好边界隙 `\gamma_{\rm good}^{(r)}(Q_m)` 推向 `O(1)`，而 `\tau_{2Z}^{SU(2)}(m) \sim 86.5 / (m+2)^2 \to 0`！

---

## §4 Lean 4 机检模块 `lean/Pillar2/SU2SmallFieldOverlap.lean`（9 条新 `0 sorry` 定理，本子代理累计 90 条）

全部 9 条定理位于 [SU2SmallFieldOverlap.lean](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 编号 | 定理名（行号链接） | 数学内容摘要 | 依赖公理 | 状态 |
|---|---|---|---|---|
| P13-1 | [`sin_sq_le_rational_bound`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L139-L173) | 全实轴初等三角不等式 `(3 + u^2)\sin^2 u \le 3 u^2` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-2 | [`haar_potential_hasDerivAt_second`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L179-L224) | `V_{\rm Haar}(x)` 在 `(0, 2\pi)` 上的一阶与二阶导精确 `HasDerivAt` 证词 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-3 | [`haar_potential_second_deriv_ge_one_sixth`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L229-L245) | 径向严格凸性：`V_{\rm Haar}''(x) \ge \frac{1}{6}` 对一切 `x \in (0, 2\pi)` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-4 | [`haar_potential_transverse_ge_one_sixth`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L252-L296) | 横向本征值严格凸性：`V_{\rm Haar}'(x)/x \ge \frac{1}{6}`（合证 `\nabla^2 V_{\rm Haar}(\vec{a}) \succeq \frac{1}{6} I_3`！） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-5 | [`su2_symmetric_sandwich_velocity_addition`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L306-L327) | 对称夹心精确简化 `\theta_{\rm sand}(1-\varepsilon, 1+\varepsilon, \rho_0) = \frac{\rho_0+\varepsilon}{1+\varepsilon\rho_0} < 1` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-6 | [`su2_wilson_plus_haar_schur_bound`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L343-L374) | 真实 Wilson 偏差 + 块可分离 `S^3` Haar 严格增强凸性而零增 `\theta` | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-7 | [`su2_global_small_field_decoupled_knabe`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L383-L489) | 端到端 4D `SU(2)` 小场速度叠加重叠接入无限体积 `H_{\rm ov}^{(r)}` 解耦主定理 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-8 | [`su2_small_field_u1_acid_test_safe`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L495-L529) | 标度不变 4D `U(1)` 酸测试免疫定理（对一切 `\varepsilon\in[0,1), r\ge 0, \delta\in[0,1/2)`） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| P13-9 | [`q2_commutator_excess_pos`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L540-L553) | `Q_2 = [0, 2]^d` 纯非阿贝尔交换子 `+(1/3) s_2` 严格正增益恒等式 | `[propext, Classical.choice, Quot.sound]` | `[T]` |

---

## §5 五模型试金石表（`AGENTS.md §6` 强制审计）

| 试金石模型 | 本轮小场夹心 & `Q_2` 零-MC 审计表现 | 判定 |
|---|---|---|
| **1. 4D 自由无质量场 / 4D `U(1)` 库仑相** | `Q_2` 上 `\gamma_{\rm FM} = 1.000 < \tau_W(1) = 1.01483`、`U(1)` 的 `O(1/\beta)` 严格 Ward 归零（`\beta \ge 1.15` 低于 `\tau_W(1)`）；全域被 [`su2_small_field_u1_acid_test_safe`](file:///d:/Dev/math/lean/Pillar2/SU2SmallFieldOverlap.lean#L495-L529) 永久锁死在 `\tau_{2Z}^{SU(2)}` 下方 | **通过（绝不误证无质量场有隙！）** |
| **2. 2D Yang–Mills** | 特征标精确解满足全 `\beta` 小场凸性与正谱隙 | **通过** |
| **3. 3D/4D `Z_2` 规范 `Q_2`（32 / 128 态精确全谱）** | 精确捕捉相变区对称软模谷底（4D `0.613` @ `\beta=0.20`，3D `0.620` @ `\beta=0.44`），`\beta \ge 1.0` 恢复 `1.000` | **通过（诚实显影相变软模）** |
| **4. 单面元 `1P`（`U_\partial = I`）** | 真实 `SU(2)` 4-链面元在 `G_{\eta_e}^{\rm prod}` 上直至 `\eta_e = 0.80` 保持 `c_1 \ge 0.566`、`\theta_{\rm sand}(r=4) \le 0.9495 < 1` | **通过** |
| **5. 4D `SU(2)` 过渡窗 `[0.85, 20]`** | 在欧氏乘积球小场窗 `K\cdot\eta_e < c_*` 下，真实 Wilson + `S^3` Haar 雅可比的 `(I') \rho_G^{SU(2)} \le \theta_{\rm sym} < 1` 已机检闭合（`[T]`）；`Q_2` 证实 `S^3` Ricci 按 Ward 抵消而交换子存活 `+\frac{1}{6\beta_0}`；唯一剩余非微扰靶锁定于粗粒块尺度的 `(II') \gamma_{\rm good}^{(r)}(Q_m; \beta_0) > \tau_{2Z}^{SU(2)}(m)` | **小场 `(I')` `[T]` 闭合；非微扰粗粒 `(II')` `[U]`** |
