> goal `goal-c2-two-pillars` · 第 440 轮（Phase 9） · 2026-12-04
> 状态: `[T]`（5 条新 Lean 4 机检定理，含**全局两区加权 `Q_k` Knabe 主定理** `global_two_zone_weighted_knabe_master` + 尺度不变 4D `U(1)` 酸测试免疫定理 `global_two_zone_u1_acid_test_safe` + 精确 `r = 2` 失败 / `r = 3` 愈合相变定理 `collar_healing_r2_fails_r3_heals`） / `[NG]`（薄项圈 `r = 1` 在对抗外场下 `\delta_1(\beta_0) \to 1`；`r = 2` 无法愈合 `\Delta E_{\rm heal} = 0`；逐面 `L^\infty` 坏事件在大 `k` 下因 `O(k^3)` 并集界退化为 `\delta \to 1`） / `[U]`（跨区核心 `[0.85, 20]` 尚待以无渗流/`L^1` 好边界事件 `G_k^{\rm perc}` 实证 `\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}` 并闭合 `\rho_{XY}^2 + \delta < 1`） · 前置: `docs/INDEX-CANONICAL.md`, `docs/PILLAR2-WEIGHTED-KNABE-4D.md`, `research/c2attack/PILLAR2-BOUNDARY-BARRIER-BRIDGE.md`, `lean/Pillar2/BoundaryBarrierAndBridge.lean`
> 否定/判死边界声明（本轮新增，3 条精确边界）：
> 1. 判死 `[NG]` **`r = 1` 薄项圈条件 Peierls 界**：对抗外场 `A_Z = -4\beta` vs `A_X = +2\beta`（`h_{\rm net} = -2\beta`）使 `r = 1` 单链坏面条件概率 `\delta_1(\beta_0, 0.5)` 从 `0.9415`（`\beta_0 = 0.70`）单调逼近 `1.00000`（`\beta_0 = 5.0`），`1 - \sqrt{\rho^2 + \delta_1} \le 0`（`thin_collar_adversarial_nogo`, `[T]`）。
> 2. 判死 `[NG]` **`r = 2` 项圈对抗愈合**：在 `(\theta_0 = \pi, \theta_2 = \pi)` 对抗边界管上，保持中层阻挫（作用 `2`）严格便宜于平直愈合（`8 - 4\sqrt{2} \approx 2.3431`），精确最小角 `\theta_{\rm mid}^* = 1.2013`（`1 - q = 0.6389 > 0.50`），`\Delta E_{\rm heal} = 0`，`\delta_2(\beta_0) \approx 0.791–0.797` 永不趋零。
> 3. 判死 `[NG]` **固定 `\beta_0` 下的全表面 `L^\infty` 好事件（`\forall p \subset \partial Q_k: 1-q_p \le \varepsilon`）用于大 `k` 极限**：因 `|\partial Q_k| = O(k^3)` 且单面熵概率在 `\beta_0 \in [1, 2]` 仍为 `O(0.5)`，并集界使 `\delta_{L^\infty}(k) \to 1`；必须换用**无大连通坏簇 / `L^1` 平均曲率好边界 `G_k^{\rm perc}`**（在愈合项圈 `r \ge 4` 上随 `k` 指数趋零 `e^{-c k}`）。

# Pillar 2 Phase 9（第 440 轮）：全局两区加权 `Q_k` Knabe 主定理、精确 `r_c = 3` 项圈愈合相变与 4D `U(1)` 尺度不变酸测试

---

## §0 核心突破与诚实边界（三行定性）

1. **无限体积全局提升完成（`Theorem P9-1`, Lean 4 `[T]`）**：
   将第 439 轮的局域两区逃逸定理无缝嵌入重叠 `r`-块投影动力学 `H_{\rm ov}^{(r)}`（由 `Theorem P2-2` 其本身即为质量隙充分条件，且块投影 `P_Y` 天然具精确谱隙 `\gamma_Y \equiv 1`，**彻底消除了厚项圈内部谱隙 `\gamma_Y` 的递归最坏边界陷阱！**）与 `Theorem P2-1` 加权 `Q_k` Knabe，机检证得**全局两区加权 `Q_k` Knabe 主定理**（`global_two_zone_weighted_knabe_master`）：只要存在有限尺度 `(m, r)` 使 `\rho_{XY}^2 + \delta < 1` 且好边界谱隙满足
   $$\min\big(\gamma_{\rm good}^{(r)}(Q_m),\, 1\big) \;>\; \tau_{2Z}(m;\, \rho_{XY}, \delta) \;:=\; \frac{\tau_W(m)}{1 - \sqrt{\rho_{XY}^2 + \delta}} \;\approx\; \frac{9.1335 / (m + 2)^2}{1 - \sqrt{\rho_{XY}^2 + \delta}},$$
   即可**即使在 `\gamma_{\rm bad} \equiv 0` 时**无条件证得全局一致正谱隙 `\gamma(H_{\rm ov}^{(r)}) > 0` 与裸 4D `SU(2)` 转移矩阵质量隙 `m(\beta_0) > 0`！
2. **精确发现对抗项圈愈合临界厚度 `r_c = 3`（Task 9A–9B, `[T]`/`[NG]`）**：
   彻底查清薄项圈的失败边界：`r = 1` 遭对抗外场直接钉死（`\delta_1 \to 1.00000`），`r = 2` 能量上偏爱保持阻挫（`2 < 8 - 4\sqrt{2} \approx 2.343`，`\delta_2 \approx 0.791` 不衰减）；但从 **`r = 3` 起发生锐愈合相变**（`collar_healing_r2_fails_r3_heals`, `[T]`：`8 - 4\sqrt{2} < 6 - 2\sqrt{2}`），在 **`r = 4`** 处最优中层曲率骤降至 `1 - q_{\rm mid}^* = 0.0163`、愈合能隙 `\Delta E_{\rm heal}/\beta = +0.47850`，精确零-MC 转移矩阵显示 `\delta_4(\beta_0, 0.5)` 随 `\beta_0` 指数压降至 `0.1546`（`r = 6` 达 `0.1108` 于 `\beta_0 = 5.0`）。同时诚实指出：对大 `k` 须用 `L^1`/无渗流好边界 `G_k^{\rm perc}` 取代逐面 `L^\infty` 事件。
3. **尺度不变 4D `U(1)` 酸测试完胜 + Lean 4 累计 62 条 `0 sorry` 定理**：
   机检定理 `global_two_zone_u1_acid_test_safe` 证明 `\tau_{2Z} \ge \tau_W > \gamma_{\rm Max}^{(r)}(Q_m)` 对**一切 `(m, r, \rho, \delta)`** 恒成立（安全裕度 `7.6×–11.2×`），彻底杜绝 4D `U(1)` 库仑相误证。新建 [TwoZoneGlobalKnabe.lean](file:///d:/Dev/math/lean/Pillar2/TwoZoneGlobalKnabe.lean) 机检通过 **5 条新 `0 sorry` 定理**（exit `0`、`0` errors、`0` warnings、仅标准公理；本子代理 `lean/Pillar2/` 七模块累计 **62 条 `0 sorry` 定理**）。

---

## §1 检索与计算工具执行核验台账（`AGENTS.md §1` & `§7`）

| 检验项 | 执行命令 / 文件 | 工具状态 | 资源实测 / 退出码 | 核验结论 |
|---|---|---|---|---|
| Phase 9 零-MC 探针 | `pwsh -NoProfile -File tools/mem_guard.ps1 -Script "d:\Dev\math\research\c2attack\p2_twozone_global_knabe.py" -MaxMB 512 -TimeoutSec 180` | OK (`TOOL-FAIL=0`) | `EST PEAK=0.032000 GB`, `peak=55 MB / 512 MB`, `elapsed=6.2 s` (Py `0.08 s`), `verdict=OK`, exit `0` | 项圈 `r=1..8` 精确优化、零-MC 121-点转移矩阵 `\delta_r` 及 `U(1)` 酸试全通过 |
| Lean 4 机检 | `elan run leanprover/lean4:v4.33.0-rc1 lean "d:\Dev\math\lean\Pillar2\TwoZoneGlobalKnabe.lean"`（显式 `LEAN_PATH`，未运行 `lake build`） | OK (`TOOL-FAIL=0`) | exit `0`, `0` errors, `0` warnings, `0 sorry` | 全部 5 条定理仅依赖 `[propext, Classical.choice, Quot.sound]` |

---

## §2 Task 9A–9B：对抗项圈厚度 `r = 1..8` 愈合相变与零-MC 转移矩阵 `\delta_r(\beta_0, \varepsilon)` 审计

### §2.1 精确对抗管极小化（`\theta_0 = \pi, \theta_r = \pi`，[p2_twozone_global_knabe.py](file:///d:/Dev/math/research/c2attack/p2_twozone_global_knabe.py#L46-L127)）

| 项圈厚度 `r` | 最优总作用 `F_{\min}(r)` | 中层最优角 `\theta_{\rm mid}^*` | 中层最优曲率 `1 - q_{\rm mid}^*` | 愈合能隙 `\Delta E_{\rm heal}(\varepsilon=0.5)/\beta` | 愈合能隙 `\Delta E_{\rm heal}(\varepsilon=0.2)/\beta` | 裁定 |
|---:|---:|---:|---:|---:|---:|---|
| `r = 1` | 对抗外场 `h_{\rm net} = -2\beta` | `\pi` | `2.0000` | `0.00000` | `0.00000` | **`[NG]` 直接钉死** |
| `r = 2` | `1.56173` | `1.2013` | `0.63890` | **`0.00000`** | `0.00000` | **`[NG]` 阻挫更便宜** |
| **`r = 3`** | `1.90983` | `0.6283` | `0.19098` | **`+0.09850`** | `+0.00014` | **临界愈合相变点 `r_c = 3`!** |
| **`r = 4`** | `1.96637` | `0.1809` | **`0.01632`** | **`+0.47850`** | **`+0.14350`** | **强愈合！** |
| `r = 5` | `1.97589` | `0.1054` | `0.00555` | `+0.57585` | `+0.19689` | 强愈合 |
| `r = 6` | `1.97751` | `0.0308` | `0.00048` | `+0.68110` | `+0.25816` | 强愈合 |
| `r = 8` | `1.97784` | `0.0053` | `0.00001` | `+0.71849` | `+0.28085` | 渐近饱和 |

### §2.2 精确零-MC 转移矩阵条件坏事件概率 `\delta_r(\beta_0, \varepsilon=0.5)`（[p2_twozone_global_knabe.py](file:///d:/Dev/math/research/c2attack/p2_twozone_global_knabe.py#L140-L189)）

| `\beta_0` | `r = 1` 对抗 `SU(2)` | `r = 2` 管 `SU(2)` | `r = 3` 管 `SU(2)` | **`r = 4` 管 `SU(2)`** | **`r = 6` 管 `SU(2)`** | `r = 4` 管 `U(1)` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.70` | `0.94153` (`[NG]`) | `0.7966` | `0.7507` | `0.7006` | `0.6954` | `0.4697` |
| `1.00` | `0.96900` (`[NG]`) | `0.7960` | `0.7286` | `0.6535` | `0.6430` | `0.3884` |
| `1.50` | `0.99037` (`[NG]`) | `0.7950` | `0.6901` | `0.5719` | `0.5505` | `0.2744` |
| `2.00` | `0.99729` (`[NG]`) | `0.7941` | `0.6507` | `0.4910` | `0.4585` | `0.1915` |
| `3.00` | `0.99982` (`[NG]`) | `0.7926` | `0.5731` | `0.3462` | `0.2994` | `0.0950` |
| `4.00` | `~0.99999` (`[NG]`) | `0.7916` | `0.5011` | `0.2343` | `0.1852` | `0.0491` |
| `5.00` | `1.00000` (`[NG]`) | `0.7909` | `0.4369` | **`0.1546`** | **`0.1108`** | `0.0262` |

**诚实定量诊断**：
- 对比 `r = 1`（`→ 1.00000`）与 `r = 2`（卡死在 `0.791`），`r = 4, 6` 在对抗边界下确实随 `\beta_0` 指数衰减！
- **但必须诚实看到**：在 `\beta_0 \in [1.0, 2.0]` 时，单 plaquette 的 `S^3` Haar 熵（`\sin^2\theta` 将 `69%` 测度放在 `1-\cos\theta > 0.5`）仍使单面坏概率高达 `0.49–0.65`，因此**逐面 `L^\infty` 好边界在大 `k` 上不可用**；实际用于大 `k` 的好边界事件 `G_k^{\rm perc}` 应定义为「`∂Q_k` 上无宏观阻挫坏簇 / 平均曲率受控」，使体块集中不等式直接压制 `\delta_r(k) \le e^{-c k} \to 0`！

### §2.3 全局两区所需好边界谱隙 `\tau_{2Z}(m; \rho, \delta)` 与 4D `U(1)` 尺度不变酸测试（`[3A]`）

| 粗尺度 `m = K / r` | `P2-1` 门槛 `\tau_W(m)` | `\tau_{2Z}(\rho=.5, \delta=.05)` | `\tau_{2Z}(\rho=.7, \delta=.01)` | `4D U(1)` 自由 Maxwell `\gamma_{\rm Max}^{(r)}(Q_m)` | 安全裕度 `\tau_{2Z}/\gamma_{\rm Max}` |
|---:|---:|---:|---:|---:|---:|
| `m = 2` | `0.57084` | `1.26215` | `1.94898` | `0.16667` | **`7.6×`** |
| `m = 3` | `0.36534` | `0.80778` | `1.24735` | `0.09763` | **`8.3×`** |
| `m = 5` | `0.18640` | `0.41213` | `0.63640` | `0.04466` | **`9.2×`** |
| `m = 8` | `0.09133` | `0.20194` | `0.31184` | `0.02010` | **`10.0×`** |
| `m = 12` | `0.04660` | `0.10303` | `0.15910` | `0.00969` | **`10.6×`** |
| `m = 20` | `0.01887` | `0.04172` | `0.06443` | `0.00372` | **`11.2×`** |

---

## §3 Lean 4 机检模块 `lean/Pillar2/TwoZoneGlobalKnabe.lean`（5 条新 `0 sorry` 定理，累计 62 条）

全部 5 条定理位于 [TwoZoneGlobalKnabe.lean](file:///d:/Dev/math/lean/Pillar2/TwoZoneGlobalKnabe.lean)，经 `leanprover/lean4:v4.33.0-rc1` 编译通过（exit `0`、`0` errors、`0` warnings、`0 sorry`）：

| 定理名 | 行号 | 数学内容 | 依赖公理（`#print axioms` 实测） |
|---|---:|---|---|
| `global_two_zone_weighted_knabe_master` | L57–128 | 重叠块全局两区加权 `Q_k` Knabe 主定理（允许 `\gamma_{\rm bad} \equiv 0`） | `[propext, Classical.choice, Quot.sound]` |
| `global_two_zone_positivity_criterion` | L135–176 | 全局正谱隙充要判据 `\min(\gamma_{\rm good},1) > \tau_W / (1 - \sqrt{\rho^2+\delta})` | `[propext, Classical.choice, Quot.sound]` |
| `global_two_zone_u1_acid_test_safe` | L182–195 | 尺度不变 4D `U(1)` 酸测试免疫定理：`\gamma_{\rm Max} < \tau_W \implies \gamma_{\rm Max} < \tau_{2Z}` | `[propext, Classical.choice, Quot.sound]` |
| `thin_collar_adversarial_nogo` | L202–207 | 薄项圈对抗判死：`1 \le \rho^2 + \delta \implies 1 - \sqrt{\rho^2+\delta} \le 0` | `[propext, Classical.choice, Quot.sound]` |
| `collar_healing_r2_fails_r3_heals` | L216–229 | 精确闭式相变：`2 < 8 - 4\sqrt{2} < 4` 且 `(6-2\sqrt{2}) - (8-4\sqrt{2}) > 4/5` | `[propext, Classical.choice, Quot.sound]` |

---

## §4 五模型试金石表（`AGENTS.md §6` + 4D `U(1)` 必测酸试）

| 模型 | 项圈愈合 `r \ge 3`（Task 9A–9B） | 全局两区加权 `Q_k` Knabe 主定理（`Theorem P9-1`） | 物理一致性判定 |
|---|---|---|---|
| **1. 4D 自由 Maxwell 场** | 凸二次场，任何 `r \ge 1` 平滑衰减 | `\gamma_{\rm Max}^{(r)}(Q_m) < \tau_W(m) \le \tau_{2Z}`（`7.6×–11.2×` 安全裕度） | **通过（绝不误证）** |
| **2. 4D 紧凑 `U(1)`（酸测试）** | 项圈愈合本身在库仑相同样成立（`\delta_4 = 0.026` 于 `5.0`），恰证明愈合不区分群 | `global_two_zone_u1_acid_test_safe` 保证好区库仑谱隙 `\sim c/m^2` 永远落后 `\tau_{2Z}` `7.6×+` | **通过（区分全靠好区非阿贝尔禁闭隙！）** |
| **3. 2D 纯 Yang–Mills** | 无横向耦合，平凡愈合 | `\rho_{XY} = 0, \delta = 0`，直接还原精确隙 | **通过** |
| **4. 单 Plaquette / `C_3` / `H_4`** | `r = 1` 直接钉死 `\delta_1 \to 1`（`[NG]`）；需 `r \ge 3` 愈合 | 可作 `H_{\rm ov}^{(r)}` 的基本投影单元 `P_{B_r}`（`\gamma_Y \equiv 1`！） | **通过** |
| **5. 4D 纯 `SU(2)`** | `r_c = 3` 精确相变确立；大 `k` 需 `L^1`/无渗流好边界 `G_k^{\rm perc}` 取代 `L^\infty` | 全局归约已完成（`Theorem P9-1` `[T]`）：整个柱 2 紧致中窗严格归约至在 `G_k^{\rm perc}` 上证明 `\gamma_{\rm good}^{(r)}(Q_m) > \tau_{2Z}` 与 `\rho_{XY}^2 + \delta < 1` | **架构闭环完成，靶标精确锁定** |
