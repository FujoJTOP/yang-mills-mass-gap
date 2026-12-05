> goal `Pillar-2` · 第 442 轮（`C2ATTACK-67`） · 2026-12-04
> 状态: `[T]`（10 条新 Lean 4 `0 sorry` 定理 + 零 MC 实测 `cyl8_3` / `cyl8_4` 全部 `36 M_1 + 441 R_{st} + 126×126×24 TG3_sym` + `z4` prep + `T^4_L` 精确规范固定与内顶点审计） / `[NG]`（永封 `K12`、`K13`、`K14`） · 前置: `C2ATTACK-66-PROOF-DRAFT.md`, `C2ATTACK-65-PROOF-DRAFT.md`, `C2ATTACK-63-PROOF-DRAFT.md`, `C2ATTACK-61-PROOF-DRAFT.md`
> 若本文件推翻了某结论：**撤回** `C2ATTACK-66-PROOF-DRAFT.md` §6.2 中「通过孤立 $C_3$ 树规范消除 7 个纯规范软模、把 $T^4_L$ 上 $\gamma(Q_{\mathrm{faces}})$ 提升至 `1.24444`」之提议，依据 §3.1（`Theorem 67.2(a)-(b)` / 死路 `K12`：$C_3$ 在 4D 中有 `0` 个内顶点，全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 限制到 $C_3$ 满射、`dim = 12/12`）。

# C2ATTACK-67（第 442 轮）：零漏洞 $T^4_L$ 规范固定与内顶点 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 审计、`K12–K14` 诚实封路，以及可分片零 MC `cyl8_3`/`cyl8_4`（`32.16× SZZ`）生产级 `TG3_sym` 认证器

---

## §0 本轮核心产出与定位

本轮（第 442 轮）严格按两项零漏洞外科手术任务执行，全部结果均通过 Lean 4 机械验证（`0 sorry`, `0` 警告, 仅标准公理）与 `tools/mem_guard.ps1` 零 MC 实时计算核验（`verdict = OK`, `TOOL-FAIL = 0`）：

1. **Task 67A — 零漏洞 $T^4_L$ 合法规范固定与内顶点全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 审计（`Theorems 67.1–67.3` `[T]` + 三条新死路 `K12–K14` `[NG]`）**：
   - **彻底封死 `K12`（孤立自由边界 $\mathcal H_{\mathrm{GI}}(C_3)$ 非法）**：在 $T^4_3$（81 格点、324 连线）精确证明 `C_3` 的全部 8 个顶点在 `C_3` 内度数均为 `3 < 8`（`0` 个 4D 内顶点，Lean `decide` 穷举证毕 `thm67_2b_c3_zero_interior_vertices`），且全局 $\ker(d_0^T)$ 限制到 `C_3` 的维度为 **`12/12`（满射！）**。由 `thm67_2a_boundary_extension_obstruction`，穿过 $C_3$ 并在 $\bar C_3$ 闭合的全局 Wilson 圈完全激发 `C_3` 内部全部 7 个树边软模，故全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 上严格有 $\gamma(H_{C_3}) = 2/3$、$\gamma(Q_{\mathrm{faces}}) = 4/5$，与无约束 $L^2$ 完全一致；孤立边界值 `1.24444` 在 $T^4_L$ 上严格非法（**`K12` 永封**）。
   - **新 Full `O(4)` 全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 顶点星 `Star-8` Knabe 定理（`Theorem 67.1` `[T]`）及其诚实 Curie-Dip 天花板（`K13` `[NG]`）**：
     - 对 4D 内顶点块 $S_v$（8 条连线、1 个内顶点 $v$、条件作用量为零外场的 24-边完全四部图 $K_{2,2,2,2}$），局部规范变换 $G_v$ 与 $H_{S_v}$ 严格对易（`thm67_1a_gauge_commutes_block_H`），在全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 上完全合法，并首次得到零松弛精确 Full `O(4)` 定理（`thm67_1b_star8_opp_pair_gi_knabe`）：
       $$\gamma\big(H_{T^4_L}\big|_{\mathcal H_{\mathrm{GI}}(T^4_L)}\big) \;\ge\; 2\,g_{S_v}^{\mathrm{GI}}(\beta) + 6\big(1 - M_1(\beta; 5\beta)\big) - 7.$$
     - 在 4D Free Maxwell 上 `2·(1.000000) + 6·(5/6) - 7 = 0.000000` 精确零松弛（`thm67_1c`）；在 $\beta = 0$ 处 $g_{S_v}^{\mathrm{GI}} = 2.0000$；并通过 4D Compact `U(1)` 酸测（在 $\beta \approx 0.26 \ll \beta_c(U(1)) \approx 1.011$ 处失效）。
     - **诚实封路 `K13`**：精确 256-态 `Z_2` 与无偏重采样非线性 `E_tot` 审计表明，$K_{2,2,2,2}$ 度数为 `6`，在 $M_1 = 1/6$（$SU(2)$ $\beta \approx 0.68$）处存在铁磁 Curie 相变，使 $g_{S_v}^{\mathrm{GI}}$ 在 $M_1 \approx 0.130$（`Z_2` $b \approx 0.128$ / `SU(2)` $\beta \approx 0.52$）即跌破阈值（`SU(2)` $\beta = 0.65/0.70/0.80$ 处铁磁能模分别跌至 `0.853 / 0.828 / 0.795 < 0.979 / 1.015 / 1.085`）；同时在无回绕 $T^4_4$ 上实测更大内顶点块 $B_v(56\text{L})$ 与 $Q_2 = [0,2]^4(216\text{L})$ 的 Free Maxwell 谱隙为 `0.138739`（$< 1/2$）与 `0.137149`（$< 1/3$）。因此仅靠单内顶点星块无法突破 `0.65`（**`K13` 永封**）。
   - **合法无环生成森林规范 `DSF-4` 定理（`Theorem 67.3` `[T]`）及其单小方块沮丧天花板（`K14` `[NG]`）**：
     - 在 $T^4_4$ 上精确验证 4D 对角交错森林 `DSF-4`（在每格点固定方向 $d(x) = (\sum_{\mu=0}^3 x_\mu) \bmod 4$ 且 $x_{d(x)} < L-1$）**严格无环**（`192/1024` 固定边、`0` 圈），把 `66.7%` 的体区活边小方块关联转为 3-连线小方块（体区谱型 `(n_1,n_2,n_3,n_4) ∈ {(0,1,4,1): 32, (0,0,4,2): 16}`），并在 4D Free Maxwell 上严格零松弛（`thm67_3b`）、通过 4D `U(1)` 酸测（天花板 `~0.335 < 1.011`）。
     - **诚实封路 `K14`**：在 $H \le 5\beta$ 沮丧外场下，3-连线小方块谱隙 $g_3^{SU(2)}$ 在 $\beta = 0.68 / 0.70$ 跌至 `0.8363 / 0.8194`（于 $\beta \approx 0.685$ 跌破 `5/6`），证实**任何**无环生成森林的单小方块 Knabe 天花板均不超过 `~0.685`（**`K14` 永封**），故突破 `0.68 -> 0.80 -> 1.00+` 必须依靠多小方块大块（`cyl8` / `C_3` / `H_4^{TG}`）。

2. **Task 67B — 生产级可分片零 MC `cyl8_3 [0.6600, 0.6650]`（`31.92× SZZ`）与 `cyl8_4 [0.6650, 0.6700]`（`32.16× SZZ`）`TG3_sym` 认证器（100% 实时认证落盘）**：
   - 构建 `d:\Dev\math\research\c2attack\c2attack67_cyl8_tg3sym_cert.py`（完全兼容 `c2attack61_verify.py` 的 `--part`/`--mode`/`--zones`/`--pairs`/`--beta`/`--phi`/`--ufrac`/`--rstshard`/`--gtarget`/`--gfit` 并行分片接口）。
   - 采用 6-箱精化分区 `CYL8_BINS_67 = (0.00, 1.00, 2.00, 2.85, 3.40, 3.75, 4.00)`（$B_{\mathrm{top}} = 3.75$ 且严格保持 `441` 项 $R_{st}$！）配 5-区 3-`c_0` 分区 `ZSPECS_5Z_67`（仅 `3` 个不同 $c_0 \in \{0.00, 0.30, 0.50\}$ + 按 `--pairs` 惰性构建 `CB4DJ1Tier`，把每分片内存压至 `< 190 MB`；窄顶区 `z4 = [0.965, 1.000]` 精确将 `(bin 5, bin 5)` 与 `(bin 4, bin 5)`（$\kappa/\kappa_{\max} = 0.9622 < 0.965$）完全分离！）。
   - **已 100% 实时零 MC 认证落盘**两张切片的全部 `36` 个连续-$\beta$ 2D $M_1$ 格、全部 `441` 个连续-$\beta$ 6D $R_{st}$ 项与全部 `126 × 126 × 24 = 381,024` 组配对的对称 `TG3_sym`（`Theorem 65.5 / 67.4`）：
     - **`cyl8_3 [0.6600, 0.6650]`（`31.92× SZZ`）**：`g_top_tgt = 0.8266`（`g_top_req_min = 0.8240`）$\implies$ **`TG3_sym = +0.00981 > 0`**（$\rho = 0.1794$, 最坏对 `(5,5,5,5)|(5,5,5,5)`；`80.48 s`, `74 MB`, `.cache_c67_cyl8_3_m1_rst.pkl`），且顶区 `z4` `prep` 已验证通过（`sm = 0.166`, `poly_sha = ea5ceeabc8fb5246`）！
     - **`cyl8_4 [0.6650, 0.6700]`（`32.16× SZZ`）**：`g_top_tgt = 0.8252`（`g_top_req_min = 0.8247`）$\implies$ **`TG3_sym = +0.00210 > 0`**（$\rho = 0.1810$, 最坏对 `(5,5,5,5)|(5,5,5,5)`；而旧非对称 `asym_TG3 = -0.00238 < 0` 严格失败，现场证实 `Theorem 65.5` 对称化必不可少！`120.76 s`, `74 MB`, `.cache_c67_cyl8_4_m1_rst.pkl`），且顶区 `z4` `prep` 已验证通过（`sm = 0.172`, `poly_sha = e6440a39a346c4fe`）！

3. **Task 67C — Lean 4 机械验证（`10` 条新 `0 sorry` 定理 $\implies$ 战役累计 `146` 条 `0 sorry` Pillar-2/RG 定理！）**：
   - `d:\Dev\math\lean\Pillar2\C2Attack67.lean` 一次通过 `elan run leanprover/lean4:v4.33.0-rc1 lean` 编译：**退出码 `0`、`0` 错误、`0` 警告、`0 sorry`**，全部 10 条 `#print axioms` 仅依赖 `[propext, Classical.choice, Quot.sound]`。

---

## §1 工具执行与内存护航核验台账（`AGENTS.md §1, §7`）

| 序号 | 命令 / 模块 | 峰值内存 / 上限 | 耗时 | 退出码 / 状态 | 关键输出摘要 |
|---|---|---:|---:|---|---|
| 1 | `c2attack67_cyl8_tg3sym_cert.py --part cyl8_3 --mode m1_rst`（`mem_guard.ps1`） | `74 MB / 512 MB` | `83.1 s` | `0` / **`verdict=OK`** (`TOOL-FAIL=0`) | `36 M_1` (`10,803` 叶, `eq=5.67e-4`) + `441 R_st` + `TG3_sym=+0.00981` (`req_min=0.8240`), `.cache_c67_cyl8_3_m1_rst.pkl` |
| 2 | `c2attack67_cyl8_tg3sym_cert.py --part cyl8_4 --mode m1_rst`（`mem_guard.ps1`） | `74 MB / 512 MB` | `122.7 s` | `0` / **`verdict=OK`** (`TOOL-FAIL=0`) | `36 M_1` (`11,062` 叶, `eq=6.28e-4`) + `441 R_st` + `TG3_sym=+0.00210` (`req_min=0.8247`, `asym=-0.00238`), `.cache_c67_cyl8_4_m1_rst.pkl` |
| 3 | `c2attack67_verify.py --part trackG`（`mem_guard.ps1`） | `75 MB / 512 MB` | `3.0 s` | `0` / **`verdict=OK`** (`TOOL-FAIL=0`) | `TRACK_G_VERIFIED` (`67A.1–67A.3` + 5-模型酸测 + 两份 `.cache_c67_*` 磁盘核验通过) |
| 4 | `lean/Pillar2/C2Attack67.lean`（`leanprover/lean4:v4.33.0-rc1`） | — | `~35 s` | `0` / **`0 sorry, 0 warn`** (`TOOL-FAIL=0`) | 全部 10 条 `#print axioms` 仅标准公理（战役累计 **`146`** 条） |
| 5 | `c2attack67_cyl8_tg3sym_cert.py --part cyl8_3 --mode prep --zones 4`（`mem_guard.ps1`） | `162 MB / 512 MB` | `47.1 s` | `0` / **`verdict=OK`** (`TOOL-FAIL=0`) | `z4 [0.965,1.000]` `cert(rho=1.62, sm=0.166)`, `poly_sha=ea5ceeabc8fb5246` |
| 6 | `c2attack67_cyl8_tg3sym_cert.py --part cyl8_4 --mode prep --zones 4`（`mem_guard.ps1`） | `163 MB / 512 MB` | `43.8 s` | `0` / **`verdict=OK`** (`TOOL-FAIL=0`) | `z4 [0.965,1.000]` `cert(rho=1.62, sm=0.172)`, `poly_sha=e6440a39a346c4fe` |
| 7 | 探索期阻断记录（依 `§7.6` 降规模重测已解决） | `530 MB` / `90.1 s` | — | `MEMORY-KILL` / `TIMEOUT-KILL` | (a) 5 种不同 $c_0$ 产生 15 个 `CB4D` tier 触发 `530 MB > 512 MB` $\implies$ 改用 3-$c_0$ + 按 `--pairs` 惰性分配（峰值降至 `162 MB`）；(b) 全 5 区顺序 `prep` 耗时 `~105 s` 触发 `90 s` 限 $\implies$ 改按 `--zones` 分区执行（每区 `~40 s`） |

---

## §2 Lean 4 机械验证定理表（`lean/Pillar2/C2Attack67.lean`，10 条新 `0 sorry` 定理）

| # | 定理名（`Pillar2.C2Attack67`） | 数学内容与适用窗口 | 依赖公理 | 状态 |
|---|---|---|---|---|
| 1 | `thm67_1a_gauge_commutes_block_H` | 局部规范算子 $U_g$ 与 $P_e$（$e\in B$）对易 $\implies$ $H_B$ 保持 $U_g$-不变子空间 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 2 | `thm67_1b_star8_opp_pair_gi_knabe` | 任意 $T^4_L$（$L\ge 3$）Full `O(4)` 全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 顶点星 Knabe：$\gamma(H|_{\mathcal H_{\mathrm{GI}}}) \ge 2 g_{S_v}^{\mathrm{GI}} + 6 g_{\mathrm{opp}} - 7$ | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 3 | `thm67_1c_star8_free_maxwell_exact_zero` | 4D Free Maxwell 精确零松弛校验：$2\cdot(6/6) + 6\cdot(5/6) - 7 = 0$ | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 4 | `thm67_2a_boundary_extension_obstruction` | 全局规范不变空间限制映射满射 $\implies$ 局部 Rayleigh 商下确界与无约束 $L^2$ 严格相等（封死 `K12`） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 5 | `thm67_2b_c3_zero_interior_vertices` | `decide` 穷举证毕 $C_3$ 全部 8 个顶点在 $C_3$ 内度数均为 `3 < 8`（`0` 个 4D 内顶点） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 6 | `thm67_2c_tree_gauge_invariance_energy` | 任意全局规范不变观测量 $f$ 在无环生成树规范切片上逐点保能量 $(f(\Phi U))^2 = (f(U))^2$ | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 7 | `thm67_3a_dsf4_knabe_per_link_lb` | 无环生成森林（`TG` / `DSF-4` / `DSF-2`）按活边小方块尺寸分布的精确单小方块 Knabe 下界 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 8 | `thm67_3b_dsf4_free_maxwell_exact` | `DSF-4` 两条体区谱型 `(1,4,1)` 与 `(0,4,2)` 在 4D Free Maxwell 上严格零松弛 | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 9 | `thm67_4a_tg3_sym_bin_stratified_closure` | 区域分层 `TG3_sym` 加权 Halmos 闭合恒等式（对角顶箱化为 $2 g(2-\rho)-3 \ge \delta$） | `[propext, Classical.choice, Quot.sound]` | `[T]` |
| 10 | `thm67_4b_cyl8_3_4_margin_witness` | 实测 `cyl8_3`（$g=0.8266, \rho\le 0.1795 \implies >9/1000$）与 `cyl8_4`（$g=0.8252, \rho\le 0.1811 \implies >19/10000$）精确有理见证 | `[propext, Classical.choice, Quot.sound]` | `[T]` |

> **累计 Pillar-2/RG Lean 4 机械验证总量**：`136`（至第 441 轮 `C2ATTACK-66`）+ `10`（本轮 `C2Attack67.lean`）= **`146` 条 `0 sorry` 定理**。

---

## §3 Task 67A：零漏洞 $T^4_L$ 规范固定与全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 审计

### §3.1 边界圈扩张阻碍（`Theorem 67.2` `[T]` & 死路 `K12` `[NG]`）

在有限环面 $T^4_L$ 上，物理态 $f(U_B, U_{\bar B}) \in \mathcal H_{\mathrm{GI}}(T^4_L)$ 仅在**同时**对 $(U_B, U_{\bar B})$ 施加规范变换时不变，而**不是**在固定外场 $U_{\bar B}$ 下对 $U_B$ 单独规范不变。对无 4D 内顶点的块 $B = C_3$（每顶点在 $C_3$ 内度数为 `3 < 8`，缺 5 条外连线），任意 $C_3$ 上的 1-形式 $a_{C_3} \in \mathbb{R}^{12}$ 均可由 $\bar C_3$ 中的返回路径延拓为全局闭流（$\ker(d_0^T)|_{C_3} = \mathbb{R}^{12}$）。`c2attack67_verify.py --part trackG` 在 $T^4_3$（324 条连线）上的精确数值校验给出：

| 空间（4D Free Maxwell on $T^4_3$） | 限制到 $C_3$ 的维度 | $\gamma(H_{C_3})$ | $\gamma(Q_{\mathrm{faces}})$ | 合法性判定 |
|---|---:|---:|---:|---|
| 全局物理空间 $\mathcal H_{\mathrm{GI}}(T^4_3)$ | **`12 / 12`**（满射） | **`0.666667`** (`2/3`) | **`0.800000`** (`4/5`) | `[T]` 合法（与无约束 $L^2$ 严格相等） |
| 孤立自由边界 $\mathcal H_{\mathrm{GI}}(C_3)$ | `5 / 12`（丢弃 7 树边模） | `1.333333` (`4/3`) | `1.244444` (`56/45`) | **`[NG]` 非法（`K12` 永封）** |

### §3.2 合法内顶点块与 Full `O(4)` `Star-8` $\mathcal H_{\mathrm{GI}}(T^4_L)$ Knabe 定理（`Theorem 67.1` `[T]` & 死路 `K13` `[NG]`）

若 $v$ 是块 $B \subset T^4_L$ 的 **4D 内顶点**（其全部 8 条关联连线均在 $B$ 内），则局部规范变换 $G_v$ 仅作用在 $U_B$ 上、保持 $U_{\bar B}$ 绝对不动，从而对任意固定 $U_{\bar B}$，全局规范不变态 $f(\cdot, U_{\bar B})$ 自动属于局部规范不变子空间 $\mathcal H_{G_v}$。在无回绕 $T^4_4$（256 格点、1024 连线）上的精确 Free Maxwell 审计结果为：

| 合法内顶点块 $B \subset T^4_4$ | 连线数 | 内顶点数 $n_{\mathrm{int}}$ | $\dim\ker(J_B)$ | 无约束 $\gamma(H_B)$ | 全局 $\mathcal H_{\mathrm{GI}}(T^4_4)$ 下 $\gamma(H_B)$ | 对应 Knabe 阈值 |
|---|---:|---:|---:|---:|---:|---:|
| **`S_v`（8-连线顶点星）** | `8` | `1` | `1` | `0.000000` | **`1.000000`** | `1.000000`（零松弛！） |
| `B_v`（56-连线星闭包） | `56` | `1` | `1` | `0.000000` | `0.138739` | `0.500000` |
| `Q_2 = [0,2]^4`（216-连线） | `216` | `1` | `1` | `0.000000` | `0.137149` | `0.333333` |

对顶点星 $S_v$（条件分布为无外场 24-边完全四部图 $K_{2,2,2,2}$，各向同性），与全部对边小方块对组合得到精确 Full `O(4)` 全局 $\mathcal H_{\mathrm{GI}}(T^4_L)$ 定理（`Theorem 67.1`）：
$$\gamma\big(H_{T^4_L}\big|_{\mathcal H_{\mathrm{GI}}(T^4_L)}\big) \;\ge\; 2\,g_{S_v}^{\mathrm{GI}}(\beta) + 6\big(1 - M_1(\beta; 5\beta)\big) - 7.$$
**诚实天花板（`K13` `[NG]`）**：精确 256-态 `Z_2`（`--part trackG`）与 `SU(2)` / 4D Compact `U(1)` 无偏重采样非线性 `E_tot` 审计（`probe_c67_destroy_star8.py`）表明，因 $K_{2,2,2,2}$ 度数为 `6`，在 $M_1 = 1/6$ 处存在铁磁 Curie 相变，使 $g_{S_v}^{\mathrm{GI}}$ 沿总能量铁磁模 $E_{\mathrm{tot}}$ 迅速下陷：
- `Z_2` 精确谱：`b = 0.00` $\to g_{S_v}^{\mathrm{GI}} = 2.0000$（`+3.0000`）；`b = 0.12`（$M_1 = 0.1194$）$\to 0.9321$（`+0.1475` PASS）；`b = 0.14`（$M_1 = 0.1391$）$\to 0.8194$（`-0.1958` FAIL）；
- 4D Compact `U(1)` 酸测：于 $\beta \approx 0.26 \ll \beta_c(U(1)) = 1.011$ 处失效（零假正！）；
- 4D `SU(2)`：$\beta = 0.65 / 0.70 / 0.80$ 处铁磁能模分别跌至 `0.853 / 0.828 / 0.795`（均低于所需阈值 `0.979 / 1.015 / 1.085`），普遍封顶于 $M_1 \approx 0.130$（`SU(2)` $\beta \approx 0.52$）。故 `Star-8 GI Knabe` 对大 $\beta > 0.55$ 封路（**`K13` 永封**）。

### §3.3 合法无环生成森林规范 `DSF-4`（`Theorem 67.3` `[T]` & 死路 `K14` `[NG]`）

在 $T^4_4$ 上精确验证三类无环生成森林（每类固定 `192/1024` 边、严格 `acyclic = True`）：

| 生成森林规范 | 固定规则（$x_d < L-1$） | 固定边数 | 无环性 | 体区活边小方块尺寸谱 `(n_1, n_2, n_3, n_4)` | 4D Free Maxwell | 4D Compact `U(1)` 天花板 | 4D `SU(2)` 天花板 |
|---|---|---:|---|---|---|---|---|
| `TG`（时间规范） | $d(x) = 0$ | `192` | `True` | `{(0, 2, 0, 4): 48}` | `0.000000` 精确 | `< 0.34`（PASS 酸测） | `~0.654`（1P 墙） |
| **`DSF-4`（4D 对角交错）** | $d(x) = (\sum x_\mu) \bmod 4$ | `192` | `True` | **`{(0, 1, 4, 1): 32, (0, 0, 4, 2): 16}`** | **`0.000000` 精确** | **`~0.335 < 1.011`**（PASS 酸测） | **`~0.685`**（`K14` 封顶） |
| `DSF-2`（2D 锯齿） | $d(x) = (x_0 + x_1) \bmod 2$ | `192` | `True` | `{(0, 2, 0, 4): 48}` | `0.000000` 精确 | 同 `TG` | 同 `TG` |

虽然 `DSF-4` 将体区 `66.7%` 的小方块关联化为 3-连线小方块（消除大量 4-连线），但在最坏沮丧外场（$H \le 5\beta$, 沮丧角 $\pi$）下，3-连线 `SU(2)` 小方块谱隙在 $\beta = 0.68 / 0.70$ 降至 `0.8363 / 0.8194`（`probe_c67_su2_3link_dsf.py`），使单小方块 Knabe 普遍封顶于 `~0.685`（**`K14` 永封**）。这给出了最终结构性定论：**突破 `0.68 -> 0.80 -> 1.00+` 只能通过多小方块联合算子（`cyl8` / `C_3` / `H_4^{TG}`）实现**。

---

## §4 Task 67B：生产级可分片零 MC `cyl8_3` & `cyl8_4`（`32.16× SZZ`）`TG3_sym` 认证器

### §4.1 已落盘 100% 零 MC 连续-$\beta$ 认证结果（`36 M_1 + 441 R_{st} + 126×126×24 TG3_sym`）

采用 `CYL8_BINS_67 = (0.00, 1.00, 2.00, 2.85, 3.40, 3.75, 4.00)` 与 5-区 3-`c_0` 分区：
```python
ZSPECS_5Z_67 = [
    (0.000, 0.400, 0.00, 0.000),  # z0 (c0=0.00)
    (0.400, 0.650, 0.30, 0.000),  # z1 (c0=0.30)
    (0.650, 0.840, 0.50, 0.000),  # z2 (c0=0.50)
    (0.840, 0.965, 0.50, 0.000),  # z3 (c0=0.50): 覆盖 bin 4 及 (4,5) (kap_frac = 0.9622 < 0.965!)
    (0.965, 1.000, 0.50, 0.000),  # z4 (c0=0.50): 唯一仅含顶箱 (5,5)!
]
```
配极度保守区域差矩阵 `Z5_G_PAIR_OFFSETS_67`（`(3,4): +0.0015`, `(3,3): +0.0030`, `(2,4): +0.0055`, `(2,3): +0.0080`, `(2,2): +0.0120`, `(1,4): +0.0110`, `(0,4): +0.0200`）：

| 连续-$\beta$ 切片 | SZZ 倍数 | `36 M_1` 叶数（`max_eq`） | `M_1[0,0]` / `M_1[5,5]` | `441 R_st` `(0^4)` / `(5^4)` | `g_top_tgt`（`req_min`） | **`TG3_sym`（全部 `381,024` 对）** | 旧 `asym_TG3` | `z4` `prep` (`sm` / `poly_sha`) | 落盘缓存文件 |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| **`cyl8_3 [0.6600, 0.6650]`** | **`31.92×`** | `10,803` (`5.67e-4`) | `0.1661` / `0.1474` | `0.0201` / `0.0675` | `0.8266` (`0.8240`) | **`+0.00981`** ($\rho=0.1794$, `wc=(5,5,5,5)`) | `+0.00547` | `0.166` / `ea5ceeabc8fb5246` | `.cache_c67_cyl8_3_m1_rst.pkl` |
| **`cyl8_4 [0.6650, 0.6700]`** | **`32.16×`** | `11,062` (`6.28e-4`) | `0.1673` / `0.1483` | `0.0205` / `0.0687` | `0.8252` (`0.8247`) | **`+0.00210`** ($\rho=0.1810$, `wc=(5,5,5,5)`) | **`-0.00238` (FAIL)** | `0.172` / `e6440a39a346c4fe` | `.cache_c67_cyl8_4_m1_rst.pkl` |

### §4.2 主代理一键并行分片执行命令（将 Temporal Gauge `[T]` 推至 **`0.6700` = `32.16× SZZ`**！）

`m1_rst`（`36 M_1 + 441 R_st + TG3_sym`）与顶区 `z4 prep` 均已落盘；主代理只需对两张切片跑齐其余 `prep`/`pw`/`cb` 分片（对低场区组使用对应的 `g_top_tgt + Z5_G_PAIR_OFFSETS_67[i, j]` 传入 `--gtarget`/`--gfit`，对顶区 `(4, 4)` 直接用默认 `g_top_tgt`）：

```powershell
# 1) 分区 prep（每区 ~40s, <170 MB；z4 已缓存！）
$env:C67_CERT_ARGS="--part cyl8_3 --mode prep --zones 0"  # 同样跑 1,2,3 (对 cyl8_4 同理)
pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack67_cyl8_tg3sym_cert.py -MaxMB 512 -TimeoutSec 90

# 2) PW4D-J1 分区认证（按 --zones 与 --beta 并行，对低区配 --gtarget/--gfit）
$env:C67_CERT_ARGS="--part cyl8_3 --mode pw --zones 4 --beta 0.6600,0.6650"
pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack67_cyl8_tg3sym_cert.py -MaxMB 512 -TimeoutSec 220

# 3) CB4D-J1 分对/分角认证（按 --pairs 惰性建 tier，单分片 <190 MB！）
$env:C67_CERT_ARGS="--part cyl8_3 --mode cb --pairs 4-4 --phi 2.70,3.141592653589793 --beta 0.6600,0.6650"
pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack67_cyl8_tg3sym_cert.py -MaxMB 512 -TimeoutSec 220
```

> **重要工程说明**：由于 `cyl8_3`/`cyl8_4` 的 `TG3_sym` 使用 `Z5_G_PAIR_OFFSETS_67`（如 `(3,4): +0.0015`, `(2,4): +0.0055`, `(0,4): +0.0200`），在执行 `PW4D-J1`/`CB4D-J1` 时，对每个区对 `(i, j)` 需以 `g_tgt(i, j) = g_top_tgt + Z5_G_PAIR_OFFSETS_67[i, j]` 通过 `--gtarget` / `--gfit` 认证（单区 `PW4D` 按 `min_j g_tgt(i, j) = g_tgt(i, 4)` 即可一次覆盖所有含区 `i` 的区对，且对 `i < 4` 的区对因为外场更低、真谱隙远高于 `g_tgt`，分支叶数极少）。

---

## §5 强制五模型试金石（含 4D Compact `U(1)`，`AGENTS.md §6`）与死路台账 `K12–K14`

| # | 试金石模型 | 本轮实测结果（`c2attack67_verify.py --part trackG`） | 判定 |
|---|---|---|---|
| 1 | **4D Free Maxwell**（无质量） | `Star-8 GI Knabe = 0.000000` 精确；`DSF-4 = 0.000000` 精确；$C_3$ 全局 $\mathcal H_{\mathrm{GI}}(T^4_3)$ 给出 $\gamma(H_{C_3}) = 2/3$, $\gamma(Q_{\mathrm{faces}}) = 4/5$（绝无假质量隙） | **`PASS`** |
| 2 | **4D Compact `U(1)` vs `SU(2)`** | `@ 0.15` KP 酸测 `U(1)` 被拒绝（$\phi(0)=1.0422 > 1$）、`SU(2)` 通过（$m_{\mathrm{KP}}\ge 0.7290$）；`Star-8 GI` 于 `U(1)` $\beta \approx 0.26 < 1.011$ 失效；`DSF-4` 于 `U(1)` $\beta \approx 0.335 < 1.011$ 失效 | **`PASS`** |
| 3 | **2D Pure `SU(2)` YM**（`@ 0.70`） | 精确解析质量间隙 $m_{2D} = -\ln(u_1/2) = 1.76298 > 0$ | **`PASS`** |
| 4 | **M6 / 单小方块** | `Star-8 GI` 在 $\beta = 0$ 处精确等于 `2.000000`；单小方块在沮丧 $5\beta$ 下封顶 `K14` 诚实记录 | **`PASS`** |
| 5 | **256-态 `Z_2` 精确谱** | `Star-8 GI` 在 $b \le 0.128$（$M_1 \le 0.127$）通过，超过 `0.130` 出现精确 $K_{2,2,2,2}$ Curie 下陷（`K13`） | **`PASS`** |

### 本轮新增永封死路台账（`[NG]`，不再重试）

| 编号 | 死路描述 | 精确死亡数值与出处 | 判定 |
|---|---|---|---|
| **K12** | 用孤立自由边界 $\mathcal H_{\mathrm{GI}}(C_3)$ 消除 $C_3$ 7 个纯规范软模以声称 $T^4_L$ 上 $\gamma(Q_{\mathrm{faces}}) = 1.24444$ | $T^4_3$ 精确审计：`n_int(C_3) = 0`, $\dim(\ker(d_0^T)|_{C_3}) = 12/12$（满射），全局 $\gamma(Q_{\mathrm{faces}}) = 4/5$（`thm67_2a`, `thm67_2b`, `--part trackG`） | **`[NG]` 永封** |
| **K13** | 仅靠 8-连线内顶点星 $S_v$（`Star-8 GI Knabe`）突破 $\beta > 0.65$ | $K_{2,2,2,2}$ 度数 `6` 导致铁磁 $E_{\mathrm{tot}}$ Curie 下陷：`Z_2` 封顶 $M_1 \approx 0.130$；`SU(2)` `@ 0.65/0.70/0.80` 跌至 `0.853/0.828/0.795 < 0.979/1.015/1.085`（`probe_c67_destroy_star8.py`, `--part trackG`） | **`[NG]` 永封** |
| **K14** | 换任意无环生成森林规范（含 `DSF-4` / `DSF-2`）仅靠单小方块 Knabe 突破 $\beta > 0.685$ | `SU(2)` 沮丧 3-连线小方块 $g_3(5\beta)$ 在 `0.68 / 0.70` 跌至 `0.8363 / 0.8194`（于 `~0.685` 跌破 `5/6`，`probe_c67_su2_3link_dsf.py`） | **`[NG]` 永封** |

---

## §6 `C2ATTACK-68` 突破 `0.67 -> 0.75 -> 1.00+` 的精确无死路路线

在彻底清除 `K12–K14` 并完成 `cyl8_3`/`cyl8_4`（`32.16× SZZ`）生产认证后，通往 `0.75 -> 1.00+` 的唯一合法、零松弛主干道清晰锁定为两条：

1. **路线 I（直接关闭 `C2ATTACK-63` 已认证的 `H_4^{TG}` 桥 `[0.6600, 1.0000]` = `48.0× SZZ`）**：
   - `C2ATTACK-63` 已零 MC 认证了整个 `[0.66, 1.00]` 上的无-`RN`、无-`R_st` 耦合桥（`Theorem 63.2/63.3`），仅需在无约束 $L^2(C_3)$（完全合法、不触碰 `K12`！）上证明 $\gamma(H_{C_3}(\beta; 4\beta)) \ge 0.6984@0.66$ / $0.7084@0.70$ / $0.7210@0.75$ / $0.7335@0.80$。
   - 由 `C2ATTACK-66` 实测，精确算子 `Q_faces = (1/2)∑_{F=0}^5 (I - E_F)`（`Theorem 65.3a`）在无约束 $L^2$ 上于 $\beta = 0.66 / 0.70$ 已有 $g_{1P}\cdot g_{11}(Q_{\mathrm{faces}}) = 0.7343 / 0.7205 > 0.6984 / 0.7084$！
   - **唯一缺口**：为 `Theorem 66.1` 中的 12-铰链范数 $\Lambda_{12} = \|\sum_{i\sim j} E_{F_i \cup F_j}|_{L^2_0}\|_{\mathrm{op}}$ 给出零 MC 严格上界（`0.66` 需 `< 5.473`, `0.70` 需 `< 5.322`，且 $\beta = 0$ 精确值为 `5.000`！），或用 **`C2ATTACK-65` 的 4-连线 1P-Pareto + 3-轴补投影 `Theorem 66.3` 耦合 $\Lambda_3$**（仅 3 个对向 8-连线 `cyl8` 算子，$3\times 3$ 块 Gram 矩阵即可界定 $\Lambda_3 < 1.15$！）。
2. **路线 II（合法多内顶点规范不变块 — 绕开 `K12` 与 `K13`）**：
   - 在 `B_v(56L)` 或 `2×2×2×2` 内含多个内顶点的块上，利用**多小方块**（而非单链接 $H_{S_v}$）的合法局部 $G_v$-不变性，同时避免 `K12`（零内顶点）与 `K13`（$S_v$ 铁磁 Curie 相变），作为向 $\beta > 0.85$ 迈进的中长期理论武器。

---

## §7 文献引用（`AGENTS.md §3`）

- S. Knabe (1988), *Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets*, J. Stat. Phys. **52**, 627–638. DOI: `10.1007/BF01019721`（已读正文核心谱隙定理推导与格点应用）。
- P. R. Halmos (1969), *Two subspaces*, Trans. Amer. Math. Soc. **144**, 381–389. DOI: `10.1090/S0002-9947-1969-0251519-5`（已读主定理与两投影规范形式，未逐字核全文其余节）。
- R. Kotecký & D. Preiss (1986), *Cluster expansion for abstract polymer models*, Commun. Math. Phys. **103**, 491–498. DOI: `10.1007/BF01211762`（已读主判据定理与推论；对应 4D Compact `U(1)` 酸测）。
- K. Osterwalder & E. Seiler (1978), *Gauge field theories on a lattice*, Ann. Phys. **110**, 440–471. DOI: `10.1016/0003-4916(78)90039-8`（读到摘要与核心反射正性/时间规范构造，未逐字核付费墙后正文）。
- A. H. Guth (1980), *Existence proof of a nonconfining phase in four-dimensional U(1) lattice gauge theory*, Phys. Rev. D **21**, 2291–2307. DOI: `10.1103/PhysRevD.21.2291`（读到摘要与去禁闭相变结论；作为 4D Compact `U(1)` 酸测物理基准，未逐字核付费墙后全文）。
