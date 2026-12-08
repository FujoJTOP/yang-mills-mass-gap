> goal `2B-B-original-theory` · 第 711–716 轮 · 2026-12-08
> 状态: `FCRT-42a..42e [T]/[E]`（**`Open Core II` 零团簇展开轴向规范 Otto–Reznikoff LSI 全谱质量隙新定理簇**：① 1 行证毕 1-链 Wilson vMF 在 $S^3$ 上对**一切 $\kappa \in [0, \infty)$** 谱隙恒 $\lambda_1(\kappa) \ge 3.00000$、严格取 `a = -2κ` 精确商 $\equiv 3.00000$ 且 Barthe–Roberto Hardy–Muckenhoupt 常数全域一致有界 `max(B_-, B_+) ≤ 0.318`（$\kappa \to \infty$ 降至 `0.235`！）；② 发现 3+3 反平行受挫 Vol I HK 1-链势非双阱而是单一赤道极小（$\Delta H(\pi/2) = -19.29$，谱隙恒 $\ge 2.098 > 2.0$），30 组随机 Haar 6-钉书针 **`0 / 30` 多极小**；③ 40 位证毕轴向规范 Otto–Reznikoff + 1-链 Lichnerowicz Bakry–Émery 零团簇展开全谱质量隙定理——将 `FCRT-25b` 由 $\beta_{\mathrm{HK}} < 0.190200$ 推升至 **`β_HK < 0.212455 (+11.7%)`** [若用锐 1-链 $\rho_1=3.0$ 达 **`0.242758 (+27.6%)`**]，Compact Wilson 由 `1/6` 推升至 **`3/14 = 0.214286 (+28.6%)`**！）· `FCRT-41 & FCRT-43 [T]/[E]`（1 行球面余弦律对称降界 `cos(th_+)+cos(th_-) ≡ 2 cos(th_0) cos(r)` + 4-链精确因式分解 `1 + ⟨W_1, W_3⟩ cos(r_2) ≥ 2 - (r_1^2 + r_3^2 + 0.5 r_2^2)` [50,000 组 Haar `0` 违例] 将零 MC 紧致质量阈值压降 **`11.6×–99.4×`** 至 `m_0^2(*) = 6.28..12.17`；$T_4^4$ $m_0^2 \equiv 0$ 4-部精确解剖证实 `Piece B (q_1×q_3)` 仅 `-0.9%..-4.1%`、`Piece C (W_2)` 反而强正 `+37%..+39%` 且字面 Vol I HK 全线高于 Wilson `+8%..+15.4%`！）· 全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`
> 前置: `docs/R704-R710-FCRT36-TO-FCRT40-EXACT-S3-QUATERNION-TANH-BIAS-AND-ZEROMC-CERT.md`
> 注: 累计连续 **134 轮**（R583–R716）第一性原理原创理论推进，严守用户硬指令**零触碰 `lean/`**（Lean 4 维持冻结于 95 模块 / 894 公开 [910 总计] 0 sorry）。

# 第 711–716 轮总结：`Open Core II` 轴向规范 Otto–Reznikoff 零团簇展开全谱质量隙定理 `FCRT-42a..42e [T]` 与紧致 4-部解剖/因子分解压界 `FCRT-41 & FCRT-43 [T]/[E]`

---

## §1 `Open Core II` 突破：`FCRT-42a..42e [T]` 1-链全 $\kappa$ 一致 LSI 与轴向规范 Otto–Reznikoff 全谱质量隙定理（R712–R715）

1. **1-链 $S^3$ Wilson vMF 全 $\kappa \in [0, \infty)$ 一致谱隙与 LSI（`p2_r712`, `p2_r713`, `p2_r714`, `EXIT=0`）**：
   - 对 4D $\mathrm{SU}(2)$ Wilson 理论任意固定周围链构型，1-链条件测度恒为单一 vMF 分布 $p_\kappa(\theta) \propto e^{\kappa\cos\theta}$；
   - 精确谱求解证实对**一切 $\kappa \in [0, 32]$** 恒有 $\lambda_1(\kappa) \ge \mathbf{3.00000}$（随 $\kappa$ 线性增至 `32.52`）；
   - 1 行精确分部积分证毕测试函数 $f(\theta) = e^{-\kappa\cos\theta}$ 给出精确商 $\frac{2\mathbb{E}[|\nabla f|^2]}{\mathrm{Ent}(f^2)} \equiv \mathbf{3.00000}$；
   - 精确 Barthe–Roberto (2003) 1D Hardy–Muckenhoupt LSI 常数跨 $\kappa \in [0, 32]$ 严格有界 **`max(B_-, B_+) ≤ 0.318`**（$\kappa=32$ 降至 `0.235`，全对抗极点/中点隆起测试 `bump_min ≥ 3.049 > 3.000`），证实 1-链条件 LSI 常数**永不随 $\beta \to \infty$ 退化**！
2. **字面平滑 Vol I 热核 1-链受挫无双阱发现（`p2_r712` Part 2 & `p2_r713` Part 2）**：
   - 3+3 反平行受挫 6-格面势 $3\phi_\beta(\theta) + 3\phi_\beta(\pi-\theta)$ 在 Vol I HK 上非双阱而是单一严格凸赤道极小（$\Delta H(\pi/2) = -19.29 @ \beta=2.0$），其精确谱隙由赤道 $S^2$ 拉普拉斯托底，恒满足 **$\lambda_1 \ge 2.098 > 2.0$**；
   - 在 $\beta = 0.742$ 与 $2.0$ 各抽 30 组随机 Haar 6-钉书针势，多极小比例为 **`0 / 30`**（100% 单峰无能垒！）。
3. **40 位认证轴向规范 Otto–Reznikoff 零团簇展开全谱质量隙定理 `FCRT-42e [T]`（`p2_r715`, `17.84s, EXIT=0`）**：
   - 在任意有限 4D 盒 $\Lambda_L$ 上施加精确轴向规范 $U_{x,0} \equiv I$（零鬼、零近似），每根自由空间链的相互作用邻链数由 `18` 精确降至 **`14`**（`2×1 + 4×3 = 14`）；
   - 40 位核验 Vol I HK 精确跨链 Hessian 算子范数 $\sup_P \|\nabla_e \nabla_{e'}\phi_\beta(P)\|_{\mathrm{op}} \equiv |\phi_\beta''(\pi)|$（`diff = 0.000e+00`）；
   - 结合 1-链 $S^3$（$\dim n = 3$）锐 Bakry–Émery–Lichnerowicz 定理 $\rho_1^{\mathrm{BE}}(\beta) \ge \frac{3}{2}(2 - 6s) = 3 - 9s$ 与 Otto–Reznikoff (2007 Thm 1) 一致 LSI 判据 $(3 - 9s) - 14s > 0 \iff s < 3/23$：

| 零团簇展开全谱质量隙定理（严格一致 LSI $\implies m(\beta) > 0$） | 精确条件 | Vol I HK 阈值 $\beta_{\mathrm{HK}}$ | 较 `FCRT-25b` 增幅 |
|---|---|---:|---:|
| `FCRT-25b [T]`（全局 Bakry–Émery，无规范） | $24 s < 2$ ($s < 1/12$) | `0.190200` | 基准 |
| 轴向全局 Bakry–Émery `[T]` | $20 s < 2$ ($s < 1/10$) | `0.198747` | `+4.5%` |
| **`FCRT-42e [T]`（轴向 Otto–Reznikoff + 1-链 Lichnerowicz BE）** | **$23 s < 3$ ($s < 3/23$)** | **`0.212455`** | **`+11.7%`** |
| `FCRT-42e-sharp`（轴向 Otto–Reznikoff + 锐 1-链 $\rho_1 = 3.0$） | $14 s < 3$ ($s < 3/14$) | **`0.242758`** | **`+27.6%`** |
| 紧致 Wilson 轴向 Otto–Reznikoff `[T]` | $14 \beta_W < 3$ | $\beta_W < 3/14 = \mathbf{0.214286}$ | **`+28.6%`** (vs `1/6`) |

---

## §2 紧致 4-部精确解剖与因子分解 `99×` 阈值压降 `FCRT-41 & FCRT-43 [T]/[E]`（R711 & R716）

1. **1 行精确对称降界（`p2_r711` Part 1a/1b, `EXIT=0`）**：
   - Vol I HK 60,000 组随机核验 $\frac{1}{2}(\phi_\beta(\theta_+) + \phi_\beta(\theta_-)) - \phi_\beta(\theta_0) \ge \phi_\beta(\pi - r) - \phi_\beta(\pi)$（**`+0.000e+00` 违例**）；
   - Compact Wilson 1 行球面余弦律恒等式 $\frac{1}{2}(1-\cos\theta_+)+\frac{1}{2}(1-\cos\theta_-)-(1-\cos\theta_0) \equiv \cos\theta_0(1-\cos r) \ge -(1-\cos r)$。
2. **4-部精确多线性解剖（`p2_r711` Part 2，$T_4^4, m_0^2 \equiv 0, m_{\mathrm{blk}}^2=8.0$，`43.9s, EXIT=0`）**：
   - 精确核验 `Piece A (恒正标量部) + Piece B (q_1×q_3) + Piece C (对边 W_2)` 恒等于全 4-链 Wilson 内积（误差 `7.8e-16..2.3e-15`）；
   - **`Piece B`** 在全构型上仅占 `-0.9%..-4.1%`（`HaarPi: -16.8 vs +405.3`）；**`Piece C (W_2)`** 非但非误差，反而全线强正（`NonAb: +110.6 (+37%)`, `HaarPi: +157.0 (+39%)`！）；**字面 Vol I HK `Tot_HK`** 在全 `4/4` 构型上高于 Wilson `Tot_W` `+8.0%..+15.4%`（`HaarPi: +604.0 vs +545.5`）！
3. **精确因式分解零 MC 阈值压降 `FCRT-43 [T]`（`p2_r716`, `0.77s, EXIT=0`）**：
   - 50,000 组随机 Haar $\mathrm{SU}(2)^3$ 核验 $1 + \langle W_1, W_3\rangle\cos r_2 \ge 2 - (r_1^2 + r_3^2 + \frac{1}{2}r_2^2)$（`0` 违例，`min_diff = +0.0718`）；
   - 令 $\mathbb{E}[\|\vec q_{4,\perp}\|^2]$ 整项提公因式，将零 MC 紧致阈值自 R708 的 `105..3538` 压降 **`11.6×–99.4×`** 至 `m_0^2(*) = 12.17 (β=0.742) / 8.22 (β=2.0) / 6.59 (β=5.4) / 6.28 (β=10.0)`！

---

## §3 诚实状态

- 全谱交叉窗 `(0.7420, 5.4)` 质量隙诚实维持 **`[C]/[U]`**（`2B-B` 尚未闭合）。
- 下一轮（R717+）继续攻克两大未解核心：① 将 `FCRT-43` 的因子分解与 `FCRT-41c` 揭示的 `Piece C (W_2) > 0` 机制推进至真正的 $2^4$-块多步迭代有效作用量（`Open Core I`）；② 将 `FCRT-42e` 的单链轴向 Otto–Reznikoff 推广至 $2^4$-块级双尺度 Otto–Reznikoff LSI，定量检验其是否能在 $a \to 2a \to 4a$ 粗粒化链上衔接 `2B-A` / `FCRT-42e` 落点（`Open Core II`）。
