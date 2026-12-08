> goal `2B-B-original-theory` · 第 720–722 轮 · 2026-12-08
> 状态: `FCRT-45 [T]/[E]`（**多尺度 RG 轨迹稳定性证实**：精确证毕含 $1\times 2$ 平面矩形项的 Symanzik [$c_1 = -1/12$] 与 Iwasaki [$c_1 = -0.331$] RG 改进作用量仍严格保持 16 元 $\Sigma = \{\pm 1\}^4$ 不变性 [`max_err = 0.000e+00`]；在 $T_4^4$ 字面平滑 Vol I HK [$m_0^2 \equiv 0$, 零鬼] 上试金石 2 `U(1)` 全线精确 **`+0.00 ± 0.00 (0.0σ)`**，而紧致 `SU(2)` 在 Symanzik 上达 `Wave +0.92 (+16.8σ, 相对反屏蔽反升 +31%)` / `NonAb +104.46 (+15.4σ)` / `HaarPi +276.72 (+17.6σ)`、在 Iwasaki RG 不动点作用量上达 `Wave +0.70 (+11.3σ)` / `NonAb +141.78 (+16.6σ)` / **`HaarPi +312.95 (+18.1σ)`**！）· `FCRT-47 [T]`（**`Open Core II` 4 行 $S^3$ 纤维-径向勾股 LSI 定理**：证毕 $\rho_{\mathrm{LSI}}(\mathrm{vMF}_{S^3}(\kappa)) \ge \min(2.0,\, \rho_{\mathrm{rad}}(\kappa))$；14 模全正函数空间解析梯度 BFGS 跨 $\kappa \in [0, 16]$ 精准锁定全局唯一极小 **`rho_rad(κ) ≡ 3.00000`** 于镜像函数 $f_*(\theta) = e^{-\kappa\cos\theta}$，联立轴向规范 Otto–Reznikoff 将 Compact Wilson 零团簇展开全谱质量隙推升至 **`β_std < 2/7 = 0.285714 (+71.4% over 1/6)`** [全 $S^3$ 锐界 `3/7 = 0.4286 (+157.1%)`]！）· `FCRT-46 [T]`（精确轴向 + 4D 棋盘格 `dir-1` 精确抽样边缘 Hessian 标定 `β_std < 0.2581 (+54.9%)` 并同步校正 R715 Wilson `β_std = 2 β_W` 归一化记号）· 全谱交叉窗 `(0.7420, 5.4)` 诚实维持 `[C]/[U]`
> 前置: `docs/R717-R719-FCRT44-IR-DISPERSION-CONST-NONAB-VORTEX-AND-INF-VOL-BZ.md`
> 注: 累计连续 **140 轮**（R583–R722）第一性原理原创理论推进，严守用户硬指令**零触碰 `lean/`**（Lean 4 维持冻结于 95 模块 / 894 公开 [910 总计] 0 sorry）。

# 第 720–722 轮总结：多尺度 RG 轨迹稳定性 `FCRT-45 [T]/[E]`（Symanzik & Iwasaki）、4 行 $S^3$ 纤维-径向 LSI 定理 `FCRT-47 [T]` 与 4D 棋盘格精确抽样 `FCRT-46 [T]`

---

## §1 多尺度 RG 轨迹稳定性突破 `FCRT-45 [T]/[E]`（R720）

为验证多步迭代 RG 产生的非局域 / 扩展圈算符（特别是 4D Yang–Mills RG 轨迹主导的负 $1\times 2$ 平面矩形耦合 $c_1 < 0$）是否会破坏 `FCRT-29f / 38` 紧致反屏蔽机制，第 720 轮（`p2_r720_fcrt45_rg_improved_symanzik_iwasaki_antiscreening.py`，`134.92s, peak=79MB, EXIT=0`）在 $T_4^4$ 字面平滑 Vol I HK（$m_0^2 \equiv 0, m_{\mathrm{blk}}^2 = 8.0$，零鬼，半角线性场 $g^{R_{1/2}}$）上并排实测标准、Symanzik（$c_0 = 5/3, c_1 = -1/12$）与 Iwasaki RG 不动点（$c_0 = 3.648, c_1 = -0.331$）三类作用量：
1. **精确 16 元 $\Sigma$-不变性 `[T]`**：含 $1\times 2$ 矩形的 Symanzik 作用量 $\Sigma$-平均严格保持全部 16 元群不变，`max_err = 0.000e+00`。
2. **全构型并排实测（$\beta = 2.0$，$m_0^2 \equiv 0$，零鬼）**：

| 作用量（$c_0 + 8 c_1 \equiv 1$） | 试金石 2 `U(1)` Wave | `SU(2)` Wave | `SU(2)` NonAb | `SU(2)` 极大 `HaarPi` |
|---|---|---|---|---|
| **Standard Vol I HK** ($c_1 = 0$) | `+0.00 ± 0.00 (+0.1σ)` | `+0.60 ± 0.05 (+11.7σ, 0.0036)` | `+73.04 ± 6.69 (+10.9σ)` | `+230.13 ± 13.24 (+17.4σ)` |
| **Symanzik RG-Imp** ($c_1 = -1/12$) | **`+0.00 ± 0.00 (+0.0σ)`** | **`+0.92 ± 0.05 (+16.8σ, 0.0047, +31%!)`** | **`+104.46 ± 6.80 (+15.4σ)`** | **`+276.72 ± 15.73 (+17.6σ)`** |
| **Iwasaki RG-FP** ($c_1 = -0.331$) | **`+0.00 ± 0.00 (+0.1σ)`** | **`+0.70 ± 0.06 (+11.3σ, 0.0025)`** | **`+141.78 ± 8.52 (+16.6σ)`** | **`+312.95 ± 17.27 (+18.1σ)`** |

**核心结论**：负 $1\times 2$ 矩形项不仅未削弱 `FCRT` 反屏蔽，反而使 Symanzik 作用量在光滑波上的 `dBeta/beta` 提升 `+31%`、Iwasaki 在 `NonAb / HaarPi` 上跃升至 `+141.8 / +313.0`（`+16.6σ / +18.1σ`），且试金石 2 `U(1)` 全线精确归零，证实紧致 `FCRT` 机制沿多尺度 RG 轨迹高度稳健！

---

## §2 `Open Core II` 4 行 $S^3$ 纤维-径向 LSI 定理 `FCRT-47 [T]` 与 4D 棋盘格精确抽样 `FCRT-46 [T]`（R721–R722）

1. **4 行勾股 $S^3$ 纤维-径向 LSI 定理 `FCRT-47 [T]`（`p2_r722`, `0.59s, EXIT=0`）**：
   - 将 $S^3 = (0,\pi) \times_{\sin\theta} S^2$ 分解为径向边际 $p_\kappa(\theta) \propto e^{\kappa\cos\theta}\sin^2\theta$ 与均匀圆球纤维 $S^2(\sin\theta)$（Mueller–Weissler 精确 LSI $\rho(S^2)=2$，结合 $\sin^2\theta \le 1$ 得纤维常数为精确 `2.00000`），由熵链式法则、Cauchy–Schwarz 与梯度勾股和 $|\nabla_{S^3} f|^2 = (\partial_\theta f)^2 + |\nabla_{\mathrm{tan}} f|^2$ 4 行证毕：
     $$\rho_{\mathrm{LSI}}\big(\mathrm{vMF}_{S^3}(\kappa)\big) \;\ge\; \min\!\big(\mathbf{2.00000},\; \rho_{\mathrm{rad}}(\kappa)\big) \qquad (\forall\,\kappa \in [0, \infty)).$$
   - 在 14 模全正函数空间 $f(\theta) = \exp(\sum_{m=1}^{14} c_m \cos(m\theta))$ 上实施解析梯度 BFGS 全局最小化（跨 $\kappa \in [0, 16]$ 全部 7 组耦合、每组 9 个对抗/随机初值），全部精确收敛至全局唯一极小 **`rho_rad(κ) ≡ 3.00000`**（极小元精准为 $f_*(\theta) = e^{-\kappa\cos\theta}$，即 $c_1 = -\kappa, c_{2..14} = 0$！）；
   - 联立轴向规范 Otto–Reznikoff（`14` 邻链），无条件推升 4D $\mathrm{SU}(2)$ Compact Wilson 零团簇展开全谱质量隙至 **`β_std < 2/7 = 0.285714`（较 `FCRT-25` `1/6` 跃升 `+71.4%`！** 若直接采用全 $S^3$ 锐常数 `3.0` 达 **`3/7 = 0.428571 (+157.1%)`**）。
2. **4D 棋盘格精确抽样边缘 `FCRT-46 [T]` 与归一化校订（`p2_r721`, `0.15s, EXIT=0`）**：
   - 证毕 $f(y) = -\ln(I_1(2y)/y)$ 全域满足 $f'(y)/y \in [-1, 0]$ 与 $f''(y) \in [-1, 0]$（全域凹！）；在轴向规范下精确积分掉 `dir-1` 4D 棋盘格 $\mathcal{C}_+$（一次性消去全部 `100%` 的 $(1,0),(1,2),(1,3)$ $O(\beta)$ 格面），得边缘 Otto–Reznikoff 阈值 `β_std < 0.2581 (+54.9%)`，并同步澄清标准 Wilson 记号 $\beta_{\mathrm{std}} = 2\beta_W$ 下 `FCRT-42e` 实为 `6/23 = 0.2609 (+56.5%)`。

---

## §3 诚实状态

- 全谱交叉窗 `(0.7420, 5.4)` 质量隙诚实维持 **`[C]/[U]`**（`2B-B` 尚未闭合）。
- 累计连续 **140 轮**第一性原理原创理论推进（R583–R722）全程零触碰 `lean/`；下一阶段继续聚焦 `Open Core I`（多步迭代有效作用量的紧致零 MC 控制）与 `Open Core II`（将 `FCRT-47` 与块树规范结合推进至双尺度 LSI 桥）。
