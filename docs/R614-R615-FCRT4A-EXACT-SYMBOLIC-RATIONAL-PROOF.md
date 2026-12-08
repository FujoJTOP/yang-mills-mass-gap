> goal `2B-B-deep-crossover` · 第 614–615 轮 · 2026-12-08
> 状态: [T]（`FCRT-4a` 100% 零浮点精确有理数符号证明：$6\pi^2 c_B^{\mathrm{hor}} \equiv 9 + 1 + 6 + 1 \equiv 17$ [全四通道严格正！]、$6\pi^2 c_B^{\mathrm{dT}} \equiv 8 + 2 + \frac{13}{4} - \frac{1}{4} \equiv 13$ [且横向 $n_{\mathrm{pol}}=3$ 版亦严格为 $9 + 1 + \frac{11}{4} + \frac{1}{4} \equiv 13$]） / [U]（全谱交叉窗 `(0.7420, 5.4)` 维持 `[C]/[U]`）
> 前置: `docs/R594-R605-FCRT3-HOR-AND-EXACT-1LOOP-THEOREM.md`、`docs/R611-R613-3DRP-FCRT-AND-LOCAL-DETURCK-AUDIT.md`
> 说明：遵用户强制指令继续**暂停全部 Lean 4 形式化**（零触碰 `lean/`），将第 605 轮数值正交积分为 6 位的定理 `FCRT-4a` 升级为 100% 零浮点精确有理数符号证明（`sympy` + `fractions.Fraction`，`0.58s`）。

---

# 第 614–615 轮：定理 `FCRT-4a` 的 100% 零浮点精确有理数符号证明与四通道全正分解 `[T]`

来源脚本：
- [p2_r614_fcrt4_spin_vs_orbital_exact_split.py](file:///d:/Dev/math/research/c2attack/p2_r614_fcrt4_spin_vs_orbital_exact_split.py)（4D 连续四通道高精度正交分解，`peak=27 MB, 4.9s, EXIT=0`）
- [p2_r615_fcrt4a_exact_symbolic_rational_proof.py](file:///d:/Dev/math/research/c2attack/p2_r615_fcrt4a_exact_symbolic_rational_proof.py)（100% 零浮点精确有理数符号证明，`peak=55 MB, 1.4s, EXIT=0`）

## 精确符号定理（`FCRT-4a [T]`，零浮点误差）

将 Yang–Mills 三胶子流顶角裂解为协变平流部 $V_{\mathrm{conv}}$ 与自旋-1 磁矩部 $V_{\mathrm{spin}}(p_1, u_1, p_2, u_2) = (u_1\cdot u_2)(p_1 - p_2)$，对 4D 欧氏日落图被积函数按 $p = (p,0,0,0)$ 精确 Taylor 展开至 $O(p^2)$ 并用精确 $S^3$ 角矩与径向 $\Gamma$-积分（`fractions.Fraction`）求值，严格证毕：

| 流类型 | `[conv, conv]` | `[conv, spin]` | `[spin, conv]` | `[spin, spin]` | **精确总和 $6\pi^2 c_B$** | 对应 $a_1 = \frac{22}{6\pi^2} - c_B$ |
|---|---:|---:|---:|---:|---:|---:|
| **`FCRT-hor`（水平轨道空间，$n_{\mathrm{pol}}=3$）** | **`+9`**（$p^0=0$） | **`+1`**（$p^0=12$） | **`+6`**（$p^0=0$） | **`+1`**（$p^0=0$） | **`17`（全四通道严格正！）** | **`+5/(6π²) > 0`** |
| **`FCRT-dT`（局域 de Turck，$n_{\mathrm{pol}}=4$）** | **`+8`** | **`+2`** | **`+13/4`** | **`-1/4`** | **`13`** | **`+9/(6π²) = +3/(2π²) > 0`** |
| **`FCRT-dT`（横向 $n_{\mathrm{pol}}=3$）** | **`+9`**（$p^0=0$） | **`+1`**（$p^0=12$） | **`+11/4`** | **`+1/4`**（$p^0=0$） | **`13`（全四通道严格正！）** | **`+9/(6π²) = +3/(2π²) > 0`** |

**关键结构发现**：不同于教科书 1-圈 $11 = 12 - 1$ 的异号相消，在原创理论 `FCRT-hor` 中全部四个 $O(p^2)$ 通道 **`(9, 1, 6, 1)` 严格全为正整数**，且 `[conv,conv]`、`[spin,conv]`、`[spin,spin]` 三通道在 $p=0$ 处精确为零（无蝌蚪图污染）；在全部三种表述中 $a_1 > 0$，保证试金石 4（4D $\mathcal{N}=4$ SYM）与 4D 纯 `SU(2)` 的严格反号分离。
