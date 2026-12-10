# osee/ —— dm 路线 OSEE 教程

对比 dm 路线（FermionicTCMPS）与精确自由费米子参照的算符空间纠缠剖面，
验证 U = 0 下的精确结构「MPS（双自旋）= 2 × 单自旋参照」。

## 零温生产（K = 6，β = ∞ 费米海，推荐入口）

脚本 [`produce_profiles_zeroT.jl`](produce_profiles_zeroT.jl)，结果在
[`results/`](results/)（`osee_profiles_zeroT.csv` + `.svg`）：

- 模型：Γ = 0.1 半圆谱、**K = 6** 中点离散（Δω = 0.0333，节点避开 ω=0）、
  **β = ∞、μ = 0**（费米面以下双占、以上全空——零温是化学势限制下的费米海，
  不是真空 bath；真空+真空是粒子数守恒 H 的演化不变态，什么都不发生）、
  杂质空着（εd = μ = 0，填充型淬离），演化 t = 1..5，δt = 0.05，D = 256，单线程
  ~28 min；
- **总荷固定 ⟹ 全程一个普通 MPS**（末键真空）：canonicalize 后逐键熵就是
  物理熵——没有寄存器、没有混合、没有读出歧义；
- 参照（单自旋）：Slater 行列式关联矩阵 G(t) = U₁G₀U₁†
  （G₀ = diag(空杂质, θ(μ−ω_k))）的前缀块本征值给 S_sp，
  vec(ρσ) 的割 OSEE = 2×S_sp，多项式时间精确；
- 结果：**30 个 (t, s) 点全部满足 MPS = 2 × 参照，|Δ| ≤ 0.18**（多数 ≤ 0.12，
  ~3-7% 相对——δt = 0.05 / D = 256 在锐费米边快动力学下的 TDVP2 预算，
  符号振荡型相位误差；δt 收敛性在 K=2 上另行验证）。

**为什么参照不走 GaussianStates 的 `purify(exp(·))`**：任何均匀 e^{−xN} 型正则化
与粒子数守恒演化对易（不动点，永不演化），锐费米海/真空投影算符是 x→∞ 的奇异
极限——`purify` 路线在零温够不到；关联矩阵公式就是多项式时间的精确参照。

## 有限温对比（K = 3 缩尺，读出口径的历史教训）

脚本 [`produce_profiles.jl`](produce_profiles.jl)（绘图 helper
[`plot_profiles_svg.jl`](plot_profiles_svg.jl)），结果在
[`results/`](results/)（`osee_profiles.csv` + `osee_profiles.svg`）：

- 模型：Γ = 0.1、**K = 3**（Δω = 0.2/3）、β = 10、μ = 0、U = ε_d = 0，
  杂质真空初态，t = 1..3，δt = 0.05，D = 256，单线程 ~18 min；
- MPS 侧：`rho0_state`（16 个荷扇区分量）+ `liouvillian_mpo` + 两点 TDVP2；
- 参照侧：`purify(exp(二次型))` 纯化纯态割熵（单自旋，精确——有限温 Gibbs
  恰是二次型指数，这条路线在有限温可用）；
- 结果：**9 个 (t, s) 点全部满足 MPS = 2 × 参照，|Δ| ≤ 0.07**（TDVP2 截断
  预算，2–8% 相对）。U = 0 下双自旋矢量 = 两份单自旋矢量的直积，割熵严格
  相加，恒等式精确成立，残差纯为 MPS 数值。

**有限温 MPS 侧读出口径（教训，全部付过学费）**：
1. **bath 传谱值 f = ρ(ω)·Δω，耦合 V = √f**（`spectrumcouplings`）；不要对 f
   预先开方（2026-12-08 结案的「dm 路线偏离 ED」即是此错配，见
   [`OSEE_DM_GAP.md`](OSEE_DM_GAP.md)）。
2. **Gaussian 侧**：`purify` 的一般 exp 路线要求谱跨温和——杂质权重取 −20
   （−40 时 `exp(±bdg)` 灾难性消元，纯度崩塌）；X(t) = U·x₀·U†；
   割 s 的 OSEE = `entropy(psi, vcat(1:s, n+1:n+s))`。
3. **MPS 侧物理熵**：合并 MPS 的末键是荷槽寄存器，直接 canonicalize+逐键熵
   会把寄存器纠缠计入（t=0 即出现超 ln4 的熵）；逐分量加权熵 Σw·S_j 又漏掉
   跨扇区相干。正确读出 = 物理矢量 Σ√w_j·vec_j 的系数矩阵按割 SVD
   （脚本内 `physical_vector` + `vec_cut_entropy`；K=2 上经稠密 ED 逐位验证）。
   拼接各扇区奇异值等价于带扇区标签的块对角熵，同样不对（扇区左块在同一
   左荷空间内重叠，t=0 反例：真值 0 vs 拼接 ln4）。
4. K = 20 目标参数的完整对比需把有限温读出换成协方差式（Gaussian 侧天然
   O(n³)，MPS 侧需要非稠密的物理熵算法）；零温不受此限（单 MPS 逐键熵直接可读，
   K 可以放大）。
