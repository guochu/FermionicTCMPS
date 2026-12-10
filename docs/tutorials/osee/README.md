# osee/ —— dm 路线 OSEE 教程

对比 dm 路线（FermionicTCMPS）与 GaussianStates 快速 OSEE 的算符空间纠缠剖面，
验证 U = 0 下的精确结构「MPS（双自旋）= 2 × Gaussian（单自旋）」。

## 已产出的对比（K = 3 缩尺生产）

脚本 [`produce_profiles.jl`](produce_profiles.jl)（绘图 helper
[`plot_profiles_svg.jl`](plot_profiles_svg.jl)），结果在
[`results/`](results/)（`osee_profiles.csv` + `osee_profiles.svg`）：

- 模型：Γ = 0.1 半圆谱、**K = 3** 中点离散（Δω = 0.2/3）、β = 10、μ = 0、
  U = ε_d = 0、J = 1，演化 t = 1..3，δt = 0.05，D = 256，单线程；
- MPS 侧：`rho0_state`（16 个荷扇区分量）+ `liouvillian_mpo` + 两点 TDVP2；
- Gaussian 侧：`purify(exp(二次型))` 的纯化纯态割熵（单自旋，精确）；
- 结果：**9 个 (t, s) 点全部满足 MPS = 2 × Gaussian，|Δ| ≤ 0.07**
  （δt = 0.05 / D = 256 的 TDVP2 截断预算，2–8% 相对；K=2 验证显示该偏差随
  δt 收敛）。U = 0 下双自旋矢量 = 两份单自旋矢量的直积，割熵严格相加，
  故该恒等式对任何时刻、任何割都精确成立——图中残差纯为 MPS 侧数值预算。

## 口径要点（教训沉淀，全部付过学费）

1. **bath 传谱值 f = ρ(ω)·Δω，耦合 V = √f**（`spectrumcouplings`）；不要对 f
   预先开方（2026-12-08 结案的「dm 路线偏离 ED」即是此错配，见
   [`OSEE_DM_GAP.md`](OSEE_DM_GAP.md)）。
2. **Gaussian 侧**：`purify` 的一般 exp 路径要求谱跨温和——杂质真空权重取
   −20（−40 时 `exp(±bdg)` 灾难性消元，纯度崩塌）；X(t) = U·x₀·U†（共轭恒等式
   的正确方向）；割 s 的 OSEE = `entropy(psi, vcat(1:s, n+1:n+s))`。
3. **MPS 侧物理熵**：合并 MPS 的末键是荷槽寄存器，直接 `canonicalize` + 逐键熵
   会把寄存器纠缠计入（t=0 即出现超 ln 4 的熵）；逐分量加权熵 Σw·S_j 又漏掉
   跨扇区相干。正确读出 = 物理矢量 Σ√w_j·vec_j 的系数矩阵按割 SVD（脚本内
   `physical_vector` + `vec_cut_entropy`；K=2 上经稠密 ED 逐位验证）。
4. K = 20 目标参数的完整对比需把读出换成协方差式（Gaussian 侧天然 O(n³)，
   MPS 侧则需要非稠密的物理熵算法），当前脚本规模为 K = 3。
