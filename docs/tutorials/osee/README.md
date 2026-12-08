# osee/ —— dm 路线 OSEE 教程（**未完成**，产出对比图待做）

目标场景：单 bath、β = 10、U = 0、ε_d = 0、半圆谱半带宽 Γ = 0.1、离散 K = 20，
演化至 t = 5，对比 t = 1..5 的 OSEE 剖面：

- **MPS 侧**：FermionicTCMPS dm 路线（`rho0_state` + `liouvillian_mpo` + `evolve!`），
  OSEE = 双链 MPS 的逐键熵，按 `SectorSumState` 权重加权求和；
- **Gaussian 侧**：ImpurityModelBase 离散谱 + GaussianStates 快速 OSEE
  （`entropy(purify(exp(一般二次型)), modes)` = Choi 矢量化 = 算符空间熵，单自旋）；
- **预期结构**：U = 0 两自旋独立 ⟹ MPS（双自旋）OSEE = 2 × Gaussian（单自旋）OSEE。

当前状态：**缩尺仲裁（Γ=0.1、K=2）已闭环定谳**——GaussianStates 快速 OSEE 路线精确可用
（与稠密参照全程 5e-4 吻合）；「双自旋 = 2×单自旋」精确成立；MPS dm 路线在窄带慢谱
t≳0.5 时 OSEE 定性失效（KS 播种注入熵，能力边界非 bug）。

2026-12-08 结案：dm 路线机器本身与稠密 ED 精确吻合（无损引擎逐位、TDVP2 随 δt 收敛），
此前立案的「演化偏离 ED」是调查脚本的参照错配（bath 谱值多开一次 √ + 单/双自旋口径
混用），非包缺陷；见 [`OSEE_DM_GAP.md`](OSEE_DM_GAP.md)。目标参数（K=20、t=1..5）的
对比图待产出。

