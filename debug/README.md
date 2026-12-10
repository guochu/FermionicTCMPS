# debug/ — 历史探针

一次性调查脚本，不是测试。**2026-12-10 dm 路线迁移到稠密后端（分支
`dm-dense-backend`，计划见 `plan/dm-route-dense-backend-plan.md`）之后**：

不再能跑（针对迁移前的对称 dm 路线，直接访问 `SectorSumState` 的
`.comps` / `.weights` / `.charges`、`_merge_channels` / `_ExpansionChannel` 或
`DMRG.ExactMPS`；`rho0_state`/`pairing_state` 现在返回稠密
`FMA.CanonicalMPS`，这些字段不存在了）：

- `dm_gap_repro.jl`、`dm_gap_probe_action.jl`、`dm_gap_full_verify.jl` —
  2026-12-08「dm 路线偏离 ED」调查的主线（结案 = 参照伪象，见
  `docs/tutorials/osee/OSEE_DM_GAP.md`）；
- `osee_comp_coeff.jl`、`osee_convention_check.jl`、`osee_tdvp_probe.jl` —
  OSEE 教程的口径验证（扇区系数、寄存器坑、TDVP2 行为）。

不受影响，仍可跑：

- `osee_cond_probe.jl` — 只走 GaussianStates 侧的调节量探针；
- `dm_gap_dense_helpers.jl` — 稠密参照 helper 的独立自检（被上面几个脚本
  include，本身不碰对称 MPS）。

这些文件记录的是各自调查当时的结论，一个字节都不改；迁移后的等效验证
已进正式测试套件（`test/densitymatrix.jl` 的渲染器对拍、割熵、t=0 恒等式
等 testset）。
