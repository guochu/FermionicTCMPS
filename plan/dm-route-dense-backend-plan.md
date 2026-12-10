# 密度矩阵路线改用无对称性稠密 MPS（FiniteMPSAlgorithms 后端）：修改计划

**日期**: 2026-12-10
**状态**: 已实施（2026-12-10 当日完成，分支 `dm-dense-backend`）。P0–P4 与 P5 全部落地；割熵测试的稠密 SVD 参照有一处列主序 reshape 修向（rows = 16^(L−s) 取前 L−s 站），P5 验收三点全过（gaussian 列逐位不变、t=1 三点对上探针 1.709441/1.628769/0.773270、9 点 |Δ| ≤ 0.038 ≤ 0.07）。实施提交：P0+P1（依赖+渲染器）、P2+P3（dm 路线整体换代+测试，两步合一是为了每棵提交树可测）、P4（文档）、P5（结果）各一个提交。文中每条数值断言都来自只读探针，探针代码与日志在 `/tmp/fma_dm_probe/`（清单见 §8.9）。
**裁决**: 2026-12-10 用户裁定 §10 的十项全部按计划里的建议执行，并要求迁移完成后重跑有限温 OSEE 教程（§7 的 P5）。
**基线**: FermionicTCMPS 分支 `revival-slim` @ `d9c3db8`；FiniteMPSAlgorithms @ `ab117c6`（`/home/guochu/Documents/Meteor/FiniteMPSAlgorithms`，下称 FMA）。
**目标**: 密度矩阵路线（下称 dm 路线）不再把 ρ 拆成一条条定荷 MPS 分量分别演化，而是用一条普通的稠密 MPS 演化。链的几何、Liouville MPO 的有限状态机布局、Jordan–Wigner 符号规则、读数公式、公开函数名全部不变，只换张量后端。
**不在范围内**: 热场路线（thermo-field，下称 TFD 路线）保持 TensorKit 对称张量后端不动（D1 已裁）。

---

## 0. 摘要

1. **要做的事只有一类**：把 dm 路线上「张量的表示」从 TensorKit 的 U₁×U₁ 分块对称张量换成稠密数组。`SectorSumState` 以及它拖着的一整套扇区簿记（通道拼装 `_merge_channels`、按末键荷拆分 `_split_sectors`、末键重建 `_collapse_final` / `_restrict_final`、插入时的下游键荷平移）从 dm 路线全部消失。ρ 是一条 `FMA.CanonicalMPS`，配对态（迹的左矢）是另一条。
2. **可行性已经用原型核实**：稠密版的 Liouville MPO 与现有对称版、与测试里的稠密 Kronecker 参照三方逐元素一致（最大差 4.4e-16）；稠密初态矢量与解析值一致（≤ 4.4e-16）；现有 `test/densitymatrix.jl` 的全部闸门按稠密版的数都能过（实测值见 §6.3）。
3. **顺带的收益**（都实测过）：多扇区模型每个时间步只做一次 TDVP2 扫掠而不是每个荷扇区一次，测试里的两个多扇区算例每步耗时是对称版的 1/9；Tr ρ 偏离 1 的量在多扇区算例上小 16 倍到 3 万倍；物理割的 OSEE 就是 MPS 对应键上的 Schmidt 熵，不再需要拼 4^L 维物理矢量。
4. **需要付的代价**：耗时不是处处更短——键维上百的单扇区模型（K = 3 真空）上稠密版每步慢 3 到 6 倍；`rho0_state` / `pairing_state` 的返回类型变了，三个 OSEE 教程脚本和 `debug/` 下六个历史探针里直接访问 `.comps` / `.weights` 的代码会失效。
5. **TFD 路线不迁**（D1 已裁）：把同一套稠密原型搬到 TFD 链上试过，精度没有变好（一个算例差 2–3 倍，另一个完全相同），见 §8.7。
6. **迁移完成后重跑有限温 OSEE**（`docs/tutorials/osee/produce_profiles.jl`，K = 3）：脚本参数一个不改，只换后端，预计单线程 15 到 20 分钟。零温和 U 扫描两个脚本只迁移到能跑，结果不重跑（§7 的 P5）。

---

## 1. 现状：dm 路线为什么必须按扇区分开演化

### 1.1 数据流

```
dm_chain_spec(x)                        models.jl 的链规格：交错 (row, col) 对，每站 4 维
   │
   ├─► _fsm_mpo ──► DMRG.MPOHamiltonian (对称 Schur 张量)      liouvillian_mpo
   │
   └─► _dm_diagonal_entries ─► _merge_channels ─► _split_sectors
                                 （末键 = 荷寄存器）      （按末键荷拆成定荷分量）
                                                        │
                                        SectorSumState{comps, weights, charges}
                                                        │
                            evolve!(s::SectorSumState) ：每个分量一条 TDVP2 扫掠
                                                        │
        trace_expectation(op, pair, rho)：按荷配对 Σ_j √(μ_j ν_j)⟨Î_j|O|ρ_j⟩
```

### 1.2 结构性原因

TensorKit 对称 MPS 的键空间是按荷分块的直和。一条两个端键都是平凡空间的对称 MPS 只能表示一个有确定总荷的态。而 dm 路线的初态是矢量化的热浴

  ρ̂₀ = |imp⟩|imp⟩ ⊗ ⊗ₖ Σ_τ p_τ |τ⟩_row|τ⟩_col，  p_τ = (1−n_k)^(2−|τ|) n_k^|τ|，

它是许多不同总荷组态的叠加。所以对称版只能先拼一条末键带「荷寄存器」的链（`_merge_channels`，`states.jl:170`），再按末键荷拆成定荷分量（`_split_sectors`，`states.jl:312`），每个分量归一化后各自演化、各自截断，读数时按荷配对、乘上原始权重再求和（`trace_expectation`，`densitymatrix.jl:348`）。

### 1.3 这套簿记在代码里的重量

`densitymatrix.jl` 共 637 行。按行号数，纯扇区簿记约 170 行：`_dm_diagonal_entries`（243–291）、`_split_dm_state`（301–309）、`trace_expectation` 的配对循环（348–362）、`_dm_insert` 里的融合树级宇称与键荷平移（473–531）、`dm_gf_greater_lesser_t` 的逐扇区沟道表（572–606）。`states.jl` 里 `_rebuild_final` / `_collapse_final` / `_final_charges` / `_restrict_final`（253–306）是专门伺候「末键寄存器」的，迁移后只剩 TFD 路线在用。

### 1.4 扇区数随浴大小增长

有限温浴下每个模式的 n↑、n↓ 各取 0 或 1，总荷组态数是 (K+1)²。探针实测 K = 2 时 9 个分量、K = 3 时 16 个分量；K = 20 时会是 441 个。对称版每个时间步要对每个分量各做一次 TDVP2 扫掠。

### 1.5 对最近工作的影响（OSEE 教程）

`docs/tutorials/osee/` 下的教程正是被这套簿卡住的地方：

- `produce_profiles.jl`（有限温 K = 3，16 个分量）：物理割熵不能直接从 MPS 的键上读。README「有限温 MPS 侧读出口径」第 3 条记录了原因——合并链的末键是荷槽寄存器，直接 `canonicalize` 后读逐键熵会把寄存器的纠缠算进去；逐分量加权又漏掉跨扇区相干。最后的办法是把物理矢量 Σ_j √w_j·vec_j 拼出来按割做 SVD（脚本里的 `physical_vector` + `vec_cut_entropy`）。同节第 4 条写明：K = 20 时 MPS 侧需要「非稠密的物理熵算法」，零温不受此限。
- `produce_profiles_zeroT.jl`、`produce_quench_U_scan.jl`（零温，总荷固定所以只有 1 个分量）：靠 `ρ.comps[1]` 取出唯一那条 MPS 再读键熵。能用，但写法依赖「恰好只有一个扇区」。

换成稠密 MPS 后，ρ 是末键平凡的一条 MPS，物理割 s（交错链上前 2s 个站）的 OSEE 就是第 2s 条键上的 Schmidt 熵：`canonicalize` 一次、`entanglement_entropy(bond = 2s)`。第 4 条里「MPS 侧需要非稠密的物理熵算法」这个需求随之消失。

---

## 2. 换成稠密 MPS 之后，什么变了、什么没变

| 层 | 现状（对称） | 迁移后（稠密） |
|---|---|---|
| 链几何 | 交错 (row, col) 对，每站 4 维 | **不变** |
| Liouville MPO | 有限状态机布局，键维恒为 10 | **布局不变**，张量从 `DMRG.SchurMPOTensor` 换成 `FMA.SchurMPOTensor` |
| 符号规则 | 子链 Jordan–Wigner（`fam` 字段） | **不变** |
| ρ 的表示 | `SectorSumState`：若干定荷 MPS + 权重 + 荷 | 一条 `FMA.CanonicalMPS` |
| 荷守恒 | 张量类型保证：截断永远不会混荷 | MPO 元素层面仍然精确守恒（荷不守恒的矩阵元实测为 0.0），但截断不再有荷结构保护；诊断量是 Tr ρ 偏离 1 |
| D 的含义 | 所有扇区加起来的总键维（DMRG 的 `findtruncated` 跨扇区全局截断，`DMRG/src/auxiliary/truncation.jl:73–98`） | 总键维。**含义相同** |
| TDVP2 扫掠 | 左扫：每对前进半步、拆分、对新的中心回退半步；右扫对称 | 序列相同。唯一差别在最右那一对：DMRG 把两半合成一步指数化、截断一次；FMA 左扫、右扫各走半步、截断两次。不截断时等价 |
| 局部 Krylov 指数化 | `tol = 1e-8/|dt|`（`Defaults.tolexp`），krylovdim 30 | `Lanczos(tol = 1e-12, krylovdim = 25, maxiter = 100)`。实测容差对结果和耗时都没有可见影响（§8.6） |
| 截断 `add_back` | 跨扇区把被丢的奇异值按大小加回，最多 10 个 | 至少保留 `add_back` 个奇异值，再受 D 限制。语义相同 |

---

## 3. 不采纳的备选方案

- **用 FMA 自带的 `vectorize` / `superoperator` / `CanonicalMPO`**（把 ρ 存成算符链，生成元取 `superoperator(h, :left) − superoperator(h, :right)`）。它把每个物理站的 row、col 两条物理腿并成一个 16 维的站。不采纳的三个理由：这条 Liouvillian 的 MPO 键维是 2(K+2)，随浴大小增长，而现有交错有限状态机布局恒为 10；两点更新里的 SVD 代价正比于 d³，16³ 是 2×4³ 的 32 倍；子链费米符号要在融合站上重新推导并重新锚定。
- **保留交错布局但把每个 (row, col) 对融成一个 16 维的站**。SVD 代价同样是 32 倍，否决。
- **保留对称张量、把扇区塞进一条 MPS**。就是现状（末键寄存器），否决。
- **TFD 路线一并迁移**。D1 已裁：不迁。
- **把两个自旋沟道的插入态并成一条 MPS 演化**（Liouville 演化是线性的，⟨d†_↑Î|d†_↓ρ̂₀⟩ = 0）。能省一半扫掠，但截断行为会变、与现有逐沟道结构不同。本次不做，留作以后可选。

---

## 4. 设计细节

下面代码是探针里跑通过的版本（`/tmp/fma_dm_probe/common.jl`），可以直接作为实施底稿。所有 FMA 符号都带 `FMA.` 前缀，因为 FMA 与 DMRG 有大量同名导出（`TDVP2`、`MPOHamiltonian`、`SchurMPOTensor`、`truncdimcutoff`、`prodmps`、`expectation`、`canonicalize!`、`leftorth!` 等）。

### 4.1 局部基顺序（`siteops.jl`，新增约 25 行）

```julia
# 稠密后端的局部基：指标 1..4 = |0⟩, |↑⟩, |↓⟩, |↑↓⟩，即 1 + n↑ + 2n↓
const _LOCAL_DIM = 4
const _OCCUPATIONS = (P_VAC, P_UP, P_DOWN, P_FULL)      # 次序与指标一致
const _LOCAL_PARITY = [1.0, -1.0, -1.0, 1.0]            # (−1)^(n↑+n↓)，按同一指标
_basis_index(q::Charge) = 1 + q[1] + 2q[2]

"OpTable → 稠密 4×4 矩阵 M[q_out, q_in]"
function dense_table(::Type{T}, amps::OpTable) where {T<:Number}
    M = zeros(T, _LOCAL_DIM, _LOCAL_DIM)
    for ((q_out, q_in), v) in amps
        M[_basis_index(q_out), _basis_index(q_in)] += v
    end
    return M
end
```

**包里同时存在三种「四个态的次序」，不要混**：

| 次序 | 用在哪里 |
|---|---|
| 1 + n↑ + 2n↓（`|0⟩,|↑⟩,|↓⟩,|↑↓⟩`） | 稠密链的物理指标。测试的所有稠密参照都用它（`anchor_util.jl` 的 `_occ_of`、`_LOC`；`densitymatrix.jl` 的 `_dm_site_sector`、`interleave_idx`） |
| 1 + 2n↑ + n↓（`_fock_order`） | `reduceddensitymatrix` / `dm_reduceddensitymatrix` 输出的 4×4 矩阵，GTEMPO `FockMatrix` 口径。**保持不变** |
| `convert(Array, ::TensorMap)` 的扇区序 (0,0),(0,1),(1,0),(1,1) | 只在把对称 MPS 转成稠密矢量的 debug 探针里出现 |

### 4.2 有限状态机 MPO：共享逻辑块矩阵，两个渲染器（`mpoconstruction.jl`）

把现有 `_site_tensor`（143–171 行）拆成「每个站的逻辑块矩阵」和「渲染成张量」两步。对称渲染器的输出应当逐位不变（P1 的闸门）。

```julia
# 站 k 的逻辑块矩阵：nothing = 结构零，true = 单位角块，其余是 OpTable
function _site_blocks(spec::ChainSpec, k::Int, row_ch::Vector{FSMChannel},
                      col_ch::Vector{FSMChannel}, onsite::Bool)
    nr, nc = length(row_ch) + 2, length(col_ch) + 2
    blocks = Matrix{Any}(nothing, nr, nc)
    blocks[1, 1] = true
    blocks[nr, nc] = true
    if onsite && !isempty(spec.onsite[k])
        blocks[1, nc] = spec.onsite[k]
    end
    for (j, c) in enumerate(col_ch)
        for o in c.opens
            (o.site == k) && (blocks[1, j + 1] = scale(o.amps, o.coef))
        end
        _should_propagate(c, k) && (blocks[j + 1, j + 1] = _propagation_op(c, k))
    end
    for (j, c) in enumerate(row_ch), cl in c.closes
        (cl.site == k) && (blocks[j + 1, nc] = scale(cl.amps, cl.coef))
    end
    return blocks
end

# 对称渲染器：与现在的 _site_tensor 相同的入口，产出相同的张量
function _site_tensor(spec::ChainSpec, k::Int, row_ch::Vector{FSMChannel},
                      col_ch::Vector{FSMChannel}, onsite::Bool, ::Type{T}) where {T<:Number}
    blocks = _site_blocks(spec, k, row_ch, col_ch, onsite)
    ps = spec.spaces[k]
    row_charges = vcat([SLOT_CLOSED], [c.charge for c in row_ch], [SLOT_FINAL])
    col_charges = vcat([SLOT_CLOSED], [c.charge for c in col_ch], [SLOT_FINAL])
    mat = Matrix{Any}(undef, size(blocks))
    for i in axes(blocks, 1), j in axes(blocks, 2)
        b = blocks[i, j]
        mat[i, j] = b === nothing ? zero(T) :
                    b === true ? one(T) : entry_tensor(T, row_charges[i], col_charges[j], ps, b)
    end
    return _schur_tensor(T, mat, row_charges, col_charges, ps)
end

# 稠密渲染器
function _dense_schur_tensor(::Type{T}, blocks::Matrix{Any}) where {T<:Number}
    W = Matrix{Any}(missing, size(blocks))
    for i in axes(blocks, 1), j in axes(blocks, 2)
        b = blocks[i, j]
        b === nothing && continue
        W[i, j] = b === true ? one(T) : dense_table(T, b)
    end
    return FMA.SchurMPOTensor{T}(W, _LOCAL_DIM)
end

function _fsm_mpo_dense(spec::ChainSpec, channels::Vector{FSMChannel};
                        onsite::Bool, T::Type = Float64)
    L = length(spec.kinds)
    boundary = _boundary_channels(channels)
    ws = Vector{FMA.SchurMPOTensor{T}}(undef, L)     # 必须是具体元素类型
    for k in 1:L
        row_ch = (k == 1) ? boundary : _row_channels(spec, channels, k)
        col_ch = (k == L) ? boundary : _col_channels(spec, channels, k)
        ws[k] = _dense_schur_tensor(T, _site_blocks(spec, k, row_ch, col_ch, onsite))
    end
    return FMA.MPOHamiltonian(ws)
end

"单站算符的键维 1 MPO（occupation / bath occupation / rdm 投影子用）"
site_operator_dense(::Type{T}, spec::ChainSpec, position::Int, amps::OpTable) where {T<:Number} =
    FMA.prodmpo(T, fill(_LOCAL_DIM, length(spec.kinds)), position, dense_table(T, amps))
```

槽位对齐（`rows(k) = cols(k−1)`）与上三角两条不变量在稠密版里同样成立，因为它们只依赖槽位的**位置**。FMA 的 `MPOHamiltonian` 与 DMRG 的边界约定一致：首站取第 1 行，末站取最后一列（`FMA/src/operators/mpohamiltonian.jl:87–108` 的 `tompotensors`）。产出的 `liouvillian_mpo` 是 `FMA.MPOHamiltonian{Float64}`，键维 10。

### 4.3 初态（`densitymatrix.jl`）

交错链上 ρ̂₀ 是逐对乘积：杂质的 (row, col) 对是 |a⟩|a⟩，每个浴模式的对是 Σ_τ p_τ|τ⟩|τ⟩。所以直接写成对积态：行站张量 `A[1, τ, a] = p_τ δ_{aτ}`，列站张量 `B[a, τ′, 1] = δ_{aτ′}`。

```julia
"对积态：每个 (row, col) 对固定开 4 个槽（权重为 0 的占据也占一个槽）"
function _dm_pair_state(x::Union{SISBD,SIDBD}, imps::Vector{Charge}, wfun::Function,
                        T::Type{<:Number})
    spec = dm_chain_spec(x)
    rown = Dict{Int,Float64}(r => n for (r, c, n) in _dm_mode_pairs(x))
    data = Vector{Array{T,3}}(undef, length(spec.kinds))
    for r in 1:2:length(spec.kinds)
        A = zeros(T, 1, _LOCAL_DIM, _LOCAL_DIM)
        B = zeros(T, _LOCAL_DIM, _LOCAL_DIM, 1)
        τs = (r == spec.imp_site) ? imps : collect(_OCCUPATIONS)
        for τ in τs
            a = _basis_index(τ)
            A[1, a, a] = (r == spec.imp_site) ? one(T) : T(wfun(rown[r], τ))
            B[a, a, 1] = one(T)
        end
        data[r] = A; data[r + 1] = B
    end
    ψ = FMA.CanonicalMPS(data)
    FMA.rightorth!(ψ; alg = FMA.Orthogonalize(FMA.QR()))   # 纯 QR；返回 (ψ, err)，不能链式写
    return ψ
end

function rho0_state(x::Union{SISBD,SIDBD}; imp_up::Int = 0, imp_down::Int = 0,
                    T::Type{<:Number} = ComplexF64)
    (imp_up in (0, 1) && imp_down in (0, 1)) || throw(ArgumentError("impurity occupations must be 0 or 1"))
    return _dm_pair_state(x, Charge[(imp_up, imp_down)], _gibbs_weight, T)
end

pairing_state(x::Union{SISBD,SIDBD}; T::Type{<:Number} = ComplexF64) =
    _dm_pair_state(x, collect(_OCCUPATIONS), (_, _) -> 1.0, T)
```

几个要点：

- **原始权重保留在态里**。`FMA.rightorth!` 的 QR 形式把站张量归一化、范数放进 `scaling` 字段（表示的范数是 `scaling^L`；K = 2 有限温算例上 scaling = 0.8139），`dot` / `expectation` / `norm` 都自动带上，所以不需要 `weights`。探针：`FMA.dot(pairing_state(x), rho0_state(x))` 与 1 相差 ≤ 1.0e-15；`norm(ρ)^2` 与解析的 Tr ρ₀² = Πₖ[(1−n_k)²+n_k²]² 相差 ≤ 8.9e-16。
- **每个对固定开 4 个槽，包括权重为 0 的占据，杂质对也一样**（D3 已裁）。ρ₀ 的键维是 [4, 1, 4, 1, 4]。这一条对精度有实质影响：K = 1 真空浴上，固定 4 槽时 ⟨n_d↑⟩(t = 0.3) 与格林函数都精确到 1e-14，只给非零权重开槽时误差是 9.5e-4 与 2.4e-4（§8.8）。固定 4 槽是「KS 最小键维」那类预留空间在稠密表示里的自然对应。
- `FMA.rightorth!` **返回 `(ψ, err)`**。
- `T` 关键字保留（态的元素类型）。实时间演化要求复数，缺省 `ComplexF64`。探针只跑过 `ComplexF64`。

### 4.4 演化（`timeevo.jl`，新增约 20 行）

```julia
"dm 路线的缺省截断：数字与 default_trunc() 相同，类型换成 FMA 的"
dm_default_trunc() = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-10, add_back = MIND)

function evolve!(ψ::FMA.CanonicalMPS, h::FMA.AbstractMPO; δt::Real, nsteps::Integer,
                 trunc::FMA.TruncationScheme = dm_default_trunc())
    alg = FMA.TDVP2(stepsize = -im * δt, trunc = trunc, ishermitian = true, verbosity = 0)
    cache = FMA.DMRGCache(ψ, h isa FMA.MPOHamiltonian ? FMA.MPO(h) : h)
    for _ in 1:nsteps
        FMA.sweep!(cache, alg)
    end
    return ψ
end
```

- `evolve!(ψ, h, tspan::Tuple; δt, kwargs...)`（`timeevo.jl:44`）不用改，它会分派到这个方法。
- `ishermitian = true` 与现在一致：L = H⊗I − I⊗Hᵀ 在 Hilbert–Schmidt 内积下厄米。
- **给缓存传 `FMA.MPO(h)` 而不是 `MPOHamiltonian`**。FMA 的两点有效哈密顿作用对 `SchurMPOTensor` 的处理是「每次矩阵–矢量乘都把它致密化一遍再乘」（`FMA/src/algorithms/groundstates/dmrg2.jl:35–39`）。预先转成稠密张量在代码上省掉这个重复动作；不过它本身很便宜（每站 1600 个数），实测没有可靠的省时效果（§8.6），不要指望它省时间。
- 缓存每次调用重建，与现在的 `evolve!` 一致。

### 4.5 读数（`densitymatrix.jl`）

公开函数名、签名、返回的数全部不变，只换类型：

```julia
function trace_expectation(op::Union{Nothing,FMA.AbstractMPO}, pair::FMA.CanonicalMPS,
                           rho::FMA.CanonicalMPS)
    return op === nothing ? FMA.dot(pair, rho) : FMA.expectation(pair, op, rho)
end
```

- `dm_observable`、`dm_observable(x, rho)`：函数体不变。
- `dm_occupation_op`、`dm_bath_occupation_op`：改调 `site_operator_dense`。
- `dm_current_op`：改调 `_fsm_mpo_dense(spec, selected; onsite = false)`。
- `dm_reduceddensitymatrix`：投影子改调 `site_operator_dense`，输出的 4×4 矩阵仍是 `_fock_order` 口径。

### 4.6 插入与格林函数（`densitymatrix.jl`）

`_dm_insert` 从 59 行的融合树级手术变成约 20 行的局域操作：

```julia
function _dm_insert(x::Union{SISBD,SIDBD}, ψ::FMA.CanonicalMPS{ComplexF64}, side::Symbol, spin::Symbol)
    (side === :row || side === :col) || throw(ArgumentError("side must be :row or :col"))
    (spin === :up || spin === :down) || throw(ArgumentError("spin must be :up or :down"))
    spec = dm_chain_spec(x)
    site = side === :row ? spec.imp_site : spec.imp_site + 1
    tbl = side === :row ? (spin === :up ? _adag_up : _adag_down) :
          (spin === :up ? _a_up : _a_down)
    φ = copy(ψ); FMA.unset_svectors!(φ)
    for k in 1:(site - 1)                               # 子链字串：左侧同族格点乘 (−1)^(n↑+n↓)
        (side === :row ? isodd(k) : iseven(k)) || continue
        φ[k] = φ[k] .* reshape(_LOCAL_PARITY, 1, _LOCAL_DIM, 1)
    end
    M = dense_table(ComplexF64, tbl)
    A = φ[site]
    B = zeros(ComplexF64, size(A))
    for po in 1:_LOCAL_DIM, pi in 1:_LOCAL_DIM
        iszero(M[po, pi]) || (B[:, po, :] .+= M[po, pi] .* A[:, pi, :])
    end
    φ[site] = B
    return φ
end
```

- `copy(ψ)` 保留 `scaling`，但站张量数组是共享的，所以只做「整数组替换」，不做原地加法。
- 如果以后要支持 `T = Float64` 的态，先把 `ψ` 过一遍 `complex(ψ)`（FMA 定义了这个转换，保留 `scaling`）。现在的对称版是靠 `zeros(ComplexF64, …)` 自动做复数化的。
- 插入后**不**额外做 `rightorth!`，与现在的对称版一致（规范形式由缓存构造器负责）。探针里带不带这一步都试过：结果差 ≤ 1.7e-6，耗时没有可见差别。

`dm_gf_greater_lesser_t` 的沟道表从「每个扇区一条 ket、一个 bra 列表、一个权重列表」变成「每个自旋沟道一条 ket、一条 bra」：

```julia
h = FMA.MPO(liouvillian_mpo(x)); ρ0 = rho0_state(x; imp_up, imp_down); pair = pairing_state(x)
for spin in (:up, :down)
    occ = spin === :up ? imp_up : imp_down
    side = occ == 0 ? :row : :col          # 杂质该自旋空 → G^> 沟道；占据 → G^< 沟道
    push!(ket, _dm_insert(x, ρ0, side, spin)); push!(bra, _dm_insert(x, pair, :row, spin))
    push!(kind, occ == 0 ? :gt : :lt)
end
caches = [FMA.DMRGCache(k, h) for k in ket]; alg = FMA.TDVP2(...)
# 每步对每条 ket 做一次 sweep!，读数 v = FMA.dot(bra, cache.ket)；gt += −im·v，lt += +im·v
```

扇区权重 √(μ_j ν_j) 与「j′ 扇区」的配对逻辑自动消失：未归一的整条态做内积就是原来按扇区加权求和的结果（探针：K = 1 真空、SIDBD 两种杂质占据下 t = 0 的值都精确是 −i / +i，与对称版相同）。

### 4.7 模块头与依赖

`src/FermionicTCMPS.jl`：

```julia
import FiniteMPSAlgorithms as FMA        # 不 using：避免与 DMRG 的同名导出冲突
export dm_default_trunc                   # 其余导出不变
```

`Project.toml`（包、`test/`、`docs/` 三处）加 `FiniteMPSAlgorithms = "b7c1d2a3-4e5f-4a6b-8c7d-9e0f1a2b3c4d"`，用 `Pkg.develop(path = "../../Meteor/FiniteMPSAlgorithms")`。探针用 `test/Manifest.toml` 的副本做过离线解析：只多出 FMA 一项，公共依赖（KrylovKit 0.10.4、MatrixAlgebraKit 0.6.14、TensorOperations 5.8.4）版本都不用动。

---

## 5. 文件级修改清单

### 5.1 源码

| 文件 | 动作 | 说明 |
|---|---|---|
| `src/FermionicTCMPS.jl` | 改 2 行 | `import FiniteMPSAlgorithms as FMA`；导出 `dm_default_trunc` |
| `src/siteops.jl` | 加约 25 行 | `_LOCAL_DIM`、`_OCCUPATIONS`、`_LOCAL_PARITY`、`_basis_index`、`dense_table` |
| `src/mpoconstruction.jl` | 改约 15 行、加约 45 行 | `_site_tensor` 拆出 `_site_blocks`；新增 `_dense_schur_tensor`、`_fsm_mpo_dense`、`site_operator_dense` |
| `src/densitymatrix.jl` | 重写后半，预计 637 行减到 450 行上下 | 链规格部分（1–232 行）不动；其余按 §4.3–4.6 重写；删除 `_dm_diagonal_entries`、`_split_dm_state` |
| `src/timeevo.jl` | 加约 20 行 | `dm_default_trunc`、`evolve!(::FMA.CanonicalMPS, ...)` |
| `src/states.jl` | **不动** | `SectorSumState` 与 `_merge_channels` / `_split_sectors` / `_rebuild_final` / `_collapse_final` / `_restrict_final` / `_final_charges` 继续服务 TFD 路线 |
| `src/observables.jl`、`src/models.jl` | **不动** | |

### 5.2 测试

| 文件 | 动作 |
|---|---|
| `test/runtests.jl` | 加一行 `import FiniteMPSAlgorithms as FMA` |
| `test/Project.toml`、`test/Manifest.toml` | 加依赖 |
| `test/densitymatrix.jl` | 按 §6 移植；`_dm_basis_mps`（对称基矢）换成稠密基矢 `FMA.prodmps(ComplexF64, fill(4, 2L), digits)` |
| `test/anchor_util.jl` | 不动（可加一个稠密基矢的小 helper） |

### 5.3 文档

| 文件 | 动作 |
|---|---|
| `README.md` | 开头的「TensorKit U₁×U₁ symmetric tensor stack」改成两条路线两个后端；Exports 列表加 `dm_default_trunc`；「Density-matrix route」一节重写（没有扇区、没有 raw sector weights；加割熵读法）；「Measured accuracy」换数；Dependencies 加 FMA。「Known limitations」里「末键携带 ~4(K/2)² 个荷标签、K ≈ 6–8 之后撞 D = 256」那段说的是 TFD 路线的 fiducial，要注明 dm 路线迁移后没有荷标签，D 上限作用在整条态上 |
| `docs/src/index.md` | 「Both routes share the same engine」改写；Package layout 表 |
| `docs/src/densitymatrix.md` | 「Initial state, evolution, readout」「Green's functions」「Measured accuracy」重写；新增「Cut entropies」小节（物理割 = 偶数键；对内奇数键的熵是纯化纠缠，不是空间 OSEE） |
| `docs/src/conventions.md` | `_dm_insert` 那段（融合树级宇称 + 下游键荷平移）改成稠密写法；补一张局部基次序表（§4.1） |
| `docs/src/gates.md` | dm 部分：删「sector weights are static by construction」；补无损闸门的新做法；换数 |
| `docs/src/api.md` | 加 `dm_default_trunc` 与 `evolve!` 的两个方法；`SectorSumState` 的说明改成「仅 TFD 路线」 |
| `docs/Project.toml`、`docs/Manifest.toml` | 加依赖 |

### 5.4 OSEE 教程（`docs/tutorials/osee/`，迁移后才能跑）

| 文件 | 改动 |
|---|---|
| `produce_profiles.jl`（有限温，**迁移后重跑**） | 删 `mps_dense` / `physical_vector` / `vec_cut_entropy` 与 `D2I`；`evolve!(ρ, hmpo; ...)` 直接传 `rho0_state` 的返回值；`trunc` 换 `FMA.truncdimcutoff`；读数改 `canon, _ = FMA.canonicalize(ρ); FMA.entanglement_entropy(canon; bond = 2s)`；脚本头部「目标参数（K = 20）超出稠密读出能力」那段说明改写。**模型、时间格点、δt、D、ϵ 都不改** |
| `produce_profiles_zeroT.jl`（零温，只迁移不重跑） | `ρ.comps[1]` 改成 `ρ` 本身，删掉「必须只有一个扇区」的断言；`DMRG.Orthogonalize` / `DMRG.renyi_entropies` 换 FMA 的对应物 |
| `produce_quench_U_scan.jl`（零温，只迁移不重跑；110–120 行） | 同上；`DMRG.truncdimcutoff` 换 `FMA.truncdimcutoff` |
| `README.md` | 「有限温 MPS 侧读出口径」第 3、4 条改写：荷槽寄存器的坑不存在了，K = 20 不再需要非稠密的物理熵算法；「MPS 侧：`rho0_state`（16 个荷扇区分量）」改成一条稠密 MPS；有限温一节的「结果」与耗时两条按 P5 重跑的数改写；零温与 U 扫描两节各加一句「结果出自迁移前的对称后端，脚本已迁移、未重跑」 |
| `OSEE_DM_GAP.md` | 历史复盘，正文不动；在「沉淀下来的回归锚」处加一句说明无损闸门改为满键维 TDVP2、数值不变 |
| `results/osee_profiles.csv`、`.svg` | **重跑**（D8 已裁），做法与验收见 §7 的 P5。探针在同样设置下 t = 1 的三个割是 [1.709441, 1.628769, 0.773270]；现有 CSV（对称路线）是 [1.730553, 1.607736, 0.757676]；两倍 Gaussian 参照是 [1.678489, 1.638068, 0.792456]。t = 2、3 探针没有跑 |
| `results/osee_profiles_zeroT.csv`、`osee_U_scan.csv`、`.svg` | **不重跑**（D8 只要求重跑有限温） |

`plot_profiles_svg.jl`、`plot_U_scan_svg.jl` 只读 CSV，不受影响。

### 5.5 `debug/` 下的历史探针

`dm_gap_repro.jl`、`dm_gap_probe_action.jl`、`dm_gap_full_verify.jl`、`osee_comp_coeff.jl`、`osee_convention_check.jl`、`osee_tdvp_probe.jl` 六个文件直接用了 dm 路线的 `SectorSumState` 字段、`_merge_channels` / `_ExpansionChannel` 或 `DMRG.ExactMPS`，迁移后不再能跑。它们记录的是 2026-12-08 结案的那次调查。处置（D7 已裁）：六个文件一个字节不动，新增一个 `debug/README.md`（十行上下），列出哪些脚本针对迁移前的对称 dm 路线、迁移后不再能跑，哪些不受影响（`osee_cond_probe.jl` 与 `dm_gap_dense_helpers.jl`）。

`scripts/` 下的脚本（含 `exact_validation.jl`）只走 TFD 路线，不受影响。

---

## 6. 测试与闸门

### 6.1 原则

- 元素级锚（MPO 本身）精度不变，仍然是机器精度。
- 「引擎无损」闸门换做法：现在是 `DMRG.ExactMPS` + `exact_timeevolution!`；FMA 没有 ExactMPS，改成**满键维 TDVP2**。FMA 自己的测试钉过这个性质（`FMA/test/algorithms/timeevo.jl:386–393`）。
- 涉及演化的闸门按稠密版的实测值重新核对，**门限保持现状**（D6 已裁），因为全部都能过。实测值（例如 K = 1 真空格林函数的 3e-15）写进测试注释，不改成更紧的门限。
- 新增三个只可能在稠密表示下才有的测试：直接 Schmidt 割熵、t = 0 的格林函数恒等式、键维上限。

### 6.2 逐个 testset 的改法

| testset（`test/densitymatrix.jl` 的行号） | 改动 |
|---|---|
| DM static: rho0 thermal data（145） | `sum(ρ.weights)` 换成 `FMA.dot(ρ, ρ)` 的实部。新增：`FMA.todense(ρ)` 与解析的交织矢量逐元素比较（钉住局部基次序与交错顺序） |
| DM dense anchor: Liouville MPO elements（197） | `DMRG.expectation(_dm_basis_mps(...), lm, ...)` 换成 `FMA.expectation(稠密基矢, lm, 稠密基矢)`。新增：荷不守恒的基矢对元素必须**精确为 0**（对称版里这是张量类型保证的，稠密版里是真的在测 MPO） |
| DM dense anchor: lossless engine end-to-end（242） | 换成满键维 TDVP2（§6.4） |
| DM dense anchor: Liouville evolution（306） | 只换 `trunc` 的构造（`truncdimcutoff` → `FMA.truncdimcutoff`），函数调用不变 |
| DM cross-check: thermo-field route vs density-matrix route（421） | 只换传给 dm 路线的 `trunc`；传给 TFD 路线的保持 DMRG 的 |
| DM scaling documentation: trace order 2, seeding drag（456） | 只换 dm 路线的 `trunc`；注释与文档里的数换成新数 |
| DM GF dense anchor（517） | `times` 加上 0.0；新增 t = 0 恒等式 |
| DM GF cross-check vs thermo-field route（579） | 这个 testset 不传 `trunc`、用缺省值，所以靠 `dm_gf_greater_lesser_t` 的缺省 `dm_default_trunc()` 自动分派，正文不用改 |
| DM reduceddensitymatrix: impurity block, both routes（605） | 只换 dm 路线的 `trunc` |
| **新增** 渲染器对拍 | 对 TFD 链规格（`chain_spec(x)`，含 a₁–a₂ 配对通道、左浴开口端系数、`fam = :full` 的字串传播）同时跑对称渲染器与稠密渲染器，逐元素比较。这些拓扑 dm 链不经过，但共用了 `_site_blocks` |
| **新增** 割熵读法 | K = 2、t = 0.4：直接 Schmidt 读数与 `todense` 后按割 SVD 的读数一致 |
| **新增** 键维上限 | `FMA.bonddim(ρ) ≤ D` |

### 6.3 稠密版在现有闸门上的实测值

全部单线程，探针的 ϵ 与现有测试相同（1e-13），初态按 §4.3 固定 4 槽。参照：`_dense_liouvillian_interleaved`、`_dense_star_evolved` 等照抄自 `test/densitymatrix.jl`。

| 闸门 | 门限 | 对称版 | 稠密版实测 |
|---|---|---|---|
| Liouville MPO 元素（SISBD K=2 / SIDBD K=1+1 / K=1 真空，各 1700 对） | 1e-12 | 4.4e-16 | 4.4e-16（与 Kronecker 参照也是 4.4e-16）；荷不守恒对 200 个：0.0 |
| ρ₀ 矢量 vs 解析 | 新增 | — | 1.4e-16 / 1.1e-16 / 4.4e-16 |
| Tr ρ₀、Tr ρ₀²（静态） | 1e-13 | 0 | ≤ 1.0e-15、≤ 8.9e-16 |
| 无损引擎 K = 1（t = 0.25, 1.0×2） | 1e-9 | 逐位 | 1.1e-16、2.9e-15、1.3e-14；与 `OSEE_DM_GAP.md` 里的 0.40835442887407 吻合 |
| 无损引擎 K = 2（t = 0.25, 1.0） | 1e-9 | 逐位 | 7.6e-17、3.3e-15 |
| 演化 SISBD K=2 有限温，e = max(Δn↑, Δn↓, ΔJ)（t = 0.12/0.28/0.4） | 1e-2 | 3.4e-3 / 3.8e-3 / 5.0e-3 | 3.9e-3 / 3.4e-3 / 2.8e-3 |
| 演化 K=2 真空满杂质，e = max(Δn, ΔJ)（t = 0.15/0.35） | 1.5e-2 / 5e-2 | 8.2e-3 / 4.2e-2 | 8.2e-3 / 4.1e-2 |
| 演化 SIDBD K=1+1，e = max(Δn, ΔJ)（t = 0.1/0.3） | 1.2e-2 | 6.7e-3 / 5.5e-3 | 9.1e-4 / 8.2e-4 |
| 演化 K=3 真空，Δn（t = 0.1/0.2） | 2e-2 | 3.7e-3 / 1.14e-2 | 3.7e-3 / 1.13e-2 |
| 演化 K=3 真空，ΔJ（t = 0.1/0.2） | 6e-2 | 2.9e-2 / 4.8e-2 | 2.9e-2 / 4.8e-2 |
| Tr ρ 偏离 1（四个演化算例，δt = 0.02） | 3e-4 | 1.5e-4、4.5e-5、1.5e-4、1.7e-4 | 4.5e-9、4.5e-5、9.2e-6、1.2e-4 |
| Tr ρ 随 δt 下降（K=2 有限温，δt = 0.1/0.05/0.025，相邻之比 < 1/3） | 每步 ÷3 以上 | 3.8e-3 → 9.4e-4 → 2.4e-4 | 3.2e-6 → 1.8e-7 → 1.1e-8 |
| 跨路线占据 K=1 真空（t = 0.3） | 4e-3 | 1.9e-3（对 TFD） | 4.4e-16 |
| 跨路线占据 K=2 有限温（t = 0.3） | 5e-3 | 1.3e-3（对 TFD） | 3.6e-4 |
| K=1 真空占据误差（δt = 0.02 / 0.01） | 5e-3 | 1.9e-3（δt = 0.01 那个点；δt = 0.02 没测） | 2.2e-16 / 0 |
| 格林函数 K=1 真空，Δgt / Δlt（杂质 (0,1)；(1,0)） | 2e-3 / 1e-10 | 2.5e-4 / 9e-16 | 3.1e-15 / 2.7e-15；6.6e-15 / 2.3e-15 |
| 格林函数 SIDBD，Δgt / Δlt | 3e-2 / 7e-2 | 2.23e-2 / 5.67e-2 | 2.16e-2 / 5.62e-2 |
| 格林函数跨路线 K=1 真空 | 2e-3 / 1e-10 | 没有直接测 | 2.5e-15 / 2.4e-15 |
| 格林函数跨路线 SIDBD | 2e-3 / 2e-3 | 没有直接测，估计 7e-4 | 2.2e-5 / 2.5e-5 |
| 杂质约化密度矩阵，max\|RDM − star\|（t = 0.12/0.28/0.4） | 2.5e-2 | 3.1e-3 / 6.7e-3 / 8.5e-3 | 1.5e-3 / 3.3e-3 / 4.2e-3 |
| 杂质约化密度矩阵的迹偏离 1 | 3e-4 | 约 1e-16 | 1.6e-11 |
| 渲染器对拍（TFD 链 SISBD 有限温 / SISBD 真空 / SIDBD K=2+2，各 1500 对） | 新增，取 1e-12 | — | 2.2e-16 / 8.9e-16 / 6e-17 |
| 割熵两种读法（K = 2, t = 0.4） | 新增，取 1e-10 | — | 1.1e-15 |

读这张表时要注意：

- **「对称版」一列都是本次探针现跑的**（同一台机器、同一进程里背靠背），不是文档里的旧数。
- K = 2 真空满杂质、K = 3 真空这两个算例上两条路线的误差基本相同，稠密版并没有更准；SIDBD、K = 2 有限温的 e 和约化密度矩阵上稠密版误差约为对称版的一半；K = 1 的几个量上稠密版精确到机器精度。哪些模型会变准、为什么，**我没有定论**（§9.3）。
- K = 3 真空的 ΔJ 不是一个稳定的数：同一个 ϵ = 1e-13 的几次测量落在 4.84e-2（稠密，中键 143 或 153；对称版 4.83e-2）和 5.24e-2（稠密，中键 137）两边，ϵ 放到 1e-10 是 5.25e-2。都在门限内，但它对「保留了哪些极小 Schmidt 值」敏感。
- SIDBD 的格林函数误差（2.2e-2 / 5.6e-2）在稠密 dm 路线与对称 TFD 路线上是同一个数（两条路线彼此只差 2e-5），所以它是两点 TDVP 在这个尖锐初态问题上的固有误差，与扇区机器无关。
- 格林函数跨路线两行里「对称版」没有直接对 TFD 测过。SIDBD 上对称 dm 与稠密 dm 相差 7.0e-4 / 4.9e-4，而稠密 dm 与 TFD 只差 2e-5，所以对称版对 TFD 的差估计也是 7e-4 量级。

### 6.4 满键维无损闸门的写法

```julia
ρ = rho0_state(x; imp_up = 0, imp_down = 0)
FMA.changebond!(ρ; D = 64, noise = 0)     # 零填充到满键维：K = 1 → [4, 16, 4]，K = 2 → [4, 16, 64, 16, 4]
evolve!(ρ, liouvillian_mpo(x); δt, nsteps = round(Int, t / δt), trunc = FMA.NoTruncation())
```

`FMA.changebond!(ψ; D, noise)` 按 `max_bonddims` 把键维补到上限；探针里 K = 1、K = 2 都传的 `D = 64`，补完的键维就是满的（上表 1e-16 到 1.3e-14）。

FMA 的文档提醒过零填充的初态因为秩亏，规范形式不唯一，轨迹可能有 1e-7 量级的表示依赖（`TDVP1` 的 docstring）。实测 TDVP2 在这两个模型上是 1e-14，门限 1e-9 有五个数量级余量；如果以后变松，再查这一条。

---

## 7. 实施步骤

每一步做完单线程跑 `julia --project=test test/runtests.jl`（`-t 1`，`OPENBLAS_NUM_THREADS=1`）。

**开始前**：工作树在本轮会话期间新进过两个提交（`a888a69`、`d9c3db8`，都只动 `docs/tutorials/osee/`）。实施前先确认 `git status` 干净、`revival-slim` 是最新的，然后从它切出新分支 `dm-dense-backend`（D9 已裁）。那边如果还在往 `revival-slim` 上提交，不影响这条分支，最后再合并。

| 步骤 | 内容 | 闸门 |
|---|---|---|
| P0 环境 | 三处 `Project.toml` 加依赖并 `Pkg.develop`；`import FiniteMPSAlgorithms as FMA` | 现有全套件加载并全绿（迁移前基线，记下 G2 的数） |
| P1 渲染器 | `_site_blocks` + 对称渲染器 + 稠密渲染器 + `dense_table` | G2 的数与 P0 逐位相同；新增「渲染器对拍」测试过 |
| P2 状态 / 演化 / 读数 | `_dm_pair_state`、`rho0_state`、`pairing_state`、`evolve!`、`dm_default_trunc`、读数 | 静态闸门、元素锚、无损闸门、演化闸门、Tr ρ 扫描、约化密度矩阵全过 |
| P3 格林函数 | `_dm_insert`、`dm_gf_greater_lesser_t` | 格林函数锚、t = 0 恒等式、跨路线闸门全过 |
| P4 清理与文档 | 删 `_dm_diagonal_entries` / `_split_dm_state`；改 docstring；README、`docs/src/*`、三个教程脚本；新增 `debug/README.md` | docs 构建 exit 0；三个教程脚本的改动只涉及后端与读数方式，模型和数值参数不动 |
| P5 重跑有限温 OSEE | 跑迁移后的 `produce_profiles.jl`，更新 `results/osee_profiles.csv`、`.svg`，再按新数改教程 README 有限温一节的「结果」与耗时 | 做法与验收见下 |
| P6 提交 | 分支 `dm-dense-backend`；迁移按 P1–P4 分提交，P5 的结果单独一个提交 | 推送前 `git fetch` |

**P5 的做法**

- 运行方式：单线程（`-t 1`、`OPENBLAS_NUM_THREADS=1`），`systemd-run --user` 加 8 GB 内存硬上限。
- 脚本参数不改，只换了后端：Γ = 0.1、K = 3、β = 10、μ = 0、U = εd = 0、杂质真空、t = 1..3、δt = 0.05（共 60 步）、D = 256、ϵ = 1e-13。这样新旧 CSV 的差别只来自后端。
- 预计代价：探针在同样设置下 20 步用了 268 s（稳态每步 13.7 s），折算 60 步约 14 分钟，加上编译与画图按 15 到 20 分钟估。对称路线的数是教程 README 记的约 18 分钟。内存是 1 GB 量级（探针跑过同一个模型，没有单独记峰值）。

**P5 的验收**

1. 新 CSV 的 `gaussian` 列与旧 CSV 相同。参照侧（单自旋 Gaussian 精确值）的代码没有动，这一列不该变；如果最后几位变了，说明运行环境里的依赖版本变了，要先查清楚。
2. t = 1 的三个 `mps` 值与探针的 1.709441 / 1.628769 / 0.773270 对上。这是「迁移有没有做对」的回归锚。
3. 教程 README 现在的说法「9 个 (t, s) 点全部满足 MPS = 2 × 参照，|Δ| ≤ 0.07」按新 CSV 逐点核对：成立就保留，不成立就按实测改写。探针只覆盖 t = 1 的三个点，|Δ| = 0.031 / 0.009 / 0.019，都在 0.07 内；t = 2、3 要跑了才知道。

**P5 不包括的**

- 零温脚本（K = 6，对称路线约 28 分钟）和 U 扫描脚本不重跑，现有 CSV 保留，README 里注明它们出自迁移前的对称后端。
- K = 20 的有限温对比不在这次范围里。迁移后它在读数上没有障碍了，但代价我没有数据；需要的话先在 K = 3 重跑之后用一次短跑估计，再定做不做。

工作量估计：P0 半小时，P1 两到三小时，P2 三到四小时，P3 两到三小时，P4 三到四小时（文档和教程占大头），合计一到两天；P5 另加 15 到 20 分钟。这是估计，没有实施过。

---

## 8. 探针实测

### 8.1 做法

探针脚本把 §4 的新代码先写在 `/tmp/fma_dm_probe/common.jl` 里，再调用包里现有的对称实现和测试里的稠密参照做三方对拍。环境是 `test/Manifest.toml` 的副本加 FMA（`/tmp/fma_dm_probe/env`）。全部单线程、`systemd-run --user` 16 GB 内存硬上限（抽查时占用 0.95 GB）。仓库没有任何改动。稠密参照的 helper 是从 `test/densitymatrix.jl` 原样抽的，没有重写。

### 8.2 MPO 与静态量

- 三个 dm 模型（SISBD K = 2 有限温、SIDBD K = 1+1、SISBD K = 1 真空），每个抽 1700 对荷守恒的基矢：对称 MPO 元、稠密 MPO 元、Kronecker 参照三者两两之差最大 4.4e-16；200 对荷不守恒的基矢上稠密 MPO 元精确为 0。
- 电流算符与占据算符：对称版与稠密版矩阵元之差为 0。
- ρ₀：`FMA.todense(rho0_state(x))` 与解析的交织矢量之差 ≤ 4.4e-16，与「Σ_j √w_j × 各分量稠密矢量」之差 ≤ 1.7e-16；Tr ρ₀ 与 1 之差 ≤ 1.0e-15；‖ρ₀‖² 与解析值之差 ≤ 8.9e-16。
- 稠密 MPO 渲染器在 TFD 链上（含配对通道，键维 14；三个模型各 1500 对）与被 G2 钉住的对称渲染器之差 ≤ 8.9e-16。

### 8.3 割熵

- K = 2 有限温、t = 0.4：`entanglement_entropy(bond = 2s)` 与稠密矢量按割 SVD 之差 1.1e-15。t = 0 时所有物理割的熵都是 0，符合预期（ρ₀ 是逐物理站的乘积，每个完整的 (row, col) 对落在割的一侧）。
- 教程模型（Γ = 0.1、K = 3、β = 10、U = εd = 0、δt = 0.05、D = 256、ϵ = 1e-13）：稠密路线 20 步用了 268 s，中键到达 256 的上限，Tr ρ = 1.00002417（第 5 步之后不再变）。t = 1 的三个割：直接 Schmidt 读数与稠密矢量读数 6 位有效数字相同，为 [1.709441, 1.628769, 0.773270]。与两倍 Gaussian 参照之差是 +0.031 / −0.009 / −0.019；现有 CSV（对称路线）是 +0.052 / −0.030 / −0.035。

### 8.4 Tr ρ 偏离 1 是第一步留下的固定偏移

逐步读数（阶段 H，δt = 0.02、ϵ = 1e-13）：

| 算例 | 第 0 步 | 第 1 步后 | 第 2 步后 | 之后 |
|---|---|---|---|---|
| K=2 有限温（9 扇区）对称 | 0 | 1.513e-4 | 1.513e-4 | 到第 20 步都是 1.513e-4 |
| 同上，稠密 | 8.9e-16 | 5.0e-9 | 4.5e-9 | 4.5e-9 |
| SIDBD（9 扇区）对称 | 0 | 1.520e-4 | 1.520e-4 | 1.520e-4 |
| 同上，稠密 | 6.7e-16 | 9.2e-6 | 9.2e-6 | 9.2e-6 |
| K=2 真空满杂质（1 扇区）对称 | 0 | 0 | 4.455e-5 | 4.455e-5 |
| 同上，稠密 | 0 | 3.3e-10 | 4.455e-5 | 4.455e-5 |
| K=3 真空（1 扇区）对称 | 0 | 1.3e-4 | 1.742e-4 | 1.742e-4 |
| 同上，稠密 | 0 | 7.3e-5 | 1.178e-4 | 1.178e-4 |

也就是说这个量不是逐步累积的截断漂移，而是从积态出发的头一两步留下的偏移（文档里叫 seeding drag），随后不再变。多扇区算例上稠密版小 16 倍（SIDBD）到 3 万倍（K = 2 有限温）；单扇区真空算例上两条路线相同（K = 2）或稠密版略小（K = 3）。随 δt：对称版每减半降约 4 倍（二阶），稠密版降 16 到 18 倍。

### 8.5 演化与格林函数

见 §6.3 的表。

### 8.6 耗时

每个数都是单次测量，机器共享。每个进程里的第一次调用含几十秒的编译时间，所以下面尽量用稳态的每步耗时。

| 模型与设置 | 对称版 | 稠密版 | 稠密版快多少 |
|---|---|---|---|
| 演化 SISBD K=2 有限温（9 扇区），δt = 0.02，键维 ≤ 64 | 4.5 s/步 | 0.49 s/步 | 9 倍 |
| 演化 SIDBD K=1+1（9 扇区），同设置 | 4.5 s/步 | 0.50 s/步 | 9 倍 |
| 格林函数 SIDBD K=1+1（9 扇区），20 步 × 2 条沟道 | 203.9 s | 20.0 s | 10 倍 |
| 演化 K=2 真空满杂质（1 扇区，键维 ≤ 27） | 0.94 s/步 | 0.26 s/步 | 3.6 倍 |
| 教程模型 K=3 有限温（16 扇区），键维顶到 D = 256 | 约 18 s/步（教程 README 记的 60 步 18 分钟，另一次运行） | 13.4 s/步 | 约 1.3 倍 |
| 演化 K=3 真空（1 扇区），ϵ = 1e-13，中键 96 对 143 | 2.0 s/步 | 7.0 s/步 | **慢 3.5 倍** |
| 同上，另一次配对测量 | 1.7 s/步 | 10.4 s/步（缓存直接吃 `MPOHamiltonian`） | **慢 6 倍** |
| 同上，ϵ = 1e-10，中键 90 对 93 | 1.55 s/步 | 2.9 s/步 | 慢 1.9 倍 |

- 多扇区模型上稠密版快，原因是每步一次扫掠而不是每个扇区一次。
- 单扇区、键维上百的模型上稠密版慢。同等 ϵ 下稠密态保留了更多 1e-13 到 1e-10 之间的极小 Schmidt 值（中键 143 对 96），代价按键维三次方放大。把 ϵ 放到 1e-10 后键维相当，每步耗时减半，精度落在同一个带内（Δn 1.13e-2 到 1.20e-2、ΔJ 4.84e-2 到 5.25e-2）。这也是 `dm_default_trunc()` 沿用 ϵ = 1e-10 的依据。
- 上表 K = 3 真空的三行都是不含编译时间的配对测量。另有一次测到对称版每步 5.7 秒，但那是该进程里的第一次调用，含编译时间，不可比。这些数都是单次测量，所以「慢 3 到 6 倍」只能当成量级看；能确定的是这一类模型上稠密版不更快。
- 给缓存传 `FMA.MPO(h)` 与直接传 `MPOHamiltonian` 的差别没有可靠测量（预先致密化后每步 5.1 到 7.3 秒，Schur 形式每步 10.4 秒，不在同一次配对里），不能下结论。代码上省掉的是每次矩阵–矢量乘里的重复致密化，照做，但不要指望它省时间。
- 局部 Krylov 容差对耗时没有影响：稠密版 tol 取 1e-6、1e-9、1e-12 耗时相同（98.0 / 98.7 / 48.0 / 48.0 s，前两个 ϵ = 1e-13、后两个 ϵ = 1e-10）。

### 8.7 三条被排除的解释

写下来是为了免得以后重走：

1. **对称版在 K = 1 真空上的 2.5e-4 不是 Krylov 容差造成的**。把 DMRG 的 `tolexp` 从 1e-8 收到 1e-10、1e-12，结果逐位相同（2.489e-4；K = 2 有限温的 ⟨n↑⟩ 也逐位相同）。
2. **SIDBD 格林函数的大误差不是「插入态重新规范」造成的**。插入后做不做 `rightorth!`，G^> 差 1e-15，G^< 差 5e-7 到 1.7e-6，而误差本身是 2e-2 到 6e-2。
3. **TFD 路线换稠密后端不会更准**。把同一套稠密原型搬到 TFD 链上（`scripts/exact_validation.jl` 的配置 B 和 D，δt = 0.02、D = 256、ϵ = 1e-10、t ≤ 0.4）：配置 D（跨费米海）两条路线与 ED 的误差都是 8.34e-3、彼此差 4.6e-6，占据都精确；配置 B（有限温）稠密版的 |Δgt| = 4.5e-3、|Δn| = 1.6e-3，对称版是 2.3e-3、5.1e-4，稠密版反而差。耗时上稠密版 16 s 对 267 s（9 扇区）。

### 8.8 初态键维的影响

同一个 K = 1 真空模型，只改初态对内键维：

| 初态 | ρ₀ 键维 | Δgt | Δlt | Δ⟨n↑⟩(0.3) |
|---|---|---|---|---|
| 每对固定 4 槽 | [4, 1, 4] | 9e-15 | 6e-15 | 0 |
| 只给非零权重开槽 | [1, 1, 1] | 2.4e-4 | 3e-15 | 9.5e-4 |

演化结束时两者的键维相同（[4, 10, 4]），差别出在最初几步「键维还小」的阶段里有没有预留方向。K = 2 真空满杂质上没有这个现象（t = 0.35 的占据误差固定 4 槽 2.0e-3、只开非零 8.2e-4，固定 4 槽反而略差；电流误差都是 4.1e-2）。另一个相关实测：K = 2 有限温从积态直接演化到 t = 1（δt = 0.05）误差 4.4e-3，先零填充到满键维再演化是 3.3e-15。

### 8.9 文件

```
/tmp/fma_dm_probe/
  env/                 临时环境（test/Manifest.toml 副本 + FMA）
  common.jl            §4 新代码的原型
  dense_helpers.jl     从 test/densitymatrix.jl 抽出的稠密参照
  stage_a.jl … stage_h.jl   各阶段；同名 .log 是输出（stage_a、stage_h 于 2026-12-10 重跑落盘）
```

`/tmp` 重启会丢。如果想留在仓库里，可以整体挪到 `debug/dm_dense_probe/`，这次没有动。

---

## 9. 风险与未定问题

### 9.1 风险

- **返回类型变了**。`rho0_state` / `pairing_state` 从 `SectorSumState` 变成 `FMA.CanonicalMPS`，访问 `.comps` / `.weights` / `.charges` 的外部代码会失效。已知受影响的是 §5.4 的三个教程脚本和 §5.5 的六个 debug 探针。
- **两套后端的数不会逐位相同**。占据类量的差别在 3e-3 以内。文档里凡是对称版的数都要换（§6.3）。
- **单扇区大键维模型更慢**（§8.6）。零温的两个教程属于这一类（键维上百时）。可调的只有 ϵ。
- **荷守恒不再是结构性质**。MPO 元素层面仍然精确守恒（§8.2），但截断没有荷结构保护。用 Tr ρ 偏离 1 做诊断；它在多扇区算例上是 1e-9 到 1e-5。
- **两个后端同名导出**。包内全部写 `FMA.`；测试与教程脚本里用 `import FiniteMPSAlgorithms as FMA`，不要 `using`。
- **FMA 不在 Missile 树里**。dev 路径是 `../../Meteor/FiniteMPSAlgorithms`。
- **教程目录有人在做**。`docs/tutorials/osee/` 本轮会话期间进了两个提交，迁移会改到那里的三个脚本，需要和那边的在途工作协调。

### 9.2 探针回答不了的问题

- K = 20 上的耗时与截断行为。探针最大只做到 K = 3、中键顶到 256。
- 给定精度下 D、ϵ 该取多少。需要 D 扫描，建议在迁移之后单独做。
- Tr ρ² 的守恒在截断下的漂移量（没有测）。

### 9.3 没有定论的观察

稠密 dm 路线在 K = 1 的几个量上精确到机器精度，而对称 dm 路线不精确；但在 K = 2 真空、K = 3 真空上两条路线误差相同；TFD 路线换稠密也不更准。我能确定的是这不是 Krylov 容差、不是插入态规范（§8.7），并且与初态键维预留的方向数有关（§8.8）。具体机制没有查清，计划里不依赖它。

---

## 10. 裁决（2026-12-10，十项全部按建议定）

| 项 | 裁决 | 落实位置 |
|---|---|---|
| D1 范围 | 只迁 dm 路线，TFD 路线保持对称后端 | §4 的改动全部只动 dm 路线；`states.jl` 不动 |
| D2 旧代码 | 删掉 dm 路线的对称实现（`_dm_diagonal_entries`、`_split_dm_state` 等），不留两套并存 | §5.1；测试里的对称基矢 `_dm_basis_mps` 换成稠密基矢（§5.2） |
| D3 初态键维 | 每个 (row, col) 对固定 4 槽，包括零权重，杂质对也一样 | §4.3 |
| D4 缺省截断 | 新增 `dm_default_trunc()`，数值与 `default_trunc()` 相同（D = 256、ϵ = 1e-10、add_back = 10），类型是 FMA 的；`default_trunc()` 留给 TFD 路线 | §4.4 |
| D5 `liouvillian_mpo` 的返回类型 | `FMA.MPOHamiltonian`，由 `evolve!` 和格林函数内部转成 `FMA.MPO` | §4.2、§4.4、§4.6 |
| D6 闸门口径 | 全部保持现有门限 | §6.1、§6.3 |
| D7 `debug/` 历史探针 | 六个文件原样保留，新增 `debug/README.md` 注明它们针对迁移前的对称 dm 路线 | §5.5、§7 的 P4 |
| D8 教程结果 | **迁移完成后重跑有限温 OSEE**（`produce_profiles.jl`）；零温与 U 扫描两个脚本只迁移到能跑，结果不重跑 | §5.4、§7 的 P5 |
| D9 提交方式 | 新分支 `dm-dense-backend`，从最新的 `revival-slim` 切出 | §7 的 P6 |
| D10 以后可选、不在本计划内 | 把满键维无损模式做成公开接口；两个自旋沟道的插入态并成一条演化；K = 20 的有限温 OSEE 对比 | — |

D3、D6 两条要知道的代价：固定 4 槽让 K = 1 真空精确到机器精度，但在 K = 2 真空满杂质上占据误差略大（t = 0.35 时 2.0e-3，只开非零权重是 8.2e-4；门限 5e-2）；门限不动，意味着 K = 1 真空格林函数的 3e-15 不会被测试钉住，只记在注释里。

---

## 11. 实施时会踩到的坑（探针里都踩过）

1. `FMA.MPOHamiltonian(::Vector{Any})` 是 `MethodError`，要 `Vector{FMA.SchurMPOTensor{T}}`。
2. `FMA.rightorth!` 与 `FMA.canonicalize` 都返回 `(ψ, err)`。
3. `FMA.entanglement_entropy(x; bond)` 的 `bond` 取 1 到 L−1，L 站链上最大的物理割是 `bond = 2K`。
4. 范数在 `scaling` 字段里：`copy`、`complex` 保留它；自己从 `data` 新建 `CanonicalMPS` 会丢掉它。
5. 稠密基矢的物理指标是 1 + n↑ + 2n↓，`_fock_order` 输出的是 1 + 2n↑ + n↓（§4.1）。
6. 顶层脚本里 `for` 循环内给全局变量赋值会落进软作用域（探针阶段 E 为此中断过一次）；脚本逻辑包进函数。
