---
name: hsolve
description: 用 hsolve 求大型稀疏 Hermitian（实对称或复厄密）矩阵的特征值，并说清楚结果是否被证明一个不漏。Use for large sparse symmetric/Hermitian eigenvalue problems A x = lambda x or A x = lambda B x given as files (.npz, .npy, .mtx), e.g. resonance frequencies, modes, energy levels, buckling, curl-curl operators, interior eigenvalues near a shift, or all eigenvalues in an interval, and whenever somebody asks whether eigenvalues were missed. Not for non-Hermitian matrices.
---

# 用 hsolve 求特征值

hsolve 求解 A x = λ x 或 A x = λ B x，A、B 是稀疏的 Hermitian 矩阵。B 正定（或没有 B）时，它用计数证明
窗口内的特征值一个不漏。`eigsh` 之类的迭代法做不到这一点：它可能漏掉重特征值而没有任何提示。

## 什么时候用，什么时候不用

| 情况 | 做法 |
|---|---|
| 稀疏、Hermitian、阶数从几千到上百万，要若干个或一个区间内全部的特征值 | 用 hsolve |
| 需要说明「没有漏」 | 用 hsolve；阶数在约 3000 以下时，稠密求解（`scipy.linalg.eigh`）得到全部特征值，也可以 |
| 矩阵不是 Hermitian（损耗、PML、复对称） | 不用 hsolve。用 `scipy.sparse.linalg.eigs`，并说明完备性没有证明 |
| 要全部特征值，或矩阵是稠密的 | 稠密求解 |

## 步骤

有 MCP 时直接调用工具；没有时用命令行，参数相同：

```bash
python3 <hsolve 目录>/python/hsolve/mcp_server.py --root . call inspect_matrix '{"A": "A.npz", "B": "B.npz"}'
python3 <hsolve 目录>/python/hsolve/mcp_server.py --root . call solve '{"A": "A.npz", "B": "B.npz", "sigma": 0.5, "k": 10}'
```

1. **先看矩阵**：`inspect_matrix`。看是否 Hermitian、是否只存了一个三角、B 是否正定、有没有很大的零空间或罚项、
   特征值的范围。文件缺失、阶数不符、与描述矛盾时停下来问，不要用猜的矩阵代替（例如把缺的 B 当作单位阵）。
2. **选目标**，见下表，然后 `solve`。
3. **照 `answer` 说结果**。`completeness` 决定能说什么，见「能说什么」。
4. 不是 `proved` 时看 `not_proved` 与 `next`，按建议再试；仍不行就如实说明。

矩阵只以文件名传递，文件必须在服务器的 `--root` 目录里。答案里只列前 50 个特征值，全部在结果目录的
`eigenvalues.npy`，特征向量在 `eigenvectors.npy`（每列一个）。

## 选目标

| 问题这样说 | 目标 |
|---|---|
| 「某个频率、能量附近的几个」 | `sigma` 与 `k` |
| 「某个范围内全部」「有几个」 | `interval: [LO, HI]`，个数不用事先知道 |
| 「最低的几个」「基态」 | `smallest`（代数最小，负的排在前面） |
| 「绝对值最小的」 | `sigma: 0` 与 `k` |
| 「全部负特征值」「是否稳定」「小于 X 的全部」 | `interval: [null, 0]`、`interval: [null, X]`，`null` 表示这一端不限 |
| 「大于 X 的全部」 | `interval: [X, null]` |

- **σ 的单位**是矩阵特征值的单位，不是频率。λ = k0² 时用 `frequency_ghz` 与 `length_unit`（网格的长度单位）换算；
  λ = ω² 时自己算 (2πf)²。不知道长度单位就问，单位错了会得到另一个频段的特征值，而且同样「被证明」。
- **不限的一端**：`solve` 会自己逐步增加个数，直到越过另一端，个数不用事先知道。不要自己猜一个下界：猜高了，答案对
  那个区间仍是「已证明」，却漏掉更低的。只有 `inspect_matrix` 的 `all_eigenvalues_lie_in` 是可靠的界，
  `smallest_eigenvalue_at_most` 不是下界。不限的一端里特征值极多（成千上万）时会超时，这时再用两端有限的区间分段求。
- **零模**：curl-curl 算子有很大的零空间（约三分之一），通常不是物理解。设 `zero_filter_tol: 1e-8` 去掉它们，
  并说明去掉了多少个。不设时，σ = 0 与 `smallest` 只会得到零。
- **重特征值**：`remarks` 说 k 切断了一组重特征值时，按 `next` 里的 k 再解一次，或说明只列了其中几个。`remarks` 说
  σ 另一侧可能有同样近的特征值时也一样。
- **罚项（大数法）**：最好把被约束的行和列删掉再解。罚项很大时，这些工具不把 σ 附近的「最近 k 个」叫作已证明。
- **单位悬殊**（例如位移与转角混用 SI 单位）：小特征值会算不准，`remarks` 与 `eigenvalue_errors` 会说明。A 正定时同样把两个文件对调，
  要 `largest`：最小的 λ 就是最大的 μ，精度高得多。
- **B 不定**：只能用 `sigma` 与 `k`，没有证明。A 正定时把两个文件对调，解 B x = μ A x，λ = 1/μ，就可以证明：
  同号的 [LO, HI] 对应 μ 的 [1/HI, 1/LO]。

## 能说什么

| `completeness` | 可以说 | 不可以说 |
|---|---|---|
| `proved` | 列出的就是所问的全部，按重数计，一个不漏（由 hsolve 的计数证明） | 物理模型或网格是对的 |
| `probable` | 几乎肯定没有漏；连同 `failure_probability` 里的概率（不超过 1e-6）一起说 | 「已证明」 |
| `conditional` | 如果 B 正定，则没有漏；报告里没有 B 正定的证明（旧版本的报告） | 省掉这个前提 |
| `window_only` | `window` 之内的个数是对的，但没有完整回答所问的目标 | 目标已达到 |
| `not_proved` | 列出的每一个都是（近似）特征值；可能有漏的 | 「全部」「最近的 k 个」「没有别的」 |

- `error` 出现时没有结果，不要给出任何数值。
- `A`、`B`、`finished` 写明答案说的是哪些矩阵文件、何时求完；转告结果时说出矩阵。`remarks` 说文件在求解之后改过时，答案只对
  当时的矩阵成立，要按现在的文件再解。命令行的结果目录不记录矩阵（`not recorded`），不要替它猜。
- `ties_within` 出现时，没列出的特征值可能比列出的最后一个更近（更小、更大），但差不到这个数。它不超过到 σ 距离的千分之一；
  σ 恰在列出的特征值上，或目标是 `smallest`、`largest` 时，它来自数值的误差。要完全分清，按 `remarks` 或 `next` 里的 k 再解。
- `remarks` 写明实际解的问题与所问的不同之处（去掉零模、取 Hermitian 部分、区间放宽），要一并转告。
- `eigenvalue_errors` 是每个特征值的误差界，比所要的精度大时不要当作准确值。名字带 `_estimate` 时它是估计，没有证明；
  没有这一项时，后向误差很小不等于数值很准。
- 命令行得到的结果：用 `explain_report` 时把目标写上。它只证明那次求解的窗口能回答的，答不了就按目标再解。
- `check_certificate` 用 `check_claim` 检查只能发现文件损坏，不是证明；用 `hscheck`（目前没有公开）通过才是独立的证明。

## 被拒绝之后

| `error` | 做什么 |
|---|---|
| `not_hermitian` | 不要取对称部分硬解。先弄清原因：装配错误就要正确的文件；确有损耗就换非 Hermitian 的求解器 |
| `unsupported` | 多半是 B 不定而要了区间或两端：见上面「B 不定」 |
| `singular` | σ 落在一大群相等的特征值里：设 `zero_filter_tol` 或移动 σ |
| `out_of_memory_budget` | 增大 `memory_budget_gb`，或 `precision: "auto"`，或换内存大的机器 |
| `time_limit` | 增大 `time_limit_s`；有零空间时先设 `zero_filter_tol` |
| `io`、`invalid_input`、`refused` | 按提示改参数或文件；目录之外的文件请用户用另一个 `--root` 启动。「files of two runs」：目录里的结果不是那次求解写的，不要用，再解一次 |

不要用 `certificate: "off"` 换速度后仍说「全部」。不要为了得到「proved」而改掉所问的目标；改了就要说明。
