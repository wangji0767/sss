# LGR-Club

[无染色上界研究交接](HANDOFF.md) 汇总当前入口、策略取舍、反例、实验数据和待研究问题。

A minimal, reproducible package for the LGR-Club exact maximum $k$-club solver
and learned reduction-policy training pipeline.

## Contents

```text
LGR-Club/
├── src/                 C++ solver source code
├── models/lgr-club/     released LGR learned reduction-policy model
├── scripts/             trace collection, model training, and evaluation
├── Makefile
└── requirements-training.txt
```

## Requirements

The solver requires Linux, `g++` with C++17 support (GCC 7+ recommended),
`make`, and an x86-64 CPU with AVX2, BMI1, BMI2, POPCNT, and LZCNT support.
It uses Linux procfs to monitor memory, so macOS and native Windows are
unsupported.

Training additionally requires Python 3.10+ and the packages listed in
`requirements-training.txt`:

```bash
python3 -m pip install -r requirements-training.txt
```

## Build and Solve

```bash
make
./build/bin/mkcb path/to/graph.txt -k 3 -time 3600
```

For the default `mkcb` binary, add `-pivot-bound` to check the include
branch before changing the search index. It pairs incompatible candidates in
the pivot's closed ball and tries to replace each pair with two disjoint
pairs. The option is off by default. See the [algorithm, proof and benchmark
results](research/pivot/README.md).

```bash
./build/bin/mkcb ../instance/DIMACS/football.txt -k 3 -pivot-bound -quiet
```

Use the released LGR learned reduction policy with:

```bash
./build/bin/mkcb path/to/graph.txt \
  -k 3 \
  -time 3600 \
  -reduction criticalq \
  -critical-model models/lgr-club/model.txt
```

Useful runtime options include `-reduction-time <seconds>`, `-mem <megabytes>`,
`-preprocess-only`, and `-quiet`.

The solver rejects unknown or incomplete options, unreadable or malformed
graph files, non-positive resource limits, and `k<2`. The released learned
model contains policies for `k=2,3,4`; learned-policy runs outside this range
are rejected.


### Minimal DROP lower bound

```bash
make clean-drop
./build/bin/layer1-runner ../instance/DIMACS/football.txt 3 layer1_peel_drop
make check-clean-drop
```

[Layer1PeelDrop.hpp](src/Layer1PeelDrop.hpp) runs Layer1, Cert-Peel,
exact lexicographic DROP peeling and one greedy pass in vertex ID order.
Use `auto result = layer1_peel_drop::solve(adj, k);` with a simple undirected
graph and zero-based vertex IDs. The final lower bound and original vertex
IDs are in `result.solution.bound` and `result.solution.club`. The pipeline
retains the Layer1 witness when peeling finds no improvement. The greedy
pass guarantees feasibility. A later insertion can make an earlier skipped
vertex eligible.

[CleanDrop.hpp](src/CleanDrop.hpp) provides the standalone peeling and
backfill stages. [Comparison with the swap variant](research/clean_drop/minimal.csv)
covers 172 instances.

### Build the new KDN after Layer1 and Cert-Peel

```bash
make layer1-kdn
./build/bin/layer1-runner ../instance/DIMACS/dolphins.txt 3 layer1_peel_kdn
make check-layer1-kdn
```

This experiment stops after indexing the residual induced graph. It does
not run DROP or branch-and-bound. Input files use one-based vertex IDs.
`LB` and `WITNESS` report the initial bound and witness size.
`REMAINING` counts survivors. `KDN_MS` includes compaction and Guard
initialization. `KDN_MIN` and `KDN_MAX` describe closed k-ball sizes
including the root. When Peel empties the graph, `KDN_BUILT=0` and the
original witness is optimal.

Use [Layer1PeelKDN.hpp](src/Layer1PeelKDN.hpp) for in-process access.
Pass a simple undirected adjacency list with zero-based IDs.

```cpp
auto r = layer1_peel_kdn::build(adj, k);
if (r.index) {
    for (int v = 0; v < r.peel.remaining; ++v) {
        int original = r.original_id[v];
        int ball = r.index->count(v);
        int last_layer = r.index->count(v, k);
        // Use the original ID, closed ball size and exact distance-k count.
    }
}
```

The original witness stays in `r.lower.witness` even when some of its
vertices are peeled. When the index exists, `r.local_id` maps original
IDs to compact IDs or -1 for deleted vertices. Check `r.peel.timed_out`
before treating an absent index as a solved instance. An optional call
to `r.index->run()` consumes the built index and returns a DROP core in
compact IDs. The full component and backfill wrapper in
[ExactDropKDN.hpp](src/ExactDropKDN.hpp) is separate.

### Exact search without a power graph

```bash
make no-power
./build/bin/mkcb-no-power ../instance/DIMACS/football.txt -k 3 -quiet
```

This separate target replaces coloring in global reduction and search with
a streaming distance bound. It drops the quadratic pair index and uses
on-demand BFS and batches of up to 64 sources. Root reduction checks
disjoint conflicts. Search also intersects the mandatory vertices’ reachability
masks and tests whether enough compatible candidates can still be selected.
Both stages use [mandatory path constraints](research/upper/relay.md) to
exclude pairs that would require incompatible intermediate vertices.
The default `make` target retains DSATUR. See [memory measurements and validation](research/upper/no_power.md).

The optional [conditional bound hierarchy](research/hierarchy/README.md)
optimizes over all first-choice orders for a fixed monotone child bound.
Use `-anchor-depth 1` with `mkcb-no-power` or `--no-power --anchor-depth 1`
with the sparse wrapper. Higher ranks can be much slower.

For large sparse graphs at k=2,3,4, start with CSR reduction. It checks
whether [one path supports both capacity bounds](research/sparse/METHOD.md).
The following
command runs the same coloring-free solver on any unsolved residual.

```bash
make sparse-no-power
python3 research/sparse/solve.py ../instance/DIMACS/football.txt -k 3 --no-power
```

### Additional lower bounds for k=5,6

The solver also supports exact search at `k=5,6` using `-reduction full`.
These values do **not** use the released learned policy, which is only
trained for `k=2,3,4`.

For `k=5`, the additional heuristic expands both endpoints of a sampled
edge to radius 2. For `k=6`, it expands sampled simple cycles of length
3, 4, or 5 to radius 2, alongside radius-3 vertex balls. The expanded
sets have induced diameter at most 5 and 6, respectively: each vertex
can reach a core vertex within two steps, and the core has diameter at
most 1 or 2. A final greedy insertion pass checks distances strictly
inside the proposed induced subgraph. Only certified feasible sets
update the lower bound, so the heuristic cannot invalidate exactness.
The bound is combined with the existing bound by taking their maximum.

The heuristic runs once after initial neighborhood construction and before
the main reductions. It uses a cooperative time budget of at most 1 second
and at most 5% of the configured solver time limit. It samples roots and
cores rather than enumerating all of them; stronger bounds or faster total
solving are not guaranteed. Disable it for a baseline comparison with:

```bash
./build/bin/mkcb path/to/graph.txt -k 5 -reduction full -large-k-lb-time 0
./build/bin/mkcb path/to/graph.txt -k 6 -reduction full -large-k-lb-time 1
```

`-large-k-lb-time <seconds>` sets the heuristic's nonnegative budget;
the 5% cap still applies. `LARGEKLB` reports the bound before and after,
the number of complete seeds, insertions, elapsed time, and budget status
in non-quiet runs. This is a separate feasible-solution heuristic; it does
not retrain or extrapolate the learned stopping policy.

Correctness checks (including exhaustive small-graph optima) can be run with:

```bash
g++ -std=c++17 -O2 tests/large_k_lower_bound_test.cpp -o /tmp/large_k_lb_test
/tmp/large_k_lb_test
python3 tests/check_large_k_solver.py
```

## Input Data Preparation

Place every training graph under one directory, such as `data/graphs/`.
The collector recursively processes every file in this directory. Each graph
must be either a DIMACS edge-list file (`p edge n m`, followed by `e u v`) or
a plain edge-list file whose first line is `n m`, followed by `m` pairs of
vertex IDs. Plain files may use either 0-based or 1-based IDs; duplicate edges
and self-loops are ignored.

To restrict training to specific graph--$k$ pairs, create a CSV file such as:

```csv
graph,k,time_seconds
graph-a.txt,2,3600
graph-a.txt,3,3600
graph-b.txt,4,1800
```

Here, `graph` is the file name beneath `data/graphs/`, and `time_seconds` is
optional. Without this CSV file, traces are collected for all graphs at
`k=2,3,4`.

## Train a Learned Policy

First build the solver, then collect complete full-reduction traces. The trace
interface is retained specifically for training; it is not required for normal
solver use.

```bash
make
python3 scripts/collect_full_traces.py \
  --graphs-root data/graphs \
  --out-dir training-data/full-traces \
  --time 3600 \
  --workers 8
```

Collection is resumable and writes `training-data/full-traces/manifest.csv`
plus one trace for each graph--$k$ pair. New manifests store portable relative
graph references and trace paths relative to the manifest. Generated artifacts
therefore do not record the user's home directory, even when command-line
inputs use absolute paths. Only rows marked `completed` with a final `END`
record are used for fitting. Training and evaluation also accept older
manifests whose trace paths can be resolved from the current directory or an
ancestor of the manifest directory.

Train a new LGR policy from these traces. The released model is supplied as the
baseline used during fitting:

```bash
python3 scripts/train_compact_q_policy_level.py \
  --manifest training-data/full-traces/manifest.csv \
  --baseline-model models/lgr-club/model.txt \
  --out-dir models/my-lgr-club \
  --reward log-retention \
  --seed 20260718 \
  --max-iterations 80 \
  --population-size 12 \
  --restarts 3
```

This creates `models/my-lgr-club/model.txt` and
`models/my-lgr-club/training_report.json`. The training script assigns each
graph to deterministic 70/15/15 train, validation, and test hash buckets;
actual sample counts do not necessarily equal these percentages exactly.
Model selection uses validation data only. For every `k` being trained, the
collected dataset must contain at least one usable trace in each of the three
splits; otherwise, training exits with an empty-split error. Generated reports
retain only artifact file names, not absolute model or manifest paths.

Evaluate the fitted policy directly on the collected traces:

```bash
python3 scripts/evaluate_model_on_traces.py \
  --manifest training-data/full-traces/manifest.csv \
  --model models/my-lgr-club/model.txt \
  --out-dir training-data/evaluation \
  --compact-csv
```

Finally, use `models/my-lgr-club/model.txt` with `-reduction criticalq` and
`-critical-model`, as shown in the solver command above.

## 低内存 KDN

全局规约、DROP 和退化排序默认使用 `batch`。分支定界搜索默认使用 [SearchIndex](src/SearchKDN.hpp)，独立使用 batch 更新。环境变量只切换全局索引。

| LGR_KDN | 删点更新策略 |
|---|---|
| `batch`（默认） | 每批最多 64 个起点，共享位并行 BFS，更新距离发生变化的点对 |
| `cone` | k=3 至 6 用父子距离双向界按需判定，其他 k 使用 batch |
| `bfs` | 对距被删点小于 k 的其他根逐个重算 BFS |
| `original` | 保留点对距离、父节点数量、分层链表与哈希表 |

```bash
make
build/bin/mkcb graph.txt -k 3 -time 60
LGR_KDN=original build/bin/mkcb graph.txt -k 3 -time 60
```

新增[方法证明、论文稿和消融实验](research/kdn/README.md)。配对实验中 cone 未稳定快于 batch，因此默认版本不变。

### 分支定界搜索

每个搜索根只维护局部图、分层计数和每对局部顶点 1 位的兼容关系。DSATUR 直接查询兼容位。整条递归路径共享最多 4n 条距离变更记录，单次删除放不下时，回退阶段重算这次删除的变更。具体不变量、空间开销和同口径对比见 [BnB 回滚方法与实验](research/kdn/bnb.md)。

```bash
make legacy-bnb
build/bin/mkcb-legacy-bnb graph.txt -k 3 -time 60
```

### 为何只需检查部分起点

Stage 1 只使用 k 跳邻居总数，退化排序额外使用一跳度，DROP 需要每层数量。轻量实现为每个顶点存储这些计数，按需枚举邻域，并缓存最近一次 BFS。删点前的枚举结果可直接用于删点。分批模式额外复用每点三个 64 位掩码和一个标记，不为每个可达点对分配对象。同层枚举顺序可能影响同优先级选择、启发式下界和搜索路径。

在无向简单图中，删除 x 前按距离分层，先从每个可达点的对应层减去 x。对剩余端点 a、b，设它们距 x 分别为 i、j，交换两端使 i ≤ j。旧距离满足

$$d_G(a,b)=\min\{d_{G-x}(a,b), i+j\}.$$

经过 x 的路径至少长 i+j，拼接两条最短路可得到长度 i+j 的游走。不经过 x 的最短路长度就是新距离。因此只需检查 i+j ≤ k 的点对，起点最多到第 ⌊k/2⌋ 层。

* 每批从同一层的最多 64 个起点同时传播。一个顶点上的第 b 位表示它在当前步数内可由第 b 个起点到达。先向外扩展 k−i 步，再逐步收缩计算范围。目标距 x 至多 k−i，第 t 步只需保留距 x 至多 (k−i)+(k−t) 的顶点。
* 在第 i+j 步仍未到达时，才从两端的旧层扣除该点对。随后第一次到达时加回新层。若到第 k 步仍未到达，就保持扣除。同层点对按队列顺序只处理一次。
* 第一层先记录哪些点到 x 的某个邻居的距离变长。只有这些点需要作为更外层的起点。若 a 到 b 的距离变长，取 x 到 b 的最短路上的第一跳 y。假如 a 到 y 的距离没有变长，接上 y 到 b 的原路径便能绕过 x，矛盾。
* 分批模式在压缩邻接表中移除指向 x 的边，原 Graph 保持不变，供 DROP 回插和后续重建使用。

### 验证和复现

```bash
make
g++ -O3 -std=c++17 tests/kdn_bfs.cpp -o build/bin/test_bfs
for mode in original bfs batch; do
  LGR_KDN=$mode build/bin/test_bfs
done
python3 tests/check_kdn_solver.py
python3 tests/check_large_k_solver.py
python3 tests/bench_kdn.py ../instance/DIMACS
```

无参数的 `test_bfs` 在 120 张随机图和 14 个分批边界用例上逐次删除顶点，以独立 BFS 核对分层、距离、邻域、活跃边数等。覆盖 k=1 到 6，以及层宽 63、64、65、129。带参数时，输入图路径和 k，或顶点数、k、千分制连边概率，以固定随机顺序删除全部顶点，输出校验和。

```bash
for args in "3000 2 4" "3000 3 4" "1000 4 12" "../instance/DIMACS/email.txt 4" "../instance/DIMACS/polblogs.txt 4"; do
  for mode in original batch; do
    LGR_KDN=$mode /usr/bin/time -f "%M KiB %e s" build/bin/test_bfs $args
  done
done
```

独立测试关闭内部预剪枝和资源检查。下表为本机单次测量，含读图或生成图、初始化和逐点删除，所有对照校验和一致。峰值为进程 RSS。

| 输入 | 原版 KiB | batch KiB | 原版秒 | batch 秒 |
|---|---:|---:|---:|---:|
| 3000 2 4 | 27740 | 3164 | 0.17 | 0.03 |
| 3000 3 4 | 214116 | 4144 | 1.73 | 0.10 |
| 1000 4 12 | 47160 | 3160 | 0.68 | 0.08 |
| email k=4 | 65616 | 3152 | 0.56 | 0.05 |
| polblogs k=4 | 91228 | 4152 | 1.58 | 0.16 |

完整求解器测试见 [bench_kdn.py](tests/bench_kdn.py)。原版在每次更新单根时读取系统内存统计，batch 在初始化和删点过程中定期检查。完整求解时间也受 DSATUR、搜索顺序和其他模块影响。分批传播仍可能在大球和大量起点同时出现时耗时。

[九组完整求解记录](tests/kdn_results.csv)来自替换 BnB 前的本机单次运行，均正常结束且两版答案一致。前七组在规约后没有剩余顶点，football 的两组继续执行分支搜索。另在 `../instance/139/realworld_graphs/graphs/col/` 下用 k=3、128 MiB 测试，原版均在申请内存时返回 mem_out。batch 在 ca-HepPh 上用 5.65 CPU 秒、27820 KiB 得到 2268，在 ca-CondMat 上用 67.45 CPU 秒、33564 KiB 得到 830。后者 30 秒预算不足，延长为 80 秒后完成，其中全局规约约 60.78 秒。

### DROP lower-bound experiments

[Method, proof and reproduction](research/drop_quality/README.md) and
[measurements](research/drop_quality/RESULTS.md) cover alternative centers,
single-blocker exchanges and joint insertion. Build with `make drop-quality`
and run sanitizers with `make check-drop-quality`. The optional C++ entry
`club_improve::solve_after_peel(adj, k)` uses Layer1 and Cert-Peel first.
