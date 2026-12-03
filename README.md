# FactorSSL — Monte Carlo simulation (repackaged)

独立的 R 数值仿真项目，适用于 *High-Dimensional Semi-Supervised Classification under Informative Label Missingness* 第5节。仅使用 base R + parallel + tools，R >= 3.6。无需真实数据或历史结果。核心估计器 `R/core_model.R`、`R/optimizer.R`、`R/load_all.R` 从提供的 FactorSSL.zip 原样复制；`ORIGINAL_ESTIMATOR_SHA256.txt` 可用于校验。其余文件为新编写的仿真基础设施。

## 1. 快速运行（建议先试跑）

12-worker 版本：默认 12 个 PSOCK workers，启动前设置 BLAS/OpenMP 线程环境变量为1。若之前已使用旧版运行，因运行脚本哈希改变，新版请使用新的 `SIM_OUT`（旧 checkpoint 不会自动混入）。核心估计器及32组科学配置不变。

解压到新目录，用 RStudio 打开项目目录，重启 R session。工作目录须包含 `RUN_SIMULATION.R`。例如：

```r
setwd("C:/Users/yourname/Desktop/FactorSSL_Simulation")
source("tests/check_simulation.R") # 数学、梯度、接口和汇总自检
Sys.setenv(SIM_PROFILE="pilot", SIM_B="4", SIM_CORES="12", SIM_MAXIT="4000",
           SIM_OUT="results/pilot", SIM_IDS="")
source("RUN_SIMULATION.R")
```

试跑包括 C04、C07、S01（MCAR），每组4次，共12个配对重复、最多36次拟合，可测试12个 workers。检查 `fit_diagnostics.csv` 和 `run_status.txt`，再正式运行。

### 原论文 9 组，增加至 1,000 次（建议正文）

```r
Sys.setenv(SIM_PROFILE="core", SIM_B="1000", SIM_CORES="12", SIM_MAXIT="4000",
           SIM_OUT="results/core", SIM_IDS="")
source("RUN_SIMULATION.R")
source("PLOT_RESULTS.R")
```

### 扩展实验：全部32组

```r
Sys.setenv(SIM_PROFILE="extended", SIM_B="500", SIM_CORES="12", SIM_MAXIT="4000",
           SIM_OUT="results/extended", SIM_IDS="")
source("RUN_SIMULATION.R")
```

或只选某些组合（不受 profile 筛选限制）：

```r
Sys.setenv(SIM_PROFILE="extended", SIM_IDS="C06,S01,S02,S03,S04",
           SIM_B="500", SIM_CORES="12", SIM_OUT="results/slope")
source("RUN_SIMULATION.R")
```

命令行同样支持，例如 macOS/Linux：`SIM_PROFILE=core SIM_B=1000 SIM_CORES=12 Rscript RUN_SIMULATION.R`。Windows PowerShell 可先设置 `$env:SIM_PROFILE='core'` 等，再执行 `Rscript RUN_SIMULATION.R`。默认 profile=core、B=1000、workers=12、maxit=4000；extended 默认 B=500，pilot 默认 B=4。直接执行 `source("RUN_SIMULATION.R")`（未设置覆盖环境变量时）即按默认设置运行。若待执行任务少于12个，只启动所需数量；机器信息同时记录请求与实际 worker 数，运行历史记录实际数量。每100个待运行任务批次完成后刷新报表（`SIM_REPORT_EVERY` 可调小，但频繁全量汇总增加开销）。每个重复立即保存 checkpoint，不必等整批。

## 2. 配置和实验设计

所有设定保存在 `config/scenarios.csv`（可编辑，或使用 `SIM_CONFIG` 指向另一 CSV）。`k_true` 和 `k_fit` 分别为生成及拟合因子维数。`delta` 是 Mahalanobis distance **不是平方**；`gamma` 是目标总体缺失概率；`xi1` 为缺失机制斜率。ID 格式为一个大写字母加2–3位数字，不能重复。相同 ID 的科学设定不应改变后合并结果；改设定需新输出目录。n,p,k 为整数；p<=5000（原始残差网格限制），k_fit<min(n,p)，k_true<p。当前实现仅二分类、等先验。

| Study | 配置 | 设置（其余以 CSV 为准） |
|---|---|---|
| core | C01–C09 | 原论文 Table 1，n=200, p=100/300/500/800, k=2/3/5, delta=1.5/2.5, gamma=.3/.5, xi1=3 |
| separation | D01–D04 | p=100, delta=1/2/3/4，结合 C03,C04 |
| missing_rate | M01–M02 | p=100, gamma=.1/.7，结合 C02,C04 |
| slope | S01–S04 | p=500, xi1=0/1/2/5，结合 C06 (xi1=3) |
| sample_size | N01–N03 | p=500, n=100/400/800，结合 C06 |
| dimension | P01–P02 | p=1000/2000，结合 C04–C07 |
| factor_rank | K01–K02 | p=500, k=1/8，结合 C08,C06,C09 |
| rank_misspec | R01–R02 | p=500, k_true=3, k_fit=2/5，结合 C06 |
| interaction | I01–I04 | p=500, delta=1.5/2.5/3.5 与 gamma=.3/.7 的选定组合 |

32 组并非全因子设计。扩展含不同机制强度（MCAR是 xi1=0 的特殊情形）、更高维度、错设维数和较高缺失率；这些是敏感性分析，不预设 Full 优于 CC。建议正文保留9组＋slope；其他实验用于补充材料。先以 50–100 次试运行预设配置，确定统一预算后再正式汇报 500 或 1000 次，避免按结果方向选择配置或随机种子。相同配置内可增 B，既有重复保留；core 和 extended 若使用不同目录会独立重新拟合重叠配置，但使用同样的随机数据（默认 base seed）。默认正式 core 为 **9,000 个数据集/配对重复，最多27,000次拟合**；extended 16,000 个配对重复，最多48,000次拟合。

### 数据生成与精确风险

- 每个重复独立生成载荷空间：标准正态矩阵 QR 正交化，奇异值 2.5*0.8^(h-1)。Psi 是从 [0.5,1.5] 上5000点网格不放回抽样；mu=0；Z 独立按等先验抽样。潜在均值方向取随机单位向量，缩放到 delta^2 = delta_latent' K delta_latent；潜在均值为正负一半。论文未指定载荷基、方向、是否每次重抽及随机种子；这些是新包的明确选择，不宣称逐种子复现旧表。
- 二分类真实 log posterior odds 在类1下服从 N(delta^2/2,delta^2)，类2为镜像；entropy 是其偶函数。用一维数值积分和求根校准 xi0，使总体 E(q(Y))=gamma（标准正态积分截断 ±10，忽略的尾部质量约 1.5e-23）。不是把每个样本缺失比例强制为 gamma；随后独立 Bernoulli mask。xi1=0 时直接 qlogis(gamma)。生成 xi0 不受拟合边界约束，配置表会输出校准值。
- 对每个重复仅生成一次数据和 mask。CC 用全部标签；IG 与 Full 用完全相同的部分标签和全部特征；共同使用训练均值、SD 标准化特征。若有零方差坐标则删除，记录实际维数。所有方法使用同一 k_fit。CC 是 fully labelled benchmark，不是 complete-case。
- 预测只用 P(Z|Y)。将拟合线性判别式反变换至原始坐标，按真模型解析积分得到条件分类误差（无需测试样本、无需 p×p 协方差）。Bayes risk = Phi(-delta/2)。使用配对重复的平均 excess risk 之比 RE=(mean(CC)-Bayes)/(mean(A)-Bayes)，非逐次 RE 的平均；MCSE 使用配对 delta method，点态近似95%区间。另报风险 MCSE、Full-CC 和 Full-IG 配对差、胜/平/负次数。

## 3. 参数估计与计算

三种方法均基于相同的 Gaussian factor model，采用分类信息引导的初始化（classification-informed initialization），结合类间均值差异和类内残差变异构建初始因子载荷空间。CC 使用完整标签独立初始化；IG 和 Full 使用部分标签及全部特征。

- **CC：** 基于完整标签进行因子模型初始化和 EM 更新，随后计算相应观测数据对数似然的解析梯度，迭代更新模型参数。
- **IG：** 在有标签样本上进行5次 EM 初始化更新，再利用全部训练特征进行5次半监督 EM 更新；随后计算忽略缺失机制的观测数据对数似然及其解析梯度，迭代更新模型参数。
- **Full：** 以已收敛的 IG 估计为初始值，根据后验类别概率的归一化熵和标签缺失指示变量初始化缺失机制参数。随后计算完整观测数据对数似然及其解析梯度，在参数约束下迭代更新类别模型和缺失机制参数。

似然和梯度计算均利用低秩因子结构、对角残差协方差以及低维矩阵运算，避免直接求逆 p×p 协方差矩阵。迭代拟合的数值设置由运行脚本及核心估计器控制，相关诊断随实验结果保存。

## 4. 输出、失败与计算时间

| 文件 | 内容 |
|---|---|
| `scenarios_used.csv` | 实际设定及校准 xi0 |
| `replicate_results.csv` | 所有计划 ID/rep，含 PENDING/INCOMPLETE/COMPLETE；各风险、Bayes、实际 gamma、标签数、耗时 |
| `fit_diagnostics.csv` | 每次最新尝试的三方法状态、候选风险、梯度、似然、xi、预算、实际评估次数、错误与耗时 |
| `summary_risk_RE.csv` | 每配置三方法平均风险、风险 MCSE、excess risk、RE 及 paired MCSE/CI |
| `paired_comparisons.csv` | Full−CC、Full−IG 配对差及 MCSE/CI、胜负次数 |
| `summary_time.csv` | 同一完整配对样本上的平均、SD、中位数、90分位端到端耗时；Full 增量时间；成功与阻断数量 |
| `optimizer_attempts.csv` | 最新重复中的各迭代批次诊断 |
| `retry_history.csv` | 所有重试（包括失败）的时间、状态、预算、运行批次ID |
| `total_worker_cost.csv` | 按配置累计 worker elapsed time（含失败/重试），不是并行墙钟时间 |
| `run_history.csv` | 完成的每次运行调用墙钟时间（含并行调度和报表；不含前置校准与最终写表） |
| `run_metadata/`, `machine_info.txt`, `session_info.txt` | 运行批次机器、CPU（如系统提供）、R、BLAS、workers、线程环境 |
| `checkpoints/` | 每个配置/重复/尝试独立 RDS，原子写入，不含完整拟合参数 |

Full 的 `mean_total_s` = IG 初始化及迭代拟合 + Full 缺失机制初始化及迭代拟合的实际 elapsed time，即逐重复 IG 与 Full elapsed_s 相加；`mean_increment_s` 是 IG 已有时 Full 的新增成本。CC、IG 总时间为各自初始化及迭代拟合。拟合 wrapper 的计时包含调用和少量捕获开销，不含 DGP、标准化或风险评估；rep_wall_s 则包括这些。并行 worker elapsed 相加不是整批 wall-clock。不得把 Full 增量时间直接与 CC 完整耗时当作同口径。建议固定硬件、线程数、workers 汇报均值±SD/中位数；多个运行批次的硬件不同则不要直接合并时间，可按 run_id 筛选。线程环境变量在 PSOCK 启动前设置为1，但已启动的 RStudio 主进程 BLAS 是否遵从不能保证；正式 runtime benchmark 建议新 Rscript 进程且记录硬件，或单 worker 复核。

**失败处理：** 不重抽失败的数据，不挑选 Full 胜出的种子。只有三方法均收敛且风险有效的配对重复进入正文统计；若存在不完整重复，报表标记 `all_complete=FALSE`，RE 是临时完整配对子样本估计，可能有选择偏差，不能当作全部 B 的无偏估计。未收敛但风险可计算的候选值仅供诊断。IG失败时 Full 阻断（沿用 ZIP 的流程）。检查原因，使用相同数据和增加预算重试；若仍无法完成，明确报告失败率及敏感性分析，不隐藏。高缺失率下某类没有观测标签亦可能失败。

## 5. 续跑与绘图

中断后用相同输出路径、相同科学配置和 R 版本再次运行。COMPLETE 跳过；INCOMPLETE 在相同数据上从头拟合，不替换种子。可以增大 B 或 maxit，也可调整 workers；其他设置与代码哈希会校验，改变时用新目录。增加 maxit 只重试失败重复，不重算之前已完成者。历史重试保留。若需要统一迭代预算比较时间，使用新目录重新完整运行。不可同时写同一输出目录；异常退出可能留 `.running_lock`，确认无进程运行后才删除。`REPORT_ONLY.R` 可依据 checkpoint 重建报表（用保存的 B 或指定 SIM_B）；运行结束后 `PLOT_RESULTS.R` 输出 core RE 图（点态95%区间，未完成配置空心点）与运行时间图。没有结果时不伪造图表。

## 6. 验证与局限

本交付环境没有 R/Rscript，故无法执行 R 自检、正式拟合、并行/恢复端到端测试，也没有生成新的模拟结果或运行时间。已核对核心 API、参数及文件哈希；数学公式可独立数值验证，提供 `tests/check_simulation.R` 供实际 R 环境运行。该测试含总体 gamma 校准、Bayes risk、dense-vs-lowrank 判别式、标准化反变换、Full 解析梯度有限差分、paired MCSE 和小规模拟合/checkpoint 汇总检查。短预算 smoke fit 不要求收敛。正式运行前请先完成自检和 pilot，并检查非收敛比例。真实数据程序、数据及原历史结果未打包；此项目专门用于 Monte Carlo。
