# PhytoFlow 0.7.0a3 · 从已有结果到共表达网络

在「基因组与联合分析」中选择专题。默认示例为合成数据。请先选「用我的数据」，上传 UTF-8 TSV 或 CSV。大表只预览前五行，分析和导出使用全部行。切换页面保留当前会话草稿，退出前下载结果。上一个版本的[格式说明](RESEARCH_v0.7.0a2_zh.md)仍适用于五个专题，下列更新优先。

## 哪些数据可以直接转入

| 来源 | 操作 | 结果与核对点 |
|---|---|---|
| 进化项目 | 在泛基因组页读取当前项目 | 传递全部物种的观测拷贝数和外类群。核对内群后再计算。不会应用树视图筛选或传入推测祖先状态 |
| M1 已完成的任务 | 多处理比较 → 查找任务 | 读取结果目录的 counts_matrix.tsv 与 sample_groups.json。核对共同对照。新比较用本地 Python 调节 t 检验，和原任务可能采用不同方法 |
| M2 已完成的任务 | 多物种家族 → 批量鉴定与已有任务 | 合并同一家族的成员表。一个参考版本一个标签，两个版本可以属于同一物种 |
| 多处理比较与家族 | 计算两页后，在多处理页选一个比较及可选家族参考，送入基因证据 | 用全部实际检验的基因与比较计算全局 BH 后再取指定比较，保留未检验基因。零匹配阻断，部分匹配提示。精确 ID 仍需核对参考、注释与异构体 |
| 多处理比较 | 计数与分组 → WGCNA | 转入原始计数和分组，保留全量基因。避免按差异显著性预筛网络。少于 15 个样本无法拟合 |
| 五个专题 | 计算后在「继续分析」中选择绘图工坊 | 分别绘制 Nx、泛与核心期望曲线、成员数、差异基因数和权重最高的至多 60 条无向边。建网结果可另送模块与性状热图 |
| WGCNA | 送入下方网络筛选 | 指定模块和阈值，导出 Gephi 节点及边。不能在截断后恢复低于原始门槛的边。需要完整度数时查看拟合包的 nodes.tsv |

单次请求含 JSON 转义最多 24 MiB。多处理比较和拟合支持至多 15 万行基因、400 万个单元格及 200 个样本。多处理另限 50 万个基因与比较组合。请勿拆分同一检验集合后只拼接显著行。大项目建议在服务器按完整研究设计计算，再导入结果。

## 在桌面或服务器拟合

1. 打开共表达网络的「从表达矩阵拟合 WGCNA」。软件未捆绑 R 或 R 包。请在所选环境安装 R、WGCNA、dynamicTreeCut 和 matrixStats。可在 R 会话中用 `library(WGCNA)` 检查依赖。选择本机时要让桌面进程的 PATH 可找到 Rscript。Windows 另支持默认 WSL 发行版的 /usr/bin/Rscript，工作目录必须可挂载。检测到启动程序并不保证依赖已安装。
2. 矩阵第一列是唯一基因 ID，后面为样本。选择原始非负整数计数，或已经过适当归一化和变换的连续对数表达。性状表必须含 sample，样本集合与矩阵完全一致。一行一个独立样本。可选 condition 将自动创建指示变量。其余列需为有变异的数值性状。fastq_1 和 fastq_2 不参与建模。空缺、重复 ID、零文库会被拦截。目标性状用于 GS，默认是第一个数值性状或第一个有效组名。
3. 设置高变基因上限、最小模块大小和合并高度。可直接「开始建网」，或「导出 R 计算包」后在独立目录解压，运行 `Rscript --vanilla fit.R`。桌面每次限一项且最长 15 分钟。服务器计算完成后把 fit/nodes.tsv 和 fit/edges.tsv 导入网络页。计算包包含输入及其校验值，外发前检查路径字段和再分发权限。
4. 先核对样本聚类和软阈值表。未自动移除异常样本。应结合样本信息决定是否重做。确认模块及性状后再开展候选筛选。退出或开始新拟合前下载全套 ZIP。

## 如何读结果

- 计数模式按全库计算 CPM，保留至少 20% 样本达到 1 CPM 的基因，再取 log₂(CPM+1)。两种模式都按变异度选择非常量基因。单块最多 3,500 个。检查 filter.tsv 了解各基因去向。
- 使用 WGCNA 的 goodSamplesGenes、pickSoftThreshold、有符号 Pearson 邻接及有符号 TOM。按 1−TOM 平均连接聚类，动态切树，按模块特征基因合并。membership.tsv 给出切树和合并后的分配。灰色代表未分配。
- 自动选择同时达到指定 R²、负斜率和平均连接度至少 1 的首个 β。若无达标候选，按样本数 15–19、20–29、30–39、40 及以上分别回退到 18、16、14、12。exploratory_fallback 表示拟合判据未通过。手动指定 β 也需自行核对。
- associations.tsv 包含所有非灰模块与性状的 Pearson 相关、双侧 Student 检验与全表 BH。GS 为基因与目标性状的相关，另作基因层 BH。MM 为基因与所属模块特征基因的相关。候选要求非灰且 |GS|、|MM| 均严格超过设定阈值。相关与候选均不能证明调控或因果。批次、时间、品系、重复测量等因素需要专门设计。
- TOM 仅保留正值且达到阈值的无向边。默认优先给每个有达标连接的基因保留最强边，再按全局权重补齐。若上限小于优先边并集，仍会截断。可切换为只按全局权重排序。nodes.tsv 同时记录 passing_degree 和 exported_degree。网络筛选页的度数还受二次门槛和模块子集影响。
- 计算包记录输入、参数、脚本、版本和 R 会话。WGCNA 的[软阈值说明](https://search.r-project.org/CRAN/refmans/WGCNA/html/pickSoftThreshold.html)和[TOM 说明](https://rdrr.io/cran/WGCNA/man/TOMsimilarityFromExpr.html)给出函数细节。不同环境和数学库的浮点结果可能有差异。

### English quick start

Open Genome and integrated analyses → Co-expression → Fit WGCNA. Supply a gene-by-sample count or normalized log matrix and a matching sample table with sample, optional condition, and numeric traits. Select local Rscript or Windows WSL. Alternatively export the kit and run `Rscript --vanilla fit.R` with WGCNA, dynamicTreeCut and matrixStats installed. Review sample QC, fallback flags and edge truncation before interpretation. Archives include user inputs. Check data permissions before sharing.
