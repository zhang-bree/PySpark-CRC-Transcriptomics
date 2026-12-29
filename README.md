# 基于 PySpark 的结直肠癌转录组分型与预后模型评价

研究考察两个问题。四个队列共同差异基因形成的表达分组对抽样和实验批次有多敏感？基因模型在留出患者中的预后区分能力能否超过年龄与分期模型？

[14 项结果与取值说明](results/key_metrics.tsv) · [数据来源](docs/data.md)

## 快速核对论文结果

在仓库根目录运行 `python scripts/check_results.py`。只使用 Python 标准库，无需联网、安装 R 或下载患者数据。该命令核对 14 项汇总值的舍入、基因名单和结果文件校验值，不会重新拟合模型。

[共同基因名单](results/common_genes/common_all.tsv) · [聚类稳定性图](figures/H2_K_stability.svg) · [板号校正前后分组一致性图](figures/batch_cluster_concordance.svg)

## 主要结果

- R 与 PySpark 得到相同的 202 个同向差异基因，其中 49 个上调、153 个下调。
- 624 份原发肿瘤分为三个表达亚群。子抽样 ARI 中位数为 0.938，板号校正前后的 ARI 为 0.422，说明分组对技术因素敏感。
- TCGA 中有 590 人具备可用生存资料。采用 [Chen 等公开的系数](https://doi.org/10.1016/j.gene.2019.01.001)计算九基因固定评分，五年 KM 法 AUC 为 0.742。
- 五折评价在每个训练折重新估计系数。年龄和分期模型与九基因 Cox 模型的五年平均 IPCW AUC 分别为 0.753 和 0.683。固定评分与五折评价使用不同样本划分、系数和估计方法。
- GSE39582 中 556 人进入探索性总生存评价，LASSO-Cox 五年 IPCW AUC 为 0.598。随访起点的可比性尚未完全确认。

## 分析流程

数据获取及质控 → limma / edgeR 差异分析与 Spark SQL 整合 → 功能注释及关联网络 → 固定评分和生存分析 → MLlib 聚类 → 批次敏感性、模型比较及跨平台评价。网络排名由 NetworkX 计算，Cytoscape 用于可视化。

## 运行与验证

历史运行环境为 Windows、PowerShell 7.6.9、Python 3.12.10、PySpark 4.0.2、JDK 17 和 R 4.5.2。汇总表的来源列记录分析时的本地相对路径。原始矩阵、病例级文件及历史审核包不随仓库分发。

### 环境与最小验证

在仓库根目录，安装 Python 3.12、R 4.5、JDK 17 和 PowerShell 7。以下命令采用已激活的虚拟环境或 PATH 上的解释器。Windows 也可以用附加参数 -Python、-Rscript、-JavaHome、-RLibrary 指向独立安装。

```powershell
python -m venv .venv
& ./.venv/Scripts/Activate.ps1
python -m pip install -r env/requirements-python.txt
Rscript --vanilla scripts/install-r.R (Get-Location).Path
./run.ps1 -Mode Environment
./run.ps1 -Mode Smoke
```

安装脚本默认使用 `env/R-library`。上面的入口将优先采用显式指定的库或环境配置，其次查找该项目库。

Smoke 在 results/replication/synthetic_intersection 生成合成四队列输入，运行原有 R 和 PySpark 交集代码，并校验映射与方向。重复测试请使用另一空白副本。预期上调和下调各 1，双方差集均为空；日志位于 logs/synthetic_intersection.json。另行运行 `./run.ps1 -Mode Real -Stage 4 -CheckOnly` 检查输入。尚未生成前序数据时，缺输入检查应退出并列出路径，不自动下载或启动建模。Spark 需要允许本机 Java 回环连接。

### 真实分析与历史核验

按阶段 1 至 6 在独立工作副本执行 `./run.ps1 -Mode Real -Stage N`。阶段三须另选缓存或联网，参见[复现与缓存说明](docs/reproduction.md)。`-CheckOnly` 只核对最小输入并建立运行目录。可选历史归档校验使用 `./run.ps1 -Mode History -Archive <本地归档>`。已通过 Windows 环境检查及合成数据测试。未在全新环境中从零安装全部依赖或用真实数据重跑全部六个阶段。

## 署名与许可

作者为 [zhang-bree](https://github.com/zhang-bree)。本项目自有代码采用 [MIT 许可证](LICENSE)。许可范围不包括论文、数据集、分析结果、图表、第三方软件及外部服务内容。
