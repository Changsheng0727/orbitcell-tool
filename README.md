# OrbitCell 本地工具

给 OrbitCell 云端接口套的本地网页界面：输入基因、化合物或细胞因子，
看预测的基因表达变化图和全表，也能批量筛选。

![单次预测](screenshot.png)

![批量筛选](screenshot-batch.png)

## 运行

先从 [OrbitCell 仓库](https://github.com/lanbai212/OrbitCell) 下载 SDK wheel 并安装，
在 https://api.orbitcell.cn/apply 申请免费学术 key，然后：

```bash
pip install orbitcell-*.whl
export ORBITCELL_API_KEY=<your_api_key>
python app.py
```

打开 http://localhost:8765 。key 只在服务端读取，不会发到浏览器。

## 功能

- 单次预测：选 preset（jurkat / k562 / hepg2 / rpe1 / pbmc）、扰动类型
  （CRISPRi 敲低、CRISPRa 激活、化合物名称或 SMILES、细胞因子）、
  目标和时长（6 / 24 / 72 小时）。
- 结果：viability 分数、上下调各 15 个基因的条形图、
  全面板 delta 表（可搜索、点表头排序）、CSV 下载。
- 批量筛选：一行一个目标，逐个运行，汇总表含 viability、
  最强上调/下调基因和 delta L2，可下载 CSV。单次最多 50 个。
- 界面：preset 药丸选择、扰动类型分段控件、时长滑杆、单次/批量页签，
  结果条形图和数字带入场动画，加载时有骨架屏，操作有 toast 提示。
  全部手写、无外部 CDN，单文件自包含。

示例输入：基因 `MYC`；化合物 `dexamethasone`；
细胞因子 `IFN-beta`（`IFN-alpha` 不被接受，用 `IFNA2`）。

## 注意

- 只支持人类细胞。preset 是小面板：jurkat/k562/hepg2/rpe1 各 2000 基因，
  pbmc 1324 基因，不是全转录组。
- viability 是相对分数，0.5 为中性基线，不是绝对存活率。
- 预测适合做探索和排优先级，结论需要自己再验证。

## 验证

`verify/` 里是我拿公开 Perturb-seq 数据对 OrbitCell 预测做的验证：

- [article.md](verify/article.md)：评测文章
- [summary.md](verify/summary.md)：方法、数据出处和结果汇总
- [replogle_metrics.csv](verify/replogle_metrics.csv) /
  [dixit_metrics.csv](verify/dixit_metrics.csv)：逐扰动指标
- `pseudobulk.py` / `predict.py` / `metrics.py`：处理和计算代码

结论：Replogle 2022 K562 CRISPRi 30 个扰动，预测与实测 delta 的
Pearson 相关中位 0.761（top-100 基因 0.925）；Dixit 2016 中位 0.873。
方向和量级可信，但这些经典数据集模型大概率训过，泛化成绩仍待
用未见数据验证。


## License

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](https://github.com/the-shop/mitnc/blob/main/LICENSE)

This project is licensed under the MIT + NO CLAUDE License (MITNC-1.0). See [LICENSE](LICENSE) for details.

