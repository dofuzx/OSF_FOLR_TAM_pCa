# 01_R_scripts — R Analysis Scripts

## Purpose
Reproducible analysis scripts (.R). All scripts start with `source("00_setup.R")` and run in numbered order.

##  Contents
- `00_setup.R`              数据准备、列名归一化、`d_primary`、`fit_l1()`
- `L1_meta_analysis.R`      主分析（随机效应 Meta，REML + HK）
- `L2_L3_pooled_effects.R`  二分类（OR/RR）与连续结局（Hedges' g）合并
- `L4_direction_sign_test.R`方向投票计数与精确符号检验
- `Effect_modification.R`   元回归与亚组分析
- `Publication_bias_*.R`    漏斗图与 Egger 检验
- `Sensitivity_analyses.R`  八项预设敏感性分析
- `Three_branch_decision.R` 三分支结论规则

