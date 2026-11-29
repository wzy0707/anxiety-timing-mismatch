-- ============================================================================
-- step5b_model_export_baseline.sql
-- 在 step5 基础上加入【时间干净的焦虑暴露】，用于修正信息泄漏后的主分析。
--   主暴露 X ：anxiety_baseline（进index ICU时/之前已编码焦虑，n=216）
--   敏感性1 ：anxiety_any（旧 ever 版，n=270）——证明结论不依赖时间口径
--   敏感性2 ：剔除 anxiety_futureonly=1（n=54）后，用 anxiety_baseline 重算
--   结局 Y  ：30天再入院(存活出院者,主)；28/90天死亡(全队列,阴性对照)
--   队列    ：v_ana_advanced_nsclc（n=1146）；协变量与 step5 完全相同（16个）
-- 依赖：先跑过 step1b_anxiety_timing.sql（已建 ana_lc_anxiety_timing）。
-- 用法：运行 5.2，结果区点下载图标，导出为 model_data_baseline.csv。
-- ============================================================================

-- 5b.1 导出前确认（应：model_n=1146，ever=270，baseline=216，futureonly=54）
SELECT count(*)                                AS model_n,
       sum(v.anxiety_any)                      AS ever_n,
       sum(t.anxiety_baseline)                 AS baseline_n,
       sum(t.anxiety_futureonly)               AS futureonly_n
FROM v_ana_advanced_nsclc v
JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id;

-- 5b.2 建模宽表（直接导出此结果为 model_data_baseline.csv）
SELECT v.subject_id,
  -- 暴露（三个版本：主分析用 baseline，另两个做敏感性）
  t.anxiety_baseline,      -- ★主暴露：时间干净（基线可知）
  v.anxiety_any,           -- 敏感性1：旧 ever 版
  t.anxiety_futureonly,    -- 敏感性2：=1 者在“剔除未来者”分析中排除
  -- 结局
  v.out_mort_28d, v.out_mort_90d, v.out_mort_1y, v.out_hosp_death, v.out_readmit_30d,
  -- 人口学（2）
  v.age_at_icu,
  (v.gender = 'M')::int AS male,
  -- 基础/共病（6）
  v.charlson,
  v.dx_depression, v.dx_copd, v.dx_ckd, v.dx_hf, v.dx_diabetes,
  -- 肿瘤负荷/治疗目标（3）
  v.dx_met_brain, v.dx_met_liver, v.dx_palliative,
  -- 首日严重度/器官支持（5）
  v.sofa, v.gcs,
  v.idx_invasive_vent, v.idx_vasopressor, v.idx_rrt
FROM v_ana_advanced_nsclc v
JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id
ORDER BY v.subject_id;

-- 5b.3 导出后缺失核查（应：n=1146；baseline=216；28d=359；90d=549）
SELECT
  count(*) AS n,
  count(v.sofa) AS sofa_n, count(v.gcs) AS gcs_n, count(v.charlson) AS charlson_n,
  sum(t.anxiety_baseline) AS baseline_n,
  sum(v.out_mort_28d) AS mort28_n, sum(v.out_mort_90d) AS mort90_n,
  sum(CASE WHEN v.out_hosp_death=0 THEN 1 ELSE 0 END) AS survivors_n   -- 应=893
FROM v_ana_advanced_nsclc v
JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id;

/*
================================================================================
【ML 重算清单】（你自己的代码；其余流程与之前完全一致，只换暴露列/样本）
主分析（Primary）：
  - 样本：out_hosp_death=0 的存活出院者（n=893）
  - 暴露：anxiety_baseline（替代 anxiety_any）
  - 结局：out_readmit_30d；协变量：原来那 16 个一字不改
  - 输出：调整 OR(95%CI)/p、AUC、校准；连续变量仍按SD标准化
敏感性分析（Sensitivity）：
  S1 暴露换成 anxiety_any（旧ever），同样本同协变量 -> 与主分析对比
  S2 样本剔除 anxiety_futureonly=1，暴露用 anxiety_baseline -> 重算
  S3（可选）精简14项协变量 + anxiety_baseline
阴性对照（不变）：全队列 n=1146，结局 28d/90d 死亡，暴露 anxiety_baseline，预期 OR≈1
================================================================================
*/
