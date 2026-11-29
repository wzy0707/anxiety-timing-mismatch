-- ============================================================================
-- 第 5 段：主设计 A 建模数据导出
--   暴露 X：anxiety_any（焦虑，0/1，编码确诊；当前 home/note 为空，等价于编码组）
--   结局 Y：out_mort_28d（主）、out_mort_90d（次）；其余为次要/敏感性结局
--   队列  ：v_ana_advanced_nsclc（晚期非小细胞肺癌，n=1146）
--   协变量：16 个（近乎零缺失、无暴露后/中介变量、无严重共线）
--   EPV   ：28d 死亡 359 事件 / 17 项(含暴露) ≈ 21；90d 549 / 17 ≈ 32，充足
-- 用法  ：在 pgAdmin 里运行，结果区点下载图标(Export/保存)导出为 model_data.csv
-- ============================================================================

-- 5.1 导出前确认队列行数（应为 1146）
SELECT count(*) AS model_n FROM v_ana_advanced_nsclc;

-- 5.2 建模宽表（直接导出此结果为 CSV）
SELECT subject_id,
  -- 暴露
  anxiety_any,
  -- 结局
  out_mort_28d, out_mort_90d, out_mort_1y, out_hosp_death, out_readmit_30d,
  -- 人口学（2）
  age_at_icu,
  (gender = 'M')::int AS male,
  -- 基础/共病（6）：抑郁必调（焦虑最主要共病混杂）
  charlson,
  dx_depression, dx_copd, dx_ckd, dx_hf, dx_diabetes,
  -- 肿瘤负荷/治疗目标（3，均为既往 subject 级诊断，时间界相对安全）
  dx_met_brain, dx_met_liver, dx_palliative,
  -- 首日严重度（5）：SOFA 与 SAPSII/OASIS 共线，主模型只用 SOFA
  sofa, gcs,
  idx_invasive_vent, idx_vasopressor, idx_rrt
FROM v_ana_advanced_nsclc
ORDER BY subject_id;

-- 5.3 导出后缺失快速核查（连续变量允许极少数 NULL，进 Python 后中位数插补）
SELECT
  count(*) AS n,
  count(sofa) AS sofa_n, count(gcs) AS gcs_n, count(charlson) AS charlson_n,
  sum(anxiety_any) AS anxiety_n,
  sum(out_mort_28d) AS mort28_n, sum(out_mort_90d) AS mort90_n
FROM v_ana_advanced_nsclc;

/*
================================================================================
【不纳入主模型的变量与原因】（写进论文方法学/敏感性分析）
- sapsii / oasis：与 sofa 严重共线，三选一，主模型用 SOFA；敏感性分析用 SAPSII 替换。
- lactate / albumin / pao2fio2ratio 等：首日缺失 50–66%，且其信息已被 SOFA 器官分量
  涵盖；扩展模型再加（中位数插补 + 缺失指示符）。
- idx_opioid / idx_benzo_nonmidaz / idx_midazolam / idx_steroid：多为 ICU 内、暴露后
  或终末期/谵妄的用药，属于暴露后/中介变量，纳入会引入过度调整偏倚，主模型排除。
- idx_palliative / idx_dnr：index 住院内时间界不清、可能位于终末期因果链下游；
  主模型改用既往 dx_palliative；DNR 留作敏感性分析。
- ever_egfr_tki / ever_chemo 等 ever_*：时间窗可能包含 index 之后，存在结局泄露；
  需重写为"index 前既往治疗"后再用，主模型暂不纳入。
- home_* ：v1.x 无 medrecon，全为 0，不可用（待 note 的 Home Medications NLP 补）。
- dx_met_bone/node/pleura/lung：与脑/肝转移相关，为控制维度主模型只保留预后最强的
  脑、肝转移；扩展模型可用"转移部位计数"替代。
- idx_noninv_vent / idx_hfnc：事件较稀疏（约 3%/6%），主模型不放，扩展模型可并入
  "呼吸支持强度"有序变量。
================================================================================
*/
