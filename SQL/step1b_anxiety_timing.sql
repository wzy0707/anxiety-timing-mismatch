-- ============================================================================
-- step1b_anxiety_timing.sql
-- 目的：把焦虑暴露按“基线时刻(index ICU 入住)是否可知”重新打标签，
--       消除“用 index ICU 之后再入院时才首次编码的焦虑”造成的时间倒置/信息泄漏。
--
-- 已确认事实（主队列 v_ana_advanced_nsclc, n=1146）：
--   anxiety_any(ever, 旧暴露)=270，其中
--     baseline(进ICU时/之前已编码)=216  <- 时间干净，建议作为【主暴露】
--     future (仅进ICU之后住院才编码)=54 <- 基线不可知，归入非暴露(主分析)或剔除(敏感性)
--
-- 依赖：已跑过主脚本，存在 ana_lc_analysis(1738) 与视图 v_ana_advanced_nsclc(1146)。
-- 用法：在 pgAdmin 逐段选中执行。
-- ============================================================================


-- ============================================================================
-- 【段 1】建焦虑时间标签表（subject 级，一人一行）
--   anxiety_baseline=1 : 最早焦虑诊断所在住院的入院时间 <= 首次ICU入住时间
--                        （含既往住院 + 同次 index 住院；ICD按住院汇总，同次住院视为基线）
--   anxiety_futureonly=1: 旧 anxiety_any=1，但最早焦虑诊断在首次ICU之后（未来信息）
-- 注：broad 编码已覆盖 strict（F41% 覆盖 F410-F419；3000% 覆盖 30000-30009），
--     且 home 药/note 当前全为 0，故无需另加来源（no_broad_match 自检=0 已证实）。
-- ============================================================================
DROP TABLE IF EXISTS ana_lc_anxiety_timing;
CREATE TABLE ana_lc_anxiety_timing AS
WITH ax AS (
  SELECT d.subject_id, min(a.admittime) AS first_ax
  FROM mimiciv_hosp.diagnoses_icd d
  JOIN mimiciv_hosp.admissions a ON a.hadm_id = d.hadm_id
  WHERE (d.icd_version = 10 AND (trim(d.icd_code) LIKE 'F40%' OR trim(d.icd_code) LIKE 'F41%'
           OR trim(d.icd_code) IN ('F430','F4322','F4323')))
     OR (d.icd_version = 9  AND (trim(d.icd_code) LIKE '3000%' OR trim(d.icd_code) LIKE '3002%'
           OR trim(d.icd_code) IN ('3083','30924','30928')))
  GROUP BY d.subject_id
)
SELECT al.subject_id,
       CASE WHEN ax.first_ax IS NOT NULL AND ax.first_ax <= al.icu_intime THEN 1 ELSE 0 END AS anxiety_baseline,
       CASE WHEN al.anxiety_any = 1 AND (ax.first_ax IS NULL OR ax.first_ax > al.icu_intime)
            THEN 1 ELSE 0 END AS anxiety_futureonly
FROM ana_lc_analysis al
LEFT JOIN ax ON ax.subject_id = al.subject_id;


-- ============================================================================
-- 【段 2】自检计数（预期见注释；对不上就发我）
-- ============================================================================
-- 2a. 全肺癌队列(1738)：旧ever 422 = baseline 340 + futureonly 82
SELECT '全肺癌1738' AS scope,
       sum(al.anxiety_any)  AS ever_n,
       sum(t.anxiety_baseline)    AS baseline_n,
       sum(t.anxiety_futureonly)  AS futureonly_n
FROM ana_lc_analysis al
JOIN ana_lc_anxiety_timing t ON t.subject_id = al.subject_id;

-- 2b. 主队列(1146)：旧ever 270 = baseline 216 + futureonly 54
SELECT '主队列1146' AS scope,
       sum(v.anxiety_any)  AS ever_n,
       sum(t.anxiety_baseline)    AS baseline_n,
       sum(t.anxiety_futureonly)  AS futureonly_n
FROM v_ana_advanced_nsclc v
JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id;


-- ============================================================================
-- 【段 3】重跑 ML 前先看【粗关联】是否还在（存活出院者30天再入院）
--   主分析口径：暴露=anxiety_baseline；非暴露(0)里含54名 futureonly（基线时不可知）
-- ============================================================================
-- 3a. 粗率
SELECT t.anxiety_baseline AS anxiety_baseline,
       count(*)                          AS n,
       sum(v.out_readmit_30d)            AS readmit_n,
       round(100.0*avg(v.out_readmit_30d),1) AS readmit_pct
FROM v_ana_advanced_nsclc v
JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id
WHERE v.out_hosp_death = 0
GROUP BY t.anxiety_baseline
ORDER BY t.anxiety_baseline;

-- 3b. 粗 OR（2x2）：a=焦虑&再入院 b=焦虑&未再入院 c=非焦虑&再入院 d=非焦虑&未再入院
WITH d AS (
  SELECT t.anxiety_baseline AS ax, v.out_readmit_30d AS y
  FROM v_ana_advanced_nsclc v
  JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id
  WHERE v.out_hosp_death = 0
)
SELECT
  sum(CASE WHEN ax=1 AND y=1 THEN 1 ELSE 0 END) AS a,
  sum(CASE WHEN ax=1 AND y=0 THEN 1 ELSE 0 END) AS b,
  sum(CASE WHEN ax=0 AND y=1 THEN 1 ELSE 0 END) AS c,
  sum(CASE WHEN ax=0 AND y=0 THEN 1 ELSE 0 END) AS d,
  round( (sum(CASE WHEN ax=1 AND y=1 THEN 1 ELSE 0 END)
        * sum(CASE WHEN ax=0 AND y=0 THEN 1 ELSE 0 END))::numeric
       / NULLIF(sum(CASE WHEN ax=1 AND y=0 THEN 1 ELSE 0 END)
              * sum(CASE WHEN ax=0 AND y=1 THEN 1 ELSE 0 END),0), 3) AS crude_or_baseline
FROM d;

-- 3c.（可选敏感性）剔除54名 futureonly 后，baseline vs 明确无焦虑 的粗 OR
WITH d AS (
  SELECT t.anxiety_baseline AS ax, v.out_readmit_30d AS y
  FROM v_ana_advanced_nsclc v
  JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id
  WHERE v.out_hosp_death = 0 AND t.anxiety_futureonly = 0
)
SELECT
  round( (sum(CASE WHEN ax=1 AND y=1 THEN 1 ELSE 0 END)
        * sum(CASE WHEN ax=0 AND y=0 THEN 1 ELSE 0 END))::numeric
       / NULLIF(sum(CASE WHEN ax=1 AND y=0 THEN 1 ELSE 0 END)
              * sum(CASE WHEN ax=0 AND y=1 THEN 1 ELSE 0 END),0), 3) AS crude_or_excl_future
FROM d;


-- ============================================================================
-- 【段 4】如何并入你的建模导出(step5)与 ML
-- 1) 在 step5 的最终 SELECT 里：
--      LEFT JOIN ana_lc_anxiety_timing t ON t.subject_id = v.subject_id
--    并在列清单中增加 t.anxiety_baseline（可同时保留 anxiety_any 做敏感性）。
-- 2) 重新导出 CSV 后，ML 中把暴露列由 anxiety_any 换成 anxiety_baseline，其余不变：
--      - 主分析：暴露=anxiety_baseline（存活出院者30天再入院，逻辑回归/你的ML流程照原样）
--      - 敏感性1：暴露=anxiety_any(ever)，证明结论不依赖时间口径
--      - 敏感性2：剔除 anxiety_futureonly=1 后重算
-- 3) 判读（把新的调整OR/CI/p发我核对）：
--      OR 仍>1 且 CI下限>1(p<0.05) → 结论稳健、可发表，主分析用 baseline 最严谨
--      OR>1 但 CI跨1(p>=0.05)      → 方向在但不再显著，如实报告并讨论编码时间性
--      OR≈1 或反转                 → 原关联主要由信息泄漏驱动，需放弃强因果/危险因素主张
-- ============================================================================
