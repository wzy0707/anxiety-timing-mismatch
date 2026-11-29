/* =============================================================================
   12 定稿宽表 + 评审补提取·一键全量重建脚本（修订版）
      MIMIC-IV v3.0，PostgreSQL
   -----------------------------------------------------------------------------
   本文件 = 原 11 号脚本全部内容，并落实代码审查后的修订（改动处均以【修订】标出）：
     【修订1·必须】§11.1.C 补结局列：直接给出时序一致队列(n≈1096)内 future(≈45)
                   的院内/28/90 天死亡数，验证“假保护”是否独立于晚登记转移(P1)。
     【修订2·必须】主宽表 tmp_analysis 增加白内障/OA/BPH 的患者级 ever 标志 +
                   与焦虑同构的四分类，使 P4 的“良性病进同一 naive 回归”可在 R 落地。
     【修订3】P12 时间锚双口径：焦虑首次表同时给 admittime/dischtime，宽表带出，
                   并新增 §11.7 两口径四分类对照。
     【修订4】§11.1 增加转移登记 t0 前/中/后 三层分层(§11.1.A2)。
   ★ 用法：在 mimiciv 数据库【新开 Query Editor】，本文件【全部选中】F5 一次跑完；
     临时表都在同会话按序建立，断线只需重跑（幂等）。
   跑完：① 末尾把每个 SELECT 的结果集按清单截图发回（均为聚合，无 ID 明细）；
        ② 在【同一标签页】SELECT * FROM tmp_analysis; 导出 analysis_cohort.csv
          （含 subject_id，仅限本机，遵守 PhysioNet DUA，勿外发/勿上传）。
============================================================================= */


/* ========================= 1. 队列 tmp_cohort（n=1356）========================= */
DROP TABLE IF EXISTS tmp_cohort;
CREATE TEMP TABLE tmp_cohort AS
WITH first_icu AS (
    SELECT subject_id, hadm_id, stay_id, intime, outtime,
           ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY intime, stay_id) AS rn
    FROM mimiciv_icu.icustays
),
fi AS (SELECT * FROM first_icu WHERE rn = 1),
dx AS (
    SELECT subject_id,
       MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C34%')
                 OR (icd_version=9  AND icd_code LIKE '162%') THEN 1 ELSE 0 END) AS has_lung,
       MAX(CASE WHEN icd_version=10 AND (icd_code LIKE 'C77%' OR icd_code LIKE 'C78%' OR icd_code LIKE 'C79%')
                 THEN 1 ELSE 0 END) AS has_met10_broad,
       MAX(CASE WHEN icd_version=9  AND (icd_code LIKE '196%' OR icd_code LIKE '197%' OR icd_code LIKE '198%' OR icd_code LIKE '199%')
                 THEN 1 ELSE 0 END) AS has_met9_broad
    FROM mimiciv_hosp.diagnoses_icd GROUP BY subject_id
)
SELECT fi.subject_id, fi.hadm_id AS idx_hadm, fi.stay_id AS idx_stay,
       fi.intime AS idx_intime, fi.outtime AS idx_outtime,
       a.admittime AS idx_admit, a.dischtime AS idx_disch, a.deathtime AS idx_deathtime,
       a.hospital_expire_flag, a.discharge_location,
       p.gender, p.anchor_age, p.anchor_year_group, p.dod
FROM fi
JOIN mimiciv_hosp.admissions a ON fi.hadm_id=a.hadm_id AND fi.subject_id=a.subject_id
JOIN mimiciv_hosp.patients   p ON fi.subject_id=p.subject_id
JOIN dx ON dx.subject_id=fi.subject_id
WHERE p.anchor_age >= 18
  AND dx.has_lung=1
  AND (dx.has_met10_broad=1 OR dx.has_met9_broad=1);


/* ============ 2. 焦虑（宽/窄）、抑郁（ICD 已去点；【修订3】带 dischtime）======= */
DROP TABLE IF EXISTS tmp_ax;
CREATE TEMP TABLE tmp_ax AS
WITH ax0 AS (
    SELECT DISTINCT d.subject_id, d.hadm_id, a.admittime, a.dischtime
    FROM mimiciv_hosp.diagnoses_icd d
    JOIN mimiciv_hosp.admissions a ON d.hadm_id=a.hadm_id
    WHERE (d.icd_version=10 AND (d.icd_code LIKE 'F40%' OR d.icd_code LIKE 'F41%'
              OR d.icd_code IN ('F430','F4322','F4323')))
       OR (d.icd_version=9  AND (d.icd_code LIKE '3000%' OR d.icd_code LIKE '3002%'
              OR d.icd_code IN ('3083','30924','30928')))
),
r AS (SELECT *, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY admittime, hadm_id) rn FROM ax0)
SELECT subject_id, hadm_id AS first_ax_hadm, admittime AS first_ax_admit,
       dischtime AS first_ax_disch
FROM r WHERE rn=1;

DROP TABLE IF EXISTS tmp_ax_narrow;
CREATE TEMP TABLE tmp_ax_narrow AS
WITH ax0 AS (
    SELECT DISTINCT d.subject_id, d.hadm_id, a.admittime, a.dischtime
    FROM mimiciv_hosp.diagnoses_icd d
    JOIN mimiciv_hosp.admissions a ON d.hadm_id=a.hadm_id
    WHERE (d.icd_version=10 AND (d.icd_code LIKE 'F40%' OR d.icd_code LIKE 'F41%'))
       OR (d.icd_version=9  AND (d.icd_code LIKE '3000%' OR d.icd_code LIKE '3002%'))
),
r AS (SELECT *, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY admittime, hadm_id) rn FROM ax0)
SELECT subject_id, hadm_id AS first_ax_hadm, admittime AS first_ax_admit,
       dischtime AS first_ax_disch
FROM r WHERE rn=1;

DROP TABLE IF EXISTS tmp_dep;
CREATE TEMP TABLE tmp_dep AS
WITH d0 AS (
    SELECT DISTINCT d.subject_id, d.hadm_id, a.admittime
    FROM mimiciv_hosp.diagnoses_icd d
    JOIN mimiciv_hosp.admissions a ON d.hadm_id=a.hadm_id
    WHERE (d.icd_version=10 AND (d.icd_code LIKE 'F32%' OR d.icd_code LIKE 'F33%' OR d.icd_code='F341'))
       OR (d.icd_version=9  AND (d.icd_code LIKE '2962%' OR d.icd_code LIKE '2963%'
              OR d.icd_code LIKE '3004%' OR d.icd_code LIKE '311%'))
),
r AS (SELECT *, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY admittime, hadm_id) rn FROM d0)
SELECT subject_id, hadm_id AS first_dep_hadm, admittime AS first_dep_admit FROM r WHERE rn=1;
-- 注：抑郁 dep_baseline 用 <=idx_intime（含 index 住院），与焦虑四分类不同构，仅作调整/描述。


/* ===================== 3. 转移部位 / 合并症 / 姑息（去点）===================== */
DROP TABLE IF EXISTS tmp_mets;
CREATE TEMP TABLE tmp_mets AS
SELECT subject_id,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C793%') OR (icd_version=9 AND icd_code LIKE '1983%') THEN 1 ELSE 0 END) AS mets_brain,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C787%') OR (icd_version=9 AND icd_code LIKE '1977%') THEN 1 ELSE 0 END) AS mets_liver,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C795%') OR (icd_version=9 AND icd_code LIKE '1985%') THEN 1 ELSE 0 END) AS mets_bone,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C780%') OR (icd_version=9 AND icd_code LIKE '1970%') THEN 1 ELSE 0 END) AS mets_lung,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C782%') OR (icd_version=9 AND icd_code LIKE '1972%') THEN 1 ELSE 0 END) AS mets_pleura,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'C77%')  OR (icd_version=9 AND icd_code LIKE '196%')  THEN 1 ELSE 0 END) AS mets_node
FROM mimiciv_hosp.diagnoses_icd GROUP BY subject_id;

DROP TABLE IF EXISTS tmp_comorb;
CREATE TEMP TABLE tmp_comorb AS
SELECT subject_id,
  MAX(CASE WHEN (icd_version=10 AND (icd_code LIKE 'J43%' OR icd_code LIKE 'J44%'))
            OR (icd_version=9 AND (icd_code LIKE '490%' OR icd_code LIKE '491%'
                 OR icd_code LIKE '492%' OR icd_code LIKE '496%'))
           THEN 1 ELSE 0 END) AS copd,
  MAX(CASE WHEN (icd_version=10 AND (icd_code LIKE 'E10%' OR icd_code LIKE 'E11%'))
            OR (icd_version=9 AND (icd_code LIKE '250%')) THEN 1 ELSE 0 END) AS diabetes,
  MAX(CASE WHEN (icd_version=10 AND icd_code LIKE 'I50%') OR (icd_version=9 AND icd_code LIKE '428%')
           THEN 1 ELSE 0 END) AS hf,
  MAX(CASE WHEN (icd_version=10 AND (icd_code LIKE 'K70%' OR icd_code LIKE 'K71%' OR icd_code LIKE 'K72%'
                 OR icd_code LIKE 'K73%' OR icd_code LIKE 'K74%' OR icd_code LIKE 'K76%'))
            OR (icd_version=9 AND icd_code LIKE '571%') THEN 1 ELSE 0 END) AS liver_dis,
  MAX(CASE WHEN (icd_version=10 AND (icd_code LIKE 'N18%' OR icd_code LIKE 'N19%'))
            OR (icd_version=9 AND icd_code LIKE '585%') THEN 1 ELSE 0 END) AS renal_dis,
  MAX(CASE WHEN (icd_version=10 AND (icd_code LIKE 'F00%' OR icd_code LIKE 'F01%' OR icd_code LIKE 'F02%'
                 OR icd_code LIKE 'F03%' OR icd_code LIKE 'G30%'))
            OR (icd_version=9 AND (icd_code LIKE '331%' OR icd_code LIKE '290%' OR icd_code LIKE '2941%'))
           THEN 1 ELSE 0 END) AS dementia
FROM mimiciv_hosp.diagnoses_icd GROUP BY subject_id;

DROP TABLE IF EXISTS tmp_pall;
CREATE TEMP TABLE tmp_pall AS
WITH pall_dx AS (
    SELECT d.subject_id, d.hadm_id, 1 AS pall_dx
    FROM mimiciv_hosp.diagnoses_icd d
    WHERE (d.icd_version=10 AND d.icd_code LIKE 'Z515%')
       OR (d.icd_version=9  AND d.icd_code LIKE 'V667%')
)
SELECT c.subject_id, COALESCE(d.pall_dx,0) AS pall_dx
FROM tmp_cohort c
LEFT JOIN pall_dx d ON d.subject_id=c.subject_id AND d.hadm_id=c.idx_hadm;


/* ===== 3B.【修订2】良性病患者级明细（白内障/OA/BPH），供主宽表与 §11.5 复用 ===== */
DROP TABLE IF EXISTS tmp_benign_raw;
CREATE TEMP TABLE tmp_benign_raw AS
SELECT d.subject_id, d.hadm_id, a.admittime, a.dischtime,
  MAX(CASE WHEN (d.icd_version=10 AND (d.icd_code LIKE 'H25%' OR d.icd_code LIKE 'H26%'))
             OR (d.icd_version=9 AND d.icd_code LIKE '366%') THEN 1 ELSE 0 END) AS cata,
  MAX(CASE WHEN (d.icd_version=10 AND (d.icd_code LIKE 'M15%' OR d.icd_code LIKE 'M16%' OR d.icd_code LIKE 'M17%'
               OR d.icd_code LIKE 'M18%' OR d.icd_code LIKE 'M19%'))
             OR (d.icd_version=9 AND d.icd_code LIKE '715%') THEN 1 ELSE 0 END) AS oa,
  MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'N40%')
             OR (d.icd_version=9 AND d.icd_code LIKE '600%') THEN 1 ELSE 0 END) AS bph
FROM mimiciv_hosp.diagnoses_icd d
JOIN mimiciv_hosp.admissions a ON d.hadm_id=a.hadm_id
WHERE (d.icd_version=10 AND (d.icd_code LIKE 'H25%' OR d.icd_code LIKE 'H26%'
      OR d.icd_code LIKE 'M15%' OR d.icd_code LIKE 'M16%' OR d.icd_code LIKE 'M17%'
      OR d.icd_code LIKE 'M18%' OR d.icd_code LIKE 'M19%' OR d.icd_code LIKE 'N40%'))
   OR (d.icd_version=9 AND (d.icd_code LIKE '366%' OR d.icd_code LIKE '715%' OR d.icd_code LIKE '600%'))
GROUP BY d.subject_id, d.hadm_id, a.admittime, a.dischtime;

DROP TABLE IF EXISTS tmp_benign_first;
CREATE TEMP TABLE tmp_benign_first AS
WITH fc AS (
  SELECT DISTINCT ON (subject_id) subject_id, hadm_id AS fh, admittime AS ft, dischtime AS fdt
  FROM tmp_benign_raw WHERE cata=1 ORDER BY subject_id, admittime, hadm_id
),
fo AS (
  SELECT DISTINCT ON (subject_id) subject_id, hadm_id AS fh, admittime AS ft, dischtime AS fdt
  FROM tmp_benign_raw WHERE oa=1 ORDER BY subject_id, admittime, hadm_id
),
fb AS (
  SELECT DISTINCT ON (subject_id) subject_id, hadm_id AS fh, admittime AS ft, dischtime AS fdt
  FROM tmp_benign_raw WHERE bph=1 ORDER BY subject_id, admittime, hadm_id
)
SELECT 'cataract' AS cond, subject_id, fh, ft, fdt FROM fc
UNION ALL SELECT 'OA', subject_id, fh, ft, fdt FROM fo
UNION ALL SELECT 'BPH', subject_id, fh, ft, fdt FROM fb;


/* ===================== 4. 四分类 + 结局 tmp_class（宽口径）===================== */
DROP TABLE IF EXISTS tmp_class;
CREATE TEMP TABLE tmp_class AS
WITH readm AS (
    SELECT c.subject_id, MIN(a2.admittime) AS next_admit
    FROM tmp_cohort c
    JOIN mimiciv_hosp.admissions a2 ON a2.subject_id=c.subject_id
      AND a2.hadm_id <> c.idx_hadm
      AND a2.admittime > c.idx_disch
      AND a2.admittime <= c.idx_disch + INTERVAL '30 day'
    GROUP BY c.subject_id
)
SELECT c.*,
  CASE WHEN x.subject_id IS NULL THEN '0_none'
       WHEN x.first_ax_hadm = c.idx_hadm THEN '2_index_only'
       WHEN x.first_ax_admit < c.idx_admit THEN '1_prior'
       WHEN x.first_ax_admit > c.idx_intime THEN '3_future'
       ELSE '9_check' END AS axgrp,
  CASE WHEN c.dod IS NOT NULL AND c.dod < c.idx_intime + INTERVAL '28 day' THEN 1 ELSE 0 END AS d28,
  CASE WHEN c.dod IS NOT NULL AND c.dod < c.idx_intime + INTERVAL '90 day' THEN 1 ELSE 0 END AS d90,
  c.hospital_expire_flag AS inh,
  CASE WHEN c.hospital_expire_flag=0 THEN 1 ELSE 0 END AS alive,
  CASE WHEN c.hospital_expire_flag=0 AND r.subject_id IS NOT NULL THEN 1 ELSE 0 END AS readmit30
FROM tmp_cohort c
LEFT JOIN tmp_ax x ON c.subject_id=x.subject_id
LEFT JOIN readm r ON c.subject_id=r.subject_id;


/* =============== 5. 首日通气/氧疗、CMO/DNR、末次在院时间 =============== */
DROP TABLE IF EXISTS tmp_vent24;
CREATE TEMP TABLE tmp_vent24 AS
SELECT v.stay_id,
  MAX(CASE WHEN v.ventilation_status IN ('InvasiveVent','Tracheostomy')
            AND v.starttime < c.idx_intime + INTERVAL '24 hour' AND v.endtime > c.idx_intime
           THEN 1 ELSE 0 END) AS inv_vent_24h,
  MAX(CASE WHEN v.ventilation_status IS NOT NULL
            AND v.starttime < c.idx_intime + INTERVAL '24 hour' AND v.endtime > c.idx_intime
           THEN 1 ELSE 0 END) AS any_o2_24h
FROM mimiciv_derived.ventilation v
JOIN tmp_cohort c ON v.stay_id=c.idx_stay
GROUP BY v.stay_id;

DROP TABLE IF EXISTS tmp_cs24;
CREATE TEMP TABLE tmp_cs24 AS
SELECT cs.stay_id,
  MAX(COALESCE(cs.cmo,0)) AS cmo_24h,
  MAX(COALESCE(cs.dnr,0) + COALESCE(cs.dni,0)) AS dnr_dni_24h
FROM mimiciv_derived.code_status cs
JOIN tmp_cohort c ON cs.stay_id=c.idx_stay
WHERE cs.charttime >= c.idx_intime AND cs.charttime <= c.idx_intime + INTERVAL '24 hour'
GROUP BY cs.stay_id;

DROP TABLE IF EXISTS tmp_last;
CREATE TEMP TABLE tmp_last AS
SELECT subject_id, MAX(dischtime) AS last_disch
FROM mimiciv_hosp.admissions GROUP BY subject_id;


/* ============ 6. 定稿宽表 tmp_analysis（【修订2】加良性病；【修订3】加时间）======= */
DROP TABLE IF EXISTS tmp_analysis;
CREATE TEMP TABLE tmp_analysis AS
SELECT
  c.subject_id, c.idx_hadm, c.idx_stay,
  k.axgrp,
  CASE WHEN xn.subject_id IS NULL THEN '0_none'
       WHEN xn.first_ax_hadm = c.idx_hadm THEN '2_index_only'
       WHEN xn.first_ax_admit < c.idx_admit THEN '1_prior'
       WHEN xn.first_ax_admit > c.idx_intime THEN '3_future'
       ELSE '9_check' END AS axgrp_narrow,
  CASE WHEN dp.subject_id IS NOT NULL AND dp.first_dep_admit <= c.idx_intime THEN 1 ELSE 0 END AS dep_baseline,
  CASE WHEN dp.subject_id IS NOT NULL AND dp.first_dep_admit >  c.idx_intime THEN 1 ELSE 0 END AS dep_future,
  p.anchor_age AS age, p.gender AS sex, c.anchor_year_group,
  a.admission_type, a.insurance, a.marital_status, a.race, a.admission_location,
  fs.sofa AS sofa24, fg.gcs_min, fg.gcs_unable, ap.apsiii,
  CASE WHEN s3.sepsis3 THEN 1 ELSE 0 END AS sepsis3,
  ch.charlson_comorbidity_index AS charlson,
  COALESCE(o.copd,0) copd, COALESCE(o.diabetes,0) diabetes, COALESCE(o.hf,0) hf,
  COALESCE(o.liver_dis,0) liver_dis, COALESCE(o.renal_dis,0) renal_dis, COALESCE(o.dementia,0) dementia,
  COALESCE(m.mets_brain,0) mets_brain, COALESCE(m.mets_liver,0) mets_liver,
  COALESCE(m.mets_bone,0) mets_bone,   COALESCE(m.mets_lung,0) mets_lung,
  COALESCE(m.mets_pleura,0) mets_pleura, COALESCE(m.mets_node,0) mets_node,
  fv.heart_rate_mean, fv.mbp_mean, fv.resp_rate_mean,
  fv.temperature_mean AS temp_mean, fv.spo2_mean, fw.weight_admit,
  COALESCE(vt.inv_vent_24h,0) inv_vent_24h, COALESCE(vt.any_o2_24h,0) any_o2_24h,
  COALESCE(fr.dialysis_active,0)  AS rrt_24h,
  COALESCE(fr.dialysis_present,0) AS rrt_present,
  COALESCE(cs24.cmo_24h,0) cmo_24h, COALESCE(cs24.dnr_dni_24h,0) dnr_dni_24h,
  pl.pall_dx AS pall_index,
  -- 【修订2】良性病患者级 ever + 与焦虑同构四分类（P4 在 R 跑 naive/正确回归用）
  CASE WHEN bc.subject_id IS NOT NULL THEN 1 ELSE 0 END AS cata_ever,
  CASE WHEN bc.subject_id IS NULL THEN '0_none'
       WHEN bc.fh=c.idx_hadm THEN '2_index_only'
       WHEN bc.ft<c.idx_admit THEN '1_prior'
       WHEN bc.ft>c.idx_intime THEN '3_future'
       ELSE '9_check' END AS cata_grp,
  CASE WHEN bo.subject_id IS NOT NULL THEN 1 ELSE 0 END AS oa_ever,
  CASE WHEN bo.subject_id IS NULL THEN '0_none'
       WHEN bo.fh=c.idx_hadm THEN '2_index_only'
       WHEN bo.ft<c.idx_admit THEN '1_prior'
       WHEN bo.ft>c.idx_intime THEN '3_future'
       ELSE '9_check' END AS oa_grp,
  CASE WHEN bb.subject_id IS NOT NULL THEN 1 ELSE 0 END AS bph_ever,
  CASE WHEN bb.subject_id IS NULL THEN '0_none'
       WHEN bb.fh=c.idx_hadm THEN '2_index_only'
       WHEN bb.ft<c.idx_admit THEN '1_prior'
       WHEN bb.ft>c.idx_intime THEN '3_future'
       ELSE '9_check' END AS bph_grp,
  k.d28, k.d90, k.inh AS death_inhosp, k.alive AS alive_disch, k.readmit30,
  c.idx_intime, c.dod, ld.last_disch,
  -- 【修订3】焦虑首次住院 admit/disch 时间，供时变 Cox 选择切换点(P12)
  axw.first_ax_admit, axw.first_ax_disch,
  nxw.first_ax_admit AS first_axn_admit, nxw.first_ax_disch AS first_axn_disch,
  -- 随访天下限截断为 0：dod 仅精确到日(当天00:00)，当日入ICU当日死亡者会因
  -- 日期/时间戳粒度差出现约 -0.8 天的小负值，实为当日死亡(t=0)，非真负随访。
  GREATEST(0, EXTRACT(EPOCH FROM (
      COALESCE(c.dod, GREATEST(ld.last_disch, c.idx_disch, c.idx_outtime)) - c.idx_intime
  ))/86400.0) AS follow_days,
  CASE WHEN c.dod IS NOT NULL THEN 1 ELSE 0 END AS event_death
FROM tmp_cohort c
JOIN mimiciv_hosp.patients   p  ON c.subject_id=p.subject_id
JOIN mimiciv_hosp.admissions a  ON c.idx_hadm=a.hadm_id AND c.subject_id=a.subject_id
JOIN tmp_class k                  ON c.subject_id=k.subject_id
LEFT JOIN tmp_ax_narrow xn       ON c.subject_id=xn.subject_id
LEFT JOIN tmp_dep dp             ON c.subject_id=dp.subject_id
LEFT JOIN mimiciv_derived.first_day_sofa      fs ON c.idx_stay=fs.stay_id
LEFT JOIN mimiciv_derived.first_day_gcs       fg ON c.idx_stay=fg.stay_id
LEFT JOIN mimiciv_derived.apsiii              ap ON c.idx_stay=ap.stay_id
LEFT JOIN mimiciv_derived.sepsis3             s3 ON c.idx_stay=s3.stay_id
LEFT JOIN mimiciv_derived.charlson            ch ON c.idx_hadm=ch.hadm_id AND c.subject_id=ch.subject_id
LEFT JOIN tmp_comorb o   ON c.subject_id=o.subject_id
LEFT JOIN tmp_mets m     ON c.subject_id=m.subject_id
LEFT JOIN mimiciv_derived.first_day_vitalsign fv ON c.idx_stay=fv.stay_id
LEFT JOIN mimiciv_derived.first_day_weight    fw ON c.idx_stay=fw.stay_id
LEFT JOIN mimiciv_derived.first_day_rrt       fr ON c.idx_stay=fr.stay_id
LEFT JOIN tmp_vent24 vt  ON c.idx_stay=vt.stay_id
LEFT JOIN tmp_cs24  cs24 ON c.idx_stay=cs24.stay_id
LEFT JOIN tmp_pall pl     ON c.subject_id=pl.subject_id
LEFT JOIN tmp_last ld     ON c.subject_id=ld.subject_id
LEFT JOIN (SELECT * FROM tmp_benign_first WHERE cond='cataract') bc ON bc.subject_id=c.subject_id
LEFT JOIN (SELECT * FROM tmp_benign_first WHERE cond='OA')       bo ON bo.subject_id=c.subject_id
LEFT JOIN (SELECT * FROM tmp_benign_first WHERE cond='BPH')      bb ON bb.subject_id=c.subject_id
LEFT JOIN tmp_ax axw        ON c.subject_id=axw.subject_id
LEFT JOIN tmp_ax_narrow nxw ON c.subject_id=nxw.subject_id;

/* 6.1 派生列：完整随访 / 其他部位转移 / 体重清洗 / race 归并 */
ALTER TABLE tmp_analysis ADD COLUMN complete_follow90 int;
UPDATE tmp_analysis SET complete_follow90 =
  CASE WHEN d90=1 OR follow_days>=90 THEN 1 ELSE 0 END;

ALTER TABLE tmp_analysis ADD COLUMN mets_other int;
UPDATE tmp_analysis SET mets_other =
  CASE WHEN mets_brain=0 AND mets_liver=0 AND mets_bone=0 AND mets_lung=0
            AND mets_pleura=0 AND mets_node=0 THEN 1 ELSE 0 END;

ALTER TABLE tmp_analysis ADD COLUMN weight_clean numeric;
UPDATE tmp_analysis SET weight_clean =
  CASE WHEN weight_admit BETWEEN 30 AND 250 THEN weight_admit ELSE NULL END;

ALTER TABLE tmp_analysis ADD COLUMN race_cat text;
UPDATE tmp_analysis SET race_cat = CASE
  WHEN race LIKE 'BLACK%' THEN 'Black'
  WHEN race LIKE 'HISPANIC%' OR race LIKE '%LATINO%' THEN 'Hispanic'
  WHEN race LIKE 'ASIAN%' THEN 'Asian'
  WHEN race LIKE 'WHITE%' THEN 'White'
  ELSE 'Other_Unknown' END;


/* ===================== 7. 定稿 QA（数字应与此前核对一致）===================== */
-- 7.1 行数（必须 1356 / 1356）
SELECT COUNT(*) n_rows, COUNT(DISTINCT subject_id) n_subj FROM tmp_analysis;

-- 7.2 宽口径四分类（预期 none/prior/index/future = 1020/113/136/87）
SELECT axgrp, COUNT(*) n FROM tmp_analysis GROUP BY axgrp ORDER BY axgrp;

-- 7.3 窄口径四分类（预期 1023/111/134/88）
SELECT axgrp_narrow, COUNT(*) n FROM tmp_analysis GROUP BY axgrp_narrow ORDER BY axgrp_narrow;

-- 7.4 总览（预期 d90=564 inh=253 complete90=1222 neg=0 vent=328
--          rrt_present=13 rrt_active=9 pall=282 mets_other=95）
SELECT COUNT(*) n, SUM(d90) deaths90, SUM(death_inhosp) deaths_inhosp,
  SUM(complete_follow90) complete90,
  SUM(CASE WHEN follow_days<0 THEN 1 ELSE 0 END) neg_follow,
  ROUND(MIN(follow_days),2) min_follow,
  SUM(inv_vent_24h) vent24, SUM(rrt_present) rrt_present, SUM(rrt_24h) rrt_active,
  SUM(pall_index) pall, SUM(mets_other) mets_other, COUNT(weight_clean) weight_n
FROM tmp_analysis;

-- 7.5 逻辑一致性（必须全 0）
SELECT SUM(CASE WHEN axgrp='9_check' THEN 1 ELSE 0 END) bad_axgrp,
       SUM(CASE WHEN axgrp_narrow='9_check' THEN 1 ELSE 0 END) bad_axgrp_n,
       SUM(CASE WHEN d28=1 AND d90=0 THEN 1 ELSE 0 END) d28_notin_d90,
       SUM(CASE WHEN COALESCE(death_inhosp,0)+COALESCE(alive_disch,0)<>1 THEN 1 ELSE 0 END) inh_alive_bad,
       SUM(CASE WHEN event_death=1 AND dod IS NULL THEN 1 ELSE 0 END) event_without_dod,
       SUM(CASE WHEN event_death=0 AND dod IS NOT NULL THEN 1 ELSE 0 END) dod_without_event
FROM tmp_analysis;

-- 7.6 race 五类（合计=1356）
SELECT race_cat, COUNT(*) n FROM tmp_analysis GROUP BY race_cat ORDER BY n DESC;

-- 7.7 体重清洗后范围（min 应 >=30）
SELECT COUNT(weight_clean) n_nonnull, ROUND(MIN(weight_clean),1) mn, ROUND(MAX(weight_clean),1) mx
FROM tmp_analysis;

-- 7.8【修订2】良性病 ever 覆盖核对（仅计数；明细在主宽表，供 R 回归）
SELECT SUM(cata_ever) cata_ever, SUM(oa_ever) oa_ever, SUM(bph_ever) bph_ever FROM tmp_analysis;


/* ###########################################################################
   PART 11  评审后数据层补提取（只输出聚合计数，不含任何 ID 明细）
   ########################################################################### */

/* §11.0 字段自检（确认 prescriptions 用 medication 还是 drug 药名列）。--------- */
SELECT table_name, column_name
FROM information_schema.columns
WHERE table_schema IN ('mimiciv_hosp','mimiciv_icu')
  AND ( (table_name='prescriptions' AND column_name IN ('medication','drug','starttime'))
     OR (table_name='d_items'       AND column_name='label') )
ORDER BY table_name, column_name;


/* ===========================================================================
   §11.1 转移码时间限定（P1；【修订1】11.1.C 补结局；【修订4】增三层）
   =========================================================================== */
DROP TABLE IF EXISTS tmp11_mets_time;
CREATE TEMP TABLE tmp11_mets_time AS
WITH mh AS (
  SELECT d.subject_id, d.hadm_id, a.admittime,
    MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'C793%') OR (d.icd_version=9 AND d.icd_code LIKE '1983%') THEN 1 ELSE 0 END) f_brain,
    MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'C787%') OR (d.icd_version=9 AND d.icd_code LIKE '1977%') THEN 1 ELSE 0 END) f_liver,
    MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'C795%') OR (d.icd_version=9 AND d.icd_code LIKE '1985%') THEN 1 ELSE 0 END) f_bone,
    MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'C780%') OR (d.icd_version=9 AND d.icd_code LIKE '1970%') THEN 1 ELSE 0 END) f_lung,
    MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'C782%') OR (d.icd_version=9 AND d.icd_code LIKE '1972%') THEN 1 ELSE 0 END) f_pleura,
    MAX(CASE WHEN (d.icd_version=10 AND d.icd_code LIKE 'C77%')  OR (d.icd_version=9 AND d.icd_code LIKE '196%')  THEN 1 ELSE 0 END) f_node,
    MAX(CASE WHEN (d.icd_version=10 AND (d.icd_code LIKE 'C77%' OR d.icd_code LIKE 'C78%' OR d.icd_code LIKE 'C79%'))
               OR (d.icd_version=9 AND (d.icd_code LIKE '196%' OR d.icd_code LIKE '197%' OR d.icd_code LIKE '198%' OR d.icd_code LIKE '199%'))
             THEN 1 ELSE 0 END) f_any
  FROM mimiciv_hosp.diagnoses_icd d
  JOIN mimiciv_hosp.admissions a ON d.hadm_id=a.hadm_id
  WHERE (d.icd_version=10 AND (d.icd_code LIKE 'C77%' OR d.icd_code LIKE 'C78%' OR d.icd_code LIKE 'C79%'))
     OR (d.icd_version=9  AND (d.icd_code LIKE '196%' OR d.icd_code LIKE '197%' OR d.icd_code LIKE '198%' OR d.icd_code LIKE '199%'))
  GROUP BY d.subject_id, d.hadm_id, a.admittime
)
SELECT c.subject_id, c.idx_intime, c.idx_admit, c.idx_hadm,
  MIN(CASE WHEN f_brain=1  THEN mh.admittime END) brain_t,
  MIN(CASE WHEN f_liver=1  THEN mh.admittime END) liver_t,
  MIN(CASE WHEN f_bone=1   THEN mh.admittime END) bone_t,
  MIN(CASE WHEN f_lung=1   THEN mh.admittime END) lung_t,
  MIN(CASE WHEN f_pleura=1 THEN mh.admittime END) pleura_t,
  MIN(CASE WHEN f_node=1   THEN mh.admittime END) node_t,
  MIN(CASE WHEN f_any=1    THEN mh.admittime END) any_met_t,
  MAX(CASE WHEN mh.hadm_id=c.idx_hadm THEN 1 ELSE 0 END) met_in_idx
FROM tmp_cohort c
LEFT JOIN mh ON mh.subject_id=c.subject_id
GROUP BY c.subject_id, c.idx_intime, c.idx_admit, c.idx_hadm;

ALTER TABLE tmp11_mets_time ADD COLUMN adv_timed int;
UPDATE tmp11_mets_time
SET adv_timed = CASE WHEN any_met_t IS NOT NULL AND any_met_t <= idx_intime THEN 1 ELSE 0 END;

-- 【修订4】三层：1_before_t0 / 2_at_index / 3_after_t0（重叠住院落 9_overlap）
ALTER TABLE tmp11_mets_time ADD COLUMN met_layer text;
UPDATE tmp11_mets_time SET met_layer = CASE
  WHEN adv_timed=0 THEN '3_after_t0'
  WHEN any_met_t < idx_admit THEN '1_before_t0'
  WHEN met_in_idx=1 THEN '2_at_index'
  ELSE '9_overlap' END;

-- 11.1.A 总览（核对 n_advanced_timed 是否≈1096，n_excluded≈260）
SELECT COUNT(*) n_total,
       SUM(adv_timed) n_advanced_timed,
       SUM(1-adv_timed) n_excluded_future_mets
FROM tmp11_mets_time;

-- 11.1.A2【修订4】三层人数 + 各层结局
SELECT mt.met_layer, COUNT(*) n,
       SUM(an.death_inhosp) inh, SUM(an.d28) d28, SUM(an.d90) d90
FROM tmp11_mets_time mt
JOIN tmp_analysis an ON mt.subject_id=an.subject_id
GROUP BY mt.met_layer ORDER BY mt.met_layer;

-- 11.1.B 被排除者(after,≈260)的四分类与结局（其 future 行 n 应≈42）
SELECT an.axgrp, COUNT(*) n,
       SUM(an.death_inhosp) inh, SUM(an.d28) d28, SUM(an.d90) d90
FROM tmp11_mets_time mt
JOIN tmp_analysis an ON mt.subject_id=an.subject_id
WHERE mt.adv_timed=0
GROUP BY an.axgrp ORDER BY an.axgrp;

-- 11.1.C【修订1·最关键】时序一致队列(adv_timed=1,≈1096)四分类 + 结局
--   其 3_future 行 n 应≈45；请重点核对该行 inh/d28/d90 是否仍为 0。
SELECT an.axgrp, COUNT(*) n,
       SUM(an.death_inhosp) inh, SUM(an.d28) d28, SUM(an.d90) d90
FROM tmp11_mets_time mt
JOIN tmp_analysis an ON mt.subject_id=an.subject_id
WHERE mt.adv_timed=1
GROUP BY an.axgrp ORDER BY an.axgrp;

-- 11.1.D 六部位 ever vs 时间限定（timed 应 <= ever）
SELECT
  SUM(an.mets_brain)  brain_ever,  SUM(CASE WHEN mt.brain_t  <= mt.idx_intime THEN 1 ELSE 0 END) brain_timed,
  SUM(an.mets_liver)  liver_ever,  SUM(CASE WHEN mt.liver_t  <= mt.idx_intime THEN 1 ELSE 0 END) liver_timed,
  SUM(an.mets_bone)   bone_ever,   SUM(CASE WHEN mt.bone_t   <= mt.idx_intime THEN 1 ELSE 0 END) bone_timed,
  SUM(an.mets_lung)   lung_ever,   SUM(CASE WHEN mt.lung_t   <= mt.idx_intime THEN 1 ELSE 0 END) lung_timed,
  SUM(an.mets_pleura) pleura_ever, SUM(CASE WHEN mt.pleura_t <= mt.idx_intime THEN 1 ELSE 0 END) pleura_timed,
  SUM(an.mets_node)   node_ever,   SUM(CASE WHEN mt.node_t   <= mt.idx_intime THEN 1 ELSE 0 END) node_timed
FROM tmp_analysis an
JOIN tmp11_mets_time mt ON an.subject_id=mt.subject_id;


/* ===========================================================================
   §11.2 日历年可识别性核查
   anchor_year 是去标识/移位后年(2100–2200)，非真实年；真实年最细到三年区间。
   Cox 时间轴为患者内间隔(移位不影响) → 主生存分析有效；年代用 anchor_year_group。
   =========================================================================== */
DROP TABLE IF EXISTS tmp11_yr;
CREATE TEMP TABLE tmp11_yr AS
WITH fa AS (
  SELECT subject_id, MIN(admittime) AS first_admit
  FROM mimiciv_hosp.admissions GROUP BY subject_id
)
SELECT c.subject_id,
  p.anchor_year AS anchor_year_shifted,
  c.anchor_year_group,
  EXTRACT(YEAR FROM c.idx_intime)::int  AS idx_year_shifted,
  EXTRACT(YEAR FROM fa.first_admit)::int AS first_adm_year_shifted,
  (EXTRACT(YEAR FROM c.idx_intime) - EXTRACT(YEAR FROM fa.first_admit))::int AS rel_yr_vs_firstadm,
  (p.anchor_year + (EXTRACT(YEAR FROM c.idx_intime) - EXTRACT(YEAR FROM fa.first_admit)))::int AS idx_year_shifted_scale,
  CASE c.anchor_year_group
    WHEN '2008 - 2010' THEN 2009
    WHEN '2011 - 2013' THEN 2012
    WHEN '2014 - 2016' THEN 2015
    WHEN '2017 - 2019' THEN 2018
    WHEN '2020 - 2022' THEN 2021 END AS approx_real_year_mid
FROM tmp_cohort c
JOIN mimiciv_hosp.patients p ON c.subject_id=p.subject_id
JOIN fa ON fa.subject_id=c.subject_id;

-- 11.2.0 anchor_year 与移位 index 年都应落在 2100–2200（证明为移位年）
SELECT MIN(anchor_year_shifted) min_anchor_yr, MAX(anchor_year_shifted) max_anchor_yr,
       MIN(idx_year_shifted_scale) min_idx_yr_shifted, MAX(idx_year_shifted_scale) max_idx_yr_shifted
FROM tmp11_yr;

-- 11.2.A 年代主口径：三年区间人数
SELECT anchor_year_group, COUNT(*) n FROM tmp11_yr GROUP BY 1 ORDER BY 1;

-- 11.2.B 近似真实年（区间中点，±1.5 年，仅敏感性）
SELECT approx_real_year_mid, COUNT(*) n FROM tmp11_yr GROUP BY 1 ORDER BY 1;

-- 11.2.C 患者内相对年差（有效）
SELECT rel_yr_vs_firstadm, COUNT(*) n FROM tmp11_yr GROUP BY 1 ORDER BY 1;


/* ===========================================================================
   §11.3 抗肿瘤治疗代理（自适应 medication/drug；门诊覆盖不全，须写局限）
   =========================================================================== */
DROP TABLE IF EXISTS tmp11_rx;
CREATE TEMP TABLE tmp11_rx AS
SELECT subject_id,
  MAX(CASE WHEN chemo THEN 1 ELSE 0 END) chemo,
  MAX(CASE WHEN ici   THEN 1 ELSE 0 END) ici,
  MAX(CASE WHEN targ  THEN 1 ELSE 0 END) targ,
  MAX(CASE WHEN chemo OR ici OR targ THEN 1 ELSE 0 END) rx_any,
  MIN(CASE WHEN chemo OR ici OR targ THEN starttime END) first_tx_time
FROM (
  SELECT subject_id, starttime,
    med ILIKE ANY (ARRAY['%carboplatin%','%cisplatin%','%pemetrexed%','%paclitaxel%','%abraxane%',
      '%nab-paclitaxel%','%docetaxel%','%gemcitabine%','%etoposide%','%irinotecan%','%topotecan%',
      '%vinorelbine%','%vincristine%','%doxorubicin%','%cyclophosphamide%','%methotrexate%']) AS chemo,
    med ILIKE ANY (ARRAY['%nivolumab%','%pembrolizumab%','%atezolizumab%','%durvalumab%',
      '%ipilimumab%','%cemiplimab%','%avelumab%']) AS ici,
    med ILIKE ANY (ARRAY['%osimertinib%','%gefitinib%','%erlotinib%','%afatinib%','%dacomitinib%',
      '%crizotinib%','%alectinib%','%ceritinib%','%brigatinib%','%lorlatinib%','%dabrafenib%','%trametinib%',
      '%bevacizumab%','%ramucirumab%','%sacituzumab%','%amivantamab%','%larotrectinib%','%entrectinib%',
      '%capmatinib%','%tepotinib%','%sotorasib%','%adagrasib%','%mobocertinib%']) AS targ
  FROM (
    SELECT subject_id, starttime,
           COALESCE(NULLIF(to_jsonb(q)->>'medication',''), to_jsonb(q)->>'drug') AS med
    FROM mimiciv_hosp.prescriptions q
  ) p0
  WHERE starttime IS NOT NULL
) z
GROUP BY subject_id;

DROP TABLE IF EXISTS tmp11_ie;
CREATE TEMP TABLE tmp11_ie AS
SELECT ie.subject_id
FROM mimiciv_icu.inputevents ie
JOIN mimiciv_icu.d_items di ON ie.itemid=di.itemid
WHERE di.label ILIKE ANY (ARRAY['%carboplatin%','%cisplatin%','%pemetrexed%','%paclitaxel%','%docetaxel%',
  '%gemcitabine%','%etoposide%','%irinotecan%','%nivolumab%','%pembrolizumab%','%atezolizumab%',
  '%durvalumab%','%ipilimumab%','%bevacizumab%'])
GROUP BY ie.subject_id;

-- 11.3.A 治疗覆盖总览（核对 rx_presc_baseline 是否≈96）
SELECT COUNT(*) n,
  SUM(CASE WHEN r.rx_any=1 THEN 1 ELSE 0 END) rx_presc_ever,
  SUM(CASE WHEN r.rx_any=1 AND r.first_tx_time<=c.idx_intime THEN 1 ELSE 0 END) rx_presc_baseline,
  SUM(CASE WHEN r.chemo=1 THEN 1 ELSE 0 END) chemo_ever,
  SUM(CASE WHEN r.ici=1   THEN 1 ELSE 0 END) ici_ever,
  SUM(CASE WHEN r.targ=1  THEN 1 ELSE 0 END) target_ever,
  SUM(CASE WHEN ie.subject_id IS NOT NULL THEN 1 ELSE 0 END) rx_input_ever,
  SUM(CASE WHEN (r.rx_any=1 OR ie.subject_id IS NOT NULL) THEN 1 ELSE 0 END) rx_union_ever
FROM tmp_analysis an
JOIN tmp_cohort c ON an.subject_id=c.subject_id
LEFT JOIN tmp11_rx r  ON an.subject_id=r.subject_id
LEFT JOIN tmp11_ie ie ON an.subject_id=ie.subject_id;

-- 11.3.B 四组 index 前已开始抗肿瘤治疗比例
SELECT an.axgrp, COUNT(*) n,
  SUM(CASE WHEN r.rx_any=1 AND r.first_tx_time<=c.idx_intime THEN 1 ELSE 0 END) rx_baseline,
  ROUND(100.0*AVG(CASE WHEN r.rx_any=1 AND r.first_tx_time<=c.idx_intime THEN 1 ELSE 0 END),1) rx_baseline_pct
FROM tmp_analysis an
JOIN tmp_cohort c ON an.subject_id=c.subject_id
LEFT JOIN tmp11_rx r ON an.subject_id=r.subject_id
GROUP BY an.axgrp ORDER BY an.axgrp;


/* ===========================================================================
   §11.4 肺癌病程（首次 C34/162 住院 → index ICU 的患者内天数）
   =========================================================================== */
DROP TABLE IF EXISTS tmp11_lung;
CREATE TEMP TABLE tmp11_lung AS
WITH ld AS (
  SELECT d.subject_id, MIN(a.admittime) AS first_lung_admit
  FROM mimiciv_hosp.diagnoses_icd d
  JOIN mimiciv_hosp.admissions a ON d.hadm_id=a.hadm_id
  WHERE (d.icd_version=10 AND d.icd_code LIKE 'C34%')
     OR (d.icd_version=9 AND d.icd_code LIKE '162%')
  GROUP BY d.subject_id
)
SELECT c.subject_id, ld.first_lung_admit, c.idx_intime,
  CASE WHEN ld.first_lung_admit IS NOT NULL AND ld.first_lung_admit<=c.idx_intime THEN 1 ELSE 0 END AS lung_before,
  GREATEST(0, EXTRACT(EPOCH FROM (c.idx_intime-ld.first_lung_admit))/86400.0) AS lung_days
FROM tmp_cohort c
LEFT JOIN ld ON ld.subject_id=c.subject_id;

-- 11.4.A 病程分箱人数
SELECT CASE WHEN lung_before=0 THEN '0_after_index_or_missing'
            WHEN lung_days=0    THEN '1_index_day(0)'
            WHEN lung_days<=30  THEN '2_0-30d'
            WHEN lung_days<=183 THEN '3_1-6mo'
            WHEN lung_days<=365 THEN '4_6-12mo'
            ELSE '5_>12mo' END AS lung_dur_bin,
       COUNT(*) n,
       ROUND(100.0*COUNT(*)/SUM(COUNT(*)) OVER(),1) pct
FROM tmp11_lung
GROUP BY 1 ORDER BY 1;

-- 11.4.B index 前已有肺癌记录人数、病程中位数(IQR)
SELECT COUNT(*) n, SUM(lung_before) lung_dx_before_index_n,
  ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY lung_days)::numeric,1) med_days,
  ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY lung_days)::numeric,1) q1,
  ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY lung_days)::numeric,1) q3
FROM tmp11_lung WHERE lung_before=1;

-- 11.4.C 四组病程中位数
SELECT an.axgrp, COUNT(*) n, SUM(lt.lung_before) before_n,
  ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY lt.lung_days)::numeric,1) med_days
FROM tmp11_lung lt
JOIN tmp_analysis an ON lt.subject_id=an.subject_id
GROUP BY an.axgrp ORDER BY an.axgrp;


/* ===========================================================================
   §11.5 良性编码阴性对照（聚合；复用 tmp_benign_raw）
   判读：每病 3_future 行 inh 应=0、d28/d90 明显低于其 0_none。
   注意：本节仅证明“future 零死亡”；P4 的 naive 回归在本机主宽表患者级列上做。
   =========================================================================== */
DROP TABLE IF EXISTS tmp11_benign;
CREATE TEMP TABLE tmp11_benign AS
WITH fc AS (SELECT DISTINCT ON (subject_id) subject_id, hadm_id AS fh, admittime AS ft
              FROM tmp_benign_raw WHERE cata=1 ORDER BY subject_id, admittime, hadm_id),
fo AS (SELECT DISTINCT ON (subject_id) subject_id, hadm_id AS fh, admittime AS ft
        FROM tmp_benign_raw WHERE oa=1 ORDER BY subject_id, admittime, hadm_id),
fb AS (SELECT DISTINCT ON (subject_id) subject_id, hadm_id AS fh, admittime AS ft
        FROM tmp_benign_raw WHERE bph=1 ORDER BY subject_id, admittime, hadm_id),
u AS (
  SELECT 'cataract' AS cond, subject_id, fh, ft FROM fc
  UNION ALL SELECT 'OA_osteoarthritis', subject_id, fh, ft FROM fo
  UNION ALL SELECT 'BPH', subject_id, fh, ft FROM fb
),
conds AS (SELECT cond FROM (VALUES ('cataract'),('OA_osteoarthritis'),('BPH')) v(cond)),
cls AS (
  SELECT cd.cond, c.subject_id,
    CASE WHEN u.ft IS NULL THEN '0_none'
         WHEN u.fh=c.idx_hadm THEN '2_index'
         WHEN u.ft<c.idx_admit THEN '1_prior'
         WHEN u.ft>c.idx_intime THEN '3_future'
         ELSE '9_check' END AS grp
  FROM tmp_cohort c
  CROSS JOIN conds cd
  LEFT JOIN u ON u.subject_id=c.subject_id AND u.cond=cd.cond
)
SELECT cls.cond, cls.grp, COUNT(*) n,
  SUM(an.d28) d28, ROUND(100.0*AVG(an.d28),1) d28_pct,
  SUM(an.d90) d90, ROUND(100.0*AVG(an.d90),1) d90_pct,
  SUM(an.death_inhosp) inh, ROUND(100.0*AVG(an.death_inhosp),1) inh_pct
FROM cls
JOIN tmp_analysis an ON cls.subject_id=an.subject_id
GROUP BY cls.cond, cls.grp;

SELECT * FROM tmp11_benign ORDER BY cond, grp;


/* ===========================================================================
   §11.6 index_only 组按 ICU 前/中/后细分（特异用药代理）
   注：只在 index 住院内找特异抗焦虑/抗抑郁药，不含既往住院用药；刻意排除
   midazolam/propofol/dexmedetomidine 等 ICU 常规镇静；无药者无法判定。
   =========================================================================== */
DROP TABLE IF EXISTS tmp11_idxmed;
CREATE TEMP TABLE tmp11_idxmed AS
WITH m AS (
  SELECT pr.subject_id, MIN(pr.starttime) AS first_med_t
  FROM mimiciv_hosp.prescriptions pr
  WHERE pr.starttime IS NOT NULL
    AND pr.hadm_id IN (SELECT idx_hadm FROM tmp_cohort)
    AND COALESCE(NULLIF(to_jsonb(pr)->>'medication',''), to_jsonb(pr)->>'drug')
        ILIKE ANY (ARRAY['%alprazolam%','%clonazepam%','%lorazepam%','%diazepam%',
      '%chlordiazepoxide%','%oxazepam%','%temazepam%','%buspirone%','%hydroxyzine%',
      '%sertraline%','%escitalopram%','%citalopram%','%fluoxetine%','%paroxetine%','%fluvoxamine%',
      '%venlafaxine%','%duloxetine%','%mirtazapine%','%trazodone%','%vortioxetine%'])
  GROUP BY pr.subject_id
)
SELECT an.subject_id,
  CASE WHEN m.subject_id IS NULL THEN '0_no_specific_med'
       WHEN m.first_med_t <  c.idx_intime  THEN '1_pre_ICU'
       WHEN m.first_med_t <= c.idx_outtime THEN '2_in_ICU'
       ELSE '3_post_ICU' END AS seg
FROM tmp_analysis an
JOIN tmp_cohort c ON an.subject_id=c.subject_id
LEFT JOIN m ON m.subject_id=an.subject_id
WHERE an.axgrp='2_index_only';

-- 11.6 136 名 index_only 的代理分段（合计应=136）
SELECT seg, COUNT(*) n, ROUND(100.0*COUNT(*)/SUM(COUNT(*)) OVER(),1) pct
FROM tmp11_idxmed GROUP BY seg ORDER BY seg;


/* ===========================================================================
   §11.7【修订3】P12 时间锚双口径对照（焦虑宽口径）
   1_admit=以首次焦虑住院 admittime 定位（偏提前）；
   2_disch=以 dischtime 判 prior、admittime 判 future（偏推迟/编码可得）。
   两口径各分组人数若高度一致，说明结论对时间锚稳健；差异主要落 9_check。
   =========================================================================== */
WITH ba AS (
  SELECT '1_admit' AS anchor,
    CASE WHEN x.subject_id IS NULL THEN '0_none'
         WHEN x.first_ax_hadm=c.idx_hadm THEN '2_index_only'
         WHEN x.first_ax_admit<c.idx_admit THEN '1_prior'
         WHEN x.first_ax_admit>c.idx_intime THEN '3_future'
         ELSE '9_check' END AS grp
  FROM tmp_cohort c LEFT JOIN tmp_ax x ON c.subject_id=x.subject_id
),
bd AS (
  SELECT '2_disch' AS anchor,
    CASE WHEN x.subject_id IS NULL THEN '0_none'
         WHEN x.first_ax_hadm=c.idx_hadm THEN '2_index_only'
         WHEN x.first_ax_disch<c.idx_admit THEN '1_prior'
         WHEN x.first_ax_admit>c.idx_intime THEN '3_future'
         ELSE '9_check' END AS grp
  FROM tmp_cohort c LEFT JOIN tmp_ax x ON c.subject_id=x.subject_id
)
SELECT anchor, grp, COUNT(*) n
FROM (SELECT * FROM ba UNION ALL SELECT * FROM bd) z
GROUP BY anchor, grp ORDER BY anchor, grp;

-- ===========================================================================
-- 【可复现增强】给最终导出表 tmp_analysis 补 adv_timed 列，
-- 使 R 脚本（R/01-10）能自动筛选时序一致队列（adv_timed=1，n=1096）。
-- 该字段来源于 §11.1 的 tmp11_mets_time（每个 subject 一行）。
-- 导出：SELECT * FROM tmp_analysis; 另存为 analysis_cohort.csv，放入 data/。
-- ===========================================================================
ALTER TABLE tmp_analysis ADD COLUMN IF NOT EXISTS adv_timed int;
UPDATE tmp_analysis an
SET adv_timed = mt.adv_timed
FROM tmp11_mets_time mt
WHERE an.subject_id = mt.subject_id;

-- 核对：应输出 1096（adv_timed=1）与 260（adv_timed=0）
SELECT adv_timed, COUNT(*) n FROM tmp_analysis GROUP BY adv_timed ORDER BY adv_timed;

-- ===========================================================================
-- （注：内容由AI生成）
-- ===========================================================================
