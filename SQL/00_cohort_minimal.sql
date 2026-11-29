/* =============================================================================
   精简提数脚本（只生成分析宽表 + adv_timed 时序标志）
   MIMIC-IV v3.0，PostgreSQL
   -----------------------------------------------------------------------------
   与 01_cohort_full.sql 的区别：
     - 保留：从原始表到 tmp_analysis 宽表的全部变量提取，以及 adv_timed 标志；
     - 删除：定稿 QA 核对、§11 的 6 个补充分析表（年份/用药/事件/肺/良性/用药代理）
             和教学注释。结果数字与完整版完全一致。
   用法：在 mimiciv 数据库新开 Query Editor，整段 F5 一次跑完（临时表按序建立、幂等）。
   跑完：SELECT * FROM tmp_analysis; 导出 analysis_cohort.csv（含 subject_id，
         仅限本机，遵守 PhysioNet DUA，勿外发/勿上传）。
         末尾核对应返回 adv_timed=1 为 1096、=0 为 260。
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


/* ============ 2. 焦虑（宽/窄）、抑郁（ICD 已去点，带 dischtime）============ */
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


/* ===================== 3. 转移部位 / 合并症 / 姑息 ===================== */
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


/* ===== 3B. 良性病患者级明细（白内障/OA/BPH），供主宽表与阴性对照复用 ===== */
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


/* ===================== 6. 定稿宽表 tmp_analysis ===================== */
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
  axw.first_ax_admit, axw.first_ax_disch,
  nxw.first_ax_admit AS first_axn_admit, nxw.first_ax_disch AS first_axn_disch,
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
LEFT JOIN mimiciv_derived.first_day_gcs       fg ON c.idx_stay=fs.stay_id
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


/* ===================== 7. 时序标志来源表（只取 adv_timed）===================== */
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


/* ===================== 8. 给宽表补 adv_timed 并核对 ===================== */
ALTER TABLE tmp_analysis ADD COLUMN IF NOT EXISTS adv_timed int;
UPDATE tmp_analysis an
SET adv_timed = mt.adv_timed
FROM tmp11_mets_time mt
WHERE an.subject_id = mt.subject_id;

-- 核对：应输出 1096（adv_timed=1）与 260（adv_timed=0）
SELECT adv_timed, COUNT(*) n FROM tmp_analysis GROUP BY adv_timed ORDER BY adv_timed;
