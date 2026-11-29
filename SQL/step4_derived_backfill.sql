-- ============================================================================
-- 第 4 段 derived 严重度/暴露回填（v3，已按本地老版本 derived 的 _min/_max/_mean 列名对齐）
-- 前置：ana_lc_cohort 已建成；mimiciv_derived 各派生表已存在（你的库已满足）
-- 跑完本文件后：重跑主脚本【第 6 段】宽表（CASCADE）→【第 7 段】视图 → 9.3 审计
-- 列名要点：GCS=gcs_min；SOFA 总分=sofa_24hours；生命体征 *_mean；化验 *_min；
--           血小板 platelets_min、胆红素 bilirubin_total_min；乳酸在血气表 lactate_min；
--           bg 无 fio2，改用氧合指数 pao2fio2ratio_min，fio2 置空。
-- ============================================================================
DROP TABLE IF EXISTS ana_lc_icu;
CREATE TABLE ana_lc_icu AS
SELECT c.subject_id,
  fs.sofa,
  ss.sapsii, ss.sapsii_prob,
  os.oasis, os.oasis_prob,
  gc.gcs_min AS gcs,
  vl.heart_rate_mean AS heart_rate,
  vl.mbp_mean AS mbp,
  vl.resp_rate_mean AS resp_rate,
  vl.temperature_mean::float8 AS temperature,
  vl.spo2_mean AS spo2,
  lb.albumin_min AS albumin,
  lb.creatinine_min AS creatinine,
  bg.lactate_min AS lactate,
  lb.wbc_min AS wbc,
  lb.hemoglobin_min AS hemoglobin,
  lb.platelets_min AS platelet,
  lb.bilirubin_total_min AS bilirubin,
  lb.bun_min AS bun,
  lb.sodium_min AS sodium,
  lb.potassium_min AS potassium,
  lb.bicarbonate_min AS bicarbonate,
  bg.ph_min AS ph,
  bg.pco2_min AS pco2,
  bg.po2_min AS po2,
  bg.pao2fio2ratio_min AS pao2fio2ratio,
  NULL::float8 AS fio2,
  COALESCE(v.imv,0) AS idx_invasive_vent,
  COALESCE(v.niv,0) AS idx_noninv_vent,
  COALESCE(v.hfnc,0) AS idx_hfnc,
  COALESCE(va.vasopressor,0) AS idx_vasopressor,
  COALESCE(rr.rrt,0) AS idx_rrt,
  ch.charlson_comorbidity_index AS charlson
FROM ana_lc_cohort c
LEFT JOIN (SELECT stay_id, MAX(sofa_24hours) AS sofa
           FROM mimiciv_derived.sofa GROUP BY stay_id) fs ON fs.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.sapsii            ss ON ss.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.oasis             os ON os.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.first_day_gcs     gc ON gc.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.first_day_vitalsign vl ON vl.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.first_day_lab     lb ON lb.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.first_day_bg      bg ON bg.stay_id = c.index_stay_id
LEFT JOIN (  -- 本地真实枚举：SupplementalOxygen/InvasiveVent/Tracheostomy/NonInvasiveVent/HFNC/None
    SELECT stay_id,
           MAX(CASE WHEN ventilation_status IN ('InvasiveVent','Tracheostomy') THEN 1 ELSE 0 END) AS imv,
           MAX(CASE WHEN ventilation_status = 'NonInvasiveVent' THEN 1 ELSE 0 END) AS niv,
           MAX(CASE WHEN ventilation_status = 'HFNC' THEN 1 ELSE 0 END) AS hfnc
    FROM mimiciv_derived.ventilation GROUP BY stay_id
) v ON v.stay_id = c.index_stay_id
LEFT JOIN (SELECT stay_id, MAX(1) AS vasopressor
           FROM mimiciv_derived.vasoactive_agent GROUP BY stay_id) va ON va.stay_id = c.index_stay_id
LEFT JOIN (SELECT stay_id, MAX(1) AS rrt
           FROM mimiciv_derived.rrt WHERE dialysis_present = 1 GROUP BY stay_id) rr ON rr.stay_id = c.index_stay_id
LEFT JOIN mimiciv_derived.charlson ch ON ch.hadm_id = c.index_hadm_id;

-- 回填后自检（应 1738 行；评分/通气/升压/RRT/化验非空数应明显>0）
SELECT count(*) AS n,
  count(sofa) AS sofa_n, round(avg(sofa),1) AS sofa_mean,
  count(sapsii) AS sapsii_n, round(avg(sapsii),1) AS sapsii_mean,
  count(oasis) AS oasis_n, round(avg(oasis),1) AS oasis_mean,
  count(gcs) AS gcs_n, round(avg(gcs)::numeric,1) AS gcs_mean,
  count(lactate) AS lactate_n, round(avg(lactate)::numeric,2) AS lactate_mean,
  count(pao2fio2ratio) AS pofi_n, round(avg(pao2fio2ratio)::numeric,0) AS pofi_mean,
  count(albumin) AS albumin_n, count(creatinine) AS creat_n, count(platelet) AS platelet_n,
  sum(idx_invasive_vent) AS invasive_vent_n,
  sum(idx_noninv_vent) AS noninv_vent_n,
  sum(idx_hfnc) AS hfnc_n,
  sum(idx_vasopressor) AS vasopressor_n,
  sum(idx_rrt) AS rrt_n,
  count(charlson) AS charlson_n, round(avg(charlson),1) AS charlson_mean
FROM ana_lc_icu;
