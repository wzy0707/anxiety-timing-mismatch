-- ============================================================================
-- step0_cohort_flow.sql
-- 目的：在 pgAdmin 里【一步一步】把研究队列筛出来，每一步都看清
--       “因为什么条件、剔除多少人、剩多少人”（论文 Figure 1 患者筛选流程图）
--
-- 用法：从上到下，【每次只选中一段（两个分隔线之间）按 F5 / 点运行】，
--       每段都会建一张带编号的中间表 flow_s0..flow_s4，并立刻打印人数。
--       全部跑完后，最后两段给出【完整漏斗表】和【QA 自检】。
--
-- 口径与主脚本 mimic_lungcancer_anxiety_labels.sql 完全一致，硬锚点：
--       flow_s3（全肺癌首次ICU成人）必须 = 1738
--       flow_s4（晚期=有远处转移编码）必须 = 1146
--       若对不上，说明你的库/编码/条件与主线不一致，把结果发我定位。
--
-- 计数单位：除“全库基数”第一行是 ICU 住院(stay)条数外，其余均为
--           “每个患者只算 1 次”（subject 级，一人一行）。
-- ============================================================================


-- ============================================================================
-- 【段 0】全库基数概览（不建表，先看 MIMIC 里总共有多少 ICU 住院 / 患者）
-- ============================================================================
SELECT
  (SELECT count(*) FROM mimiciv_icu.icustays)                          AS icu_stay_rows,   -- ICU 住院记录条数(一个患者可多次)
  (SELECT count(DISTINCT subject_id) FROM mimiciv_icu.icustays)        AS icu_subjects,    -- 进过 ICU 的不同患者数
  (SELECT count(DISTINCT hadm_id)   FROM mimiciv_icu.icustays)         AS icu_hadms;       -- 涉及的住院次数


-- ============================================================================
-- 【段 1】S0 = 每个患者只保留【首次 ICU】住院（定 index stay，去重多次入住）
-- ============================================================================
DROP TABLE IF EXISTS flow_s0_firsticu;
CREATE TABLE flow_s0_firsticu AS
WITH ranked AS (
  SELECT i.*,
         ROW_NUMBER() OVER (PARTITION BY i.subject_id ORDER BY i.intime) AS rn
  FROM mimiciv_icu.icustays i
)
SELECT r.subject_id,
       r.hadm_id AS index_hadm_id,
       r.stay_id AS index_stay_id,
       r.intime, r.outtime, r.los AS icu_los,
       p.anchor_age, p.gender
FROM ranked r
JOIN mimiciv_hosp.patients p ON p.subject_id = r.subject_id
WHERE r.rn = 1;

SELECT 'S0 全体患者首次ICU' AS step,
       count(*) AS n_subjects,
       (SELECT count(*) FROM mimiciv_icu.icustays) - count(*) AS duplicate_stays_removed
       -- 上面=被“只取首次”去掉的重复 ICU 住院条数（stay 级，便于在流程图注明）
FROM flow_s0_firsticu;


-- ============================================================================
-- 【段 2】S1 = 仅成人（anchor_age >= 18），剔除未成年人
--   注：MIMIC 的 anchor_age 是年龄偏移值，但 >=18 的成年判定不受偏移影响。
-- ============================================================================
DROP TABLE IF EXISTS flow_s1_adult;
CREATE TABLE flow_s1_adult AS
SELECT * FROM flow_s0_firsticu
WHERE anchor_age >= 18;

SELECT 'S1 成人(>=18)' AS step, count(*) AS n_subjects,
       (SELECT count(*) FROM flow_s0_firsticu) - count(*) AS removed_under18
FROM flow_s1_adult;


-- ============================================================================
-- 【段 3】S2 = 曾被诊断肺/支气管恶性肿瘤（任意一次住院）
--   ICD-10: C34.x（存为无小数点 C34xx）；ICD-9-CM: 162.x（存为 162x）
--   同时算出每个患者“最早一次肺癌诊断住院时间” first_lung_admittime，供段4用。
-- ============================================================================
DROP TABLE IF EXISTS flow_s2_lung;
CREATE TABLE flow_s2_lung AS
WITH lung_ca_hadm AS (
  SELECT DISTINCT subject_id, hadm_id
  FROM mimiciv_hosp.diagnoses_icd
  WHERE (icd_version = 10 AND trim(icd_code) LIKE 'C34%')
     OR (icd_version = 9  AND trim(icd_code) LIKE '162%')
),
first_lc_dx AS (
  SELECT l.subject_id, min(a.admittime) AS first_lung_admittime
  FROM lung_ca_hadm l
  JOIN mimiciv_hosp.admissions a ON a.hadm_id = l.hadm_id
  GROUP BY l.subject_id
)
SELECT s1.*, f.first_lung_admittime
FROM flow_s1_adult s1
JOIN first_lc_dx f ON f.subject_id = s1.subject_id;   -- INNER JOIN：只留肺癌患者

SELECT 'S2 成人+肺癌诊断' AS step, count(*) AS n_subjects,
       (SELECT count(*) FROM flow_s1_adult) - count(*) AS removed_not_lungcancer
FROM flow_s2_lung;


-- ============================================================================
-- 【段 4】S3 = 肺癌诊断时间【不晚于】首次 ICU 入住
--   剔除“首次 ICU 之后才确诊肺癌”的人（保证 ICU 时已是既往/当次肺癌，
--   而不是出院后很久才查出、与本次危重症无关）。
--   ★硬锚点：本段结果必须 = 1738（全肺癌首次ICU成人队列 ana_lc_cohort）
-- ============================================================================
DROP TABLE IF EXISTS flow_s3_lung_timed;
CREATE TABLE flow_s3_lung_timed AS
SELECT * FROM flow_s2_lung
WHERE first_lung_admittime <= intime;

SELECT 'S3 诊断不晚于首次ICU（全肺癌队列）' AS step, count(*) AS n_subjects,
       (SELECT count(*) FROM flow_s2_lung) - count(*) AS removed_dx_after_icu,
       CASE WHEN count(*) = 1738 THEN 'OK =1738' ELSE '!! 不等于1738，需排查' END AS check_anchor
FROM flow_s3_lung_timed;


-- ============================================================================
-- 【段 5】S4 = 晚期肺癌：有【远处转移】诊断编码（subject 既往任意住院）
--   ICD-10: C77/C78/C79（淋巴结/呼吸消化其他/其他部位继发恶性肿瘤）
--   ICD-9 : 196/197/198/199
--   注：主脚本 advanced_lung_cancer = 转移编码 OR 笔记确认IV期；
--       你的库 mimiciv_note 未导入，笔记项全为 0，故此处=只按转移编码。
--   ★硬锚点：本段结果必须 = 1146（主分析队列 v_ana_advanced_nsclc）
-- ============================================================================
DROP TABLE IF EXISTS flow_s4_advanced;
CREATE TABLE flow_s4_advanced AS
WITH met AS (
  SELECT subject_id,
         MAX(CASE WHEN icd_version = 10 AND (trim(icd_code) LIKE 'C77%'
                  OR trim(icd_code) LIKE 'C78%' OR trim(icd_code) LIKE 'C79%') THEN 1
                  WHEN icd_version = 9 AND (trim(icd_code) LIKE '196%'
                  OR trim(icd_code) LIKE '197%' OR trim(icd_code) LIKE '198%'
                  OR trim(icd_code) LIKE '199%') THEN 1 ELSE 0 END) AS dx_met_any
  FROM mimiciv_hosp.diagnoses_icd
  GROUP BY subject_id
)
SELECT s3.*, COALESCE(m.dx_met_any,0) AS dx_met_any
FROM flow_s3_lung_timed s3
LEFT JOIN met m ON m.subject_id = s3.subject_id
WHERE COALESCE(m.dx_met_any,0) = 1;

SELECT 'S4 晚期(有远处转移编码)（主队列）' AS step, count(*) AS n_subjects,
       (SELECT count(*) FROM flow_s3_lung_timed) - count(*) AS removed_no_metastasis_code,
       CASE WHEN count(*) = 1146 THEN 'OK =1146' ELSE '!! 不等于1146，需排查' END AS check_anchor
FROM flow_s4_advanced;


-- ============================================================================
-- 【段 6】关于“排除小细胞肺癌(SCLC)”的说明（当前版本剔除 0，不是错误）
--   主视图 v_ana_advanced_nsclc 还要求 COALESCE(note_sclc,0)=0，即排除笔记
--   NLP 识别的小细胞癌。但 ICD 诊断编码 C34/162 本身【不区分组织学分型】，
--   分型只能靠出院记录病理文本(note)。你的 mimiciv_note 尚未导入 → note_sclc
--   全为 0 → 这一步当前不剔除任何人，S4=1146 即主队列。
--   等以后导入 note 并跑 NLP，这里才会真正剔掉 SCLC（数字会再变小）。
--   下面这条只在你已经建好 ana_lc_analysis 时可跑，用于确认 note 项确实全 0：
-- ============================================================================
-- SELECT count(*) AS total,
--        sum(note_sclc) AS n_sclc_note,
--        sum(note_stageiv_met) AS n_stageiv_note,
--        sum(note_adenocarcinoma) AS n_adenoca_note
-- FROM ana_lc_analysis;   -- 预期：total=1738，后三列当前都=0


-- ============================================================================
-- 【段 7】完整纳排漏斗表（跑完段1-5后执行；可直接誊进论文 Figure 1）
--   excluded_vs_prev = 相对上一步剔除人数；keep_pct = 占 S3 全肺癌队列比例
-- ============================================================================
WITH funnel AS (
  SELECT 0 AS ord, 'S0 全体患者首次ICU'            AS step,
         (SELECT count(*) FROM flow_s0_firsticu)   AS n, '基线：去重多次ICU入住' AS reason
  UNION ALL SELECT 1,'S1 成人(>=18)',
         (SELECT count(*) FROM flow_s1_adult),     '未成年(<18岁)'
  UNION ALL SELECT 2,'S2 曾诊断肺癌(C34/162)',
         (SELECT count(*) FROM flow_s2_lung),      '非肺癌/无肺癌诊断编码'
  UNION ALL SELECT 3,'S3 诊断不晚于首次ICU',
         (SELECT count(*) FROM flow_s3_lung_timed),'肺癌在首次ICU之后才确诊'
  UNION ALL SELECT 4,'S4 有远处转移(晚期,主队列)',
         (SELECT count(*) FROM flow_s4_advanced),  '无远处转移编码(局限/早期或未编码转移)'
)
SELECT step,
       n                                               AS included_n,
       lag(n) OVER (ORDER BY ord) - n                  AS excluded_vs_prev,
       reason                                          AS exclusion_reason
FROM funnel
ORDER BY ord;


-- ============================================================================
-- 【段 8】QA 自检（跑完后逐条看；任何一条不符合预期，把结果发我）
-- ============================================================================
-- Q1. 每张中间表必须“一人一行”：count(*) 与 count(DISTINCT subject_id) 相等
SELECT 'Q1 一人一行检查' AS check_item,
  (SELECT count(*) FROM flow_s0_firsticu)  AS s0_rows, (SELECT count(DISTINCT subject_id) FROM flow_s0_firsticu)  AS s0_distinct,
  (SELECT count(*) FROM flow_s3_lung_timed) AS s3_rows, (SELECT count(DISTINCT subject_id) FROM flow_s3_lung_timed) AS s3_distinct,
  (SELECT count(*) FROM flow_s4_advanced)  AS s4_rows, (SELECT count(DISTINCT subject_id) FROM flow_s4_advanced)  AS s4_distinct;
-- 期望：三对数字两两相等。

-- Q2. S0 里不应该存在“比 index_stay 更早的其他 ICU 住院”（验证首次取值正确），期望 cnt=0
SELECT count(*) AS earlier_stay_should_be_0
FROM flow_s0_firsticu s
WHERE EXISTS (
  SELECT 1 FROM mimiciv_icu.icustays i
  WHERE i.subject_id = s.subject_id AND i.stay_id <> s.index_stay_id AND i.intime < s.intime);

-- Q3. 被“诊断时间晚于ICU”剔除的人（段4剔除项），确认方向确实是 first_lung_admittime > intime
SELECT count(*) AS removed_by_timing_should_match_step4
FROM flow_s2_lung
WHERE first_lung_admittime > intime;
-- 期望：= S2人数 - 1738（与漏斗段4“本步剔除数”一致）。

-- Q4. 段5剔除数核对：S3 中没有任何转移编码的人，期望 = 1738-1146 = 592
SELECT count(*) AS no_metastasis_should_be_592
FROM flow_s3_lung_timed s3
WHERE NOT EXISTS (
  SELECT 1 FROM mimiciv_hosp.diagnoses_icd d
  WHERE d.subject_id = s3.subject_id
    AND ( (d.icd_version=10 AND (trim(d.icd_code) LIKE 'C77%' OR trim(d.icd_code) LIKE 'C78%' OR trim(d.icd_code) LIKE 'C79%'))
       OR (d.icd_version=9  AND (trim(d.icd_code) LIKE '196%' OR trim(d.icd_code) LIKE '197%' OR trim(d.icd_code) LIKE '198%' OR trim(d.icd_code) LIKE '199%')) )
);

-- Q5（可选，更精确年龄）若你装了 mimiciv_derived.age，核对用 anchor_age 判成年是否有误判，期望 diff_subjects=0
-- SELECT count(*) AS adult_misclassified_should_be_0
-- FROM flow_s0_firsticu s
-- JOIN mimiciv_derived.age a ON a.stay_id = s.index_stay_id
-- WHERE (s.anchor_age >= 18) <> (a.age >= 18);
