/*==============================================================================
  07_additional_analyses.do
  <STUDY NAME>  |  CPRD Aurum  |  ISAC/REC protocol <PROTOCOL ID>

  Additional analyses requested at peer review (revision 2).
  Run after 06_mace_v2.do. Uses its saved files; nothing in 06 is changed.

    Section A  Analysis populations: flow counts for the Figure 1 MACE branch
               and N / events for every saved model     
    Section B  MACE-5 components: first-event distribution and cause-specific
               HRs by prescribing and trajectory      
    Section C  Included vs excluded from the trajectory models (SMDs) 
    Section D  Incident diabetes: >=12-month registration look-back and
               diabetes recorded in HES before diagnosis
    Section E  Obesity at diagnosis: % BMI-confirmed, % coded only after
               diagnosis                                  
    Section F  Attrition: follow-up and % contributing measurements among
               patients with potential follow-up         
    Section G  Calendar period: prescribing by diagnosis period; MACE models
               adjusted for period               
    Section H  Primary prevention: excluding baseline IHD, HF, PVD 
    Section I  Glucose-lowering drug classes by diagnosis period    
    Section J  Time to intensification after two consecutive
               HbA1c >= 58 mmol/mol                                 


  INPUT   baseline_final.dta, escalation_analysis.dta         
          hba1c_long.dta, bmi_long.dta,
          hba1c_trajectories.dta, bmi_trajectories.dta       
          hba1c_trajectories.dta, bmi_trajectories.dta       
          mace_analytic_full.dta, mace_incident_analysis.dta    
          $MACE_OUT/*.ster                                      
          raw_hes_diagnosis_extract.dta, censoring_dates.dta   

  OUTPUT  $MACE_OUT/07_results.dta / .xlsx  (one row per HR)
          $MACE_OUT/07_*.dta                 (descriptive tables)
==============================================================================*/

if "$root" == "" do "00_config.do"   // run from the repo root, or edit to an absolute path

capture log close _all
log using "$logdir/07_additional_analyses.log", replace text

global MACE_OUT "$longfmt/mace_results"
global ADJ      $COVARS c.engagement c.c_hba c.c_bmi
global BASEFILE "baseline_final.dta"
global HBA_LONG "hba1c_long.dta"
global BMI_LONG "bmi_long.dta"
global TVAR     "t_years"

*--- variable names to check against your files (sections skip if absent) ---*
global REGSTART  "regstartdate"     // CPRD patient registration start
global REG_FILE  "$censor/censoring_dates.dta"   // file holding it if not in the baseline file
global OBDATE    "obesity_date"     // date of first obesity code
global DRUG1     "drug1_class"      // class of first glucose-lowering drug
global PVD       "pvd_prev"         // peripheral vascular disease at baseline
global ETH_ASIAN 2                  // ethnicity code for South Asian  (CHECK)
global ETH_BLACK 3                  // ethnicity code for Black        (CHECK)

*--- run switches ---*
global RUN_ATTR_MIXED 1             // F: refit trajectory model in 2005-2013 subset
global CLASSES  metformin su insulin glp sglt2 dppiv tzd   // *_first dates in M4c
global RXFILE   "escalation_analysis.dta"
global CUT      58                  // J: HbA1c intensification threshold (mmol/mol)

cd "$longfmt"

*==============================================================================
*  Programs
*==============================================================================

* incident MACE cohort, indeterminate sex dropped (as in every 06 model)
capture program drop usemace
program define usemace
    use "mace_incident_analysis.dta", clear
    drop if gender == 3
end

capture program drop st5
program define st5
    stset exit_date, id(patid) origin(time diag_date) failure(failure == 1) scale(365.25)
end

* post HRs for prescribing and trajectory terms from the last stcox
capture program drop postcox
program define postcox
    args pf label
    foreach c in 1.ever_any_drug 2.hba1c_trajectory 3.hba1c_trajectory ///
                 2.bmi_trajectory 3.bmi_trajectory 1.any_missing {
        capture local b = _b[`c']
        if _rc continue
        local se = _se[`c']
        if `se' == 0 | missing(`se') continue
        post `pf' ("`label'") ("`c'") (e(N_sub)) (e(N_fail)) ///
            (exp(`b')) (exp(`b' - 1.96*`se')) (exp(`b' + 1.96*`se')) ///
            (2 * normal(-abs(`b'/`se')))
    }
end

* prescribing model + HbA1c and BMI trajectory models on the current data
capture program drop runset
program define runset
    args pf label extra
    quietly stcox i.ever_any_drug $ADJ `extra', efron
    postcox `pf' "`label' | prescribing"
    foreach t in hba1c_trajectory bmi_trajectory {
        quietly stcox i.`t' i.ever_any_drug $ADJ `extra' if !missing(`t'), efron
        postcox `pf' "`label' | `t'"
    }
end

* standardised mean differences between two groups (group==1 minus group==0)
capture program drop smdtab
program define smdtab
    syntax , Group(varname) Saving(string) [CONT(varlist) CAT(varlist)]
    tempname h
    postfile `h' str32 variable str40 level double(val0 sd0 val1 sd1 smd) ///
        using "`saving'", replace
    foreach v of local cont {
        quietly summarize `v' if `group' == 0
        local m0 = r(mean)
        local s0 = r(sd)
        quietly summarize `v' if `group' == 1
        local m1 = r(mean)
        local s1 = r(sd)
        post `h' ("`v'") ("mean (SD)") (`m0') (`s0') (`m1') (`s1') ///
            ((`m1' - `m0') / sqrt((`s1'^2 + `s0'^2) / 2))
    }
    foreach v of local cat {
        quietly levelsof `v', local(levs)
        if "`levs'" == "0 1" local levs "1"
        foreach l of local levs {
            local lab : label (`v') `l'
            tempvar d
            gen byte `d' = (`v' == `l') if !missing(`v')
            quietly summarize `d' if `group' == 0
            local p0 = r(mean)
            quietly summarize `d' if `group' == 1
            local p1 = r(mean)
            local den = sqrt((`p1'*(1 - `p1') + `p0'*(1 - `p0')) / 2)
            post `h' ("`v'") ("`lab' (%)") (100*`p0') (.) (100*`p1') (.) ///
                (cond(`den' > 0, (`p1' - `p0') / `den', .))
            drop `d'
        }
    }
    postclose `h'
    preserve
        use "`saving'", clear
        format val0 sd0 val1 sd1 %9.1f
        format smd %6.2f
        list, clean noobs abbreviate(12)
    restore
end

* convert string dates in place (DMY or YMD)
capture program drop fixdate
program define fixdate
    args v
    capture confirm string variable `v'
    if !_rc {
        gen double `v'_d = date(`v', "DMY")
        replace `v'_d = date(`v', "YMD") if missing(`v'_d)
        format `v'_d %td
        drop `v'
        rename `v'_d `v'
    }
end

* key counts for the summary: cnt "label" value
capture program drop cnt
program define cnt
    args label value
    post $CNT ("`label'") (`value')
end
tempname C
global CNT `C'
postfile `C' str70 item double value using "$MACE_OUT/07_counts.dta", replace

tempname R
postfile `R' str80 analysis str24 term double(n events hr lci uci p) ///
    using "$MACE_OUT/07_results.dta", replace


/*==============================================================================
  A. ANALYSIS POPULATIONS
==============================================================================*/

di as txt _n "{hline 78}" _n "A: Analysis populations" _n "{hline 78}"

use "$BASEFILE", clear
quietly count
di as txt "  Full cohort                         : " r(N)
cnt "A. Full cohort" r(N)
quietly count if hes_linked != 1
di as txt "  Not eligible for HES/ONS linkage    : " r(N)
cnt "A. Not eligible for HES/ONS linkage" r(N)

use "mace_analytic_full.dta", clear
quietly count
di as txt "  Linkage-eligible, valid dates       : " r(N)
cnt "A. Linkage-eligible, valid dates" r(N)
quietly count if prevalent_mace == 1 & days_to_mace < 0
di as txt "  MACE-5 before diagnosis             : " r(N)
cnt "A. MACE-5 before diagnosis" r(N)
quietly count if prevalent_mace == 1 & days_to_mace >= 0
di as txt "  MACE-5 within $PREVALENT_MACE_DAYS days of diagnosis : " r(N)
cnt "A. MACE-5 within 90 days of diagnosis" r(N)
quietly count if prevalent_mace == 0 & gender == 3
di as txt "  Indeterminate sex                   : " r(N)
cnt "A. Indeterminate sex" r(N)

usemace
st5
quietly count
di as txt "  Incident MACE cohort                : " r(N)
cnt "A. Incident MACE cohort" r(N)
quietly count if _st == 0
di as txt "  of whom no follow-up time           : " r(N)
cnt "A. of whom no follow-up time" r(N)
quietly count if _st == 1
di as txt "  Contributing to analyses           : " r(N)
cnt "A. Contributing to analyses" r(N)
quietly count if _st == 1 & _d == 1
di as txt "  MACE-5 events                       : " r(N)
cnt "A. MACE-5 events" r(N)
quietly count if _st == 1 & !missing(baseline_hba1c, baseline_bmi)
di as txt "  Complete baseline HbA1c and BMI     : " r(N)
cnt "A. Complete baseline HbA1c and BMI" r(N)
quietly count if _st == 1 & !missing(hba1c_trajectory)
di as txt "  With HbA1c trajectory               : " r(N)
cnt "A. With HbA1c trajectory" r(N)
quietly count if _st == 1 & !missing(bmi_trajectory)
di as txt "  With BMI trajectory                 : " r(N)
cnt "A. With BMI trajectory" r(N)

*--- N and events for every model saved by 06 ---*
local files : dir "$MACE_OUT" files "*.ster"
tempname A
postfile `A' str40 model str12 cmd double(n events) using "$MACE_OUT/07_model_ns.dta", replace
foreach f of local files {
    quietly estimates use "$MACE_OUT/`f'"
    local n = cond(!missing(e(N_sub)), e(N_sub), e(N))
    local ev = e(N_fail)
    post `A' ("`f'") ("`e(cmd)'") (`n') (`ev')
}
postclose `A'
preserve
    use "$MACE_OUT/07_model_ns.dta", clear
    format n events %9.0fc
    sort model
    list, clean noobs
restore


/*==============================================================================
  B. MACE-5 COMPONENTS
  Cause-specific: each component is the event if it was the first MACE-5
  event; a first event of another type censors at that date. Unstable
  angina and MI are reported separately within ACS.
==============================================================================*/

di as txt _n "{hline 78}" _n "B: MACE-5 components" _n "{hline 78}"

usemace
st5
di as txt "First MACE-5 event type:"
tab mace_type if _d == 1, sort
tab acs_subtype if _d == 1 & mace_type == "ACS"
foreach t in hba1c_trajectory bmi_trajectory {
    di as txt _n "First event type by `t':"
    tab mace_type `t' if _d == 1, col
}

gen str16 comp = ""
replace comp = "MI"              if mace_type == "ACS" & acs_subtype == "MI"
replace comp = "Unstable angina" if mace_type == "ACS" & acs_subtype == "Unstable angina"
replace comp = "Stroke"          if mace_type == "Stroke"
replace comp = "Heart failure"   if mace_type == "Heart failure"
replace comp = "TIA"             if mace_type == "TIA"
replace comp = "CV death"        if mace_type == "CV death"
save "mace_components_tmp.dta", replace

* ACS = MI + unstable angina (the MACE-5 component); MI alone = MACE-3 component
foreach c in "ACS" "MI" "Unstable angina" "Stroke" "Heart failure" "TIA" "CV death" {
    use "mace_components_tmp.dta", clear
    if "`c'" == "ACS" gen byte fc = (failure == 1 & mace_type == "ACS")
    else              gen byte fc = (failure == 1 & comp == "`c'")
    stset exit_date, id(patid) origin(time diag_date) failure(fc == 1) scale(365.25)
    di as txt _n "--- `c' ---"
    stptime, per(1000)
    cnt "B. `c': first-event count" r(failures)
    cnt "B. `c': rate per 1,000 PY" r(rate)
    runset `R' "Component: `c'"
}
erase "mace_components_tmp.dta"


/*==============================================================================
  C. INCLUDED VS EXCLUDED FROM THE TRAJECTORY MODELS (full cohort)
==============================================================================*/

di as txt _n "{hline 78}" _n "C: Included vs excluded from trajectory models" _n "{hline 78}"

use "$BASEFILE", clear
merge 1:1 patid using "escalation_analysis.dta", keepusing(ever_any_drug) keep(master match) nogen
replace ever_any_drug = 0 if missing(ever_any_drug)
gen diagnosis_year = year(baseline)
capture confirm string variable ethnicity
if !_rc {
    encode ethnicity, gen(eth_n)
    drop ethnicity
    rename eth_n ethnicity
}

foreach s in hba1c bmi {
    preserve
        merge 1:1 patid using "`s'_trajectories.dta", keepusing(patid) keep(master match)
        gen byte in_traj = (_merge == 3)
        drop _merge
        di as txt _n "`s' trajectory model: excluded (0) vs included (1)"
        tab in_traj
        smdtab, group(in_traj) saving("$MACE_OUT/07_traj_included_`s'.dta") ///
            cont(age engagement diagnosis_year baseline_hba1c baseline_bmi) ///
            cat(gender ethnicity smoking_status imd ever_any_drug ihd_prev hf_prev ///
                af_prev htn_prev copd_prev highchol_prev ckd_prev)
    restore
}


/*==============================================================================
  D. INCIDENT DIABETES: LOOK-BACK AND HES DIABETES BEFORE DIAGNOSIS
==============================================================================*/

di as txt _n "{hline 78}" _n "D: Incident diabetes definition" _n "{hline 78}"

*--- D1: registration start ---*
use "$BASEFILE", clear
capture confirm variable $REGSTART
if _rc {
    capture merge 1:1 patid using "$REG_FILE", keepusing($REGSTART) keep(master match) nogen
}
capture confirm variable $REGSTART
local have_reg = !_rc
if `have_reg' {
    fixdate $REGSTART
    gen double lookback_days = baseline - $REGSTART
    summarize lookback_days, detail
    gen byte lookback12 = lookback_days >= 365 if !missing(lookback_days)
    tab lookback12, missing
    keep patid lookback_days lookback12
    tempfile reg
    save `reg', replace
}
else di as error "  $REGSTART not found - set global REGSTART; look-back skipped."

*--- D2: diabetes recorded in HES before the index date ---*
use "$linked/raw_hes_diagnosis_extract.dta", clear
keep if inlist(substr(icd, 1, 3), "E10", "E11", "E12", "E13", "E14")
local have_hesdm = (_N > 0)
if `have_hesdm' {
    gen double dm_date = daily(epistart, "YMD")
    collapse (min) hes_dm_first = dm_date, by(patid)
    format hes_dm_first %td
    tempfile hesdm
    save `hesdm', replace
}
else di as error "  No E10-E14 codes in the HES extract - HES check skipped."

*--- D3: rerun MACE models in the restricted cohorts ---*
usemace
gen byte keep_lb = 1
gen byte keep_hes = 1
if `have_reg' {
    merge 1:1 patid using `reg', keep(master match) nogen
    replace keep_lb = (lookback12 == 1)
}
if `have_hesdm' {
    merge 1:1 patid using `hesdm', keep(master match) nogen
    replace keep_hes = !(hes_dm_first < diag_date)
    di as txt "  Diabetes in HES before index date:"
    tab keep_hes
    quietly count if keep_hes == 0
    cnt "D. Incident MACE cohort: diabetes in HES before diagnosis" r(N)
}
st5
if `have_reg' {
    preserve
        keep if keep_lb == 1
        runset `R' "Registration >=12 months before diagnosis"
    restore
}
if `have_hesdm' {
    preserve
        keep if keep_hes == 1
        runset `R' "No HES diabetes before diagnosis"
    restore
}
if `have_reg' & `have_hesdm' {
    preserve
        keep if keep_lb == 1 & keep_hes == 1
        runset `R' "Look-back >=12 months and no HES diabetes"
    restore
}


/*==============================================================================
  E. OBESITY AT DIAGNOSIS
  BMI-confirmed: baseline BMI (closest within +/-90 days) >= 30, or >= 27.5
  for South Asian and Black ethnicity (NICE).
==============================================================================*/

di as txt _n "{hline 78}" _n "E: Obesity at diagnosis" _n "{hline 78}"

use "$BASEFILE", clear
* ethnicity is numeric and unlabelled: CHECK these codes against your 02 coding
di as txt "  Ethnicity codes (check South Asian = $ETH_ASIAN, Black = $ETH_BLACK):"
tab ethnicity, missing
gen byte asian_black = inlist(ethnicity, $ETH_ASIAN, $ETH_BLACK)
gen double ob_cut = cond(asian_black, 27.5, 30)
gen byte bmi_confirmed = baseline_bmi >= ob_cut if !missing(baseline_bmi)

quietly count if !missing(baseline_bmi)
di as txt "  Baseline BMI recorded: " r(N)
cnt "E. Baseline BMI recorded (any value)" r(N)
tab bmi_confirmed
quietly summarize bmi_confirmed
cnt "E. BMI recorded within 90 days: n" r(N)
cnt "E. BMI-confirmed obesity (%)" 100*r(mean)
summarize baseline_bmi, detail
cnt "E. Baseline BMI: mean" r(mean)
cnt "E. Baseline BMI: median" r(p50)

capture confirm variable $OBDATE
if !_rc {
    fixdate $OBDATE
    gen byte ob_coded_after = $OBDATE > baseline if !missing($OBDATE)
    di as txt _n "  Obesity first coded after diagnosis (1) vs before/at (0):"
    tab ob_coded_after, missing
    di as txt "  ...and of those coded after, BMI-confirmed:"
    tab bmi_confirmed if ob_coded_after == 1
}
else di as error "  $OBDATE not found - set global OBDATE; coded-after % skipped."


/*==============================================================================
  F. ATTRITION
  Among patients whose potential follow-up reached year k, the % with at least
  one measurement in that year (k-0.5 to k+0.5). Separates administrative
  censoring from loss of monitoring.
==============================================================================*/

di as txt _n "{hline 78}" _n "F: Attrition and follow-up" _n "{hline 78}"

use "$BASEFILE", clear
merge 1:1 patid using "$censor/censoring_dates.dta", keep(master match) nogen
capture rename regenddate dereg
foreach v in dereg lcd death_date {
    capture fixdate `v'
}
gen double fu_end = baseline + $FOLLOWUP_DAYS
foreach v in dereg lcd death_date {
    capture replace fu_end = min(fu_end, `v') if !missing(`v')
}
gen double fu_years = (fu_end - baseline) / 365.25
di as txt "  Follow-up (years), full cohort:"
summarize fu_years, detail
cnt "F. Follow-up years, full cohort: median" r(p50)
cnt "F. Follow-up years, full cohort: p25" r(p25)
cnt "F. Follow-up years, full cohort: p75" r(p75)
gen diagnosis_year = year(baseline)
keep patid fu_years diagnosis_year
tempfile fu
save `fu', replace

tempname F
postfile `F' str6 measure int year double(n_potential n_measured pct) ///
    using "$MACE_OUT/07_attrition.dta", replace
foreach s in hba bmi {
    local f = cond("`s'" == "hba", "$HBA_LONG", "$BMI_LONG")
    use patid $TVAR using "`f'", clear
    gen int yr = round($TVAR)
    keep if inrange(yr, 1, 10)
    bysort patid yr: keep if _n == 1
    gen byte has = 1
    keep patid yr has
    reshape wide has, i(patid) j(yr)
    merge 1:1 patid using `fu', keep(using match) nogen
    forvalues k = 1/10 {
        capture confirm variable has`k'
        if _rc gen byte has`k' = .
        quietly count if fu_years >= `k' - 0.5
        local np = r(N)
        quietly count if fu_years >= `k' - 0.5 & has`k' == 1
        local nm = r(N)
        post `F' ("`s'") (`k') (`np') (`nm') (100 * `nm' / `np')
    }
}
postclose `F'
preserve
    use "$MACE_OUT/07_attrition.dta", clear
    format n_potential n_measured %9.0fc
    format pct %5.1f
    list, clean noobs sepby(measure)
restore

*--- population trajectory in patients diagnosed 2005-2013 (potential 10 y) ---*
if $RUN_ATTR_MIXED {
    foreach s in hba bmi {
        local f = cond("`s'" == "hba", "$HBA_LONG", "$BMI_LONG")
        local y = cond("`s'" == "hba", "hba1c", "bmi")
        use "`f'", clear
        merge m:1 patid using `fu', keepusing(diagnosis_year) keep(match) nogen
        keep if diagnosis_year <= 2013
        di as txt _n "`s': diagnosed 2005-2013"
        mixed `y' c.$TVAR || patid: $TVAR, covariance(unstructured) reml
        margins, at($TVAR = (0(1)10))
    }
}


/*==============================================================================
  G. CALENDAR PERIOD OF DIAGNOSIS
==============================================================================*/

di as txt _n "{hline 78}" _n "G: Calendar period" _n "{hline 78}"

capture program drop mkperiod
program define mkperiod
    args datevar
    gen byte period = 1 if year(`datevar') <= 2010
    replace period = 2 if inrange(year(`datevar'), 2011, 2016)
    replace period = 3 if year(`datevar') >= 2017 & !missing(`datevar')
    label define periodlab 1 "2005-2010" 2 "2011-2016" 3 "2017-2023", replace
    label values period periodlab
end

*--- G1: prescribing by period (full cohort) ---*
use "$BASEFILE", clear
merge 1:1 patid using "escalation_analysis.dta", keep(master match) nogen
replace ever_any_drug = 0 if missing(ever_any_drug)
merge 1:1 patid using `fu', keepusing(fu_years) keep(master match) nogen
mkperiod baseline

tab period
tab period ever_any_drug, row
forvalues k = 1/3 {
    local pl : label periodlab `k'
    quietly count if period == `k'
    cnt "G. `pl': patients" r(N)
    quietly summarize ever_any_drug if period == `k'
    cnt "G. `pl': ever prescribed (%)" 100*r(mean)
}
di as txt _n "Prescribed within 1 year, among patients with >=1 year follow-up:"
gen byte rx_1y = (ever_any_drug == 1 & years_to_drug1 <= 1) if fu_years >= 1
tab period rx_1y, row
forvalues k = 1/3 {
    local pl : label periodlab `k'
    quietly summarize rx_1y if period == `k'
    cnt "G. `pl': prescribed within 1 year (%)" 100*r(mean)
    quietly summarize years_to_drug1 if period == `k' & ever_any_drug == 1 & years_to_drug1 >= 0, detail
    cnt "G. `pl': years to first prescription, median" r(p50)
}
di as txt _n "Years to first prescription among prescribed (median, IQR):"
tabstat years_to_drug1 if ever_any_drug == 1 & years_to_drug1 >= 0, ///
    by(period) statistics(n p25 p50 p75) format(%5.2f)
capture confirm variable $DRUG1
if !_rc {
    di as txt _n "First drug class by period:"
    tab $DRUG1 period, col
}
else di as error "  $DRUG1 not found - set global DRUG1; class mix skipped."

*--- G2: MACE models with period as a covariate ---*
usemace
mkperiod diag_date
st5
runset `R' "Adjusted for diagnosis period" "i.period"

* trajectory association within each period (HbA1c)
forvalues k = 1/3 {
    quietly stcox i.hba1c_trajectory i.ever_any_drug $ADJ if period == `k' & !missing(hba1c_trajectory), efron
    postcox `R' "Diagnosis period `k' | hba1c_trajectory"
}

* same, with follow-up capped at 4 years in every period
stset exit_date, id(patid) origin(time diag_date) failure(failure == 1) scale(365.25) ///
    exit(time diag_date + 4*365.25)
forvalues k = 1/3 {
    quietly stcox i.hba1c_trajectory i.ever_any_drug $ADJ if period == `k' & !missing(hba1c_trajectory), efron
    postcox `R' "Diagnosis period `k', 4-year follow-up | hba1c_trajectory"
}

* formal test: does the HbA1c trajectory association differ by period?
st5
quietly stcox i.hba1c_trajectory##i.period i.ever_any_drug $ADJ if !missing(hba1c_trajectory), efron
testparm i.hba1c_trajectory#i.period
cnt "G. Trajectory x period interaction: chi2" r(chi2)
cnt "G. Trajectory x period interaction: p" r(p)


/*==============================================================================
  H. PRIMARY PREVENTION (no baseline IHD, HF or PVD)
==============================================================================*/

di as txt _n "{hline 78}" _n "H: Primary prevention" _n "{hline 78}"

usemace
gen byte prior_cvd = (ihd_prev == 1 | hf_prev == 1)
capture confirm variable $PVD
if !_rc replace prior_cvd = 1 if $PVD == 1
else di as error "  $PVD not found - primary prevention excludes IHD and HF only."
tab prior_cvd
quietly count if prior_cvd == 0
cnt "H. Primary-prevention cohort" r(N)
keep if prior_cvd == 0
st5
runset `R' "Primary prevention"


/*==============================================================================
  I. GLUCOSE-LOWERING DRUG CLASSES BY DIAGNOSIS PERIOD
  % of all patients with a first prescription of each class within 1 year of
  diagnosis (comparable across periods) and at any time (depends on follow-up).
==============================================================================*/

di as txt _n "{hline 78}" _n "I: Drug classes by diagnosis period" _n "{hline 78}"

use "$BASEFILE", clear
keep patid baseline
local fl ""
foreach c of global CLASSES {
    local fl "`fl' `c'_first"
}
merge 1:1 patid using "$RXFILE", keepusing(`fl') keep(master match) nogen
foreach c of global CLASSES {
    fixdate `c'_first
}
mkperiod baseline

forvalues k = 1/3 {
    local pl : label periodlab `k'
    foreach c of global CLASSES {
        quietly count if period == `k'
        local n = r(N)
        quietly count if period == `k' & !missing(`c'_first) & (`c'_first - baseline) <= 365.25
        cnt "I. `pl': `c' within 1 year (%)" 100*r(N)/`n'
        quietly count if period == `k' & !missing(`c'_first)
        cnt "I. `pl': `c' ever (%)" 100*r(N)/`n'
    }
}


/*==============================================================================
  J. TIME TO INTENSIFICATION AFTER PERSISTENT HbA1c >= $CUT mmol/mol
  Trigger : second of two consecutive HbA1c >= $CUT (first occurrence).
  Groups  : untreated -> first drug; monotherapy (one class started) ->
            second class. Patients already on >= 2 classes excluded.
  Follow-up from trigger, censored at death, deregistration, last practice
  data collection or 10 years after diagnosis. Proxy restriction for frailty
  and contraindications: age < 80 at trigger and no CKD.
==============================================================================*/

di as txt _n "{hline 78}" _n "J: Time to intensification" _n "{hline 78}"

*--- trigger ---*
use patid hba1c $TVAR baseline using "$HBA_LONG", clear
gen double mdate = round(baseline + $TVAR * 365.25)
format mdate %td
drop if missing(hba1c, mdate)
collapse (mean) hba1c, by(patid mdate)       // one value per day
sort patid mdate
by patid: gen byte trig = hba1c >= $CUT & hba1c[_n-1] >= $CUT & _n > 1
keep if trig == 1
by patid: keep if _n == 1
keep patid mdate
rename mdate trig_date
tempfile trig
save `trig', replace

*--- follow-up end, age, CKD, prescribing ---*
use "$BASEFILE", clear
local keepv patid baseline age ckd_prev
capture confirm variable death_date
if !_rc local keepv `keepv' death_date
keep `keepv'
merge 1:1 patid using "$censor/censoring_dates.dta", keep(master match) nogen
capture rename regenddate dereg
foreach v in dereg lcd death_date {
    capture fixdate `v'
}
gen double fu_end = baseline + $FOLLOWUP_DAYS
foreach v in dereg lcd death_date {
    capture replace fu_end = min(fu_end, `v') if !missing(`v')
}
local fl ""
foreach c of global CLASSES {
    local fl "`fl' `c'_first"
}
merge 1:1 patid using "$RXFILE", keepusing(`fl') keep(master match) nogen
foreach c of global CLASSES {
    fixdate `c'_first
}
merge 1:1 patid using `trig', keep(match) nogen
drop if trig_date >= fu_end
quietly count
cnt "J. Two consecutive HbA1c >= 58 within follow-up" r(N)

*--- treatment at trigger and intensification date ---*
gen byte n_started = 0
gen double next_date = .
foreach c of global CLASSES {
    replace n_started = n_started + 1 if `c'_first <= trig_date
    replace next_date = min(next_date, `c'_first) if `c'_first > trig_date & !missing(`c'_first)
}
gen byte group = min(n_started, 2)
label define grp 0 "Untreated" 1 "Monotherapy" 2 "Already >=2 classes", replace
label values group grp
tab group
quietly count if group == 2
cnt "J. Already on >=2 classes (excluded)" r(N)
drop if group == 2

gen byte event = !missing(next_date) & next_date <= fu_end
gen double exit = cond(event, next_date, fu_end)
gen double age_trig = age + (trig_date - baseline) / 365.25
gen double months_to_trig = (trig_date - baseline) / 30.4375
gen byte restricted = (age_trig < 80 & ckd_prev != 1)
mkperiod baseline

stset exit, id(patid) origin(time trig_date) failure(event == 1) scale(30.4375)
sts generate F = f

foreach g in 1 0 {
    local gl : label grp `g'
    foreach r in all restricted {
        local cond = cond("`r'" == "all", "group == `g'", "group == `g' & restricted == 1")
        quietly count if `cond' & _st == 1
        cnt "J. `gl' (`r'): n" r(N)
        quietly count if `cond' & _st == 1 & _d == 1
        cnt "J. `gl' (`r'): intensified" r(N)
        quietly stci if `cond', median
        cnt "J. `gl' (`r'): median months" r(p50)
        cnt "J. `gl' (`r'): median lower CI" r(lb)
        cnt "J. `gl' (`r'): median upper CI" r(ub)
        foreach t in 6 12 24 {
            quietly summarize F if `cond' & _t <= `t'
            cnt "J. `gl' (`r'): intensified by `t' months (%)" 100*r(max)
        }
    }
    forvalues k = 1/3 {
        local pl : label periodlab `k'
        quietly stci if group == `g' & period == `k', median
        cnt "J. `gl', `pl': median months" r(p50)
    }
    quietly summarize months_to_trig if group == `g', detail
    cnt "J. `gl': months diagnosis to trigger, median" r(p50)
    quietly summarize age_trig if group == `g', detail
    cnt "J. `gl': age at trigger, median" r(p50)
}



/*==============================================================================
  RESULTS
==============================================================================*/

postclose `R'
postclose `C'
log close


/*==============================================================================
  SUMMARY: everything needed for the response letter, in one short log
  ($logdir/07_SUMMARY.log). Aggregate results only - no patient-level data.
==============================================================================*/

log using "$logdir/07_SUMMARY.log", replace text

di as txt _n "{hline 78}" _n "07 SUMMARY" _n "{hline 78}"

di as txt _n "1. KEY COUNTS"
use "$MACE_OUT/07_counts.dta", clear
format value %12.2fc
list, clean noobs abbreviate(70)

di as txt _n "2. HAZARD RATIOS"
use "$MACE_OUT/07_results.dta", clear
format n events %9.0fc
format hr lci uci %5.2f
format p %6.3f
list, clean noobs abbreviate(10) sepby(analysis)
export excel using "$MACE_OUT/07_results.xlsx", firstrow(variables) replace

di as txt _n "3. N AND EVENTS FOR EVERY SAVED 06 MODEL"
use "$MACE_OUT/07_model_ns.dta", clear
format n events %9.0fc
sort model
list, clean noobs

foreach s in hba1c bmi {
    di as txt _n "4. INCLUDED (1) vs EXCLUDED (0) FROM `s' TRAJECTORY MODEL"
    use "$MACE_OUT/07_traj_included_`s'.dta", clear
    format val0 val1 %9.1f
    format smd %6.2f
    list variable level val0 val1 smd, clean noobs abbreviate(12)
}

di as txt _n "5. ATTRITION: % WITH A MEASUREMENT AMONG THOSE STILL FOLLOWABLE"
use "$MACE_OUT/07_attrition.dta", clear
format n_potential n_measured %9.0fc
format pct %5.1f
list, clean noobs sepby(measure)

log close
di as txt _n "07 complete. Share: $logdir/07_SUMMARY.log (or screenshots of it)."
