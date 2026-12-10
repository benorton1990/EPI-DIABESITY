/*==============================================================================
  06_mace_primary_sensitivity.do
  <STUDY NAME>  |  CPRD Aurum  |  ISAC/REC protocol <PROTOCOL ID>

  VERSION 2 (revision). Replaces 06_mace.do (version 1).
  MACE-5 outcomes, MACE-3, sensitivity analyses and missing data.

    Section 1   Build the MACE-5 event dataset (HES principal diagnosis + ONS
                CV death) and MACE-3 hospital dates
    Section 2   Build the analytic spine, apply the linkage restriction
    Section 3   Flag prevalent MACE
    Section 4   Overall incidence and Kaplan-Meier (Figure 6)
    Section 5   MACE by prescribing status: complete-case Cox
    Section 6   MACE by HbA1c / BMI trajectory, joint model, continuous slopes
    Section 7   Competing-risk (Fine-Gray) SHRs and adjusted cumulative incidence
    Section 8   Sensitivity: three-point MACE (MACE-3)
    Section 9   Sensitivity: pre-event trajectories
    Section 10  Sensitivity: two-year landmark (MACE-5 and MACE-3)
    Section 11  Sensitivity: confirmed obesity (BMI >= 30 within 90 days)
    Section 12  Sensitivity: time-varying prescribing
    Section 13  Sensitivity: trajectory thresholds
    Section 14  Missing data: complete vs missing baseline HbA1c / BMI
    Section 15  Multiple imputation


  INPUT   raw_hes_diagnosis_extract.dta, raw_ons_death_registration.dta  
          baseline_final.dta
          hba1c_long.dta, bmi_long.dta             
          hba1c_trajectories.dta, bmi_trajectories.dta  
          escalation_analysis.dta                    
          censoring_dates.dta
  OUTPUT  mace_events.dta, mace3_hosp_dates.dta, mace_analytic_full.dta,
          mace_incident_analysis.dta, mace_mi_imputed.dta,
          $MACE_OUT/*.ster, *.csv, *.png

  CODE FORMATS - do not make these uniform:
     HES  icd                     HAS a decimal:  "I20.0"
     ONS  s_underlying_cod_icd10  NO decimal:     "I219"
==============================================================================*/

if "$root" == "" do "00_config.do"   // run from the repo root, or edit to an absolute path

capture log close _all
log using "$logdir/06_mace_primary_sensitivity.log", replace text

*--- output folder for saved models and tables ---*
global MACE_OUT "$longfmt/mace_results"
capture mkdir "$MACE_OUT"

*--- analysis settings ---*
global HBA_LONG   "hba1c_long.dta"     // long file used to fit the 03 trajectory model
global BMI_LONG   "bmi_long.dta"
global TVAR       "t_years"            // years from index date
global IDXDATE    "baseline"           // index date in the long files (%td)
global LM_YEARS   2                    // landmark (years)
global OB_WINDOW  90                   // confirmed obesity: days from index date
global OB_CUT     30                   // confirmed obesity: BMI threshold
global ADJ        $COVARS c.engagement c.c_hba c.c_bmi

* trajectory model: must match 03 exactly (checked before Section 9)
global TRAJ_RHS c.t_years c.c_bbha c.c_bbmi ///
    i.gender c.age i.smoking_status i.imd c.engagement ///
    i.htn_prev i.ihd_prev i.copd_prev i.highchol_prev ///
    i.af_prev i.hf_prev i.ckd_prev

di as txt _n "{hline 78}"
di as txt "STEP 06 (primary_sensitivity): MACE outcomes"
di as txt "  ACS       : $ACS_PREFIX  $ACS_EXACT"
di as txt "  Stroke    : $STROKE_CODES"
di as txt "  HF        : $HF_CODES"
di as txt "  TIA       : $TIA_CODES  (excl. $TIA_EXCLUDE_ICD)"
di as txt "  CV death  : I-chapter, excl. $CVDEATH_EXCLUDE_ICD10"
di as txt "{hline 78}"

*--- trajectory classification relative to the cohort-average slope ---*
capture program drop classify_traj
program define classify_traj
    args slope out
    gen byte `out' = .
    replace `out' = 1 if `slope' < -$TRAJ_CUT                    & !missing(`slope')
    replace `out' = 2 if inrange(`slope', -$TRAJ_CUT, $TRAJ_CUT) & !missing(`slope')
    replace `out' = 3 if `slope' >  $TRAJ_CUT                    & !missing(`slope')
    label define trajlab 1 "Improving" 2 "Stable" 3 "Worsening", replace
    label values `out' trajlab
end

*--- standard stset for MACE-5 and MACE-3 ---*
capture program drop st5
program define st5
    stset exit_date, id(patid) origin(time diag_date) failure(failure == 1) scale(365.25)
end
capture program drop st3
program define st3
    stset exit3, id(patid) origin(time diag_date) failure(failure3 == 1) scale(365.25)
end


/*==============================================================================
  1. BUILD THE MACE-5 EVENT DATASET AND MACE-3 HOSPITAL DATES
==============================================================================*/

cd "$linked"

*--- 1.1: HES hospitalisations, principal diagnosis only ---*
use "raw_hes_diagnosis_extract.dta", clear
keep if d_order == 1

gen byte acs_mi = 0
foreach c of global ACS_PREFIX {
    replace acs_mi = 1 if substr(icd,1,3) == "`c'"
}
gen byte acs_ua = 0
foreach c of global ACS_EXACT {
    replace acs_ua = 1 if icd == "`c'"
}
gen byte acs = (acs_mi == 1 | acs_ua == 1)

gen byte stroke = 0
foreach c of global STROKE_CODES {
    replace stroke = 1 if substr(icd,1,3) == "`c'"
}

gen byte hf = 0
foreach c of global HF_CODES {
    replace hf = 1 if substr(icd,1,3) == "`c'"
}

gen byte tia = 0
foreach c of global TIA_CODES {
    replace tia = 1 if substr(icd,1,3) == "`c'"
}
foreach c of global TIA_EXCLUDE_ICD {
    replace tia = 0 if icd == "`c'"
}

*--- fail loudly rather than silently producing an empty component ---*
di as txt _n "Principal-diagnosis record counts:"
foreach pair in "acs_mi ACS_PREFIX" "acs_ua ACS_EXACT" "stroke STROKE_CODES" ///
                "hf HF_CODES" "tia TIA_CODES" {
    local v : word 1 of `pair'
    local g : word 2 of `pair'
    quietly count if `v' == 1
    di as txt "  `v': " r(N)
    if r(N) == 0 & trim("${`g'}") != "" {
        di as error "STOP: `v' matched zero records but codes were specified."
        di as error "HES codes carry decimals (I20.0) - check the match type."
        exit 459
    }
}
keep if acs == 1 | stroke == 1 | hf == 1 | tia == 1

gen double epistart_date = daily(epistart, "YMD")
format epistart_date %td
drop if missing(epistart_date)

*--- 1.2: MACE-3 hospital dates (MI = ACS_PREFIX only; unstable angina excluded) ---*
preserve
    keep if acs_mi == 1 | stroke == 1
    bysort patid: egen double first_mi_date     = min(cond(acs_mi == 1, epistart_date, .))
    bysort patid: egen double first_stroke_date = min(cond(stroke == 1, epistart_date, .))
    bysort patid: keep if _n == 1
    keep patid first_mi_date first_stroke_date
    format first_mi_date first_stroke_date %td
    save "$linked/mace3_hosp_dates.dta", replace
    di as txt "MACE-3 hospital patients: " _N
restore

*--- component priority and ACS sub-priority, for same-date ties ---*
gen byte prio  = cond(acs, 1, cond(stroke, 2, cond(hf, 3, 4)))
gen byte prio2 = cond(acs_mi, 1, 2)

gen str15 mace_type = ""
replace mace_type = "ACS"           if prio == 1
replace mace_type = "Stroke"        if prio == 2
replace mace_type = "Heart failure" if prio == 3
replace mace_type = "TIA"           if prio == 4

gen str15 acs_subtype = ""
replace acs_subtype = "MI"              if prio == 1 & acs_mi == 1
replace acs_subtype = "Unstable angina" if prio == 1 & acs_mi == 0 & acs_ua == 1

rename epistart_date mace_hosp_date
bysort patid (mace_hosp_date prio prio2): keep if _n == 1

keep patid mace_hosp_date mace_type acs_subtype acs acs_mi acs_ua stroke hf tia
rename mace_hosp_date first_hosp_mace_date
tempfile hes_mace
save `hes_mace', replace
di as txt "HES MACE patients: " _N

*--- 1.3: ONS cardiovascular death ---*
use "raw_ons_death_registration.dta", clear

capture confirm variable s_underlying_cod_icd10
if _rc {
    di as error "STOP: s_underlying_cod_icd10 not found - check variable name in this extract."
    exit 111
}
capture confirm variable reg_date_of_death
if _rc {
    di as error "STOP: reg_date_of_death not found - check variable name in this extract."
    exit 111
}

*--- death date: raw field is str10, "YYYY-MM-DD" ---*
gen double death_date = daily(reg_date_of_death, "YMD")
format death_date %td
quietly count if !missing(reg_date_of_death) & missing(death_date)
if r(N) > 0 {
    di as error "WARNING: " r(N) " non-missing reg_date_of_death failed to parse as YMD."
}

*--- cv_death: any I-chapter underlying cause, excluding I80-I89, I95, I99 ---*
gen byte cv_death = 0
replace cv_death = 1 if substr(s_underlying_cod_icd10, 1, 1) == "I"
quietly count if cv_death == 1
di as txt _n "CV deaths, before exclusions: " r(N)
if r(N) == 0 {
    di as error "STOP: cv_death matched zero records - check ICD-10 field format."
    exit 459
}
foreach c of global CVDEATH_EXCLUDE_ICD10 {
    replace cv_death = 0 if substr(s_underlying_cod_icd10, 1, 3) == "`c'"
}
quietly count if cv_death == 1
di as txt "CV deaths, final (excl. $CVDEATH_EXCLUDE_ICD10): " r(N)

gen double cv_death_date = death_date if cv_death == 1
collapse (min) cv_death_date death_date, by(patid)
format cv_death_date death_date %td
tempfile cv_death
save `cv_death', replace

*--- 1.4: combine ---*
use `hes_mace', clear
merge 1:1 patid using `cv_death', nogen

egen double mace5_date = rowmin(first_hosp_mace_date cv_death_date)
format mace5_date %td

gen byte cv_death_first = 0
replace cv_death_first = 1 if !missing(cv_death_date) & missing(first_hosp_mace_date)
replace cv_death_first = 1 if !missing(cv_death_date) & !missing(first_hosp_mace_date) ///
                            & cv_death_date <= first_hosp_mace_date

gen byte mace5_event = !missing(mace5_date)
replace mace_type   = "CV death" if cv_death_first == 1
replace acs_subtype = ""         if cv_death_first == 1

foreach v in acs acs_mi acs_ua stroke hf tia {
    replace `v' = 0 if missing(`v')
}

save "$linked/mace_events.dta", replace
di as txt _n "MACE-5 index event types:"
tab mace_type if mace5_event == 1


/*==============================================================================
  2. ANALYTIC SPINE
==============================================================================*/

cd "$longfmt"
use "baseline_final.dta", clear
flowcount "baseline cohort"

*--- 2.1: HES/ONS linkage restriction (cardiovascular analyses only) ---*
keep if hes_linked == 1
flowcount "linkage-eligible (MACE analysis cohort)"

*--- 2.2: prescribing ---*
merge 1:1 patid using "escalation_analysis.dta", ///
    keepusing(years_to_drug1 first_drug_date ever_any_drug) keep(master match) nogen
replace ever_any_drug = 0 if missing(ever_any_drug)

*--- 2.3: trajectories ---*
merge 1:1 patid using "hba1c_trajectories.dta", ///
    keepusing(trajectory b_slope indiv_slope) keep(master match) nogen
rename (trajectory b_slope indiv_slope) (hba1c_trajectory hba1c_b_slope hba1c_indiv_slope)

merge 1:1 patid using "bmi_trajectories.dta", ///
    keepusing(trajectory b_slope indiv_slope) keep(master match) nogen
rename (trajectory b_slope indiv_slope) (bmi_trajectory bmi_b_slope bmi_indiv_slope)

*--- 2.4: MACE events and MACE-3 hospital dates ---*
merge 1:1 patid using "$linked/mace_events.dta", ///
    keepusing(mace5_date mace5_event mace_type acs_subtype acs acs_mi acs_ua ///
              stroke hf tia cv_death_date cv_death_first death_date) ///
    keep(master match) nogen
replace mace5_event = 0 if missing(mace5_event)

* components must be 0, not missing, or component -stset- calls silently
* exclude observations and each rate gets a different denominator
foreach v in acs acs_mi acs_ua stroke hf tia cv_death_first {
    replace `v' = 0 if missing(`v')
}
merge 1:1 patid using "$linked/mace3_hosp_dates.dta", keep(master match) nogen

*--- 2.5: censoring ---*
merge 1:1 patid using "$censor/censoring_dates.dta", keep(master match) nogen
capture rename regenddate dereg
confirm variable dereg          // errors if the rename did not fire

foreach v in dereg lcd mace5_date death_date {
    capture confirm string variable `v'
    if !_rc {
        gen double `v'_d = date(`v', "DMY")
        format `v'_d %td
        drop `v'
        rename `v'_d `v'
    }
}

*--- 2.6: time variables ---*
gen double diag_date = baseline
format diag_date %td
gen diagnosis_year = year(diag_date)
gen days_to_mace   = mace5_date - diag_date if !missing(mace5_date)
gen years_to_mace  = days_to_mace / 365.25

*--- 2.7: MACE-5 exit date and failure ---*
gen double study_end = diag_date + $FOLLOWUP_DAYS
gen double exit_date = study_end
foreach v in death_date dereg lcd mace5_date {
    replace exit_date = min(exit_date, `v') if !missing(`v')
}
format exit_date study_end %td

gen byte failure = 0
replace failure = 1 if !missing(mace5_date) & mace5_date >= diag_date & mace5_date <= exit_date

quietly count if !missing(mace5_date) & mace5_date < diag_date
di as txt "  FLOW | EXCLUDED, MACE before index date = " r(N)

*--- 2.8: MACE-3 date, exit and failure (HF and TIA are not events) ---*
egen double mace3_date = rowmin(first_mi_date first_stroke_date cv_death_date)
format mace3_date %td
gen double exit3 = study_end
foreach v in death_date dereg lcd mace3_date {
    replace exit3 = min(exit3, `v') if !missing(`v')
}
format exit3 %td
gen byte failure3 = !missing(mace3_date) & mace3_date >= diag_date & mace3_date <= exit3

gen str10 mace3_type = ""
replace mace3_type = "MI"       if failure3 == 1 & mace3_date == first_mi_date
replace mace3_type = "Stroke"   if failure3 == 1 & mace3_date == first_stroke_date & mace3_type == ""
replace mace3_type = "CV death" if failure3 == 1 & mace3_type == ""

drop if missing(diag_date) | missing(exit_date)
drop if exit_date < diag_date
flowcount "after removing invalid dates"

*--- 2.9: centred baseline covariates ---*
quietly summarize baseline_hba1c
gen c_hba = baseline_hba1c - r(mean)
quietly summarize baseline_bmi
gen c_bmi = baseline_bmi - r(mean)

save "mace_analytic_full.dta", replace


/*==============================================================================
  3. PREVALENT MACE
  MACE-5 before the index date was removed in 2.7; MACE-5 within
  $PREVALENT_MACE_DAYS days of the index date is also treated as prevalent.
==============================================================================*/

cd "$longfmt"
use "mace_analytic_full.dta", clear
gen byte prevalent_mace = (days_to_mace < $PREVALENT_MACE_DAYS) if !missing(days_to_mace)
replace prevalent_mace = 0 if missing(prevalent_mace)
quietly count if prevalent_mace == 1
di as txt "  FLOW | EXCLUDED, MACE before or within $PREVALENT_MACE_DAYS days of index = " r(N)
save "mace_analytic_full.dta", replace

drop if prevalent_mace == 1
flowcount "INCIDENT MACE ANALYSIS COHORT"

quietly count if gender == 3
di as txt "  FLOW | EXCLUDED, indeterminate sex = " r(N)
drop if gender == 3
flowcount "INCIDENT MACE COHORT (analysis denominator)"

save "mace_incident_analysis.dta", replace


/*==============================================================================
  4. OVERALL INCIDENCE AND KAPLAN-MEIER (Figure 6)
==============================================================================*/

cd "$longfmt"
use "mace_incident_analysis.dta", clear
st5

di as txt _n "Patients, events, person-years, rate per 1,000 PY:"
stptime, per(1000)
di as txt _n "Cumulative incidence (1 - KM) at 1, 5 and 10 years:"
sts list, at(1 5 9.99) failure

sts graph, ci ///
    risktable(0 1 2 3 4 5 6 7 8 9 9.99, size(vsmall) title("Number at risk", size(vsmall))) ///
    xtitle("Years from type 2 diabetes diagnosis", margin(medium)) ///
    ytitle("MACE-5-free survival (%)", margin(r+6)) xlabel(0(1)10) ///
    yscale(range(.80 1)) ylabel(.80 "80" .85 "85" .90 "90" .95 "95" 1.0 "100", angle(0)) ///
    plotopts(lcolor(navy) lwidth(medthick)) ciopts(color(navy%20) lwidth(none)) ///
    title("") legend(order(2 "Kaplan-Meier estimate" 1 "95% CI") size(small) ///
        region(lstyle(none)) ring(0) position(7) cols(1)) ///
    graphregion(color(white)) plotregion(color(white))
graph export "mace_km_overall.png", replace width(1200) height(900)

di as txt _n "Index event type:"
tab mace_type if _d == 1
tab acs_subtype if _d == 1 & mace_type == "ACS"

*--- component counts and rates on a common denominator ---*
di as txt _n "Component counts among incident MACE:"
foreach comp in acs acs_mi acs_ua stroke hf tia cv_death_first {
    quietly count if failure == 1 & `comp' == 1
    di as txt "  `comp': " r(N)
}
di as txt _n "Component rates per 1,000 person-years:"
foreach comp in acs stroke hf tia cv_death_first {
    quietly stset exit_date, id(patid) origin(time diag_date) ///
        failure(`comp' == 1) scale(365.25)
    quietly stptime, per(1000)
    di as txt "  `comp': " %6.3f r(rate)
}


/*==============================================================================
  5. MACE BY PRESCRIBING STATUS: COMPLETE-CASE COX
==============================================================================*/

cd "$longfmt"
use "mace_incident_analysis.dta", clear
st5

stptime, by(ever_any_drug) per(1000)
sts list, by(ever_any_drug) at(1 5 9.99) failure
sts test ever_any_drug

di as txt _n "Unadjusted:"
stcox i.ever_any_drug, nolog
estimates store cox_rx_unadj
estimates save "$MACE_OUT/cox_rx_unadj.ster", replace

di as txt _n "Adjusted (primary, complete case):"
stcox i.ever_any_drug $ADJ, nolog efron
estimates store cox_primary_cc
estimates save "$MACE_OUT/cox_primary_cc.ster", replace
estat phtest, detail


/*==============================================================================
  6. MACE BY TRAJECTORY
==============================================================================*/

cd "$longfmt"
foreach t in hba1c_trajectory bmi_trajectory {

    local lbl = cond("`t'" == "hba1c_trajectory", "HbA1c", "BMI")
    di as txt _n "{hline 60}"
    di as txt "MACE by `lbl' trajectory"
    di as txt "{hline 60}"

    use "mace_incident_analysis.dta", clear
    keep if !missing(`t')
    di as txt "  N: " _N
    st5

    stptime, by(`t') per(1000)
    sts list, at(1 5 9.99) by(`t') failure
    sts test `t'

    sts graph, by(`t') ///
        xtitle("Years from type 2 diabetes diagnosis", size(medium)) ///
        ytitle("MACE-free survival probability", size(medium)) ///
        legend(order(1 "Improving" 2 "Stable" 3 "Worsening") rows(1) position(6)) ///
        xlabel(0(2)10) ylabel(0.65(0.05)1.0, angle(horizontal)) ///
        risktable title("") ///
        graphregion(color(white)) plotregion(color(white)) scheme(s2color)
    graph export "mace_km_`t'.png", replace width(1200) height(900)

    stcox i.`t' i.ever_any_drug $ADJ, nolog efron
    estimates store cox_`t'
    estimates save "$MACE_OUT/cox_`t'.ster", replace
    estat phtest, detail

    stcox i.`t'##i.ever_any_drug $ADJ, nolog efron
    estimates store cox_`t'_int
    testparm i.`t'#i.ever_any_drug
}

*--- joint model: HbA1c and BMI trajectories together ---*
di as txt _n "Joint HbA1c + BMI trajectory model"
use "mace_incident_analysis.dta", clear
keep if !missing(hba1c_trajectory) & !missing(bmi_trajectory)
st5
stcox i.hba1c_trajectory i.bmi_trajectory i.ever_any_drug $ADJ, nolog efron
estimates store cox_combined
estimates save "$MACE_OUT/cox_combined.ster", replace
estat phtest, detail

*--- continuous slopes ---*
di as txt _n "Continuous slope dose-response"
use "mace_incident_analysis.dta", clear
st5
foreach s in hba1c_b_slope bmi_b_slope {
    di as txt _n "  `s':"
    summarize `s', detail
    stcox c.`s' i.ever_any_drug $ADJ, nolog efron
    estimates store cox_`s'
    estimates save "$MACE_OUT/cox_`s'.ster", replace
}
di as txt _n "  Non-linearity check (quadratic HbA1c slope):"
stcox c.hba1c_b_slope##c.hba1c_b_slope i.ever_any_drug $ADJ, nolog efron

di as txt _n "  Both slopes:"
stcox c.hba1c_b_slope c.bmi_b_slope i.ever_any_drug $ADJ, nolog efron
estimates store cox_bothslopes
estimates save "$MACE_OUT/cox_bothslopes.ster", replace


/*==============================================================================
  7. COMPETING RISK: FINE-GRAY SHRs AND ADJUSTED CUMULATIVE INCIDENCE

  Non-cardiovascular deaths count as competing events only if they occur
  within follow-up (on or before exit_date); deaths after the follow-up cap
  are not treated as competing events.
  Adjusted cumulative incidence is from -stcurve- with covariates at their
  means (the default).
  NOTE: -stcrreg- is O(n^2) and takes several hours per model on this cohort.
==============================================================================*/

cd "$longfmt"
foreach t in hba1c_trajectory bmi_trajectory {

    use "mace_incident_analysis.dta", clear
    keep if !missing(`t')

    gen byte cr_event = 0
    replace cr_event = 1 if failure == 1
    replace cr_event = 2 if failure == 0 & !missing(death_date) & death_date <= exit_date

    stset exit_date, id(patid) origin(time diag_date) failure(cr_event == 1) scale(365.25)
    stcrreg i.`t' i.ever_any_drug $ADJ, compete(cr_event == 2)
    estimates store crr_`t'
    estimates save "$MACE_OUT/crr_`t'.ster", replace

    stcurve, cif at(`t' = (1 2 3)) ///
        outfile("$MACE_OUT/cif_`t'", replace) ///
        ytitle("Cumulative MACE incidence") ///
        xtitle("Years from type 2 diabetes diagnosis") ///
        legend(order(1 "Improving" 2 "Stable" 3 "Worsening"))

    preserve
        use "$MACE_OUT/cif_`t'.dta", clear
        foreach y in 5 10 {
            gen d`y' = abs(_t - `y')
            sort d`y'
            di as txt "  adjusted CIF at `y' years (improving, stable, worsening):"
            list _t ci1 ci2 ci3 in 1, clean noobs
        }
    restore
}


/*==============================================================================
  8. SENSITIVITY: THREE-POINT MACE (MI, STROKE, CV DEATH)
  Same incident cohort as MACE-5. HF and TIA are not events; non-CV death
  censors (cause-specific).
==============================================================================*/

cd "$longfmt"
use "mace_incident_analysis.dta", clear
st3

di as txt _n "MACE-3 vs MACE-5 events (rows = MACE-3):"
tab failure3 failure
tab mace3_type if failure3 == 1
stptime, per(1000)
sts list, at(1 5 9.99) failure

stcox i.ever_any_drug $ADJ, nolog efron
estimates store cox3_primary
estimates save "$MACE_OUT/cox3_primary.ster", replace

foreach t in hba1c_trajectory bmi_trajectory {
    di as txt _n "--- MACE-3 by `t' ---"
    use "mace_incident_analysis.dta", clear
    keep if !missing(`t')
    st3
    stptime, by(`t') per(1000)
    stcox i.`t' i.ever_any_drug $ADJ, nolog efron
    estimates store cox3_`t'
    estimates save "$MACE_OUT/cox3_`t'.ster", replace
}

use "mace_incident_analysis.dta", clear
st3
stcox c.hba1c_b_slope c.bmi_b_slope i.ever_any_drug $ADJ, nolog efron
estimates store cox3_slopes
estimates save "$MACE_OUT/cox3_slopes.ster", replace


/*==============================================================================
  Shared files for Sections 9-11
==============================================================================*/

cd "$longfmt"

*--- reproduction check: refitting 03's model must give 03's slopes ---*
use "$HBA_LONG", clear
confirm variable patid $TVAR $IDXDATE
quietly mixed hba1c $TRAJ_RHS || patid: $TVAR, covariance(unstructured) reml
predict chk_int chk_slope, reffects
bysort patid: keep if _n == 1
merge 1:1 patid using "hba1c_trajectories.dta", keepusing(b_slope) keep(match) nogen
assert abs(chk_slope - b_slope) < 1e-6 if !missing(chk_slope, b_slope)
di as txt "  CHECK PASSED: model reproduces 03 b_slope"

use "$linked/mace_events.dta", clear
keep patid mace5_date
tempfile macedates
save `macedates', replace

use "mace_incident_analysis.dta", clear
keep patid
tempfile macecohort
save `macecohort', replace


/*==============================================================================
  9. SENSITIVITY: PRE-EVENT TRAJECTORIES
  Same model and cut-off as 03; measurements on/after MACE-5 dropped.
==============================================================================*/

foreach out in hba bmi {
    local f = cond("`out'" == "hba", "$HBA_LONG", "$BMI_LONG")
    local y = cond("`out'" == "hba", "hba1c", "bmi")

    use "`f'", clear
    merge m:1 patid using `macedates', keep(master match) nogen
    gen double mdate = $IDXDATE + $TVAR * 365.25

    *--- % of measurements recorded on/after MACE-5 (incident cohort) ---*
    preserve
        merge m:1 patid using `macecohort', keep(match) nogen
        gen byte post = !missing(mace5_date) & mdate >= mace5_date
        di as txt _n "`out': % measurements on/after MACE-5"
        tab post
    restore

    drop if !missing(mace5_date) & mdate >= mace5_date
    bysort patid: gen int _nobs = _N
    drop if _nobs < 2
    drop _nobs

    mixed `y' $TRAJ_RHS || patid: $TVAR, covariance(unstructured) reml
    predict b_int_pre b_slope_pre, reffects

    bysort patid: keep if _n == 1
    classify_traj b_slope_pre traj_pre
    keep patid b_slope_pre traj_pre
    rename (b_slope_pre traj_pre) (`out'_b_slope_pre `out'_traj_pre)
    save "mace_traj_preevent_`out'.dta", replace
}

use "mace_incident_analysis.dta", clear
merge 1:1 patid using "mace_traj_preevent_hba.dta", keep(master match) nogen
merge 1:1 patid using "mace_traj_preevent_bmi.dta", keep(master match) nogen
st5

foreach out in hba bmi {
    local orig = cond("`out'" == "hba", "hba1c_trajectory", "bmi_trajectory")
    di as txt _n "Pre-event `out' trajectory vs original:"
    tab `orig' `out'_traj_pre, row
    stcox i.`out'_traj_pre i.ever_any_drug $ADJ, nolog efron
    estimates store pre_`out'
    estimates save "$MACE_OUT/pre_`out'.ster", replace
}


/*==============================================================================
  10. SENSITIVITY: TWO-YEAR LANDMARK (MACE-5 AND MACE-3)
  Exposure: trajectory from years 0-$LM_YEARS only (same model and cut-off).
  Cohort:   alive, MACE-free and under follow-up at the landmark.
  Outcome:  MACE-5 / MACE-3 from the landmark to 10 years.
  Prescribing: status at the landmark (no post-landmark information).
==============================================================================*/

foreach out in hba bmi {
    local f = cond("`out'" == "hba", "$HBA_LONG", "$BMI_LONG")
    local y = cond("`out'" == "hba", "hba1c", "bmi")

    use "`f'", clear
    keep if $TVAR <= $LM_YEARS
    bysort patid: gen int _nobs = _N
    drop if _nobs < 2
    drop _nobs

    mixed `y' $TRAJ_RHS || patid: $TVAR, covariance(unstructured) reml
    predict b_int_lm b_slope_lm, reffects

    bysort patid: keep if _n == 1
    classify_traj b_slope_lm traj_lm
    keep patid b_slope_lm traj_lm
    rename (b_slope_lm traj_lm) (`out'_b_slope_lm `out'_traj_lm)
    save "mace_traj_landmark_`out'.dta", replace
}

use "mace_incident_analysis.dta", clear
gen double lm_date = diag_date + $LM_YEARS * 365.25
format lm_date %td
keep if exit_date > lm_date
flowcount "landmark cohort"

gen byte drug_at_lm = (ever_any_drug == 1 & first_drug_date <= lm_date)

merge 1:1 patid using "mace_traj_landmark_hba.dta", keep(master match) nogen
merge 1:1 patid using "mace_traj_landmark_bmi.dta", keep(master match) nogen
save "mace_landmark_cohort.dta", replace

*--- MACE-5 ---*
stset exit_date, id(patid) origin(time diag_date) enter(time lm_date) ///
    failure(failure == 1) scale(365.25)
* prescribing at the landmark is reported from the drug_at_lm term
foreach out in hba bmi {
    stcox i.`out'_traj_lm i.drug_at_lm $ADJ, nolog efron
    estimates store lm_`out'
    estimates save "$MACE_OUT/lm_`out'.ster", replace
}

*--- MACE-3 (events before the landmark do not count) ---*
use "mace_landmark_cohort.dta", clear
replace failure3 = 0 if failure3 == 1 & mace3_date <= lm_date
stset exit3, id(patid) origin(time diag_date) enter(time lm_date) ///
    failure(failure3 == 1) scale(365.25)
foreach out in hba bmi {
    stcox i.`out'_traj_lm i.drug_at_lm $ADJ, nolog efron
    estimates store lm3_`out'
    estimates save "$MACE_OUT/lm3_`out'.ster", replace
}


/*==============================================================================
  11. SENSITIVITY: CONFIRMED OBESITY
  BMI >= $OB_CUT recorded within $OB_WINDOW days of the index date, from the
  dated BMI values in $BMI_LONG. If that file holds no pre-index values, the
  window is effectively 0 to +$OB_WINDOW days (the log reports this).
==============================================================================*/

use "$BMI_LONG", clear
gen double ob_days = $TVAR * 365.25
quietly summarize ob_days
if r(min) >= 0 di as txt "  NOTE: no pre-index BMI values; window is 0 to +$OB_WINDOW days."
keep if abs(ob_days) <= $OB_WINDOW & !missing(bmi)
bysort patid: egen byte ob_confirmed = max(bmi >= $OB_CUT)
bysort patid: keep if _n == 1
keep patid ob_confirmed
tempfile obflag
save `obflag', replace

use "mace_incident_analysis.dta", clear
merge 1:1 patid using `obflag', keep(master match) nogen
replace ob_confirmed = 0 if missing(ob_confirmed)
tab ob_confirmed
keep if ob_confirmed == 1
flowcount "confirmed-obesity cohort"
st5

stcox i.ever_any_drug $ADJ, nolog efron
estimates store ob_primary
estimates save "$MACE_OUT/ob_primary.ster", replace

foreach t in hba1c_trajectory bmi_trajectory {
    stcox i.`t' i.ever_any_drug $ADJ if !missing(`t'), nolog efron
    estimates store ob_`t'
    estimates save "$MACE_OUT/ob_`t'.ster", replace
}


/*==============================================================================
  12. SENSITIVITY: TIME-VARYING PRESCRIBING
  Ever/never classification of a time-dependent exposure carries immortal time
  bias: a patient must survive event-free long enough to receive a first
  prescription to be classified as exposed.
  (a) primary complete-case cohort   (b) HbA1c trajectory cohort
==============================================================================*/

foreach coh in primary traj {
    di as txt _n "{hline 60}" _n "Time-varying prescribing, `coh' cohort" _n "{hline 60}"
    use "mace_incident_analysis.dta", clear
    local tx ""
    if "`coh'" == "traj" {
        keep if !missing(hba1c_trajectory)
        local tx "i.hba1c_trajectory"
    }

    * prescriptions before the index date count as exposed from t=0
    gen double rx_start = max(first_drug_date, diag_date) if ever_any_drug == 1
    format rx_start %td
    st5

    stsplit period, after(time = rx_start) at(0)
    gen byte on_drug = (period == 0)
    * stsplit leaves period==0 on unsplit records, so never-treated patients
    * would otherwise be coded as exposed for their whole follow-up
    replace on_drug = 0 if ever_any_drug == 0

    di as txt _n "Verification (both must be clean):"
    tab on_drug if ever_any_drug == 0
    bysort patid: egen byte ever_on = max(on_drug)
    tab ever_on ever_any_drug

    stcox `tx' i.on_drug $ADJ, nolog efron
    estimates store tv_`coh'
    estimates save "$MACE_OUT/tv_`coh'.ster", replace
}


/*==============================================================================
  13. SENSITIVITY: TRAJECTORY THRESHOLDS
  Patients above each cut-point (relative to the cohort-average slope) vs all
  others.
==============================================================================*/

cd "$longfmt"
foreach s in hba1c bmi {

    local slope = cond("`s'" == "hba1c", "hba1c_b_slope", "bmi_b_slope")
    local cuts  = cond("`s'" == "hba1c", "0 0.5 1 2 3 5", "-1 0 0.5 1 2 3")
    local unit  = cond("`s'" == "hba1c", "mmol/mol/yr", "kg/m2/yr")

    di as txt _n "--- `s' thresholds ---"
    matrix `s'_thr = J(6, 6, .)
    local row = 1

    foreach t of local cuts {
        use "mace_incident_analysis.dta", clear
        keep if !missing(`slope')

        gen byte worsen = (`slope' > `t')
        quietly count if worsen == 1
        local nw = r(N)

        st5
        quietly stcox i.worsen i.ever_any_drug $ADJ, nolog efron

        local hr  = exp(_b[1.worsen])
        local lci = exp(_b[1.worsen] - 1.96 * _se[1.worsen])
        local uci = exp(_b[1.worsen] + 1.96 * _se[1.worsen])
        local p   = 2 * (1 - normal(abs(_b[1.worsen] / _se[1.worsen])))

        di as txt "  slope > `t' `unit': N=`nw', HR=" %5.3f `hr' ///
            " (" %5.3f `lci' "-" %5.3f `uci' "), p=" %6.4f `p'

        matrix `s'_thr[`row',1] = `t'
        matrix `s'_thr[`row',2] = `nw'
        matrix `s'_thr[`row',3] = `hr'
        matrix `s'_thr[`row',4] = `lci'
        matrix `s'_thr[`row',5] = `uci'
        matrix `s'_thr[`row',6] = `p'
        local row = `row' + 1
    }

    matrix colnames `s'_thr = Threshold N_worsening HR LCI UCI p
    matrix list `s'_thr, format(%9.3f)

    preserve
        clear
        svmat `s'_thr, names(col)
        export delimited using "$MACE_OUT/threshold_sensitivity_`s'.csv", replace
    restore
}


/*==============================================================================
  14. MISSING DATA: COMPLETE vs MISSING BASELINE HbA1c / BMI
  SMD = (mean_missing - mean_complete) / pooled SD; |SMD| >= 0.10 is taken to
  indicate a meaningful imbalance.
==============================================================================*/

di as txt _n "{hline 78}"
di as txt "14: Complete vs missing baseline HbA1c / BMI"
di as txt "{hline 78}"

cd "$longfmt"
use "mace_incident_analysis.dta", clear
gen byte any_missing = missing(baseline_hba1c) | missing(baseline_bmi)
label define anymis 0 "Complete" 1 "Missing HbA1c and/or BMI", replace
label values any_missing anymis
tab any_missing
tab any_missing if !missing(hba1c_trajectory)     // expect: all complete

st5
gen double fu_years = _t

tempname pf
postfile `pf' str32 variable str32 level double(val_comp sd_comp val_miss sd_miss smd) ///
    using "$MACE_OUT/mace_missing_vs_complete.dta", replace

* continuous: mean (SD)
foreach v in age engagement diagnosis_year baseline_hba1c baseline_bmi fu_years {
    quietly summarize `v' if any_missing == 0
    local m0 = r(mean)
    local s0 = r(sd)
    quietly summarize `v' if any_missing == 1
    local m1 = r(mean)
    local s1 = r(sd)
    local smd = (`m1' - `m0') / sqrt((`s1'^2 + `s0'^2) / 2)
    post `pf' ("`v'") ("mean (SD)") (`m0') (`s0') (`m1') (`s1') (`smd')
}

* categorical / binary: % per level (0/1 variables report level 1 only)
foreach v in gender smoking_status imd ever_any_drug ihd_prev hf_prev af_prev ///
             copd_prev highchol_prev htn_prev ckd_prev {
    quietly levelsof `v', local(levs)
    if "`levs'" == "0 1" local levs "1"
    foreach l of local levs {
        local lab : label (`v') `l'
        capture drop _lev
        gen byte _lev = (`v' == `l') if !missing(`v')
        quietly summarize _lev if any_missing == 0
        local p0 = r(mean)
        quietly summarize _lev if any_missing == 1
        local p1 = r(mean)
        local den = sqrt((`p1' * (1 - `p1') + `p0' * (1 - `p0')) / 2)
        local smd = cond(`den' > 0, (`p1' - `p0') / `den', .)
        post `pf' ("`v'") ("`lab' (%)") (100 * `p0') (.) (100 * `p1') (.) (`smd')
    }
}
postclose `pf'

di as txt _n "MACE-5 incidence by completeness:"
stptime, by(any_missing) per(1000)
sts list, by(any_missing) at(1 5 9.99) failure
stcox i.any_missing $COVARS c.engagement, nolog efron
estimates store cox_missing
estimates save "$MACE_OUT/cox_missing.ster", replace

use "$MACE_OUT/mace_missing_vs_complete.dta", clear
format val_comp sd_comp val_miss sd_miss %9.1f
format smd %6.2f
list, clean noobs abbreviate(12)
export delimited using "$MACE_OUT/mace_missing_vs_complete.csv", replace


/*==============================================================================
  15. MULTIPLE IMPUTATION
  Baseline HbA1c and BMI imputed by chained equations (linear regression).
  The imputation model includes the event indicator and the Nelson-Aalen
  cumulative hazard (White & Royston 2009).
  Applied to the prescribing model only: every patient with a trajectory has
  complete baseline data (checked in Section 14).
==============================================================================*/

di as txt _n "{hline 78}"
di as txt "15: Multiple imputation ($MI_N datasets)"
di as txt "{hline 78}"

cd "$longfmt"
use "mace_incident_analysis.dta", clear

*--- predictors registered as complete must actually be complete ---*
local badvars ""
foreach v in age gender smoking_status imd ihd_prev hf_prev af_prev ///
             htn_prev copd_prev ckd_prev highchol_prev engagement ever_any_drug ///
             failure diag_date exit_date {
    quietly count if missing(`v')
    if r(N) > 0 local badvars "`badvars' `v'"
}
if "`badvars'" != "" {
    di as error "STOP: registered-complete variables contain missing values:`badvars'"
    di as error "mi impute would drop these observations silently."
    exit 459
}

st5
sts generate na_haz = na
stset, clear

mi set wide
mi register imputed baseline_hba1c baseline_bmi
mi register regular age gender smoking_status imd ihd_prev hf_prev af_prev ///
    htn_prev copd_prev ckd_prev highchol_prev engagement ever_any_drug ///
    failure na_haz diag_date exit_date

mi impute chained ///
    (regress) baseline_hba1c ///
    (regress) baseline_bmi   ///
    = i.gender c.age i.smoking_status i.imd ///
      i.ihd_prev i.hf_prev i.af_prev i.htn_prev i.copd_prev i.ckd_prev i.highchol_prev ///
      c.engagement i.ever_any_drug i.failure c.na_haz ///
    , add($MI_N) rseed($MI_SEED) burnin($MI_BURNIN) dots force

* centre on the observed-data means used in the complete-case models
quietly mi xeq 0: summarize baseline_hba1c
local mean_hba1c = r(mean)
quietly mi xeq 0: summarize baseline_bmi
local mean_bmi = r(mean)
mi passive: gen c_hba_mi = baseline_hba1c - `mean_hba1c'
mi passive: gen c_bmi_mi = baseline_bmi   - `mean_bmi'

save "mace_mi_imputed.dta", replace

mi stset exit_date, id(patid) origin(time diag_date) failure(failure == 1) scale(365.25)
mi estimate, hr dots post: stcox i.ever_any_drug $COVARS c.engagement c.c_hba_mi c.c_bmi_mi
estimates store cox_primary_mi
estimates save "$MACE_OUT/cox_primary_mi.ster", replace


log close

di as txt _n "06_mace_primary_sensitivity complete."
