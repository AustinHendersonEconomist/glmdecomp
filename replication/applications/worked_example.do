* Worked example for the online supplement: the NHANES II decomposition from
* data to results, plus two checks reported in the paper (a context-first
* two-block decomposition, and diabetes and cholesterol as separate groups).
* Run from the project folder. The log is quoted in the supplement.
version 19
clear all
set more off
set linesize 100
global ROOT "`c(pwd)'"
adopath ++ "$ROOT/../stata"
capture log close _all
log using "$ROOT/applications/results/worked_example.log", replace text name(we)

* 1. Data: Black and white adults with complete covariates; survey design
use "$ROOT/applications/nhanes2.dta", clear
keep if inlist(race, 1, 2)
keep if !missing(highbp, black, age, female, bmi, diabetes, tcresult, region, rural, hsizgp)
svyset psu [pweight = finalwgt], strata(strata)

* 2. The decomposition, with survey-linearisation standard errors
glmdecomp highbp [pweight = finalwgt], focal(i.black) base(c.age##c.age i.female)  ///
    groups(BMI: c.bmi##c.bmi | metabolic: i.diabetes c.tcresult |                  ///
           place: i.region i.rural | household: i.hsizgp)                          ///
    family(poisson) vce(survey) strata(strata) psu(psu) eform

* 3. The secant allocation and the other summaries are returned as matrices
matrix list r(secant)
matrix list r(alone)

* 4. Context first: the same change split into two blocks
glmdecomp highbp [pweight = finalwgt], focal(i.black) base(c.age##c.age i.female)  ///
    groups(context: i.region i.rural i.hsizgp | body: c.bmi##c.bmi i.diabetes c.tcresult) ///
    family(poisson) vce(survey) strata(strata) psu(psu)
local ctx = r(c_context)
local ctxse = r(se_context)
local bod = r(c_body)
local bodse = r(se_body)
local ctxsec = r(secant)[1, 1]
local bodsec = r(secant)[1, 2]

* 5. Regrouping: diabetes and cholesterol as separate groups
glmdecomp highbp [pweight = finalwgt], focal(i.black) base(c.age##c.age i.female)  ///
    groups(BMI: c.bmi##c.bmi | diabetes: i.diabetes | cholesterol: c.tcresult |    ///
           place: i.region i.rural | household: i.hsizgp)                          ///
    family(poisson) vce(survey) strata(strata) psu(psu)
local bmi5 = r(c_BMI)
local bmi5se = r(se_BMI)
local dia5 = r(c_diabetes)
local cho5 = r(c_cholesterol)
local df = r(df)
log close we

* Results for the paper's macros
clear
set obs 1
foreach v in ctx ctxse bod bodse ctxsec bodsec bmi5 bmi5se dia5 cho5 df {
    gen double `v' = ``v''
}
save "$ROOT/applications/results/app2_nhanes_extra.dta", replace
display as result "DONE worked example " c(current_time)
