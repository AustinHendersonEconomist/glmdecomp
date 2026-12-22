* Applications, revised (glmdecomp 0.4): analytic standard errors, both games,
* singletons, naive and weighted linearisations, and refitted change-in-estimate.
* Argument: nhanes | docvis | gravity | gravityfe. Run from the project folder.
args which
version 19
clear all
set more off
set varabbrev off
global ROOT "`c(pwd)'"
adopath ++ "$ROOT/../stata"
do "$ROOT/applications/app_programs.do"
log using "$ROOT/applications/results/app2_`which'.log", replace text

* One application. vce() is passed to glmdecomp; mvce() to the base/full fits.
capture program drop run_app2
program define run_app2
    syntax varname [if] [pweight], NAME(string) FOCal(string) BASE(string) GRoups(string asis) ///
        VCE(string) [MVCE(string) MTWOWAY(varlist min=2 max=2) SVY GOPTS(string)]
    marksample touse, novarlist
    local y `varlist'
    local wt
    if "`weight'" != "" local wt [`weight'`exp']
    display as text _n "{hline 78}" _n "APPLICATION: `name'" _n "{hline 78}"
    glmdecomp `y' `wt' if `touse', focal(`focal') base(`base') groups(`groups') family(poisson) vce(`vce') `gopts' eform
    foreach m in contrib se alone naive wlin secant V {
        matrix m_`m' = r(`m')
    }
    foreach s in change se_change b_base b_full N df check {
        local `s' = r(`s')
    }
    local fc `r(focal)'
    local gnames `r(groups)'
    local K : word count `gnames'
    glmdecomp `y' `wt' if `touse', focal(`focal') base(`base') groups(`groups') family(poisson) game(include) nose notable
    matrix m_inc = r(contrib)
    refit_subsets `y' `wt' if `touse', focal(`focal') base(`base') groups(`groups') cmd(poisson)
    matrix R = r(R)
    * Ratio-scale CIs for the base and full models
    local pre = cond("`svy'" != "", "svy:", "")
    local alls
    local rest `"`groups'"'
    while `"`rest'"' != "" {
        gettoken grp rest : rest, parse("|")
        if `"`grp'"' == "|" continue
        gettoken gn gt : grp, parse(":")
        gettoken colon gt : gt, parse(":")
        local alls `alls' `gt'
    }
    local wfit = cond("`svy'" != "", "", "`wt'")
    foreach m in base full {
        local add = cond("`m'" == "full", "`alls'", "")
        if "`mtwoway'" != "" {
            * Two-way clustered SE for the base/full coefficient (Cameron, Gelbach and Miller 2011):
            * V = V(first) + V(second) - V(intersection)
            tokenize `mtwoway'
            capture drop __both
            quietly egen long __both = group(`1' `2') if `touse'
            local v2w = 0
            foreach cl in `1' `2' __both {
                quietly poisson `y' `focal' `base' `add' `wfit' if `touse', vce(cluster `cl')
                local v2w = `v2w' + cond("`cl'" == "__both", -1, 1) * _se[`fc']^2
            }
            drop __both
            if `v2w' <= 0 {
                display as error "two-way variance not positive for `m' model"
                exit 498
            }
            local se_`m' = sqrt(`v2w')
            display as text "Two-way clustered SE, `m' model: " %9.5f `se_`m''
        }
        else {
            quietly `pre' poisson `y' `focal' `base' `add' `wfit' if `touse', `mvce'
            local se_`m' = _se[`fc']
        }
        local dfm = cond("`svy'" != "", e(df_r), .)
    }
    local q = cond(`df' < ., invt(`df', 0.975), invnormal(0.975))
    clear
    quietly set obs `=`K' + 1'
    gen str24 app = "`name'"
    gen str24 group = ""
    foreach v in est se lo hi inc alone naive wlin secant seq_min seq_max refit_shap {
        gen double `v' = .
    }
    quietly replace group = "TOTAL" in 1
    quietly replace est = `change' in 1
    quietly replace se = `se_change' in 1
    forvalues k = 1/`K' {
        local r = `k' + 1
        quietly replace group = "`: word `k' of `gnames''" in `r'
        foreach v in inc alone naive wlin secant {
            quietly replace `v' = m_`v'[1, `k'] in `r'
        }
        quietly replace est = m_contrib[1, `k'] in `r'
        quietly replace se = m_se[1, `k'] in `r'
        quietly replace seq_min = R[1, `k'] in `r'
        quietly replace seq_max = R[2, `k'] in `r'
        quietly replace refit_shap = R[3, `k'] in `r'
    }
    quietly replace lo = est - `q' * se
    quietly replace hi = est + `q' * se
    gen double b_base = `b_base'
    gen double se_base = `se_base'
    gen double b_full = `b_full'
    gen double se_full = `se_full'
    gen double df = `df'
    gen double dfm = `dfm'
    gen long N = `N'
    gen double check = `check'
    * covariance of each contribution with the change, for delta-method share intervals
    gen double cov_ch = .
    forvalues k = 1/`K' {
        quietly replace cov_ch = m_V[`k', `K' + 1] in `=`k' + 1'
    }
    save "$ROOT/applications/results/app2_`name'.dta", replace
    format est se lo hi inc alone naive wlin refit_shap seq_min seq_max %8.4f
    list group est se lo hi inc alone naive wlin refit_shap seq_min seq_max, noobs sep(0) abbreviate(10)
    display as text "Base PR " %6.3f exp(`b_base') " (" %6.3f exp(`b_base' - 1.96 * `se_base') ", " %6.3f exp(`b_base' + 1.96 * `se_base') ///
        ")  full PR " %6.3f exp(`b_full') " (" %6.3f exp(`b_full' - 1.96 * `se_full') ", " %6.3f exp(`b_full' + 1.96 * `se_full') ")  df " `df'
end

if "`which'" == "nhanes" {
    use "$ROOT/applications/nhanes2.dta", clear
    notes highbp
    * Outcome definition check against measured pressures
    capture noisily tab highbp if bpsystol >= 140 | bpdiast >= 90
    capture noisily tab highbp if bpsystol < 140 & bpdiast < 90
    * Sample flow
    count
    count if inlist(race, 1, 2)
    keep if inlist(race, 1, 2)
    count if !missing(highbp, black, age, female, bmi, diabetes, tcresult, region, rural, hsizgp, finalwgt)
    svyset psu [pweight = finalwgt], strata(strata)
    gen byte insamp = !missing(highbp, black, age, female, bmi, diabetes, tcresult, region, rural, hsizgp)
    svy, subpop(insamp): mean highbp, over(black)
    local G "bmi: c.bmi##c.bmi | metabolic: i.diabetes c.tcresult | place: i.region i.rural | household: i.hsizgp"
    * Linearisation (main) and a jackknife check of the standard errors.
    * The analytic fit drops incomplete rows; the 2 rows missing diabetes are
    * dropped first so that the jackknife replicates use the same sample.
    keep if insamp
    preserve
    svy jackknife t = r(change) c1 = r(c_bmi) c2 = r(c_metabolic) c3 = r(c_place) c4 = r(c_household), nodots: ///
        glmdecomp highbp, focal(i.black) base(c.age##c.age i.female) groups(`G') family(poisson) notable nose
    matrix JK = e(b) \ vecdiag(cholesky(diag(vecdiag(e(V)))))
    matrix list JK
    restore
    run_app2 highbp [pweight = finalwgt], name(nhanes) focal(i.black) base(c.age##c.age i.female) ///
        groups(`G') vce(survey) mvce() svy gopts(strata(strata) psu(psu))
    gen double jk_se = .
    forvalues k = 1/5 {
        quietly replace jk_se = JK[2, `k'] in `k'
    }
    save "$ROOT/applications/results/app2_nhanes.dta", replace
}
if "`which'" == "nhanes_sex" {
    * The same decomposition separately for women and men (effect modification by sex)
    use "$ROOT/applications/nhanes2.dta", clear
    keep if inlist(race, 1, 2) & !missing(highbp, black, age, female, bmi, diabetes, tcresult, region, rural, hsizgp)
    svyset psu [pweight = finalwgt], strata(strata)
    local G "bmi: c.bmi##c.bmi | metabolic: i.diabetes c.tcresult | place: i.region i.rural | household: i.hsizgp"
    tempfile all
    save `all'
    foreach s in 1 0 {
        use `all', clear
        local nm = cond(`s', "nhanes_f", "nhanes_m")
        run_app2 highbp [pweight = finalwgt] if female == `s', name(`nm') focal(i.black) base(c.age##c.age) ///
            groups(`G') vce(survey) mvce() svy gopts(strata(strata) psu(psu))
    }
    * Difference between women and men in the BMI contribution. The sexes share
    * PSUs, so the difference is estimated jointly, with a survey jackknife.
    use `all', clear
    capture program drop bmidiff
    program define bmidiff, rclass
        syntax [if] [pweight]
        marksample touse, novarlist
        local G "bmi: c.bmi##c.bmi | metabolic: i.diabetes c.tcresult | place: i.region i.rural | household: i.hsizgp"
        foreach s in 1 0 {
            glmdecomp highbp [`weight'`exp'] if `touse' & female == `s', focal(i.black) base(c.age##c.age) ///
                groups(`G') family(poisson) notable nose
            local b`s' = r(c_bmi)
        }
        return scalar f = `b1'
        return scalar m = `b0'
        return scalar diff = `b1' - `b0'
    end
    * svy treats a command with nothing after its name as a replay, so give an if
    svy jackknife diff = r(diff) f = r(f) m = r(m), nodots: bmidiff if !missing(highbp)
    matrix D = e(b) \ vecdiag(cholesky(diag(vecdiag(e(V)))))
    local dfr = e(df_r)
    clear
    set obs 1
    gen double est = D[1, 1]
    gen double se = D[2, 1]
    gen double df = `dfr'
    save "$ROOT/applications/results/app2_nhanes_sexdiff.dta", replace
}
if "`which'" == "docvis" {
    use "$ROOT/applications/rwm1984.dta", clear
    run_app2 docvis, name(docvis) focal(i.female) base(c.age##c.age) ///
        groups(work: i.outwork i.self | family: i.married i.kids | income: c.hhninc | education: i.edlevel) ///
        vce(robust) mvce(vce(robust))
}
if "`which'" == "gravity" {
    use "$ROOT/applications/Log of Gravity.dta", clear
    run_app2 trade, name(gravity) focal(i.comlang) base(lypex lypim lyex lyim) ///
        groups(geography: ldist i.border i.landl_ex i.landl_im | remoteness: lremot_ex lremot_im | colonial: i.colony | agreements: i.comfrt_wto i.open_wto) ///
        vce(cluster ex_feenstra im_feenstra) mtwoway(ex_feenstra im_feenstra)
}
if "`which'" == "gravityfe" {
    use "$ROOT/applications/Log of Gravity.dta", clear
    run_app2 trade, name(gravityfe) focal(i.comlang) base(i.ex_feenstra i.im_feenstra) ///
        groups(distance: ldist | border: i.border | colonial: i.colony | agreements: i.comfrt_wto) ///
        vce(cluster ex_feenstra im_feenstra) mtwoway(ex_feenstra im_feenstra)
}
display as result "DONE `which' " c(current_time)
log close
