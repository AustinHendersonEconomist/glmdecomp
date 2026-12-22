* Helpers for the applications.
*
* refit_subsets: conventional change-in-estimate. Refits the model for every
* subset S of the K groups (base + groups in S) and records the focal coefficient
* b(S). From these:
*   seq_min/seq_max  range of group k's "contribution", b(S) - b(S + k), over all
*                    orders in which the groups could be added
*   refit_shap       Shapley average of those sequential contributions
* Contrast with glmdecomp, which holds the full model's coefficients fixed (as
* Gelbach does) rather than refitting.

capture program drop refit_subsets
program define refit_subsets, rclass
    syntax varname [if] [pweight], FOCal(string) BASE(string) GRoups(string asis) CMD(string)
    marksample touse, novarlist
    local y `varlist'
    local wt
    if "`weight'" != "" local wt [`weight'`exp']
    local K 0
    local rest `"`groups'"'
    while `"`rest'"' != "" {
        gettoken grp rest : rest, parse("|")
        if `"`grp'"' == "|" continue
        local ++K
        gettoken gname gterms : grp, parse(":")
        gettoken colon gterms : gterms, parse(":")
        local terms`K' `gterms'
        local gnames `gnames' `=strtrim("`gname'")'
    }
    fvexpand `focal' if `touse'
    foreach t in `r(varlist)' {
        if !ustrregexm("`t'", "^[0-9]+b\.") local fcoef `t'
    }
    local n = 2^`K'
    matrix B = J(`n', 1, .)
    forvalues s = 0/`=`n'-1' {
        local add
        forvalues k = 1/`K' {
            if mod(floor(`s' / 2^(`k'-1)), 2) local add `add' `terms`k''
        }
        quietly `cmd' `y' `focal' `base' `add' `wt' if `touse'
        matrix B[`s'+1, 1] = _b[`fcoef']
    }
    matrix R = J(3, `K', 0)
    forvalues k = 1/`K' {
        local mn .
        local mx .
        forvalues s = 0/`=`n'-1' {
            if mod(floor(`s' / 2^(`k'-1)), 2) == 0 {
                local size 0
                forvalues j = 1/`K' {
                    local size = `size' + mod(floor(`s' / 2^(`j'-1)), 2)
                }
                local d = B[`s'+1, 1] - B[`s' + 2^(`k'-1) + 1, 1]
                local w = exp(lnfactorial(`size') + lnfactorial(`K' - `size' - 1) - lnfactorial(`K'))
                matrix R[3, `k'] = R[3, `k'] + `w' * `d'
                local mn = min(`mn', `d')
                local mx = max(`mx', `d')
            }
        }
        matrix R[1, `k'] = `mn'
        matrix R[2, `k'] = `mx'
    }
    matrix rownames R = seq_min seq_max refit_shap
    matrix colnames R = `gnames'
    return matrix R = R
    return scalar change = B[1, 1] - B[`n', 1]
end

* Run one application: decomposition, naive split, refits, bootstrap CIs.
* Saves a results dataset and prints a table.
capture program drop run_app
program define run_app
    syntax varname [if] [pweight], NAME(string) FOCal(string) BASE(string) GRoups(string asis) ///
        Family(string) Reps(integer) [BSopts(string)]
    marksample touse, novarlist
    local wt
    if "`weight'" != "" local wt [`weight'`exp']
    local y `varlist'
    display as text _n "{hline 78}" _n "APPLICATION: `name'" _n "{hline 78}"
    glmdecomp `y' `wt' if `touse', focal(`focal') base(`base') groups(`groups') family(`family') naive eform
    matrix P = r(contrib)
    matrix N = r(naive)
    local change = r(change)
    local bb = r(b_base)
    local bf = r(b_full)
    local nobs = r(N)
    local gnames `r(groups)'
    local K : word count `gnames'
    local cmd = cond("`family'" == "gaussian", "regress", "`family'")
    refit_subsets `y' `wt' if `touse', focal(`focal') base(`base') groups(`groups') cmd(`cmd')
    matrix R = r(R)
    local bsexp t = r(change)
    forvalues k = 1/`K' {
        local g : word `k' of `gnames'
        local bsexp `bsexp' c`k' = r(c_`g')
    }
    local pwopt
    if "`weight'" != "" local pwopt pwvar(`=subinstr("`exp'", "=", "", 1)')
    bootstrap `bsexp', reps(`reps') seed(4242) nodots `bsopts': ///
        glmdecomp `y' if `touse', focal(`focal') base(`base') groups(`groups') family(`family') notable `pwopt'
    matrix CI = e(ci_percentile)
    clear
    quietly set obs `=`K' + 1'
    gen str24 app = "`name'"
    gen str24 group = ""
    foreach v in est lo hi naive seq_min seq_max refit_shap {
        gen double `v' = .
    }
    quietly replace group = "TOTAL (base - full)" in 1
    quietly replace est = `change' in 1
    quietly replace lo = CI[1, 1] in 1
    quietly replace hi = CI[2, 1] in 1
    forvalues k = 1/`K' {
        local r = `k' + 1
        quietly replace group = "`: word `k' of `gnames''" in `r'
        quietly replace est = P[1, `k'] in `r'
        quietly replace lo = CI[1, `k' + 1] in `r'
        quietly replace hi = CI[2, `k' + 1] in `r'
        quietly replace naive = N[1, `k'] in `r'
        quietly replace seq_min = R[1, `k'] in `r'
        quietly replace seq_max = R[2, `k'] in `r'
        quietly replace refit_shap = R[3, `k'] in `r'
    }
    gen double b_base = `bb'
    gen double b_full = `bf'
    gen long N = `nobs'
    gen double share = 100 * est / `change'
    capture mkdir "$ROOT/applications/results"
    save "$ROOT/applications/results/app_`name'.dta", replace
    format est lo hi naive seq_min seq_max refit_shap %8.4f
    format share %6.1f
    list group est lo hi share naive refit_shap seq_min seq_max, noobs sep(0) abbreviate(12)
    display as text "Base " %7.4f `bb' " (ratio " %6.3f exp(`bb') ")  full " %7.4f `bf' " (ratio " %6.3f exp(`bf') ")"
end
