* Version check: recompute the first 20 replicates of each scenario's first
* chunk with the current glmdecomp and save them for comparison with the
* stored results (sim2/verify_version.py). Same seeds as run_sim2.do.
version 19
clear all
set more off
global ROOT "`c(pwd)'"
adopath ++ "$ROOT/../stata"
do "$ROOT/sim2/sim2_programs.do"
log using "$ROOT/sim2/results/verify_version.log", replace text
local runs bin15 1000 3001 bin15 5000 3501 count 1000 3003 strong 5000 3504 logit 1000 3005 ///
    rare 2000 3006 smalln 300 3007 confound 2000 3008 mediate 2000 3009 ordered 2000 3010 ///
    heavy 2000 3011 cluster 2000 3013 survey 2000 3014
while "`runs'" != "" {
    gettoken sc runs : runs
    gettoken n runs : runs
    gettoken seed runs : runs
    dgp2, n(100) scen(`sc')
    local G `"`r(groups)'"'
    local K = 0
    local rest `"`G'"'
    while `"`rest'"' != "" {
        gettoken grp rest : rest, parse("|")
        if `"`grp'"' != "|" local ++K
    }
    local exps change=r(change) se_change=r(se_change)
    forvalues k = 1/`K' {
        local exps `exps' phi`k'=r(phi`k') se`k'=r(se`k') inc`k'=r(inc`k')
    }
    set seed `=`seed' + 104729'
    simulate `exps', reps(20) nodots: sim2_rep, n(`n') scen(`sc')
    save "$ROOT/sim2/results/verify_`sc'_`n'.dta", replace
    display as text "verified `sc' `n' " c(current_time)
}
display as result "DONE verify " c(current_time)
log close
