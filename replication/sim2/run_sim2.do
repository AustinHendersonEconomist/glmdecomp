* One scenario of the revised simulation. Arguments: scenario, n, reps, seed.
* 1. Population targets: the decomposition (both games), singletons, naive and
*    weighted linearisations, and conventional change-in-estimate (each group
*    added first / last, by refitting), averaged over independent samples of
*    10^6 (2 samples for K = 10); the spread across samples gives the target's SE.
* 2. `reps' replicates at sample size n.
* Progress is saved as it goes, so an interruption loses little.
args sc n reps seed
version 19
clear all
set more off
global ROOT "`c(pwd)'"
adopath ++ "$ROOT/../stata"
do "$ROOT/sim2/sim2_programs.do"
capture mkdir "$ROOT/sim2/results"
log using "$ROOT/sim2/results/run_`sc'_`n'.log", replace text
set seed `seed'

* ---------------- population ----------------
local popf "$ROOT/sim2/results/pop_`sc'.dta"
capture confirm file "`popf'"
if _rc {
    local np = cond("`sc'" == "many", 2, 5)
    local popn 1000000
    if "$SMOKE" == "1" {
        local np 1
        local popn 20000
    }
    capture frame drop P
    frame create P str10 scen int draw byte K str244 groups double(change capped) ///
        double(phi1 phi2 phi3 phi4 phi5 phi6 phi7 phi8 phi9 phi10) ///
        double(inc1 inc2 inc3 inc4 inc5 inc6 inc7 inc8 inc9 inc10) ///
        double(alone1 alone2 alone3 alone4 alone5 alone6 alone7 alone8 alone9 alone10) ///
        double(naive1 naive2 naive3 naive4 naive5 naive6 naive7 naive8 naive9 naive10) ///
        double(wlin1 wlin2 wlin3 wlin4 wlin5 wlin6 wlin7 wlin8 wlin9 wlin10) ///
        double(first1 first2 first3 first4 last1 last2 last3 last4)
    forvalues d = 1/`np' {
        dgp2, n(`popn') scen(`sc')
        local G `"`r(groups)'"'
        local fam `r(family)'
        local B `r(base)'
        local capped = r(capped)
        local wopt
        if "`sc'" == "survey" local wopt [pweight = pw]
        glmdecomp y `wopt', focal(i.x) base(`B') groups(`G') family(`fam') notable nose
        local K : word count `r(groups)'
        local ch = r(change)
        matrix Pm = r(contrib)
        matrix Am = r(alone)
        matrix Nm = r(naive)
        matrix Wm = r(wlin)
        glmdecomp y `wopt', focal(i.x) base(`B') groups(`G') family(`fam') game(include) notable nose
        matrix Im = r(contrib)
        local vals
        foreach M in Pm Im Am Nm Wm {
            forvalues k = 1/10 {
                local kk = min(`k', `K')
                local v = cond(`k' <= `K', `M'[1, `kk'], .)
                local vals `vals' (`v')
            }
        }
        * conventional change-in-estimate by refitting (K <= 4)
        local fl
        if `K' <= 4 {
            local cmd = cond("`fam'" == "logit", "logit", "poisson")
            local terms
            local rest `"`G'"'
            local kk 0
            while `"`rest'"' != "" {
                gettoken grp rest : rest, parse("|")
                if `"`grp'"' == "|" continue
                local ++kk
                gettoken gn gt : grp, parse(":")
                gettoken colon gt : gt, parse(":")
                local t`kk' `gt'
                local terms `terms' `gt'
            }
            quietly `cmd' y i.x `B' `wopt'
            local bb = _b[1.x]
            quietly `cmd' y i.x `B' `terms' `wopt'
            local bf = _b[1.x]
            local f
            local l
            forvalues k = 1/4 {
                if `k' <= `K' {
                    quietly `cmd' y i.x `B' `t`k'' `wopt'
                    local f `f' (`=`bb' - _b[1.x]')
                    local others
                    forvalues m = 1/`K' {
                        if `m' != `k' local others `others' `t`m''
                    }
                    quietly `cmd' y i.x `B' `others' `wopt'
                    local l `l' (`=_b[1.x] - `bf'')
                }
                else {
                    local f `f' (.)
                    local l `l' (.)
                }
            }
            local fl `f' `l'
        }
        else local fl (.) (.) (.) (.) (.) (.) (.) (.)
        frame post P ("`sc'") (`d') (`K') (`"`G'"') (`ch') (`capped') `vals' `fl'
        display as text "population draw `d' done " c(current_time)
    }
    frame P: save "`popf'", replace
}

* ---------------- replicates ----------------
dgp2, n(100) scen(`sc')
local G `"`r(groups)'"'
local K = 0
local rest `"`G'"'
while `"`rest'"' != "" {
    gettoken grp rest : rest, parse("|")
    if `"`grp'"' != "|" local ++K
}
local exps change=r(change) se_change=r(se_change) df=r(df) check=r(check) secs=r(secs) capped=r(capped)
forvalues k = 1/`K' {
    local exps `exps' phi`k'=r(phi`k') se`k'=r(se`k') alone`k'=r(alone`k') naive`k'=r(naive`k') wlin`k'=r(wlin`k') inc`k'=r(inc`k')
    if "`sc'" == "cluster" local exps `exps' ser`k'=r(ser`k')
    if "`sc'" == "many" local exps `exps' mc`k'=r(mc`k')
}
if "`sc'" == "cluster" local exps `exps' ser_change=r(ser_change)
if "`sc'" == "many" local exps `exps' secs_mc=r(secs_mc)
local resf "$ROOT/sim2/results/sim2_`sc'_`n'.dta"
local chunk 100
local done 0
capture confirm file "`resf'"
if !_rc {
    use "`resf'", clear
    local done = _N
}
while `done' < `reps' {
    local r = min(`chunk', `reps' - `done')
    set seed `=`seed' + 104729 * (`done' + 1)'
    simulate `exps', reps(`r') nodots: sim2_rep, n(`n') scen(`sc')
    gen str10 scen = "`sc'"
    gen int n = `n'
    if `done' append using "`resf'"
    save "`resf'", replace
    local done = _N
    display as text "replicates saved: `done' " c(current_time)
}
display as result "DONE `sc' `n' " c(current_time)
log close
