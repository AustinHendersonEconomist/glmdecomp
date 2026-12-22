* Population values of the endpoint secant allocation (one sample of 10^6 per
* scenario), alongside the omission-game Shapley values from the same sample.
* Argument: scenario. Saves sim2/results/secpop_<scen>.dta.
args sc
version 19
clear all
set more off
global ROOT "`c(pwd)'"
adopath ++ "$ROOT/../stata"
do "$ROOT/sim2/sim2_programs.do"
log using "$ROOT/sim2/results/secpop_`sc'.log", replace text
set seed 4100
dgp2, n(1000000) scen(`sc')
local G `"`r(groups)'"'
local fam `r(family)'
local B `r(base)'
local wopt
if "`sc'" == "survey" local wopt [pweight = pw]
glmdecomp y `wopt', focal(i.x) base(`B') groups(`G') family(`fam') notable nose
matrix P = r(contrib)
matrix S = r(secant)
local ch = r(change)
clear
local K = colsof(P)
set obs `K'
gen str10 scen = "`sc'"
gen byte k = _n
gen double phi = .
gen double secant = .
forvalues k = 1/`K' {
    quietly replace phi = P[1, `k'] in `k'
    quietly replace secant = S[1, `k'] in `k'
}
gen double change = `ch'
save "$ROOT/sim2/results/secpop_`sc'.dta", replace
display as result "DONE secpop `sc' " c(current_time)
log close
