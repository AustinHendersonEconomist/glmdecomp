* Survey scenario: linearisation vs the naive stratified PSU bootstrap (B = 199).
* Arguments: chunk, reps, seed. Saves every 5 replicates.
args chunk reps seed
version 19
clear all
set more off
global ROOT "`c(pwd)'"
adopath ++ "$ROOT/../stata"
do "$ROOT/sim2/sim2_programs.do"
log using "$ROOT/sim2/results/svyboot_`chunk'.log", replace text
local file "$ROOT/sim2/results/svyboot_`chunk'.dta"
capture frame drop R
frame create R int rep double(phi1 se1 blo1 bhi1 phi2 se2 blo2 bhi2 phi3 se3 blo3 bhi3 phi4 se4 blo4 bhi4 change se_change blo5 bhi5 df)
forvalues r = 1/`reps' {
    set seed `=`seed' + 7919 * `r''
    sim2_svyboot, n(2000) reps(199)
    frame post R (`r') (r(phi1)) (r(se1)) (r(blo1)) (r(bhi1)) (r(phi2)) (r(se2)) (r(blo2)) (r(bhi2)) ///
        (r(phi3)) (r(se3)) (r(blo3)) (r(bhi3)) (r(phi4)) (r(se4)) (r(blo4)) (r(bhi4)) (r(change)) (r(se_change)) (r(blo5)) (r(bhi5)) (r(df))
    if mod(`r', 5) == 0 | `r' == `reps' frame R: save "`file'", replace
}
display as result "DONE svyboot `chunk' " c(current_time)
log close
