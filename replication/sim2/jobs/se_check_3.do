* Independent check of se_shortfall_change.py: SD of the total change, strong
* effects, n = 5,000, fresh Stata replicates (two poisson fits each).
version 19
clear all
set more off
do "sim2/sim2_programs.do"
set seed 90203
tempname P
postfile `P' double change using "sim2/results/secheck_3.dta", replace
forvalues r = 1/2500 {
    quietly dgp2, n(5000) scen(strong)
    quietly poisson y i.x i.age
    local b = _b[1.x]
    quietly poisson y i.x i.age c.z1 i.z2 i.z3 c.z4
    post `P' (`b' - _b[1.x])
}
postclose `P'
