* Get the data for the paper's three applications.
* Run from the replication folder:  do get_data.do
* A file that is already in applications/ is not downloaded again.
*
* Doctor visits: Riphahn, Wambach and Million (2003), extract of Hardin and Hilbe (2012)
* Blood pressure: NHANES II, as distributed with Stata
* Trade: Santos Silva and Tenreyro (2006), from Silvana Tenreyro's web page
version 14
clear all
capture confirm file "applications/app_programs.do"
if _rc {
    display as error "change to the replication folder first"
    exit 601
}

capture confirm file "applications/rwm1984.dta"
if _rc copy "http://www.stata-press.com/data/hh4/rwm1984.dta" "applications/rwm1984.dta"

capture confirm file "applications/nhanes2.dta"
if _rc copy "https://www.stata-press.com/data/r19/nhanes2.dta" "applications/nhanes2.dta"

capture confirm file "applications/Log of Gravity.dta"
if _rc {
    copy "http://personal.lse.ac.uk/tenreyro/regressors.zip" "applications/regressors.zip", replace
    quietly cd applications
    unzipfile regressors.zip, replace
    quietly cd ..
}

* CSV copies for the R and Python comparisons in ../validation
use "applications/rwm1984.dta", clear
keep docvis female age outwork self married kids hhninc edlevel
order docvis female age outwork self married kids hhninc edlevel
format _all %21.0g
export delimited using "../validation/docvis.csv", replace nolabel datafmt

use "applications/nhanes2.dta", clear
local v highbp black age female bmi diabetes tcresult region rural hsizgp finalwgt strata psu
keep if inlist(race, 1, 2)
keep `v'
order `v'
format _all %21.0g
export delimited using "../validation/nhanes.csv", replace nolabel datafmt

use "applications/Log of Gravity.dta", clear
local v trade comlang ex_feenstra im_feenstra ldist border colony comfrt_wto
keep `v'
order `v'
format _all %21.0g
export delimited using "../validation/gravity.csv", replace nolabel datafmt
display as result "done: data are in applications/ and ../validation/"
