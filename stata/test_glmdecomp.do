* Unit tests for glmdecomp 0.5.0. Run from the folder that contains stata/
* (do stata/test_glmdecomp.do) or from the folder that contains software/.
* Each check asserts; any failure halts with the failing line in the log.

version 19
clear all
set more off
set varabbrev off
capture confirm file "stata/glmdecomp.ado"
if _rc == 0 adopath ++ "`c(pwd)'/stata"
else adopath ++ "`c(pwd)'/software/stata"
discard

set seed 271828
set obs 4000
gen double u = rnormal()
gen byte x = runiform() < invlogit(-0.5 + 0.8 * u)
gen double z1 = 0.6 * u + rnormal()
gen byte z2 = runiform() < invlogit(0.5 * u + 0.4 * x)
gen byte z3cat = 1 + (runiform() < 0.3) + (runiform() < 0.3 + 0.2 * x)
gen double w = rnormal()
gen byte age = 1 + floor(3 * runiform())
gen long clus = ceil(_n / 8)
gen byte strat = 1 + mod(clus, 20)
gen byte psu = 1 + mod(floor(clus / 20), 2)
gen double eta = -1.5 + 0.5 * x + 0.3 * z1 + 0.4 * z2 + 0.2 * (z3cat == 2) + 0.5 * (z3cat == 3) ///
    + 0.25 * z1 * z2 + 0.1 * w + 0.1 * age
gen double ycount = rpoisson(exp(eta))
gen byte ybin = runiform() < invlogit(eta)
gen double ycont = eta + rnormal()
gen double yfrac = invlogit(eta + rnormal())
gen double pw = 0.5 + runiform()
gen double tt = 0.5 + 2 * runiform()
gen double yexp = rpoisson(tt * exp(eta))

local G "g1: c.z1 | g2: i.z2 c.z1#i.z2 | g3: i.z3cat | g4: w"
local ALL "c.z1 i.z2 c.z1#i.z2 i.z3cat w"

* 1. Linear: both games equal Gelbach (unweighted projection of each group).
foreach g in omit include {
    glmdecomp ycont, focal(i.x) base(i.age) groups(`G') family(gaussian) game(`g') notable
    matrix P = r(contrib)
    matrix N = r(naive)
    assert mreldif(P, N) < 1e-9
}

* 2. Point estimates match Stata's estimators; identity holds; exact sum.
foreach f in poisson logit gaussian {
    local cmd = cond("`f'" == "gaussian", "regress", "`f'")
    local yv = cond("`f'" == "poisson", "ycount", cond("`f'" == "logit", "ybin", "ycont"))
    quietly `cmd' `yv' i.x i.age
    local bb = _b[1.x]
    quietly `cmd' `yv' i.x i.age `ALL'
    local bf = _b[1.x]
    glmdecomp `yv', focal(i.x) base(i.age) groups(`G') family(`f') notable
    assert abs(r(b_base) - `bb') < 1e-6
    assert abs(r(b_full) - `bf') < 1e-6
    assert abs(r(check)) < 1e-7
    assert abs(r(contrib)[1,1] + r(contrib)[1,2] + r(contrib)[1,3] + r(contrib)[1,4] - r(change)) < 1e-8
}

* 3. Variance of the change matches suest (robust; one-way cluster).
foreach v in robust cluster {
    local vo = cond("`v'" == "robust", "", "vce(cluster clus)")
    quietly poisson ycount i.x i.age
    estimates store B
    quietly poisson ycount i.x i.age `ALL'
    estimates store F
    quietly suest B F, `vo'
    matrix VV = e(V)
    local vd = VV["B_ycount:1.x", "B_ycount:1.x"] + VV["F_ycount:1.x", "F_ycount:1.x"] - 2 * VV["B_ycount:1.x", "F_ycount:1.x"]
    local gv = cond("`v'" == "robust", "robust", "cluster clus")
    glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) vce(`gv') notable
    display "`v': suest se " sqrt(`vd') "  glmdecomp se " r(se_change)
    assert abs(sqrt(`vd') / r(se_change) - 1) < 1e-4
}

* 4. Survey linearisation matches svy + suest.
svyset psu [pweight = pw], strata(strat)
quietly svy: poisson ycount i.x i.age
estimates store SB
quietly svy: poisson ycount i.x i.age `ALL'
estimates store SF
quietly suest SB SF, svy
matrix VV = e(V)
local dfr = e(df_r)
local vd = VV["SB_ycount:1.x", "SB_ycount:1.x"] + VV["SF_ycount:1.x", "SF_ycount:1.x"] - 2 * VV["SB_ycount:1.x", "SF_ycount:1.x"]
glmdecomp ycount [pweight = pw], focal(i.x) base(i.age) groups(`G') family(poisson) vce(survey) strata(strat) psu(psu) notable
display "survey: suest se " sqrt(`vd') "  glmdecomp se " r(se_change) "  df " r(df) " vs " `dfr'
assert abs(sqrt(`vd') / r(se_change) - 1) < 1e-4
assert r(df) == `dfr'

* 5. Coding invariance: omit game invariant under the logit; include is not.
gen double z1s = z1 + 3
local G2 "g1: c.z1s | g2: i.z2 c.z1s#i.z2 | g3: ib3.z3cat | g4: w"
glmdecomp ybin, focal(i.x) base(i.age) groups(`G') family(logit) notable
matrix A = r(contrib)
glmdecomp ybin, focal(i.x) base(i.age) groups(`G2') family(logit) notable
matrix B = r(contrib)
assert mreldif(A, B) < 1e-7
glmdecomp ybin, focal(i.x) base(i.age) groups(`G') family(logit) game(include) notable
matrix A = r(contrib)
glmdecomp ybin, focal(i.x) base(i.age) groups(`G2') family(logit) game(include) notable
matrix B = r(contrib)
assert mreldif(A, B) > 1e-4
foreach g in omit include {
    glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) game(`g') notable
    matrix A = r(contrib)
    glmdecomp ycount, focal(i.x) base(i.age) groups(`G2') family(poisson) game(`g') notable
    matrix B = r(contrib)
    assert mreldif(A, B) < 1e-7
}

* 6. Order invariance.
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix A = r(contrib)
glmdecomp ycount, focal(i.x) base(i.age) groups(g4: w | g3: i.z3cat | g2: i.z2 c.z1#i.z2 | g1: c.z1) family(poisson) notable
matrix B = r(contrib)
forvalues k = 1/4 {
    assert abs(A[1, `k'] - B[1, 5 - `k']) < 1e-10
}

* 7. Monte Carlo orderings: exact in sum, close to exact Shapley, caller's RNG untouched.
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix E = r(contrib)
local ch = r(change)
set seed 99
local r1 = runiform()
set seed 99
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) permutations(400) seed(5) notable
assert runiform() == `r1'
matrix M = r(contrib)
assert abs(M[1,1] + M[1,2] + M[1,3] + M[1,4] - `ch') < 1e-8
assert mreldif(M, E) < 0.05

* 8. Weights: pwvar equals brackets; fweights equal expanded data.
glmdecomp ycount [pweight = pw], focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix A = r(contrib)
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) pwvar(pw) notable
matrix B = r(contrib)
assert mreldif(A, B) < 1e-12
gen byte fw = 1 + (runiform() < 0.5)
preserve
glmdecomp ycount [fweight = fw], focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix A = r(contrib)
local sa = r(se_change)
expand fw
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix B = r(contrib)
assert mreldif(A, B) < 1e-8
assert abs(r(se_change) / `sa' - 1) < 1e-6
restore

* 9. Exposure equals offset(ln t); fractional logit satisfies the identity.
gen double lt = ln(tt)
glmdecomp yexp, focal(i.x) base(i.age) groups(`G') family(poisson) exposure(tt) notable
matrix A = r(contrib)
local bfx = r(b_full)
glmdecomp yexp, focal(i.x) base(i.age) groups(`G') family(poisson) offset(lt) notable
matrix B = r(contrib)
assert mreldif(A, B) < 1e-10
quietly poisson yexp i.x i.age `ALL', exposure(tt)
assert abs(`bfx' - _b[1.x]) < 1e-6
glmdecomp yfrac, focal(i.x) base(i.age) groups(`G') family(logit) notable
assert abs(r(check)) < 1e-7

* 10. Large outcomes (trade-flow scale) leave the log-scale decomposition unchanged.
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix A = r(contrib)
gen double ybig = ycount * 1e7
glmdecomp ybig, focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix B = r(contrib)
assert mreldif(A, B) < 1e-6

* 10b. Large outcomes with ill-conditioned covariates (trade-flow regressors
*      with large means and small spread) match poisson.
gen double zr1 = 9 + 0.03 * z1
gen double zr2 = 23 + 2 * w
gen double ytr = rpoisson(exp(eta)) * 1e6
quietly poisson ytr i.x i.age c.zr1 c.zr2 i.z2
local bf = _b[1.x]
quietly poisson ytr i.x i.age
local bb = _b[1.x]
glmdecomp ytr, focal(i.x) base(i.age) groups(a: c.zr1 | b: c.zr2 | c: i.z2) family(poisson) notable
display "full: poisson " %18.12f `bf' "  glmdecomp " %18.12f r(b_full) "   base: " %18.12f `bb' " " %18.12f r(b_base) "  check " r(check)
assert abs(r(b_full) - `bf') < 1e-6 & abs(r(b_base) - `bb') < 1e-6
assert abs(r(check)) < 1e-7
assert abs(r(contrib)[1,1] + r(contrib)[1,2] + r(contrib)[1,3] - r(change)) < 1e-8

* 10c. Large outcome, large-mean regressors, no base covariates (the full
*      fit's intercept is not in the last column of its design).
gen double y6 = ytr * 10
quietly poisson y6 i.x c.zr1 c.zr2
local bf = _b[1.x]
glmdecomp y6, focal(i.x) groups(a: c.zr1 | b: c.zr2) family(poisson) notable
assert abs(r(b_full) - `bf') < 1e-6 & abs(r(check)) < 1e-7

* 11. Guards: the focal variable inside a group, and overlap with base(), are errors.
capture glmdecomp ycount, focal(i.x) base(i.age) groups(g1: c.z1 | g2: i.x#c.w) notable
assert _rc == 198
capture glmdecomp ycount, focal(i.x) base(i.age) groups(g1: c.z1 | g2: i.age) notable
assert _rc == 198

* 12. Works under bootstrap; analytic SE close to bootstrap SE.
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
local s1 = r(se_g1)
bootstrap c1 = r(c_g1), reps(300) seed(2) nodots: glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
display "g1: analytic se `s1'  bootstrap se " _se[c1]
assert abs(_se[c1] / `s1' - 1) < 0.15

* 13. nose gives the same point estimates without variances.
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
matrix A = r(contrib)
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable nose
matrix B = r(contrib)
assert mreldif(A, B) < 1e-12
assert missing(r(se_change))

* 14. The caller's matrices and scalars with the names used internally survive.
matrix SE = (7)
matrix V = (8)
matrix PHI = (9)
scalar r_df = 10
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable
assert SE[1,1] == 7 & V[1,1] == 8 & PHI[1,1] == 9 & scalar(r_df) == 10

* 15. A survey stratum with a single PSU gives missing standard errors, not
*     silently understated ones (as svy does by default).
gen byte psu1 = cond(strat == 1, 1, psu)
glmdecomp ycount [pweight = pw], focal(i.x) base(i.age) groups(`G') family(poisson) vce(survey) strata(strat) psu(psu1) notable
assert missing(r(se_change)) & !missing(r(change))

* 16. Endpoint secant allocation: sums exactly to the change in every family,
*     equals Gelbach under the identity link, and matches a direct computation
*     (weighted regression of a group's index on the base design, secant weights).
foreach f in poisson logit gaussian {
    local yv = cond("`f'" == "poisson", "ycount", cond("`f'" == "logit", "ybin", "ycont"))
    glmdecomp `yv', focal(i.x) base(i.age) groups(`G') family(`f') notable nose
    matrix S = r(secant)
    assert abs(S[1,1] + S[1,2] + S[1,3] + S[1,4] - r(change)) < 1e-8
    if "`f'" == "gaussian" assert mreldif(S, r(naive)) < 1e-9
}
quietly poisson ycount i.x i.age
predict double etab, xb
quietly poisson ycount i.x i.age `ALL'
predict double etaf, xb
gen double secw = (exp(etaf) - exp(etab)) / (etaf - etab)
gen double h4 = _b[w] * w
quietly regress h4 i.x i.age [aweight = secw]
local d4 = _b[1.x]
glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable nose
assert abs(r(secant)[1,4] - `d4') < 1e-6

* 17. A user variable with the internal prefix is not deleted: the command stops.
gen double __glmdX1 = 1
capture glmdecomp ycount, focal(i.x) base(i.age) groups(`G') family(poisson) notable nose
assert _rc == 110
confirm variable __glmdX1
drop __glmdX1

* 18. The shipped example: the same numbers as the R and Python packages.
sysuse icecream, clear
glmdecomp sales, focal(i.beach) groups(tourists: tourists | sunshine: sunshine | region: i.region)
matrix C = (0.28646357168746184, 0.191346629731747, 0.0004996904136267593)
matrix S = (0.025009603242934268, 0.022398175568052188, 0.001820103989754952)
assert mreldif(r(contrib), C) < 1e-9
assert mreldif(r(se), S) < 1e-9
assert abs(r(nonadditivity) - (r(change) - r(alone)[1,1] - r(alone)[1,2] - r(alone)[1,3])) < 1e-12

* 19. A change whose interval includes zero: the table prints no shares; one
*     whose interval excludes zero prints them.
tempfile tl
foreach g in "region: i.region" "tourists: tourists" {
    log using "`tl'", text replace name(shares)
    glmdecomp sales, focal(i.beach) groups(`g')
    local ch = r(change)
    local sc = r(se_change)
    log close shares
    local hidden 0
    file open fh using "`tl'", read text
    file read fh line
    while r(eof) == 0 {
        if strpos(`"`macval(line)'"', "Shares not shown") == 1 local hidden 1
        file read fh line
    }
    file close fh
    assert `hidden' == (abs(`ch') <= invnormal(0.975) * `sc')
}

display as result _n "ALL GLMDECOMP TESTS PASSED"
