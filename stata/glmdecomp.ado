*! glmdecomp 0.5.0  22dec2026
*! Exact, order-invariant decomposition of the change in a focal coefficient
*! between a base and a full GLM with canonical link (identity, log, logit).
*! Reduces to Gelbach (2016) for linear regression.
*! Austin Henderson, austin.henderson@otago.ac.nz. MIT licence.
*! Numerical results are identical to version 0.4.7; type help glmdecomp for the manual.
*!
*! Value functions ("games"):
*!   omit    (default) v(S): the base model refitted to the full model's fitted
*!           means, with the groups outside S held at their full-model linear
*!           contributions (an offset); only the groups in S are omitted.
*!           Invariant to covariate coding under every canonical link.
*!   include v(S): the base model refitted to the full model's fitted means
*!           with only the groups in S switched on. Coding-invariant under the
*!           identity and log links, not under the logit.
*! Contributions are Shapley values: they sum to (base - full) and do not
*! depend on order.
*!
*! Standard errors from the influence functions of the stacked estimating
*! equations: robust (default), one- or two-way clustered, or survey
*! linearisation (strata + PSU with sampling weights).
*!
*! Base Stata and Mata only.

program define glmdecomp, rclass
    version 14
    syntax varname(numeric) [if] [in] [pweight fweight aweight], FOCal(string) GRoups(string asis) ///
        [BASE(string) Family(string) GAME(string) PERMutations(integer 0) SEED(string) ///
         VCE(string) STRata(varname) PSU(varname) OFFset(varname numeric) EXPosure(varname numeric) ///
         EFORM noTABle NOSE MAXexact(integer 12) PWVar(varname numeric) Level(cilevel)]

    local y `varlist'
    if "`family'" == "" local family poisson
    local family = lower("`family'")
    if !inlist("`family'", "gaussian", "poisson", "logit") {
        display as error "family() must be gaussian, poisson or logit"
        exit 198
    }
    local fam = cond("`family'" == "gaussian", 0, cond("`family'" == "poisson", 1, 2))
    if "`game'" == "" local game omit
    if !inlist("`game'", "omit", "include") {
        display as error "game() must be omit or include"
        exit 198
    }
    local gameid = ("`game'" == "include")

    * pwvar() passes sampling weights as a variable (for prefixes that reject
    * bracketed weights).
    if "`pwvar'" != "" {
        if "`weight'" != "" {
            display as error "specify weights in brackets or pwvar(), not both"
            exit 198
        }
        local weight pweight
        local exp "= `pwvar'"
    }
    if "`offset'" != "" & "`exposure'" != "" {
        display as error "specify offset() or exposure(), not both"
        exit 198
    }

    * --- variance type -----------------------------------------------------------
    gettoken vtype vrest : vce
    if "`vtype'" == "" local vtype robust
    local cl1
    local cl2
    if "`vtype'" == "cluster" {
        local nclv : word count `vrest'
        if !inlist(`nclv', 1, 2) {
            display as error "vce(cluster) takes one or two cluster variables"
            exit 198
        }
        local cl1 : word 1 of `vrest'
        if `nclv' == 2 local cl2 : word 2 of `vrest'
    }
    else if "`vtype'" == "survey" {
        if "`psu'" == "" {
            display as error "vce(survey) requires psu() (and normally strata() and sampling weights)"
            exit 198
        }
    }
    else if "`vtype'" != "robust" {
        display as error "vce() must be robust, cluster clustvar [clustvar2], or survey"
        exit 198
    }

    * --- Parse groups: "name: terms | name: terms | ..." ---------------------
    local K 0
    local rest `"`groups'"'
    while `"`rest'"' != "" {
        gettoken grp rest : rest, parse("|")
        if `"`grp'"' == "|" continue
        local ++K
        gettoken gname gterms : grp, parse(":")
        gettoken colon gterms : gterms, parse(":")
        local gname = strtrim("`gname'")
        if "`colon'" != ":" | "`gname'" == "" | strtrim(`"`gterms'"') == "" {
            display as error `"groups() must be "name: terms | name: terms""'
            exit 198
        }
        confirm name `gname'
        local name`K' `gname'
        local terms`K' `gterms'
        local allgrp `allgrp' `gterms'
        local gnames `gnames' `gname'
    }
    if `K' < 1 {
        display as error "groups() needs at least one group"
        exit 198
    }
    if `K' > `maxexact' & `permutations' == 0 {
        display as error "`K' groups: exact Shapley needs 2^`K' fits; specify permutations() or raise maxexact()"
        exit 198
    }

    * --- Sample and checks --------------------------------------------------------
    marksample touse
    if "`pwvar'" != "" markout `touse' `pwvar'
    fvrevar `focal', list
    local focvars `r(varlist)'
    local basevars
    if `"`base'"' != "" {
        fvrevar `base', list
        local basevars `r(varlist)'
    }
    fvrevar `allgrp', list
    local grpvars `r(varlist)'
    markout `touse' `focvars' `basevars' `grpvars' `offset' `exposure' `cl1' `cl2' `strata' `psu'
    local clash : list focvars & grpvars
    if "`clash'" != "" {
        display as error "groups() must not contain the focal variable (including interactions with it): `clash'"
        exit 198
    }
    local clash : list basevars & grpvars
    if "`clash'" != "" {
        display as error "a variable appears in both base() and groups(): `clash'"
        exit 198
    }
    if "`exposure'" != "" {
        quietly count if `touse' & `exposure' <= 0
        if r(N) {
            display as error "exposure() must be positive"
            exit 459
        }
    }
    quietly count if `touse'
    if r(N) == 0 error 2000
    local N = r(N)

    * --- Focal term: exactly one coefficient ---------------------------------------
    fvexpand `focal' if `touse'
    local fterms
    foreach t in `r(varlist)' {
        if !ustrregexm("`t'", "(^|#)[0-9]+[a-z]*b[a-z]*\.") | ustrregexm("`t'", "bn\.") local fterms `fterms' `t'
    }
    if `: word count `fterms'' != 1 {
        display as error "focal() must define a single coefficient (e.g. 1.x or a continuous x); got: `fterms'"
        exit 198
    }
    local fcoef `fterms'

    * --- Weights, offset, identifiers --------------------------------------------
    tempvar wv ofs c1 c2 c12 st ps
    quietly {
        if "`weight'" != "" gen double `wv' `exp' if `touse'
        else gen double `wv' = 1 if `touse'
        if "`offset'" != "" gen double `ofs' = `offset' if `touse'
        else if "`exposure'" != "" gen double `ofs' = ln(`exposure') if `touse'
        else gen double `ofs' = 0 if `touse'
        if "`cl1'" != "" egen long `c1' = group(`cl1') if `touse'
        else gen long `c1' = _n if `touse'
        if "`cl2'" != "" {
            egen long `c2' = group(`cl2') if `touse'
            egen long `c12' = group(`cl1' `cl2') if `touse'
        }
        else {
            gen long `c2' = 1 if `touse'
            gen long `c12' = 1 if `touse'
        }
        if "`strata'" != "" & "`vtype'" == "survey" egen long `st' = group(`strata') if `touse'
        else gen long `st' = 1 if `touse'
        if "`vtype'" == "survey" egen long `ps' = group(`strata' `psu') if `touse'
        else gen long `ps' = _n if `touse'
    }
    local vt = cond("`vtype'" == "robust", 0, cond("`vtype'" == "cluster", cond("`cl2'" == "", 1, 2), 3))
    local wt = ("`weight'" == "fweight")

    * --- Design matrices as explicit columns ---------------------------------------
    * Base design: focal first, base terms, constant last; then each group.
    * The columns use the private prefix __glmd; never overwrite a user's variable.
    capture ds __glmd*
    if !_rc {
        display as error "variables beginning __glmd exist in the data; rename them (glmdecomp uses that prefix internally)"
        exit 110
    }
    _glmd_cols if `touse', terms(`fcoef' `base') stub(__glmdX) cons
    local xcols `r(vars)'
    local gcols
    local gsize
    forvalues k = 1/`K' {
        _glmd_cols if `touse', terms(`terms`k'') stub(__glmdG`k'_)
        if "`r(vars)'" == "" {
            capture drop `xcols' `gcols'
            display as error "group `name`k'' has no estimable terms in the sample"
            exit 198
        }
        local gcols `gcols' `r(vars)'
        local gsize `gsize' `: word count `r(vars)''
    }

    * --- RNG: honour seed() without disturbing the caller's stream ----------------
    local rngsave `c(rngstate)'
    if `permutations' > 0 & "`seed'" != "" set seed `seed'
    capture noisily mata: _glmd_main("`y'", "`xcols'", "`gcols'", "`gsize'", "`wv'", "`ofs'", "`touse'", ///
        `fam', `gameid', `permutations', `vt', "`c1'", "`c2'", "`c12'", "`st'", "`ps'", `wt', "`nose'" != "")
    local rc = _rc
    if `permutations' > 0 & "`seed'" != "" set rngstate `rngsave'
    capture drop `xcols' `gcols'
    if `rc' exit `rc'

    tempname PHI SE VS NV WL V SC
    matrix `PHI' = __glmd_phi
    matrix `SE'  = __glmd_se
    matrix `VS'  = __glmd_alone
    matrix `NV'  = __glmd_naive
    matrix `WL'  = __glmd_wlin
    matrix `SC'  = __glmd_secant
    matrix `V'   = __glmd_V
    local bbase = __glmd_bbase
    local bfull = __glmd_bfull
    local change = `bbase' - `bfull'
    local se_change = __glmd_sechange
    local check = __glmd_check
    local df = __glmd_df
    local mcse = __glmd_mcse
    matrix drop __glmd_phi __glmd_se __glmd_alone __glmd_naive __glmd_wlin __glmd_secant __glmd_V
    scalar drop __glmd_bbase __glmd_bfull __glmd_sechange __glmd_check __glmd_df __glmd_mcse
    local crit = cond(`df' < ., invttail(`df', (100 - `level') / 200), invnormal(1 - (100 - `level') / 200))
    foreach M in PHI SE VS NV WL SC {
        matrix colnames ``M'' = `gnames'
    }
    matrix colnames `V' = `gnames' change
    matrix rownames `V' = `gnames' change

    local nonadd = `change'
    forvalues k = 1/`K' {
        local nonadd = `nonadd' - `VS'[1, `k']
    }

    if "`table'" == "" {
        local scale = cond(`fam' == 0, "coefficient", cond(`fam' == 1, "log ratio", "log odds"))
        local vlab = cond(`vt' == 0, "robust", cond(`vt' == 1, "cluster(`cl1')", cond(`vt' == 2, "two-way cluster(`cl1' `cl2')", "survey linearisation")))
        display as text _n "Decomposition of the change in `fcoef' (`family', `scale' scale; game: `game')"
        display as text "Observations: " as result %12.0fc `N' as text "   Std. err.: `vlab'" _c
        if `df' < . display as text " (df = `df')"
        else display ""
        display as text "Base " as result %9.5f `bbase' as text "   full " as result %9.5f `bfull' ///
            as text "   change (base - full) " as result %9.5f `change' as text " (se " as result %7.5f `se_change' as text ")"
        * (eform is accepted for compatibility; the ratios are always shown)
        if `fam' {
            display as text "As ratios: base " as result %7.4f exp(`bbase') as text "   full " ///
                as result %7.4f exp(`bfull') as text "   base/full " as result %7.4f exp(`change')
        }
        display as text "{hline 78}"
        display as text %-16s "Group" %12s "Contribution" %10s "Std. err." %22s "[`level'% conf. interval]" %8s "Share %" %10s "Secant"
        display as text "{hline 78}"
        * shares are ratios to the change, so show them only when the interval
        * for the change excludes zero
        local shares = (`se_change' >= .) | (abs(`change') > `crit' * `se_change')
        forvalues k = 1/`K' {
            local p = `PHI'[1, `k']
            local s = `SE'[1, `k']
            display as text %-16s abbrev("`name`k''", 15) as result %12.5f `p' %10.5f `s' ///
                %11.5f `p' - `crit' * `s' %11.5f `p' + `crit' * `s' _c
            if `shares' display as result %8.1f 100 * `p' / `change' _c
            else display as text %8s "-" _c
            display as result %10.5f `SC'[1, `k']
        }
        display as text "{hline 78}"
        if !`shares' display as text "Shares not shown: the confidence interval for the change includes zero."
        display as text "Secant: a second exact split, as a check; it should be close to Contribution."
        display as text "Non-additivity: " as result strtrim(string(`nonadd', "%9.5f")) as text "   Moment-matching check (should be near 0): " as result strtrim(string(abs(`check'), "%8.1e"))
        if `permutations' > 0 display as text "Shapley values from `permutations' random orderings; largest Monte Carlo SE " as result %8.1e `mcse'
    }

    forvalues k = 1/`K' {
        return scalar c_`name`k'' = `PHI'[1, `k']
        return scalar se_`name`k'' = `SE'[1, `k']
    }
    return matrix V = `V'
    return matrix wlin = `WL'
    return matrix secant = `SC'
    return matrix naive = `NV'
    return matrix alone = `VS'
    return matrix se = `SE'
    return matrix contrib = `PHI'
    return scalar b_base = `bbase'
    return scalar b_full = `bfull'
    return scalar change = `change'
    return scalar nonadditivity = `nonadd'
    return scalar se_change = `se_change'
    return scalar check = `check'
    return scalar df = `df'
    return scalar mcse = `mcse'
    return scalar N = `N'
    return scalar level = `level'
    return local focal `fcoef'
    return local groups `gnames'
    return local family `family'
    return local game `game'
    return local vce `vtype'
end

* Explicit design columns for a term list (non-base levels, interactions
* allowed; constant columns skipped), named stub1, stub2, ...
program define _glmd_cols, rclass
    syntax if, Stub(name) [Terms(string) CONS]
    marksample touse, novarlist
    local vars
    local i 0
    if `"`terms'"' != "" {
        fvexpand `terms' if `touse'
        foreach t in `r(varlist)' {
            if ustrregexm("`t'", "(^|#)[0-9]+[a-z]*[bo][a-z]*\.") & !ustrregexm("`t'", "bn\.") continue
            local expr 1
            local parts : subinstr local t "#" " ", all
            foreach p of local parts {
                if ustrregexm("`p'", "^([0-9]+)[a-z]*\.(.+)$") {
                    local expr `expr'*(`=ustrregexs(2)'==`=ustrregexs(1)')
                }
                else {
                    local v = ustrregexra("`p'", "^c\.", "")
                    local expr `expr'*(`v')
                }
            }
            local ++i
            capture drop `stub'`i'
            quietly gen double `stub'`i' = `expr' if `touse'
            quietly summarize `stub'`i' if `touse', meanonly
            if r(min) == r(max) {
                drop `stub'`i'
                local --i
                continue
            }
            local vars `vars' `stub'`i'
        }
    }
    if "`cons'" != "" {
        local ++i
        capture drop `stub'`i'
        quietly gen double `stub'`i' = 1 if `touse'
        local vars `vars' `stub'`i'
    }
    return local vars `vars'
end

mata:
mata set matastrict off

real colvector _glmd_mu(real colvector eta, real scalar fam)
{
    if (fam == 0) return(eta)
    if (fam == 1) return(exp(eta))
    return(invlogit(eta))
}

real colvector _glmd_dmu(real colvector eta, real scalar fam)
{
    if (fam == 0) return(J(rows(eta), 1, 1))
    if (fam == 1) return(exp(eta))
    m = invlogit(eta)
    return(m :* (1 :- m))
}

real scalar _glmd_q(real colvector m, real colvector eta, real colvector w, real scalar fam)
{
    // Mata's sum() skips missing values, so an overflowing exp() would drop
    // observations from the objective silently: return missing instead
    if (hasmissing(eta)) return(.)
    if (fam == 0) return(-sum(w :* (m - eta):^2) / 2)
    if (fam == 1) {
        e = exp(eta)
        if (hasmissing(e)) return(.)
        return(sum(w :* (m :* eta - e)))
    }
    return(sum(w :* (m :* eta - (rowmax((eta, J(rows(eta), 1, 0))) + log(1 :+ exp(-abs(eta)))))))
}

// Generalised inverse of a symmetric positive semi-definite matrix after
// scaling it to unit diagonal, so that rank decisions do not depend on the
// units of the covariates or the magnitude of the outcome.
real matrix _glmd_inv(real matrix A)
{
    d = diagonal(A)
    d = 1 :/ sqrt(d :+ (d :<= 0))
    return(d :* invsym(d :* A :* d') :* d')
}

// Canonical-link (quasi-)ML fit of outcome m on X with offset o and weights w,
// by Newton with step-halving from b0; converges on the Newton step and fails
// loudly if the line search cannot improve the objective.
real colvector _glmd_fit(real colvector m, real matrix X, real colvector o, real colvector w,
                         real colvector b0, real scalar fam)
{
    if (fam == 0) return(_glmd_inv(cross(X, w, X)) * cross(X, w, m - o))
    // log link: dividing the outcome by c only shifts the offset by -ln(c), and
    // keeps the objective on a scale where rounding does not stall the search
    if (fam == 1) {
        c = sum(w :* m) / sum(w)
        if (c > 0) return(_glmd_newton(m / c, X, o :- ln(c), w, b0, fam))
    }
    return(_glmd_newton(m, X, o, w, b0, fam))
}

real colvector _glmd_newton(real colvector m, real matrix X, real colvector o, real colvector w,
                            real colvector b0, real scalar fam)
{
    b = b0
    relprev = .
    for (it = 1; it <= 300; it++) {
        eta = X * b + o
        sc = cross(X, w, m - _glmd_mu(eta, fam))
        step = _glmd_inv(cross(X, w :* _glmd_dmu(eta, fam), X)) * sc
        if (hasmissing(step)) _error(3498, "glmdecomp: fitted means overflow (extreme values?)")
        // converged when the Newton step is negligible: a score criterion is
        // unreliable for outcomes of large magnitude with ill-conditioned X
        rel = max(abs(step) :/ (1 :+ abs(b)))
        if (rel < 1e-10) return(b + step)
        // Near the optimum the gain from a Newton step is smaller than the
        // rounding error of the objective (a sum over n terms), so a line
        // search cannot verify it. The objective is concave and Newton is
        // locally quadratic, so take the full step; stop if the step stops
        // shrinking at the noise floor.
        if (rel < 1e-4) {
            if (rel < 1e-6 & rel >= relprev) return(b + step)
            b = b + step
            relprev = rel
            continue
        }
        q = _glmd_q(m, eta, w, fam)
        t = 1
        ok = 0
        while (t > 1e-14) {
            bn = b + t * step
            qn = _glmd_q(m, X * bn + o, w, fam)
            // accept unless the objective worsens beyond rounding noise
            if (qn < . & qn >= q - 1e-12 * (1 + abs(q))) {
                ok = 1
                break
            }
            t = t / 2
        }
        if (!ok) _error(3498, "glmdecomp: line search failed (separation or extreme values?)")
        b = bn
    }
    _error(3498, "glmdecomp: Newton iterations did not converge")
}

// Starting values for a coalition fit: the full-model coefficients with the
// intercept (last column of X) moved so that the fitted mean matches the
// target's. Uncentred group indices otherwise shift every linear predictor
// by a constant large enough to underflow the fitted means.
real colvector _glmd_shift(real colvector b0, real matrix X, real colvector o, real colvector w,
                           real colvector target, real scalar fam)
{
    b = b0
    if (fam == 0) return(b)
    eta = X * b + o
    if (fam == 1) {
        mx = max(eta)
        b[rows(b)] = b[rows(b)] + ln(sum(w :* target)) - (mx + ln(sum(w :* exp(eta :- mx))))
    }
    else {
        tbar = sum(w :* target) / sum(w)
        b[rows(b)] = b[rows(b)] + logit(min((max((tbar, 1e-6)), 1 - 1e-6))) - sum(w :* eta) / sum(w)
    }
    return(b)
}

// Intercept-only starting values; X must have the intercept as its last column.
real colvector _glmd_start(real colvector y, real matrix X, real colvector o, real colvector w, real scalar fam)
{
    b = J(cols(X), 1, 0)
    ybar = sum(w :* y) / sum(w)
    if (fam == 1) b[cols(X)] = ln(max((ybar, 1e-8))) - mean(o)
    else if (fam == 2) b[cols(X)] = logit(min((max((ybar, 1e-6)), 1 - 1e-6))) - mean(o)
    return(b)
}

real matrix _glmd_vclu(real matrix F, real colvector id)
{
    p = order(id, 1)
    info = panelsetup(id[p], 1)
    S = panelsum(F[p, .], info)
    G = rows(S)
    return((G / (G - 1)) * cross(S, S))
}

// Variance of linear statistics with (sum-scale) influence matrix F.
// vt: 0 robust, 1 one-way cluster, 2 two-way cluster, 3 survey linearisation.
real matrix _glmd_var(real matrix F, real scalar vt, real colvector c1, real colvector c2,
                      real colvector c12, real colvector st, real colvector ps, real colvector w,
                      real scalar wt, real scalar df)
{
    df = .
    if (vt == 0) {
        if (wt == 1) {
            n = sum(w)
            return((n / (n - 1)) * cross(F, 1 :/ w, F))
        }
        n = rows(F)
        return((n / (n - 1)) * cross(F, F))
    }
    if (vt == 1) return(_glmd_vclu(F, c1))
    if (vt == 2) return(_glmd_vclu(F, c1) + _glmd_vclu(F, c2) - _glmd_vclu(F, c12))
    p = order((st, ps), (1, 2))
    info = panelsetup(ps[p], 1)
    S = panelsum(F[p, .], info)
    sth = (st[p])[info[., 1]]
    V = J(cols(F), cols(F), 0)
    hinfo = panelsetup(sth, 1)
    df = rows(S) - rows(hinfo)
    for (h = 1; h <= rows(hinfo); h++) {
        Sh = S[|hinfo[h, 1], 1 \ hinfo[h, 2], cols(F)|]
        nh = rows(Sh)
        // a stratum with one PSU has no estimable variance: like svy's default,
        // report missing standard errors rather than understate them
        if (nh < 2) {
            printf("{txt}note: stratum with a single sampling unit; standard errors set to missing\n")
            return(J(cols(F), cols(F), .))
        }
        Sh = Sh :- mean(Sh)
        V = V + (nh / (nh - 1)) * cross(Sh, Sh)
    }
    return(V)
}

void _glmd_main(string scalar yv, string scalar xv, string scalar gv, string scalar gsz,
                string scalar wv, string scalar ov, string scalar touse,
                real scalar fam, real scalar game, real scalar nperm, real scalar vt,
                string scalar c1v, string scalar c2v, string scalar c12v, string scalar stv,
                string scalar psv, real scalar wt, real scalar nose)
{
    y = st_data(., yv, touse)
    X = st_data(., xv, touse)
    Z = st_data(., gv, touse)
    w = st_data(., wv, touse)
    o = st_data(., ov, touse)
    c1 = st_data(., c1v, touse)
    c2 = st_data(., c2v, touse)
    c12 = st_data(., c12v, touse)
    st = st_data(., stv, touse)
    ps = st_data(., psv, touse)
    sizes = strtoreal(tokens(gsz))'
    K = rows(sizes)
    n = rows(y)
    p = cols(X)
    D = (X, Z)
    j = 1
    start = runningsum(sizes) - sizes :+ 1

    // base and full fits from the data (the intercept is the last column of X,
    // not of D, so the full fit starts from the base estimates)
    bbase = _glmd_fit(y, X, o, w, _glmd_start(y, X, o, w, fam), fam)
    theta = _glmd_fit(y, D, o, w, bbase \ J(cols(Z), 1, 0), fam)
    eta = D * theta + o
    muh = _glmd_mu(eta, fam)
    dmuh = _glmd_dmu(eta, fam)
    beta = theta[1::p]
    st_numscalar("__glmd_check", _glmd_fit(muh, X, o, w, bbase, fam)[j] - bbase[j])
    st_numscalar("__glmd_bbase", bbase[j])
    st_numscalar("__glmd_bfull", beta[j])

    // influence of the full-model parameters (sum scale); skipped with nose
    if (nose) IFth = J(0, 0, .)
    else IFth = ((w :* (y - muh)) :* D) * _glmd_inv(cross(D, w :* dmuh, D))

    // each group's linear contribution
    Hk = J(n, K, 0)
    for (k = 1; k <= K; k++) {
        idx = (p + start[k])::(p + start[k] + sizes[k] - 1)
        Hk[., k] = D[., idx] * theta[idx]
    }

    nS = 2^K
    vv = J(nS, 1, .)
    cached = J(nS, 1, 0)
    IFS = (nose ? J(1, nS, 0) : J(n, nS, .))
    vv[1] = 0
    if (!nose) IFS[., 1] = J(n, 1, 0)
    cached[1] = 1
    if (nperm == 0) {
        for (s = 1; s < nS; s++) {
            _glmd_coal(s, K, sizes, start, p, D, X, o, w, muh, dmuh, theta, beta, Hk, IFth, fam, game, j, vv, IFS)
            cached[s + 1] = 1
        }
    }

    phi = J(1, K, 0)
    IFphi = (nose ? J(1, K, 0) : J(n, K, 0))
    mcse = .
    if (nperm == 0) {
        for (s = 0; s < nS; s++) {
            size = 0
            for (k = 1; k <= K; k++) size = size + mod(floor(s / 2^(k-1)), 2)
            for (k = 1; k <= K; k++) {
                if (mod(floor(s / 2^(k-1)), 2) == 0) {
                    wgt = exp(lnfactorial(size) + lnfactorial(K - size - 1) - lnfactorial(K))
                    s2 = s + 2^(k-1)
                    phi[k] = phi[k] + wgt * (vv[s2+1] - vv[s+1])
                    if (!nose) IFphi[., k] = IFphi[., k] + wgt * (IFS[., s2+1] - IFS[., s+1])
                }
            }
        }
    }
    else {
        draws = J(nperm, K, 0)
        for (pp = 1; pp <= nperm; pp++) {
            perm = order(runiform(K, 1), 1)
            s = 0
            for (jj = 1; jj <= K; jj++) {
                k = perm[jj]
                s2 = s + 2^(k-1)
                if (!cached[s2 + 1]) {
                    _glmd_coal(s2, K, sizes, start, p, D, X, o, w, muh, dmuh, theta, beta, Hk, IFth, fam, game, j, vv, IFS)
                    cached[s2 + 1] = 1
                }
                draws[pp, k] = vv[s2+1] - vv[s+1]
                if (!nose) IFphi[., k] = IFphi[., k] + (IFS[., s2+1] - IFS[., s+1]) / nperm
                s = s2
            }
        }
        phi = mean(draws)
        mcse = (nperm > 1 ? max(sqrt(diagonal(variance(draws)))' / sqrt(nperm)) : .)
    }

    // singletons, naive (unweighted) and GLM-weighted linearisations
    alone = J(1, K, .)
    naive = J(1, K, .)
    wlin = J(1, K, .)
    Pu = _glmd_inv(cross(X, w, X))
    Pw = _glmd_inv(cross(X, w :* dmuh, X))
    // endpoint secant allocation: canonical scores give X'W(mu_F - mu_B) = 0, so
    // with secant weights (mu_F - mu_B)/(eta_F - eta_B) the change is exactly
    // the weighted projection of sum_k h_k on X
    etab = X * bbase + o
    de = eta - etab
    near = abs(de) :< 1e-8 :* (1 :+ abs(eta))
    sec = (_glmd_mu(eta, fam) - _glmd_mu(etab, fam)) :/ (de + near) :* (1 :- near) + near :* _glmd_dmu((eta + etab) / 2, fam)
    Psec = _glmd_inv(cross(X, w :* sec, X))
    secant = J(1, K, .)
    for (k = 1; k <= K; k++) {
        s = 2^(k-1)
        if (!cached[s + 1]) {
            _glmd_coal(s, K, sizes, start, p, D, X, o, w, muh, dmuh, theta, beta, Hk, IFth, fam, game, j, vv, IFS)
            cached[s + 1] = 1
        }
        alone[k] = vv[s + 1]
        naive[k] = (Pu * cross(X, w, Hk[., k]))[j]
        wlin[k] = (Pw * cross(X, w :* dmuh, Hk[., k]))[j]
        secant[k] = (Psec * cross(X, w :* sec, Hk[., k]))[j]
    }

    df = .
    if (nose) V = J(K + 1, K + 1, .)
    else {
        F = (IFphi, IFS[., nS])
        V = _glmd_var(F, vt, c1, c2, c12, st, ps, w, wt, df)
    }
    se = sqrt(diagonal(V))'
    st_matrix("__glmd_phi", phi)
    st_matrix("__glmd_se", se[1..K])
    st_numscalar("__glmd_sechange", se[K+1])
    st_matrix("__glmd_V", V)
    st_matrix("__glmd_alone", alone)
    st_matrix("__glmd_naive", naive)
    st_matrix("__glmd_wlin", wlin)
    st_matrix("__glmd_secant", secant)
    st_numscalar("__glmd_df", df)
    st_numscalar("__glmd_mcse", mcse)
}

// Value v(S) and its influence function for coalition bitmask s.
//   game 0 (omit):    fit B_{o_S}(muhat) with offset o_S = sum of h_k, k not in S
//   game 1 (include): fit B(mu(x'beta + sum_{k in S} h_k)), no extra offset
// IF of b_S: A^{-1}[g_i + C IF_theta,i], with C = d score / d theta.
void _glmd_coal(real scalar s, real scalar K, real colvector sizes, real colvector start,
                real scalar p, real matrix D, real matrix X, real colvector o, real colvector w,
                real colvector muh, real colvector dmuh, real colvector theta, real colvector beta,
                real matrix Hk, real matrix IFth, real scalar fam, real scalar game, real scalar j,
                real colvector vv, real matrix IFS)
{
    colT = J(1, cols(D), 0)
    colO = J(1, cols(D), 0)
    colT[1..p] = J(1, p, 1)
    oS = o
    if (game == 0) {
        for (k = 1; k <= K; k++) {
            a1 = p + start[k]
            a2 = p + start[k] + sizes[k] - 1
            colT[a1..a2] = J(1, sizes[k], 1)
            if (!mod(floor(s / 2^(k-1)), 2)) {
                oS = oS + Hk[., k]
                colO[a1..a2] = J(1, sizes[k], 1)
            }
        }
        target = muh
        dtarget = dmuh
    }
    else {
        etaT = X * beta + o
        for (k = 1; k <= K; k++) {
            if (mod(floor(s / 2^(k-1)), 2)) {
                a1 = p + start[k]
                a2 = p + start[k] + sizes[k] - 1
                colT[a1..a2] = J(1, sizes[k], 1)
                etaT = etaT + Hk[., k]
            }
        }
        target = _glmd_mu(etaT, fam)
        dtarget = _glmd_dmu(etaT, fam)
    }
    b = _glmd_fit(target, X, oS, w, _glmd_shift(beta, X, oS, w, target, fam), fam)
    vv[s + 1] = b[j] - beta[j]
    if (rows(IFth) == 0) return
    etab = X * b + oS
    dmub = _glmd_dmu(etab, fam)
    a = _glmd_inv(cross(X, w :* dmub, X))[., j]
    C = cross(X, w :* dtarget, D :* colT) - cross(X, w :* dmub, D :* colO)
    g = (w :* (target - _glmd_mu(etab, fam))) :* X
    IFS[., s + 1] = g * a + IFth * (C' * a) - IFth[., j]
}
end
